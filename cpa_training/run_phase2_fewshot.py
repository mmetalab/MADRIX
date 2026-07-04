"""Phase 2 — few-shot cross-line transfer, mutation-aware.
Train one chemCPA on SOURCE lines (full) + TEST lines' CONTROL cells only; hold out
TEST lines' DRUG cells. Two arms: 'free' (cell_line free embedding, no genotype) vs
'mutation' (MutationEmbedding = MLP of the 30-d mutation vector). Tests whether genotype
conditioning helps few-shot transfer of drug EFFECT to a line seen only unperturbed.
Output: results/phase2_fewshot.csv"""
import os, sys, pathlib, time, numpy as np, pandas as pd, scanpy as sc, torch, torch.nn as nn
from sklearn.metrics import r2_score
os.environ['TOKENIZERS_PARALLELISM']='false'; os.environ['HF_HUB_OFFLINE']='1'
import warnings; warnings.filterwarnings('ignore')
ROOT=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa'); sys.path.insert(0,str(ROOT/'cpa_training'))
from configs.sciplex3_chemcpa import ae_hparams, trainer_params
from mutation_embedding import MutationEmbedding, ordered_mutation_matrix
import cpa
from transformers import AutoModel, AutoTokenizer
CONTROL='DMSO_TF'; MIN_CELLS=5; EPOCHS=80; BATCH=512
TEST=['A549','HOP62','NCI-H23','NCI-H1792']   # one per genotype cluster, each keeps cluster-mates in train
t0=time.time()

a=sc.read_h5ad(ROOT/'datasets/tahoe_lung_full.h5ad'); a.X=a.layers['counts'].copy()
a.obs['cell_name']=a.obs['cell_name'].astype(str)
a.obs['control']=(a.obs['drug']==CONTROL).astype(int); a.obs['dose_value']=1.0; a.obs['log_dose']=0.0
a.obs['canonical_smiles']=a.obs['canonical_smiles'].astype(str)
a.obs.loc[a.obs['drug']==CONTROL,'canonical_smiles']='CS(=O)C'
bad=a.obs.groupby('drug')['canonical_smiles'].first().pipe(lambda s:s[(s=='')|s.isna()|(s=='nan')]).index.tolist()
if bad: a=a[~a.obs['drug'].isin(bad)].copy()
a.obs['drug']=a.obs['drug'].astype(str).str.replace('+','plus',regex=False)
# drop lines with no controls (NCI-H460)
nctrl=a.obs[a.obs['drug']==CONTROL].groupby('cell_name',observed=True).size()
a=a[a.obs['cell_name'].isin([l for l in a.obs['cell_name'].unique() if nctrl.get(l,0)>=MIN_CELLS])].copy()
TEST=[l for l in TEST if l in set(a.obs['cell_name'])]
print(f'data {a.shape} | TEST lines {TEST} | {(time.time()-t0):.0f}s',flush=True)

# mutation matrix by line
names=list(a.uns['mutation_feature_names'])
Mline=pd.DataFrame(a.obsm['mutation_features'],index=a.obs['cell_name'].values,columns=names).drop_duplicates()
mut_by_line={l:Mline.loc[l].values.astype(np.float32) for l in Mline.index}

# DEGs per (test_line, drug)
deg={}
for cl in TEST:
    sub=a[a.obs['cell_name']==cl]; nb=sub.copy(); sc.pp.normalize_total(nb,target_sum=1e4); sc.pp.log1p(nb)
    nb.obs['drug']=nb.obs['drug'].astype('category'); cnt=nb.obs['drug'].value_counts()
    el=cnt[(cnt>=3)&(cnt.index!=CONTROL)].index.tolist()
    nb=nb[nb.obs['drug'].isin([CONTROL]+el)].copy(); nb.obs['drug']=nb.obs['drug'].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(nb,groupby='drug',reference=CONTROL,n_genes=50,method='t-test')
    nmn=nb.uns['rank_genes_groups']['names']
    for d in nmn.dtype.names: deg[f'{cl}_{d}']=list(nmn[d])
print(f'DEGs {len(deg)} | {(time.time()-t0):.0f}s',flush=True)

# few-shot split: source lines full -> train/valid ; test lines: controls->train, drugs->ood
istest=a.obs['cell_name'].isin(TEST).values; isctrl=(a.obs['drug']==CONTROL).values
split=np.array(['train']*a.n_obs,dtype=object)
split[istest & ~isctrl]='ood'                 # test-line DRUG cells = held out
# (test-line CONTROL cells stay 'train' -> few-shot exposure to the line's basal)
rng=np.random.default_rng(0); tr=np.where((split=='train') & ~isctrl)[0]
split[rng.choice(tr,int(0.1*len(tr)),replace=False)]='valid'
a.obs['split']=split
print('split',pd.Series(split).value_counts().to_dict(),
      '| test ctrl cells in train:',int((istest&isctrl).sum()),flush=True)

# MoLFormer
tok=AutoTokenizer.from_pretrained('DeepChem/MoLFormer-c3-1.1B',trust_remote_code=True)
mol=AutoModel.from_pretrained('DeepChem/MoLFormer-c3-1.1B',deterministic_eval=True,trust_remote_code=True).eval()
smis=sorted(a.obs['canonical_smiles'].unique()); vec={}
with torch.no_grad():
    for i in range(0,len(smis),64):
        b=smis[i:i+64]; e=tok(b,padding=True,truncation=True,max_length=128,return_tensors='pt')
        for s,v in zip(b,mol(**e).pooler_output.numpy()): vec[s]=v.astype(np.float32)
print(f'MoLFormer {len(vec)} | {(time.time()-t0):.0f}s',flush=True)
def reset():
    for at in ['pert_encoder','pert_smiles_map','covars_encoder']:
        if hasattr(cpa.CPA,at): setattr(cpa.CPA,at,None)
def demb(model):
    q=[d for d in model.pert_encoder.keys() if d!='<PAD>']; M=np.stack([vec[model.pert_smiles_map[d]] for d in q])
    e=nn.Embedding(len(model.pert_encoder),768,padding_idx=0)
    e.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1,768),np.float32),M],0))); e.weight.requires_grad=False; return e

def run(mode):
    reset(); ad=a.copy(); ad.X=ad.layers['counts'].copy()
    cpa.CPA.setup_anndata(ad,perturbation_key='drug',dosage_key='log_dose',control_group=CONTROL,smiles_key='canonical_smiles',
        is_count_data=True,categorical_covariate_keys=['cell_name'],deg_uns_key=None,max_comb_len=1)
    m0=cpa.CPA(adata=ad,split_key='split',train_split='train',valid_split='valid',test_split='ood',**ae_hparams)
    model=cpa.CPA(adata=ad,split_key='split',train_split='train',valid_split='valid',test_split='ood',drug_embeddings=demb(m0),**ae_hparams)
    if mode=='mutation':
        Mord=ordered_mutation_matrix(model.covars_encoder['cell_name'],mut_by_line,len(names))
        model.module.covars_embeddings['cell_name']=MutationEmbedding(Mord,ae_hparams['n_latent'],hidden=64)
    ts=time.time(); model.train(plan_kwargs=trainer_params,max_epochs=EPOCHS,use_gpu=False,batch_size=BATCH,
        early_stopping_patience=10,check_val_every_n_epoch=5,save_path=str(ROOT/f'lightning_logs/p2fs_{mode}') if mode=='free' else None)
    print(f'[{mode}] trained {(time.time()-ts)/60:.1f}min',flush=True); model.predict(ad,batch_size=1024); return ad

def score(ad,mode):
    rows=[]
    for line in TEST:
        a5=ad[ad.obs['cell_name']==line]; ctrl=a5[a5.obs['drug']==CONTROL]
        xc=np.log1p(np.asarray(ctrl.layers['counts'].todense()))
        for drug in a5.obs['drug'].unique():
            if drug==CONTROL: continue
            key=f'{line}_{drug}'; cc=a5[a5.obs['drug']==drug]
            if key not in deg or cc.n_obs<MIN_CELLS: continue
            di=np.where(np.isin(ad.var_names,deg[key][:20]))[0]
            xt=np.log1p(np.asarray(cc.layers['counts'].todense()))[:,di]; xp=np.log1p(np.asarray(cc.obsm['CPA_pred']))[:,di]
            rows.append(dict(test_line=line,drug=drug,model=mode,
                r2_mean=r2_score(xt.mean(0),xp.mean(0)),
                r2_lfc=r2_score(xt.mean(0)-xc[:,di].mean(0),xp.mean(0)-xc[:,di].mean(0))))
    return pd.DataFrame(rows)

R=pd.concat([score(run('free'),'free'),score(run('mutation'),'mutation')])
R.to_csv(ROOT/'cpa_training/results/phase2_fewshot.csv',index=False)
print('\n=== Phase 2 few-shot transfer (median over test conditions) ===',flush=True)
print(R.groupby('model')[['r2_mean','r2_lfc']].median().round(3).to_string(),flush=True)
print('\nby test line (r2_lfc median):',flush=True)
print(R.pivot_table(index='test_line',columns='model',values='r2_lfc',aggfunc='median').round(3).to_string(),flush=True)
piv=R.pivot_table(index=['test_line','drug'],columns='model',values='r2_lfc')
if {'free','mutation'}<=set(piv.columns):
    print(f"\nfraction conditions mutation>free (r2_lfc): {(piv['mutation']>piv['free']).mean():.2f}",flush=True)
print(f'=== DONE {(time.time()-t0)/60:.1f} min ===',flush=True)
