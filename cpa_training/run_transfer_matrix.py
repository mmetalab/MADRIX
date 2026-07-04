"""Phase 1 — cross-line transfer matrix. Train one chemCPA per source line (all its
drugs), predict EVERY line's drug responses through it, score on shared drugs.
Diagonal = in-line ceiling; off-diagonal = transfer. Output: results/transfer_matrix.csv"""
import os, sys, pathlib, time, numpy as np, pandas as pd, scanpy as sc, torch, torch.nn as nn
from sklearn.metrics import r2_score
os.environ['TOKENIZERS_PARALLELISM']='false'; os.environ['HF_HUB_OFFLINE']='1'
import warnings; warnings.filterwarnings('ignore')
ROOT=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa'); sys.path.insert(0,str(ROOT/'cpa_training'))
from configs.sciplex3_chemcpa import ae_hparams, trainer_params
import cpa
from transformers import AutoModel, AutoTokenizer
CONTROL='DMSO_TF'; MIN_CELLS=5; EPOCHS=60; t0=time.time()

a=sc.read_h5ad(ROOT/'datasets/tahoe_lung_full.h5ad'); a.X=a.layers['counts'].copy()
a.obs['control']=(a.obs['drug']==CONTROL).astype(int); a.obs['dose_value']=1.0; a.obs['log_dose']=0.0
a.obs['canonical_smiles']=a.obs['canonical_smiles'].astype(str)
a.obs.loc[a.obs['drug']==CONTROL,'canonical_smiles']='CS(=O)C'
bad=a.obs.groupby('drug')['canonical_smiles'].first().pipe(lambda s:s[(s=='')|s.isna()|(s=='nan')]).index.tolist()
if bad: a=a[~a.obs['drug'].isin(bad)].copy()
a.obs['drug']=a.obs['drug'].astype(str).str.replace('+','plus',regex=False)

# lines with controls (drop NCI-H460: 0 controls)
nctrl=a.obs[a.obs['drug']==CONTROL].groupby('cell_name',observed=True).size()
LINES=sorted([l for l in a.obs['cell_name'].unique() if nctrl.get(l,0)>=MIN_CELLS])
print(f'lines in matrix: {len(LINES)} | {(time.time()-t0):.0f}s',flush=True)

# DEGs per (line,drug)
deg={}
for cl in LINES:
    sub=a[a.obs['cell_name']==cl]; nb=sub.copy(); sc.pp.normalize_total(nb,target_sum=1e4); sc.pp.log1p(nb)
    nb.obs['drug']=nb.obs['drug'].astype('category'); cnt=nb.obs['drug'].value_counts()
    el=cnt[(cnt>=3)&(cnt.index!=CONTROL)].index.tolist()
    nb=nb[nb.obs['drug'].isin([CONTROL]+el)].copy(); nb.obs['drug']=nb.obs['drug'].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(nb,groupby='drug',reference=CONTROL,n_genes=50,method='t-test')
    nmn=nb.uns['rank_genes_groups']['names']
    for d in nmn.dtype.names: deg[f'{cl}_{d}']=list(nmn[d])
print(f'DEGs {len(deg)} | {(time.time()-t0):.0f}s',flush=True)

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
def setup(adata):
    cpa.CPA.setup_anndata(adata,perturbation_key='drug',dosage_key='log_dose',control_group=CONTROL,
        smiles_key='canonical_smiles',is_count_data=True,categorical_covariate_keys=[],deg_uns_key=None,max_comb_len=1)
def score(tgt_adata,tgt_line,vocab):
    ctrl=tgt_adata[tgt_adata.obs['drug']==CONTROL]; xc=np.log1p(np.asarray(ctrl.layers['counts'].todense()))
    rm,rl=[],[]
    for drug in (vocab & set(tgt_adata.obs['drug'].unique())):
        cc=tgt_adata[tgt_adata.obs['drug']==drug]; key=f'{tgt_line}_{drug}'
        if cc.n_obs<MIN_CELLS or key not in deg: continue
        di=np.where(np.isin(tgt_adata.var_names,deg[key][:20]))[0]
        xt=np.log1p(np.asarray(cc.layers['counts'].todense()))[:,di]; xp=np.log1p(np.asarray(cc.obsm['CPA_pred']))[:,di]
        rm.append(r2_score(xt.mean(0),xp.mean(0))); rl.append(r2_score(xt.mean(0)-xc[:,di].mean(0),xp.mean(0)-xc[:,di].mean(0)))
    return rm,rl

rows=[]
for si,SRC in enumerate(LINES):
    src=a[a.obs['cell_name']==SRC].copy(); src.X=src.layers['counts'].copy()
    rng=np.random.default_rng(0); sp=np.array(['train']*src.n_obs,dtype=object)
    nc=np.where((src.obs['drug']!=CONTROL).values)[0]; sp[rng.choice(nc,max(1,int(0.1*len(nc))),replace=False)]='valid'; src.obs['split']=sp
    reset(); setup(src)
    m0=cpa.CPA(adata=src,split_key='split',train_split='train',valid_split='valid',**ae_hparams)
    model=cpa.CPA(adata=src,split_key='split',train_split='train',valid_split='valid',drug_embeddings=demb(m0),**ae_hparams)
    ts=time.time(); model.train(plan_kwargs=trainer_params,max_epochs=EPOCHS,use_gpu=False,batch_size=128,
        early_stopping_patience=8,check_val_every_n_epoch=5,save_path=None)
    vocab=set(d for d in model.pert_encoder.keys() if d!='<PAD>')
    for TGT in LINES:
        tgt=a[(a.obs['cell_name']==TGT)&(a.obs['drug'].isin(vocab|{CONTROL}))].copy(); tgt.X=tgt.layers['counts'].copy(); tgt.obs['split']='train'
        setup(tgt); model.predict(tgt,batch_size=1024)
        rm,rl=score(tgt,TGT,vocab)
        rows.append(dict(src=SRC,tgt=TGT,n_drugs=len(rm),
                         r2_mean=float(np.median(rm)) if rm else np.nan,
                         r2_lfc=float(np.median(rl)) if rl else np.nan))
    print(f'[{si+1}/{len(LINES)}] src={SRC} done ({(time.time()-ts)/60:.1f}min, total {(time.time()-t0)/60:.1f}min)',flush=True)

M=pd.DataFrame(rows); M.to_csv(ROOT/'cpa_training/results/transfer_matrix.csv',index=False)
diag=M[M.src==M.tgt]['r2_mean'].median(); off=M[M.src!=M.tgt]['r2_mean'].median()
print(f'\n=== transfer matrix done ===\nr2_mean: diagonal(in-line) median {diag:.3f} | off-diagonal(transfer) median {off:.3f}',flush=True)
print(f'off-diagonal r2_mean>0.3: {(M[M.src!=M.tgt]["r2_mean"]>0.3).mean():.2f} of pairs',flush=True)
print(f'=== DONE {(time.time()-t0)/60:.1f} min ===',flush=True)
