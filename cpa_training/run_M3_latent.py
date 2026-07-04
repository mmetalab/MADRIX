"""M3 prep — retrain the mutation-aware few-shot model, dump ΔX response vectors
(true for ALL 14 lines' conditions; predicted for the 4 test lines) + line/cluster labels.
Output: results/m3_deltaX.npz"""
import os, sys, pathlib, time, numpy as np, pandas as pd, scanpy as sc, torch, torch.nn as nn
from sklearn.cluster import KMeans
os.environ['TOKENIZERS_PARALLELISM']='false'; os.environ['HF_HUB_OFFLINE']='1'
import warnings; warnings.filterwarnings('ignore')
ROOT=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa'); sys.path.insert(0,str(ROOT/'cpa_training'))
from configs.sciplex3_chemcpa import ae_hparams, trainer_params
from mutation_embedding import MutationEmbedding, ordered_mutation_matrix
import cpa
from transformers import AutoModel, AutoTokenizer
CONTROL='DMSO_TF'; MIN_CELLS=5; EPOCHS=80; BATCH=512
TEST=['A549','HOP62','NCI-H23','NCI-H1792']; t0=time.time()

a=sc.read_h5ad(ROOT/'datasets/tahoe_lung_full.h5ad'); a.X=a.layers['counts'].copy()
a.obs['cell_name']=a.obs['cell_name'].astype(str)
a.obs['control']=(a.obs['drug']==CONTROL).astype(int); a.obs['dose_value']=1.0; a.obs['log_dose']=0.0
a.obs['canonical_smiles']=a.obs['canonical_smiles'].astype(str)
a.obs.loc[a.obs['drug']==CONTROL,'canonical_smiles']='CS(=O)C'
bad=a.obs.groupby('drug')['canonical_smiles'].first().pipe(lambda s:s[(s=='')|s.isna()|(s=='nan')]).index.tolist()
if bad: a=a[~a.obs['drug'].isin(bad)].copy()
a.obs['drug']=a.obs['drug'].astype(str).str.replace('+','plus',regex=False)
nctrl=a.obs[a.obs['drug']==CONTROL].groupby('cell_name',observed=True).size()
a=a[a.obs['cell_name'].isin([l for l in a.obs['cell_name'].unique() if nctrl.get(l,0)>=MIN_CELLS])].copy()
LINES=sorted(a.obs['cell_name'].unique())

# genotype clusters
names=list(a.uns['mutation_feature_names'])
G=pd.DataFrame(a.obsm['mutation_features'],index=a.obs['cell_name'].values,columns=names).drop_duplicates().loc[LINES]
km=KMeans(n_clusters=5,n_init=10,random_state=0).fit(G.values); cluster={l:int(c) for l,c in zip(G.index,km.labels_)}
mut_by_line={l:G.loc[l].values.astype(np.float32) for l in LINES}

# ΔX space = log1p(counts) for BOTH true and predicted (matches M2 r2 metric space)
LN=np.log1p(np.asarray(a.layers['counts'].todense()))
def ctrl_mean(line):
    m=(a.obs['cell_name']==line).values & (a.obs['drug']==CONTROL).values
    return LN[m].mean(0)

# --- TRUE ΔX for all (line, drug) with >=MIN cells ---
trueX,labL,labC,labD=[],[],[],[]
for line in LINES:
    cm=ctrl_mean(line); sub=(a.obs['cell_name']==line).values
    for drug in a.obs['drug'][sub].unique():
        if drug==CONTROL: continue
        m=sub & (a.obs['drug']==drug).values
        if m.sum()<MIN_CELLS: continue
        trueX.append(LN[m].mean(0)-cm); labL.append(line); labC.append(cluster[line]); labD.append(drug)
trueX=np.array(trueX,np.float32)
print(f'TRUE ΔX: {trueX.shape} over {len(set(labL))} lines | {(time.time()-t0):.0f}s',flush=True)

# --- few-shot split + train mutation model ---
istest=a.obs['cell_name'].isin(TEST).values; isctrl=(a.obs['drug']==CONTROL).values
split=np.array(['train']*a.n_obs,dtype=object); split[istest&~isctrl]='ood'
rng=np.random.default_rng(0); tr=np.where((split=='train')&~isctrl)[0]; split[rng.choice(tr,int(0.1*len(tr)),replace=False)]='valid'
a.obs['split']=split
tok=AutoTokenizer.from_pretrained('DeepChem/MoLFormer-c3-1.1B',trust_remote_code=True)
mol=AutoModel.from_pretrained('DeepChem/MoLFormer-c3-1.1B',deterministic_eval=True,trust_remote_code=True).eval()
smis=sorted(a.obs['canonical_smiles'].unique()); vec={}
with torch.no_grad():
    for i in range(0,len(smis),64):
        b=smis[i:i+64]; e=tok(b,padding=True,truncation=True,max_length=128,return_tensors='pt')
        for s,v in zip(b,mol(**e).pooler_output.numpy()): vec[s]=v.astype(np.float32)
for at in ['pert_encoder','pert_smiles_map','covars_encoder']:
    if hasattr(cpa.CPA,at): setattr(cpa.CPA,at,None)
ad=a.copy(); ad.X=ad.layers['counts'].copy()
cpa.CPA.setup_anndata(ad,perturbation_key='drug',dosage_key='log_dose',control_group=CONTROL,smiles_key='canonical_smiles',
    is_count_data=True,categorical_covariate_keys=['cell_name'],deg_uns_key=None,max_comb_len=1)
m0=cpa.CPA(adata=ad,split_key='split',train_split='train',valid_split='valid',test_split='ood',**ae_hparams)
q=[d for d in m0.pert_encoder.keys() if d!='<PAD>']; Memb=np.stack([vec[m0.pert_smiles_map[d]] for d in q])
de=nn.Embedding(len(m0.pert_encoder),768,padding_idx=0); de.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1,768),np.float32),Memb],0))); de.weight.requires_grad=False
model=cpa.CPA(adata=ad,split_key='split',train_split='train',valid_split='valid',test_split='ood',drug_embeddings=de,**ae_hparams)
Mord=ordered_mutation_matrix(model.covars_encoder['cell_name'],mut_by_line,len(names))
model.module.covars_embeddings['cell_name']=MutationEmbedding(Mord,ae_hparams['n_latent'],hidden=64)
ts=time.time(); model.train(plan_kwargs=trainer_params,max_epochs=EPOCHS,use_gpu=False,batch_size=BATCH,
    early_stopping_patience=10,check_val_every_n_epoch=5,save_path=None)
print(f'trained mutation {(time.time()-ts)/60:.1f}min',flush=True); model.predict(ad,batch_size=1024)
PRED=np.log1p(ad.obsm['CPA_pred'])  # lognorm-ish (log1p of predicted counts)

# --- PREDICTED ΔX for test conditions (predicted perturbed - TRUE control mean) ---
predX,pL,pC,pD=[],[],[],[]
for line in TEST:
    cm=ctrl_mean(line); sub=(a.obs['cell_name']==line).values
    for drug in a.obs['drug'][sub].unique():
        if drug==CONTROL: continue
        m=sub & (a.obs['drug']==drug).values
        if m.sum()<MIN_CELLS: continue
        predX.append(PRED[m].mean(0)-cm); pL.append(line); pC.append(cluster[line]); pD.append(drug)
predX=np.array(predX,np.float32)
print(f'PRED ΔX: {predX.shape}',flush=True)
np.savez_compressed(ROOT/'cpa_training/results/m3_deltaX.npz',
    trueX=trueX,labL=np.array(labL),labC=np.array(labC),labD=np.array(labD),
    predX=predX,pL=np.array(pL),pC=np.array(pC),pD=np.array(pD),test=np.array(TEST))
print(f'=== saved m3_deltaX.npz | DONE {(time.time()-t0)/60:.1f}min ===',flush=True)
