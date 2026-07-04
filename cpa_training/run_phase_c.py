"""Phase C — converged chemCPA training on the FULL sci-Plex 3 A549 dataset (CPU, MoLFormer).
Trains, saves the checkpoint, predicts, and writes converged metrics.csv. ~1.5-3 h."""
import os, sys, time, pathlib, numpy as np, pandas as pd, scanpy as sc, torch, torch.nn as nn
from sklearn.metrics import r2_score
os.environ['TOKENIZERS_PARALLELISM']='false'
sys.path.insert(0,'/Users/cheng.wang/Documents/GitHub/cpa/cpa_training')
from configs.sciplex3_chemcpa import ae_hparams, trainer_params, train_kwargs
import cpa
from transformers import AutoModel, AutoTokenizer

DATA=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa/datasets')
RES=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa/cpa_training/results')
LOGS=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa/lightning_logs')
SAVE=LOGS/'sciplex3_a549_molformer'; CONTROL='control'
T0=time.time(); print('=== PHASE C START ===', flush=True)

adata=sc.read_h5ad(DATA/'sciplex3_a549_cpa.h5ad'); adata.X=adata.layers['counts'].copy()
print('full data', adata.shape, '| split', adata.obs['split'].value_counts().to_dict(), flush=True)
cpa.CPA.setup_anndata(adata, perturbation_key='drug', dosage_key='log_dose', control_group=CONTROL,
    batch_key=None, smiles_key='canonical_smiles', is_count_data=True, categorical_covariate_keys=[],
    deg_uns_key='rank_genes_groups_cov', deg_uns_cat_key='cov_drug', max_comb_len=1)

m0=cpa.CPA(adata=adata, split_key='split', train_split='train', valid_split='valid', test_split='ood', **ae_hparams)
q=[d for d in m0.pert_encoder.keys() if d!='<PAD>']; sm=[m0.pert_smiles_map[d] for d in q]
tok=AutoTokenizer.from_pretrained('DeepChem/MoLFormer-c3-1.1B',trust_remote_code=True)
mol=AutoModel.from_pretrained('DeepChem/MoLFormer-c3-1.1B',deterministic_eval=True,trust_remote_code=True).eval()
E=np.zeros((len(sm),768),np.float32)
with torch.no_grad():
    for i in range(0,len(sm),64):
        enc=tok(sm[i:i+64],padding=True,truncation=True,max_length=128,return_tensors='pt')
        E[i:i+len(sm[i:i+64])]=mol(**enc).pooler_output.numpy()
emb=nn.Embedding(len(m0.pert_encoder),768,padding_idx=0)
emb.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1,768),np.float32),E],0))); emb.weight.requires_grad=False
print('MoLFormer embeddings ready', flush=True)

model=cpa.CPA(adata=adata, split_key='split', train_split='train', valid_split='valid', test_split='ood',
              drug_embeddings=emb, **ae_hparams)
print('=== TRAINING (%s) ===' % train_kwargs, flush=True)
model.train(plan_kwargs=trainer_params, save_path=str(SAVE), **train_kwargs)
print('=== TRAINING DONE in %.1f h ===' % ((time.time()-T0)/3600), flush=True)
h=model.epoch_history if isinstance(model.epoch_history,pd.DataFrame) else pd.DataFrame(model.epoch_history)
va=h[h['mode']=='valid'].tail(1)
print('final valid:', va[['epoch','recon_loss','r2_mean','r2_var','disnt_basal','disnt_after']].to_string(index=False), flush=True)

# ---- predict + converged metrics ----
model.predict(adata, batch_size=2048)
ctrl=adata[adata.obs['drug']==CONTROL]; xc=np.log1p(np.asarray(ctrl.layers['counts'].todense()))
TOPN=[10,20,50]; rows=[]
conds=adata.obs.drop_duplicates(['drug','dose_value']); conds=conds[conds['drug']!=CONTROL]
for _,r in conds.iterrows():
    drug,dose,split=r['drug'],r['dose_value'],r['split']; key=f'A549_{drug}'
    if key not in adata.uns['rank_genes_groups_cov']: continue
    cc=adata[(adata.obs['drug']==drug)&(adata.obs['dose_value']==dose)]
    if cc.n_obs<5: continue
    xt=np.log1p(np.asarray(cc.layers['counts'].todense())); xp=np.log1p(np.asarray(cc.obsm['CPA_pred']))
    for n in TOPN:
        di=np.where(np.isin(adata.var_names,adata.uns['rank_genes_groups_cov'][key][:n]))[0]
        rows.append(dict(drug=drug,dose=dose,split=split,n_top=n,n_cells=cc.n_obs,
            r2_mean_deg=r2_score(xt[:,di].mean(0),xp[:,di].mean(0)),
            r2_var_deg=r2_score(xt[:,di].var(0),xp[:,di].var(0)),
            r2_mean_lfc_deg=r2_score(xt[:,di].mean(0)-xc[:,di].mean(0),xp[:,di].mean(0)-xc[:,di].mean(0))))
M=pd.DataFrame(rows); M.to_csv(RES/'metrics.csv',index=False)
print('=== converged metrics.csv written (%d rows) ===' % len(M), flush=True)
print(M[M['n_top']==20].groupby('split')[['r2_mean_deg','r2_mean_lfc_deg']].mean().round(3).to_string(), flush=True)
print('=== PHASE C COMPLETE in %.1f h ===' % ((time.time()-T0)/3600), flush=True)
