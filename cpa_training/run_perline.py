"""Per-line chemCPA: one model per Tahoe lung line, in-line OOD-drug evaluation.
Each line gets its own model trained only on that line's data, with a held-out
fraction of drugs (chemical-blind). MoLFormer drug embeddings, NB loss, no covariate.
SMOKE=1 -> first line only, short. Output: results/perline_ood_drug.csv"""
import os, sys, pathlib, time, numpy as np, pandas as pd, scanpy as sc
import torch, torch.nn as nn
from sklearn.metrics import r2_score
os.environ['TOKENIZERS_PARALLELISM']='false'; os.environ['HF_HUB_OFFLINE']='1'
import warnings; warnings.filterwarnings('ignore')
ROOT=pathlib.Path('/Users/cheng.wang/Documents/GitHub/cpa')
sys.path.insert(0,str(ROOT/'cpa_training'))
from configs.sciplex3_chemcpa import ae_hparams, trainer_params
import cpa
from transformers import AutoModel, AutoTokenizer

DATA=ROOT/'datasets'; RES=ROOT/'cpa_training/results'; LOGS=ROOT/'lightning_logs'
CONTROL='DMSO_TF'; OOD_FRAC=0.2; MIN_USABLE=12; MIN_CELLS=5; SEED=0
SMOKE=bool(os.environ.get('SMOKE'))
MAX_EPOCHS=20 if SMOKE else 100; BATCH=128
t0=time.time()

# ---------------- load + obs essentials ----------------
adata=sc.read_h5ad(DATA/'tahoe_lung_full.h5ad'); adata.X=adata.layers['counts'].copy()
adata.obs['control']=(adata.obs['drug']==CONTROL).astype(int)
adata.obs['dose_value']=1.0; adata.obs['log_dose']=0.0
adata.obs['canonical_smiles']=adata.obs['canonical_smiles'].astype(str)
adata.obs.loc[adata.obs['drug']==CONTROL,'canonical_smiles']='CS(=O)C'
bad=(adata.obs.groupby('drug')['canonical_smiles'].first().pipe(lambda s:s[(s=='')|s.isna()|(s=='nan')]).index.tolist())
if bad: adata=adata[~adata.obs['drug'].isin(bad)].copy()
adata.obs['drug']=adata.obs['drug'].astype(str).str.replace('+','plus',regex=False)
print(f'data {adata.shape} | {(time.time()-t0):.0f}s',flush=True)

# ---------------- per-(line,drug) DEGs ----------------
deg={}
for cl in adata.obs['cell_name'].unique():
    sub=adata[adata.obs['cell_name']==cl]
    if (sub.obs['drug']==CONTROL).sum()<MIN_CELLS: continue
    nb=sub.copy(); sc.pp.normalize_total(nb,target_sum=1e4); sc.pp.log1p(nb); nb.obs['drug']=nb.obs['drug'].astype('category')
    cnt=nb.obs['drug'].value_counts(); el=cnt[(cnt>=3)&(cnt.index!=CONTROL)].index.tolist()
    if not el: continue
    nb=nb[nb.obs['drug'].isin([CONTROL]+el)].copy(); nb.obs['drug']=nb.obs['drug'].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(nb,groupby='drug',reference=CONTROL,n_genes=50,method='t-test')
    nmn=nb.uns['rank_genes_groups']['names']
    for d in nmn.dtype.names: deg[f'{cl}_{d}']=list(nmn[d])
print(f'DEG entries {len(deg)} | {(time.time()-t0):.0f}s',flush=True)

# ---------------- MoLFormer embedding cache ----------------
tok=AutoTokenizer.from_pretrained('DeepChem/MoLFormer-c3-1.1B',trust_remote_code=True)
mol=AutoModel.from_pretrained('DeepChem/MoLFormer-c3-1.1B',deterministic_eval=True,trust_remote_code=True).eval()
smiset=sorted(adata.obs['canonical_smiles'].unique()); vec={}
with torch.no_grad():
    for i in range(0,len(smiset),64):
        b=smiset[i:i+64]; enc=tok(b,padding=True,truncation=True,max_length=128,return_tensors='pt')
        for s,v in zip(b,mol(**enc).pooler_output.numpy()): vec[s]=v.astype(np.float32)
print(f'MoLFormer cached {len(vec)} SMILES | {(time.time()-t0):.0f}s',flush=True)

def reset_cpa():
    for a in ['pert_encoder','pert_smiles_map','covars_encoder']:
        if hasattr(cpa.CPA,a): setattr(cpa.CPA,a,None)
def drug_emb_for(model):
    q=[d for d in model.pert_encoder.keys() if d!='<PAD>']; M=np.stack([vec[model.pert_smiles_map[d]] for d in q])
    e=nn.Embedding(len(model.pert_encoder),768,padding_idx=0)
    e.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1,768),np.float32),M],0))); e.weight.requires_grad=False
    return e

# ---------------- per-line loop ----------------
lines=adata.obs['cell_name'].value_counts().index.tolist()
if SMOKE: lines=lines[:1]
rows=[]; skipped=[]
for li,line in enumerate(lines):
    sub=adata[adata.obs['cell_name']==line].copy(); sub.X=sub.layers['counts'].copy()
    nctrl=int((sub.obs['drug']==CONTROL).sum())
    cnt=sub.obs['drug'].value_counts()
    usable=[d for d in cnt.index if d!=CONTROL and cnt[d]>=MIN_CELLS and f'{line}_{d}' in deg]
    if nctrl<MIN_CELLS or len(usable)<MIN_USABLE:
        skipped.append((line,f'ctrl={nctrl},usable={len(usable)}')); print(f'SKIP {line}: ctrl={nctrl} usable={len(usable)}',flush=True); continue
    rng=np.random.default_rng(SEED)
    n_ood=max(3,int(OOD_FRAC*len(usable))); ood_drugs=set(rng.choice(usable,size=n_ood,replace=False))
    split=np.array(['train']*sub.n_obs,dtype=object)
    isood=sub.obs['drug'].isin(ood_drugs).values; split[isood]='ood'
    pool=np.where((~isood)&(sub.obs['drug']!=CONTROL).values)[0]
    vi=rng.choice(pool,size=max(1,int(0.1*len(pool))),replace=False); split[vi]='valid'
    sub.obs['split']=split
    try:
        reset_cpa()
        cpa.CPA.setup_anndata(sub,perturbation_key='drug',dosage_key='log_dose',control_group=CONTROL,
            smiles_key='canonical_smiles',is_count_data=True,categorical_covariate_keys=[],
            deg_uns_key=None,max_comb_len=1)
        m0=cpa.CPA(adata=sub,split_key='split',train_split='train',valid_split='valid',test_split='ood',**ae_hparams)
        model=cpa.CPA(adata=sub,split_key='split',train_split='train',valid_split='valid',test_split='ood',
                      drug_embeddings=drug_emb_for(m0),**ae_hparams)
        ts=time.time()
        model.train(plan_kwargs=trainer_params,max_epochs=MAX_EPOCHS,use_gpu=False,batch_size=BATCH,
                    early_stopping_patience=10,check_val_every_n_epoch=5,save_path=str(LOGS/f'perline_{line.replace(" ","_")}'))
        model.predict(sub,batch_size=1024)
    except Exception as e:
        skipped.append((line,f'ERR {type(e).__name__}: {str(e)[:80]}')); print(f'ERR {line}: {e}',flush=True); continue
    # ---- eval OOD drugs ----
    ctrl=sub[sub.obs['drug']==CONTROL]; xc=np.log1p(np.asarray(ctrl.layers['counts'].todense()))
    ndr=0
    for drug in ood_drugs:
        cc=sub[sub.obs['drug']==drug]
        if cc.n_obs<MIN_CELLS: continue
        di=np.where(np.isin(sub.var_names,deg[f'{line}_{drug}'][:20]))[0]
        xt=np.log1p(np.asarray(cc.layers['counts'].todense()))[:,di]; xp=np.log1p(np.asarray(cc.obsm['CPA_pred']))[:,di]
        rows.append(dict(line=line,drug=drug,n_cells=cc.n_obs,
                         r2_mean=r2_score(xt.mean(0),xp.mean(0)),
                         r2_lfc=r2_score(xt.mean(0)-xc[:,di].mean(0),xp.mean(0)-xc[:,di].mean(0)))); ndr+=1
    print(f'[{li+1}/{len(lines)}] {line}: usable={len(usable)} ood={n_ood} evald={ndr} ctrl={nctrl} train={int((split=="train").sum())} ({(time.time()-ts)/60:.1f}min)',flush=True)

R=pd.DataFrame(rows)
if len(R):
    R.to_csv(RES/('perline_ood_drug_smoke.csv' if SMOKE else 'perline_ood_drug.csv'),index=False)
    print('\n=== per-line in-line OOD-drug (median) ===',flush=True)
    print(R.groupby('line')[['r2_mean','r2_lfc']].median().round(3).to_string(),flush=True)
    print(f'\nOVERALL median r2_mean {R["r2_mean"].median():.3f} | r2_lfc {R["r2_lfc"].median():.3f} | conditions {len(R)} | lines {R["line"].nunique()}',flush=True)
print('skipped:',skipped,flush=True)
print(f'=== DONE {(time.time()-t0)/60:.1f} min ===',flush=True)
