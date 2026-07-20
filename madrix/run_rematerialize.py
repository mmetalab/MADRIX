"""TODO #1 — re-materialize a fuller Tahoe-100M lung subset: all reachable lung lines,
more cells/line, shared 5k-HVG panel selected on the full gene space, + 30-d mutation vector.
Output: datasets/tahoe_lung_full.h5ad"""
import time, pathlib, numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
import pyarrow.parquet as pq
from huggingface_hub import snapshot_download
from datasets import load_dataset
t0=time.time(); print('=== RE-MATERIALIZE START ===',flush=True)
DATA=pathlib.Path('/Users/cheng.wang/Documents/GitHub/MADRIX/datasets')
SHARD=DATA/'tahoe_shards'; OUT=DATA/'tahoe_lung_full.h5ad'
N_SHARDS=120; CAP=3000; N_HVG=5000; TOTAL=3388

# --- lung lines + mutation matrix M (driver panel, as in Phase 0) ---
clm=load_dataset('tahoebio/Tahoe-100M','cell_line_metadata',split='train').to_pandas()
lung=clm[clm['Organ']=='Lung'].copy()
lines=lung.drop_duplicates('Cell_ID_Cellosaur')[['cell_name','Cell_ID_Cellosaur']]
cvc_to_name=dict(zip(lines['Cell_ID_Cellosaur'],lines['cell_name'])); lung_ids=list(lines['Cell_ID_Cellosaur'])
DRIVERS=['KRAS','EGFR','TP53','STK11','KEAP1','NF1','BRAF','MET','ALK','ROS1','RET','ERBB2','PIK3CA','PTEN','RB1',
 'CDKN2A','CDKN2B','SMARCA4','ARID1A','NOTCH1','FAT1','NFE2L2','MYC','MDM2','CCND1','FGFR1','FGFR3','SOX2','TERT','ATM']
hits=lung[lung['Driver_Gene_Symbol'].isin(DRIVERS)]
M=(hits.assign(v=1).pivot_table(index='cell_name',columns='Driver_Gene_Symbol',values='v',aggfunc='max',fill_value=0)
   .reindex(index=lines['cell_name'],columns=DRIVERS,fill_value=0).astype(np.float32))
print(f'{len(lung_ids)} lung lines | M {M.shape}',flush=True)

# --- gene tokens ---
gm=load_dataset('tahoebio/Tahoe-100M','gene_metadata',split='train').to_pandas().sort_values('token_id').reset_index(drop=True)
MAXTOK=int(gm['token_id'].max()); tok2col=np.full(MAXTOK+1,-1,np.int32); tok2col[gm['token_id'].values]=np.arange(len(gm),dtype=np.int32)
NG=len(gm)

# --- use already-cached shards (snapshot_download hangs on HF Hub; reprocess from cache) ---
paths=sorted(SHARD.rglob('train-*.parquet'))
print(f'{len(paths)} cached shards on disk ({(time.time()-t0):.0f}s)',flush=True)

# --- collect lung cells (full genes), cap per line ---
per={c:0 for c in lung_ids}; rows_d,rows_r,rows_c,obs=[],[],[],[]; k=0
for j,sh in enumerate(paths):
    t=pq.read_table(sh,filters=[('cell_line_id','in',lung_ids)])
    if len(t)==0: continue
    cid=t.column('cell_line_id').to_pylist(); g=t.column('genes').to_pylist(); e=t.column('expressions').to_pylist()
    dr=t.column('drug').to_pylist(); pl=t.column('plate').to_pylist(); sm=t.column('canonical_smiles').to_pylist(); mo=t.column('moa-fine').to_pylist()
    for i in range(len(t)):
        c=cid[i]
        if per[c]>=CAP: continue
        gg=np.asarray(g[i],np.int32); ee=np.asarray(e[i],np.float32); keep=(gg>=3)&(ee>=0); gg,ee=gg[keep],ee[keep]
        col=tok2col[gg]; kh=col>=0; ee,col=ee[kh],col[kh]
        if ee.size==0: continue
        rows_d.append(ee); rows_c.append(col); rows_r.append(np.full(ee.shape[0],k,np.int32))
        obs.append(dict(cell_line_id=c,cell_name=cvc_to_name[c],drug=dr[i],plate=pl[i],canonical_smiles=sm[i],**{'moa-fine':mo[i]})); per[c]+=1; k+=1
    if (j+1)%20==0: print(f'  shard {j+1}/{len(paths)}: {k} cells, {sum(v>0 for v in per.values())} lines ({time.time()-t0:.0f}s)',flush=True)
print(f'collected {k} cells across {sum(v>0 for v in per.values())} lines',flush=True)
hits_series=pd.Series(per).rename('cells'); print(hits_series[hits_series>0].sort_values(ascending=False).to_string(),flush=True)

# --- AnnData (full genes) ---
X=sp.coo_matrix((np.concatenate(rows_d),(np.concatenate(rows_r),np.concatenate(rows_c).astype(np.int32))),shape=(k,NG)).tocsr()
var=gm.copy(); var.index=var['ensembl_id'].astype(str)
adata=sc.AnnData(X=X,obs=pd.DataFrame(obs,index=[f'c{i}' for i in range(k)]),var=var); adata.layers['counts']=X.copy()

# --- HVG 5000 on full gene space (filter + seurat on lognorm) ---
sc.pp.filter_genes(adata,min_cells=10); print('genes after filter:',adata.n_vars,flush=True)
nb=adata.copy(); sc.pp.normalize_total(nb,target_sum=1e4); sc.pp.log1p(nb); sc.pp.highly_variable_genes(nb,n_top_genes=N_HVG,flavor='seurat')
adata=adata[:,nb.var['highly_variable'].values].copy(); adata.layers['counts']=adata.X.copy()
print('after HVG:',adata.shape,flush=True)

# --- mutation vector per cell ---
adata.obsm['mutation_features']=M.loc[adata.obs['cell_name'].values].values.astype(np.float32)
adata.uns['mutation_feature_names']=list(M.columns)
adata.write_h5ad(OUT,compression='gzip')
print(f'=== WROTE {OUT} ({OUT.stat().st_size/1e6:.0f} MB) in {(time.time()-t0)/60:.1f} min ===',flush=True)
print(adata,flush=True)
