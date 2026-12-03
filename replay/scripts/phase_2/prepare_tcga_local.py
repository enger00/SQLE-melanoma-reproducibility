from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,urllib.request,datetime
O=Path('phase_2');(O/'data').mkdir(exist_ok=True);(O/'results').mkdir(exist_ok=True)
p=O/'resources/data_mrna_seq_v2_rsem.txt';full=pd.read_csv(p,sep='\t');print(full.shape,full.columns[:5].tolist())
meta=pd.read_csv('phase_1_2/results/tcga_locked.csv');ids=meta.sampleId.tolist();assert len(set(ids))==441;assert set(ids)<=set(full.columns)
full=full[full.Hugo_Symbol.notna()].copy();full['Hugo_Symbol']=full['Hugo_Symbol'].replace({'SC4MOL':'MSMO1','SC5DL':'SC5D','SILV':'PMEL'});pd.DataFrame({'source':['SC4MOL','SC5DL','SILV'],'current':['MSMO1','SC5D','PMEL']}).to_csv(O/'results/TCGA_symbol_aliases.csv',index=False);full['mean']=full[ids].mean(axis=1);full=full.sort_values('mean',ascending=False).drop_duplicates('Hugo_Symbol');full=full.set_index('Hugo_Symbol');full=full[ids]
old=pd.read_csv('data/data/tcga_expr.csv').set_index('sampleId');checks=[]
for g in old.columns:
 if g in full.index:
  a=old.loc[ids,g].to_numpy(float);b=full.loc[g,ids].to_numpy(float);checks.append(dict(gene=g,n=len(ids),max_abs_diff=np.nanmax(abs(a-b)),allclose=np.allclose(a,b,rtol=1e-6,atol=1e-6,equal_nan=True)))
check=pd.DataFrame(checks);check.to_csv(O/'results/tcga_old_full_concordance.csv',index=False);assert check.allclose.all(),'STOP: full matrix does not match current cohort';full.to_csv(O/'data/TCGA_full_RSEM_matched441.csv');meta[['patientId','sampleId']].to_csv(O/'data/TCGA_matched_manifest.csv',index=False)
