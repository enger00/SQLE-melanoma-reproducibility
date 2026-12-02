from pathlib import Path
import pandas as pd,numpy as np,gzip,csv
from scipy import stats
from statsmodels.stats.multitest import multipletests
O=Path('phase_2');rng=np.random.default_rng(20261201);dotgenes=['SQLE','HMGCR','HMGCS1','FDFT1','LSS','MSMO1','DHCR7','DHCR24'];out=[];labels=[]
for co in ['GSE72056','GSE115978_New']:
 m=pd.read_csv(f'phase_1_2/results/{co}_cell_metadata.csv');c=pd.read_csv(f'phase_1_2/results/{co}_UMAP_coordinates.csv');assert c.cell.equals(m.cell)
 if co=='GSE72056':
  flag=(m.malignant==1)&(m.type==0);assert flag.sum()==416;m.loc[flag,'type_label']='Unclassified non-malignant';m.loc[m.malignant==0,'type_label']='Unresolved malignant status';file='data/GSE72056_sc.txt.gz';delim='\t'
 else:file='data/GSE115978_counts.csv.gz';delim=','
 assert m.type_label.notna().all();c['type']=m.type_label;m.to_csv(O/f'data/{co}_cell_metadata.csv',index=False);c.to_csv(O/f'data/{co}_UMAP_coordinates.csv',index=False)
 labels.extend([dict(cohort=co,label=k,n_cells=v) for k,v in m.type_label.value_counts().items()]);selected={};tot=np.zeros(len(m))
 with gzip.open(file,'rt') as f:
  rr=csv.reader(f,delimiter=delim);head=next(rr)[1:];idx=pd.Index(head).get_indexer(m.cell);assert (idx>=0).all()
  for row in rr:
   try:v=np.asarray(row[1:],float)[idx]
   except ValueError:continue
   gene={'SC4MOL':'MSMO1','SC5DL':'SC5D'}.get(row[0],row[0])
   if co!='GSE72056':tot+=v
   if gene in dotgenes:selected.setdefault(gene,[]).append(v)
 dots=[]
 for gene in dotgenes:
  vals=np.mean(selected[gene],axis=0) if co=='GSE72056' else np.sum(selected[gene],axis=0)
  vals=vals if co=='GSE72056' else np.log1p(vals/tot*1e6)
  q=pd.DataFrame({'type':m.type_label,'expr':vals,'detected':vals>0}).groupby('type').agg(mean=('expr','mean'),percent=('detected',lambda a:100*a.mean()),n_cells=('expr','size')).reset_index();q['gene']=gene;q['cohort']=co;dots.append(q)
 pd.concat(dots).to_csv(O/f'data/{co}_dotplot_genes.csv',index=False)
 # Malignant-only tumour/sample means, no cell-level inference.
 ma=m[m.type_label=='Mal'].groupby('unit').agg(n_cells=('cell','size'),SQLE=('sqle_expr','mean'),chol15=('chol15','mean')).reset_index();ma=ma[ma.n_cells>=10];ma.to_csv(O/f'data/{co}_malignant_unit_means.csv',index=False)
 for sensitivity in ['all_source_units','exclude_identity_flags']:
  z=ma if co=='GSE72056' or sensitivity=='all_source_units' else ma[~ma.unit.isin(['Mel129pa','Mel129pb','Mel75'])]
  if co=='GSE72056' and sensitivity!='all_source_units':continue
  r,p=stats.spearmanr(z.SQLE,z.chol15);bs=[]
  for _ in range(2000):
   ii=rng.integers(0,len(z),len(z));bs.append(stats.spearmanr(z.SQLE.iloc[ii],z.chol15.iloc[ii]).statistic)
  ci=np.nanquantile(bs,[.025,.975]);out.append(dict(cohort=co,sensitivity=sensitivity,analysis='malignant_unit_SQLE_chol15',n=len(z),estimate=r,low=ci[0],high=ci[1],p=p,method='Spearman of malignant unit means;>=10 malignant cells;2000 unit bootstrap',grade='C exploratory'))
a=pd.DataFrame(out);a['FDR']=multipletests(a.p,method='fdr_bh')[1];a.to_csv(O/'results/malignant_intrinsic_results.csv',index=False);pd.DataFrame(labels).to_csv(O/'results/sc_label_audit.csv',index=False);print(a.to_string(index=False))
