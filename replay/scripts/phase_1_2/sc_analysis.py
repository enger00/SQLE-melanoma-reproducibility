import gzip,csv
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
O=Path('phase_1_2');rng=np.random.default_rng(20261201);genes=pd.read_csv(O/'gene_set_locked.csv').gene.tolist();g15=[g for g in genes if g!='SQLE'];results=[]
for co in ['GSE72056','GSE115978_New']:
 if co=='GSE72056':
  meta=pd.read_csv('data/sc72056_selected.csv');meta['cell']=meta.cell;meta['unit']=meta.tumor.astype(str);meta['type_label']=np.where(meta.malignant==2,'Mal',meta.type.map({1:'T',2:'B',3:'Macrophage',4:'Endothelial',5:'CAF',6:'NK'}));meta.loc[meta.malignant==0,'type_label']='Unresolved';file='data/GSE72056_sc.txt.gz';delim='\t'
 else:
  meta=pd.read_csv('data/sc115978_sqle.csv');meta=meta[meta.Cohort=='New'].copy();meta['cell']=meta.cells;meta['unit']=meta.samples;meta['type_label']=meta['cell.types'];file='data/GSE115978_counts.csv.gz';delim=','
 names=[];rows=[]
 with gzip.open(file,'rt') as f:
  rr=csv.reader(f,delimiter=delim);header=next(rr)[1:];idx=pd.Index(header).get_indexer(meta.cell);assert (idx>=0).all()
  for row in rr:
   if row[0] in ['tumor','malignant(1=no,2=yes,0=unresolved)','non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)']:continue
   try:v=np.asarray(row[1:],np.float32)[idx]
   except ValueError:continue
   names.append({'SC4MOL':'MSMO1','SC5DL':'SC5D'}.get(row[0],row[0]));rows.append(v)
 a=np.asarray(rows);names=np.asarray(names)
 if len(set(names))!=len(names):
  pd.Series(names[pd.Index(names).duplicated(False)]).to_csv(O/'results'/f'{co}_duplicate_symbols.csv',index=False)
  unique=list(dict.fromkeys(names));a=np.asarray([a[names==g].mean(axis=0) if co=='GSE72056' else a[names==g].sum(axis=0) for g in unique]);names=np.asarray(unique)
 if co=='GSE72056':norm=a;unit='log2(TPM/10+1), source GEO/primary methods; stored matrix'
 else:norm=np.log1p(a/a.sum(axis=0)*1e6);unit='log1p CPM from RSEM counts, not UMI and not TPM'
 pos={g:i for i,g in enumerate(names)};meta['sqle_expr']=norm[pos['SQLE']];meta['positive']=a[pos['SQLE']]>0;meta['chol15']=norm[[pos[g] for g in g15]].mean(axis=0)
 # HVGs derived from ALL genes in real full matrix; no hand-picked embedding.
 v=norm.var(axis=1);ii=np.argsort(v)[-2000:];pd.DataFrame(norm[ii].T,index=meta.cell,columns=names[ii]).to_csv(O/'resources'/f'{co}_HVG.csv');meta.to_csv(O/'results'/f'{co}_cell_metadata.csv',index=False)
 pd.DataFrame({'gene':names,'variance':v,'selected_HVG':np.isin(np.arange(len(names)),ii)}).to_csv(O/'results'/f'{co}_gene_inventory.csv',index=False)
 dot=meta.groupby('type_label').agg(n=('cell','size'),mean_SQLE=('sqle_expr','mean'),fraction_SQLE=('positive','mean'));dot.to_csv(O/'results'/f'{co}_dotplot_data.csv')
 tcell='T' if co=='GSE72056' else 'T.CD8'
 for threshold in [5,10,20]:
  for metric in ['positive','sqle_expr','chol15']:
   ag=meta.groupby(['unit','type_label'])[metric].agg(['size','mean']).reset_index();w=ag[ag['size']>=threshold].pivot(index='unit',columns='type_label',values='mean')[['Mal',tcell]].dropna();w.to_csv(O/'results'/f'{co}_{metric}_min{threshold}_pairs.csv');dif=(w.Mal-w[tcell]).to_numpy();p=stats.wilcoxon(dif).pvalue if np.any(dif) else 1;bs=np.median(rng.choice(dif,(2000,len(dif)),replace=True),axis=1);ci=np.quantile(bs,[.025,.975]);results.append(dict(cohort=co,metric=metric,min_cells=threshold,n=len(w),estimate=np.median(dif),low=ci[0],high=ci[1],p=p,unit=unit,independence='tumor/sample; New patient mapping not proven' if co!='GSE72056' else 'tumor'))
 print(co,a.shape,'cells',len(meta),flush=True)
r=pd.DataFrame(results);from statsmodels.stats.multitest import multipletests
r['FDR']=multipletests(r.p,method='fdr_bh')[1];r.to_csv(O/'results/sc_patient_results.csv',index=False)

