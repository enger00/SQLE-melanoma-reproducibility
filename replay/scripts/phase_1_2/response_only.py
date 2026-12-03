import pandas as pd,numpy as np,gzip,csv
from pathlib import Path
import statsmodels.api as sm
from scipy import stats
O=Path('phase_1_2/results');out=[]
# Hugo authoritative GEO row-wise characteristics rather than cached annotations.
d={}
with gzip.open('data/GSE78220_matrix.txt.gz','rt') as f:
 for line in f:
  row=next(csv.reader([line],delimiter='\t'))
  if not row:continue
  if row[0]=='!Sample_title':d['sample']=row[1:]
  if row[0]=='!Sample_geo_accession':d['GSM']=row[1:]
  if row[0]=='!Sample_characteristics_ch1':
   for j,v in enumerate(row[1:]):
    if ': ' in v:
     k,val=v.split(': ',1)
     if k not in d:d[k]=['']*28
     d[k][j]=val
h=pd.DataFrame(d);expr=pd.read_csv('phase_1_2/resources/hugo_full_fpkm.csv').set_index('Gene');h['FPKM_column']=h['sample'].map(lambda v:v+('.OnTx' if v=='Pt16' else '.baseline'));h['FPKM_SQLE']=h.FPKM_column.map(expr.loc['SQLE']);h['SQLE']=h.FPKM_column.map(expr.loc['SQLE']/expr.sum(axis=0)*1e6);h['include']=~h['patient id'].duplicated(False)&(h['sample']!='Pt16');h.to_csv(O/'hugo_raw_patient_manifest.csv',index=False);h=h[h.include].copy();h['x']=np.log2(h.SQLE+1);h['y']=h['anti-pd-1 response'].isin(['Partial Response','Complete Response']).astype(int)
r=pd.read_csv('audit_20261201/data_reaudit/riaz_Pre_analysis.csv');r['x']=np.log2(r.SQLE+1);r['y']=(r.response=='PRCR').astype(int)
l=pd.read_csv('audit_20261201/data_reaudit/liu_baseline_analysis.csv');l['x']=l.SQLE;l['y']=l.BR.isin(['CR','PR']).astype(int)
for name,z in [('Riaz',r),('Hugo',h),('Liu',l)]:
 assert (z.y.value_counts()>=5).all();z['z']=(z.x-z.x.mean())/z.x.std();fit=sm.GLM(z.y,sm.add_constant(z.z),family=sm.families.Binomial()).fit();ci=np.exp(fit.conf_int().loc['z']);out.append(dict(cohort=name,analysis='logistic_SQLE_perSD_univariable',n=len(z),events=z.y.sum(),estimate=np.exp(fit.params.z),low=ci.iloc[0],high=ci.iloc[1],p=fit.pvalues.z,note='exploratory; one exposure parameter; Wald CI; no cutpoint'))
pd.DataFrame(out).to_csv(O/'logistic_results.csv',index=False)
