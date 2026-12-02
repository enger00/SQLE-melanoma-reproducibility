import gzip,csv
import pandas as pd,numpy as np
from pathlib import Path
O=Path('phase_2');probes=[]
with gzip.open('data/GPL570.annot.gz','rt',encoding='utf-8') as f:
 for line in f:
  if line.startswith('ID\t'):break
 rr=csv.DictReader(f,fieldnames=line.rstrip('\n').split('\t'),delimiter='\t')
 for row in rr:
  if row['ID'].startswith('!'):break
  if row.get('Gene symbol')=='SQLE':probes.append(row['ID'])
results=[]
for co in ['GSE15605','GSE46517']:
 matched={};headers=[];notes=[]
 with gzip.open('data/'+co+'_series_matrix.txt.gz','rt',encoding='utf-8') as f:
  for line in f:
   if line.startswith('!Sample_data_processing'):notes.append(line)
   if line.startswith('!series_matrix_table_begin'):break
  rr=csv.reader(f,delimiter='\t');headers=next(rr)[1:]
  for row in rr:
   if row and row[0] in probes:matched[row[0]]=np.asarray(row[1:],float)
 (O/'resources'/f'{co}_processing.txt').write_text(''.join(notes),encoding='utf-8');cached=pd.read_csv(O/f'data/{co}_tissue_source.csv');
 for probe,v in matched.items():
  for trans,t in [('as_stored',v),('log2_plus1',np.log2(v+1))]:
   m=pd.Series(t,index=headers);a=cached['sample'].map(m);results.append(dict(cohort=co,probe=probe,transform=trans,n=len(cached),max_abs_diff=float(max(abs(a-cached.SQLE))),stored_min=float(v.min()),stored_max=float(v.max())))
pd.DataFrame(results).to_csv(O/'results/tissue_raw_concordance.csv',index=False);print(pd.DataFrame(results).to_string(index=False))
