import gzip,csv
from pathlib import Path
import numpy as np,pandas as pd
O=Path('phase_1_2/resources')
with gzip.open('data/GPL10558.annot.gz','rt') as f:
 for line in f:
  if line.startswith('ID\t'):break
 reader=csv.DictReader(f,fieldnames=line.rstrip('\n').split('\t'),delimiter='\t');mapping={}
 for r in reader:
  if r['ID'].startswith('!'):break
  gene=r.get('Gene symbol','');
  if gene and '///' not in gene:mapping[r['ID']]=gene
with gzip.open('data/GSE65904_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!series_matrix_table_begin'):break
 rr=csv.reader(f,delimiter='\t');head=next(rr);rows={};vars={}
 for row in rr:
  if not row or row[0].startswith('!'):break
  gene=mapping.get(row[0]);
  if gene:
   v=np.log2(np.asarray(row[1:],float)+1);var=v.var()
   if var>vars.get(gene,-1):rows[gene]=v;vars[gene]=var
pd.DataFrame.from_dict(rows,orient='index',columns=head[1:]).to_csv(O/'GSE65904_full_log2.csv');print('genes',len(rows))
