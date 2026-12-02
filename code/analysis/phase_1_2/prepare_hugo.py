import pandas as pd,gzip,csv
from pathlib import Path
O=Path('phase_1_2/resources');d=pd.read_excel('data/GSE78220_PatientFPKM.xlsx');d.to_csv(O/'hugo_full_fpkm.csv',index=False)
with gzip.open('data/GSE78220_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith(('!Sample_title','!Sample_characteristics')):print(l[:2500])
