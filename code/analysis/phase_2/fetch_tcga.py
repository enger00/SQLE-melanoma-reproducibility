from pathlib import Path
import urllib.request,json,hashlib,gzip,csv
O=Path('phase_2/resources');O.mkdir(exist_ok=True)
base='https://raw.githubusercontent.com/cBioPortal/datahub/master/public/skcm_tcga_pan_can_atlas_2018/'
for name in ['meta_mrna_seq_v2_rsem.txt','data_mrna_seq_v2_rsem.txt','meta_study.txt']:
 try:
  url=base+name;p=O/name
  urllib.request.urlretrieve(url,p)
  if p.read_bytes()[:7]==b'version':urllib.request.urlretrieve('https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/skcm_tcga_pan_can_atlas_2018/'+name,p)
  print(name,p.stat().st_size,flush=True)
 except Exception as e:print(name,e,flush=True)
# Preserve relevant GEO processing lines directly from project series matrix.
with gzip.open('data/GSE65904_matrix.txt.gz','rt') as f:
 lines=[l for l in f if l.startswith(('!Sample_data_processing','!Sample_platform_id','!Sample_source_name'))]
(O/'GSE65904_processing.txt').write_text(''.join(lines),encoding='utf-8')
