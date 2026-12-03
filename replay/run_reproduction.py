from pathlib import Path
import csv,hashlib,json,shutil,subprocess,sys,os,datetime
O=Path(__file__).resolve().parent
ROOT=O.parent
W=O/'independent_work'
LOG=O/'execution_logs'
for p in (W,LOG):p.mkdir(parents=True,exist_ok=True)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def copy(rel):
 p=ROOT/rel;q=W/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q);return q
records=[]
for r in read(ROOT/'phase_3_5_V26_submission/evidence/public_external_input_manifest.csv'):
 p=ROOT/r['project_relative_path'];h=sha(p) if p.exists() else ''
 records.append(dict(**r,absolute_path=str(p),actual_sha256=h,status='VERIFIED_HISTORICAL_BYTES' if h==r['sha256'] else 'MISSING_OR_MISMATCH'))
 if h==r['sha256']:copy(r['project_relative_path'])
# Additional source and script checks against the actual historical input ledger.
for r in read(ROOT/'phase_1_2/input_resource_hashes.csv'):
 rel=r['path'].replace('\\','/');p=ROOT/rel
 if p.exists() and not (W/rel).exists():
  h=sha(p);records.append(dict(project_relative_path=rel,absolute_path=str(p),sha256=r['sha256'],actual_sha256=h,status='VERIFIED_HISTORICAL_BYTES' if h==r['sha256'] else 'MISMATCH'))
  if h==r['sha256']:copy(rel)
for folder in ('phase_1_2/resources','phase_2/resources'):
 # Gene sets and algorithm resources are private dependency copies, excluded from the delivery ZIP.
 shutil.copytree(ROOT/folder,W/folder,dirs_exist_ok=True)
shutil.copytree(ROOT/'phase_1_2/Rlib',W/'phase_1_2/Rlib',dirs_exist_ok=True)
for rel in ('phase_1_2/core_analysis.R','phase_1_2/external_cholesterol.py','phase_1_2/sc_analysis.py','phase_1_2/prepare_external.py','phase_1_2/prepare_hugo.py','phase_1_2/immune_gsea.R','phase_2/tcga_full_analysis.R'):
 copy(rel)
for x in ('phase_1_2/results','phase_2/results','phase_2/data'): (W/x).mkdir(parents=True,exist_ok=True)
# Only the documented partial-correlation block, excluding optional MI/CNA analyses.
s=(ROOT/'phase_1_2/sensitivity.R').read_text().split('# Impute missing clinical variables only')[0]
(W/'phase_1_2/partial_only.R').write_text(s)
# Clinical block ends before any docking imports, functions or execution.
s=(ROOT/'phase_1_2/clinical_docking.py').read_text().split('# Coordinate and chemistry audit')[0]
s=s.replace('from rdkit import Chem\n','').replace('from rdkit.Chem import AllChem,rdMolAlign\n','')
(W/'phase_1_2/response_only.py').write_text(s)
# TCGA matrix transformation without source retrieval; use the exact frozen cached pointer and raw file.
s=(ROOT/'phase_2/prepare_tcga.py').read_text().split("url='https://raw.githubusercontent.com")[0]
(W/'phase_2/prepare_tcga_local.py').write_text(s)
write(O/'recovered_input_manifest.csv',records)
R='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
status=[]
env=os.environ.copy();env['PYTHONUTF8']='1';env['R_LIBS_USER']=str(ROOT/'phase_1_2/Rlib')
steps=[('A_F_TCGA',[R,'--vanilla','phase_1_2/core_analysis.R']),
 ('B_external',[sys.executable,'phase_1_2/external_cholesterol.py']),
 ('C_partial',[R,'--vanilla','phase_1_2/partial_only.R']),
 ('E_single_cell',[sys.executable,'phase_1_2/sc_analysis.py']),
 ('D_prepare_external',[sys.executable,'phase_1_2/prepare_external.py']),
 ('D_prepare_hugo',[sys.executable,'phase_1_2/prepare_hugo.py']),
 ('F_response',[sys.executable,'phase_1_2/response_only.py']),
 ('D_external_GSEA',[R,'--vanilla','phase_1_2/immune_gsea.R']),
 ('D_prepare_TCGA',[sys.executable,'phase_2/prepare_tcga_local.py']),
 ('C_D_TCGA_GSEA',[R,'--vanilla','phase_2/tcga_full_analysis.R'])]
for name,args in steps:
 t=datetime.datetime.now(datetime.timezone.utc).isoformat()
 with (LOG/(name+'.log')).open('w',encoding='utf-8') as f:
  try:
   p=subprocess.run(args,cwd=W,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
   status.append(dict(module=name,command=args,returncode=p.returncode,started_UTC=t))
  except Exception as e:status.append(dict(module=name,command=args,error=str(e),started_UTC=t))
 (LOG/'run_status.json').write_text(json.dumps(status,indent=2),encoding='utf-8')
 print(name,status[-1],flush=True)
