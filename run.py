"""Public entry point: verify frozen files, redraw frozen displays, or stage reference inputs."""
from pathlib import Path
import argparse,datetime,os,shutil,subprocess,sys
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('mode',choices=['verify','figures','prepare-analysis-workspace'])
p.add_argument('--out',type=Path,help='New output directory; existing directories are never overwritten')
p.add_argument('--rscript',default=os.getenv('RSCRIPT','Rscript'))
p.add_argument('--pdf-only',action='store_true',help='Export vector PDFs only for a faster technical check')
a=p.parse_args()
if a.mode=='verify':
 subprocess.run([sys.executable,str(ROOT/'scripts/verify_package.py')],check=True);raise SystemExit
out=(a.out or ROOT/'outputs'/datetime.datetime.now().strftime('%Y%m%d_%H%M%S')).resolve()
if out.exists():raise SystemExit('Output directory already exists; choose a new --out path.')
out.mkdir(parents=True)
if a.mode=='prepare-analysis-workspace':
 for phase in ['phase_1_2','phase_2']:
  shutil.copytree(ROOT/'code/analysis'/phase,out/phase)
 for f in (ROOT/'inputs/analysis_ready').rglob('*'):
  if f.is_file():q=out/f.relative_to(ROOT/'inputs/analysis_ready');q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,q)
 shutil.copyfile(ROOT/'data/gene_set_locked.csv',out/'phase_1_2/gene_set_locked.csv')
 print('Reference workspace staged without running any model:',out)
 print('Read docs/ANALYSIS_REPLAY.md; obtain missing external inputs and resources before analysis.')
else:
 # Validate immutable input copies before executing R. Never refit statistics here.
 subprocess.run([sys.executable,str(ROOT/'scripts/verify_package.py')],check=True)
 env=os.environ.copy();env['LANG']='C';env['LC_ALL']='C';env['SQLE_PUBLIC_PDF_ONLY']='1' if a.pdf_only else '0'
 cmd=[a.rscript,'--vanilla',str(ROOT/'scripts/render_frozen_figures.R'),str(ROOT),str(out)]
 with (out/'render.log').open('w',encoding='utf8') as log:
  result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env)
 if result.returncode:raise SystemExit('R export failed. Read '+str(out/'render.log')+'; no frozen source was overwritten.')
 print('Frozen-data plotting completed:',out)
 print('This is display reproduction, not an inferential model rerun. Frozen artwork remains unchanged.')
