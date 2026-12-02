"""Integrity and frozen-evidence checks; does not run inferential statistics."""
from pathlib import Path
import csv,hashlib,json,math,re,sys
ROOT=Path(__file__).resolve().parents[1]
def read(path):
 with (ROOT/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
checks=[]
def check(name,condition,detail=''):
 checks.append({'check':name,'passed':bool(condition),'detail':detail})
copies=read('provenance/source_copy_manifest.csv')
bad=[r['repository_path'] for r in copies if not (ROOT/r['repository_path']).is_file() or sha(ROOT/r['repository_path'])!=r['delivered_sha256']]
check('All source copies/adapters match recorded hashes',not bad,';'.join(bad))
if (ROOT/'SHA256SUMS.txt').exists():
 bad=[]
 for line in (ROOT/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
  digest,path=line.split('  ',1)
  if not (ROOT/path).is_file() or sha(ROOT/path)!=digest:bad.append(path)
 check('Complete release SHA256 list',not bad,';'.join(bad))
points=read('data/phase32/Figure01_B_patient_points.csv')
check('TCGA frozen scatter uses 441 unique patients',len(points)==len({r['patient'] for r in points})==441)
for co,n in [('GSE72056',4645),('GSE115978_New',2987)]:
 rows=read('data/phase211/'+co+'_plot_cells.csv')
 check(co+' true frozen map and unique cell IDs',len(rows)==len({r['cell'] for r in rows})==n)
 check(co+' finite frozen coordinates',all(math.isfinite(float(r[k])) for r in rows for k in ['UMAP1','UMAP2']))
 check(co+' all labels retained',all(r.get('type_label','') for r in rows))
 if co=='GSE72056':check('416 unclassified non-malignant discovery cells retained',sum(r['type_label']=='Unclassified non-malignant' for r in rows)==416)
pair=read('data/phase211/Figure03_G_panel_data.csv')
new=[r for r in pair if r['cohort']=='GSE115978_New']
check('New-derived program negative result retained',bool(new) and all(abs(float(r['p'])-.109375)<1e-14 and abs(float(r['FDR'])-.138557)<5e-7 for r in new))
check('Eight New-derived paired sample units (not asserted patients)',len({r['unit'] for r in new})==8 and len(new)==16)
gsea=read('data/phase211/Figure02_E.csv')
check('All 12 displayed cohort/pathway combinations retained',len(gsea)==12 and len({(r['cohort'],r['pathway']) for r in gsea})==12)
check('Opposite-direction and non-significant GSEA retained',any(float(r['FDR'])>=.05 for r in gsea) and any(float(r['NES'])<0 for r in gsea) and any(float(r['NES'])>0 for r in gsea))
genes=read('data/gene_set_locked.csv')
primary=[r['gene'] for r in genes if r['in_primary15'].lower() in ['true','1']]
check('Primary15 excludes SQLE',len(primary)==15 and 'SQLE' not in primary)
files=[p for p in ROOT.rglob('*') if p.is_file() and 'outputs' not in p.relative_to(ROOT).parts and '__pycache__' not in p.parts]
check('Every upload file smaller than 25 MiB',all(p.stat().st_size<25*1024*1024 for p in files))
check('No manuscript, pathology PPT, or Office application documents',not any(p.suffix.lower() in ['.docx','.pptx','.doc','.ppt','.rds'] for p in files))
check('PDFs restricted to approved scientific figures',all(p.relative_to(ROOT).parts[0]=='figures' for p in files if p.suffix.lower()=='.pdf'))
print(json.dumps({'passed':all(c['passed'] for c in checks),'checks':checks,'scope':'File integrity and frozen display/evidence retention only; no statistical analysis or legal/ethics certification.'},indent=2))
if not all(c['passed'] for c in checks):sys.exit(1)
