"""Explicit single-input download with locked SHA256; never substitute changed remote bytes."""
from pathlib import Path
import argparse,csv,hashlib,urllib.request
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('input_id');p.add_argument('--workspace',type=Path,required=True);a=p.parse_args()
with (ROOT/'provenance/external_input_manifest.csv').open(encoding='utf8') as f:rows=list(csv.DictReader(f))
hits=[r for r in rows if r['input_id']==a.input_id]
if len(hits)!=1:raise SystemExit('Unknown input_id; inspect provenance/external_input_manifest.csv')
r=hits[0];url=r['original_source_url']
if not url.startswith('https://') or url.endswith('/') or 'doi.org/' in url or 'acc.cgi' in url or '/study/' in url:
 raise SystemExit('A landing page, incomplete origin, or project-derived file is recorded. Obtain the exact authorized input manually and compare SHA256. No replacement is inferred.')
target=(a.workspace/r['project_relative_path']).resolve()
if target.exists():raise SystemExit('Target exists; no overwrite performed.')
target.parent.mkdir(parents=True,exist_ok=True);tmp=target.with_name(target.name+'.download')
if tmp.exists():raise SystemExit('Partial download exists; inspect before retrying.')
with urllib.request.urlopen(url) as response,tmp.open('wb') as out:
 while True:
  block=response.read(1024*1024)
  if not block:break
  out.write(block)
digest=hashlib.file_digest(tmp.open('rb'),'sha256').hexdigest()
if digest!=r['sha256']:raise SystemExit('SHA256 mismatch. Download retained as .download; NOT accepted as the frozen input.')
tmp.rename(target);print('Downloaded and verified:',target)
