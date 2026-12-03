from pathlib import Path
import json,math,csv
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
O=Path(__file__).resolve().parent
ROOT=O.parent
W=O/'independent_work'
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
specs=[
('A_F','phase_1_2/results/core_results.csv',['rule','analysis'],'n estimate low high p events FDR'.split()),
('B','phase_1_2/results/external_chol15_bootstrap2000.csv',['cohort','analysis'],'n estimate low high p FDR'.split()),
('C','phase_1_2/results/partial_bootstrap2000.csv',['analysis'],'n estimate low high p bootstrap_success FDR'.split()),
('E','phase_1_2/results/sc_patient_results.csv',['cohort','metric','min_cells'],'n estimate low high p FDR'.split()),
('F','phase_1_2/results/logistic_results.csv',['cohort','analysis'],'n events estimate low high p FDR'.split()),
('C','phase_2/results/TCGA_immune_results.csv',['cohort','method','celltype','model'],'n rho low high p FDR'.split()),
('D','phase_1_2/results/GSEA_GSE65904.csv',['pathway'],'n ES NES size pval padj'.split()),
('D','phase_1_2/results/GSEA_Hugo.csv',['pathway'],'n ES NES size pval padj'.split()),
('D','phase_2/results/GSEA_TCGA.csv',['pathway'],'n ES NES size pval padj'.split())]
registry=pd.read_csv(ROOT/'phase_3_5_V26_submission/Supplementary_Tables/S4_complete_GSEA.csv')
gsea_ids={(str(r.cohort),json.loads(r.source_row_json).get('pathway')):r.original_result_id for _,r in registry.iterrows()}
p12=pd.read_csv(ROOT/'phase_1_2/final_verified_results.csv')
rows=[]
for module,rel,keys,fields in specs:
 old=pd.read_csv(ROOT/rel)
 if not (W/rel).exists():
  rows.append(dict(module=module,source=rel,status='NOT_REPRODUCED',reason='Runner produced no output'));continue
 new=pd.read_csv(W/rel)
 # Reproduce the original finalize.py BH families for the two source tables lacking q columns.
 if 'FDR' not in old and 'p' in old and 'FDR' in fields:
  old['FDR']=multipletests(old.p,method='fdr_bh')[1]
  new['FDR']=multipletests(new.p,method='fdr_bh')[1]
 new.to_csv(W/rel,index=False)
 for _,a in old.iterrows():
  b=new
  for k in keys:b=b[b[k].astype(str)==str(a[k])]
  ident=';'.join(f'{k}={a[k]}' for k in keys)
  ids=[]
  if module=='D':
   co='TCGA' if 'TCGA' in rel else ('Hugo' if 'Hugo' in rel else 'GSE65904')
   ids=[v for (c,p),v in gsea_ids.items() if co in c and p==a['pathway']]
  else:
   cand=p12[p12.source_file==('results/'+Path(rel).name)] if 'source_file' in p12 else pd.DataFrame()
   for k in keys:
    if k in cand:cand=cand[cand[k].astype(str)==str(a[k])]
   ids=list(cand.result_id) if len(cand)==1 else []
  if len(b)!=1:
   rows.append(dict(module=module,source=rel,record=ident,status='NOT_REPRODUCED',reason='Missing/non-unique output key'));continue
  for field in fields:
   if field not in a:continue
   av=a[field];bv=b.iloc[0].get(field,np.nan)
   both_na=pd.isna(av) and pd.isna(bv)
   equal=both_na or (pd.notna(av) and pd.notna(bv) and math.isclose(float(av),float(bv),rel_tol=1e-9,abs_tol=1e-12))
   rows.append(dict(module=module,source=rel,record=ident,original_result_ids=';'.join(ids),field=field,frozen_value=av,recalculated_value=bv,
                    absolute_difference=abs(float(av)-float(bv)) if pd.notna(av) and pd.notna(bv) else '',
                    status='REPRODUCED' if equal else 'DISCREPANCY_REVIEW_REQUIRED',
                    layer='Published matrix plus historical annotation/clinical exports' if module!='D' else 'Original full matrix reconstruction and GSEA with original RNG sequence'))
write(O/'core_reanalysis_comparison.csv',rows)
print(pd.DataFrame(rows).groupby(['module','status']).size().to_string())
