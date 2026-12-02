from pathlib import Path
import pandas as pd,numpy as np,re
from scipy import stats
O=Path('phase_1_2');m=pd.read_csv(O/'results/GSE115978_New_cell_metadata.csv');dis=pd.read_csv('data/sc72056_selected.csv');units=pd.DataFrame({'sample':sorted(m.unit.unique())});units['numeric_parent']=units['sample'].str.extract(r'Mel0*(\d+)')[0].astype(int);units['same_parent_other_New_sample']=units.numeric_parent.duplicated(False);units['parent_number_seen_in_discovery']=units.numeric_parent.isin(dis.tumor.unique());units['identity_status']='unverified crosswalk; numeric similarity is a flag, not proof';units.to_csv(O/'New_sample_identity_review.csv',index=False);flag=set(units.loc[units.same_parent_other_New_sample|units.parent_number_seen_in_discovery,'sample']);out=[];rng=np.random.default_rng(20261201)
for threshold in [5,10,20]:
 for metric in ['positive','sqle_expr','chol15']:
  z=pd.read_csv(O/f'results/GSE115978_New_{metric}_min{threshold}_pairs.csv');z=z[~z.unit.isin(flag)];dif=(z.Mal-z['T.CD8']).to_numpy();bs=np.median(rng.choice(dif,(2000,len(dif))),axis=1);ci=np.quantile(bs,[.025,.975]);out.append(dict(cohort='GSE115978_New_identity_conservative',analysis=metric,min_cells=threshold,n=len(z),estimate=np.median(dif),low=ci[0],high=ci[1],p=stats.wilcoxon(dif).pvalue,note='exclude all Mel129pa/pb and Mel75 on name-based identity flags; no proof of patient crosswalk'))
pd.DataFrame(out).to_csv(O/'results/sc_identity_conservative.csv',index=False);print(pd.DataFrame(out).query('min_cells==10').to_string(index=False))
