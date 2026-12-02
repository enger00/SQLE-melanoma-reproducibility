from pathlib import Path
import pandas as pd
O=Path('phase_2');out=[]
for co in ['GSE46517','GSE15605']:
 d=pd.read_csv(O/f'data/{co}_tissue_source.csv')
 for group,g in d.groupby('group'):out.append(dict(cohort=co,group=group,n=len(g),mean=g.SQLE.mean(),median=g.SQLE.median(),q25=g.SQLE.quantile(.25),q75=g.SQLE.quantile(.75)))
pd.DataFrame(out).to_csv(O/'results/tissue_descriptive.csv',index=False)
