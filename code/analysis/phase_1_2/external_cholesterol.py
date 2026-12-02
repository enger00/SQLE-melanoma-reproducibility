import pandas as pd,numpy as np
from scipy import stats
from pathlib import Path
from statsmodels.stats.multitest import multipletests
rng=np.random.default_rng(20261201);g=pd.read_csv('phase_1_2/gene_set_locked.csv').query('in_primary15').gene.tolist();out=[]
for co in ['GSE65904','GSE54467']:
 d=pd.read_csv('data/'+co+'_genes.csv');assert not d.iloc[:,0].duplicated().any();e=np.log2(d[g]+1) if co=='GSE65904' else d[g];s=((e-e.mean())/e.std()).mean(1).to_numpy();x=d.SQLE.to_numpy();rho,p=stats.spearmanr(x,s);bs=[stats.spearmanr(x[ii],s[ii]).statistic for ii in (rng.integers(0,len(x),len(x)) for _ in range(2000))];lo,hi=np.quantile(bs,[.025,.975]);out.append(dict(cohort=co,analysis='SQLE_chol15',n=len(d),estimate=rho,low=lo,high=hi,p=p,independence='unique GEO sample identifiers; patient metadata reviewed; unseen cross-patient repeats not excluded'))
d=pd.DataFrame(out);d['FDR']=multipletests(d.p,method='fdr_bh')[1];d.to_csv('phase_1_2/results/external_chol15_bootstrap2000.csv',index=False)
