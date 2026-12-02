import pandas as pd,numpy as np
import statsmodels.api as sm
from pathlib import Path
O=Path('phase_1_2/results');h=pd.read_csv(O/'hugo_raw_patient_manifest.csv');h=h[h.include];z=np.log2(h.FPKM_SQLE+1);z=(z-z.mean())/z.std();y=h['anti-pd-1 response'].isin(['Partial Response','Complete Response']).astype(int);f=sm.GLM(y,sm.add_constant(z),family=sm.families.Binomial()).fit();ci=np.exp(f.conf_int().iloc[1]);pd.DataFrame([dict(cohort='Hugo',analysis='logistic_raw_FPKM_normalization_sensitivity',n=len(h),events=sum(y),estimate=np.exp(f.params.iloc[1]),low=ci.iloc[0],high=ci.iloc[1],p=f.pvalues.iloc[1],note='TPM main; raw FPKM sensitivity; retain opposite effect direction')]).to_csv(O/'Hugo_FPKM_sensitivity.csv',index=False)
