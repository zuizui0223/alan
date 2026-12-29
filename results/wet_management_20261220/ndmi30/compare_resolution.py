from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
a=pd.read_csv(P/'site_metrics.csv');b=pd.read_csv(P.parent/'ndmi240/site_metrics.csv')
def valid(x):
    return x[(x.common_pixels>=.5*x.base_pixels)&(x.base_pixels>=10)&x.ndmi0.notna()&x.ndmi1.notna()].copy()
m=valid(a).merge(valid(b),on=['country','j','period','mask','season'],suffixes=('_30','_240'),validate='1:1')
r=[]
for (c,p,mask,s),g in m.groupby(['country','period','mask','season']):
    x=g.ndmi0_30-g.ndmi1_30;y=g.ndmi0_240-g.ndmi1_240
    r.append([c,p,mask,s,len(g),x.corr(y),x.corr(y,method='spearman'),((x>0)==(y>0)).mean(),np.sqrt(np.mean((x-y)**2)),(x-y).mean()])
pd.DataFrame(r,columns='country period mask season sites pearson spearman drying_sign_agreement rmse bias'.split()).to_csv(P/'resolution.csv',index=False)
