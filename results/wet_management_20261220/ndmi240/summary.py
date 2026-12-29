from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
d=pd.read_csv(P/'site_metrics.csv')
d=d[(d.base_pixels>=10)&(d.common_pixels>=.5*d.base_pixels)&d.ndmi0.notna()&d.ndmi1.notna()]
r=[]
for (c,p,m,s),g in d.groupby(['country','period','mask','season']):
 r.append([c,p,m,s,len(g),g.ndmi0.mean(),g.ndmi1.mean(),int((g.ndmi0>g.ndmi1).sum()),(g.ndmi0>g.ndmi1).mean()])
pd.DataFrame(r,columns='country period mask season sites mean0 mean1 drying drying_fraction'.split()).to_csv(P/'landscape.csv',index=False)
