import pandas as pd
from pathlib import Path
rows=[]
for c in ['UK','BE']:
    z=pd.read_csv(f'ctx/patch_{c}.csv')
    for name,p in z.groupby('variant'):
        for metric in ['total','largest','eca','relative','gap','n']:
            # Restrict all measures to wetland retained in both years, gap to 2+ patches.
            d=p[(p.total0>0)&(p.total1>0)][[metric+'0',metric+'1']].dropna()
            r=d.iloc[:,1]-d.iloc[:,0]
            rows.append([c,name,metric,len(d),d.iloc[:,0].mean(),d.iloc[:,1].mean(),r.mean(),r.median(),(r<0).sum(),(r>0).sum()])
pd.DataFrame(rows,columns='country variant metric sites mean0 mean1 mean_change median_change decreasing increasing'.split()).to_csv(Path(__file__).resolve().parent/'landscape_summary.csv',index=False)
