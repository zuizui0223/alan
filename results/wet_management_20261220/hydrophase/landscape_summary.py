import pandas as pd
from pathlib import Path
P=Path(__file__).resolve().parent
rows=[]
for c in ['UK','BE']:
    z=pd.read_csv(P/f'{c}_phenology.csv')
    for name,g in z.groupby('variant'):
        for metric in ['hydro','persist','onset']:
            x=g[(g.baseline_pixels>0)&(g.common_pixels>=.5*g.baseline_pixels)]
            if metric=='onset':x=x[x.onset_pixels>=.25*x.baseline_pixels]
            x=x[[metric+'0',metric+'1']].dropna()
            change=x.iloc[:,1]-x.iloc[:,0]
            rows.append([c,name,metric,len(x),x.iloc[:,0].mean(),x.iloc[:,1].mean(),change.mean(),int((change<0).sum()),int((change>0).sum())])
pd.DataFrame(rows,columns='country variant metric sites mean0 mean1 mean_change shortened extended'.split()).to_csv(P/'landscape_summary.csv',index=False)
