from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
d=pd.concat([pd.read_csv(P/f'{c}_moisture.csv') for c in ['UK','BE']])
rows=[]
for (c,v),g in d.groupby(['country','variant']):
    for m in ['soil','earlysoil','latesoil','union','surface','retain']:
        q=g[g[m+'0'].notna()&g[m+'1'].notna()]
        if not m.endswith('soil'):q=q[q.common_pixels>=.5*q.baseline_pixels]
        if m=='retain':q=q[(q.dry_count0>=10)&(q.dry_count1>=10)]
        rows.append([c,v,m,len(q),q[m+'0'].mean(),q[m+'1'].mean(),int((q[m+'0']>q[m+'1']).sum()),(q[m+'0']>q[m+'1']).mean()])
pd.DataFrame(rows,columns='country variant metric sites mean0 mean1 shortened shortened_fraction'.split()).to_csv(P/'landscape.csv',index=False)
