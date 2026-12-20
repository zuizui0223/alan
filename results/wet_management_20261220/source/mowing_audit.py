import pandas as pd
from pathlib import Path
p=Path(__file__).resolve().parent
m=pd.read_csv(p/'mowing.csv')
m['valid']=m['mask'].eq(1)&m.cut1.between(0,366)
m['cut']=m['valid']&m.cut1.gt(0)
h=pd.read_csv(p/'habitats.csv')
v=h.merge(m.groupby('unit_id')[['valid','cut']].sum(),on='unit_id')
result=[]
for c in ['BE','UK']:
    x=pd.read_csv(p.parent/(c+'_private.csv')).rename(columns={'lat':'latitude','lon':'longitude'})
    merged=v.merge(x,on=['latitude','longitude'])
    q=merged.merge(pd.read_csv(p.parent/'UK_'/(c+'_exact.csv')).drop_duplicates('j'),on='j')
    result.append([c,len(merged),int(merged.valid.sum()),len(q),int(q.valid.sum()),int(q.cut.sum())])
print(m[['valid','cut']].sum(),m.unit_id.nunique())
pd.DataFrame(result,columns='country wide_join wide_valid exact_join exact_valid exact_cut'.split()).to_csv(p/'mowing_support.csv',index=False)
