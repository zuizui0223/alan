import pandas as pd
from pathlib import Path
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'all.csv')
d.columns=[k.split()[0] for k in d]
d=d[['sp','Growth','Life','Type','Height','Nutrient','4A','4D','4G','Reproduction']].merge(pd.read_csv(p.parent/'orig/guild.csv').rename(columns={'species':'sp','indicator':'F'})[['sp','F']],validate='1:1')
assert len(d)==52 and d.loc[d.F.between(8.4,9.8),'Growth'].notna().all()
d['target']=d.sp.isin(['Phalaris arundinacea','Glyceria maxima'])
d['pool']=~d.target & d.F.between(8.4,9.8)
cl=d.Growth.eq('clonal herb') & ~d.Life.str.startswith('therophyte')
rh=cl & d.Type.str.contains('rhizome',na=False)
sedge=d['4G'].ge(2)
reed=d[['4G','4A','4D']].max(axis=1).ge(2)
d['sedge']=d.pool & rh & sedge
d['deep']=d.sedge & d.Type.str.contains('hypogeogenous rhizome',na=False)
d['tall']=d.sedge & d.Height.str.split('–').str[-1].astype(float).ge(.8)
d['rich']=d.sedge & pd.to_numeric(d.Nutrient,errors='coerce').ge(7)
d['reed']=d.pool & rh & reed
d['clonal']=d.pool & cl & sedge
d['ends']=d.pool & rh & (((d.F<=8.8) & d['4D'].ge(2)) | ((d.F>=9.4) & d['4A'].ge(2)))
d.to_csv(p/'traits.csv',index=False)
print(d[d.pool|d.target].drop(columns=['Reproduction','Life','target','pool']).to_string(index=False))
