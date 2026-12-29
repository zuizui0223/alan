from pathlib import Path
import sys,io,base64
import numpy as np,pandas as pd
from scipy.stats import t
P=Path(__file__).resolve().parent
def solve(M,i):
    other=np.array([k for k in range(1,len(M)) if k!=i and M[k,k]>1e-12])
    scale=np.sqrt(M[other,other])
    X=M[np.ix_(other,other)]/scale[:,None]/scale[None,:]
    a=M[other,i]/scale;b=M[other,0]/scale
    v=np.linalg.lstsq(X,a,rcond=1e-10)[0]
    xx=M[i,i]-v@a;xy=M[i,0]-v@b
    if xx<max(1e-7,1e-9*M[i,i]): return np.nan,np.nan
    return xx,xy
m=pd.read_csv(P/'moments.csv');s=pd.read_csv(P/'support.csv')
assert not m.duplicated(['sample','country','deletion','term']).any()
targets=pd.read_csv(P/'target_indices.csv')
for c in ['UK','BE']:
    paths=sorted((P.parent/'full_context').glob(f'gram_{c}_*.b64'))
    if not paths: paths=sorted(P.glob(f'gram_{c}_*.b64'))
    assert paths
    d=np.load(io.BytesIO(base64.b64decode(''.join(p.read_text() for p in paths))),allow_pickle=False)
    n=int(d['n']);i,j=np.triu_indices(n)
    blocks=np.zeros((len(d['tri']),n,n));blocks[:,i,j]=d['tri'];blocks[:,j,i]=d['tri']
    M=sum(blocks)
    for r in targets.itertuples():
        h=m[(m['sample']=='all')&(m.country==c)&(m.term==r.term)].sort_values('deletion')
        actual=np.array([solve(N,r.index) for N in [M]+[M-b for b in blocks]])
        np.testing.assert_allclose(actual,h[['xx','xy']].values,rtol=1e-6,atol=1e-7)
    print('Refitted',c,len(blocks),'blocks and all 3 area/fragmentation/drying terms')
# Conditional slope in split sites = sum of lower-order and 4-way terms,
# preserving paired spatial block deletions. Do not treat as independent estimates.
q=m[m['sample']=='dry_split'].copy()
p=q.pivot(index=['sample','country','deletion'],columns='term',values='xy')
r=q.pivot(index=['sample','country','deletion'],columns='term',values='xx')
add=(p['spread_overlap']/r['spread_overlap']+p['spread_dry_split_light']/r['spread_dry_split_light']).rename('xy').reset_index()
add['xx']=1.;add['term']='conditional_drying_split_present'
m=pd.concat([m,add],ignore_index=True)
rows=[]
def one(v):
    n=len(v)-1
    return v[0],(n-1)*np.var(v[1:]),n-1
for (name,term),g in m.groupby(['sample','term']):
    z={}
    for c,h in g.groupby('country'):
        b=int(s.loc[(s['sample']==name)&(s.country==c),'blocks'].iloc[0])
        h=h.sort_values('deletion');assert h.deletion.tolist()==list(range(b+1))
        z[c]=one((h.xy/h.xx).to_numpy())
    a,v,n=z['UK'];b,w,k=z['BE']
    df=(v+w)**2/(v*v/n+w*w/k)
    for c,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df),('average',(a+b)/2,(v+w)/4,df)]:
        h=t.ppf(.975,degrees)*np.sqrt(var);p=2*t.sf(abs(est)/np.sqrt(var),degrees)
        rows.append([name,term,c,est,est-h,est+h,p])
out=pd.DataFrame(rows,columns='sample term contrast estimate lo hi p'.split())
o=pd.read_csv(P/'omit.csv');o['estimate']=o.xy/o.xx
om=o.pivot(index=['sample','omitted','term'],columns='country',values='estimate').reset_index();om['gap']=om.UK-om.BE;om.columns.name=None
for f,q in [('results',out),('species_omission',om)]:
    if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(P/(f+'.csv')),q,rtol=1e-6,atol=1e-7)
    else:q.to_csv(P/(f+'.csv'),index=False)
print(out[(out['sample']=='all') | ((out.contrast=='UK-BE')&(out.term=='spread_fragmentation_split_light'))].round(4).to_string(index=False))
