from pathlib import Path
import numpy as np,pandas as pd,io,base64,sys
from scipy.stats import t
P=Path(__file__).resolve().parent
def solve(M,i):
    other=np.array([k for k in range(1,len(M)) if k!=i and M[k,k]>1e-12],int)
    if M[i,i]<1e-10:return np.nan,np.nan
    scale=np.sqrt(M[other,other]);X=M[np.ix_(other,other)]/scale[:,None]/scale[None,:]
    a=M[other,i]/scale;b=M[other,0]/scale
    v=np.linalg.lstsq(X,a,rcond=1e-10)[0]
    xx=M[i,i]-v@a;xy=M[i,0]-v@b
    if xx<max(1e-7,1e-9*M[i,i]):return np.nan,np.nan
    return xx,xy
m=pd.read_csv(P/'moments.csv');s=pd.read_csv(P/'support.csv')
assert not m.duplicated(['sample','country','deletion']).any()
primary=['matched5_nonperm_summer_full','matched5_wetveg_summer_full']
# The resolution comparison must have identical country/species/site/series/block counts.
for period in ['endpoint','matched5']:
    for mask in ['nonperm','wetveg']:
        for mode in ['full','broad']:
            a=s[s['sample']==f'{period}_paired30_{mask}_summer_{mode}'].sort_values('country')
            b=s[s['sample']==f'{period}_paired240_{mask}_summer_{mode}'].sort_values('country')
            assert len(a)==len(b)==2
            np.testing.assert_array_equal(a[['species','sites','series','blocks']],b[['species','sites','series','blocks']])
sources=pd.read_csv(P/'sources.csv')
years=[2000,2001,2003,2004,2005,2017,2018,2020,2021,2022]
assert set(zip(sources.year,sources.month))=={(y,m) for y in years for m in [5,7]}|{(2000,3),(2022,3)}
assert len(sources)==22 and sources.public_tiles.eq(684).all() and sources.public_boundary_sha256.nunique()==1

for path in sorted(P.glob('gram_*_000.b64')):
    prefix=path.stem[:-4]; parts=prefix.split('_');c=parts[-1];spec='_'.join(parts[1:-1])
    paths=sorted(P.glob(prefix+'_*.b64'))
    z=np.load(io.BytesIO(base64.b64decode(''.join(p.read_text() for p in paths))),allow_pickle=False)
    n=int(z['n']);i,j=np.triu_indices(n);target=int(z['target'])
    blocks=np.zeros((len(z['tri']),n,n));blocks[:,i,j]=z['tri'];blocks[:,j,i]=z['tri']
    M=sum(blocks);h=m[(m['sample']==spec)&(m.country==c)].sort_values('deletion')
    if len(blocks)>1:
        actual=np.array([solve(N,target) for N in [M]+[M-b for b in blocks]])
        np.testing.assert_allclose(actual,h[['xx','xy']].values,rtol=1e-6,atol=1e-7,equal_nan=True)
    print('Refitted',spec,c,len(blocks),'blocks',flush=True)
rows=[]
def one(v):
    n=len(v)-1
    return v[0],(n-1)*np.var(v[1:]),n-1
for spec,q in s.groupby('sample'):
    z={}
    for c in ['UK','BE']:
        b=int(q.loc[q.country==c,'blocks'].iloc[0]);h=m[(m['sample']==spec)&(m.country==c)].sort_values('deletion')
        if b<=1:z[c]=(np.nan,np.nan,0);continue
        assert h.deletion.tolist()==list(range(b+1));z[c]=one((h.xy/h.xx).to_numpy())
    a,v,n=z['UK'];b,w,k=z['BE'];df=(v+w)**2/(v*v/n+w*w/k) if n and k and v+w>0 else np.nan
    for c,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df),('average',(a+b)/2,(v+w)/4,df)]:
        if np.isfinite(var) and var>0 and degrees>0:
            h=t.ppf(.975,degrees)*np.sqrt(var);p=2*t.sf(abs(est)/np.sqrt(var),degrees)
        else:h=p=np.nan
        rows.append([spec,c,est,est-h,est+h,p])
out=pd.DataFrame(rows,columns='sample contrast estimate lo hi p'.split());out['holm_two_metrics']=np.nan
for c in ['UK','BE','UK-BE','average']:
    h=out[(out.contrast==c)&out['sample'].isin(primary)].dropna(subset=['p']).sort_values('p')
    # Two planned tests, even where some are unidentifiable.
    out.loc[h.index,'holm_two_metrics']=np.minimum(1,np.maximum.accumulate(h.p.values*np.arange(2,2-len(h),-1)))
o=pd.read_csv(P/'omit.csv');o['estimate']=o.xy/o.xx
om=o.pivot(index=['sample','omitted'],columns='country',values='estimate').reset_index();om['gap']=om.UK-om.BE;om.columns.name=None
for f,q in [('results',out),('species_omission',om)]:
    if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(P/(f+'.csv')),q,rtol=1e-6,atol=1e-7)
    else:q.to_csv(P/(f+'.csv'),index=False)
print(out[out['sample'].isin(primary)].round(4).to_string(index=False))
