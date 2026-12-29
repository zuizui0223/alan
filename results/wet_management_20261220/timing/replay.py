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
assert not m.duplicated(['sample','metric','country','deletion']).any()
for path in sorted(P.glob('gram_*_000.b64')):
    prefix=path.stem[:-4];parts=prefix.split('_');c=parts[-1];spec='_'.join(parts[1:-1])
    z=np.load(io.BytesIO(base64.b64decode(''.join(p.read_text() for p in sorted(P.glob(prefix+'_*.b64'))))),allow_pickle=False)
    n=int(z['n']);i,j=np.triu_indices(n)
    blocks=np.zeros((len(z['tri']),n,n));blocks[:,i,j]=z['tri'];blocks[:,j,i]=z['tri'];M=sum(blocks)
    for metric,target in [('timing',int(z['target'])),('mean',int(z['mean']))]:
        h=m[(m['sample']==spec)&(m.metric==metric)&(m.country==c)].sort_values('deletion')
        actual=np.array([solve(N,target) for N in [M]+[M-b for b in blocks]])
        np.testing.assert_allclose(actual,h[['xx','xy']].values,rtol=1e-6,atol=1e-7,equal_nan=True)
    print('Refitted',spec,c,len(blocks),'blocks',flush=True)
rows=[]
for (spec,metric),q in m.groupby(['sample','metric']):
    z={}
    for c in ['UK','BE']:
        h=q[q.country==c].sort_values('deletion');n=len(h)-1
        assert h.deletion.tolist()==list(range(n+1))
        v=(h.xy/h.xx).to_numpy();z[c]=(v[0],(n-1)*np.var(v[1:]),n-1)
    a,v,n=z['UK'];b,w,k=z['BE'];df=(v+w)**2/(v*v/n+w*w/k) if n and k and v+w>0 else np.nan
    for c,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df)]:
        if np.isfinite(var) and var>0 and degrees>0:
            h=t.ppf(.975,degrees)*np.sqrt(var);p=2*t.sf(abs(est)/np.sqrt(var),degrees)
        else:h=p=np.nan
        rows.append([spec,metric,c,est,est-h,est+h,p])
q=pd.DataFrame(rows,columns='sample metric contrast estimate lo hi p'.split())
q['holm_two_primary']=np.nan
h=q[(q.metric=='timing')&(q.contrast=='UK-BE')&q['sample'].isin(['matched5_may_vs_jul_nonperm_full','matched5_may_vs_jul_wetveg_full'])].dropna(subset=['p']).sort_values('p')
q.loc[h.index,'holm_two_primary']=np.minimum(1,np.maximum.accumulate(h.p.values*np.arange(2,2-len(h),-1)))
o=pd.read_csv(P/'omit.csv');o['estimate']=o.xy/o.xx
om=o.pivot(index=['sample','omitted'],columns='country',values='estimate').reset_index();om['gap']=om.UK-om.BE;om.columns.name=None
for f,v in [('results',q),('species_omission',om)]:
    if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(P/(f+'.csv')),v,rtol=1e-6,atol=1e-7)
    else:v.to_csv(P/(f+'.csv'),index=False)
print(q[(q['sample'].str.startswith('matched5'))&(q.metric=='timing')].round(4).to_string(index=False))
