from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
import io,base64,sys
P=Path(__file__).resolve().parent
# Independent implementation of the FWL normal equation using Gram matrices.
def solve(M,i):
    other=np.array([k for k in range(1,len(M)) if k!=i and M[k,k]>1e-12])
    scale=np.sqrt(M[other,other])
    X=M[np.ix_(other,other)]/scale[:,None]/scale[None,:]
    a=M[other,i]/scale
    b=M[other,0]/scale
    v=np.linalg.lstsq(X,a,rcond=1e-10)[0]
    xx=M[i,i]-v@a
    xy=M[i,0]-v@b
    if xx<max(1e-7,1e-9*M[i,i]): return np.nan,np.nan
    return xx,xy
m=pd.read_csv(P/'moments.csv')
s=pd.read_csv(P/'support.csv')
assert not m.duplicated(['sample','country','stage','deletion']).any()
for c in ['UK','BE']:
    paths=sorted(P.glob(f'gram_{c}_*.b64'))
    assert paths
    d=np.load(io.BytesIO(base64.b64decode(''.join(p.read_text() for p in paths))),allow_pickle=False)
    n=int(d['n']); target=int(d['target'])
    i,j=np.triu_indices(n)
    blocks=np.zeros((len(d['tri']),n,n)); blocks[:,i,j]=d['tri']; blocks[:,j,i]=d['tri']
    M=sum(blocks)
    for stage,idx in [('baseline',d['baseline']),('full',np.arange(n))]:
        h=m[(m['sample']=='primary')&(m.country==c)&(m.stage==stage)].sort_values('deletion')
        actual=np.array([solve(N[np.ix_(idx,idx)],list(idx).index(target)) for N in [M]+[M-b for b in blocks]])
        np.testing.assert_allclose(actual,h[['xx','xy']].values,rtol=1e-6,atol=1e-7)
        print('independently refit',c,stage,len(blocks),'spatial blocks')
rows=[]
def one(b):
    n=len(b)-1
    return b[0],(n-1)*np.var(b[1:]),n-1
def out(sample,stage,z):
    a,v,n=one(z['UK']);b,w,k=one(z['BE'])
    df=(v+w)**2/(v*v/n+w*w/k)
    for name,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df)]:
        h=t.ppf(.975,degrees)*np.sqrt(var)
        p=2*t.sf(abs(est)/np.sqrt(var),degrees)
        rows.append([sample,stage,name,est,est-h,est+h,p])
for sample,g in m.groupby('sample'):
    z={}
    for stage,h in g.groupby('stage'):
        z[stage]={}
        for c,j in h.groupby('country'):
            r=s[(s['sample']==sample)&(s.country==c)].iloc[0]
            j=j.sort_values('deletion')
            assert j.deletion.tolist()==list(range(r.blocks+1))
            z[stage][c]=(j.xy/j.xx).to_numpy()
        out(sample,stage,z[stage])
    # Paired difference in coefficient uses the same block deletions and sample.
    out(sample,'full-minus-baseline',{c:z['full'][c]-z['baseline'][c] for c in ['UK','BE']})
result=pd.DataFrame(rows,columns='sample stage contrast estimate lo hi p'.split())
o=pd.read_csv(P/'omit.csv');o['estimate']=o.xy/o.xx
om=o.pivot(index='omitted',columns='country',values='estimate').reset_index()
om['gap']=om.UK-om.BE
om.columns.name=None
for file,table in [('results',result),('species_omission',om)]:
    if '--check' in sys.argv: pd.testing.assert_frame_equal(pd.read_csv(P/(file+'.csv')),table,rtol=1e-6,atol=1e-7)
    else: table.to_csv(P/(file+'.csv'),index=False)
print(result[(result['sample']=='primary')|(result.stage.eq('full')&result.contrast.eq('UK-BE'))].round(4).to_string(index=False))
print('species omissions:',len(om),'gap range',om.gap.min(),om.gap.max())
