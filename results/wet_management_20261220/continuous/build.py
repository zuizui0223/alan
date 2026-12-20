import os,sys
from pathlib import Path
p=Path(__file__).resolve().parent
os.chdir(p.parent)
sys.path.insert(0,'ctx')
from water_model import common,fit,reweight,np,pd
data={}
for c,x in zip(['BE','UK'],common('valid>=.8')):
    x=x.merge(pd.read_csv('ctx/veg.csv').query('c==@c'),on='j',validate='m:1')
    data[c]=x.merge(pd.read_csv('ctx/'+c+'graze.csv'),on='j',validate='m:1')
water=['s0','sloss','sdry']
veg=['wet0','wetloss','wetgain']
for x in data.values():
    for k in water+veg:x[k]=np.log1p(10*x[k])
from water_model import controls
from scipy.sparse import csr_matrix,diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
t=pd.read_csv(p/'traits.csv')
t.columns=['sp','range','growth','organ','offspring','spread','index','guild']
t=t.set_index('sp')
t['height']=t.range.str.split('–').str[-1].astype(float)
t['wind']=t.guild.eq('wind').astype(float)
t['known']=t.spread.notna().astype(float)
t['rh']=t.organ.str.contains('rhizome',na=False)
t['F']=data['BE'].groupby('sp').F.first()
assert t.F.notna().all() and len(t)==61
t.loc[t.known==0,'offspring']=np.nan
t.to_csv(p/'roster.csv')
def gram(x,A):
    if not len(x):return A.T@A
    # Weighted orthogonal projection on site and matching-stratum indicators.
    j=pd.factorize(x.j)[0];k=pd.factorize(x.cell)[0]+max(j)+1
    L=csr_matrix((np.ones(2*len(x)),(np.tile(np.arange(len(x)),2),np.r_[j,k])))
    n,g=connected_components(L.T@L)
    L=L[:,np.delete(np.arange(L.shape[1]),np.unique(g,return_index=True)[1])]
    W=diags(x.w.values)
    R=A-L@splu((L.T@W@L).tocsc()).solve(L.T@(W@A))
    assert np.max(abs(L.T@(W@R)))<1e-6
    return R.T@(W@R)
rows=[];supp=[];om=[]
for tag in ['all','complete','rhizome','rh_only','index','raw','no_grasses','no_iris_mentha','grass5','all10','context']:
    key,n={'grass5':('grass5',1),'all10':('all10',5)}.get(tag,('grass10',2))
    z={c:reweight(x[x[key+'n']>=n]) for c,x in data.items()}
    a=t.loc[t.index.isin(set(z['UK'].sp)&set(z['BE'].sp))].copy()
    if tag=='complete':a=a[a.known==1].copy()
    if tag=='rhizome':a=a[a.rh].copy()
    if tag=='no_grasses':a=a.drop(['Phalaris arundinacea','Glyceria maxima'])
    if tag=='no_iris_mentha':a=a.drop(['Iris pseudacorus','Mentha aquatica'])
    if tag=='index':a['offspring']=a['index']
    if tag=='rh_only':a.loc[~a.rh,'spread']=np.nan
    a['hasrh']=a.rh.astype(float)
    base=['wind']
    flags=[k for k in (['known','hasrh'] if tag=='rh_only' else ['known']) if a[k].nunique()>1]
    traits=['offspring','spread','height']
    for k in base+flags:a[k]-=a[k].mean()
    for k in traits:
        v=a[k] if tag=='raw' or (tag=='index' and k=='offspring') else np.log(a[k])
        a[k]=((v-v.mean())/v.std(ddof=0)).fillna(0)
    for c,x in z.items():
        x=x[x.sp.isin(a.index)].copy()
        assert x.sp.nunique()==len(a) and (x.F==x.sp.map(a.F)).all()
        supp.append([tag,c,len(a),int(a.wind.gt(0).sum()),x.j.nunique(),len(x),x.block.nunique()])
        F=x.F.values-a.F.mean();u=x.up.values
        cov=controls+water+veg+[key+'base',key+'trend']
        A={'y':x.change.values,'F':F*u,**{k:F*x[k].values for k in cov}}
        for v in base+flags+traits:
            A['L'+v]=u*x.sp.map(a[v]).values
            A[v]=F*A['L'+v]
        extra=[]
        if tag=='context':
            for v in base+flags+traits:
                for k in water+veg+[key+'base',key+'trend']:
                    for pref,mod in [('main',1),('cross',F)]:
                        term=pref+v+k
                        A[term]=mod*x.sp.map(a[v]).values*x[k].values
                        extra.append(term)
        keys=list(A)
        X=np.column_stack(list(A.values()))
        def solve(M,vs):
            names=['F',*cov]+[b for v in vs for b in ('L'+v,v)]
            if len(vs)>len(base+flags):names+=extra
            ix=[keys.index(v) for v in names]
            G=M[np.ix_(ix,ix)]
            scale=np.sqrt(np.diag(G))
            H=G/np.outer(scale,scale)
            assert np.linalg.cond(H)<1e10
            beta=np.linalg.solve(H,M[ix,0]/scale)/scale
            return dict(zip(names,beta))
        groups=x.groupby('block').indices
        mats={b:gram(x.iloc[i],X[i]) for b,i in groups.items()}
        M=sum(mats.values())
        for d,N in enumerate([M]+[M-v for v in mats.values()]):
            r=solve(N,base);f=solve(N,base+flags);b=solve(N,base+flags+traits)
            rows.append([tag,c,d,r['F'],f['F'],b['F'],*[b[v] for v in traits]])
        if tag in ['all','rh_only','rhizome']:
            for sp in a.index:
                N=M.copy()
                for block,i in groups.items():
                    h=i[x.sp.values[i]!=sp]
                    if len(h)!=len(i):N+=gram(x.iloc[h],X[h])-mats[block]
                b=solve(N,base+flags+traits)
                om.append([tag,c,sp,b['F'],*[b[v] for v in traits]])
pd.DataFrame(rows,columns='sample country deletion baseline flags adjusted offspring spread height'.split()).to_csv(p/'coeff.csv',index=False)
pd.DataFrame(supp,columns='sample country species wind sites series blocks'.split()).to_csv(p/'support.csv',index=False)
pd.DataFrame(om,columns='sample country sp adjusted offspring spread height'.split()).to_csv(p/'omit.csv',index=False)
