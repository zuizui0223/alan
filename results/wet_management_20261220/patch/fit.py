"""Direct local wet patch metrics on restored 2000/2020 GLAD grid."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'full_context'))
from fit import join,balance,design,gram,moment,T
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
# Three targeted tests, same prior comparison structure, positive values = deterioration.
# Each metric fitted separately to avoid near-deterministic multicollinearity.
def sample(c,variant):
    a=join(c).query('grass10n>=2')
    b=pd.read_csv(f'ctx/patch_{c}.csv').query('variant==@variant').drop(columns=['country','variant'])
    x=a.merge(b,on='j',validate='m:1',suffixes=('','_patch'))
    for k in ['0','loss','gain']: x['veg'+k]=x['veg'+k+'_patch']
    return x
def transforms(x,metric):
    a,b=x.total0,x.total1
    if metric=='largest':
        q=np.log1p(10*x.largest0); d=q-np.log1p(10*x.largest1)
    elif metric=='eca':
        q=np.log1p(10*x.eca0);d=q-np.log1p(10*x.eca1)
    elif metric=='relative':
        q=x.relative0*10;d=(x.relative0-x.relative1)*10
    elif metric=='gap':
        q=np.log1p(x.gap0/30);d=np.log1p(x.gap1/30)-q
    elif metric=='largest_share':
        q=x.largest0/a*10;d=(x.largest0/a-x.largest1/b)*10
    else:raise ValueError(metric)
    return q,d
def make(x,metric,binary=False,split=False,joint=False):
    y=x.copy()
    if binary:y['light']=10*y.up
    A,base,groups=design(y)
    if not split:
        A={k:v for k,v in A.items() if k not in groups['fragmentation']}
    light=y.light/10
    q,d=transforms(x,metric)
    # Explicit adjustment for total log-area change, as well as original gross loss,
    # gain, and initial area. Identical transform to the largest-patch/ ECA levels.
    a0=np.log1p(10*x.total0)
    totalchange=a0-np.log1p(10*x.total1)
    for trait in T.columns:
        z=x.sp.map(T[trait])
        for k,v in [('patch_initial',q),('patch_deterioration',d),('total_log_change',totalchange)]:
            A[trait+'_'+k]=z*v
            A[trait+'_'+k+'_light']=z*v*light
        # min-pixel filtered sensitivity requires initial filtered total as well.
        A[trait+'_total_initial_filtered']=z*a0
        A[trait+'_total_initial_filtered_light']=z*a0*light
    if joint:
        for other in ['largest','relative','gap']:
            if other==metric:continue
            q2,d2=transforms(x,other)
            for trait in T.columns:
                z=x.sp.map(T[trait])
                for k,w in [(other+'_initial',q2),(other+'_deterioration',d2)]:
                    A[trait+'_'+k]=z*w;A[trait+'_'+k+'_light']=z*w*light
    assert np.isfinite(np.column_stack(list(A.values()))).all()
    return A,d
def run(countries):
    rows=[]; supports=[]; omit=[]; desc=[]
    specs=[]
    for metric in ['largest','relative','gap']:
        specs += [(metric,'main','at_risk',False,False),(metric,'main','at_risk',True,False),(metric,'main','at_risk',False,True)]
        for variant in ['wide','near','rook','no_single']:
            specs += [(metric,variant,'at_risk',False,False)]
    specs += [('largest','main','all',False,False),('eca','main','at_risk',False,False),('largest_share','main','at_risk',False,False)]
    for metric in ['largest','relative','gap']:
        specs += [(metric,'main','bothmulti',False,False),(metric,'main','joint',False,False)]
    # identical samples for each geometry and metric, except distance requires ≥2 patches.
    for metric,variant,scope,binary,split in specs:
        spec=f'{metric}_{variant}_{scope}'+('_binary' if binary else '')+('_split' if split else '')
        samples={}
        for c in countries:
            x=sample(c,variant)
            if metric=='gap' or scope in ['bothmulti','joint']: x=x[(x.n0>=2)&(x.n1>=2)]
            elif scope=='at_risk':x=x[(x.total0>0)&(x.total1>0)]
            samples[c]=balance(x)
        while True:
            common=set.intersection(*(set(x.sp) for x in samples.values()))
            samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
            if all(set(x.sp)==common for x in samples.values()):break
        for c,x in samples.items():
            A,d=make(x,metric,binary,split,joint=scope=='joint');keys=list(A);v=np.column_stack(list(A.values()))
            target=keys.index('spread_patch_deterioration_light')
            blocks=np.stack([gram(x.iloc[i],v[i]) for i in x.groupby('block').indices.values()])
            M=sum(blocks)
            for delete,N in enumerate([M]+[M-b for b in blocks]):
                xx,xy=moment(N,target)
                rows.append([spec,c,delete,xx,xy])
            residual_xx,_=moment(M,target)
            resid_fraction=residual_xx/M[target,target] if M[target,target]>0 else np.nan
            s=x.assign(deterioration=d).drop_duplicates('j')
            supports.append([spec,c,len(common),len(s),len(x),len(blocks),int((s.deterioration>0).sum()),int(((s.deterioration>0)&(s.up==1)).sum()),int((s.up==1).sum()),resid_fraction])
            for k in [0,1]:
                f=s[s.up==k]
                desc.append([spec,c,k,len(f),f.deterioration.mean(),f.deterioration.median(),int((f.deterioration>0).sum())])
            if variant=='main' and scope=='at_risk' and not binary and not split and metric in ['largest','relative','gap']:
                # full block moments in fitting process; separate Gram replay for primary metric
                if metric in ['largest','relative','gap']:
                    import io,base64
                    i,j=np.triu_indices(len(keys));buf=io.BytesIO()
                    np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=target)
                    encoded=base64.b64encode(buf.getvalue()).decode()
                    for ix in range(0,len(encoded),50000):(P/f'gram_{metric}_{c}_{ix//50000:03}.b64').write_text(encoded[ix:ix+50000])
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy();sub=x[keep];vv=v[keep]
                    N=sum(gram(sub.iloc[i],vv[i]) for i in sub.groupby('block').indices.values())
                    xx,xy=moment(N,target);omit.append([spec,c,sp,xx,xy])
            print(supports[-1],flush=True)
    pd.DataFrame(rows,columns='sample country deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(supports,columns='sample country species sites series blocks deteriorated bright_deteriorated bright residual_information_fraction'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(desc,columns='sample country up sites mean median deteriorated'.split()).to_csv(P/'descriptive.csv',index=False)
    pd.DataFrame(omit,columns='sample country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__':run(sys.argv[1:] or ['UK','BE'])
