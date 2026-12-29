"""Area loss vs fragmentation, secondary exploratory tests; original anonymous data."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'full_context'))
from fit import join,balance,design,gram,moment,T
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
SPEC=[
 ('all',False,False,False,False,False), # original common 29 species
 ('wet',True,False,False,False,False), # initial vegetation >0
 ('loss_only',True,False,False,True,False), # actual loss observed
 ('count',False,False,True,False,False),
 ('wide',False,True,False,False,False),
 ('fraction',True,False,False,False,True),
 ('dry_split',False,False,False,False,False),
 ('dry_split_wet',True,False,False,False,False),
 ('dry_split_wide',False,True,False,False,False),
 ('dry_split_count',False,False,True,False,False),
]
def make(x,name,wide,count,fraction):
    A,base,groups=design(x,wide=wide,count=count)
    light=x.light/10; e=np.log1p(10*x.sdry)
    p='wide' if wide else 'veg'; split=x['widesplit' if wide else 'split']; split=np.log1p(split) if count else split.gt(0).astype(float)
    if fraction:
        for trait in T.columns:
            z=x.sp.map(T[trait]); k=trait+'_vegetation_loss'
            A[k]=z*(10*x[p+'loss']/x[p+'0']); A[k+'_light']=A[k]*light
    if name.startswith('dry_split'):
        for trait in T.columns:
            z=x.sp.map(T[trait])
            A[trait+'_dry_split']=z*e*split
            A[trait+'_dry_split_light']=z*e*split*light
    return A
def mm(blocks,keys,targets):
    M=sum(blocks)
    return [(d,k,*moment(N,keys.index(k))) for d,N in enumerate([M]+[M-b for b in blocks]) for k in targets]
def run():
    inputs={c:join(c).query('grass10n>=2') for c in ['UK','BE']}
    rows=[]; supports=[]; omit=[]
    for name,wet,wide,count,loss_only,fraction in SPEC:
        p='wide' if wide else 'veg'; spcol='widesplit' if wide else 'split'
        samples={c:balance(x[(x[p+'0']>0) if wet else np.ones(len(x),bool)]) for c,x in inputs.items()}
        if loss_only: samples={c:balance(x[x[p+'loss']>0]) for c,x in samples.items()}
        # iterate until the compared species are identical after balancing.
        while True:
            common=set.intersection(*(set(x.sp) for x in samples.values()))
            samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
            if all(set(x.sp)==common for x in samples.values()):break
        for c,x in samples.items():
            A=make(x,name,wide,count,fraction); keys=list(A); values=np.column_stack(list(A.values()))
            assert np.isfinite(values).all()
            targets=['spread_vegetation_loss_light','spread_fragmentation_split_light','spread_overlap']
            if name.startswith('dry_split'):targets+=['spread_dry_split_light']
            blocks=np.stack([gram(x.iloc[i],values[i]) for i in x.groupby('block').indices.values()])
            for d,k,xx,xy in mm(blocks,keys,targets):rows.append([name,c,d,k,xx,xy])
            s=x.drop_duplicates('j')
            supports.append([name,c,len(common),len(s),len(x),len(blocks),int((s[p+'0']>0).sum()),int((s[p+'loss']>0).sum()),int((s[spcol]>0).sum()),int(((s[spcol]>0)&(s.sdry>0)&(s.up==1)).sum())])
            if name in ['all','dry_split']:
                if name=='all':
                    # Retain rounded-free, anonymous block Grams for independent CI calculations.
                    import io,base64
                    i,j=np.triu_indices(len(keys));buf=io.BytesIO()
                    np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),targets=np.array([keys.index(t) for t in targets]),names=np.array(targets))
                    pd.DataFrame({'term':targets,'index':[keys.index(t) for t in targets]}).to_csv(P/'target_indices.csv',index=False)
                    encoded=base64.b64encode(buf.getvalue()).decode()
                    for ix in range(0,len(encoded),50000):(P/f'gram_{c}_{ix//50000:03}.b64').write_text(encoded[ix:ix+50000])
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy(); sub=x[keep]; v=values[keep]
                    mat=sum(gram(sub.iloc[i],v[i]) for i in sub.groupby('block').indices.values())
                    for k in targets:
                        a,b=moment(mat,keys.index(k));omit.append([name,c,sp,k,a,b])
            print(supports[-1],flush=True)
    pd.DataFrame(rows,columns='sample country deletion term xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(supports,columns='sample country species sites series blocks wet loss split bright_dry_split'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(omit,columns='sample country omitted term xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__':run()
