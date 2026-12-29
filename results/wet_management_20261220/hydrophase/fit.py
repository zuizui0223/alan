"""Phenology changes in fixed baseline seasonal-water pixels and clonal trait-by-light response."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'full_context'))
from fit import join,balance,design,gram,moment,T
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
def make(x,metric,binary=False,full=True,include_loss=True,grazing=True,compact=False):
    y=x.copy()
    if binary:y['light']=10*y.up
    if not grazing:
        y['grass10base']=0.;y['grass10trend']=0.
    A,_,groups=design(y,other=include_loss)
    if not grazing:A={k:v for k,v in A.items() if k not in groups['grazing']}
    # full model retains previous habitat, grazing and split terms.
    # parsimonious diagnostic retains every family for moisture and spread,
    # other traits retain earlier light and drying response, plus phenology interactions.
    if not full:
        A={k:v for k,v in A.items() if k=='y' or k.startswith(('spread_','F_')) or k.endswith(('_light','_exposure','_overlap')) and not any(q in k for q in ('_vegetation_','_fragmentation_','_grazing_','_s0','_p0','_ploss','_other'))}
    light=y.light/10
    q=x[metric+'0'];d=q-x[metric+'1'] # positive = shorter / earlier
    for trait in T.columns:
        z=x.sp.map(T[trait])
        for k,v in [('phase_initial',q),('phase_shortening',d)]:
            A[trait+'_'+k]=z*v;A[trait+'_'+k+'_light']=z*v*light
    if compact:
        # Post-identifiability diagnostic, explicitly less flexible: every trait x
        # focal phenology and light; moisture and spread x water drying/area/loss;
        # spread x other context; moisture x climate and effort. No selection by sign.
        keep={'y'}
        for trait in T.columns:
            keep.update(trait+'_'+k for k in ['light','phase_initial','phase_initial_light','phase_shortening','phase_shortening_light'])
        for trait in ['spread','F']:
            keep.update(trait+'_'+k for k in ['exposure','overlap','s0','s0_light','p0','ploss','other','other_light','temp','rain','built','effort'])
        keep.update('spread_'+k for k in ['vegetation_0','vegetation_loss','vegetation_gain','fragmentation_split','grazing_base','grazing_trend','span'])
        A={k:v for k,v in A.items() if k in keep}
    assert np.isfinite(np.column_stack(list(A.values()))).all()
    return A,d
def run():
    broad={c:join(c) for c in ['UK','BE']}
    prior={c:x.query('grass10n>=2') for c,x in broad.items()}
    phen={c:pd.read_csv(P/f'{c}_phenology.csv') for c in ['UK','BE']}
    specs=[]
    for metric in ['hydro','persist','onset']:
        specs.extend([(metric,v,.5,False,True,True) for v in ['main','two_years','apr_aug','threshold25','threshold75','all_water']])
        specs.extend([(metric,'main',.5,True,True,True),(metric,'main',.25,False,True,True),
                      (metric,'main',.8,False,True,True),(metric,'main',.5,False,False,True),
                      (metric,'main',.5,False,True,False)])
    specs.append(('hydro','partial_months',.5,False,True,True))
    specs=[(*spec,True) for spec in specs]
    specs.extend([(k,'main',.5,False,False,True,False) for k in ['hydro','persist','onset']])
    specs=[(*spec,False) for spec in specs]
    specs.extend([(k,'main',.5,binary,True,True,grazing,True)
        for k in ['hydro','persist','onset'] for grazing in [True,False] for binary in [False,True]])
    specs.extend([('hydro','partial_months',.5,False,True,True,grazing,True) for grazing in [True,False]])
    rows=[];support=[];omit=[];desc=[]
    for metric,variant,coverage,binary,full,include_loss,grazing,compact in specs:
        spec=f'{metric}_{variant}_cov{coverage:g}'+('_binary' if binary else '')+('_reduced' if not full else '')+('_no_loss_control' if not include_loss else '')+('_no_grazing' if not grazing else '')+('_compact' if compact else '')
        samples={}
        for c in ['UK','BE']:
            d=phen[c].query('variant==@variant').drop(columns=['country','variant'])
            x=(prior if grazing else broad)[c].merge(d,on='j',validate='m:1')
            keep=(x.baseline_pixels>0)&(x.common_pixels>=coverage*x.baseline_pixels)&x[metric+'0'].notna()&x[metric+'1'].notna()
            if metric=='onset':keep &= x.onset_pixels>=.25*x.baseline_pixels
            samples[c]=balance(x[keep])
        while True:
            common=set.intersection(*(set(x.sp) for x in samples.values()))
            samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
            if all(set(x.sp)==common for x in samples.values()):break
        for c,x in samples.items():
            if x.empty:
                support.append([spec,c,len(common),0,0,0,0,0,0,np.nan]);continue
            A,d=make(x,metric,binary,full,include_loss,grazing,compact);keys=list(A);v=np.column_stack(list(A.values()))
            target=keys.index('spread_phase_shortening_light')
            blocks=np.stack([gram(x.iloc[i],v[i]) for i in x.groupby('block').indices.values()])
            M=sum(blocks)
            if len(blocks)>1:
                for delete,N in enumerate([M]+[M-b for b in blocks]):
                    xx,xy=moment(N,target); rows.append([spec,c,delete,xx,xy])
            residual_xx,_=moment(M,target)
            s=x.assign(shortening=d).drop_duplicates('j')
            support.append([spec,c,len(common),len(s),len(x),len(blocks),int((s.shortening>0).sum()),int(((s.shortening>0)&(s.up==1)).sum()),int((s.up==1).sum()),residual_xx/M[target,target] if M[target,target]>0 else np.nan])
            for k in [0,1]:
                f=s[s.up==k];desc.append([spec,c,k,len(f),f[metric+'0'].mean(),f[metric+'1'].mean(),f.shortening.mean(),int((f.shortening>0).sum())])
            if variant=='main' and coverage==.5 and not binary and full and include_loss and (grazing or compact):
                # anonymous sufficient statistics; CI refits each primary rather than replaying point estimates.
                import io,base64
                i,j=np.triu_indices(len(keys));buf=io.BytesIO()
                np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=target)
                encoded=base64.b64encode(buf.getvalue()).decode()
                for ix in range(0,len(encoded),50000):(P/f"gram_{metric}{'_compact' if compact else ''}{'_no_grazing' if not grazing else ''}_{c}_{ix//50000:03}.b64").write_text(encoded[ix:ix+50000])
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy();sub=x[keep];vv=v[keep]
                    N=sum(gram(sub.iloc[i],vv[i]) for i in sub.groupby('block').indices.values()) if len(sub) else None
                    xx,xy=moment(N,target) if N is not None else (np.nan,np.nan);omit.append([spec,c,sp,xx,xy])
            print(support[-1],flush=True)
    pd.DataFrame(rows,columns='sample country deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(support,columns='sample country species sites series blocks shortening bright_shortening bright residual_information_fraction'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(desc,columns='sample country up sites mean0 mean1 mean_shortening shortened'.split()).to_csv(P/'descriptive.csv',index=False)
    pd.DataFrame(omit,columns='sample country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__':run()
