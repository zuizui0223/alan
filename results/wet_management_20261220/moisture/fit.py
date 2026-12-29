"""Regional soil-water window interactions on fixed species/site strata."""
from pathlib import Path
import sys,io,base64
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'full_context'))
from fit import join,balance,design,gram,moment,T
def matrix(x,metric,mode,binary=False):
    y=x.copy()
    if binary:y['light']=10*y.up
    grazing=mode!='broad'
    if not grazing:y['grass10base']=0.;y['grass10trend']=0.
    A,_,groups=design(y,other=True)
    if not grazing:A={k:v for k,v in A.items() if k not in groups['grazing']}
    L=y.light/10
    # retain original all habitat interactions for full; for compact use prior hydrophase definition.
    compact=mode!='full'
    if compact:
        keep={'y'}
        for tr in T.columns:keep.add(tr+'_light')
        for tr in ['spread','F']:
            keep.update(tr+'_'+k for k in ['exposure','overlap','s0','s0_light','p0','ploss','sloss','sloss_light','temp','rain','built','effort'])
        keep.update('spread_'+k for k in ['vegetation_0','vegetation_loss','vegetation_gain','fragmentation_split','grazing_base','grazing_trend','span'])
        A={k:v for k,v in A.items() if k in keep}
    # When analyzing combined window/retention, hold thermal surface-only duration constant
    # in both periods. Soil-only all-site analysis cannot adjust missing surface phenology.
    for tr in T.columns:
        z=x.sp.map(T[tr])
        for m in ([metric] if metric.endswith('soil') else [metric,'surface']):
            a=x[m+'0']; delta=a-x[m+'1']
            if m=='retain':a=a*10;delta=delta*10 # per ten percentage points
            for k,v in [('initial',a),('shortening',delta)]:
                A[f'{tr}_{m}_{k}']=z*v
                A[f'{tr}_{m}_{k}_light']=z*v*L
    return A
def select(x,d,metric,mode,coverage=.5):
    q=x.merge(d.drop(columns=['country','variant']),on='j',validate='m:1')
    if mode!='broad':q=q.query('grass10n>=2')
    k=q[metric+'0'].notna()&q[metric+'1'].notna()
    if not metric.endswith('soil'):
        k &= (q.baseline_pixels>0)&(q.common_pixels>=coverage*q.baseline_pixels)&q.surface0.notna()&q.surface1.notna()
        if metric=='retain':k &= (q.dry_count0>=10)&(q.dry_count1>=10)
    return balance(q[k])
def run():
    base={c:join(c) for c in ['UK','BE']}
    ph={c:pd.read_csv(P/f'{c}_moisture.csv') for c in base}
    specs=[(met,'main',mode,False,.5) for met in ['soil','union','retain'] for mode in ['full','compact','broad']]
    specs += [(met,v,'broad',False,.5) for met in ['soil','union','retain'] for v in ['soil50','soil85','temp10','no_temp','two_years'] if not (met=='soil' and v=='two_years')]
    specs += [(met,'main','broad',True,.5) for met in ['soil','union','retain']]
    specs += [(met,'main','broad',False,.25) for met in ['union','retain']]
    specs += [(met,'main',mode,False,.5) for met in ['earlysoil','latesoil'] for mode in ['full','broad']]
    rows=[];support=[];omit=[];desc=[]
    for metric,variant,mode,bin,coverage in specs:
        name=f'{metric}_{variant}_{mode}_cov{coverage:g}'+('_binary' if bin else '')
        a={c:select(base[c],ph[c].query('variant==@variant'),metric,mode,coverage) for c in base}
        while True:
            common=set.intersection(*(set(x.sp) for x in a.values()))
            a={c:balance(x[x.sp.isin(common)]) for c,x in a.items()}
            if all(set(x.sp)==common for x in a.values()):break
        for c,x in a.items():
            if x.empty:
                support.append([name,c,0,0,0,0,0,0,np.nan]);continue
            A=matrix(x,metric,mode,bin);keys=list(A);v=np.column_stack(list(A.values()));target=keys.index(f'spread_{metric}_shortening_light')
            assert np.isfinite(v).all()
            blocks=np.stack([gram(x.iloc[i],v[i]) for i in x.groupby('block').indices.values()]);M=sum(blocks)
            if len(blocks)>1:
                for ix,N in enumerate([M]+[M-b for b in blocks]):
                    xx,xy=moment(N,target);rows.append([name,c,ix,xx,xy])
            xx,_=moment(M,target);q=x.drop_duplicates('j');delta=q[metric+'0']-q[metric+'1']
            support.append([name,c,len(common),len(q),len(x),len(blocks),int((delta>0).sum()),int(((delta>0)&(q.up==1)).sum()),xx/M[target,target] if M[target,target]>0 else np.nan])
            desc.append([name,c,len(q),q[metric+'0'].mean(),q[metric+'1'].mean(),(delta>0).mean()])
            if variant=='main' and not bin and coverage==.5 and metric in ['soil','union','retain']:
                i,j=np.triu_indices(len(keys));buf=io.BytesIO();np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=target)
                enc=base64.b64encode(buf.getvalue()).decode()
                for k in range(0,len(enc),50000):(P/f'gram_{metric}_{mode}_{c}_{k//50000:03}.b64').write_text(enc[k:k+50000])
                for sp in common:
                    keep=x.sp.ne(sp).to_numpy();sub=x[keep];vv=v[keep]
                    if sub.empty:continue
                    N=sum(gram(sub.iloc[i],vv[i]) for i in sub.groupby('block').indices.values());xx,xy=moment(N,target)
                    omit.append([name,c,sp,xx,xy])
            print(support[-1],flush=True)
    pd.DataFrame(rows,columns='sample country deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(support,columns='sample country species sites series blocks shortening bright_shortening residual_information_fraction'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(desc,columns='sample country sites mean0 mean1 shortened_fraction'.split()).to_csv(P/'descriptive.csv',index=False)
    pd.DataFrame(omit,columns='sample country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__':run()
