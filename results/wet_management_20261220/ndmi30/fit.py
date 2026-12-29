"""NDMI decline x light x rhizome annual extension; fixed earlier covariate structure."""
from pathlib import Path
import sys,io,base64
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'full_context'))
from fit import join,balance,design,gram,moment,T
def matrix(x,mode,soil=True,hydro=False,binary=False):
    y=x.copy()
    if binary:y['light']=10*y.up
    grazing=mode!='broad'
    if not grazing:y['grass10base']=0.;y['grass10trend']=0.
    A,_,groups=design(y,other=True)
    if not grazing:A={k:v for k,v in A.items() if k not in groups['grazing']}
    L=y.light/10
    if mode!='full':
        keep={'y'}
        for tr in T.columns:keep.add(tr+'_light')
        for tr in ['spread','F']:
            keep.update(tr+'_'+k for k in ['exposure','overlap','s0','s0_light','p0','ploss','sloss','sloss_light','temp','rain','built','effort'])
        keep.update('spread_'+k for k in ['vegetation_0','vegetation_loss','vegetation_gain','fragmentation_split','grazing_base','grazing_trend','span'])
        A={k:v for k,v in A.items() if k in keep}
    for tr in T.columns:
        z=x.sp.map(T[tr])
        for m in ['ndmi']+(['soil'] if soil else [])+(['hydro'] if hydro else []):
            a=x[m+'0'];delta=a-x[m+'1']
            if m=='ndmi':a=a*10;delta=delta*10
            for k,v in [('initial',a),('shortening',delta)]:
                A[f'{tr}_{m}_{k}']=z*v;A[f'{tr}_{m}_{k}_light']=z*v*L
    return A
def run():
    base={c:join(c).merge(pd.read_csv(f'moisture/{c}_moisture.csv').query("variant=='main'")[['j','soil0','soil1']],on='j',validate='m:1').merge(pd.read_csv(f'hydrophase/{c}_phenology.csv').query("variant=='main'")[['j','hydro0','hydro1','baseline_pixels','common_pixels']].rename(columns={'common_pixels':'hydro_common'}),on='j',validate='m:1') for c in ['UK','BE']}
    ph=pd.read_csv(P/'site_metrics.csv')
    native=ph.copy()
    coarse=pd.read_csv(P.parent/'ndmi240/site_metrics.csv')
    keys=['country','j','period','mask','season']
    def supported(z):
        return z.ndmi0.notna()&z.ndmi1.notna()&(z.base_pixels>=10)&(z.common_pixels>=.5*z.base_pixels)
    common=native.loc[supported(native),keys].merge(coarse.loc[supported(coarse),keys],on=keys,validate='1:1')
    paired=[]
    for a,z in [('paired30',native),('paired240',coarse)]:
        q=z.merge(common,on=keys)
        q['period']=q.period+'_'+a
        paired.append(q)
    ph=pd.concat([native]+paired,ignore_index=True)
    specs=[]
    for period in ph.period.unique():
        for mask in ['nonperm','wetveg']:
            for season in (['summer','spring','mayjun','julaug'] if period=='endpoint' else ['summer']):
                if not ((ph.period==period)&(ph.season==season)).any():continue
                for mode in ['full','broad']:
                    specs.append((period,mask,season,mode,True,False,False))
    rows=[];support=[];omit=[];desc=[]
    for period,mask,season,mode,soil,hydro,binary in specs:
        name=f'{period}_{mask}_{season}_{mode}'+('_no_soil' if not soil else '')+('_hydro' if hydro else '')+('_binary' if binary else '')
        samples={}
        for c,b in base.items():
            d=ph.query('country==@c and period==@period and mask==@mask and season==@season').drop(columns=['country','period','mask','season'])
            x=b.merge(d,on='j',validate='m:1')
            if mode!='broad':x=x.query('grass10n>=2')
            k=x.ndmi0.notna()&x.ndmi1.notna()&(x.base_pixels>=10)&(x.common_pixels>=.5*x.base_pixels)
            if hydro:k &= x.hydro0.notna()&x.hydro1.notna()&(x.hydro_common>=.5*x.baseline_pixels)&(x.baseline_pixels>0)
            samples[c]=balance(x[k])
        while True:
            common=set.intersection(*(set(x.sp) for x in samples.values()))
            samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
            if all(set(x.sp)==common for x in samples.values()):break
        for c,x in samples.items():
            if x.empty:support.append([name,c,0,0,0,0,0,0,np.nan]);continue
            A=matrix(x,mode,soil,hydro,binary);keys=list(A);v=np.column_stack(list(A.values()));target=keys.index('spread_ndmi_shortening_light')
            assert np.isfinite(v).all()
            blocks=np.stack([gram(x.iloc[i],v[i]) for i in x.groupby('block').indices.values()]);M=sum(blocks)
            if len(blocks)>1:
                for ix,N in enumerate([M]+[M-b for b in blocks]):
                    xx,xy=moment(N,target);rows.append([name,c,ix,xx,xy])
            xx,_=moment(M,target);q=x.drop_duplicates('j');delta=q.ndmi0-q.ndmi1
            support.append([name,c,len(common),len(q),len(x),len(blocks),int((delta>0).sum()),int(((delta>0)&(q.up==1)).sum()),xx/M[target,target] if M[target,target]>0 else np.nan])
            desc.append([name,c,len(q),q.ndmi0.mean(),q.ndmi1.mean(),(delta>0).mean()])
            if season=='summer' and mask in ['nonperm','wetveg'] and soil and not hydro and not binary:
                i,j=np.triu_indices(len(keys));buf=io.BytesIO();np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=target)
                enc=base64.b64encode(buf.getvalue()).decode()
                if period=='matched5':
                    for k in range(0,len(enc),50000):(P/f'gram_{name}_{c}_{k//50000:03}.b64').write_text(enc[k:k+50000])
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy();sub=x[keep];vv=v[keep]
                    if sub.empty:continue
                    N=sum(gram(sub.iloc[i],vv[i]) for i in sub.groupby('block').indices.values());xx,xy=moment(N,target)
                    omit.append([name,c,sp,xx,xy])
            print(support[-1],flush=True)
    pd.DataFrame(rows,columns='sample country deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(support,columns='sample country species sites series blocks drying bright_drying residual_information_fraction'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(desc,columns='sample country sites mean0 mean1 drying_fraction'.split()).to_csv(P/'descriptive.csv',index=False)
    pd.DataFrame(omit,columns='sample country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__':run()
