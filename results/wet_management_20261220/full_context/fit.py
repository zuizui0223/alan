"""Dose-response sensitivity analysis using the archived anonymous water table."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

P = Path(__file__).resolve().parent
ROSTER = pd.read_csv('roster.csv').query('rh and spread>0').set_index('sp')
CONTROLS = 'temp rain temp0 rain0 built built0 effort days start span years spring summer autumn'.split()
TRAITS = ['spread','F','wind','height','offspring']
T = ROSTER[TRAITS].copy()
T[['spread','height','offspring']] = np.log(T[['spread','height','offspring']])
T = (T-T.mean())/T.std(ddof=0)

def read(country):
    exact = pd.read_csv(f'UK_/{country}_exact.csv')
    water = pd.read_csv(f'{country}_water.csv')
    rates = pd.read_csv(f'UK_/{country.lower()}_rates.csv')
    x = exact.merge(water,on='j',validate='m:1').merge(rates[['sp','j']+CONTROLS],on=['sp','j'],validate='1:1')
    return x[x.sp.isin(T.index)&(x.valid>=.8)].copy()

def balance(x):
    x = x[x.groupby('cell').up.transform('nunique')==2].copy()
    n = x.groupby(['cell','up']).j.transform('size')
    x['w'] = n.groupby(x.cell).transform('min')/n
    return x

def gram(x,A):
    j = pd.factorize(x.j)[0]
    k = pd.factorize(x.cell)[0]+j.max()+1
    L = csr_matrix((np.ones(2*len(x)),(np.tile(np.arange(len(x)),2),np.r_[j,k])))
    _,g = connected_components(L.T@L)
    L = L[:,np.delete(np.arange(L.shape[1]),np.unique(g,return_index=True)[1])]
    W = diags(x.w.values)
    R = A-L@splu((L.T@W@L).tocsc()).solve(L.T@(W@A))
    assert np.max(np.abs(L.T@(W@R)))<1e-6
    return R.T@(W@R)

def moment(M,index):
    v = M[index,index]
    others = [i for i in range(1,len(M)) if i!=index and M[i,i]>1e-12]
    if v<1e-10:
        return np.nan,np.nan
    sd = np.sqrt(M[others,others])
    H = M[np.ix_(others,others)]/np.outer(sd,sd)
    a = M[others,index]/sd
    b = M[others,0]/sd
    coeff = np.linalg.lstsq(H,a,rcond=1e-10)[0]
    xx = v-coeff@a
    xy = M[index,0]-coeff@b
    if xx<max(1e-7,1e-9*v):
        return np.nan,np.nan
    return xx,xy

# All control families entered as trait x context and trait x context x light.
# Site FE absorb the pure site-level terms. Keep species pool fixed across countries.
import sys,base64,io,json
def join(country):
    x=read(country)
    return x.merge(pd.read_csv(f'ctx/fragment_{country}.csv').drop(columns='country'),on='j',validate='m:1').merge(pd.read_csv(f'ctx/{country}graze.csv'),on='j',validate='m:1')
def design(x,grazing='grass10',wide=False,raw=False,other=False,count=False,product=False):
    light=x.light/10; e=np.log1p(10*x.sdry)
    traits=T.copy()
    if raw:
        v=ROSTER.spread; traits['spread']=(v-v.mean())/v.std(ddof=0)
    if product:
        v=T.F*T.spread; traits['F_spread']=v-v.mean()
    A={'y':x.change}
    for trait in traits.columns:
        z=x.sp.map(traits[trait])
        A[trait+'_light']=z*light
        A[trait+'_exposure']=z*e
        A[trait+'_overlap']=z*e*light
        for cov in ['s0','p0','ploss']+(['sloss'] if other else []):
            area=np.log1p(10*x[cov])
            A[trait+'_'+cov]=z*area
            A[trait+'_'+cov+'_light']=z*area*light
        if trait in ['spread','F','F_spread']:
            for cov in CONTROLS: A[trait+'_'+cov]=z*x[cov]
    base=list(A)
    prefix='wide' if wide else 'veg'
    groups={}
    for group,covs in [('vegetation',{k:np.log1p(10*x[prefix+k]) for k in ['0','loss','gain']}),
                       ('fragmentation',{'split':np.log1p(x['widesplit' if wide else 'split']) if count else x['widesplit' if wide else 'split'].gt(0).astype(float)}),
                       ('grazing',{'base':x[grazing+'base'],'trend':x[grazing+'trend']})]:
        added=[]
        for trait in traits.columns:
            z=x.sp.map(traits[trait])
            for name,value in covs.items():
                k=trait+'_'+group+'_'+name
                A[k]=z*value; A[k+'_light']=z*value*light; added += [k,k+'_light']
        groups[group]=added
    assert np.isfinite(np.column_stack(list(A.values()))).all()
    return A,base,groups

def run(countries):
    data={c:join(c) for c in countries}; rows=[]; supports=[]; omitted=[]
    for name,grazing,wide,raw,other in [('primary','grass10',False,False,False),('given_loss','grass10',False,False,True),('grass5','grass5',False,False,False),('all10','all10',False,False,False),('wide','grass10',True,False,False),('raw_spread','grass10',False,True,False),('split_count','grass10',False,False,False),('moisture_spread','grass10',False,False,False)]:
        samples={c:balance(x[x[grazing+'n']>=2]) for c,x in data.items()}
        common=set.intersection(*(set(x.sp) for x in samples.values()))
        for c,x in samples.items():
            x=balance(x[x.sp.isin(common)])
            A,base,groups=design(x,grazing,wide,raw,other,count=name=='split_count',product=name=='moisture_spread')
            keys=list(A); values=np.column_stack(list(A.values()))
            blocks=np.stack([gram(x.iloc[i],values[i]) for i in x.groupby('block').indices.values()])
            M=sum(blocks); sites=x.drop_duplicates('j')
            supports.append([name,c,len(common),len(sites),len(x),len(blocks),int((sites.sdry>0).sum()),int((sites.split>0).sum()),float(sites[grazing+'n'].mean())])
            stages={'baseline':base,'vegetation':base+groups['vegetation'],'fragmentation':base+groups['fragmentation'],'grazing':base+groups['grazing'],'full':keys}
            if name=='primary':
                # Anonymous block-level Grams: no site IDs, coordinates, block IDs or per-site data.
                # Round stored values only by ordinary float64 serialization, upper triangle.
                i,j=np.triu_indices(len(keys)); buf=io.BytesIO()
                np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=keys.index('spread_overlap'),
                                    baseline=np.array([keys.index(k) for k in base]))
                encoded=base64.b64encode(buf.getvalue()).decode()
                for ix in range(0,len(encoded),50000):
                    (P/f'gram_{c}_{ix//50000:03}.b64').write_text(encoded[ix:ix+50000])
            for stage,cols in stages.items():
                idx=[keys.index(k) for k in cols]
                for deletion,N in enumerate([M]+[M-b for b in blocks]):
                    mat=N[np.ix_(idx,idx)]
                    xx,xy=moment(mat,cols.index('spread_overlap'))
                    rows.append([name,c,stage,deletion,xx,xy])
            if name=='primary':
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy(); sub=x[keep]; v=values[keep]
                    mat=sum(gram(sub.iloc[i],v[i]) for i in sub.groupby('block').indices.values())
                    xx,xy=moment(mat,keys.index('spread_overlap'))
                    omitted.append([c,sp,xx,xy])
            print(name,c,supports[-1],flush=True)
    pd.DataFrame(rows,columns='sample country stage deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
    pd.DataFrame(supports,columns='sample country species sites series blocks drying split mean_grazing_n'.split()).to_csv(P/'support.csv',index=False)
    pd.DataFrame(omitted,columns='country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
if __name__=='__main__': run(sys.argv[1:] or ['BE','UK'])
