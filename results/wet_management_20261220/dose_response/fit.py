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

data = {c:read(c) for c in ['BE','UK']}
# Full models compare water-change amounts, with common 29-species trait scaling.
# Binary-light and continuous-light specifications use identical samples/weights.
specs = [
    ('loss_area','sloss','area',False),
    ('dry_area','sdry','area',False),
    ('dry_area_given_loss','sdry','area',False),
    ('dry_area_F_spread','sdry','area',False),
    ('dry_area_raw_spread','sdry','area',False),
    ('loss_area_given_dry','sloss','area',False),
    ('loss_fraction','sloss','fraction',True),
    ('dry_fraction','sdry','fraction',True),
    ('loss_binary_wet','sloss','binary',True),
    ('dry_binary_wet','sdry','binary',True),
    ('near_loss_fraction','near_sloss','fraction',True),
    ('near_dry_fraction','near_sdry','fraction',True),
    ('small_loss_fraction','tloss','fraction',True),
    ('permanent_loss_fraction','ploss','fraction',True),
]
rows=[]; support=[]; omitted=[]
for spec,exposure,kind,wet_only in specs:
    initial = exposure.removesuffix('loss').removesuffix('dry')+'0'
    sample = {c:balance(x[x[initial]>0] if wet_only else x) for c,x in data.items()}
    common = set(sample['UK'].sp)&set(sample['BE'].sp)
    for country,x in sample.items():
        x = balance(x[x.sp.isin(common)])
        loss=x[exposure]
        assert (loss>=0).all() and (loss<=x[initial]+1e-8).all()
        e={'area':lambda:np.log1p(10*loss),
           'fraction':lambda:10*loss/x[initial],
           'binary':lambda:loss.gt(0).astype(float)}[kind]()
        sites=x.assign(exposed=loss.gt(0)).drop_duplicates('j')
        support.append([spec,country,len(common),len(sites),len(x),x.block.nunique(),
                        *[(sites.up.eq(i)&sites.exposed.eq(j)).sum() for i in [0,1] for j in [0,1]]])
        for light_type,light in [('binary',x.up),('continuous',x.light/10)]:
            A={'y':x.change}
            traits=T.copy()
            if spec.endswith('_raw_spread'):
                v=ROSTER.spread
                traits['spread']=(v-v.mean())/v.std(ddof=0)
            if spec.endswith('_F_spread'):
                v=T.F*T.spread
                traits['F_spread']=v-v.mean()
            for trait in traits.columns:
                z=x.sp.map(traits[trait])
                A[trait+'_light']=z*light
                A[trait+'_exposure']=z*e
                A[trait+'_overlap']=z*e*light
                for cov in dict.fromkeys([initial,'s0','p0']):
                    area=np.log1p(10*x[cov])
                    A[trait+'_'+cov]=z*area
                    A[trait+'_'+cov+'_light']=z*area*light
                # Permanent water loss is an independent control except when it is the endpoint.
                if exposure!='ploss':
                    p_loss=np.log1p(10*x.ploss)
                    A[trait+'_ploss']=z*p_loss
                    A[trait+'_ploss_light']=z*p_loss*light
                if spec.endswith('_given_loss') or spec.endswith('_given_dry'):
                    other='sloss' if spec.endswith('_given_loss') else 'sdry'
                    change=np.log1p(10*x[other])
                    A[trait+'_other']=z*change
                    A[trait+'_other_light']=z*change*light
                if trait in ['spread','F','F_spread']:
                    for cov in CONTROLS:
                        A[trait+'_'+cov]=z*x[cov]
            keys=list(A); values=np.column_stack(list(A.values()))
            blocks=[gram(x.iloc[i], values[i]) for i in x.groupby('block').indices.values()]
            M=sum(blocks)
            for deletion,N in enumerate([M]+[M-b for b in blocks]):
                for term in ['spread_overlap','F_overlap']:
                    xx,xy=moment(N,keys.index(term))
                    rows.append([spec,light_type,country,deletion,term,xx,xy])
            if spec in ['dry_area','dry_fraction','loss_area','loss_fraction','dry_area_given_loss']:
                for sp in sorted(common):
                    keep=x.sp.ne(sp).to_numpy()
                    sub=x.loc[keep]
                    # A site's weights within each remaining species-stratum do not change.
                    subvalues=values[keep]
                    matrix=sum(gram(sub.iloc[i],subvalues[i]) for i in sub.groupby('block').indices.values())
                    xx,xy=moment(matrix,keys.index('spread_overlap'))
                    omitted.append([spec,light_type,country,sp,xx,xy])
pd.DataFrame(rows,columns='sample light country deletion term xx xy'.split()).to_csv(P/'moments.csv',index=False)
pd.DataFrame(support,columns='sample country species sites series blocks dim0 dim1 up0 up1'.split()).to_csv(P/'support.csv',index=False)

pd.DataFrame(omitted,columns='sample light country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
