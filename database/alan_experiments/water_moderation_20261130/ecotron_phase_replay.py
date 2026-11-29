#!/usr/bin/env python3
"""Revisit the original Cesarz et al. Ecotron unit-by-phase table.
Light treatment is not a water manipulation. The water variable is a post-treatment response.
No causal mediation estimate or new independent study count.
"""
import hashlib,io,itertools,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.stats import t
URL='https://ndownloader.figshare.com/files/42504285'
SHA='6fb6269122e721316e7e67c0c7f61dd6a606b3a8b946f33c727d48a471a0f18c'
def source():
    for i in range(3):
        try:
            r=requests.get(URL,timeout=(15,60));r.raise_for_status();b=r.content
            assert hashlib.sha256(b).hexdigest()==SHA
            break
        except Exception:
            if i==2:raise
            time.sleep(2**i)
    d=pd.read_csv(io.BytesIO(b))
    print('ECOTRON_SCHEMA='+json.dumps({'columns':d.columns.tolist(),'n':len(d),'nonmissing':{k:int(d[k].notna().sum()) for k in d}}),flush=True)
    assert len(d)==36 and d.EcoUnit.nunique()==12 and not d.duplicated(['EcoUnit','PhaseNr']).any()
    assert d.groupby('EcoUnit')['Light.type'].nunique().eq(1).all()
    assert d.groupby('EcoUnit').Lux.nunique().eq(1).all()
    assert set(d['Light.type'])=={'low','high'} and set(d.PhaseNr)=={'Phase 1','Phase 2','Phase 3'}
    return d
def ci_rr(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if not (a.mean()>0 and b.mean()>0):return None
    z=np.log(a.mean()/b.mean());se=np.sqrt(a.var(ddof=1)/len(a)/a.mean()**2+b.var(ddof=1)/len(b)/b.mean()**2)
    h=t.ppf(.975,min(len(a),len(b))-1)*se
    return {'means':[float(a.mean()),float(b.mean())],'rr':float(np.exp(z)),'ci':np.exp([z-h,z+h]).tolist()}
def stats(d,col):
    a=d.pivot(index='EcoUnit',columns='PhaseNr',values=col).reindex(columns=['Phase 1','Phase 2','Phase 3'])
    lab=d.groupby('EcoUnit')['Light.type'].first().reindex(a.index)
    # Phase-specific contrasts use all nonmissing units; within-unit phase contrasts use complete trajectories.
    phases={}
    for ph in a:
        x=a.loc[lab.eq('high'),ph].dropna();y=a.loc[lab.eq('low'),ph].dropna()
        if min(len(x),len(y))>=3:
            phases[ph]={'n':[len(x),len(y)],'effect':ci_rr(x,y),'difference':float(x.mean()-y.mean())}
    traj=a.dropna(subset=['Phase 2','Phase 3']);lab=lab.reindex(traj.index)
    A=traj.loc[lab.eq('high')].to_numpy();B=traj.loc[lab.eq('low')].to_numpy()
    ans={'phase':phases,'complete_phase2_phase3_pairs':[len(A),len(B)],'phase2_vs_phase3':None}
    if min(len(A),len(B))<3:return ans
    # Ratio of high/low means in phase 2 vs phase 3, retaining paired chamber covariance.
    def effect(a,b):
        am=a.mean(0);bm=b.mean(0)
        if np.any(am[1:]<=0) or np.any(bm[1:]<=0):return None
        return float(np.log(am[1]/bm[1])-np.log(am[2]/bm[2]))
    z=effect(A,B)
    if z is None:return ans
    am=A.mean(0);bm=B.mean(0)
    va=(A[:,1]/am[1]-A[:,2]/am[2]).var(ddof=1)/len(A)
    vb=(B[:,1]/bm[1]-B[:,2]/bm[2]).var(ddof=1)/len(B)
    h=t.ppf(.975,min(len(A),len(B))-1)*np.sqrt(va+vb)
    v=np.vstack([A,B]);n=len(A);perms=[]
    for idx in itertools.combinations(range(len(v)),n):
        mask=np.zeros(len(v),bool);mask[list(idx)]=True
        e=effect(v[mask],v[~mask])
        if e is not None:perms.append(e)
    # This is only a label-exchange sensitivity, not proof of original randomization.
    ans['phase2_vs_phase3']={'rrr':float(np.exp(z)),'ci':np.exp([z-h,z+h]).tolist(),
        'permutation_two_sided':float(np.mean(np.abs(perms)>=abs(z)-1e-12)) if perms else None,'permutations':len(perms)}
    return ans
def main():
    d=source()
    # Only unambiguous, explicitly named moisture fields. Do not substitute water proxies.
    candidates=[k for k in d if k.lower().replace('_','').replace('.','').replace(' ','') in {'swc','soilwatercontent','watercontent','soilmoisture','soilwater','swcpercent','swcperc'}]
    endpoints={'plant_biomass':'plant.biomass','plant_feeding_nematodes':'PF_g','basal_respiration':'bas','microbial_biomass':'cmic'}
    if len(candidates)==1:endpoints['soil_water_content']=candidates[0]
    if 'h2of' in d:endpoints['h2of_source_field_unconfirmed_water_label']='h2of'
    # Ratio of separate endpoint mean responses, not an individual feeding rate.
    result={'source':URL,'sha256':SHA,'water_candidates':candidates,'columns':d.columns.tolist(),'endpoints':{},'relative_feeders_to_biomass':{}}
    for k,c in endpoints.items():
        d[c]=pd.to_numeric(d[c],errors='coerce')
        result['endpoints'][k]=stats(d,c)
    for ph,g in d.groupby('PhaseNr'):
        a=g[g['Light.type'].eq('high')][['PF_g','plant.biomass']].dropna().to_numpy(float)
        b=g[g['Light.type'].eq('low')][['PF_g','plant.biomass']].dropna().to_numpy(float)
        if min(len(a),len(b))<3 or np.any(a.mean(0)<=0) or np.any(b.mean(0)<=0):continue
        am=a.mean(0);bm=b.mean(0)
        z=np.log(am[0]/bm[0])-np.log(am[1]/bm[1])
        se=np.sqrt((a[:,0]/am[0]-a[:,1]/am[1]).var(ddof=1)/len(a)+(b[:,0]/bm[0]-b[:,1]/bm[1]).var(ddof=1)/len(b))
        h=t.ppf(.975,min(len(a),len(b))-1)*se
        result['relative_feeders_to_biomass'][ph]={'n':[len(a),len(b)],'rrr':float(np.exp(z)),'ci':np.exp([z-h,z+h]).tolist()}
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('ECOTRON_RESULT='+json.dumps(result,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
