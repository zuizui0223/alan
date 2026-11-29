#!/usr/bin/env python3
"""Candidate-blind species-level analysis. Not a same-site test or independent validation."""
import csv, gzip, hashlib, json, math, statistics as st, sys
from collections import defaultdict
from pathlib import Path
from urllib.request import urlopen, Request

REF='6a9a484422eb6ee8e8fd739e6652dda9a371040f'
FILES={
 'traits':('results/all_species_forest/decline_traits/moisture_evidence.csv.gz','72ee46c92794d4bb70069b043e0afd3f349c09d4',59230),
 'rf':('results/all_species_forest/all_species.csv.gz','65000990592fe1536021a4bdf19955f7b023480e',2572214),
 'year':('results/global_gbif_annual/year_span20.csv.gz','9ec7170684c97b1717b81340ab3da756d26c138f',1913791),
 'month':('results/global_gbif_annual/screen_span20.csv.gz','984f66e99da4e8a2b12ef460fb4bdf1ecf7b8fef',1872019),
 'long':('results/global_gbif_annual/long_term_screen.csv.gz','6c4127545f40bb17dc0982f330660bb2bc92a920',2113242)
}
def read(key,cache):
    path,sha,n=FILES[key]; dest=cache/(key+'.csv.gz')
    if not dest.exists():
        url='https://raw.githubusercontent.com/zuizui0223/alan/'+REF+'/'+path
        with urlopen(Request(url,headers={'User-Agent':'ALAN-frozen-source-replay'}),timeout=45) as r: b=r.read(n+1)
        if len(b)!=n: raise ValueError('wrong length '+key)
        dest.write_bytes(b)
    b=dest.read_bytes()
    if len(b)!=n or hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()!=sha: raise ValueError('blob mismatch '+key)
    with gzip.open(dest,'rt',encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    if len({r['sp'] for r in rows})!=len(rows):raise ValueError('duplicate species '+key)
    return rows
def number(x):
    try:
        v=float(x)
        return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def mean(x):return st.fmean(x)
def tcrit(n):
    z=1.95996398454
    return z+(z**3+z)/(4*n)+(5*z**5+16*z**3+3*z)/(96*n*n)+(3*z**7+19*z**5+17*z**3-15*z)/(384*n**3)
def quantile(x,p):
    s=sorted(x); k=(len(s)-1)*p; i=int(k); return s[i]+(k-i)*(s[min(i+1,len(s)-1)]-s[i])
def compare(rows,refmax=7,mode='strata',transform='raw'):
    z=[dict(r) for r in rows if r['f']>7 or r['f']<=refmax]
    if not z:return None
    if transform=='winsor':
        lo,hi=quantile([r['y'] for r in z],.025),quantile([r['y'] for r in z],.975)
        for r in z:r['y']=max(lo,min(hi,r['y']))
    elif transform=='negative':
        for r in z:r['y']=float(r['y']<0)
    groups=defaultdict(list)
    for r in z:
        if not r['region'] or (mode=='strata' and (not r['island'] or not r['band'])):continue
        key=(r['region'],r['island'],r['band']) if mode=='strata' else (r['region'],)
        groups[key].append(r)
    parts=[]
    for key,g in groups.items():
        a=[r['y'] for r in g if r['f']>7];b=[r['y'] for r in g if r['f']<=refmax]
        if not a or not b:continue
        fm=mean([r['f'] for r in g]);ym=mean([r['y'] for r in g])
        parts.append(dict(region=key[0],n=len(a),m=len(b),w=sum(a),r=len(a)*mean(b),
            cross=sum((r['f']-fm)*(r['y']-ym) for r in g),ss=sum((r['f']-fm)**2 for r in g)))
    def aggregate(p):
        n=sum(r['n'] for r in p);s=sum(r['ss'] for r in p)
        if not n or not s:return None
        a=sum(r['w'] for r in p)/n;b=sum(r['r'] for r in p)/n
        return {'wet_mean':a,'reference_mean_standardized':b,'difference':a-b,
                'within_stratum_beta_per_F':sum(r['cross'] for r in p)/s,'wet_n':n,'reference_n':sum(r['m'] for r in p),'strata':len(p)}
    fit=aggregate(parts)
    if fit is None:return None
    regions=sorted({p['region'] for p in parts})
    leave=[aggregate([p for p in parts if p['region']!=region]) for region in regions]
    fit['regions']=len(regions)
    for k in ['difference','within_stratum_beta_per_F']:
        a=[v[k] for v in leave if v is not None]
        if len(a)==len(regions) and len(a)>=5:
            center=mean(a);se=math.sqrt((len(a)-1)/len(a)*sum((x-center)**2 for x in a))
            h=tcrit(len(a)-1)*se
            fit[k+'_region_jackknife_reference_interval']=[fit[k]-h,fit[k]+h]
            fit[k+'_omit_one_region_range']=[min(a),max(a)]
    return fit
def analyze(rows):
    return {f'Fle{r}_{m}_{tr}':compare(rows,r,m,tr) for r in (7,5) for m in ('strata','region') for tr in ('raw','winsor','negative')}
def selftest():
    rows=[]
    for g in range(8):
        for f in (3,5,8,9):rows.append({'f':f,'y':-2*f+g,'region':str(g),'island':'0','band':'1'})
    s=compare(rows)
    assert abs(s['within_stratum_beta_per_F']+2)<1e-9 and abs(s['difference']+9)<1e-9 and s['wet_n']==16 and s['reference_n']==16
    assert compare(rows,5)['wet_n']==16
def main():
    selftest()
    cache=Path(sys.argv[1]);cache.mkdir(parents=True,exist_ok=True)
    out=Path(sys.argv[2]);out.parent.mkdir(parents=True,exist_ok=True)
    t=read('traits',cache)
    assert len(t)==3901
    tr={r['sp']:{'f':number(r['indicator']),'region':r['site_region'],'island':r['island_band'],'band':r['site_band']} for r in t if number(r['indicator']) is not None}
    assert len(tr)==1928 and sum(r['f']>7 for r in tr.values())==363
    rf=read('rf',cache); assert len(rf)==148786 and sum(r['status']=='evaluated' for r in rf)==3901
    assert {r['sp'] for r in rf if r['status']=='evaluated'}=={r['sp'] for r in t}
    outcome={}
    def collect(rows,col,status,scale=1):
        result={}
        for r in rows:
            if r['sp'] not in tr or (status is not None and r['status']!=status):continue
            v=number(r.get(col))
            if v is not None:result[r['sp']]=dict(tr[r['sp']],y=v*scale)
        return result
    outcome['rf_light_response_per10']=collect(rf,'light_response','evaluated',10)
    outcome['rf_observed_at_brightening']=collect(rf,'observed_at_brightening','evaluated')
    for key in ('year','month','long'):
        tab=read(key,cache);assert len(tab)==148786
        # Slope field and status must be exactly the original output, not inferred from significance.
        assert 'slope' in tab[0] and (key=='long' or 'status' in tab[0]), (key, list(tab[0]))
        if key=='long':
            assert sum(number(r['slope']) is not None for r in tab)==427
        outcome[key+'_slope']=collect(tab,'slope',None if key=='long' else 'estimated')
    results={}
    for k,rows in outcome.items():
        results[k]={'finite_n':len(rows),'finite_wet_n':sum(r['f']>7 for r in rows.values()),'contrasts':analyze(list(rows.values()))}
    for a,b in [('rf_light_response_per10','year_slope'),('year_slope','month_slope'),('rf_light_response_per10','long_slope')]:
        ids=set(outcome[a])&set(outcome[b])
        results['common_'+a+'__'+b]={'n':len(ids),'wet_n':sum(tr[i]['f']>7 for i in ids),
            a:analyze([outcome[a][i] for i in sorted(ids)]),b:analyze([outcome[b][i] for i in sorted(ids)])}
    output={'source_commit':REF,'source_manifest':FILES,'known_trait_roster':1928,'wet_roster':363,
            'candidate_labels_used':False,'same_site_analysis':False,'independent_temporal_validation':False,
            'results':results}
    out.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    # Keep key results directly recoverable from job logs.
    compact={k:{'n':v['finite_n'],'wet_n':v['finite_wet_n'],'primary':v['contrasts']['Fle7_strata_raw'],
                   'dry':v['contrasts']['Fle5_strata_raw'],'winsor':v['contrasts']['Fle7_strata_winsor'],
                   'negative':v['contrasts']['Fle7_strata_negative']} for k,v in results.items() if 'finite_n' in v}
    print('ALAN_CANDIDATE_FREE_RESULT='+json.dumps(compact,separators=(',',':'),allow_nan=False),flush=True)
    # Distinguish outcome mismatch from differing species support. All contrasts retain original strata.
    common_diag={}
    obs=outcome['rf_observed_at_brightening']
    for name in ('rf_light_response_per10','year_slope','month_slope','long_slope'):
        other=outcome[name];ids=sorted(set(obs)&set(other))
        if not ids:continue
        a=[obs[i] for i in ids]; b=[other[i] for i in ids]
        pairs=[(obs[i]['y'],other[i]['y']) for i in ids]
        am=mean([p[0] for p in pairs]);bm=mean([p[1] for p in pairs])
        den=math.sqrt(sum((p[0]-am)**2 for p in pairs)*sum((p[1]-bm)**2 for p in pairs))
        common_diag[name]={'n':len(ids),'wet_n':sum(tr[i]['f']>7 for i in ids),
             'observed':compare(a),'modeled':compare(b),'modeled_winsor':compare(b,transform='winsor'),
             'pearson':sum((p[0]-am)*(p[1]-bm) for p in pairs)/den if den else None,
             'strict_same_sign':sum(x*y>0 for x,y in pairs)/len(pairs)}
    rf_by={r['sp']:r for r in rf if r['sp'] in tr}
    extreme=[]
    for i,v in sorted(outcome['rf_light_response_per10'].items(),key=lambda x:abs(x[1]['y']),reverse=True)[:10]:
        extreme.append({'sp':i,'species':rf_by[i]['species'],'f':v['f'],'region':v['region'],
            'response_per10':v['y'],'observed':number(rf_by[i]['observed_at_brightening']),
            'sites':number(rf_by[i]['sites']),'blocks':number(rf_by[i]['blocks']),
            'skill':number(rf_by[i]['skill'])})
    # Outcomes are examined on common finite species; do not use response direction or candidate labels as selection.
    zz=outcome['rf_light_response_per10'];vv=[x['y'] for x in zz.values()]
    diagnostics={'common_observed_and_modeled':common_diag,
       'extreme_rf_responses':extreme,'rf_quantiles':{str(p):quantile(vv,p) for p in (0,.01,.025,.25,.5,.75,.975,.99,1)}}
    output['diagnostics']=diagnostics
    out.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    print('ALAN_COMMON_DIAGNOSTICS='+json.dumps(diagnostics,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
