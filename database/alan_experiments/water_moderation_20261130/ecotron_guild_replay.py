#!/usr/bin/env python3
"""Guild specificity and temporal contrasts in the same Ecotron programme."""
import itertools,json,sys,re
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import requests
from scipy.stats import t
from ecotron_phase_replay import source
COLS=['PF_g','nonplant','n.g','BF_g','HF_g','OM_PR_g','h2of','plant.biomass']
def get_metadata():
    out={}
    try:
        r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/MED/37899014/fullTextXML',timeout=20)
        if r.status_code!=200:r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10613544/fullTextXML',timeout=20)
        r.raise_for_status();root=ET.fromstring(r.content)
        paras=[' '.join(''.join(p.itertext()).split()) for p in root.findall('.//body//p')]
        out['method_water']=[p[:1800] for p in paras if re.search(r'water content|water holding|soil moisture',p,re.I)][:8]
    except Exception as e:out['xml_error']=repr(e)
    try:
        r=requests.get('https://api.figshare.com/v2/collections/6858054/articles',timeout=20);r.raise_for_status()
        out['supplement_items']=[{k:a.get(k) for k in ['id','title','doi','url_public_html']} for a in r.json()]
    except Exception as e:out['collection_error']=repr(e)
    return out
def estimate(A,B,weights,ratio=True):
    A=np.asarray(A,float);B=np.asarray(B,float);w=np.asarray(weights,float)
    ma=A.mean(0);mb=B.mean(0)
    if ratio:
        if (ma<=0).any() or (mb<=0).any():return None
        b=float(w@np.log(ma/mb));sa=A@(w/ma);sb=B@(w/mb)
    else:
        b=float(w@(ma-mb));sa=A@w;sb=B@w
    se=float(np.sqrt(sa.var(ddof=1)/len(A)+sb.var(ddof=1)/len(B)))
    h=float(t.ppf(.975,min(len(A),len(B))-1)*se)
    return {'log_or_difference':b,'se':se,'estimate':float(np.exp(b)) if ratio else b,'ci':np.exp([b-h,b+h]).tolist() if ratio else [b-h,b+h],'mean_high':ma.tolist(),'mean_low':mb.tolist()}
def contrast(d,cols,w,ratio=True):
    z=d[['EcoUnit','Light.type']+cols].dropna()
    assert z.EcoUnit.is_unique
    a=z[z['Light.type']=='high'][cols].to_numpy();b=z[z['Light.type']=='low'][cols].to_numpy()
    e=estimate(a,b,w,ratio)
    if not e:return None
    V=np.vstack([a,b]);n=len(a);o=e['log_or_difference'];ps=[]
    for ix in itertools.combinations(range(len(V)),n):
        m=np.zeros(len(V),bool);m[list(ix)]=True
        u=estimate(V[m],V[~m],w,ratio)
        if u:ps.append(u['log_or_difference'])
    e['exchange_p']=float(np.mean(np.abs(ps)>=abs(o)-1e-12))
    e['assignments']=len(ps);e['n']=[len(a),len(b)]
    loo=[]
    for i in range(len(a)):
        for j in range(len(b)):
            q=estimate(np.delete(a,i,0),np.delete(b,j,0),w,ratio)
            if q:loo.append(q['estimate'])
    e['leave_one_each_range']=[min(loo),max(loo)] if loo else None
    return e
def main():
    d=source();meta=get_metadata()
    # Verify feeding-guild decomposition; total may include unclassified or rounding residuals.
    d['nonplant']=d['n.g']-d.PF_g
    assert d.nonplant.ge(-1e-10).all()
    residual=d['n.g']-d[['PF_g','BF_g','HF_g','OM_PR_g']].sum(axis=1)
    d['pf_share']=100*d.PF_g/d['n.g']
    d['pf_plus_bf']=d.PF_g+d.BF_g
    ans={'metadata':meta,'guild_sum_check':{'max_abs_residual':float(residual.abs().max()),'max_relative_residual':float((residual.abs()/d['n.g']).max())},'phase':{},'phase2_vs_phase3':{},'phase2_intensity':{}}
    for ph,g in d.groupby('PhaseNr'):
        v={}
        for col in ['n.g','PF_g','nonplant','BF_g','HF_g','OM_PR_g']:
            v[col]=contrast(g,[col],[1])
        for c in ['nonplant','BF_g','HF_g','OM_PR_g']:
            v['plant_vs_'+c]=contrast(g,['PF_g',c],[1,-1])
        v['plant_share_pp']=contrast(g,['pf_share'],[1],False)
        ans['phase'][ph]=v
    # Same chamber vectors for both phases, including covariance of the composition response.
    a=d[d.PhaseNr.eq('Phase 2')].merge(d[d.PhaseNr.eq('Phase 3')],on=['EcoUnit','Light.type'],suffixes=('_2','_3'),validate='1:1')
    for c in ['nonplant','BF_g','HF_g','OM_PR_g','plant.biomass']:
        ans['phase2_vs_phase3']['plant_vs_'+c]=contrast(a,['PF_g_2',c+'_2','PF_g_3',c+'_3'],[1,-1,-1,1])
    # Continuous light gradient descriptive; no replication of intermediate doses implied.
    g=d[d.PhaseNr.eq('Phase 2')].copy()
    g['loglight']=np.log10(g.Lux+0.01)
    for col in ['PF_g','nonplant','pf_share','plant.biomass','h2of']:
        x=g.loglight.to_numpy();y=g[col].to_numpy(float)
        def slope(x,y):return float((x-x.mean())@(y-y.mean())/np.sum((x-x.mean())**2))
        ans['phase2_intensity'][col]={'slope_per_log10_lux_plus_0.01':slope(x,y),'omit_one_range':[min(slope(np.delete(x,i),np.delete(y,i)) for i in range(len(x))),max(slope(np.delete(x,i),np.delete(y,i)) for i in range(len(x)))]}
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(ans,indent=2,allow_nan=False))
    print('GUILD_META='+json.dumps(meta,separators=(',',':')),flush=True)
    for k,v in ans.items():
        if k!='metadata':print('GUILD_'+k.upper()+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
