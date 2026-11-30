#!/usr/bin/env python3
"""Independent Swiss daytime check and harmonized Tibetan three-order replay.
No pool across programmes, no inference of reproduction from guild structure.
The original selected Swiss DAT is not the whole community.
"""
import sys,io,json,hashlib,time,itertools
from pathlib import Path
import numpy as np
import pandas as pd
import requests,rdata
from scipy.stats import t
from scipy.special import gammaln
from scripts.acquisition.alan_lu2026_original_workbook_schema import source_open,sheet_data,ORIGINAL_WORKBOOK_SHA
from scripts.analysis.alan_lu2026_original_fullnetwork_sameflower_20261118 import parse_source,NETWORK_SHEET
from scripts.analysis.alan_lu2026_original_sameplant_guild_replacement import indexed_original,RAW_SHEET
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
G=['Coleoptera','Diptera','Hymenoptera']
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def log(k,v):print(k+'='+json.dumps(clean(v),separators=(',',':'),allow_nan=False),flush=True)
def retry(fn):
    for i in range(3):
        try:return fn()
        except Exception:
            if i==2:raise
            time.sleep(2**i)
def swiss():
    url='https://zenodo.org/records/4540407/files/data.Rdata?download=1'
    b=retry(lambda:requests.get(url,timeout=(15,45)))
    b.raise_for_status()
    assert hashlib.md5(b.content).hexdigest()=='f60b21d82c163cbb53520fda0bc61985'
    assert hashlib.sha256(b.content).hexdigest()=='fb72e4e8a238371acacfb83e950348d9765eb24f72923802084c8fe5cff7e4bf'
    p=OUT/'data.Rdata';p.write_bytes(b.content)
    d=rdata.read_rda(p)['DAT'];assert len(d)==1884
    log('GIAVI_SCHEMA',{'columns':list(d.columns),'n':len(d),'nonmissing':{k:int(d[k].notna().sum()) for k in d},'guilds':sorted(map(str,d.insect_group.unique()))})
    assert set(d.insect_group)==set(G) and set(d.treatment)=={'C','T'}
    for k in ['plant','site','repeate','treatment','insect_group']:d[k]=d[k].astype(str)
    assert d.dVis.notna().all() and d.dVis.ge(0).all()
    assert not d.duplicated(['site','repeate','treatment','plant','insect_group']).any()
    w=d.pivot(index=['plant','site','repeate','treatment'],columns='insect_group',values='dVis').reset_index()
    assert len(w)==628 and w[G].notna().all().all()
    w=w.rename(columns={'site':'block','repeate':'round','treatment':'arm'})
    w['arm']=w.arm.map({'C':'dark','T':'lit'});w['repeat']='all';w['phase']='day'
    return w
def lu():
    b,rc,m=retry(source_open);assert m['source_workbook_sha256']==ORIGINAL_WORKBOOK_SHA
    s=sheet_data(b);f,qa=parse_source(s[NETWORK_SHEET]);o,_=indexed_original(s[RAW_SHEET])
    return {'Lu_full':pd.DataFrame(f),'Lu_focal':pd.DataFrame(o)}
def H(p):return float(-sum(x*np.log(x) for x in p if x>0))
def metric(v,m=None):
    n=float(v.sum())
    if n<=0:return None
    p=v/n
    r={'hill2':float(1/(p@p)),'H':H(p),'top':float(p.max()),'visits':n}
    # Expected richness at a fixed integer count, only for actual integer counts.
    if m is not None and n>=m and np.equal(v,np.floor(v)).all():
        def lc(x,y):return -np.inf if x<y else gammaln(x+1)-gammaln(y+1)-gammaln(x-y+1)
        r['rare']=float(sum(1-np.exp(lc(n-x,m)-lc(n,m)) for x in v if x>0))
    return r
def inf(a,expected):
    a={k:float(v) for k,v in a.items() if v is not None and np.isfinite(v)}
    z=np.array(list(a.values()));n=len(z)
    out={'n_blocks':n,'mean':float(z.mean()) if n else None,'positive':int((z>1e-10).sum()),'negative':int((z<-1e-10).sum()),'block_values':a}
    if n!=expected:return dict(out,status='incomplete_blocks')
    mu=z.mean();h=t.ppf(.975,n-1)*z.std(ddof=1)/np.sqrt(n)
    null=np.array([np.mean(z*np.asarray(s)) for s in itertools.product([-1,1],repeat=n)])
    return dict(out,status='complete_reference',ci=[float(mu-h),float(mu+h)],signflip_reference_p=float(np.mean(abs(null)>=abs(mu)-1e-12)),
        leave_one_range=[float(min(np.delete(z,i).mean() for i in range(n))),float(max(np.delete(z,i).mean() for i in range(n)))])
def paired(d,mode,gs):
    keys=['plant','phase','block','round','repeat']
    n=d.groupby(keys+['arm']).size().rename('n').reset_index()
    dup=n[n.n>1]
    if mode=='unique_keys':
        d=d.merge(dup[keys].drop_duplicates().assign(bad=True),on=keys,how='left');d=d[d.bad.isna()].drop(columns='bad')
    groupkeys=keys if mode!='any_round' else keys[:3]
    a=d.groupby(groupkeys+['arm'])[gs].sum().unstack('arm').dropna()
    L=a.xs('lit',axis=1,level='arm')[gs].groupby(level=keys[:3]).sum()
    D=a.xs('dark',axis=1,level='arm')[gs].groupby(level=keys[:3]).sum()
    assert L.index.equals(D.index)
    nn=a.groupby(level=keys[:3]).size()
    p=[{'plant':k[0],'phase':k[1],'block':k[2],'L':L.loc[k].to_numpy(float),'D':D.loc[k].to_numpy(float),'keys':int(nn.loc[k])} for k in L.index]
    return p,{'paired_round_keys':len(a),'paired_plant_block_diel':len(p),'duplicate_arm_keys':len(dup),'rows_in_duplicate_keys':int(dup.n.sum())}
def decomp(L,D):
    vl=L.sum(1);vd=D.sum(1);wl=vl/vl.sum();wd=vd/vd.sum();pl=L/vl[:,None];pd=D/vd[:,None]
    hl=np.array([H(p) for p in pl]);hd=np.array([H(p) for p in pd])
    g=H(wl@pl)-H(wd@pd)
    w=float(((wl+wd)/2)@(hl-hd));r=float((wl-wd)@((hl+hd)/2))
    between=float(g-(wl@hl-wd@hd))
    assert abs(g-w-r-between)<1e-10
    return {'gammaH':g,'withinH':w,'plantweightsH':r,'betweenH':between,
            'equalplantH':float((hl-hd).mean())}
def summary(d,gs,mode,minimum,common=False,block_subset=None):
    d=d.copy()
    if block_subset is not None:d=d[d.block.isin(block_subset)]
    blocks=sorted(d.block.unique());expected=len(blocks)
    pairs,qa=paired(d,mode,gs)
    elig=[r for r in pairs if min(r['L'].sum(),r['D'].sum())>=minimum]
    if common:
        s={}
        for r in elig:s.setdefault((r['plant'],r['block']),set()).add(r['phase'])
        elig=[r for r in elig if s[(r['plant'],r['block'])]=={'day','night'}]
    res={};rows={}
    for ph in sorted(d.phase.unique()):
        a=[r for r in pairs if r['phase']==ph];e=[r for r in elig if r['phase']==ph]
        bs={};cells=[]
        for b in blocks:
            z=[r for r in e if r['block']==b];allz=[r for r in a if r['block']==b]
            rec={'n':len(z),'all_n':len(allz)}
            if allz:
                rec['count_diff_per_matched_key']=float(sum((r['L']-r['D']).sum() for r in allz)/sum(r['keys'] for r in allz))
                l=np.sum([r['L'] for r in allz],axis=0);u=np.sum([r['D'] for r in allz],axis=0)
                if min(l.sum(),u.sum())>0:rec['pooled_hill2_diff']=metric(l)['hill2']-metric(u)['hill2']
            if z:
                L=np.array([r['L'] for r in z]);D=np.array([r['D'] for r in z]);rec.update(decomp(L,D))
                dd=[]
                for r in z:
                    x=metric(r['L'],minimum);y=metric(r['D'],minimum)
                    rr={k:x[k]-y[k] for k in ['hill2','H','top','visits']}
                    if 'rare' in x and 'rare' in y:rr['rare']=x['rare']-y['rare']
                    dd.append(rr)
                    cells.append({'plant':r['plant'],'block':b,'L':r['L'].tolist(),'D':r['D'].tolist(),**rr})
                for k in ['hill2','H','top','visits','rare']:
                    v=[r[k] for r in dd if k in r]
                    if v:rec['within_'+k]=float(np.mean(v))
            bs[b]=rec
        fields=['count_diff_per_matched_key','pooled_hill2_diff','gammaH','withinH','plantweightsH','betweenH','equalplantH','within_hill2','within_H','within_top','within_visits','within_rare']
        res[ph]={'support':{'all_cells':len(a),'both_positive':sum(min(r['L'].sum(),r['D'].sum())>0 for r in a),'conditional_cells':len(e),'plants':len({r['plant'] for r in e}),'blocks':len({r['block'] for r in e}),
                    'bothzero':sum(r['L'].sum()==r['D'].sum()==0 for r in a),'lit_only_positive':sum(r['L'].sum()>0 and r['D'].sum()==0 for r in a),'dark_only_positive':sum(r['D'].sum()>0 and r['L'].sum()==0 for r in a)},
                 'effects':{k:inf({b:v.get(k) for b,v in bs.items()},expected) for k in fields},
                 'directions':{'higher_hill2_fewer_visits':sum(r['hill2']>1e-10 and r['visits']<0 for r in cells),
                               'higher_hill2':sum(r['hill2']>1e-10 for r in cells),'fewer_visits':sum(r['visits']<0 for r in cells)}}
        rows[ph]={'blocks':bs,'cells':cells}
    return {'qa':qa,'expected_blocks':expected,'phases':res,'detail':rows}
def main():
    source={'Giavi':swiss(),**lu()};results={}
    for study,d in source.items():
        for mode in ['matched_round','unique_keys','any_round']:
            for n in [1,5,10,20]:
                for common in ([False,True] if study!='Giavi' else [False]):
                    k=f'{study}_{mode}_min{n}_common{int(common)}'
                    z=summary(d,G,mode,n,common);results[k]=z
                    if mode=='matched_round' or (n in [1,5] and not common):
                        log('COMMON_'+k,{k:v for k,v in z.items() if k!='detail'})
    # Swiss focal C. oleraceum on three co-located 2016 pairs, not same
    # individuals as reproductive experiment. Keep all visits incl zeros.
    s=source['Giavi'];focus=s[s.plant.eq('Cirsium_oleraceum') & s.block.isin(['1','2','4'])]
    z=summary(focus,G,'matched_round',1,False)
    results['Giavi_Cirsium_co_located']=z
    log('COMMON_Giavi_Cirsium_co_located',{k:v for k,v in z.items() if k!='detail'})
    out={'source':'Giavi DAT SHA256 fb72e4e8a238371acacfb83e950348d9765eb24f72923802084c8fe5cff7e4bf; Lu workbook original SHA '+ORIGINAL_WORKBOOK_SHA,
         'scope':'Hymenoptera/Diptera/Coleoptera only. Same plant labels within source, not same plant species across continents. No flowering availability adjustment, no function. Conditional both positive in observed records; overlapping sensitivities. Swiss daytime only, separate physical programme from Lu; Knop/Kuechler overlap retained.',
         'results':results}
    (OUT/'results.json').write_text(json.dumps(clean(out),indent=2,allow_nan=False))
    log('COMMON_DONE',{'n_specs':len(results)})
if __name__=='__main__':main()
