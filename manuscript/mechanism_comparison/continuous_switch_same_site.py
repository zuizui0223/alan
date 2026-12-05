"""Independent replay of threshold-free five-year same-site reversals.

Uses two frozen, archived aggregate data tables. Source years, roster, satellite
product, and survey denominator are unchanged. No candidate label or new trait.
"""
from pathlib import Path
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t

OUT=Path(__file__).resolve().parent
REF="0b7eac0fefc1eb37af9a993b8426061a194b9df6"
FILES={"complete_light_history.csv.gz":"19b52d1b0c0fb3e912e89f5123daf28237b719fa",
       "unselected_annual_panel.csv.gz":"18254eb9c334de78c760bdbae46d61a222374863"}

def source(name):
    path=REF+":manuscript/mechanism_comparison/"+name
    assert subprocess.check_output(["git","rev-parse",path],cwd=OUT).decode().strip()==FILES[name]
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",path],cwd=OUT)),compression="gzip")

def events():
    h,p=[source(name) for name in FILES]
    assert len(h)==46112 and h.unit_id.nunique()==1441
    assert len(p)==11110 and p.site.nunique()==1443
    assert not h.duplicated(["unit_id","y"]).any()
    assert not p.duplicated(["site","y"]).any()
    assert h.groupby("unit_id").y.apply(lambda s:sorted(s)==list(range(1992,2024))).all()
    h=h.sort_values(["unit_id","y"])
    h["mean_dn"]=h.groupby("unit_id").dn.transform(lambda s:s.shift().rolling(5).mean())
    p=p.merge(h[["unit_id","y","mean_dn"]],on=["unit_id","y"],validate="m:1")
    assert p.visits.gt(0).all() and p.nw.gt(0).all() and p.no_wet.gt(0).all()
    p["start"]=p.groupby("site").y.transform("min")
    p["wet"]=100*p.hw/(p.nw*p.visits)
    p["other"]=100*p.hn/(p.no_wet*p.visits)
    a=p[p.y-5>p.start].copy()
    b=p.copy();b["y"]-=5
    d=a.merge(b,on=["site","unit_id","block","y"],suffixes=("_pre","_post"),validate="1:1")
    assert d.nw_pre.eq(d.nw_post).all() and d.no_wet_pre.eq(d.no_wet_post).all()
    e=pd.DataFrame(dict(site=d.site,unit_id=d.unit_id,block=d.block,pre=d.y,post=d.y+5,
       pre_dn=d.mean_dn_pre,post_dn=d.mean_dn_post,delta=d.mean_dn_post-d.mean_dn_pre,
       wet=d.wet_post-d.wet_pre,other=d.other_post-d.other_pre,pre_visits=d.visits_pre,post_visits=d.visits_post))
    e["gap"]=e.wet-e.other
    assert len(e)==1952 and e.site.nunique()==899
    for _,g in e.groupby(["block","pre"]):
        for i,r in g.iterrows():
            c=g[g.unit_id.ne(r.unit_id)&g.delta.abs().le(1+1e-9)&g.pre_dn.sub(r.pre_dn).abs().le(5+1e-9)]
            e.loc[i,"controls"]=len(c)
            for v in ["gap","wet","other"]:
                e.loc[i,"adjusted_"+v]=r[v]-c[v].mean()
    assert e.controls.gt(0).sum()==791
    return e

SPECS=[
 ("main",3,1,3,True,True),("shared_endpoint",3,1,3,False,True),
 ("broader_2DN",2,2,4,False,True),("main_raw",3,1,3,True,False),
 ("broader_raw",2,2,4,False,False),("strong_raw",5,2,4,False,False)]

def calculate(e):
    pairs=[];summary=[]
    for name,min_dn,delta_cal,ends,strict,controlled in SPECS:
        g=e[e.delta.abs().ge(min_dn-1e-9)&(e.controls.gt(0) if controlled else True)]
        candidates=[];both=0
        for site,x in g.groupby("site"):
            dim=x[x.delta.lt(0)];br=x[x.delta.gt(0)]
            both+=int(len(dim)>0 and len(br)>0)
            options=[]
            for a in dim.itertuples():
                for b in br.itertuples():
                    left=max(a.pre,b.pre);right=min(a.post,b.post)
                    if left<right or (strict and left==right):continue
                    dd=abs(-a.delta-b.delta);dl=abs(a.post_dn-b.pre_dn);dh=abs(a.pre_dn-b.post_dn)
                    if dd>delta_cal+1e-9 or dl>ends+1e-9 or dh>ends+1e-9:continue
                    cost=dd/delta_cal+dl/ends+dh/ends
                    options.append((cost,abs(a.pre-b.pre),a.pre,b.pre,a,b))
            if options:
                # Floating-point tie order in rolling means can differ at 1e-15.
                # Prefer exact arithmetic on DN fifths for independent stable ordering.
                options.sort(key=lambda z:(round(z[0],12),z[1],z[2],z[3]))
                candidates.append(options[0])
        candidates.sort(key=lambda z:(round(z[0],12),z[4].site))
        seen=set();pp=[]
        for cost,_,_,_,a,b in candidates:
            if a.unit_id in seen:continue
            seen.add(a.unit_id)
            key="adjusted_gap" if controlled else "gap"
            aa=getattr(a,key);bb=getattr(b,key)
            pp.append(dict(spec=name,site=a.site,unit_id=a.unit_id,block=a.block,
                dim_pre=a.pre,dim_post=a.post,bright_pre=b.pre,bright_post=b.post,
                dim_delta=a.delta,bright_delta=b.delta,dim_low=a.post_dn,bright_low=b.pre_dn,
                dim_high=a.pre_dn,bright_high=b.post_dn,dim_controls=a.controls,bright_controls=b.controls,
                dim_gap=aa,bright_gap=bb,reversal=aa-bb,asymmetry=aa+bb,cost=cost))
        pairs.extend(pp)
        row=dict(spec=name,events=len(g),sites=g.site.nunique(),sites_both_directions=both,
                 pairs=len(pp),blocks=0,dim_first=0)
        for v in ["dim_mean","bright_mean","reversal","reversal_low","reversal_high","asymmetry","asymmetry_low","asymmetry_high"]:row[v]=np.nan
        if pp:
            d=pd.DataFrame(pp);blocks=d.groupby("block")[["dim_gap","bright_gap","reversal","asymmetry"]].mean()
            row.update(blocks=len(blocks),dim_first=d.dim_pre.lt(d.bright_pre).sum(),
                       dim_mean=blocks.dim_gap.mean(),bright_mean=blocks.bright_gap.mean())
            for v in ["reversal","asymmetry"]:
                m=blocks[v].mean()
                half=t.ppf(.975,len(blocks)-1)*blocks[v].sem() if len(blocks)>1 else np.nan
                row.update({v:m,v+"_low":m-half,v+"_high":m+half})
        summary.append(row)
    return pd.DataFrame(summary),pd.DataFrame(pairs)

if __name__=="__main__":
    a,b=calculate(events())
    # Different rounding of tied match distances and exact t quantiles may
    # change tie selections or interval endpoints from the original JS replay.
    # Report all differences rather than silently overwriting the archived results.
    old=pd.read_csv(OUT/"continuous_switch_same_site_summary.csv")
    cols=["spec","events","sites","sites_both_directions","pairs","blocks"]
    pd.testing.assert_frame_equal(a[cols],old[cols],check_dtype=False)
    a.to_csv(OUT/"continuous_switch_same_site_independent_replay.csv",index=False)
    b.to_csv(OUT/"continuous_switch_same_site_independent_pairs.csv",index=False)
    print(a.to_string(index=False))
