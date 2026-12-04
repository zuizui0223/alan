"""Temporal separation audit of the initial wet-community trait association.

Not a species-level candidate re-selection: the archived panel contains group
counts, not species-by-year detections. Original long-period site eligibility
remains inherited. No claim of a genuinely untouched validation sample.
"""
import numpy as np
import pandas as pd
from scipy.stats import t
from continuous_directional_fe import source, fit, CTRL, OUT
from wet_hydrology_trait import source as trait_source
from wet_landchange import source as land_source

def repeat(d):
    return d[d.groupby("site").site.transform("size").ge(2)].copy()

def assemble(L):
    p=source("unselected_annual_panel.csv.gz")
    h=source("complete_light_history.csv.gz").sort_values(["unit_id","y"])
    for k in ["dn","air","prate"]:
        h["past_"+k]=h.groupby("unit_id")[k].transform(lambda z:z.shift().rolling(L,min_periods=L).mean())
    p=p.merge(h[["unit_id","y","dn","past_dn","past_air","past_prate"]].rename(columns={"dn":"history_dn"}),
              on=["unit_id","y"],validate="m:1")
    assert p.dn.eq(p.history_dn).all()
    p["start"]=p.groupby("site").y.transform("min")
    for v,n,d in [("wet","hw","nw"),("other","hn","no_wet")]:
        p[v]=100*p[n]/(p[d]*p.visits)
    a=p[p.y-L>p.start].copy()
    b=p.copy();b.y-=L
    d=a.merge(b,on=["site","unit_id","block","y"],suffixes=("_pre","_post"),validate="1:1")
    for k in ["nw","no_wet"]:assert d[k+"_pre"].eq(d[k+"_post"]).all()
    e=pd.DataFrame(dict(site=d.site,unit_id=d.unit_id,block=d.block,pre=d.y,post=d.y+L,
         start=d.start_pre,dn0=d.past_dn_pre,dn1=d.past_dn_post,nw=d.nw_pre,
         age=np.log1p(d.y-d.start_pre),visit0=np.log(d.visits_pre),visit1=np.log(d.visits_post),
         pre_air=d.air_pre,post_air=d.air_post,pre_prate=d.prate_pre,post_prate=d.prate_post,
         pastair0=d.past_air_pre,pastair1=d.past_air_post,pastprate0=d.past_prate_pre,pastprate1=d.past_prate_post))
    for k in ["spring","summer","autumn"]:
        e[k+"0"]=d[k+"_pre"];e[k+"1"]=d[k+"_post"]
    for k in ["wet","other"]:e[k]=d[k+"_post"]-d[k+"_pre"]
    e["gap"]=e.wet-e.other
    e["delta"]=e.dn1-e.dn0;e["mag"]=e.delta.abs()/10;e["sgn"]=e.delta/10
    e["mid"]=(e.dn0+e.dn1)/20-4;e["log_nw"]=np.log(e.nw)
    e["epoch"]=np.select([e.post.le(2013),e.pre.sub(L).ge(2014)],["early","late"],default="cross")
    assert e.loc[e.epoch.eq("early"),"post"].le(2013).all()
    assert e.loc[e.epoch.eq("late"),"pre"].sub(L).ge(2014).all()
    r=trait_source("roster")[["site","unit_id","block","nw","start","moisture","veg_dominant","veg_dominant_n","veg_dominant_coverage"]]
    e=e.merge(r,on=["site","unit_id","block","nw","start"],validate="m:1")
    e=e[e.veg_dominant_n.ge(3)&e.veg_dominant_coverage.ge(.75)&e.veg_dominant.notna()].copy()
    e=e.rename(columns={"veg_dominant":"veg","veg_dominant_coverage":"veg_cov"})
    e["mod"]=(e.veg-1/11)/(2/13)
    w=land_source("water")
    w=w[w.status.eq("ok")][["unit_id","y","water_area","water_freq","valid"]].dropna()
    assert len(w)==20432 and not w.duplicated(["unit_id","y"]).any()
    for period,end in [("pre","0"),("post","1")]:
        e=e.merge(w.rename(columns={"y":period,"water_area":"area"+end,"water_freq":"freq"+end,"valid":"valid"+end}),
                  on=["unit_id",period],how="left",validate="m:1")
    for k in ["area","freq"]:
        e[k+"_change"]=e[k+"1"]-e[k+"0"]
        e[k+"_mid"]=(e[k+"1"]+e[k+"0"])/2
    e=e.merge(land_source("built")[["unit_id","block","built","built0"]],on=["unit_id","block"],how="left",validate="m:1")
    e["water"]=e[["area0","area1","freq0","freq1","built","built0"]].notna().all(axis=1)
    assert len(e)=={2:1828,3:1592,5:1197}[L] and e.water.all()
    return e

def estimate(d,L,scope,epoch):
    d=repeat(d)
    n=len(d);s=d.site.nunique();G=d.block.nunique()
    base=dict(L=L,scope=scope,epoch=epoch,n=n,sites=s,blocks=G)
    if n<60 or s<20 or G<5:return pd.DataFrame([dict(base,status="insufficient_sample")])
    controls=["mid"]+CTRL
    ctx=["log_nw","veg_cov","moisture"]
    if scope=="water":
        controls+=["area_change","area_mid","freq_change","freq_mid"]
        ctx+=["built","built0"]
    targets=[]
    for k in ["mag","sgn"]:
        controls.append(k)
        for c in ctx:
            name=k+"_x_"+c;d[name]=d[k]*d[c];controls.append(name)
        name=k+"_x_veg";d[name]=d[k]*d["mod"];targets.append(name)
    r=fit(d,"site",controls,targets,["gap","wet","other"],epoch)
    r=r[r.term.isin(targets)].copy()
    r["term"]=r.term.str.replace("_x_veg","",regex=False)
    r["L"]=L;r["scope"]=scope;r["epoch"]=epoch;r["status"]="estimated"
    r["support_gate"]=r.blocks.ge(10)&r.effective_blocks.ge(10)&r.sites.ge(20)
    return r

def run():
    out=[];contrasts=[]
    for L in [2,3,5]:
        e=assemble(L)
        for scope in ["all","water"]:
            z=e if scope=="all" else e[e.water]
            groups={k:z if k=="all" else z[z.epoch.eq(k)] for k in ["all","early","late","cross"]}
            fits={k:estimate(d,L,scope,k) for k,d in groups.items()}
            out.extend(fits.values())
            if L==5:continue
            def slope(f):
                if not f.status.eq("estimated").all():return None
                return f[(f.outcome=="gap")&(f.term=="mag")].estimate.item()
            a=slope(fits["early"]);b=slope(fits["late"])
            if a is None or b is None:continue
            e0=repeat(groups["early"]);e1=repeat(groups["late"])
            blocks=sorted(set(e0.block)|set(e1.block))
            loo=[]
            for block in blocks:
                u=slope(estimate(e0[e0.block.ne(block)],L,scope,"early"))
                v=slope(estimate(e1[e1.block.ne(block)],L,scope,"late"))
                if u is not None and v is not None:loo.append(v-u)
            if len(loo)==len(blocks):
                v=np.asarray(loo);G=len(v);se=np.sqrt((G-1)/G*np.sum((v-v.mean())**2))
                half=t.ppf(.975,G-1)*se
                contrasts.append(dict(L=L,scope=scope,early=a,late=b,difference=b-a,blocks=G,
                  successful_leave=G,jackknife_se=se,low=b-a-half,high=b-a+half))
    ans=pd.concat(out,ignore_index=True)
    old=pd.read_csv(OUT/"wet_epoch_results.csv")
    keys=["L","scope","epoch","status","outcome","term"]
    z=ans.merge(old,on=keys,validate="1:1",suffixes=("","_archive"))
    assert len(z)==len(ans)==len(old)
    for k in ["n","sites","blocks","estimate","se","effective_blocks","df"]:
        np.testing.assert_allclose(z[k],z[k+"_archive"],rtol=1e-6,atol=1e-6,equal_nan=True,err_msg=k)
    ans.to_csv(OUT/"wet_epoch_independent_replay.csv",index=False)
    co=pd.DataFrame(contrasts)
    saved=pd.read_csv(OUT/"wet_epoch_contrasts.csv")
    z=co.merge(saved,on=["L","scope"],validate="1:1",suffixes=("","_archive"))
    assert len(z)==4
    for k in ["early","late","difference","blocks","successful_leave","jackknife_se"]:
        np.testing.assert_allclose(z[k],z[k+"_archive"],atol=1e-6,rtol=1e-6)
    co.to_csv(OUT/"wet_epoch_independent_contrasts.csv",index=False)
    print("Epoch-specific archived coefficients and jackknife SEs reproduced")

if __name__=="__main__":run()
