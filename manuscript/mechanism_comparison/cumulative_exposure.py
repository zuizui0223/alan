"""Within-series plant contrasts after uninterrupted 5- and 10-year light histories."""
import numpy as np
import pandas as pd
from scipy.stats import t
from compare import OUT

CONTROLS = ["log_visits","spring","summer","autumn","air","prate","past_air","past_prate","log_age"]


def data():
    annual=pd.read_csv(OUT/"complete_light_history.csv.gz").sort_values(["unit_id","y"])
    assert annual.groupby("unit_id").y.apply(lambda x: list(x)==list(range(1992,2024))).all()
    threshold=annual[annual.y<1999].groupby("unit_id").dn.mean().quantile(.75)
    p=pd.read_csv(OUT/"unselected_annual_panel.csv.gz").merge(
        pd.read_csv(OUT/"unselected_shore.csv.gz")[["unit_id","distance_m"]],on="unit_id",validate="m:1")
    p["start"]=p.groupby("site").y.transform("min")
    p["gap"]=100*(p.hw/p.nw-p.hn/p.no_wet)/p.visits
    p["log_visits"]=np.log(p.visits)
    p["log_age"]=np.log1p(p.y-p.start)
    frames={}
    for n in (10,5):
        g=annual.groupby("unit_id")
        history=annual[["unit_id","y"]].copy()
        for v,col in [("dn","mean_dn"),("air","past_air"),("prate","past_prate")]:
            history[col]=g[v].transform(lambda s:s.shift().rolling(n,min_periods=n).mean())
        history["recent"]=g.dn.shift()/10
        history["bright_years"]=g.dn.transform(lambda s:s.ge(threshold).astype(float).shift().rolling(n).sum())
        history["dose"]=history.mean_dn/10
        # A survey exactly one year before the exposure window is optional, never imputed.
        before=p[["site","y","gap","log_visits","spring","summer","autumn","air","prate"]].copy()
        before.y+=n+1
        before=before.rename(columns={c:"before_"+c for c in before if c not in ("site","y")})
        f=p.merge(history,on=["unit_id","y"],validate="m:1").merge(before,on=["site","y"],how="left",validate="1:1")
        f=f[(f.y>f.start)&f.mean_dn.notna()].copy()
        f["prospective"]=f.y-f.start>n
        assert f[["mean_dn","recent","past_air","past_prate","bright_years"]].notna().all().all()
        f["period_change"]=f.gap-f.before_gap
        frames[n]=f
    return threshold,frames


def fit(g,xname,controls,shore):
    g=g.groupby("site").filter(lambda a:a[xname].nunique()>1).copy()
    if shore:
        g=g[g.distance_m.le(300)|g.distance_m.ge(800)].copy()
        g["near"]=g.distance_m.le(300).astype(int)
        g=g.groupby("block").filter(lambda a:a.near.nunique()==2).copy()
    info=dict(rows=len(g),sites=g.site.nunique(),coordinates=g.unit_id.nunique(),blocks=g.block.nunique())
    if info["blocks"]<2 or g.empty:
        return dict(**info,status="insufficient support")
    cols=[xname]+controls
    if shore:
        g["exposure_x_near"]=g[xname]*g.near
        cols=cols+["exposure_x_near"]
        if "recent" in cols:
            g["recent_x_near"]=g.recent*g.near
            cols=cols+["recent_x_near"]
            if "recent_high" in cols:
                g["recent_high_x_near"]=g.recent_high*g.near
                cols.append("recent_high_x_near")
        info.update(near_sites=g.loc[g.near.eq(1),"site"].nunique(),far_sites=g.loc[g.near.eq(0),"site"].nunique())
    design=pd.concat([g[cols],pd.get_dummies(g.y,prefix="year",dtype=float)],axis=1)
    X=(design-design.groupby(g.site).transform("mean")).to_numpy()
    y=(g.outcome-g.groupby("site").outcome.transform("mean")).to_numpy()
    mat_rank=np.linalg.matrix_rank(X)
    j=cols.index("exposure_x_near" if shore else xname)
    df=len(y)-info["sites"]-mat_rank
    if df<1 or np.linalg.matrix_rank(np.delete(X,j,axis=1))==mat_rank:
        return dict(**info,status="insufficient identification")
    inverse=np.linalg.pinv(X)
    beta=inverse@y
    residual=y-X@beta
    v=inverse[j]
    scores=pd.Series(v*residual).groupby(g.block.to_numpy()).sum()
    shares=pd.Series(v*v).groupby(g.block.to_numpy()).sum()
    shares/=shares.sum()
    k=len(scores)
    scale=np.sqrt(k/(k-1)*(len(y)-1)/df)
    def contrast(weights):
        influence=(weights@inverse)*residual
        cluster=pd.Series(influence).groupby(g.block.to_numpy()).sum()
        width=t.ppf(.975,k-1)*scale*np.linalg.norm(cluster)
        value=weights@beta
        return value,value-width,value+width
    weights=np.zeros(len(beta));weights[j]=1
    effect,low,high=contrast(weights)
    info.update(estimate=effect,low=low,high=high,effective_blocks=1/(shares@shares))
    if shore:
        weights[j]=0;weights[0]=1
        info["far"],info["far_low"],info["far_high"]=contrast(weights)
        weights[j]=1
        info["near"],info["near_low"],info["near_high"]=contrast(weights)
    return dict(**info,status="estimated")


if __name__=="__main__":
    threshold,frames=data()
    rows=[];support=[]
    for n,archive in frames.items():
        f=archive[archive.prospective].copy()
        for name,h in [("continuous",f),("given_last_year",f),
                       ("bright_years_given_last",f),("uninterrupted",f[f.bright_years.isin([0,n])]),
                       ("uninterrupted_allow_prehistory",archive[archive.bright_years.isin([0,n])]),
                       ("measured_change",f[(f.y-f.start>n+1)&f.period_change.notna()])]:
            h=h.copy()
            h["always_bright"]=h.bright_years.eq(n).astype(int)
            h["outcome"]=h.period_change if name=="measured_change" else h.gap
            x="always_bright" if name.startswith("uninterrupted") else "dose"
            if name=="bright_years_given_last":
                # Count older high years only; hold both last-year DN and its threshold status fixed.
                h["recent_high"]=(10*h.recent>=threshold).astype(int)
                h["older_high_years"]=h.bright_years-h.recent_high
                x="older_high_years"
            controls=CONTROLS.copy()
            if name=="bright_years_given_last":
                controls+=["recent","recent_high"]
            if name=="given_last_year":
                controls.append("recent")
            if name=="measured_change":
                controls += ["before_"+v for v in ["log_visits","spring","summer","autumn","air","prate"]]
            for shore in (False,True):
                rows.append(dict(window=n,model=name,contrast="near_minus_far" if shore else "overall",
                                 **fit(h,x,controls,shore)))
        groups=f.groupby("site").bright_years
        both=groups.agg(lambda x:x.eq(0).any() and x.eq(n).any())
        support.append(dict(window=n,threshold=threshold,eligible_rows=len(f),eligible_sites=f.site.nunique(),
                            all_bright_rows=f.bright_years.eq(n).sum(),none_bright_rows=f.bright_years.eq(0).sum(),
                            mixed_rows=f.bright_years.between(1,n-1).sum(),both_states_sites=both.sum()))
    out=pd.DataFrame(rows)
    out.to_csv(OUT/"cumulative_exposure_results.csv",index=False)
    pd.DataFrame(support).to_csv(OUT/"cumulative_exposure_support.csv",index=False)
    print(out[["window","model","contrast","rows","sites","blocks","estimate","low","high"]].round(3).to_string(index=False))
    print(pd.DataFrame(support).to_string(index=False))
