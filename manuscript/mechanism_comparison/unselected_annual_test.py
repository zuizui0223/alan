"""Compare lagged annual re-recording of co-occurring plant groups within survey series."""
import numpy as np
import pandas as pd
from scipy.stats import t
from compare import OUT


def transitions(panel):
    panel = panel.sort_values(["site","y"]).copy()
    site = panel.groupby("site")
    valid = ((panel.y - site.y.shift(1) == 1) & (site.y.shift(-1) - panel.y == 1)
             & (site.y.shift(1) > site.y.transform("min")))
    panel["change"] = panel.dn - site.dn.shift(1)
    panel["initial_dn"] = site.dn.shift(1)
    for col in ["visits","spring","summer","autumn","air","prate"]:
        before,after = site[col].shift(1),site[col].shift(-1)
        if col == "visits":
            before,after = np.log(before),np.log(after)
        panel["pre_"+col] = before
        panel["post_"+col] = after
    for name,h,n in [("wet","hw","nw"),("other","hn","no_wet"),("insect","hi","ni"),("wind","hv","nv")]:
        panel[name] = 100*panel[h]/(panel[n].replace(0,np.nan)*panel.visits)
        panel["dy_"+name] = site[name].shift(-1) - site[name].shift(1)
    panel["wet_gap"] = panel.dy_wet - panel.dy_other
    panel["vector_gap"] = panel.dy_insect - panel.dy_wind
    return panel[valid].copy()


def eligible(f,response,shore):
    g=f.dropna(subset=[response]).copy()
    if shore:
        g=g[g.distance_m.le(300)|g.distance_m.ge(800)].copy()
    # The within-site change slope needs repeated transitions with varying light change.
    g=g.groupby("site").filter(lambda x: x.change.nunique()>1).copy()
    if shore:
        g["near"] = g.distance_m.le(300).astype(int)
        g=g.groupby("block").filter(lambda x:x.near.nunique()==2).copy()
        g["light_x_near"] = g.change*g.near
    return g


def model(f,response,shore,weather=False):
    names=["change"]+(["light_x_near"] if shore else [])+["initial_dn"]
    names += [s+c for c in ("visits","spring","summer","autumn") for s in ("pre_","post_")]
    if weather:
        names += ["pre_air","air","post_air","pre_prate","prate","post_prate"]
    x=pd.concat([f[names],pd.get_dummies(f.y,prefix="year",dtype=float)],axis=1)
    x=x-x.groupby(f.site).transform("mean")
    y=f[response]-f.groupby("site")[response].transform("mean")
    X=x.to_numpy(float)
    rank=np.linalg.matrix_rank(X)
    k=f.block.nunique()
    df=len(f)-f.site.nunique()-rank
    target = "light_x_near" if shore else "change"
    j=names.index(target)
    assert rank>np.linalg.matrix_rank(np.delete(X,j,axis=1)) and k>1 and df>0
    inverse=np.linalg.pinv(X)
    coef=inverse@y
    e=y-X@coef
    v=inverse[j]
    score=pd.Series(v*e.to_numpy()).groupby(f.block.to_numpy()).sum()
    share=pd.Series(v**2).groupby(f.block.to_numpy()).sum()
    share/=share.sum()
    se=np.linalg.norm(score)*np.sqrt(k/(k-1)*(len(f)-1)/df)
    width=t.ppf(.975,k-1)*se
    return dict(estimate=coef[j],low=coef[j]-width,high=coef[j]+width,
                n=len(f),sites=f.site.nunique(),coordinates=f.unit_id.nunique(),blocks=k,
                positive_years=f.change.gt(0).sum(),negative_years=f.change.lt(0).sum(),
                effective_blocks=1/(share@share),largest_block_share=share.max(),
                near_sites=f.loc[f.distance_m.le(300),"site"].nunique(),far_sites=f.loc[f.distance_m.ge(800),"site"].nunique())


def run():
    panel=pd.read_csv(OUT/"unselected_annual_panel.csv.gz")
    shore=pd.read_csv(OUT/"unselected_shore.csv.gz").query("status=='ok'")[["unit_id","distance_m"]]
    f=transitions(panel).merge(shore,on="unit_id",how="left",validate="m:1")
    previous=set(pd.read_csv(OUT/"first_year_species.csv.gz").groupby("unit_id").candidate.nunique().loc[lambda x:x==2].index)
    rows=[]
    for response in ["wet_gap","vector_gap"]:
        for modifier in [False,True]:
            g=eligible(f,response,modifier)
            row=dict(response=response,contrast="near_minus_far_slope" if modifier else "pooled_slope",
                     outside_previous_sites=g.loc[~g.unit_id.isin(previous),"unit_id"].nunique(),
                     **model(g,response,modifier))
            adjusted=model(g,response,modifier,weather=True)
            row.update(weather_estimate=adjusted["estimate"],weather_low=adjusted["low"],weather_high=adjusted["high"])
            rows.append(row)
            # A leave-one-spatial-block check evaluates whether the sign depends on a locality.
            estimates=[model(g[g.block.ne(b)],response,modifier)["estimate"] for b in sorted(g.block.unique())]
            row.update(omission_min=min(estimates),omission_max=max(estimates))
    out=pd.DataFrame(rows)
    out.to_csv(OUT/"unselected_annual_checks.csv",index=False)
    print("raw consecutive windows",len(f),"survey series",f.site.nunique())
    print(out.round(3).to_string(index=False))


if __name__=="__main__":
    run()
