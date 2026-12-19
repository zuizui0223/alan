"""Symmetric chronological light switches, stable local comparisons and shore support."""
import numpy as np
import pandas as pd
from scipy.stats import t
from cumulative_exposure import OUT, data


def shore_class(distance):
    return np.select([distance.le(300),distance.ge(800)],["near","far"],default="middle_or_unknown")


def switch_pairs(f, annual, threshold, direction):
    bright_first = direction=="dimming"
    first, second = (5,0) if bright_first else (0,5)
    cols=["site","unit_id","block","y","wet","other","gap","distance_m","visits"]
    pre=f.loc[f.bright_years.eq(first),cols]
    post=f.loc[f.bright_years.eq(second),cols]
    pairs=pre.merge(post,on=["site","unit_id","block","distance_m"],suffixes=("_pre","_post"))
    pairs["elapsed"]=pairs.y_post-pairs.y_pre
    switches=pairs[pairs.elapsed>0].sort_values(["elapsed","y_post","site"]).drop_duplicates("site").copy()
    assert switches.unit_id.is_unique and switches.elapsed.ge(5).all()
    switches["shore"]=shore_class(switches.distance_m)
    matched=[]
    for row in switches.itertuples():
        local=pre[pre.block.eq(row.block)&pre.unit_id.ne(row.unit_id)]
        before=local[local.y.eq(row.y_pre)]
        after=local[local.y.eq(row.y_post)]
        controls=before.merge(after,on=["site","unit_id","block","distance_m"],suffixes=("_pre","_post"))
        for ctrl in controls.itertuples():
            levels=annual.loc[ctrl.unit_id,row.y_pre-5:row.y_post-1].to_numpy()
            assert len(levels)==row.elapsed+5
            stable=bool(np.all(levels>=threshold) if bright_first else np.all(levels<threshold))
            matched.append(dict(direction=direction,focal_site=row.site,control_site=ctrl.site,
                                control_coordinate=ctrl.unit_id,block=row.block,pre=row.y_pre,post=row.y_post,
                                stable=stable,same_shore=(row.shore=="near" and ctrl.distance_m<=300) or
                                                         (row.shore=="far" and ctrl.distance_m>=800),
                                wet=ctrl.wet_post-ctrl.wet_pre,other=ctrl.other_post-ctrl.other_pre,
                                gap=ctrl.gap_post-ctrl.gap_pre))
    m=pd.DataFrame(matched)
    switches["direction"]=direction
    for v in ["wet","other","gap"]:
        switches[v]=switches[v+"_post"]-switches[v+"_pre"]
    for name,q in [("endpoints",m),("stable",m[m.stable]),("shore_stable",m[m.stable&m.same_shore])]:
        by=q.groupby("focal_site")
        switches[name+"_controls"]=switches.site.map(by.size()).fillna(0).astype(int)
        for v in ["wet","other","gap"]:
            switches[name+"_"+v]=switches[v]-switches.site.map(by[v].mean())
    return switches,m


def summary(x):
    k=len(x)
    mean=x.mean()
    half=t.ppf(.975,k-1)*x.sem() if k>1 else np.nan
    return dict(blocks=k,estimate=mean,low=mean-half,high=mean+half)


def compare_blocks(a,b):
    # Block jackknife preserves dependence if controls or focal coordinates share a block.
    common=a.index.union(b.index)
    estimate=a.mean()-b.mean()
    if min(len(a),len(b))<2:
        return dict(blocks=len(common),estimate=estimate,low=np.nan,high=np.nan)
    leave=np.array([a.drop(k,errors="ignore").mean()-b.drop(k,errors="ignore").mean() for k in common])
    half=t.ppf(.975,min(len(a),len(b))-1)*np.sqrt((len(common)-1)/len(common)*sum((leave-leave.mean())**2))
    return dict(blocks=len(common),estimate=estimate,low=estimate-half,high=estimate+half)


def run():
    threshold,frames=data()
    f=frames[5].query("prospective").copy()
    f["wet"]=100*f.hw/(f.nw*f.visits)
    f["other"]=100*f.hn/(f.no_wet*f.visits)
    annual=pd.read_csv(OUT/"complete_light_history.csv.gz").pivot(index="unit_id",columns="y",values="dn")
    pairsets=[switch_pairs(f,annual,threshold,d) for d in ("dimming","brightening")]
    sites=pd.concat([p[0] for p in pairsets],ignore_index=True)
    controls=pd.concat([p[1] for p in pairsets],ignore_index=True)
    assert sites.unit_id.is_unique
    sites.to_csv(OUT/"dimming_switch_sites.csv",index=False)
    controls.to_csv(OUT/"dimming_local_comparators.csv",index=False)
    records=[]
    for direction,group in sites.groupby("direction",sort=False):
        for v in ["wet","other","gap","stable_wet","stable_other","stable_gap","endpoints_gap","shore_stable_gap"]:
            g=group.dropna(subset=[v])
            for label,z in [("all",g),("near",g[g.shore.eq("near")]),("far",g[g.shore.eq("far")])]:
                records.append(dict(comparison=direction,subgroup=label,outcome=v,sites=len(z),
                                    **summary(z.groupby("block")[v].mean())))
            ends=g[g.shore.isin(["near","far"])]
            sides=ends.pivot_table(index="block",columns="shore",values=v).reindex(columns=["near","far"]).dropna()
            records.append(dict(comparison=direction,subgroup="near_minus_far_shared_blocks",outcome=v,
                                sites=ends.block.isin(sides.index).sum(),**summary(sides.near-sides.far)))
    for v in ["gap","endpoints_gap","stable_gap"]:
        g=sites.dropna(subset=[v])
        b=g.groupby(["direction","block"])[v].mean()
        a,z=b.loc["dimming"],b.loc["brightening"]
        records.append(dict(comparison="dimming_minus_brightening",subgroup="all",outcome=v,
                            sites=len(g),**compare_blocks(a,z)))
        common=a.index.intersection(z.index)
        records.append(dict(comparison="dimming_minus_brightening",subgroup="shared_blocks",outcome=v,
                            sites=g.block.isin(common).sum(),**summary(a.loc[common]-z.loc[common])))
    out=pd.DataFrame(records)
    out.to_csv(OUT/"dimming_recovery_results.csv",index=False)
    print(out[(out.subgroup.eq("all") & out.outcome.isin(["wet","other","gap","stable_wet","stable_other","stable_gap","endpoints_gap"])) |
              (out.comparison.eq("dimming") & out.outcome.isin(["gap","stable_gap","shore_stable_gap"]) &
               ~out.subgroup.eq("all"))].round(2).to_string(index=False))


if __name__=="__main__":
    run()
