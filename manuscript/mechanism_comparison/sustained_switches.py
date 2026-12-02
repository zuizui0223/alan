"""Describe the chronological below-to-above transitions and their same-year local comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t
from cumulative_exposure import OUT,data


def run():
    _,frames=data()
    f=frames[5].query("prospective").copy()
    f["wet_rate"]=100*f.hw/(f.nw*f.visits)
    f["other_rate"]=100*f.hn/(f.no_wet*f.visits)
    cols=["unit_id","site","block","y","gap","wet_rate","other_rate","distance_m"]
    low=f.loc[f.bright_years.eq(0),cols]
    high=f.loc[f.bright_years.eq(5),cols]
    pairs=low.merge(high,on=["unit_id","site","block"],suffixes=("_low","_high"))
    pairs["elapsed"]=pairs.y_high-pairs.y_low
    later=pairs[pairs.elapsed>0].sort_values(["elapsed","y_high","site"]).drop_duplicates("site").copy()
    later["wet_change"]=later.wet_rate_high-later.wet_rate_low
    later["other_change"]=later.other_rate_high-later.other_rate_low
    later["gap_change"]=later.gap_high-later.gap_low
    for i,r in later.iterrows():
        local=low[low.block.eq(r.block)&low.unit_id.ne(r.unit_id)]
        wide=local[local.y.isin([r.y_low,r.y_high])].pivot(index="site",columns="y",values="gap")
        change=wide.reindex(columns=[r.y_low,r.y_high]).dropna().diff(axis=1).iloc[:,1]
        later.loc[i,"always_low_comparators"]=len(change)
        later.loc[i,"local_low_gap_change"]=change.mean()
    later["adjusted_gap_change"]=later.gap_change-later.local_low_gap_change
    later.to_csv(OUT/"sustained_switch_sites.csv",index=False)
    rows=[]
    for name in ["wet_change","other_change","gap_change","adjusted_gap_change"]:
        g=later.dropna(subset=[name])
        stat=g.groupby("block")[name].mean()
        half=stat.sem()*t.ppf(.975,len(stat)-1) if len(stat)>1 else np.nan
        rows.append(dict(measure=name,sites=len(g),blocks=len(stat),mean=stat.mean(),
                         low=stat.mean()-half,high=stat.mean()+half))
    summary=pd.DataFrame(rows)
    summary.to_csv(OUT/"sustained_switch_summary.csv",index=False)
    print("sites with earlier high and later low",pairs.loc[pairs.elapsed<0,"site"].nunique())
    print(summary.round(2).to_string(index=False))


if __name__=="__main__":
    run()
