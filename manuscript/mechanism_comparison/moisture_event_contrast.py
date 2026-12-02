"""Compare wet vs other moisture-scored plants at the previously defined water/light events."""
import sys
import duckdb
import numpy as np
import pandas as pd
from annual_water_test import OUT, transitions, pairs
from annual_water_interaction import fit
from compare import table


def extract(path):
    original = pd.read_csv(OUT/"annual_water_panel.csv.gz")
    traits = table("decline_traits/moisture_evidence.csv.gz")[["sp","indicator"]].dropna()
    assert traits.sp.is_unique
    with duckdb.connect(path, read_only=True) as db:
        extra = db.sql("""
        with roster as (
            select distinct o.site, h.sp, (indicator>7) wet
            from original o join year_hits h using(site,y) join traits using(sp)
            where o.y=o.start
        ), sizes as (
            select site, countif(wet) nw, countif(not wet) n_other from roster group by site
        ), hits as (
            select site,y,sum(hits) filter(where wet) hw,sum(hits) filter(where not wet) ho
            from roster join year_hits using(site,sp) group by all
        )
        select o.site,o.y, nw,n_other,coalesce(hw,0) hw,coalesce(ho,0) ho
        from original o join sizes using(site) left join hits using(site,y)
        order by o.site,o.y
        """).df()
    extra.to_csv(OUT/"moisture_event_counts.csv.gz",index=False,compression={"method":"gzip","mtime":0})


def replay():
    original = pd.read_csv(OUT/"annual_water_panel.csv.gz")
    extra = pd.read_csv(OUT/"moisture_event_counts.csv.gz")
    panel = original.merge(extra,on=["site","y"],validate="1:1")
    assert len(panel)==len(original)
    panel = panel[(panel.nw>0)&(panel.n_other>0)].copy()
    # The reused functions compute the gap between the first and second group.
    panel[["nc","nr","hc","hr"]] = panel[["nw","n_other","hw","ho"]].to_numpy()
    f = transitions(panel)
    f = f[(f.y>f.start+1)&f.water_area_pre.ge(1)&f.state.ne("other")&f.change_light.notna()]
    p = pairs(f[f.change_light.gt(0)],1)
    prev = pd.read_csv(OUT/"annual_water_pairs.csv")
    keys=["site","y_maintained","y_shrinking"]
    assert set(map(tuple,p[keys].values))==set(map(tuple,prev[keys].values))
    p.to_csv(OUT/"moisture_event_pairs.csv",index=False)
    f = f.groupby("site").filter(lambda g:g.state.nunique()==2)
    result=fit(f)
    print(p[["unit_id","contrast"]].to_string(index=False),result)
    pd.DataFrame([result]).to_csv(OUT/"moisture_event_interaction.csv",index=False)


if __name__=="__main__":
    if len(sys.argv)>1:
        extract(sys.argv[1])
    replay()
