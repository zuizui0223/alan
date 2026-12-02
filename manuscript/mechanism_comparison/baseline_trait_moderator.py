"""Replay baseline trait-composition moderation from frozen inputs.

This is a site-level modifier of an aggregate outcome, NOT a species-level
trait interaction. Input first-year roster count/year agreement cannot prove
individual identity equivalence to a panel which stores counts only.
"""
from pathlib import Path
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from continuous_directional_fe import events, source, fit, CTRL, REV, OUT

MAIN="23f35623462287c686cfb878bffab94318a5696a"
INPUTS={
 "roster":(REV,"manuscript/mechanism_comparison/first_year_species.csv.gz","d20db41d243bd418a461664c56a4d5c9268508a6"),
 "plants":(MAIN,"results/all_species_forest/wet_reproduction/species.csv","c603e16c96f5ee90d06df05205836dba9d206198"),
 "hab":(MAIN,"results/all_species_forest/seven_moth/habitat_optima.csv.gz","cb3dfe37e0d01f845221bc46ccf265207fd86605")}

def read_pinned(key):
    ref,path,sha=INPUTS[key]
    loc=ref+":"+path
    assert subprocess.check_output(["git","rev-parse",loc],cwd=OUT).decode().strip()==sha
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",loc],cwd=OUT)),
                       compression="gzip" if path.endswith(".gz") else None)

FEATURES=["seed_only","veg_dominant","insect_only","si_record","habitat_breadth"]

def assemble():
    roster,plants,hab=[read_pinned(k) for k in ["roster","plants","hab"]]
    panel=source("unselected_annual_panel.csv.gz")
    assert len(plants)==363 and plants.sp.is_unique
    assert not roster.duplicated(["unit_id","y","sp"]).any()
    plants["valid"]=plants.accepted.notna()&plants.accepted.ne("")&~plants.accepted.duplicated(keep=False)
    rep=plants["Reproduction type"];poll=plants["Pollination syndrome"];mat=plants["Generative reproduction type"]
    plants["seed_only"]=rep.eq("only by seed/spores").where(rep.notna()).astype(float)
    plants["veg_dominant"]=rep.isin(["mostly vegetatively, rarely by seed/spores","only vegetatively"]).where(rep.notna()).astype(float)
    plants["insect_only"]=(poll.str.contains("insect-pollination",na=False,regex=False)&
                           ~poll.str.contains("wind-pollination",na=False,regex=False)).where(poll.notna()).astype(float)
    plants["si_record"]=mat.str.contains("self-incompatibility",na=False,regex=False).where(mat.notna()).astype(float)
    plants["habitat_breadth"]=plants.sp.map(np.log(hab.groupby("sp").optimum.nunique()))
    start=panel.sort_values("y").drop_duplicates("site")[["site","unit_id","block","y","nw"]]
    f=start.merge(roster[["unit_id","y","sp"]],on=["unit_id","y"],how="inner")
    assert f.site.nunique()==1396
    f=f[f.groupby("site").sp.transform("size").eq(f.nw)]
    assert f.site.nunique()==1392
    f=f.merge(plants[["sp","valid","indicator"]+FEATURES],on="sp",how="left",validate="m:1")
    assert f.valid.notna().all()
    f=f[f.groupby("site").valid.transform("all")]
    assert f.site.nunique()==1269
    rows=[]
    for site,g in f.groupby("site"):
        x=g.iloc[0]
        row=dict(site=site,unit_id=x.unit_id,block=x.block,start=x.y,nw=x.nw,moisture=g.indicator.mean())
        for k in FEATURES:
            n=g[k].notna().sum()
            row.update({k+"_n":n,k+"_coverage":n/len(g),k:g[k].mean()})
        rows.append(row)
    d=pd.DataFrame(rows)
    old=pd.read_csv(OUT/"baseline_trait_moderator_roster.csv")
    d=d.sort_values("site").reset_index(drop=True)
    old=old.sort_values("site").reset_index(drop=True)
    pd.testing.assert_frame_equal(d[old.columns],old,check_dtype=False,atol=1e-9,rtol=1e-9)
    return d

def run():
    traits=assemble()
    e=events().merge(traits,on=["site","unit_id","block"],validate="m:1")
    assert len(e)==1766 and e.site.nunique()==804
    e["log_nw"]=np.log(e.nw)
    records=[]
    for k in FEATURES:
        for minimum,cv in [(3,.75),(2,.5)]:
            d=e[e[k+"_n"].ge(minimum)&e[k+"_coverage"].ge(cv)&e[k].notna()].copy()
            for label,z in [("all",d),("common10",d[d.delta.abs().le(10+1e-9)])]:
                z=z[z.groupby("site").site.transform("size").ge(2)].copy()
                q=z.drop_duplicates("site")[k].quantile([.25,.5,.75])
                iqr=q.loc[.75]-q.loc[.25];med=q.loc[.5]
                assert iqr>0
                z["mod"]=(z[k]-med)/iqr
                z["bmod"]=z.bright*z["mod"];z["dmod"]=z.dim*z["mod"]
                controls=["mid"]+CTRL+["bright","dim"]
                for v in ["log_nw",k+"_coverage","moisture"]:
                    for direction in ["bright","dim"]:
                        col=direction+"_"+v
                        z[col]=z[direction]*z[v];controls.append(col)
                r=fit(z,"site",controls,["bmod","dmod"],["wet","gap"],label)
                r=r[r.term.ne("reversal")].copy()
                r["term"]=r.term.replace({"bmod":"bright","dmod":"dim"})
                r["feature"]=k;r["minimum"]=minimum;r["coverage_min"]=cv;r["iqr"]=iqr
                records.append(r)
    new=pd.concat(records,ignore_index=True)
    old=pd.read_csv(OUT/"baseline_trait_moderator_results.csv").query("status=='estimated'")
    key=["feature","model","minimum","coverage_min","outcome","term"]
    c=new.merge(old,on=key,validate="1:1",suffixes=("","_archive"))
    assert len(c)==len(new)==len(old)==120
    for k in ["estimate","se","n","sites","blocks","df","iqr","effective_blocks","max_block_share"]:
        np.testing.assert_allclose(c[k],c[k+"_archive"],atol=1e-6,rtol=1e-6,err_msg=k)
    new.to_csv(OUT/"baseline_trait_moderator_independent_replay.csv",index=False)
    print("120 coefficient rows independently reproduced")

if __name__=="__main__":run()
