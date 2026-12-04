"""Independent replay of Dec 4 hydrology/vegetative-composition exploratory analysis."""
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t
from continuous_directional_fe import events, fit, CTRL, OUT

INPUTS={
    "water":("0b7eac0fefc1eb37af9a993b8426061a194b9df6","annual_water_panel.csv.gz","7ea52f9b02def707cab72e0c689c9e3314550bd6"),
    "roster":("6aabd50c0c1a28ead1414bb3abf9889359d434ad","baseline_trait_moderator_roster.csv","e51dd55c1de886865f5520a94555c312e3c7ce20")}
def source(key):
    rev,path,sha=INPUTS[key]
    loc=rev+":manuscript/mechanism_comparison/"+path
    assert subprocess.check_output(["git","rev-parse",loc],cwd=OUT).decode().strip()==sha
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",loc],cwd=OUT)),compression="gzip" if path.endswith(".gz") else None)

def repeated(d):
    return d[d.groupby("site").site.transform("size").ge(2)].copy()

def assemble():
    e=events()
    w=source("water")
    assert len(w)==8428
    w=w[["unit_id","y","water_area","water_freq","valid"]].dropna(subset=["water_area","water_freq"]).drop_duplicates()
    assert not w.duplicated(["unit_id","y"]).any()
    assert w.water_area.between(0,100).all() and w.water_freq.between(0,100).all()
    for period,end in [("pre","0"),("post","1")]:
        z=w.rename(columns={"y":period,"water_area":"area"+end,"water_freq":"freq"+end,"valid":"valid"+end})
        e=e.merge(z,on=["unit_id",period],how="left",validate="m:1")
    e["water"]=e[["area0","area1","freq0","freq1"]].notna().all(axis=1)
    for k in ["area","freq"]:
        e[k+"_change"]=e[k+"1"]-e[k+"0"]
        e[k+"_mid"]=(e[k+"0"]+e[k+"1"])/2
    r=source("roster")
    assert len(r)==1269 and r.site.is_unique
    e=e.merge(r[["site","unit_id","block","nw","moisture","veg_dominant","veg_dominant_n","veg_dominant_coverage"]],
              on=["site","unit_id","block"],how="left",validate="m:1")
    # Existing events() does not store roster count. Restore it from the frozen panel for exact log_nw.
    from continuous_directional_fe import source as survey_source
    panel=survey_source("unselected_annual_panel.csv.gz")
    assert panel.groupby("site").nw.nunique().eq(1).all()
    counts=panel.drop_duplicates("site").set_index("site").nw
    assert e.loc[e.nw.notna(),"nw"].eq(e.loc[e.nw.notna(),"site"].map(counts)).all()
    e["log_nw"]=np.log(e.site.map(counts))
    e=e.rename(columns={"veg_dominant":"veg","veg_dominant_n":"veg_n","veg_dominant_coverage":"veg_cov"})
    assert len(e)==1952 and e.water.sum()==1306
    return e

def run():
    e=assemble();w=e[e.water].copy();veg=e[e.veg_n.ge(3)&e.veg_cov.ge(.75)&e.veg.notna()]
    ctrl=["mid"]+CTRL;hydro=["area_change","area_mid","freq_change","freq_mid"]
    records=[]
    def add(d,name,c,terms,iqr=np.nan,med=np.nan,omit=""):
        r=fit(d,"site",c,terms,["gap","wet","other"],name)
        r=r[r.term.isin(terms)].copy()
        r["veg_iqr"]=iqr;r["veg_median"]=med;r["omit_block"]=omit
        records.append(r)
    def positive(d):
        return d[d.area0.ge(1)|d.area1.ge(1)]
    for name,d in [("water_all",w),("water_positive",positive(w))]:
        d=repeated(d)
        for direction in ["bright","dim"]:
            d[direction+"_area"]=d[direction]*d.area_change
            d[direction+"_initial_area"]=d[direction]*d.area0
        add(d,name+"_baseline",ctrl,["bright","dim"])
        add(d,name+"_adjusted",ctrl+hydro,["bright","dim"])
        add(d,name+"_water_interaction",ctrl+hydro+["bright_initial_area","dim_initial_area"],["bright","dim","bright_area","dim_area"])
    v=veg[veg.water]
    for name,d in [("veg_water",v),("veg_water_positive",positive(v)),("veg_water_common10",v[v.delta.abs().le(10+1e-9)])]:
        d=repeated(d)
        q=d.drop_duplicates("site").veg.quantile([.25,.5,.75])
        iqr=q.loc[.75]-q.loc[.25];med=q.loc[.5]
        assert iqr>0
        d["mod"]=(d.veg-med)/iqr
        d["bmod"]=d.bright*d["mod"];d["dmod"]=d.dim*d["mod"]
        d["water_mod"]=d.area_change*d["mod"]
        for direction in ["bright","dim"]:
            for key,col in [("n","log_nw"),("cov","veg_cov"),("moist","moisture")]:
                d[direction+"_"+key]=d[direction]*d[col]
        c=ctrl+["bright","dim","bright_n","dim_n","bright_cov","dim_cov","bright_moist","dim_moist"]
        add(d,name+"_baseline",c,["bmod","dmod"],iqr,med)
        add(d,name+"_hydro",c+hydro,["bmod","dmod"],iqr,med)
        add(d,name+"_hydro_mod",c+hydro,["bmod","dmod","water_mod"],iqr,med)
        if name=="veg_water":
            for block in sorted(d.block.unique()):
                add(d[d.block.ne(block)],name+"_hydro_leave_block",c+hydro,["bmod","dmod"],iqr,med,str(block))
    new=pd.concat(records,ignore_index=True)
    old=pd.read_csv(OUT/"wet_hydrology_trait_results.csv")
    old["omit_block"]=old.omit_block.map(lambda x:"" if pd.isna(x) else str(int(x)))
    key=["model","outcome","term","omit_block"]
    check=new.merge(old,on=key,validate="1:1",suffixes=("","_archive"))
    assert len(check)==len(new)==len(old)==285
    for k in ["estimate","se","n","sites","blocks","df","effective_blocks","max_block_share"]:
        np.testing.assert_allclose(check[k],check[k+"_archive"],atol=1e-6,rtol=1e-6,err_msg=k)
    new.to_csv(OUT/"wet_hydrology_trait_independent_replay.csv",index=False)
    # Compare magnitude-even and direction-odd components using paired leave-block fits.
    out=[]
    for outcome in ["gap","wet","other"]:
        b=new[(new.model=="veg_water_hydro")&(new.outcome==outcome)].set_index("term").estimate
        a=new[(new.model=="veg_water_hydro_leave_block")&(new.outcome==outcome)].pivot(index="omit_block",columns="term",values="estimate")
        assert len(a)==29
        for label,sign in [("even_magnitude",1),("odd_direction",-1)]:
            est=(b.bmod+sign*b.dmod)/2
            q=(a.bmod+sign*a.dmod)/2
            se=np.sqrt((len(q)-1)/len(q)*sum((q-q.mean())**2))
            half=t.ppf(.975,len(q)-1)*se
            out.append(dict(outcome=outcome,component=label,estimate=est,jackknife_se=se,low=est-half,high=est+half))
    newd=pd.DataFrame(out)
    oldd=pd.read_csv(OUT/"wet_hydrology_direction_decomposition.csv")
    c=newd.merge(oldd,on=["outcome","component"],validate="1:1",suffixes=("","_archive"))
    for k in ["estimate","jackknife_se","low","high"]:
        np.testing.assert_allclose(c[k],c[k+"_archive"],atol=1e-6,rtol=1e-6)
    print(newd.to_string(index=False))

if __name__=="__main__":run()
