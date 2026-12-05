"""Independent replay: full GLAD coverage and GHSL settlement context.

New results are from archived inputs, not new annual land-cover measurements.
Run from a checkout with the pinned commits available.
"""
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t
from continuous_directional_fe import fit, CTRL, OUT
from wet_hydrology_trait import assemble, repeated

PANEL="6a9a484422eb6ee8e8fd739e6652dda9a371040f"
MAIN="23f35623462287c686cfb878bffab94318a5696a"
SOURCES={
    "water":(PANEL,"wet_water/satellite_survey_years.csv.gz","fbf0af9b27afc1d5b602a73d565805d8f44e42ad"),
    "built":(PANEL,"wet_water/coordinate_trends.csv.gz","1c025bcf6c28a6a3cd125ad05628169e126aef0d"),
    "ndvi":(MAIN,"wet_annual/annual_environment.csv.gz","c51721fd7cfe5a1aaa1f49c99eeb3ea23f970aee")}

def source(key):
    rev,path,sha=SOURCES[key]
    loc=rev+":results/all_species_forest/"+path
    assert subprocess.check_output(["git","rev-parse",loc],cwd=OUT).decode().strip()==sha
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",loc],cwd=OUT)),compression="gzip")

def prepare():
    e=assemble()
    e["oldwater"]=e.pop("water")
    old=e[["site","pre","area0","area1","freq0","freq1","valid0","valid1"]].copy()
    e=e.drop(columns=["area0","area1","freq0","freq1","valid0","valid1",
                       "area_change","area_mid","freq_change","freq_mid"])
    w=source("water")
    assert len(w)==21957
    w=w[w.status.eq("ok")][["unit_id","y","water_area","water_freq","valid"]].dropna()
    assert len(w)==20432 and not w.duplicated(["unit_id","y"]).any()
    for time,end in [("pre","0"),("post","1")]:
        z=w.rename(columns={"y":time,"water_area":"area"+end,"water_freq":"freq"+end,"valid":"valid"+end})
        e=e.merge(z,on=["unit_id",time],how="left",validate="m:1")
    e["water"]=e[["area0","area1","freq0","freq1"]].notna().all(axis=1)
    assert e.loc[e.oldwater,"water"].all()
    chk=e.merge(old,on=["site","pre"],validate="1:1",suffixes=("","_old"))
    for c in ["area0","area1","freq0","freq1","valid0","valid1"]:
        ok=chk[c+"_old"].notna()
        np.testing.assert_allclose(chk.loc[ok,c],chk.loc[ok,c+"_old"],atol=1e-8)
    for k in ["area","freq"]:
        e[k+"_change"]=e[k+"1"]-e[k+"0"]
        e[k+"_mid"]=(e[k+"1"]+e[k+"0"])/2
    b=source("built")[["unit_id","block","built0","built"]]
    assert len(b)==1707 and b.unit_id.is_unique
    e=e.merge(b,on="unit_id",how="left",suffixes=("","_built"),validate="m:1")
    ok=e.block_built.notna()
    assert e.loc[ok,"block"].eq(e.loc[ok,"block_built"]).all()
    e["built_available"]=e[["built","built0"]].notna().all(axis=1)
    n=source("ndvi")
    n=n[n.inland&n.ndvi.notna()]
    assert len(n)==351 and not n.duplicated(["unit_id","y"]).any()
    keys=set(zip(n.unit_id,n.y))
    e["ndvi"]=[(i,y) in keys and (i,y+5) in keys for i,y in zip(e.unit_id,e.pre)]
    e["mag"]=e.delta.abs()/10;e["sgn"]=e.delta/10
    assert len(e)==1952
    return e

def run():
    e=prepare()
    all_=repeated(e[e.veg_n.ge(3)&e.veg_cov.ge(.75)&e.veg.notna()])
    old=repeated(all_[all_.oldwater]);full=repeated(all_[all_.water])
    fb=repeated(full[full.built_available]);ob=repeated(old[old.built_available])
    new=full[~full.site.isin(old.site)]
    assert len(old)==750 and old.site.nunique()==221
    assert len(full)==len(all_)==len(fb)==893 and full.site.nunique()==253
    assert len(new)==143 and new.site.nunique()==32
    assert len(full[full.ndvi])==20 and full[full.ndvi].site.nunique()==4
    q=old.drop_duplicates("site").veg.quantile([.25,.5,.75])
    med=q.loc[.5];iqr=q.loc[.75]-q.loc[.25]
    assert np.isclose(iqr,.15384615384615385)
    c=["mid"]+CTRL;h=c+["area_change","area_mid","freq_change","freq_mid"]
    B=["built","built0"]
    specs=[
      ("old_water_replay",old,h,[],False,False),
      ("all_trait_no_water",all_,c,[],False,False),
      ("full_water_same_no_adjust",full,c,[],False,False),
      ("full_water_adjusted",full,h,[],False,False),
      ("full_built_same_baseline",fb,h,[],False,False),
      ("full_built_context_adjusted",fb,h,B,False,False),
      ("full_built_veg_year",fb,h,B,True,False),
      ("full_built_block_year",fb,h,B,False,True),
      ("full_built_both_year",fb,h,B,True,True),
      ("old_built_baseline",ob,h,[],False,False),
      ("old_built_context",ob,h,B,False,False),
      ("full_water_new_sites",new,h,[],False,False)]
    out=[]
    def add(name,d,base,ctx,yt,bt,omit=""):
        d=repeated(d);controls=list(base);targets=[]
        mod=(d.veg-med)/iqr
        for k in ["mag","sgn"]:
            controls.append(k)
            for x in ["log_nw","veg_cov","moisture"]+ctx:
                col=k+"_x_"+x
                d[col]=d[k]*d[x];controls.append(col)
            col=k+"_x_veg";d[col]=d[k]*mod;targets.append(col)
        if yt:
            for y in sorted(d.pre.unique())[1:]:
                col="veg_year_"+str(y);d[col]=mod*d.pre.eq(y);controls.append(col)
        if bt:
            for i,(b,y) in enumerate(d[["block","pre"]].drop_duplicates().itertuples(index=False,name=None)):
                col="block_year_"+str(i);d[col]=(d.block.eq(b)&d.pre.eq(y)).astype(float);controls.append(col)
        r=fit(d,"site",controls,targets,["gap","wet","other"],name)
        r=r[r.term.isin(targets)].copy()
        r["term"]=r.term.str.replace("_x_veg","",regex=False)
        r["omit_block"]=omit
        out.append(r)
    for args in specs:add(*args)
    for block in sorted(fb.block.unique()):
        add("full_built_context_leave",fb[fb.block.ne(block)],h,B,False,False,str(block))
    ans=pd.concat(out,ignore_index=True)
    saved=pd.read_csv(OUT/"wet_landchange_results.csv")
    saved["omit_block"]=saved.omit_block.map(lambda x:"" if pd.isna(x) else str(int(x)))
    keys=["model","outcome","term","omit_block"]
    z=ans.merge(saved,on=keys,validate="1:1",suffixes=("","_archive"))
    assert len(z)==len(ans)==len(saved)==264
    for k in ["estimate","se","n","sites","blocks","df","effective_blocks","max_block_share"]:
        np.testing.assert_allclose(z[k],z[k+"_archive"],atol=1e-6,rtol=1e-6,err_msg=k)
    ans.to_csv(OUT/"wet_landchange_independent_replay.csv",index=False)
    out=[]
    for y in ["gap","wet","other"]:
        for k in ["mag","sgn"]:
            est=ans[(ans.model=="full_built_context_adjusted")&(ans.outcome==y)&(ans.term==k)].estimate.item()
            v=ans[(ans.model=="full_built_context_leave")&(ans.outcome==y)&(ans.term==k)].estimate.to_numpy()
            assert len(v)==32
            se=np.sqrt(31/32*np.sum((v-v.mean())**2))
            half=t.ppf(.975,31)*se
            out.append(dict(outcome=y,term=k,estimate=est,jackknife_se=se,low=est-half,high=est+half))
    jk=pd.DataFrame(out).merge(pd.read_csv(OUT/"wet_landchange_jackknife.csv"),on=["outcome","term"],validate="1:1",suffixes=("","_archive"))
    for k in ["estimate","jackknife_se","low","high"]:
        np.testing.assert_allclose(jk[k],jk[k+"_archive"],atol=1e-6,rtol=1e-6)
    print("264 coefficient rows and 6 jackknife intervals independently checked")

if __name__=="__main__":run()
