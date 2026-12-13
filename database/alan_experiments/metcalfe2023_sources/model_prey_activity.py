"""Exploratory within-site reanalysis of original USGS paired bat/insect observations.
Not replication of original Bayesian count model; no predation endpoint or ALAN treatment.
"""
import hashlib,json,math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
ROOT=Path("metcalfe_inventory")
P=ROOT/"Bat_Activity_Insect_Abundance_Data.csv"
SHA="324add05470a59d60fd3de25137e6e6c91735ed0011d18c16be9f4ff7330ef45"
PREY=["AquaDipCR","AquaTriCR","AquaOtherCR","TerrMothCR","TerrOtherCR","AquaticPreyRate","TerrestrialPreyRate","TotalPreyRate"]
COV=["MinStartPostSunset","DailyTemp","Jul"]
OUTCOMES={"total":"TotalCalls","small_myotis":"SmallMyotis","canyon_bat":"PAHE"}
def fit(d, features, response, fe):
    # Remove singleton FE levels recursively. Two-way within transform converges
    # to the projection orthogonal to site and calendar month (and collector).
    d=d.copy()
    while True:
        keep=np.ones(len(d),dtype=bool)
        for f in fe:keep &= d.groupby(f)[f].transform("size").to_numpy()>1
        if keep.all():break
        d=d.loc[keep].copy()
    if len(d)<30:return {"error":"insufficient_support","n":len(d)}
    cols=[response]+features
    mat=d[cols].to_numpy(float)
    if fe:
        z=pd.DataFrame(mat,index=d.index)
        for it in range(2000):
            before=z.to_numpy().copy()
            for f in fe:z-=z.groupby(d[f],sort=False).transform("mean")
            if np.max(np.abs(z.to_numpy()-before))<1e-9:break
        else:raise ValueError("FE residualization did not converge")
        for f in fe:assert z.groupby(d[f]).mean().abs().to_numpy().max()<1e-6
        mat=z.to_numpy()
    else:it=-1
    y=mat[:,0];X=mat[:,1:]
    if not fe:X=sm.add_constant(X,has_constant="add")
    if np.linalg.matrix_rank(X)<X.shape[1]:return {"error":"rank_deficient","n":len(d)}
    mod=sm.OLS(y,X).fit()
    # Cluster both site and calendar date. Separate one-way cluster estimates
    # retained because two-way covariance can be unstable in finite samples.
    robust={}
    for key in ["SiteKey","DateKey"]:
        g=pd.factorize(d[key])[0]
        rob=mod.get_robustcov_results(cov_type="cluster",groups=g,use_correction=True)
        robust[key]=rob.bse
    from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
    cov=cov_cluster_2groups(mod,pd.factorize(d.SiteKey)[0],pd.factorize(d.DateKey)[0],use_correction=True)[0]
    vv=np.diag(cov)
    robust["two_way"]=np.sqrt(np.maximum(vv,0))
    out={}
    names=features if fe else ["intercept"]+features
    for i,k in enumerate(names):
        b=float(mod.params[i]);s=float(robust["two_way"][i]) if vv[i]>=0 else None
        out[k]={"beta":b,"site_cluster_se":float(robust["SiteKey"][i]),"date_cluster_se":float(robust["DateKey"][i]),"two_way_cluster_se":s,"approx_95_interval":[b-1.96*s,b+1.96*s] if s is not None else None}
    return {"n":len(d),"sites":int(d.SiteKey.nunique()),"dates":int(d.DateKey.nunique()),"fe":fe,"iterations":it+1,"within_r2":float(mod.rsquared),"terms":out}
def main():
    assert hashlib.sha256(P.read_bytes()).hexdigest()==SHA
    raw=pd.read_csv(P)
    assert len(raw)==1428
    assert raw.BarcodeID.is_unique
    raw["DateKey"]=pd.to_datetime(raw.Date,format="%m/%d/%Y").dt.strftime("%Y-%m-%d")
    raw["Year"]=raw.DateKey.str[:4]
    # Site is author location code; alternative exact-coordinate identity below.
    raw["SiteKey"]=raw.Site.astype(str)
    raw["CoordKey"]=raw.Latitude.astype(str)+"|"+raw.Longitude.astype(str)
    raw["SmallMyotis"]=raw.MYCA+raw.MYYU
    numeric=PREY+COV+list(OUTCOMES.values())+["BatDuration","BugDuration"]
    for c in numeric:raw[c]=pd.to_numeric(raw[c],errors="coerce")
    audits={}
    for out,inputs in [("AquaticPreyRate",["AquaDipCR","AquaTriCR","AquaOtherCR"]),("TerrestrialPreyRate",["TerrMothCR","TerrOtherCR"]),("TotalPreyRate",["AquaticPreyRate","TerrestrialPreyRate"])]:
        z=raw[out]-raw[inputs].sum(axis=1,min_count=len(inputs))
        audits[out]={"n":int(z.notna().sum()),"max_abs_diff":float(z.abs().max()),"nonzero_at_1e6":int((z.abs()>1e-6).sum())}
    valid=raw[numeric].notna().all(axis=1)&(raw[PREY+list(OUTCOMES.values())]>=0).all(axis=1)&(raw.BatDuration>0)&(raw.BugDuration>0)&raw.Site.notna()&raw.YearMonth.notna()&raw.BatCollector.notna()
    d=raw.loc[valid].copy()
    assert len(d)>1000
    for k in PREY:d["L_"+k]=np.log1p(d[k])/math.log(2)
    d["L_AquaNonDip"]=np.log1p(d.AquaTriCR+d.AquaOtherCR)/math.log(2)
    d["AquaShare10"]=np.where(d.TotalPreyRate>0,10*d.AquaticPreyRate/d.TotalPreyRate,np.nan)
    d["Start30"]=d.MinStartPostSunset/30
    d["Temp5"]=d.DailyTemp/5
    d["Jul30"]=(d.Jul-180)/30
    d["Jul30sq"]=d.Jul30**2
    for name,c in OUTCOMES.items():d[name]=np.log1p(d[c]/d.BatDuration)
    controls=["Start30","Temp5","Jul30","Jul30sq"]
    fs={"aquatic_terrestrial":["L_AquaticPreyRate","L_TerrestrialPreyRate"],"disjoint_prey":["L_AquaDipCR","L_AquaNonDip","L_TerrMothCR","L_TerrOtherCR"],"fixed_total_composition":["L_TotalPreyRate","AquaShare10"]}
    results={}
    for name in OUTCOMES:
        for spec,p in fs.items():
            dd=d.dropna(subset=p)
            results[name+"_"+spec]=fit(dd,p+controls,name,["SiteKey","YearMonth","BatCollector"])
    # Sensitivities for the planned two-prey and disjoint-prey contrasts:
    # omit observer FE, exact-coordinate FE, and hold out each year in turn.
    sens={}
    for name in OUTCOMES:
        for spec in ["aquatic_terrestrial","disjoint_prey"]:
            p=fs[spec]+controls
            k=name+"_"+spec
            alt=d.copy();alt["SiteKey"]=alt.CoordKey
            sens[k]={"no_collector_FE":fit(d,p,name,["SiteKey","YearMonth"]),
                     "exact_coordinate_FE":fit(alt,p,name,["SiteKey","YearMonth","BatCollector"]),
                     "leave_year_out":{y:fit(d[d.Year!=y],p,name,["SiteKey","YearMonth","BatCollector"]) for y in sorted(d.Year.unique())}}
    source={"n_raw":len(raw),"n_complete":len(d),"sites_author_code":int(raw.Site.nunique()),"exact_coordinates":int(raw.CoordKey.nunique()),"dates":int(raw.DateKey.nunique()),"collectors":int(raw.BatCollector.nunique()),"zero_total_prey":int((d.TotalPreyRate==0).sum()),"prey_arithmetic":audits,"missing":{c:int(raw[c].isna().sum()) for c in numeric},"total_calls":int(raw.TotalCalls.sum()),"small_myotis_calls":int(raw.SmallMyotis.sum()),"canyon_bat_calls":int(raw.PAHE.sum())}
    out={"source_sha256":SHA,"source_doi":"10.5066/P9R3HLVZ","source_audit":source,"models":results,"sensitivity":sens,"estimand":"OLS of natural log(1+calls/hour); prey predictors log2(1+catch/hour). Beta per doubling of 1+catch/hour, not raw prey count; composition per 10pp aquatic share at fixed total catch rate. Within site/calendar month/collector; timing, temperature and ordinal date controls. Site and date clustered approximate intervals, no adjustment for absorbed-FE degrees of freedom, not original Bayesian model. Exploratory, one river programme; all capture-rate observations not independent, acoustic calls not animals or consumption; no light manipulation or pollination measurements. No causal effect or actual predation probability."}
    (ROOT/"prey_activity_summary.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    print("PREY_ACTIVITY "+json.dumps(out,allow_nan=False))
if __name__=="__main__":main()
