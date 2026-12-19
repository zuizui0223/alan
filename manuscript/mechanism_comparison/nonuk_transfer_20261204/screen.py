"""Two independent geographical screens using the original broad RF candidate rule."""
import argparse
import hashlib
import subprocess
from io import BytesIO
from pathlib import Path

import duckdb
import geopandas as gp
import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import BallTree

OUT=Path(__file__).resolve().parent
REPO=OUT.parents[2]
MAIN="23f35623462287c686cfb878bffab94318a5696a"
OLD="b7803708efbec51bd651ab8007ca24662205a998"
BASE="light0 temp_mean rain_mean built0 effort log_days_trend start_year span years island spring_shift summer_shift autumn_shift".split()
FEATURES=BASE+["light","temperature","precipitation","built"]


def archived(ref,path):
    b=subprocess.check_output(["git","show",f"{ref}:{path}"],cwd=REPO)
    return pd.read_csv(BytesIO(b),compression="gzip" if path.endswith(".gz") else None)


def verify(path,digest):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(4*1024**2),b""):
            h.update(chunk)
    if h.hexdigest()!=digest:
        raise ValueError(f"Unexpected source hash: {path.name}")


def prepare(work):
    data=work/"all_species_rf_sites.parquet"
    verify(data,"dd0efe3aad313fbbdcdab1a6ed60b3937abee58cbe223be6f8c8e5f09627a290")
    verify(work/"countries.zip","5fed433373581fa648920435f937d95f2d3c0200e067409c6478dcdf1b853139")
    f=pd.read_parquet(data)
    assert len(f)==997687 and not f.duplicated(["unit_id","sp"]).any()
    with duckdb.connect(str(work/"annual.duckdb"),read_only=True) as c:
        xy=c.sql("select distinct unit_id,longitude,latitude from geo").df()
    p=f[["unit_id","block"]].drop_duplicates().merge(xy,on="unit_id",validate="1:1")
    shapes=gp.read_file(work/"countries.zip")[["ADMIN","SOVEREIGNT","CONTINENT","geometry"]]
    p=gp.sjoin(gp.GeoDataFrame(p,geometry=gp.points_from_xy(p.longitude,p.latitude),crs=4326),
               shapes,predicate="within",how="left").drop(columns=["geometry","index_right"])
    assert p.unit_id.is_unique and len(p)==5360
    bel=p.ADMIN.eq("Belgium")
    coords=np.deg2rad(p[["latitude","longitude"]].to_numpy())
    p["nearest_train_km"]=BallTree(coords[bel],metric="haversine").query(coords,k=1)[0][:,0]*6371.0088
    outside=p.ADMIN.notna()&~bel&~p.SOVEREIGNT.eq("United Kingdom")&~p.ADMIN.isin(["United Kingdom","Isle of Man","Jersey","Guernsey"])
    valid=outside&~p.block.isin(p.loc[bel,"block"])&p.nearest_train_km.ge(100)
    p["domain"]=np.select([bel,valid],["Belgium","external"],default="excluded")
    p["cell"]=(np.floor((p.longitude+180)/5)*100+np.floor((p.latitude+90)/5)).astype(int)
    p.to_csv(OUT/"geographic_assignment.csv",index=False)
    assert not set(p.loc[valid,"block"])&set(p.loc[bel,"block"])
    return f,p


def evaluate(sp,d):
    d=d.sort_values("unit_id")
    x=d[FEATURES].to_numpy(dtype=float); y=d.change.to_numpy(); b=d.block.to_numpy()
    if np.ptp(y)<1e-9:
        return dict(sp=sp,status="constant_response")
    _,inv,n=np.unique(b,return_inverse=True,return_counts=True)
    weight=1/n[inv]; j=FEATURES.index("light"); keep=np.arange(len(FEATURES))!=j
    err=np.zeros(3); total=0.; mass=0.
    for k,(tr,te) in enumerate(GroupKFold(min(5,len(n))).split(x,y,b)):
        xt=x[te]; w=weight[te]; err[0]+=w@((y[te]-y[tr].mean())**2)
        for pos,mask in [(1,np.ones(len(FEATURES),dtype=bool)),(2,keep)]:
            model=RandomForestRegressor(n_estimators=24,min_samples_leaf=min(5,max(1,len(tr)//12)),random_state=293+k)
            model.fit(x[tr][:,mask],y[tr])
            err[pos]+=w@((y[te]-model.predict(xt[:,mask]))**2)
            if pos==1:
                edges=np.unique(np.quantile(x[tr,j],np.linspace(0,1,6)))
                lefts=[];rights=[];weights=[]
                for a,bval in zip(edges[:-1],edges[1:]):
                    use=(xt[:,j]>=a)&((xt[:,j]<bval)|((bval==edges[-1])&(xt[:,j]==bval)))
                    if not use.any(): continue
                    left=xt[use].copy();right=left.copy();left[:,j]=a;right[:,j]=bval
                    lefts.append(left);rights.append(right);weights.append(w[use]/(bval-a))
                    mass+=w[use].sum()
                if lefts:
                    before,after=np.split(model.predict(np.vstack(lefts+rights)),2)
                    total+=np.concatenate(weights)@(after-before)
    if err[0]<=1e-10:return dict(sp=sp,status="constant_baseline")
    response=total/mass if mass else np.nan
    bright=d.light>1e-8
    mean=d.loc[bright,"change"].mean()
    skill=1-err[1]/err[0];gain=(err[2]-err[1])/err[0]
    return dict(sp=sp,status="evaluated",observed_at_brightening=mean,light_response=response,
                gain_light=gain,skill=skill,candidate=bool(mean<0 and response<0 and gain>0 and skill>0))


def run(work,jobs):
    f,p=prepare(work)
    old=archived(OLD,"results/all_species_forest/all_species.csv.gz").set_index("sp")
    for sp in old.query("status=='evaluated' and sites>=80").index[:3]:
        r=evaluate(sp,f[f.sp.eq(sp)].dropna(subset=FEATURES+["change"]))
        keys=["observed_at_brightening","light_response","gain_light","skill"]
        np.testing.assert_allclose([r[k] for k in keys],old.loc[sp,keys].astype(float),atol=1e-8,rtol=1e-7)
    traits=archived(MAIN,"results/all_species_forest/decline_traits/moisture_evidence.csv.gz")[["sp","indicator","species"]]
    # The intersection is defined only by measurement availability and site support, without signs or candidate labels.
    d=f.dropna(subset=FEATURES+["change"]).merge(p[["unit_id","domain","cell","ADMIN"]],on="unit_id",validate="m:1")
    d=d[d.domain.ne("excluded")].merge(traits.dropna(subset=["indicator"]),on="sp",validate="m:1")
    d["bright"]=d.light.gt(1e-8)
    support=d.groupby(["sp","domain"]).agg(n=("unit_id","size"),blocks=("block","nunique"),
                                         n_bright=("bright","sum"),island_share=("island","mean")).reset_index()
    support["eligible"]=(support.n>=10)&(support.blocks>=3)&(support.n_bright>=3)&((support.n-support.n_bright)>=3)
    good=support[support.eligible].groupby("sp").size().loc[lambda z:z==2].index
    support.to_csv(OUT/"screen_support.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    d=d[d.sp.isin(good)]
    metadata=d.groupby(["domain","sp","cell"]).size().reset_index(name="count").sort_values(
        ["domain","sp","count","cell"],ascending=[True,True,False,True]).drop_duplicates(["domain","sp"])
    print(f"Testing {len(good)} species in each independent domain across {len(d)} species-site records.",flush=True)
    tasks=list(d.groupby(["domain","sp"],sort=True))
    with parallel_config(backend="loky",inner_max_num_threads=1):
        fits=Parallel(n_jobs=jobs,batch_size=4)(delayed(evaluate)(sp,g) for (_,sp),g in tasks)
    result=pd.DataFrame([dict(domain=domain,**row) for ((domain,sp),_),row in zip(tasks,fits)])
    result=result.merge(support,on=["sp","domain"],validate="1:1").merge(metadata[["domain","sp","cell"]],validate="1:1")
    result=result.merge(traits,on="sp",validate="m:1")
    result.to_csv(OUT/"regional_screens.csv",index=False)
    print(result.groupby(["domain","status"]).size().to_string(),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--jobs",type=int,default=8)
    args=parser.parse_args()
    run(args.work,args.jobs)
