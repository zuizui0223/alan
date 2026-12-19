"""Exploratory check of geographical concentration within the evaluation domain."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from sklearn.neighbors import BallTree
from screen import OUT, FEATURES, evaluate
from compare_screens import matched


def run(work,jobs):
    g=pd.read_csv(OUT/"geographic_assignment.csv").query("domain=='external'").copy()
    biggest=g.ADMIN.value_counts().index[0]
    assert biggest=="Denmark"
    inside=g.ADMIN.eq(biggest)
    xy=np.deg2rad(g[["latitude","longitude"]])
    km=BallTree(xy[inside],metric="haversine").query(xy,k=1)[0][:,0]*6371.0088
    far=~inside&~g.block.isin(g.loc[inside,"block"])&(km>=100)
    g["area"]=np.select([inside,far],[biggest,"beyond_Denmark"],default="buffer")
    names=pd.read_csv(OUT/"external_species.csv")[["sp","species","indicator"]]
    data=pd.read_parquet(work/"all_species_rf_sites.parquet").dropna(subset=FEATURES+["change"])
    data=data.merge(g[g.area.ne("buffer")][["unit_id","area","cell"]],on="unit_id",validate="m:1")
    data=data.merge(names,on="sp",validate="m:1")
    data["bright"]=data.light.gt(1e-8)
    support=data.groupby(["area","sp"]).agg(n=("unit_id","size"),blocks=("block","nunique"),
                bright=("bright","sum"),island_share=("island","mean")).reset_index()
    elig=support.query("n>=10 and blocks>=3 and bright>=3 and n-bright>=3").groupby("sp").size().eq(2)
    data=data[data.sp.isin(elig[elig].index)]
    dominant=data.groupby(["area","sp","cell"]).size().reset_index(name="size").sort_values(
        ["area","sp","size","cell"],ascending=[True,True,False,True]).drop_duplicates(["area","sp"])
    tasks=list(data.groupby(["area","sp"],sort=True))
    with parallel_config(backend="loky",inner_max_num_threads=1):
        fits=Parallel(n_jobs=jobs,batch_size=4)(delayed(evaluate)(sp,d) for (_,sp),d in tasks)
    out=pd.DataFrame([dict(area=area,**r) for ((area,sp),_),r in zip(tasks,fits)])
    out=out.merge(support,on=["area","sp"],validate="1:1").merge(dominant[["area","sp","cell"]],validate="1:1").merge(names,on="sp",validate="m:1")
    out.to_csv(OUT/"external_subarea_screens.csv",index=False)
    assert out.status.eq("evaluated").all()
    results=[]
    for area,d in out.groupby("area"):
        for label,e in [("all",d),("other_decliners",d[d.observed_at_brightening<0])]:
            results.append(dict(area=area,universe=len(d),reference=label,**matched(e,"candidate","indicator")))
    results=pd.DataFrame(results)
    results.to_csv(OUT/"external_subarea_comparisons.csv",index=False)
    print(results.to_string(index=False))
    table=out.pivot(index="sp",columns="area",values="candidate")
    print(pd.crosstab(table.Denmark,table.beyond_Denmark))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path);parser.add_argument("--jobs",type=int,default=8)
    args=parser.parse_args();run(args.work,args.jobs)
