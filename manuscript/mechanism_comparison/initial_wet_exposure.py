"""Do places with a higher initial share of wet plants subsequently brighten more?"""
import sys
import duckdb
import numpy as np
import pandas as pd
from scipy.stats import t
from compare import OUT,table


def extract(db_path):
    traits=table("decline_traits/moisture_evidence.csv.gz")[["sp","indicator"]].dropna()
    with duckdb.connect(db_path,read_only=True) as db:
        data=db.sql("""
         with surveys as (select *, min(y) over(partition by site) first_y
           from year_surveys where y between 1999 and 2023
           qualify count(*) over(partition by site)>=5 and max(y) over(partition by site)-first_y>=20),
         initial as (select site,unit_id,block,y first_y,dn initial_dn,visits,richness,
                     countif(indicator>7) wet_n,count(*) scored_n
                     from surveys join year_hits using(site,y) join traits using(sp)
                     where y=first_y group by all),
         change as (select site,count(*) n_after,max(y)-min(y) post_span,
                           10*regr_slope(dn,y) trend
                     from surveys where y>first_y group by site)
         select * from initial join change using(site)
         where n_after>=3 and post_span>=10 order by site
        """).df()
    assert data.site.is_unique and (data.scored_n>=data.wet_n).all()
    data.to_csv(OUT/"initial_wet_exposure_sites.csv.gz",index=False,compression={"method":"gzip","mtime":0})


def estimate(data):
    f=data.groupby("block").filter(lambda x: x.wet_fraction_10.nunique()>1).copy()
    cov=["wet_fraction_10","initial_dn","first_y","n_after","post_span","log_scored","log_visits","log_richness"]
    # Residualise on block to estimate a within-block, series-weighted comparison.
    x=f[cov]-f.groupby("block")[cov].transform("mean")
    y=f.trend-f.groupby("block").trend.transform("mean")
    X=x.to_numpy()
    rank=np.linalg.matrix_rank(X)
    assert rank>np.linalg.matrix_rank(X[:,1:])
    inv=np.linalg.pinv(X)
    beta=inv@y
    v=inv[0]
    score=pd.Series(v*(y.to_numpy()-X@beta)).groupby(f.block.to_numpy()).sum()
    share=pd.Series(v**2).groupby(f.block.to_numpy()).sum()
    share/=share.sum()
    k=len(score)
    se=np.linalg.norm(score)*np.sqrt(k/(k-1)*(len(f)-1)/(len(f)-k-rank))
    half=t.ppf(.975,k-1)*se
    return dict(estimate=beta[0],low=beta[0]-half,high=beta[0]+half,series=len(f),
                coordinates=f.unit_id.nunique(),blocks=k,effective_blocks=1/(share@share))


if __name__=="__main__":
    if len(sys.argv)>1:
        extract(sys.argv[1])
    g=pd.read_csv(OUT/"initial_wet_exposure_sites.csv.gz")
    g["wet_fraction_10"]=10*g.wet_n/g.scored_n
    for col,src in [("log_scored","scored_n"),("log_visits","visits"),("log_richness","richness")]:
        g[col]=np.log(g[src])
    result=estimate(g)
    omit=[estimate(g[g.block!=b])["estimate"] for b in g.block.unique()]
    result.update(omit_min=min(omit),omit_max=max(omit))
    pd.DataFrame([result]).to_csv(OUT/"initial_wet_exposure_result.csv",index=False)
    print(len(g),result)
