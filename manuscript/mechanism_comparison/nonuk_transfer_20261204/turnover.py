"""Partition shifts in documented species composition across comparable survey days."""
import argparse
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import xarray as xr
from scipy import sparse, stats
from scipy.sparse.csgraph import connected_components
from screen import archived, verify, MAIN, OUT


def climate(days,geo,cache):
    sites=geo.set_index("unit_id").loc[days.unit_id.unique()]
    for name,file,scale in [("air","air.mon.mean.nc",1),("rain","prate.sfc.mon.mean.nc",86400)]:
        var="prate" if name=="rain" else "air"
        with xr.open_dataset(cache/file) as ds:
            a=ds[var].sel(time=slice("1992","2024")).load()
        a=xr.concat([a,a.isel(lon=[0]).assign_coords(lon=[360.])],dim="lon")
        s=a.sel(lat=xr.DataArray(sites.latitude.values,dims="point"),
                lon=xr.DataArray(sites.longitude.values%360,dims="point"),method="nearest").transpose("point","time")
        t=pd.DatetimeIndex(s.time.values)
        month=pd.Index(t.year*100+t.month).get_indexer(days.y.astype(int)*100+days.m)
        assert (month>=0).all()
        days[name]=s.values[sites.index.get_indexer(days.unit_id),month]*scale
    assert days[["air","rain"]].notna().all().all()


def inputs(work):
    verify(work/"annual.duckdb","da0809e88e704ab466a0fa6b35c03f38387de02d1b4b040e25fc5e74e80b1235")
    geo=pd.read_csv(OUT/"geographic_assignment.csv").query("domain!='excluded'")
    traits=archived(MAIN,"results/all_species_forest/decline_traits/moisture_evidence.csv.gz")[["sp","indicator"]].dropna()
    assert traits.sp.is_unique
    with duckdb.connect(str(work/"annual.duckdb"),read_only=True) as c:
        c.register("places",geo[["unit_id","domain","ADMIN"]])
        c.register("taxa",traits)
        c.execute("""create temp table history as select ys.*,p.domain,p.ADMIN from year_surveys ys
            join places p using(unit_id) where y between 1992 and 2024
            qualify count(*) over(partition by site)>=5 and
            max(y) over(partition by site)-min(y) over(partition by site)>=20""")
        c.execute("""create temp table endpoint as select h.site,h.unit_id,h.block,h.ADMIN,h.domain,
            s.y,s.m,s.d,h.dn,s.richness,cast(s.y as integer)*10000+cast(s.m as integer)*100+s.d as stamp
            from survey_days s join history h using(site,y) where s.richness>=5
            qualify row_number() over(partition by s.site,s.y,s.m order by abs(s.d-15),s.d)=1""")
        days=c.sql("select * from endpoint order by site,m,y").df()
        # First record anywhere in this source/site's available calendar history, in any month.
        sets=c.sql("""with dat as (
            select det.site,det.y,det.m,det.d,det.sp,
            min(cast(det.y as integer)*10000+cast(det.m as integer)*100+det.d) over(partition by det.site,det.sp) as first_seen
            from detections det semi join (select distinct site from history) using(site)
            semi join taxa using(sp) where det.y between 1992 and 2024)
            select e.site,e.stamp,dat.sp,dat.first_seen from dat join endpoint e using(site,y,m,d)
            order by e.site,e.stamp""").df()
    assert not days.duplicated(["site","m","y"]).any() and not sets.duplicated(["site","stamp","sp"]).any()
    climate(days,geo,work/"ncep")
    wet=set(traits.loc[traits.indicator>7,"sp"]); others=set(traits.sp)-wet
    vec=archived(MAIN,"results/all_species_forest/wet_reproduction/species.csv")
    synd=vec["Pollination syndrome"].fillna("")
    wind=synd.str.contains("wind-pollination",regex=False); insect=synd.str.contains("insect-pollination",regex=False)
    i=set(vec.loc[insect&~wind,"sp"])&wet; w=set(vec.loc[wind&~insect,"sp"])&wet
    partners=archived(MAIN,"results/all_species_forest/wet_partner_composition/species.csv")
    documented=set(partners.loc[partners.visitors_documented.gt(0)&~partners.shared_accepted_name_excluded,"sp"])&i
    linked=set(vec.loc[vec.moth_spider_any.eq(True),"sp"])&documented
    be=set(pd.read_csv(OUT/"regional_screens.csv").query("domain=='Belgium' and candidate").sp)&wet
    evaluated=set(pd.read_csv(OUT/"regional_screens.csv").query("domain=='Belgium'").sp)
    tests={"wet_vs_other":(wet,others),"wet_insect_vs_wind":(i,w),
           "insect_spider_link_vs_no_documented_link":(linked,documented-linked),
           "Belgian_candidate_vs_other_wet":(be,(wet&evaluated)-be)}
    return days,sets,tests


def pairs(work):
    days,sets,tests=inputs(work)
    rows=[]; contributions={}
    for site,g in sets.groupby("site",sort=False):
        contributions[site]={int(date):dict(zip(v.sp,v.first_seen)) for date,v in g.groupby("stamp",sort=False)}
    for (site,month),series in days.groupby(["site","m"],sort=False):
        series=list(series.itertuples(index=False))
        histories=contributions.get(site,{})
        for a,b in zip(series,series[1:]):
            gap=b.y-a.y
            if not 1<=gap<=5: continue
            old=histories.get(a.stamp,{}); now=histories.get(b.stamp,{})
            for case,(one,two) in tests.items():
                if case.startswith("Belgian_candidate") and b.domain!="external": continue
                a1=one.intersection(old);a2=two.intersection(old)
                b1=one.intersection(now);b2=two.intersection(now)
                if not a1 or not a2 or not (b1 or b2):continue
                p=len(a1)/(len(a1)+len(a2));den=len(b1)+len(b2)
                new=(b1|b2)-(a1|a2);lost=(a1|a2)-(b1|b2)
                first={sp for sp in new if now[sp]>a.stamp}
                def contribution(group):
                    return 100*(len(group&one)-p*len(group))/den
                net=100*(len(b1)/den-p); f=contribution(first);r=contribution(new-first);l=-contribution(lost)
                assert abs(net-f-r-l)<1e-10
                rows.append(dict(comparison=case,domain=b.domain,country=b.ADMIN,site=site,unit_id=b.unit_id,
                                 block=b.block,month=month,start=a.stamp,end=b.stamp,year=b.y,gap=gap,
                                 day_shift=b.d-a.d,log_richness_ratio=np.log(b.richness/a.richness),
                                 light_10DN=(b.dn-a.dn)/10,avg_light=(a.dn+b.dn)/20,
                                 temperature=b.air-a.air,rain=b.rain-a.rain,
                                 old_one=len(a1),old_two=len(a2),end_one=len(b1),end_two=len(b2),
                                 rec_one=len(a1&b1),rec_two=len(a2&b2),first_one=len(first&one),first_two=len(first&two),
                                 net=net,first=f,returning=r,loss=l,
                                 redetection=100*(len(a1&b1)/len(a1)-len(a2&b2)/len(a2))))
    panel=pd.DataFrame(rows)
    panel.to_csv(OUT/"survey_pairs.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    return panel


def supported(frame):
    d=frame.copy()
    d["series"]=d.site.astype(str)+"_"+d.month.astype(str)
    d["country_year"]=d.country+"_"+d.year.astype(str)
    while len(d):
        keep=np.ones(len(d),dtype=bool)
        for col in ["series","country_year"]:
            keep&=d.groupby(col)[col].transform("size").gt(1).to_numpy()
        if keep.all():break
        d=d.loc[keep]
    return d


def model(frame,effort=True):
    d=supported(frame)
    support=dict(pairs_available=len(frame),pairs=len(d),sites=d.unit_id.nunique(),blocks=d.block.nunique(),
                 countries=d.country.nunique(),bright_pairs=int(d.light_10DN.gt(0).sum()),
                 dim_pairs=int(d.light_10DN.lt(0).sum()))
    if len(d)<2 or support["blocks"]<3:return [dict(outcome="all",status="insufficient_support",**support)]
    outcomes=["redetection","net","first","returning","loss"]
    controls=["light_10DN","avg_light","temperature","rain","gap","day_shift"]
    if effort:controls.append("log_richness_ratio")
    w=1/d.groupby("unit_id").unit_id.transform("size").to_numpy()
    z=d[controls+outcomes].to_numpy(float)
    groups=[pd.factorize(d[var])[0] for var in ["series","country_year"]]
    for _ in range(3000):
        previous=z.copy()
        for g in groups:
            denom=np.bincount(g,weights=w)
            s=np.zeros((len(denom),z.shape[1]));np.add.at(s,g,w[:,None]*z)
            z-=s[g]/denom[g,None]
        if np.max(abs(z-previous))<1e-9:break
    else:raise ValueError("Absorption did not converge")
    x=z[:,:len(controls)];y=z[:,len(controls):]
    xw=x*np.sqrt(w[:,None])
    # If collinear nuisance variables exist, test whether the light contrast alone is estimable.
    rank=np.linalg.matrix_rank(xw,tol=1e-7)
    if rank<=np.linalg.matrix_rank(xw[:,1:],tol=1e-7):
        return [dict(outcome="all",status="light_not_estimable",**support)]
    ng,nt=[v.max()+1 for v in groups]
    pairgraph=sparse.coo_matrix((np.ones(len(d)),(groups[0],ng+groups[1])),shape=(ng+nt,ng+nt))
    components=connected_components(pairgraph,directed=False,return_labels=False)
    df=len(d)-(ng+nt-components)-rank
    if df<=0:return [dict(outcome="all",status="no_residual_df",**support)]
    inv=np.linalg.pinv(x.T@(w[:,None]*x),rcond=1e-12)
    beta=inv@x.T@(w[:,None]*y)
    err=y-x@beta
    cluster=pd.factorize(d.block)[0]; k=support["blocks"]
    influence=w*(x@inv[:,0]);scores=np.zeros((k,len(outcomes)))
    np.add.at(scores,cluster,influence[:,None]*err)
    se=np.sqrt((scores*scores).sum(axis=0)*k/(k-1)*(len(d)-1)/df)
    half=stats.t.ppf(.975,k-1)*se
    assert np.isclose(beta[0,1],beta[0,2:].sum(),atol=1e-6)
    return [dict(outcome=o,status="estimated",effect=b,low=b-h,high=b+h,**support) for o,b,h in zip(outcomes,beta[0],half)]


def summarize(panel):
    results=[]
    panel.groupby(["domain","comparison","country"]).agg(pairs=("site","size"),sites=("unit_id","nunique"),
                 blocks=("block","nunique")).to_csv(OUT/"turnover_coverage.csv")
    for (domain,case),g in panel.groupby(["domain","comparison"]):
        for effort in [True,False]:
            for r in model(g,effort):
                results.append(dict(domain=domain,comparison=case,effort_adjusted=effort,**r))
    result=pd.DataFrame(results)
    result.to_csv(OUT/"turnover_tests.csv",index=False)
    print(result[result.effort_adjusted & result.outcome.isin(["all","redetection","first","net"])].to_string(index=False))
    # On identical survey pairs only, compare separately defined response groups.
    shared=[]
    key=["site","start","end"]
    routes=["wet_vs_other","wet_insect_vs_wind","insect_spider_link_vs_no_documented_link"]
    for domain,g in panel[panel.comparison.isin(routes)].groupby("domain"):
        both=g.groupby(key).comparison.nunique().loc[lambda n:n==len(routes)].reset_index()[key]
        for case,group in g.merge(both,on=key,validate="m:1").groupby("comparison"):
            for r in model(group,True):
                shared.append(dict(domain=domain,comparison=case,**r))
    pd.DataFrame(shared).to_csv(OUT/"same_pairs_tests.csv",index=False)
    influence=[]
    focal=panel.query("domain=='external' and comparison=='wet_vs_other'")
    eligible=supported(focal)
    for code in sorted(eligible.country.unique()):
        for r in model(focal[focal.country.ne(code)],True):
            influence.append(dict(omitted=code,**r))
    pd.DataFrame(influence).to_csv(OUT/"country_influence.csv",index=False)
    coverage=[]
    for (domain,case),group in panel.groupby(["domain","comparison"]):
        for country,g in supported(group).groupby("country"):
            coverage.append(dict(domain=domain,comparison=case,country=country,sites=g.unit_id.nunique(),
                blocks=g.block.nunique(),pairs=len(g),min_year=(g.start//10000).min(),max_year=g.year.max(),
                median_light_change=g.light_10DN.median()*10))
    pd.DataFrame(coverage).to_csv(OUT/"fitted_coverage.csv",index=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract",type=Path)
    args=parser.parse_args()
    summarize(pairs(args.extract) if args.extract else pd.read_csv(OUT/"survey_pairs.csv.gz"))
