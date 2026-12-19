"""Verify submitted aggregate evidence without original coordinates or species IDs."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy.stats import t, fisher_exact

BINS=["le3","gt3_le5","gt5_le7","gt7_le9","gt9"]
MODELS=["water_proximity","initial_surface_water","surface_water_change",
        "insect_pollination_record","self_incompatibility_record","moth_pollen_record",
        "moth_spider_link_record","all_proxies"]

def matched(g):
    n=g.n_candidate.sum()
    return dict(candidates=int(n),references=int(g.n_reference.sum()),strata=len(g),
        candidate_mean=float(g.sum_candidate.sum()/n),
        reference_mean=float((g.n_candidate*g.sum_reference/g.n_reference).sum()/n),
        difference=float((g.sum_candidate-g.n_candidate*g.sum_reference/g.n_reference).sum()/n))

def cover(g):
    n=int(g.n.sum()); G=len(g)
    xb=g.sx.sum()/n;yb=g.sy.sum()/n
    xx=g.sxx.sum()-n*xb*xb
    b=(g.sxy.sum()-n*xb*yb)/xx;a=yb-b*xb
    score=(g.sxy-xb*g.sy-a*(g.sx-g.n*xb)-b*(g.sxx-xb*g.sx))/xx
    se=np.sqrt(G/(G-1)*(n-1)/(n-2)*np.sum(score**2))
    half=t.ppf(.975,G-1)*se
    return dict(n=n,clusters=G,slope=float(b),se=float(se),low=float(b-half),high=float(b+half))

def losses(g):
    rng=np.random.default_rng(20261202)
    draws=rng.integers(len(g),size=(5000,len(g)))
    baseline=g.baseline.to_numpy()
    result=dict(n=int(g.n.sum()),blocks=len(g),baseline_mse=float(baseline.sum()/g.n.sum()),models={})
    for name in MODELS:
        loss=g[name].to_numpy()
        gains=100*(baseline-loss)[draws].sum(axis=1)/baseline[draws].sum(axis=1)
        result["models"][name]=dict(relative_gain_pct=float(100*(baseline-loss).sum()/baseline.sum()),
             low=float(np.quantile(gains,.025)),high=float(np.quantile(gains,.975)))
    return result

def run(folder):
    read=lambda name:pd.read_csv(folder/name)
    g=read("moisture_strata.csv")
    m=matched(g)
    n=g.n_candidate.sum()
    c=np.array([g["candidate_"+b].sum()/n*100 for b in BINS])
    r=np.array([(g.n_candidate*g["reference_"+b]/g.n_reference).sum()/n*100 for b in BINS])
    np.testing.assert_allclose(c.sum(),100,atol=1e-9)
    np.testing.assert_allclose(r.sum(),100,atol=1e-9)
    m["above7"]=[float(c[-2:].sum()),float(r[-2:].sum())]
    m["distribution_candidate_pct"]=c.tolist();m["distribution_reference_pct"]=r.tolist()
    region=g.groupby("region",sort=False).n_candidate.sum().sort_values(ascending=False)
    m["without_two_largest_regions"]=matched(g[~g.region.isin(region.index[:2])])["difference"]
    geo={k:matched(d) for k,d in read("geographical_strata.csv").groupby("comparison",sort=False)}
    uk={k:cover(d) for k,d in read("uk_cluster_moments.csv").groupby("scope",sort=False)}
    direction=read("uk_wetland_direction.csv")
    direction["mean"]=direction.sum_relative_change/direction.n
    x=read("geographical_candidate_overlap.csv").iloc[0]
    odds,p=fisher_exact([[int(x.both),int(x.belgium_only)],[int(x.external_only),int(x.neither)]])
    result=dict(moisture=m,geography=geo,uk=uk,uk_wetland_direction=direction.to_dict("records"),
                overlap=dict(both=int(x.both),fisher_p=float(p)),
                site_prediction=losses(read("site_prediction_block_losses.csv")))
    # All numerical anchors are from the archived manuscript outputs. No
    # searches for new effects, models, reference groups or cutoffs.
    assert (m["candidates"],m["references"],m["strata"])==(158,1419,49)
    np.testing.assert_allclose([m["difference"],*m["above7"],m["without_two_largest_regions"]],
       [.5922104455502862,35.44303797468355,22.25893201057267,.335],atol=.00051)
    assert len(region)==12
    for name,value in [("Belgium_all",-.13155140484184144),("external_all",.7772038551851858),
                       ("Belgium_decliners",-.4489179114271765),("external_decliners",.6652344877344872),
                       ("Denmark_all",-1.055891690009337),("beyond_Denmark_all",1.2058380771663506),
                       ("Denmark_decliners",-1.2772727272727271),("beyond_Denmark_decliners",1.0917605550284628)]:
        np.testing.assert_allclose(geo[name]["difference"],value,atol=1e-10)
    assert result["overlap"]["both"]==3
    np.testing.assert_allclose(p,.602,atol=.00051)
    assert uk["all"]["n"]==90 and uk["all"]["clusters"]==69
    assert uk["wetland"]["n"]==37 and uk["wetland"]["clusters"]==31
    np.testing.assert_allclose([uk["all"]["slope"],uk["wetland"]["slope"],uk["wetland"]["low"],uk["wetland"]["high"]],
        [.01388954609183311,-.009408750141544943,-1.8268499369758555,1.8080324366927656],atol=1e-8)
    b=direction[direction.direction.eq("increase")].iloc[0]
    assert b.n==6 and b.negative==5
    np.testing.assert_allclose(b["mean"],-10.13936507936508,atol=1e-9)
    loss=result["site_prediction"];assert loss["n"]==1109 and loss["blocks"]==52
    np.testing.assert_allclose(loss["baseline_mse"],65.64,atol=.0051)
    target=[.31,-.25,-.80,-.54,-.13,-.39,.32,-1.86]
    np.testing.assert_allclose([loss["models"][k]["relative_gain_pct"] for k in MODELS],target,atol=.0051)
    print(json.dumps(result,indent=2))
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("folder",type=Path,nargs="?",default=Path(__file__).resolve().parent)
    args=p.parse_args();run(args.folder)
