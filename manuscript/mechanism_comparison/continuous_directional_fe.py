"""Independent Python replay of the threshold-free directional FE analysis.

Inputs are the frozen aggregate survey and satellite files, not species-level records.
Run: python continuous_directional_fe.py
Outputs independent replay + leave-one-block sensitivity, not replacement of JS archive.
"""
from pathlib import Path
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t

OUT=Path(__file__).resolve().parent
REV="0b7eac0fefc1eb37af9a993b8426061a194b9df6"
FILES={"complete_light_history.csv.gz":"19b52d1b0c0fb3e912e89f5123daf28237b719fa",
       "unselected_annual_panel.csv.gz":"18254eb9c334de78c760bdbae46d61a222374863"}
CTRL=["age","visit0","visit1","spring0","spring1","summer0","summer1","autumn0","autumn1",
      "pre_air","post_air","pre_prate","post_prate","pastair0","pastair1","pastprate0","pastprate1"]

def source(name):
    path=REV+":manuscript/mechanism_comparison/"+name
    assert subprocess.check_output(["git","rev-parse",path],cwd=OUT).decode().strip()==FILES[name]
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",path],cwd=OUT)),compression="gzip")

def events():
    h,p=[source(name) for name in FILES]
    assert len(h)==46112 and h.unit_id.nunique()==1441
    assert len(p)==11110 and p.site.nunique()==1443
    assert not h.duplicated(["unit_id","y"]).any() and not p.duplicated(["site","y"]).any()
    assert h.groupby("unit_id").y.apply(lambda z:sorted(z)==list(range(1992,2024))).all()
    h=h.sort_values(["unit_id","y"])
    for k in ["dn","air","prate"]:
        h["past_"+k]=h.groupby("unit_id")[k].transform(lambda s:s.shift().rolling(5,min_periods=5).mean())
    p=p.merge(h[["unit_id","y","dn","past_dn","past_air","past_prate"]].rename(columns={"dn":"history_dn"}),
              on=["unit_id","y"],validate="m:1")
    assert p.dn.eq(p.history_dn).all()
    p["start"]=p.groupby("site").y.transform("min")
    assert p.visits.gt(0).all() and p.nw.gt(0).all() and p.no_wet.gt(0).all()
    for v,num,den in [("wet","hw","nw"),("other","hn","no_wet"),("insect","hi","ni"),("wind","hv","nv")]:
        p[v]=100*p[num]/(p[den].where(p[den].gt(0))*p.visits)
        assert p[v].dropna().between(0,100+1e-8).all()
    a=p[p.y-5>p.start].copy()
    b=p.copy();b["y"]-=5
    d=a.merge(b,on=["site","unit_id","block","y"],suffixes=("_pre","_post"),validate="1:1")
    for k in ["nw","no_wet","ni","nv"]:assert d[k+"_pre"].eq(d[k+"_post"]).all()
    e=pd.DataFrame(dict(site=d.site,unit_id=d.unit_id,block=d.block,pre=d.y,post=d.y+5,
        dn0=d.past_dn_pre,dn1=d.past_dn_post,age=np.log1p(d.y-d.start_pre),
        visit0=np.log(d.visits_pre),visit1=np.log(d.visits_post),pre_air=d.air_pre,post_air=d.air_post,
        pre_prate=d.prate_pre,post_prate=d.prate_post,pastair0=d.past_air_pre,pastair1=d.past_air_post,
        pastprate0=d.past_prate_pre,pastprate1=d.past_prate_post))
    for k in ["spring","summer","autumn"]:
        e[k+"0"]=d[k+"_pre"];e[k+"1"]=d[k+"_post"]
    for k in ["wet","other","insect","wind"]:e[k]=d[k+"_post"]-d[k+"_pre"]
    e["gap"]=e.wet-e.other;e["vector"]=e.insect-e.wind
    e["delta"]=e.dn1-e.dn0
    e["bright"]=e.delta.clip(lower=0)/10;e["dim"]=(-e.delta).clip(lower=0)/10
    e["mid"]=(e.dn0+e.dn1)/20-4;e["initial"]=e.dn0/10-4
    e["bright_mid"]=e.bright*e.mid;e["dim_mid"]=e.dim*e.mid
    assert np.allclose(e.mid,e.initial+(e.bright-e.dim)/2)
    assert len(e)==1952 and e.site.nunique()==899 and e.block.nunique()==62
    return e

def fit(e,fe,controls,targets,outcomes,label):
    e=e[e.groupby(fe)[fe].transform("size").ge(2)].copy().reset_index(drop=True)
    n=len(e);ng=e[fe].nunique();G=e.block.nunique()
    def demean(z):
        z=pd.DataFrame(z,index=e.index)
        return (z-z.groupby(e[fe]).transform("mean")).to_numpy(float)
    years=pd.get_dummies(e.pre,drop_first=True,dtype=float)
    Z=demean(pd.concat([e[controls],years],axis=1))
    # QR-like two-pass orthogonalization, preserve nuisance priority.
    Q=[]
    for z in Z.T:
        z=z.copy();orig=np.linalg.norm(z)
        if orig<1e-10:continue
        for _ in range(2):
            for q in Q:z-=q@z*q
        norm=np.linalg.norm(z)
        if norm>=orig*1e-10:Q.append(z/norm)
    Q=np.array(Q).T
    def residualize(z):
        z=demean(z)
        if Q.size:
            for _ in range(2):z-=Q@(Q.T@z)
        return z
    X=residualize(e[targets])
    assert np.linalg.matrix_rank(X)==len(targets)
    W=np.linalg.solve(X.T@X,X.T)
    df=n-ng-len(Q.T)-len(targets)
    assert df>0 and G>=2
    contrasts={k:np.eye(len(targets))[i] for i,k in enumerate(targets)}
    contrasts["asymmetry"]=np.array([1,1]+[0]*(len(targets)-2))
    contrasts["reversal"]=np.array([-1,1]+[0]*(len(targets)-2))
    if len(targets)==4:
        for light in [20,40,55]:
            q=light/10-4
            contrasts.update({"bright_at_"+str(light):np.array([1,0,q,0]),
                "dim_at_"+str(light):np.array([0,1,0,q]),
                "asymmetry_at_"+str(light):np.array([1,1,q,q])})
    out=[]
    for outcome in outcomes:
        y=residualize(e[[outcome]]).ravel()
        beta=W@y;res=y-X@beta
        assert np.allclose(X.T@res,0,atol=1e-6)
        for term,c in contrasts.items():
            w=c@W;est=c@beta
            a=pd.DataFrame(dict(block=e.block,score=w*res,share=w*w)).groupby("block").sum()
            se=np.sqrt(G/(G-1)*(n-1)/df*np.sum(a.score**2))
            half=t.ppf(.975,G-1)*se
            sh=a.share/a.share.sum()
            out.append(dict(model=label,outcome=outcome,term=term,estimate=est,se=se,low=est-half,high=est+half,
                n=n,sites=e.site.nunique(),blocks=G,df=df,effective_blocks=1/np.sum(sh**2),
                max_block_share=sh.max(),bright_events=e.delta.gt(1e-9).sum(),
                dim_events=e.delta.lt(-1e-9).sum(),zero_events=e.delta.abs().le(1e-9).sum()))
    return pd.DataFrame(out)

def both(e):
    s=e.groupby("site").delta.agg(["min","max"])
    return e[e.site.isin(s[s["min"].lt(-1e-9)&s["max"].gt(1e-9)].index)]

def run():
    e=events();common=e[e.delta.abs().le(10+1e-9)]
    vector=e[e.vector.notna()]
    specs=[
      ("block_year_all",e,"block",["mid"]+CTRL,["bright","dim"],["gap"]),
      ("site_year_primary",e,"site",["mid"]+CTRL,["bright","dim"],["gap","wet","other"]),
      ("site_year_no_mid",e,"site",CTRL,["bright","dim"],["gap"]),
      ("site_year_initial",e,"site",["initial"]+CTRL,["bright","dim"],["gap"]),
      ("site_year_common10",common,"site",["mid"]+CTRL,["bright","dim"],["gap"]),
      ("site_year_both_signs",both(e),"site",["mid"]+CTRL,["bright","dim"],["gap"]),
      ("site_year_common10_both_signs",both(common),"site",["mid"]+CTRL,["bright","dim"],["gap"]),
      ("site_year_mid_interaction",e,"site",["mid"]+CTRL,["bright","dim","bright_mid","dim_mid"],["gap"]),
      ("site_year_vector_common",vector,"site",["mid"]+CTRL,["bright","dim"],["gap","vector","insect","wind"])]
    ans=pd.concat([fit(d,fe,c,k,y,name) for name,d,fe,c,k,y in specs],ignore_index=True)
    archived=pd.read_csv(OUT/"continuous_directional_fe_results.csv")
    key=["model","outcome","term"]
    check=ans.merge(archived,on=key,validate="1:1",suffixes=("","_archive"))
    assert len(check)==len(ans)==len(archived)
    for k in ["n","sites","blocks","df","bright_events","dim_events","zero_events"]:
        assert check[k].eq(check[k+"_archive"]).all(),k
    for k in ["estimate","se","effective_blocks","max_block_share"]:
        np.testing.assert_allclose(check[k],check[k+"_archive"],rtol=1e-6,atol=1e-6,err_msg=k)
    # Original JS used a t-quantile approximation above df=4.
    ans.to_csv(OUT/"continuous_directional_fe_independent_replay.csv",index=False)
    # Additional sensitivity, not a previously executed result.
    lo=[]
    for block in sorted(e.block.unique()):
        r=fit(e[e.block.ne(block)],"site",["mid"]+CTRL,["bright","dim"],["gap"],"leave_block")
        r["omitted_block"]=block;lo.append(r)
    pd.concat(lo,ignore_index=True).to_csv(OUT/"continuous_directional_fe_leave_block.csv",index=False)
    print(ans[ans.model.eq("site_year_primary")].to_string(index=False))

if __name__=="__main__":run()
