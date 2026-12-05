"""Replay light path decomposition, with source-pinned water/trait panel."""
import numpy as np
import pandas as pd
from continuous_directional_fe import source, fit, CTRL, OUT
from wet_hydrology_trait import assemble, repeated

def path_decomp(v):
    d=np.diff(v,axis=1)
    net=v[:,-1]-v[:,0]
    total=np.abs(d).sum(axis=1)
    excess=total-np.abs(net)
    assert np.all(excess>=-1e-8)
    return net,np.abs(net),np.maximum(excess,0)

def run():
    e=assemble()
    h=source("complete_light_history.csv.gz").set_index(["unit_id","y"])
    assert h.index.is_unique
    def path(variable,offset):
        v=np.column_stack([h[variable].reindex(pd.MultiIndex.from_arrays([e.unit_id,e.pre+offset+i])).to_numpy() for i in range(6)])
        assert np.isfinite(v).all()
        return path_decomp(v)
    net,absnet,exc=path("dn",-1)
    e["annual_net"]=net/10;e["annual_absnet"]=absnet/10;e["excess"]=exc/10
    e["prior_excess"]=path("dn",-6)[2]/10
    for k,variable in [("air","air"),("rain","prate")]:
        _,ab,ex=path(variable,-1)
        e[k+"_absnet"]=ab;e[k+"_excess"]=ex
    e["mag"]=e.delta.abs()/10;e["sgn"]=e.delta/10
    e["cross2014"]=(e.pre-5<=2013)&(e.pre+4>=2014)
    e["postcross2014"]=(e.pre-1<=2013)&(e.pre+4>=2014)
    all_=repeated(e[e.veg_n.ge(3)&e.veg_cov.ge(.75)&e.veg.notna()])
    main=repeated(all_[all_.water])
    assert len(main)==750 and main.site.nunique()==221 and main.block.nunique()==29
    q=main.drop_duplicates("site").veg.quantile([.25,.5,.75])
    med=q.loc[.5];iqr=q.loc[.75]-q.loc[.25]
    assert np.isclose(iqr,.15384615384615385)
    ctrl=["mid"]+CTRL;hydro=["area_change","area_mid","freq_change","freq_mid"]
    paths=["mag","sgn","annual_absnet","annual_net","excess"]
    specs=[
        ("baseline",main,["mag","sgn"],ctrl+hydro),
        ("add_annual_path",main,paths,ctrl+hydro),
        ("annual_only",main,["annual_absnet","annual_net","excess"],ctrl+hydro),
        ("add_prior_excess",main,paths+["prior_excess"],ctrl+hydro),
        ("climate_instability",main,paths+["air_excess","rain_excess"],ctrl+hydro+["air_absnet","rain_absnet"]),
        ("all_nohydro",all_,paths,ctrl),
        ("common10",main[main.delta.abs().le(10+1e-9)],paths,ctrl+hydro),
        ("exclude_2013_14_all_windows",main[~main.cross2014],paths,ctrl+hydro),
        ("exclude_2013_14_exposure",main[~main.postcross2014],paths,ctrl+hydro),
        ("no_reversals",main[main.excess.eq(0)],["mag","sgn"],ctrl+hydro)]
    out=[]
    def add(label,d,expos,base,omit=""):
        d=repeated(d);c=list(base);targets=[]
        mod=(d.veg-med)/iqr
        for k in expos:
            c.append(k)
            for x in ["log_nw","veg_cov","moisture"]:
                col=k+"_x_"+x;d[col]=d[k]*d[x];c.append(col)
            col=k+"_x_veg";d[col]=d[k]*mod;targets.append(col)
        r=fit(d,"site",c,targets,["gap","wet","other"],label)
        r=r[r.term.isin(targets)].copy()
        r["term"]=r.term.str.replace("_x_veg","",regex=False)
        r["omit_block"]=omit
        out.append(r)
    for label,d,expos,base in specs:
        add(label,d,expos,base)
    for block in sorted(main.block.unique()):
        add("add_annual_path_leave",main[main.block.ne(block)],paths,ctrl+hydro,str(block))
    new=pd.concat(out,ignore_index=True)
    old=pd.read_csv(OUT/"wet_instability_results.csv")
    old["omit_block"]=old.omit_block.map(lambda x:"" if pd.isna(x) else str(int(x)))
    key=["model","outcome","term","omit_block"]
    c=new.merge(old,on=key,validate="1:1",suffixes=("","_archive"))
    assert len(c)==len(new)==len(old)==570
    for k in ["estimate","se","n","sites","blocks","df","effective_blocks","max_block_share"]:
        np.testing.assert_allclose(c[k],c[k+"_archive"],atol=1e-6,rtol=1e-6,err_msg=k)
    new.to_csv(OUT/"wet_instability_independent_replay.csv",index=False)
    print("570 archived estimates independently replayed")

if __name__=="__main__":run()
