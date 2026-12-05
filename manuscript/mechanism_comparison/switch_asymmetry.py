"""Replay the same-control switch asymmetry contrasts from four frozen CSVs."""
from pathlib import Path
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t

OUT=Path(__file__).resolve().parent
REV="0b7eac0fefc1eb37af9a993b8426061a194b9df6"
FILES={"dimming_switch_sites.csv":"bfee7da988b320c9a4b43276e71fe418845e01b2",
       "dimming_local_comparators.csv":"421ebd74936b950fa43bdc4d395b3fa3817e20f1",
       "switch_pollination_sites.csv":"13b60bb1dd5032a709a2bed36de188abd6a98161",
       "switch_pollination_controls.csv":"bebe46074d21b96acccffc3e906b327b41307b4b"}

def source(name):
    path="manuscript/mechanism_comparison/"+name
    blob=subprocess.check_output(["git","rev-parse",REV+":"+path],cwd=OUT).decode().strip()
    assert blob==FILES[name]
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",REV+":"+path],cwd=OUT)))

def assemble():
    sites,c,p,pc=[source(n) for n in FILES]
    assert sites.site.is_unique and sites.unit_id.is_unique
    rows=[]
    def save(panel,s,ctrl,first,second,raw_first,raw_second):
        rows.append(dict(panel=panel,direction=s.direction,block=s.block,site=s.site,elapsed=s.elapsed,
                         controls=len(ctrl),first=first,second=second,gap=first-second,
                         raw_first=raw_first,raw_second=raw_second,raw_gap=raw_first-raw_second))
    for s in sites.itertuples():
        cc=c[(c.focal_site==s.site)&(c.direction==s.direction)&c.stable]
        assert len(cc)==s.stable_controls
        if cc.empty:continue
        w,o=s.wet-cc.wet.mean(),s.other-cc.other.mean()
        assert np.isclose(w-o,s.stable_gap,atol=1e-8)
        save("moisture_full",s,cc,w,o,s.wet,s.other)
    for q in p[p.controls_used.gt(0)].itertuples():
        s=next(s for s in sites.itertuples() if s.site==q.focal_site and s.direction==q.direction)
        cc=pc[(pc.focal_site==q.focal_site)&(pc.direction==q.direction)&pc.retained]
        assert len(cc)==q.controls_used
        c2=cc[["focal_site","control_site","direction"]].merge(c[c.stable],on=["focal_site","control_site","direction"],validate="1:1")
        assert len(c2)==len(cc)
        w,o=s.wet-c2.wet.mean(),s.other-c2.other.mean()
        i,v=q.insect-cc.insect.mean(),q.wind-cc.wind.mean()
        assert np.isclose(i-v,q.adjusted_gap,atol=1e-8)
        save("moisture_same20",s,c2,w,o,s.wet,s.other)
        save("vector_same20",s,cc,i,v,q.insect,q.wind)
        save("vector_minus_moisture_same20",s,cc,i-w,v-o,q.insect-s.wet,q.wind-s.other)
    return pd.DataFrame(rows)

def ci(x):
    m=x.mean()
    if len(x)<2:return m,np.nan,np.nan
    h=t.ppf(.975,len(x)-1)*x.sem()
    return m,m-h,m+h

def jack(a,b,sign):
    m=a.mean()+sign*b.mean()
    k=min(len(a),len(b))
    if k<2:return m,np.nan,np.nan
    union=a.index.union(b.index)
    leave=np.array([a.drop(i,errors="ignore").mean()+sign*b.drop(i,errors="ignore").mean() for i in union])
    h=t.ppf(.975,k-1)*np.sqrt((len(leave)-1)/len(leave)*sum((leave-leave.mean())**2))
    return m,m-h,m+h

def summarize(d):
    out=[]
    for panel,h in d.groupby("panel",sort=False):
        for label,f in [("all",h),("elapsed_7_to_10",h[h.elapsed.between(7,10)])]:
            for outcome in ["gap","first","second","raw_gap"]:
                a=f[f.direction.eq("dimming")].groupby("block")[outcome].mean()
                b=f[f.direction.eq("brightening")].groupby("block")[outcome].mean()
                if a.empty or b.empty:continue
                common=a.index.intersection(b.index)
                metrics=[("dimming",ci(a)),("brightening",ci(b)),("reversal_contrast",jack(a,b,-1)),
                         ("asymmetry_sum",jack(a,b,1)),("shared_block_asymmetry",ci(a.loc[common]+b.loc[common]))]
                for metric,(est,lo,hi) in metrics:
                    out.append(dict(panel=panel,subset=label,outcome=outcome,metric=metric,
                          dim_sites=f.direction.eq("dimming").sum(),bright_sites=f.direction.eq("brightening").sum(),
                          dim_blocks=len(a),bright_blocks=len(b),shared_blocks=len(common),
                          estimate=est,low=lo,high=hi))
    return pd.DataFrame(out)

if __name__=="__main__":
    d=assemble()
    a=pd.read_csv(OUT/"switch_asymmetry_sites.csv")
    b=pd.read_csv(OUT/"switch_asymmetry_results.csv")
    pd.testing.assert_frame_equal(d,a,check_dtype=False,atol=1e-8,rtol=1e-8)
    pd.testing.assert_frame_equal(summarize(d),b,check_dtype=False,atol=1e-8,rtol=1e-8)
    print("Archived site and result tables reproduced")
