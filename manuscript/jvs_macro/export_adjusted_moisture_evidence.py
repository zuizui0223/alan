"""Export and verify the frozen adjusted moisture fit using sufficient statistics.

No new species screen, exposure selection, model, or life-history analysis.
Only the original all_species_rf_sites.parquet may supply species medians.
The public output contains cross-products aggregated by anonymized primary
region, not species, station, coordinate or raw trait data. It verifies the
specific archived coefficient and interval, not the original extraction.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import pandas as pd
from scipy.stats import t

ROOT=Path(__file__).resolve().parent
REV="09fb794602ad171060af3f7bc734c59149352216"
BASE="results/all_species_forest/"
INPUTS={
 "moisture":(BASE+"decline_traits/moisture_evidence.csv.gz","72ee46c92794d4bb70069b043e0afd3f349c09d4"),
 "scales":(BASE+"wet_environment/exposure_scale.csv","58c1309bc8c71b2bf96358aa6039c92f8827dc67"),
 "archived":(BASE+"wet_environment/environment.csv","a3a04598ec97240991d4a4248bce11b4a7506757")}
TERMS=["candidate","light","temperature","precipitation","built"]
KEYS=["site_region","island_band","site_band"]

def source(k):
    path,blob=INPUTS[k];obj=REV+":"+path
    assert subprocess.check_output(["git","rev-parse",obj],cwd=ROOT).decode().strip()==blob
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","show",obj],cwd=ROOT)),
                       compression="gzip" if path.endswith(".gz") else None)

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):h.update(chunk)
    return h.hexdigest()

def crossproducts(f):
    # The region is part of every fixed-effect stratum. Leaving a whole
    # region out does not change within-stratum means for any retained row.
    # Full-sample IQR scaling and original weights remain fixed.
    v=f[TERMS+["indicator"]]
    by=[f[k] for k in KEYS]
    mu=v.mul(f.weight,axis=0).groupby(by).transform("sum").div(
        f.weight.groupby(by).transform("sum"),axis=0)
    centered=(v-mu).mul(np.sqrt(f.weight),axis=0)
    assert np.isfinite(centered.to_numpy()).all()
    rows=[]
    for i,(_,g) in enumerate(f.groupby("site_region",sort=True)):
        a=centered.loc[g.index].to_numpy(float)
        cross=a.T@a
        row=dict(region=f"R{i+1:02d}",candidates=int(g.candidate.sum()),
                 references=int((1-g.candidate).sum()),strata=g[KEYS].drop_duplicates().shape[0])
        # One upper-triangular matrix per region.
        for j in range(len(TERMS)+1):
            for k in range(j,len(TERMS)+1):
                row[f"m{j}{k}"]=float(cross[j,k])
        rows.append(row)
    return pd.DataFrame(rows)

def read_matrices(d):
    matrices=[]
    for row in d.to_dict("records"):
        mat=np.zeros((6,6))
        for j in range(6):
            for k in range(j,6):mat[j,k]=mat[k,j]=row[f"m{j}{k}"]
        assert np.isfinite(mat).all()
        assert np.linalg.eigvalsh(mat).min()>=-1e-8*max(1,np.linalg.norm(mat))
        matrices.append(mat)
    return np.asarray(matrices)

def fit(mat,nterm):
    # Use full rank normal equations, not a newly selected regularizer.
    x=mat[:nterm,:nterm];y=mat[:nterm,-1]
    if np.linalg.matrix_rank(x)!=nterm:raise ValueError("Rank deficient")
    return np.linalg.solve(x,y)

def verify(d):
    a=read_matrices(d)
    assert len(a)>=2 and d.region.is_unique
    total=a.sum(axis=0)
    results=[]
    for model,nterm in [("frozen",1),("environment",5)]:
        est=fit(total,nterm)
        loo=np.array([fit(total-v,nterm) for v in a])
        G=len(a)
        se=np.sqrt((G-1)/G*((loo-loo.mean(axis=0))**2).sum(axis=0))
        h=t.ppf(.975,G-1)*se
        for j,k in enumerate(TERMS[:nterm]):
            results.append(dict(model=model,term=k,estimate=est[j],low=est[j]-h[j],high=est[j]+h[j],
                 candidates=int(d.candidates.sum()),references=int(d.references.sum()),regions=G))
    return pd.DataFrame(results)

def check_archived(result,archived):
    target=archived.query("model in ['frozen','environment']").copy()
    z=result.merge(target,on=["model","term"],suffixes=("_replay","_archive"),validate="1:1")
    assert len(z)==len(result)==len(target)==6
    for k in ["estimate","low","high"]:
        np.testing.assert_allclose(z[k+"_replay"],z[k+"_archive"],rtol=1e-7,atol=1e-8,err_msg=k)
    for k in ["candidates","references","regions"]:
        np.testing.assert_array_equal(z[k+"_replay"],z[k+"_archive"])
    return z

def export(path,out):
    assert path.is_file() and not out.exists()
    raw=pd.read_parquet(path,columns=["sp","unit_id"]+TERMS[1:])
    assert not raw.duplicated(["sp","unit_id"]).any()
    f=source("moisture").join(raw.groupby("sp")[TERMS[1:]].median(),on="sp")
    assert len(f)==3901 and f.candidate.sum()==283
    f=f.dropna(subset=["indicator"]+KEYS+TERMS[1:]).copy()
    g=f.groupby(KEYS).candidate
    f=f[g.transform("min").ne(g.transform("max"))].copy()
    g=f.groupby(KEYS).candidate
    n=g.transform("sum")
    f["weight"]=np.where(f.candidate,1,n/(g.transform("size")-n))
    f["candidate"]=f.candidate.astype(int)
    assert (f.candidate.sum(),len(f)-f.candidate.sum(),f.site_region.nunique(),
            len(f[KEYS].drop_duplicates()))==(158,1419,12,49)
    archived_scale=source("scales").set_index("term")
    for k in TERMS[1:]:
        q=f[k].quantile([.25,.5,.75]).to_numpy()
        np.testing.assert_allclose(q,archived_scale.loc[k,["q25","median","q75"]].to_numpy(float),
                                   rtol=1e-8,atol=1e-10,err_msg=k)
        f[k]=(f[k]-q[1])/(q[2]-q[0])
    d=crossproducts(f)
    result=verify(d)
    check_archived(result,source("archived"))
    # Refuse to create any output if original input and all archived intervals
    # do not match. Original input identity is the locally computed hash.
    out.mkdir(parents=True,exist_ok=False)
    d.to_csv(out/"adjusted_moisture_region_crossproducts.csv",index=False)
    result.to_csv(out/"adjusted_moisture_verified.csv",index=False)
    receipt=dict(status="ORIGINAL_INPUT_MATCHED_ARCHIVED_FIT",input_sha256=sha(path),
        source_blobs={k:v[1] for k,v in INPUTS.items()},terms=TERMS+["indicator"],
        regions=len(d),strata=int(d.strata.sum()),raw_rows_exported=False,
        new_scientific_test=False,submission_authorized=False)
    (out/"adjusted_moisture_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(result.to_string(index=False))

def self_test():
    # Artificial fixture: compare cross-product route to direct weighted
    # within-stratum least squares on every leave-region subset.
    rng=np.random.default_rng(365)
    f=pd.DataFrame([dict(site_region=r,island_band=s,site_band=2,
                candidate=int(i<3),indicator=rng.normal())
                for r in range(12) for s in range(3) for i in range(11)])
    for k in TERMS[1:]:f[k]=rng.normal(size=len(f))
    f["indicator"]+=.7*f.candidate+.4*f.light
    f["weight"]=np.where(f.candidate==1,1,3/8)
    d=crossproducts(f);a=read_matrices(d)
    total=a.sum(axis=0)
    def direct(g):
        X=g[TERMS+["indicator"]]
        by=[g[k] for k in KEYS]
        mu=X.mul(g.weight,axis=0).groupby(by).transform("sum").div(
             g.weight.groupby(by).transform("sum"),axis=0)
        z=(X-mu).mul(np.sqrt(g.weight),axis=0).to_numpy()
        return np.linalg.lstsq(z[:,:5],z[:,-1],rcond=None)[0]
    np.testing.assert_allclose(fit(total,5),direct(f),rtol=1e-10,atol=1e-10)
    for r,mat in enumerate(a):
        np.testing.assert_allclose(fit(total-mat,5),direct(f[f.site_region.ne(r)]),rtol=1e-10,atol=1e-10)
    # Ensure the CSV round-trip retains fit and interval.
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/"fixture.csv";d.to_csv(p,index=False)
        pd.testing.assert_frame_equal(verify(pd.read_csv(p)),verify(d),check_exact=False,atol=1e-12,rtol=1e-12)
    print("Synthetic full fit + 12 leave-region fits + CSV round-trip passed; no empirical input read.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original-parquet",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--verify",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.verify is not None:
        print(verify(pd.read_csv(a.verify)).to_string(index=False))
    elif a.original_parquet is not None and a.out is not None:export(a.original_parquet,a.out)
    else:p.error("provide --self-test, --verify or both --original-parquet and --out")
