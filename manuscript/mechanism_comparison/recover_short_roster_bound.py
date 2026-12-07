"""Recover only the missing baseline opportunities for a necessary support bound.

The original 2026-11-01 GBIF snapshot is scanned for the 29 duration-compatible
taxa at the 16 uncovered coordinate-years. All occurrence records, including
ones that fail survey filters, count as POSSIBLE occurrences: a conservative
superset of the original eligible initial roster. This cannot select negative
responders or estimate a coefficient. No post-2013 records enter the bound.
The only public scientific output is the aggregate support receipt.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import subprocess
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.fs as fs
import pyarrow.parquet as pq
import requests
from final_life_history_holdout import source, survey_metadata
from wet_life_history_lag import lifespan_table

ROOT=Path(__file__).resolve().parent
SNAP="gbif-open-data-eu-central-1/occurrence/2026-11-01/occurrence.parquet"
FILE_COUNT=10346
ROW_COUNT=3887364403
SHARDS=16
PIN="bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899"
URL="https://files.ibot.cas.cz/cevs/downloads/floraveg/Life_span.xlsx"
ROSTER=("0b7eac0fefc1eb37af9a993b8426061a194b9df6","manuscript/mechanism_comparison/first_year_species.csv.gz","d20db41d243bd418a461664c56a4d5c9268508a6")
GEO=("7366cf122de489f8583caa9cbaeac645d3965b07","manuscript/mechanism_comparison/nonuk_transfer_20261204/geographic_assignment.csv","f3bea3de8ca190a041059e0b665b98c8db8765b2")

def csv_pinned(spec,cols):
    rev,path,blob=spec;obj=rev+":"+path
    assert subprocess.check_output(["git","rev-parse",obj],cwd=ROOT).decode().strip()==blob
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","show",obj],cwd=ROOT)),
         compression="gzip" if path.endswith(".gz") else None,usecols=cols,float_precision="round_trip")

def design(tmp):
    tmp.mkdir(parents=True,exist_ok=True)
    path=tmp/"Life_span.xlsx"
    if not path.exists():
        res=requests.get(URL,timeout=60);res.raise_for_status();path.write_bytes(res.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PIN
    spans=lifespan_table(path)
    w=source("wet",["sp","species","accepted","account_name","status","indicator"])
    w=w[w.indicator.gt(7)&w.accepted.notna()&w.accepted.ne("")&
        ~w.accepted.duplicated(keep=False)&w.status.eq("verified")]
    assert len(w)==270
    def possible(r):
        matches={spans[n] for n in (r["accepted"],r["species"],r["account_name"]) if n in spans}
        if len(matches)!=1:return False
        duration=matches.pop()
        return bool(duration and duration<={"Annual","Biennial or short-lived"})
    sp=sorted(w[w.apply(possible,axis=1)].sp.astype(str))
    assert len(sp)==29
    p=survey_metadata()
    p=p[p.y.between(1999,2013)].copy()
    count=source("panel",["site","y","nw"])
    starts=p[p.y.eq(p.start)][["site","unit_id","block","y"]].merge(count,on=["site","y"],validate="1:1")
    a=p[p.prospective].copy()
    a=a[a.groupby("site").dose.transform("nunique").ge(2)]
    starts=starts[starts.site.isin(a.site)].sort_values("site").reset_index(drop=True)
    assert len(starts)==664 and starts.site.is_unique
    rr=csv_pinned(ROSTER,["unit_id","y","sp"])
    assert len(rr)==15785 and not rr.duplicated().any()
    known={};unknown=[]
    union={k:set(v.sp.astype(str)) for k,v in rr.groupby(["unit_id","y"])}
    for t in starts.itertuples():
        q=union.get((t.unit_id,t.y),set())
        if len(q)>=t.nw:known[int(t.site)]=q
        else:unknown.append(int(t.site))
    assert len(known)==648 and len(unknown)==16
    g=csv_pinned(GEO,["unit_id","block","latitude","longitude"])
    assert g.unit_id.is_unique
    starts=starts.merge(g,on=["unit_id","block"],validate="m:1")
    assert len(starts)==664
    by=starts.set_index("site")
    # Positive controls prove key, year and coordinate recovery from the
    # original snapshot, independently of the missing roster. Pick one known
    # detection per duration-compatible taxon where available, using first
    # site ID only. No post-period records are used.
    controls=[]
    for k,taxon in enumerate(sp):
        hits=[site for site,q in known.items() if taxon in q]
        if hits:
            site=min(hits);row=by.loc[site]
            controls.append((int(site),k,int(row.y),float(row.latitude),float(row.longitude)))
    targets=[]
    for site in unknown:
        row=by.loc[site]
        targets.append((int(site),int(row.y),float(row.latitude),float(row.longitude)))
    assert all(t[1]<=2013 for t in targets)
    assert all(t[2]<=2013 for t in controls)
    digest=hashlib.sha256(json.dumps([sp,targets,controls],separators=(",",":")).encode()).hexdigest()
    return sp,starts,a,known,targets,controls,digest

def worker(shard,output,threads):
    assert 0<=shard<SHARDS
    output.mkdir(parents=True,exist_ok=True)
    path=output/f"bound_shard_{shard:02d}.json"
    assert not path.exists()
    sp,_,_,_,targets,controls,digest=design(output/"private_inputs")
    wanted=pa.array(sp,type=pa.string())
    spindex={v:i for i,v in enumerate(sp)}
    s3=fs.S3FileSystem(anonymous=True,region="eu-central-1",request_timeout=60,connect_timeout=20)
    files=sorted((q for q in s3.get_file_info(fs.FileSelector(SNAP)) if q.base_name.isdigit()),key=lambda x:x.base_name)
    assert [f.base_name for f in files]==[f"{i:06d}" for i in range(1,FILE_COUNT+1)]
    subset=files[shard::SHARDS]
    # Use an exact taxon-key match and a sub-millimetre coordinate tolerance
    # solely to include possible source rows even after CSV floating-point
    # round trips. Never require survey-day/dataset/other filters for this
    # upper bound. Only first-year targets and controls are retained.
    tol=1e-8
    def scan(q):
        for attempt in range(4):
            try:
                with s3.open_input_file(q.path) as f:
                    pf=pq.ParquetFile(f,pre_buffer=False)
                    n=pf.metadata.num_rows
                    ks=pc.cast(pf.read(columns=["specieskey"],use_threads=False)["specieskey"],pa.string())
                    mask=pc.fill_null(pc.is_in(ks,value_set=wanted),False)
                    if not pc.any(mask).as_py():return q.base_name,n,set(),set()
                    ks=pc.filter(ks,mask).to_pylist()
                    v=pf.read(columns=["year","decimallatitude","decimallongitude"],use_threads=False).filter(mask)
                    yy=v["year"].to_numpy(zero_copy_only=False)
                    lat=v["decimallatitude"].to_numpy(zero_copy_only=False)
                    lon=v["decimallongitude"].to_numpy(zero_copy_only=False)
                    ki=np.asarray([spindex[s] for s in ks],dtype=np.int16)
                    found=set();positive=set()
                    for site,y,la,lo in targets:
                        ok=(yy==y)&(np.abs(lat-la)<=tol)&(np.abs(lon-lo)<=tol)
                        for k in np.unique(ki[ok]):found.add((site,int(k)))
                    for site,k,y,la,lo in controls:
                        ok=(ki==k)&(yy==y)&(np.abs(lat-la)<=tol)&(np.abs(lon-lo)<=tol)
                        if np.any(ok):positive.add((site,k))
                    return q.base_name,n,found,positive
            except Exception:
                if attempt==3:raise
                time.sleep(2**attempt)
    scanned=[];rows=0;hits=set();check=set();start=time.monotonic()
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for name,n,h,c in pool.map(scan,subset):
            scanned.append(name);rows+=n;hits.update(h);check.update(c)
            if len(scanned)%100==0:
                print("shard",shard,"files",len(scanned),"of",len(subset),flush=True)
    assert scanned==[q.base_name for q in subset]
    result=dict(shard=shard,shards=SHARDS,design_sha256=digest,files=scanned,rows=rows,
        unknown_opportunity_pairs=sorted(hits),positive_control_pairs=sorted(check),
        elapsed_seconds=round(time.monotonic()-start,2))
    path.write_text(json.dumps(result,indent=2)+"\n")
    print("SHARD_RECEIPT",json.dumps({k:result[k] for k in ["shard","rows","elapsed_seconds"]}),
          "files",len(scanned),"possible pairs",len(hits),"controls",len(check),flush=True)

def collect(parts,output):
    output.mkdir(parents=True,exist_ok=True)
    sp,starts,a,known,targets,controls,digest=design(output/"private_inputs")
    allfiles=[];rows=0;hits=set();check=set()
    for sh in range(SHARDS):
        paths=list(parts.rglob(f"bound_shard_{sh:02d}.json"))
        assert len(paths)==1,(sh,len(paths))
        r=json.loads(paths[0].read_text())
        assert r["shard"]==sh and r["shards"]==SHARDS and r["design_sha256"]==digest
        expected=[f"{i:06d}" for i in range(sh+1,FILE_COUNT+1,SHARDS)]
        assert r["files"]==expected
        allfiles.extend(r["files"]);rows+=r["rows"]
        hits.update(tuple(v) for v in r["unknown_opportunity_pairs"])
        check.update(tuple(v) for v in r["positive_control_pairs"])
    assert len(allfiles)==len(set(allfiles))==FILE_COUNT
    assert rows==ROW_COUNT,(rows,ROW_COUNT)
    expected_controls={(site,k) for site,k,_,_,_ in controls}
    assert check==expected_controls,("Source control mismatch",len(check),len(expected_controls))
    assert all(site in {t[0] for t in targets} and 0<=k<len(sp) for site,k in hits)
    counts=[]
    for k,taxon in enumerate(sp):
        sites={s for s,ss in known.items() if taxon in ss}|{s for s,j in hits if j==k}
        d=starts[starts.site.isin(sites)]
        years=a.loc[a.site.isin(sites),"y"].nunique()
        counts.append(dict(n=len(d),blocks=d.block.nunique(),years=years))
    n_possible=sum(v["n"]>=10 and v["blocks"]>=5 and v["years"]>=3 for v in counts)
    receipt=dict(status="NECESSARY_SUPPORT_BOUND_VERIFIED",
        empirical_test_executed=False,original_snapshot=SNAP,snapshot_files=FILE_COUNT,
        snapshot_rows=rows,verified_original_positive_controls=len(check),
        lifespan_sha256=PIN,duration_eligible_upper_count=len(sp),
        early_informative_series=len(starts),known_roster_superset_series=len(known),
        missing_roster_series=len(targets),missing_series_possible_pairs=len(hits),
        maximum_number_of_short_taxa_meeting_early_site_block_year_gate=n_possible,
        required_short_taxa_for_final=10,
        gate_provably_impossible=bool(n_possible<10),
        conclusion=("LOCKED_TEST_IMPOSSIBLE_BY_NECESSARY_SUPPORT" if n_possible<10 else
                    "NO_PROOF_OF_SUPPORT_FAILURE; ORIGINAL_SPECIES_HITS_STILL_REQUIRED"),
        limitation="All snapshot records with matching taxon, coordinate and initial year were allowed, even those that would fail the original survey filters. Growth form, rank and negative early slope can only further reduce eligibility. No response coefficients or late outcomes were used.")
    out=output/"receipt.json"
    assert not out.exists()
    out.write_text(json.dumps(receipt,indent=2)+"\n")
    print("FINAL_NECESSARY_SUPPORT_RECEIPT",json.dumps(receipt,indent=2),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="action",required=True)
    w=sub.add_parser("worker");w.add_argument("--shard",required=True,type=int);w.add_argument("--out",required=True,type=Path);w.add_argument("--threads",default=8,type=int)
    c=sub.add_parser("collect");c.add_argument("--parts",required=True,type=Path);c.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    if args.action=="worker":worker(args.shard,args.out,args.threads)
    else:collect(args.parts,args.out)
