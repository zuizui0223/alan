"""Outcome-blind necessary-support bound for the locked single test.

Does not estimate or select a species by its response. It can certify an
impossible minimum support gate only when even an upper bound is below ten.
Unknown baseline rosters are conservatively allowed to contain any eligible taxon.
"""
import io, json, hashlib, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from wet_life_history_lag import lifespan_table
from final_life_history_holdout import SOURCES, source, survey_metadata

OUT=Path(__file__).resolve().parent
ROSTER=("0b7eac0fefc1eb37af9a993b8426061a194b9df6",
    "manuscript/mechanism_comparison/first_year_species.csv.gz","d20db41d243bd418a461664c56a4d5c9268508a6")
URL="https://files.ibot.cas.cz/cevs/downloads/floraveg/Life_span.xlsx"
PIN="bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899"
def run():
    dest=OUT/"input_recovery_support";dest.mkdir(exist_ok=False)
    raw=requests.get(URL,timeout=60);raw.raise_for_status()
    assert hashlib.sha256(raw.content).hexdigest()==PIN
    path=dest/"Life_span.xlsx";path.write_bytes(raw.content)
    spans=lifespan_table(path)
    # Use only the exact duration constraint; growth form could only exclude
    # taxa and cannot enlarge this necessary set.
    w=source("wet",["sp","species","accepted","account_name","status","indicator"])
    w=w[w.indicator.gt(7)&w.accepted.notna()&w.accepted.ne("")&
        ~w.accepted.duplicated(keep=False)&w.status.eq("verified")].copy()
    assert len(w)==270
    def possible_short(r):
        matches={spans[n] for n in (r["accepted"],r["species"],r["account_name"]) if n in spans}
        if len(matches)!=1:return False
        duration=matches.pop()
        return bool(duration and duration<={"Annual","Biennial or short-lived"})
    short=w[w.apply(possible_short,axis=1)].copy()
    p=survey_metadata()
    p=p[p.y.between(1999,2013)].copy()
    counts=source("panel",["site","y","nw"])
    starts=p[p.y.eq(p.start)][["site","unit_id","block","y"]].merge(counts,on=["site","y"],validate="1:1")
    assert starts.site.is_unique
    a=p[p.prospective].copy()
    a=a[a.groupby("site").dose.transform("nunique").ge(2)]
    starts=starts[starts.site.isin(a.site)].copy()
    assert len(starts)==664
    ref,rpath,blob=ROSTER;obj=ref+":"+rpath
    assert subprocess.check_output(["git","rev-parse",obj],cwd=OUT).decode().strip()==blob
    rr=pd.read_csv(io.BytesIO(subprocess.check_output(["git","show",obj],cwd=OUT)),compression="gzip",usecols=["unit_id","y","sp"])
    assert len(rr)==15785 and not rr.duplicated().any()
    lookup={k:set(v.sp) for k,v in rr.groupby(["unit_id","y"])}
    known={}
    unknown={}
    for t in starts.itertuples():
        q=lookup.get((t.unit_id,t.y),set())
        if len(q)>=t.nw:
            # The original roster export is a coordinate-year UNION over
            # source stations, therefore a superset for this site's year.
            known[t.site]=q
        else:unknown[t.site]=int(t.nw)
    result=[]
    for t in short.itertuples():
        sites={k for k,v in known.items() if t.sp in v}
        ss=starts[starts.site.isin(sites)]
        n=len(ss);g=ss.block.nunique();y=a.loc[a.site.isin(sites),"y"].nunique()
        # A single unknown station can contribute at most one new site/block.
        # Years requirement can add a necessary slot, not subtract one.
        need=max(0,10-n,5-g,1 if y<3 else 0)
        result.append(dict(species=t.species,known_sites=n,known_blocks=int(g),
             known_years=int(y),minimum_unknown_slots=int(need)))
    d=pd.DataFrame(result).sort_values("minimum_unknown_slots")
    slots=sum(unknown.values())
    min_slots=int(d.head(10).minimum_unknown_slots.sum()) if len(d)>=10 else None
    stop=len(d)<10 or min_slots>slots
    receipt=dict(status="NECESSARY_SUPPORT_BOUND_ONLY",empirical_test_executed=False,
       lifespan_sha256=PIN,verified_unique_species=len(w),
       duration_eligible_upper_count=len(short),early_informative_series=len(starts),
       known_roster_superset_series=len(known),unknown_roster_series=len(unknown),
       unknown_wet_species_slots=slots,
       known_pass_site_block_year=int((d.minimum_unknown_slots==0).sum()),
       minimum_slots_to_allow_ten_short_taxa=min_slots,
       gate_provably_impossible=bool(stop),
       limitation="No early slopes estimated; no later responses read; growth-form eligibility not assumed.")
    # Only aggregate support statistics are public, no licensed trait ledger.
    path.unlink()
    (dest/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))
    print("Bound by minimum missing slots:",d.minimum_unknown_slots.value_counts().sort_index().to_dict())
if __name__=="__main__":run()
