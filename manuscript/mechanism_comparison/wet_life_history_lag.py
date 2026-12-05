"""Wet-plant life-history x prior light history, using the unselected annual roster.

Run in this directory with the ORIGINAL annual.duckdb and the previously cached
Pladias driver-account JSON directory. No candidate label enters the analysis.
Outputs aggregate support and estimates, not species-level licensed traits.
"""
import hashlib
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

SHORT = {"annual", "biennial"}
POLY = {"pluriennial-polycarpic"}
MONO = {"pluriennial-monocarpic"}
HERBS = {"clonal herb", "polycarpic perennial non-clonal herb"}
WOODY = {"dwarf shrub", "shrub", "tree", "woody liana"}

def labels(value):
    if not isinstance(value, str):
        return set()
    return {x.strip().lower().replace("–", "-").replace("−", "-")
            for x in value.split(",") if x.strip()}

def life_group(span, growth):
    s, g = labels(span), labels(growth)
    if s and s <= SHORT and not (g & WOODY) and not (g & HERBS):
        return "short"
    if s == POLY and g and g <= HERBS:
        return "polyherb"
    if s == POLY and g and g <= WOODY:
        return "woody"
    if s == MONO and not (g & WOODY):
        return "monocarpic_unspecified"
    return None

def lifespan_table(path):
    if path is None:
        return None
    if hashlib.sha256(path.read_bytes()).hexdigest() != "bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899":
        raise ValueError("FloraVeg workbook differs from the audited edition")
    rows = pd.read_excel(path, usecols=["Taxon","Value [enum]"])
    assert not rows.isna().any().any() and not rows.duplicated().any()
    return rows.groupby("Taxon")["Value [enum]"].agg(frozenset).to_dict()


def external_group(row, raw, spans, annual_exact=False):
    if not raw:
        return None
    matches = {spans[n] for n in (row["accepted"],row["species"],row["account_name"]) if n in spans}
    if len(matches) != 1:
        return None
    duration = matches.pop()
    growth = labels(raw.get("Growth form"))
    if not growth:
        return None
    short_forms = {"annual herb"} if annual_exact else {"annual herb","monocarpic perennial non-clonal herb"}
    if duration and duration <= {"Annual","Biennial or short-lived"} and growth <= short_forms:
        return "short"
    if duration == {"Perennial"}:
        if growth <= HERBS:
            return "polyherb"
        if growth <= WOODY:
            return "woody"
        if growth == {"monocarpic perennial non-clonal herb"}:
            return "monocarpic_unspecified"
    return None


def traits(accounts, wet_path, floraveg=None, annual_exact=False):
    spans = lifespan_table(floraveg)
    wet = pd.read_csv(wet_path, dtype={"sp": str})
    wet = wet[wet.indicator.gt(7)].copy()
    assert wet.sp.is_unique
    records = []
    for r in wet.to_dict("records"):
        p = accounts / (r["sp"] + ".json")
        raw = json.loads(p.read_text(encoding="utf-8")) if p.exists() and r.get("status") == "verified" else {}
        life = (life_group(raw.get("Life span"), raw.get("Growth form")) if spans is None
                else external_group(r, raw, spans, annual_exact))
        # These exact labels distinguish recorded reproduction modes, not mating systems.
        reproduction = r.get("Reproduction type")
        seed = ("seed_only" if reproduction == "only by seed/spores" else
                "veg_dominant" if reproduction in {"mostly vegetatively, rarely by seed/spores", "only vegetatively"}
                else None)
        v = labels(r.get("Pollination syndrome"))
        insect = "insect-pollination" in v
        wind = "wind-pollination" in v
        vector = "insect" if insect and not wind else "wind" if wind and not insect else None
        records.append(dict(sp=r["sp"], life=life, seed=seed, vector=vector,
                            account_present=bool(raw)))
    return pd.DataFrame(records)

def extract(db_path, panel, trait):
    import duckdb
    survey = panel[["site", "y", "visits"]].copy()
    assert not survey.duplicated(["site", "y"]).any()
    with duckdb.connect(str(db_path), read_only=True) as db:
        db.register("input_surveys", survey)
        db.register("input_traits", trait[["sp", "life", "seed", "vector"]])
        roster = db.sql("""
            select distinct h.site, h.sp, t.life, t.seed, t.vector
            from year_hits h
            join (select site, min(y) y from input_surveys group by site) f using(site,y)
            join input_traits t using(sp)
        """).df()
        db.register("input_roster", roster[["site","sp"]])
        hits = db.sql("""
            select h.site, h.y, h.sp, sum(h.hits) hits
            from year_hits h join input_roster r using(site,sp)
            join input_surveys s using(site,y) group by h.site,h.y,h.sp
        """).df()
    assert not roster.duplicated(["site","sp"]).any()
    assert not hits.duplicated(["site","y","sp"]).any()
    chk = hits.merge(survey, on=["site","y"], validate="m:1")
    assert chk.hits.between(0, chk.visits).all()
    return roster, hits

def contrast_panel(panel, roster, hits, groups, minimum):
    """Group rosters fixed at first survey. Only surveyed-year missing hits are zero."""
    d = panel[["site","unit_id","block","y","visits"]].copy()
    counts = []
    for group_name, mask, weight in groups:
        sub = roster.loc[mask, ["site","sp"]]
        n = sub.groupby("site").sp.nunique()
        h = hits.merge(sub, on=["site","sp"], validate="m:1").groupby(["site","y"]).hits.sum()
        d = d.join(n.rename(group_name+"_n"), on="site").join(h.rename(group_name+"_h"), on=["site","y"])
        nn = d[group_name+"_n"]
        hh = d[group_name+"_h"].fillna(0)
        assert (hh <= nn.fillna(0)*d.visits).all()
        d[group_name] = 100 * hh/(nn*d.visits)
        counts.append(dict(group=group_name, weight=weight, species=sub.sp.nunique(),
                           sites=n.ge(minimum).sum(), minimum=minimum))
    eligible = np.logical_and.reduce([d[g+"_n"].ge(minimum) for g,_,_ in groups])
    d = d.loc[eligible].copy()
    d["life_gap"] = sum(w*d[g] for g,_,w in groups)
    for row, (g, mask, _) in zip(counts, groups):
        sites = set(d.site)
        row["species_in_common_sites"] = roster.loc[mask & roster.site.isin(sites),"sp"].nunique()
        row["common_sites"] = len(sites)
        row["common_blocks"] = d.block.nunique()
    return d[["site","y","life_gap"]], counts

def lag_history(path):
    a = pd.read_csv(path).sort_values(["unit_id","y"])
    assert a.groupby("unit_id").y.apply(lambda x:list(x)==list(range(1992,2024))).all()
    g = a.groupby("unit_id").dn
    out = a[["unit_id","y"]].copy()
    # Disjoint, strictly prior-year bins; units are 10 DN.
    out["lag1_2"] = g.transform(lambda x:x.shift(1).rolling(2).mean())/10
    out["lag3_5"] = g.transform(lambda x:x.shift(3).rolling(3).mean())/10
    out["lag6_10"] = g.transform(lambda x:x.shift(6).rolling(5).mean())/10
    return out

def run(args):
    from cumulative_exposure import data, fit, CONTROLS
    from compare import OUT
    panel = pd.read_csv(OUT/"unselected_annual_panel.csv.gz")
    assert panel.visits.gt(0).all()
    t = traits(args.accounts, OUT.parents[1]/"results/all_species_forest/wet_reproduction/species.csv", args.floraveg, args.annual_exact)
    roster, hits = extract(args.db, panel, t)
    threshold, frames = data()
    lags = lag_history(OUT/"complete_light_history.csv.gz")
    short, poly = roster.life.eq("short"), roster.life.eq("polyherb")
    ins, wind = roster.vector.eq("insect"), roster.vector.eq("wind")
    contrasts = {
        "short_minus_polyherb": [("short",short,1),("poly",poly,-1)],
        "seed_only_minus_veg_dominant": [("seed",roster.seed.eq("seed_only"),1),
                                         ("veg",roster.seed.eq("veg_dominant"),-1)],
        "life_by_vector": [("short_insect",short&ins,1),("poly_insect",poly&ins,-1),
                           ("short_wind",short&wind,-1),("poly_wind",poly&wind,1)],
        "short_minus_woody": [("short",short,1),("woody",roster.life.eq("woody"),-1)],
        "monocarpic_minus_polyherb": [("mono",roster.life.eq("monocarpic_unspecified"),1),("poly",poly,-1)],
    }
    support, results = [], []
    for minimum in (2,1):
        for name, groups in contrasts.items():
            gap, s = contrast_panel(panel, roster, hits, groups, minimum)
            support.extend(dict(contrast=name, **row) for row in s)
            species_support = min(row["species_in_common_sites"] for row in s)
            for n in (5,10):
                f = frames[n].loc[frames[n].prospective].merge(gap,on=["site","y"],validate="1:1")
                f["outcome"] = f.life_gap
                models = [("mean_given_recent","dose",CONTROLS+["recent"])]
                # Number of older high-light years conditional on the most recent year's light.
                f["recent_high"] = (10*f.recent>=threshold).astype(int)
                f["older_high_years"] = f.bright_years-f.recent_high
                models.append(("older_high_years","older_high_years",CONTROLS+["recent","recent_high"]))
                if n == 10:
                    f = f.merge(lags,on=["unit_id","y"],validate="m:1")
                    bins = ["lag1_2","lag3_5","lag6_10"]
                    # All disjoint-lag targets use the same series with variation in all bins.
                    disjoint = f.groupby("site").filter(lambda z: all(z[c].nunique()>1 for c in bins)).copy()
                    for c in bins:
                        models.append(("disjoint_lag",c,CONTROLS+[v for v in bins if v!=c]))
                for model,x,controls in models:
                    use = disjoint if model=="disjoint_lag" else f
                    for shore in (False,True):
                        fitted = use.groupby("site").filter(lambda z:z[x].nunique()>1).copy()
                        if shore:
                            fitted = fitted[fitted.distance_m.le(300)|fitted.distance_m.ge(800)].copy()
                            fitted["near"] = fitted.distance_m.le(300).astype(int)
                            fitted = fitted.groupby("block").filter(lambda z:z.near.nunique()==2).copy()
                        eligible_sites = set(fitted.site)
                        fitted_species = min(roster.loc[mask & roster.site.isin(eligible_sites),"sp"].nunique()
                                             for _,mask,_ in groups)
                        result = fit(use.copy(),x,controls,shore)
                        assert result.get("sites",0)==len(eligible_sites)
                        passed = (result.get("status")=="estimated" and result.get("sites",0)>=20
                                  and result.get("blocks",0)>=10 and result.get("effective_blocks",0)>=10
                                  and fitted_species>=10)
                        primary = (name=="short_minus_polyherb" and minimum==2 and n==5
                                   and model=="mean_given_recent" and not shore)
                        results.append(dict(contrast=name,minimum=minimum,window=n,model=model,target=x,
                                            shore=shore,primary=primary,support_gate=passed,
                                            common_roster_species_min=species_support,fitted_roster_species_min=fitted_species,**result))
    args.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(support).to_csv(args.out/"support.csv",index=False)
    pd.DataFrame(results).to_csv(args.out/"estimates.csv",index=False)
    # Aggregate-only source coverage. No candidate labels or per-taxon traits written.
    coverage = {"annual_growth_form_required_for_short":args.annual_exact, "lifespan_source":"FloraVeg 2023 + Pladias growth form" if args.floraveg else "Pladias accounts only",
                "wet_taxa":len(t),"cached_verified_accounts":int(t.account_present.sum()),
                "life_group_counts":t.life.fillna("unknown").value_counts().to_dict(),
                "seed_group_counts":t.seed.fillna("unknown").value_counts().to_dict(),
                "vector_counts":t.vector.fillna("unknown").value_counts().to_dict(),
                "initial_roster_taxa":int(roster.sp.nunique())}
    (args.out/"coverage.json").write_text(json.dumps(coverage,indent=2)+"\n")
    print(json.dumps(coverage,indent=2))
    print(pd.DataFrame(results).query("primary").to_string(index=False))

def self_test():
    taxon = {"accepted": "A", "species": "A", "account_name": "B"}
    annual = {"A": frozenset({"Annual"})}
    monocarp = {"Growth form": "monocarpic perennial non-clonal herb"}
    assert external_group(taxon, monocarp, annual) == "short"
    assert external_group(taxon, monocarp, annual, annual_exact=True) is None
    assert external_group(taxon, {"Growth form": "annual herb"}, annual, annual_exact=True) == "short"
    assert external_group(taxon, {"Growth form": "tree"}, annual) is None
    assert external_group(taxon, monocarp, {**annual, "B": frozenset({"Perennial"})}) is None
    assert external_group(taxon, monocarp, {}) is None
    assert life_group("annual, biennial","annual herb")=="short"
    assert life_group("pluriennial-polycarpic","clonal herb")=="polyherb"
    assert life_group("pluriennial-polycarpic","tree")=="woody"
    assert life_group("pluriennial-monocarpic","monocarpic perennial non-clonal herb")=="monocarpic_unspecified"
    assert life_group("annual, pluriennial-polycarpic","clonal herb") is None
    assert life_group(None,"clonal herb") is None
    p=pd.DataFrame(dict(site=["s","s"],unit_id=[1,1],block=[1,1],y=[2000,2002],visits=[2,2]))
    r=pd.DataFrame(dict(site=["s","s"],sp=["a","b"],life=["short","polyherb"]))
    h=pd.DataFrame(dict(site=["s","s","s"],sp=["a","b","b"],y=[2000,2000,2002],hits=[2,2,1]))
    gap,s=contrast_panel(p,r,h,[("short",r.life.eq("short"),1),("poly",r.life.eq("polyherb"),-1)],1)
    assert gap.life_gap.tolist()==[0,-50] and gap.y.tolist()==[2000,2002]
    print("synthetic classification and denominator tests passed")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db",type=Path)
    parser.add_argument("--accounts",type=Path)
    parser.add_argument("--floraveg",type=Path,help="Optional FloraVeg Life_span.xlsx for the separately labelled external-trait comparison")
    parser.add_argument("--annual-exact",action="store_true",help="Require annual herb growth form in the FloraVeg short group")
    parser.add_argument("--out",type=Path,default=Path("life_history_lag_results"))
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    if args.annual_exact and args.floraveg is None:
        parser.error("--annual-exact requires --floraveg")
    if args.self_test:
        self_test()
    else:
        if args.db is None or args.accounts is None or not args.db.is_file() or not args.accounts.is_dir():
            parser.error("provide original --db and cached Pladias --accounts directory")
        run(args)
