"""Independent cross-plant observational plausibility, not an ALAN meta-analysis.

Download only the already identified, checksum-locked author Page data.
Within a study/plant/period and identical measurement units, use observed
visitation-rate-weighted pollen deposition for fly vs non-fly comparisons.
Do not transfer the efficiency to the Lu plant community as a fitted effect.
"""
import argparse
import collections
import hashlib
import json
import math
import random
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from scripts.analysis.alan_page2021_original_623_moth_fly_sameplant import get_source, num, VKEY, SHA
from scripts.analysis.alan_page2021_original_macro_functional_network_mismatch import candidate_groups

BASE = Path(__file__).resolve().parent
INSECT = {"ant", "bee", "beetle", "bug", "butterfly", "butterfly/moth", "fly", "moth", "wasp"}
LEP = {"butterfly", "butterfly/moth", "moth"}

def group_means(rows):
    by = collections.defaultdict(list)
    for row in rows:
        v, q = num(row["visit.value"]), num(row["effectiveness.average"])
        if v is None or q is None or v < 0 or q < 0:
            raise ValueError("Invalid record in accepted network")
        if v > 0:
            by[row["pollinator.group"].strip()].append((v, q))
    return by

def qbar(rows):
    v = sum(x[0] for x in rows)
    return sum(x[0] * x[1] for x in rows) / v if v > 0 else None

def compare_rows(groups, compare):
    fly = groups.get("fly", [])
    other = [x for g in compare for x in groups.get(g, [])]
    if not fly or not other:
        return None
    a, b = qbar(fly), qbar(other)
    if a is None or b is None:
        return None
    return {"fly_q": a, "comparison_q": b,
            "fly_active_taxa": len(fly), "comparison_active_taxa": len(other),
            "ratio": a / b if b > 0 else None,
            "ratio_status": "finite" if b > 0 else ("both_zero" if a == 0 else "positive_over_zero")}

def collect(source, revised):
    accepted, excluded, cells = candidate_groups(source, revised)
    assert len(accepted) == 72
    by = collections.defaultdict(list)
    for r in source:
        if revised and r["pollinator.group"].strip() == "moth" and r["pollinator.taxon"].strip() == "Vanessa carye":
            continue
        by[tuple(r[k].strip() for k in VKEY)].append(r)
    result = []
    for item in accepted:
        k = (item["source_study"], item["source_plant"], item["source_study_year_period"],
             item["original_SVE_measure"], "mean", item["original_visitation_rate_unit"])
        groups = group_means(by[k])
        assert sum(map(len, groups.values())) == item["original_source_pollinator_taxa"]
        contrasts = {"fly_vs_other_insects": INSECT - {"fly"},
                     "fly_vs_bee": {"bee"}, "fly_vs_lepidoptera": LEP,
                     "fly_vs_moth": {"moth"}}
        for label, target in contrasts.items():
            row = compare_rows(groups, target)
            if row is not None:
                result.append({"study": k[0], "plant": k[1], "period": k[2],
                               "visit_unit": k[5], "comparison": label, **row})
    return result

def summary(rows, thresholds, seed=20261201):
    n = len(rows)
    by = collections.defaultdict(list)
    for r in rows:
        by[r["study"]].append(r)
    finite = [r["ratio"] for r in rows if r["ratio"] is not None]
    def passes(r, t):
        return r["fly_q"] >= t * r["comparison_q"] and (r["fly_q"] > 0 or r["comparison_q"] > 0)
    evaluable = [r for r in rows if r["ratio_status"] != "both_zero"]
    valid_by = {s: [r for r in x if r["ratio_status"] != "both_zero"] for s, x in by.items()}
    valid_by = {s:x for s,x in valid_by.items() if x}
    def count(t):
        flags = [passes(r, t) for r in evaluable]
        sids = sorted(valid_by)
        study_rates = [statistics.mean(passes(r, t) for r in valid_by[s]) for s in sids]
        rng = random.Random(seed)
        ci = None
        if len(sids) >= 5:
            sims = sorted(statistics.mean(rng.choices(study_rates, k=len(study_rates))) for _ in range(3999))
            ci = [sims[int(.025*(len(sims)-1))], sims[int(.975*(len(sims)-1))]]
        return {"threshold": t, "passing": sum(flags), "evaluable": len(flags),
                "network_fraction": statistics.mean(flags) if flags else None,
                "study_equal_fraction": statistics.mean(study_rates) if study_rates else None,
                "study_equal_cluster_bootstrap95": ci}
    return {"networks": n, "studies": len(by),
            "finite_n": len(finite), "finite_ratio_median": statistics.median(finite) if finite else None,
            "zero_over_zero": sum(r["ratio_status"]=="both_zero" for r in rows),
            "positive_over_zero": sum(r["ratio_status"]=="positive_over_zero" for r in rows),
            "conditional_threshold_checks": [count(t) for t in thresholds]}

def run(source, lu, moth):
    assert len(source) == 623
    thresholds = {
      "fly_vs_other_insects": [1., lu["analyses"]["clean_pairs"]["equal_survey_window"]["break_even_fly_efficiency_relative_to_equal_other_guilds"],
                               lu["analyses"]["clean_common_diel_keys"]["equal_survey_window"]["break_even_fly_efficiency_relative_to_equal_other_guilds"]],
      "fly_vs_bee": [1.],
      "fly_vs_lepidoptera": [1., moth["thresholds"]["clean_pairs"]["equal_survey_window"]["moth_only_break_even"], moth["thresholds"]["clean_pairs"]["night"]["moth_only_break_even"]],
      "fly_vs_moth": [1., moth["thresholds"]["clean_pairs"]["equal_survey_window"]["moth_only_break_even"], moth["thresholds"]["clean_pairs"]["night"]["moth_only_break_even"]]}
    results = {}
    for label, revised in [("as_published",False), ("verified_butterfly_excluded",True)]:
        rows = collect(source, revised)
        results[label] = {"summary": {k: summary([r for r in rows if r["comparison"]==k], t) for k,t in thresholds.items()},
                          "per_network": rows}
    return {"page_source_sha256": SHA, "raw_source_rows": len(source), "accepted_networks": 72,
            "observational_comparisons":results,
            "scope":"Observed within-network weighted q ratios. Lu thresholds are hypothetical benchmarks only, not cross-plant transfer, ALAN effect, or test of wet-affinity."}

def test():
    groups={"fly":[(1,2),(3,6)],"bee":[(2,5)]}
    assert compare_rows(groups, {"bee"})["ratio"] == 1.0
    assert compare_rows({"fly":[(1,0)],"moth":[(1,0)]},{"moth"})["ratio_status"]=="both_zero"
    assert compare_rows({"fly":[(1,1)],"moth":[(1,0)]},{"moth"})["ratio_status"]=="positive_over_zero"
    assert compare_rows(groups, {"moth"}) is None

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True)
    args=p.parse_args()
    test()
    lu=json.loads((BASE/"diel_sensitivity.json").read_text())
    moth=json.loads((BASE/"moth_only_sensitivity.json").read_text())
    out=run(get_source(),lu,moth)
    Path(args.out).write_text(json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
    print("PAGE_GUILD_EFFICACY_SUMMARY",json.dumps({k:v["summary"] for k,v in out["observational_comparisons"].items()},ensure_ascii=False,allow_nan=False))

if __name__=="__main__":
    main()
