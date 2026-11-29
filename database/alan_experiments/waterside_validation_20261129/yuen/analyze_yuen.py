"""Replay the original Yuen & Bonebrake (2017) web-event data, DOI 10.7717/peerj.4070/supp-1."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

SOURCE_HASH = "66ad2c83958c281e957b013eba5f066e4b811834c0a9da7f61afbd3aa956a627"
COLUMNS = {
    "Setup ID": "web", "Site": "site", "Date": "date", "Interception": "hit",
    "Spider Size": "spider_size", "Web size": "web_size", "Light (Lux)": "lux",
    "Lit": "lit", "Painted": "paint", "Hours": "hours", "Attracted": "approach",
    "Interception rate": "stored_hit_rate", "Attraction rate": "stored_approach_rate",
    "Capture efficiency": "stored_hit_fraction", "Number of predation events": "consumed",
}
APPROACH_COLUMNS = {"count_div_hours": "approach_rate", "deposited_rate": "stored_approach_rate"}
ENDPOINTS = ["approach_U", "hit_F", "relative_response_D"]


def validate(condition, message):
    if not condition:
        raise ValueError(message)


def load_webs(path):
    checksum = hashlib.sha256(path.read_bytes()).hexdigest()
    validate(checksum == SOURCE_HASH, f"Source workbook checksum mismatch: {checksum}")
    webs = pd.read_excel(path, sheet_name="NephilaDataset2017").rename(columns=COLUMNS)
    totals = (
        len(webs), webs.site.nunique(), webs.hours.sum(), webs.approach.sum(),
        webs.hit.sum(), webs.consumed.sum(),
    )
    validate(totals == (21, 6, 163, 5375, 300, 10), f"Published totals differ: {totals}")
    keys = ["site", "paint", "lit"]
    validate(not webs.duplicated(keys).any(), "Duplicate web within site and treatment")
    validate((webs.hours > 0).all(), "Nonpositive observation time")
    webs["hit_rate"] = webs.hit / webs.hours
    webs["approach_rate"] = webs.approach / webs.hours
    implied = webs.stored_approach_rate * webs.hours
    webs["implied_approach"] = implied.round().astype(int)
    webs["mismatch"] = webs.implied_approach != webs.approach
    validate(np.allclose(webs.hit_rate, webs.stored_hit_rate), "Stored hit rate mismatch")
    validate(np.allclose(webs.implied_approach, implied), "Noninteger implied counts")
    validate(np.allclose(webs.hit / webs.implied_approach, webs.stored_hit_fraction),
             "Stored capture fractions do not reconcile with implied approach counts")
    webs["matched"] = webs.groupby(["site", "paint"]).lit.transform("nunique") == 2
    return webs


def site_rates(webs):
    fields = ["approach_rate", "hit_rate", "stored_approach_rate"]
    sites = webs.groupby(["site", "lit"])[fields].mean().unstack("lit")
    sites.columns = ["_".join(pair) for pair in sites.columns]
    return sites


def contrast(sites, approach_column):
    fields = [f"{approach_column}_Y", f"{approach_column}_N", "hit_rate_Y", "hit_rate_N"]
    site_values = sites[fields].to_numpy(dtype=float)
    means = site_values.mean(axis=0)
    n_sites = len(sites)
    validate(np.all(means > 0), "Log response ratio requires positive arm means")
    log_ratios = np.log(means[[0, 2]] / means[[1, 3]])
    influence = site_values[:, [0, 2]] / means[[0, 2]] - site_values[:, [1, 3]] / means[[1, 3]]
    covariance = np.cov(influence.T, ddof=1) / n_sites
    # Rows give the log approach ratio, log hit ratio, and their difference (hit - approach).
    coefficients = np.array([[1, 0], [0, 1], [-1, 1]])
    estimates = coefficients @ log_ratios
    errors = np.sqrt(np.diag(coefficients @ covariance @ coefficients.T))
    limits = np.exp(estimates[:, None] + np.array([-1, 1]) * t.ppf(.975, n_sites - 1)
                    * errors[:, None])
    return dict(n_sites=n_sites, approach_lit_dark=means[:2].tolist(), hit_lit_dark=means[2:].tolist(),
                covariance_lnU_lnF=covariance.tolist(), ratios=np.exp(estimates).tolist(),
                log_ratios=estimates.tolist(), log_se=errors.tolist(), approx95=limits.tolist())


def sensitivity(sites, approach_column):
    result = contrast(sites, approach_column)
    result["leave_one_out"] = {
        site: contrast(sites.drop(index=site), approach_column)["ratios"] for site in sites.index
    }
    n_sites = len(sites)
    deleted_logs = np.log(list(result["leave_one_out"].values()))
    errors = deleted_logs.std(axis=0, ddof=1) * (n_sites - 1) / np.sqrt(n_sites)
    limits = np.exp(np.log(result["ratios"])[:, None] + np.array([-1, 1]) * t.ppf(.975, n_sites - 1)
                    * errors[:, None])
    result["jackknife_log_se"] = errors.tolist()
    result["jackknife_t95"] = limits.tolist()
    result["complete_four_arm_sites"] = contrast(sites[sites.paired_paint_strata == 2], approach_column)
    return result


def descriptive_ratios(sites):
    return {name: contrast(sites, column)["ratios"]
            for name, column in [("counts", "approach_rate"), ("deposited", "stored_approach_rate")]}


def main(source, output_dir):
    webs = load_webs(source)
    matched = webs[webs.matched]
    validate(len(matched) == 18 and matched.hours.sum() == 150.5, "Matched sample mismatch")
    sites = site_rates(matched)
    sites["paired_paint_strata"] = matched.groupby("site").paint.nunique()
    sites["year"] = matched.groupby("site").date.first().dt.year
    observed = set(zip(webs.site, webs.paint, webs.lit))
    missing = [
        dict(site=site, paint=paint, lit=lit)
        for site in sorted(webs.site.unique()) for paint in ["N", "Y"] for lit in ["N", "Y"]
        if (site, paint, lit) not in observed
    ]

    estimates = {name: sensitivity(sites, column) for name, column in APPROACH_COLUMNS.items()}
    effects = []
    for analysis, result in estimates.items():
        for position, endpoint in enumerate(ENDPOINTS):
            lower, upper = result["approx95"][position]
            jack_lower, jack_upper = result["jackknife_t95"][position]
            effects.append(dict(approach_definition=analysis, endpoint=endpoint, n_sites=len(sites),
                                ratio=result["ratios"][position], delta_t95_lower=lower,
                                delta_t95_upper=upper, jackknife_t95_lower=jack_lower,
                                jackknife_t95_upper=jack_upper))
    for year, group in sites.groupby("year"):
        estimates[f"descriptive_year_{year}"] = descriptive_ratios(group)
    for paint, group in matched.groupby("paint"):
        estimates[f"descriptive_paint_{paint}"] = descriptive_ratios(site_rates(group))
    summary = dict(
        doi="10.7717/peerj.4070/supp-1", sha256=SOURCE_HASH, web_rows=len(webs),
        sites=webs.site.nunique(), hours=float(webs.hours.sum()), approach=int(webs.approach.sum()),
        hit=int(webs.hit.sum()), consumed=int(webs.consumed.sum()),
        mismatched_web_ids=webs.loc[webs.mismatch, "web"].tolist(),
        implied_approach_total=int(webs.implied_approach.sum()), missing_as_coded=missing,
        matched_webs=len(matched), matched_hours=float(matched.hours.sum()),
        matched_paint_pairs=len(matched) // 2, matched_consumed=int(matched.consumed.sum()),
        estimates=estimates,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    webs.to_csv(output_dir / "web_audit.csv", index=False)
    sites.to_csv(output_dir / "site_rates.csv")
    pd.DataFrame(effects).to_csv(output_dir / "matched_effects.csv", index=False)
    (output_dir / "yuen_results.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="Original peerj-05-4070-s001.xlsx")
    parser.add_argument("output_dir", type=Path, help="Destination for CSV files and JSON")
    args = parser.parse_args()
    main(args.workbook, args.output_dir)
