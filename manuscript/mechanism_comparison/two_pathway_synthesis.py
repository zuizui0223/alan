"""Pool independent programmes per measured endpoint; preserve missing covariance."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

OUT = Path(__file__).resolve().parent
DB = OUT.parents[1] / "database" / "alan_experiments"


def meadow_blocks(data, check_guilds):
    # A nominal 20-min observation with one row in each arm at the same block/round/repeat.
    keys = ["block", "time", "repeat"]
    valid = ~data.duplicated(keys + ["treatment"], keep=False)
    if check_guilds:
        guilds = ["D_abundance", "H_abundance", "L_abundance", "C_abundance", "O_abundance"]
        valid &= data.abundance.eq(data[guilds].sum(axis=1))
    pairs = data[valid].pivot(index=keys, columns="treatment", values="abundance").dropna()
    blocks = pairs.groupby("block").mean()
    blocks["session_pairs"] = pairs.groupby("block").size()
    assert len(blocks) == 5
    return blocks


def two_study_re(log_ratios, variances):
    # Two-study Paule–Mandel moment solution; modified Hartung–Knapp t interval (df = 1).
    tau2 = max(0., (np.diff(log_ratios)[0]**2 - sum(variances)) / 2)
    weights = 1 / (variances + tau2)
    mu = np.average(log_ratios, weights=weights)
    q = sum(weights * (log_ratios - mu)**2)
    half = t.ppf(.975, 1) * np.sqrt(max(1., q) / sum(weights))
    return tau2, *np.exp([mu, mu - half, mu + half])


def run():
    knop = pd.read_csv(DB / "knop_sources/visitation_summary_primary.csv").query(
        "endpoint == 'all_nocturnal_visits'").iloc[0]
    lu = pd.read_csv(DB / "lu_sources/visitation_original_rows.csv").query("sampling_time == 'Nocturnal'")
    sw = knop.mean_lit / knop.mean_dark
    summary = []
    models = []
    block_tables = []
    for label, check in [("paired_sessions", False), ("paired_sessions_consistent_guilds", True)]:
        blocks = meadow_blocks(lu, check)
        block_tables.append(blocks.assign(rule=label))
        cn = blocks.Lit.mean() / blocks.Unlit.mean()
        influence = blocks.Lit / blocks.Lit.mean() - blocks.Unlit / blocks.Unlit.mean()
        var_cn = influence.var(ddof=1) / len(blocks)
        # Complete feasible correlation range for the two Swiss arm means, not an imputation.
        se_l = knop.se_lit / knop.mean_lit
        se_d = knop.se_dark / knop.mean_dark
        log_ratios = np.log([sw, cn])
        for correlation in np.linspace(-1, 1, 201):
            var_sw = se_l**2 + se_d**2 - 2 * correlation * se_l * se_d
            tau2, rr, low, high = two_study_re(log_ratios, np.array([var_sw, var_cn]))
            models.append(dict(rule=label, swiss_paired_correlation=correlation, tau2=tau2,
                               ratio=rr, low=low, high=high, swiss_variance=var_sw, tibet_variance=var_cn))
        summary.append((label, "community_nocturnal_visits", sw, cn))
    # Arithmetic means from the Parkinson final experimental-unit census and Gomes
    # observed-web table (one bridge); exact numerators and source locations in the report.
    summary.append(("final_census", "web_prey_stock", 37.8 / 12.8, (1019 / 26) / (210 / 27)))
    results = []
    for rule, endpoint, a, b in summary:
        logs = np.log([a, b])
        mu = logs.mean()
        half = t.ppf(.975, 1) * logs.std(ddof=1) / np.sqrt(2)
        results.append(dict(rule=rule, endpoint=endpoint, programmes=2, ratio_first=a, ratio_second=b,
                            equal_weight=np.exp(mu), reference_low=np.exp(mu-half), reference_high=np.exp(mu+half)))
    results = pd.DataFrame(results)
    models = pd.DataFrame(models)
    pd.concat(block_tables).reset_index().to_csv(OUT / "paired_night_visit_blocks.csv", index=False)
    results.to_csv(OUT / "two_pathway_endpoint_summary.csv", index=False)
    models.to_csv(OUT / "night_visit_meta_correlations.csv", index=False)
    print(results.round(4).to_string(index=False))
    print(models.groupby("rule")[["ratio", "low", "high"]].agg(["min", "max"]).round(4))
    print(pd.concat(block_tables).groupby("rule").session_pairs.sum())


if __name__ == "__main__":
    run()
