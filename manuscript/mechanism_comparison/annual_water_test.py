"""Same-site years with comparable brightening, contrasting maintained and shrinking open water."""
import numpy as np
import pandas as pd
from scipy.stats import t
from compare import OUT


def transitions(panel):
    panel = panel.copy()
    panel["candidate_rate"] = 100*panel.hc/(panel.nc*panel.visits)
    panel["reference_rate"] = 100*panel.hr/(panel.nr*panel.visits)
    panel["gap"] = panel.candidate_rate - panel.reference_rate
    # Restrict only light and water at t-1 and t. The outcome needs a real survey at t+1.
    previous = panel[["site","y","dn","water_area","gap","visits"]].copy()
    previous.y += 1
    following = panel[["site","y","candidate_rate","reference_rate","gap","visits"]].copy()
    following.y -= 1
    f = panel.merge(previous, on=["site","y"], suffixes=("", "_pre"), validate="1:1").merge(
        following, on=["site","y"], suffixes=("", "_post"), validate="1:1")
    f["change_light"] = f.dn - f.dn_pre
    f["change_water"] = f.water_area - f.water_area_pre
    f["response"] = f.gap_post - f.gap_pre
    f["post_change"] = f.gap_post - f.gap
    f["state"] = np.select([f.change_water.lt(-1),
                             f.change_water.abs().le(1) & f.water_area.ge(1)],
                            ["shrinking", "maintained"], default="other")
    return f


def pairs(f, caliper):
    columns = ["site","unit_id","block","y","dn_pre","water_area_pre","change_light","change_water",
               "gap_pre","gap_post","response","post_change","visits_pre","visits_post"]
    a = f.loc[f.state.eq("maintained"),columns]
    b = f.loc[f.state.eq("shrinking"),columns]
    p = a.merge(b,on=["site","unit_id","block"],suffixes=("_maintained","_shrinking"))
    p["light_distance"] = (p.change_light_maintained-p.change_light_shrinking).abs()
    p["year_distance"] = (p.y_maintained-p.y_shrinking).abs()
    p = p[p.light_distance.le(caliper)].sort_values(
        ["light_distance","year_distance","y_maintained","y_shrinking","site"])
    # Select one pair per coordinate by exposure-only criteria.
    p = p.drop_duplicates("unit_id").sort_values("unit_id")
    p["contrast"] = p.response_maintained - p.response_shrinking
    return p


def counts(label, f):
    return dict(stage=label, rows=len(f), sites=f.site.nunique(), coordinates=f.unit_id.nunique(),
                blocks=f.block.nunique())


def run():
    panel = pd.read_csv(OUT / "annual_water_panel.csv.gz")
    f = transitions(panel)
    flow = [counts("survey_years",panel), counts("three_consecutive_surveys",f)]
    f = f[f.y.gt(f.start+1)].dropna(subset=["change_light","change_water"])
    flow.append(counts("pre_year_after_roster_and_complete_exposure",f))
    f = f[f.water_area_pre.ge(1)]
    flow.append(counts("pre_water_at_least_one_percent",f))
    exposed = f[f.change_light.gt(0)]
    flow.append(counts("brightening",exposed))
    for state in ["maintained","shrinking"]:
        flow.append(counts("brightening_"+state,exposed[exposed.state.eq(state)]))
    all_pairs = pairs(exposed, np.inf)
    flow.append(counts("coordinates_both_states_before_caliper",all_pairs))
    matched = pairs(exposed, 1)
    flow.append(counts("paired_coordinates_one_DN_caliper",matched))
    matched.to_csv(OUT/"annual_water_pairs.csv",index=False)
    # Keep both observations even when the three-year windows overlap; flag this explicitly.
    results = []
    for name, df in [("primary",matched),("nonoverlapping_primary_pairs",matched[matched.year_distance.gt(2)])]:
        x = df.groupby("block").contrast.mean()
        mean = x.mean()
        half = x.sem()*t.ppf(.975,len(x)-1) if len(x)>1 else np.nan
        results.append(dict(comparison=name, coordinates=len(df), blocks=len(x), negative_blocks=x.lt(0).sum(),
                            equal_block_mean=mean, low=mean-half, high=mean+half))
    pd.DataFrame(flow).to_csv(OUT/"annual_water_support.csv",index=False)
    pd.DataFrame(results).to_csv(OUT/"annual_water_results.csv",index=False)
    print(pd.DataFrame(flow).to_string(index=False))
    print(pd.DataFrame(results).to_string(index=False))


if __name__ == "__main__":
    run()
