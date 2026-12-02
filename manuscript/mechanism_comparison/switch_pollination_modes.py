"""Compare wet insect- and wind-pollinated plant re-recording at archived light switches."""
import pandas as pd
from dimming_recovery import OUT, summary, compare_blocks


def changes(pairs, series_key, panel):
    """Both survey years must exist. Group membership comes from the fixed first-year roster."""
    out = pairs.copy()
    for period in ["pre", "post"]:
        year = panel.rename(columns={"site": series_key, "y": period})
        out = out.merge(year, on=[series_key, "block", period], how="left", validate="many_to_one",
                        suffixes=(None, "_unused"), indicator=True)
        assert out.pop("_merge").eq("both").all()
        out = out.rename(columns={col: col + "_" + period for col in ["ni", "nv", "hi", "hv", "visits"]})
    for size in ["ni", "nv"]:
        assert out[size + "_pre"].equals(out[size + "_post"])
    out["both"] = out.ni_pre.gt(0) & out.nv_pre.gt(0)
    for label, hits, size in [("insect", "hi", "ni"), ("wind", "hv", "nv")]:
        for period in ["pre", "post"]:
            trials = out[size + "_" + period] * out["visits_" + period]
            detections = out[hits + "_" + period]
            assert out["visits_" + period].gt(0).all() and detections.between(0, trials).all()
            out[label + "_" + period] = 100 * detections / trials.where(trials.gt(0))
        out[label] = out[label + "_post"] - out[label + "_pre"]
    out["gap"] = out.insect - out.wind
    return out


def run():
    sites = pd.read_csv(OUT / "dimming_switch_sites.csv").query("stable_controls > 0").rename(
        columns={"site": "focal_site", "y_pre": "pre", "y_post": "post"})
    keys = ["direction", "block", "focal_site", "pre", "post"]
    sites = sites[keys + ["stable_controls"]]
    controls = pd.read_csv(OUT / "dimming_local_comparators.csv").query("stable")
    controls = controls[keys + ["control_site", "control_coordinate"]]
    assert not controls.duplicated(keys + ["control_site"]).any()
    assert sites.set_index(keys).stable_controls.sort_index().equals(controls.groupby(keys).size().sort_index())
    panel = pd.read_csv(OUT / "unselected_annual_panel.csv.gz",
                        usecols=["site", "block", "y", "ni", "nv", "hi", "hv", "visits"])
    assert not panel.duplicated(["site", "y"]).any()
    sites = changes(sites, "focal_site", panel)
    controls = changes(controls, "control_site", panel)
    controls = controls.merge(sites[keys + ["both"]].rename(columns={"both": "focal_both"}),
                              on=keys, validate="many_to_one")
    controls["retained"] = controls.both & controls.focal_both
    use = controls[controls.retained]
    outcomes = ["insect", "wind", "gap"]
    means = use.groupby(keys)[outcomes].mean().add_prefix("control_")
    sites = sites.join(means, on=keys).join(use.groupby(keys).size().rename("controls_used"), on=keys)
    sites["controls_used"] = sites.controls_used.fillna(0).astype(int)
    for v in outcomes:
        sites["adjusted_" + v] = sites[v] - sites["control_" + v]
    analytic = sites[sites.controls_used.gt(0)]
    sites.to_csv(OUT / "switch_pollination_sites.csv", index=False)
    controls.to_csv(OUT / "switch_pollination_controls.csv", index=False)
    estimates = []
    for direction, g in sites.groupby("direction", sort=False):
        f = analytic[analytic.direction.eq(direction)]
        c = use[use.direction.eq(direction)]
        print(direction, "original / both / retained / blocks / control links / control series:",
              len(g), int(g.both.sum()), len(f), f.block.nunique(), len(c), c.control_site.nunique())
        for v in outcomes:
            for prefix in ["", "control_", "adjusted_"]:
                values = f.groupby("block")[prefix + v].mean()
                estimates.append(dict(direction=direction, group=prefix.strip("_") or "focal", outcome=v,
                                      sites=len(f), **summary(values)))
    by_block = analytic.pivot_table(index="block", columns="direction", values="adjusted_gap")
    dim, bright = [by_block[d].dropna() for d in ["dimming", "brightening"]]
    estimates.append(dict(direction="dimming_minus_brightening", group="adjusted", outcome="gap",
                          sites=len(analytic), **compare_blocks(dim, bright)))
    shared = dim.index.intersection(bright.index)
    estimates.append(dict(direction="dimming_minus_brightening_shared_blocks", group="adjusted", outcome="gap",
                          sites=int(analytic.block.isin(shared).sum()), **summary(dim.loc[shared] - bright.loc[shared])))
    results = pd.DataFrame(estimates)
    results.to_csv(OUT / "switch_pollination_results.csv", index=False)
    print(results.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
