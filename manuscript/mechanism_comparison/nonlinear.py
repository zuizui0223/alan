"""Paired geographic prediction comparisons with fixed forest and spline specifications."""
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from compare import OUT, joint_data, site_data


def basis(values, training):
    """Linear basis with a hinge at each distinct interior training quartile."""
    reference = values[training]
    knots = np.unique(np.quantile(reference, [0.25, 0.5, 0.75]))
    knots = knots[(knots > reference.min()) & (knots < reference.max())]
    terms = [values - reference.mean()]
    for knot in knots:
        hinge = np.maximum(values - knot, 0)
        terms.append(hinge - hinge[training].mean())
    return np.column_stack(terms)


def fit_splines(data, base, groups, train, test, y, predictions):
    light = basis(data.light.to_numpy(), train)
    common = np.column_stack([data[[v for v in base if v != "light"]], light])
    def predict(name, design):
        model = make_pipeline(StandardScaler(), Ridge(alpha=10))
        model.fit(design[train], y[train])
        predictions.loc[test, name] = model.predict(design[test])
    predict("baseline", common)
    for name, cols in groups.items():
        proxy = np.column_stack([basis(data[c].to_numpy(), train) for c in cols])
        main = np.column_stack([common, proxy])
        predict("main_" + name, main)
        products = (light[:, :, None] * proxy[:, None, :]).reshape(len(data), -1)
        predict(name, np.column_stack([main, products]))


def fit_forest(data, base, groups, train, test, y, predictions, seed):
    features = sum(groups.values(), [])
    sets = {"baseline": base, "all": base + features}
    for name, cols in groups.items():
        sets[name] = base + cols
        sets["omit_" + name] = base + [v for v in features if v not in cols]
    for name, cols in sets.items():
        x = data[cols].to_numpy()
        model = RandomForestRegressor(n_estimators=192, min_samples_leaf=10,
                                      max_features=1.0, random_state=seed, n_jobs=6)
        model.fit(x[train], y[train])
        predictions.loc[test, name] = model.predict(x[test])


def summarize(data, method, pred, groups):
    pred = pred.drop(columns="fold")
    assert pred.notna().all().all()
    y = data.rate_difference
    squared = pred.sub(y, axis=0)**2
    rows = []
    for population, mask in [("all", np.ones(len(y), dtype=bool)), ("brightening", data.light > 1e-8)]:
        errors = squared[mask]
        blocks = data.loc[mask, "block"]
        sums = errors.groupby(blocks).sum()
        sizes = blocks.value_counts().reindex(sums.index)
        draws = np.random.default_rng(20261202).integers(len(sums), size=(5000, len(sums)))
        for name in (["all"] if method == "forest" else []) + list(groups):
            comparisons = [("added_to_base", "baseline", name)]
            if name != "all":
                if method == "forest":
                    comparisons.append(("added_last", "omit_" + name, "all"))
                else:
                    comparisons.append(("interaction_only", "main_" + name, name))
            for label, before, after in comparisons:
                diff = sums[before] - sums[after]
                denominator = sums.baseline
                interval = np.quantile(100 * diff.to_numpy()[draws].sum(axis=1) /
                                       denominator.to_numpy()[draws].sum(axis=1), [0.025, 0.975])
                rows.append(dict(method=method, population=population, comparison=label, proxy=name,
                                 sites=len(errors), blocks=len(sums), baseline_mse=errors.baseline.mean(),
                                 mse_before=errors[before].mean(), mse_after=errors[after].mean(),
                                 gain_pct=100*diff.sum()/denominator.sum(),
                                 equal_block_gain_pct=100*(diff/sizes).mean()/(denominator/sizes).mean(),
                                 blocks_improved=(diff > 0).sum(), low=interval[0], high=interval[1]))
    return rows


if __name__ == "__main__":
    data, base, blocks = joint_data(*site_data())
    data = data.sort_values("unit_id").reset_index(drop=True)
    groups = {name: [c for c in cols if not c.startswith("light_x_")] for name, cols in blocks.items()}
    assert len(data) == data.unit_id.nunique() == 1109 and data.block.nunique() == 52
    y = data.rate_difference.to_numpy()
    predictions = {name: pd.DataFrame(index=data.index) for name in ["forest", "spline"]}
    for fold, (train, test) in enumerate(GroupKFold(5).split(data, groups=data.block)):
        assert set(data.block.iloc[train]).isdisjoint(data.block.iloc[test])
        for pred in predictions.values():
            pred.loc[test, "fold"] = fold
        fit_forest(data, base, groups, train, test, y, predictions["forest"], 210 + fold)
        fit_splines(data, base, groups, train, test, y, predictions["spline"])
    rows = []
    for name, pred in predictions.items():
        data[["unit_id", "block", "light", "rate_difference"]].join(pred).to_csv(
            OUT / (name + "_holdouts.csv.gz"), index=False, compression={"method": "gzip", "mtime": 0})
        rows.extend(summarize(data, name, pred, groups))
    pd.DataFrame(rows).to_csv(OUT / "nonlinear_scores.csv", index=False)
