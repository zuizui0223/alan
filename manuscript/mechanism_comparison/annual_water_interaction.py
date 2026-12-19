"""Secondary signed-light contrast restricted to sites observed in both water states."""
import numpy as np
import pandas as pd
from scipy.stats import t
from annual_water_test import OUT, transitions


def fit(data):
    # Main effects, initial exposure and survey effort plus site and observation-year intercepts.
    state = data.state.eq("maintained").astype(float)
    controls = pd.DataFrame({"maintained":state,"light_change":data.change_light,
                             "initial_light":data.dn_pre,"initial_water":data.water_area_pre,
                             "log_pre_visits":np.log(data.visits_pre),"log_post_visits":np.log(data.visits_post)})
    design = pd.concat([controls, pd.get_dummies(data.site), pd.get_dummies(data.y)], axis=1).to_numpy(float)
    target = (state*data.change_light).to_numpy()
    y = data.response.to_numpy()
    residual = target - design @ np.linalg.lstsq(design, target, rcond=None)[0]
    scale = residual @ residual
    if scale < 1e-8:
        raise ValueError("No within-panel support for the interaction.")
    estimate = residual @ y / scale
    e = y - estimate*target
    e -= design @ np.linalg.lstsq(design,e,rcond=None)[0]
    score = pd.Series(residual*e/scale).groupby(data.block.to_numpy()).sum()
    leverage = pd.Series(residual**2/scale).groupby(data.block.to_numpy()).sum()
    rank = np.linalg.matrix_rank(design)+1
    k = len(score)
    se = np.linalg.norm(score) * np.sqrt(k/(k-1)*(len(data)-1)/(len(data)-rank))
    half = t.ppf(.975,k-1)*se
    return dict(slope_difference=estimate, low=estimate-half, high=estimate+half, years=len(data),
                sites=data.site.nunique(), blocks=k, effective_blocks=1/(leverage@leverage),
                largest_information_share=leverage.max(), residual_df=len(data)-rank)


if __name__ == "__main__":
    f = transitions(pd.read_csv(OUT/"annual_water_panel.csv.gz"))
    f = f[(f.y>f.start+1) & f.water_area_pre.ge(1) & f.state.ne("other") & f.change_light.notna()]
    f = f.groupby("site").filter(lambda g: g.state.nunique()==2)
    rows = [dict(omitted_block="none", **fit(f))]
    for block in sorted(f.block.unique()):
        rows.append(dict(omitted_block=str(block), **fit(f[f.block.ne(block)])))
    pd.DataFrame(rows).to_csv(OUT/"annual_water_interaction.csv",index=False)
    print(rows[0])
    print("omit-one slope range",min(r["slope_difference"] for r in rows[1:]),
          max(r["slope_difference"] for r in rows[1:]))
