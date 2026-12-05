"""Compare geographical RF labels and moisture, retaining evaluable strata only."""
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from screen import OUT


def matched(frame, exposure, outcome):
    # Sampling bands are those used for the original wet-affinity analysis.
    frame=frame.copy()
    frame["island_band"]=pd.cut(frame.island_share,[-.01,.25,.75,1],labels=False)
    frame["site_band"]=pd.cut(frame.n,[0,10,30,100,300,1000,np.inf],labels=False)
    contributions=[]; random_diffs=np.zeros(3999); rng=np.random.default_rng(420911)
    n_cases=n_ref=0
    for _,group in frame.groupby(["cell","island_band","site_band"],sort=True):
        mask=group[exposure].to_numpy(bool)
        if mask.all() or not mask.any(): continue
        y=group[outcome].to_numpy(float); k=mask.sum()
        contributions.append(k*(y[mask].mean()-y[~mask].mean()))
        # In each draw select exactly k species in each stratum.
        picks=np.argpartition(rng.random((len(random_diffs),len(y))),k-1,axis=1)[:,:k]
        sums=y[picks].sum(axis=1)
        random_diffs+=sums-k*(y.sum()-sums)/(len(y)-k)
        n_cases+=k; n_ref+=len(y)-k
    observed=sum(contributions)
    return dict(cases_total=int(frame[exposure].sum()),cases_matched=int(n_cases),refs_matched=int(n_ref),
                raw_difference=frame.loc[frame[exposure],outcome].mean()-frame.loc[~frame[exposure],outcome].mean(),
                difference=observed/n_cases if n_cases else np.nan,
                p=(1+(abs(random_diffs)>=abs(observed)-1e-10).sum())/4000 if n_cases else np.nan)


def run():
    d=pd.read_csv(OUT/"regional_screens.csv")
    assert d.status.eq("evaluated").all() and not d.duplicated(["domain","sp"]).any()
    cases=d[d.domain.eq("Belgium")].set_index("sp").candidate
    outside=d[d.domain.eq("external")].assign(BE_candidate=lambda v:v.sp.map(cases))
    out=[]
    for domain,g in d.groupby("domain"):
        out.append(dict(domain=domain,comparison="moisture",**matched(g,"candidate","indicator")))
        declines=g[g.observed_at_brightening<0]
        out.append(dict(domain=domain,comparison="moisture_vs_other_decliners",**matched(declines,"candidate","indicator")))
    out.append(dict(domain="external",comparison="transfer_BE_candidate",**matched(outside,"BE_candidate","candidate")))
    pd.DataFrame(out).to_csv(OUT/"matched_comparisons.csv",index=False)
    tab=pd.crosstab(outside.BE_candidate,outside.candidate).reindex(index=[True,False],columns=[True,False])
    ci=odds_ratio(tab).confidence_interval()
    print(tab.to_string(),fisher_exact(tab),ci)
    for col in ["observed_at_brightening","light_response","gain_light","skill"]:
        outside[col+"_passed"]=outside[col]<0 if col in ["observed_at_brightening","light_response"] else outside[col]>0
    outside.to_csv(OUT/"external_species.csv",index=False)
    print(pd.DataFrame(out).to_string(index=False))
    print(outside.loc[outside.BE_candidate & outside.candidate,["species","indicator"]].to_string(index=False))


if __name__=="__main__":run()
