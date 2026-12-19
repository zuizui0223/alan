"""Verify the published values against fitted rows and an explicit fixed-effect design."""
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsqr

from screen import OUT
from turnover import supported


def check():
    screen=pd.read_csv(OUT/"regional_screens.csv")
    labels=screen.pivot(index="sp",columns="domain",values="candidate")
    assert len(labels)==446 and (labels.Belgium&labels.external).sum()==3
    flags=(screen.observed_at_brightening<0)&(screen.light_response<0)&(screen.gain_light>0)&(screen.skill>0)
    assert flags.equals(screen.candidate)
    geography=pd.read_csv(OUT/"geographic_assignment.csv")
    outside=geography[geography.domain=="external"]; train=geography[geography.domain=="Belgium"]
    assert outside.nearest_train_km.min()>=100 and not set(outside.block)&set(train.block)
    pair=pd.read_csv(OUT/"survey_pairs.csv.gz")
    assert not pair.duplicated(["comparison","site","start","end"]).any()
    assert (pair.start%10000//100==pair.end%10000//100).all()
    assert (pair.end//10000-pair.start//10000==pair.gap).all()
    assert pair.gap.between(1,5).all()
    np.testing.assert_allclose(pair.net,pair["first"]+pair.returning+pair.loss,atol=1e-9)
    np.testing.assert_allclose(pair.redetection,100*(pair.rec_one/pair.old_one-pair.rec_two/pair.old_two),atol=1e-9)
    np.testing.assert_allclose(pair.net,100*(pair.end_one/(pair.end_one+pair.end_two)-pair.old_one/(pair.old_one+pair.old_two)),atol=1e-9)
    results=pd.read_csv(OUT/"turnover_tests.csv")
    for (country,grouptype),g in pair.groupby(["domain","comparison"]):
        d=supported(g)
        weights=1/d.groupby("unit_id").unit_id.transform("size").to_numpy()
        w=np.sqrt(weights)
        x=d[["light_10DN","avg_light","temperature","rain","gap","day_shift","log_richness_ratio"]].to_numpy()
        n=len(d)
        def dummies(series):
            code=pd.factorize(series)[0]
            return sparse.csr_matrix((np.ones(n),(np.arange(n),code)),shape=(n,code.max()+1))
        other=sparse.hstack([sparse.csr_matrix(x[:,1:]),dummies(d.series),dummies(d.country_year)],format="csr").multiply(w[:,None]).tocsr()
        # Independent reference using explicit dummy columns, estimating the light term by partial regression.
        light=x[:,0]*w
        fitted=lsqr(other,light,atol=1e-12,btol=1e-12,iter_lim=6000)
        resid=light-other@fitted[0]
        ys=["redetection","net","first","returning","loss"]
        ref=resid@(d[ys].to_numpy()*w[:,None])/(resid@resid)
        expected=results[results.domain.eq(country)&results.comparison.eq(grouptype)&results.effort_adjusted].set_index("outcome")
        np.testing.assert_allclose(ref,expected.loc[ys,"effect"],atol=1e-6)
    print("Verified geographic separation, classification, all pair identities and 35 fixed-effect coefficients.")


if __name__=="__main__":check()
