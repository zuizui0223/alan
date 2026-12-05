"""Synthetic implementation tests only. Never read original botanical outcomes.

Tests the exact locked estimator against independent, explicit dummy-variable
weighted least squares, plus the one-shot early-stop and denominator logic.
No model selection, empirical sensitivity analysis, or result promotion.
"""
import argparse
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import duckdb
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsqr
from scipy.stats import t

import final_life_history_holdout as m


def frame():
    # Synthetic and deliberately unrelated to the empirical survey coordinates.
    rng=np.random.default_rng(1048)
    # 32 artificial sites, 16 blocks, 32 taxa, 5 years. Orthogonal source
    # patterns distribute support across blocks; noise gives clustered variance.
    n_sites,n_species,n_years=32,32,5
    i,j,k=np.meshgrid(np.arange(n_sites),np.arange(n_species),np.arange(n_years),indexing="ij")
    d=pd.DataFrame(dict(site=i.ravel(),unit_id=i.ravel(),block=i.ravel()//2,
        sp=["fixture_taxon_%02d"%s for s in j.ravel()],
        life=np.where(j.ravel()<n_species//2,"short","polyherb"),
        y=2019+k.ravel()))
    base=rng.normal(size=(n_sites,n_years))
    # Independent non-additive site-year covariates. Keep all observed doses positive.
    d["dose"]=3+base[i.ravel(),k.ravel()]*.5
    for c in m.CTRL:
        v=rng.normal(size=(n_sites,n_years))
        d[c]=v[i.ravel(),k.ravel()]
    sh=d.life.eq("short").to_numpy(float)
    block_r=rng.normal(scale=.65,size=n_sites//2)
    sp_r=rng.normal(scale=.7,size=n_species)
    d["rate"]=(40-4*sh*d.dose+sh*block_r[i.ravel()//2]*d.dose+
        sp_r[j.ravel()]*d.dose+rng.normal(scale=1.2,size=len(d))+
        rng.normal(size=(n_sites,n_species))[i.ravel(),j.ravel()]+
        rng.normal(size=(n_sites,n_years))[i.ravel(),k.ravel()]+
        rng.normal(size=(n_species,n_years))[j.ravel(),k.ravel()])
    return d


def explicit_reference(d):
    d=m.prune_late(d)
    w=1/d.groupby("sp").sp.transform("size").to_numpy(float)
    sw=np.sqrt(w)
    sh=d.life.eq("short").to_numpy(float)
    x=sh*d.dose.to_numpy()
    n=len(d)
    def dummy(v):
        a=pd.factorize(v)[0]
        return sparse.csr_matrix((np.ones(n),(np.arange(n),a)),shape=(n,a.max()+1))
    Z=sparse.hstack([dummy(d.sp_site),dummy(d.site_year),dummy(d.sp_year),
                    sparse.csr_matrix(sh[:,None]*d[m.CTRL].to_numpy(float))],
                    format="csr").multiply(sw[:,None]).tocsr()
    def residual(y):
        z=y*sw
        a=lsqr(Z,z,atol=1e-12,btol=1e-12,iter_lim=10000)
        if a[1] not in [1,2]:raise AssertionError(f"Reference solver {a[1]}")
        return z-Z@a[0]
    xr=residual(x);yr=residual(d.rate.to_numpy())
    ss=xr@xr
    beta=xr@yr/ss
    error=yr-beta*xr
    score=xr*error/ss
    def variance(keys):
        q=pd.Series(score).groupby(keys).sum().to_numpy()
        return q@q*len(q)/(len(q)-1)
    v=variance(d.block)+variance(d.sp)-variance([d.block,d.sp])
    assert v>0
    def eff(keys):
        a=pd.Series(xr*xr/ss).groupby(keys).sum().to_numpy()
        return 1/(a@a)
    se=np.sqrt(v)
    half=t.ppf(.975,min(d.block.nunique(),d.sp.nunique())-1)*se
    return dict(estimate=beta,se=se,low=beta-half,high=beta+half,
                effective_blocks=eff(d.block),effective_species=eff(d.sp))


class LockedTest(unittest.TestCase):
    def test_absorption_fixture(self):
        m.self_test()

    def test_independent_late_fit(self):
        d=frame()
        fit=m.late_primary(d)
        self.assertEqual(fit["status"],"estimated",fit)
        ref=explicit_reference(d)
        for k,v in ref.items():np.testing.assert_allclose(fit[k],v,rtol=2e-7,atol=2e-8,err_msg=k)
        self.assertLess(fit["estimate"],0)
        print("Synthetic explicit-reference comparison:",json.dumps(fit,sort_keys=True))

    def test_stop_when_small(self):
        fit=m.late_primary(frame().query("site < 10").copy())
        self.assertEqual(fit["status"],"insufficient_support")
        self.assertNotIn("estimate",fit)

    def test_early_candidate_sign_and_no_outcome_leakage(self):
        d=frame().query("site < 20").copy()
        d["rate"]=50+np.where(d.life.eq("short"),-2.,2.)*d.dose
        d["y"]-=10
        fit=m.early_scores(d)
        self.assertTrue(fit.status.eq("estimated").all(),fit)
        self.assertTrue(fit.loc[fit.life.eq("short"),"selected"].all())
        self.assertFalse(fit.loc[fit.life.eq("polyherb"),"selected"].any())

    def test_fixed_roster_zeros(self):
        survey=pd.DataFrame(dict(site=[1,1],y=[2000,2002],visits=[2,2],dose=[1.,2.]))
        for c in m.CTRL:survey[c]=0.
        roster=pd.DataFrame(dict(site=[1,1],sp=["A","B"],life=["short","polyherb"]))
        hits=pd.DataFrame(dict(site=[1,1,1],y=[2000,2000,2002],sp=["A","B","B"],hits=[2,2,1]))
        with duckdb.connect(":memory:") as db:
            db.register("fixture_hits",hits)
            db.execute("create table year_hits as select * from fixture_hits")
            d=m.extract_grid(db,survey,roster).sort_values(["sp","y"])
        self.assertEqual(len(d),4)
        self.assertEqual(d.rate.tolist(),[100.,0.,100.,50.])

    def test_missing_original_trait_cache_is_input_error(self):
        ids=["fixture_%03d"%i for i in range(363)]
        wet=pd.DataFrame(dict(sp=ids,species=ids,accepted=ids,account_name=ids,
            indicator=np.full(363,8.),status=["verified"]*270+["no_exact_account"]*93))
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            with patch.object(m,"source",return_value=wet), \
                 patch.object(m,"lifespan_table",side_effect=AssertionError("Should stop at preflight")):
                with self.assertRaisesRegex(FileNotFoundError,"270 of 270"):
                    m.traits(root,root/"unused.xlsx")

    def test_empty_early_selection_outputs_stop_before_late(self):
        # Inject a synthetic source with no early prospective records; run
        # the real one-shot orchestration and original SQL against a fixture DB.
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);dbpath=root/"fixture.duckdb";accounts=root/"accounts";accounts.mkdir()
            floraveg=root/"fixture.xlsx";floraveg.write_bytes(b"not an original trait source")
            survey=pd.DataFrame(dict(site=[1,1],unit_id=[1,1],block=[1,1],y=[2013,2019],
                  visits=[1,1],dn=[10.,12.],dose=[1.,1.2],start=[2013,2013],prospective=[False,True]))
            for c in m.CTRL:survey[c]=0.
            t=pd.DataFrame(dict(sp=["A"],life=["short"]))
            hits=pd.DataFrame(dict(site=[1,1],y=[2013,2019],sp=["A","A"],hits=[1,1]))
            with duckdb.connect(str(dbpath)) as db:
                db.register("s",survey);db.register("h",hits)
                db.execute("create table year_surveys as select site,y,visits,dn from s")
                db.execute("create table year_hits as select * from h")
            out=root/"result"
            actual_extract=m.extract_grid
            called=[]
            def guard(db,s,r):
                called.extend(s.y.tolist())
                assert s.y.le(2013).all(),"Late outcomes accessed before support gate"
                return actual_extract(db,s,r)
            with patch.object(m,"traits",return_value=(t,{"fixture":True})), \
                 patch.object(m,"survey_metadata",return_value=survey), \
                 patch.object(m,"extract_grid",side_effect=guard):
                m.run(argparse.Namespace(db=dbpath,accounts=accounts,floraveg=floraveg,out=out))
            result=json.loads((out/"result.json").read_text())
            self.assertEqual(result["early_selected"],0)
            self.assertEqual(result["primary"]["status"],"insufficient_early_selected_species")
            self.assertFalse(result["primary"]["late_outcomes_read"])
            self.assertEqual(called,[])
            self.assertTrue((out/"early_candidates_local.csv").exists())
            self.assertIn("Late species outcomes were not accessed",(out/"supplement_result.md").read_text())
            # No overwrite of the original output directory.
            with patch.object(m,"traits",return_value=(t,{})), \
                 patch.object(m,"survey_metadata",return_value=survey):
                with self.assertRaises(FileExistsError):
                    m.run(argparse.Namespace(db=dbpath,accounts=accounts,floraveg=floraveg,out=out))


if __name__=="__main__":
    unittest.main(verbosity=2)
