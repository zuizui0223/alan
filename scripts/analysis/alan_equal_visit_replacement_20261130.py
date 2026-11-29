import json,zipfile,hashlib,sys
from collections import defaultdict
import numpy as np

def analyze(raw):
    assert hashlib.sha256(raw).hexdigest()=='b30777c5dfbe2c6a508504effc0b9726e5b71648c67ad0e877abe4da776c069e'
    d=json.loads(raw); assert d['original_Page_taxonlevel_source_n']==623
    assert d['original_Page_source_CSV_SHA256']=='e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a'
    def scenario(v,p):
        assert 0<v<1 and 0<=p<=1
        rr=(1-p)/(1-v)
        return dict(v=v,p=p,remaining=1-p,equal_visits=rr,half_loss=1+.5*(rr-1),multiplier=None if p==1 else 1/rr,replacements_per_lost_visit=None if p==1 else p*(1-v)/(v*(1-p)))
    result={}
    for mode,key in [('published','source_original_no_taxon_change'),('vanessa_excluded','excluding_independently_verified_Vanessa_mislabeled_moth')]:
        source=d[key]['all_eligible_source_plant_groups']; assert len(source)==72 and len({r['source_study'] for r in source})==33
        rows=[dict(study=r['source_study'],plant=r['source_plant'],n=r['original_source_pollinator_taxa'],zero=r['source_zero_single_visit_pollen_taxa_n'],match=r['top_visitor_equals_top_functional_pollen'],top_visit=dict(taxon=r['top_visitor_taxon'],**scenario(r['top_visitor_visit_rate_share'],r['top_visitor_functional_pollen_share'])),top_pollen=dict(taxon=r['top_functional_taxon'],**scenario(r['top_pollen_taxon_visit_share'],r['top_pollen_taxon_function_share']))) for r in source]
        rng=np.random.default_rng(20261130)
        summary={}
        for label,rs in [('all',rows),('all_q_positive',[r for r in rows if r['zero']==0]),('at_least5',[r for r in rows if r['n']>=5]),('omit_Cunnold',[r for r in rows if r['study']!='Cunnold_2018_1']),('rank_mismatch',[r for r in rows if not r['match']])]:
            by=defaultdict(list)
            for r in rs:by[r['study']].append(r)
            res={}
            for target in ['top_visit','top_pollen']:
                a=np.array([r[target]['equal_visits'] for r in rs]); study=np.array([np.mean([r[target]['equal_visits'] for r in vals]) for vals in by.values()]); boot=study[rng.integers(0,len(study),size=(10000,len(study)))].mean(axis=1)
                res[target]=dict(mean=float(a.mean()),median=float(np.median(a)),n_shortfall=int(sum(a<1-1e-10)),n_below80=int(sum(a<.8-1e-10)),n_below50=int(sum(a<.5-1e-10)),n_half_loss_below80=int(sum(1+.5*(a-1)<.8-1e-10)),study_equal_mean=float(study.mean()),study_bootstrap95=np.quantile(boot,[.025,.975]).tolist(),median_multiplier=float(np.median([r[target]['multiplier'] for r in rs if r[target]['multiplier'] is not None])),median_replacements_per_lost_visit=float(np.median([r[target]['replacements_per_lost_visit'] for r in rs if r[target]['replacements_per_lost_visit'] is not None])),n_impossible=sum(r[target]['multiplier'] is None for r in rs),loo_mean_range=[float(min((study.sum()-study)/(len(study)-1))),float(max((study.sum()-study)/(len(study)-1)))])
            summary[label]=dict(n=len(rs),studies=len(by),**res)
        result[mode]=dict(summary=summary,rows=rows,wet=[r for r in rows if r['plant'] in ['Erica_tetralix','Eupatorium_cannabinum']])
    return result

if __name__=='__main__':
    with zipfile.ZipFile(sys.argv[1]) as z:raw=z.read('page_source_functional_rank_mismatch.json')
    print(json.dumps(analyze(raw),ensure_ascii=False,indent=2,allow_nan=False))
