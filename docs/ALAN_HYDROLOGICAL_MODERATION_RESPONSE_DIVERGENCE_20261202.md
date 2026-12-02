# Hydrological moderation of ALAN-induced drift/benthos response divergence

2026-12-02. New exploratory computation from frozen, previously source-verified EERES 2021 header-tank summaries; no new primary download or raw Excel re-extraction this turn. No modification of main manuscript or meta-analysis catalogue. The EERES 2024 and 2026 papers concern the same physical experimental programme, not two independent studies.

## Inputs and scope

Pinned prior PR #101 head `437011edd2de22904535d648d47e56d94ff48ad2`; input [original_reanalysis_20261123.json](https://github.com/zuizui0223/alan/blob/437011edd2de22904535d648d47e56d94ff48ad2/database/alan_experiments/arthropod_expansion_20261122/eeres2021_source_reanalysis/original_reanalysis_20261123.json), Git blob `068b7879feaca1d884e50b97bf21aa3b059ebe6f`. Original Dryad DOI 10.5061/dryad.rfj6q57k5, Excel SHA256 496dcfa07436619084dc677317525dc674775e9965a0fdfb482cfa1cb4d8977f. Original studies DOI 10.1016/j.scitotenv.2023.168836 and 10.1002/ecog.07758. Prior source methods and code in pinned PR, including source gate at scripts/acquisition/alan_eeres_2021_source_gate.py. Reviewed lines 95–151: both endpoints and all treatments are explicitly ordered ht1 through ht6. There are 18 flumes nested in 6 header tanks. Compare upstream sections; CT, L, F (low flow/pooling), L+F. Drift counts averaged over four repeated collections; benthos counts over two subsamples. Header is the conservative replication unit, not 18 flumes or 216 data rows. The source contains 144 drift and 72 upstream benthos rows. All means are positive; no pseudocount.

The previous PR estimated drift/benthos response ratios separately by flow treatment and each endpoint's light-by-flow interaction. **New target:** the difference of those interactions, i.e. does flow modify divergence between the two measured endpoints? This is a higher-order contrast, not a comparison of significance labels. Abundance and richness are two dependent exploratory outcomes. The treatment F combines flow reduction and pooling; do not interpret it as a pure soil moisture or water availability gradient.

## Estimator and results

For endpoint e and flow f, r_ef=log(mean_header(Lit_ef)/mean_header(Control_ef)). D_f=r_drift,f-r_benthos,f. New contrast H=D_low-D_normal. exp(H) is a ratio of response-ratio ratios; 1 is no hydrological moderation of endpoint divergence.

Use full stored 8x8 shared-header logRR covariance V; order drift abundance normal/low, drift richness normal/low, benthos abundance normal/low, benthos richness normal/low. Contrast coefficients for abundance (-1,+1,0,0,+1,-1,0,0) and richness (0,0,-1,+1,0,0,+1,-1). SE=sqrt(w'Vw), t5 approximations. Two-outcome Holm sensitivity is *only* for these two newly defined comparisons, not the full history of exploratory tests. No preregistration or global multiplicity claim.

| Outcome | Normal D ratio | Reduced-flow D ratio | H log | exp(H) | SE | t5 95% interval | nominal p | Holm p (2) |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| abundance | 1.668981 | .700477 | -.868207 | .419703 | .102253 | .322692–.545879 | .00037247 | .00074494 |
| richness | 1.364493 | 1.045416 | -.266368 | .766157 | .117754 | .566055–1.036996 | .07316112 | .07316112 |

The abundance light RR: normal drift 1.239884, benthos .742899; low flow drift .872222, benthos 1.245184. These are **point-estimate directions**; do not say each simple effect is significant. The direct H contrast is resolved under the shared-header delta/t assumptions. Richness is not clearly resolved under the primary t interval.

## Robustness

Enumerated all 6^6=46656 ordered bootstrap samples of six whole headers with replacement, retaining all treatment and endpoint measurements together. Percentile quantiles use floor((B-1)*p), no Monte Carlo error. Abundance exp(H) .342366–.501919; richness .603093–.910923. Small-sample percentile intervals may be anticonservative: note the disagreement for richness with the delta/t and geometric-header t intervals. Do not promote richness to a confirmed result based on the bootstrap alone.

Leave-one-header-out exp(H): abundance .401926, .403803, .461108, .427709, .415451, .413911; richness .739555, .725451, .743707, .844873, .799561, .743883. No single header drives the negative direction.

Alternative estimand: compute H_b using each individual header's positive treatment/control means, then equal-header mean on log scale. For abundance exp(H_b) by ht1–ht6 = .580122, .427316, .262642, .428425, .507371, .774647; geometric mean .471328 (t5 interval .322275–.689317). For richness .917040, .837681, .906107, .476284, .570320, .898977; geometric mean .744269 (.552699–1.002239). All six negative log contrasts for each endpoint. Exhaustive 2^6 sign reversal of the block log contrasts gives two-sided reference p=.03125 for each (Holm p=.0625 if treating both as one family). Sign reversal assumes symmetric independent block effects, not verified physical randomized assignment; label it as a reference sensitivity. The small n and exploratory analysis mean confidence in direction is stronger than formal multiplicity-corrected certainty.

## Independent context (not newly estimated)

Sullivan 2013 wetland study (2019 DOI 10.1002/eap.1821; pinned PR #101) has 3 independent blocks and four lighting arms sharing dark controls. Its existing colour-balanced reanalysis gives aquatic emergent-trap RR 2.587 vs spider-web-number RR .353; RRR 7.322 (t2 interval 1.465–36.588; Holm p=.067). Unlike Parkinson's spider abundance endpoint, this is web number. Not a second hydrological-moderation test.

Manfrin 2025 DOI 10.1007/s00027-025-01161-7, same two physical Westhavelland sites, aquatic dipteran emergence RR .4745 vs flying-adult trap RR 7.9831; ratio of response ratios 16.82 descriptive only; one lit and one dark site, different sampling windows. Not inferential replication. Manfrin 2017 and 2025 share physical sites; avoid double counting. These are examples of nonuniform observation responses, not pooled evidence of a common mechanism.

## Replay

Obtain the pinned JSON via its GitHub link above, save as original_reanalysis_20261123.json. Python stdlib replay below is equivalent to the executed JS calculation; this filesystem-based Python wrapper was not run in this turn.

```python
import itertools, json, math, statistics as st
d=json.load(open("original_reanalysis_20261123.json"))
v=d["joint_shared_HT"]["covariance_logRR"]
x=[e for endpoint in ("drift","benthos") for m in ("abund","rich") for e in d["effect_summaries"][endpoint][m]]
n=6
assert all(len(e["block_treatment_values"])==len(e["block_control_values"])==n for e in x)
def calc(w,ix):
    logs=[math.log(sum(e["block_treatment_values"][i] for i in ix)/
                   sum(e["block_control_values"][i] for i in ix)) for e in x]
    return sum(a*b for a,b in zip(w,logs))
def p_t5(t):
    theta=math.atan(abs(t)/math.sqrt(5))
    return 1-(3*theta/8+math.sin(2*theta)/4+math.sin(4*theta)/32)/(3*math.pi/16)
ps=[]
for w in ((-1,1,0,0,1,-1,0,0),(0,0,-1,1,0,0,1,-1)):
    h=calc(w,list(range(n)))
    se=math.sqrt(sum(w[i]*w[j]*v[i][j] for i in range(8) for j in range(8)))
    p=p_t5(h/se);ps.append(p)
    print("primary",h,math.exp(h),se,p,[math.exp(h+k*2.5705818366*se) for k in (-1,1)])
    draws=sorted(math.exp(calc(w,ix)) for ix in itertools.product(range(n),repeat=n))
    print("bootstrap",len(draws),[draws[int((len(draws)-1)*q)] for q in (.025,.975)])
    print("LOO",[math.exp(calc(w,[j for j in range(n) if j!=i])) for i in range(n)])
    z=[calc(w,[i]) for i in range(n)]
    mu=st.mean(z);sd=st.stdev(z)/math.sqrt(n)
    pflip=sum(abs(st.mean(a*b for a,b in zip(z,s)))>=abs(mu)-1e-12
              for s in itertools.product((-1,1),repeat=n))/2**n
    print("equal header",list(map(math.exp,z)),math.exp(mu),
          [math.exp(mu+k*2.5705818366*sd) for k in (-1,1)],pflip)
print("Holm two", [min(1,2*min(ps)),min(1,max(2*min(ps),max(ps)))])
```

## Interpretation gate

Water conditions may moderate how ALAN changes the relative abundance recorded in moving vs riverbed assemblages. This result does not measure redistribution of tracked individuals, emergence to terrestrial habitats, predation, pollination, plant recruitment or a wet vs dry terrestrial contrast. Reduced flow with pooling is not equivalent to high/low Ellenberg moisture. The primary macro result (+.534 moisture enrichment) remains unchanged; no attribution to this mechanism is warranted. Next require independent flow-by-light studies with comparable endpoints (or novel matched field experiment), and distinguish hydraulic habitat connectivity from plant wetness and detection. The observation-level interaction may be a mechanism candidate, not established generality.
