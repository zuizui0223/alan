# Demographic pathway equivalence pilot (2026-12-02)

Recomputed all seven previously transcribed empirical COMPADRE matrices from [the prior pilot](ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md), without adding new matrices. Baseline Perron eigenvalues reproduced using 2000 power iterations, tolerance 2e-5 against reported values. Same stable initial vector and active stage mask. Data attribution and CC BY-SA 4.0 terms as in prior pilot.

Define R(u,f) = active sum of (uU+fF+C)^10 v divided by active sum of A^10 v. C=0 in these seven displayed matrices. u scales all survival/transition entries, including seed persistence where present; it does not isolate adult mortality or growth, nor hold survival fixed while changing conditional growth. f scales sexual recruitment. Equal proportional perturbations are hypothetical and not equal measured exposure. Compute the equivalent U loss 100(1-u*) by bisection solving R(u*,1)=R(1,.87). All seven have positive active baselines and a bracketed solution.

| Matrix ID | Species | Population | F loss 13%: active loss % | U loss 13%: active loss % | Equivalent U loss % |
|---|---|---|---:|---:|---:|
|245732|Succisa pratensis|Mesic ungrazed|1.53445|74.71879|0.15636|
|245728|Succisa pratensis|Moist ungrazed|11.32586|71.79303|1.31077|
|245735|Succisa pratensis|Roadverge|9.46207|72.32943|1.06839|
|244960|Primula farinosa|Karbomosse|12.92947|71.16732|1.53263|
|244964|Primula farinosa|Rossholm|7.43639|72.96280|0.81718|
|244968|Primula farinosa|Flottskar|11.88320|71.54177|1.38742|
|242350|Cirsium palustre|Nasudden|36.80179|60.43599|6.64867|

Replay using DATA and perron from previous pilot:
```python
for sp,cand,pop,mid,reported,nseed,nflower,aa,fs in DATA:
    A=np.array(aa,float); F=np.zeros_like(A)
    for i,j,val in fs: F[i,j]=val
    U=A-F
    lam,v=perron(A)
    assert abs(lam-reported)<2e-5
    base=(np.linalg.matrix_power(A,10)@v)[nseed:].sum()
    def R(u,f):
        return (np.linalg.matrix_power(u*U+f*F,10)@v)[nseed:].sum()/base
    target=R(1,.87)
    assert R(0,1)<=target<=R(1,1)
    lo,hi=0.,1.
    for _ in range(60):
        m=(lo+hi)/2
        if R(m,1)<target: lo=m
        else: hi=m
    print(mid,100*(1-target),100*(1-R(.87,1)),100*(1-(lo+hi)/2))
```

Interpretation: all seven matrices are more sensitive to a 13% uniform U perturbation than a 13% F perturbation over ten years. A smaller hypothetical U perturbation (0.16–6.65%) can match the effect of 13% F loss. This is a demographic sensitivity comparison, not evidence that ALAN actually reduces U or that U is the dominant field mechanism. U includes several processes and seedbank survival; direct light, herbivory, competition and hydrology can all affect vital rates, so causal assignment is impossible here. Only one candidate species and two reference species, no inferential group comparison. No new COMPADRE acquisition this turn; full-release and wet/dry coverage remain untested. Next priority: extract measured ALAN effects on survival, growth and recruitment separately, and expand independent species coverage; compare perturbations only after matching vital-rate definitions and exposure. Keep main unchanged.
