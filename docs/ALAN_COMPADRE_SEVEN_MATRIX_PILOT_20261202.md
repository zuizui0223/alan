# COMPADRE empirical-matrix feasibility pilot — 2026-12-02

## Provenance and scope

Executed in Python/NumPy on 2026-12-02. Official whole-database RData download not available in local runtime (DNS failure); R not installed. Instead manually transcribed separate A, F tables from official public matrix pages and checked U=A-F, C=0 against the displayed component tables. This is a convenience pilot of three species, seven population-level mean matrices (three source studies), not the completed COMPADRE screen. All selected matrices are annual, wild, divisible, unmanipulated (not known dark); the mixed-location pooled Succisa mean was not included. No individual matrices were added to their own means. All seven recomputed baseline spectral radii matched website values to within 2e-5. Initial transcription errors were caught by this check and corrected against source tables. No raw data release mirror.

COMPADRE Plant Matrix Database (2026), accessed 2 December 2026, https://compadre-db.org/ . Current listed release 6.26.3.0; website individual pages used, exact bulk release equivalence not independently confirmed. Data and derived pilot table/code containing source entries provided with attribution under CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/); see https://compadre-db.org/Help/UserAgreement and https://compadre-db.org/Help/HowToCite. Original publications:
- Mildén (2005), thesis, https://compadre-db.org/Publications/45250 (245732, 245728, 245735).
- Lindborg & Ehrlén (2002), https://doi.org/10.1046/j.1523-1739.2002.00509.x ; https://compadre-db.org/Species/46939 (244960, 244964, 244968).
- Ramula (2008), https://doi.org/10.1016/j.actao.2007.11.005 ; https://compadre-db.org/Publications/45287 (242350; unmanipulated control lightly grazed).

Fixed ALAN membership, source main 23f35623462287c686cfb878bffab94318a5696a, results/all_species_forest/wet_reproduction/species.csv: Succisa pratensis candidate (indicator 7.2), Primula farinosa reference (8.2), Cirsium palustre reference (8.1). Prior Pladias vegetative capacity 41/49 vs 178/209, matched difference -0.0352, p=.64075 (existing result, not a new discovery). All seven matrices have displayed C=0; this does not establish biological absence of vegetative reproduction. In particular species-level Pladias vegetative capacity is not a demographic elasticity.

## New executed results

For each matrix A, B(q)=U+qF+C, where q=.87 is a *hypothetical* persistent reduction in sexual recruitment, not an ALAN effect measured in these species. Both projections start from stable stage distribution of A; ratios compare B(q)^T with A^T from that same vector. Active sum excludes explicitly labelled propagule seedbank and includes seedlings; flowering sum uses the last one or two stages as labelled. No density dependence, stochasticity, detection model, satellite dose mapping, or direct mortality effect. Baseline is unmanipulated (not measured dark). Elasticity is centered finite difference of log spectral radius with respect to log q at q=1.

| Species | Population | ID | Baseline lambda | F elasticity | q=.87 lambda | 10y active change % | 10y flowering change % | 30y active change % |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Succisa pratensis | Mesic ungrazed | 245732 | .865523 | .0018 | .865318 | -1.53 | -.11 | -2.00 |
| Succisa pratensis | Moist ungrazed | 245728 | .741078 | .0537 | .735747 | -11.33 | -4.12 | -23.25 |
| Succisa pratensis | Roadverge | 245735 | .933746 | .0561 | .926770 | -9.46 | -5.00 | -22.07 |
| Primula farinosa | Karbomosse | 244960 | 1.063863 | .0969 | 1.050077 | -12.93 | -9.61 | -32.92 |
| Primula farinosa | Rossholm | 244964 | .973083 | .0511 | .966463 | -7.44 | -4.36 | -19.25 |
| Primula farinosa | Flottskar | 244968 | 1.072789 | .0858 | 1.060440 | -11.88 | -8.06 | -30.10 |
| Cirsium palustre | Nasudden | 242350 | 1.455371 | .2945 | 1.397151 | -36.80 | -31.21 | -71.92 |

The same recruitment perturbation leads to substantial within-species heterogeneity. The selected candidate is not consistently more susceptible than the reference taxa. No between-group p-value with one candidate species and two reference species, no population-level pseudoreplication. These results demonstrate the *method* and a counterexample to uniform candidate susceptibility, not a population-level explanation of the macro moisture enrichment. Large relative loss can occur even when lambda>1 in both scenarios; it does not imply absolute population decline. Initial active-stage composition, no density regulation, and repeated mean matrices are assumptions, not observed 10–30y forecasts.

## Replay (Python + NumPy)

Source A and F entries from the listed official pages, not synthetic. U=A-F, C=0 cross-checked on the separate tables. Use the matrix IDs to obtain the current versions directly. Data-bearing snippet CC BY-SA 4.0.

```python
import numpy as np
import csv
# species, candidate, pop, id, website lambda, propagule count, flowering count, A, nonzero F entries (zero-indexed)
DATA=[
('Succisa pratensis',True,'Mesic ungrazed',245732,.86552,1,1,[[.17,0,0,0,37.748466],[.000598,0,0,0,.162001],[0,.040426,.248062,.071807,0],[0,0,.314252,.612662,.204082],[0,0,0,.114448,.755102]],[(0,4,37.748466),(1,4,.162001)]),
('Succisa pratensis',True,'Moist ungrazed',245728,.74108,1,1,[[.18,0,0,0,40.552789],[.007889,0,0,0,1.753269],[0,.371983,.241979,.070226,.009009],[0,0,.139862,.497221,.339826],[0,0,0,.058048,.567804]],[(0,4,40.552789),(1,4,1.753269)]),
('Succisa pratensis',True,'Roadverge',245735,.93375,1,1,[[.07,0,0,0,10.602542],[.008516,0,0,0,1.110685],[0,.538087,.260463,.023124,0],[0,0,.261681,.697076,.465162],[0,0,.008333,.164447,.391597]],[(0,4,10.602542),(1,4,1.110685)]),
('Primula farinosa',False,'Karbomosse',244960,1.06386,0,1,[[0,0,0,.89],[.804,.421333,.057667,.01],[.166667,.366,.708333,.471667],[0,.086333,.166667,.431667]],[(0,3,.89)]),
('Primula farinosa',False,'Rossholm',244964,.97308,0,1,[[0,0,0,.491333],[.506667,.580333,.029,.047],[0,.293,.601667,.510667],[0,.035333,.264667,.383]],[(0,3,.491333)]),
('Primula farinosa',False,'Flottskar',244968,1.07279,0,1,[[0,0,0,.417333],[.704,.391333,.025333,0],[.037,.413333,.584333,.188333],[0,.137667,.333667,.753333]],[(0,3,.417333)]),
('Cirsium palustre',False,'Nasudden',242350,1.45537,1,2,[[.024,0,0,0,17.494333,25.317],[.137667,0,0,0,117.861667,170.563333],[0,.107,0,0,0,0],[0,0,.358,.565,0,0],[0,0,.183667,0,.041667,0],[0,0,0,.086667,0,.041667]],[(0,4,17.494333),(0,5,25.317),(1,4,117.861667),(1,5,170.563333)])
]
def perron(A):
    vals,vecs=np.linalg.eig(A)
    lam=float(max(abs(vals)))
    i=int(np.argmin(abs(vals-lam)))
    assert abs(vals[i].imag)<1e-7 and abs(vals[i].real-lam)<1e-7
    v=vecs[:,i].real
    v=v/v.sum()
    assert min(v)>-1e-8
    return lam,v
rows=[]
for sp,cand,pop,mid,reported,nseed,nflower,aa,fs in DATA:
    A=np.array(aa,float);F=np.zeros_like(A)
    for i,j,val in fs: F[i,j]=val
    U=A-F
    assert np.all(U>=0) and np.max(U.sum(axis=0))<1.001
    lam,v=perron(A)
    assert abs(lam-reported)<2e-5,(mid,lam,reported)
    h=1e-5
    ef=(np.log(perron(U+np.exp(h)*F)[0])-np.log(perron(U+np.exp(-h)*F)[0]))/(2*h)
    for q in [1,.95,.87,.7,.5,0,1.1]:
        B=U+q*F;lb=perron(B)[0]
        row=dict(species=sp,candidate=cand,population=pop,matrix_id=mid,q=q,lambda_baseline=lam,lambda_scenario=lb,elasticity_F=ef)
        for t in [10,20,30]:
            a=np.linalg.matrix_power(A,t)@v;b=np.linalg.matrix_power(B,t)@v
            row[f'active_ratio_{t}']=b[nseed:].sum()/a[nseed:].sum()
            row[f'flower_ratio_{t}']=b[-nflower:].sum()/a[-nflower:].sum()
        rows.append(row)
with open('compadre_seven_matrix_pilot.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
```

## Full release next step

Official release https://compadre-db.org/Data/Releases (6.26.3.0, 812 taxa, 9178 models). Verified version-pinned URL construction in Rcompadre cdb_fetch source: https://www.compadre-db.org/Data/Download/COMPADRE_v.6.26.3.0.RData . No successful bulk download yet. Use Rcompadre::cdb_fetch("compadre",version="6.26.3.0") on an environment with R and network access. Before effect calculation, preserve inclusion/exclusion and metadata (matrix types, wild, annual, treatment, split, plant life form, sources; exclude missing fecundity and reproduction not modelled rather than equating absent measurement with zero; separate immigration from C). Prefer unique single-population means for main cross-sectional sensitivity, distinct annual matrices as temporal sensitivity, avoid pooling means with constituent years. Check nonnegative finite component values, A=U+F+C, plausible survival, unique baseline Perron vector; distinguish missing/not separable and genuine zero. Exact accepted binomial first, taxonomic aliases separately audited, no fuzzy match or species inferred from genus. Use frozen moisture_evidence.csv.gz (species, candidate, indicator, region, island/site bands; audit accepted-name mapping) and wet_reproduction/species.csv (accepted, indicator, candidate). Compare continuous moisture and candidate status at species level, aggregating populations within studies then studies within species, report coverage and missingness, require adequate independent species and families before formal inference; no definitive effect if inadequate overlap. Keep all sensitivity scenarios and counterexamples. This whole-release analysis is not executed.
