# Within-experiment response divergence and stage accounting (2026-12-02)

## Scope

New computations from four saved empirical source summaries at main `23f35623462287c686cfb878bffab94318a5696a`. No new original-data acquisition, independent double extraction, systematic inclusion decision, causal mediation, or wetness moderator test. Do not change the primary macro claim or pool heterogeneous endpoints into one lnRR. Distinguish genuinely sequential components of the same output from different observation processes on the same experimental units and parallel guilds. The latter two are NOT measured transfer probabilities.

Inputs and frozen Git blob IDs:
- `database/alan_experiments/parkinson_independent/unit_values.csv` bcd72974776d1e3f46056bab525aa98eb3813f85, Parkinson et al. 2020 (https://doi.org/10.1371/journal.pone.0240138).
- `database/alan_experiments/boom2020_sources/reported_arm_summaries.csv` 4db43895d1049674a97884056ffb3ec539dc1f15, Boom et al. 2020 (https://doi.org/10.1038/s41598-020-75471-1).
- `database/alan_experiments/grognuz_sources/germination_v1_last_available.csv` 4ac9d8fc9957f877e0a48230cab8c87df1a98731, Grognuz et al. (https://doi.org/10.1016/j.biocon.2025.111650), version 1, not article-cited v2.
- `database/alan_experiments/giavi_sources/giavi2021_pair_arm_means.csv` 920f9e6fd7aaa0178413c7ebdccef1062ac24c7c, Giavi et al. 2021 (https://doi.org/10.1038/s41467-021-22011-8).
Read corresponding source README/review before using. All new numerical results below executed in JavaScript from these saved inputs.

## A. Same mesocosms, different observed responses: Parkinson

Ten additional-light and ten control mesocosms. Pan captures are one overnight sample and web counts are means of three dates per mesocosm. The nominal control has skyglow; fish allocation missing and fish retention failed. Resample whole mesocosms WITH all endpoint columns together, independently within each arm (30,000 replicates, deterministic LCG seed 20261202). First estimate RR on each resample, then the ratio of RRs, preserving covariance; percentile intervals use floor((B-1)*p). Conditional on this simple arm bootstrap, not a factorial/randomization test accounting for unrecovered fish assignments.

| Endpoint or direct response contrast | RR or RRR | Approx. 95% interval |
|---|---:|---|
| aquatic pan count | 6.62753 | 4.21739–10.22059 |
| terrestrial pan count | 1.29787 | 0.80328–2.04348 |
| total pan count (author origin totals) | 5.77551 | 3.80563–8.34694 |
| spiders, 3-date mean | 2.01402 | 1.65929–2.42365 |
| standing web prey, 3-date mean | 2.39873 | 1.65826–3.66509 |
| web-prey RR / spider RR | 1.19102 | 0.80971–1.83043 |
| web-prey RR / aquatic-pan RR | 0.36193 | 0.23988–0.55894 |
| web-prey RR / total-pan RR | 0.41533 | 0.28332–0.63370 |

All 30,000 replicates finite. Web-prey RR is smaller than aquatic and total-pan RR on these observed endpoints; the direct contrast differs from inferring a difference from separate intervals. Standing web prey and trap counts do not represent the same tracked organisms or time window. This is response divergence, not a fraction of attracted insects caught, flux, predation hazard or causally quantified attenuation. The web-prey per spider ratio of arm means is not an average individual feeding rate. Prior source has four mismatches between aquatic author totals and designated family sum; retain author totals as specified. Earlier descriptive spider ratio differs from abstract percentage; follow recorded counts. No new independent experiment.

## B. Reproductive component accounting: Boom

Four site blocks, four light transects per block. Original Table 1 summaries; conditional fertilization measured among uninfested fruits. Let Y* = 404 × fruit-set fraction × noninfested fraction × conditional fertilized fraction. Compute lit/control ratios of each factor and product. Use reported seed estimate separately (rounding and/or site aggregation). The dark product is 118.910016, not exactly the reported 117. The product from rounded marginal means is a descriptive reconstruction, not a new unbiased estimator of joint outcome.

| Light | fruit set RR | noninfested RR | conditional fertilization RR | product RR | reported seeds/flower RR |
|---|---:|---:|---:|---:|---:|
| white | 1.068493 | .777778 | .875000 | .727169 | .735043 |
| green | 1.027397 | .652778 | .767857 | .514973 | .521368 |
| red | .972603 | .930556 | .839286 | .759605 | .769231 |

White and green show a positive fruit-set point contrast but negative downstream product; red components all negative. For green, log ratios are +.02703, -.42652, -.26415, respectively. Do not assign causal shares, use marginal SEs as independent, or infer equivalent seed output. Published omnibus estimated-seed test F3,12=.60, p=.63. No paired covariance recovered. Seed estimates 117/86/61/90 are not counted seeds/flower; no inverse variance pooling or annual F input. Mechanistic component opposition in point estimates only.

## C. Establishment components: Grognuz v1

Previous `ALAN_EARLY_ESTABLISHMENT_STAGE_DECOMPOSITION_20261202.md` provided point ratios and leave-out sensitivities. New interval analysis resamples whole sites (8 per arm; all 11 codes retained in each site) instead of species codes or seeds. Same 30,000 bootstrap replicates and seed as A. Pairing for this particular study not independently verified, so intervals are unpaired exploratory cluster-bootstrap intervals, NOT randomization tests or final paired inference.

| Endpoint | RR | 95% interval |
|---|---:|---|
| cumulative germination G | 1.291139 | .741379–2.214286 |
| standing seedlings S | 1.050000 | .658228–1.720930 |
| retention ratio of sums S/G (RR_S/RR_G) | .813235 | .680546–1.000631 |
| germination difference, pp | +2.613636 | -2.840909–7.840909 |
| standing difference, pp | +.340909 | -2.954545–3.522727 |

All 30,000 replicates finite. Retention interval just includes 1; no significant effect claimed. Timing, species composition among germinants and detectability can affect S/G; no individual survival estimate. Nominal sowing denominator 110 per site derived from supplied rates, not independently checked sowing inventory. Version and analysis window mismatch remain. Cannot transfer 0.813 directly to annual U.

## D. Parallel guilds: Giavi

Use 6 source-verified lit/dark meadow pairs; three insect orders among selected plants (not all visitors), same effort per paired survey round. Define d_bg = lit minus dark visits per survey for pair b and guild g. At each pair net = sum_g d_bg; gross = sum_g |d_bg|. Descriptive within-pair cancellation index C = 1 - sum_b |net_b| / sum_b gross_b. This measures arithmetic cancellation of opposing observed counts and is not a causal compensation fraction or pollen delivery. C is weighted by gross contrast; no null/noise correction, so cannot claim cancellation in excess of sampling variability.

| Pair | Coleoptera delta | Diptera delta | Hymenoptera delta | net | gross | pair cancellation |
|---|---:|---:|---:|---:|---:|---:|
|1|-4.166667|13|2.166667|11|19.333333|.431034|
|2|2.666667|3.833333|-8.833333|-2.333333|15.333333|.847826|
|3|.833333|.333333|3.166667|4.333333|4.333333|0|
|4|-.285714|-21.285714|19.714286|-1.857143|41.285714|.955017|
|5|0|1.333333|-10|-8.666667|11.333333|.235294|
|6|4.833333|3.166667|-.833333|7.166667|8.833333|.188679|

Sum of components matches supplied total contrast to 1.1e-13. Five of six pairs have opposite signed nonzero guild differences. Mean gross contrast 16.742063, mean absolute within-pair net 5.892857, net across pairs +1.607143 visits/survey. C=.648021 (leave-one-pair-out .433803–.700508). Additional between-pair cancellation gives 1-|mean net|/mean gross=.904006; keep separate from within-pair index. No counting 18 guild rows as independent trials. No guild efficiency, flower-density normalization or functional substitution measured. Earlier Lu 2026 five-pair moth/fly replacement is separate evidence with different sampled groups; no new Lu analysis here.

## Reproducibility

Save the following JS in a local file at the repo root (Node runtime). This is the replay equivalent of the executed connector-side calculation. It reads the four version-pinned source CSVs; the branch's source files are inherited from the base main commit. The filesystem wrapper itself was not executed here. No random use beyond explicitly seeded bootstrap.

```js
const fs=require('fs');
const dir='database/alan_experiments/';
function read(p){
  let [h,...r]=fs.readFileSync(dir+p,'utf8').trim().split(/\r?\n/).map(x=>x.replace(/"/g,''));
  h=h.split(',');
  return r.map(x=>Object.fromEntries(x.split(',').map((v,i)=>[h[i],v])));
}
const sum=(x,k)=>x.reduce((s,z)=>s+(+z[k]),0);
function boot(a,b,calc,B=30000){
  let seed=20261202;
  function rnd(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296}
  const sample=x=>Array.from({length:x.length},()=>x[Math.floor(rnd()*x.length)]);
  const p=calc(a,b),ks=Object.keys(p),v=Object.fromEntries(ks.map(k=>[k,[]]));
  for(let i=0;i<B;i++){let z=calc(sample(a),sample(b));for(let k of ks)if(Number.isFinite(z[k]))v[k].push(z[k]);}
  return Object.fromEntries(ks.map(k=>{let s=v[k].sort((x,y)=>x-y);
    return [k,{point:p[k],ci:[s[Math.floor((s.length-1)*.025)],s[Math.floor((s.length-1)*.975)]],valid:s.length}]}));
}
const park=read('parkinson_independent/unit_values.csv');
function calcP(l,d){
  let rr=k=>sum(l,k)/sum(d,k);
  let A=rr('P2020_aquatic_pan'),T=rr('P2020_terrestrial_pan'),
      P=rr('P2020_prey_in_web_mean_3dates'),N=rr('P2020_spider_mean_3dates');
  let pan=(sum(l,'P2020_aquatic_pan')+sum(l,'P2020_terrestrial_pan'))/(sum(d,'P2020_aquatic_pan')+sum(d,'P2020_terrestrial_pan'));
  return {A,T,pan,P,N,preyPerSpider:P/N,webVsAquatic:P/A,webVsTotal:P/pan};
}
console.log('Parkinson',boot(park.filter(x=>x.treatment==='ALAN'),park.filter(x=>x.treatment==='no ALAN'),calcP));
const boom=read('boom2020_sources/reported_arm_summaries.csv');
const b=Object.fromEntries(['Dark','White','Green','Red'].map(a=>[a,Object.fromEntries(boom.filter(r=>r.treatment===a).map(r=>[r.endpoint,+r.mean]))]));
for(const a of ['White','Green','Red']){
  let z=b[a],d=b.Dark;
  let v=[z.flower_fruit_set/d.flower_fruit_set,(1-z.fruit_infestation)/(1-d.fruit_infestation),z.fertilized_ovules_uninfested_fruit/d.fertilized_ovules_uninfested_fruit];
  console.log('Boom',a,v,v.reduce((x,y)=>x*y,1),z.estimated_seeds_per_flower/d.estimated_seeds_per_flower,v.map(Math.log));
}
const germ=read('grognuz_sources/germination_v1_last_available.csv');
const s=[...new Set(germ.map(r=>r['STUDY.SITE']))].map(site=>{
  let g=germ.filter(x=>x['STUDY.SITE']===site);
  return {site,arm:g[0].TREATMENT,G:sum(g,'SEEDLING.GERMINATED'),S:sum(g,'SEEDLINGS')};
});
function calcG(l,d){
  let G=sum(l,'G')/sum(d,'G'),S=sum(l,'S')/sum(d,'S');
  return {G,S,R:S/G,deltaG:(sum(l,'G')/l.length-sum(d,'G')/d.length)/110*100,
    deltaS:(sum(l,'S')/l.length-sum(d,'S')/d.length)/110*100};
}
console.log('Grognuz',boot(s.filter(x=>x.arm==='LIT'),s.filter(x=>x.arm==='DARK'),calcG));
const giavi=read('giavi_sources/giavi2021_pair_arm_means.csv');
const groups=['Coleoptera','Diptera','Hymenoptera'];
const sites=[1,2,3,4,5,6].map(s=>{
  let get=(t,g)=>+giavi.find(x=>+x.site===s&&x.treatment===t&&x.insect_group===g).dVis;
  let d=groups.map(g=>get('T',g)-get('C',g));
  let net=d.reduce((a,b)=>a+b,0),gross=d.reduce((a,b)=>a+Math.abs(b),0);
  if(Math.abs(net-(get('T','all_three_orders')-get('C','all_three_orders')))>1e-10)throw Error('total mismatch');
  return {s,d,net,gross,cancellation:1-Math.abs(net)/gross};
});
function C(z){return 1-z.reduce((s,x)=>s+Math.abs(x.net),0)/z.reduce((s,x)=>s+x.gross,0)}
console.log('Giavi',sites,C(sites),sites.map(x=>C(sites.filter(y=>x!==y))));
```

## Implication and next analysis

Three types of nonalignment can be represented explicitly, not combined numerically: (i) different observational responses at shared mesocosms, (ii) opposing sequential reproductive/recruitment component contrasts, (iii) parallel guild cancellation. The first has a clearly resolved direct endpoint contrast in a single experiment under the specified bootstrap; the other component results are descriptive or imprecise. This does not establish recurrence of a single causal process or general ALAN attenuation. Primary macro moisture enrichment remains separate. For any subsequent synthesis define compatible same-unit measures before outcome inspection and require independent programmes; obtain paired source data for Boom, final Grognuz workbook plus block assignment, and direct pollen/seed/establishment endpoints. No candidate-specific moisture mechanism yet established.
