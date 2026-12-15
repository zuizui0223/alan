"""Light cues, initial site choice and subsequent relocation. Exploratory reanalysis.

Run python cue_relocation_20261216.py alongside unit_values.csv with SciPy and NumPy.

Willmott et al. (2019), Guiding lights, Results 3.1 and Fig. 4
https://static1.squarespace.com/static/5eed14bc3077a438e884d488/t/5f4473be0957283d534eab23/1750422216394/Willmott%2Bet%2Bal%2B2019_Guiding%2Blights-%2BForaging%2Bresponses%2Bof%2Bjuvenile%2Bnocturnal%2Borb%E2%80%90web%2Bspiders%2Bto%2Bthe%2Bpresence%2Bof%2Bartificial%2Blight%2Bat%2Bnight.pdf#page=5
48/51 side-selecting juveniles initially used the lit end (48/64 of all trials).
Only those 48 entered this contrast. Relocation during night four followed
switching the light to the opposite end or keeping it in place. Results give
9/11 vs 2/13 without prey and 0/10 vs 0/14 with prey. Methods instead specify
12 per cell. Equal denominators holding events fixed are hypothetical only.
Feeding nights differ between Methods and caption. We use prior feeding status.
Estimate (switch minus unchanged) unfed minus the corresponding fed contrast.
Independent binomials with Beta(0.5,0.5) or Beta(1,1) priors per cell allow
uncertainty with zero events. Report equal-tail 95% credible limits and median.
The two-sided Fisher test only compares the two unfed cells. No block adjustment
is possible from totals. Zero observed moves do not establish a zero rate.
A second choice experiment (10.1016/j.anbehav.2025.123365) supports initial
light preference in a cue conflict. It does not replicate this interaction.

Parkinson et al. (10.1371/journal.pone.0240138), linked by mesocosm ID.
One night of pan catches (August 3-4) and the August 4 census. See REVIEW.md
for fish allocation and four discrepancies in source aquatic totals.
Rank within each arm, center, concatenate and correlate. Permute input ranks
within light arms assuming exchangeable units, 99999 draws, two-sided.
Holm over two origins by two outcomes. Family sums are a sensitivity only.
Overlap counts use the intersection of observed ranges. Just six mesocosms
fall in the aquatic overlap. Overlapping ranges do not guarantee matching.
No adjusted positive association established. Same-night pan counts cannot
identify earlier food history, causal mediation or direct effects of light.
The behavior experiment informs a candidate mechanism only. It cannot establish
riparian spider recruitment, pollinator mortality or plant effects.

Reference output
[11 13 10 14] interaction RD 0.6643 unfed Fisher p 0.00307
0.5 posterior quantiles [0.2359 0.6152 0.8884]
1.0 posterior quantiles [0.1698 0.5594 0.867 ]
[12 12 12 12] interaction RD 0.5833 unfed Fisher p 0.01228
0.5 posterior quantiles [0.1689 0.55   0.8484]
1.0 posterior quantiles [0.1173 0.5086 0.8371]
aquatic ranges [(9.0, 44.0), (32.0, 307.0)] overlap n [4, 2]
spider pooled rho, arm-centered rank r, p [ 0.40815 -0.38415  0.10695]
web insects pooled rho, arm-centered rank r, p [0.58855 0.29091 0.22924]
terrestrial ranges [(2.0, 8.0), (1.0, 13.0)] overlap n [10, 8]
spider pooled rho, arm-centered rank r, p [ 0.14653 -0.00157  0.99746]
web insects pooled rho, arm-centered rank r, p [0.13299 0.04058 0.87407]
family sensitivity ranges [(9.0, 44.0), (32.0, 307.0)] overlap n [4, 2]
spider pooled rho, arm-centered rank r, p [ 0.41057 -0.3771   0.11286]
web insects pooled rho, arm-centered rank r, p [0.59555 0.30956 0.19673]
Holm in original order [0.4278  0.68772 1.      1.     ]
"""
import csv
import numpy as np
from scipy.stats import fisher_exact, rankdata
from pathlib import Path

rng = np.random.default_rng(20261216)
# Willmott section 3.1. Switched vs unchanged, unfed then fed.
for n in [np.array([11,13,10,14]),np.full(4,12)]:
    k = np.array([9,2,0,0])
    c = np.array([1,-1,-1,1])
    print(n, 'interaction RD', round((k/n)@c,4),
          'unfed Fisher p',round(fisher_exact([k[:2],(n-k)[:2]]).pvalue,5))
    for prior in [.5,1.]:
        b = rng.beta(k+prior,n-k+prior,size=(300000,4)) @ c
        print(prior,'posterior quantiles',np.quantile(b,[.025,.5,.975]).round(4))

rows = list(csv.DictReader(Path(__file__).with_name('unit_values.csv').open()))
rows.sort(key=lambda r:int(r['mesocosm_id']))
assert [int(r['mesocosm_id']) for r in rows]==list(range(1,21))
lit = np.array([r['treatment']=='ALAN' for r in rows])
assert lit.sum()==10
a,t,s,w = np.array([[float(r['P2020_'+key]) for r in rows]
    for key in ['aquatic_pan','terrestrial_pan','spider_final','prey_final']])
alt = a.copy()
alt[[4,6,7,17]] = [14,170,19,182]
def groups(x):
    return np.stack([x[~lit],x[lit]])
def rank(x):
    return rankdata(groups(x),axis=1)-5.5
def norm(x):
    return x/np.sqrt((x*x).sum())
idx = np.argsort(rng.random((99999,2,10)),axis=2)
tests = []
for name,x in [('aquatic',a),('terrestrial',t),('family sensitivity',alt)]:
    d,l = groups(x)
    lo,hi = max(min(l),min(d)),min(max(l),max(d))
    print(name,'ranges',[(v.min().item(),v.max().item()) for v in (d,l)],
          'overlap n',[int(((v>=lo)&(v<=hi)).sum()) for v in (d,l)])
    for response,y in [('spider',s),('web insects',w)]:
        u,v = norm(rank(x)),norm(rank(y))
        obs = (u*v).sum()
        sim = (np.take_along_axis(u[None],idx,axis=2)*v).sum(axis=(1,2))
        p = (1+(abs(sim)>=abs(obs)-1e-12).sum())/100000
        print(response,'pooled rho, arm-centered rank r, p',
              np.round([np.corrcoef(rankdata(x),rankdata(y))[0,1],obs,p],5))
        if x is not alt:
            tests.append(p)
order = np.argsort(tests)
print('Holm in original order',np.maximum.accumulate(
    np.array(tests)[order]*np.arange(4,0,-1)).clip(max=1)[np.argsort(order)])
