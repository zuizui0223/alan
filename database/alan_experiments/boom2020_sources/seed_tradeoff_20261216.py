"""Conditional seed output scenarios for Silene latifolia.

Run with Python 3 alongside reported_arm_summaries.csv. Source Table 1,
https://doi.org/10.1038/s41598-020-75471-1 . See README.md for block design.
Four sites. Original estimated seeds per flower did not differ significantly.
Means rounded in the table explain potential small reconstruction differences.
No paired covariance is available here. No hypothesis tests or pooled effects.

Hadena both pollinates and infests fruit. Define B as 404 times fruit set
times ovule fertilization in uninfested fruit. Infestation fraction I.
Compare B*(1-cost)*(1-I+delta) against the same light treatment or dark.
Cost is an assumed proportional loss of B (0, 10 or 20 percent), unrelated
to any fixed conversion of visitation into seeds. Delta is a hypothetical
absolute reduction in infestation. Outputs by cost are percentage points
required to match (1) own baseline and (2) reconstructed dark baseline.
Infeasible means even zero infestation falls short. First summary line per
arm also gives the output if I alone returns to 0.28 and the maximum relative
cost that still preserves that arm's own baseline at this infestation level.
Common ovule number cancels in thresholds. All other component responses
are held fixed. Selection of surviving fruit could change fertilization.
No spider treatment was present in this comparison. No evidence that spiders
remove Hadena at the required stage or that such changes are attainable.

Related experiments
https://doi.org/10.1038/s41467-018-03792-x Fig. 3, live crab spiders
attenuated florivore damage to seed production in Biscutella. The reported
interaction (+23, SE 11) is a difference in effects. It cannot establish a
positive simple effect or quantify protection by riparian web builders.
https://pubmed.ncbi.nlm.nih.gov/18831161/ artificial spider cues depressed
seed set. Model cues cannot measure actual removal of florivores.
https://rave.ohiolink.edu/etdc/view?acc_num=akron1343307113 orb-web thesis,
design identified, quantitative result unverified and excluded.

Reference output
Dark calculated, reported, at dark infestation, max cost at dark infestation
118.91 117.0 118.91 0.0
0 0.0 0.0
0.1 8.0 8.0
0.2 18.0 18.0
White calculated, reported, at dark infestation, max cost at dark infestation
86.47 86.0 111.17 0.2222
0 0.0 21.01
0.1 6.22 29.57
0.2 14.0 40.26
Green calculated, reported, at dark infestation, max cost at dark infestation
61.24 61.0 93.81 0.3472
0 0.0 44.27
0.1 5.22 infeasible
0.2 11.75 infeasible
Red calculated, reported, at dark infestation, max cost at dark infestation
90.33 90.0 97.07 0.0694
0 0.0 21.2
0.1 7.44 31.0
0.2 16.75 infeasible
"""
import csv
from pathlib import Path
rows = {}
with Path(__file__).with_name("reported_arm_summaries.csv").open() as f:
    for r in csv.DictReader(f):
        assert int(r['site_blocks']) == 4
        rows.setdefault(r['treatment'], {})[r['endpoint']] = float(r['mean'])
def values(group):
    a = rows[group]
    return 404*a['flower_fruit_set']*a['fertilized_ovules_uninfested_fruit'],a['fruit_infestation']
d,h = values('Dark')
target = d*(1-h)
for group in ['Dark','White','Green','Red']:
    b,i = values(group)
    y = b*(1-i)
    assert abs(y-rows[group]['estimated_seeds_per_flower'])<2
    print(group,'calculated, reported, at dark infestation, max cost at dark infestation')
    print(round(y,2),rows[group]['estimated_seeds_per_flower'],round(b*(1-h),2),round(1-y/(b*(1-h)),4))
    for cost in [0,.1,.2]:
        # Required absolute infestation reduction for each benchmark
        delta = [ref/(b*(1-cost))-(1-i) for ref in [y,target]]
        for change,ref in zip(delta,[y,target]):
            assert abs(b*(1-cost)*(1-i+change)-ref)<1e-8
        print(cost,*[round(100*v,2) if v<=i else 'infeasible' for v in delta])
