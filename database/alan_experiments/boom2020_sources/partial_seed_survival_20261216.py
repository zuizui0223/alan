"""Partial seed survival in infested Silene latifolia fruits.

Run this file with Python 3 next to reported_arm_summaries.csv.
See README.md and seed_tradeoff_20261216.py. Source Table 1 at
https://doi.org/10.1038/s41598-020-75471-1 uses zero surviving seeds
in infested fruits in its product estimator. Only four site blocks.
The authors did not detect a difference in estimated seeds per flower.
Calculations below use rounded means, with no block-level covariance.

Independent evidence in the same plant and moth system
https://doi.org/10.1002/ece3.6190 Fig. 2, Table 1 and Fig. S1.
A caged experiment introduced Bracon variator after the larva left
the primary capsule. More seeds remained in damaged capsules in the
parasitoid treatment (reported pairwise P=0.0006), which also had a
higher fraction of undamaged capsules. Both incidence and severity
can change. This experiment had no ALAN comparison. It cannot supply
the field retention fractions or estimate effects of spiders. Seed
counts do not measure subsequent germination or recruitment.

Define r as mean seeds per infested fruit divided by mean seeds per
uninfested fruit in the same arm. We choose 0, .05, .20 and .50 for
sensitivity only. These values were not fitted or read from figures.
Expected seeds per flower = B*(1-I+I*r), with B the product of fruit
set, conditional ovule fertilization and common ovules per fruit.
A hypothetical proportional loss c on B with new incidence J and
retention s preserves the original light arm at
c = 1-(1-I+I*r)/(1-J+J*s). No conversion from pollinator visits.
The incidence scenario sets J to the dark incidence of .28. The
severity scenario raises r from .05 to .20. The joint scenario
changes both. A larger ceiling can reflect a worse starting point.
Assumes comparable uninfested yield and no further changes to B.

The dark target is a separate bound. Even zero lit damage and zero
cost give only B_lit. Solve B_lit = B_dark*(1-h+h*r_dark). Above
this dark retention, the lit arm falls short under the fixed B values.
These are feasibility limits on plug-in means, with no significance
test or causal attribution to a natural enemy.

Reference output
White incidence only, retained fraction 0, .05, .20, .50
[22.22, 20.71, 16.49, 9.3]
incidence only, severity only, both, percent
[20.71, 10.19, 25.0]
needed retention, maximum constant retention for 10% cost
0.197 0.4681
dark retention above which even eliminating all lit damage falls short 0.7676
Green incidence only, retained fraction 0, .05, .20, .50
[34.72, 32.36, 25.77, 14.53]
incidence only, severity only, both, percent
[32.36, 13.8, 36.02]
needed retention, maximum constant retention for 10% cost
0.1541 0.6403
dark retention above which even eliminating all lit damage falls short 0.2461
Red incidence only, retained fraction 0, .05, .20, .50
[6.94, 6.47, 5.15, 2.91]
incidence only, severity only, both, percent
[6.47, 6.73, 11.53]
needed retention, maximum constant retention for 10% cost
0.2811 infeasible
dark retention above which even eliminating all lit damage falls short 0.3439
"""
from pathlib import Path
import csv
from math import isclose

rows = {}
with Path(__file__).with_name("reported_arm_summaries.csv").open() as f:
    for row in csv.DictReader(f):
        assert int(row["site_blocks"]) == 4
        rows.setdefault(row["treatment"], {})[row["endpoint"]] = float(row["mean"])
h = rows["Dark"]["fruit_infestation"]
def fraction(i, r):
    return 1-i*(1-r)

def ceiling(i, r, j, s):
    before, after = fraction(i,r), fraction(j,s)
    c = 1-before/after
    assert isclose((1-c)*after,before)
    return c

for name in ("White","Green","Red"):
    i = rows[name]["fruit_infestation"]
    print(name, 'incidence only, retained fraction 0, .05, .20, .50')
    caps = [ceiling(i,r,h,r) for r in [0,.05,.2,.5]]
    assert all(x>y for x,y in zip(caps,caps[1:]))
    print([round(100*x,2) for x in caps])
    print('incidence only, severity only, both, percent')
    print([round(100*ceiling(i,.05,j,s),2) for j,s in [(h,.05),(i,.2),(h,.2)]])
    # Fraction retained after intervention needed to offset 10% cost
    # with the incidence fixed. Initial retained fraction = .05.
    needed = (fraction(i,.05)/.9-(1-i))/i
    assert isclose(ceiling(i,.05,i,needed),.1)
    # Critical constant retention with incidence falling to h
    limit = 1-.1/(i-.9*h)
    assert isclose(ceiling(i,limit,h,limit),.1)
    print('needed retention, maximum constant retention for 10% cost')
    print(round(needed,4), round(limit,4) if limit>=0 else 'infeasible')
    # If a cost-free rescue alone could reach dark at equal r
    b = lambda a: a["flower_fruit_set"]*a["fertilized_ovules_uninfested_fruit"]
    critical = (b(rows[name])/b(rows["Dark"])-(1-h))/h
    assert isclose(b(rows[name]),b(rows["Dark"])*fraction(h,critical))
    print('dark retention above which even eliminating all lit damage falls short',round(critical,4))
