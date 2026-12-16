"""Does the low-light seasonal result extend to final standing counts?

Run with Python 3 and NumPy next to final_units.csv. Sanders, Gaston and
van Veen (2018), EIDC, https://doi.org/10.5285/d30168d3-6cbb-4d75-b73c-276e6083a1fe
(Open Government Licence). See README.md for extraction and cage 39 label
conflict with separate biomass files. Only population-file assignments used.

https://doi.org/10.1016/j.cub.2018.05.078 reports increased parasitism at
0.1 to 5 lux. Here compare the mean of the three low doses against dark
within six blocks in week 9, then the remaining four doses against dark.
All cages weighted equally within band. Each two-sided conditional test
fixes the other band's positions and enumerates the possible dark position
in each block under a sharp null for all included doses. Equal weighting
allows permutations among lit doses to cancel. Holm over four raw count
tests sharing controls. log1p as a sensitivity only. LOO deletes one block.

The low-light aphid count difference is +12.67 per cage and changes sign
under block deletion. All four raw-count tests have adjusted p=1. No clear
final abundance contrast. Terminal mummy counts combine past parasitism,
development and persistence. They do not estimate current attack probability.
These are the same cages as the published seasonal results.

Link to Silene
Elzinga et al., The parasitoid complex associated with the herbivore Hadena
bicruris on Silene latifolia in the Netherlands (primary abstract)
https://pure.knaw.nl/portal/en/publications/the-parasitoid-complex-associated-with-the-herbivore-hadena-bicru/
44% larval parasitism across at least 13 species, including Microplitis
tristis 22.9% and Bracon variator 4.9%. Only the latter was manipulated in
the seed rescue experiment https://doi.org/10.1002/ece3.6190 . Historical
larval prevalence cannot be substituted for fruits saved. An independent
aphid experiment https://doi.org/10.1111/1365-2656.13328 found temperature
dependence of the night-light response. No direct experimental estimate
of light-induced seed rescue by B. variator was located in the targeted
screen. Do not transfer the aphid multiplier to the Silene calculations.

Reference output (raw then log1p)
[0, 0.1, 1, 5] assignments 4096
aphids dark, lit, positive blocks, LOO difference range [ 56.667  69.333   5.    -28.8    66.667]
contrast, p 12.66667 0.78052
contrast, p 0.00709 0.9939
mummies dark, lit, positive blocks, LOO difference range [ 6.833  4.444  3.    -4.867  1.8  ]
contrast, p -2.38889 0.53882
contrast, p -0.06132 0.91211
[0, 10, 20, 50, 100] assignments 15625
aphids dark, lit, positive blocks, LOO difference range [ 56.667 179.833   4.     -7.    194.7  ]
contrast, p 123.16667 0.59302
contrast, p -0.0315 0.9712
mummies dark, lit, positive blocks, LOO difference range [ 6.833  9.083  4.    -3.7    6.8  ]
contrast, p 2.25 0.83539
contrast, p 0.03304 0.9648
Holm raw scale [1. 1. 1. 1.]
"""
from pathlib import Path
import csv
from itertools import product
import numpy as np

with Path(__file__).with_name('final_units.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows)==len(set(r['Cage'] for r in rows))==48
data = {}
for r in rows:
    assert r['Week']=='9' and float(r['ab.factor'])==1
    data[int(r['Block']),float(r['Light.lux'])] = [int(r[k]) for k in
        ('aphid_abundance','parasitoid_mummy_abundance')]
pvals = []
for levels in [[0,.1,1,5],[0,10,20,50,100]]:
    a = np.array([[data[b,d] for d in levels] for b in range(1,7)])
    m = len(levels)
    indices = np.array(list(product(range(m),repeat=6)))
    print(levels,'assignments',len(indices))
    for j,name in enumerate(['aphids','mummies']):
        x = a[:,:,j]
        diff = x[:,1:].mean(1)-x[:,0]
        print(name,'dark, lit, positive blocks, LOO difference range',
              np.round([x[:,0].mean(),x[:,1:].mean(),sum(diff>0),
              (diff.sum()-diff.max())/5,(diff.sum()-diff.min())/5],3))
        for y in [x,np.log1p(x)]:
            stat = (y.sum()-m*y[np.arange(6),indices].sum(1))/(6*(m-1))
            p = np.mean(np.abs(stat)>=abs(stat[0])-1e-10)
            print('contrast, p',round(stat[0],5),round(p,5))
            if y is x:
                assert np.isclose(stat[0],diff.mean())
                pvals.append(p)
order = np.argsort(pvals)
print('Holm raw scale',np.minimum(1,np.maximum.accumulate(
    np.array(pvals)[order]*np.arange(4,0,-1)))[np.argsort(order)].round(5))
