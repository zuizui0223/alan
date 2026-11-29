# *Cirsium oleraceum*, Swiss visitor-exclusion experiment, 2015

Knop et al. (2017) published field comparisons of the proportion and number of developed fruits per flower head under a streetlamp or in darkness. Figure 4 contrasts unrestricted visitor access with all-visitor exclusion. The 5 illuminated–dark site pairs held 100 plants in total, arranged as 5 pairs of plants per site. Bagging was randomized within each plant pair. The two scored heads from a plant shared both that plant and its site. The nocturnal visitor surveys used 7 site pairs and included this species. The study did not identify a plant-by-plant joint sampling distribution of visits and fruit set. The day–night census in 2014 preceded the lighting experiment. [Original article](https://doi.org/10.1038/nature23288)

| Developed fruits per head | Dark | Lit | Lit minus dark |
|---|---:|---:|---:|
| Open | 87.5 | 76.6 | −10.9 |
| All visitors excluded | 12.5 | 14.1 | +1.6 |
| Open minus excluded | 75.0 | 62.5 | −12.5 |

These are approximate empirical means read from the source graph. For the fraction of developed fruits the corresponding open means are 85.4% and 74.9%, and the bagged means 13.1% and 15.8%. The visitor-access difference was 72.3 percentage points in darkness and 59.1 under lighting. It changed by −13.1 points. The open/bagged contrasts compare different plants. Bags can change the microenvironment, and both day and night insects had access to open plants. These contrasts do not identify a daytime contribution alone. Sampling covariance at the site level is unavailable in this graph. We do not use the head-level error bars for a site-paired interval.

The primary calculation calibrates a linear axis through the origin to all printed ticks and detects the eight original vector bars. As a rounding sensitivity, the second column interpolates against the two nearest tick marks. This yields −12.56 instead of −12.51 fruits and −13.33 instead of −13.14 percentage points for the two additive contrasts. Figure resolution warrants reporting approximately −12.5 fruits and −13 percentage points. The rounded fitted GLMM interaction coefficients for the count and the fraction were also checked visually against Extended Data Table 3 (−0.76, P = 0.014 and −1.40, P = 0.018, respectively). Their model scales differ from the arithmetic differences in this table.

Download the [archived original PDF in this compilation](https://planesynormas.mma.gob.cl/archivos/2021/proyectos/ANTECEDENTES_ENTREGADOS_POR_ROC-OIKONOS.pdf), and use Python 3, NumPy and PyMuPDF. The script checks the PDF SHA-256, axis labels, position and color coding before writing both CSVs.

```sh
python replay_figure4.py /path/to/ANTECEDENTES_ENTREGADOS_POR_ROC-OIKONOS.pdf /path/to/output
```
