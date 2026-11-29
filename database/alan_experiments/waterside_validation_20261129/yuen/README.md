# Yuen & Bonebrake 2017 — site-matched event rates

Yuen SW & Bonebrake TC (2017), *Artificial night light alters nocturnal prey interception outcomes for morphologically variable spiders*, PeerJ 5:e4070. [Paper](https://doi.org/10.7717/peerj.4070) · [Author Data S1](https://doi.org/10.7717/peerj.4070/supp-1) · [Exact workbook at PMC Open Data](https://pmc-oa-opendata.s3.amazonaws.com/PMC5731334.1/peerj-05-4070-s001.xlsx) · [Europe PMC supplementary ZIP](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5731334/supplementaryFiles). The two archives supplied the same 12,684-byte workbook. Its SHA-256 is `66ad2c83958c281e957b013eba5f066e4b811834c0a9da7f61afbd3aa956a627`.

## Reproduction

Download Data S1 from the PMC Open Data link above or extract `peerj-05-4070-s001.xlsx` from the Europe PMC ZIP. With Python, pandas, openpyxl, NumPy and SciPy installed, run the following from this directory. The script verifies the file hash before reading any rows.

```sh
python analyze_yuen.py /path/to/peerj-05-4070-s001.xlsx /path/to/output
```

The replay writes `web_audit.csv` (21 observed webs with rates, denominator checks and matching flags), `site_rates.csv` (six site-level rates per lighting arm and available paired paint strata), `matched_effects.csv` (labeled ratios and both interval methods for each approach definition), and `yuen_results.json` (source totals, recorded missing arms, joint covariance and sensitivity estimates). In JSON, three-element arrays are ordered U, F, D. Covariance rows and columns are ordered log U, log F. Rates have units of events per observed web hour. The original workbook labels paint masking as Y and the sham-painted color-preserving control as N.

## Provenance and design

The authors assigned lights and body-color treatments to four webs at each of six semi-rural sites in Hong Kong. Each site was observed on one night in autumn 2015 or 2016. Sites consisted of two outlying-island settings, three country-park forests and one rural village close to low-density development. The authors did not measure a moisture contrast or plant responses. Treatment setups within a site lay within 50 m of each other, permitting possible cross-treatment moth movement.

One worksheet contains 21 observations. Raw columns reproduce the article totals of 163 hours, 5,375 approaches, 300 hits and 10 consumptions. The paper reports two dark painted webs and one lit unpainted web lost when spiders left. The worksheet implies one missing lit painted web at Lamma, one lit unpainted web at Nim Shue Wan and one dark painted web at Sok Kwun Wat. Match on the deposited site, paint and lighting codes. Three surviving webs lack a within-site light counterpart at the same paint level and are excluded from the matched estimate. The 18 matched webs span 9 paint strata, 150.5 observed hours and all six sites. A web hit is a physical contact event. Ten total observed consumptions across the full study preclude a precise feeding-stage inference.

## Rate reconciliations

Count divided by hours agrees with every deposited interception rate. Ten of 21 deposited attraction rates disagree with the raw approaches divided by recorded hours (setup IDs 2–11, all in 2015). For example, web 2 has 947 raw approaches in 9.5 hours (99.68 per hour) but a stored rate of 54.42 per hour, corresponding to 517 approaches. Stored rate times effort implies 3,619 approaches across 21 webs. All deposited capture-efficiency values agree with hits divided by that alternative denominator to rounding. The published material does not establish why those two series differ.

## Estimation

The primary analysis uses raw event counts divided by each web's recorded hours. It averages rates equally across the available matched paint levels within each site and then across the six sites. U is the ratio of the mean approach rates under light and dark. F is the corresponding ratio for physical web hits. D=F/U is the ratio of those two treatment responses. Ratios of site-averaged rates do not identify the probability of a given moth colliding or being consumed. This estimand also differs from the paper's model coefficients conditional on other predictors and interactions.

| Series | Rate, lit / dark, per web hour | Lit-to-dark ratio | Approximate 95% interval |
|---|---:|---:|---:|
| Raw approach counts / hours, U | 37.777 / 27.216 | 1.3881 | 0.4670–4.1257 |
| Raw hit counts / hours, F | 1.385 / 2.214 | 0.6255 | 0.2607–1.5005 |
| Ratio of treatment responses, D | | 0.4506 | 0.2325–0.8733 |

The first-order delta method estimates the 2×2 covariance of the log response ratios from paired site influence values. Their covariance is 0.114589, with variances 0.179576 (approach) and 0.115864 (hit). Reported intervals use a Student-t reference with 5 degrees of freedom. These intervals are approximate and descriptive. Replacing the delta standard error with the delete-one-site jackknife standard error changes the interval for D to 0.2027–1.0016. Leaving any single site out gives point estimates of D between 0.3672 and 0.5734. Removing Lamma changes the approach ratio to 0.8713. Among just the three sites with all four intended arms, U=0.6693, F=0.5143 and D=0.7684. The upper-bound crossing and sign change in the approach estimate limit claims of a robust absolute effect.

When the archived attraction-rate column is used, U=1.4462 (0.4777–4.3781), F=0.6255 and D=0.4325 (0.2605–0.7183). The approach rate's provenance remains unresolved. These are sensitivities of one field experiment. Site and year are inseparable, and the recorded treatment balance differs across sites.

A positive point estimate of an approach response and a lower hit response can coexist. The paper's negative light coefficient is from a model with a site random effect, color, size and a color-by-size interaction. It does not estimate the marginal, matched ratio of means calculated here. These data provide no cross-site wetness moderator, direct plant-demographic evidence or independent replication of a plant mechanism.
