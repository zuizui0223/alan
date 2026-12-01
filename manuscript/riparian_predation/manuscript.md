# Artificial night light, prey retention and feeding in spider webs at water margins

## Review question

When lighting changes prey counts in waterside webs, which step has actually changed? Illumination can alter the arrival of flying insects, the chance of hitting a web, the duration for which prey remain in it, or consumption by the spider. Each mechanism can give different predictions for the risk to an individual insect. In particular, prey already present during a census integrate arrivals and losses over an unknown interval.

## Evidence assembled to date

We extracted contrasts with an illuminated and a comparison condition from the existing [citation screen](../../database/alan_experiments/yuen_predation/citation_endpoint_triage.csv) and [public data search](../../database/alan_experiments/yuen_predation/public_dataset_search.csv). The core comparison comprises two empty-web programmes and two programmes measuring observed prey stocks at documented water margins. A fifth programme, a Hong Kong video experiment with unresolved water-edge status, provides a contextual comparison that follows moths through to observed feeding. The counts describe studies used for these endpoints. Screening of the broader literature is ongoing. Published directions, arm estimates and matched differences are retained separately. A study contributes only once to a given outcome, and repeated sampling in one programme cannot establish geographical replication.

### Insect retention without a resident predator

On a Vienna canal bridge, juvenile spiders were removed from naturally built webs and the webs exposed for one hour. Prey retention was higher on the illuminated railings after accounting for month and web characteristics. Two reports from the bridge overlap in location and sampling period. In a riparian woodland in Melbourne, webs were exposed without spiders for 2.5 hours. Summing insects of all sizes without size weights gave 82 in 62.5 illuminated web-hours and 13 in 57.5 dark web-hours. The crude rate ratio was 5.80. The captured insects were mostly small prey; moth capture was zero under both conditions. Vienna reports transformed means, and the Melbourne web replicates share locations and nights. The effect magnitude in the figure is descriptive for Melbourne. [Vienna primary study](https://doi.org/10.1007/s002650050590) and [Melbourne original data](https://doi.org/10.6084/m9.figshare.6662462.v1).

### Standing prey in occupied-web systems

In a Michigan lake experiment, final prey counts per mesocosm averaged 37.8 under artificial light and 12.8 under ambient conditions (10 experimental units per arm). On a French bridge with alternating light conditions, measured webs contained 39.19 versus 7.78 prey on average (26 and 27 webs). Thus the within-programme ratios were 2.95 and 5.04. Their equal-programme geometric mean was 3.86. A two-programme log-scale t reference interval was 0.13–115, conditional on exchangeable estimates. The French comparison is observational within one bridge; Michigan counts can also change with the number of spiders or webs per experimental unit. The average describes the two observed contrasts. It does not estimate insect mortality across wetlands. [Michigan experiment](https://doi.org/10.1371/journal.pone.0240138) and [French bridge study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7083158/).

### Feeding events conditional on observation effort or moth approaches

In the Hong Kong study, video recorded 5,375 moth approaches, 300 web contacts and ten feeding events. The unadjusted counts were four feeding events in light and six in darkness. Within each site we compared equivalent spider-paint treatments and then equally weighted the six sites. The lit-minus-dark mean difference was −0.157 feeding events per 100 moth approaches (descriptive 95% interval −0.418 to +0.104) and −0.025 per web-hour (−0.114 to +0.063). The two outcomes come from the same moth encounters. Flower visitation by the monitored moths was unverified. [Video study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5731334/) and [site contrasts](../../database/alan_experiments/yuen_predation/site_contrasts.csv).

![Web-retention, standing prey and feeding contrasts](figure1.png)

**Figure 1.** (a) Ratios compare light with local comparison conditions within each programme. Melbourne measured newly trapped prey in spider-free webs during a fixed exposure. Michigan and the Loire bridge measured standing prey at census. Circles are descriptive study estimates; lines connect them to the ratio of one. Vienna supports a direction but has no comparable untransformed rate ratio in this panel. (b, c) Matched lit-minus-dark differences in actual feeding for the same six Hong Kong sites. Circles are site estimates in the same order in both panels. Diamonds and bars are means and approximate site-based 95% t intervals. Hong Kong is shown separately because riparian placement was not established.

## Interpretation

The experiments with empty webs demonstrate a route by which illumination can change prey retention without any change in active hunting by a spider. A greater local stock of prey can therefore coexist with little change in consumption per approaching moth. The observed contrasts span different insect groups, environments and study designs. They do not track a single cohort from arrival to feeding. No study in the core comparison jointly measured visitor-specific mortality and pollen delivery in wetland plant populations. Quantifying propagation between these stages will require the denominator at each stage and independent lighting installations.

## Reproduction and review status

Run figure1.py for the figure and panel-a values. The [source extraction](../../database/alan_experiments/yuen_predation/synthesize_web_prey.py) reproduces the stock summaries from the Parkinson unit table and Gomes webs.csv and checks the Willmott workbook counts. Use the [video replay](../../database/alan_experiments/yuen_predation/replay.py) with the Yuen supplementary workbook for site differences. Evidence for predator groups beyond orb-web spiders, uncertainty arising from web placement, and full search disposition remain under review.

### Disposition of the forward-citation records

The [record-level screen](priority_screen.csv) reports the measured outcome, source and review decision for all 78 priority records from a 213-record citation inventory. Three records supplied water-margin web contrasts and one supplied the contextual feeding comparison. Vienna entered through the source study itself. Sixty records described another outcome or comparison, four supplied background syntheses, and two required attention to overlapping study sites or report versions. Eight records remain open for source or methods checks. These counts describe this citation route only. Both the 126 lower-priority titles and the nine peer-review records are identifiable in the original inventory.

The distinction between exposure and prey capture matters beyond spiders. In five Cambodian cities, gecko occupancy increased with banner brightness. The response was the presence of a gecko on a banner. In an outdoor bluegill experiment, steady lighting showed no apparent effect on prey capture, whereas intermittent illumination reduced strikes and captures. This contrast demonstrates sensitivity to lighting regime in a feeding trial. Its applicability to adult flower-visiting insects remains unresolved. Neither result supplies a mortality rate for insects visiting wetland plants. [Gecko surveys](https://doi.org/10.1111/jzo.70102) and [bluegill feeding trials](https://doi.org/10.1002/tafs.10451).
