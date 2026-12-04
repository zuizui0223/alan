# Author review and JVS submission files

The [current JVS author instructions](https://onlinelibrary.wiley.com/page/journal/16541103/homepage/forauthors.html) specify double-anonymized review and accept a LaTeX main document. The editable source for author review is manuscript.md. The HTML contains all three figures for reading offline.

For the review copy, run `python build_review.py` with Pandoc available through pypandoc. The generated review_main.tex uses continuous line numbering. Supply fig1_sampling.pdf, fig2_moisture.pdf and fig3_uk.pdf alongside it. Each figure and its caption are in the same float. The revised structured abstract has 291 whitespace-delimited words including headings and the manuscript has eight keywords. The review source suppresses direct project repository URLs while retaining third-party dataset citations.

## Revision status (2026-12-04)

The editable Markdown now incorporates the separated-geography result, retains the three figures and primary +0.534 estimate, and removes previous exploratory life-history tests from the main manuscript. [Supplementary pathways](SUPPLEMENT_PATHWAYS.md) gives selected quantitative stage-specific evidence and reserves only the locked final temporal life-history test. The final test has not been executed in this session, because the original annual.duckdb and audited trait inputs are unavailable. Report its outcome or support stop without further specification searches. Existing generated review_main.tex, review_main.pdf and manuscript.html are from the prior revision and are **stale** until rebuilt; the new supplement also requires anonymization and final result insertion. Do not submit the old rendered copy.

## Geographic check of the moisture result

The environmentally adjusted moisture difference in Figure 2 was +0.534 (approximate 95% interval +0.158 to +0.910). A separate geographic analysis screened the same 446 species in Belgium and in a region outside the UK at least 100 km from Belgian survey sites. In the latter region, 18 of 36 decline candidates and 114 of 410 comparison species had moisture scores above 7. After matching by sampling geography and coverage, candidate scores averaged 0.777 units higher (nominal permutation p = 0.024). The corresponding Belgian difference was -0.132 (p = 0.670). Only three species met the candidate rule in both regions. Geography limits generalisation, and neither field predation nor pollen delivery was measured in this comparison. [Results, regional contrasts and reproducible data](../mechanism_comparison/nonuk_transfer_20261204/README_ja.md)

## Separate title page for the corresponding author

Use the manuscript title and supply the author-approved byline, affiliations, corresponding author email, ORCIDs where available, funding and grant numbers, acknowledgements with permission, and agreed contributions. Confirm competing interests for the submission form. Include the data availability statement from manuscript.md on the separate title page. The full identifying analysis links are in that statement. Supply an anonymous reviewer-accessible archive link if available, and agree on the permanent code and derived-data citation before publication.

The author must review the rendered submission proof, including figure placement, full line numbering and removal of identifying file metadata, then approve any submission. Public source dataset identifiers remain traceable. No author declarations have been inferred.
