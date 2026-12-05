# Author review and JVS submission files

The [current JVS author instructions](https://onlinelibrary.wiley.com/page/journal/16541103/homepage/forauthors.html) specify double-anonymized review and accept a LaTeX main document. The editable source for author review is manuscript.md. The newly built anonymous review HTML contains all three figures for reading offline.

For the review copy, run `python build_review.py` with Pandoc available through pypandoc. The generated review_main.tex uses continuous line numbering. Supply fig1_sampling.pdf, fig2_moisture.pdf and fig3_uk.pdf alongside it. Each figure and its caption are in the same float. The revised structured abstract has 296 whitespace-delimited words including headings and the manuscript has eight keywords. The review source suppresses direct project repository URLs while retaining third-party dataset citations.

## Verified review build (2026-12-05)

The amended Markdown includes the geographically separated screens, retains the primary +0.534 estimate and three main figures, and omits previous exploratory life-history tests. [Supporting Information S1](SUPPLEMENT_PATHWAYS.md) now has numbered tables, definitions of the functional-composition calculations, and eight complete references. Public source references survive anonymization. The current JVS [author instructions](https://onlinelibrary.wiley.com/page/journal/16541103/homepage/forauthors.html) specify a structured Research Article abstract of no more than 300 words and Supporting Information item labels referenced in the main text.

The final provisional proof was built from commit `853492cf427819a638b727d4751dc7ba1b27e47b` by [successful run 47506524738](https://github.com/zuizui0223/alan/actions/runs/47506524738). [Download the verified ZIP](https://github.com/zuizui0223/alan/actions/runs/47506524738/artifacts/15926314910) (artifact 15926314910; retention to 2027-01-04). ZIP SHA256 `c41268f47ba70032296a7d123b0187e6673622014804f2a59f2468684baee837`. The original tracked review_main.tex, review_main.pdf and manuscript.html are older copies; use the new artifact instead.

- Main PDF: 11 pages, SHA256 `674c233ed4937605dce4fd2192ccbca4e7661f2201f03f9895659b05610b76d2`.
- Supplement PDF: 4 pages, SHA256 `36a52cd4aef6b4cdbc6021bc3dc9531c2bd7f2da26298ea6e3a8643d3e34e5f8`.
- Independent local rebuild from the preceding archive and the same text amendments produced byte-identical anonymous Markdown for both documents and byte-identical main TeX. Extracted page text matched the CI PDFs on all 15 pages. The downloaded artifact hash and both PDF hashes match the build receipt. All pages inspected as rendered contact sheets: no obvious clipping, missing glyphs, or figure-caption overlap; the evidence table spans two pages with a repeated header. No empty author metadata violations; checked PDF text, metadata and 24 main/17 supplement external link annotations for the identifying repository token. This is an AI visual and technical check, not the corresponding author's approval or a guarantee of complete anonymization.
- The final life-history test remains **NOT RUN**. Do not replace the placeholder with a result from another analysis. The author-confirmed title page, declarations, and anonymous reviewer-accessible data/code archive remain necessary. This artifact is for author review, not an authorized submission. No new statistical tests or meta-analysis were performed.

Local draft rebuild: `python manuscript/jvs_macro/build_review_package.py --draft --pdf --out /path/to/new_review_directory`. The published proof workflow only renders text and figures; it does not execute the biological test.

## Completion gate for the single life-history evaluation (2026-12-06)

The locked implementation at `d1af7d773449520dcd71f949986cf7a929e582d6` passed all seven synthetic implementation tests ([run 47532078621](https://github.com/zuizui0223/alan/actions/runs/47532078621)). The original annual.duckdb and audited trait inputs, or the three aggregate output files, were not found in the accessible files and Drive search. Neither the empirical estimate nor an empirical support stop has yet been obtained.

After the single authorized local execution, supply only `design.json`, `result.json`, and `supplement_result.md`. No raw DB or species ledger need be shared. On the manuscript branch, fetch the tested implementation, then run:

    git fetch origin analysis/wet-life-history-lag-20261202
    python manuscript/jvs_macro/import_final_life_history.py --results /path/to/final_life_history_holdout --out /path/to/new_final_supplement

The importer checks the declared input/source hashes, fixed years and thresholds, counts, interval/decision consistency and original result paragraph. It accepts estimated positive, negative, unresolved results and documented support stops. It writes a new Supporting Information draft and receipt without overwriting the manuscript, reopening the empirical analysis, or claiming independent verification of the raw data. Review the new supplement before replacing the pending source and rebuilding the proof. Its synthetic-only implementation check is [run 47570325701](https://github.com/zuizui0223/alan/actions/runs/47570325701).

No further exploratory analyses are required or authorized by this completion procedure. The existing 15-page provisional proof remains valid for the current manuscript and its explicitly pending supplement. The author-approved declarations and submission authorization remain separate.

## Geographic check of the moisture result

The environmentally adjusted moisture difference in Figure 2 was +0.534 (approximate 95% interval +0.158 to +0.910). A separate geographic analysis screened the same 446 species in Belgium and in a region outside the UK at least 100 km from Belgian survey sites. In the latter region, 18 of 36 decline candidates and 114 of 410 comparison species had moisture scores above 7. After matching by sampling geography and coverage, candidate scores averaged 0.777 units higher (nominal permutation p = 0.024). The corresponding Belgian difference was -0.132 (p = 0.670). Only three species met the candidate rule in both regions. Geography limits generalisation, and neither field predation nor pollen delivery was measured in this comparison. [Results, regional contrasts and reproducible data](../mechanism_comparison/nonuk_transfer_20261204/README_ja.md)

## Separate title page for the corresponding author

Use the manuscript title and supply the author-approved byline, affiliations, corresponding author email, ORCIDs where available, funding and grant numbers, acknowledgements with permission, and agreed contributions. Confirm competing interests for the submission form. Include the data availability statement from manuscript.md on the separate title page. The full identifying analysis links are in that statement. Supply an anonymous reviewer-accessible archive link if available, and agree on the permanent code and derived-data citation before publication.

The author must review the rendered submission proof, including figure placement, full line numbering and removal of identifying file metadata, then approve any submission. Public source dataset identifiers remain traceable. No author declarations have been inferred.
