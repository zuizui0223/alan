# Author review and JVS submission files

The [current JVS author instructions](https://onlinelibrary.wiley.com/page/journal/16541103/homepage/forauthors.html) specify double-anonymized review and accept a LaTeX main document. The editable source for author review is manuscript.md. The HTML contains all three figures for reading offline.

For the review copy, run `python build_review.py` with Pandoc available through pypandoc. The generated review_main.tex uses continuous line numbering. Supply fig1_sampling.pdf, fig2_moisture.pdf and fig3_uk.pdf alongside it. Each figure and its caption are in the same float. The structured abstract has 298 whitespace-delimited words including headings and the manuscript has eight keywords. The review source suppresses direct project repository URLs while retaining third-party dataset citations.

## Separate title page for the corresponding author

Use the manuscript title and supply the author-approved byline, affiliations, corresponding author email, ORCIDs where available, funding and grant numbers, acknowledgements with permission, and agreed contributions. Confirm competing interests for the submission form. Include the data availability statement from manuscript.md on the separate title page. The full identifying analysis links are in that statement. Supply an anonymous reviewer-accessible archive link if available, and agree on the permanent code and derived-data citation before publication.

The author must review the rendered submission proof, including figure placement, full line numbering and removal of identifying file metadata, then approve any submission. Public source dataset identifiers remain traceable. No author declarations have been inferred.
