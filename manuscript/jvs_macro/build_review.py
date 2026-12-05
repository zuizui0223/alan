"""Build a line-numbered review manuscript using Pandoc via pypandoc."""
import re
from pathlib import Path

import pypandoc

folder = Path(__file__).resolve().parent
source = (folder / "manuscript.md").read_text(encoding="utf-8")
title, body = source.split("\n", 1)
assert title.startswith("# ")
body = re.sub(r" The archived file fingerprint.*?decline_traits\)\.", "", body)
body = re.sub(r"Survey and species-screening code.*?all_species_forest\)\.",
              "The analysis archive contains the survey and screening code, contributing dataset citations and derived tables. The identifying repository link is supplied separately for double-anonymized review.", body)
assert "github.com" not in body
figures = {}


def figure_marker(match):
    stem, number, caption = match.groups()
    # Do not parse panel labels (a), (b) as ordered lists.
    legend = pypandoc.convert_text("Legend " + caption, "latex", format="markdown", extra_args=["--wrap=none"]).strip().removeprefix("Legend ")
    marker = "FIGUREPLACEHOLDER" + number
    figures[marker] = (r"\begin{figure}[htbp]\centering" + "\n" +
                       r"\includegraphics[width=\linewidth]{" + stem + ".pdf}\n" +
                       r"\caption{" + legend + "}\n" + r"\end{figure}")
    return marker


body = re.sub(r"!\[[^\]]*\]\((fig\d_\w+)\.png\)\s*\*\*Figure (\d)\.\*\* ([^\n]+)", figure_marker, body)
assert len(figures) == 3
body = pypandoc.convert_text(body, "latex", format="markdown", extra_args=["--wrap=none"])
for marker, figure in figures.items():
    assert body.count(marker) == 1
    body = body.replace(marker, figure)
preamble = r"""\documentclass[11pt]{article}
\usepackage[margin=25mm]{geometry}
\usepackage{fontspec}
\usepackage{graphicx}
\usepackage{lineno}
\usepackage[hidelinks]{hyperref}
\urlstyle{same}
\setcounter{secnumdepth}{0}
\setlength{\parindent}{0pt}
\setlength{\parskip}{6pt}
\begin{document}
\linenumbers
"""
title_tex = pypandoc.convert_text(title[2:], "latex", format="markdown", extra_args=["--wrap=none"]).strip()
document = preamble + r"\begin{center}{\Large\bfseries " + title_tex + r"}\end{center}" + "\n" + body + "\n" + r"\end{document}" + "\n"
(folder / "review_main.tex").write_bytes(document.replace("\r", "").encode("utf-8"))
