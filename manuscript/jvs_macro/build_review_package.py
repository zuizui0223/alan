#!/usr/bin/env python3
"""Build an anonymized JVS author-review package; never submit or run analyses.

Usage:
  python manuscript/jvs_macro/build_review_package.py --draft --out /tmp/jvs-review
Add --pdf for XeLaTeX proofs and Poppler text/render checks. A pending locked
life-history result is permitted ONLY with --draft. Generated files go to a
new directory, not over the historical tracked review copies.
"""
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PENDING = "**Result status: NOT RUN.**"
PROVENANCE = "## Author-only provenance"
FIGS = ("fig1_sampling", "fig2_moisture", "fig3_uk")
FORBIDDEN = ("github.com/zuizui0223", "zuizui0223.github.io",
             "github.com/Zuizui0223", "Author-only provenance")

def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f"Command failed: {cmd[0]}\n{p.stdout[-12000:]}")
    return p.stdout

def hash_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1<<20), b""):
            h.update(block)
    return h.hexdigest()

def anonymous(text, name):
    for token in FORBIDDEN:
        if token.lower() in text.lower():
            raise ValueError(f"Identifying token in {name}: {token}")

def clean_main(source):
    title, body = source.split("\n", 1)
    assert title.startswith("# ")
    body = re.sub(r" The archived file fingerprint.*?decline_traits\)\.", "", body)
    body = re.sub(r"Survey and species-screening code.*?all_species_forest\)\.",
                  "The analysis archive contains the survey and screening code, contributing dataset citations and derived tables. The identifying repository link is supplied separately for double-anonymized review.", body)
    assert "github.com" not in body
    return title, body

def clean_supplement(source, draft):
    if source.count(PROVENANCE) != 1:
        raise ValueError("Expected a single author-only provenance section")
    s = source.split(PROVENANCE, 1)[0].rstrip()+"\n"
    if PENDING in s and not draft:
        raise ValueError("Locked life-history result pending; only --draft review is permitted")
    s = s.replace("Working author-review supplement, 2026-12-04. ",
                  "Provisional author-review supplement. " if draft else "")
    s = s.replace("The final life-history test is locked but has not yet been run. ",
                  "The final life-history test is reserved and not yet executed. ")
    s = s.replace("Original annual.duckdb and the audited FloraVeg / Pladias source files were not accessible to this session.",
                  "The original species-by-year database and audited trait inputs are required for this analysis.")
    s = s.replace("Replace this status with the generated " + chr(96) + "supplement_result.md" + chr(96) + " only after the one locked local execution; retain the result regardless of direction.",
                  "This placeholder is retained only in the provisional review copy.")
    anonymous(s, "supplement")
    return s

def check_main_source(main):
    abstract = main.split("## Abstract\n\n",1)[1].split("**Keywords**",1)[0]
    count = len(abstract.split())
    assert count <= 300
    assert len(re.findall(r"!\[.*?\]\(fig\d_\w+\.png\)", main)) == 3
    assert "+0.534" in main
    assert not re.search(r"life.span comparison included|2\.80 percentage points lower",main)
    return count

def compile_tex(out, stem):
    for _ in range(2):
        log = run(["xelatex", "-interaction=nonstopmode", "-halt-on-error",
                   "-file-line-error", stem+".tex"], out)
    (out/(stem+"_compile.txt")).write_text(log,encoding="utf-8")
    pdf = out/(stem+".pdf")
    assert pdf.is_file() and pdf.stat().st_size>1000
    info = run(["pdfinfo",pdf.name],out)
    text = run(["pdftotext","-layout",pdf.name,"-"],out)
    anonymous(info+"\n"+text, pdf.name)
    author = re.search(r"^Author:[ \t]*([^\r\n]*)$",info,re.MULTILINE)
    if author and author.group(1).strip():
        raise ValueError("Non-empty PDF author metadata")
    if stem=="review_main":
        for expected in ["0.534","1,419","Cirsium oleraceum"]:
            assert expected in " ".join(text.split()), expected
    if stem=="review_supplement" and "NOT RUN" in (out/"review_supplement.md").read_text():
        assert "NOT RUN" in text
    images=out/"proof_images"
    images.mkdir(exist_ok=True)
    run(["pdftoppm","-r","80","-png",pdf.name,str(images/stem)],out)
    pages=int(re.search(r"^Pages:\s*(\d+)",info,re.MULTILINE).group(1))
    assert len(list(images.glob(stem+"-*.png")))==pages
    # Machine-readable QA does not replace a human inspection of the page images.
    return {"pages":pages,"bytes":pdf.stat().st_size,"sha256":hash_file(pdf),
            "text_and_metadata_checked":True,"page_images_rendered":True,
            "visual_inspection_completed":False}

def build(out, draft, pdf):
    main=(ROOT/"manuscript.md").read_text(encoding="utf-8")
    supplement=(ROOT/"SUPPLEMENT_PATHWAYS.md").read_text(encoding="utf-8")
    pending=PENDING in supplement
    count=check_main_source(main)
    title,body=clean_main(main)
    supp=clean_supplement(supplement,draft)
    anonymous(title+"\n"+body,"main")
    if not draft and (pending or "Result status: NOT RUN" in supp):
        raise ValueError("Provisional supplement cannot be released")
    out=out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    # Reuse the existing review TeX builder without altering its frozen figure
    # handling or writing generated files over the previous repository revision.
    for name in ["build_review.py","manuscript.md"]+[f"{f}.{ext}" for f in FIGS for ext in ("pdf","png")]:
        shutil.copyfile(ROOT/name,out/name)
    run([sys.executable,"build_review.py"],out)
    # Replace the copied identifying source with its anonymized version.
    (out/"manuscript.md").write_text(title+"\n"+body,encoding="utf-8")
    (out/"review_supplement.md").write_text(supp,encoding="utf-8")
    subtitle,subbody=supp.split("\n",1)
    # Wide supplementary evidence table uses a landscape paper; Pandoc emits
    # a breakable longtable rather than forcing it into an unbreakable float.
    (out/"_supp_body.md").write_text(subbody,encoding="utf-8")
    run(["pandoc","_supp_body.md","-f","markdown","-t","latex","-s","--wrap=none",
         "-V","geometry:a4paper,landscape,margin=16mm","-V","fontsize=10pt",
         "-V","documentclass=article","-M","title="+subtitle.removeprefix("# "),
         "-M","author=","-o","review_supplement.tex"],out)
    for md,html in [("manuscript.md","review_main.html"),("review_supplement.md","review_supplement.html")]:
        run(["pandoc",md,"-f","markdown","-t","html5","-s","--self-contained",
             "--metadata","pagetitle=Anonymous author review",
             "-o",html],out)
    for name in ["review_main.tex","review_supplement.tex","review_main.html","review_supplement.html"]:
        anonymous((out/name).read_text(encoding="utf-8"),name)
    for name in ["build_review.py","_supp_body.md"]:
        (out/name).unlink()
    meta={"status":"DRAFT_PENDING_LOCKED_LIFE_HISTORY" if pending else "AUTHOR_REVIEW_ONLY",
          "abstract_words":count,"figures":3,"life_history_result_pending":pending,
          "source_sha256":{name:hash_file(ROOT/name) for name in
                           ["manuscript.md","SUPPLEMENT_PATHWAYS.md"]+[f+".pdf" for f in FIGS]},
          "source_commit":run(["git","rev-parse","HEAD"],ROOT).strip(),
          "submission_authorized":False}
    if pdf:
        meta["pdf"]={stem:compile_tex(out,stem) for stem in ["review_main","review_supplement"]}
        for stem in ["review_main","review_supplement"]:
            for suffix in [".aux",".log",".out",".toc"]:
                (out/(stem+suffix)).unlink(missing_ok=True)
    (out/"BUILD_STATUS.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(meta,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--draft",action="store_true")
    p.add_argument("--pdf",action="store_true")
    args=p.parse_args()
    build(args.out,args.draft,args.pdf)
