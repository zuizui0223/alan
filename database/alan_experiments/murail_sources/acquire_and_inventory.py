"""Source acquisition and *cell-level* candidate matching, not validated interactions."""
import argparse
import csv
import hashlib
import json
import re
import shutil
import urllib.request
from pathlib import Path
from openpyxl import load_workbook

URL = "https://zenodo.org/records/13935097/files/Biblio_methodo.xlsx?download=1"
EXPECTED_MD5 = "e8442a46391f8e2e80794ce08b15d7ad"

def acquire(path, supplied=None):
    if supplied:
        shutil.copyfile(supplied, path)
    else:
        req = urllib.request.Request(URL, headers={"User-Agent": "ALAN-research-source-audit/1.0"})
        with urllib.request.urlopen(req, timeout=60) as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    md5 = hashlib.md5(path.read_bytes()).hexdigest()
    if md5 != EXPECTED_MD5:
        raise ValueError(f"Unexpected workbook checksum: {md5}")
    return {"md5": md5, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size}

def normalize(x):
    return " ".join(str(x).split()).casefold()

def build_index(cohort):
    index = {}
    with cohort.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            for key in ("species", "accepted"):
                name = normalize(row[key])
                if len(name.split()) == 2:
                    index.setdefault(name, {})[row["sp"]] = {
                        "id": row["sp"], "accepted": row["accepted"],
                        "candidate": row["candidate"], "indicator": row["indicator"]}
    return index

def inventory(workbook, cohort, out):
    index = build_index(cohort)
    pattern = re.compile(r"(?<![\w-])(?:"+"|".join(re.escape(k) for k in sorted(index,key=lambda s:(-len(s),s)))+r")(?![\w-])")
    book = load_workbook(workbook, read_only=True, data_only=False)
    sheets, ids = [], {}
    with (out/"cell_hits.csv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["sheet","row","column","matched_name","cohort_id","accepted","candidate","indicator","ambiguous_name","cell_text","row_context_json"])
        for si, ws in enumerate(book.worksheets,1):
            row_count, cell_count, hit_count = 0, 0, 0
            preview=[]
            with (out/f"sheet_{si:02d}_rows.csv").open("w",encoding="utf-8",newline="") as g:
                w=csv.writer(g)
                w.writerow(["source_row","nonempty_cells_json"])
                for rn, values in enumerate(ws.iter_rows(values_only=True),1):
                    cells={i:str(v) for i,v in enumerate(values,1) if v is not None}
                    if not cells:
                        continue
                    row_count += 1
                    cell_count += len(cells)
                    context=json.dumps(cells,ensure_ascii=False)
                    w.writerow([rn,context])
                    if len(preview)<3:
                        preview.append({"row":rn,"cells":{k:v[:150] for k,v in cells.items()}})
                    for col, val in cells.items():
                        for name in sorted(set(m.group(0) for m in pattern.finditer(normalize(val)))):
                            for cid, row in index[name].items():
                                writer.writerow([ws.title,rn,col,name,cid,row["accepted"],row["candidate"],row["indicator"],len(index[name])>1,val,context])
                                hit_count += 1
                                ids[cid]=row
            sheets.append({"sheet":ws.title,"export":f"sheet_{si:02d}_rows.csv","nonempty_rows":row_count,"nonempty_cells":cell_count,"candidate_cell_hits":hit_count,"preview":preview})
    book.close()
    return {"sheets":sheets,"distinct_cohort_ids_with_cell_hits":len(ids),"cohort_ids_by_candidate_flag":{k:sum(r["candidate"]==k for r in ids.values()) for k in sorted({r["candidate"] for r in ids.values()})},"matching_names":list(ids.values()),"interpretation":"Text hits only; literature, header, host and interaction fields not yet adjudicated. Unmatched cohort members are unknown."}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path)
    p.add_argument("--cohort", type=Path, default=Path("results/all_species_forest/wet_reproduction/species.csv"))
    p.add_argument("--out", type=Path, default=Path("murail_inventory"))
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    workbook=a.out/"Biblio_methodo.xlsx"
    source=acquire(workbook,a.input)
    result={"source_url":URL,"source_doi":"10.5281/zenodo.13935097","source":source,**inventory(workbook,a.cohort,a.out)}
    s=json.dumps(result,ensure_ascii=False,indent=2)
    (a.out/"inventory.json").write_text(s+"\n",encoding="utf-8")
    print(s)

if __name__ == "__main__":
    main()
