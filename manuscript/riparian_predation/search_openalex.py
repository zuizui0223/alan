"""Search OpenAlex titles/abstracts independently of the seed citation network."""
import csv
import re
from pathlib import Path
from datetime import datetime, timezone

import requests

folder = Path(__file__).resolve().parent
registry = folder.parents[1] / "database/alan_experiments"
light = '("artificial light at night" OR "artificial night lighting" OR "light pollution" OR streetlight OR streetlamp)'
water = '(riparian OR shoreline OR lakeshore OR riverbank OR wetland OR stream OR river OR pond OR lake OR bridge)'
queries = {
    "web": f"{light} AND {water} AND (spider OR orb-weaver OR cobweb)",
    "aerial": f"{light} AND {water} AND (moth OR caddisfly OR mayfly OR chironomid) AND (prey OR predation OR capture OR feeding)",
    "vertebrate": f"{light} AND {water} AND (bat OR frog OR gecko OR bird OR fish) AND (insect OR moth) AND (predation OR feeding OR attack)",
}

def key(value):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", value.strip().lower())

def title_key(title):
    return " ".join(re.findall(r"\w+", title.casefold()))

known = {}
for label, path in [("citation", registry/"yuen_predation/citation_endpoint_triage.csv"),
                    ("combined", registry/"search/combined_search_records.csv")]:
    with path.open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            for item in [key(row['doi']), title_key(row['title'])]:
                if item:
                    known.setdefault(item, set()).add(label)

date = datetime.now(timezone.utc).date().isoformat()
records = {}
log = []
for label, query in queries.items():
    cursor = "*"
    unique = set()
    while cursor:
        response = requests.get("https://api.openalex.org/works", params={
            "filter": "title_and_abstract.search:" + query, "per_page": 100, "cursor": cursor,
            "select": "id,doi,display_name,publication_year"}, timeout=45)
        response.raise_for_status()
        page = response.json()
        for work in page["results"]:
            wid = work["id"]
            unique.add(wid)
            doi = key(work["doi"] or "")
            title = work["display_name"] or ""
            row = records.setdefault(wid, dict(openalex_id=wid, doi=doi, title=title,
                year=work["publication_year"], routes=[],
                prior_match="|".join(sorted(known.get(doi,set()) | known.get(title_key(title),set())))))
            row["routes"].append(label)
        cursor = page["meta"]["next_cursor"] if page["results"] else None
        if len(unique) == page["meta"]["count"]:
            break
    assert len(unique) == page["meta"]["count"]
    log.append(dict(date_utc=date, source="OpenAlex title_and_abstract.search",route=label, query=query, hits=len(unique)))
for record in records.values():
    record["routes"]="|".join(record["routes"])
for name, rows in [("search_openalex_log.csv",log),("search_openalex_records.csv",sorted(records.values(),key=lambda r:r["openalex_id"]))]:
    with (folder/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
