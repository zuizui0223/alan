"""Conservative source-record join; no unrecorded links treated as absent in nature."""
import argparse, csv, json, hashlib
from collections import Counter, defaultdict
from pathlib import Path
from openpyxl import load_workbook
from acquire_and_inventory import normalize, build_index, EXPECTED_MD5

SEMIAQUATIC = {"eristalis tenax","eristalis arbustorum","eristalis nemorum","eristalis rupium"}
STRICT = {"ephemeroptera","plecoptera","trichoptera","megaloptera"}
QUALIFIED = {"aquatic_larva","flexible_semiaquatic"}
def classify(order, family, insect):
    o,f,s=map(normalize,(order,family,insect))
    if o=="odonata":
        return "predator_or_perch"
    if s=="smittia pratorum":
        return "moist_soil_terrestrial"
    if s in SEMIAQUATIC:
        return "flexible_semiaquatic"
    if o in STRICT or f=="culicidae":
        return "aquatic_larva"
    if f=="chironomidae":
        return "chironomid_unresolved"
    if o=="diptera":
        return "other_diptera_unresolved"
    return "other_visitor_unclassified"

def txt(v):
    return "" if v is None else str(v).strip()

def parse(book,index,sheet,columns):
    rows=[]
    ws=book[sheet]
    iterator=ws.iter_rows(values_only=True)
    header=[txt(v) for v in next(iterator)]
    assert all(k in header for k in columns.values()), (sheet,header)
    pos={k:header.index(v) for k,v in columns.items()}
    for rn,row in enumerate(iterator,2):
        if not any(v is not None for v in row):
            continue
        d={k:txt(row[i]) if i<len(row) else "" for k,i in pos.items()}
        name=normalize(d["plant"])
        matches=index.get(name,{})
        d.update(sheet=sheet,source_row=rn,category=classify(d["order"],d["family"],d["insect"]),cohort_id="",candidate="",accepted="")
        if len(matches)==1:
            x=next(iter(matches.values()))
            d.update(cohort_id=x["id"],candidate=x["candidate"],accepted=x["accepted"])
        d["match_status"]="exact" if len(matches)==1 else ("ambiguous" if matches else "unmatched")
        rows.append(d)
    return rows

def countplants(rows):
    return {f:len({r["cohort_id"] for r in rows if r["cohort_id"] and r["candidate"]==f}) for f in ("True","False")}

def summary(rows):
    matched=[r for r in rows if r["cohort_id"]]
    qual=[r for r in matched if r["category"] in QUALIFIED]
    strict=[r for r in matched if r["category"]=="aquatic_larva"]
    counts={"total_rows":len(rows),"matched_rows":len(matched),"matched_plants":countplants(matched),"all_categories":dict(Counter(r["category"] for r in rows)),"matched_categories":dict(Counter(r["category"] for r in matched)),"aquatic_or_semiaquatic_plants":countplants(qual),"strict_aquatic_plants":countplants(strict)}
    counts["qualified_study_plant_insect_links"]=len({(r["code"],r["cohort_id"],normalize(r["insect"])) for r in qual})
    return counts

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("murail_inventory"))
    p.add_argument("--cohort",type=Path,default=Path("results/all_species_forest/wet_reproduction/species.csv"))
    a=p.parse_args()
    source=a.out/"Biblio_methodo.xlsx"
    assert hashlib.md5(source.read_bytes()).hexdigest()==EXPECTED_MD5
    book=load_workbook(source,read_only=True,data_only=True)
    index=build_index(a.cohort)
    common={"reference":"Reference","code":"Code","country":"Country","month":"Sampling month"}
    g=parse(book,index,"Aquatic pollinators",{**common,"order":"Insect order","family":"Insect family","insect":"Insect species","plant":"Host plant species","author_aquatic":"Aquatic insect","sampling":"Sampling method","pollen":"Carrying pollen : yes/no/dd (effective pollinator)","pollen_method":"Pollen analysis method","pollen_load":"Quantification pollen/pollen load"})
    r=parse(book,index,"Pollinisateurs_ripisylve",{**common,"order":"Visitor orders","family":"Visitor families","insect":"Visitor species","plant":"Riparian plant species","sampling":"Visitor identification","notes":"Information"})
    book.close()
    allrows=g+r
    columns=sorted({k for x in allrows for k in x})
    with (a.out/"classified_source_rows.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader();w.writerows(allrows)
    matched=[x for x in allrows if x["cohort_id"]]
    q=[x for x in matched if x["category"] in QUALIFIED]
    s=[x for x in q if x["category"]=="aquatic_larva"]
    pollen=[x for x in g if x["cohort_id"] and x["category"] in QUALIFIED and normalize(x["pollen"])=="yes"]
    # Separate reported pollen presence (including visual consideration) from delivery/fitness.
    byplant=defaultdict(lambda: {"groups":set(),"studies":set(),"insects":set(),"candidate":"","accepted":""})
    for x in q:
        z=byplant[x["cohort_id"]]
        z["accepted"],z["candidate"]=x["accepted"],x["candidate"]
        z["groups"].add(x["category"]);z["studies"].add(x["code"]);z["insects"].add(x["insect"])
    plantlist=[dict(id=i,**{k:sorted(v) if isinstance(v,set) else v for k,v in z.items()}) for i,z in sorted(byplant.items())]
    # Check inventory-vs-interaction discrepancies; rows with author "no" retained for review, not recoded.
    result={"source_doi":"10.5281/zenodo.13935097","source_md5":EXPECTED_MD5,"global":summary(g),"riparian":summary(r),"combined_exact_plant_matches":countplants(matched),"combined_qualified_plants":countplants(q),"combined_strict_plants":countplants(s),"global_pollen_yes_plants":countplants(pollen),"global_pollen_yes_methods":dict(Counter(x["pollen_method"] for x in pollen)),"global_author_flags":dict(Counter(x["author_aquatic"] for x in g)),"global_pollen_flags":dict(Counter(x["pollen"] for x in g)),"qualified_plant_list":plantlist,"global_matched_target_rows":[{k:x[k] for k in ("source_row","accepted","candidate","insect","category","reference","country","author_aquatic","sampling","pollen","pollen_method","pollen_load")} for x in g if x["cohort_id"] and x["category"] not in {"other_visitor_unclassified","other_diptera_unresolved"}],"interpretation":"Literature coverage only. Known aquatic larvae or four flexible Eristalis species; Odonata, terrestrial Smittia and unresolved Diptera excluded. No nocturnality, pollinator dependence, local predation, or causal effect inferred. Author aquatic flag disagreements require row-level review."}
    with (a.out/"classified_summary.json").open("w",encoding="utf-8") as f:
        json.dump(result,f,ensure_ascii=False,indent=2)
    print("CLASSIFIED_SUMMARY "+json.dumps(result,ensure_ascii=False))
if __name__=="__main__":
    main()
