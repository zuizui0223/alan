"""Re-aggregate source taxon detections by sample and stream; never convert DNA to prey individuals."""
import csv, hashlib, json, math, statistics
from collections import Counter,defaultdict
from pathlib import Path
from openpyxl import load_workbook
P=Path("huszarik_inventory")
FILES={
"matrix":("Huszarik2024_ShiftsInTetragnathaDiet_RSocB_OTUTaxaTable_DetectsSummed.csv","f3bc7ce24e21d2a5927a96bade7e924d064bd78d98a8bfa19e0ac1a0cc8971a5"),
"meta":("Huszarik2024_ShiftsInTetragnathaDiet_RSocB_SpiderIDSampleInformation.xlsx","e263967e444708f120c514b9d11761389df007eec8d44cc17767138383db66a4"),
"prey":("Prey_Taxagroups_proportions_Streamsite.csv","406e67be9bf575151de93c7bd742e2e1cdaf4eaf7dbd453bc84f1fefe5998101"),
"malaise":("MalaiseTaxa_Abundance.csv","8549fb2ec1755de10a2f1c658b011a7dad789a0179374d61a321e200b3ab22b5"),
"species":("Prey_Species_proportions_Streamsite.csv","28ca125414023ce8ada450bb0553b0e8bd29d7b856dacfa1b797f6ceb2ad05bd")
}
def src(k):
    n,h=FILES[k];p=P/n;assert hashlib.sha256(p.read_bytes()).hexdigest()==h,n
    return p
def read(k):
    with src(k).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def clean(x):return str(x or "").strip()
def frac(a,b):return a/b if b else None
def avg(x):return statistics.mean(x) if x else None
def norm(x):return " ".join(clean(x).split()).casefold()
def preyname(r):
    return " ".join(clean(r[k]) for k in ("Genus","Species") if clean(r[k]) not in {"","NA","nan","-"})
def main():
    a=read("matrix");fields=list(a[0]);assert fields[:6]==["Phylum","Class","Order","Family","Genus","Species"] and len(a)==105
    ids=fields[6:];assert len(ids)==len(set(ids))
    w=load_workbook(src("meta"),read_only=True,data_only=True)
    it=w.worksheets[0].iter_rows(values_only=True);header=list(next(it));meta=[dict(zip(header,r)) for r in it if any(x is not None for x in r)];w.close()
    md=defaultdict(list)
    for r in meta:md[clean(r["SpiderID"])].append(r)
    # Exact source identifiers only; no de-duplication of similarly named PCRs/samples without evidence.
    mapped={i:md[i][0] for i in ids if len(md[i])==1 and clean(md[i][0]["Stream"]) and clean(md[i][0]["Sex"]) in {"F","M"}}
    sample={i:Counter() for i in mapped}
    taxon=[]
    for r in a:
        order,family=clean(r["Order"]),clean(r["Family"])
        groups=["all"]
        if order=="Lepidoptera":groups+=["lepidoptera"]
        if order=="Hymenoptera":groups+=["hymenoptera"]
        if family=="Syrphidae":groups+=["syrphidae"]
        if family in {"Apidae","Andrenidae","Halictidae","Megachilidae","Colletidae","Melittidae"}:groups+=["bee_families"]
        if family in {"Chironomidae","Simuliidae","Culicidae","Ptychopteridae","Dixidae"} or order in {"Ephemeroptera","Plecoptera","Trichoptera","Megaloptera"}:groups+=["strict_aquatic_proxy"]
        if family=="Chironomidae":groups+=["chironomidae"]
        pos=[];n=0;otu_n=0
        for i in ids:
            val=float(r[i]);assert val>=0 and val==int(val)
            if val and i in sample:
                pos.append(i);n+=1;otu_n+=int(val)
                for g in groups:sample[i][g]+=1
        if pos:
            taxon.append({"order":order,"family":family,"name":preyname(r),"detections":n,"summed_otu_values":otu_n,"sample_columns":len(pos),"streams":sorted({clean(mapped[i]["Stream"]) for i in pos})})
    targets=["lepidoptera","hymenoptera","syrphidae","bee_families","strict_aquatic_proxy","chironomidae"]
    def summarize(ss):
        positive=[v for v in ss if v["all"]>0]
        n=sum(v["all"] for v in ss)
        return {"samples":len(ss),"prey_positive_samples":len(positive),"detections":n,
         "groups":{g:{"detections":sum(v[g] for v in ss),"share":frac(sum(v[g] for v in ss),n),"sample_positive":sum(v[g]>0 for v in ss),"among_prey_positive":frac(sum(v[g]>0 for v in ss),len(positive))} for g in targets},
         "aquatic_and_lepidoptera_sample_columns":sum(v["strict_aquatic_proxy"]>0 and v["lepidoptera"]>0 for v in ss)}
    pr={r["Site"]:r for r in read("prey")};ma={r["Site"]:r for r in read("malaise")}
    by=defaultdict(list)
    for i,v in sample.items():by[clean(mapped[i]["Stream"])].append(v)
    site=[]
    for k,ss in sorted(by.items()):
        z=summarize(ss);z["site"]=k
        if k in pr and k in ma and pr[k]["PropAqua"] not in {"NA",""}:
            z["author_aquatic_diet_share"]=float(pr[k]["PropAqua"])
            z["author_aquatic_flying_count_share"]=float(ma[k]["%A"])
            z["author_aquatic_plus_uncertain_flying_share"]=float(ma[k]["%A+U"])
            z["author_chironomid_diet_share"]=float(pr[k]["Chironomidae"])
            z["author_chironomid_flying_share"]=int(ma[k]["Chironomidae"])/int(ma[k]["Total"])
            z["diet_minus_flying_aquatic"]=z["author_aquatic_diet_share"]-z["author_aquatic_flying_count_share"]
            z["diet_minus_flying_aquatic_plus_uncertain"]=z["author_aquatic_diet_share"]-z["author_aquatic_plus_uncertain_flying_share"]
            z["diet_minus_flying_chironomid"]=z["author_chironomid_diet_share"]-z["author_chironomid_flying_share"]
            z["author_average_detections"]=float(pr[k]["Average detects"])
            z["calculated_average_detections"]=z["detections"]/z["samples"]
        site.append(z)
    valid=[z for z in site if "diet_minus_flying_aquatic" in z]
    contrasts={}
    for k in ["diet_minus_flying_aquatic","diet_minus_flying_aquatic_plus_uncertain","diet_minus_flying_chironomid"]:
        v=[z[k] for z in valid]
        contrasts[k]={"n_streams":len(v),"mean":avg(v),"median":statistics.median(v) if v else None,"n_positive":sum(x>0 for x in v),"leave_one_stream_mean_range":[min(avg(v[:i]+v[i+1:]) for i in range(len(v))),max(avg(v[:i]+v[i+1:]) for i in range(len(v)))] if len(v)>1 else None}
    # Species-level table confirms whether counts for the focal orders agree after exact-name mapping.
    species=read("species")
    tax_lookup=defaultdict(set)
    for r in a:tax_lookup[norm(preyname(r))].add(clean(r["Order"]))
    spcols=list(species[0])[1:]
    mothcols=[c for c in spcols if tax_lookup[norm(c)]=={"Lepidoptera"}]
    spcheck=[{"site":r["Row Labels"],"matched_moth_columns":len(mothcols),"moth_share_from_author_table":sum(float(r[c]) for c in mothcols if r[c] not in ("NA",""))} for r in species if clean(r["Row Labels"]) in by]
    out={"source_doi":"10.6084/m9.figshare.24161229.v3","checksums":FILES,"matrix_taxa":len(a),"matrix_columns":len(ids),"metadata_rows":len(meta),"mapped_FM_sample_columns":len(mapped),"unmapped_columns":[i for i in ids if i not in mapped],"metadata_sex_counts":dict(Counter(clean(r["Sex"]) for r in meta)),"duplicate_metadata_ids":{i:len(v) for i,v in md.items() if len(v)>1},"pooled":summarize(list(sample.values())),"sites":site,"author_site_contrasts":contrasts,"moth_taxa":[r for r in taxon if r["order"]=="Lepidoptera"],"hymenoptera_taxa":[r for r in taxon if r["order"]=="Hymenoptera"],"syrphid_taxa":[r for r in taxon if r["family"]=="Syrphidae"],"species_table_moth_check":spcheck,
    "limits":"One positive taxon-by-sample cell counted once; original summed OTU values retained separately for named taxa. DNA taxon/OTU detections are not prey counts, mortality, adult stages or confirmed flower visitation. Source sample columns are not necessarily unique spiders; reconcile against paper n=196 before individual-level inference. No light treatment or hunting-mode comparison (T. montana only). Strict aquatic proxy based on taxonomic groups, not source full aquatic classification. Site proportions compare unlike sampling processes and are not electivity; no inferential p-values. ERB zero-prey site retained in inventory, excluded from undefined composition comparisons. Co-detections do not establish simultaneous capture."}
    (P/"diet_screen.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
    print("HUSZARIK_DIET "+json.dumps(out,ensure_ascii=False,allow_nan=False))
if __name__=="__main__":main()
