"""Compare predator-free feeding scans, validate plant links, and decompose observed web feeding."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t
from dimming_recovery import OUT, summary

FOCAL = ["Mamestra brassicae", "Rivula sericealis", "Idaea biselata", "Dysstroma truncata", "Yponomeuta cagnagellus"]
DB = OUT.parents[1] / "results/all_species_forest"


def check(file, digest):
    assert sha256(file.read_bytes()).hexdigest() == digest, file


def extract_figure(pdf):
    """Read Figure 2 symbol centres on logarithmic axes from the publisher PDF."""
    import pymupdf
    check(pdf, "6ee57f4faca755de87fef21e32c2dcb8e931249f81250c5278f61b201620b72f")
    with pymupdf.open(pdf) as doc:
        paths = doc[3].get_drawings()
    records = []
    for sex, ymin, ymax in [("male",48,207),("female",241,400)]:
        ticks = sorted({round(d["rect"].y0,3) for d in paths
                        if 352 < d["rect"].x0 < 352.1 and 1.0 < d["rect"].width < 1.2
                        and d["rect"].height == 0 and ymin < d["rect"].y0 < ymax})
        assert len(ticks) == 3 and np.isclose(np.diff(ticks)[0], np.diff(ticks)[1], atol=.02)
        symbols = [d["rect"] for d in paths if d["type"] == "fs" and 4.1 < d["rect"].width < 4.2
                   and ymin < d["rect"].y0 < ymax and
                   any(abs((d["rect"].x0+d["rect"].x1)/2-x)<.1 for x in [385.61,391.02,439.68,445.1,493.77,499.17])]
        assert len(symbols)==6
        for i,r in enumerate(sorted(symbols,key=lambda rect:rect.x0)):
            y = (r.y0+r.y1)/2
            rate = 10**(-1-(y-ticks[0])/(ticks[-1]-ticks[0])*2)
            records.append(dict(study="Cieraad2022",stratum=sex+"_"+["dark_origin","lit_origin"][i%2],
                                arm=["dark","dim","white"][i//2], fraction=rate))
    # Original 2017 Results: minutes per six-hour night using 6-min scans, by size class.
    for group, dark, white in [("small",123,41),("large",61,14)]:
        for arm,minutes in [("dark",dark),("white",white)]:
            records.append(dict(study="vanLangevelde2017",stratum=group,arm=arm,fraction=minutes/360))
    pd.DataFrame(records).to_csv(OUT/"moth_feeding_margins.csv",index=False)


def confirmed_links(matrix):
    check(matrix,"eb6a22bd8363d2e688f26355e05b4b7c0876f2b4e5323ae1982f94e36fd7cecb")
    data = pd.read_csv(matrix,index_col=0,encoding="cp1252")
    assert data.columns.is_unique and data.index.is_unique
    # Match the plant spelling as printed in each source; retain any documented alternate explicitly.
    species = pd.read_csv(DB/"wet_partner_composition/species.csv")
    species = species[~species.shared_accepted_name_excluded]
    index = pd.read_csv(DB/"wet_partner_composition/links.csv.gz").query(
        "layer=='visitors' and flower_source=='globalbioticinteractions/walton2020'")
    catalog = set(index.merge(species,on="sp")[["accepted","partner"]].itertuples(index=False,name=None))
    rows = []
    for sp in species.itertuples():
        for moth in FOCAL:
            key = sp.accepted
            if key not in data.index and key=="Iris pseudacorus" and "Iris psuedacorus" in data.index:
                key="Iris psuedacorus"
            present = key in data.index and moth in data.columns
            cell = int(data.at[key,moth]) if present else None
            indexed = (sp.accepted,moth) in catalog
            if indexed or (present and cell>0):
                rows.append(dict(plant=sp.accepted,moth=moth,candidate=sp.candidate,
                                 indexed=indexed,original_pollen_cell=cell))
    pd.DataFrame(rows).to_csv(OUT/"assay_moth_wet_plant_links.csv",index=False)


def extract_webs(workbook):
    check(workbook,"66ad2c83958c281e957b013eba5f066e4b811834c0a9da7f61afbd3aa956a627")
    fields = ["Hours","Attracted","Number of predation events"]
    d = pd.read_excel(workbook)
    assert not d.duplicated(["Site","Painted","Lit"]).any()
    z = d.pivot(index=["Site","Painted"],columns="Lit",values=fields).dropna()
    arrivals = z["Attracted"]/z["Hours"]
    prob = z["Number of predation events"]/z["Attracted"]
    kill = z["Number of predation events"]/z["Hours"]
    # Exact symmetric decomposition of A*p within a site and paint stratum.
    effects = pd.DataFrame({"arrival_change_per_hour":arrivals.Y-arrivals.N,
                            "consumed_change_per_100_approaches":100*(prob.Y-prob.N),
                            "consumed_change_per_hour":kill.Y-kill.N,
                            "arrival_component":(arrivals.Y-arrivals.N)*prob.mean(axis=1),
                            "conditional_feeding_component":(prob.Y-prob.N)*arrivals.mean(axis=1)})
    np.testing.assert_allclose(effects.arrival_component+effects.conditional_feeding_component,
                               effects.consumed_change_per_hour,atol=1e-12)
    effects.reset_index().to_csv(OUT/"web_arrival_feeding_pairs.csv",index=False)


def run():
    m=pd.read_csv(OUT/"moth_feeding_margins.csv")
    means=m[m.arm.isin(["dark","white"])].groupby(["study","arm"]).fraction.mean().unstack()
    log=np.log(means.white/means.dark)
    half=t.ppf(.975,len(log)-1)*log.sem()
    print(means.assign(ratio=np.exp(log)));print("equal-study RR and reference interval", np.exp([log.mean(),log.mean()-half,log.mean()+half]))
    rows = [dict(outcome="feeding_scan_white_over_dark",source=name,estimate=float(r.white/r.dark),n_programmes=1) for name,r in means.iterrows()]
    rows.append(dict(outcome="feeding_scan_white_over_dark",source="equal_programme",estimate=np.exp(log.mean()),
                     low=np.exp(log.mean()-half),high=np.exp(log.mean()+half),n_programmes=len(log)))
    p=m[m.study.eq("Cieraad2022")].pivot(index="stratum",columns="arm",values="fraction")
    print("sex and source", p.assign(ratio=p.white/p.dark).round(4))
    print("equal origin per sex",p.groupby(p.index.str.split("_").str[0]).mean().apply(lambda x:x.white/x.dark,axis=1))
    h=pd.read_csv(OUT/"web_arrival_feeding_pairs.csv").groupby("Site").mean(numeric_only=True)
    for col in h:
        result=summary(h[col])
        rows.append(dict(outcome=col,source="Hong Kong",n_programmes=1,n_sites=result.pop("blocks"),**result))
        print(col,result)
    pd.DataFrame(rows).to_csv(OUT/"feeding_pathway_estimates.csv",index=False)


if __name__=="__main__":
    if len(sys.argv)>1:
        src=Path(sys.argv[1])
        extract_figure(src/"wur_pdf")
        confirmed_links(src/"walton_network.csv")
        extract_webs(src/"hongkong.xlsx")
    run()
