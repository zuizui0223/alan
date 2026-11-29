"""Recover open/night-only seed means and test exact taxon/space support for visits."""
import argparse
import hashlib
import json
from pathlib import Path
from statistics import fmean

import fitz
import numpy as np
import rdata

SOURCE_PDF = "3202c53a28b3dd821977e1a8722c448ab15c7a7e0c06ac7ac012ce99bd8514ac"
SOURCE_RDA = "fb72e4e8a238371acacfb83e950348d9765eb24f72923802084c8fe5cff7e4bf"
# Source crosswalk dated 2026-11-26 maps the six trial sites to Giavi pairs 1,2,4.
PAIRS = (1, 2, 4)


def check(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected original source version: {path.name}")


def seed_panels(path):
    check(path, SOURCE_PDF)
    with fitz.open(path) as doc:
        page = doc[9]
        words = page.get_text("words")
        drawings = page.get_drawings()
    arms = {}
    for access, low_x, high_x, step in [("open", 100, 240, 5), ("night_only", 240, 390, 1)]:
        paths = [d for d in drawings if low_x < d["rect"].x0 < high_x and d["rect"].y1 > 393]
        ticks = sorted([d["rect"].y0 for d in paths if d["rect"].height==0 and 4.9<d["rect"].width<5.2], reverse=True)
        labels = [int(w[4]) for w in words if w[4].isdigit() and low_x<w[0]<low_x+9 and 395<w[1]<535]
        assert labels == list(range(0, (len(ticks)-1)*step+1, step))
        baseline = ticks[0]
        # Fit scale through physical zero; check it against every printed tick.
        offsets = baseline - np.asarray(ticks)
        slope = np.dot(offsets, labels) / np.dot(offsets, offsets)
        assert np.max(abs(offsets*slope - labels)) < 0.06
        bars = [d["rect"] for d in paths if d["type"]=="f" and abs(d["rect"].y1-baseline)<0.05 and 47<d["rect"].width<50]
        if access == "night_only":
            # The dark night-only arm is printed as a horizontal double line (zero).
            zero, = [d["rect"] for d in paths if d["type"]=="s" and abs(d["rect"].y0-baseline)<.05 and abs(d["rect"].height)<.01 and 47<d["rect"].width<50]
            bars.append(zero)
        assert len(bars)==2
        for arm, bar in zip(["dark","lit"], sorted(bars, key=lambda b:b.x0)):
            cx = (bar.x0+bar.x1)/2
            ses = [d["rect"].height*slope/2 for d in paths if d["rect"].width < .01 and abs(d["rect"].x0-cx)<.03 and d["rect"].height>0]
            assert len(ses) == (bar.height!=0)
            mean = bar.height*slope
            nearest_tick_interp = np.interp(bar.height,offsets,labels)
            assert abs(mean - nearest_tick_interp)<.05
            arms[f"{access}_{arm}"] = {"mean_seeds_per_head_approx": float(mean),
                                         "displayed_se_approx": float(ses[0]) if ses else None,
                                         "local_tick_interpolation": float(nearest_tick_interp)}
    m={k:v["mean_seeds_per_head_approx"] for k,v in arms.items()}
    ld = {k:m[k+"_lit"]-m[k+"_dark"] for k in ("open","night_only")}
    dn = {k:m["open_"+k]-m["night_only_"+k] for k in ("lit","dark")}
    dd=ld["open"]-ld["night_only"]
    assert abs(dd - (dn["lit"]-dn["dark"]))<1e-10
    return {"source_fig1_seed_means":arms, "lit_minus_dark_seeds_per_head":ld,
            "open_minus_night_only_seeds_per_head":dn, "additive_light_by_day_access": dd,
            "open_light_to_dark": m["open_lit"]/m["open_dark"],
            "night_only_light_to_dark":None,"formal_contrast_se":None}


def visits(path):
    check(path, SOURCE_RDA)
    v=rdata.read_rda(path)["DAT"]
    assert len(v)==1884 and set(v.insect_group)=={"Coleoptera","Diptera","Hymenoptera"}
    v=v[v.site.isin(map(str,PAIRS))]
    res={}
    for taxon, label, taxonomic in [("Centaurea jacea","Centaurea_sp","genus only"),
                                    ("Cirsium oleraceum","Cirsium_oleraceum","exact"),
                                    ("Daucus carota","Daucus_carota","exact"),
                                    ("Silene vulgaris","Silene_vulgaris","not in table")]:
        blocks=v[v.plant==label]
        pairs=[]
        for pair in PAIRS:
            subset=blocks[blocks.site==str(pair)]
            lights = subset[subset.treatment=="T"]
            darks = subset[subset.treatment=="C"]
            reps=sorted(set(lights.repeate)&set(darks.repeate))
            site={"pair":pair,"dark_rounds":darks.repeate.nunique(),"lit_rounds":lights.repeate.nunique(),"matched_rounds":[int(r) for r in reps]}
            if reps:
                for arm,dat in [("lit",lights),("dark",darks)]:
                    matched=dat[dat.repeate.isin(reps)]
                    assert len(matched)==3*len(reps)
                    site[arm+"_visits_per_round"]=float(matched.dVis.sum()/len(reps))
            pairs.append(site)
        both=[p for p in pairs if p["matched_rounds"]]
        total={}
        if both:
            for arm in ["lit","dark"]:
                total[arm+"_site_equal_visits_per_round"]=fmean(p[arm+"_visits_per_round"] for p in both)
            dark=total["dark_site_equal_visits_per_round"]
            total["visits_lit_to_dark"]=total["lit_site_equal_visits_per_round"]/dark if dark else None
            if len(both)>1:
                omitted={}
                for left in both:
                    keep=[p for p in both if p["pair"]!=left["pair"]]
                    c=fmean(p["dark_visits_per_round"] for p in keep)
                    omitted[str(left["pair"])]=fmean(p["lit_visits_per_round"] for p in keep)/c if c else None
                total["rr_by_pair_omitted"]=omitted
        res[taxon]={"taxonomic_match":taxonomic,"author_label":label if len(blocks) else None,
                    "spatial_pairs_with_matched_rounds":len(both),"paired_round_count":sum(len(p["matched_rounds"]) for p in pairs),
                    "pairs":pairs,"equal_pair_summary":total}
    return res


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("thesis_pdf",type=Path)
    parser.add_argument("giavi_rdata",type=Path)
    parser.add_argument("output_json",type=Path)
    args=parser.parse_args()
    obj={"kuechler_2017":seed_panels(args.thesis_pdf),"co_located_daytime_visit_support":visits(args.giavi_rdata)}
    args.output_json.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n", encoding="utf-8")
