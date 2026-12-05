"""Rebuild the inventory revisit cohort for JVS Figure 3 from the UK archive."""
import argparse
import math
from pathlib import Path
from zipfile import ZipFile
from contextlib import ExitStack

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("archive", type=Path)
parser.add_argument("light_directory", type=Path)
parser.add_argument("output_csv", type=Path)
args = parser.parse_args()
repo = Path(__file__).resolve().parents[1]
with ZipFile(args.archive) as archive:
    def read(name):
        return pd.read_csv(archive.open("data/" + name + ".csv"), low_memory=False)
    visits = read("sampleinfowithlatlong_2015to2025")
    records = read("occurrences_2015to2025")
    attrs = read("sampleattributes_2015to2025")
    habitat_key = read("npmshabitatlookup_surv2broad").dropna(subset=["NPMS_surveyed", "NPMS_broad_habitat"])
assert visits.id.is_unique and len(visits) == 27611 and len(records) == 271701
visits = visits.loc[visits.entered_sref_system.isin(["OSGB", "OSIE"]) &
                    visits.entered_sref.str.fullmatch(r"[a-zA-Z]{1,2}\s*\d{8,10}", na=False)].copy()
visits["date"] = pd.to_datetime(visits.date_start)
visits["year"] = visits.date.dt.year
visits["month"] = visits.date.dt.month
visits = visits.sort_values(["date", "id"])
keys = ["location_id", "survey_id", "month", "entered_sref_system", "entered_sref"]
pairs = visits.drop_duplicates(keys).merge(visits.drop_duplicates(keys, keep="last"),
                                           on=keys, suffixes=("0", "1"), validate="one_to_one")
pairs["span"] = pairs.year1 - pairs.year0
pairs = (pairs.loc[pairs.span >= 5].sort_values(["span", "date0", "id0"], ascending=[False, True, True])
         .drop_duplicates("location_id"))
assert len(pairs) == 869
roster = pd.read_csv(repo / "results/all_species_forest/wet_reproduction/species.csv")
names = roster[["accepted", "candidate"]].dropna().drop_duplicates()
initial = records.merge(names, left_on="preferred_taxon", right_on="accepted", validate="many_to_one")
initial = initial.groupby("sample_id")
observed = records.groupby("sample_id").taxonversionkey.agg(set)

def unique_label(series):
    values = series.str.strip().unique()
    return values[0] if len(values) == 1 else ""

fine = attrs.loc[attrs.caption.eq("NPMS Habitat")].dropna(subset=["text_value"])
habitat = fine.groupby("sample_id").text_value.agg(unique_label).map(
    habitat_key.groupby(habitat_key.NPMS_surveyed.str.strip()).NPMS_broad_habitat.agg(unique_label))

def light_contrast(first, last, x, y):
    assert first.transform == last.transform and first.crs == last.crs
    dx, dy = .5 / (110 * math.cos(math.radians(y))), .5 / 110
    top, left = first.index(x - dx, y + dy)
    bottom, right = first.index(x + dx, y - dy)
    window = Window(left, top, right-left+1, bottom-top+1)
    layers = np.stack([layer.read(1, window=window).astype(float) for layer in [first, last]])
    assert np.isfinite(layers).all() and layers.min() >= 0 and layers.max() <= 63
    change = layers[1] - layers[0]
    direction = ("increase" if change.min() > 0 else "decrease" if change.max() < 0
                 else "unchanged" if (change == 0).all() else "uncertain")
    row, col = first.index(x, y)
    return direction, change[row-top, col-left], row, col

rows = []
with ExitStack() as stack:
    light = {}
    for year in range(2014, 2025):
        path, = args.light_directory.glob(f"Harmonized_DN_NTL_{year}_*.tif")
        light[year] = stack.enter_context(rasterio.open(path))
    for pair in pairs.loc[pairs.survey_id.eq(154)].itertuples():
        if pair.id0 not in initial.groups or pair.id1 not in observed.index:
            continue
        taxa = initial.get_group(pair.id0)[["taxonversionkey", "candidate"]].drop_duplicates().copy()
        if taxa.candidate.nunique() != 2:
            continue
        coord = [pair.LONGITUDE0, pair.LATITUDE0]
        if not np.isfinite(coord).all() or not np.allclose(coord, [pair.LONGITUDE1, pair.LATITUDE1], rtol=0, atol=1e-6):
            continue
        assert taxa.taxonversionkey.is_unique and taxa.taxonversionkey.notna().all()
        taxa["redetected"] = taxa.taxonversionkey.isin(observed[pair.id1])
        group = taxa.groupby("candidate").redetected.agg(["size", "sum"])
        h = habitat.get(pair.id0)
        label = h if pd.notna(h) and h and h == habitat.get(pair.id1) else "changed_or_unresolved"
        direction, delta, row, col = light_contrast(light[pair.year0-1], light[pair.year1-1], *coord)
        rows.append(dict(baseline_id=pair.id0, revisit_id=pair.id1, year0=pair.year0, year1=pair.year1,
                         habitat=label, light_direction=direction, delta_dn=delta,
                         candidate_taxa=group.at[True,"size"], candidate_redetected=group.at[True,"sum"],
                         comparison_taxa=group.at[False,"size"], comparison_redetected=group.at[False,"sum"],
                         center_row=row, center_col=col))
result = pd.DataFrame(rows)
assert len(result) == 97 and result.baseline_id.is_unique
result.to_csv(args.output_csv, index=False)
