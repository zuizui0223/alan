"""Trace the two flight strata and pollen-positive moths to the same EIDC site pairs."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile
import pandas as pd

OUT = Path(__file__).resolve().parent
HASH = {
    "F2_moths": "6a460e3314a51a609523553b04248416aa4494afe411f70d63ab702991cadc11",
    "F3_overhead": "866e4257b8aed7652ee5b5738ed17e5023ad1aae8af2f4ef0d887e3bd4455b79",
    "F4_pollen": "e205e9d7320ec12e97e4d8bcbd1e31ed03fbde92d03dcf4688f520e595b9735b",
}


def read(archive, name):
    raw = archive.read(f"data/{name}.csv")
    assert sha256(raw).hexdigest() == HASH[name]
    return pd.read_csv(BytesIO(raw), encoding="cp1252")


def run(filename):
    with ZipFile(filename) as z:
        moth = read(z, "F2_moths")
        over = read(z, "F3_overhead")
        pollen = read(z, "F4_pollen")
    keys = ["Site", "Date", "Treatment"]
    assert not over.duplicated(keys).any() and moth.Reference.is_unique
    assert over.groupby(["Site", "Date"]).Treatment.nunique().eq(2).all()
    counts = over[["FirstCount", "SecondCount", "ThirdCount"]]
    assert counts.notna().all().all()
    over["overhead"] = counts.sum(axis=1)
    assert pollen.iloc[:, 2:].sum(axis=1).gt(0).all()
    carriers = pollen[["MothReference", "BinomialName"]].drop_duplicates()
    assert carriers.MothReference.is_unique
    linked = carriers.merge(moth, left_on="MothReference", right_on="Reference", validate="one_to_one")
    assert linked.BinomialName_x.eq(linked.BinomialName_y).all()
    ground = moth[moth.Method.eq("Transect")].copy()
    ground["documented_carrier"] = ground.Reference.isin(linked.Reference)
    group = ground.groupby(keys)
    observations = group.agg(ground=("Reference", "size"), carriers=("documented_carrier", "sum"))
    # Each overhead session followed the ground transects. Only those documented sessions
    # can contribute a ground count of zero when the specimen file contains no entry.
    sessions = over.set_index(keys)[["overhead"]].join(observations, how="left")
    sessions[["ground", "carriers"]] = sessions[["ground", "carriers"]].fillna(0)
    means = sessions.groupby(["Site", "Treatment"]).mean().unstack("Treatment")
    out = pd.DataFrame(index=means.index)
    out["n_paired_dates"] = sessions.reset_index().groupby("Site").Date.nunique()
    for metric in ["overhead", "ground", "carriers"]:
        out[metric + "_lit"] = means[(metric, "Lit")]
        out[metric + "_dark"] = means[(metric, "Unlit")]
        out[metric + "_difference"] = out[metric + "_lit"] - out[metric + "_dark"]
    out.to_csv(OUT / "moth_activity_and_pollen_pairs.csv")
    positive = out.overhead_difference.gt(0)
    lower = out.ground_difference.lt(0)
    fewer_carriers = out.carriers_difference.lt(0)
    print("sites, nights, higher overhead, lower ground, both, all three, lower carriers",
          len(out), out.n_paired_dates.sum(), positive.sum(), lower.sum(), (positive & lower).sum(),
          (positive & lower & fewer_carriers).sum(), fewer_carriers.sum())
    print("equal-site observed means", out.mean().round(3).to_dict())
    print("positive pollen rows, linked individuals", len(pollen), len(linked))


if __name__ == "__main__":
    run(sys.argv[1])
