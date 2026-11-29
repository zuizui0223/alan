"""Reproduce compartment-level contrasts for the Dryad Xiao et al. greenhouse experiment."""
import argparse
import hashlib
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t


ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "ALAN_data.xlsx": "5ccb8e662d0f46223a47b4ad2ac7f1d4d48b3cd5a17b9eea9c71730136f80515",
    "relative_growth_rate_data.xlsx": "5b8e8c959fbbb2fe8202d427d1acc1397e397fa304c2311d18f1a3dedd99e705",
    "README.md": "9156c112dbc8b5a20c776faf119824276b16099b99d092e9b7a7442fcd15f8d1",
}
KEYS = ["ALAN", "Compartment", "Status", "species", "Nutrient"]
ARMS = ["Herb+", "Herb-"]


def extract(directory, destination):
    for name, digest in EXPECTED.items():
        assert hashlib.sha256((directory / name).read_bytes()).hexdigest() == digest, name
    pots = pd.read_excel(directory / "ALAN_data.xlsx")
    pots.columns = pots.columns.str.strip()
    pots["species"] = pots["species"].str.replace("\N{NO-BREAK SPACE}", " ", regex=False)
    pots[["ID", *KEYS, "Herbivory", "Total_biomass"]].to_csv(destination, index=False)


def compartment_effects(cells, scale):
    cells = cells.copy()
    if scale == "log_biomass":
        cells[ARMS] = np.log(cells[ARMS])
    # Equal weights for available nutrient levels within species, then for species.
    per_species = cells.groupby(KEYS[:-1])[ARMS].mean()
    per_room = per_species.groupby(KEYS[:3])[ARMS].mean()
    if scale == "log_biomass":
        per_room[ARMS] = np.exp(per_room[ARMS])
    per_room["log_response"] = np.log(per_room["Herb+"] / per_room["Herb-"])
    return per_room


def compare(per_room, subset, scale):
    effects = per_room.log_response.unstack("Status")
    effects["Native_over_invasive"] = effects["Native"] - effects["Invasive"]
    rows = []
    matches = []
    for status, values in effects.items():
        lit, dark = values.loc["ALAN"], values.loc["No-ALAN"]
        diff = lit.mean() - dark.mean()
        lower, upper = [], []
        for ids in itertools.permutations(dark.index):
            paired = lit.to_numpy() - dark.loc[list(ids)].to_numpy()
            assert np.isclose(paired.mean(), diff)
            half = t.ppf(0.975, len(paired)-1) * paired.std(ddof=1) / np.sqrt(len(paired))
            lower.append(np.exp(diff-half))
            upper.append(np.exp(diff+half))
            matches.append([subset, scale, status, "|".join(lit.index), "|".join(ids),
                            np.exp(diff), lower[-1], upper[-1]])
        rows.append([subset, scale, status, np.exp(dark.mean()), np.exp(lit.mean()),
                     np.exp(diff), min(lower), max(upper), max(lower), min(upper)])
    return rows, matches


def analyze(pots, out):
    assert len(pots) == 288 and pots.ID.is_unique and pots.species.nunique() == 12
    assert pots.Total_biomass.count() == 283 and pots.Total_biomass.dropna().gt(0).all()
    assert pots.groupby("Compartment")["ALAN"].nunique().eq(1).all()
    paired = pots.pivot(index=KEYS, columns="Herbivory", values="Total_biomass").reset_index()
    assert len(paired) == 144 and set(paired.Compartment.unique()) == {
        f"compartment_{k}" for k in range(1, 7)}
    complete = paired.groupby(["species", "Nutrient"])[ARMS].transform("count").eq(6).all(axis=1)
    paired["common_stratum"] = complete
    strata = paired.groupby(["Status", "species", "Nutrient"]).agg(
        rooms_herb_present=("Herb+", "count"), rooms_herb_absent=("Herb-", "count"),
        common_stratum=("common_stratum", "all"))
    strata.to_csv(out / "strata.csv")
    assert strata.common_stratum.sum() == 21
    results, pairings, rooms = [], [], []
    for subset, cells in [("common_strata", paired.loc[complete]),
                          ("available_within_room", paired.dropna(subset=ARMS))]:
        for scale in ["arithmetic_biomass", "log_biomass"]:
            room = compartment_effects(cells, scale)
            rows, matches = compare(room, subset, scale)
            results.extend(rows)
            pairings.extend(matches)
            rooms.append(room.reset_index().assign(subset=subset, scale=scale))
    pd.concat(rooms).to_csv(out / "compartments.csv", index=False, float_format="%.9g")
    pd.DataFrame(results, columns=["subset", "scale", "status", "dark_ratio", "lit_ratio",
                 "interaction_ratio", "outer_lower", "outer_upper", "narrowest_lower",
                 "narrowest_upper"]).to_csv(out / "interactions.csv", index=False, float_format="%.9g")
    pd.DataFrame(pairings, columns=["subset", "scale", "status", "lit_order", "dark_order",
                 "interaction_ratio", "paired_t_lower", "paired_t_upper"]).to_csv(
                     out / "pairing_sensitivity.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Unpacked Dryad version 362399")
    parser.add_argument("--output", type=Path, default=ROOT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data = ROOT / "pots.csv"
    if args.source_dir:
        data = args.output / "pots.csv"
        extract(args.source_dir, data)
    analyze(pd.read_csv(data), args.output)
