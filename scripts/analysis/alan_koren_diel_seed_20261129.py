"""Verify Koren (2024), The response of Silene palaestina to light pollution.

Run with a downloaded primary thesis PDF as its sole argument; with no argument,
download the public PDF from the university repository.
Requires Poppler's pdftotext and pdfimages, and Pillow. Prints the compact JSON.
"""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from PIL import Image

MANIFEST = "https://tau.alma.exlibrisgroup.com/view/iiif/presentation/972TAU_INST/12454464560004146/manifest"
PDF_URL = "https://tau.alma.exlibrisgroup.com/view/delivery/972TAU_INST/12454464560004146/13454464550004146"
PDF_HASH = "242ae1fd2f577514c0b0220274b057a0d4e888f90a68456525b4402a6754dd88"


def source_pdf(directory):
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    with urlopen(PDF_URL, timeout=60) as response:
        pdf = directory / "koren.pdf"
        pdf.write_bytes(response.read())
    return pdf


def fixed_effects(page, label, names, columns):
    # Match the author's row by its label and read the printed df and statistics.
    numbers = r"\s+(\d+(?:\.\d+)?)"
    match = re.search(r"^\s*" + re.escape(label) + numbers * (1 + len(names) * 2)
                      + r"\s*$", page, flags=re.MULTILINE)
    if match is None:
        raise ValueError("Author's model table row not found: " + label)
    df, *values = match.groups()
    return {name: dict(zip(("numerator_df_as_printed", *columns),
                           (int(df), float(values[2*i]), float(values[2*i+1]))))
            for i, name in enumerate(names)}


def figure8(pdf, directory):
    # Use embedded Figure 8 (physical/printed p. 22), independently of PDF scale.
    subprocess.run(["pdfimages", "-f", "22", "-l", "22", "-j", str(pdf),
                    str(directory / "fig")], check=True)
    with Image.open(directory / "fig-000.jpg") as image:
        if image.size != (1771, 1362):
            raise ValueError("Unexpected figure dimensions")
        result = {}
        # Tick coordinates read from the original labelled axes; x cuts cross the
        # interiors of the blue/yellow rectangles, away from their error whiskers.
        for name, xs, zero, high, tick, decimals in [
                ("total_seed_mass_g", (250, 625), 1241, 750, 1.5, 2),
                ("estimated_seed_number", (1140, 1500), 1230, 742, 15000, -2)]:
            tops = []
            for x in xs:
                for y in range(700, zero):
                    r, g, b = image.getpixel((x, y))
                    if (b > r + 45 and b > g + 35) or (r > b + 70 and g > b + 60):
                        tops.append(y)
                        break
            if len(tops) != 2:
                raise ValueError("Could not locate both bars")
            heights = [zero - y for y in tops]
            means = [round(h * tick / (zero - high), decimals) for h in heights]
            result[name] = {"control_approx": means[0], "alan_approx": means[1],
                            "lit_over_control_approx": round(heights[1] / heights[0], 2),
                            "bar_top_y_pixels_control_lit": tops}
        return result


def audit(pdf, directory):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_HASH:
        raise ValueError("PDF differs from the checked primary source")
    text = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"]).decode()
    pages = [""] + [p.strip() for p in text.split("\f") if p.strip()]
    if len(pages) != 38:
        raise ValueError("Expected printed pages 1–37")
    for page, phrases in {
        15: ["14 different stations", "4000K", "300 LUX"],
        16: ["56 plants in total", "March 1 to May 23, 2022"],
        17: ["Each plant that was", "both bagged and un-bagged flowers"],
        18: ["14 to 37 seeds per plant", "dividing the total seed biomass"],
        19: ["56[plants] x 20[observations] = 1120", "336 were morning, 336 were afternoon,",
             "448 were night observations", "10 min", "block ID as a random factor"],
        23: ["only 29 (2.6%)", "visitations is 65", "nine were in the ALAN treatment group and 34",
             "only 17 visitations were recorded, 13 in the ALAN", "nine in the control",
             "three visitations were recorded", "and two in the control"]}.items():
        for phrase in phrases:
            if phrase not in " ".join(pages[page].split()):
                raise ValueError(f"Could not verify page {page}: {phrase}")

    seed = fixed_effects(pages[22], "Light",
                         ["shoot_dry_mass", "individual_seed_mass", "total_seed_mass",
                          "estimated_seed_number"], ["F", "p"])
    visits = {}
    for label, key in [("Light (L)", "light"), ("Observation Type (OT)", "period"),
                       ("L x OT", "light_by_period")]:
        visits.update(fixed_effects(pages[23], label, [key], ["Wald_chi_squared", "p"]))
    nectar = {}
    for label, key in [("Light (L)", "light"), ("LxB", "light_by_bagging")]:
        nectar[key] = fixed_effects(pages[21], label, ["sugar_concentration", "volume"],
                                    ["F", "p"])

    return {"source": {"author": "Boaz Koren", "year": 2024, "type": "MSc thesis",
                       "title": "The response of Silene palaestina to light pollution",
                       "library_bibliographic_id": "9933732718704146",
                       "iiif_manifest": MANIFEST, "pdf_sha256": PDF_HASH,
                       "direct_pdf": PDF_URL,
                       "conference_same_programme": "Lofchick, Koren, Sapir & Gruntman 2023, Israel Entomological Society abstract, printed p. 58 (PDF p. 62)"},
            "design_pp14_19": {"taxon": "Silene palaestina", "site": "Tel Aviv University Botanical Garden rooftop",
                                "sites": 1, "field_dates": ["2022-03-01", "2022-05-23"],
                                "paired_station_blocks": 7, "stations_per_arm": 7,
                                "pots_per_station": 4, "total_plants": 56,
                                "treatment": "4000 K white LED, about 300 lx, 1 m high; background rooftop <1 lx",
                                "within_pair_random_assignment": "not described",
                                "access_for_reproductive_outcome": "Whole-plant seed harvest. Bagged/open flowers were used for nectar only; reproductive output was not partitioned by diel access."},
            "visitation_pp19_23": {"plant_windows_minutes": 10, "observation_dates": "12 days, 14–27 April 2022",
                                   "windows_by_period": {"morning":336,"afternoon":336,"night":448},
                                   "plant_windows":1120, "windows_with_any_visit":29,
                                   "fraction_active": round(29/1120, 4), "reported_total_visits":65,
                                   "visits_as_printed_control_alan": {"morning":[34,9],"afternoon":[9,13],"night":[2,3]},
                                   "afternoon_period_total_as_printed":17,
                                   "afternoon_arm_sum_as_printed": 9+13,
                                   "pooled_daylight_arm_counts": None,
                                   "qualification": "Afternoon arm counts conflict with period total. Night observations cover early evening (about 20:00–21:30). ZIP fixed effects are reported without plot/block/repeated-plant terms.",
                                   "author_ZIP_table4": visits},
            "reproduction_pp18_22": {"author_table3":seed, "fig8_approximate_bar_means":figure8(pdf,directory),
                                     "number_method":"Per plant, divide total seed dry mass by mean mass of 14–37 sampled seeds. The count estimate and total seed mass share a measurement.",
                                     "seed_quality_and_recruitment": "Viability, germination and recruitment not measured."},
            "nectar_pp17_21": {"volume_plants_alan_control":[17,21], "sugar_plants_alan_control":[8,15],
                               "measurements": "11:00–12:00, bagged and open flowers; lower bagged volume and higher open volume under light in Fig. 7b.",
                               "author_table2":nectar}}


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        directory = Path(work)
        print(json.dumps(audit(source_pdf(directory), directory), ensure_ascii=False, indent=2))
