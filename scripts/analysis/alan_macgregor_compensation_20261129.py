"""Trace the focal UK Silene pollen-transport evidence to matched field margins.

Usage: python alan_macgregor_compensation_20261129.py EIDC.zip moisture_evidence.csv.gz
The EIDC publisher serves the zip at https://data-package.ceh.ac.uk/data/31cc5cec-d33b-4dd6-a932-061ff947e708.zip.
The ALAN roster is results/all_species_forest/decline_traits/moisture_evidence.csv.gz at db82976.
Use standard Python. Output is deterministic JSON on stdout.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile


HASHES = {
    'F1_sites.csv': '0584befa8a5068be620ba977f179d55238222ddecab492076ff8864d2238c6e6',
    'F2_moths.csv': '6a460e3314a51a609523553b04248416aa4494afe411f70d63ab702991cadc11',
    'F4_pollen.csv': 'e205e9d7320ec12e97e4d8bcbd1e31ed03fbde92d03dcf4688f520e595b9735b',
}
ROSTER_HASH = 'f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9'
LIT, DARK = 'Lit', 'Unlit'
SILENE = 'Silene spp.'
METRICS = ('captured_moths', 'any_carrier', 'all_grains', 'silene_carrier', 'silene_grains')
MORPHOSPECIES = ('Buddleja davidii', 'Hedera helix', 'Jacobaea vulgaris', 'Lonicera periclymenum')


def checked(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Input does not match verified source ({digest})')
    return data


def rates(totals):
    return {m: totals[m] / totals['captured_moths'] for m in ('silene_carrier', 'any_carrier')}


def paired_contrast(site_values):
    """Average dates first, then give each physical margin pair equal weight."""
    effects = [a - b for a, b in site_values]
    positive = sum(d > 0 for d in effects)
    negative = sum(d < 0 for d in effects)
    informative = positive + negative
    tail = sum(math.comb(informative, k) for k in range(min(positive, negative) + 1))
    without_one = [fmean(effects[:i] + effects[i + 1:]) for i in range(len(effects))]
    return {
        'lit_mean': fmean(a for a, _ in site_values),
        'unlit_mean': fmean(b for _, b in site_values),
        'difference': fmean(effects),
        'leave_one_site_out_min_max': [min(without_one), max(without_one)],
        'positive_negative_tied_pairs': [positive, negative, len(effects) - informative],
        'two_sided_sign_p_excluding_ties': min(1.0, 2 * tail / (2 ** informative)),
    }


def method_results(cells, captures, pollen_by_moth, method):
    by_visit = defaultdict(dict)
    for (sample_method, site, date, treatment), counts in cells.items():
        if sample_method == method:
            by_visit[site, date][treatment] = counts
    by_site = defaultdict(list)
    unmatched = []
    for (site, date), arms in sorted(by_visit.items()):
        if len(arms) == 2:
            by_site[site].append(arms)
        else:
            unmatched.append({'site': site, 'date': date, 'only_arm_with_captures': next(iter(arms))})
    # Session eligibility is based only on presence of moth captures in both arms.
    # Avoid inferring effort from absence of positive pollen rows or imputing failed trap nights as zeros.
    balanced = {arm: sum((v[arm] for visits in by_site.values() for v in visits), Counter())
                for arm in (LIT, DARK)}
    pooled = {arm: sum((a[arm] for a in by_visit.values() if arm in a), Counter()) for arm in (LIT, DARK)}
    effects = {}
    for metric in METRICS:
        site_values = [(fmean(v[LIT][metric] for v in visits), fmean(v[DARK][metric] for v in visits))
                       for visits in by_site.values()]
        effects[metric + '_per_session'] = paired_contrast(site_values)
    for numerator in ('silene_carrier', 'any_carrier'):
        # Each successful site-date-arm is weighted equally within a site pair.
        site_values = [(fmean(v[LIT][numerator] / v[LIT]['captured_moths'] for v in visits),
                        fmean(v[DARK][numerator] / v[DARK]['captured_moths'] for v in visits))
                       for visits in by_site.values()]
        effects[numerator + '_per_captured_moth'] = paired_contrast(site_values)
    zero_assumed_sites = defaultdict(list)
    for (site, _), arms in by_visit.items():
        zero_assumed_sites[site].append(arms)
    zero_assumed_differences = {
        metric: fmean(fmean(v.get(LIT, Counter())[metric] - v.get(DARK, Counter())[metric] for v in visits)
                      for visits in zero_assumed_sites.values())
        for metric in METRICS
    }
    matched_pollen = []
    for moth, counts in pollen_by_moth.items():
        cap = captures[moth]
        if cap['Method'] == method and len(by_visit[int(cap['Site']), cap['Date']]) == 2 and counts[SILENE]:
            matched_pollen.append((counts[SILENE], moth, cap['Treatment'], int(cap['Site']), cap['Date']))
    largest, ref, arm, site, date = max(matched_pollen)
    without_largest = {a: balanced[a]['silene_grains'] - (largest if arm == a else 0) for a in (LIT, DARK)}
    return {
        'sessions_with_at_least_one_capture_in_either_arm': len(by_visit),
        'sessions_with_at_least_one_capture_in_both_arms': sum(map(len, by_site.values())),
        'physical_pairs_with_both_arm_support': len(by_site),
        'single_arm_capture_sessions': unmatched,
        'sensitivity_missing_arm_as_zero_pair_equal_difference_per_session': zero_assumed_differences,
        'all_capture_rows_totals': pooled,
        'both_arm_capture_sessions_totals': balanced,
        'both_arm_pooled_carriers_per_captured_moth': {arm: rates(counts) for arm, counts in balanced.items()},
        'both_arm_pair_equal_results': effects,
        'largest_silene_load': {'grains': largest, 'moth_reference': ref, 'treatment': arm,
                                'site': site, 'date': date, 'moth_species': captures[ref]['BinomialName']},
        'both_arm_silene_grains_after_omitting_largest_load': without_largest,
        'site_audit': [{'site': site, 'dates': len(visits),
                        'silene_carriers_lit_unlit': [sum(v[a]['silene_carrier'] for v in visits) for a in (LIT, DARK)],
                        'silene_grains_lit_unlit': [sum(v[a]['silene_grains'] for v in visits) for a in (LIT, DARK)]}
                       for site, visits in sorted(by_site.items())],
    }


def build(datafile, roster_file):
    tables = {}
    with ZipFile(datafile) as z:
        for filename, sha in HASHES.items():
            data = checked(z.read('data/' + filename), sha)
            tables[filename] = list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
    roster_data = gzip.decompress(checked(Path(roster_file).read_bytes(), ROSTER_HASH))
    roster = list(csv.DictReader(io.StringIO(roster_data.decode('utf-8'))))
    captures = {row['Reference']: row for row in tables['F2_moths.csv']}
    assert len(captures) == len(tables['F2_moths.csv'])
    sites = {int(r['Site_Number']) for r in tables['F1_sites.csv'] if r['Site_Number']}
    pollen = tables['F4_pollen.csv']
    morphotypes = list(pollen[0])[2:]
    ids = Counter(r['MothReference'] for r in pollen)
    unlinked = []
    pollen_by_moth = defaultdict(Counter)
    for row in pollen:
        ref = row['MothReference']
        counts = {k: int(row[k]) for k in morphotypes if row[k]}
        if ref not in captures:
            unlinked.append({'id': ref, 'moth_species': row['BinomialName'], 'grains': counts})
            continue
        assert captures[ref]['BinomialName'] == row['BinomialName']
        pollen_by_moth[ref].update(counts)
    cells = defaultdict(Counter)
    for ref, m in captures.items():
        pl = pollen_by_moth.get(ref, {})
        site = int(m['Site'])
        assert site in sites and m['Treatment'] in (LIT, DARK)
        cells[m['Method'], site, m['Date'], m['Treatment']].update({
            'captured_moths': 1, 'any_carrier': int(bool(pl)), 'all_grains': sum(pl.values()),
            'silene_carrier': int(pl.get(SILENE, 0) > 0), 'silene_grains': pl.get(SILENE, 0),
        })
    silene = [r for r in roster if r['species'].split()[0] == 'Silene']
    roster_matches = {r['species']: {'key': r['sp'], 'candidate': r['candidate'] == 'True',
                                     'indicator': float(r['indicator']) if r['indicator'] else None}
                      for r in roster if r['species'] in MORPHOSPECIES + ('Silene latifolia',)}
    return {
        'sources': {'data_doi': '10.5285/31cc5cec-d33b-4dd6-a932-061ff947e708', 'study_doi': '10.1111/gcb.13371',
                    'subsequent_other_site_seed_study_doi': '10.1002/ecs2.2550', 'csv_sha256': HASHES,
                    'moisture_roster_sha256': ROSTER_HASH},
        'interpretation': '2014 Oxfordshire observational matched-pair samples. All contrasts are lit minus unlit. '
                          'Both-arm-capture sensitivity conditions on detecting at least one moth in each arm. '
                          'The sign test describes paired directions under sign symmetry and is not a randomized lighting test. '
                          'Published Methods report 46 paired sessions per method. Individual capture data need not identify '
                          'all zero-capture dates or failed traps. Sensitivity assumes a zero catch on the unrecorded side of '
                          'a date with a capture on its opposite side. Carriers per captured moth include nonfeeding moths. '
                          'Morphotypes on proboscides measure transport, not confirmed species-specific deposition or fertilisation. '
                          'The separate 2015 Yorkshire experiment used potted S. latifolia; days, fields, plants and moths do not link.',
        'source_counts': {'physical_site_pairs': len(sites), 'captured_moths': len(captures),
                          'morphotypes': len(morphotypes), 'pollen_rows': len(pollen),
                          'unique_pollen_ids': len(ids), 'unique_matched_carriers': len(pollen_by_moth),
                          'paper_reported_carriers': 363, 'duplicates_merged': [k for k, v in ids.items() if v > 1],
                          'unlinked_rows_excluded': unlinked},
        'macro': {'species_level_morphotypes': list(MORPHOSPECIES), 'matched_species': roster_matches,
                  'silene_genus_roster_size': len(silene),
                  'silene_genus_candidate_names': [r['species'] for r in silene if r['candidate'] == 'True'],
                  'silene_pollen_label': SILENE},
        'methods': {method: method_results(cells, captures, pollen_by_moth, method) for method in ('Transect', 'Trap')},
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('eidc_zip')
    parser.add_argument('macro_roster_gz')
    args = parser.parse_args()
    print(json.dumps(build(args.eidc_zip, args.macro_roster_gz), indent=2, ensure_ascii=False, allow_nan=False))
