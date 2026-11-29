"""Rebuild the wet-species pollen addition audit from the 2018 Dryad release.

python alan_glopl_wet_supplement_20261129.py GloPL.csv moisture_evidence.csv.gz species.csv
Prints JSON. Download GloPL.csv from Dryad version 22216 (10.5061/dryad.dt437).
The two ALAN rosters are from db82976. Only the wet species are targeted.
"""
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from statistics import fmean, median


HASHES = (
    '3ddd2b995865464402b89933196e5804daf664dd77e59c30743f2d0c535cf27d',
    'f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9',
    'acf851b087e81b0897437db187a34437ed9ffe9ad75d220b7e1e3ea239f390ae',
)
ALIASES = {'Saxifraga stellaris': 'Micranthes stellaris', 'Mimulus guttatus': 'Erythranthe guttata'}
METRICS = ('SPP', 'SPFL', 'SPFR', 'FS', 'SO')


def distance_km(a, b):
    lat1, lon1, lat2, lon2 = map(math.radians, (*a, *b))
    h = math.sin((lat1-lat2)/2)**2 + math.cos(lat1)*math.cos(lat2)*math.sin((lon1-lon2)/2)**2
    return 12742 * math.asin(min(1, math.sqrt(h)))


def field_comparisons(rows):
    """Compare deposited coordinates, including nonprimary paired outcomes when available."""
    pairs = []
    for a, b in product((r for r in rows if r['candidate']), (r for r in rows if not r['candidate'])):
        shared = sorted(set(a['paired_sup_endpoints']).intersection(b['paired_sup_endpoints']))
        pairs.append({
            'km': distance_km(a['coordinates'], b['coordinates']), 'same_endpoint': bool(shared),
            'same_publication': a['study'] == b['study'], 'shared_endpoints': shared,
            'candidate_csv_record': a['csv_record'], 'reference_csv_record': b['csv_record'],
            'candidate': a['name'], 'reference': b['name'],
        })
    nearest = min(pairs, key=lambda p: p['km'])
    same_metric = min((p for p in pairs if p['same_endpoint']), key=lambda p: p['km'])
    return {
        'minimum_distance_any_endpoint': nearest, 'minimum_distance_shared_endpoint': same_metric,
        'same_publication_pairs': sum(p['same_publication'] for p in pairs),
        'reference_species_at_distance': {
            str(d): {
                'any_endpoint': sorted({p['reference'] for p in pairs if p['km'] <= d}),
                'shared_endpoint': sorted({p['reference'] for p in pairs if p['km'] <= d and p['same_endpoint']}),
            } for d in (1, 10, 100)
        },
    }


def run(source, macro_path, wet_path):
    for path, expected in zip((source, macro_path, wet_path), HASHES):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Unexpected file digest: {path}')
    with source.open(encoding='latin1', newline='') as f:
        raw = list(csv.DictReader(f))
    with gzip.open(macro_path, 'rt', encoding='utf8', newline='') as f:
        macro = {r['sp']: r for r in csv.DictReader(f)}
    with wet_path.open(encoding='utf8', newline='') as f:
        wet = list(csv.DictReader(f))
    labels = defaultdict(set)
    global_name_counts = Counter(r['species'] for r in macro.values())
    for r in wet:
        m = macro[r['sp']]
        if float(r['indicator']) <= 7 or any(r[k] != m[k] for k in ('species','indicator','candidate')):
            raise ValueError(f'Wet roster disagreement for {r["sp"]}')
        if global_name_counts[r['species']] == 1:
            for name in (r['species'], r['accepted']):
                labels[name].add(r['sp'])
    matched = []
    errors = []
    for record_no, r in enumerate(raw, 1):
        original = r['Species_accepted_names'].replace('_', ' ')
        ids = labels[ALIASES.get(original, original)]
        if len(ids) != 1:
            continue
        code = next(iter(ids))
        m = macro[code]
        metric, arm = r['PL_Effect_Size_Type1'], r['PL_Effect_Size_Type2']
        natural, hand = float(r[f'Natural_X_{metric}']), float(r[f'{arm}_X_{metric}'])
        if r['Constant_added'] != 'FALSE' or min(hand, natural) <= 0:
            raise ValueError(f'Uncorrected log ratio unavailable for wet record {record_no}')
        lnrr = math.log(hand / natural)
        errors.append(abs(lnrr - float(r['PL_Effect_Size'])))
        paired = [k for k in METRICS if r[f'Natural_X_{k}'] not in ('NA', '') and r[f'Sup_X_{k}'] not in ('NA','')]
        raw_arms = {k: {'natural': float(r[f'Natural_X_{k}']), 'supplemented': float(r[f'Sup_X_{k}'])}
                    for k in paired}
        study = r['DOI'] if r['DOI'] != 'NA' else r['Author'] + ' ' + r['Year']
        matched.append({
            'csv_record': record_no, 'id': code, 'name': m['species'], 'candidate': m['candidate'] == 'True',
            'source_accepted': original, 'source_author_name': r['Species_Author'].replace('_', ' '),
            'study': study, 'author': r['Author'], 'publication_year': r['Year'],
            'population': r['population'], 'study_year': r['year_of_study'],
            'coordinates': [float(r['Latitude']), float(r['Longitude'])],
            'group': r['Additional_Treatment_Information'], 'level_as_deposited': r['Level_of_Supplementation'],
            'endpoint': metric, 'arm': arm, 'natural': natural, 'hand': hand, 'lnRR': lnrr,
            'paired_sup_endpoints': raw_arms,
        })
    if max(errors) > 1e-8:
        raise ValueError('Published ratios do not reproduce')
    by_species = defaultdict(list)
    for r in matched:
        by_species[r['id']].append(r)
    old = {r['sp']: float(r['pollen_limitation']) for r in wet if r['pollen_limitation']}
    if set(by_species) != set(old):
        raise ValueError('Covered species differ from frozen trait column')
    details = []
    focal_records = []
    for code, records in sorted(by_species.items()):
        midpoint = median(r['lnRR'] for r in records)
        if abs(midpoint - old[code]) > 1e-8:
            raise ValueError(f'Published trait differs for {code}')
        m = macro[code]
        details.append({'id': code, 'species': m['species'], 'candidate': m['candidate'] == 'True',
                        'published_median': old[code], 'reconstructed_median': midpoint,
                        'source_accepted': sorted({r['source_accepted'] for r in records}),
                        'source_author_names': sorted({r['source_author_name'] for r in records}),
                        'study_ids': sorted({r['study'] for r in records}),
                        'arm_counts': dict(Counter(r['arm'] for r in records))})
        if m['species'] in ('Phragmites australis', 'Lythrum salicaria', 'Vaccinium microcarpum'):
            focal_records.extend(records)
    strict = [r for r in matched if r['paired_sup_endpoints']]
    alternate = [r for r in strict if r['arm'] != 'Sup']
    by_study = defaultdict(list)
    for r in strict:
        if r['candidate']:
            by_study[r['study']].append(r)
    summaries = []
    for study, records in sorted(by_study.items()):
        if len({(r['name'], r['endpoint']) for r in records}) != 1:
            raise ValueError(f'Cannot combine species or primary endpoints within {study}')
        pop_year = defaultdict(list)
        for r in records:
            pop_year[(r['population'], r['study_year'])].append(r['lnRR'])
        mean = fmean(fmean(values) for values in pop_year.values())
        summaries.append({'study': study, 'author': records[0]['author'], 'endpoint': records[0]['endpoint'],
                          'records': len(records), 'positive_records': sum(r['lnRR'] > 0 for r in records),
                          'represented_population_years': len(pop_year), 'pop_year_equal_mean_lnRR': mean,
                          'geometric_ratio': math.exp(mean)})
    macro_groups = defaultdict(list)
    for code, records in by_species.items():
        r = macro[code]
        key = tuple(r[k] for k in ('site_region','island_band','site_band'))
        macro_groups[key].append(code)
    shared = []
    for key, codes in macro_groups.items():
        c = [code for code in codes if macro[code]['candidate'] == 'True']
        s = sorted(set(codes)-set(c))
        if c and s:
            shared.append({'stratum': key, 'candidates': c, 'references': s,
                           'candidate_minus_reference_old_medians': fmean(old[k] for k in c)-fmean(old[k] for k in s)})
    return {
        'source_doi': '10.5061/dryad.dt437', 'dryad_version': 22216, 'inputs_sha256': HASHES,
        'rosters_commit': 'db82976f834cc048e76e69e6f621ba11e3ef33e5',
        'wet_denominators': dict(Counter('candidate' if r['candidate']=='True' else 'reference' for r in wet)),
        'all_source_records': len(raw), 'aliases': ALIASES, 'all_wet_records': len(matched),
        'wet_primary_arms': dict(Counter(r['arm'] for r in matched)), 'species': details,
        'max_wet_published_log_ratio_error': max(errors), 'wet_strict_groups': {
            k: {'records': len(rs), 'names': sorted({r['name'] for r in rs})}
            for k, rs in [('candidate', [r for r in strict if r['candidate']]),
                          ('reference', [r for r in strict if not r['candidate']])]},
        'supplementation_available_only_at_secondary_endpoint': alternate,
        'old_recording_strata_in_wet_trait': shared,
        'supplementation_source_geography': field_comparisons(strict),
        'focal_study_summaries': summaries, 'focal_and_previous_comparator_records': focal_records,
    }


if __name__ == '__main__':
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, ensure_ascii=False, allow_nan=False))
