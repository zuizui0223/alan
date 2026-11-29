"""Compare GloPL pollen addition responses of ALAN candidates and references.

Usage: python alan_glopl_shared_study_20261129.py GloPL.csv moisture_evidence.csv.gz wcvp.zip
Inputs: Dryad 10.5061/dryad.dt437 version 22216, ALAN db82976 roster, Kew WCVP
2026-06-04 (https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip).
Outputs deterministic JSON. Only positive means have a finite uncorrected log ratio.
"""
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile


HASHES = (
    '3ddd2b995865464402b89933196e5804daf664dd77e59c30743f2d0c535cf27d',
    'f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9',
    'd32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa',
)
ENDPOINTS = ('SPP', 'SPFL', 'SPFR', 'FS', 'SO')
NORWAY = '10.1111/j.2008.0030-1299.16561.x'
LUNDGREN = '10.1111/1365-2745.12374'
THOMPSON = 'Thompson_&_Knight submitted'
SITE = ('study', 'latitude', 'longitude')
DOIS = {NORWAY: '10.1111/j.0030-1299.2008.16561.x',
        THOMPSON: '10.1007/s00442-018-4096-4', '10.1007/s00442-009-_1346-5': '10.1007/s00442-009-1346-5'}


def unique_taxa(wcvp, wanted):
    """Keep names whose species-level WCVP records all resolve to one accepted species."""
    allowed = {'Accepted', 'Synonym', 'Heterotypic Synonym', 'Homotypic Synonym'}
    resolved = defaultdict(set)
    accepted = set()
    with ZipFile(wcvp) as z, z.open('wcvp_names.csv') as f:
        for r in csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig'), delimiter='|'):
            if r['taxon_rank'] != 'Species':
                continue
            if r['taxon_status'] == 'Accepted':
                accepted.add(r['plant_name_id'])
            if r['taxon_name'] in wanted:
                target = r['accepted_plant_name_id'] if r['taxon_status'] in allowed else None
                resolved[r['taxon_name']].add(target)
    return {name: next(iter(ids)) for name, ids in resolved.items()
            if len(ids) == 1 and ids <= accepted}


def shared_groups(rows, keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[k] for k in keys)].append(row)
    return {k: v for k, v in sorted(result.items()) if len({r['candidate'] for r in v}) == 2}


def extract(rows, roster, wcvp):
    names = defaultdict(set)
    roster_by_id = {r['sp']: r for r in roster}
    for r in roster:
        names[r['species']].add(r['sp'])
    wanted = set(names) | {r['Species_accepted_names'].replace('_', ' ') for r in rows}
    ids = unique_taxa(wcvp, wanted)
    by_taxon = defaultdict(set)
    for name, codes in names.items():
        if name in ids:
            by_taxon[ids[name]].update(codes)
    observations, ambiguous, linked, aliases = [], defaultdict(list), [], {}
    for i, r in enumerate(rows, 1):
        author = r['Species_Author'].replace('_', ' ')
        name = r['Species_accepted_names'].replace('_', ' ')
        exact = names.get(name, set())
        possible = exact | by_taxon[ids.get(name)]
        if not possible:
            continue
        original = names.get(author, set())
        if len(possible) != 1 or (original and original != possible):
            ambiguous[f'{name} | {author}'].append(i)
            continue
        code = next(iter(possible))
        m = roster_by_id[code]
        linked.append((i, code, m['candidate'] == 'True'))
        if not exact:
            aliases[name] = {'roster_name': m['species'], 'id': code, 'accepted_wcvp_id': ids[name]}
        study = r['DOI'] if r['DOI'] != 'NA' else r['Author'] + ' ' + r['Year']
        for endpoint in ENDPOINTS:
            x, y = r['Natural_X_'+endpoint], r['Sup_X_'+endpoint]
            if 'NA' in (x, y) or '' in (x, y):
                continue
            natural, hand = float(x), float(y)
            observations.append({
                'csv_record_1_based': i, 'macro_id': code, 'species': m['species'],
                'candidate': m['candidate'] == 'True', 'eiv': float(m['indicator']) if m['indicator'] else None,
                'author_species': author, 'accepted_species': name, 'direct_name': bool(exact),
                'study': study, 'latitude': float(r['Latitude']), 'longitude': float(r['Longitude']),
                'year': r['year_of_study'], 'population': r['population'], 'level': r['Level_of_Supplementation'],
                'subgroup': r['Additional_Treatment_Information'], 'metric': endpoint,
                'primary': r['PL_Effect_Size_Type1'] == endpoint and r['PL_Effect_Size_Type2'] == 'Sup',
                'natural': natural, 'supplemented': hand,
                'n_natural': r['Natural_N_'+endpoint], 'n_supplemented': r['Sup_N_'+endpoint],
                'log_ratio': math.log(hand/natural) if min(natural, hand) > 0 else None,
                'difference': hand-natural,
            })
    return observations, linked, dict(ambiguous), aliases


def nested_effect(rows, key):
    """Equalise rows within population-year, years within population, and populations."""
    populations = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r[key] is not None:
            populations[r['population']][r['year']].append(r[key])
    if not populations:
        return None
    return fmean(fmean(fmean(values) for values in years.values()) for years in populations.values())


def summarize(rows, keys, detail=False):
    groups = shared_groups(rows, keys)
    out = []
    for group, records in groups.items():
        species = defaultdict(list)
        for r in records:
            species[(r['candidate'], r['species'])].append(r)
        means = {k: nested_effect(v, 'log_ratio') for k, v in species.items()}
        c = [m for (candidate, _), m in means.items() if candidate and m is not None]
        b = [m for (candidate, _), m in means.items() if not candidate and m is not None]
        delta = fmean(c) - fmean(b) if c and b else None
        result = dict(zip(keys, group))
        result.update({
            'candidate_species': [n for (a,n) in means if a],
            'reference_species': [n for (a,n) in means if not a],
            'finite_log_species': [len(c), len(b)], 'row_endpoints':len(records),
            'candidate_minus_reference_lnRR':delta,
        })
        if detail:
            result['species_lnRR'] = {name: v for (_, name), v in means.items()}
            if len(b) > 1 and c:
                result['leave_one_reference_out'] = {
                    name: fmean(c) - fmean(v for (a, other), v in means.items()
                                           if not a and other != name and v is not None)
                    for (a,name), v in means.items() if not a and v is not None}
            if result['metric'] in ('FS', 'SO') and all(
                    0 <= r['natural'] <= 1 and 0 <= r['supplemented'] <= 1 for r in records):
                differences = {k: nested_effect(v, 'difference') for k,v in species.items()}
                result['candidate_minus_reference_absolute_proportion_change_including_zeros'] = (
                    fmean(v for (a,_),v in differences.items() if a) -
                    fmean(v for (a,_),v in differences.items() if not a))
        out.append(result)
    return out


def run(glopl, macro, wcvp):
    for path, sha in zip((glopl, macro, wcvp), HASHES):
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f'Unexpected digest: {path}')
    with glopl.open(encoding='latin1', newline='') as f:
        raw = list(csv.DictReader(f))
    with gzip.open(macro, 'rt', encoding='utf-8', newline='') as f:
        roster = list(csv.DictReader(f))
    obs, linked, ambiguous, aliases = extract(raw, roster, wcvp)
    keys = (*SITE, 'metric')
    by_year = (*SITE, 'year', 'metric')
    single_year = [r for r in obs if len(r['year']) == 4 and r['year'].isdigit()]
    keys_in_both = shared_groups(obs, keys)
    source_review = []
    for row in obs:
        r = dict(row)
        if r['study'] == LUNDGREN:
            r['year'] = '2006'
        if r['study'] == THOMPSON and r['species'] in ('Perilla frutescens','Torilis arvensis'):
            # Original Online Resource 1 distinguishes fruits per flower and
            # viable mericarps per mericarp from the focal seeds-per-ovule ratio.
            r['metric'] = {'Perilla frutescens':'fruits/flower','Torilis arvensis':'viable/all mericarps'}[r['species']]
        if len(r['year']) == 4 and r['year'].isdigit():
            source_review.append(r)
    full = summarize(obs, keys, detail=True)
    exact_period = summarize(single_year, by_year, detail=True)
    source_year = summarize(source_review, by_year, detail=True)
    # These localities are independently documented in the primary papers.
    # The Belgian coordinate represents different populations along a coast.
    # The Finnish orchid study compared the two taxa in different habitats.
    facility_studies = {NORWAY, LUNDGREN, '10.3732/ajb.0800369'}
    facility_subset = [r for r in source_review if r['study'] in facility_studies]
    # Hegland uses a broad reproductive-output definition across flowers or
    # inflorescences. Harmon-Threatt and Lundgren have the narrower FS or SO.
    narrow_subset = [r for r in facility_subset if r['study'] != NORWAY]
    countsets = {}
    for label, rows in [('all_endpoints',obs),('selected_primary_only',[r for r in obs if r['primary']]),
                        ('finite_log_only',[r for r in obs if r['log_ratio'] is not None]),
                        ('direct_name_only',[r for r in obs if r['direct_name']])]:
        countsets[label] = {}
        for flag, grp in ((True,'candidates'),(False,'references')):
            filtered = [r for r in rows if r['candidate']==flag]
            countsets[label][grp] = {'species':len({r['macro_id'] for r in filtered}),
                                     'source_rows':len({r['csv_record_1_based'] for r in filtered}),
                                     'row_endpoints':len(filtered)}
    return {
        'source_version': 'GloPL 10.5061/dryad.dt437 version 22216; WCVP 2026-06-04; ALAN db82976',
        'hashes_sha256': HASHES, 'source_DOI_crosswalk': DOIS, 'roster': {
            'candidate':sum(r['candidate']=='True' for r in roster),'reference':sum(r['candidate']=='False' for r in roster)},
        'source_rows':len(raw),'source_rows_name_matched_any_arm':len(linked),
        'unique_species_linked_any_arm':len({c for _,c,_ in linked}),
        'taxonomy':{'rule':'Exact GloPL accepted name or unambiguous WCVP species ID. Withhold sources mapping to multiple macro IDs, or where the author name maps to a conflicting macro ID. No genus-level or author-name-only rescue.',
                    'resolved_aliases':aliases,'withheld_records':ambiguous},
        'coverage':countsets,
        'distinct_papers_both_groups_any_metric':sorted(k[0] for k in shared_groups(obs, ('study',))),
        'study_coordinates_both_groups_any_metric':[list(k) for k in shared_groups(obs,SITE)],
        'shared_study_coordinate_endpoint_any_time':full,
        'shared_study_coordinate_endpoint_single_year_as_deposited':exact_period,
        'shared_study_coordinate_endpoint_primary_single_year_as_deposited':
            summarize([r for r in single_year if r['primary']], by_year),
        'hegland_2004_published_flower_application_only':
            summarize([r for r in facility_subset if r['study'] == NORWAY and r['year'] == '2004'
                       and r['species'] != 'Pimpinella saxifraga'], by_year, detail=True),
        'hegland_2004_matched_treated_and_collected_unit':
            summarize([r for r in facility_subset if r['study'] == NORWAY and r['year'] == '2004'
                       and r['species'] in ('Hypericum maculatum', 'Clinopodium vulgare')], by_year),
        'source_evidence': {
            NORWAY: '2004 at Rudsviki; 2003 comparisons separately. Original definition includes viable seeds or fruits per flower or inflorescence, and Pimpinella treatment used whole umbels. Source: published Table 1 (flower vs inflorescence) and Table 2; 10.1111/j.0030-1299.2008.16561.x.',
            LUNDGREN: 'Both focal Asteraceae supplemented in 2006 at Ryghsetra; deposited 2006-2008 also includes other measurements. Source: article 10.1111/1365-2745.12374.',
            '10.3732/ajb.0800369': 'Tyson Research Center. In 2008 the candidate C. arvensis and reference C. sepium are a congeneric species pair in the original design. Barbarea in the same facility and year supplies a separate secondary fruit-set measure, outside that pair. Control C. sepium had only three sample units.',
            '10.1093/aob/mcr032': 'Different species-specific populations in Belgian coastal dunes in 2009; same deposited coordinates lack plot-level verification.',
            '10.1034/j.1600-0706.2000.890217.x': 'Dactylorhiza from the Katajaneva mire and Platanthera from mixed forest (Mattila 2000 thesis). Exclude from comparisons at the same site despite equal deposited coordinates.',
            THOMPSON: 'Same Tyson facility as Harmon-Threatt and coauthor Knight. Online Resource 1 and species accounts in 10.1007/s00442-018-4096-4 distinguish Carduus seeds per ovule, Perilla fruits per flower and Torilis viable mericarps per mericarp. The shared SO labels are withheld in the source-reviewed set.',
        },
        'documented_field_facility_known_year_broad_output':summarize(facility_subset,by_year,detail=True),
        'documented_field_facility_known_year_unambiguous_FS_or_SO':summarize(narrow_subset,by_year),
        'documented_field_facility_known_year_unambiguous_primary_FS_or_SO':
            summarize([r for r in narrow_subset if r['primary']],by_year),
        'shared_study_coordinate_endpoint_single_year_source_review':source_year,
        'shared_study_coordinate_endpoint_primary_single_year_source_review':
            summarize([r for r in source_review if r['primary']],by_year),
        'shared_study_coordinate_endpoint_exact_species_names_single_year_source_review':
            summarize([r for r in source_review if r['direct_name']],by_year),
        'zero_rows_excluded_from_log':[{'record':r['csv_record_1_based'],'name':r['species'],'metric':r['metric'],
                                         'natural':r['natural'],'supplemented':r['supplemented']}
                                        for r in obs if r['log_ratio'] is None],
        'shared_endpoint_source_rows':[r for r in obs if tuple(r[k] for k in keys) in keys_in_both],
        'scope':'Same deposited coordinates need original-paper locality verification. Each row is one comparable endpoint. Species carry equal weight. Sources, endpoints and shared authors need not be independent. No synthetic mean across endpoints, inverse-variance inference, ALAN manipulation or assumed year for undated records.',
    }


if __name__ == '__main__':
    print(json.dumps(run(*map(Path,sys.argv[1:])), indent=2, ensure_ascii=False, allow_nan=False))
