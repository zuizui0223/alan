"""Plant-level pollen addition in two field programmes outside the 2018 GloPL release.

Usage: python alan_ro_fi_multispecies_pollen_20261129.py rom.xml fin.xml arctic.csv moisture_evidence.csv.gz
XML: Europe PMC fullTextXML for PMC6302952 / PMC7771129. Arctic CSV: Dryad version 103832.
Outputs JSON. Species weights are equal. Seeds/plant and seeds/flower are separate outcomes.
"""
import csv
import gzip
import hashlib
import itertools
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from statistics import fmean


INPUT_HASHES = {
    'romania_table1': '878859e7b3312bb705cad9475880d646837f83848fa8bbee369e1206cdae134a',
    'finland_table1': '98a581a8156afd349e423e9ff9c3c8b883aa9cd1e5d360b69072e525b262ac56',
    'finland_csv': 'cd80ae6fef2ff25e6621a24d17479447537f44ecd4fa931b98400c8d15074873',
    'roster': 'f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9',
}
ALIASES = {'Silene suecica': 'Viscaria alpina', 'Trollius europaenus': 'Trollius europaeus'}


def verify(data, key):
    if hashlib.sha256(data).hexdigest() != INPUT_HASHES[key]:
        raise ValueError(f'Unexpected contents: {key}')


def table1(path, key):
    table = ET.parse(path).find('.//table-wrap')
    rows = [[' '.join(''.join(cell.itertext()).split()) for cell in row] for row in table.findall('.//tr')]
    verify(json.dumps(rows, ensure_ascii=False, separators=(',', ':')).encode(), key)
    return rows[1:]


def taxon(name, roster):
    standard = ALIASES.get(name, name).replace('‐', '-')
    matches = roster.get(standard, [])
    if len(matches) != 1:
        return {'paper_name': name, 'roster_matches': len(matches), 'group': 'unmatched'}
    m = matches[0]
    return {'paper_name': name, 'macro_name': standard, 'macro_id': m['sp'], 'roster_matches': 1,
            'group': 'candidate' if m['candidate'] == 'True' else 'reference',
            'EIV': float(m['indicator']) if m['indicator'] else None}


def contrast(rows):
    by_group = {}
    for group in ('candidate','reference'):
        subset = [r['ln_sup_div_natural'] for r in rows if r['group'] == group]
        by_group[group] = {'species': len(subset), 'mean_log_response': fmean(subset) if subset else None}
    by_group['difference'] = (by_group['candidate']['mean_log_response'] - by_group['reference']['mean_log_response']
                              if all(by_group[g]['species'] for g in ('candidate','reference')) else None)
    return by_group


def arm_summary(cell):
    match = re.fullmatch(r'([.\d]+) ± ([.\d]+) \((\d+)\)', cell)
    mean, se, count = match.groups()
    return {'mean': float(mean), 'se': float(se), 'n': int(count)}


def romania(path, roster):
    rows = []
    for c in table1(path, 'romania_table1'):
        natural, sup = arm_summary(c[3]), arm_summary(c[2])
        rows.append(dict(taxon(c[0],roster), endpoint=c[1], natural=natural, supplement=sup,
                         reported_tukey_p_sup_vs_control=float(c[7]), ln_sup_div_natural=math.log(sup['mean']/natural['mean'])))
    return {'article_doi': '10.1093/aobpla/ply068', 'source_xml': 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6302952/fullTextXML',
            'location': 'One 3.8 ha hay meadow, Ghetari, July 2017; marked flowers, inflorescences or plants.',
            'species': rows,
            'by_endpoint': {ep: contrast([r for r in rows if r['endpoint']==ep]) for ep in sorted({r['endpoint'] for r in rows})}}


def exact_difference(natural, supplement):
    """Conditional test of the sharp null, complete cases, separate whole plants."""
    values = natural + supplement
    observed = abs(fmean(supplement) - fmean(natural))
    extreme = assignments = 0
    for chosen in itertools.combinations(range(len(values)), len(supplement)):
        total = sum(values[i] for i in chosen)
        difference = total/len(supplement) - (sum(values)-total)/len(natural)
        assignments += 1
        extreme += abs(difference) >= observed - 1e-10
    return {'assignments': assignments, 'two_sided_as_extreme': extreme, 'p': extreme/assignments}


def km(a,b):
    lat1, lon1, lat2, lon2 = (math.radians(v) for v in (*a,*b))
    h = math.sin((lat2-lat1)/2)**2 + math.cos(lat1)*math.cos(lat2)*math.sin((lon2-lon1)/2)**2
    return 12742*math.asin(math.sqrt(h))


def finland(xml, path, roster):
    coords = {}
    for c in table1(xml, 'finland_table1'):
        locations = re.findall(r'N (\d+)° ([\d.]+)′ E (\d+)° ([\d.]+)′', c[-1])
        if not locations:
            raise ValueError(c[-1])
        coords[c[0].replace('‐', '-')] = [(int(a)+float(b)/60, int(x)+float(y)/60) for a,b,x,y in locations]

    verify(path.read_bytes(), 'finland_csv')
    groups = defaultdict(lambda: defaultdict(list))
    ids, missing = set(), []
    with path.open(encoding='utf8', newline='') as f:
        for row in csv.DictReader(f):
            name, identifier, arm = row['Plant species'],row['Plant ID'],row['Treatment']
            key = (name,identifier)
            if key in ids:
                raise ValueError(f'Duplicate plant: {key}')
            ids.add(key)
            if row['Total number of viable seeds'] == 'NA':
                missing.append(key)
                continue
            y = float(row['Total number of viable seeds']) / int(row['Total number of flowers'])
            if abs(y - float(row['Number of seeds per flower'])) > 0.00501:
                raise ValueError(f'Deposited ratio mismatch: {key}')
            groups[name][arm].append(y)
    rows = []
    for name, arms in sorted(groups.items()):
        means = {a: fmean(v) for a,v in arms.items()}
        rows.append(dict(taxon(name,roster), study_year=2018 if name=='Menyanthes trifoliata' else 2019,
                         coordinates=coords[name], n_plants={a:len(v) for a,v in arms.items()},
                         seeds_per_flower=means, ln_sup_div_natural=math.log(means['Supplement']/means['Natural'])))
    candidate, = [r for r in rows if r['group']=='candidate']
    candidate_sites = candidate['coordinates']
    for r in rows:
        r['nearest_candidate_km'] = min(km(a,b) for a,b in itertools.product(candidate_sites,r['coordinates']))
    same_year = [r for r in rows if r['study_year'] == candidate['study_year']]
    name = candidate['paper_name']
    natural, supplement = groups[name]['Natural'], groups[name]['Supplement']
    return {'article_doi': '10.1002/ece3.6884','source_data_doi': '10.5061/dryad.t76hdr7xk',
            'download': 'https://datadryad.org/api/v2/versions/103832/download',
            'source_xml': 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7771129/fullTextXML',
            'location': 'Sites within about 7 km radius of Kittila, Finland. Meadow, riparian, bog and forest habitats. Separate source sites and different species, not replicate individuals in one meadow.',
            'design': 'Whole plants randomized to treatment. From the integer viable seed and flower totals, compute seeds per flower per plant, then average plants equally per arm.',
            'plants': len(ids),'missing_seed_counts': missing,'species': rows,
            'by_known_year_and_source_distance': {
                str(max_km): contrast([r for r in same_year if r['nearest_candidate_km'] <= max_km]) for max_km in (0,1,10)
            }, 'including_previous_year_reference': contrast(rows),
            'candidate_plant_seeds_per_flower': {'natural': natural,'supplement': supplement},
            'candidate_complete_case_plant_permutation': exact_difference(natural, supplement),
            'sensitivity_missing_supplement_zero': {'mean_sup':sum(supplement)/(len(supplement)+1),
                    'log_response':math.log((sum(supplement)/(len(supplement)+1))/fmean(natural))}}


def run(rom,fin,arctic,macro):
    verify(macro.read_bytes(), 'roster')
    roster = defaultdict(list)
    with gzip.open(macro,'rt',encoding='utf8',newline='') as f:
        for row in csv.DictReader(f):
            roster[row['species']].append(row)
    return {'source_hashes':INPUT_HASHES, 'macro_commit':'db82976f834cc048e76e69e6f621ba11e3ef33e5',
            'name_crosswalk': {'Silene suecica': 'Viscaria alpina (https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:911449-1)',
                               'Trollius europaenus': 'Trollius europaeus (spelling in the experimental methods in the same paper)'},
            'romania':romania(rom,roster), 'finland':finland(fin,arctic,roster),
            'interpretation':'Natural and supplemental flowers were open to visits in both trials. Different field samples, with shared authors Bennett and Knight. Cohort labels were not randomized. Each contrast has only one candidate with frozen EIV missing. Neither trial manipulated ALAN.'}


if __name__ == '__main__':
    print(json.dumps(run(*map(Path, sys.argv[1:])), ensure_ascii=False, indent=2, allow_nan=False))
