"""Site-weighted, light/dark contrasts for local insects and conditional feeding buzzes."""
import argparse
import hashlib
import json
import re
import tempfile
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from scipy.stats import binomtest, t

HERE = Path(__file__).resolve().parent
FILES = {
    # Figshare file IDs; hashes are author-repository checksums.
    'S1.docx': (11851451, '5d3533d45ce09f90daeb0ad7e07c92db'),
    'S2.docx': (11851460, 'c2dbab61b5530ad1d4e7605e8a1fbceb'),
    'S3.docx': (11851457, '9ca510af0a8602909ba3fe7b694facbf'),
    'S4.docx': (11851454, '66afb83745fa2778febeb3284b1a1421'),
    'robert.xlsx': (42689083, '8fd2cee16876f8fba6260aa91ea636dc'),
}
LEVELS = [0, 25, 50, 100]
CAMERA_SITES = [1, 6, 9, 11, 14, 18, 21]
ROWSE_CSV = HERE / 'rowse_site_arms.csv'
ROBERT_CSV = HERE / 'robert_site_arms.csv'


def check_source(path):
    file_id, expected = FILES[path.name]
    digest = hashlib.md5(path.read_bytes()).hexdigest()
    if digest != expected:
        raise ValueError(f'Unexpected bytes for {path.name}, Figshare file {file_id}: {digest}')


def download(path):
    file_id, _ = FILES[path.name]
    # A cached repository redirect occasionally points to an expired signed URL.
    urls = [f'https://ndownloader.figshare.com/files/{file_id}',
            f'https://api.figshare.com/v2/file/download/{file_id}',
            f'https://ndownloader.figshare.com/files/{file_id}?refresh={time.time_ns()}']
    for url in urls:
        try:
            with urlopen(url, timeout=25) as response:
                path.write_bytes(response.read())
            check_source(path)
            return
        except (URLError, TimeoutError) as error:
            last_error = error
    raise RuntimeError(f'Could not retrieve Figshare file {file_id} ({path.name})') from last_error


def word_table(path):
    check_source(path)
    ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with zipfile.ZipFile(path) as archive:
        xml = ElementTree.fromstring(archive.read('word/document.xml'))
    rows = [[''.join(cell.itertext()) for cell in row.findall('w:tc', ns)]
            for row in xml.findall('.//w:tr', ns)]
    assert [int(re.search(r'(\d+)%', cell).group(1)) for cell in rows[0][1:]] == LEVELS
    # S3 gives "mean (SD)"; extract the mean, preserving the published rounding.
    values = {int(row[0].removesuffix('*')): [float(cell.split(' (')[0]) for cell in row[1:]] for row in rows[1:]}
    assert len(values) == len(rows)-1
    return values


def extract_sources(directory):
    pip, myo, insects, buzz = [word_table(directory / f'S{i}.docx') for i in range(1, 5)]
    assert sorted(insects) == CAMERA_SITES and set(pip) == set(myo) == set(buzz) == set(range(1, 22))
    rows = []
    for site in sorted(buzz):
        for i, pct in enumerate(LEVELS):
            rows.append((site, pct, 1 if site >= 19 else 2, 1 if site in insects else 0,
                         pip[site][i], myo[site][i], insects[site][i] if site in insects else None, buzz[site][i]))
    field = pd.DataFrame(rows, columns=['site', 'arm', 'bat_nights', 'camera_nights', 'pip_passes', 'myotis_passes',
                                        'insects', 'buzz_probability'])
    workbook = directory / 'robert.xlsx'
    check_source(workbook)
    ins = pd.read_excel(workbook, sheet_name='Insects_Order').dropna(subset=['Site']).rename(columns={'Time': 'phase'})
    bats = pd.read_excel(workbook, sheet_name='Bat activity_Species').rename(columns={'Time period': 'phase'})
    keys = ['Survey_Date', 'Site', 'Treatment', 'phase']
    merged = ins[keys + ['Abundance']].merge(bats[keys + ['Feeding buzzes', 'Activity (No. passes)']],
                                              on=keys, validate='one_to_one')
    assert len(ins) == len(bats) == len(merged) == 96
    during = merged.loc[merged.phase == 'During']
    assert len(during) == 48
    forest = during.groupby(['Site', 'Treatment'], as_index=False).agg(
        nights=('Survey_Date', 'count'), insects=('Abundance', 'mean'),
        identified_passes=('Activity (No. passes)', 'sum'), buzz_passes=('Feeding buzzes', 'sum'))
    forest = forest.rename(columns={'Site': 'site', 'Treatment': 'arm'})
    assert (forest.nights==3).all() and (forest.identified_passes>0).all() and len(forest)==16
    forest['buzz_probability'] = forest.buzz_passes / forest.identified_passes
    return field, forest


def small_sample_ci(log_estimate, scores):
    n = len(scores)
    se = float(scores.std(ddof=1) / np.sqrt(n))
    margin = t.ppf(.975, n-1)*se
    return {'se_log': se, 'nominal_delta_t95': [float(np.exp(log_estimate-margin)), float(np.exp(log_estimate+margin))]}


def site_contrast(data, menu, control):
    fields = ['insects', 'buzz_probability']
    if 'pip_passes_per_night' in data:
        fields += ['pip_passes_per_night', 'myotis_passes_per_night']
    lit = data[data.arm.isin(menu)].groupby('site')[fields].mean()
    dark = data[data.arm==control].set_index('site').sort_index()[fields]
    assert lit.index.equals(dark.index) and (data[data.arm.isin(menu)].groupby('site').size()==len(menu)).all()
    assert (lit.mean()>0).all() and (dark.mean()>0).all()
    log_rr = np.log(lit.mean()/dark.mean())
    scores = lit/lit.mean()-dark/dark.mean()
    endpoints = {}
    for field in fields:
        diff = lit[field]-dark[field]
        positive, negative = int((diff>1e-10).sum()), int((diff< -1e-10).sum())
        endpoints[field] = {
            'lit': float(lit[field].mean()), 'dark': float(dark[field].mean()),
            'rr': float(np.exp(log_rr[field])), **small_sample_ci(log_rr[field], scores[field]),
            'site_changes_up_down_tie': [positive, negative, len(diff)-positive-negative],
            'descriptive_two_sided_sign_p': float(binomtest(positive, positive+negative).pvalue) if positive+negative else None,
        }
    relative = log_rr.buzz_probability-log_rr.insects
    loo = {}
    for site in lit.index:
        rl = lit.drop(index=site).mean()
        rd = dark.drop(index=site).mean()
        loo[str(site)] = float((rl.buzz_probability/rd.buzz_probability)*(rd.insects/rl.insects)) if min(rl.insects, rd.insects, rl.buzz_probability, rd.buzz_probability)>0 else None
    return {'sites': len(dark), 'endpoints': endpoints, 'relative_rr': float(np.exp(relative)),
            **small_sample_ci(relative, scores.buzz_probability-scores.insects), 'leave_one_site_out_relative_rr': loo}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    how = parser.add_mutually_exclusive_group()
    how.add_argument('--source-dir', type=Path, help='directory with verified S1.docx to S4.docx and robert.xlsx')
    how.add_argument('--verify-upstream', action='store_true', help='download and independently verify deposited tables')
    parser.add_argument('--output-dir', type=Path, default=HERE, help='where to write numerical output')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    rowse, robert = pd.read_csv(ROWSE_CSV), pd.read_csv(ROBERT_CSV)
    if args.source_dir or args.verify_upstream:
        with tempfile.TemporaryDirectory() as directory:
            sources = args.source_dir or Path(directory)
            if args.verify_upstream:
                with ThreadPoolExecutor(max_workers=5) as pool:
                    list(pool.map(download, [sources / filename for filename in FILES]))
            a, b = extract_sources(sources)
            pd.testing.assert_frame_equal(rowse, a, check_dtype=False, atol=1e-14, rtol=1e-14)
            pd.testing.assert_frame_equal(robert, b, check_dtype=False, atol=1e-14, rtol=1e-14)

    assert not rowse.duplicated(['site','arm']).any() and not robert.duplicated(['site','arm']).any()
    assert len(rowse)==84 and len(robert)==16
    selected = rowse.dropna(subset=['insects']).copy()
    assert sorted(selected.site.unique())==CAMERA_SITES and len(selected)==28
    selected['pip_passes_per_night']=selected.pip_passes/selected.bat_nights
    selected['myotis_passes_per_night']=selected.myotis_passes/selected.bat_nights
    rm = {'all':[25,50,100], '25':[25], '50':[50], '100':[100]}
    fm = {'all':['A','CW','FW'], 'white':['CW','FW'], 'amber':['A'], 'cool_white':['CW'], 'filtered_white':['FW']}
    results = {'Rowse': {key: site_contrast(selected, menu, 0) for key,menu in rm.items()},
               'Robert': {key: site_contrast(robert, menu, 'C') for key,menu in fm.items()}}
    results['Rowse_buzz_probability_support_sensitivity'] = {}
    for label, sub in [('camera_7',selected), ('other_14',rowse[~rowse.site.isin(CAMERA_SITES)]), ('all_21',rowse)]:
        av=sub.groupby('arm').buzz_probability.mean()
        results['Rowse_buzz_probability_support_sensitivity'][label] = float(av.loc[[25,50,100]].mean()/av.loc[0])
    zeros = int((selected.loc[selected.arm==0,'insects']==0).sum())
    results['Rowse_dark_insect_zero_sites'] = zeros
    results['Rowse_n_out_of_n_site_bootstrap_probability_all_dark_insects_zero'] = (zeros/7)**7
    (args.output_dir/'results.json').write_text(json.dumps(results,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    for study in ['Rowse','Robert']:
        v=results[study]['all']
        print(f"{study}, n={v['sites']}: conditional RR / insect RR = {v['relative_rr']:.6f}, nominal interval {v['nominal_delta_t95']}")


if __name__=='__main__':
    main()
