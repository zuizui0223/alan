"""Sharp missing-seed bounds for Grognuz & Knop Table S3. Python 3 stdlib."""
import argparse
import csv
import hashlib
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ARMS = ('D0', 'D1', 'L0', 'L1')
CONTRASTS = {
    'light_no_slugs': (-1, 0, 1, 0),
    'light_with_slugs': (0, -1, 0, 1),
    'slugs_dark': (-1, 1, 0, 0),
    'slugs_light': (0, 0, -1, 1),
    'light_x_slugs': (1, -1, -1, 1),
}
SOURCE_BLOB = '433e67105583796668005904ba8383923e880218'


def by(group, key):
    groups = defaultdict(list)
    for row in group:
        groups[row[key]].append(row)
    return groups


def weight_slots(rows, equal_date):
    rounds = by(rows, 'block')
    block_dates = Counter(block[0]['date'] for block in rounds.values())
    for block in rounds.values():
        date = block[0]['date']
        round_weight = (Fraction(1, len(block_dates) * block_dates[date])
                        if equal_date else Fraction(1, len(rounds)))
        for row in block:
            yield row, round_weight / 4


def bounds(rows, equal_date):
    limits = {arm: [Fraction(), Fraction()] for arm in ARMS}
    for row, weight in weight_slots(rows, equal_date):
        lower, upper = limits[row['arm']]
        missing = row['seeds'] == ''
        positive = not missing and int(row['seeds']) > 0
        limits[row['arm']] = [lower + weight * positive,
                              upper + weight * (missing or positive)]
    return limits


def contrast(limits, coeff):
    low = sum(a * limits[arm][0 if a >= 0 else 1] for arm, a in zip(ARMS, coeff))
    high = sum(a * limits[arm][1 if a >= 0 else 0] for arm, a in zip(ARMS, coeff))
    return low, high


def pct(value):
    return f'{float(100 * value):.6f}'


def write_csv(out, name, rows):
    with (out / name).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(source, out):
    data = source.read_bytes()
    assert hashlib.sha1(b'blob ' + str(len(data)).encode() + b'\0' + data).hexdigest() == SOURCE_BLOB
    with source.open(newline='', encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 448 and sum(r['seeds'] == '' for r in rows) == 23
    assert len(by(rows, 'block')) == 28
    for block in by(rows, 'block').values():
        assert len(block) == 16 and {int(r['slot']) for r in block} == set(range(1, 17))
        assert all(r['arm'] == ARMS[(int(r['slot']) - 1) // 4] for r in block)

    arms, differences, omissions = [], [], []
    for species, subset in sorted(by(rows, 'species').items()):
        for equal_date, weighting in [(True, 'equal_date'), (False, 'equal_round')]:
            limits = bounds(subset, equal_date)
            for arm, group in sorted(by(subset, 'arm').items()):
                known = [int(r['seeds']) for r in group if r['seeds'] != '']
                arms.append(dict(species=species, weighting=weighting, arm=arm,
                                 slots=len(group), measured=len(known), missing=len(group)-len(known),
                                 positive=sum(v > 0 for v in known), low_pct=pct(limits[arm][0]),
                                 high_pct=pct(limits[arm][1])))
            for name, coefficients in CONTRASTS.items():
                low, high = contrast(limits, coefficients)
                differences.append(dict(species=species, weighting=weighting, contrast=name,
                                        low_pp=pct(low), high_pp=pct(high)))
        for date in sorted(by(subset, 'date')):
            remaining = [r for r in subset if r['date'] != date]
            limits = bounds(remaining, equal_date=True)
            for name, coefficients in CONTRASTS.items():
                low, high = contrast(limits, coefficients)
                omissions.append(dict(species=species, date_omitted=date, contrast=name,
                                      low_pp=pct(low), high_pp=pct(high)))
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out, 'arm_success.csv', arms)
    write_csv(out, 'contrasts.csv', differences)
    write_csv(out, 'omit_date.csv', omissions)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.source, args.output)
