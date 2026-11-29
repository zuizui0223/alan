"""Rebuild Xue community composition and four-way choice contrasts."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

HASHES = {
    'Community.xlsx': '24b6cd24c40403803cdf5fa9d9251c46383a585bbd8da168d8917a81be2644ad',
    'Feeding_Preferences.xlsx': '50b04e4fff99e4429938eba360d6f587f40fedcd43ec76984f4ba401ef3e3e06',
}
SPECIES = ['V.natans', 'H.verticillata', 'M.spicatum', 'M.aquaticum']
INITIAL = np.array([.453, .562, .430, 1.212])
INITIAL_SE = np.array([.005, .059, .008, .057])
METRICS = ['native_g', 'alien_g', 'total_g', 'alien_share']


def read_verified(folder, name):
    path = folder / name
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != HASHES[name]:
        raise ValueError(f'Unexpected source SHA-256 for {name}: {digest}')
    return pd.read_excel(path)


def crossed_means(arms):
    """Arm order is dark/no, dark/snail, light/no, light/snail."""
    dark_no, dark_snail, light_no, light_snail = arms
    did = (light_snail - light_no) - (dark_snail - dark_no)
    log_ratios = np.log(light_snail[:2] / light_no[:2]) - np.log(dark_snail[:2] / dark_no[:2])
    native_term, alien_term = -log_ratios[0], log_ratios[1]
    return dict(zip(METRICS, did)) | {
        'native_log_odds_term': native_term,
        'alien_log_odds_term': alien_term,
        'total_log_odds_change': native_term + alien_term,
        'native_fraction_of_log_odds_change': native_term / (native_term + alien_term)
    }


def community(src, out):
    df = read_verified(src, 'Community.xlsx').rename(columns={
        'Native_total_biomass': 'native_g', 'Invasive_total_biomass': 'alien_g',
        'Invasive_proportional_biomass': 'alien_share'})
    df['total_g'] = df.native_g + df.alien_g
    assert df.ID.is_unique and len(df) == 57 and 'Zone' not in df.columns
    np.testing.assert_allclose(df.alien_g / df.total_g, df.alien_share)
    grouped = df.groupby(['Light', 'Herbivore'])
    arm_stats = grouped[METRICS].mean()
    arm_stats.insert(0, 'n_buckets', grouped.size())
    arm_stats.to_csv(out / 'community_arms.csv', float_format='%.9f')
    keys = list(itertools.product(['No ALAN', 'ALAN'], ['No snail', 'Invasive snail']))
    arrays = [grouped.get_group(key)[METRICS].to_numpy() for key in keys]
    assert all(len(a) == 10 for a in arrays)
    means = [a.mean(axis=0) for a in arrays]
    slopes = [means[1]-means[0], means[3]-means[2]]
    difference = crossed_means(means)
    leave_one = [(a.sum(axis=0) - a) / (len(a)-1) for a in arrays]
    deletes = pd.DataFrame(crossed_means(x) for x in itertools.product(*leave_one))
    assert len(deletes) == 10000
    bounds = {col: [deletes[col].min(), deletes[col].max()] for col in deletes}
    return {
        'snail_minus_no_snail_dark': dict(zip(METRICS, slopes[0])),
        'snail_minus_no_snail_lit': dict(zip(METRICS, slopes[1])),
        'difference_in_differences': difference,
        'omit_one_per_arm_min_max': bounds, 'deletion_combinations': len(deletes)}


def paired_loss(frame, initial):
    residual = frame[['Residual_biomass_' + s for s in SPECIES]].to_numpy()
    loss = 1 - residual / initial
    g_loss = initial - residual
    return frame[['ID', 'Light', 'Herbivore', 'Zone']].assign(
        native_loss=np.nanmean(loss[:, :3], axis=1), alien_loss=loss[:, 3],
        paired_loss=np.nanmean(loss[:, :3], axis=1) - loss[:, 3],
        paired_g=np.nanmean(g_loss[:, :3], axis=1) - g_loss[:, 3])


def zone_estimands(paired):
    zones = paired.groupby(['Herbivore', 'Light', 'Zone']).agg(
        n_buckets=('ID', 'size'), native_loss=('native_loss', 'mean'),
        alien_loss=('alien_loss', 'mean'), paired_loss=('paired_loss', 'mean'), paired_g=('paired_g', 'mean'))
    arms = zones.drop(columns='n_buckets').groupby(['Herbivore', 'Light']).mean()
    return zones, arms


def feeding(src, out):
    raw = read_verified(src, 'Feeding_Preferences.xlsx')
    choice = raw.loc[raw.Species == 'Mixed']
    residual_cols = ['Residual_biomass_' + s for s in SPECIES]
    reported = raw[['Consumed_biomass_' + s for s in SPECIES]].to_numpy()
    np.testing.assert_allclose(INITIAL - raw[residual_cols].to_numpy(), reported, atol=1e-14)
    complete = choice.dropna(subset=residual_cols)
    assert len(choice) == 20 and len(complete) == 18 and choice.ID.is_unique
    paired = paired_loss(complete, INITIAL)
    zones, arms = zone_estimands(paired)
    zones.to_csv(out / 'choice_zones.csv', float_format='%.9f')
    arms.to_csv(out / 'choice_arms.csv', float_format='%.9f')
    lit_minus_dark = lambda arm: arm.xs('ALAN', level='Light') - arm.xs('No ALAN', level='Light')
    initial_sensitivity = []
    for signs in itertools.product([-1, 1], repeat=4):
        shifted = paired_loss(complete, INITIAL + np.array(signs)*INITIAL_SE)
        _, shifted_arms = zone_estimands(shifted)
        changes = lit_minus_dark(shifted_arms)
        initial_sensitivity.append({
            'n_positive': int((shifted.paired_loss > 0).sum()),
            'invasive_snail_change': changes.loc['Invasive snail', 'paired_loss'],
            'native_snail_change': changes.loc['Native snail', 'paired_loss']})
    sensitivity = pd.DataFrame(initial_sensitivity)
    _, incomplete_arms = zone_estimands(paired_loss(choice, INITIAL))
    return {
        'assigned_tissues_with_valid_estimates_all_assays': int(np.isfinite(reported).sum()),
        'negative_estimates_all_assays': int((reported < 0).sum()),
        'assigned_choice_buckets': len(choice), 'complete_choice_buckets': len(paired),
        'complete_positive_native_minus_alien_fraction': int((paired.paired_loss > 0).sum()),
        'complete_positive_native_minus_alien_g': int((paired.paired_g > 0).sum()),
        'excluded_choice_ID': list(map(int, choice.loc[~choice.ID.isin(complete.ID), 'ID'])),
        'zone_weighted_light_minus_dark': lit_minus_dark(arms).to_dict('index'),
        'all_choice_buckets_available_native_species_light_minus_dark':
            lit_minus_dark(incomplete_arms).to_dict('index'),
        'scenario_bounds_at_16_baseline_SE_corners':
            {key: [float(sensitivity[key].min()), float(sensitivity[key].max())] for key in sensitivity}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_dir', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = {'source_doi': '10.57760/sciencedb.35715',
               'community': community(args.input_dir, args.output_dir),
               'feeding': feeding(args.input_dir, args.output_dir)}
    (args.output_dir/'contrasts.json').write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
