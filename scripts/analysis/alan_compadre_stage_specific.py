"""Stage-specific perturbation replay from existing COMPADRE seven-matrix transcription.

Source: docs/ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md.
Source matrices: COMPADRE Plant Matrix Database (accessed 2026-12-02).
See source document for original studies and CC BY-SA 4.0 attribution.
No new matrices or measured light response. Output ratios relative to an
unperturbed projection starting at the same stable stage composition.
"""
import ast
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md"
OUT = ROOT / "results/compadre_stage_specific_20261202.csv"
TIMES = (1, 3, 5, 10, 20)


def run():
    data = ast.literal_eval("[" + SOURCE.read_text().split("DATA=[", 1)[1].split("\n]\n", 1)[0] + "]")
    rows = []
    for sp, _, pop, mid, reported, nseed, nflower, aa, fs in data:
        A = np.array(aa, dtype=float)
        F = np.zeros_like(A)
        for i, j, val in fs:
            F[i, j] = val
        U = A - F
        assert np.all(U >= 0) and np.max(U.sum(axis=0)) < 1.001
        v = np.ones(len(A)) / len(A)
        for _ in range(2000):
            w = A @ v
            v = w / w.sum()
        assert abs((A @ v).sum() - reported) < 2e-5
        assert np.allclose(A @ v, (A @ v).sum() * v, rtol=1e-8, atol=1e-10)
        masks = {"F": F, "active_origin_U": U.copy(), "flowering_origin_U": U.copy()}
        masks["active_origin_U"][:, :nseed] = 0
        masks["flowering_origin_U"][:, :-nflower] = 0
        if nseed:
            masks["propagule_persistence_U"] = np.zeros_like(U)
            masks["propagule_persistence_U"][:nseed, :nseed] = U[:nseed, :nseed]
            masks["propagule_exit_U"] = np.zeros_like(U)
            masks["propagule_exit_U"][nseed:, :nseed] = U[nseed:, :nseed]

        def calc(k, q):
            M = A - q * masks[k]
            assert np.all(M >= 0)
            a, b = v.copy(), v.copy()
            out = {}
            for t in range(1, 21):
                a, b = A @ a, M @ b
                if t in TIMES:
                    assert a[nseed:].sum() > 0 and a[-nflower:].sum() > 0
                    out[t] = (b[nseed:].sum() / a[nseed:].sum(),
                              b[-nflower:].sum() / a[-nflower:].sum())
            return out

        def save(k, label, q, out):
            for t, (a, f) in out.items():
                rows.append([mid, sp, pop, k, label, q, t, 100*(1-a), 100*(1-f)])

        target = calc("F", .13)[10][0]
        for k in masks:
            save(k, "fixed_13pct", .13, calc(k, .13))
            if k == "F" or calc(k, 1)[10][0] > target + 1e-10:
                continue
            lo, hi = 0., 1.
            for _ in range(60):
                q = (lo + hi) / 2
                if calc(k, q)[10][0] > target:
                    lo = q
                else:
                    hi = q
            q = (lo + hi) / 2
            out = calc(k, q)
            assert abs(out[10][0] - target) < 1e-8
            save(k, "matched_F_10y", q, out)
    return rows


if __name__ == "__main__":
    rows = run()
    # Check independently computed, committed JS output before any overwrite.
    with OUT.open() as f:
        old = list(csv.reader(f))[1:]
    assert len(old) == len(rows)
    for a, b in zip(old, rows):
        assert a[:5] == list(map(str, b[:5])) and int(a[6]) == b[6]
        assert np.allclose([float(a[i]) for i in (5,7,8)], [b[i] for i in (5,7,8)], atol=1e-8, rtol=1e-8)
    print(f"Reproduced {len(rows)} committed rows")
