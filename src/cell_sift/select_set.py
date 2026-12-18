"""Score all 153 protein pairs for confusability and pick a large set that stays distinct.

Cells for every pair are simulated from real single-protein cells, decoded with the free-mix
decoder, and the worst pair is dropped until all survivors pass. Real pair data checks the result.

Run:  uv run cell-sift select
"""

import glob
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

from cell_sift import barcode_axes as axes
from cell_sift import paths
from cell_sift.predict_pairs import load

OUT = paths.RESULTS / "select"
CELLS = 1000  # simulated per pair
THRESHOLDS = (0.90, 0.95, 0.99)
LIBRARY = list(itertools.combinations(range(18), 2))


def name(pair):
    return "+".join(axes.FPS[i] for i in LIBRARY[pair])


def residuals(x, refs):
    """Distance from each cell to every pair's segment (best non-negative mix)."""
    x2 = (x * x).sum(axis=1)
    out = np.empty((len(x), len(LIBRARY)), dtype=np.float32)
    for k, (a, b) in enumerate(LIBRARY):
        u, v = refs[a], refs[b]
        uu, vv, uv = u @ u, v @ v, u @ v
        xu, xv = x @ u, x @ v
        det = uu * vv - uv**2
        s, t = (vv * xu - uv * xv) / det, (uu * xv - uv * xu) / det
        one = np.minimum(x2 - np.clip(xu, 0, None) ** 2 / uu, x2 - np.clip(xv, 0, None) ** 2 / vv)
        out[:, k] = np.where((s >= 0) & (t >= 0), x2 - s * xu - t * xv, one)
    return out


def measured_shares(cells, refs):
    """Per-cell share of the first protein in every measured pair."""
    pooled = []
    for (a, b), x in cells.items():
        u, v = refs[a], refs[b]
        s, t = np.linalg.lstsq(np.column_stack([u, v]), x.T, rcond=None)[0]
        s, t = np.clip(s, 0, None), np.clip(t, 0, None)
        pooled.append((s / np.maximum(s + t, 1e-12)))
    return pooled


def simulate(singles, refs, shares, rng):
    """CELLS cells per pair: two real single-protein cells blended in a measured proportion."""
    out = []
    for a, b in LIBRARY:
        # Proportion for an unmeasured pair: borrowed from random measured pairs, either way round
        donor = rng.integers(len(shares), size=CELLS)
        w = np.array([rng.choice(shares[d]) for d in donor])
        w = np.where(rng.random(CELLS) < 0.5, w, 1 - w)[:, None]
        noise_a = singles[a][rng.integers(len(singles[a]), size=CELLS)] - refs[a]
        noise_b = singles[b][rng.integers(len(singles[b]), size=CELLS)] - refs[b]
        # Averaging two cells would shrink the scatter, so scale it back up
        noise = (w * noise_a + (1 - w) * noise_b) / np.sqrt(w**2 + (1 - w) ** 2)
        x = np.clip(w * refs[a] + (1 - w) * refs[b] + noise, 0, None)
        out.append(x / x.sum(axis=1, keepdims=True))
    return out


def recall_within(dist, chosen):
    """Recall of each chosen pair when only the chosen pairs are candidates."""
    chosen = np.asarray(chosen)
    return np.array([(chosen[d[:, chosen].argmin(axis=1)] == k).mean() for k, d in zip(chosen, dist)])


def select(dist, threshold, rng=None):
    """Drop the worst pair until every survivor reaches the threshold (greedy, not optimal).

    With `rng`, drop one of the three worst failing pairs at random, to see how much the order matters.
    """
    chosen = list(range(len(LIBRARY)))
    while True:
        recall = recall_within([dist[k] for k in chosen], chosen)
        if recall.min() >= threshold:
            return chosen, recall
        worst = int(recall.argmin())
        if rng is not None:
            failing = [i for i in np.argsort(recall)[:3] if recall[i] < threshold]
            worst = int(rng.choice(failing))
        chosen.pop(worst)


def load_singles():
    """Single-protein spectra of every cell, in protein order."""
    singles = [None] * 18
    for path in glob.glob(str(axes.DATA / "pR_fp_singlets/*.csv")):
        singles[int(Path(path).name.split(".")[0]) - 1] = axes.load_spectra(path)
    return singles


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    cells, refs, _ = load()
    singles = load_singles()

    shares = measured_shares(cells, refs)
    simulated = [residuals(x, refs) for x in simulate(singles, refs, shares, rng)]
    real = {LIBRARY.index(p): residuals(x, refs) for p, x in cells.items()}

    everything = list(range(len(LIBRARY)))
    sim_all = recall_within(simulated, everything)
    measured = sorted(real)
    real_all = np.array([(real[k].argmin(axis=1) == k).mean() for k in measured])
    agreement = pd.DataFrame({"barcode": [name(k) for k in measured], "simulated": sim_all[measured],
                              "real": real_all})
    agreement.to_csv(OUT / "simulation_check.csv", index=False)
    print(f"153 candidates, {len(measured)} measured pairs: mean recall simulated "
          f"{sim_all[measured].mean():.3f}, real {real_all.mean():.3f}; rank correlation "
          f"{agreement.simulated.corr(agreement.real, method='spearman'):.2f}; "
          f"mean absolute gap {np.abs(sim_all[measured] - real_all).mean():.3f}")
    pd.DataFrame({"barcode": [name(k) for k in everything], "simulated_recall_of_153": sim_all}
                 ).sort_values("simulated_recall_of_153").to_csv(OUT / "all_pairs.csv", index=False)

    rows = []
    for t in THRESHOLDS:
        chosen, recall = select(simulated, t)
        pd.DataFrame({"barcode": [name(k) for k in chosen], "simulated_recall": recall}).to_csv(
            OUT / f"set_{int(t * 100)}.csv", index=False)

        # Check on real cells: measured members of the set, decoded with the whole set as candidates
        def real_recall(candidates):
            c = np.array(candidates)
            return np.array([(c[real[k][:, c].argmin(axis=1)] == k).mean() for k in c if k in real])

        picked = real_recall(chosen)
        # Baseline: random sets of the same size
        random_sets = [real_recall(rng.choice(153, len(chosen), replace=False)) for _ in range(200)]
        random_sets = [r for r in random_sets if len(r)]
        rows.append({
            "threshold": t, "set_size": len(chosen), "measured_members": len(picked),
            "real_mean_recall": picked.mean(), "real_min_recall": picked.min(),
            "real_members_passing": int((picked >= t).sum()),
            "random_mean_recall": np.mean([r.mean() for r in random_sets]),
            "random_share_passing": np.mean([(r >= t).mean() for r in random_sets]),
        })
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "summary.csv", index=False)
    print(summary.set_index("threshold").T.to_string())
    print(agreement.assign(gap=agreement.real - agreement.simulated).sort_values("gap").iloc[
        np.r_[0:5, -3:0]].to_string(index=False))


if __name__ == "__main__":
    main()
