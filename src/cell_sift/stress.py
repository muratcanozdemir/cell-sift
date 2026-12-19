"""Harder tests of the decoder: cells that are not two proteins, a software pool, and repeated seeds.

The decoder may answer with a pair, a single protein, or reject the cell. Its thresholds are set on
one half of the single-protein cells (and blends of them); no barcode data is used to set them.

Run:  uv run cell-sift stress
"""

import itertools

import numpy as np
import pandas as pd

from cell_sift import barcode_axes as axes
from cell_sift import paths
from cell_sift.predict_pairs import load
from cell_sift.select_set import LIBRARY, THRESHOLDS, load_singles, residuals, select, simulate

OUT = paths.RESULTS / "stress"
TRIPLES = list(itertools.combinations(range(18), 3))
REJECT = -1
SINGLE = len(LIBRARY)  # label of protein k alone is SINGLE + k
# Operating points: share of calibration singles recognised, share of calibration blends each rule may reject
LEVELS = {"lenient": (0.95, 0.01), "strict": (0.99, 0.05)}
SEEDS = 5
SELECT_SEEDS = 10
PER_BARCODE = 500  # real cells scored per barcode
EXTRA = {"one protein": 0.10, "three proteins": 0.05}  # share of the software pool


def fits(x, refs):
    """Per cell: squared misfit of the best one, two and three protein fits, and which one and two won."""
    norm2 = (x * x).sum(axis=1)
    one = norm2[:, None] - np.clip(x @ refs.T, 0, None) ** 2 / (refs * refs).sum(axis=1)
    two = residuals(x, refs)
    best2 = two.min(axis=1).astype(float)
    best3 = best2.copy()
    for triple in TRIPLES:
        a = refs[list(triple)].T
        share = x @ np.linalg.pinv(a).T
        ok = (share >= 0).all(axis=1)  # otherwise the best fit uses fewer proteins, covered by best2
        best3[ok] = np.minimum(best3[ok], ((x[ok] - share[ok] @ a.T) ** 2).sum(axis=1))
    return {"r1": one.min(axis=1), "r2": best2, "r3": best3, "k1": one.argmin(axis=1), "k2": two.argmin(axis=1),
            "norm2": norm2}


def calibrate(singles, pairs, level):
    """Three thresholds from calibration cells: looks single, fits no pair, needs a third protein."""
    caught, lost = level
    return {
        "single": np.quantile(singles["r2"] / singles["r1"], 1 - caught),
        "misfit": np.quantile(pairs["r2"] / pairs["norm2"], 1 - lost),
        "third": np.quantile(pairs["r3"] / pairs["r2"], lost),
    }


def rules(f, limits):
    """Which cells each rule picks out."""
    single = f["r2"] / f["r1"] >= limits["single"]  # a second protein adds little
    misfit = f["r2"] / f["norm2"] > limits["misfit"]  # no pair explains the cell well
    third = ~single & (f["r3"] / f["r2"] < limits["third"])  # a third protein explains much more
    return single, misfit, third


def classify(f, limits):
    """A label per cell: a pair index, SINGLE + protein, or REJECT."""
    single, misfit, third = rules(f, limits)
    label = f["k2"].copy()
    label[single] = SINGLE + f["k1"][single]
    label[misfit | third] = REJECT
    return label


def outcomes(label, truth):
    """Shares of cells read correctly, read as something else by kind, or rejected."""
    return {
        "correct": np.mean(label == truth),
        "wrong_pair": np.mean((label != truth) & (label >= 0) & (label < SINGLE)),
        "wrong_single": np.mean((label != truth) & (label >= SINGLE)),
        "rejected": np.mean(label == REJECT),
    }


def make_triples(pool, refs, n, rng, alpha=2, totals=None):
    """Three-protein cells blended from real single-protein cells; `alpha` sets how even the shares are.

    With `totals` (brightness of every cell in `pool`), the blended brightness is returned as well.
    """
    members = np.array([rng.choice(18, 3, replace=False) for _ in range(n)])
    picks = [[rng.integers(len(pool[k])) for k in column] for column in members.T]
    cells = [np.array([pool[k][i] for k, i in zip(column, pick)]) for column, pick in zip(members.T, picks)]
    weights = rng.dirichlet([alpha] * 3, n)
    noise = sum(w[:, None] * (c - refs[m]) for c, m, w in zip(cells, members.T, weights.T))
    signal = sum(w[:, None] * refs[m] for m, w in zip(members.T, weights.T))
    x = np.clip(signal + noise / np.sqrt((weights**2).sum(axis=1))[:, None], 0, None)
    x = x / x.sum(axis=1, keepdims=True)
    if totals is None:
        return x
    bright = sum(w * np.array([totals[k][i] for k, i in zip(column, pick)])
                 for column, pick, w in zip(members.T, picks, weights.T))
    return x, bright


def prepare(seed, singles):
    """Split the single-protein cells, take references from one half and fit its calibration cells.

    `split` holds each protein's (calibration, test) cell indices, for anything else measured on the same cells.
    """
    rng = np.random.default_rng(seed)
    split = [np.array_split(rng.permutation(len(s)), 2) for s in singles]
    cal, test = ([s[part[i]] for s, part in zip(singles, split)] for i in (0, 1))
    refs = np.array([np.median(s, axis=0) for s in cal])
    refs /= refs.sum(axis=1, keepdims=True)

    blends = simulate(cal, refs, [np.linspace(0.1, 0.9, 1000)], rng)
    cal_pairs = fits(np.vstack([b[:200] for b in blends]), refs)
    cal_singles = fits(np.vstack([s[:1000] for s in cal]), refs)
    return rng, split, cal, test, refs, cal_singles, cal_pairs


def run_seed(seed, singles):
    """Calibrate on one half of the single-protein cells, test on the other half and on barcode cells."""
    rng, _, cal, test, refs, cal_singles, cal_pairs = prepare(seed, singles)

    held_out = simulate(test, refs, [np.linspace(0.1, 0.9, 1000)], rng)
    cells, _, _ = load(seed=seed)
    real = [x[rng.permutation(len(x))[:PER_BARCODE]] for x in cells.values()]
    one = [s[:500] for s in test]
    unstained = axes.load_spectra(axes.DATA / "pos_pR_fp/00.unstained.csv")
    groups = {
        "two proteins (real barcodes)": (np.vstack(real), np.concatenate(
            [np.full(len(x), LIBRARY.index(p)) for p, x in zip(cells, real)])),
        "two proteins (simulated)": (np.vstack([b[:200] for b in held_out]), np.repeat(np.arange(len(LIBRARY)), 200)),
        "one protein (real cells)": (np.vstack(one), np.concatenate(
            [np.full(len(x), SINGLE + k) for k, x in enumerate(one)])),
        "three proteins (simulated)": (make_triples(test, refs, 5000, rng), np.full(5000, REJECT)),
        "no protein (unstained, above the cutoff)": (unstained, np.full(len(unstained), REJECT)),
    }
    scored = {name: (fits(x, refs), truth) for name, (x, truth) in groups.items() if len(x)}

    rows, pooled = [], []
    for level_name, level in [("no rejection", None), *LEVELS.items()]:
        limits = None if level is None else calibrate(cal_singles, cal_pairs, level)
        labels = {name: (f["k2"] if limits is None else classify(f, limits), truth)
                  for name, (f, truth) in scored.items()}
        for name, (label, truth) in labels.items():
            why = {"by_misfit": 0.0, "by_third": 0.0}
            if limits is not None:
                _, misfit, third = rules(scored[name][0], limits)
                why = {"by_misfit": misfit.mean(), "by_third": third.mean()}
            rows.append({"seed": seed, "setting": level_name, "cells": name, "n": len(truth),
                         **outcomes(label, truth), **why})
        pooled += [{"seed": seed, "setting": level_name, **row} for row in pool_scores(labels, list(cells), rng)]
    return rows, pooled, len(unstained)


def pool_scores(labels, measured, rng):
    """Mix barcode cells with one and three protein cells; how pure is what gets called each barcode?"""
    two, truth = labels["two proteins (real barcodes)"]
    total = len(two) / (1 - sum(EXTRA.values()))
    calls, truths = [two], [truth]
    for kind, share in EXTRA.items():
        name = next(n for n in labels if n.startswith(kind))
        pick = rng.choice(len(labels[name][0]), int(round(share * total)), replace=True)
        calls.append(labels[name][0][pick])
        truths.append(labels[name][1][pick])
    calls, truths = np.concatenate(calls), np.concatenate(truths)
    rows = []
    for pair in measured:
        k = LIBRARY.index(pair)
        hit = calls == k
        rows.append({"barcode": "+".join(axes.FPS[i] for i in pair), "recall": np.mean(calls[truths == k] == k),
                     "purity": np.mean(truths[hit] == k) if hit.any() else np.nan})
    unused = (calls >= 0) & (calls < SINGLE) & ~np.isin(calls, [LIBRARY.index(p) for p in measured])
    for row in rows:
        row["share_of_pool_called_unused_pair"] = unused.mean()
    return rows


def selection_seeds(singles):
    """Set sizes and real-cell recall when the simulation, and then the search order, are reseeded."""
    rows, members = [], []
    for seed in range(SELECT_SEEDS):
        rng = np.random.default_rng(seed)
        cells, refs, _ = load(seed=seed)
        shares = [measured_share(x, refs, p) for p, x in cells.items()]
        sim = [residuals(x, refs) for x in simulate(singles, refs, shares, rng)]
        real = {LIBRARY.index(p): residuals(x, refs) for p, x in cells.items()}
        for search, order in (("greedy", None), ("randomised greedy", np.random.default_rng(seed + 100))):
            for t in THRESHOLDS:
                chosen, _ = select(sim, t, order)
                c = np.array(chosen)
                got = np.array([(c[real[k][:, c].argmin(axis=1)] == k).mean() for k in chosen if k in real])
                rows.append({"seed": seed, "search": search, "threshold": t, "set_size": len(chosen),
                             "measured_members": len(got), "real_members_passing": int((got >= t).sum()),
                             "real_mean_recall": got.mean()})
                members += [{"seed": seed, "search": search, "threshold": t, "pair": k} for k in chosen]
    return pd.DataFrame(rows), pd.DataFrame(members)


def measured_share(x, refs, pair):
    u, v = refs[pair[0]], refs[pair[1]]
    s, t = np.clip(np.linalg.lstsq(np.column_stack([u, v]), x.T, rcond=None)[0], 0, None)
    return s / np.maximum(s + t, 1e-12)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    singles = load_singles()

    rows, pooled = [], []
    for seed in range(SEEDS):
        r, p, n_unstained = run_seed(seed, singles)
        rows += r
        pooled += p
    rows = pd.DataFrame(rows)
    keys = ["setting", "cells"]
    values = ["correct", "wrong_pair", "wrong_single", "rejected"]
    rejection = rows.groupby(keys, sort=False)[["n", *values, "by_misfit", "by_third"]].mean()
    for v in values:
        rejection[f"{v}_min"] = rows.groupby(keys, sort=False)[v].min()
        rejection[f"{v}_max"] = rows.groupby(keys, sort=False)[v].max()
    rejection.to_csv(OUT / "rejection.csv")

    pooled = pd.DataFrame(pooled)
    per = pooled.groupby(["setting", "barcode"], sort=False)[
        ["recall", "purity", "share_of_pool_called_unused_pair"]].mean()
    per.to_csv(OUT / "pool.csv")

    sizes, members = selection_seeds(singles)
    sizes.to_csv(OUT / "selection_seeds.csv", index=False)
    runs = members.groupby(["threshold", "pair"]).size()
    stability = pd.DataFrame([{"threshold": t, "in_every_run": int((g == 2 * SELECT_SEEDS).sum()),
                               "in_any_run": len(g)} for t, g in runs.groupby(level=0)])
    stability.to_csv(OUT / "selection_stability.csv", index=False)

    print(f"unstained cells above the cutoff: {n_unstained}")
    print(rejection[[*values, "by_misfit", "by_third"]].round(3).to_string())
    print(per.groupby("setting", sort=False).agg(["mean", "min"]).round(3).T.to_string())
    print(sizes.groupby(["search", "threshold"])[
        ["set_size", "measured_members", "real_members_passing", "real_mean_recall"]].agg(["min", "max"]).T.to_string())
    print(stability.to_string(index=False))


if __name__ == "__main__":
    main()
