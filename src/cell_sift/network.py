"""Small neural decoders with a reject option, against the free-mix decoder.

All learn only from blends of one, two or three real single-protein cells. Four variants:

    base        18 "is this protein present" outputs; a 32-number embedding before them
    unmixing    outputs each protein's share and must rebuild the spectrum from corrected references
    brightness  base, with the cell's total signal as a 49th input
    count       base, with a separate output for the number of proteins

Run:  uv run cell-sift network
"""

import glob
import re
from multiprocessing import get_context
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.manifold import TSNE
from threadpoolctl import threadpool_limits

from cell_sift import barcode_axes as axes
from cell_sift import paths, stress
from cell_sift.select_set import LIBRARY, load_singles, residuals

OUT = paths.RESULTS / "network"
VARIANTS = ("base", "unmixing", "brightness", "count")
SEEDS = 5
STEPS = 15_000
BATCH = 256
PAIRS = np.array(LIBRARY)
SINGLE, REJECT = stress.SINGLE, stress.REJECT
RECONSTRUCTION = 100.0  # weight of the spectrum rebuild in the unmixing loss
SHRINK = 1e-2  # keeps the reference corrections small


def features(x, bright=None):
    """Square root evens out the channels; brightness, if used, is already standardised."""
    h = np.sqrt(np.clip(x, 0, None)) * 4
    if bright is not None:
        h = np.column_stack([h, bright])
    return h.astype(np.float32)


def blends(rng, pool, totals, refs, n):
    """Training cells: one, two or three real single-protein cells, their shares and brightness.

    Averaging cells would shrink their scatter about the references, so it is scaled back up, as for test cells.
    """
    count = rng.choice([1, 2, 3], n, p=[0.25, 0.5, 0.25])
    members = np.argsort(rng.random((n, 18)), axis=1)[:, :3]
    w = rng.dirichlet([2, 2, 2], n)
    two = rng.uniform(0.05, 0.95, n)
    w[count == 2] = np.column_stack([two, 1 - two, 0 * two])[count == 2]
    w[count == 1] = [1, 0, 0]
    x, share, bright = np.zeros((n, 48)), np.zeros((n, 18)), np.zeros(n)
    for j in range(3):
        for protein in range(18):
            hit = (j < count) & (members[:, j] == protein)
            pick = rng.integers(len(pool[protein]), size=hit.sum())
            x[hit] += w[hit, j, None] * (pool[protein][pick] - refs[protein])
            bright[hit] += w[hit, j] * totals[protein][pick]
            share[hit, protein] = w[hit, j]
    x = np.clip(share @ refs + x / np.sqrt((w**2).sum(axis=1))[:, None], 0, None)
    return x / x.sum(axis=1, keepdims=True), share, count, bright


def softmax(z):
    e = np.exp(z - z.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def sigmoid(z):
    return 1 / (1 + np.exp(-np.clip(z, -30, 30)))


def layers(params, h):
    """Activations of the input and the three hidden layers, and the raw outputs."""
    acts = [h]
    for k in range(3):
        acts.append(np.maximum(acts[-1] @ params[2 * k] + params[2 * k + 1], 0))
    return acts, acts[-1] @ params[6] + params[7]


def corrected(refs, delta):
    """References scaled channel by channel, each still summing to 1."""
    r = refs * np.exp(delta)
    return r / r.sum(axis=1, keepdims=True)


def train(rng, variant, pool, totals, refs, scale, steps=STEPS):
    sizes = (49 if variant == "brightness" else 48, 256, 256, 32, 21 if variant == "count" else 18)
    params = []
    for i, o in zip(sizes[:-1], sizes[1:]):
        params += [(rng.standard_normal((i, o)) * np.sqrt(2 / i)).astype(np.float32), np.zeros(o, np.float32)]
    if variant == "unmixing":
        params.append(np.zeros((18, 48), np.float32))  # correction to each reference
    m, v = [0 * p for p in params], [0 * p for p in params]
    for t in range(1, steps + 1):
        x, share, count, bright = blends(rng, pool, totals, refs, BATCH)
        acts, z = layers(params, features(x, scale(bright) if variant == "brightness" else None))
        grads = [None] * len(params)
        if variant == "unmixing":
            a = softmax(z)
            r = corrected(refs, params[8])
            miss = a @ r - x
            # Cross-entropy against the true shares, plus the squared error of the rebuilt spectrum
            rebuild = 2 * RECONSTRUCTION * miss / BATCH
            d = (a - share) / BATCH
            down = rebuild @ r.T
            d += a * (down - (a * down).sum(axis=1, keepdims=True))
            g = a.T @ rebuild * r
            grads[8] = g - r * g.sum(axis=1, keepdims=True) + SHRINK * params[8]
        else:
            d = (sigmoid(z[:, :18]) - (share > 0)) / BATCH
            if variant == "count":
                d = np.hstack([d, (softmax(z[:, 18:]) - np.eye(3)[count - 1]) / BATCH])
        d = d.astype(np.float32)
        for k in range(3, -1, -1):
            grads[2 * k], grads[2 * k + 1] = acts[k].T @ d, d.sum(axis=0)
            if k:
                d = (d @ params[2 * k].T) * (acts[k] > 0)
        rate = 2e-3 * 0.5 * (1 + np.cos(np.pi * t / steps))
        for k, grad in enumerate(grads):
            m[k] = 0.9 * m[k] + 0.1 * grad
            v[k] = 0.999 * v[k] + 0.001 * grad**2
            params[k] -= rate * (m[k] / (1 - 0.9**t)) / (np.sqrt(v[k] / (1 - 0.999**t)) + 1e-8)
    return params


def scores(params, variant, x, bright, refs, scale):
    """Per cell: the pair and the single protein it looks like, and the three numbers the rules use."""
    z = layers(params, features(x, scale(bright) if variant == "brightness" else None))[1]
    value = softmax(z) if variant == "unmixing" else z[:, :18]
    pair = value[:, PAIRS].sum(axis=2).argmax(axis=1)
    out = {"pair": pair, "one": value.argmax(axis=1)}
    ranked = np.sort(value, axis=1)[:, ::-1]
    # `second` is low for one protein, `third` is high for three
    out["second"], out["third"] = ranked[:, 1], ranked[:, 2]
    if variant == "count":
        p = softmax(z[:, 18:])
        out["second"], out["third"] = -p[:, 0], p[:, 2]
    if variant == "unmixing":
        out["misfit"] = ((value @ corrected(refs, params[8]) - x) ** 2).sum(axis=1) / (x * x).sum(axis=1)
    else:
        out["misfit"] = residuals(x, refs)[np.arange(len(x)), pair] / (x * x).sum(axis=1)
    return out


def calibrate(singles, pairs, level, variant):
    caught, lost = level
    limits = {"single": np.quantile(singles["second"], caught), "third": np.quantile(pairs["third"], 1 - lost)}
    # Only the unmixing network has its own rebuild of the spectrum to check
    limits["misfit"] = np.quantile(pairs["misfit"], 1 - lost) if variant == "unmixing" else np.inf
    return limits


def classify(s, limits):
    single = s["second"] <= limits["single"]
    reject = (~single & (s["third"] > limits["third"])) | (s["misfit"] > limits["misfit"])
    label = s["pair"].copy()
    label[single] = SINGLE + s["one"][single]
    label[reject] = REJECT
    return label


def load_totals():
    """Brightness of every single-protein cell, in the order load_singles() returns the cells."""
    totals = [None] * 18
    for path in glob.glob(str(axes.DATA / "pR_fp_singlets/*.csv")):
        totals[int(Path(path).name.split(".")[0]) - 1] = total(path)
    return totals


def total(path):
    raw = axes.load_raw(path)
    return np.clip(raw[raw.max(axis=1) >= axes.MIN_PEAK], 0, None).sum(axis=1)


def load_pairs(rng, per_barcode=stress.PER_BARCODE):
    """Real barcode cells: spectra, brightness and true pair."""
    sample_map = axes.read_sample_map()
    files = {}
    for path in sorted(glob.glob(str(axes.DATA / "pos_pMuSICs/*.csv"))):
        pair = sample_map[re.search(r"_(S\d+)_", Path(path).name).group(1)]
        key = tuple(sorted(map(axes.FPS.index, pair)))
        files.setdefault(key, []).append((axes.load_spectra(path), total(path)))
    x, bright, truth = [], [], []
    for key, parts in sorted(files.items()):
        cells, totals = (np.concatenate(p) for p in zip(*parts))
        if len(cells) < 2 * axes.MIN_CELLS:
            continue
        pick = rng.permutation(len(cells))[:per_barcode]
        x.append(cells[pick])
        bright.append(totals[pick])
        truth.append(np.full(len(pick), LIBRARY.index(key)))
    return np.vstack(x), np.concatenate(bright), np.concatenate(truth)


def test_blends(rng, pool, totals, refs, n=200):
    """Simulated pairs, scatter scaled back up after averaging (as in the other analyses)."""
    a, b = (np.repeat(PAIRS[:, j], n) for j in (0, 1))
    w = rng.uniform(0.1, 0.9, len(a))
    picks = [np.array([rng.integers(len(pool[k])) for k in column]) for column in (a, b)]
    ca, cb = (np.array([pool[k][i] for k, i in zip(column, pick)]) for column, pick in zip((a, b), picks))
    ta, tb = (np.array([totals[k][i] for k, i in zip(column, pick)]) for column, pick in zip((a, b), picks))
    noise = w[:, None] * (ca - refs[a]) + (1 - w)[:, None] * (cb - refs[b])
    signal = w[:, None] * refs[a] + (1 - w)[:, None] * refs[b]
    x = np.clip(signal + noise / np.sqrt(w**2 + (1 - w) ** 2)[:, None], 0, None)
    return x / x.sum(axis=1, keepdims=True), w * ta + (1 - w) * tb, np.repeat(np.arange(len(LIBRARY)), n)


def prepare(seed):
    """Same split as `stress`; the calibration half is split again into training and threshold cells."""
    singles, totals = load_singles(), load_totals()
    rng, split, cal, test, refs, cal_singles, cal_pairs = stress.prepare(seed, singles)
    cal_totals, test_totals = ([t[part[i]] for t, part in zip(totals, split)] for i in (0, 1))
    cut = [int(0.8 * len(c)) for c in cal]
    fit = ([c[:n] for c, n in zip(cal, cut)], [t[:n] for t, n in zip(cal_totals, cut)])
    held = ([c[n:] for c, n in zip(cal, cut)], [t[n:] for t, n in zip(cal_totals, cut)])

    logs = np.log10(np.concatenate(fit[1]))

    def scale(bright):
        return (np.log10(bright) - logs.mean()) / logs.std()

    one_cal = (np.vstack([c[:500] for c in held[0]]), np.concatenate([t[:500] for t in held[1]]))
    two_cal = test_blends(rng, *held, refs)[:2]

    groups = {"pair, real": load_pairs(rng), "pair, simulated": test_blends(rng, test, test_totals, refs)}
    groups["one protein"] = (
        np.vstack([s[:500] for s in test]), np.concatenate([t[:500] for t in test_totals]),
        np.concatenate([np.full(len(s[:500]), SINGLE + k) for k, s in enumerate(test)]))
    for name, alpha in (("three proteins", 2), ("three proteins, uneven shares", 1)):
        x, bright = stress.make_triples(test, refs, 5000, rng, alpha, test_totals)
        groups[name] = (x, bright, np.full(len(x), REJECT))
    x, bright, truth = groups["three proteins"]
    groups["three proteins, brightness added up"] = (x, 3 * bright, truth)
    return {"rng": rng, "refs": refs, "scale": scale, "fit": fit, "one_cal": one_cal, "two_cal": two_cal,
            "groups": groups, "split": split, "cal_singles": cal_singles, "cal_pairs": cal_pairs}


def run(job):
    seed, variant = job
    with threadpool_limits(1):
        d = prepare(seed)
        refs, scale, groups = d["refs"], d["scale"], d["groups"]
        params = train(np.random.default_rng([seed, VARIANTS.index(variant)]), variant, *d["fit"], refs, scale)
        one = scores(params, variant, *d["one_cal"], refs, scale)
        two = scores(params, variant, *d["two_cal"], refs, scale)
        test = {name: scores(params, variant, x, bright, refs, scale) for name, (x, bright, _) in groups.items()}
        current = {name: stress.fits(x, refs) for name, (x, _, _) in groups.items()} if variant == "base" else None

        rows, barcodes = [], []
        real = groups["pair, real"][2]
        for level_name, level in stress.LEVELS.items():
            limits = calibrate(one, two, level, variant)
            labels = {variant: {name: classify(s, limits) for name, s in test.items()}}
            if current:
                physics = stress.calibrate(d["cal_singles"], d["cal_pairs"], level)
                labels["free mix (no network)"] = {n: stress.classify(f, physics) for n, f in current.items()}
            for method, by_group in labels.items():
                for name, label in by_group.items():
                    rows.append({"seed": seed, "setting": level_name, "method": method, "cells": name,
                                 "correct": np.mean(label == groups[name][2]), "rejected": np.mean(label == REJECT)})
                if current:
                    label = by_group["pair, real"]
                    barcodes += [{"seed": seed, "setting": level_name, "method": method,
                                  "barcode": "+".join(axes.FPS[i] for i in LIBRARY[k]),
                                  "correct": np.mean(label[real == k] == k),
                                  "rejected": np.mean(label[real == k] == REJECT)} for k in np.unique(real)]
        embedding = None
        if seed == 0 and variant == "base":
            embedding = embed(d["rng"], params, groups)
    return rows, barcodes, embedding


def embed(rng, params, groups):
    """The 32-number layer for a sample of test cells."""
    kinds = ("one protein", "pair, simulated", "three proteins", "pair, real")
    hidden, kind, truth = [], [], []
    for name in kinds:
        x, _, y = groups[name]
        if name == "pair, real":
            idx = np.concatenate([np.flatnonzero(y == k)[:100] for k in np.unique(y)])
        else:
            idx = rng.choice(len(x), 2000, replace=False)
        hidden.append(layers(params, features(x[idx]))[0][-1])
        kind += [name] * len(idx)
        truth.append(y[idx])
    return np.vstack(hidden), np.array(kind), np.concatenate(truth)


def plot(hidden, kind, truth, path):
    xy = TSNE(2, perplexity=40, init="pca", random_state=0).fit_transform(hidden)
    fig, ax = plt.subplots(1, 2, figsize=(18, 8.5))
    for name, colour in (("one protein", "tab:blue"), ("pair, simulated", "tab:gray"),
                         ("three proteins", "tab:red"), ("pair, real", "tab:green")):
        hit = kind == name
        ax[0].scatter(*xy[hit].T, s=3, c=colour, alpha=0.45, label=name, linewidths=0)
    ax[0].legend(markerscale=4)
    ax[0].set_title("By kind of cell")
    real = kind == "pair, real"
    ax[1].scatter(*xy[real].T, s=3, c="0.8", linewidths=0, label="other measured pairs")
    marked = {"mTagBFP2+mKate2": "tab:red", "mTFP1+EGFP": "tab:blue", "mTFP1+mClover3": "tab:cyan",
              "CyOFP1+mRuby3": "tab:purple", "mClover3+mPapaya": "tab:green"}
    for name, colour in marked.items():
        pair = tuple(sorted(axes.FPS.index(p) for p in name.split("+")))
        hit = real & (truth == LIBRARY.index(pair))
        ax[1].scatter(*xy[hit].T, s=8, c=colour, label=name, linewidths=0)
    ax[1].legend(markerscale=2)
    ax[1].set_title("Real pair cells, hard barcodes marked")
    for a in ax:
        a.set_xticks([])
        a.set_yticks([])
    fig.suptitle("t-SNE of the network's 32-number embedding (seed 0, cells not used in training)")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    names = [""] * len(kind)
    for i in np.flatnonzero(real):
        names[i] = "+".join(axes.FPS[p] for p in LIBRARY[truth[i]])
    pd.DataFrame({"x": xy[:, 0].round(2), "y": xy[:, 1].round(2), "kind": kind, "barcode": names}).to_csv(
        path.with_suffix(".csv"), index=False)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [(seed, variant) for seed in range(SEEDS) for variant in VARIANTS]
    with get_context("fork").Pool(2) as pool:  # two cores, so the machine stays usable
        results = pool.map(run, jobs, chunksize=1)
    rows = pd.DataFrame([r for part, _, _ in results for r in part])
    table = rows.groupby(["setting", "method", "cells"], sort=False)[["correct", "rejected"]].agg(
        ["mean", "min", "max"])
    table.columns = [c if stat == "mean" else f"{c}_{stat}" for c, stat in table.columns]
    table.to_csv(OUT / "rejection.csv")
    barcodes = pd.DataFrame([r for _, part, _ in results for r in part])
    barcodes.groupby(["setting", "method", "barcode"], sort=False)[["correct", "rejected"]].mean().to_csv(
        OUT / "per_barcode.csv")
    plot(*next(e for _, _, e in results if e is not None), OUT / "embedding.png")
    print(table.correct.unstack().round(3).T.to_string())


if __name__ == "__main__":
    main()
