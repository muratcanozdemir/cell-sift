"""Does the reject option work on real cells with several fluorescent markers?

StoichRNA's logic-gate runs (CytoFLEX S, 13 fluorescence channels, four markers) have single-colour tubes,
two-colour tubes and samples that received up to four. The free-mix decoder and a small network learn
only from blends of single-colour cells. Not Lu's proteins, and far fewer of them.

Run:  ./fetch_data.sh stoich && uv run cell-sift stoich
"""

import itertools
import zipfile
from multiprocessing import get_context

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from threadpoolctl import threadpool_limits

from cell_sift import fcs, paths

DATA = paths.DATA / "stoichrna/Figure_6_logic_gates.zip"
OUT = paths.RESULTS / "stoich"
RUNS = ("NOR", "NAND")
SEEDS = 3
MARKERS = ("BFP", "GFP", "RFP", "iRFP")
MAIN_CHANNEL = ("PB450-A", "FITC-A", "ECD-A", "APC-A700-A")  # used for gating only
# Which tube holds which colour is inferred from its channel pattern; the record does not say
ONE_COLOUR = ("Tube2", "Tube5", "Tube4", "Tube3")
TWO_COLOURS = {"Tube6": (0, 3), "Tube7": (0, 2), "Tube8": (2, 3)}
SUBSETS = {k: list(itertools.combinations(range(4), k)) for k in (1, 2, 3)}
PAIRS = SUBSETS[2]
SINGLE, REJECT = len(PAIRS), -1
# Share of calibration singles recognised, share of calibration blends each rule may reject
LEVELS = {"lenient": (0.95, 0.01), "strict": (0.99, 0.05)}


def load(run):
    """Fluorescence areas of every tube of one run, and the channel names."""
    out = {}
    with zipfile.ZipFile(DATA) as z:
        for name in z.namelist():
            if f"{run}_" in name and name.endswith(".fcs") and "__MACOSX" not in name:
                x, channels = fcs.read(z.read(name))
                keep = [i for i, c in enumerate(channels) if c.endswith("-A") and not c.startswith(("FSC", "SSC"))]
                out[name.split("/")[-1][:-4]] = x[:, keep]
    return out, [channels[i] for i in keep]


def spectra(x):
    x = np.clip(x, 0, None)
    return x / x.sum(axis=1, keepdims=True)


def compensation(singles, main):
    """Matrix that turns the main channels into one amount per marker, from the single-colour cells."""
    spill = np.array([np.median(s[:, main], axis=0) for s in singles])
    return np.linalg.inv(spill / np.diag(spill)[:, None])


def fits(x, refs):
    """Per cell: squared misfit of the best fit with one, two and three markers."""
    r = {k: np.array([[nnls(refs[list(s)].T, cell)[1] ** 2 for s in SUBSETS[k]] for cell in x]) for k in SUBSETS}
    return {"r1": r[1].min(axis=1), "r2": r[2].min(axis=1), "r3": r[3].min(axis=1), "k1": r[1].argmin(axis=1),
            "k2": r[2].argmin(axis=1), "norm2": (x * x).sum(axis=1)}


def free_mix_labels(f, limits):
    """A pair index, SINGLE + marker, or REJECT, from how well one, two and three markers fit."""
    single = f["r2"] / f["r1"] >= limits[0]
    reject = (f["r2"] / f["norm2"] > limits[1]) | (~single & (f["r3"] / f["r2"] < limits[2]))
    return np.where(reject, REJECT, np.where(single, SINGLE + f["k1"], f["k2"]))


def free_mix_limits(singles, pairs, level):
    caught, lost = level
    return (np.quantile(singles["r2"] / singles["r1"], 1 - caught), np.quantile(pairs["r2"] / pairs["norm2"], 1 - lost),
            np.quantile(pairs["r3"] / pairs["r2"], lost))


def blends(rng, pool, count):
    """Blend one, two or three single-colour spectra per cell, as `count` says."""
    n = len(count)
    members = np.argsort(rng.random((n, 4)), axis=1)[:, :3]
    w = rng.dirichlet([2, 2, 2], n)
    two = rng.uniform(0.05, 0.95, n)
    w[count == 2] = np.column_stack([two, 1 - two, 0 * two])[count == 2]
    w[count == 1] = [1, 0, 0]
    x, present = np.zeros((n, pool[0].shape[1])), np.zeros((n, 4), bool)
    for j in range(3):
        for marker in range(4):
            hit = (j < count) & (members[:, j] == marker)
            x[hit] += w[hit, j, None] * pool[marker][rng.integers(len(pool[marker]), size=hit.sum())]
            present[hit, marker] = True
    return x, present


def train(rng, pool, steps=8000, batch=256):
    """One output per marker, three hidden layers. Returns a function from spectra to those outputs."""
    sizes = (pool[0].shape[1], 128, 128, 32, 4)
    params = []
    for i, o in zip(sizes[:-1], sizes[1:]):
        params += [(rng.standard_normal((i, o)) * np.sqrt(2 / i)).astype(np.float32), np.zeros(o, np.float32)]
    m, v = [0 * p for p in params], [0 * p for p in params]

    def layers(x):
        acts = [(np.sqrt(x) * 4).astype(np.float32)]
        for k in range(3):
            acts.append(np.maximum(acts[-1] @ params[2 * k] + params[2 * k + 1], 0))
        return acts, acts[-1] @ params[6] + params[7]

    for t in range(1, steps + 1):
        x, present = blends(rng, pool, rng.choice([1, 2, 3], batch, p=[0.25, 0.5, 0.25]))
        acts, z = layers(x)
        d = ((1 / (1 + np.exp(-np.clip(z, -30, 30))) - present) / batch).astype(np.float32)
        grads = [None] * len(params)
        for k in range(3, -1, -1):
            grads[2 * k], grads[2 * k + 1] = acts[k].T @ d, d.sum(axis=0)
            if k:
                d = (d @ params[2 * k].T) * (acts[k] > 0)
        rate = 2e-3 * 0.5 * (1 + np.cos(np.pi * t / steps))
        for k, grad in enumerate(grads):
            m[k] = 0.9 * m[k] + 0.1 * grad
            v[k] = 0.999 * v[k] + 0.001 * grad**2
            params[k] -= rate * (m[k] / (1 - 0.9**t)) / (np.sqrt(v[k] / (1 - 0.999**t)) + 1e-8)
    return lambda x: layers(x)[1]


def net_scores(z):
    ranked = np.sort(z, axis=1)[:, ::-1]
    return {"second": ranked[:, 1], "third": ranked[:, 2], "one": z.argmax(axis=1),
            "pair": np.array([z[:, list(p)].sum(axis=1) for p in PAIRS]).argmax(axis=0)}


def net_labels(s, limits):
    single = s["second"] <= limits[0]
    reject = ~single & (s["third"] > limits[1])
    return np.where(reject, REJECT, np.where(single, SINGLE + s["one"], s["pair"]))


def run(job):
    name, seed = job
    with threadpool_limits(1):
        tubes, channels = load(name)
        rng = np.random.default_rng(seed)
        blank = tubes["NTF"]  # untransfected cells
        background, cut = np.median(blank, axis=0), np.quantile(blank, 0.999, axis=0)

        def bright(x):
            return x[(x > cut).any(axis=1)] - background

        def pick(x, n):
            return x[rng.permutation(len(x))[:n]]

        singles = [bright(tubes[t]) for t in ONE_COLOUR]
        halves = [np.array_split(rng.permutation(spectra(s)), 2) for s in singles]
        cut80 = [int(0.8 * len(h[0])) for h in halves]
        fit_cells = [h[0][:n] for h, n in zip(halves, cut80)]
        held = [h[0][n:] for h, n in zip(halves, cut80)]
        test = [h[1] for h in halves]
        refs = np.array([np.median(h[0], axis=0) for h in halves])
        refs /= refs.sum(axis=1, keepdims=True)

        # Gating: a marker is present if its compensated amount beats 99.9% of cells that lack it
        main = [channels.index(c) for c in MAIN_CHANNEL]
        unmix = compensation(singles, main)
        lacking = [np.vstack([blank - background] + [tubes[ONE_COLOUR[q]] - background for q in range(4) if q != p])
                   for p in range(4)]
        threshold = np.array([np.quantile(lacking[p][:, main] @ unmix[:, p], 0.999) for p in range(4)])

        def gate(x):
            return x[:, main] @ unmix > threshold

        ones = [pick(t, 500) for t in test]
        groups = {"one colour": (np.vstack(ones), np.concatenate(
            [np.full(len(x), SINGLE + k) for k, x in enumerate(ones)]))}
        gated, every, truth = [], [], []
        for tube, pair in TWO_COLOURS.items():
            x = pick(bright(tubes[tube]), 1500)
            both = gate(x)[:, list(pair)].all(axis=1)
            every.append(spectra(x))
            gated.append(spectra(x[both]))
            truth.append(np.full(both.sum(), PAIRS.index(pair)))
        groups["two colours, gated"] = (np.vstack(gated), np.concatenate(truth))
        # Truth here needs no gating: these tubes cannot hold a third marker, so any rejection is wrong
        groups["two-colour tubes, every bright cell"] = (np.vstack(every), None)
        sample = bright(np.vstack([tubes[k] for k in sorted(tubes) if k.startswith(f"{name}-")]))
        count = gate(sample).sum(axis=1)
        for n, label in ((3, "three markers, gated"), (4, "four markers, gated")):
            x = pick(sample[count == n], 3000)
            groups[label] = (spectra(x), np.full(len(x), REJECT))
        x, present = blends(rng, test, np.full(3000, 2))
        groups["two colours, simulated"] = (x, np.array([PAIRS.index(tuple(np.flatnonzero(p))) for p in present]))
        groups["three markers, simulated"] = (blends(rng, test, np.full(3000, 3))[0], np.full(3000, REJECT))

        net = train(np.random.default_rng([seed, 1]), fit_cells)
        one_cal = np.vstack([pick(h, 800) for h in held])
        two_cal = blends(rng, held, np.full(3000, 2))[0]
        f1, f2 = fits(one_cal, refs), fits(two_cal, refs)
        o1, o2 = net_scores(net(one_cal)), net_scores(net(two_cal))
        fitted = {n: fits(x, refs) for n, (x, _) in groups.items()}
        scored = {n: net_scores(net(x)) for n, (x, _) in groups.items()}

        rows = []
        for level_name, level in LEVELS.items():
            free = free_mix_limits(f1, f2, level)
            limits = (np.quantile(o1["second"], level[0]), np.quantile(o2["third"], 1 - level[1]))
            labels = {"free mix": {n: free_mix_labels(f, free) for n, f in fitted.items()},
                      "network": {n: net_labels(s, limits) for n, s in scored.items()}}
            for method, by_group in labels.items():
                for group, label in by_group.items():
                    answer = groups[group][1]
                    rows.append({"run": name, "seed": seed, "setting": level_name, "method": method, "cells": group,
                                 "n": len(label), "correct": np.nan if answer is None else np.mean(label == answer),
                                 "rejected": np.mean(label == REJECT)})
        gating = [{"run": name, "seed": seed, "markers": n, "sample_cells": int((count == n).sum())} for n in range(5)]
    return rows, gating


def main():
    if not DATA.is_file():
        print("stoich skipped: run ./fetch_data.sh stoich (1.1 GB)")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [(r, seed) for r in RUNS for seed in range(SEEDS)]
    with get_context("fork").Pool(2) as pool:  # two cores, so the machine stays usable
        results = pool.map(run, jobs)
    rows = pd.DataFrame([r for part, _ in results for r in part])
    table = rows.groupby(["run", "setting", "method", "cells"], sort=False)[["n", "correct", "rejected"]].mean()
    table.to_csv(OUT / "rejection.csv")
    gating = pd.DataFrame([g for _, part in results for g in part])
    gating[gating.seed == 0].drop(columns="seed").to_csv(OUT / "gating.csv", index=False)
    print(table.round(3).to_string())


if __name__ == "__main__":
    main()
