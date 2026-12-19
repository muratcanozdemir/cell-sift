"""The decoders against Lu et al.'s own pipeline, on the same cells.

Part 1 re-implements their classification (steps 1, 2, 4, 6 and 11 of their code): unmix each cell
against 18 single-protein references and an unstained one, divide by a per-protein threshold, take the
two highest. Part 2 compares how well the methods reject three-protein cells at equal cost in real
pair cells. Lu's pipeline has no reject option, so here a high third score rejects.

Run:  uv run cell-sift compare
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
from scipy.optimize import nnls
from sklearn.model_selection import train_test_split
from threadpoolctl import threadpool_limits

from cell_sift import barcode_axes as axes
from cell_sift import network, paths, stress
from cell_sift.predict_pairs import free_mix_predict
from cell_sift.select_set import LIBRARY

OUT = paths.RESULTS / "compare"
GRID = np.r_[np.arange(0, 1, 0.01), np.arange(1, 10, 0.1)]  # Lu's threshold grid
SPLITS = (42, 47, 888)  # Lu's training splits
SEEDS = 5
KEPT_SINGLE = 0.95  # share of calibration singles every method is set to recognise
LOST = np.r_[0, np.logspace(-4, 0, 81)]  # share of calibration pairs a rejection rule may discard
TARGETS = (0.80, 0.85, 0.90)  # shares of real pair cells read correctly, to compare methods at
TRIPLE_GROUPS = ("three proteins", "three proteins, uneven shares")
LU_SHOWN = "Lu, third / first, no single call"  # in the figure; `matched.csv` has every variant


def unmix(x, refs):
    """Abundance of each reference in each cell (refs: components x channels)."""
    return np.array([nnls(refs.T, cell)[0] for cell in x])


def lu_references(cells, unstained):
    """Unstained median first, then each protein's median with that background taken off."""
    background = np.median(unstained, axis=0)
    return np.vstack([background, *(np.median(c - background, axis=0) for c in cells)])


def lu_thresholds(cells, refs):
    """Per protein, the abundance closest to perfect on the ROC of its own cells (Lu, step 6)."""
    out = []
    for k, x in enumerate(cells):
        share = unmix(x, refs)[:, 1:]
        own, others = share[:, k], np.delete(share, k, axis=1).ravel()
        tpr = np.array([(own >= t).mean() for t in GRID])
        fpr = np.array([(others >= t).mean() for t in GRID])
        out.append(GRID[np.hypot(fpr, 1 - tpr).argmin()])
    return np.array(out)


def lu_scores(x, refs, thresholds):
    """Threshold-scaled abundance of each protein, without the unstained component."""
    return unmix(x, refs)[:, 1:] / thresholds


def top_pair(score):
    """Index in LIBRARY of the two highest-scoring proteins of each cell."""
    two = np.sort(np.argsort(score, axis=1)[:, -2:], axis=1)
    index = {pair: k for k, pair in enumerate(LIBRARY)}
    return np.array([index[int(a), int(b)] for a, b in two])


def by_protein(pattern):
    """Files of the 18 proteins, in protein order."""
    files = sorted(glob.glob(str(axes.DATA / pattern)))
    return [axes.load_raw(f) for f in files if not Path(f).name.startswith("00")]


def lu_published():
    """References and thresholds made the way Lu's code makes them."""
    unstained = axes.load_raw(axes.DATA / "pos_pR_fp/00.unstained.csv")
    refs = lu_references(by_protein("pos_pR_fp/*.csv"), unstained)
    cells = []
    for k, x in enumerate(by_protein("pR_fp_singlets/*.csv")):
        peak = np.flatnonzero(refs[k + 1] >= 0.9 * refs[k + 1].max())[0]
        cells.append(x[x[:, peak] > unstained[:, peak].max()])
    splits = [lu_thresholds([train_test_split(c, test_size=0.3, random_state=s)[0] for c in cells], refs)
              for s in SPLITS]
    return refs, np.round(np.mean(splits, axis=0), 3)


def brightness_ranked(x, spectra, brightness):
    """Unmix unit spectra, then rank proteins by share relative to how bright their reference is."""
    return top_pair(unmix(x, spectra) / brightness)


def replication(networks):
    """Recall of every measured barcode, without rejection: Lu's rule and others on the same cells.

    `networks` holds (parameters, references) of each seed's base network; its recall is their mean.
    """
    refs, thresholds = lu_published()
    # References of the other decoders: median spectrum of each protein's single cells, as in `predict`
    spectra = [axes.load_spectra(f) for f in sorted(glob.glob(str(axes.DATA / "pR_fp_singlets/*.csv")))]
    plain = np.array([np.median(s, axis=0) for s in spectra])
    plain /= plain.sum(axis=1, keepdims=True)

    sample_map = axes.read_sample_map()
    rows = []
    for path in sorted(glob.glob(str(axes.DATA / "pos_pMuSICs/*.csv"))):
        sample = re.search(r"_(S\d+)_", Path(path).name).group(1)
        pair = tuple(sorted(map(axes.FPS.index, sample_map[sample])))
        raw = axes.load_raw(path)
        raw = raw[raw.max(axis=1) >= axes.MIN_PEAK]
        if not len(raw):
            continue
        x, truth = axes.load_spectra(path), LIBRARY.index(pair)
        called = {
            "Lu pipeline": top_pair(lu_scores(raw, refs, thresholds)),
            "Lu pipeline, no thresholds": top_pair(lu_scores(raw, refs, np.ones(18))),
            "unmix all 18, take two largest": top_pair(unmix(x, plain)),
            "unmix all 18, rank by share / brightness": brightness_ranked(x, plain, refs[1:].sum(axis=1)),
            "two-protein fit (free mix)": free_mix_predict(x, plain, LIBRARY),
        }
        # The base network never uses brightness, so none is passed
        net = np.mean([np.mean(network.scores(p, "base", x, None, r, None)["pair"] == truth) for p, r in networks])
        rows.append({"barcode": "+".join(axes.FPS[i] for i in pair), "sample": sample, "cells": len(raw),
                     **{name: np.mean(label == truth) for name, label in called.items()}, "network": net})
    # Lu's order of averaging: repeats of one sample first, then samples of one barcode
    per_file = pd.DataFrame(rows)
    per_sample = per_file.groupby(["barcode", "sample"]).mean()
    per_barcode = per_sample.groupby("barcode").mean()
    per_barcode["cells"] = per_file.groupby("barcode").cells.sum()
    return per_barcode


def curve(labels_at, truth):
    """(share of real pair cells correct, share of each kind of triple rejected) per rejection setting."""
    rows = []
    for lost in LOST:
        label = labels_at(lost)
        rows.append({"lost": lost, "pair_correct": np.mean(label["pair, real"] == truth),
                     **{g: np.mean(label[g] == stress.REJECT) for g in TRIPLE_GROUPS}})
    return rows


def score_curve(second, third, pair, one, single_limit, two_cal_third, truth):
    """Curve of a method that calls one protein on a low `second` and rejects on a high `third`."""
    def labels_at(lost):
        limit = np.quantile(two_cal_third, 1 - lost)
        out = {}
        for g in pair:
            single = second[g] <= single_limit
            label = np.where(single, stress.SINGLE + one[g], pair[g])
            out[g] = np.where(~single & (third[g] > limit), stress.REJECT, label)
        return out
    return curve(labels_at, truth)


def run(seed):
    with threadpool_limits(1):
        d = network.prepare(seed)
        refs, scale, groups = d["refs"], d["scale"], d["groups"]
        names = ("pair, real", *TRIPLE_GROUPS)
        truth = groups["pair, real"][2]

        # Free mix, with the rules of `stress`
        fitted = {g: stress.fits(groups[g][0], refs) for g in names}

        def free_at(lost):
            limits = stress.calibrate(d["cal_singles"], d["cal_pairs"], (KEPT_SINGLE, lost))
            return {g: stress.classify(f, limits) for g, f in fitted.items()}

        curves = {"free mix": curve(free_at, truth)}

        # The base network, trained as in `network`
        params = network.train(np.random.default_rng([seed, 0]), "base", *d["fit"], refs, scale)

        def net(x, bright):
            return network.scores(params, "base", x, bright, refs, scale)

        one_cal, two_cal = net(*d["one_cal"]), net(*d["two_cal"])
        s = {g: net(*groups[g][:2]) for g in names}
        curves["network"] = score_curve(
            *({g: s[g][key] for g in names} for key in ("second", "third", "pair", "one")),
            np.quantile(one_cal["second"], KEPT_SINGLE), two_cal["third"], truth)

        # Lu's scores, with references and thresholds from the same calibration cells as the others.
        # Their rule works on intensities, so each spectrum is scaled back by the cell's brightness.
        singles, totals = network.load_singles(), network.load_totals()
        cal = [x[half] * t[half][:, None] for x, t, (half, _) in zip(singles, totals, d["split"])]
        lu_refs = lu_references(cal, axes.load_raw(axes.DATA / "pos_pR_fp/00.unstained.csv"))
        thresholds = lu_thresholds(cal, lu_refs)

        def lu(x, bright):
            return lu_scores(x * bright[:, None], lu_refs, thresholds)

        lu_one, lu_two = lu(*d["one_cal"]), lu(*d["two_cal"])
        lu_test = {g: lu(*groups[g][:2]) for g in names}
        ranked = {g: np.sort(v, axis=1) for g, v in lu_test.items()}
        cal_ranked = [np.sort(v, axis=1) for v in (lu_one, lu_two)]
        pair = {g: top_pair(v) for g, v in lu_test.items()}
        one = {g: v.argmax(axis=1) for g, v in lu_test.items()}
        # Their pipeline has no such rules, so try several and report their best: three forms of the third
        # score, each with and without the single-protein call (without it, no cell is ever called single)
        forms = {"third": lambda r, k: r[:, -k],
                 "third / first": lambda r, k: r[:, -k] / np.maximum(r[:, -1], 1e-12),
                 "third / second": lambda r, k: r[:, -k] / np.maximum(r[:, -2], 1e-12) if k == 3 else r[:, -k]}
        for form, value in forms.items():
            single_limit = np.quantile(value(cal_ranked[0], 2), KEPT_SINGLE)
            for suffix, limit in (("", single_limit), (", no single call", -np.inf)):
                curves[f"Lu, {form}{suffix}"] = score_curve(
                    {g: value(r, 2) for g, r in ranked.items()}, {g: value(r, 3) for g, r in ranked.items()},
                    pair, one, limit, value(cal_ranked[1], 3), truth)
    return [{"seed": seed, "method": m, **row} for m, rows in curves.items() for row in rows], (params, refs)


def matched(curves):
    """Share of triples rejected by each method when it reads a given share of real pair cells right."""
    rows = []
    for (seed, method), c in curves.groupby(["seed", "method"], sort=False):
        c = c.sort_values("pair_correct")
        for target in TARGETS:
            for group in TRIPLE_GROUPS:
                # NaN where the method never gets that many pair cells right
                value = np.interp(target, c.pair_correct, c[group], right=np.nan)
                rows.append({"seed": seed, "method": method, "pair_correct": target, "cells": group,
                             "rejected": value})
    table = pd.DataFrame(rows).groupby(["cells", "pair_correct", "method"], sort=False).rejected
    out = table.agg(["mean", "min", "max"])
    out["seeds"] = table.count()
    return out


def plot(mean, path):
    fig, ax = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    mean = mean[~mean.method.str.startswith("Lu") | (mean.method == LU_SHOWN)]
    for a, group in zip(ax, TRIPLE_GROUPS):
        for method, c in mean.groupby("method", sort=False):
            a.plot(c.pair_correct, c[group], label=method)
        a.set_title(group)
        a.set_xlabel("real pair cells read correctly")
        a.set_xlim(0.5, 1)
    ax[0].set_ylabel("three-protein cells rejected")
    ax[0].legend()
    fig.tight_layout()
    fig.savefig(path, dpi=130)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with get_context("fork").Pool(2) as pool:  # two cores, so the machine stays usable
        parts, networks = zip(*pool.map(run, range(SEEDS), chunksize=1))
    with threadpool_limits(1):
        per_barcode = replication(networks)
    per_barcode.to_csv(OUT / "replication.csv")
    print(f"{len(per_barcode)} barcodes, no rejection")
    print(per_barcode.drop(columns="cells").agg(["mean", "median", "min"]).T.round(3).to_string())

    curves = pd.DataFrame([row for part in parts for row in part])
    mean = curves.groupby(["method", "lost"], sort=False)[["pair_correct", *TRIPLE_GROUPS]].mean().reset_index()
    mean.to_csv(OUT / "curves.csv", index=False)
    table = matched(curves)
    table.to_csv(OUT / "matched.csv")
    plot(mean, OUT / "curves.png")
    print(table.round(3).to_string())


if __name__ == "__main__":
    main()
