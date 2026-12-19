"""Why does the reject option discard so many real pair cells? Look at what the pair fit leaves over.

For each barcode the mean leftover spectrum is used as one extra component, learned three ways: from
half of the barcode's own cells, from one of its files, or from the other barcodes sharing a protein.

Run:  uv run cell-sift leftover
"""

import functools
import glob
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from cell_sift import barcode_axes as axes
from cell_sift import paths, stress
from cell_sift.select_set import LIBRARY, load_singles

OUT = paths.RESULTS / "stress"
SEEDS = 3
PER_FILE = 300


def load_files(rng):
    """Bright cells of every barcode file as spectra, keyed by pair."""
    sample_map = axes.read_sample_map()
    files = {}
    for path in sorted(glob.glob(str(axes.DATA / "pos_pMuSICs/*.csv"))):
        pair = sample_map[re.search(r"_(S\d+)_", Path(path).name).group(1)]
        x = axes.load_spectra(path)
        if len(x):
            key = tuple(sorted(map(axes.FPS.index, pair)))
            files.setdefault(key, []).append(x[rng.permutation(len(x))[:PER_FILE]])
    return dict(sorted(files.items()))


def mean_leftover(x, refs, pair):
    """Average of what remains after fitting each cell with the pair's two references."""
    a = refs[list(pair)].T
    share = np.clip(x @ np.linalg.pinv(a).T, 0, None)
    return (x - share @ a.T).mean(axis=0)


def borrowed(offsets, refs, pair):
    """One extra component per protein of `pair`, from the other barcodes that contain it."""
    out = []
    for protein in pair:
        others = [e for q, e in offsets.items() if protein in q and q != pair]
        if others:
            e = np.clip(np.mean(others, axis=0), 0, None)
            if e.sum() > 0:
                out.append(e / np.linalg.norm(e) * np.linalg.norm(refs[protein]))
    return out


def refit(x, refs, pair, extras, residual):
    """Squared misfit when a cell may also use the extra components. Never worse than without."""
    if not extras:
        return residual
    a = np.column_stack([*refs[list(pair)], *extras])
    return np.minimum(residual, [nnls(a, cell)[1] ** 2 for cell in x])


def third_rule(f, residual, limit):
    """The reject rule that does the damage: a third protein explains much more than the pair."""
    return (f["r2"] / f["r1"] < limit["single"]) & (f["r3"] / residual < limit["third"])


def own_extra(train, refs, pair):
    """One extra component: the barcode's own mean leftover in the cells `train`."""
    e = mean_leftover(train, refs, pair)
    return [e / np.linalg.norm(e) * np.linalg.norm(refs[pair[0]])]


def rejected_after(x, f, plain, refs, pair, limits, rows, extras):
    """Share of `rows` still rejected once the barcode's own pair may use `extras`."""
    part = {k: v[rows] for k, v in f.items()}
    new = refit(x[rows], refs, pair, extras, part["r2"])
    return (plain[rows] & third_rule(part, new, limits)).mean()


def run_seed(seed, singles):
    rng, _, _, test, refs, cal_singles, cal_pairs = stress.prepare(seed, singles)
    limits = stress.calibrate(cal_singles, cal_pairs, stress.LEVELS["lenient"])
    files = load_files(rng)
    offsets = {pair: mean_leftover(np.vstack(v), refs, pair) for pair, v in files.items()}

    rows = []
    for pair, parts in files.items():
        x = np.vstack(parts)
        f = stress.fits(x, refs)
        plain = third_rule(f, f["r2"], limits)
        left = x - np.clip(x @ np.linalg.pinv(refs[list(pair)].T).T, 0, None) @ refs[list(pair)]
        row = {"seed": seed, "barcode": "+".join(axes.FPS[i] for i in pair), "cells": len(x),
               # 1 when every cell's leftover points the same way, near 0 for pure noise
               "consistency": np.linalg.norm(left.mean(axis=0)) / np.sqrt((left**2).sum(axis=1).mean()),
               "rejected": plain.mean()}

        order = rng.permutation(len(x))
        first, second = order[: len(x) // 2], order[len(x) // 2:]
        row["own_other_half_before"] = plain[second].mean()
        after = functools.partial(rejected_after, x, f, plain, refs, pair, limits)
        row["own_other_half_after"] = after(second, own_extra(x[first], refs, pair))
        if len(parts) > 1:
            rest = np.arange(len(parts[0]), len(x))
            row["own_other_file_before"] = plain[rest].mean()
            row["own_other_file_after"] = after(rest, own_extra(parts[0], refs, pair))
        row["borrowed_after"] = after(np.arange(len(x)), borrowed(offsets, refs, pair))
        rows.append(row)

    # Does borrowing also let three-protein cells through?
    triples = stress.make_triples(test, refs, 3000, rng)
    f = stress.fits(triples, refs)
    single, misfit, third = stress.rules(f, limits)
    new = f["r2"].copy()
    for k in np.unique(f["k2"]):
        hit = f["k2"] == k
        new[hit] = refit(triples[hit], refs, LIBRARY[k], borrowed(offsets, refs, LIBRARY[k]), new[hit])
    three = {"seed": seed, "three_rejected": (misfit | third).mean(),
             "three_rejected_borrowed": (misfit | (third & third_rule(f, new, limits))).mean()}
    return rows, three


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    singles = load_singles()
    rows, threes = [], []
    for seed in range(SEEDS):
        r, three = run_seed(seed, singles)
        rows += r
        threes.append(three)
    rows = pd.DataFrame(rows)
    per = rows.drop(columns="seed").groupby("barcode", sort=False).mean().sort_values("rejected", ascending=False)
    per.to_csv(OUT / "leftover.csv")

    # Per seed, weighted by the number of cells behind each share
    def overall(column, share=1.0):
        got = rows.dropna(subset=[column])
        weight = got.cells * share
        return (got[column] * weight).groupby(got.seed).sum() / weight.groupby(got.seed).sum()

    summary = pd.DataFrame({
        "no correction": overall("rejected"),
        "own, other half: before": overall("own_other_half_before"),
        "own, other half: after": overall("own_other_half_after"),
        "own, other file: before": overall("own_other_file_before"),
        "own, other file: after": overall("own_other_file_after"),
        "borrowed from other barcodes": overall("borrowed_after"),
        "three proteins rejected": pd.Series([t["three_rejected"] for t in threes]),
        "three proteins rejected, borrowed": pd.Series([t["three_rejected_borrowed"] for t in threes]),
    }).agg(["mean", "min", "max"]).T
    summary.to_csv(OUT / "leftover_summary.csv", index_label="measure")
    top = per.rejected * per.cells
    print(summary.round(3).to_string())
    print(f"worst 10 barcodes hold {top.nlargest(10).sum() / top.sum():.0%} of the third-rule rejections")
    print(per.head(12).round(2).to_string())


if __name__ == "__main__":
    main()
