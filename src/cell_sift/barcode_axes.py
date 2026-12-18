"""Centre, spread and pairwise overlap of Lu et al. (2025) barcodes in 48 detector channels.

Run:  uv run cell-sift axes
"""

import glob
import itertools
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import nnls

from cell_sift import paths

DATA = paths.DATA / "lu_repo/csv_files"
OUT = paths.RESULTS / "axes"

CHANNELS = [f"{laser}{i}-A" for laser, n in (("V", 16), ("B", 14), ("YG", 10), ("R", 8)) for i in range(1, n + 1)]
MIN_PEAK = 14_000  # the cutoff in Lu's Step11 code (the paper text says 10^4)
MIN_CELLS = 50  # fewer cells than this in a training or test half: not scored
MAX_CELLS = 2000  # per file, so the largest runs do not dominate
RIDGE = 1e-2  # added to each covariance, as a fraction of the mean channel variance
FPS = ("EBFP2 mTagBFP2 mT-Sapphire mAmetrine mCerulean3 LSSmOrange mBeRFP mTFP1 EGFP "
       "CyOFP1 mClover3 mVenus mPapaya mOrange2 mRuby3 mKate2 mCardinal miRFP670").split()


def read_sample_map():
    """Sample id (S12) -> (first protein, second protein), from the sequencing spreadsheet."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    z = zipfile.ZipFile(DATA / "Sequencing_Results_PlasmidSaurus/summary of sequencing results of pMuSICs.xlsx")
    strings = ["".join(t.text or "" for t in si.iter(ns + "t"))
               for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(ns + "si")]
    out = {}
    for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(ns + "row"):
        vals = []
        for c in row.findall(ns + "c"):
            v = c.find(ns + "v")
            if v is not None:
                vals.append(strings[int(v.text)] if c.get("t") == "s" else v.text)
        if vals and vals[0].startswith("pMuSIC_S"):
            a, b = (int(float(x)) for x in vals[1:3])
            out[vals[0].split("_")[1]] = (FPS[a - 1], FPS[b - 1])
    return out


def load_raw(path):
    return pd.read_csv(path, usecols=CHANNELS)[CHANNELS].to_numpy(float)


def load_spectra(path, background=0):
    """Bright cells of one file as spectra that each sum to 1 (removes expression level).

    `background` (per channel, e.g. autofluorescence) is subtracted after the brightness cutoff.
    """
    x = load_raw(path)
    x = x[x.max(axis=1) >= MIN_PEAK]
    x = np.clip(x - background, 0, None)
    return x / x.sum(axis=1, keepdims=True)


def split_halves(files, rng, orders=None):
    """Two halves of one barcode's cells. Whole files stay together when there are several.

    `orders` gives each file's protein order. If the halves have no order in common, the split is
    labelled "opposite orders": it compares two constructs, not two runs of one.
    """
    orders = [o for f, o in zip(files, orders or [None] * len(files)) if len(f)]
    files = [f for f in files if len(f)]
    if len(files) >= 2:
        order = sorted(range(len(files)), key=lambda i: -len(files[i]))
        halves, seen = [[], []], [set(), set()]
        for i in order:  # give each file to the smaller half
            h = int(sum(map(len, halves[1])) < sum(map(len, halves[0])))
            halves[h].append(files[i])
            seen[h].add(orders[i])
        a, b = (np.vstack(h) for h in halves)
        if min(len(a), len(b)) >= MIN_CELLS:
            mixed = orders[0] is None or seen[0] & seen[1]
            return a, b, "separate files" if mixed else "opposite orders"
    x = rng.permutation(np.vstack(files))
    return x[: len(x) // 2], x[len(x) // 2:], "same file(s)"


def gaussian_scores(train, test):
    """One Gaussian per barcode with its own covariance: scatter differs a lot between barcodes.

    A single shared covariance was tried first and misread tight barcodes (mAmetrine+EGFP: 4% recall).
    """
    dim = train[0].shape[1]
    covs = [np.cov(t, rowvar=False) for t in train]
    ridge = RIDGE * np.mean([np.trace(c) / dim for c in covs]) * np.eye(dim)
    scores = []
    for t, cov in zip(train, covs):
        low = np.linalg.cholesky(cov + ridge)
        inv = np.linalg.inv(low)
        logdet = 2 * np.log(np.diag(low)).sum()
        scores.append([-(((x - t.mean(axis=0)) @ inv.T) ** 2).sum(axis=1) - logdet for x in test])
    return [np.column_stack(per_test) for per_test in zip(*scores)]


def recalls(halves):
    """Per-class recall, training on one half and testing on the other, both ways round."""
    total = 0
    for tr, te in ((0, 1), (1, 0)):
        scores = gaussian_scores([h[tr] for h in halves], [h[te] for h in halves])
        total = total + np.array([(s.argmax(axis=1) == k).mean() for k, s in enumerate(scores)])
    return total / 2


def cosine_distance(a, b):
    return 1 - a @ b / (np.linalg.norm(a) * np.linalg.norm(b))


def repeat_distances(by_order):
    """Centre distances between files of the same construct. The two protein orders are never compared."""
    return [cosine_distance(u.mean(axis=0), v.mean(axis=0))
            for group in by_order.values()
            for u, v in itertools.combinations([f for f in group if len(f) >= MIN_CELLS], 2)]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    sample_map = read_sample_map()

    files, orders = {}, {}
    for path in sorted(glob.glob(str(DATA / "pos_pMuSICs/*.csv"))):
        pair = sample_map[re.search(r"_(S\d+)_", Path(path).name).group(1)]
        x = load_spectra(path)
        if len(x) > MAX_CELLS:
            x = x[rng.choice(len(x), MAX_CELLS, replace=False)]
        key = "+".join(sorted(pair, key=FPS.index))
        files.setdefault(key, []).append(x)
        orders.setdefault(key, {}).setdefault("-".join(pair), []).append(x)

    refs = {}
    for path in sorted(glob.glob(str(DATA / "pR_fp_singlets/*.csv"))):
        number = int(Path(path).name.split(".")[0])
        refs[FPS[number - 1]] = np.median(load_spectra(path), axis=0)

    names, halves, how = [], [], []
    for key in sorted(files, key=lambda k: [FPS.index(p) for p in k.split("+")]):
        labelled = [(x, order) for order, group in orders[key].items() for x in group]
        a, b, mode = split_halves(files[key], rng, [next(o for y, o in labelled if y is x) for x in files[key]])
        if min(len(a), len(b)) < MIN_CELLS:
            print(f"skipped {key}: only {len(a) + len(b)} bright cells")
            continue
        names.append(key)
        halves.append((a, b))
        how.append(mode)

    centres = np.array([np.vstack(h).mean(axis=0) for h in halves])
    pd.DataFrame(centres, index=names, columns=CHANNELS).to_csv(OUT / "centres.csv", index_label="barcode")

    n = len(names)
    acc = np.full((n, n), np.nan)
    pairs = []
    for i, j in itertools.combinations(range(n), 2):
        acc[i, j] = acc[j, i] = recalls([halves[i], halves[j]]).mean()
        pairs.append((names[i], names[j], acc[i, j], cosine_distance(centres[i], centres[j]),
                      how[i] == how[j] == "separate files"))
    pairs = pd.DataFrame(pairs, columns=["a", "b", "balanced_accuracy", "centre_distance", "both_file_split"])
    pairs.sort_values("balanced_accuracy").to_csv(OUT / "pairs.csv", index=False)

    all_way = recalls(halves)
    rows = []
    for i, key in enumerate(names):
        x = np.vstack(halves[i])
        unit = centres[i] / np.linalg.norm(centres[i])
        spread = np.median(1 - (x @ unit) / np.linalg.norm(x, axis=1))
        nearest = int(np.nanargmin(acc[i]))
        # How much of the measured centre each protein's single-protein spectrum explains
        weights, _ = nnls(np.array([refs[p] for p in key.split("+")]).T, centres[i])
        repeats = repeat_distances(orders[key])
        rows.append({
            "barcode": key, "cells": len(x), "files": len(files[key]), "split": how[i],
            "spread": spread, "recall_among_all": all_way[i],
            "most_confused_with": names[nearest], "that_pair_accuracy": acc[i, nearest],
            "min_protein_share": weights.min() / weights.sum(),
            "max_repeat_distance": max(repeats, default=np.nan),
            "nearest_centre_distance": min(cosine_distance(centres[i], c) for k, c in enumerate(centres) if k != i),
        })
    per = pd.DataFrame(rows)
    per.to_csv(OUT / "per_barcode.csv", index=False)

    order_rows = []
    for by_order in orders.values():
        if len(by_order) == 2:
            (o1, f1), (o2, f2) = by_order.items()
            u, v = np.vstack(f1), np.vstack(f2)
            if min(len(u), len(v)) >= MIN_CELLS:
                order_rows.append((o1, o2, cosine_distance(u.mean(axis=0), v.mean(axis=0))))
    pd.DataFrame(order_rows, columns=["order_1", "order_2", "centre_distance"]).to_csv(
        OUT / "orders.csv", index=False)

    fig, ax = plt.subplots(figsize=(13, 11))
    im = ax.imshow(acc, vmin=0.5, vmax=1, cmap="viridis")
    ax.set_xticks(range(n), names, rotation=90, fontsize=6)
    ax.set_yticks(range(n), names, fontsize=6)
    ax.set_title("Pairwise balanced accuracy (0.5 = indistinguishable)")
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(OUT / "overlap.png", dpi=150)

    print(f"{n} barcodes, {(per.split == 'separate files').sum()} split by file, {len(pairs)} pairs")
    for t in (0.75, 0.9, 0.95, 0.99):
        print(f"pairs below {t}: {(pairs.balanced_accuracy < t).sum()}")
    print(f"all-way mean recall: {all_way.mean():.3f}")
    for mode, g in per.groupby("split"):
        print(f"  {mode}: n={len(g)} mean recall {g.recall_among_all.mean():.3f}")
    print(pairs.nsmallest(12, "balanced_accuracy").to_string(index=False))
    print(per.nsmallest(12, "recall_among_all")[
        ["barcode", "split", "recall_among_all", "most_confused_with", "that_pair_accuracy",
         "min_protein_share", "max_repeat_distance", "nearest_centre_distance"]].to_string(index=False))
    rep = per.dropna(subset=["max_repeat_distance"])
    print(f"barcodes with same-order repeats: {len(rep)}; repeat distance exceeds nearest-barcode distance in "
          f"{(rep.max_repeat_distance > rep.nearest_centre_distance).sum()}")
    print(pd.DataFrame(order_rows).to_string(index=False))


if __name__ == "__main__":
    main()
