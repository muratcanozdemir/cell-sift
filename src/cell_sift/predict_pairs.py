"""Can Lu's two-protein barcodes be placed and decoded from single-protein spectra alone?

Run:  uv run cell-sift predict
"""

import glob
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from cell_sift import barcode_axes as axes
from cell_sift import paths

OUT = paths.RESULTS / "predict"


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def autofluorescence():
    """Median raw signal of unstained cells, per channel."""
    return np.median(axes.load_raw(axes.DATA / "pos_pR_fp/00.unstained.csv"), axis=0)


def load(background=0, seed=0):
    """Cells per unordered pair, and per protein its reference spectrum and median brightness."""
    rng = np.random.default_rng(seed)
    sample_map = axes.read_sample_map()
    cells = {}
    for path in sorted(glob.glob(str(axes.DATA / "pos_pMuSICs/*.csv"))):
        pair = sample_map[re.search(r"_(S\d+)_", Path(path).name).group(1)]
        x = axes.load_spectra(path, background)
        if len(x) > axes.MAX_CELLS:
            x = x[rng.choice(len(x), axes.MAX_CELLS, replace=False)]
        cells.setdefault(tuple(sorted(map(axes.FPS.index, pair))), []).append(x)
    cells = {k: np.vstack(v) for k, v in sorted(cells.items())}
    cells = {k: v for k, v in cells.items() if len(v) >= 2 * axes.MIN_CELLS}

    refs, brightness = np.zeros((18, 48)), np.zeros(18)
    for path in glob.glob(str(axes.DATA / "pR_fp_singlets/*.csv")):
        k = int(Path(path).name.split(".")[0]) - 1
        raw = pd.read_csv(path, usecols=axes.CHANNELS)[axes.CHANNELS].to_numpy(float)
        brightness[k] = np.median(np.clip(raw[raw.max(axis=1) >= axes.MIN_PEAK], 0, None).sum(axis=1))
        refs[k] = np.median(axes.load_spectra(path, background), axis=0)
    assert np.all(brightness > 0), "a single-protein file is missing"
    return cells, refs / refs.sum(axis=1, keepdims=True), brightness


def mix(refs, pair, share):
    """Spectrum of a pair when `share` of the signal comes from its first member."""
    return share * refs[pair[0]] + (1 - share) * refs[pair[1]]


def fitted_shares(measured_share, held, targets):
    """logit(share of a) = strength[a] - strength[b], fitted without barcode `held`."""
    pairs = [p for p in measured_share if p != held]
    design = np.zeros((len(pairs), 18))
    for row, (a, b) in zip(design, pairs):
        row[a], row[b] = 1, -1
    share = np.clip([measured_share[p] for p in pairs], 0.02, 0.98)
    y = np.log(share / (1 - share))
    # A little ridge keeps proteins that appear in few barcodes near average strength
    strength = np.linalg.solve(design.T @ design + 0.5 * np.eye(18), design.T @ y)
    return {(a, b): 1 / (1 + np.exp(strength[b] - strength[a])) for a, b in targets}


def free_mix_predict(x, refs, candidates):
    """Best candidate pair per cell, letting each cell have its own non-negative mix."""
    x2 = (x * x).sum(axis=1)
    residual = np.empty((len(x), len(candidates)))
    for k, (a, b) in enumerate(candidates):
        u, v = refs[a], refs[b]
        uu, vv, uv = u @ u, v @ v, u @ v
        xu, xv = x @ u, x @ v
        det = uu * vv - uv**2
        s, t = (vv * xu - uv * xv) / det, (uu * xv - uv * xu) / det
        both = x2 - s * xu - t * xv
        one = np.minimum(x2 - np.clip(xu, 0, None) ** 2 / uu, x2 - np.clip(xv, 0, None) ** 2 / vv)
        residual[:, k] = np.where((s >= 0) & (t >= 0), both, one)
    return residual.argmin(axis=1)


def unmix_predict(x, refs, candidates):
    """Baseline: unmix each cell over all 18 proteins, then take the pair holding the most signal."""
    weights = np.array([nnls(refs.T, cell)[0] for cell in x])
    return np.array([weights[:, list(c)].sum(axis=1) for c in candidates]).argmax(axis=0)


def decode(predict, cells, refs, candidates):
    """Recall of each measured barcode under a per-cell decoder."""
    return np.array([(predict(x, refs, candidates) == candidates.index(p)).mean() for p, x in cells.items()])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cells, refs, brightness = load()
    measured = {p: x.mean(axis=0) for p, x in cells.items()}
    library = list(itertools.combinations(range(18), 2))  # all 153 possible pairs

    # Best non-negative two-protein fit to each measured centre (uses the answer)
    best = {}
    for p, centre in measured.items():
        w, _ = nnls(refs[list(p)].T, centre)
        best[p] = w[0] / w.sum()

    equal = {p: 0.5 for p in library}
    bright = {(a, b): brightness[a] / (brightness[a] + brightness[b]) for a, b in library}
    everything = fitted_shares(best, None, library)

    models = {
        "equal mix": lambda held: equal,
        "brightness-weighted": lambda held: bright,
        "weights learned from other barcodes": lambda held: {
            **everything, held: fitted_shares(best, held, [held])[held]},
        "best possible mix (uses answer)": lambda held: {**everything, held: best[held]},
    }

    summary, detail = [], []
    for label, shares_for in models.items():
        stats = {153: [], 61: []}
        errors = []
        for pair, x in cells.items():
            shares = shares_for(pair)
            for size, candidates in ((153, library), (61, list(cells))):
                centres = unit(np.array([mix(refs, c, shares[c]) for c in candidates]))
                k = candidates.index(pair)
                recall = ((unit(x) @ centres.T).argmax(axis=1) == k).mean()
                placed = (centres @ unit(measured[pair])).argmax() == k
                stats[size].append((recall, placed))
            error = 1 - unit(mix(refs, pair, shares[pair])) @ unit(measured[pair])
            errors.append(error)
            detail.append({"model": label, "barcode": "+".join(axes.FPS[i] for i in pair),
                           "centre_error": error, "predicted_share_first": shares[pair],
                           "recall": stats[153][-1][0]})
        row = {"model": label, "median_centre_error": np.median(errors)}
        for size, values in stats.items():
            recall, placed = np.array(values).T
            row[f"cell_recall_of_{size}"] = recall.mean()
            row[f"centres_nearest_own_of_{size}"] = int(placed.sum())
        summary.append(row)

    # Per-cell decoders: no assumption about weights at all
    clean_cells, clean_refs, _ = load(autofluorescence())
    decoders = {
        "ordinary unmixing, two largest": (unmix_predict, cells, refs),
        "free mix per cell": (free_mix_predict, cells, refs),
        "free mix per cell, autofluorescence subtracted": (free_mix_predict, clean_cells, clean_refs),
    }
    for label, (predict, x, r) in decoders.items():
        row = {"model": label}
        for candidates in (library, list(x)):
            recall = decode(predict, x, r, candidates)
            row[f"cell_recall_of_{len(candidates)}"] = recall.mean()
            detail += [{"model": f"{label}, of {len(candidates)}",
                        "barcode": "+".join(axes.FPS[i] for i in p), "recall": v,
                        "predicted_share_first": best[p]} for p, v in zip(x, recall)]
        summary.append(row)

    # For comparison: centres measured on half of each barcode's own cells, tested on the other half
    rng = np.random.default_rng(1)
    halves = [np.array_split(rng.permutation(x), 2) for x in cells.values()]
    measured = np.zeros(len(halves))
    for tr, te in ((0, 1), (1, 0)):
        centres = unit(np.array([h[tr].mean(axis=0) for h in halves]))
        measured += np.array([((unit(h[te]) @ centres.T).argmax(axis=1) == k).mean() / 2
                             for k, h in enumerate(halves)])
    summary.append({"model": "measured centres, same matching", "cell_recall_of_61": measured.mean()})

    summary = pd.DataFrame(summary)
    summary.to_csv(OUT / "summary.csv", index=False)
    pd.DataFrame(detail).to_csv(OUT / "per_barcode.csv", index=False)
    print(f"{len(cells)} barcodes")
    print(summary.set_index("model").T.to_string())


if __name__ == "__main__":
    main()
