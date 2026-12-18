"""How well do the 8 x 6 dye-intensity barcodes in DebarcodeR's jurkatFCB separate?

Run:  uv run cell-sift levels
"""

import itertools
import warnings

import numpy as np
import pandas as pd
import rdata

from cell_sift import paths
from cell_sift.barcode_axes import recalls  # one Gaussian per barcode, two-fold

OUT = paths.RESULTS / "levels"
BLUE, ORANGE, REFERENCE = "Pacific Blue-A", "Pacific Orange-A", "APC-H7-A"
FEATURES = {
    "two dyes": [BLUE, ORANGE],
    "+ reference dye": [BLUE, ORANGE, REFERENCE],
    "+ reference and size": [BLUE, ORANGE, REFERENCE, "FSC-A", "FSC-W"],
}


def load():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # rdata has no converter for some flowFrame classes
        e = rdata.read_rda(paths.DATA / "debarcoder/jurkatFCB.rda")["jurkatFCB"].exprs
    return pd.DataFrame(e.values, columns=list(e.coords["dim_1"].values))


def additive_prediction(means, wells, held):
    """Centre of well `held` as row effect + column effect, fitted on the other 47 wells."""
    design = np.array([np.r_[1, np.eye(8)[r], np.eye(6)[c]] for r, c in wells])
    keep = np.arange(len(wells)) != held
    coef = np.linalg.lstsq(design[keep], means[keep], rcond=None)[0]
    return design[held] @ coef


def linear_recall(centres, cov, x, k):
    """Share of cells x assigned to centre k, with one shared covariance."""
    w = np.linalg.solve(cov, centres.T).T
    return ((x @ w.T - 0.5 * np.sum(w * centres, axis=1)).argmax(axis=1) == k).mean()


def evaluate(halves, wells):
    learned = recalls(halves)
    shared, predicted, error = np.zeros(len(wells)), np.zeros(len(wells)), np.zeros(len(wells))
    for tr, te in ((0, 1), (1, 0)):
        means = np.array([h[tr].mean(axis=0) for h in halves])
        covs = np.array([np.cov(h[tr], rowvar=False) for h in halves])
        for k, h in enumerate(halves):
            cov = np.delete(covs, k, axis=0).mean(axis=0)  # nothing from the held-out well
            guess = means.copy()
            guess[k] = additive_prediction(means, wells, k)
            shared[k] += linear_recall(means, cov, h[te], k) / 2
            predicted[k] += linear_recall(guess, cov, h[te], k) / 2
            step = guess[k] - means[k]
            error[k] += np.sqrt(step @ np.linalg.solve(cov, step)) / 2
    return learned, shared, predicted, error


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    d = load()
    wells = [(r, c) for r in range(8) for c in range(6)]
    cells = [rng.permutation(np.flatnonzero((d.row == r + 1) & (d.col == c + 1))) for r, c in wells]
    assert all(len(i) == 2000 for i in cells), "expected 2,000 cells in each of 48 wells"

    summary, per_well = [], []
    for label, columns in FEATURES.items():
        x = d[columns].to_numpy(float)
        x = (x - x.mean(axis=0)) / x.std(axis=0)
        halves = [(x[i[:1000]], x[i[1000:]]) for i in cells]
        learned, shared, predicted, error = evaluate(halves, wells)

        pair_acc = {(i, j): recalls([halves[i], halves[j]]).mean()
                    for i, j in itertools.combinations(range(48), 2)}
        neighbours = {"blue": [], "orange": []}
        for (i, j), a in pair_acc.items():
            dr, dc = abs(wells[i][0] - wells[j][0]), abs(wells[i][1] - wells[j][1])
            if dr + dc == 1:
                neighbours["blue" if dr else "orange"].append(a)
        summary.append({
            "features": label,
            "recall_48_way": learned.mean(),
            "pairs_below_0.9": sum(a < 0.9 for a in pair_acc.values()),
            "adjacent_blue_accuracy": np.mean(neighbours["blue"]),
            "adjacent_orange_accuracy": np.mean(neighbours["orange"]),
            "recall_shared_cov": shared.mean(),
            "recall_predicted_centre": predicted.mean(),
            "median_prediction_error_sd": np.median(error),
        })
        per_well += [{"features": label, "row": r + 1, "col": c + 1, "recall": learned[k],
                      "recall_predicted_centre": predicted[k]} for k, (r, c) in enumerate(wells)]

    summary = pd.DataFrame(summary)
    summary.to_csv(OUT / "summary.csv", index=False)
    pd.DataFrame(per_well).to_csv(OUT / "per_well.csv", index=False)
    print(summary.T.to_string(header=False))


if __name__ == "__main__":
    main()
