"""Headline numbers typed into the docs and the dashboard must match the committed results.

Only the figures listed here are checked, not every number in the text.
"""

import pandas as pd

from cell_sift import paths


def read(path, index):
    return pd.read_csv(paths.RESULTS / path).set_index(index).sort_index()


def missing(path, expected):
    text = (paths.ROOT / path).read_text()
    return [phrase for phrase in expected if phrase not in text]


def test_report_matches_results():
    recall = read("axes/per_barcode.csv", "barcode").recall_among_all
    pairs = pd.read_csv(paths.RESULTS / "axes/pairs.csv")
    predict = read("predict/summary.csv", "model")
    lu = read("compare/replication.csv", "barcode")
    network = read("network/rejection.csv", ["setting", "method", "cells"]).correct
    matched = read("compare/matched.csv", ["cells", "pair_correct", "method"])["mean"]
    at90 = matched["three proteins", 0.9]
    free = predict.loc["free mix per cell"]
    hard = lu.loc["mTagBFP2+mKate2"]
    swaps = read("refswap/summary.csv", ["references", "mtfp1"]).rejected.xs(True, level="mtfp1")
    dates = swaps[swaps.index.str.startswith("mTFP1 from")]
    assert not missing("docs/report.md", [
        f"Mean recall among 61 is {recall.mean():.3f}",
        f"All {(pairs.balanced_accuracy < 0.9).sum()} pairs below 0.90",
        f"reaches {free.cell_recall_of_61:.2f} among 61 and {free.cell_recall_of_153:.2f} among all 153",
        f"reads the 61 measured barcodes at {lu['Lu pipeline'].mean():.2f}",
        f"Lu's pipeline reads this barcode at {hard['Lu pipeline']:.2f}",
        f"reference reads it at {hard['unmix all 18, rank by share / brightness']:.2f}",
        f"it keeps {100 * network['strict', 'base', 'pair, real']:.0f}% of real pair cells",
        f"Without rejection it reads the 61 barcodes at {lu.network.mean():.2f}",
        f"between {dates.min():.2f} and {dates.max():.2f} ({swaps['ours']:.2f} with ours)",
        f"the network rejects {100 * at90['network']:.0f}% of simulated three-protein cells, "
        f"the fit-based rule {100 * at90['free mix']:.0f}%",
    ])


def test_methods_tables_match_results():
    lu = read("compare/replication.csv", "barcode").drop(columns="cells")
    without = lu[~lu.index.str.contains("mTFP1")]
    labels = {"Lu pipeline": "Lu's pipeline", "Lu pipeline, no thresholds": "Lu's pipeline, no thresholds",
              "two-protein fit (free mix)": "two-protein fit (free mix)",
              "network": "network, no reject option (mean of 5 seeds)"}
    rows = [f"| {labels.get(m, m)} | {lu[m].mean():.3f} | {(lu[m] < 0.9).sum()} | {without[m].mean():.3f} |"
            for m in lu.columns]

    barcodes = read("network/per_barcode.csv", ["setting", "method", "barcode"]).correct
    names = {"free mix (no network)": "free mix", "base": "base network"}
    for (setting, method), c in barcodes.groupby(level=[0, 1]):
        hard = c[setting, method, "mTagBFP2+mKate2"]
        rows.append(f"| {setting} | {names[method]} | {c.mean():.2f} | {(c < 0.5).sum()} | {hard:.3f} |")

    swap = read("refswap/summary.csv", ["references", "mtfp1"])
    for name in swap.index.get_level_values(0).unique():
        cells = [f"{swap.recall[name, t]:.3f} | {swap['shift'][name, t]:.4f} | {swap.rejected[name, t]:.2f}"
                 for t in (True, False)]
        rows.append(f"| {name} | {cells[0]} | {cells[1]} |")
    assert not missing("docs/methods.md", rows)


def test_dashboard_text_matches_results():
    stoich = read("stoich/rejection.csv", ["setting", "method", "cells", "run"]).rejected
    three = {m: stoich["lenient", m, "three markers, gated"] for m in ("network", "free mix")}
    span = {m: f"{100 * v.min():.0f}–{100 * v.max():.0f}%" for m, v in three.items()}
    assert not missing("site/index.html", [f"turned away {span['network']} of cells with three markers, "
                                          f"and curve fitting {span['free mix']}."])
