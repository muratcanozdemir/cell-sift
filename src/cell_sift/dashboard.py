"""Export what the static dashboard shows to site/data.json.

Needs the downloaded data (./fetch_data.sh) and the committed result tables.
Run:  uv run cell-sift site
"""

import json

import numpy as np
import pandas as pd

from cell_sift import barcode_axes as axes
from cell_sift import jurkat_levels, paths
from cell_sift.predict_pairs import load

CELLS_PER_WELL = 40  # sampled for the scatter plot


def table(path):
    return json.loads(pd.read_csv(paths.RESULTS / path).to_json(orient="records", double_precision=4))


def jurkat_sample():
    """A few cells per well, raw and with the reference channel's within-well trend removed."""
    d = jurkat_levels.load()
    dyes, ref = [jurkat_levels.BLUE, jurkat_levels.ORANGE], jurkat_levels.REFERENCE
    groups = d.groupby(["row", "col"])
    within = d[dyes + [ref]] - groups[dyes + [ref]].transform("mean")
    slopes = {c: float(within[c] @ within[ref] / (within[ref] @ within[ref])) for c in dyes}
    offset = d[ref] - d[ref].mean()
    out = pd.DataFrame({"row": d.row.astype(int), "col": d.col.astype(int), "blue": d[dyes[0]], "orange": d[dyes[1]],
                        "blue_corrected": d[dyes[0]] - slopes[dyes[0]] * offset,
                        "orange_corrected": d[dyes[1]] - slopes[dyes[1]] * offset})
    sample = out.groupby(["row", "col"]).sample(CELLS_PER_WELL, random_state=0)
    return sample.round(3).values.tolist()


def embedding():
    """Plot coordinates of the network's embedding, one list per column."""
    d = pd.read_csv(paths.RESULTS / "network/embedding.csv").fillna({"barcode": ""})
    kinds, names = sorted(d.kind.unique()), sorted(d.barcode.unique())
    return {"kinds": kinds, "names": names, "x": d.x.round(1).tolist(), "y": d.y.round(1).tolist(),
            "kind": [kinds.index(k) for k in d.kind], "name": [names.index(b) for b in d.barcode]}


def main():
    paths.SITE.mkdir(exist_ok=True)
    _, refs, _ = load()
    centres = pd.read_csv(paths.RESULTS / "axes/centres.csv", index_col="barcode")
    data = {
        "channels": [c.removesuffix("-A") for c in axes.CHANNELS],
        "proteins": axes.FPS,
        "references": np.round(refs, 5).tolist(),
        "measured": {name: np.round(row, 5).tolist() for name, row in zip(centres.index, centres.to_numpy())},
        "barcodes": table("axes/per_barcode.csv"),
        "pairs": table("axes/pairs.csv"),
        "prediction": table("predict/summary.csv"),
        "all_pairs": table("select/all_pairs.csv"),
        "selection": table("select/summary.csv"),
        "sets": {t: pd.read_csv(paths.RESULTS / f"select/set_{t}.csv").barcode.tolist() for t in ("90", "95", "99")},
        "simulation_check": table("select/simulation_check.csv"),
        "levels": table("levels/summary.csv"),
        "wells": table("levels/per_well.csv"),
        "seeds": table("stress/selection_seeds.csv"),
        "rejection": table("compare/matched.csv"),
        "emission": {row["name"]: row["emission_max"] for row in table("transfer/proteins.csv")},
        "embedding": embedding(),
        "cells": jurkat_sample(),
    }
    out = paths.SITE / "data.json"
    out.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False))
    print(f"wrote {out.relative_to(paths.ROOT)} ({out.stat().st_size // 1024} kB)")
