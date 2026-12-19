"""Is a mismatched mTFP1 reference behind the spectral shift in mTFP1 barcodes?

Lu's supplement (Table S12) has each single protein's spectrum measured on several dates, on the same
cell line and gains. Swap those in and see what changes for the mTFP1 barcodes.

Run:  ./fetch_data.sh supplement && uv run cell-sift refswap
"""

import re
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pandas as pd

from cell_sift import barcode_axes as axes
from cell_sift import leftover, paths, stress
from cell_sift.predict_pairs import free_mix_predict
from cell_sift.select_set import LIBRARY, load_singles, simulate

DATA = paths.DATA / "lu_supplement/si_002.xlsx"
OUT = paths.RESULTS / "refswap"
SHEET = 12  # Table S12
SEEDS = 3
MTFP1 = axes.FPS.index("mTFP1")
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read_spectra(path=DATA, cell_line="HEK293T"):
    """{(protein index, date): 48-channel spectrum summing to 1} for one cell line of Table S12."""
    z = zipfile.ZipFile(path)
    strings = ["".join(t.text or "" for t in si.iter(NS + "t"))
               for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(NS + "si")]
    out, inside, channels = {}, False, None
    for row in ET.fromstring(z.read(f"xl/worksheets/sheet{SHEET}.xml")).iter(NS + "row"):
        cells = {}
        for c in row.findall(NS + "c"):
            v = c.find(NS + "v")
            if v is not None:
                column = re.match(r"[A-Z]+", c.get("r")).group()
                cells[column] = strings[int(v.text)] if c.get("t") == "s" else v.text
        first = cells.pop("A", "")
        if first.startswith("Name"):
            inside, channels = cell_line in first, {col: name.strip() + "-A" for col, name in cells.items()}
            continue
        found = re.match(r"(\d+)\.pR-.*\((\d+)\)", first)
        if inside and found:
            values = {channels[col]: float(v) for col, v in cells.items()}
            x = np.clip([values[c] for c in axes.CHANNELS], 0, None)
            key = (int(found.group(1)) - 1, found.group(2))
            while key in out:  # the same date twice
                key = (key[0], key[1] + "'")
            out[key] = x / x.sum()
    return out


def variants(refs, table):
    """Reference sets to compare: ours, and ours with other spectra swapped in."""
    out = {"ours": refs}
    for (protein, date), spectrum in table.items():
        if protein == MTFP1:
            out[f"mTFP1 from {date}"] = np.where(np.arange(18)[:, None] == MTFP1, spectrum, refs)
    first = {}
    for (protein, _), spectrum in table.items():
        first.setdefault(protein, spectrum)
    out["all 18 from the supplement"] = np.array([first[k] for k in range(18)])
    return out


def measure(refs, files, cal, rng):
    """Per barcode: recall among 153, size of the mean leftover, and share rejected (lenient setting)."""
    blends = simulate(cal, refs, [np.linspace(0.1, 0.9, 1000)], rng)
    cal_pairs = stress.fits(np.vstack([b[:200] for b in blends]), refs)
    cal_singles = stress.fits(np.vstack([s[:1000] for s in cal]), refs)
    limits = stress.calibrate(cal_singles, cal_pairs, stress.LEVELS["lenient"])
    rows = []
    for pair, parts in files.items():
        x = np.vstack(parts)
        k = LIBRARY.index(pair)
        rows.append({"barcode": "+".join(axes.FPS[i] for i in pair), "mtfp1": MTFP1 in pair, "cells": len(x),
                     "recall": np.mean(free_mix_predict(x, refs, LIBRARY) == k),
                     "shift": np.linalg.norm(leftover.mean_leftover(x, refs, pair)),
                     "rejected": np.mean(stress.classify(stress.fits(x, refs), limits) == stress.REJECT)})
    return rows


def main():
    if not DATA.is_file():
        print("refswap skipped: run ./fetch_data.sh supplement")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    singles, table = load_singles(), read_spectra()
    rows = []
    for seed in range(SEEDS):
        rng, _, cal, _, refs, _, _ = stress.prepare(seed, singles)
        files = leftover.load_files(rng)
        for name, swapped in variants(refs, table).items():
            rows += [{"seed": seed, "references": name, **row}
                     for row in measure(swapped, files, cal, np.random.default_rng([seed, 1]))]
    per = pd.DataFrame(rows).groupby(["references", "barcode", "mtfp1"], sort=False)[
        ["cells", "recall", "shift", "rejected"]].mean().reset_index()
    per.to_csv(OUT / "per_barcode.csv", index=False)
    summary = per.groupby(["references", "mtfp1"], sort=False)[["recall", "shift", "rejected"]].mean()
    summary.to_csv(OUT / "summary.csv")
    print(summary.round(4).to_string())


if __name__ == "__main__":
    main()
