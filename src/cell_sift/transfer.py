"""Do the fixed spectral shifts in some barcodes look like energy transfer between the two proteins?

Test 1: does the size of a barcode's shift track the Foerster radius of its two proteins?
Test 2: is the shift where transfer would put it, with less of the bluer (donor) protein and more of the
redder (acceptor) one under the lasers that excite the donor?

Protein spectra come from FPbase (https://www.fpbase.org), fetched by ./fetch_data.sh.

Run:  uv run cell-sift transfer
"""

import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from cell_sift import barcode_axes as axes
from cell_sift import leftover, paths
from cell_sift.predict_pairs import load

OUT = paths.RESULTS / "transfer"
SPECTRA = paths.DATA / "fpbase/proteins.json"
FPBASE_NAMES = {"mT-Sapphire": "T-Sapphire"}  # FPbase's "mT-Sapphire" entry has no spectra
WAVELENGTHS = np.arange(300, 801)
LASER_BLOCKS = [slice(0, 16), slice(16, 30), slice(30, 40), slice(40, 48)]
PERMUTATIONS = 10_000


def load_proteins():
    """Per protein, in panel order: emission and excitation curves, extinction coefficient, quantum yield."""
    states = {p["name"]: p["defaultState"] for p in json.loads(SPECTRA.read_text())["data"]["proteins"]}
    out = []
    for name in axes.FPS:
        state = states[FPBASE_NAMES.get(name, name)]
        spectra = {s["subtype"]: np.array(s["data"], float) for s in state["spectra"]}

        def curve(*kinds, spectra=spectra):
            d = next(spectra[k] for k in kinds if k in spectra)
            y = np.interp(WAVELENGTHS, d[:, 0], d[:, 1], left=0, right=0)
            return y / y.max()

        out.append({"name": name, "emission": curve("EM"), "excitation": curve("EX", "AB"),
                    "extinction": state["extCoeff"], "quantum_yield": state["qy"], "emission_max": state["emMax"]})
    return out


def forster_radius(donor, acceptor):
    """Foerster radius in nm, for random orientation (kappa^2 = 2/3) and refractive index 1.4."""
    overlap = donor["emission"] * acceptor["excitation"] * acceptor["extinction"] * WAVELENGTHS**4.0
    j = overlap.sum() / donor["emission"].sum()
    return 0.02108 * (2 / 3 * donor["quantum_yield"] * j / 1.4**4) ** (1 / 6)


def signature(refs, donor, acceptor):
    """Expected change on transfer: under each laser, donor signal moves to the acceptor's emission shape."""
    out = np.zeros(48)
    for block in LASER_BLOCKS:
        d, a = refs[donor][block], refs[acceptor][block]
        if d.sum() > 0 and a.sum() > 1e-3:  # too little acceptor signal: its shape under this laser is unknown
            out[block] = d.sum() * (a / a.sum() - d / d.sum())
    return out


def cosine_with_signature(refs, pair, donor, acceptor, shift):
    """Compare a shift with a signature, after removing what a blend of the pair's references can absorb."""
    a = refs[list(pair)].T
    s = signature(refs, donor, acceptor)
    s = s - a @ np.linalg.lstsq(a, s, rcond=None)[0]
    return float(shift @ s / (np.linalg.norm(shift) * np.linalg.norm(s) + 1e-12))


def main():
    if not SPECTRA.is_file():
        raise SystemExit(f"{SPECTRA} is missing: run ./fetch_data.sh")
    OUT.mkdir(parents=True, exist_ok=True)
    proteins = load_proteins()
    radius = np.array([[forster_radius(d, a) for a in proteins] for d in proteins])
    pd.DataFrame([{k: p[k] for k in ("name", "emission_max", "extinction", "quantum_yield")} for p in proteins]
                 ).to_csv(OUT / "proteins.csv", index=False)

    _, refs, _ = load()
    files = leftover.load_files(np.random.default_rng(0))
    pairs = list(files)
    cells = {p: np.vstack(v) for p, v in files.items()}
    shifts = {p: leftover.mean_leftover(x, refs, p) for p, x in cells.items()}
    names = ["+".join(axes.FPS[i] for i in p) for p in pairs]
    rejected = pd.read_csv(paths.RESULTS / "stress/leftover.csv").set_index("barcode").rejected[names]

    def donor_first(pair):
        return sorted(pair, key=lambda i: proteins[i]["emission_max"])

    rows = []
    for p, name in zip(pairs, names):
        own = cosine_with_signature(refs, p, *donor_first(p), shifts[p])
        unrelated = [cosine_with_signature(refs, p, *donor_first(q), shifts[p]) for q in pairs if not set(q) & set(p)]
        donor, acceptor = donor_first(p)
        rows.append({"barcode": name, "forster_radius_nm": max(radius[p], radius[p[::-1]]),
                     "shift_size": np.linalg.norm(shifts[p]) / np.linalg.norm(cells[p].mean(axis=0)),
                     "rejected": rejected[name], "donor": axes.FPS[donor], "acceptor": axes.FPS[acceptor],
                     "signature_cosine": own, "percentile_among_unrelated": np.mean(np.array(unrelated) < own)})
    table = pd.DataFrame(rows)
    table.sort_values("rejected", ascending=False).to_csv(OUT / "barcodes.csv", index=False)

    # Test 1, against a null that shuffles which protein has which spectra: barcodes share proteins
    rng = np.random.default_rng(0)
    a, b = np.array(pairs).T
    tests = []
    for column in ("shift_size", "rejected"):
        observed = spearmanr(table.forster_radius_nm, table[column])[0]
        null = []
        for _ in range(PERMUTATIONS):
            q = rng.permutation(18)
            null.append(spearmanr(np.maximum(radius[q[a], q[b]], radius[q[b], q[a]]), table[column])[0])
        tests.append({"test": f"radius against {column}", "value": observed,
                      "one_sided_p": np.mean(np.array(null) >= observed)})
    tests += [{"test": "median signature cosine", "value": table.signature_cosine.median()},
              {"test": "share of barcodes with positive cosine", "value": (table.signature_cosine > 0).mean()}]
    tests = pd.DataFrame(tests)
    tests.to_csv(OUT / "tests.csv", index=False)
    print(tests.to_string(index=False))


if __name__ == "__main__":
    main()
