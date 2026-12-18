"""Checks on the downloaded data. Skipped until ./fetch_data.sh has been run."""

import pytest

from cell_sift import barcode_axes as axes
from cell_sift import jurkat_levels, paths, predict_pairs

lu = pytest.mark.skipif(not axes.DATA.is_dir(), reason="run ./fetch_data.sh")
jurkat = pytest.mark.skipif(
    not (paths.DATA / "debarcoder/jurkatFCB.rda").is_file(), reason="run ./fetch_data.sh")


@lu
def test_sample_map_matches_the_paper():
    pairs = axes.read_sample_map()
    used = {pairs[f.name.split("_")[1]] for f in (axes.DATA / "pos_pMuSICs").glob("*.csv")}
    assert len(used) == 70  # ordered pairs
    assert len({frozenset(p) for p in used}) == 61


@lu
def test_lu_barcodes_and_references_load():
    cells, refs, brightness = predict_pairs.load()
    assert len(cells) == 61
    assert refs.shape == (18, 48) and refs.sum(axis=1) == pytest.approx(1)
    assert (brightness > 0).all()


@jurkat
def test_jurkat_has_2000_cells_in_each_of_48_wells():
    counts = jurkat_levels.load().groupby(["row", "col"]).size()
    assert len(counts) == 48 and (counts == 2000).all()
