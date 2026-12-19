"""The analysis functions on small synthetic inputs. No downloaded data needed."""

import numpy as np
import pandas as pd
import pytest

from cell_sift import barcode_axes as axes
from cell_sift import (
    compare,
    fcs,
    jurkat_levels,
    leftover,
    network,
    predict_pairs,
    refswap,
    select_set,
    stoich,
    stress,
    transfer,
)


def references(seed=0):
    r = np.random.default_rng(seed).random((18, 48)) ** 4
    return r / r.sum(axis=1, keepdims=True)


def test_load_spectra_drops_dim_cells_clips_and_normalises(tmp_path):
    bright = np.full(48, 100.0)
    bright[0], bright[1] = 20_000, -50
    dim = np.full(48, 100.0)
    path = tmp_path / "cells.csv"
    # Columns reversed on disk: the loader must reorder them by name
    pd.DataFrame([bright, dim], columns=axes.CHANNELS)[axes.CHANNELS[::-1]].to_csv(path, index=False)
    x = axes.load_spectra(path)
    assert x.shape == (1, 48)
    assert x.sum() == pytest.approx(1)
    assert x[0].argmax() == 0 and x[0, 1] == 0


def test_split_halves_keeps_files_apart_when_it_can():
    rng = np.random.default_rng(0)
    files = [np.full((200, 2), 1.0), np.full((150, 2), 2.0), np.full((60, 2), 3.0)]
    a, b, how = axes.split_halves(files, rng)
    assert how == "separate files"
    assert not set(a[:, 0]) & set(b[:, 0])
    assert len(a) + len(b) == 410


def test_split_halves_labels_a_split_across_protein_orders():
    files = [np.full((200, 2), 1.0), np.full((150, 2), 2.0)]
    assert axes.split_halves(files, np.random.default_rng(0), ["a-b", "b-a"])[2] == "opposite orders"
    assert axes.split_halves(files, np.random.default_rng(0), ["a-b", "a-b"])[2] == "separate files"


def test_repeat_distances_never_compare_protein_orders():
    u, v = np.tile([1.0, 0.0], (60, 1)), np.tile([0.0, 1.0], (60, 1))
    assert axes.repeat_distances({"a-b": [u], "b-a": [v]}) == []
    assert axes.repeat_distances({"a-b": [u, u], "b-a": [v]}) == [pytest.approx(0)]


def test_load_spectra_subtracts_background_after_the_brightness_cutoff(tmp_path):
    cell = np.zeros(48)
    cell[0], cell[1] = 14_000, 1_000
    path = tmp_path / "cells.csv"
    pd.DataFrame([cell], columns=axes.CHANNELS).to_csv(path, index=False)
    x = axes.load_spectra(path, background=np.full(48, 500.0))
    assert x[0, :2] == pytest.approx([13_500 / 14_000, 500 / 14_000])


def test_unmixing_baseline_decodes_clean_blends():
    refs = references()
    pairs = select_set.LIBRARY
    x = np.array([predict_pairs.mix(refs, p, 0.4) for p in pairs[:20]])
    assert (predict_pairs.unmix_predict(x, refs, pairs) == np.arange(20)).all()


def test_split_halves_falls_back_to_cells_for_one_file():
    x = np.arange(300.0).reshape(150, 2)
    a, b, how = axes.split_halves([x], np.random.default_rng(0))
    assert how == "same file(s)"
    assert sorted(np.vstack([a, b])[:, 0]) == sorted(x[:, 0])


def test_recalls_separable_versus_identical():
    rng = np.random.default_rng(0)

    def halves(mean):
        return rng.normal(mean, 1, (500, 3)), rng.normal(mean, 1, (500, 3))

    assert axes.recalls([halves(0), halves(10)]).min() > 0.99
    assert axes.recalls([halves(0), halves(0)]).mean() == pytest.approx(0.5, abs=0.05)


def test_additive_prediction_recovers_an_additive_grid():
    rng = np.random.default_rng(0)
    rows, cols = rng.random((8, 3)), rng.random((6, 3))
    wells = [(r, c) for r in range(8) for c in range(6)]
    means = np.array([rows[r] + cols[c] for r, c in wells])
    truth = means[13].copy()
    means[13] = 99  # the held-out well must not influence its own prediction
    assert jurkat_levels.additive_prediction(means, wells, 13) == pytest.approx(truth)


def test_free_mix_decodes_blends_at_any_proportion():
    refs = references()
    pairs = [(0, 1), (2, 3), (4, 5), (0, 2)]
    for k, pair in enumerate(pairs):
        x = np.array([predict_pairs.mix(refs, pair, w) for w in (0.1, 0.5, 0.9)])
        assert (predict_pairs.free_mix_predict(x, refs, pairs) == k).all()


def test_residuals_agree_with_free_mix_decoder():
    refs = references()
    x = np.random.default_rng(1).dirichlet(np.ones(48), 50)
    nearest = select_set.residuals(x, refs).argmin(axis=1)
    assert (nearest == predict_pairs.free_mix_predict(x, refs, select_set.LIBRARY)).mean() > 0.95


def test_reject_option_tells_one_two_and_three_proteins_apart():
    refs = references()
    pair = 0.5 * refs[0] + 0.5 * refs[1]
    three = (refs[2] + refs[3] + refs[4]) / 3
    x = np.array([pair, refs[5], three])
    limits = {"single": 0.5, "misfit": 0.5, "third": 0.5}
    # A little noise so no residual is exactly zero
    x = x + np.random.default_rng(0).normal(0, 1e-5, x.shape)
    labels = stress.classify(stress.fits(x, refs), limits)
    assert labels.tolist() == [select_set.LIBRARY.index((0, 1)), stress.SINGLE + 5, stress.REJECT]


def test_randomised_search_still_meets_the_threshold():
    n = len(select_set.LIBRARY)
    dist = [np.ones((10, n)) for _ in range(n)]
    for k in range(n):
        dist[k][:, k] = 0
    dist[7][:, 3] = -1
    chosen, recall = select_set.select(dist, 0.9, np.random.default_rng(0))
    assert recall.min() >= 0.9 and len(chosen) == n - 1


def test_fitted_shares_learns_strengths_without_the_held_out_pair():
    strength = np.linspace(-1, 1, 18)
    share = {p: 1 / (1 + np.exp(strength[p[1]] - strength[p[0]])) for p in select_set.LIBRARY}
    held = (0, 17)
    fitted = predict_pairs.fitted_shares(share, held, [held])[held]
    assert fitted == pytest.approx(share[held], abs=0.05)
    assert predict_pairs.fitted_shares({**share, held: 0.98}, held, [held])[held] == fitted


def test_select_drops_the_confusable_pair_and_keeps_the_rest():
    n = len(select_set.LIBRARY)
    dist = [np.ones((10, n)) for _ in range(n)]
    for k in range(n):
        dist[k][:, k] = 0
    dist[7][:, 3] = -1  # every cell of pair 7 looks like pair 3
    chosen, recall = select_set.select(dist, 0.9)
    assert chosen == [k for k in range(n) if k != 7]
    assert recall.min() == 1


def test_an_extra_component_explains_a_fixed_shift_but_not_the_held_out_barcodes_own():
    refs = references()
    shift = np.zeros(48)
    shift[5] = 0.05
    x = np.array([0.5 * refs[0] + 0.5 * refs[1] + shift])
    plain = stress.fits(x, refs)["r2"]
    own = leftover.refit(x, refs, (0, 1), [shift], plain)
    assert own[0] < 1e-12 < plain[0]
    # Only the barcode itself carries the shift: borrowing from others must find nothing
    offsets = {(0, 1): shift, (0, 2): np.zeros(48)}
    assert leftover.borrowed(offsets, refs, (0, 1)) == []
    assert len(leftover.borrowed(offsets, refs, (0, 2))) == 1


def test_transfer_signature_moves_donor_signal_to_the_acceptor():
    refs = references()
    s = transfer.signature(refs, 0, 1)
    assert s.sum() == pytest.approx(0)
    x = 0.5 * refs[0] + 0.5 * refs[1] + 0.1 * s
    shift = leftover.mean_leftover(x[None], refs, (0, 1))
    assert transfer.cosine_with_signature(refs, (0, 1), 0, 1, shift) == pytest.approx(1)


def test_forster_radius_is_larger_when_emission_overlaps_excitation():
    def peak(nm):
        return np.exp(-((transfer.WAVELENGTHS - nm) ** 2) / 800)

    donor = {"emission": peak(500), "quantum_yield": 0.6}
    near, far = ({"excitation": peak(nm), "extinction": 50_000} for nm in (505, 650))
    assert transfer.forster_radius(donor, near) > 2 * transfer.forster_radius(donor, far)


def test_network_blends_have_shares_that_match_their_protein_count():
    pool = [np.tile(r, (5, 1)) for r in references()]
    totals = [np.full(5, k + 1.0) for k in range(18)]
    x, share, count, bright = network.blends(np.random.default_rng(0), pool, totals, references(), 200)
    assert ((share > 0).sum(axis=1) == count).all()
    assert share.sum(axis=1) == pytest.approx(1)
    assert x == pytest.approx(share @ references())
    assert bright == pytest.approx(share @ np.arange(1.0, 19))


def test_network_blends_keep_the_scatter_of_single_cells():
    refs = np.full((18, 48), 1 / 48)
    noise = np.random.default_rng(1).normal(0, 1e-3, (18, 2000, 48))
    noise -= noise.mean(axis=2, keepdims=True)  # every cell still sums to 1
    pool = list(refs[:, None] + noise)
    x, _, count, _ = network.blends(np.random.default_rng(0), pool, [np.ones(2000)] * 18, refs, 3000)
    for n in (1, 2, 3):
        assert (x[count == n] - 1 / 48).std() == pytest.approx(1e-3, rel=0.05)


def test_split_is_disjoint_covers_every_cell_and_matches_the_cells():
    singles = [np.random.default_rng(k).dirichlet(np.ones(48) + 20 * np.eye(48)[k], 40) for k in range(18)]
    _, split, cal, test, *_ = stress.prepare(0, singles)
    for s, (a, b), c, t in zip(singles, split, cal, test):
        assert sorted([*a, *b]) == list(range(len(s)))
        assert np.array_equal(s[a], c) and np.array_equal(s[b], t)


@pytest.mark.parametrize("variant", network.VARIANTS)
def test_every_network_variant_learns_to_name_clean_single_proteins(variant):
    refs = references()
    pool = [np.tile(r, (5, 1)) for r in refs]
    totals = [np.ones(5)] * 18

    def scale(bright):
        return bright - 1

    params = network.train(np.random.default_rng(0), variant, pool, totals, refs, scale, steps=600)
    s = network.scores(params, variant, refs, np.ones(18), refs, scale)
    assert (s["one"] == np.arange(18)).mean() > 0.9


def test_network_rules_call_single_pair_and_reject():
    s = {"pair": np.array([4, 4, 4]), "one": np.array([2, 2, 2]), "second": np.array([0.0, 1.0, 1.0]),
         "third": np.array([0.0, 0.0, 1.0]), "misfit": np.zeros(3)}
    limits = {"single": 0.5, "third": 0.5, "misfit": np.inf}
    assert network.classify(s, limits).tolist() == [network.SINGLE + 2, 4, network.REJECT]


def test_triples_brightness_does_not_change_the_cells():
    pool = [np.tile(r, (5, 1)) for r in references()]
    plain = stress.make_triples(pool, references(), 20, np.random.default_rng(0))
    x, bright = stress.make_triples(pool, references(), 20, np.random.default_rng(0), totals=[np.ones(5)] * 18)
    assert (x == plain).all() and bright == pytest.approx(1)


def test_fcs_reader_takes_offsets_and_floats_from_the_file():
    keys = {"$TOT": 2, "$PAR": 2, "$BYTEORD": "4,3,2,1", "$DATATYPE": "F", "$P1N": "FSC-A",
            "$P2N": "FL1-A", "$P2S": "FITC-A"}
    text = ("|" + "|".join(f"{k}|{v}" for k, v in keys.items()) + "|").encode()
    data = np.array([[1, 2], [3, 4]], ">f4").tobytes()
    start, first = 58, 58 + len(text)
    header = f"FCS3.0    {start:8}{first - 1:8}{first:8}{first + len(data) - 1:8}{0:8}{0:8}".encode()
    x, names = fcs.read(header + text + data)
    assert names == ["FSC-A", "FITC-A"] and x.tolist() == [[1, 2], [3, 4]]


def test_compensation_recovers_marker_amounts_despite_spillover():
    spill = np.eye(4) + 0.2 * np.eye(4, k=1)
    singles = [np.tile(100 * spill[k], (5, 1)) for k in range(4)]
    amounts = np.array([[3.0, 0, 5, 0]])
    assert (amounts @ spill) @ stoich.compensation(singles, [0, 1, 2, 3]) == pytest.approx(amounts)


def test_stoich_rules_tell_one_two_and_three_markers_apart():
    refs = references()[:4]
    x = np.array([refs[2], refs[0] / 2 + refs[1] / 2, refs[:3].mean(axis=0)])
    x = x + np.random.default_rng(0).normal(0, 1e-5, x.shape)
    labels = stoich.free_mix_labels(stoich.fits(x, refs), (0.5, 0.5, 0.5))
    assert labels.tolist() == [stoich.SINGLE + 2, stoich.PAIRS.index((0, 1)), stoich.REJECT]
    s = {"second": np.array([0.0, 1, 1]), "third": np.array([0.0, 0, 1]), "one": np.array([2, 2, 2]),
         "pair": np.array([4, 4, 4])}
    assert stoich.net_labels(s, (0.5, 0.5)).tolist() == [stoich.SINGLE + 2, 4, stoich.REJECT]


def test_stoich_blends_contain_as_many_markers_as_asked():
    pool = [np.tile(r, (5, 1)) for r in references()[:4]]
    count = np.array([1, 2, 3] * 20)
    x, present = stoich.blends(np.random.default_rng(0), pool, count)
    assert (present.sum(axis=1) == count).all()
    assert x.sum(axis=1) == pytest.approx(1)


def test_lu_rule_picks_the_two_proteins_in_a_cell():
    spectra = references()
    background = np.full(48, 1 / 48)
    cells = [np.tile(1000 * r + 50 * background, (20, 1)) for r in spectra]
    refs = compare.lu_references(cells, np.tile(50 * background, (20, 1)))
    thresholds = compare.lu_thresholds(cells, refs)
    pair = np.array([600 * spectra[2] + 400 * spectra[7] + 50 * background])
    called = compare.top_pair(compare.lu_scores(pair, refs, thresholds))
    assert called.tolist() == [compare.LIBRARY.index((2, 7))]


def test_matched_points_are_nan_where_a_method_never_gets_that_far():
    c = pd.DataFrame({"seed": 0, "method": "m", "pair_correct": [0.82, 0.5],
                      "three proteins": [0.2, 0.8], "three proteins, uneven shares": [0.1, 0.7]})
    out = compare.matched(c)["mean"]
    assert out["three proteins", 0.80, "m"] == pytest.approx(0.2 + 0.6 * 0.02 / 0.32)
    assert np.isnan(out["three proteins", 0.90, "m"])


def test_brightness_ranking_lets_a_small_share_of_a_dim_protein_count():
    refs = references()
    x = (0.62 * refs[0] + 0.08 * refs[1] + 0.30 * refs[2])[None]
    even, dim = np.ones(18), np.where(np.arange(18) == 1, 0.1, 1.0)
    assert compare.brightness_ranked(x, refs, even).tolist() == [compare.LIBRARY.index((0, 2))]
    assert compare.brightness_ranked(x, refs, dim).tolist() == [compare.LIBRARY.index((0, 1))]


def test_swapping_a_reference_changes_only_that_protein():
    refs = references()
    table = {(k, "a"): r for k, r in enumerate(references(1))}
    out = refswap.variants(refs, table)
    swapped = out["mTFP1 from a"]
    assert np.array_equal(swapped[refswap.MTFP1], table[refswap.MTFP1, "a"][:])
    assert np.array_equal(np.delete(swapped, refswap.MTFP1, 0), np.delete(refs, refswap.MTFP1, 0))
    assert np.array_equal(out["all 18 from the supplement"], references(1))
