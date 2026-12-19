"""The committed dashboard data must match the committed results."""

import json

import pandas as pd

from cell_sift import paths


def test_dashboard_data_matches_results():
    data = json.loads((paths.SITE / "data.json").read_text())
    assert len(data["all_pairs"]) == 153
    assert len(data["pairs"]) == len(pd.read_csv(paths.RESULTS / "axes/pairs.csv"))
    models = pd.read_csv(paths.RESULTS / "predict/summary.csv").model.tolist()
    assert [row["model"] for row in data["prediction"]] == models
    for threshold, members in data["sets"].items():
        assert members == pd.read_csv(paths.RESULTS / f"select/set_{threshold}.csv").barcode.tolist()
    matched = pd.read_csv(paths.RESULTS / "compare/matched.csv")
    assert len(data["rejection"]) == len(matched)
    assert [row["method"] for row in data["rejection"]] == matched.method.tolist()
    assert list(data["emission"]) and set(data["emission"]) == set(data["proteins"])
    points = pd.read_csv(paths.RESULTS / "network/embedding.csv")
    assert {len(data["embedding"][k]) for k in ("x", "y", "kind", "name")} == {len(points)}
