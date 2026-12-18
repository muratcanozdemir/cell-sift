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
