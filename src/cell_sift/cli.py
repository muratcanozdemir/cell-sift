"""`cell-sift <command>`: run one analysis, all of them, or rebuild the dashboard data."""

import argparse
import importlib

ANALYSES = {
    "axes": "barcode_axes",
    "predict": "predict_pairs",
    "select": "select_set",
    "levels": "jurkat_levels",
    "stress": "stress",
    "leftover": "leftover",
    "transfer": "transfer",
    "network": "network",
    "stoich": "stoich",
    "compare": "compare",
    "refswap": "refswap",
}


def main():
    parser = argparse.ArgumentParser(prog="cell-sift", description=__doc__)
    parser.add_argument("command", choices=[*ANALYSES, "all", "site"])
    command = parser.parse_args().command
    if command == "site":
        names = ["dashboard"]
    else:
        names = list(ANALYSES.values()) if command == "all" else [ANALYSES[command]]
    for name in names:
        importlib.import_module(f"cell_sift.{name}").main()
