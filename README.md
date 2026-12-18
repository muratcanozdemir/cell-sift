# cell-sift

Can flow cytometry barcodes be treated as vectors, compared, and searched for gaps?

**[Interactive dashboard](https://muratcanozdemir.github.io/cell-sift/)** · [Report](docs/report.md) · [Methods and limits](docs/methods.md)

## Layout

| Path | Contents |
|---|---|
| `src/cell_sift/` | The analyses and the `cell-sift` command |
| `results/` | [Result tables](results/README.md) |
| `site/` | The dashboard: static files, deployed to GitHub Pages |
| `docs/` | Report, methods and literature notes |
| `tests/` | Unit tests, plus data checks that are skipped without the data |

## Run

Needs `git`, `curl` and [uv](https://docs.astral.sh/uv/). The data download is about 500 MB.

```sh
./fetch_data.sh
uv sync
uv run pytest
uv run cell-sift all    # or: axes, predict, select, levels, stress, leftover, transfer (some take a few minutes)
uv run cell-sift site   # rebuild site/data.json
python3 -m http.server -d site
```

## Licence

Code: [MIT](LICENSE). The third-party data is downloaded, not included: Lu et al. 2025 (GPL-3.0), DebarcodeR (MIT) and protein spectra from [FPbase](https://www.fpbase.org).
`results/` and `site/data.json` are summaries computed from them, plus a small sample of DebarcodeR cells.
