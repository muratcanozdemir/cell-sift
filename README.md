# cell-sift

Can flow cytometry barcodes be treated as vectors, compared, and searched for gaps?

**[Interactive dashboard](https://muratcanozdemir.github.io/cell-sift/)** · [Report](docs/report.md) · [Methods and limits](docs/methods.md)

## What a network sees

![t-SNE of the network's embedding: real pairs form separate islands](results/network/embedding.png)

A small network trained only on blends of single-protein cells, shown on cells it did not train on. Distances between islands carry no meaning. As a rejector it keeps more real pair cells than the free-mix decoder; see [methods](docs/methods.md#neural-decoders-with-a-reject-option).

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
./fetch_data.sh          # add `./fetch_data.sh stoich` (1.1 GB) for `cell-sift stoich`
                         # and `./fetch_data.sh supplement` for `cell-sift refswap`
uv sync
uv run pytest
uv run cell-sift all    # or: axes, predict, select, levels, stress, leftover, transfer, network, stoich, compare, refswap (some take several minutes)
uv run cell-sift site   # rebuild site/data.json
python3 -m http.server -d site
```

## Licence

Code: [MIT](LICENSE). The third-party data is downloaded, not included: Lu et al. 2025 (GPL-3.0; supplement CC BY-NC 4.0), DebarcodeR (MIT) protein spectra from [FPbase](https://www.fpbase.org) and [StoichRNA](https://zenodo.org/records/24961656) (CC BY 4.0).
`results/` and `site/data.json` are summaries computed from them, plus a small sample of DebarcodeR cells.
