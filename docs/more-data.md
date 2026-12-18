# More barcode data

Searched 2026-12-18: Zenodo, figshare, Dryad, web search, and selected papers. Not exhaustive.

| Source | What it is | Status |
|---|---|---|
| [DebarcodeR `jurkatFCB`](https://github.com/bjreisman/DebarcodeR) ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8410645/)) | Dye intensity codes, 8 Pacific Blue x 6 Pacific Orange levels, with well labels | **Downloaded** to `data/debarcoder/`. 96,000 cells, 48 wells, 2,000 each. MIT per package DESCRIPTION. Values appear already transformed. |
| [OMIP CD45 barcoding, 38-colour](https://figshare.com/articles/dataset/32141665) | Spectral (CytoFLEX mosaic), raw and unmixed FCS, single-stain controls, pooled files | Listed only. About 7.5 GB. No licence given. Likely very few codes (CD45 Pacific Blue and RV828, judging by file names). |
| FlowRepository FR-FCM-Z368, Z369 | DebarcodeR datasets 2 and 3, named in the paper | Site did not respond. |
| FlowRepository FR-FCM-Z7ZJ | [Kwok et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10963263/) source data; accession taken from a page summary | Site did not respond. Codes are laser particles, not fluorophores. |

A web search also claimed a full-spectrum barcoding dataset at FR-FCM-Z4KK. No source for it could be found, so it is not counted.

None of these shares both labels and instrument with Lu et al., so they do not give common axes. `jurkatFCB` is a useful second kind of code: intensity levels, where Lu's are presence or absence.
