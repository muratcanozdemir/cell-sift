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

## Second search, 2026-12-19

Looked for cells with three known proteins, pooled barcode samples, and a second spectral instrument. Searched the web, Zenodo, figshare and the Lu authors' GitHub. Not exhaustive. **No dataset found meets the first two needs for Lu's proteins.**

| Source | What it is | Use | Size, licence |
|---|---|---|---|
| [StoichRNA](https://zenodo.org/records/24961656) ([preprint](https://doi.org/10.64898/2026.10.19.760129)) | FCS files with several fluorescent reporters delivered to the same cells, plus single- and two-colour controls. CytoFLEX S (13 fluorescence channels, not spectral). Protein identities not checked. | Best lead for real cells with more than two reporters. A separate test of the reject idea, not of Lu's barcodes. | about 3.2 GB, CC BY 4.0 |
| [CELeidoscope](https://zenodo.org/records/19221995) | Spectral (BD S8), *C. elegans*, four proteins with single-colour controls. Tissue-specific expression, so few cells should carry several. | Second spectral instrument for single proteins | about 20 GB (single-colour files 18 MB each), CC BY 4.0 |
| [Lu supplement](https://api.figshare.com/v2/articles/28937896) | Spreadsheet, Tables S1 to S18 | May hold the gain settings (Table S11); tables not yet read | 90 kB, CC BY-NC 4.0 |
| [pMuSIC pool](https://www.addgene.org/pooled-library/birtwistle-pmusic-barcode/) | The 153-barcode plasmid library, as material | Would let a lab make a truly pooled sample | not data |

The Lu spectral repository has no new commits since the copy used here. FlowRepository timed out again.

### First look at StoichRNA and the Lu supplement

**StoichRNA, Figure 6:** tested with `cell-sift stoich`; see [methods.md](methods.md#real-cells-with-several-markers-stoichrna).

**Lu supplement** ([spreadsheet](https://api.figshare.com/v2/articles/28937896), tested with `cell-sift refswap`): Table S11 has the Cytek gains for HEK293T and MDA-MB-231; Table S12 the single-protein spectra on both. Between dates on one cell line spectra barely move (median cosine distance 0.00004); between cell lines, which also differ in gains, more (median 0.0006; mBeRFP 0.010, mTFP1 0.008).
