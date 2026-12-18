# Can Akkaya, Junker and Lu be put on common axes?

Checked 2026-12-18. Paper records and full text are from PubMed / PubMed Central.

**Answer: not from these three.** Lu has the data needed. Akkaya gives the code design but, in the text retrieved, no usable spectra or per-cell values. Junker could not be read.

| | [Akkaya 2016](https://doi.org/10.4049/jimmunol.1600727) | [Junker 2022](https://doi.org/10.1002/cyto.a.24543) | [Lu 2025](https://doi.org/10.1021/acssynbio.4c00807) |
|---|---|---|---|
| Read | full text | abstract only | full text and repository |
| Code design | yes: antibody presence/absence | not in abstract (up to 20 samples) | yes: pairs of 18 fluorescent proteins |
| Labels | fluorochrome-conjugated antibodies (e.g. AF488, PE, AF647, BV421, AF700) | unknown | fluorescent proteins |
| Instrument | BD LSR-II; no filter setup in main text | full-spectrum (model not in abstract) | Cytek Aurora, 48 channels |
| Per-code intensity and spread | figures only | unknown | per-cell data |
| Downloadable data | none mentioned | unknown | [GitHub](https://github.com/birtwistlelab/MuSIC-Fluorescent-Protein-Barcodes--Spectral_Unmixing), GPL-3.0 |

## Lu: what is in the repository

- Single-protein data: 18 files, 48 channels, about 411,000 cells.
- Barcode data: 115 files, about 306,000 rows. The 72 sample IDs all map to protein pairs: 70 ordered pairs, 61 unordered, matching the paper.
- Spectra spreadsheets for two cell lines, and the analysis code (not run here).
- Gains and area scaling were adjusted for this experiment. The settings are in the paper's Table S11, which was not retrieved.

## Akkaya: detail

- 3 antibodies give 6 barcodes (singles and pairs); 4 give 10; 5 were piloted.
- Final antibody concentrations are stated (0.4 to 2.5 µg/mL).
- Adding antibodies against the same target lowered each one's intensity, so a code's position is not the sum of its single stains.

## Why the axes don't line up

- Akkaya and Lu share no labels, so "which label is present" gives disjoint axes.
- A shared physical axis would be detector channels on one instrument. Akkaya's dyes would need reference spectra for the Aurora from an outside source. That would place code centres approximately, but not their spread.

## Not retrieved

- Junker: the publisher returned HTTP 403, and Europe PMC lists it as subscription only.
- Supplements for Akkaya and Lu: download from Europe PMC failed (HTTP 500 and a timeout).

## Next step

Build the first common-axis prototype on Lu alone: compute per-barcode centres and spread in the 48 channels and see which pairs overlap. Add a second scheme only if it has per-cell data on a spectral instrument.
