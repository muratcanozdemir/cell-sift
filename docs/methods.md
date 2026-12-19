# Methods and limits

How far apart are the barcodes in 48 detector channels, and which ones overlap?

## Run

See the [root README](../README.md).

Data: `data/lu_repo` is a clone of [birtwistlelab/MuSIC-Fluorescent-Protein-Barcodes--Spectral_Unmixing](https://github.com/birtwistlelab/MuSIC-Fluorescent-Protein-Barcodes--Spectral_Unmixing) (GPL-3.0), commit `06f68762250d`. Paper: [Lu et al. 2025](https://doi.org/10.1021/acssynbio.4c00807).

## Method

1. Keep cells whose brightest channel is at least 14,000. Set negative values to 0 and scale each cell to sum to 1, which removes overall brightness. At most 2,000 cells per file.
2. A barcode is an unordered pair of proteins. Its centre is the mean spectrum.
3. Fit one Gaussian per barcode, with its own covariance, on one half of the data and test on the other, both ways. Halves are separate files where possible (25 barcodes), otherwise a random split of cells (36). In 4 of the 25, the two halves are the two protein orders, so the test is across constructs rather than runs.

## Results

- 61 barcodes, 1,830 pairs. 14 pairs have balanced accuracy below 0.90 and 23 below 0.99. None is below 0.75.
- All 14 pairs below 0.90 involve mTFP1+EGFP. Lu also reports trouble with mTFP1.
- Picking among all 61 at once: mean recall 0.986 (0.977 for 21 split by file, 0.952 for 4 split by protein order, 0.995 for 36 split within files).
- Weakest: mTFP1+EGFP (0.67) and CyOFP1+mRuby3 (0.85).
- 21 barcodes have repeat files of the same protein order. None differs more between those repeats than from the nearest other barcode.
- Protein order can matter: EGFP-mRuby3 and mRuby3-EGFP have clearly different centres (`../results/axes/orders.csv`).

## Limits

- **Do not compare these numbers with the paper's.** Here the classifier learns from each barcode's own cells. Lu decodes from single-protein reference spectra, which is harder. For example, mClover3+mPapaya failed in the paper but is easy to recognise here.
- Each barcode was transfected and measured separately, not in one pooled sample. Run differences could make barcodes look more distinct than they are, especially for the 36 split within files.
- No autofluorescence subtraction (checked for the decoder only, below).
- The classifier was changed after a first run. A shared-covariance version gave mean recall 0.91 and misread some tight barcodes. The reported figures are therefore somewhat favourable.
- Instrument gains were set for this experiment, so centres do not carry over to other instruments.

## Outputs

`../results/axes/centres.csv`, `per_barcode.csv`, `pairs.csv`, `orders.csv`, `overlap.png`.

## Intensity-level barcodes (DebarcodeR `jurkatFCB`)

    uv run cell-sift levels

8 Pacific Blue x 6 Pacific Orange levels, 48 wells, 2,000 cells each ([Reisman et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8410645/)). Each feature is standardised. Train and test are random halves of each well.

| Features | 48-way recall | Pairs below 0.90 | Recall, shared covariance: measured centre | predicted centre |
|---|---|---|---|---|
| two dyes | 0.69 | 33 | 0.64 | 0.63 |
| + APC-H7 | 0.93 | 5 | 0.92 | 0.91 |
| + APC-H7, FSC-A, FSC-W | 0.95 | 3 | 0.94 | 0.93 |

- With two dyes, 32 of the 33 poorly separated pairs differ by both dyes moving in the same direction. Within a well the two dyes correlate at 0.96, so a high-uptake cell looks like the next level up.
- APC-H7 correlates with them at 0.94. We take it to be reading the constant-level Alexa 750 dye, which makes it a per-cell uptake reference; this is inferred, not confirmed from the file.
- Predicted centre: a well's position is estimated as row effect + column effect from the other 47 wells. On average little is lost, but some wells drop sharply (`../results/levels/per_well.csv`). This predicts an unused combination of known levels, not a new level.
- Wells were measured separately, so a truly pooled sample would likely do worse.

## Predicting pairs from single-protein spectra

    uv run cell-sift predict

Reference spectra come only from the 18 single-protein files. "Of 153" means every possible pair is a candidate; "of 61" means only the pairs that were measured.

| How the pair's position is set | Centre error (median cosine distance) | Cell recall of 153 | Cell recall of 61 |
|---|---|---|---|
| Equal mix | 0.036 | 0.58 | 0.61 |
| Weighted by single-protein brightness | 0.031 | 0.49 | 0.56 |
| Protein weights learned from the other 60 barcodes | 0.010 | 0.69 | 0.77 |
| Best possible mix (uses the answer) | 0.0006 | 0.90 | 0.93 |
| Baseline: unmix over all 18 proteins, take the two largest | n/a | 0.93 | 0.96 |
| No fixed position: each cell gets its own mix | n/a | 0.96 | 0.99 |
| The same, autofluorescence subtracted | n/a | 0.97 | 0.99 |
| Measured centres, same cosine matching (for comparison) | n/a | n/a | 0.93 |

- A measured pair is very nearly a straight mix of its two proteins. What cannot be predicted well is the proportion.
- Letting each cell choose its own proportion avoids that problem, and uses no barcode data at all.
- The baseline is non-negative least squares on each cell. Limiting the fit to two proteins does better.
- Autofluorescence is the median of `00.unstained.csv`, subtracted after the brightness cutoff from references and barcode cells. mTagBFP2+mKate2 rises only from 0.16 to 0.20.
- Weighting channels by the scatter of single-protein cells was tried as a fix for that pair and made it worse (0.02 or lower; mean recall 0.96). This trial is not part of the code.
- The main failure is mTagBFP2+mKate2 (0.16): its signal is about 92% mKate2, and 79% of its cells are read as mBeRFP+mKate2. Lu also reports reduced performance for it, but their pipeline still reads it at 0.89 ([below](#against-lus-own-pipeline)).
- Lu's decoder thresholds each protein. For a comparison on the same cells, see [below](#against-lus-own-pipeline).
- The decoder is told every cell carries two different proteins. It was not tested on cells with one, or three or more.
- References and barcodes come from the same study and instrument. Except for the one row above, no autofluorescence subtraction.

## Scoring all 153 pairs and picking a distinct set

    uv run cell-sift select

Cells for every pair are made by blending two real single-protein cells, with proportions borrowed from the measured pairs. They are decoded with the free-mix decoder. The worst pair is dropped until all survivors reach a threshold. The search is greedy, so larger sets may exist. Thresholds apply to simulated cells.

| Threshold | Set size | Measured members | Of those, reaching it on real cells | Real mean recall, selected | Real mean recall, random sets of same size |
|---|---|---|---|---|---|
| 0.90 | 147 | 59 | 57 | 0.972 | 0.965 |
| 0.95 | 133 | 52 | 49 | 0.971 | 0.966 |
| 0.99 | 49 | 20 | 16 | 0.995 | 0.984 |

**Do not treat a set as guaranteed.** On the 61 measured pairs the simulation matches the average (0.968 simulated, 0.964 real) but ranks pairs only loosely (rank correlation 0.47). It gave mTagBFP2+mKate2 0.99; real cells give 0.16. In that pair one protein supplies about 92% of the signal, and a simulation that borrows proportions from other pairs cannot foresee that.

Outputs in `../results/select/`: `set_90.csv`, `set_95.csv`, `set_99.csv`, `all_pairs.csv`, `simulation_check.csv`, `summary.csv`.

## Harder tests of the decoder

    uv run cell-sift stress

**Reject option.** A cell is called one protein if a second adds little to the fit, and rejected if no pair fits it or a third protein fits much better. The three thresholds are set on one half of the single-protein cells and blends of them; reference spectra come from the same half. No barcode data is used to set them. Testing uses the other half and up to 500 cells per barcode. "Lenient" aims to recognise 95% of single-protein cells and lets each rejection rule discard 1% of calibration blends; "strict" uses 99% and 5%. Means over 5 seeds:

| Cells | No rejection: correct | Lenient: correct | Strict: correct |
|---|---|---|---|
| two proteins, real barcodes | 0.96 | 0.81 | 0.74 |
| two proteins, simulated | 0.98 | 0.96 | 0.90 |
| one protein, real | 0 | 0.95 | 0.98 |
| three proteins, simulated (correct means rejected) | 0 | 0.87 | 0.93 |

- Real pair cells are rejected far more often than simulated ones (15% against 2%, lenient), almost all by the third-protein rule. The cause is not known. Subtracting autofluorescence made it worse (21%, one seed, not part of the code).
- No unstained cell passes the brightness cutoff, so cells with no protein are removed before decoding.

**Software pool.** Calls for barcode cells are mixed with one-protein cells (10% of the pool) and three-protein cells (5%); these shares are assumed. The decoder works cell by cell, so pooling changes no individual call. What it adds is purity: the share of cells given a barcode's name that really carry it.

| | No rejection | Lenient | Strict |
|---|---|---|---|
| Mean recall | 0.96 | 0.82 | 0.75 |
| Mean purity | 0.92 | 0.98 | 0.99 |
| Lowest purity | 0.79 | 0.52 | 0.67 |
| Pool called as one of the 92 unmeasured pairs | 10.9% | 1.1% | 0.3% |

This pool has no run-to-run differences beyond those between the files, and nothing like cell doublets. Only a real pooled sample can test those.

**Repeated seeds.** The set selection was run with 10 seeds, each with the greedy search and with a variant that drops one of the three worst pairs at random.

| Threshold | Set size | Measured members reaching it on real cells | Pairs in every run | Pairs in any run |
|---|---|---|---|---|
| 0.90 | 146-149 | 54-57 of 57-60 | 145 | 150 |
| 0.95 | 131-136 | 48-50 of 51-53 | 129 | 141 |
| 0.99 | 40-52 | 11-19 of 13-21 | 2 | 89 |

Treat any one 99% set as an example, not a result. The `set_99.csv` above is one such run.

Outputs in `../results/stress/`: `rejection.csv`, `pool.csv`, `selection_seeds.csv`, `selection_stability.csv`.

## What the pair fit leaves over

    uv run cell-sift leftover

The third-protein rule causes nearly all rejections of real pairs. For each barcode, the mean of what remains after fitting its two references is added as one extra component. Lenient setting, up to 300 cells per file, means over 3 seeds:

| Extra component | Real pair cells rejected by the rule |
|---|---|
| none | 14.7% |
| own, learned on the other half of the barcode's cells | 1.6% |
| own, learned on another file (barcodes with several files only: 14.2% before) | 4.5% |
| borrowed from other barcodes sharing a protein | 7.9% |

- The shift is reproducible: it holds across cells and largely across files, so it is not random noise.
- Borrowing works where the shift follows a protein (CyOFP1+miRFP670: 86% to 0%) and fails where it is particular to the pair (mTagBFP2+mKate2: 70% to 70%).
- The cost: simulated three-protein cells rejected by the reject option fall from 87% to 82% with borrowed components.
- The extra component is offered only to the cell's own pair (to the best-fitting pair for three-protein cells). Offering it to all 153 pairs would reject no more cells than reported, and could let more three-protein cells through.
- It needs barcode data, unlike the decoder itself. It was applied to rejection only, not to which pair is called.
- Possible causes, neither tested: energy transfer between the two proteins, or single-protein references that do not match the proteins as expressed in pairs.

Outputs in `../results/stress/`: `leftover.csv`, `leftover_summary.csv`.

## Is the shift energy transfer?

    uv run cell-sift transfer

[Lu et al.](https://doi.org/10.1021/acssynbio.4c00807) express the two proteins as separate chains, split by a tandem P2A-T2A sequence, and report that fusion products were largely negligible. Transfer needs the proteins to stay close. Two tests, over the 61 measured barcodes:

| Test | Transfer predicts | Found |
|---|---|---|
| Rank correlation of Förster radius with shift size | positive | -0.07 (one-sided p 0.69) |
| Rank correlation of Förster radius with rejected share | positive | 0.12 (one-sided p 0.24) |
| Median cosine between shift and predicted transfer signature | positive | -0.45 (21% of barcodes positive) |

- The donor is taken to be the protein with the bluer emission.
- p-values shuffle which protein has which spectra, because barcodes share proteins.
- Most mTFP1 barcodes point strongly against transfer: more mTFP1-like signal than a blend allows. A mismatched mTFP1 reference is a suspect, not tested.
- mTagBFP2+mKate2 has cosine 0.84, higher than with any unrelated pair's signature. A fraction of uncleaved protein would do this; it is one construct in one file.
- Radii use FPbase spectra and assume random orientation. They rank pairs and say nothing about actual distance.
- The signature takes emission shapes from the single-protein references, so a wrong reference affects this test too.

Outputs in `../results/transfer/`: `barcodes.csv`, `tests.csv`, `proteins.csv`.

## Neural decoders with a reject option

    uv run cell-sift network

Small networks (three hidden layers of 256, 256 and 32) trained only on blends of one, two or three real single-protein cells. The split is that of the reject option above; the calibration half is split again, 80% for training and 20% for thresholds. No barcode cell is used until testing. 5 seeds.

Variants: **base** has one output per protein. **unmixing** outputs each protein's share and must rebuild the spectrum from references it may correct. **brightness** also sees the cell's total signal. **count** has a separate output for the number of proteins.

Share of cells handled correctly (for three proteins, rejected):

| Cells | Setting | Free mix | Base | Unmixing | Brightness | Count |
|---|---|---|---|---|---|---|
| pair, real | lenient | 0.81 | 0.93 | 0.90 | 0.94 | 0.91 |
| pair, real | strict | 0.74 | 0.85 | 0.83 | 0.87 | 0.83 |
| pair, simulated | lenient | 0.96 | 0.98 | 0.97 | 0.98 | 0.98 |
| pair, simulated | strict | 0.90 | 0.94 | 0.88 | 0.94 | 0.92 |
| one protein | lenient | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 |
| one protein | strict | 0.98 | 0.99 | 0.98 | 0.99 | 0.99 |
| three proteins | lenient | 0.87 | 0.86 | 0.65 | 0.87 | 0.78 |
| three proteins | strict | 0.93 | 0.93 | 0.83 | 0.94 | 0.89 |
| three proteins, uneven shares | lenient | 0.69 | 0.66 | 0.41 | 0.68 | 0.58 |
| three proteins, uneven shares | strict | 0.78 | 0.76 | 0.60 | 0.78 | 0.71 |

- **Base, strict, beats free mix, lenient,** on real pairs (0.85 against 0.81), one protein (0.99 against 0.95) and three proteins (0.93 against 0.87; uneven 0.76 against 0.69). It is worse on simulated pairs (0.94 against 0.96).
- **Training blends have their scatter scaled back up after averaging,** like the test cells. An earlier run without this gave nearly the same result at matched cost (three proteins rejected at 0.90 real pairs correct: 0.90 then, 0.91 now). At the fixed settings it moved along the trade-off: more three-protein cells rejected, fewer real pairs kept.
- **None of the three variants clearly improves on base.** Unmixing and count are worse. Its corrections can only be learned from blends, which contain none of the shifts seen in real pairs; its loss weights were not tuned.
- **Brightness adds little and cannot be checked.** Simulated cells take a weighted average of their parents' brightness, which is an assumption. Tripling the brightness of three-protein cells changes little (lenient 0.87 to 0.85).
- Three-protein cells are all simulated, much as in training. "Uneven shares" draws the proportions differently and every method does worse on it. Real three-protein cells are needed.
- An earlier trial, not part of the code and run before the scatter was scaled back up, added the free-mix decoder's misfit and third-protein rules on top of the base network: at the lenient setting three-protein rejection rose from 0.82 to 0.91, but real pairs fell from 0.94 to 0.82. Random channel shifts in training made three-protein rejection worse.

**Per barcode** (`per_barcode.csv`, real pair cells, means over 5 seeds):

| Setting | Method | Mean correct | Barcodes below 0.5 | mTagBFP2+mKate2 |
|---|---|---|---|---|
| lenient | free mix | 0.81 | 9 | 0.004 |
| lenient | base network | 0.93 | 1 | 0.001 |
| strict | free mix | 0.75 | 16 | 0.001 |
| strict | base network | 0.85 | 5 | 0.001 |

- The network's higher average does not rescue mTagBFP2+mKate2: it rejects 97% of its cells at the lenient setting.
- At the strict setting it also reads only 0.17 of mClover3+mPapaya.

Outputs in `../results/network/`: `rejection.csv`, `per_barcode.csv`, `embedding.png`.

## Real cells with several markers (StoichRNA)

    ./fetch_data.sh stoich
    uv run cell-sift stoich

Figure 6 of [StoichRNA](https://zenodo.org/records/24961656) (CC BY 4.0): two runs (NOR, NAND) on a CytoFLEX S with 13 fluorescence channels and four markers (BFP, GFP, RFP, iRFP). The reject-option decoders are rebuilt for these four markers and learn only from blends of single-colour cells. **These are not Lu's proteins, and the numbers do not transfer to Lu's barcodes.** 3 seeds.

Which markers a cell carries is decided by gating four main channels, compensated with the single-colour tubes. A marker counts as present above 99.9% of cells that lack it. Which tube holds which colour is inferred from its channel pattern.

Share of cells handled correctly (for three or four markers, rejected), range over the two runs:

| Cells | Lenient: free mix | Lenient: network | Strict: free mix | Strict: network |
|---|---|---|---|---|
| one colour, real | 0.93-0.94 | 0.95 | 0.93-0.94 | 0.99 |
| two colours, real, gated | 0.98-0.99 | 1.00 | 0.90-0.95 | 0.99-1.00 |
| two colours, simulated | 0.82-0.88 | 0.99 | 0.78-0.83 | 0.95 |
| three markers, real, gated | 0.33-0.35 | 0.86-0.90 | 0.42-0.52 | 0.93-0.96 |
| three markers, simulated | 0.35-0.41 | 0.98 | 0.56-0.78 | 1.00 |
| four markers, real, gated | 0.14-0.23 | 0.94-0.98 | 0.30-0.55 | 0.99-1.00 |

- **The network's rejection holds on real cells,** though less well than on simulated ones for three markers (0.86-0.90 against 0.98, lenient).
- **The free-mix rule rejects poorly here,** unlike on Lu's data. Why was not investigated.
- In the two-colour tubes, where no third marker is present, the share of all bright cells rejected (no gating needed) is 0.005-0.007 for the network and 0.01-0.02 for free mix at the lenient setting, 0.02-0.03 and 0.07-0.13 at the strict one.

Limits:

- "Real" truth is a gate on the same measurement the decoders read, not an independent label. Cells with a weak extra marker fall below the gate and are counted as having fewer.
- The gated two-colour cells exclude those where one marker is below the gate, so they are easier than the whole tube.
- Four markers in 13 channels is a much smaller problem than 18 proteins in 48.
- One instrument, and two runs two days apart. Single-colour references come from the same run as the test cells.

Outputs in `../results/stoich/`: `rejection.csv`, `gating.csv`.

## Is the mTFP1 reference stale?

    ./fetch_data.sh supplement
    uv run cell-sift refswap

Table S12 of [Lu's supplement](https://api.figshare.com/v2/articles/28937896) (CC BY-NC 4.0) gives each single protein's spectrum on up to three dates, on HEK293T. Each was swapped in for ours. Lenient setting, means over 3 seeds, averaged over barcodes:

| References | mTFP1 barcodes: recall | shift size | rejected | Others: recall | shift size | rejected |
|---|---|---|---|---|---|---|
| ours | 0.937 | 0.0175 | 0.37 | 0.967 | 0.0117 | 0.08 |
| mTFP1 from 071723 | 0.946 | 0.0158 | 0.36 | 0.967 | 0.0117 | 0.08 |
| mTFP1 from 071023 | 0.944 | 0.0163 | 0.39 | 0.967 | 0.0117 | 0.08 |
| mTFP1 from 062623 | 0.944 | 0.0163 | 0.40 | 0.967 | 0.0117 | 0.08 |
| all 18 from the supplement | 0.970 | 0.0136 | 0.31 | 0.968 | 0.0102 | 0.13 |

- **Another date's mTFP1 reference changes little.** The shift shrinks by under 10%, and rejection does not clearly fall.
- Replacing all 18 helps the mTFP1 barcodes somewhat, but rejects more of the other barcodes.
- The supplement's spectra were processed by the instrument software, not as ours are, so differences mix date and processing.
- This does not rule out that mTFP1 as expressed in a pair differs from mTFP1 alone.
- The 14 poorly separated pairs compare measured barcodes with each other, so a reference cannot change them.

Outputs in `../results/refswap/`: `per_barcode.csv`, `summary.csv`.

## Against Lu's own pipeline

    uv run cell-sift compare

Lu's classification, re-implemented from steps 1, 2, 4, 6 and 11 of their code: unmix each cell against 18 single-protein references and an unstained one, divide by a per-protein threshold, take the two highest. Their code was not run. The per-barcode results agree with their published Fig. 4C where checked (for example mClover3+mPapaya 0.050 against 0.047, mTFP1+mClover3 0.109 against 0.110, mTFP1+EGFP 0.746 against 0.746).

**Without rejection,** all 61 measured barcodes, all cells above the cutoff:

| Decoder | Mean recall | Barcodes below 0.90 | Mean recall, 48 without mTFP1 |
|---|---|---|---|
| Lu's pipeline | 0.901 | 11 | 0.965 |
| Lu's pipeline, no thresholds | 0.910 | 10 | 0.966 |
| unmix all 18, take two largest | 0.927 | 10 | 0.949 |
| unmix all 18, rank by share / brightness | 0.918 | 11 | 0.964 |
| two-protein fit (free mix) | 0.962 | 5 | 0.968 |
| network, no reject option (mean of 5 seeds) | 0.968 | 3 | 0.967 |

- **The lead over Lu is almost all mTFP1.** Lu reports trouble with it and also analyses the library without it. Here its barcodes are only left out of the average; thresholds and unmixing were not redone without it.
- **Each has a barcode the other loses.** mClover3+mPapaya: 0.05 for Lu, 0.97 for free mix. mTagBFP2+mKate2: 0.89 for Lu, 0.16 for free mix. So the latter is not unrecoverable, as the earlier results here suggested.
- **What rescues mTagBFP2+mKate2 is brightness, not thresholds.** Lu reads it at 0.894, and at 0.898 with every threshold set to 1. Their references keep their intensity, so a protein's abundance is relative to how bright it is. Dividing each share from our unit spectra by the brightness of Lu's reference gives 0.877, against 0.009 without.
- **That rule is not a free gain.** It lowers the mean from 0.962 (two-protein fit) to 0.918. Brightness taken from the singlet files does not rescue the barcode (tried once, not part of the code), because the two sets of files rank the proteins' brightness differently. So thresholds or brightness were not added to the two-protein fit.
- The network is trained on half of the single-protein cells and reads mTagBFP2+mKate2 at 0.170. Against the two-protein fit it is better by over 0.05 on five barcodes, four of them with mTFP1, and worse on mClover3+mPapaya (by 0.21).
- Each method keeps its own preprocessing: Lu's unstained reference against no background subtraction in the others.

**With rejection,** share of simulated three-protein cells rejected when a given share of real pair cells is read correctly. All methods learn from the same calibration halves; means over 5 seeds:

| Real pair cells correct | Free mix | Network | Lu, best variant |
|---|---|---|---|
| 0.80 | 0.88 | 0.96 | 0.70 |
| 0.85 | 0.80 | 0.94 | 0.60 |
| 0.90 | 0.66 | 0.91 | 0.43 |
| 0.90, uneven shares | 0.47 | 0.73 | 0.29 |

- **The network is ahead at every point in this table.** Below about 0.7 pair cells correct the free mix rejects as much or more (`curves.png`). The three-protein cells are simulated in the same way as its training cells, which favours it.
- **Lu's pipeline has no reject option.** The scores here are our extension: a high third score rejects. Six variants were tried (the third score alone, over the first or over the second; with or without a single-protein call), and the column shows the best at each point, chosen on test results, which favours it. It says nothing against their method for what it was built to do.

Outputs in `../results/compare/`: `replication.csv`, `curves.csv`, `matched.csv`, `curves.png`.
