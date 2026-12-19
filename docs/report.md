# Flow cytometry barcodes as vectors: what we found

Exploratory work, December 2026. Not a systematic review and not peer reviewed.

[Interactive dashboard](https://muratcanozdemir.github.io/cell-sift/)

## Question

Barcodes can be written as vectors. Can published ones be put in a common space, compared, and used to find redundant designs and gaps?

## Short answer

- **Within one study and instrument: largely yes.** Barcodes separate well, and unmeasured two-protein barcodes can be decoded from single-protein spectra.
- **Across studies: not shown.** The sources examined share neither labels nor instrument.
- **Finding gaps: only as a shortlist.** How much of each protein a new pair produces is not predicted, and this can decide whether it works.

## Literature

A quick scan (8 searches, at most 3 results each) found embeddings of cells and specimens (FATE, GPCT) and design work on single barcode libraries. It returned nothing that compares barcode schemes across publications, which does not show that no such work exists. See [literature-review.md](literature-review.md).

## Data

| Source | Barcode type | Used for |
|---|---|---|
| [Lu et al. 2025](https://doi.org/10.1021/acssynbio.4c00807) | Pairs of 18 fluorescent proteins, 48-channel spectral | 61 measured pairs, 18 single proteins |
| [Reisman et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8410645/) (`jurkatFCB`) | 8 x 6 intensity levels of two dyes | 48 wells, 2,000 cells each |
| [StoichRNA](https://zenodo.org/records/24961656) | Four fluorescent markers, 13 channels, not barcodes | A test of rejection on real cells |

[Akkaya et al. 2016](https://doi.org/10.4049/jimmunol.1600727) gives a code design but no downloadable per-cell data in the text retrieved. Junker et al. 2022 could not be read. See [common-axes-check.md](common-axes-check.md) and [more-data.md](more-data.md).

## Results

Methods, full tables and limits are in [methods.md](methods.md).

**1. Measured protein pairs separate well.** Mean recall among 61 is 0.986. All 14 pairs below 0.90 pairwise accuracy involve mTFP1+EGFP. In the 21 pairs with repeat files of the same construct, none differs more between repeats than from its nearest neighbour. Protein order is a different matter: swapping it can move a pair further than that.

**2. Unmeasured pairs can be decoded, but not placed as points.** A measured pair is close to a straight blend of its two proteins, but the proportion is hard to predict. Decoding with one fixed predicted position per pair reaches at best 0.77 among 61. Letting each cell have its own proportion reaches 0.99 among 61 and 0.96 among all 153, using single-protein spectra only. Ordinary unmixing over all 18 proteins, keeping the two largest, reaches 0.93 among 153. Lu's own pipeline reads the 61 measured barcodes at 0.90, against 0.96 for the two-protein fit on the same cells, but nearly all of that gap is the mTFP1 barcodes (0.965 against 0.968 without them). A barcode here is better seen as a line segment than a point.

**3. Intensity-level codes suffer from shared uptake.** With two dyes, 48-way recall is 0.69, and 32 of the 33 poorly separated pairs differ by both dyes moving together. Adding a third channel as an uptake reference gives 0.93. That the channel reads the constant third dye is our inference.

**4. A distinct set can be shortlisted, not guaranteed.** Greedy selection on simulated cells keeps 133 of 153 pairs at a 0.95 threshold and 49 at 0.99. On real data, 49 of 52 and 16 of 20 measured members meet the threshold. The simulation gave mTagBFP2+mKate2 0.99; real cells give 0.16 with the two-protein fit, where one protein supplies about 92% of the signal. The cells can be told apart: Lu's pipeline reads this barcode at 0.89, and ranking each protein's share against the brightness of its reference reads it at 0.88. That rule lowers the mean over 61 barcodes from 0.96 to 0.92, and it depends on which reference files give the brightness.

**5. Rejecting cells that are not pairs works, at a high price.** With a reject option, 95% of one-protein cells are recognised and 87% of simulated three-protein cells are rejected, but correct calls on real pair cells fall from 96% to 81%. In a software pool, the share of a barcode's calls that are right rises from 92% to 98%. Some barcodes are nearly lost: mTagBFP2+mKate2 keeps under 1% of its cells, although other decoders without a reject option can read it (result 4).

**6. The 99% set is not stable.** Over 10 random seeds its size runs from 40 to 52, and only 2 pairs appear in every run. The 90% and 95% sets vary much less.

**7. The rejections come from a fixed spectral shift in some barcodes.** Ten barcodes hold 75% of them. One extra component learned from half of a barcode's cells cuts rejection from 15% to 2%. Borrowing it from other barcodes that share a protein, which would also work for an unmeasured pair with such neighbours, gives 8%. It works for CyOFP1 and miRFP670 barcodes, much less for mTFP1 ones and not for mTagBFP2+mKate2. What causes the shift is not known. A stale mTFP1 reference is not the explanation for the mTFP1 barcodes: with mTFP1 spectra measured on other dates, the share of their cells rejected stays between 0.36 and 0.40 (0.37 with ours).

**8. Energy transfer does not explain the shifts in general.** Shift size does not track the Förster radius of the two proteins, and most shifts point away from where transfer would put them. mTagBFP2+mKate2 is the exception and matches closely, but it is one construct in one file. The proteins are expressed as separate chains, so transfer was not expected to be common.

**9. A small network rejects better than the fit-based rule.** Trained only on blends of single-protein cells, at its strict setting it keeps 85% of real pair cells (against 81%) while rejecting 93% of simulated three-protein cells (against 87%). It also loses mTagBFP2+mKate2: under 1% of its cells are read correctly and 97% are rejected. Without rejection it reads the 61 barcodes at 0.97, against 0.96 for the two-protein fit, and mTagBFP2+mKate2 at 0.17. Adding brightness, an unmixing design or a separate protein count did not clearly improve it. The three-protein cells are simulated.

**10. On other markers, the network also rejects real cells with too many.** On StoichRNA (four markers, 13 channels), at the lenient setting, a network trained on blends of single-colour cells rejected 86% to 90% of cells gated as carrying three markers and kept nearly all cells gated as carrying two. The fit-based rule rejected only 33% to 35%. The labels come from gating the same measurement, and these are not Lu's proteins.

**11. The network's rejection lead holds at matched cost.** When each method reads 90% of real pair cells correctly, the network rejects 91% of simulated three-protein cells, the fit-based rule 66%, and the best of our reject extensions of Lu's pipeline 43%.

## Limits

- Every sample was measured separately, not pooled, so results are probably optimistic.
- References and test data come from the same study and instrument.
- No autofluorescence subtraction in the main results. Subtracting it changes decoding little (0.96 to 0.97 among 153); it was not tried on results 1 or 4.
- The classifier for result 1 was changed after a first run gave worse results.

## If continued

1. Get expression per protein and position, or measure each new pair briefly: this is the missing input for gap finding.
2. Find a second spectral dataset with per-cell data, on another instrument, to test whether anything carries over.
3. Test on a truly pooled sample.
4. Explain the fixed spectral shift in some real barcodes (result 7): references from other dates do not remove it for mTFP1, so measure single proteins and their pairs in the same run.
5. Find a way to use reference brightness that rescues mTagBFP2+mKate2 without costing other barcodes.
