# Flow cytometry barcodes and embeddings: starting guide

Quick scan, 2026-12-18. This is not a systematic review. Findings come from abstracts and search records returned by Consensus; no full text was checked.

## Question and short answer

Can published barcode schemes be represented in a common vector space and compared?

In these results, embedding work represents **cells or specimens**, and barcode design work concerns **building one library** so its codes can be told apart. None of the returned papers embeds or compares barcode schemes across publications. With 3 results per search, this does not show that no such work exists.

## Start here

1. [McCarthy et al. 2023, Theory for High-Throughput Genetic Interaction Screening](https://consensus.app/papers/details/w:d655d80e-54a9-4bff-84ad-382251611832/?utm_source=claude_code). Proposes about 10^5 spectrally unique barcodes from 18 fluorescent proteins, based on simulation. Closest match to a barcode design space.
2. [Lu et al. 2025, Genetically Encoded Fluorescence Barcodes](https://consensus.app/papers/details/w:317fe013-4751-44b2-96b7-d443bd785499/?utm_source=claude_code). Experimental test: a library of about 150 barcodes, 61 tested, many with true positive rates above 99%. Appears to follow from paper 1.
3. [Weijler et al. 2024, FATE (WACV)](https://consensus.app/papers/details/w:a15687c1-e9f3-446a-bceb-832ec72bae4f/?utm_source=claude_code). Shared embedding space across samples with different measured features, shown on AML cancer cell detection. Code is public.
4. [Akkaya et al. 2016, Antibody-Based Barcoding](https://consensus.app/papers/details/w:7ca1b7e2-3b1f-48d8-bd60-48cd86f7189f/?utm_source=claude_code). Combinations of one antibody on different fluorochromes.
5. [Krutzik et al. 2011, Fluorescent Cell Barcoding](https://consensus.app/papers/details/w:71df7c7c-0c97-4bb9-8f68-d5994a3ffb2e/?utm_source=claude_code). Protocol for dye-based barcoding, with practical constraints.

## How the barcoding examples line up

- 2011: dye-based fluorescent cell barcoding protocol (Krutzik, above). The method itself may be older.
- 2015: [Mei et al.](https://consensus.app/papers/details/w:d7b05360-a8ca-4eae-9306-9d61ba3d3720/?utm_source=claude_code), mass cytometry, up to 20 samples using exactly three of six CD45 tags. A clear example of a redundant code used to reject aggregates.
- 2016: antibody-based (Akkaya, above).
- 2022: [Junker et al.](https://consensus.app/papers/details/w:4c9ad393-5f89-44bc-82b8-36ffd34535a9/?utm_source=claude_code), full-spectrum platform, up to 20 donors.
- 2023: [Kwok et al.](https://consensus.app/papers/details/w:45e61ce9-2015-43c7-b83e-cc81bfa1e6f4/?utm_source=claude_code), optical barcoding with multi-pass acquisition. It is sometimes cited as 2024 (the issue year); the search record says 2023. The barcodes here track individual cells, not samples.

## Embedding work (cells and specimens)

- [GPCT, Zhuang et al. 2026](https://consensus.app/papers/details/w:0ffb58aa-2992-4e57-ab54-be1c75690df8/?utm_source=claude_code): variable marker panels, sample-level prediction. bioRxiv preprint.
- [CytoBERT, Qadri et al. 2026](https://consensus.app/papers/details/w:37a624fc-15b7-4032-b29e-83265ee5aa32/?utm_source=claude_code): open weights, variable panels. arXiv preprint.
- [EventHorizon, Medina Grespan et al. 2026](https://consensus.app/papers/details/w:1585a5cf-0cd9-4a79-a3f9-6aebdde1dff8/?utm_source=claude_code): specimen-level embeddings from clinical data. bioRxiv preprint. Reports that decision thresholds shifted between sites.

## Related, further from the question

- Demultiplexing of sequencing-read hashtags: [Boggy et al. 2022](https://consensus.app/papers/details/w:4ce033bb-a5ee-4d49-a2fa-5cd604a29d3d/?utm_source=claude_code), [Sayed et al. 2024](https://consensus.app/papers/details/w:65cbddc6-5f8d-44d1-8dbc-474956f25ffe/?utm_source=claude_code).
- Choosing separable fluorescent proteins for imaging: [CoSiDeX, Patino et al. 2025](https://consensus.app/papers/details/w:abf2f4a3-5563-4346-a512-0c23474c9c9f/?utm_source=claude_code) (preprint).
- Bead and particle barcodes: [Eguchi et al. 2026](https://consensus.app/papers/details/w:8f1282e7-d8e8-49fc-8495-4bcc3bcc5d28/?utm_source=claude_code), [Wang et al. 2021](https://consensus.app/papers/details/w:bab2c976-1e42-411c-9f47-b0e349a50b95/?utm_source=claude_code).

## Open questions and next queries

- Can schemes from different papers be put on common axes (for example, reference emission spectra)? Query: spectral reference libraries across cytometers.
- Do papers report enough per-code intensity and spread to estimate separability? Check supplements of Akkaya, Junker and Lu.
- Has coding theory been applied to fluorescence barcodes? Query: minimum distance, error-correcting fluorescent barcodes. Imaging-based transcriptomics codebooks are a likely neighbouring field, not searched here.

Research groups: too few results to identify recurring groups.

## Search audit

No filters. Each search returned at most 3 results (plan limit). No failures. 8 searches, 16 unique papers shown, 16 cited.

1. learned embeddings for flow cytometry data with variable marker panels
2. fluorescent cell barcoding, antibody-based or spectral
3. design of combinatorial fluorescence barcode codebooks
4. FATE feature-agnostic transformer encoder
5. antibody-based barcoding with CD45 conjugates
6. full-spectrum flow cytometry barcoding
7. theory of high-diversity fluorescent protein barcode libraries
8. computational optimisation of barcode combinations for demultiplexing
