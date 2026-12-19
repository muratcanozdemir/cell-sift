# Result tables

These are the outputs of the analyses, as plain tables. The [dashboard](https://muratcanozdemir.github.io/cell-sift/) draws most of them.
"Recall" is the share of a barcode's cells that are read as that barcode.

| File | One row per | Says |
|---|---|---|
| `axes/centres.csv` | measured barcode | its average signal in each of 48 channels |
| `axes/pairs.csv` | two barcodes | how often they are told apart (0.5 is a coin toss) |
| `axes/per_barcode.csv` | barcode | recall, spread and closest rival |
| `axes/orders.csv` | pair made in both orders | how far apart the two orders are |
| `axes/overlap.png` | | picture of `pairs.csv` |
| `predict/summary.csv` | prediction method | decoding quality from single-protein spectra |
| `predict/per_barcode.csv` | method and barcode | the same, in detail |
| `select/all_pairs.csv` | each of 153 possible pairs | simulated recall |
| `select/set_90.csv`, `_95`, `_99` | kept pair | pairs that stay distinct at that accuracy |
| `select/simulation_check.csv` | measured barcode | simulated against real recall |
| `select/summary.csv` | accuracy target | set size and how it holds up on real data |
| `levels/summary.csv` | choice of channels | recall over 48 dye-level wells |
| `levels/per_well.csv` | channels and well | recall of that well |
| `stress/rejection.csv` | reject setting and kind of cell | correct, wrong and rejected shares over 5 seeds |
| `stress/pool.csv` | reject setting and barcode | recall and purity in a software pool |
| `stress/selection_seeds.csv` | seed, search and accuracy target | set size and real-data check |
| `stress/selection_stability.csv` | accuracy target | pairs kept in every run, and in any |
| `stress/leftover.csv` | barcode | rejection before and after adding its leftover as a component |
| `stress/leftover_summary.csv` | correction | the same, over all cells and 3 seeds |
| `transfer/barcodes.csv` | measured barcode | Förster radius, shift size and match to the transfer signature |
| `transfer/tests.csv` | test | the energy transfer checks |
| `transfer/proteins.csv` | protein | the FPbase values used |
| `network/rejection.csv` | setting, method and kind of cell | share handled correctly and rejected over 5 seeds |
| `network/per_barcode.csv` | setting, method and barcode | share of its real cells read correctly and rejected |
| `network/embedding.png` | | t-SNE of the network's embedding |
| `compare/replication.csv` | measured barcode | recall under Lu's pipeline and two other decoders, without rejection |
| `compare/curves.csv` | method and rejection setting | pair cells correct against triples rejected, mean of 5 seeds |
| `compare/matched.csv` | method, share of pairs correct and kind of triple | share of triples rejected |
| `compare/curves.png` | | picture of `curves.csv` |
| `refswap/per_barcode.csv` | reference set and barcode | recall, shift and rejection with other reference spectra |
| `refswap/summary.csv` | reference set, with or without mTFP1 | the same, averaged over barcodes |
| `stoich/rejection.csv` | run, setting, method and kind of cell | StoichRNA: share handled correctly and rejected over 3 seeds |
| `stoich/gating.csv` | run and number of markers | sample cells gated as carrying that many |
