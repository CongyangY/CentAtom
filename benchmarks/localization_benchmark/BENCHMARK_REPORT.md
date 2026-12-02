# CentAtom v0.7.0 localization benchmark

## Test design

The benchmark asks whether an annotation-free repeat signal localizes the reference centromeric interval. Wheat tests refinement of a prelocalized candidate. Col-CEN tests localization across entire chromosomes.

- **Wheat DEV** comprises 24 extended sequences on 2A and 6A. The v0.7 periodicity rule was fixed using synthetic repeats and the four complete Zavitan and Kronos 2A and 6A chromosomes. The remaining 144 wheat candidates and all five Col-CEN chromosomes were held out. Wheat accessions are shared across the two sets, with the split defined by chromosome. [Whole-chromosome evaluation](../whole_chrom_benchmark/WHOLE_CHROM_REPORT.md)
- **Wheat truth** comes from the local v9 Stage 0 normalization of the 12-accession study's Supplementary Table 3. The authors called CENH3 ChIP-seq domains and corroborated them with repeat evidence. Each local candidate has exactly 5 Mb of sequence on either side of the published interval, so this design does not measure whole-genome wheat localization or a blind search over arbitrary candidate centers. [Bian et al., Nature Genetics](https://www.nature.com/articles/s41588-026-02678-9)
- **Arabidopsis truth** is the five published Col-CEN centromere intervals in Naish et al. Table S1. Those intervals describe the CEN180-associated centromeres used for the assembly quality analysis. The paper measures CENH3 occupancy across the centromeres, with enrichment varying inside the arrays. The Table S1 interval and an independently thresholded ChIP peak would be different reference quantities. [Naish et al., Science, Table S1](https://eprints.whiterose.ac.uk/id/eprint/180492/3/Naish_resubmission.pdf)

### Methods and metrics

- **CentAtom 0.7 auto** checks whether a high-redundancy block has an 80–2,000 bp monomer-scale periodicity distinguishable from harmonics of simple repeats. TE mode fits the v0.2 self-similarity contrast. Satellite mode fits a smoothed 15-mer redundancy profile. The two v0.7 rows share coordinates, peak and runtime. The rank row evaluates the legacy smoothed rank-fusion score. The active row evaluates the selected calling score. Both are exported on the original evaluation grid.
- **CentAtom 0.4 auto** is the original compact-satellite caller before the monomer filter. The v0.6 results match its calls, peaks and modes on all 173 inputs. [Wheat replay](../whole_chrom_benchmark/wheat_cropped_regression.tsv) · [Col-CEN replay](../whole_chrom_benchmark/v0.6.0/legacy_regression.tsv)
- **CentAtom 0.2** uses raw contrast for classification and reports the two-stage changepoint interval. Col-CEN Chr1 triggers algorithmic coarse search, so its window scores for classification are separately computed at 20 kb using the same contrast formula. The called interval comes from the standard coarse-to-fine run.
- **CentAtom 0.1** uses its original smoothed rank-fusion score and contiguous median-threshold interval. Both methods use the same input records and window grids.
- **Minimap2 self** aligns the central 10 kb of each tile to the sampled tiles from the same input with `-x asm20 -f 20 -U 20,20 -D --secondary=yes -N 20`. It sums reported PAF matching-base proxies across non-diagonal chains with at least 150 matched bases, divided by tile sample length. Mapping uses minimap2 2.31-r1302 and 2 workers. [Minimap2 manual](https://lh3.github.io/minimap2/minimap2.html)
- **15-mer redundancy** computes one minus distinct canonical 15-mers divided by valid 15-mer starts in each tile.
- **Tandem periodicity** measures the fraction of bases covered by canonical 12-mer sites with successive identical-word spacings of 80–2,000 bp. This is a periodicity proxy that also detects some interspersed repeat motifs.
- The three baseline scores use a common fixed boundary caller. The caller smooths over approximately 250 kb and fits an enriched interior step with minimum span 500 kb and at least one window on either flank. The ROC uses the raw baseline scores. These compact baselines isolate three analysis paradigms. The full published tools use additional information, such as StainedGlass's pairwise identity map, CentIER's integrated repeat and sequence-specificity features, or CentroMiner's monomer clusters and remapping. [StainedGlass](https://academic.oup.com/bioinformatics/article/38/7/2049/6502275) · [CentIER](https://pmc.ncbi.nlm.nih.gov/articles/PMC11573919/) · [quarTeT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10407605/)
- Tiles are nonoverlapping 50 kb for wheat and 20 kb for Col-CEN. A tile is positive when its midpoint is inside the reference. AUPRC uses average precision. At each sensitivity threshold the reported FPR comes from the first empirical ROC point that reaches the requested TPR, keeping tied scores together. Precision, recall and F1 classify called-interval midpoints. Peak hit uses the caller's reported peak tile start. Undefined correlations are left blank.
- IoU is measured in continuous genomic coordinates. Relative boundary error is the mean of the two absolute edge errors divided by the reference span, times 100. It can exceed 100% when the mean edge displacement exceeds the reference length. Start and end errors are signed prediction minus reference. Each aggregate gives equal weight to each centromere. Timings cover score generation and calling, including self-mapping setup, and exclude shared FASTA reads, plot generation and evaluation-only score recomputation.

## Head-to-head results

![Localization benchmark](fig_benchmark_comparison.png)

| Panel | Method | AUROC | AUPRC | FPR at 90% / 80% TPR | Point-biserial r / Spearman ρ | IoU | Mean rel. edge error | ≤5% / ≤10% | Sec/core |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Wheat DEV (2A and 6A) | CentAtom 0.7 rank | 0.9249 | 0.9233 | 0.1595 / 0.0967 | 0.7408 / 0.7325 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.32 |
| Wheat DEV (2A and 6A) | CentAtom 0.7 active | 0.8671 | 0.8874 | 0.3859 / 0.2143 | 0.5915 / 0.6330 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.32 |
| Wheat DEV (2A and 6A) | CentAtom 0.4 auto | 0.9249 | 0.9233 | 0.1595 / 0.0967 | 0.7408 / 0.7325 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.78 |
| Wheat DEV (2A and 6A) | CentAtom 0.4 active | 0.8671 | 0.8874 | 0.3859 / 0.2143 | 0.5915 / 0.6330 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.78 |
| Wheat DEV (2A and 6A) | CentAtom 0.3 auto | 0.9249 | 0.9233 | 0.1595 / 0.0967 | 0.7408 / 0.7325 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.52 |
| Wheat DEV (2A and 6A) | CentAtom 0.3 active | 0.8671 | 0.8874 | 0.3859 / 0.2143 | 0.5915 / 0.6330 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.52 |
| Wheat DEV (2A and 6A) | CentAtom 0.2 TE | 0.8671 | 0.8874 | 0.3859 / 0.2143 | 0.5915 / 0.6330 | 0.8226 | 9.99% | 20.8% / 58.3% | 1.55 |
| Wheat DEV (2A and 6A) | CentAtom 0.1 | 0.9249 | 0.9233 | 0.1595 / 0.0967 | 0.7408 / 0.7325 | 0.3983 | 32.53% | 0.0% / 0.0% | 0.35 |
| Wheat DEV (2A and 6A) | Self map | 0.4693 | 0.4973 | 0.9046 / 0.8321 | -0.0364 / -0.0527 | 0.1317 | 54.48% | 0.0% / 0.0% | 0.51 |
| Wheat DEV (2A and 6A) | Redundancy | 0.8229 | 0.8527 | 0.5295 / 0.3113 | 0.5640 / 0.5569 | 0.5108 | 24.50% | 0.0% / 8.3% | 1.11 |
| Wheat DEV (2A and 6A) | Periodicity | 0.7051 | 0.7165 | 0.7365 / 0.5382 | 0.2884 / 0.3537 | 0.2353 | 40.32% | 0.0% / 0.0% | 1.90 |
| Held-out wheat candidates | CentAtom 0.7 rank | 0.9736 | 0.9726 | 0.0784 / 0.0312 | 0.8544 / 0.8163 | 0.8528 | 8.29% | 38.2% / 68.8% | 1.32 |
| Held-out wheat candidates | CentAtom 0.7 active | 0.9414 | 0.9468 | 0.1679 / 0.0640 | 0.7281 / 0.7608 | 0.8528 | 8.29% | 38.2% / 68.8% | 1.32 |
| Held-out wheat candidates | CentAtom 0.4 auto | 0.9736 | 0.9726 | 0.0784 / 0.0312 | 0.8544 / 0.8163 | 0.8332 | 9.29% | 34.7% / 65.3% | 1.64 |
| Held-out wheat candidates | CentAtom 0.4 active | 0.9394 | 0.9384 | 0.1684 / 0.0654 | 0.7199 / 0.7573 | 0.8332 | 9.29% | 34.7% / 65.3% | 1.64 |
| Held-out wheat candidates | CentAtom 0.3 auto | 0.9736 | 0.9726 | 0.0784 / 0.0312 | 0.8544 / 0.8163 | 0.8331 | 9.29% | 36.1% / 65.3% | 1.38 |
| Held-out wheat candidates | CentAtom 0.3 active | 0.9391 | 0.9377 | 0.1690 / 0.0657 | 0.7198 / 0.7568 | 0.8331 | 9.29% | 36.1% / 65.3% | 1.38 |
| Held-out wheat candidates | CentAtom 0.2 TE | 0.9411 | 0.9473 | 0.1692 / 0.0648 | 0.7280 / 0.7602 | 0.8550 | 8.21% | 38.9% / 68.8% | 1.48 |
| Held-out wheat candidates | CentAtom 0.1 | 0.9736 | 0.9726 | 0.0784 / 0.0312 | 0.8544 / 0.8163 | 0.6224 | 19.31% | 2.1% / 14.6% | 0.34 |
| Held-out wheat candidates | Self map | 0.4884 | 0.4855 | 0.8722 / 0.7933 | -0.0112 / -0.0200 | 0.1159 | 54.77% | 1.4% / 2.8% | 0.47 |
| Held-out wheat candidates | Redundancy | 0.9080 | 0.8951 | 0.2632 / 0.1163 | 0.7014 / 0.7033 | 0.7347 | 13.56% | 17.4% / 41.7% | 1.09 |
| Held-out wheat candidates | Periodicity | 0.7900 | 0.7598 | 0.5849 / 0.3740 | 0.3506 / 0.4999 | 0.4415 | 31.11% | 9.0% / 20.8% | 1.86 |
| Arabidopsis Col-CEN | CentAtom 0.7 rank | 0.9986 | 0.9889 | 0.0054 / 0.0000 | 0.7412 / 0.5112 | 0.9437 | 2.99% | 80.0% / 100.0% | 1.83 |
| Arabidopsis Col-CEN | CentAtom 0.7 active | 0.9993 | 0.9935 | 0.0026 / 0.0000 | 0.9543 / 0.5119 | 0.9437 | 2.99% | 80.0% / 100.0% | 1.83 |
| Arabidopsis Col-CEN | CentAtom 0.4 auto | 0.9986 | 0.9889 | 0.0054 / 0.0000 | 0.7412 / 0.5112 | 0.9437 | 2.99% | 80.0% / 100.0% | 1.84 |
| Arabidopsis Col-CEN | CentAtom 0.4 active | 0.9993 | 0.9935 | 0.0026 / 0.0000 | 0.9543 / 0.5119 | 0.9437 | 2.99% | 80.0% / 100.0% | 1.84 |
| Arabidopsis Col-CEN | CentAtom 0.3 auto | 0.9986 | 0.9889 | 0.0054 / 0.0000 | 0.7412 / 0.5112 | 0.9432 | 3.03% | 80.0% / 100.0% | 1.79 |
| Arabidopsis Col-CEN | CentAtom 0.3 active | 0.9993 | 0.9935 | 0.0026 / 0.0000 | 0.9526 / 0.5119 | 0.9432 | 3.03% | 80.0% / 100.0% | 1.79 |
| Arabidopsis Col-CEN | CentAtom 0.2 TE | 0.9998 | 0.9985 | 0.0000 / 0.0000 | 0.3802 / 0.5124 | 0.4219 | 105.05% | 0.0% / 20.0% | 2.06 |
| Arabidopsis Col-CEN | CentAtom 0.1 | 0.9986 | 0.9889 | 0.0054 / 0.0000 | 0.7412 / 0.5112 | 0.6072 | 33.82% | 0.0% / 0.0% | 0.59 |
| Arabidopsis Col-CEN | Self map | 0.8592 | 0.2889 | 0.2257 / 0.1833 | 0.2314 / 0.4046 | 0.3279 | 78.59% | 0.0% / 0.0% | 1.00 |
| Arabidopsis Col-CEN | Redundancy | 0.9956 | 0.9405 | 0.0091 / 0.0054 | 0.9179 / 0.5080 | 0.9432 | 3.03% | 80.0% / 100.0% | 1.38 |
| Arabidopsis Col-CEN | Periodicity | 0.9956 | 0.9331 | 0.0075 / 0.0049 | 0.9225 / 0.5080 | 0.9386 | 3.31% | 60.0% / 100.0% | 2.31 |

## Interpretation

Mean positive-window prevalence was Wheat DEV (2A and 6A) 50.6%, Held-out wheat candidates 48.3%, Arabidopsis Col-CEN 9.8%. This is the AUPRC for an uninformative constant score within each panel's macro-average.

- **Wheat DEV (2A and 6A) (n=24).** Auto selected TE in 24/24 and satellite in 0/24. Mean IoU from v0.6 to v0.7 was 0.8226 → 0.8226, with mean relative boundary error 9.99% → 9.99%. Rank and active-score AUROC were 0.9249 and 0.8671. Boundary error was ≤5% for 5/24 and ≤10% for 14/24; 24/24 peaks landed inside the reference.
  The three largest v0.7 relative errors were `NU01954/6A` (44.3%), `Zavitan/6A` (15.8%), `NU00021/6A` (15.4%).
- **Held-out wheat candidates (n=144).** Auto selected TE in 141/144 and satellite in 3/144. Mean IoU from v0.6 to v0.7 was 0.8332 → 0.8528, with mean relative boundary error 9.29% → 8.29%. Rank and active-score AUROC were 0.9736 and 0.9414. Boundary error was ≤5% for 55/144 and ≤10% for 99/144; 143/144 peaks landed inside the reference.
  The three largest v0.7 relative errors were `NU01905/7B` (43.4%), `Zavitan/4B` (35.6%), `IG77365/5B` (34.8%).
- **Arabidopsis Col-CEN (n=5).** Auto selected TE in 0/5 and satellite in 5/5. Mean IoU from v0.6 to v0.7 was 0.9437 → 0.9437, with mean relative boundary error 2.99% → 2.99%. Rank and active-score AUROC were 0.9986 and 0.9993. Boundary error was ≤5% for 4/5 and ≤10% for 5/5; 5/5 peaks landed inside the reference.
  The three largest v0.7 relative errors were `Col-0/Chr1` (6.3%), `Col-0/Chr3` (4.2%), `Col-0/Chr5` (3.0%).

The TE-mode interval matched archived v0.2 coordinates on 165/165 selections. On Col-CEN, 3/5 v0.7 calls matched the fixed redundancy baseline coordinates. The archived explicit TE replay agreed with v0.2 peak and boundary coordinates on all 168 wheat inputs. [Archived TE replay](forced_te_v04.tsv)

| Held-out wheat mode change | n | v0.6 auto IoU | v0.7 auto IoU | Forced TE IoU |
|---|---:|---:|---:|---:|
| satellite → satellite | 3 | 0.5606 | 0.5606 | 0.6643 |
| satellite → te | 15 | 0.6850 | 0.8732 | 0.8732 |
| te → te | 126 | 0.8574 | 0.8574 | 0.8574 |

Held-out wheat mean IoU was 0.8528 under v0.7 auto and 0.8550 under forced TE (auto minus TE = -0.0022). The paired subsets above show which mode changes account for the aggregate result.

Held-out wheat chromosomes meeting ≤5% error, shown as counts out of 12 per chromosome. **1A** 7/12, **1B** 3/12, **2B** 9/12, **3A** 2/12, **3B** 7/12, **4A** 0/12, **4B** 5/12, **5A** 8/12, **5B** 3/12, **6B** 4/12, **7A** 1/12, **7B** 6/12.

A model can rank positive windows well while missing the domain edges. AUROC measures window order, whereas IoU and endpoint error penalize spatial mismatch. The 5% criterion is easier in absolute base pairs for wide domains. With untied scores, the maximum Spearman correlation to a binary mask is approximately sqrt(3 × prevalence × (1 − prevalence)); this is about 0.51 at the average Col-CEN prevalence. A Spearman target of 0.95 therefore differs from an AUROC target of 0.95. The tabulations use centromeres as descriptive units, since neighboring windows and the 14 chromosomes within any accession are dependent.

### Diagnosing discordant intervals

The table contrasts the scores of bins captured by both intervals, missed reference-core bins, and predicted flank bins for representative failures. Cases include the residual DEV 6A discrepancy, the largest-error core in each held-out panel, and two examples of truncation and overextension. Scores are within-sequence means of the active calling score (bin counts).

| Panel | Sequence | Reference (Mb) | Called (Mb) | Captured score (n) | Missed core score (n) | Included flank score (n) |
|---|---|---:|---:|---:|---:|---:|
| Wheat DEV (2A and 6A) | NU01954/6A | 5.000–12.170 | 4.360–6.460 | 0.982 (29) | 0.801 (114) | 1.009 (13) |
| Held-out wheat candidates | NU01905/7B | 5.000–16.753 | 15.050–16.600 | 0.541 (31) | 0.205 (204) | NA (0) |
| Held-out wheat candidates | Kronos/4A | 5.000–11.796 | 4.600–15.060 | 0.995 (136) | NA (0) | 0.855 (73) |
| Arabidopsis Col-CEN | Col-0/Chr1 | 14.841–17.560 | 14.580–17.480 | 0.855 (132) | 0.340 (4) | 0.539 (13) |

A low score in missed bins supports a profile-contrast explanation for those errors. High-scoring included flanks indicate that repeat enrichment can continue outside the reference. The table does not assign a chromatin mechanism to either pattern.

The rank score matched the archived v0.1 score exactly on 173/173 sequences. The largest absolute score difference was 0. This agreement separates the ranking comparison from the choice of boundary caller.

Sequence tracks detect repeat architecture. CENH3 occupancy can extend into heterogeneous repeats or cover only part of a sequence-defined array. This is a plausible explanation for some mismatches, alongside competing flank repeats, low or variable enrichment within the interval and window resolution. A fixed published BED and one assembly per input cannot quantify an irreducible biological error floor. Per-core signed errors and the raw window profiles allow these explanations to be evaluated against independent chromatin and sequence annotations.

## Reproduction and outputs

Run from the CentAtom root with the specified editable environment and defaults selected on DEV.

```sh
python benchmarks/localization_benchmark/run_v07_benchmark.py
plot_cache="$(mktemp -d "$PWD/.benchmark-plot-cache.XXXXXX")"
MPLCONFIGDIR="$plot_cache" python benchmarks/localization_benchmark/make_report.py
rm -r "$plot_cache"
```

The v0.7 replay took 245.2 seconds. Earlier CentAtom and sequence baseline results are carried forward from the archived v0.4 panel. The per-core runtime values are descriptive measurements from their respective runs. [Archived benchmark](v0.4_reference/BENCHMARK_REPORT.md)

- [Per-centromere metrics](per_centromere_metrics.tsv)
- [Dataset and chromosome aggregates](benchmark_summary.tsv)
- [Raw window scores and labels](window_scores.tsv.gz)
- [Run settings and tool versions](benchmark_run.json)
- [Comparison figure (PDF)](fig_benchmark_comparison.pdf)
