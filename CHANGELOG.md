# Changelog

## 1.2.2 — 2026-12-16

- **Whole-chromosome localization.** Native auto mode searches for an interior satellite first. When only a distal array qualifies, a strong interior TE peak takes priority and the array remains a reported alternative. A distal satellite can still win in the absence of a strong interior peak.
- **TE localization.** The native scan screens tandem repeats in all modes and scales the TE end guard to 2.5% of chromosome length, capped at 20 Mb. Mixed tiles can span a continuous TE signal without contributing to similarity or defining its peak.
- **Desktop Studio.** Advanced Options now offers Auto, Retrotransposon (TE) and Tandem Satellite localization in English and Chinese. Studio records the requested mode in the run manifest.
- **Reruns.** The CLI and Studio cache FASTA indexes, whole-chromosome scans and candidate refinements across modes. Rerunning in the same directory reuses compatible repeat libraries and atom mappings, then regenerates comparisons and figures.

## 1.2.1 — 2026-12-16

- **Draft assemblies.** The CLI and Desktop Studio use the same per-FASTA organelle filter and adaptive scaffold cutoff (1% of the longest sequence, bounded to 500 kb–5 Mb). Standard chromosome names retain the 500 kb threshold when the assembly has a record of at least 2 Mb. `--min-seq-bp 0` retains all records. Explicit manifests and BED inputs bypass filtering. Run manifests report exclusions and QC counts.
- **Weak localization.** `low_confidence` flags weak TE changepoints on candidates at least 500 kb long with windows of 20 kb or larger, without moving boundaries. The CLI, whole-chromosome scan, spatial refinement panels and bilingual Studio warning explain the flag. Collapsed or unassembled arrays are possible causes.
- **Large genomes and Windows Studio.** Studio checks output permissions before indexing and accepts a portable launch folder or its parent when safe. Progress tracks completed records. Plain FASTAs use a current `.fai` or an in-memory index from a chunked scan. Refinement limits concurrent raw sequence bytes and preserves output order.
- **Sparse comparisons.** Empty and disjoint clusters use closed-form flow costs. Leave-one-out references reuse pooled cell sums. Streaming pair and turnover tables keeps zero-coverage records in the comparisons.
- **Large figures.** Age, turnover, spatial gradient and repeat architecture plots paginate large cohorts. PNG export limits raster dimensions. Plots omit `no_signal` loci by default when informative loci exist, while summary tables retain every core.

## 1.2.0 — 2026-12-16

- **Localization and experimental tracks.** `fig0_whole_chrom_scan` shows genome-wide redundancy and localization scores with refined boundaries and optional reference overlap. `--signal-track` and `--signal-label` align continuous ChIP-seq or other bedGraph/TSV data with repeat barcodes in five-track portraits and `fig6c_signal_track_overview`. Each locus uses the finest supplied resolution.
- **Cohort selection and periodicity.** `--max-portraits` cycles across chromosomes and fills the available slots with additional accessions (12 by default, 0 for all). The canonical 12-mer spectrum resolves peaks from unsmoothed counts and expands to 2,000 bp for long periods.
- **Desktop Studio Advanced Options.** Configure alignment sensitivity, known repeats, reference BED, experimental signal and gene distances. Studio disambiguates duplicate file stems and diagnoses missing chromosome matches. Optional `--normalize-chroms` in `run` and `refine` and the matching Studio control preserve original FASTA identifiers.
- **Portable builds.** The Windows smoke test checks the first indexed locus portrait. CI now runs the full suite with SciPy disabled.

- **Portable numerical parity and safety.** The SciPy-free path used by Windows portable builds now matches the regular numerical implementation, including sparse `csr_matrix.mean`. Output-directory checks, stale-success handling and process cleanup protect existing results and distinguish interrupted jobs from completed runs.
- **Reproducible libraries and comparisons.** Library construction and divergence bins are independent of input order. Two passes over REP chunks bound working memory. Equal-cost partial flows now maximize matched mass. Zero-coverage samples are isolated, and `qc_status` and `branch_conflict` report competing localization evidence.
- **Throughput.** Native 12-mer `lag_histogram`, fused `encode_sampled`, batched minimap2 calls, within-run sequence reuse and parallel plotting reduced CLI elapsed time by about 28% in the Col-CEN profile versus 1.1.0.
- **Desktop Studio and figures.** Preview mode supports on-demand PDF/SVG export. Lightweight polling reduced status payload by 99.93%; the Col-CEN GUI profile took about 46% less time. Rotated triangles label genomic lag at twice the plotted height. Plots retain long chromosomes, calculate correlations per chromosome, keep high-divergence atoms in an overflow bin and color barcodes by majority channel.

## 1.1.0 — 2026-12-10

### Improvements & Fixes
- **Manuscript-identical CLI figure suites (`centatom plot` & `centatom run`)**: Added `fig6_repeat_architecture`, `fig6b_monomer_periodicity` (gated on ≥10% SAT and significant 12-mer periodicity), `locus_portraits/` (45°-rotated triangular k-mer self-similarity + 4-track portraits), and `pangenome_synteny/` (UPGMA tree + midpoint-aligned Bézier ribbons + unnormalized `dJC` histograms), with strict single-genome vs. pangenome guardrails (`fig2`, `fig3`, and `pangenome_synteny/` omitted in single-genome runs).
- **CLI plot output controls**: Added `--figure-formats` (`png,pdf,svg` subset with editable Type-42 PDF and `<text>` SVG), `--no-locus-portraits`, and `--portrait-chromosomes`.
- **Desktop Studio (`centatom gui`) scientific integrity & CLI rendering parity**: Removed all hardcoded fallback/placeholder plot arrays and random CPU animation (missing/inapplicable figures now display explicit empty states with export disabled); Figures 2, 3, and 7 now directly display and export (`SVG`/`PDF`/`PNG`/`TIFF`) the exact images produced by the CentAtom CLI plotting engine.
- **Slim Windows x64 Portable bundle**: ~35 MB single-file distribution with a native Win32 loading progress bar launcher (`CentAtom.exe`), separate `centatom-cli.exe` terminal forwarder, static `minimap2.exe` v2.31, C sparse kernel + SciPy-free runtime fallback.
- **Comparative engine hardening**: `centatom compare` now opens only `atoms/*.atoms.tsv.gz` files referenced by `atomize_summary.tsv`, preventing stale leftover files in reused output directories from causing errors.
- **Decoupled manuscript repository**: Moved manuscript-specific composite figure assembly, supplementary tables, and peer-benchmark archives to [https://github.com/CongyangY/CentAtom-manuscript](https://github.com/CongyangY/CentAtom-manuscript) so `git clone` of `CentAtom` stays clean and lightweight.

---

## 1.0.0 — 2026-12-02

Initial public release accompanying the manuscript *"Annotation-free resolution of satellite and retrotransposon centromeres across genomes and pangenomes with CentAtom"*.

### Highlights
- **Dual-branch whole-chromosome localization (`centatom refine`)**: Combines monomer-gated tandem satellite detection (80–2,000 bp canonical 12-mer spacing check that rejects short arm microsatellites) with neighborhood 15-mer TF-IDF similarity contrast and three-segment changepoint fitting for retrotransposon-dominated chromosomes.
- **Unsupervised dual-channel repeat library (`centatom build-lib`)**: Reconstructs circular-permutation-dereplicated tandem satellite multimers (`SAT`) alongside clustered centromeric retrotransposon consensuses (`REP`), with optional post-hoc family labeling (`--annotate-lib`).
- **Base-pair non-overlapping repeat decomposition (`centatom atomize`)**: Splits long insertions (≥ 500 bp) out of tandem alignments so nested retrotransposons inside satellite arrays are resolved accurately with exact base-pair conservation, Jukes–Cantor divergence (`div_jc`), and template completeness.
- **Pan-centromere comparison and turnover (`centatom compare` & `centatom plot`)**: Computes family-by-divergence L1 distance matrices, UPGMA/NJ trees, Mantel tests against gene distance matrices, exact within-family minimum-cost partial-flow turnover (primal–dual gap < `1e-9`), and five 300-DPI PNG + vector PDF diagnostic figure suites.
- **Packaging & usability**: Portable C k-mer extension (`centatom._fast_kmer`) with automatic NumPy fallback, scalable `--threads` support, Conda/Mamba `environment.yml`, GitHub Actions CI, self-contained `examples/quickstart/` dataset, and parameterized manuscript reproduction workflows (`workflows/`).

---

## Pre-release development milestones

- **0.7.0**: Added 80–2,000 bp satellite monomer periodicity gating in native localization and automatic refinement; exported ranked nonoverlapping coarse candidates (`coarse_candidates.bed`); finalized controlled single-thread Linux x86-64 whole-chromosome benchmarks.
- **0.6.0**: Added native coarse-to-fine localization on complete chromosomes and `--coarse-bed` support for external predictors; benchmarked 42 complete chromosomes across five species.
- **0.5.0**: Screened interspersed-library fragments for tandem periodicity and satellite containment; lengthened satellite templates for improved read-back assignment.
- **0.4.0**: Added compact satellite array detection, terminal telomere repeat guards, discovery-support cluster ranking, age-band gain/loss plots, and spatial divergence tracks.
- **0.3.0**: Added automatic switching between satellite and retrotransposon refinement modes and rank-fusion boundary scoring.
- **0.2.0**: Replaced threshold walking with three-segment changepoint fitting and 5–10 kb fine edge polishing.
- **0.1.0**: Initial prototype for sequence-only centromere refinement, SAT/REP library construction, non-overlapping atomization, and partial-flow comparison.
