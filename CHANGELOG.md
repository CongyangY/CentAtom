# Changelog

## 1.0.0 — 2026-12-02

Initial public release accompanying the manuscript *"Annotation-free resolution of satellite and retrotransposon centromeres across eukaryotic pangenomes with CentAtom"*.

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
