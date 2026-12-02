# CentAtom

[![CI](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml/badge.svg)](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)

**CentAtom** is an annotation-free computational framework for localizing centromere boundaries on complete chromosomes, reconstructing *de novo* tandem satellite and retrotransposon repeat libraries, resolving nested repeat organization at base-pair resolution, and quantifying pan-centromere sequence turnover directly from assembled FASTA sequences.

Operating with `minimap2` as its sole external aligner—without requiring gene models, RepeatMasker runs, or pre-curated repeat databases—CentAtom scales from compact satellite-dominated chromosomes (*Arabidopsis*, rice, human) to gigabase-scale retrotransposon-dominated grass chromosomes (wheat).

---

## Key Capabilities

1. **Dual-branch whole-chromosome localization (`centatom refine`)**
   - **Monomer-gated satellite branch**: Identifies elevated 15-mer redundancy supported by canonical 12-mer self-spacings within 80–2,000 bp, cleanly separating true centromeric monomers (*CEN178*, alpha-satellite HORs, *CentO*, *CentGm*) from chromosome-arm microsatellites such as `(GAA)n`.
   - **Neighborhood contrast retrotransposon branch**: Scores local (< 5 Mb) versus distant (> 30 Mb) sublinear 15-mer TF-IDF cosine similarity and fits a three-segment changepoint model with 5–10 kb edge polishing to isolate retrotransposon-enriched cores (*Cereba*, *Quinta*, *CRM*).
2. **Unsupervised dual-channel library construction (`centatom build-lib`)**
   - Reconstructs phase-dereplicated multi-copy tandem satellite consensuses (`SAT`) alongside hierarchically clustered interspersed retrotransposon templates (`REP`), with optional post-hoc family naming (`--annotate-lib`).
3. **Non-overlapping nested repeat decomposition (`centatom atomize`)**
   - Partitions centromeres into strictly non-overlapping base-pair segments. Long insertions (≥ 500 bp) inside satellite alignments are automatically split out so centrophilic retrotransposons (*ATHILA*, *CRR*) nested within tandem arrays are assigned to their respective `REP` families rather than masked by flanking satellites.
4. **Family-constrained turnover & publication-ready visualization (`centatom compare` & `centatom plot`)**
   - Computes cluster-by-divergence (`div_jc`) histograms, L1 distance matrices, UPGMA/NJ trees, Mantel permutation tests against host gene trees, exact within-family minimum-cost partial-flow turnover (primal–dual gap < `1e-9`), and five 300-DPI PNG + vector PDF diagnostic figure suites accompanied by an automated `FIGURE_GUIDE.md`.

---

## Installation

### Option 1: Conda / Mamba (Recommended)

Creates an isolated environment with Python, scientific dependencies, `minimap2`, and `centatom`:

```bash
git clone https://github.com/CongyangY/CentAtom.git
cd CentAtom
conda env create -f environment.yml
conda activate centatom
```

### Option 2: `pip` (with existing `minimap2`)

Requires **Python ≥ 3.10** and **`minimap2`** on `PATH` (or supplied via `--minimap2 /path/to/minimap2` or `MINIMAP2` environment variable). When a C compiler is present, the fast C k-mer encoder (`centatom._fast_kmer`) is compiled automatically; otherwise CentAtom falls back seamlessly to an identical NumPy implementation.

```bash
git clone https://github.com/CongyangY/CentAtom.git
cd CentAtom
python -m pip install -e ".[test]"
```

Verify installation and run the unit test suite:

```bash
centatom --version
centatom --help
python -m pytest -q
```

---

## 10-Second Quickstart

A self-contained 3-accession chromosome panel (520 KB total, containing a short-arm `(GAA)n` microsatellite distractor and a 178 bp satellite centromere invaded by nested 5 kb retrotransposons) is included under [`examples/quickstart/`](examples/quickstart/):

```bash
bash examples/quickstart/run_quickstart.sh
```

This runs all stages (`refine` → `build-lib` → `atomize` → `compare` → `plot`) and writes BED intervals, *de novo* repeat libraries, base-pair repeat atoms, pairwise turnover tables, and PNG/PDF figures to `examples/quickstart/output/`.

---

## Usage Guide

### 1. Localize centromeres on complete chromosomes

```bash
# Automatic coarse-to-fine localization on complete chromosome FASTA(s)
centatom refine \
  --fasta assembly.fa.gz \
  --coarse-locator native \
  --top-candidates 3 \
  --threads 4 \
  --outdir results_refine

# Refine boundaries around external or syntenic candidate intervals (0-based half-open BED)
centatom refine \
  --fasta assembly.fa.gz \
  --coarse-bed candidate_regions.bed \
  --outdir results_hybrid
```

- `--coarse-locator auto` (default) triggers two-stage whole-chromosome scanning automatically on sequences > 70 Mb; `--coarse-locator native` forces whole-chromosome scanning at any sequence length; `--coarse-locator none` refines pre-cropped windows directly.
- Outputs in `--outdir`:
  - `refined_centromeres.bed`: Final refined core coordinates (`0`-based, half-open).
  - `coarse_candidates.bed`: Up to `--top-candidates` ranked non-overlapping chromosome-wide candidates (rank 1 is refined automatically; secondary peaks are retained for inspection).
  - `refine_summary.tsv`: Selected branch (`satellite` vs `te`), peak scores, padded candidate bounds, and final core coordinates.
  - `coarse_window_profiles.tsv.gz` & `window_profiles.tsv.gz`: Chromosome-wide and fine-resolution k-mer redundancy and similarity contrast tracks.

### 2. End-to-end pangenome panel analysis

Create a tab-separated manifest (`panel.tsv`). `fasta_path` entries are resolved relative to the manifest location; `start0` and `end0` are optional (`0`-based, half-open) when supplying pre-cropped regions and left blank for complete chromosomes:

```tsv
sample	chrom	fasta_path	record	start0	end0
accA	Chr1	genomes/accA.fa.gz	Chr1		
accB	Chr1	genomes/accB.fa.gz	Chr1		
accC	Chr1	genomes/accC.fa.gz	Chr1		
```

Run the full comparative pipeline:

```bash
centatom run \
  --manifest panel.tsv \
  --outdir pangenome_out \
  --threads 8 \
  --library-records accA/Chr1,accB/Chr1 \
  --sensitivity sensitive \
  --reference-samples accA \
  --annotate-lib optional_known_repeats.fa \
  --truth-bed optional_cenh3_or_reference.bed
```

#### Individual Subcommands

Every stage of `centatom run` can also be executed independently:

| Subcommand | Purpose | Key Outputs |
| :--- | :--- | :--- |
| `centatom refine` | Dual-branch whole-chromosome localization & changepoint boundary polishing | `refined_centromeres.bed`, `refine_summary.tsv`, `coarse_candidates.bed` |
| `centatom build-lib` | Unsupervised `SAT` monomer + `REP` retrotransposon library discovery | `centatom_lib.fa`, `centatom_lib_meta.tsv` |
| `centatom atomize` | `minimap2` alignment, nested repeat splitting & non-overlapping partitioning | `atoms/*.atoms.tsv.gz`, `atomize_summary.tsv` |
| `centatom compare` | Divergence spectra, L1 distances, UPGMA/NJ trees, Mantel test & partial flow | `pairwise_distances.tsv`, `turnover_by_sample.tsv`, `turnover_by_cluster.tsv` |
| `centatom plot` | Five 300-DPI PNG + vector PDF diagnostic plots & interpretation guide | `fig1`–`fig5` (`*.png`, `*.pdf`), `FIGURE_GUIDE.md` |

Run `centatom <subcommand> --help` for full parameter documentation.

### Gene-Distance Matrix Input (`--gene-dist`)

To test concordance between centromeric repeat turnover and nuclear gene phylogeny (two-sided Mantel permutation test), pass `--gene-dist matrix.npz` containing:
- Single-panel format: string array `samples` and symmetric distance matrix `distance`; or
- Multi-chromosome format: `samples`, `chromosomes`, and chromosome × sample × sample array `D_gene_chr` (or `divergence_chr`).

### Methodological Notes on Interpretation

- **Reported coverage** measures the fraction of the inferred core assigned to *de novo* library templates.
- **Sequence divergence (`div_jc`)** measures Jukes–Cantor distance from the assigned consensus template and reflects both insertion age and within-family sequence heterogeneity.
- **Creation and Destruction** quantify unmatched repeat mass (Mb) relative to `--reference-samples` (or the leave-one-out cohort mean when unset); inferring directional evolutionary gain vs. deletion requires outgroup or ancestral polarization.

---

## Benchmarks & Manuscript Reproducibility

- **Whole-chromosome & multi-tool benchmarks**: Pre-computed summary tables, SHA256 input provenance receipts, and methodology reports for the 42-chromosome uncropped panel, 173-centromere localization ablation panel, and 6-tool standalone predictor benchmark (CentAtom, EasyCen, CentIER, CentroMiner/quarTeT, CentriVision, and RepeatOBserver) are provided in [`benchmarks/`](benchmarks/):
  - [Uncropped 42-chromosome report](benchmarks/whole_chrom_benchmark/WHOLE_CHROM_REPORT.md)
  - [Six-tool peer predictor benchmark report](benchmarks/peer_benchmark/PEER_BENCHMARK_REPORT.md)
  - [173-sequence localization & ablation report](benchmarks/localization_benchmark/BENCHMARK_REPORT.md)
- **Pangenome workflows, figures & supplementary tables**: Automated scripts to download public gapless pangenome assemblies (*Arabidopsis*, rice, and soybean), execute CentAtom cohorts, and regenerate Main Figures 1–6, Supplementary Figures S1–S14, and Supplementary Tables S1–S9 are documented in [`workflows/README.md`](workflows/README.md).

---

## Citation

If you use CentAtom in your work, please cite:

> Yi C, Han F, Liu Y. Annotation-free resolution of satellite and retrotransposon centromeres across eukaryotic pangenomes with CentAtom. (2026).

---

## License

Released under the [MIT License](LICENSE). Public genome assemblies and annotation datasets analyzed in the benchmark and workflow scripts remain subject to their respective data providers' terms.
