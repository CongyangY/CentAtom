# CentAtom

<p align="left">
  <a href="README.md"><img src="https://img.shields.io/badge/🌐_Language-English_(Current)-1d4ed8?style=for-the-badge" alt="English Documentation" /></a>
  <a href="README_zh.md"><img src="https://img.shields.io/badge/🌐_语言切换-简体中文文档_(中文版)-0f766e?style=for-the-badge" alt="简体中文文档" /></a>
  <a href="https://github.com/CongyangY/CentAtom/releases/latest"><img src="https://img.shields.io/badge/⬇️_Windows_GUI_&_CMD-Download_Portable_.ZIP-16a34a?style=for-the-badge&logo=windows" alt="Download Windows Portable ZIP" /></a>
</p>

**🌐 Language / 文档语言: English (Default) | [👉 点击切换简体中文版说明文档 (README_zh.md)](README_zh.md)**

[![CI](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml/badge.svg)](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml)
[![Windows Portable Build](https://github.com/CongyangY/CentAtom/actions/workflows/build_windows_portable.yml/badge.svg)](https://github.com/CongyangY/CentAtom/actions/workflows/build_windows_portable.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)
[![DOI](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.35187055-blue)](https://doi.org/10.6084/m9.figshare.35187055)

**CentAtom** is an annotation-free computational framework for localizing centromere boundaries on complete chromosomes, reconstructing *de novo* tandem satellite and retrotransposon repeat libraries, resolving nested repeat organization at base-pair resolution, and quantifying pan-centromere sequence turnover directly from assembled FASTA sequences.

Operating with `minimap2` as its sole external aligner—without requiring gene models, RepeatMasker runs, or pre-curated repeat databases—CentAtom scales from compact satellite-dominated chromosomes (*Arabidopsis*, rice, human) to gigabase-scale retrotransposon-dominated grass chromosomes (wheat).

> [!TIP]
> ### 📦 Direct ZIP Downloads (No `git` or Environment Setup Needed!)
> * **🪟 Windows 10/11 Zero-Install Desktop & CMD Bundle (`CentAtom-v1.2.2-Windows-x64-Portable.zip`)**: [**👉 Download Latest Windows Portable `.ZIP` from GitHub Releases**](https://github.com/CongyangY/CentAtom/releases/latest)
>   * **Point-and-Click GUI (Zero Console Box)**: Unzip and double-click **`CentAtom.exe`**. Pre-bundles official static `minimap2.exe` (v2.31) and C k-mer acceleration—no Python, Conda, WSL, or `PATH` setup required.
>   * **Windows `CMD` / PowerShell CLI**: Includes **`centatom-cli.exe`** in the same folder for running all CLI subcommands in Windows `CMD` (`centatom-cli.exe run --fasta ...`).
> * **📁 Source Code `.ZIP` Archive (Linux / macOS / Windows Python)**: [**👉 Download Source Code `.ZIP`**](https://github.com/CongyangY/CentAtom/archive/refs/heads/main.zip) *(or clone via `git clone` / install via `conda` & `pip` below).*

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
   - Computes cluster-by-divergence (`div_jc`) histograms, L1 distance matrices, UPGMA/NJ trees, Mantel permutation tests against host gene trees, exact within-family minimum-cost partial-flow turnover (primal–dual gap < `1e-9`), and publication-grade figure suites (`fig0`–`fig6c`, `locus_portraits/` 45° self-similarity portraits, and `pangenome_synteny/` UPGMA-ribbon-`dJC` triads as 300-DPI PNG, Type-42 editable Arial PDF, and optional SVG) with strict single-genome vs. pangenome guardrails and an automated `FIGURE_GUIDE.md`.
5. **Interactive Desktop Visual Studio (`centatom gui` / `CentAtom.exe`)**
   - Built-in bilingual (**English | 中文**) graphical studio featuring single-species and batch multi-file/folder pangenome import, hardware-capped CPU core control with live CPU/RAM/step progress, 8 scientific journal color palettes, `?` plot reading guides, draggable & inline-editable **Arial** vector figures, and one-click **SVG / Type-42 PDF / 300-DPI PNG / 300-DPI TIFF / Excel (`.xlsx`)** export.

---

## Installation

### Method 1: Windows Zero-Install Portable `.ZIP` (Double-Click GUI + `CMD` CLI)

1. Download **`CentAtom-v1.2.2-Windows-x64-Portable.zip`** from [**GitHub Releases**](https://github.com/CongyangY/CentAtom/releases/latest).
2. Extract the entire archive to any local folder (e.g. `D:\CentAtom` — ultra-lightweight ~35 MB unzipped).
3. **To use the Graphical Interface**: Double-click **`CentAtom.exe`** (an instant progress-bar splash screen appears while the single-file engine initializes, with zero black console window).
4. **To use in Windows `CMD` or PowerShell**: Open `cmd.exe` in that folder and run `centatom-cli.exe --help` (bundled `bin\minimap2.exe` is detected automatically).

### Method 2: `git clone` + Conda / Mamba (Recommended for Linux / macOS / HPC)

Creates an isolated environment with Python, scientific dependencies, `minimap2`, and `centatom`:

```bash
git clone https://github.com/CongyangY/CentAtom.git
cd CentAtom
conda env create -f environment.yml
conda activate centatom
```

*(If you do not have `git` installed, download and unzip [**CentAtom-main.zip**](https://github.com/CongyangY/CentAtom/archive/refs/heads/main.zip), `cd CentAtom-main`, and run the same `conda env create -f environment.yml` command.)*

### Method 3: `git clone` (or `.ZIP`) + `pip` (with existing `minimap2`)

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

- **Linux / macOS Terminal**:
  ```bash
  bash examples/quickstart/run_quickstart.sh
  ```
- **Windows CMD with the portable CLI**. The ZIP contains `centatom-cli.exe` beside `CentAtom.exe`. The GUI demo is embedded in the engine. For the CLI, copy the [Quickstart folder](examples/quickstart/) from the matching source archive to `examples\quickstart` beside the executables, including its `data` subfolder. Open CMD in the folder containing `centatom-cli.exe` and run
  ```cmd
  .\centatom-cli.exe run --manifest examples\quickstart\panel.tsv --outdir examples\quickstart\output --window-bp 20000 --refine-mode auto --annotate-lib examples\quickstart\known_repeats.fa --reference-samples accA --truth-bed examples\quickstart\truth_centromeres.bed --threads 2
  ```
- **Interactive Desktop Studio (Windows / macOS / Linux)**:
  ```bash
  centatom gui
  ```
  *(Or simply double-click `CentAtom.exe` on Windows—the Quickstart demo inputs are pre-loaded so you can click **Run** immediately.)*

This runs all stages (`refine` → `build-lib` → `atomize` → `compare` → `plot`) and writes BED intervals, *de novo* repeat libraries, base-pair repeat atoms, pairwise turnover tables, and PNG/PDF figures to `examples/quickstart/output/`.

---

## Usage Guide

### A. Interactive Graphical Studio (`centatom gui` / `CentAtom.exe`)

Launch the visual studio by double-clicking `CentAtom.exe` (Windows Portable) or running `centatom gui` in any terminal/CMD:
- **Language Switcher**: Toggle **`English | 中文`** in the top-right header at any time (all labels, option annotations, and figure guides switch synchronously).
- **Input Modes**: Switch between **`Single Species`** (single genome FASTA) and **`Cross-Species / Pangenome`** (multi-select dozens of FASTA files with `Ctrl/Shift` or import an entire folder in one click).
- **CPU Control & Live Telemetry**: Select worker cores up to your computer's detected hardware limit and monitor live progress `%`, elapsed time, CPU utilization, RAM, and 4-step pipeline status.
- **Interactive Arial Vector Figures**: All generated plots stream continuously with top-right **`?` reading guides**, **8 journal color palettes**, full-canvas **mouse drag-and-drop** label repositioning, **double-click in-place text editing**, and **`Export ▾`** to editable **SVG**, **Type-42 PDF**, **300-DPI PNG**, **300-DPI TIFF**, and **Excel (`.xlsx`)**.

### B. Command-Line Interface (Linux/macOS Shell & Windows `CMD`)

#### 1. Localize centromeres on complete chromosomes (`refine`)

- **Linux / macOS (`bash` / `zsh`)**:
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
- **Windows `CMD` (`cmd.exe`)**:
  ```cmd
  centatom-cli.exe refine --fasta D:\Genomes\assembly.fa.gz --coarse-locator native --top-candidates 3 --threads 4 --outdir D:\Results\results_refine
  ```

- `--coarse-locator auto` (default) triggers two-stage whole-chromosome scanning automatically on sequences > 70 Mb; `--coarse-locator native` forces whole-chromosome scanning at any sequence length; `--coarse-locator none` refines pre-cropped windows directly.
- Choose **Advanced Options → Localization Mode** in Desktop Studio or set `--refine-mode` in `refine` or `run`. The native `auto` scan prioritizes interior satellite arrays. If qualifying arrays occur only near the tips (8% of chromosome length at each end, capped at 60 Mb), a satellite still wins unless the interior has a strong TE peak. Inspect `branch_conflict` and `alt_branch` in `refine_summary.tsv`.
- For wheat and other retrotransposon-centromere genomes with large internal rDNA or satellite bands, use `--refine-mode te` to exclude confirmed tandem arrays from native TE peak selection. Use `--refine-mode satellite` to search for satellites near either end as well as in the interior.
- Switching modes reuses matching scans and refinements in `.centatom_cache/`. Use the same output directory to reuse compatible libraries and atom mappings too. See `cache_reuse` in `run_manifest.json` for those two steps. Comparisons and plots are regenerated on each run.
- Outputs in `--outdir`:
  - `refined_centromeres.bed`: Final refined core coordinates (`0`-based, half-open).
  - `coarse_candidates.bed`: Up to `--top-candidates` ranked non-overlapping chromosome-wide candidates (rank 1 is refined automatically; secondary peaks are retained for inspection).
  - `refine_summary.tsv`: Selected branch (`satellite` vs `te`), peak scores, padded candidate bounds, and final core coordinates.
  - `coarse_window_profiles.tsv.gz` & `window_profiles.tsv.gz`: Chromosome-wide and fine-resolution k-mer redundancy and similarity contrast tracks.

#### 2. End-to-end pangenome panel analysis (`run`)

Create a tab-separated manifest (`panel.tsv`). `fasta_path` entries are resolved relative to the manifest location; `start0` and `end0` are optional (`0`-based, half-open) when supplying pre-cropped regions and left blank for complete chromosomes:

```tsv
sample	chrom	fasta_path	record	start0	end0
accA	Chr1	genomes/accA.fa.gz	Chr1		
accB	Chr1	genomes/accB.fa.gz	Chr1		
accC	Chr1	genomes/accC.fa.gz	Chr1		
```

Run the full comparative pipeline:

- **Linux / macOS (`bash` / `zsh`)**:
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
- **Windows `CMD` (`cmd.exe`)**:
  ```cmd
  centatom-cli.exe run --manifest panel.tsv --outdir pangenome_out --threads 8 --library-records accA/Chr1,accB/Chr1 --sensitivity sensitive --reference-samples accA
  ```

#### 3. Individual Subcommands

Every stage of `centatom` can also be executed independently:

| Subcommand | Purpose | Key Outputs |
| :--- | :--- | :--- |
| `centatom gui` | Interactive desktop visual studio (default when double-clicking `CentAtom.exe`) | Editable Arial `.svg`/`.pdf`, 300-DPI `.png`/`.tiff`, `CentAtom_Summary.xlsx` |
| `centatom refine` | Dual-branch whole-chromosome localization & changepoint boundary polishing | `refined_centromeres.bed`, `refine_summary.tsv`, `coarse_candidates.bed` |
| `centatom build-lib` | Unsupervised `SAT` monomer + `REP` retrotransposon library discovery | `centatom_lib.fa`, `centatom_lib_meta.tsv` |
| `centatom atomize` | `minimap2` alignment, nested repeat splitting & non-overlapping partitioning | `atoms/*.atoms.tsv.gz`, `atomize_summary.tsv` |
| `centatom compare` | Divergence spectra, L1 distances, UPGMA/NJ trees, Mantel test & partial flow | `pairwise_distances.tsv`, `turnover_by_sample.tsv`, `turnover_by_cluster.tsv` |
| `centatom plot` | Publication-grade 300-DPI PNG + editable Arial PDF figures with biological mode guardrails | `fig0`–`fig6c`, `locus_portraits/`, `pangenome_synteny/`, `FIGURE_GUIDE.md` |

- Plotting output controls (available on `plot` and `run`):
  - `--figure-formats png,pdf,svg`: Select any comma-separated subset of `png`, `pdf`, and editable Arial `svg` (default: `png,pdf`).
  - `--no-locus-portraits`: Skip per-locus self-similarity portraits (`locus_portraits/`) to save runtime on huge cohorts.
  - `--portrait-chromosomes`: Comma-separated list of chromosomes to include in `locus_portraits/`.
  - `--max-portraits N` selects up to N loci in natural chromosome and sample order, cycling through chromosomes before selecting another accession per chromosome. The default is 12. Use `0` for all loci.
  - `--signal-track FILE --signal-label "CENH3 ChIP/input"` accepts a four-column bedGraph or a headered TSV, optionally gzipped. Use 0-based half-open intervals and matching sample and chromosome IDs. For multiple bin sizes, only the finest bins per locus are plotted. Overlapping signal adds a fifth portrait track and an aligned signal and repeat barcode in `fig6c_signal_track_overview`.
  - `fig0_whole_chrom_scan` compares 15-mer redundancy with the active localization score across each profiled chromosome. Use `--refine-dir` when replotting. The monomer spectrum expands to 2,000 bp when longer periods are detected.

For whole FASTA input, `run`, `refine` and Desktop Studio evaluate each file independently. When a record reaches 2 Mb, the minimum length is 500 kb for standard chromosome names such as `chr9` or `1A`. Other records must reach 1% of the longest sequence, with a 500 kb floor and a 5 Mb cap. Common organelle and EBV identifiers are excluded when a nuclear record reaches 2 Mb. Use `--min-seq-bp N` for a fixed threshold or `--min-seq-bp 0` to keep every record. Manifests, `--regions-bed` and `--coarse-bed` bypass filtering.

For large genomes, an up-to-date samtools `.fai` beside an uncompressed FASTA enables direct interval reads. Without it CentAtom builds a record index in memory. Studio validates the output folder before indexing and shows the number of completed records during refinement.

A `low_confidence` call has weak TE localization contrast on a candidate of at least 500 kb analyzed with windows of at least 20 kb. Check assembly gaps and independent centromere evidence before using its boundaries. See `input_filter` and `qc_counts` in `run_manifest.json`. Paginated plots omit `no_signal` loci when other loci remain. Use `--plot-chromosomes` to request them explicitly. The three plot summary tables retain all cores.

For `run` and `refine`, `--normalize-chroms` maps names such as `chr01` and `1` to `Chr1` while preserving FASTA record IDs. Use it only for equivalent chromosomes. Desktop Studio flags unmatched chromosome names. Expand **Advanced Options** for alignment sensitivity, a known repeat FASTA, reference BED and experimental signal. Cross-species mode also offers chromosome name normalization and a nuclear gene distance matrix (NPZ).

Run `centatom <subcommand> --help` (or `centatom-cli.exe <subcommand> --help`) for full parameter documentation.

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

To keep `git clone https://github.com/CongyangY/CentAtom.git` lightweight and strictly focused on the software package, all manuscript figure/table generation scripts and pre-computed multi-tool benchmark ledgers are maintained in a dedicated companion repository — **[CongyangY/CentAtom-manuscript](https://github.com/CongyangY/CentAtom-manuscript)**:

- **Whole-chromosome & multi-tool benchmarks**: Pre-computed summary tables, SHA256 input provenance receipts, and methodology reports for the 42-chromosome uncropped panel, 173-centromere localization ablation panel, and 6-tool standalone predictor benchmark (CentAtom, EasyCen, CentIER, CentroMiner/quarTeT, CentriVision, and RepeatOBserver):
  - [Uncropped 42-chromosome report](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/whole_chrom_benchmark/WHOLE_CHROM_REPORT.md)
  - [Six-tool peer predictor benchmark report](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/peer_benchmark/PEER_BENCHMARK_REPORT.md)
  - [173-sequence localization & ablation report](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/localization_benchmark/BENCHMARK_REPORT.md)
- **Manuscript figures, supplementary tables & pangenome cohorts**: Exact scripts (`make_main_figures.py`, `make_supp_figures.py`, `make_supp_tables.py`, `style_utils.py`, and cohort runners) reproducing Main Figures 1–6, Supplementary Figures S1–S14, and Supplementary Tables S1–S9 are hosted at **[https://github.com/CongyangY/CentAtom-manuscript](https://github.com/CongyangY/CentAtom-manuscript)**. (Routine users do not need that repository: `centatom run` / `centatom plot` and `CentAtom Desktop Studio` already natively output manuscript-identical locus portraits, physical barcodes, monomer spectra, and pan-centromere synteny plots.)

---

## Citation

> Yi, C. (2026) Annotation-free resolution of satellite and retrotransposon centromeres across genomes and pangenomes with CentAtom. *Figshare*, https://doi.org/10.6084/m9.figshare.35187055.

---

## License

Released under the [MIT License](LICENSE). Public genome assemblies and annotation datasets analyzed in the benchmark and workflow scripts remain subject to their respective data providers' terms.
