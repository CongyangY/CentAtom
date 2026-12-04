# Reproducing Manuscript Analyses, Figures, and Tables

This directory contains the workflow scripts and SHA256 input provenance receipts used to reproduce the multi-species pangenome analyses, Graphical Abstract, Main Figures 1–6, Supplementary Figures S1–S14, and Supplementary Tables S1–S9 reported in:

> Yi C, Zhu C, Shen L, Han F, Liu Y. *Annotation-free resolution of satellite and retrotransposon centromeres across diverse genomes and plant pangenomes with CentAtom*.

Pre-computed benchmark evaluation tables and per-sequence accuracy/timing ledgers are archived in [`../benchmarks/`](../benchmarks/).

## Setup

Install CentAtom together with optional workflow dependencies (`pandas`, `openpyxl`, `Pillow`):

```bash
python -m pip install -e ".[test,workflows]"
```

Ensure `minimap2` (v2.26+; v2.31 used in the study) and `curl` are available on `PATH` (or set `MINIMAP2=/path/to/minimap2`).

## Directory Structure

- `download_receipts_expanded.tsv`: Accession IDs, download URLs, byte sizes, and SHA256 checksums for the public gapless assemblies.
- `scripts/download_expanded_cohorts.py`: Downloads public genome FASTAs into `workflows/analyses/<cohort>/raw_genomes/` with automatic resume and SHA256 logging:
  - *Arabidopsis thaliana* (`arabidopsis_pan5`): Col-CEN v1.2 + 7 PRJEB55353 HiFi assemblies (8 accessions × 5 chromosomes = 40 chromosomes).
  - *Oryza sativa* (`rice_pan12`): 6 gapless T2T assemblies across *japonica* and *indica* (6 accessions × 12 chromosomes = 72 chromosomes).
  - *Glycine max* (`soybean_pan20`): ZH13, Wm82, SoyC01, and Jack complete assemblies (4 accessions × 20 chromosomes = 80 chromosomes).
- `scripts/run_expanded_centatom.py`: Extracts nuclear chromosomes, generates cohort manifests, and executes `centatom` across each pangenome cohort.
- `scripts/summarize_expanded_cohorts.py`: Computes curated reference overlap (*CEN178*, *ATHILA*, *CentO*, CENH3 spillover, *CentGm*, and repositioned ENC composition/divergence summaries).
- `scripts/make_main_figures.py`: Generates Main Figures 1–6 (`.pdf`, `.svg`, and 300-DPI `.png`) into `workflows/figures/main/`.
- `scripts/make_supp_figures.py`: Generates Supplementary Figures S1–S14 into `workflows/figures/supplementary/`.
- `scripts/make_supp_tables.py`: Generates Supplementary Tables S1–S9 (`.xlsx`) into `workflows/tables/`.
- `scripts/style_utils.py`: Shared publication styling and SVG vector font/size validation utilities.

## Step-by-Step Execution

Run from the repository root:

```bash
# 1. Download public pangenome assemblies (writes to workflows/analyses/)
python workflows/scripts/download_expanded_cohorts.py

# 2. Run CentAtom across expanded cohorts
python workflows/scripts/run_expanded_centatom.py

# 3. Compute biological validation and pangenome summary tables
python workflows/scripts/summarize_expanded_cohorts.py

# 4. Build Supplementary Tables S1-S9 and Main / Supplementary Figures
python workflows/scripts/make_supp_tables.py
python workflows/scripts/make_main_figures.py
python workflows/scripts/make_supp_figures.py
```

### Environment Variable Overrides

All scripts resolve paths relative to the repository root by default and accept optional overrides:
- `CENTATOM_ROOT`: Path to the CentAtom repository root.
- `CENTATOM_WORKFLOW_ROOT`: Output workspace directory for `analyses/`, `figures/`, and `tables/` (defaults to `workflows/`).
- `MINIMAP2`: Explicit path to the `minimap2` binary.
- `COLCEN_FASTA`: Optional pre-downloaded path to `Col-CEN_v1.2.fasta.gz`.
