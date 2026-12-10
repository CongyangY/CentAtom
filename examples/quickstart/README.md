# CentAtom Quickstart Example

This directory provides a self-contained, 3-accession synthetic chromosome panel (`accA`, `accB`, and `accC`, 760–840 kb each) that exercises all stages of CentAtom in ~5 seconds without external downloads:

1. **Dual-branch boundary refinement (`refine`)**: Rejects a 40 kb short-arm `(GAA)n` microsatellite tract and isolates the 178 bp tandem satellite centromere core at 20 kb window resolution with 5 kb edge polishing.
2. **Unsupervised library discovery (`build-lib`)**: Reconstructs both the 178 bp satellite monomer (`DENOVO_SAT_001`) and the nested 5 kb centromeric retrotransposon (`DENOVO_REP_001`, post-hoc labeled via `known_repeats.fa`).
3. **Non-overlapping repeat decomposition (`atomize`)**: Splits nested 5 kb retrotransposon insertions out of surrounding satellite tracts with zero base-pair overlap.
4. **Comparative turnover (`compare`)** and **Publication plots (`plot`)**: Computes divergence histograms, exact within-family partial-flow turnover relative to `accA`, UPGMA/NJ trees, and publication-grade PNG/PDF figure suites (`fig1`–`fig6b`, `locus_portraits/`, and `pangenome_synteny/`).

## Run

From the repository root:

```bash
bash examples/quickstart/run_quickstart.sh
```

Outputs are written to `examples/quickstart/output/`. To regenerate the synthetic input FASTAs from scratch:

```bash
python examples/quickstart/generate_quickstart_data.py
```
