# Whole-chromosome centromere benchmark

## Design and reference intervals

CentAtom v0.7.0 received the same 42 complete FASTA records used in v0.6.0. Wheat and human used the native locator, followed by the existing local refiner on a candidate padded by 8 Mb for TE-rich calls or 5 Mb for satellite calls. The three shorter species used the 70 Mb automatic dispatch threshold. Their calls came from the direct refiner on complete chromosome sequence.

Wheat development comprised Zavitan and Kronos 2A and 6A (four chromosomes). The wheat test set comprised all 12 other chromosomes per accession. Human chr21, chr18 and chrX were held out. Each native locus was called independently from its sequence without an external repeat library. Reference intervals were used to compare settings on DEV and score the fixed method on held-out chromosomes.

The native scan uses 250 kb tiles and requires 80–2,000 bp monomer evidence before high 15-mer redundancy can nominate a satellite candidate. Short-lag agreement distinguishes microsatellite harmonics from evidence of a longer repeat motif. The TE branch scores TF–IDF similarity within 5 Mb minus similarity farther than 30 Mb on the gigabase wheat inputs. Alternative native intervals are exported without refining them. [v0.7 DEV calibration](wheat_dev_calibration/V07_DEV_CALIBRATION.md) · [v0.6 DEV-only flank comparison](wheat_dev_calibration/pad_calibration.tsv)

Wheat was evaluated against the CENH3 cores in the stage0 truth manifest. Human was evaluated against the active HOR blocks (red `hor_*`) in cenSat v2.1. Human chr21 has two blocks separated by 3,881 bp. Its IoU and peak hit used the union, while edge error used the outside endpoints. Rice and native soybean used the published CENH3 domains, and Arabidopsis used the Col-CEN v1.2 references. Shang et al. Table S1 CentO intervals were scored separately for rice.

[UCSC hs1 2bit and assembly metadata](https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/) · [T2T Consortium annotation releases](https://github.com/marbl/CHM13), [Naish et al. 2021](https://doi.org/10.1126/science.abi7489) · [Shang et al. 2023](https://doi.org/10.1016/j.molp.2023.08.003) · [Liu et al. 2023](https://doi.org/10.1073/pnas.2310177120)

## Whole-input outcomes

| Cohort | Chromosomes | Stage 1 peak in truth | Stage 1 interval overlaps truth | Padded candidate contains truth | Final peak in truth | Mean IoU | Mean edge error | Median compute |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis | 5 | — | — | — | 5/5 | 0.9437 | 2.99% | 1.74 s |
| Rice | 4 | — | — | — | 4/4 | 0.5830 | 21.82% | 2.02 s |
| Soybean | 2 | — | — | — | 2/2 | 0.4928 | 40.52% | 3.41 s |
| Human | 3 | 2/3 | 2/3 | 2/3 | 2/3 | 0.6077 | 965.59% | 2.14 s |
| Wheat, held-out | 24 | 19/24 | 19/24 | 19/24 | 19/24 | 0.6083 | 370.65% | 22.26 s |
| Wheat DEV | 4 | 4/4 | 4/4 | 4/4 | 4/4 | 0.8069 | 10.78% | 20.38 s |

## Paired release comparison

| Cohort | Peak in truth v0.6 → v0.7 | Mean IoU v0.6 → v0.7 | Mean edge error v0.6 → v0.7 |
|---|---:|---:|---:|
| Arabidopsis | 5/5 → 5/5 | 0.9437 → 0.9437 | 2.99% → 2.99% |
| Rice | 4/4 → 4/4 | 0.5830 → 0.5830 | 21.82% → 21.82% |
| Soybean | 2/2 → 2/2 | 0.4928 → 0.4928 | 40.52% → 40.52% |
| Human | 2/3 → 2/3 | 0.6077 → 0.6077 | 965.59% → 965.59% |
| Wheat, held-out | 19/24 → 19/24 | 0.6083 → 0.6083 | 370.65% → 370.65% |
| Wheat DEV | 4/4 → 4/4 | 0.8069 → 0.8069 | 10.78% → 10.78% |

[Paired calls and scores](whole_chromosome_v06_vs_v07.tsv) · [Archived v0.6 report](v0.6.0/WHOLE_CHROM_REPORT.md)

A peak hit requires the exported peak coordinate to fall inside a reference interval. Candidate containment requires the full outer reference span to fit in the padded Stage 2 input. Relative boundary error is mean absolute start and end error divided by the outer reference span. Compute time sums localization and refinement and excludes FASTA I/O. Each run used one worker unless the recorded command states otherwise. Runtime is descriptive when jobs share the host.

## Human CHM13 on complete chromosomes

| Chromosome | Length (bp) | Active HOR (bp, half-open) | v0.7 interval | Stage 1 peak hit | IoU v0.6 → v0.7 | v0.7 edge error | Compute (s) |
|---|---:|---|---|---:|---:|---:|---:|
| chr21 | 45,090,682 | 10962853-11294002 + 11297883-11303831 | 540000–2040000 | 0 | 0.0000 → 0.0000 | 2886.80% | 1.04 |
| chr18 | 80,542,538 | 15971633-20740248 | 15590000–21090000 | 1 | 0.8670 → 0.8670 | 7.67% | 2.14 |
| chrX | 154,259,566 | 57819763-60927195 | 57760000–61010000 | 1 | 0.9561 → 0.9561 | 2.29% | 2.76 |

The human runs selected satellite on 3/3 records. Median human edge error was 7.67%.

The v0.6 chr21 interval (540,000–2,040,000 bp) overlapped short-arm LSAU–BSAT composites and human satellites 1A and 3 in cenSat v2.1. The active HOR location was held out from v0.7 development. [cenSat v2.1 release](https://github.com/marbl/CHM13#repeat-annotation)

A post-evaluation check of complete 20 kb windows found 53/75 supported monomer-scale periodicity in the primary refined call, with 0 short-dominated windows. 17/17 supported monomer-scale periodicity in the active HOR hull, with 0 short-dominated windows.
The rank-2 coarse interval (10,750,000–11,250,000 bp) covers 85.2% of the active HOR reference by base pairs. Primary-call metrics use rank 1. [Ranked CHM13 BED](human_whole/coarse_candidates.bed)

Chromosome lengths and accessions were checked against the official assembly report. All 13,107,432 bases in the archived chrX flank matched the corresponding slice of the whole chromosome. The acquisition receipt records FASTA and DNA SHA256 values and the HTTP range ledger records the shared 2bit ETag.

## Paired, truth-centered input reference

| Matched test inputs | Uncropped mean IoU | Centered mean IoU | Uncropped mean edge error | Centered mean edge error |
|---|---:|---:|---:|---:|
| Wheat held-out (24) | 0.6083 | 0.7647 | 370.65% | 13.42% |
| Human chrX only (1) | 0.9561 | 0.9591 | 2.29% | 2.13% |

The centered comparator was built with the published locus and supplied the refiner with prior location. Its paired delta measures the effect of removing that favorable input design and adding the native locator. The human comparison is limited to chrX, the chromosome common to both panels.

## Wheat misses and boundary sensitivity

The native wheat runs selected te on 19/24 held-out records, satellite on 5/24 held-out records.

Among the 19 records with the final peak in the CENH3 interval, mean IoU was 0.7683 and mean edge error was 14.74%. The corresponding cohort-wide values include 5 locus misses.
Stage 1 padding omitted the entire CENH3 core on 5 held-out records and clipped it on 0. Those boundaries were outside the Stage 2 search space.

| Record | Mode | Stage 1 peak (bp) | Stage 1 peak hit | Padded candidate (bp) | Stage 2 peak (bp) | Final call (bp) | IoU | Edge error |
|---|---|---:|---:|---|---:|---|---:|---:|
| Zavitan 5B | satellite | 2,875,000 | 0 | 0–9,000,000 | 2,820,000 | 530,000–3,900,000 | 0.0000 | 1880.93% |
| Zavitan 6B | satellite | 2,625,000 | 0 | 0–9,250,000 | 3,700,000 | 760,000–4,100,000 | 0.0000 | 1973.19% |
| Kronos 1B | satellite | 217,875,000 | 0 | 212,750,000–227,750,000 | 219,410,000 | 217,660,000–222,570,000 | 0.0000 | 604.15% |
| Kronos 5B | satellite | 4,375,000 | 0 | 0–11,250,000 | 580,000 | 400,000–2,190,000 | 0.0000 | 3247.48% |
| Kronos 6B | satellite | 442,875,000 | 0 | 431,750,000–448,000,000 | 439,530,000 | 436,750,000–443,080,000 | 0.0000 | 909.69% |

Every wheat miss began with the satellite branch selecting a locus outside the reference. The repeat families driving these scores remain uncharacterized.
These misses occurred on B-subgenome records in this panel.

Three 20 kb samples from each missed coarse tile yielded 14/15 windows with monomer-scale periodicity and 0 dominated by short repeats. The tested coarse peaks therefore survive a filter aimed at short motifs. [Periodicity measurements](wheat_miss_periodicity_posthoc.tsv)

Boundary errors exceed 10% on 18/24 held-out wheat chromosomes. A peak hit identifies the correct locus and can coexist with an over- or under-extended core. The stage 1 coverage and final overlap columns identify whether a miss occurred during the search or local refinement.

## Archived v0.6 hybrid coarse calls

On complete Kronos 2A, CentroMiner 1.3.1 (`91b197f3992debafcaa409e82601374495b7e40e`) returned status `timeout` after 1200.87 s and produced 0 parsed candidates. Recorded cause was Elapsed wall limit 1200 s (adopted after restart). [Run status](hybrid_kronos_2a/run_status.tsv) · [Native log](hybrid_kronos_2a/centrominer.log)

Hybrid accuracy is unavailable on this record because the run yielded no scored primary interval.

On complete Kronos 6A, EasyCen 1.0.0 (`54dafb91b36b7d826b38a3a860f37f9d8178b94b`) returned status `resource_stop` after 67.03 s and produced 0 parsed candidates. Recorded cause was SIGTERM at 67 s after host swap reached 19,522.38 MiB and system volume free space fell to 1.5 GiB. [Run status](hybrid_kronos_6a/run_status.tsv) · [Native log](hybrid_kronos_6a/easycen.log)

Hybrid accuracy is unavailable on this record because the run yielded no scored primary interval.

On complete CHM13 chr21, EasyCen 1.0.0 (`54dafb91b36b7d826b38a3a860f37f9d8178b94b`) returned status `completed` after 51.74 s and produced 4 parsed candidates. [Run status](hybrid_human_chr21/run_status.tsv) · [Native log](hybrid_human_chr21/easycen.log)

| Method | Start0 | End0 | IoU | Relative edge error |
|---|---:|---:|---:|---:|
| EasyCen primary | 3,100,000 | 5,600,000 | 0.0000 | 1989.38% |
| EasyCen + CentAtom | 540,000 | 2,020,000 | 0.0000 | 2889.73% |
| CentAtom v0.7 native | 540,000 | 2,040,000 | 0.0000 | 2886.80% |

The hybrid used EasyCen's top-ranked BED interval, padded by 5 Mb on either side. [Scored intervals](hybrid_human_chr21/hybrid_metrics.tsv)

The wheat attempts used complete DEV inputs. The fallback on chr21 used a complete held-out human chromosome. The CENH3 and active HOR reference intervals were used to score the respective calls.

On whole Col-0 Chr4, the archived EasyCen primary overlapped the reference. A replay on the same chromosome, verified base for base, padded the primary by 5 Mb on each side and refined it to the same boundaries as the direct CentAtom call. This checks the BED interface when the base tool finds the locus. [Chr4 replay](hybrid_col0_chr4/hybrid_metrics.tsv)

| Method | Start0 | End0 | IoU | Relative edge error |
|---|---:|---:|---:|---:|
| EasyCen archived rank 1 | 4,100,000 | 6,900,000 | 0.9368 | 3.28% |
| EasyCen + CentAtom | 4,200,000 | 6,980,000 | 0.9979 | 0.11% |
| CentAtom direct | 4,200,000 | 6,980,000 | 0.9979 | 0.11% |

## Short-chromosome checks and reproducibility

Against CentO, rice mean IoU was 0.8407 in v0.6 and 0.8407 in v0.7. Current mean edge error was 8.86%. The CENH3 and CentO comparisons measure different interval definitions.
On rice Chr8, the predicted span overlaps the compact CentO array at IoU 0.7110 and the broader CENH3 domain at IoU 0.1178. Repeat composition can delimit a satellite core more tightly than the span of histone enrichment.

Archived input bounds, final boundaries, peak, and selected mode matched on 96/96 checks for arabidopsis_colcen (5), rice_t2t (4), soybean_pangenome (4), human_chm13_flanked (3).
The archived v0.6 wheat replay matched 672/672 boundary, peak and mode checks on 168 original cropped inputs. [v0.6 cropped replay](wheat_cropped_regression.tsv) · [v0.7 cropped benchmark](../localization_benchmark/BENCHMARK_REPORT.md)

Run `acquire_hs1.py` to reconstruct the three complete human inputs. Run `run_nonwheat.py` to reproduce the short and human panels, `run_wheat.py` to reproduce the whole wheat panel and `make_whole_chrom_report.py` to rebuild this report and the figure. The individual run directories contain exact commands, candidate BEDs, refined BEDs and window profiles.

[Per-chromosome calls and scores](whole_chromosome_per_sequence.tsv) · [Summary table](whole_chromosome_summary.tsv) · [Paired scores](paired_centered_inputs.tsv) · [Download receipts](download_receipts.tsv) · [Figure PNG](fig_whole_chrom_benchmark.png) · [Vector PDF](fig_whole_chrom_benchmark.pdf)

The [full-chromosome peer comparison](../peer_benchmark/PEER_BENCHMARK_REPORT.md) uses six FASTA-only tools on five complete representatives and includes the paired cropped and full CHM13 chrX and Kronos 2A results.
