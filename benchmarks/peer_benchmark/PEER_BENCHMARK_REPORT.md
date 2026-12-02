# Peer centromere predictor benchmark

5 of 5 official peer tools completed their predictor on at least one shared input. The benchmark compares the localization step of CentAtom v0.7.0 with standalone peer predictors and records each tool’s native output, failed runs, and missing boundaries.

[Six-panel figure (PDF)](fig_peer_benchmark.pdf) · [PNG, 300 DPI](fig_peer_benchmark.png) · [Per-sequence scores](peer_benchmark_per_sequence.tsv) · [Group summary](peer_benchmark_summary.tsv) · [Exact tool commands and logs](tool_versions_and_logs.tsv)

## Test inputs and reference evidence

| Dataset | Sequences | Input Mb | Reference |
|---|---:|---:|---|
| Arabidopsis | 5 | 131.560 | Col-CEN v1.2, Naish et al. Table S1 assembled centromere arrays |
| Rice | 4 | 133.583 | AGIS-1.0, Shang et al. Table S1 CENH3 and CentO intervals |
| Human | 3 | 39.759 | CHM13 v2.0 active α-satellite HOR, cenSat v2.1 |
| Wheat | 12 | 253.851 | 2A and 6A, CENH3 core coordinates from the benchmark source manifest |
| Soybean | 3 | 159.246 | Liu et al. native ZH13 CENH3 and approximate SoyC01 Chr08 control intervals |

Wheat accessions were Zavitan and NU01905 (wild emmer), PI294478 and PI330553 (domesticated emmer), and Kronos and IG99236 (free-threshing). Wheat and human inputs contain approximately 5 Mb of flanking sequence on each side of the existing candidate. Arabidopsis, rice, and soybean use whole chromosomes. Every shared record is shorter than the 70 Mb automatic trigger for the new native locator. Accuracy on flanked candidates therefore describes refinement of a region. FASTA-batch methods see a mixed-accession wheat or soybean panel, so those scores apply to the supplied panel design. [Uncropped whole-chromosome benchmark](../whole_chrom_benchmark/WHOLE_CHROM_REPORT.md)

Each tool received the same base sequence and record order within its input batch or the corresponding single-record FASTA. Where an official tool requires restricted identifiers, aliases and their inverse mapping are recorded in its execution files. FASTA and truth coordinates are zero-based, half-open within the supplied record. [Panel and hashes](panel.tsv) · [Reference coordinates](truth.tsv)

CentIER accuracy comes from its native Linux x86-64 run on each of the 27 shared records. The accuracy jobs use four CPU slots and can run concurrently. Initial attempts had a 1,200 s cap. Attempts that timed out before writing a range were retried once at 3,600 s with identical predictor settings. The separate timing panel reruns the five representative FASTAs with one worker on Linux x86-64 benchmark host. Other tools retain their verified shared-panel accuracy runs. [Controlled timing ledger](controlled_timing.tsv)

The reference classes describe different biological quantities. Col-CEN and CentO are satellite arrays, the wheat and soybean cores and one rice reference use CENH3, and the human reference is the annotated active HOR interval. A narrow tandem call can overlap CentO while recovering little of a wider ChIP-seq region. [Naish et al.](https://doi.org/10.1126/science.abi7489) · [Shang et al.](https://doi.org/10.1016/j.molp.2023.08.003) · [cenSat v2.1](https://github.com/marbl/CHM13) · [Wheat source study](https://www.nature.com/articles/s41588-026-02678-9) · [Liu et al.](https://doi.org/10.1073/pnas.2310177120)

## Native reference accuracy

Each cell gives the mean top-1 interval IoU followed by completed predictions over panel size. Completed runs that emitted no call count as zero overlap. A point call has no boundary score. An official boundary that finished before downstream annotation or plotting stopped is scored as emitted, with its partial-run status retained. A failure or timeout without a completed prediction has missing accuracy values. Soybean relocated and retained loci are excluded from these native means.

| Tool | Arabidopsis | Rice CENH3 | Rice CentO | Human HOR | Wheat CENH3 | Soybean native |
|---|---:|---:|---:|---:|---:|---:|
| CentAtom auto | 0.944 (5/5) | 0.583 (4/4) | 0.841 (4/4) | 0.968 (3/3) | 0.874 (12/12) | 0.493 (2/2) |
| CentAtom te | — | — | — | — | 0.874 (12/12) | — |
| EasyCen | 0.919 (5/5) | 0.612 (4/4) | 0.520 (4/4) | 0.888 (3/3) | 0.045 (12/12) | 0.517 (2/2) |
| CentIER | 0.528 (5/5) | 0.531 (3/4) | 0.407 (3/4) | 0.980 (2/3) | 0.359 (12/12) | 0.044 (1/2) |
| CentroMiner | 0.924 (5/5) | 0.503 (4/4) | 0.668 (4/4) | 0.458 (2/3) | 0.623 (12/12) | 0.291 (2/2) |
| CentriVision | 0.662 (3/5) | 0.374 (4/4) | 0.542 (4/4) | 0.509 (1/3) | 0.000 (12/12) | 0.000 (2/2) |
| RepeatOBserver | 0.764 (4/5) | 0.327 (3/4) | 0.214 (3/4) | — (3/3) | 0.000 (12/12) | — (0/2) |

CentAtom averaged 0.841 against rice CentO and 0.583 against CENH3. Wheat auto and forced TE agreed on 12/12 interval endpoints, yielding mean IoU 0.874 and 0.874. This wheat sample is a subset of the v0.4 development chromosome panel. Held-out wheat performance is documented separately.

The v0.7 automatic replay retained the same endpoints and peak on 27/27 shared records. [Paired endpoints, peaks, and IoU](centatom_v06_vs_v07.tsv)

Among method–group comparisons with complete native panels, higher peer mean IoU was observed for EasyCen on Rice CENH3 (0.612 vs CentAtom 0.583) and EasyCen on Soybean native (0.517 vs CentAtom 0.493).

### Matched input comparisons

Frequencies count reference–sequence pairs where both methods yielded a defined interval score. Rice contributes two different references for each record. The table is descriptive, since these pairs and related accessions are not independent.

| Peer | Native matched references | CentAtom auto mean IoU | Peer mean IoU | Mean peer best-candidate IoU | Mean peer candidate-union IoU |
|---|---:|---:|---:|---:|---:|
| EasyCen | 30 | 0.826 | 0.445 | 0.445 | 0.436 |
| CentIER | 26 | 0.822 | 0.453 | 0.453 | 0.453 |
| CentroMiner | 29 | 0.822 | 0.630 | 0.633 | 0.390 |
| CentriVision | 26 | 0.808 | 0.237 | 0.373 | 0.347 |
| RepeatOBserver | 20 | 0.829 | 0.234 | 0.234 | 0.234 |

### Tool behavior and run status

Only the documented FASTA-only predictor was assessed. Optional TE, gene, Hi-C, or chromatin tracks were not supplied. If the entry point exposed several outputs, the selected output and candidate order are declared with the native output provenance.

- **EasyCen** uses k-mer distribution and periodicity, thresholded peaks, and optional adaptive expansion. Shared-input outcomes were 27 completed. Mean IoU among called intervals was 0.919 on Arabidopsis (5 calls) and 0.045 on Wheat CENH3 (12 calls). [Official repository](https://github.com/lvyunyunSCI/EasyCen)

- **CentIER** uses joint tandem-repeat, retrotransposon and k-mer features, with optional external annotation. Shared-input outcomes were 23 completed, 1 prediction_complete_downstream_timeout, 3 timeout. Mean IoU among called intervals was 0.980 on Human HOR (2 calls) and 0.044 on Soybean native (1 calls). [Official repository](https://github.com/simon19891216/CentIER)

- **CentroMiner** uses tandem-repeat candidate ranking, with optional TE and gene annotations. Shared-input outcomes were 26 completed, 1 timeout. Mean IoU among called intervals was 0.924 on Arabidopsis (5 calls) and 0.291 on Soybean native (2 calls). [Official repository](https://github.com/aaranyue/quarTeT)

- **CentriVision** uses TRF density localization and separable annotation, relative satellite-age and array comparison modules. Shared-input outcomes were 23 completed, 4 timeout. Mean IoU among called intervals was 0.662 on Arabidopsis (3 calls) and 0.000 on Soybean native (2 calls). [Official repository](https://github.com/lkiko/CentriVision)

- **RepeatOBserver** uses Fourier DNA-walk repeat profiles and centromere estimates from spectral statistics. Shared-input outcomes were 22 completed, 5 timeout. Mean IoU among called intervals was 0.764 on Arabidopsis (4 calls) and 0.000 on Wheat CENH3 (10 calls). Native positions hit 3/5 reference intervals. [Official repository](https://github.com/celphin/RepeatOBserverV1)

The pinned CentIER source and its bundled Linux executables ran natively in an isolated Linux x86-64 benchmark host environment. An external wrapper passes the configured worker limit to LTR_retriever. Its ordered native range file is the source for interval scoring. The original macOS accuracy runs needed an equivalent integer and logarithm adaptation for EasyCen and a BSD-compatible file-move adapter for CentroMiner. [Native CentIER logs](../peer_tools/CentIER_linux/) · [Linux x86-64 benchmark host peer installations and smokes](../peer_tools/linux_environment/) · [Linux x86-64 benchmark host CentAtom v0.7 build and tests](../peer_tools/centatom_v07/linux_host/) · [Historical platform notes](../peer_tools/FASTA_ONLY_TOOL_NOTES.md)

RepeatOBserver used its official per-chromosome API and its default Shannon-range workflow. Its single-record filename-indexing failure was addressed by an auxiliary index entry. The original target FASTA was the only sequence analyzed by each per-chromosome predictor. Native Shannon minima remain point calls when the range files are empty. [R driver and staging](../peer_tools/repeatobserver_default.R)

CentriVision’s main suite recorded 27 commands (23 completed, 4 timeout). Focal replay produced 3 successful supplementary command records, of which 0 supplied the selected per-sequence results. [Main command ledger](../peer_tools/CentriVision_sparse/runs.tsv) · [Focal replay ledger](../peer_tools/CentriVision_focal/runs.tsv)

RepeatOBserver duplicate dispatches cancelled after a documented terminal result remain in the raw ledger. The outcome table uses the documented completed run or timeout for that sequence. [Duplicate dispatch ledger](../peer_tools/platform_logs/observer_duplicate_dispatches.tsv)

## Soybean repositioning control

The sequence contains a retained CentGm array at about 29.3–31.3 Mb and a relocated CENH3 core at about 25.4–26.8 Mb. Coordinates were read from Liu et al. Supplementary Figure S9A at 100 kb precision. An interval or point in the retained locus supports recognition of sequence architecture rather than mapping present CENH3 occupancy.

| Tool | Status | Primary call (Mb) | Relocated IoU / point hit | Retained IoU / point hit | Best-candidate IoU, relocated / retained |
|---|---|---|---|---|---|
| CentAtom auto | completed | 29.360–31.360 | 0.000 / 0 | 0.942 / 1 | 0.000 / 0.942 |
| EasyCen | completed | 29.300–31.400 | 0.000 / 0 | 0.952 / 1 | 0.000 / 0.952 |
| CentIER | completed | 23.700–29.400 | 0.246 / 1 | 0.013 / 0 | 0.246 / 0.013 |
| CentroMiner | completed | 49.898–50.099 | 0.000 / 0 | 0.000 / 0 | 0.302 / 0.585 |
| CentriVision | completed | 24.210–24.890 | 0.000 / 0 | 0.000 / 0 | 0.000 / 0.736 |
| RepeatOBserver | timeout | — | — / — | — / — | — / — |

1 of 4 peers with a primary call hit the retained array and missed relocated CENH3 (EasyCen). This is one repositioning case.

CentIER’s midpoint lies inside relocated CENH3. Its 5.70 Mb interval recovered 100.0% of the relocated core at 24.6% precision. The broad interval supports locus overlap in this control while its boundary precision remains limited.

CentIER returned the same numeric interval in the separate ZH13 chromosome coordinate system, with IoU 0.044 against its native CENH3 core. These two calls alone cannot establish that the predictor distinguishes centromere repositioning.

## Commands, scoring, and timing

| Tool | Release | Source commit |
|---|---|---|
| CentAtom auto | 0.7.0 | `local CentAtom checkout` |
| CentAtom te | 0.7.0 | `local CentAtom checkout` |
| EasyCen | 1.0.0 | `54dafb91b36b7d826b38a3a860f37f9d8178b94b` |
| CentIER | V_3.0.1 | `c91a401107e4c3b4ae8268f0d246a1c3219739d0` |
| CentroMiner | 1.3.1 | `91b197f3992debafcaa409e82601374495b7e40e` |
| CentriVision | 1.0.1 | `b84c397636b0caa257520ad47d3eb196800adeb7` |
| RepeatOBserver | 0.1.0 | `6a04c7982036be50ed4801b8db8118c3847f76c7` |

Representative completed commands are shown below. The linked table retains every command, runtime, peak RSS when collected, status, and output or failure log.

**CentAtom auto**, arabidopsis (completed)

```sh
/usr/bin/time -l python -m centatom refine --manifest benchmarks/peer_benchmark/inputs/arabidopsis.manifest.tsv --outdir benchmarks/peer_tools/centatom_v07/auto/arabidopsis --refine-mode auto --window-bp 20000 --threads 1
```

**CentAtom te**, wheat (completed)

```sh
/usr/bin/time -l python -m centatom refine --manifest benchmarks/peer_benchmark/inputs/wheat.manifest.tsv --outdir benchmarks/peer_tools/centatom_v07/te/wheat --refine-mode te --window-bp 50000 --threads 1
```

**EasyCen**, human (completed)

```sh
cd benchmarks/peer_tools/EasyCen/work_native/human && benchmarks/peer_tools/EasyCen/isolated_local/bin/easycen analyze --fasta benchmarks/peer_benchmark/inputs/human.fa -p 2 --output analysis --exclude-telomere animal --adaptive-expand --numba && benchmarks/peer_tools/EasyCen/isolated_local/bin/easycen visualize --results-dir analysis --output-dir initial && benchmarks/peer_tools/EasyCen/isolated_local/bin/easycen visualize --results-dir analysis --output-dir optimized --known-centromeres initial/analysis_centromeres.bed --target-mean 0.5 --max-extension-factor 40 --optimization-extension 1000000
```

**CentIER**, arabidopsis (completed)

```sh
cd <BENCHMARK_ROOT>/benchmarks/peer_tools/CentIER_linux/work/Arabidopsis_Chr1 && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PATH=<BENCHMARK_ROOT>/benchmarks/peer_tools/CentIER_linux/bin:<BENCHMARK_ROOT>/envs/centier/bin:/usr/bin:/bin LD_LIBRARY_PATH=<BENCHMARK_ROOT>/envs/centier/lib PYTHONPATH= CENTIER_WORKERS=4 HMMER_NCPU=1 GT_THREADS=1 TMPDIR=<BENCHMARK_ROOT>/benchmarks/peer_tools/CentIER_linux/work/Arabidopsis_Chr1/tmp LC_ALL=C PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 /usr/bin/taskset -c 16,17,18,19 /usr/bin/time -v -o <BENCHMARK_ROOT>/benchmarks/peer_tools/CentIER_linux/work/Arabidopsis_Chr1/resource.log /usr/bin/timeout --kill-after=5s 1200 <BENCHMARK_ROOT>/envs/centier/bin/python -u <BENCHMARK_ROOT>/benchmarks/peer_tools/CentIER_linux/source/centIER.py input.fa
```

**CentroMiner**, human (completed)

```sh
cd benchmarks/peer_tools/quarTeT/work/Human_chrX && benchmarks/peer_tools/quarTeT/venv/bin/quartet CentroMiner -i benchmarks/peer_benchmark/inputs/single/Human_chrX.fa --noplot
```

**CentriVision**, wheat (completed)

```sh
/usr/bin/env TMPDIR=benchmarks/peer_tools/CentriVision_sparse/benchmark_runs/Wheat_Kronos_2A_retry/runtime MPLCONFIGDIR=benchmarks/peer_tools/CentriVision_sparse/benchmark_runs/Wheat_Kronos_2A_retry/runtime/mpl MPLBACKEND=Agg LC_ALL=en_US.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 R_LIBS_USER=benchmarks/peer_tools/repeatobserver_rlib /usr/bin/time -l benchmarks/peer_tools/centrivision_env/bin/CentriVision -trf standard.conf
```

**RepeatOBserver**, human (completed)

```sh
/usr/bin/env TMPDIR=benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry/runtime MPLCONFIGDIR=benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry/runtime/mpl MPLBACKEND=Agg LC_ALL=en_US.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 R_LIBS_USER=benchmarks/peer_tools/repeatobserver_rlib /usr/bin/time -l /usr/local/bin/Rscript --vanilla benchmarks/peer_tools/repeatobserver_default.R benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry ; /usr/bin/env TMPDIR=benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry/runtime MPLCONFIGDIR=benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry/runtime/mpl MPLBACKEND=Agg LC_ALL=en_US.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 R_LIBS_USER=benchmarks/peer_tools/repeatobserver_rlib /usr/bin/time -l /usr/local/bin/Rscript --vanilla benchmarks/peer_tools/repeatobserver_default.R benchmarks/peer_tools/RepeatOBserverV1/benchmark_runs/Human_chrX_retry
```

Coordinates use half-open interval intersections. EasyCen contributes the official optimized primary and its remaining analysis candidates. CentroMiner uses the author’s TR-coverage ranking, and CentriVision uses its candidate enumeration because no confidence ranking is reported. For RepeatOBserver, the native range containing its Shannon minimum takes precedence, followed by native output order. Identical intervals are counted once, preserving the earliest rank. Best-candidate IoU is an oracle upper bound over the returned candidates. Union IoU merges overlaps and counts disjoint candidate bp without filling gaps. Boundary error is the mean absolute difference of the two boundaries divided by reference length. Precision, recall, and F1 measure bp overlap. Point calls retain their native position and are excluded from interval errors. A midpoint is used for interval predictors that report no distinct peak.

The accuracy-run ledger retains elapsed time, RSS where available, and supplemental attempts for traceability. Dataset-wide elapsed time and RSS are repeated on each of that dataset’s sequence rows. [Accuracy-run times](peer_benchmark_runtimes.tsv) · [Tool versions and exact logs](tool_versions_and_logs.tsv)

## Linux x86-64 benchmark host timing

All six tools use the same five single-record FASTAs (167,325,856 bp) on native Linux x86-64 benchmark host (Ubuntu 20.04.6, x86-64, AMD EPYC 9654, 96 physical cores and 192 logical CPUs). Each process tree runs on one logical CPU with one configured worker. CentIER’s upstream subprocesses share that CPU. Up to four new jobs can run concurrently on distinct physical cores. The host is shared, so wall time reflects the observed load during each run.

Retained peer measurements used the prior serial quiet-core protocol and a 2,700 s (45 min) cap. New jobs use a 43,200 s (12 h) cap without a runner-imposed memory limit. The runner prefers quiet cores at launch and records subsequent activity. CentAtom v0.7 uses 50 kb windows for wheat and 20 kb for the other records.

GNU `/usr/bin/time -v` supplies user plus system CPU time and maximum RSS. A Linux child-subreaper accounts for detached workers and descendants terminated at the wall limit. RSS is the largest resident memory reached by a tracked process. A timeout row uses its cap as a lower bound and retains exact GNU elapsed time and observed CPU and RSS. Rates and summary medians use completed jobs. [Timing ledger and commands](controlled_timing.tsv) · [Raw GNU time logs](../peer_tools/controlled_timing/)

The archived v0.6 protocol excluded 215 attempts. [Excluded attempts and diagnostics](controlled_timing_contended.tsv)

30 of 30 terminal timing rows are recorded. Peak concurrency was 4 jobs with disjoint physical cores. Host idle ranged from 0.2% to 95.8%. SMT sibling idle ranged from 0.0% to 97.7%.

Each cell shows wall seconds. A timeout gives a lower bound at the recorded cap, marked ≥ here and with an open arrow in Panel D.

| Tool | Col-0 Chr1 | Rice Chr1 | CHM13 chrX | Kronos 2A | ZH13 Chr01 | Completed | Median s / 100 Mb | Median peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CentAtom auto | 5.38 | 7.35 | 2.98 | 3.87 | 11.28 | 5/5 | 19.04 | 207.6 |
| EasyCen | 51.49 | 76.54 | 37.98 | 48.13 | 96.60 | 5/5 | 174.24 | 7071.6 |
| CentIER | 2444.20 | 8180.95 | 1427.48 | 4589.66 | 9409.23 | 5/5 | 15880.60 | 5294.0 |
| CentroMiner | 85.90 | 72.09 | 130.07 | 62.09 | 129.71 | 5/5 | 263.97 | 562.7 |
| CentriVision | ≥43,200 (timeout) | 77.19 | 2231.91 | 75.39 | 132.71 | 4/5 | 315.76 | 903.8 |
| RepeatOBserver | 814.56 | 1344.47 | 453.93 | 650.66 | 1374.91 | 5/5 | 3060.50 | 8750.0 |

Each resource cell gives CPU user + system seconds / peak RSS MB, including timed-out jobs.

| Tool | Col-0 Chr1 | Rice Chr1 | CHM13 chrX | Kronos 2A | ZH13 Chr01 |
|---|---:|---:|---:|---:|---:|
| CentAtom auto | 4.93 / 207.57 | 6.19 / 250.86 | 2.81 / 134.77 | 3.54 / 147.96 | 8.47 / 291.86 |
| EasyCen | 51.03 / 7071.58 | 73.91 / 8719.65 | 34.25 / 2284.13 | 36.91 / 2569.25 | 96.09 / 9865.98 |
| CentIER | 2234.36 / 5384.32 | 7757.76 / 13701.10 | 1418.68 / 5294.04 | 4410.99 / 1121.30 | 9303.79 / 4708.54 |
| CentroMiner | 84.59 / 1936.76 | 71.57 / 488.42 | 129.63 / 1932.62 | 41.85 / 238.03 | 129.49 / 562.68 |
| CentriVision | 41511.78 / 1314.85 | 76.92 / 806.83 | 2220.21 / 1294.88 | 47.56 / 531.79 | 132.50 / 1000.81 |
| RepeatOBserver | 812.09 / 8749.97 | 1335.98 / 9594.38 | 451.77 / 4002.87 | 647.82 / 4644.61 | 1371.27 / 12850.56 |

Panel F describes documented capabilities independently of prediction success in this benchmark. A related marker indicates shared scope with a different method or required input. For example, CentriVision has a relative satellite-age module, distinct from a Jukes–Cantor landscape over disjoint SAT and REP atoms.

## Reproduction

```sh
PY=python
"$PY" benchmarks/peer_benchmark/prepare_panel.py
"$PY" benchmarks/peer_benchmark/run_centatom.py
# Run the isolated peer commands recorded in tool_versions_and_logs.tsv.
# On Linux x86-64 benchmark host, from the dedicated workspace:
envs/centatom/bin/python -u benchmarks/peer_benchmark/run_controlled_timing.py --timeout 43200 --jobs 4 --resume
# Sync controlled_timing.tsv and native CentIER receipts before regenerating.
"$PY" benchmarks/peer_benchmark/make_report.py
```

Scientific appraisal guidance followed Kassis, Agarwal, He, Patel and Brueckner (2026), *Scientific Agent Skills*. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065)

## Uncropped Whole-Chromosome Peer Benchmark (32.5–803.5 Mb)

The original peer panel used an input flanked by approximately 5 Mb around the active HOR for CHM13 chrX and an extended stage0 interval flanked by 5 Mb around CENH3 for Kronos 2A. Those inputs supply an approximate locus for boundary refinement. Col-0 Chr1, AGIS-1.0 Chr1 and ZH13 Chr01 were already complete chromosomes. The new comparison keeps those three representatives and gives every tool all 154,259,566 bp of chrX and all 803,528,054 bp of Kronos 2A.

Both full sequences match the original crops at every base after normalizing FASTA case. The lifted active HOR is [57,819,763, 60,927,195) on chrX and the CENH3 reference is [343,978,122, 352,476,898) on Kronos 2A. These coordinates use zero-based half-open intervals. The predictors received FASTA and execution metadata. References were used on the workstation after collecting predictions. [Input hashes and crop checks](uncropped/input_receipts.tsv) · [Coordinates](uncropped/truth.tsv)

[Companion figure (PDF)](fig_peer_whole_chrom.pdf) · [PNG, 300 DPI](fig_peer_whole_chrom.png) · [36 reference-level scores](whole_chrom_peer_per_sequence.tsv) · [12 paired contrasts](whole_chrom_peer_paired.tsv) · [Native candidate index](whole_chrom_peer_candidates.tsv) · [30 resource records](whole_chrom_peer_timing.tsv)

### Boundary accuracy and candidate counts

Each cell gives rank-1 interval IoU and the number of distinct native calls. Rice contributes two reference intervals for the same prediction. Point predictions have a position but no interval IoU. A missing prediction after a timeout has no accuracy value. † marks a native prediction emitted before its workflow timed out. CentroMiner uses its native tandem-coverage ranking and CentriVision uses emitted order, which has no confidence score. The score TSV keeps best-candidate and union IoU alongside rank 1. CentAtom secondary candidates on the two new inputs are coarse intervals and are marked as such in the candidate index.

| Tool | Col-0 Chr1 | Rice Chr1 CENH3 | Rice Chr1 CentO | ZH13 Chr01 | CHM13 chrX | Kronos 2A |
|---|---|---|---|---|---|---|
| CentAtom v0.7 | 0.886 (1) | 0.879 (1) | 0.914 (1) | 0.623 (1) | 0.956 (2) | 0.873 (3) |
| EasyCen | 0.860 (1) | 0.791 (1) | 0.861 (1) | 0.643 (2) | 0.954 (1) | 0.000 (4) |
| CentIER | 0.283 (1) | 0.570 (1) | 0.710 (1) | 0.500 (1) | 0.000 (1) | Timeout |
| CentroMiner | 0.833 (6) | 0.393 (87) | 0.490 (87) | 0.328 (58) | 0.000 (8) | 0.000 (64) |
| CentriVision | Timeout | 0.699 (1) | 0.802 (1) | 0.000 (11) | 0.000 (7) | 0.000 (37) |
| RepeatOBserver | 0.805 (1) | 0.255 (1) | 0.318 (1) | 0.338 (1) | 0.660 (1) | Timeout |

On full chrX, CentAtom and EasyCen recovered the active HOR at IoU 0.956 and 0.954. CentriVision emitted 7 intervals, including an alternative at IoU 0.799. Its first interval scored 0.000 under the output-order convention.

On full Kronos 2A, CentAtom scored 0.873. 0/3 peers with scoreable intervals overlapped the CENH3 reference at rank 1. 2 peer runs yielded no scoreable interval.


The longer Linux x86-64 benchmark host timing runs recovered native predictions from several earlier accuracy timeouts. Each recovered call was parsed directly from the file produced by the measured run.

| Tool | Full sequence | Reference | Earlier status | Wall seconds | Rank-1 IoU | Source |
|---|---|---|---|---|---|---|
| RepeatOBserver | Arabidopsis_Chr1 | Array | timeout | 814.56 | 0.805 | [Native output](../../benchmarks/peer_tools/controlled_timing/RepeatOBserver/Arabidopsis_Chr1-20261128T175715946624Z/output/Panel_H0-AT/Summary_output/Shannon_div/Panel_H0-AT_Shannon_centromere_range.txt) |
| CentIER | Rice_Chr1 | CENH3 | timeout | 8,180.95 | 0.570 | [Native output](../../benchmarks/peer_tools/controlled_timing/CentIER/Rice_Chr1-20261129T033321781501Z/CentIER_final_results/input.fa_centromere_range.txt) |
| RepeatOBserver | Rice_Chr1 | CENH3 | timeout | 1,344.47 | 0.255 | [Native output](../../benchmarks/peer_tools/controlled_timing/RepeatOBserver/Rice_Chr1-20261129T043805610692Z/output/Panel_H0-AT/Summary_output/Shannon_div/Panel_H0-AT_Shannon_centromere_range.txt) |
| CentIER | Rice_Chr1 | CentO | timeout | 8,180.95 | 0.710 | [Native output](../../benchmarks/peer_tools/controlled_timing/CentIER/Rice_Chr1-20261129T033321781501Z/CentIER_final_results/input.fa_centromere_range.txt) |
| RepeatOBserver | Rice_Chr1 | CentO | timeout | 1,344.47 | 0.318 | [Native output](../../benchmarks/peer_tools/controlled_timing/RepeatOBserver/Rice_Chr1-20261129T043805610692Z/output/Panel_H0-AT/Summary_output/Shannon_div/Panel_H0-AT_Shannon_centromere_range.txt) |
| CentIER | Soybean_ZH13_Chr01 | CENH3 | timeout | 9,409.23 | 0.500 | [Native output](../../benchmarks/peer_tools/controlled_timing/CentIER/Soybean_ZH13_Chr01-20261129T033318350537Z/CentIER_final_results/input.fa_centromere_range.txt) |
| RepeatOBserver | Soybean_ZH13_Chr01 | CENH3 | timeout | 1,374.91 | 0.338 | [Native output](../../benchmarks/peer_tools/controlled_timing/RepeatOBserver/Soybean_ZH13_Chr01-20261128T141123473724Z/output/Panel_H0-AT/Summary_output/Shannon_div/Panel_H0-AT_Shannon_centromere_range.txt) |

CentriVision on whole Col-0 Chr1 reached the 43,200 s ceiling during TRF and produced no native candidate interval. Its measured resource use is included below.

### Three levels of evidence for CentroMiner

**1. Location supplied on the cropped wheat panel.** CentroMiner ranked second on mean top-1 IoU across the twelve shared cropped wheat inputs (0.623). On 2A, the mean was 0.823. On 6A, it was 0.424. The component count below merges overlapping candidate intervals after intersecting each with CENH3. Together with the total call count and oracle best-candidate IoU, it distinguishes several separated calls within the reference from additional calls elsewhere on the input.

| Chromosome | Accessions | Candidates per sequence | Components intersecting CENH3 | Mean rank-1 IoU | Mean best-candidate IoU | Mean union IoU |
|---|---|---|---|---|---|---|
| 2A | 6 | 19–23 | 1–4 | 0.823 | 0.823 | 0.593 |
| 6A | 6 | 17–29 | 3–8 | 0.424 | 0.424 | 0.612 |

On 6A, the best individual interval still averaged 0.424 IoU. The union reached 0.612, consistent with the reference being covered by several separated calls. On 2A, the union fell to 0.593 as the extra calls added sequence outside the reference.

**2. Blind localization on the smaller complete chromosomes.** CentroMiner produced 6 candidates on Col-0 Chr1, 87 on AGIS-1.0 Chr1 and 58 on ZH13 Chr01. The rank-1 IoUs were 0.833, 0.393 against rice CENH3 (0.490 against CentO), and 0.328, respectively.

**3. Blind localization on the same two chromosomes after removing the crop.** Human_chrX changed from 14 calls at IoU 0.574 to 8 calls at IoU 0.000 (completed), with its whole-chromosome rank 1 at [0.069, 8.426) Mb. The best individual whole-chromosome candidate scored 0.054. Wheat_Kronos_2A changed from 19 calls at IoU 0.923 to 64 calls at IoU 0.000 (completed), with its whole-chromosome rank 1 at [798.025, 803.509) Mb. The best individual whole-chromosome candidate scored 0.143. The paired table below uses native Linux x86-64 benchmark host predictions on both sides. It also preserves the archived shared-panel score where that result came from a different run.

The two crop-to-whole comparisons retain the same underlying reference and sequence assembly. They test the effect of supplying a smaller search interval on these chromosomes. The five full inputs are representatives with different repeat architecture and lengths.

### Paired crop-to-whole results

| Tool | Chromosome | Rank-1 IoU, crop → whole | Change | Candidates, crop → whole | CEN overlap components, crop → whole | Whole-run status |
|---|---|---|---|---|---|---|
| CentAtom v0.7 | CHM13 chrX | 0.959 → 0.956 | -0.003 | 1 → 2 | 1 → 1 | completed |
| EasyCen | CHM13 chrX | 0.967 → 0.954 | -0.012 | 1 → 1 | 1 → 1 | completed |
| CentIER | CHM13 chrX | 0.995 → 0.000 | -0.995 | 1 → 1 | 1 → 0 | completed |
| CentroMiner | CHM13 chrX | 0.574 → 0.000 | -0.574 | 14 → 8 | 1 → 1 | completed |
| CentriVision | CHM13 chrX | 0.798 → 0.000 | -0.798 | 1 → 7 | 1 → 1 | completed |
| RepeatOBserver | CHM13 chrX | — → 0.660 | — | 1 → 1 | 0 → 1 | completed |
| CentAtom v0.7 | Kronos 2A | 0.873 → 0.873 | +0.000 | 1 → 3 | 1 → 1 | completed |
| EasyCen | Kronos 2A | 0.377 → 0.000 | -0.377 | 2 → 4 | 2 → 0 | completed |
| CentIER | Kronos 2A | 0.671 → — | — | 1 → 0 | 1 → 0 | timeout 43200s |
| CentroMiner | Kronos 2A | 0.923 → 0.000 | -0.923 | 19 → 64 | 2 → 1 | completed |
| CentriVision | Kronos 2A | 0.000 → 0.000 | +0.000 | 1 → 37 | 0 → 0 | completed |
| RepeatOBserver | Kronos 2A | 0.000 → — | — | 1 → 0 | 0 → 0 | timeout 43200s |

The one-worker and earlier shared-panel accuracy runs can select different calls. For example, the native one-worker EasyCen run scored 0.377 on cropped Kronos 2A and the original shared-panel run scored 0.000. The paired TSV includes both provenance fields.

### Single-worker wall time, CPU and memory

All 30 measurements are native Linux x86-64 on Linux x86-64 benchmark host. The 18 measurements for the three smaller complete chromosomes are carried forward with their recorded caps and protocols. The 12 new commands started in one wave on distinct physical cores, with one worker per command, a 43,200 s (12 h) wall ceiling and no imposed memory ceiling. All subprocesses of each command shared its one logical CPU. GNU time records CPU time across tracked descendants and the largest tracked process RSS through exit or cutoff. The host is shared and each row records the observed idle percentages.

Available RAM in the new wave ranged from 785.3 to 955.8 GiB. Free swap ranged from 465.1 to 468.1 GiB. New terminal statuses were 10 completed, 2 timeout 43200s. [Memory samples](../peer_tools/whole_chrom_peer/resource_monitor.tsv) · [Supervisor and native receipts](../peer_tools/whole_chrom_peer/)

Each cell is wall seconds / CPU user-plus-system seconds / peak RSS MB. ≥ marks the wall-time ceiling. † marks a non-timeout execution failure, with the observed resources through termination.

| Tool | Col-0 Chr1 | Rice Chr1 | ZH13 Chr01 | CHM13 chrX | Kronos 2A |
|---|---|---|---|---|---|
| CentAtom v0.7 | 5.38 / 4.93 / 207.57 | 7.35 / 6.19 / 250.86 | 11.28 / 8.47 / 291.86 | 9.94 / 7.78 / 403.47 | 119.50 / 114.80 / 1,702.13 |
| EasyCen | 51.49 / 51.03 / 7,071.58 | 76.54 / 73.91 / 8,719.65 | 96.60 / 96.09 / 9,865.98 | 539.52 / 468.22 / 28,937.76 | 2,365.87 / 2,305.70 / 85,705.36 |
| CentIER | 2,444.20 / 2,234.36 / 5,384.32 | 8,180.95 / 7,757.76 / 13,701.10 | 9,409.23 / 9,303.79 / 4,708.54 | 14,440.23 / 14,336.86 / 14,629.82 | ≥43,200.00 / 43,025.75 / 35,045.28 |
| CentroMiner | 85.90 / 84.59 / 1,936.76 | 72.09 / 71.57 / 488.42 | 129.71 / 129.49 / 562.68 | 609.70 / 589.09 / 2,080.91 | 2,863.63 / 2,768.43 / 4,073.41 |
| CentriVision | ≥43,200.00 / 41,511.78 / 1,314.85 | 77.19 / 76.92 / 806.83 | 132.71 / 132.50 / 1,000.81 | 3,595.21 / 3,446.01 / 1,983.95 | 2,856.45 / 2,736.02 / 9,234.39 |
| RepeatOBserver | 814.56 / 812.09 / 8,749.97 | 1,344.47 / 1,335.98 / 9,594.38 | 1,374.91 / 1,371.27 / 12,850.56 | 11,451.29 / 11,290.58 / 23,873.07 | ≥43,200.00 / 42,014.21 / 27,466.40 |

Source commands, tool versions, GNU receipts, physical core IDs, and idle statistics are in the [resource ledger](whole_chrom_peer_timing.tsv). The earlier 27-input accuracy and 30-run timing ledgers remain available unchanged.

Reproduce local input preparation, evidence sync, normalization and rendering with the scripts in [uncropped/](uncropped/). The server runner consumes the two-row execution subset of the input panel and saves native artifacts beneath `benchmarks/peer_tools/whole_chrom_peer/`.
