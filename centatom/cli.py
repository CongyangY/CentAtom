"""CentAtom command-line entry points."""

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

from . import __version__


def _threads(value):
    value = int(value)
    if value < 1:
        raise argparse.ArgumentTypeError("threads must be a positive integer (>= 1)")
    return value


def _sources(parser, fasta_flag="--fasta", bed=False):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(fasta_flag, dest="fasta", nargs="+", type=Path, help="one or more FASTA/FASTA.gz files")
    source.add_argument("--manifest", type=Path, help="TSV with sample, chrom, fasta_path and optional record, start0, end0")
    if bed:
        parser.add_argument("--regions-bed", type=Path, help="candidate BED in FASTA coordinates; use with --fasta")


def _refine_options(parser):
    parser.add_argument("--min-seq-bp", type=int,
                        help="minimum FASTA record length in bp; for assemblies with a >=2 Mb record, "
                             "auto keeps chromosomes >=500 kb and scaffolds >=1%% of the longest record "
                             "(500 kb to 5 Mb). 0 keeps all records")
    parser.add_argument("--normalize-chroms", action="store_true",
                        help="normalize chromosome names such as chr01 and 1 to Chr1, preserving FASTA records")
    parser.add_argument("--window-bp", type=int, help="50 kb by default, 20 kb after native satellite localization")
    parser.add_argument("--coarse-locator", choices=["auto", "native", "none", "bed"], default="auto",
                        help="auto locates long inputs first; use native to force or bed for external candidates")
    parser.add_argument("--coarse-trigger-bp", type=int, default=70_000_000)
    parser.add_argument("--coarse-bed", type=Path, help="one input-coordinate interval per record or ranked CentAtom BED")
    parser.add_argument("--coarse-flank-bp", type=int, help="candidate padding on each side (5 Mb; 8 Mb for native TE)")
    parser.add_argument("--top-candidates", type=int, default=3,
                        help="maximum nonoverlapping native coarse peaks to export; only rank 1 is refined (default: 3)")
    parser.add_argument("--smooth-bp", type=int, default=1_000_000)
    parser.add_argument("--threshold-frac", type=float, default=0.5, help="legacy threshold mode")
    parser.add_argument("--method", choices=["changepoint", "threshold"], default="changepoint")
    parser.add_argument("--refine-mode", choices=["auto", "te", "satellite"], default="auto")
    parser.add_argument("--fine-window-bp", type=int, help="edge-polishing window; 0 disables; defaults to 10 kb, or 5 kb for compact satellite calls")
    parser.add_argument("--min-core-bp", type=int, help="default minimum 500 kb in TE mode or 80 kb in satellite mode")
    parser.add_argument("--telomere-guard-bp", type=int, default=100_000,
                        help="exclude terminal windows from satellite calls on sequences of at least 2 Mb")


def _period_options(parser):
    parser.add_argument("--min-period", type=int, default=80)
    parser.add_argument("--max-period", type=int, default=2000)


def _library_options(parser):
    parser.add_argument("--chunk-bp", type=int, default=5000)
    _period_options(parser)
    parser.add_argument("--annotate-lib", type=Path, help="optional reference FASTA for post-clustering family labels")
    parser.add_argument("--annotation-table", type=Path, help="optional two-column accession/family mapping")


def _mapping_options(parser):
    parser.add_argument("--threads", type=_threads, default=1)
    parser.add_argument("--minimap2", type=str, help="minimap2 executable path")


def _atom_options(parser):
    parser.add_argument("--sensitivity", choices=["standard", "sensitive"], default="standard")
    parser.add_argument("--min-atom-bp", type=int, default=150)


def _compare_options(parser):
    parser.add_argument("--reference-samples", help="comma-separated sample IDs")
    parser.add_argument("--gene-dist", type=Path, help="independent gene-distance NPZ")
    parser.add_argument("--div-bins", type=int, default=20)
    parser.add_argument("--compare-scope", choices=("all", "homologous"), default="all",
                        help="restrict pairwise flow, trees and Mantel tests to matching chromosomes")


def _parser():
    parser = argparse.ArgumentParser(
        prog="centatom", description="Refine centromere boundaries and compare local repeats without genome-wide annotation."
    )
    parser.add_argument("--version", action="version", version=f"CentAtom {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    refine = sub.add_parser("refine", help="refine a repeat-rich core from FASTA or candidate regions")
    _sources(refine, bed=True)
    _refine_options(refine)
    _period_options(refine)
    refine.add_argument("--threads", type=_threads, default=1)
    build = sub.add_parser("build-lib", help="discover dispersed repeats and tandem satellite monomers")
    _sources(build)
    _library_options(build)
    _mapping_options(build)
    atom = sub.add_parser("atomize", help="map the library and assign non-overlapping physical intervals")
    _sources(atom, "--fastas")
    atom.add_argument("--lib", type=Path, required=True)
    atom.add_argument("--lib-meta", type=Path, required=True)
    _mapping_options(atom)
    _atom_options(atom)
    compare = sub.add_parser("compare", help="compute histograms, exact within-cluster flux, trees and ordination")
    compare.add_argument("--atomize-dir", type=Path, required=True)
    _compare_options(compare)
    plot = sub.add_parser("plot", help="render publication-grade figures (PNG/PDF/SVG) with single-genome vs pangenome guardrails")
    plot.add_argument("--threads", type=_threads, default=1)
    plot.add_argument("--atomize-dir", type=Path, required=True)
    plot.add_argument("--compare-dir", type=Path, required=True)
    plot.add_argument("--refine-dir", type=Path)
    run = sub.add_parser("run", help="run refinement, library discovery, atomization, comparison and plotting")
    _sources(run, bed=True)
    _refine_options(run)
    _library_options(run)
    _mapping_options(run)
    _atom_options(run)
    _compare_options(run)
    run.add_argument("--no-refine", action="store_true", help="treat inputs as already refined cores")
    run.add_argument("--library-records", help="comma-separated sample/chrom keys; default uses all inputs")
    run.add_argument("--also-standard", action="store_true", help="also map with standard presets when primary sensitivity is sensitive")
    for command in (plot, run):
        command.add_argument("--truth-bed", type=Path, help="reference interval overlay for plotting")
        command.add_argument("--plot-chromosomes", help="comma-separated chromosomes to display")
        command.add_argument("--figure-formats", default="png,pdf", help="comma-separated subset of png,pdf,svg")
        command.add_argument("--no-locus-portraits", action="store_true",
                             help="skip rendering per-locus k-mer self-similarity portraits")
        command.add_argument("--portrait-chromosomes", help="comma-separated chromosomes to include in locus_portraits/")
        command.add_argument("--max-portraits", type=int, default=12,
                             help="maximum locus portraits to render; 0 renders all (default: 12)")
        command.add_argument("--signal-track", type=Path,
                             help="optional bedGraph/TSV(.gz) experimental signal track (e.g. CENH3 ChIP/input enrichment)")
        command.add_argument("--signal-label", default="ChIP/input",
                             help="y-axis label for --signal-track (default: ChIP/input)")
    for command in (refine, build, atom, compare, plot, run):
        command.add_argument("--outdir", type=Path, required=True)
    gui = sub.add_parser("gui", help="launch the interactive CentAtom Desktop visual studio")
    gui.add_argument("--host", default="127.0.0.1", help="local bind address (default: 127.0.0.1)")
    gui.add_argument("--port", type=int, default=0, help="local port (0 picks a free port automatically)")
    gui.add_argument("--no-browser", action="store_true", help="start local server without opening a window")
    gui.add_argument("--workdir", type=Path, help="default workspace folder for GUI outputs")
    return parser


def _input_sources(args):
    from .io_utils import fasta_sources, manifest_sources

    bed = getattr(args, "regions_bed", None)
    normalize = getattr(args, "normalize_chroms", False)
    if args.manifest:
        if bed:
            raise ValueError("--regions-bed requires --fasta; use start0/end0 in a manifest")
        return manifest_sources(args.manifest, normalize_chroms=normalize)
    cache = args.outdir / ".centatom_cache" if args.command in ("refine", "run") else None
    return fasta_sources(args.fasta, bed, normalize_chroms=normalize, cache_dir=cache)


def _assembly_inputs(args):
    from .io_utils import filter_assembly_sources

    if args.min_seq_bp is not None and args.min_seq_bp < 0:
        raise ValueError("--min-seq-bp must be nonnegative")
    explicit = args.manifest or args.regions_bed or args.coarse_bed
    sources, stats = filter_assembly_sources(_input_sources(args), min_seq_bp=0 if explicit else args.min_seq_bp)
    skipped = []
    if stats["skipped_short_records"]:
        cutoff = stats["min_seq_bp_applied"]
        rule = f"< {cutoff / 1000:.7g} kb"
        if args.min_seq_bp is None and cutoff > 500_000:
            limits = sorted(set(stats.get("min_seq_bp_by_fasta", {}).values()) - {0}) or [cutoff]
            kb = " / ".join(f"{bp / 1000:.7g}" for bp in limits)
            rule = f"chromosomes < 500 kb, scaffolds < {kb} kb"
        skipped.append(f'{stats["skipped_short_records"]} short records ({rule}; '
                       f'{stats["skipped_short_bp"] / 1e6:.2f} Mb)')
    if stats["skipped_organelle_records"]:
        skipped.append(f'{stats["skipped_organelle_records"]} organelle records')
    if skipped:
        print(f"note: skipped {' and '.join(skipped)}; pass --min-seq-bp 0 to include all records", file=sys.stderr)
    return sources, stats


def _refine_qc(sources):
    counts = Counter(s.qc_status for s in sources if s.qc_status)
    if n := counts["low_confidence"]:
        print(f"warning: {n}/{len(sources)} refined loci flagged low_confidence "
              "(weak TE step contrast; centromere cores may be collapsed or unassembled)", file=sys.stderr)
    return counts


def _refine(args, sources, outdir, sequence_cache=None):
    from .io_utils import portrait_keys
    from .refine import refine_sources

    portraits = set()
    if sequence_cache is not None and not args.no_locus_portraits:
        selected = args.portrait_chromosomes or args.plot_chromosomes
        chroms = {c.strip() for c in selected.split(",") if c.strip()} if selected else set()
        keys = ((s.sample, s.chrom) for s in sources if not chroms or s.chrom in chroms)
        portraits.update(portrait_keys(keys, args.max_portraits))

    return refine_sources(sources, outdir, window_bp=args.window_bp, smooth_bp=args.smooth_bp,
                          threshold_frac=args.threshold_frac, method=args.method,
                          fine_window_bp=args.fine_window_bp, min_core_bp=args.min_core_bp,
                          threads=args.threads, refine_mode=args.refine_mode, telomere_guard_bp=args.telomere_guard_bp,
                          coarse_locator=args.coarse_locator, coarse_trigger_bp=args.coarse_trigger_bp,
                          coarse_bed=args.coarse_bed, coarse_flank_bp=args.coarse_flank_bp,
                          top_candidates=args.top_candidates, min_period=args.min_period, max_period=args.max_period,
                          sequence_cache=sequence_cache, portrait_loci=portraits,
                          cache_dir=args.outdir / ".centatom_cache")


def _build(args, sources, outdir, sequence_cache=None):
    from .io_utils import load_sequences
    from .library import build_library

    selected = [s for s in sources if s.qc_status != "no_signal"]
    stats = build_library(((src.name, seq) for src, seq in load_sequences(selected, sequence_cache)), outdir,
                          chunk_bp=args.chunk_bp, min_period=args.min_period, max_period=args.max_period,
                          annotate_lib=args.annotate_lib, annotation_table=args.annotation_table,
                          minimap2=args.minimap2, threads=args.threads)
    if stats.get("qc_status") == "no_signal":
        print("no_signal: no informative cores for library discovery", file=sys.stderr)
    return stats


def _atomize(args, sources, path, meta, outdir, sensitivity, sequence_cache=None):
    from .atomize import atomize_sources

    return atomize_sources(sources, path, meta, outdir, sensitivity=sensitivity,
                           min_atom_bp=args.min_atom_bp, threads=args.threads, minimap2=args.minimap2,
                           sequence_cache=sequence_cache)


def _compare(args, atomize_dir, outdir):
    from .compare import compare_atoms

    return compare_atoms(atomize_dir, outdir, reference_samples=args.reference_samples,
                         gene_dist=args.gene_dist, div_bins=args.div_bins,
                         homologous_only=args.compare_scope == "homologous")


def _plot(args, atomize_dir, compare_dir, outdir, refine_dir, sequence_cache=None):
    from .plot import plot_results

    return plot_results(
        atomize_dir,
        compare_dir,
        outdir,
        refine_dir=refine_dir,
        truth_bed=args.truth_bed,
        signal_track=args.signal_track,
        signal_label=args.signal_label,
        chromosomes=args.plot_chromosomes,
        formats=args.figure_formats,
        locus_portraits=not args.no_locus_portraits,
        portrait_chromosomes=args.portrait_chromosomes,
        max_portraits=args.max_portraits,
        threads=args.threads, sequence_cache=sequence_cache,
    )


def _validate_plot_options(args):
    from .plot import _normalize_formats

    if args.max_portraits < 0:
        raise ValueError("--max-portraits must be nonnegative")
    if args.signal_track and not args.signal_track.is_file():
        raise FileNotFoundError(f"--signal-track file not found: {args.signal_track}")
    _normalize_formats(args.figure_formats)


def _validate_run_options(args):
    _validate_plot_options(args)
    if args.also_standard and args.sensitivity != "sensitive":
        raise ValueError("--also-standard requires --sensitivity sensitive")
    if args.manifest and args.regions_bed:
        raise ValueError("--regions-bed requires --fasta; use start0/end0 in a manifest")
    if args.no_refine and (args.coarse_bed or args.coarse_locator in {"native", "bed"}):
        raise ValueError("A coarse locator requires refinement; remove --no-refine")
    if (args.coarse_locator == "bed" and not args.coarse_bed) or (
        args.coarse_bed and args.coarse_locator not in {"auto", "bed"}
    ):
        raise ValueError("Supply --coarse-bed with the auto or bed locator")
    for key in ("window_bp", "smooth_bp", "coarse_trigger_bp", "top_candidates", "min_core_bp",
                "min_atom_bp", "div_bins"):
        value = getattr(args, key)
        if value is not None and value < 1:
            raise ValueError(f"--{key.replace('_', '-')} must be positive")
    for key in ("coarse_flank_bp", "fine_window_bp", "telomere_guard_bp", "min_seq_bp"):
        value = getattr(args, key)
        if value is not None and value < 0:
            raise ValueError(f"--{key.replace('_', '-')} must be nonnegative")
    if not 0 < args.threshold_frac <= 1:
        raise ValueError("--threshold-frac must be in (0, 1]")
    if args.chunk_bp < 15 or not 80 <= args.min_period <= args.max_period <= 2000:
        raise ValueError("Require --chunk-bp >= 15 and 80 <= min-period <= max-period <= 2000")
    if args.annotation_table and not args.annotate_lib:
        raise ValueError("--annotation-table requires --annotate-lib")


def _run_pipeline(args):
    from ._pipeline import DownstreamReuse, clear_generated
    from .io_utils import write_tsv

    started = perf_counter()
    _validate_run_options(args)
    times = {}
    out = args.outdir
    manifest = out / "run_manifest.json"
    manifest.unlink(missing_ok=True)
    sources, input_filter = _assembly_inputs(args)
    out.mkdir(parents=True, exist_ok=True)

    def stage(label, function, *values):
        start = perf_counter()
        result = function(*values)
        times[label] = perf_counter() - start
        print(f"{label}\t{times[label]:.3f} s", flush=True)
        return result

    refine_dir = None if args.no_refine else out / "refine"
    sequence_cache = {} if refine_dir is not None else None
    if refine_dir is not None:
        sources = stage("refine", _refine, args, sources, refine_dir, sequence_cache)
    qc_counts = _refine_qc(sources)
    build_sources = sources
    if args.library_records:
        keys = set(args.library_records.split(","))
        unmatched = keys - {src.key for src in sources}
        if unmatched:
            raise ValueError(f"Library records missing from inputs: {', '.join(sorted(unmatched))}")
        build_sources = [src for src in sources if src.key in keys]
    fields = ("sample", "chrom", "fasta_path", "record", "start0", "end0", "qc_status")
    write_tsv(out / "core_manifest.tsv", fields, (
        dict(sample=src.sample, chrom=src.chrom, fasta_path=src.path, record=src.record,
             start0=src.start0, end0=src.end0, qc_status=src.qc_status) for src in sources
    ))
    lib = out / "build-lib"
    reuse = DownstreamReuse(out, sources, args.sensitivity, annotate_lib=args.annotate_lib,
                            annotation_table=args.annotation_table, build_sources=build_sources,
                            chunk_bp=args.chunk_bp, min_period=args.min_period, max_period=args.max_period,
                            min_atom_bp=args.min_atom_bp, minimap2=args.minimap2)
    clear_generated(out, "compare", "plot")
    if reuse.reused["build_lib"]:
        stats = reuse.stats
        times["build-lib"] = 0.0
        print("build-lib\treused", flush=True)
    else:
        stats = stage("build-lib", _build, args, build_sources, lib, sequence_cache)
    built = set(stats["build_cores"])
    no_signal = stats.get("qc_status") == "no_signal"
    if not no_signal:
        fasta, meta = lib / "centatom_lib.fa", lib / "centatom_lib_meta.tsv"
        if args.also_standard:
            stage("atomize_standard", _atomize, args, sources, fasta, meta, out / "atomize_standard", "standard",
                  sequence_cache)
        atomdir = out / "atomize"
        if reuse.reused["atomize"]:
            times[f"atomize_{args.sensitivity}"] = 0.0
            print(f"atomize_{args.sensitivity}\treused", flush=True)
        else:
            stage(f"atomize_{args.sensitivity}", _atomize, args, sources, fasta, meta, atomdir, args.sensitivity,
                  sequence_cache)
        reuse.save()
        stage("compare", _compare, args, atomdir, out / "compare")
        stage("plot", _plot, args, atomdir, out / "compare", out / "plot", refine_dir, sequence_cache)
    manifest.write_text(json.dumps({
        "version": __version__, "parameters": vars(args), "stage_seconds": times,
        "input_filter": input_filter, "qc_counts": qc_counts, "cache_reuse": reuse.reused,
        "total_seconds": perf_counter() - started,
        "n_cores": len(sources), "library_records": [src.key for src in build_sources if src.name in built],
        **({"qc_status": "no_signal"} if no_signal else {}),
    }, indent=2, default=str) + "\n", encoding="utf-8")


def main(argv=None):
    effective_argv = sys.argv[1:] if argv is None else list(argv)
    if not effective_argv and getattr(sys, "frozen", False):
        effective_argv = ["gui"]
    args = _parser().parse_args(effective_argv)
    if args.command == "gui":
        from .gui.server import launch_gui

        return launch_gui(host=args.host, port=args.port, open_browser=not args.no_browser, workdir=args.workdir)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    from threadpoolctl import threadpool_limits

    try:
        with threadpool_limits(limits=1, user_api="blas"):
            if args.command == "refine":
                sources, input_filter = _assembly_inputs(args)
                refined = _refine(args, sources, args.outdir)
                (args.outdir / "run_manifest.json").write_text(json.dumps({
                    "version": __version__, "parameters": vars(args), "n_cores": len(refined),
                    "input_filter": input_filter, "qc_counts": _refine_qc(refined),
                }, indent=2, default=str) + "\n", encoding="utf-8")
            elif args.command == "build-lib":
                _build(args, _input_sources(args), args.outdir)
            elif args.command == "atomize":
                _atomize(args, _input_sources(args), args.lib, args.lib_meta, args.outdir, args.sensitivity)
            elif args.command == "compare":
                _compare(args, args.atomize_dir, args.outdir)
            elif args.command == "plot":
                _validate_plot_options(args)
                _plot(args, args.atomize_dir, args.compare_dir, args.outdir, args.refine_dir)
            else:
                _run_pipeline(args)
    except (OSError, ValueError, RuntimeError) as error:
        print(f"centatom {args.command}: {error}", file=sys.stderr)
        return 1
    return 0
