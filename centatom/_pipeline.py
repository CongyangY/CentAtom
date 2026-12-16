"""Shared rerun decisions and cleanup of CentAtom-generated outputs."""

from ._cache import CACHE_SCHEMA_VERSION, cache_dirs, file_stamp, read_json, write_json
from .compare import METHODS
from .io_utils import resolve_minimap2


def generated_outputs():
    # Remove only generated files, even when a user also keeps notes under plot/ etc.
    formats = ("png", "pdf", "svg")
    figures = ("fig1_age_landscape", "fig2_distance_and_tree", "fig3_turnover_flux",
               "fig4_spatial_refinement", "fig5_spatial_age_gradient", "fig6_repeat_architecture",
               "fig6b_monomer_periodicity", "fig1_age_landscape_p*", "fig3_turnover_flux_p*",
               "fig4_spatial_refinement_p*", "fig5_spatial_age_gradient_p*", "fig6_repeat_architecture_p*",
               "fig0_whole_chrom_scan*", "fig6c_signal_track_overview*")
    return {
        ".": ("run_manifest.json", "core_manifest.tsv", "CentAtom_Summary.xlsx"),
        "refine": ("refined_centromeres.bed", "coarse_candidates.bed", "refine_summary.tsv",
                   "window_profiles.tsv.gz", "coarse_window_profiles.tsv.gz", "studio_locus_cache.json"),
        "build-lib": ("centatom_lib.fa", "centatom_lib_meta.tsv", "build_lib_stats.json"),
        "atomize": ("atomize_summary.tsv", "minimap2.log"),
        "atomize/atoms": ("*.atoms.tsv.gz",),
        "compare": ("distance_matrices.npz", "pairwise_distances.tsv", "ordination.tsv",
                    "turnover_by_sample.tsv", "turnover_by_cluster.tsv", "turnover_by_cluster_age.tsv",
                    "mantel_pairs.tsv", "mantel_vs_gene.tsv"),
        "compare/trees": [f"{method}.{ext}" for method in METHODS for ext in ("nwk", "nj.nwk")],
        "plot": ("FIGURE_GUIDE.md", "recent_burst_summary.tsv", "spatial_age_bins.tsv",
                 "spatial_age_center_edge.tsv", *(f"{stem}.{ext}" for stem in figures for ext in formats)),
        "plot/locus_portraits": [f"portrait_*.{ext}" for ext in formats],
        "plot/pangenome_synteny": [f"synteny_*.{ext}" for ext in formats],
    }


def check_output_folder(folder):
    if folder.is_symlink() or (folder.exists() and (not folder.is_dir() or folder.resolve() != folder)):
        raise ValueError(f"Unsafe output folder: {folder}")


def clear_generated(outdir, *stages):
    """Remove generated files for the specified steps, preserving caches and user files."""
    outdir = outdir.resolve()
    for sub, patterns in generated_outputs().items():
        if stages and sub.split("/")[0] not in stages:
            continue
        folder = outdir / sub
        check_output_folder(folder)
        if folder.is_dir():
            for pattern in patterns:
                for path in folder.glob(pattern):
                    path.unlink()


class DownstreamReuse:
    """Reuse a completed library and mapping only while their dependencies match."""

    def __init__(self, outdir, sources, sensitivity, *, annotate_lib=None, annotation_table=None,
                 build_sources=None, chunk_bp=5000, min_period=80, max_period=2000,
                 min_atom_bp=150, minimap2=None):
        outdir = outdir.resolve()
        cache, = cache_dirs(outdir / ".centatom_cache")
        self.path = cache / "downstream_state.json"
        lib, atoms = outdir / "build-lib", outdir / "atomize"
        for folder in (lib, atoms, atoms / "atoms"):
            check_output_folder(folder)

        stamps = {p: list(file_stamp(p)) for p in {s.path for s in sources}}
        cores = [[s.sample, s.chrom, *stamps[s.path], s.record, s.start0, s.end0, s.qc_status] for s in sources]
        mapper = (list(file_stamp(resolve_minimap2(minimap2)))
                  if any(s.qc_status != "no_signal" for s in sources) else None)
        key = dict(schema=CACHE_SCHEMA_VERSION, cores=cores, chunk_bp=chunk_bp,
                   min_period=min_period, max_period=max_period,
                   build_records=[s.key for s in (sources if build_sources is None else build_sources)],
                   annotate_lib=list(file_stamp(annotate_lib)) if annotate_lib else None,
                   annotation_table=list(file_stamp(annotation_table)) if annotation_table else None,
                   mapper=mapper if annotate_lib else None)
        self.state = dict(cores_key=key, sensitivity=sensitivity, min_atom_bp=min_atom_bp, mapper=mapper)
        previous = read_json(self.path)
        stats = read_json(lib / "build_lib_stats.json")
        self.stats = None
        if (isinstance(previous, dict) and previous.get("cores_key") == key
                and isinstance(stats, dict) and "build_cores" in stats and stats.get("qc_status") != "no_signal"
                and (lib / "centatom_lib.fa").is_file() and (lib / "centatom_lib_meta.tsv").is_file()):
            self.stats = stats
        reuse_atoms = (self.stats is not None and previous == self.state
                       and (atoms / "atomize_summary.tsv").is_file()
                       and all((atoms / "atoms" / f"{s.name}.atoms.tsv.gz").is_file() for s in sources))
        self.reused = {"build_lib": self.stats is not None, "atomize": reuse_atoms}
        if not reuse_atoms:
            # A failed remap must not leave a valid-looking state for the previous parameters.
            self.path.unlink(missing_ok=True)
            if self.stats is None:
                clear_generated(outdir, "build-lib")
            clear_generated(outdir, "atomize")

    def save(self):
        write_json(self.path, self.state)
