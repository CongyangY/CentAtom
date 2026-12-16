"""Exact NAR-manuscript main-figure renderers for `centatom plot` and `centatom run`.

Implements the publication-grade visual suites from the CentAtom manuscript with
strict biological mode & data-availability guardrails (never fabricating or
force-stitching unsupported panels):
  1. Physical non-overlapping subfamily repeat barcodes (Manuscript Fig. 3A-B / Fig. S5-S9)
  2. Canonical 12-mer monomer periodicity spectrum (Manuscript Fig. S1; emitted ONLY when
     significant tandem satellite periodicity is present)
  3. Single-locus structural portraits with optional experimental signal, rotated k-mer TF-IDF
     self-similarity triangle, step fit, barcode, and atom dJC scatter/IQR (Manuscript
     Fig. 1D-G / Fig. S14; emitted ONLY when underlying FASTA sequences are accessible)
  4. Pan-centromere UPGMA tree + midpoint-aligned synteny/inversion Bézier ribbons +
     unnormalized physical dJC histograms per homologous chromosome (Manuscript Fig. 4A-C /
     Fig. 5A-C; emitted ONLY for multi-sample pangenomes with >= 2 accessions on a chromosome)
"""

from __future__ import annotations

from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import multiprocessing
import os
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
import numpy as np

try:
    from scipy.cluster.hierarchy import dendrogram, linkage
    from scipy.spatial.distance import squareform
except ImportError:
    from ._numerics import dendrogram, linkage, squareform

from .fast_kmer import canonical_kmers, tfidf_matrix
from .plot import _group_pages, _page_stem, _raster_dpi
from .io_utils import (SequenceSource, load_sequences, portrait_keys, portrait_window, read_fasta,
                       read_scan_profiles, read_tsv)

_ARIAL_PATHS = (
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "C:/Windows/Fonts/arial.ttf",
    "C:/Windows/Fonts/arialbd.ttf",
)
for _fp in _ARIAL_PATHS:
    if os.path.exists(_fp):
        try:
            fm.fontManager.addfont(_fp)
        except Exception:
            pass

_PUB_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "text.usetex": False,
    "axes.unicode_minus": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.75,
    "axes.labelsize": 8.0,
    "axes.titlesize": 8.6,
    "axes.titleweight": "bold",
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "legend.fontsize": 7.0,
    "legend.frameon": False,
    "savefig.facecolor": "white",
}

_SAT_PALETTE = ("#1D4ED8", "#0EA5E9", "#60A5FA")
_REP_PALETTE = ("#C86D51", "#26547C", "#5C8374", "#7D6B91", "#B5945B")
_OTHER_SAT_COL = "#93C5FD"
_OTHER_REP_COL = "#D0D4D9"
_UNASSIGNED_BG = "#F1F5F9"

_SIM_CMAP = LinearSegmentedColormap.from_list(
    "centatom_selfsim",
    [
        (0.00, "#FFFFFF"),
        (0.08, "#F5F7FA"),
        (0.22, "#D6E4F0"),
        (0.45, "#6BAED6"),
        (0.72, "#2171B5"),
        (1.00, "#08306B"),
    ],
)


def _despine(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _panel_badge(ax, letter: str, x: float = -0.10, y: float = 1.05) -> None:
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        color="#0F172A",
        ha="left",
        va="bottom",
    )


_OUTPUT_FORMATS: tuple[str, ...] = ("png", "pdf")


def _save_pub(fig, out_stem: Path, formats=None) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in formats or _OUTPUT_FORMATS:
        fig.savefig(
            out_stem.parent / f"{out_stem.name}.{ext}",
            dpi=_raster_dpi(fig) if ext == "png" else None,
            bbox_inches="tight",
            pad_inches=0.06,
        )
    plt.close(fig)


def _bezier_band(x0_l: float, x0_r: float, y0: float, x1_l: float, x1_r: float, y1: float,
                 color: str, alpha: float = 0.24, zorder: int = 1) -> patches.PathPatch:
    ym = 0.5 * (y0 + y1)
    verts = [
        (x0_l, y0),
        (x0_l, ym), (x1_l, ym), (x1_l, y1),
        (x1_r, y1),
        (x1_r, ym), (x0_r, ym), (x0_r, y0),
        (x0_l, y0),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    return patches.PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=zorder)


def _build_subfamily_colormap(cores: dict, cluster_labels: dict) -> tuple[dict[str, str], list[patches.Patch]]:
    """Assign distinct manuscript-palette colors to top SAT and REP repeat clusters."""
    sat_bp: Counter = Counter()
    rep_bp: Counter = Counter()
    for atoms in cores.values():
        for _, _, bp, _, cluster, channel in atoms:
            if channel == "SAT":
                sat_bp[cluster] += bp
            else:
                rep_bp[cluster] += bp

    total_sat = sum(sat_bp.values())
    total_rep = sum(rep_bp.values())
    cmap: dict[str, str] = {}
    handles: list[patches.Patch] = []

    if total_sat >= total_rep:
        sat_pal = ("#1D4ED8", "#0EA5E9", "#60A5FA", "#3B82F6")
        rep_pal = ("#D55E00", "#5C8374", "#7D6B91", "#B5945B")
    else:
        sat_pal = ("#A62639", "#0EA5E9", "#3B82F6")
        rep_pal = ("#26547C", "#C86D51", "#5C8374", "#7D6B91", "#B5945B", "#4A7C89")

    for i, (cls, _) in enumerate(sat_bp.most_common(len(sat_pal))):
        cmap[cls] = sat_pal[i]
        handles.append(patches.Patch(facecolor=sat_pal[i], label=cluster_labels.get(cls, cls)))
    if len(sat_bp) > len(sat_pal):
        handles.append(patches.Patch(facecolor=_OTHER_SAT_COL, label="Minor satellite subfamilies"))

    for i, (cls, _) in enumerate(rep_bp.most_common(len(rep_pal))):
        cmap[cls] = rep_pal[i]
        handles.append(patches.Patch(facecolor=rep_pal[i], label=cluster_labels.get(cls, cls)))
    if len(rep_bp) > len(rep_pal):
        handles.append(patches.Patch(facecolor=_OTHER_REP_COL, label="Other retrotransposons"))

    return cmap, handles


def _atom_color(cluster: str, channel: str, cmap: dict[str, str]) -> str:
    if cluster in cmap:
        return cmap[cluster]
    return _OTHER_SAT_COL if channel == "SAT" else _OTHER_REP_COL


def _resolve_fasta_path(raw_path: str, search_dirs: list[Path]) -> Path | None:
    if not raw_path:
        return None
    p = Path(raw_path)
    if p.is_file():
        return p.resolve()
    for d in search_dirs:
        cand = d / raw_path
        if cand.is_file():
            return cand.resolve()
        cand_name = d / p.name
        if cand_name.is_file():
            return cand_name.resolve()
    return None


def _collect_locus_meta(atomize_dir: Path, refine_dir: Path | None, core_extents: dict) -> dict[tuple[str, str], dict]:
    """Gather FASTA path and coordinate metadata ONLY for loci whose FASTA actually exists on disk."""
    search_dirs = [atomize_dir.parent, Path.cwd()]
    if refine_dir is not None:
        search_dirs.insert(0, refine_dir.parent)

    meta: dict[tuple[str, str], dict] = {}
    if refine_dir is not None and (refine_dir / "refine_summary.tsv").is_file():
        for r in read_tsv(refine_dir / "refine_summary.tsv"):
            key = (r["sample"], r["chrom"])
            if key not in core_extents:
                continue
            fp = _resolve_fasta_path(r.get("fasta_path", ""), search_dirs)
            if fp is not None:
                c0, c1 = core_extents[key]
                meta[key] = {
                    "fasta_path": fp,
                    "record": r.get("record") or r["chrom"],
                    "seq_start0": int(r.get("start0") or 0),
                    "seq_end0": int(r.get("end0") or c1),
                    "core_start0": c0,
                    "core_end0": c1,
                    "mode": r.get("selected_mode") or "auto",
                }

    manifest_path = atomize_dir.parent / "core_manifest.tsv"
    if manifest_path.is_file():
        for r in read_tsv(manifest_path):
            key = (r["sample"], r["chrom"])
            if key not in core_extents or key in meta:
                continue
            fp = _resolve_fasta_path(r.get("fasta_path", ""), search_dirs)
            if fp is not None:
                c0, c1 = core_extents[key]
                meta[key] = {
                    "fasta_path": fp,
                    "record": r.get("record") or r["chrom"],
                    "seq_start0": int(r.get("start0") or c0),
                    "seq_end0": int(r.get("end0") or c1),
                    "core_start0": c0,
                    "core_end0": c1,
                    "mode": "auto",
                }
    return meta


def _locus_pages(keys, stem, only_stem=None):
    """Use the same locus order and pagination for full runs and Studio exports."""
    keys = portrait_keys(keys, limit=None)
    for first in range(0, len(keys), 12):
        name = stem if len(keys) <= 12 else f"{stem}_p{first // 12 + 1}"
        if only_stem is None or only_stem == name:
            page = keys[first:first + 12]
            ncols = 1 if len(page) <= 4 else 2
            yield name, page, math.ceil(len(page) / ncols), ncols


def _reference_spans(truth, key):
    sample, chrom = key
    return truth.get(f"{sample}/{chrom}", truth.get(f"{sample}_{chrom}", truth.get(chrom, ())))


def _reference_iou(core, spans):
    # Overlapping reference intervals contribute each base at most once.
    left, right = core
    covered = overlap = last = 0
    for start, end in sorted(spans):
        start = max(start, last)
        covered += max(0, end - start)
        overlap += max(0, min(right, end) - max(left, start))
        last = max(last, end)
    return overlap / (right - left + covered - overlap)


def render_whole_chrom_scan_if_profiles_present(
    refine_dir, core_extents, truth_intervals, output, *, chromosomes=None, formats=None,
    signal_tracks=None, signal_label="ChIP/input",
):
    """Compare redundancy and the active localization score over the measured record."""
    summary_path = refine_dir / "refine_summary.tsv"
    if not summary_path.is_file():
        return
    summary = {(r["sample"], r["chrom"]): r for r in read_tsv(summary_path)
               if not chromosomes or r["chrom"] in chromosomes}
    profiles = read_scan_profiles(refine_dir, summary.keys() & core_extents.keys())
    for stem, page, rows, cols in _locus_pages(profiles, "fig0_whole_chrom_scan"):
        with plt.rc_context(_PUB_RC):
            height = 1.91 * rows + 0.48
            fig = plt.figure(figsize=(7.4 if cols == 1 else 9.6, height))
            grid = fig.add_gridspec(rows, cols, left=0.09, right=0.98, top=1 - 0.45 / height,
                                    bottom=0.75 / height, hspace=0.60, wspace=0.24)
            legend = {}
            for i, key in enumerate(page):
                ax = fig.add_subplot(grid[i])
                profile, info = profiles[key], summary[key]
                mode = info.get("selected_mode") or "auto"
                c0, c1 = core_extents[key]
                x = [(int(r["start0"]) + int(r["end0"])) / 2e6 for r in profile]
                x = [int(profile[0]["start0"]) / 1e6, *x, int(profile[-1]["end0"]) / 1e6]
                color, label = {
                    "satellite": ("#1D4ED8", "Monomer-gated satellite score"),
                    "te": ("#C86D51", "Local similarity contrast"),
                }.get(mode, ("#1D4ED8", "Active score"))
                qc = info.get("qc_status")
                weak = qc == "low_confidence"
                core_label = "Low confidence" if weak else "Refined core"
                style = (dict(facecolor="#E2E8F0", edgecolor="#64748B", lw=0.65, ls="--")
                         if weak else dict(facecolor="#FEF3C7", lw=0))
                ax.axvspan(c0 / 1e6, c1 / 1e6, zorder=0, **style)
                for boundary in (c0, c1):
                    ax.axvline(boundary / 1e6, color="#475569", lw=0.65, ls="--", zorder=1)
                for values, name, col, width in (
                    ([r.get("redundancy") for r in profile], "15-mer redundancy", "#94A3B8", 0.65),
                    ([r.get("active_score") or r.get("score") for r in profile], label, color, 1.25),
                ):
                    y = np.array([float(v) if v else np.nan for v in values])
                    if not np.isfinite(y).any():
                        continue
                    peak = np.nanmax(y)
                    if peak > 0:
                        y /= peak
                    line, = ax.plot(x, np.r_[y[0], y, y[-1]], color=col, lw=width, label=name)
                    legend[name] = line
                legend[core_label] = patches.Patch(label=core_label, **style)
                snr = f'{float(info["snr"]):.2f}' if info.get("snr") else "NA"
                details = f"{mode}   ·   {c0 / 1e6:g}–{c1 / 1e6:g} Mb   ·   SNR {snr}"
                if qc in {"low_confidence", "edge_truncated"}:
                    details += "   ·   " + qc.replace("_", " ")
                spans = _reference_spans(truth_intervals, key)
                if spans:
                    details += f"   ·   IoU {_reference_iou((c0, c1), spans):.2f}"
                    for a, b in spans:
                        legend["Reference"], = ax.plot(
                            [a / 1e6, b / 1e6], [0.96, 0.96], transform=ax.get_xaxis_transform(),
                            color="#8C510A", lw=2.2, solid_capstyle="butt", label="Reference",
                        )
                ax.set_title(f"{chr(65 + i)}   {key[0]} / {key[1]}", loc="left", pad=15)
                ax.text(0, 1.04, details, transform=ax.transAxes, va="bottom", color="#475569", fontsize=7.4)
                ax.set_xlim(int(info["start0"]) / 1e6, int(info["end0"]) / 1e6)
                low, high = ax.get_ylim()
                if low < -0.06:
                    ax.axhline(0, color="#CBD5E1", lw=0.6, zorder=0)
                ax.set_ylim(min(low, -0.04), max(high, 1.16))
                ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=4))
                ax.set_ylabel("Normalized score")
                ax.set_xlabel("Genomic position (Mb)", labelpad=1.5)
                _despine(ax)
            fig.legend(handles=list(legend.values()), loc="lower center", ncol=len(legend),
                       columnspacing=1.25, handlelength=1.7)
            _save_pub(fig, output / stem, formats)


# ==============================================================================
# 1. Manuscript Fig. 3A-B / Fig. S5-S9: Physical Non-Overlapping Repeat Barcodes
# ==============================================================================
def render_repeat_architecture_figure(
    cores: dict,
    core_extents: dict,
    cluster_labels: dict,
    truth_intervals: dict,
    output: Path,
) -> None:
    if not cores:
        return
    cmap, leg_handles = _build_subfamily_colormap(cores, cluster_labels)
    if truth_intervals:
        leg_handles.insert(0, Line2D([0], [0], color="#8C510A", lw=1.5, label="Reference interval"))

    multi_sample = len({s for s, _ in cores}) >= 2
    pages = _group_pages(sorted(cores, key=lambda k: k[::-1]), 20 if multi_sample else 48,
                         200 if multi_sample else 48)
    for number, keys in enumerate(pages, 1):
        stem = _page_stem("fig6_repeat_architecture", number, pages)
        _architecture_page({k: cores[k] for k in keys}, core_extents, truth_intervals,
                           multi_sample, cmap, leg_handles, output / stem)


def _architecture_page(cores, core_extents, truth_intervals, multi_sample, cmap, leg_handles, out_stem):
    with plt.rc_context(_PUB_RC):
        if not multi_sample:
            # Single-genome mode: 1 clean panel comparing all chromosomes on physical Mb scale
            keys = sorted(cores.keys(), key=lambda k: k[1])
            n_rows = len(keys)
            fig_h = max(2.4, 0.44 * n_rows + 1.35)
            fig, ax = plt.subplots(figsize=(7.6, fig_h))
            y_vals = np.arange(n_rows)[::-1]
            max_span_mb = max(((core_extents[k][1] - core_extents[k][0]) / 1e6 for k in keys), default=1.0)
            use_kb = max_span_mb < 0.8
            unit_div = 1e3 if use_kb else 1e6
            unit_lbl = "kb" if use_kb else "Mb"
            max_u = max_span_mb * (1000.0 if use_kb else 1.0)

            for r_i, key in enumerate(keys):
                yt = y_vals[r_i]
                c0, c1 = core_extents[key]
                span_u = max(1e-6, (c1 - c0) / unit_div)
                atoms = cores[key]
                ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_u, 0.56, facecolor=_UNASSIGNED_BG, edgecolor="none"))
                sat_bp, rep_bp = 0, 0
                for s0, e0, bp, _, cluster, channel in atoms:
                    a0 = max(c0, s0)
                    a1 = min(c1, e0)
                    if a1 > a0:
                        ax.add_patch(patches.Rectangle(
                            ((a0 - c0) / unit_div, yt - 0.28),
                            (a1 - a0) / unit_div,
                            0.56,
                            facecolor=_atom_color(cluster, channel, cmap),
                            edgecolor="none",
                        ))
                    if channel == "SAT":
                        sat_bp += bp
                    else:
                        rep_bp += bp
                ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_u, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.48))

                for ts0, te0 in _reference_spans(truth_intervals, key):
                    ds = max(0.0, (ts0 - c0) / unit_div)
                    de = min(span_u, max(ds, (te0 - c0) / unit_div))
                    if de > ds:
                        ax.plot([ds, de], [yt - 0.37, yt - 0.37], color="#8C510A", lw=1.4)

                if sat_bp >= rep_bp and rep_bp >= 5_000:
                    note = f"{int(round(rep_bp / 1e3))} kb REP"
                    ncol = "#D55E00"
                else:
                    note = f"{(c1 - c0) / 1e6:.2f} Mb" if not use_kb else f"{int(round((c1 - c0) / 1e3))} kb"
                    ncol = "#334155"
                ax.text(span_u + 0.018 * max_u, yt, note, va="center", ha="left", fontsize=6.6, color=ncol)

            ax.set_yticks(y_vals)
            ax.set_yticklabels([k[1] for k in keys], fontsize=7.6)
            ax.set_xlim(0.0, max_u * 1.18)
            ax.set_ylim(-0.65, n_rows - 0.35)
            ax.set_xlabel(f"Refined centromere coordinate ({unit_lbl})")
            sample_only = next(iter(cores))[0]
            ax.set_title(f"{sample_only} centromere physical repeat architecture ({n_rows} chromosomes)", loc="left", pad=8)
            _despine(ax)
            if leg_handles:
                ax.legend(
                    handles=leg_handles[:6], loc="lower left", bbox_to_anchor=(0.0, 1.10),
                    ncol=min(3, len(leg_handles[:6])), frameon=False, fontsize=6.8,
                    handlelength=1.0, columnspacing=1.0,
                )
            _save_pub(fig, out_stem)
            return

        # Multi-sample pangenome mode: facet strictly by homologous chromosome (exact Fig. 3A-B layout!)
        by_chrom: dict[str, list[tuple[str, str]]] = defaultdict(list)
        for key in cores:
            by_chrom[key[1]].append(key)
        chrom_list = sorted(by_chrom.keys())
        ncols = min(2, len(chrom_list))
        nrows = math.ceil(len(chrom_list) / ncols)
        row_heights = [max(1.9, 0.34 * max(len(by_chrom[c]) for c in chrom_list[i:i + ncols]) + 0.75)
                       for i in range(0, len(chrom_list), ncols)]
        fig_h = sum(row_heights) + 1.15
        fig_w = 4.3 * ncols + 0.8
        fig = plt.figure(figsize=(fig_w, fig_h))
        gs = gridspec.GridSpec(
            nrows, ncols, figure=fig, height_ratios=row_heights,
            wspace=0.30, hspace=0.44,
            left=0.11 if ncols == 2 else 0.16, right=0.97,
            top=1.0 - min(0.22, 0.85 / fig_h), bottom=min(0.14, 0.55 / fig_h),
        )

        for idx, chrom in enumerate(chrom_list):
            r_idx, c_idx = divmod(idx, ncols)
            ax = fig.add_subplot(gs[r_idx, c_idx])
            c_keys = sorted(by_chrom[chrom], key=lambda k: k[0])
            n_acc = len(c_keys)
            y_vals = np.arange(n_acc)[::-1]
            max_span_mb = max(((core_extents[k][1] - core_extents[k][0]) / 1e6 for k in c_keys), default=1.0)
            use_kb = max_span_mb < 0.8
            unit_div = 1e3 if use_kb else 1e6
            unit_lbl = "kb" if use_kb else "Mb"
            max_u = max_span_mb * (1000.0 if use_kb else 1.0)

            for r_i, key in enumerate(c_keys):
                yt = y_vals[r_i]
                c0, c1 = core_extents[key]
                span_u = max(1e-6, (c1 - c0) / unit_div)
                atoms = cores[key]
                ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_u, 0.56, facecolor=_UNASSIGNED_BG, edgecolor="none"))
                sat_bp, rep_bp = 0, 0
                for s0, e0, bp, _, cluster, channel in atoms:
                    a0 = max(c0, s0)
                    a1 = min(c1, e0)
                    if a1 > a0:
                        ax.add_patch(patches.Rectangle(
                            ((a0 - c0) / unit_div, yt - 0.28),
                            (a1 - a0) / unit_div,
                            0.56,
                            facecolor=_atom_color(cluster, channel, cmap),
                            edgecolor="none",
                        ))
                    if channel == "SAT":
                        sat_bp += bp
                    else:
                        rep_bp += bp
                ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_u, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.45))

                for ts0, te0 in _reference_spans(truth_intervals, key):
                    ds = max(0.0, (ts0 - c0) / unit_div)
                    de = min(span_u, max(ds, (te0 - c0) / unit_div))
                    if de > ds:
                        ax.plot([ds, de], [yt - 0.37, yt - 0.37], color="#8C510A", lw=1.35)

                if sat_bp >= rep_bp and rep_bp >= 5_000:
                    note = f"{int(round(rep_bp / 1e3))} kb REP"
                    ncol = "#D55E00"
                else:
                    note = f"{(c1 - c0) / 1e6:.2f} Mb" if not use_kb else f"{int(round((c1 - c0) / 1e3))} kb"
                    ncol = "#334155"
                ax.text(span_u + 0.02 * max_u, yt, note, va="center", ha="left", fontsize=6.2, color=ncol)

            ax.set_yticks(y_vals)
            ax.set_yticklabels([k[0] for k in c_keys], fontsize=6.9)
            ax.set_xlim(0.0, max_u * 1.22)
            ax.set_ylim(-0.65, n_acc - 0.35)
            ax.set_xlabel(f"Refined core coordinate ({unit_lbl})")
            ax.set_title(f"{chrom} physical architecture ({n_acc} accessions)", loc="left", pad=5)
            _despine(ax)
            if len(chrom_list) > 1 and idx < 26:
                _panel_badge(ax, chr(ord("A") + idx), x=-0.16, y=1.04)

        if leg_handles:
            fig.legend(
                handles=leg_handles[:6], loc="upper left", bbox_to_anchor=(0.11, 0.995),
                ncol=min(3, len(leg_handles[:6])), frameon=False, fontsize=6.8,
                handlelength=1.0, columnspacing=1.0,
            )
        _save_pub(fig, out_stem)


# ==============================================================================
# 2. Manuscript Fig. S1: Canonical 12-mer Monomer Periodicity Spectrum (Conditional!)
# ==============================================================================
def render_monomer_periodicity_if_present(
    cores: dict,
    atomize_dir: Path,
    output: Path,
    *, formats=None,
) -> None:
    """Emit monomer periodicity spectrum ONLY when tandem satellites represent >=10% of assigned bp."""
    sat_bp = sum(bp for atoms in cores.values() for _, _, bp, _, _, ch in atoms if ch == "SAT")
    tot_bp = sum(bp for atoms in cores.values() for _, _, bp, *_ in atoms)
    if tot_bp <= 0 or (sat_bp / tot_bp) < 0.10:
        return
    lib_fa = atomize_dir.parent / "build-lib" / "centatom_lib.fa"
    if not lib_fa.is_file():
        return

    max_scan_lag = 2000
    counts = np.zeros(max_scan_lag - 49, dtype=np.float64)
    for name, seq in read_fasta(lib_fa):
        if len(seq) < 60:
            continue
        weight = 3.0 if "_SAT_" in name else 0.4
        codes = canonical_kmers(seq[:50_000], 12)
        valid = np.flatnonzero(codes >= 0)
        if valid.size < 20:
            continue
        order = valid[np.argsort(codes[valid], kind="stable")]
        diffs = np.diff(order)
        same = codes[order[1:]] == codes[order[:-1]]
        lags_hit = diffs[same & (diffs >= 50) & (diffs <= max_scan_lag)]
        if lags_hit.size:
            counts += weight * np.bincount(lags_hit - 50, minlength=len(counts))

    if counts.sum() <= 0:
        return
    smoothed = np.convolve(counts, np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]), mode="same")
    peak_val = float(smoothed[5:].max())
    med_val = float(np.median(smoothed))
    if peak_val < max(12.0, 3.5 * med_val):
        return

    # A single sharp peak produces three equal smoothed bins. Report the
    # measured spacing, centering exact ties within the local plateau.
    pk_idx = 5 + int(np.argmax(smoothed[5:]))
    left = max(5, pk_idx - 2)
    local = counts[left:pk_idx + 3]
    maxima = np.flatnonzero(local == local.max())
    dom_lag = 50 + left + int(maxima[len(maxima) // 2])
    meta = lib_fa.with_name("centatom_lib_meta.tsv")
    library_periods = []
    if meta.is_file():
        library_periods = [float(r.get("period_bp") or 0) for r in read_tsv(meta)
                           if r.get("channel") == "SAT"]
    lags = np.arange(50, max_scan_lag + 1)
    long_peaks = lags[(lags > 360) & (smoothed >= 0.25 * peak_val)
                      & (smoothed >= np.r_[0, smoothed[:-1]]) & (smoothed >= np.r_[smoothed[1:], 0])
                      & (counts > 0)]

    # Short-monomer harmonics should not determine the horizontal scale.
    max_period_seen = dom_lag
    for period in (*long_peaks, *library_periods):
        if period <= 360:
            continue
        multiple = round(period / dom_lag)
        if dom_lag <= 200 and multiple >= 2 and abs(period - multiple * dom_lag) <= max(8, 0.06 * period):
            continue
        max_period_seen = max(max_period_seen, period)
    display_max_lag = 400
    if max_period_seen > 220:
        display_max_lag = min(2000, math.ceil(max_period_seen * 2.15 / 100) * 100)
    lags_x = lags[:display_max_lag - 49]
    visible = smoothed[:len(lags_x)]
    norm_y = visible / visible.max()
    span = display_max_lag - 50
    right_side = dom_lag > 50 + 0.64 * span

    with plt.rc_context(_PUB_RC):
        fig, ax = plt.subplots(figsize=(6.6, 3.0))
        ax.fill_between(lags_x, 0.0, norm_y, color="#1D4ED8", alpha=0.14)
        ax.plot(lags_x, norm_y, color="#1D4ED8", lw=1.35)
        ax.axvline(dom_lag, color="#1D4ED8", ls="--", lw=0.85)
        ax.scatter([dom_lag], [norm_y[dom_lag - 50]], s=24, color="#1D4ED8", zorder=5)
        ax.annotate(
            f"Dominant monomer: {dom_lag} bp",
            xy=(dom_lag, norm_y[dom_lag - 50]),
            xytext=(dom_lag + (-0.05 if right_side else 0.05) * span, 0.90),
            ha="right" if right_side else "left",
            fontsize=7.6,
            fontweight="bold",
            color="#0F172A",
            bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#CBD5E1", "lw": 0.6},
            arrowprops={"arrowstyle": "->", "color": "#475569", "lw": 0.7},
        )
        dimer = dom_lag * 2
        if dimer <= display_max_lag and norm_y[dimer - 50] >= 0.12:
            ax.axvline(dimer, color="#0EA5E9", ls=":", lw=0.8)
            ax.text(
                dimer + 0.018 * span, min(0.76, float(norm_y[dimer - 50]) + 0.10),
                ha="left", va="bottom",
                s=f"2× dimer ({dimer} bp)", fontsize=7.1, color="#0369A1",
            )
        ax.set_xlim(50, display_max_lag)
        ax.set_ylim(0.0, 1.12)
        ax.set_xlabel("Canonical 12-mer self-spacing lag (bp)")
        ax.set_ylabel("Normalized spacing density")
        ax.set_title("Tandem satellite monomer periodicity spectrum", loc="left", pad=6)
        _despine(ax)
        _save_pub(fig, output / "fig6b_monomer_periodicity", formats)


# ==============================================================================
# 3. Manuscript Fig. 6D and Fig. S14: Experimental signal and locus portraits
# ==============================================================================
def _signal_bins(tracks, key, start, end):
    if not tracks:
        return []
    sample, chrom = key
    for candidate in (key, (None, f"{sample}/{chrom}"), (None, f"{sample}_{chrom}"), (None, chrom)):
        if candidate in tracks:
            return [(max(a, start), min(b, end), value) for a, b, value in tracks[candidate]
                    if b > start and a < end]
    return []


def _signal_aware_window(signal_tracks, key, s0, s1, c0, c1,
                         max_span_bp=12_000_000, max_distance_bp=8_000_000):
    """Keep the repeat core and nearby displaced enrichment on the same genomic axis."""
    w0, w1 = portrait_window(s0, s1, c0, c1)
    bins = _signal_bins(signal_tracks, key, s0, s1)
    max_val = max((v for _, _, v in bins), default=0)
    if max_val <= 0:
        return w0, w1

    # A stronger peak elsewhere on the chromosome must not mask a local domain.
    nearby = [(a, b, v) for a, b, v in bins if b >= c0 - max_distance_bp and a <= c1 + max_distance_bp]
    local_max = max((v for _, _, v in nearby), default=0)
    if local_max <= 0:
        return w0, w1
    if local_max >= 2:
        threshold = max(2.0, 0.20 * local_max)
    else:
        window_peak = max((v for a, b, v in bins if b > w0 and a < w1), default=0)
        if window_peak < local_max < 1.5 * window_peak:
            return w0, w1
        threshold = 0.50 * local_max

    left = min(a for a, _, v in nearby if v >= threshold)
    right = max(b for _, b, v in nearby if v >= threshold)
    if left >= w0 and right <= w1:
        return w0, w1
    new_w0 = max(s0, min(w0, left - 350_000))
    new_w1 = min(s1, max(w1, right + 350_000))
    if new_w1 - new_w0 <= max_span_bp:
        return new_w0, new_w1
    return w0, w1


def _plot_experimental_signal(ax, bins, label, core):
    """Keep bedGraph values on measured intervals, breaking the trace across gaps."""
    teal = "#0F766E"
    starts, ends, values = np.asarray(bins, dtype=float).T
    if np.all(ends - starts == 1):
        x, y = starts / 1e6, values
    else:
        x = np.column_stack((starts, ends)).ravel() / 1e6
        y = np.repeat(values, 2)
        gaps = 2 * (1 + np.flatnonzero(starts[1:] > ends[:-1]))
        if gaps.size:
            x, y = np.insert(x, gaps, np.nan), np.insert(y, gaps, np.nan)
    peak = values.max()
    ax.fill_between(x, 0, y, color=teal, alpha=0.20, lw=0)
    ax.plot(x, y, color=teal, lw=0.85, marker="." if len(x) == 1 else None)
    if peak > 1.5 and values.min() < 1.2:
        ax.axhline(1, color="#64748B", ls="--", lw=0.65)
    for boundary in core:
        ax.axvline(boundary / 1e6, color="#0F172A", lw=0.75, ls="--")
    left = starts[values.argmax()] / 1e6 > np.mean(ax.get_xlim())
    fold = "×" if any(word in label.lower() for word in ("/", "fold", "enrichment", "ratio")) else ""
    ax.text(0.015 if left else 0.985, 0.96, f"Peak {peak:.1f}{fold}", transform=ax.transAxes,
            ha="left" if left else "right", va="top", fontsize=7.4, fontweight="bold", color=teal,
            bbox=dict(boxstyle="round,pad=0.23", fc="white", ec="none", alpha=0.9))
    ax.set_ylabel(label, fontsize=7.4)
    ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=3))
    low, high = min(0, values.min()), max(0, peak)
    if high > low:
        ax.set_ylim(low - 0.06 * (high - low), high + 0.26 * (high - low))
    _despine(ax)


def _core_barcode(ax, atoms, core, cmap):
    c0, c1 = core
    box = ((c0 / 1e6, 0.10), (c1 - c0) / 1e6, 0.80)
    ax.add_patch(patches.Rectangle(*box, facecolor=_UNASSIGNED_BG, edgecolor="none"))
    for start, end, _, _, cluster, channel in atoms:
        left, right = max(c0, start), min(c1, end)
        if right > left:
            ax.add_patch(patches.Rectangle((left / 1e6, 0.10), (right - left) / 1e6, 0.80,
                                           facecolor=_atom_color(cluster, channel, cmap), edgecolor="none"))
    ax.add_patch(patches.Rectangle(*box, facecolor="none", edgecolor="#0F172A", lw=0.55))
    ax.set_yticks([0.5], ["Repeats"], fontsize=7.4)
    ax.tick_params(left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def render_signal_track_overview(cores, core_extents, cluster_labels, refine_dir, signal_tracks, output,
                                 *, signal_label="ChIP/input", formats=None, only_stem=None):
    """Align measured signal and physical repeat assignments on one genomic axis."""
    bounds = {}
    if refine_dir is not None and (refine_dir / "refine_summary.tsv").is_file():
        bounds = {(r["sample"], r["chrom"]): (int(r["start0"]), int(r["end0"]))
                  for r in read_tsv(refine_dir / "refine_summary.tsv")}
    panels = {}
    for key, (c0, c1) in core_extents.items():
        start, end = bounds.get(key, (0, math.inf))
        w0, w1 = _signal_aware_window(signal_tracks, key, start, end, c0, c1)
        bins = _signal_bins(signal_tracks, key, w0, w1)
        if bins:
            if key not in bounds:
                w0, w1 = min(c0, bins[0][0]), max(c1, max(b for _, b, _ in bins))
            panels[key] = w0, w1, bins
    cmap, handles = _build_subfamily_colormap(cores, cluster_labels)
    for stem, page, rows, cols in _locus_pages(panels, "fig6c_signal_track_overview", only_stem):
        with plt.rc_context(_PUB_RC):
            legend_height = 0.20 * math.ceil(len(handles) / 3)
            height = 2.02 * rows + 0.20 + legend_height
            fig = plt.figure(figsize=(7.4 if cols == 1 else 9.6, height))
            grid = fig.add_gridspec(rows, cols, left=0.10, right=0.97, top=1 - 0.3 / height,
                                    bottom=(0.50 + legend_height) / height, hspace=0.48, wspace=0.30)
            for i, key in enumerate(page):
                w0, w1, bins = panels[key]
                cell = grid[i].subgridspec(2, 1, height_ratios=(3, 1.25), hspace=0.04)
                ax = fig.add_subplot(cell[0])
                strip = fig.add_subplot(cell[1], sharex=ax)
                ax.set_xlim(w0 / 1e6, w1 / 1e6)
                ax.set_title(f"{chr(65 + i)}   {key[0]} / {key[1]}", loc="left", pad=5)
                _plot_experimental_signal(ax, bins, signal_label, core_extents[key])
                ax.tick_params(axis="x", labelbottom=False, bottom=False)
                strip.axhline(0.5, color="#CBD5E1", lw=0.6, zorder=0)
                _core_barcode(strip, cores[key], core_extents[key], cmap)
                left, right = (v / 1e6 for v in core_extents[key])
                strip.plot([left, left, right, right], [0.06, -0.16, -0.16, 0.06], lw=0.75, color="#334155")
                strip.text((left + right) / 2, -0.25, "CentAtom core", ha="center", va="top",
                           fontsize=6.8, color="#334155")
                strip.set_ylim(-1.05, 1.0)
                strip.spines["bottom"].set_visible(True)
                strip.xaxis.set_major_locator(plt.MaxNLocator(nbins=6))
                strip.set_xlabel("Genomic position (Mb)", labelpad=1.5)
            if handles:
                fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=6.8,
                           handlelength=1.0, columnspacing=1.2)
            _save_pub(fig, output / stem, formats)


def _set_lag_ticks(ax, length_mb):
    # A 45-degree rotation maps genomic separation to half its value on the y axis.
    lags = plt.MaxNLocator(nbins=3, steps=[1, 2, 2.5, 3, 4, 5, 6, 8, 10]).tick_values(0, length_mb)
    lags = lags[lags <= length_mb * 1.04]
    ax.set_yticks(lags / 2, [f"{lag:g}" for lag in lags])
    ax.set_ylabel("Lag (Mb)")


def render_locus_portraits_if_sequences_present(
    cores: dict,
    core_extents: dict,
    cluster_labels: dict,
    atomize_dir: Path,
    refine_dir: Path | None,
    truth_intervals: dict,
    output: Path,
    max_portraits: int = 12,
    threads: int = 1,
    sequence_cache=None,
    *, locus_key=None, formats=None, signal_tracks=None, signal_label="ChIP/input",
) -> None:
    locus_meta = _collect_locus_meta(atomize_dir, refine_dir, core_extents)
    if not locus_meta:
        return

    # Keep the full cohort for the colour scale even when exporting one locus.
    available = locus_meta.keys() & cores.keys()
    if locus_key is None:
        avail_keys = portrait_keys(available, max_portraits)
    else:
        avail_keys = [locus_key] if locus_key in available else []
    if not avail_keys:
        return

    # Load window profiles if present
    fine_by_key: dict[tuple[str, str], list[dict]] = defaultdict(list)
    coarse_by_key: dict[tuple[str, str], list[dict]] = defaultdict(list)
    if refine_dir is not None:
        if (refine_dir / "window_profiles.tsv.gz").is_file():
            for row in read_tsv(refine_dir / "window_profiles.tsv.gz"):
                fine_by_key[(row["sample"], row["chrom"])].append(row)
        if (refine_dir / "coarse_window_profiles.tsv.gz").is_file():
            for row in read_tsv(refine_dir / "coarse_window_profiles.tsv.gz"):
                coarse_by_key[(row["sample"], row["chrom"])].append(row)

    sources = []
    for key in avail_keys:
        m = locus_meta[key]
        s0, s1 = m["seq_start0"], m["seq_end0"]
        c0, c1 = m["core_start0"], m["core_end0"]
        w0, w1 = _signal_aware_window(signal_tracks, key, s0, s1, c0, c1)
        if w1 - w0 < 5_000:
            continue
        sources.append(SequenceSource(key[0], key[1], m["fasta_path"], m["record"], w0, w1))

    if not sources:
        return

    portraits_dir = output / "locus_portraits"
    cmap, _ = _build_subfamily_colormap(cores, cluster_labels)

    def jobs():
        for src, win_seq in load_sequences(sources, sequence_cache):
            key = src.sample, src.chrom
            yield (src, win_seq, core_extents[key], cores[key], locus_meta[key]["mode"],
                   fine_by_key[key], coarse_by_key[key], _signal_bins(signal_tracks, key, src.start0, src.end0))

    common = (cmap, cluster_labels, truth_intervals, portraits_dir, formats or _OUTPUT_FORMATS,
              locus_key is None, signal_label)
    # Single-file PyInstaller Windows engines unpack _MEIPASS per spawned process;
    # keep frozen portable builds in-process to avoid multi-worker extraction overhead.
    if threads == 1 or len(sources) < 4 or getattr(sys, "frozen", False):
        _render_portraits(jobs(), *common)
    else:
        # Keep each worker's Matplotlib state private. Send only one cropped
        # window and its own tracks per job, never the full sequence cache.
        with ProcessPoolExecutor(max_workers=min(threads, 3), mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = [pool.submit(_render_portraits, [job], *common) for job in jobs()]
            for future in futures:
                future.result()


def _triangle_cells(edges, similarity, vmin):
    i, j = np.triu_indices(len(similarity))
    values = similarity[i, j].astype(float)
    keep = values > vmin * 0.6
    i, j = i[keep], j[keep]
    left = edges[i[:, None] + [0, 0, 1, 1]]
    right = edges[j[:, None] + [0, 1, 1, 0]]
    vertices = np.stack((0.5 * (left + right), np.maximum(0., 0.5 * (right - left))), axis=-1)
    return vertices, values[keep]


def _render_portraits(records, cmap, cluster_labels, truth_intervals, portraits_dir, formats,
                      rasterize_dense, signal_label):
    # Batch CLI plots retain their compact dense layers. Individual Studio
    # exports keep every triangle cell, colour-bar patch and scatter point editable.
    for src, win_seq, (c0, c1), atoms, mode_str, fine_rows, coarse_rows, bins in records:
        w0, w1 = src.start0, src.end0
        seq_len = len(win_seq)
        if seq_len < 5_000:
            continue

        # Adaptive window size (~200-320 windows across [w0, w1], matching Fig. 1D crisp diagonal texture)
        if seq_len >= 12_000_000:
            win_bp = 50_000
        elif seq_len >= 4_000_000:
            win_bp = 20_000
        elif seq_len >= 1_200_000:
            win_bp = 10_000
        else:
            win_bp = max(1_000, int(round(seq_len / 200 / 1000.0)) * 1000)

        starts = np.arange(0, seq_len, win_bp)
        ends = np.minimum(starts + win_bp, seq_len)
        n_win = len(starts)
        if n_win < 12:
            continue

        sample_rate = 16 if seq_len <= 20_000_000 else 32
        mat_tfidf = tfidf_matrix((win_seq[a:b] for a, b in zip(starts, ends)), sample_rate=sample_rate)
        S = (mat_tfidf @ mat_tfidf.T).toarray()
        np.fill_diagonal(S, 0.0)
        pos_vals = S[np.triu_indices(n_win, k=1)]
        if pos_vals.size == 0 or pos_vals.max() <= 0:
            continue
        vmax = max(0.04, float(np.quantile(pos_vals, 0.985)))
        vmin = float(np.quantile(pos_vals, 0.25))
        for idx in range(n_win):
            nb = []
            if idx > 0:
                nb.append(S[idx, idx - 1])
            if idx + 1 < n_win:
                nb.append(S[idx, idx + 1])
            S[idx, idx] = max(nb) if nb else 0.0

        w0_mb, w1_mb = w0 / 1e6, (w0 + seq_len) / 1e6
        c_l, c_r = c0 / 1e6, c1 / 1e6
        L_mb = seq_len / 1e6
        edges_mb = w0_mb + np.r_[starts, seq_len] / 1e6

        polys, vals = _triangle_cells(edges_mb, S, vmin)
        loc_cls_bp = Counter()
        for _, _, bp, _, cls, _ in atoms:
            loc_cls_bp[cls] += bp

        with plt.rc_context(_PUB_RC):
            rasterized = rasterize_dense and not bins
            fig = plt.figure(figsize=(7.4, 6.2 if bins else 5.4))
            ratios = [2.00, 0.72, 0.78, 0.34, 0.92] if bins else [2.05, 0.78, 0.34, 0.96]
            loc_gs = gridspec.GridSpec(
                len(ratios), 1, figure=fig, height_ratios=ratios,
                hspace=0.40 if bins else 0.34,
                left=0.10, right=0.97, top=0.95, bottom=0.12,
            )

            # Panel A (exact Manuscript Fig. 1D: 45-degree rotated isosceles right triangle)
            ax_tri = fig.add_subplot(loc_gs[0])
            norm_s = Normalize(vmin=vmin, vmax=vmax, clip=True)
            pc = PolyCollection(
                polys, array=vals, cmap=_SIM_CMAP, norm=norm_s,
                edgecolors="none", antialiased=False, rasterized=rasterized,
            )
            ax_tri.add_collection(pc)
            ax_tri.plot([w0_mb, 0.5 * (w0_mb + w1_mb), w1_mb], [0.0, 0.5 * L_mb, 0.0], color="#334155", lw=0.55)
            ax_tri.plot([w0_mb, w1_mb], [0.0, 0.0], color="#64748B", lw=0.45, ls=":")
            tick_h = max(0.02, 0.055 * (0.5 * L_mb))
            for bx in (c_l, c_r):
                ax_tri.plot([bx, bx], [0.0, tick_h], color="#0F172A", lw=0.75, ls="--")
            ax_tri.set_xlim(w0_mb, w1_mb)
            ax_tri.set_ylim(0.0, 0.5 * L_mb * 1.04)
            _set_lag_ticks(ax_tri, L_mb)
            ax_tri.set_xticks([])
            for sp in ("top", "right", "bottom"):
                ax_tri.spines[sp].set_visible(False)

            win_kb = max(1, int(round(win_bp / 1000.0)))
            title = f"{src.sample} {src.chrom} ({win_kb} kb k-mer self-similarity)"
            if bins:
                ax_tri.set_title(title, loc="left", pad=5, color="#0F172A")
            else:
                ax_tri.text(0.01, 0.95, f"CentAtom single-locus output: {title}", transform=ax_tri.transAxes,
                            fontsize=8.0, fontweight="bold", color="#0F172A", va="top")
            _panel_badge(ax_tri, "A", x=-0.09, y=0.94)

            cax = ax_tri.inset_axes([0.75, 0.76, 0.21, 0.085])
            cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
            if not rasterized:
                cb.solids.set_rasterized(False)
            cb.outline.set_linewidth(0.5)
            cb.ax.tick_params(labelsize=6.6, length=2.0, width=0.5)
            cb.set_ticks([round(vmin, 2), round(0.5 * (vmin + vmax), 2), round(vmax, 2)])
            cb.set_label("Cosine similarity", fontsize=6.8, labelpad=1.5)

            # Panel B (exact Manuscript Fig. 1E: Window score + 3-segment changepoint step fit)
            ax_sig = fig.add_subplot(loc_gs[1])
            f_rows = [r for r in fine_rows if int(r["end0"]) >= w0 and int(r["start0"]) <= w1]
            c_rows = [r for r in coarse_rows if int(r["end0"]) >= w0 and int(r["start0"]) <= w1]
            if f_rows and c_rows:
                flo = min(int(r["start0"]) for r in f_rows)
                fhi = max(int(r["end0"]) for r in f_rows)
                p_rows = [r for r in c_rows if int(r["end0"]) < flo] + f_rows + [r for r in c_rows if int(r["start0"]) > fhi]
            else:
                p_rows = f_rows or c_rows

            if p_rows:
                px = np.array([0.5 * (int(r["start0"]) + int(r["end0"])) / 1e6 for r in p_rows])
                praw = np.array([float(r.get("active_score") or r.get("score") or r.get("redundancy") or np.nan)
                                 for r in p_rows])
                pfit = np.array([float(r.get("segment_mean") or r.get("smoothed_score") or np.nan) for r in p_rows])
                ax_sig.plot(px, praw, color="#8C96A0", lw=0.55, zorder=2)
                if bins and f_rows and f_rows[0].get("segment_mean"):
                    edges = [int(r["start0"]) / 1e6 for r in f_rows] + [int(f_rows[-1]["end0"]) / 1e6]
                    ax_sig.stairs([float(r["segment_mean"]) for r in f_rows], edges, baseline=None,
                                  color="#0F172A", lw=1.05, zorder=3)
                elif np.isfinite(pfit).any():
                    ax_sig.plot(px, pfit, color="#0F172A", lw=1.05, zorder=3)
                levels = np.r_[praw, pfit]
                ymin, ymax = (np.nanmin(levels), np.nanmax(levels)) if np.isfinite(levels).any() else (0, 1)
            else:
                ymin, ymax = 0.0, 1.0
            yr = max(ymax - ymin, 1e-3)
            ax_sig.axvline(c_l, color="#0F172A", lw=0.75, ls="--", zorder=4)
            ax_sig.axvline(c_r, color="#0F172A", lw=0.75, ls="--", zorder=4)

            t_spans = _reference_spans(truth_intervals, (src.sample, src.chrom))
            if t_spans:
                y_bar = ymax + 0.14 * yr
                for ts0, te0 in t_spans:
                    ax_sig.plot([ts0 / 1e6, te0 / 1e6], [y_bar, y_bar], color="#8C510A", lw=2.2, solid_capstyle="butt")
                ax_sig.set_ylim(ymin - 0.08 * yr, ymax + 0.34 * yr)
            else:
                ax_sig.set_ylim(ymin - 0.08 * yr, ymax + 0.16 * yr)

            ax_sig.set_xlim(w0_mb, w1_mb)
            ax_sig.xaxis.set_major_locator(plt.MaxNLocator(nbins=6))
            ax_sig.set_ylabel("Score" if bins or mode_str != "satellite" else "Redundancy")
            _despine(ax_sig)
            _panel_badge(ax_sig, "B", x=-0.09, y=0.98)

            zoom_from = ax_sig
            if bins:
                ax_sig.tick_params(axis="x", labelbottom=False)
                zoom_from = fig.add_subplot(loc_gs[2], sharex=ax_sig)
                _plot_experimental_signal(zoom_from, bins, signal_label, (c0, c1))
                _panel_badge(zoom_from, "C", x=-0.09, y=0.98)
                # Draw tick labels above the zoom lines, which can cross several ticks for a displaced peak.
                zoom_from.set_zorder(3)
                for tick in zoom_from.get_xticklabels():
                    tick.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.3))
            zoom_from.set_xlabel("Candidate region coordinate (Mb)", fontsize=7.4, labelpad=1.2)

            ax_atom = fig.add_subplot(loc_gs[-2])
            _core_barcode(ax_atom, atoms, (c0, c1), cmap)
            ax_atom.set_xlim(c_l, c_r)
            ax_atom.set_ylim(0.0, 1.0)
            ax_atom.set_xticks([])
            _panel_badge(ax_atom, "D" if bins else "C", x=-0.09, y=0.90)

            inv = fig.transFigure.inverted()
            for xb in (c_l, c_r):
                pt1 = inv.transform(zoom_from.transData.transform((xb, zoom_from.get_ylim()[0])))
                pt2 = inv.transform(ax_atom.transData.transform((xb, 0.90)))
                fig.lines.append(Line2D([pt1[0], pt2[0]], [pt1[1], pt2[1]], transform=fig.transFigure, color="#64748B", lw=0.55, ls=":"))

            # Atom dJC scatter and bp-weighted running median and IQR
            ax_djc = fig.add_subplot(loc_gs[-1])
            if atoms:
                mids = np.array([0.5 * (a[0] + a[1]) / 1e6 for a in atoms])
                djcs = np.array([a[3] for a in atoms])
                bps = np.array([max(1.0, float(a[2])) for a in atoms])
                cols = [_atom_color(a[4], a[5], cmap) for a in atoms]
                sizes = np.clip(bps / 900.0, 1.8, 15.0)
                ax_djc.scatter(mids, djcs, s=sizes, c=cols, alpha=0.45, edgecolors="none", rasterized=rasterized, zorder=2)

                c_span_mb = max(1e-4, c_r - c_l)
                grid_x = np.linspace(c_l + 0.02 * c_span_mb, c_r - 0.02 * c_span_mb, 60)
                half_w = max(0.015, 0.045 * c_span_mb)
                med_y, q25_y, q75_y = [], [], []
                for gx in grid_x:
                    msk = np.abs(mids - gx) <= half_w
                    if msk.sum() < 4:
                        msk = np.abs(mids - gx) <= 2.0 * half_w
                    if msk.any():
                        v, w = djcs[msk], bps[msk]
                        ord_idx = np.argsort(v)
                        v, w = v[ord_idx], w[ord_idx]
                        cw = np.cumsum(w) / np.sum(w)
                        med_y.append(float(v[min(len(v) - 1, np.searchsorted(cw, 0.50))]))
                        q25_y.append(float(v[min(len(v) - 1, np.searchsorted(cw, 0.25))]))
                        q75_y.append(float(v[min(len(v) - 1, np.searchsorted(cw, 0.75))]))
                    else:
                        med_y.append(np.nan)
                        q25_y.append(np.nan)
                        q75_y.append(np.nan)
                ax_djc.fill_between(grid_x, q25_y, q75_y, color="#0F172A", alpha=0.12, edgecolor="none", zorder=3)
                ax_djc.plot(grid_x, med_y, color="#0F172A", lw=1.2, zorder=4)
                y_ceil = max(0.06, float(djcs.max()) * 1.06,
                             float(np.nanmax(q75_y) * 1.25) if np.isfinite(q75_y).any() else 0.12)
            else:
                y_ceil = 0.12

            ax_djc.axhline(0.03, color="#64748B", lw=0.55, ls="--", zorder=1)
            ax_djc.set_xlim(c_l, c_r)
            ax_djc.xaxis.set_major_locator(plt.MaxNLocator(nbins=6))
            ax_djc.set_ylim(0.0, y_ceil)
            ax_djc.yaxis.set_major_locator(plt.MaxNLocator(nbins=4))
            ax_djc.set_ylabel("Divergence (dJC)" if bins else "Divergence")
            ax_djc.set_xlabel("Refined centromere coordinate (Mb)")
            _despine(ax_djc)
            _panel_badge(ax_djc, "E" if bins else "D", x=-0.09, y=0.98)

            # Locus legend
            top_local = [c for c, _ in loc_cls_bp.most_common(4)]
            leg_items = [
                patches.Patch(
                    facecolor=_atom_color(c, next(a[5] for a in atoms if a[4] == c), cmap),
                    label=cluster_labels.get(c, c),
                )
                for c in top_local
            ]
            if leg_items:
                fig.legend(
                    handles=leg_items, loc="lower center", bbox_to_anchor=(0.53, 0.01),
                    ncol=min(4, len(leg_items)), frameon=False, fontsize=6.8,
                    handlelength=1.0, columnspacing=1.2,
                )

            safe_name = f"portrait_{src.sample}_{src.chrom}".replace("/", "_")
            _save_pub(fig, portraits_dir / safe_name, formats)


# ==============================================================================
# 4. Manuscript Fig. 4A-C / Fig. 5A-C: Pan-Centromere Tree, Synteny & dJC Spectra
#    (STRICTLY multi-sample homologous chromosomes with accessible FASTAs!)
# ==============================================================================
# Physical spectra share 20 intervals of width 0.005 and a separate >=0.10 bin.
DJC_UPPER_EDGES = tuple(i / 200 for i in range(1, 21))


def divergence_stacks(records, n_layers):
    """Sum integer bp before unit conversion, including the rightmost overflow stack."""
    stacks = np.zeros((n_layers, len(DJC_UPPER_EDGES) + 1), dtype=np.int64)
    for bp, div, layer in records:
        stacks[layer, bisect_right(DJC_UPPER_EDGES, div)] += bp
    return stacks


def render_pangenome_synteny_if_applicable(
    cores: dict,
    core_extents: dict,
    cluster_labels: dict,
    atomize_dir: Path,
    compare_dir: Path,
    refine_dir: Path | None,
    output: Path,
    sequence_cache=None,
    *, only_chrom=None, formats=None,
) -> None:
    samples_set = {s for s, _ in cores}
    if len(samples_set) < 2:
        return
    npz_path = compare_dir / "distance_matrices.npz"
    if not npz_path.is_file():
        return
    locus_meta = _collect_locus_meta(atomize_dir, refine_dir, core_extents)
    if not locus_meta:
        return

    by_chrom: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for key in cores:
        if (only_chrom is None or key[1] == only_chrom) and key in locus_meta and cores[key]:
            by_chrom[key[1]].append(key)

    eligible_chroms = [ch for ch, ks in sorted(by_chrom.items()) if len({s for s, _ in ks}) >= 2]
    if not eligible_chroms:
        return

    with np.load(npz_path, allow_pickle=False) as dist_npz:
        npz_ids = list(dist_npz["core_ids"])
        mat_full = (
            dist_npz["within_cluster_tv_partial_abs"]
            if "within_cluster_tv_partial_abs" in dist_npz
            else dist_npz["div_hist_abs_l1"]
        )
        dist_lbl = "Flow dist." if "within_cluster_tv_partial_abs" in dist_npz else "L1 dist. (Mb)"

    id_to_idx = {cid: idx for idx, cid in enumerate(npz_ids)}
    cmap, _ = _build_subfamily_colormap(cores, cluster_labels)
    syn_dir = output / "pangenome_synteny"

    # Load all needed core sequences in a single streaming pass
    needed_sources = []
    for ch in eligible_chroms:
        for key in by_chrom[ch]:
            m = locus_meta[key]
            c0, c1 = core_extents[key]
            if c1 > c0:
                needed_sources.append(SequenceSource(key[0], key[1], m["fasta_path"], m["record"], c0, c1))
    seq_by_key: dict[tuple[str, str], bytes] = {}
    for src, core_seq in load_sequences(needed_sources, sequence_cache):
        seq_by_key[(src.sample, src.chrom)] = core_seq

    for chrom in eligible_chroms:
        c_keys = [k for k in by_chrom[chrom] if k in seq_by_key]
        if len(c_keys) < 2:
            continue

        # Build pairwise distance submatrix for this homologous chromosome
        idxs = []
        valid_keys = []
        for s, ch in c_keys:
            cid = f"{s}/{ch}" if f"{s}/{ch}" in id_to_idx else (s if s in id_to_idx else "")
            if cid:
                idxs.append(id_to_idx[cid])
                valid_keys.append((s, ch))
        if len(valid_keys) < 2:
            continue

        D_sub = np.array(mat_full[np.ix_(idxs, idxs)], dtype=np.float64)
        np.fill_diagonal(D_sub, 0.0)
        D_sub = 0.5 * (D_sub + D_sub.T)

        n_acc = len(valid_keys)
        with plt.rc_context(_PUB_RC):
            fig_h = max(3.2, 0.44 * n_acc + 1.25)
            fig = plt.figure(figsize=(8.2, fig_h))
            gs = gridspec.GridSpec(
                1, 3, figure=fig,
                width_ratios=[1.05, 3.65, 1.35],
                wspace=0.08,
                left=0.05, right=0.98, top=0.86, bottom=0.14,
            )
            ax_tree = fig.add_subplot(gs[0])
            ax_syn = fig.add_subplot(gs[1])
            ax_mb = fig.add_subplot(gs[2])

            Z = linkage(squareform(D_sub, checks=False), method="average")
            dend = dendrogram(
                Z, orientation="left", no_labels=True, ax=ax_tree,
                link_color_func=lambda _: "#334155",
            )
            leaf_order = [valid_keys[i] for i in dend["leaves"]]
            y_leaves = np.arange(n_acc) * 10.0 + 5.0
            ax_tree.set_ylim(0.0, n_acc * 10.0 + 3.0)
            ax_tree.set_yticks([])
            for sp in ("top", "right", "left"):
                ax_tree.spines[sp].set_visible(False)
            ax_tree.set_xlabel(dist_lbl, fontsize=7.0)
            _panel_badge(ax_tree, "A", x=-0.12, y=1.02)

            max_len_bp = max(core_extents[k][1] - core_extents[k][0] for k in leaf_order)
            use_kb = max_len_bp < 800_000
            unit_div = 1e3 if use_kb else 1e6
            unit_lbl = "kb" if use_kb else "Mb"
            max_len_u = max_len_bp / unit_div
            half_span = max(0.05, math.ceil(max_len_u * 0.55 * 10.0) / 10.0)
            track_h = 3.0

            # Adaptive tile size (~25-45 tiles across max_len_bp) for reciprocal-best TF-IDF synteny
            tile_bp = max(5_000, min(250_000, int(round(max_len_bp / 36 / 5000.0)) * 5000))
            all_tiles, row_slices, row_coords = [], [], []
            for key in leaf_order:
                seq_b = seq_by_key[key]
                L_u = len(seq_b) / unit_div
                x_off = -0.5 * L_u
                t_starts = np.arange(0, len(seq_b), tile_bp)
                t_ends = np.minimum(t_starts + tile_bp, len(seq_b))
                i0 = len(all_tiles)
                for a, b in zip(t_starts, t_ends):
                    all_tiles.append(seq_b[a:b])
                row_slices.append((i0, len(all_tiles)))
                row_coords.append([(x_off + a / unit_div, x_off + b / unit_div) for a, b in zip(t_starts, t_ends)])

            sample_rate = 8 if tile_bp <= 25_000 else (16 if tile_bp <= 100_000 else 32)
            M_tiles = tfidf_matrix(all_tiles, sample_rate=sample_rate)

            # Top clusters on this chromosome for Panel C stacked dJC spectra
            chr_cls_bp = Counter()
            chr_cls_ch = {}
            for key in leaf_order:
                for _, _, bp, _, cls, chn in cores[key]:
                    chr_cls_bp[cls] += bp
                    chr_cls_ch[cls] = chn
            top_cls = [c for c, _ in chr_cls_bp.most_common(4)]

            slots = {cls: i for i, cls in enumerate(top_cls)}
            row_stacks = {
                key: divergence_stacks(((bp, div, slots.get(cls, -1)) for _, _, bp, div, cls, _ in cores[key]),
                                       len(top_cls) + 1) / unit_div
                for key in leaf_order
            }
            global_max_bin = max(1e-4, max(st.sum(axis=0).max() for st in row_stacks.values()))
            overflow = any(st[:, -1].any() for st in row_stacks.values())
            d_edges = np.linspace(0.0, 0.10, 21)
            if overflow:
                d_edges = np.r_[d_edges, 0.105]
            bin_centers = 0.5 * (d_edges[:-1] + d_edges[1:])
            bin_w = 0.0044

            for idx, key in enumerate(leaf_order):
                yc = y_leaves[idx]
                c0, c1 = core_extents[key]
                L_u = (c1 - c0) / unit_div
                x_off = -0.5 * L_u
                ax_syn.text(-half_span - 0.04 * half_span, yc, key[0], ha="right", va="center", fontsize=6.9, color="#0F172A")
                ax_syn.add_patch(patches.Rectangle((x_off, yc - track_h / 2), L_u, track_h, facecolor=_UNASSIGNED_BG, edgecolor="none", zorder=2))
                for s0, e0, _, _, cls, chn in cores[key]:
                    a0, a1 = max(c0, s0), min(c1, e0)
                    if a1 > a0:
                        ax_syn.add_patch(patches.Rectangle(
                            (x_off + (a0 - c0) / unit_div, yc - track_h / 2),
                            (a1 - a0) / unit_div,
                            track_h,
                            facecolor=_atom_color(cls, chn, cmap),
                            edgecolor="none",
                            zorder=3,
                        ))
                ax_syn.add_patch(patches.Rectangle((x_off, yc - track_h / 2), L_u, track_h, facecolor="none", edgecolor="#0F172A", lw=0.45, zorder=4))

                # Panel C: Unnormalized physical Mb/kb stacked dJC bars
                scale_h = 6.6 / global_max_bin
                y_base = yc - track_h / 2
                cum_h = np.zeros(len(bin_centers))
                stack_cols = [_atom_color(c, chr_cls_ch[c], cmap) for c in top_cls] + [_OTHER_REP_COL]
                for st_arr, scol in zip(row_stacks[key], stack_cols):
                    h_sc = st_arr[:len(bin_centers)] * scale_h
                    ax_mb.bar(bin_centers, h_sc, width=bin_w, bottom=y_base + cum_h, color=scol, edgecolor="none", zorder=2)
                    cum_h += h_sc
                ax_mb.plot([0.0, d_edges[-1]], [y_base, y_base], color="#CBD5E1", lw=0.35, zorder=1)
                tot_u = sum(a[2] for a in cores[key]) / unit_div
                tot_txt = f"{int(round(tot_u))} kb" if use_kb else f"{tot_u:.2f} Mb"
                ax_mb.text(0.096 if overflow else d_edges[-1] - 0.002, y_base + 5.8, tot_txt,
                           ha="right", va="top", fontsize=6.1, color="#1E293B",
                           bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.78))

            # Reciprocal-best TF-IDF synteny & inversion Bézier ribbons between adjacent rows
            if M_tiles.nnz > 0:
                for r in range(n_acc - 1):
                    y0_top = y_leaves[r] + track_h / 2
                    y1_bot = y_leaves[r + 1] - track_h / 2
                    a0, b0 = row_slices[r]
                    a1, b1 = row_slices[r + 1]
                    if b0 <= a0 or b1 <= a1:
                        continue
                    sim = (M_tiles[a0:b0] @ M_tiles[a1:b1].T).toarray()
                    coords0, coords1 = row_coords[r], row_coords[r + 1]
                    best_j = np.argmax(sim, axis=1)
                    best_i = np.argmax(sim, axis=0)
                    pairs = [
                        (i, int(best_j[i]))
                        for i in range(sim.shape[0])
                        if best_i[int(best_j[i])] == i and sim[i, int(best_j[i])] >= 0.18
                    ]
                    runs = []
                    for i, j in pairs:
                        if runs and i == runs[-1][1] + 1 and abs(j - runs[-1][3]) == 1:
                            direction = j - runs[-1][3]
                            if runs[-1][4] in (0, direction):
                                runs[-1] = (runs[-1][0], i, runs[-1][2], j, direction)
                                continue
                        runs.append((i, i, j, j, 0))
                    for i_s, i_e, j_s, j_e, direction in runs:
                        xl0, _ = coords0[i_s]
                        _, xr0 = coords0[i_e]
                        if direction < 0:
                            _, xl1 = coords1[j_s]
                            xr1, _ = coords1[j_e]
                            rib_col, rib_alpha = "#C86D51", 0.30
                        else:
                            xl1, _ = coords1[min(j_s, j_e)]
                            _, xr1 = coords1[max(j_s, j_e)]
                            rib_col, rib_alpha = "#7F8C9A", 0.22
                        ax_syn.add_patch(_bezier_band(xl0, xr0, y0_top, xl1, xr1, y1_bot, rib_col, alpha=rib_alpha))

            ax_syn.set_xlim(-half_span * 1.42, half_span * 1.06)
            ax_syn.set_ylim(0.0, n_acc * 10.0 + 3.0)
            ax_syn.xaxis.set_major_locator(plt.MaxNLocator(nbins=5))
            ax_syn.set_xlabel(f"Midpoint-aligned {chrom} centromere coordinate ({unit_lbl})", fontsize=7.3)
            ax_syn.set_yticks([])
            for sp in ("top", "right", "left"):
                ax_syn.spines[sp].set_visible(False)
            _panel_badge(ax_syn, "B", x=0.14, y=1.02)

            leg_syn = [
                patches.Patch(facecolor=_atom_color(c, chr_cls_ch[c], cmap), label=cluster_labels.get(c, c))
                for c in top_cls
            ]
            leg_syn.append(patches.Patch(facecolor="#7F8C9A", alpha=0.45, label="Collinear block"))
            leg_syn.append(patches.Patch(facecolor="#C86D51", alpha=0.55, label="Inverted block"))
            ax_syn.legend(
                handles=leg_syn, loc="upper center", bbox_to_anchor=(0.54, 1.16),
                ncol=min(3, len(leg_syn)), frameon=False, fontsize=6.4,
                handlelength=0.95, columnspacing=0.9,
            )

            ax_mb.axvline(0.03, color="#475569", lw=0.55, ls="--", zorder=4)
            ax_mb.set_xlim(0.0, d_edges[-1] + 0.002)
            if overflow:
                ax_mb.set_xticks([0.00, 0.03, 0.06, bin_centers[-1]], ["0.00", "0.03", "0.06", "≥0.10"])
            else:
                ax_mb.set_xticks([0.00, 0.03, 0.06, 0.09])
            ax_mb.set_ylim(0.0, n_acc * 10.0 + 3.0)
            ax_mb.set_yticks([])
            ax_mb.set_xlabel(f"dJC (unnormalized {unit_lbl})", fontsize=7.0)
            for sp in ("top", "right", "left"):
                ax_mb.spines[sp].set_visible(False)
            _panel_badge(ax_mb, "C", x=0.0, y=1.02)

            safe_chr = f"synteny_{chrom}".replace("/", "_")
            _save_pub(fig, syn_dir / safe_chr, formats)
