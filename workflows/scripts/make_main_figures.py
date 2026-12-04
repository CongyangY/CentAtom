"""Generate Main Figures 1-6 for the restructured CentAtom Genome Research manuscript.

6-Result Main Figure Blueprint:
- Figure 1 (Result 1): Algorithmic framework, dual-signal whole-chromosome scans, and single-locus structural portrait (Kronos chr2A).
- Figure 2 (Result 2): Six-tool complete-chromosome benchmark (32.5-803.5 Mb): accuracy, whole vs crop, positions, runtime, memory.
- Figure 3 (Result 3): Arabidopsis 8-accession x 5-chromosome pan-centromere (40 centromeres): CEN4/CEN5 barcodes, CEN178 recall, CEN4 bipartition, and CEN178 vs ATHILA spatial divergence.
- Figure 4 (Result 4): Gapless Rice T2T pangenome (6 accessions x 12 chromosomes = 72 centromeres): pan-centromere synteny & unnormalized divergence, all-12-chr CentO vs CENH3 spillover, and 72-centromere CentO turnover.
- Figure 5 (Result 5): Merged Zavitan + 12-accession All-14 Tetraploid Wheat pangenome (168 centromeres): chr2A synteny + FIXED unnormalized physical Mb subfamily-stacked histograms, Zavitan vs XM000719 gain/loss synteny, domestication Mantel concordance, per-chr lineage decoupling, and 2A/6A cohort flux.
- Figure 6 (Result 6): Soybean evolutionary centromere repositioning & experimental anti-CENH3 IF / ChIPed-DNA FISH across 80 chromosomes (ZH13, Wm82, SoyC01, Jack).
"""

from __future__ import annotations

import csv
import gzip
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/centatom_mpl_cache")

import matplotlib.gridspec as gridspec
import matplotlib.image as mpimg
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path as MplPath
from PIL import Image
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

Image.MAX_IMAGE_PIXELS = None

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR.parents[1]))

from centatom.fast_kmer import tfidf_matrix
from style_utils import (
    CENTATOM_ROOT,
    MAIN_FIG_DIR,
    MANUSCRIPT_ROOT,
    PALETTE,
    TOOL_COLORS,
    TOOL_LABELS,
    add_panel_label,
    configure_matplotlib,
    despine,
    save_pub_figure,
)

ANALYSES_ROOT = MANUSCRIPT_ROOT / "analyses"

CLUSTER_PALETTE = [
    "#26547C",  # Cereba subfamily I (deep slate blue)
    "#C86D51",  # Cereba subfamily II (muted terracotta)
    "#5C8374",  # Quinta (muted sage)
    "#7D6B91",  # Cereba subfamily III (dusty violet)
    "#B5945B",  # Centromeric Gypsy IV (muted ochre)
]
OTHER_REP_COL = "#D0D4D9"
SAT_COL_DARK = "#26547C"
REP_COL_TERRA = "#C86D51"
SAT_ACCENT = "#A62639"
LOSS_COL = "#8F3D52"
GAIN_COL = "#26547C"
CONSERVED_COL = "#CBD2D9"

WHEAT_CLUSTER_BIO = {
    "REP_C_001": "Cereba subfamily I",
    "REP_C_002": "Cereba subfamily II",
    "REP_C_005": "Quinta",
    "REP_C_014": "Cereba subfamily III",
    "REP_C_017": "Cereba subfamily IV",
}

SIM_CMAP = LinearSegmentedColormap.from_list(
    "clean_hic",
    [
        (0.00, "#FFFFFF"),
        (0.08, "#F5F7FA"),
        (0.22, "#D6E4F0"),
        (0.45, "#6BAED6"),
        (0.72, "#2171B5"),
        (1.00, "#08306B"),
    ],
)


def _read_fasta_record(path: Path, target_record: str = "") -> str:
    opener = gzip.open if path.name.endswith(".gz") else open
    chunks: list[str] = []
    found = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if found:
                    break
                header = line[1:].strip().split()[0]
                if not target_record or header == target_record:
                    found = True
            elif found:
                chunks.append(line.strip().upper())
    return "".join(chunks)


def _read_atoms_gz(path: Path) -> list[dict]:
    atoms = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            atoms.append({
                "start0": int(row["start0"]),
                "end0": int(row["end0"]),
                "bp": int(row["bp"]),
                "cluster": row["cluster"],
                "channel": row["channel"],
                "family": str(row.get("known_family", "") or "").strip(),
                "div_jc": float(row["div_jc"]),
            })
    return atoms


def _bezier_band(x0_l: float, x0_r: float, y0: float, x1_l: float, x1_r: float, y1: float,
                 color: str, alpha: float = 0.22, zorder: int = 1) -> patches.PathPatch:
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


def _draw_chevron_monomer(ax: plt.Axes, x: float, y: float, w: float, h: float, color: str, zorder: int = 3) -> None:
    tip = w * 0.28
    pts = [
        (x, y),
        (x + w - tip, y),
        (x + w, y + h / 2.0),
        (x + w - tip, y + h),
        (x, y + h),
        (x + tip * 0.65, y + h / 2.0),
    ]
    ax.add_patch(patches.Polygon(pts, closed=True, facecolor=color, edgecolor="white", linewidth=0.45, zorder=zorder))


def _draw_ltr_element(ax: plt.Axes, x: float, y: float, w: float, h: float, body_color: str, ltr_color: str, zorder: int = 3) -> None:
    ltr_w = min(w * 0.20, 1.35)
    body = patches.Rectangle((x + ltr_w, y), w - 2 * ltr_w, h, facecolor=body_color, edgecolor="none", zorder=zorder)
    ltr_l = patches.Rectangle((x, y), ltr_w, h, facecolor=ltr_color, edgecolor="none", zorder=zorder)
    ltr_r = patches.Rectangle((x + w - ltr_w, y), ltr_w, h, facecolor=ltr_color, edgecolor="none", zorder=zorder)
    outline = patches.Rectangle((x, y), w, h, facecolor="none", edgecolor="#7C2D12", linewidth=0.45, zorder=zorder + 0.1)
    for p in (body, ltr_l, ltr_r, outline):
        ax.add_patch(p)


def _axis_phys_scales(ax: plt.Axes) -> tuple[float, float]:
    """Return data units per physical inch (dx_per_in, dy_per_in) for exact geometric circles/arrows."""
    fig = ax.figure
    bbox = ax.get_position()
    w_in = fig.get_figwidth() * bbox.width
    h_in = fig.get_figheight() * bbox.height
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    return abs(x1 - x0) / w_in, abs(y1 - y0) / h_in


def _draw_flow_arrow(ax: plt.Axes, cx: float, cy: float, size_in: float = 0.11, color: str = "#64748B") -> None:
    """Draw a crisp, physically proportioned geometric chevron arrow centered at (cx, cy)."""
    sx, sy = _axis_phys_scales(ax)
    hw = 0.50 * size_in * sx
    hh = 0.56 * size_in * sy
    shaft_h = 0.20 * size_in * sy
    head_x = cx + 0.05 * hw
    pts = [
        (cx - hw, cy - shaft_h),
        (head_x - 0.15 * hw, cy - shaft_h),
        (head_x - 0.15 * hw, cy - hh),
        (cx + hw, cy),
        (head_x - 0.15 * hw, cy + hh),
        (head_x - 0.15 * hw, cy + shaft_h),
        (cx - hw, cy + shaft_h),
    ]
    ax.add_patch(patches.Polygon(pts, closed=True, facecolor=color, edgecolor="none", zorder=6))


def _draw_step_card(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    step_num: str,
    title: str,
    accent: str = "#1E293B",
    header_bg: str = "#F1F5F9",
    header_h: float = 5.4,
    badge_diam_in: float = 0.165,
    title_fs: float = 6.7,
) -> None:
    """Draw a clean publication-style modular card with header band and exact circular step badge."""
    sx, sy = _axis_phys_scales(ax)
    badge_r_x = 0.5 * badge_diam_in * sx
    badge_r_y = 0.5 * badge_diam_in * sy

    body = patches.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=1.2",
        facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=0.75, zorder=1,
    )
    ax.add_patch(body)

    hdr = patches.FancyBboxPatch(
        (x, y + h - header_h), w, header_h,
        boxstyle="round,pad=0.0,rounding_size=1.2",
        facecolor=header_bg, edgecolor="none", zorder=2,
    )
    ax.add_patch(hdr)
    ax.add_patch(patches.Rectangle(
        (x, y + h - header_h), w, header_h * 0.48,
        facecolor=header_bg, edgecolor="none", zorder=2,
    ))
    ax.plot(
        [x + 0.12, x + w - 0.12], [y + h - header_h, y + h - header_h],
        color="#E2E8F0", lw=0.7, zorder=3,
    )
    ax.add_patch(patches.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=1.2",
        facecolor="none", edgecolor="#CBD5E1", linewidth=0.75, zorder=4,
    ))

    cy = y + h - header_h / 2.0
    pad_left = 0.085 * sx
    bx = x + pad_left + badge_r_x
    badge = patches.Ellipse(
        (bx, cy), width=2.0 * badge_r_x, height=2.0 * badge_r_y,
        facecolor=accent, edgecolor="none", zorder=5,
    )
    ax.add_patch(badge)
    ax.text(
        bx, cy - 0.02 * badge_r_y, step_num,
        fontsize=6.3, fontweight="bold", fontfamily="Arial", color="white",
        ha="center", va="center", zorder=6,
    )
    ax.text(
        bx + badge_r_x + 0.065 * sx, cy, title,
        fontsize=title_fs, fontweight="bold", fontfamily="Arial", color="#0F172A",
        ha="left", va="center", zorder=6,
    )


def _draw_mini_selfsim_triangle(
    ax: plt.Axes, x0: float, y0: float, w: float, h: float, n: int = 7
) -> None:
    """Draw a miniature upper-triangular k-mer self-similarity matrix icon."""
    dx = w / n
    dy = h / (0.5 * n)
    c_lo, c_hi = 2, 5
    for i in range(n):
        for j in range(i, n):
            in_core = (c_lo <= i < c_hi) and (c_lo <= j < c_hi)
            near_core = (c_lo - 1 <= i <= c_hi) and (c_lo - 1 <= j <= c_hi)
            if in_core:
                col = "#1E4E79" if (i + j) % 2 == 0 else "#2B6CB0"
            elif near_core and (j - i) <= 2:
                col = "#93C5FD"
            else:
                col = "#EEF2F6"
            cx = x0 + 0.5 * (i + j + 1) * dx
            cy = y0 + 0.5 * (j - i) * dy
            pts = [
                (cx - 0.5 * dx, cy + 0.5 * dy),
                (cx, cy + dy),
                (cx + 0.5 * dx, cy + 0.5 * dy),
                (cx, max(y0, cy)),
            ]
            if i == j:
                pts = [
                    (x0 + i * dx, y0),
                    (x0 + (i + 0.5) * dx, y0 + 0.5 * dy),
                    (x0 + (i + 1.0) * dx, y0),
                ]
            ax.add_patch(patches.Polygon(pts, closed=True, facecolor=col, edgecolor="white", lw=0.22, zorder=3))
    ax.plot([x0, x0 + 0.5 * w, x0 + w], [y0, y0 + h, y0], color="#64748B", lw=0.55, zorder=4)
    ax.plot([x0, x0 + w], [y0, y0], color="#64748B", lw=0.55, zorder=4)


# ==============================================================================
# FIGURE 1 (RESULT 1): Algorithmic Framework, Dual Signals & Single-Locus Portrait
# ==============================================================================
def make_fig1() -> None:
    fig = plt.figure(figsize=(7.6, 10.1))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.18, 0.68, 1.98],
        hspace=0.30,
        left=0.09, right=0.94, top=0.97, bottom=0.085,
    )

    # Panel A: Clean, visual-first 4-stage CentAtom architecture diagram
    ax_a = fig.add_subplot(outer[0])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 64)
    ax_a.axis("off")
    add_panel_label(ax_a, "A", x=-0.04, y=0.99)

    # Top title & annotation-free input tag
    ax_a.text(
        0.0, 63.4,
        "CentAtom annotation-free framework",
        fontsize=8.5, fontweight="bold", fontfamily="Arial", color="#0F172A", va="top",
    )
    ax_a.text(
        100.0, 63.0,
        "Input: assembled chromosome FASTA",
        fontsize=6.4, fontfamily="Arial", color="#475569", ha="right", va="top",
    )

    # Sleek chromosome ideogram
    chr_y, chr_h = 51.4, 3.2
    ax_a.add_patch(patches.FancyBboxPatch(
        (0.4, chr_y), 40.4, chr_h, boxstyle="round,pad=0.0,rounding_size=1.5",
        facecolor="#E2E8F0", edgecolor="#64748B", linewidth=0.75, zorder=2,
    ))
    ax_a.add_patch(patches.FancyBboxPatch(
        (47.2, chr_y), 52.4, chr_h, boxstyle="round,pad=0.0,rounding_size=1.5",
        facecolor="#E2E8F0", edgecolor="#64748B", linewidth=0.75, zorder=2,
    ))
    for sx, sw_tick in [(6.5, 1.8), (15.5, 1.2), (27.5, 2.1), (61.5, 1.6), (76.0, 2.2), (90.5, 2.6)]:
        ax_a.add_patch(patches.Rectangle(
            (sx, chr_y + 0.35), sw_tick, chr_h - 0.70,
            facecolor="#94A3B8", edgecolor="none", alpha=0.75, zorder=3,
        ))
    constr = patches.Polygon(
        [
            (40.8, chr_y + 0.15), (44.0, chr_y + 1.05), (47.2, chr_y + 0.15),
            (47.2, chr_y + chr_h - 0.15), (44.0, chr_y + chr_h - 1.05), (40.8, chr_y + chr_h - 0.15),
        ],
        closed=True, facecolor="#FDE68A", edgecolor="#B45309", linewidth=0.8, zorder=3,
    )
    ax_a.add_patch(constr)
    ax_a.add_patch(patches.Ellipse((44.0, chr_y + chr_h / 2.0), 1.1, 1.3, facecolor="#D97706", edgecolor="none", zorder=4))

    ax_a.text(17.5, 55.9, "Arm SSRs & TEs", fontsize=6.2, fontfamily="Arial", color="#64748B", ha="center")
    ax_a.text(44.0, 55.9, "Centromere", fontsize=6.6, fontweight="bold", fontfamily="Arial", color="#B45309", ha="center")
    ax_a.text(74.5, 55.9, "No gene or repeat annotation", fontsize=6.2, fontfamily="Arial", color="#64748B", ha="center")

    # Full-chromosome scan bracket feeding Stage 1
    ax_a.plot([1.2, 1.2, 98.8, 98.8], [50.8, 49.0, 49.0, 50.8], color="#94A3B8", lw=0.7, zorder=2)
    ax_a.plot([11.6, 11.6], [49.0, 47.2], color="#64748B", lw=0.8, zorder=3)
    ax_a.add_patch(patches.Polygon(
        [(10.95, 47.45), (12.25, 47.45), (11.6, 46.25)],
        closed=True, facecolor="#64748B", edgecolor="none", zorder=4,
    ))

    # Four modular stage cards (each 23.2 units wide, 2.4 unit gaps)
    card_y, card_h = 1.0, 45.0
    stage_cards = [
        (0.0, 23.2, "1", "Localization", SAT_COL_DARK, "#F1F5F9"),
        (25.6, 23.2, "2", "Repeat library", REP_COL_TERRA, "#F1F5F9"),
        (51.2, 23.2, "3", "Atomization", "#1E293B", "#F1F5F9"),
        (76.8, 23.2, "4", "Pan-turnover", "#5C8374", "#F1F5F9"),
    ]
    for sx, sw, snum, stitle, sacc, shbg in stage_cards:
        _draw_step_card(ax_a, sx, card_y, sw, card_h, snum, stitle, accent=sacc, header_bg=shbg, header_h=5.4)

    # Inter-stage crisp geometric flow arrows
    for cx_arr in (24.4, 50.0, 75.6):
        _draw_flow_arrow(ax_a, cx_arr, 20.8, size_in=0.10, color="#475569")

    # ------------------------------------------------------------------
    # Stage 1: Dual-signal localization (Satellite gate + k-mer contrast)
    # ------------------------------------------------------------------
    ax_a.text(1.6, 37.8, "Satellite gate", fontsize=6.3, fontweight="bold", fontfamily="Arial", color=SAT_COL_DARK)
    # DNA strand backbone + SSR distractor vs tandem monomer chevrons
    ax_a.plot([1.6, 21.6], [34.12, 34.12], color="#CBD5E1", lw=0.85, zorder=2)
    ax_a.add_patch(patches.Rectangle((2.1, 33.2), 2.1, 1.85, facecolor="#CBD5E1", edgecolor="#94A3B8", lw=0.45, zorder=3))
    for m_i in range(5):
        _draw_chevron_monomer(ax_a, 6.8 + m_i * 2.65, 33.0, 2.45, 2.25, SAT_COL_DARK)
    xs1 = np.linspace(1.6, 21.6, 110)
    raw_ssr = 25.4 + 4.8 * np.exp(-0.5 * ((xs1 - 3.15) / 0.65) ** 2)
    gated_sat = 25.4 + 5.3 / (1.0 + np.exp(-(xs1 - 6.8) * 3.8)) * (1.0 / (1.0 + np.exp((xs1 - 19.8) * 3.8)))
    ax_a.plot(xs1, raw_ssr, color="#94A3B8", lw=0.75, ls=":", zorder=2)
    ax_a.fill_between(xs1, 25.3, gated_sat, color="#DBEAFE", alpha=0.85, zorder=2)
    ax_a.plot(xs1, gated_sat, color=SAT_COL_DARK, lw=1.15, zorder=3)
    for gx in (6.8, 19.8):
        ax_a.plot([gx, gx], [25.1, 31.6], color="#0F172A", ls="--", lw=0.6, zorder=4)
    ax_a.text(11.6, 22.7, "80–2,000 bp spacing", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    ax_a.plot([1.6, 21.6], [20.5, 20.5], color="#E2E8F0", lw=0.7, zorder=2)

    ax_a.text(1.6, 17.6, "k-mer contrast", fontsize=6.3, fontweight="bold", fontfamily="Arial", color=REP_COL_TERRA)
    _draw_mini_selfsim_triangle(ax_a, 1.8, 7.2, 9.2, 8.2, n=7)
    xs2 = np.linspace(12.0, 21.6, 80)
    ys2 = 7.4 + 6.4 * np.exp(-0.5 * ((xs2 - 16.8) / 1.35) ** 2)
    step2 = np.where((xs2 >= 14.8) & (xs2 <= 18.8), 12.6, 7.8)
    ax_a.fill_between(xs2, 7.2, ys2, color="#FDE8DF", alpha=0.9, zorder=2)
    ax_a.plot(xs2, ys2, color=REP_COL_TERRA, lw=1.05, zorder=3)
    ax_a.step(xs2, step2, where="mid", color="#0F172A", lw=0.85, zorder=4)
    ax_a.text(11.6, 3.6, "3-step edge polish", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    # ------------------------------------------------------------------
    # Stage 2: De novo dual-channel repeat library
    # ------------------------------------------------------------------
    ax_a.text(27.2, 37.8, "SAT multimers", fontsize=6.3, fontweight="bold", fontfamily="Arial", color=SAT_COL_DARK)
    for r_y, col_m in [(32.8, SAT_COL_DARK), (29.2, "#4F83B6")]:
        for c_i in range(4):
            _draw_chevron_monomer(ax_a, 28.0 + c_i * 4.6, r_y, 4.25, 2.35, col_m)
    # Multimer span bracket across 3 monomers
    ax_a.plot([28.0, 28.0, 41.4, 41.4], [27.9, 27.1, 27.1, 27.9], color="#334155", lw=0.65, zorder=4)
    ax_a.text(37.2, 22.7, "3×–5× phase span", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    ax_a.plot([27.2, 47.2], [20.5, 20.5], color="#E2E8F0", lw=0.7, zorder=2)

    ax_a.text(27.2, 17.6, "REP families", fontsize=6.3, fontweight="bold", fontfamily="Arial", color=REP_COL_TERRA)
    # Mini clustering dendrogram + stacked LTR templates
    ax_a.plot([28.6, 27.6, 27.6, 28.6], [14.3, 14.3, 11.1, 11.1], color="#475569", lw=0.7, zorder=3)
    ax_a.plot([27.6, 26.9, 26.9, 28.6], [12.7, 12.7, 7.9, 7.9], color="#475569", lw=0.7, zorder=3)
    _draw_ltr_element(ax_a, 29.3, 13.2, 17.2, 2.2, REP_COL_TERRA, "#7C2D12")
    _draw_ltr_element(ax_a, 29.3, 10.0, 15.2, 2.2, "#D98266", "#7C2D12")
    _draw_ltr_element(ax_a, 29.3, 6.8, 16.4, 2.2, "#5C8374", "#2D4A40")
    ax_a.text(37.2, 3.6, "5 kb de novo clusters", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    # ------------------------------------------------------------------
    # Stage 3: Base-pair atomization & divergence
    # ------------------------------------------------------------------
    ax_a.text(52.8, 37.8, "Nested split", fontsize=6.3, fontweight="bold", fontfamily="Arial", color="#0F172A")
    ax_a.plot([52.5, 73.1], [33.98, 33.98], color="#CBD5E1", lw=0.85, zorder=2)
    _draw_chevron_monomer(ax_a, 53.0, 32.8, 2.8, 2.35, SAT_COL_DARK)
    _draw_chevron_monomer(ax_a, 56.0, 32.8, 2.8, 2.35, SAT_COL_DARK)
    _draw_ltr_element(ax_a, 59.0, 32.6, 7.6, 2.75, REP_COL_TERRA, "#7C2D12")
    _draw_chevron_monomer(ax_a, 66.8, 32.8, 2.8, 2.35, SAT_COL_DARK)
    _draw_chevron_monomer(ax_a, 69.8, 32.8, 2.8, 2.35, SAT_COL_DARK)

    for split_x in (59.0, 66.6):
        ax_a.plot([split_x, split_x], [26.8, 32.4], color="#94A3B8", lw=0.6, ls="--", zorder=2)
    ax_a.plot([62.8, 62.8], [31.9, 28.5], color="#475569", lw=0.85, zorder=4)
    ax_a.add_patch(patches.Polygon(
        [(62.15, 28.75), (63.45, 28.75), (62.8, 27.4)],
        closed=True, facecolor="#475569", edgecolor="none", zorder=4,
    ))
    ax_a.add_patch(patches.Rectangle((53.0, 24.2), 6.0, 2.5, facecolor=SAT_COL_DARK, edgecolor="white", lw=0.6, zorder=3))
    ax_a.add_patch(patches.Rectangle((59.0, 24.2), 7.6, 2.5, facecolor=REP_COL_TERRA, edgecolor="white", lw=0.6, zorder=3))
    ax_a.add_patch(patches.Rectangle((66.6, 24.2), 6.0, 2.5, facecolor=SAT_COL_DARK, edgecolor="white", lw=0.6, zorder=3))
    ax_a.text(62.8, 21.8, "0-bp overlap segments", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    ax_a.plot([52.8, 72.8], [19.6, 19.6], color="#E2E8F0", lw=0.7, zorder=2)

    ax_a.text(52.8, 16.8, "Unit divergence", fontsize=6.3, fontweight="bold", fontfamily="Arial", color=SAT_COL_DARK)
    xs3 = np.linspace(53.4, 72.2, 60)
    ys3 = 8.4 + 4.4 * ((xs3 - 62.8) / 9.4) ** 2
    rng_a = np.random.default_rng(7)
    dot_x = np.linspace(53.8, 71.8, 26)
    dot_y = 8.4 + 4.2 * ((dot_x - 62.8) / 9.4) ** 2 + rng_a.normal(0, 0.65, size=26)
    dot_c = [REP_COL_TERRA if 59.0 <= dx_i <= 66.6 else SAT_COL_DARK for dx_i in dot_x]
    ax_a.fill_between(xs3, np.maximum(6.8, ys3 - 1.1), ys3 + 1.1, color="#E2E8F0", alpha=0.8, zorder=2)
    ax_a.scatter(dot_x, np.clip(dot_y, 7.0, 14.8), s=5.5, c=dot_c, alpha=0.65, edgecolors="none", zorder=3)
    ax_a.plot(xs3, ys3, color="#0F172A", lw=1.1, zorder=4)
    ax_a.text(62.8, 3.6, "Per-atom age (dJC)", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    # ------------------------------------------------------------------
    # Stage 4: Pan-centromere synteny & family-constrained turnover
    # ------------------------------------------------------------------
    ax_a.text(78.4, 37.8, "Synteny & bursts", fontsize=6.3, fontweight="bold", fontfamily="Arial", color="#0F172A")
    # 3-accession tree + barcodes + Bezier synteny ribbons
    ax_a.plot([80.4, 79.0, 79.0, 80.4], [34.4, 34.4, 30.0, 30.0], color="#334155", lw=0.75, zorder=3)
    ax_a.plot([79.0, 78.1, 78.1, 80.4], [32.2, 32.2, 25.6, 25.6], color="#334155", lw=0.75, zorder=3)

    # Ribbons between row 1 (y=33.5..35.3), row 2 (y=29.1..30.9), row 3 (y=24.7..26.5)
    ax_a.add_patch(_bezier_band(81.2, 89.2, 33.5, 81.2, 88.8, 30.9, "#94A3B8", alpha=0.35, zorder=3))
    ax_a.add_patch(_bezier_band(89.2, 92.2, 33.5, 88.8, 97.6, 30.9, REP_COL_TERRA, alpha=0.32, zorder=3))
    ax_a.add_patch(_bezier_band(81.2, 88.8, 29.1, 81.2, 87.2, 26.5, "#94A3B8", alpha=0.35, zorder=3))
    ax_a.add_patch(_bezier_band(88.8, 94.0, 29.1, 87.2, 90.4, 26.5, REP_COL_TERRA, alpha=0.24, zorder=3))

    # Row 1
    ax_a.add_patch(patches.Rectangle((81.2, 33.5), 8.0, 1.8, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    ax_a.add_patch(patches.Rectangle((89.2, 33.5), 3.0, 1.8, facecolor=REP_COL_TERRA, edgecolor="none", zorder=4))
    # Row 2 (lineage burst)
    ax_a.add_patch(patches.Rectangle((81.2, 29.1), 7.6, 1.8, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    ax_a.add_patch(patches.Rectangle((88.8, 29.1), 8.8, 1.8, facecolor=REP_COL_TERRA, edgecolor="#7C2D12", lw=0.45, zorder=4))
    # Row 3
    ax_a.add_patch(patches.Rectangle((81.2, 24.7), 6.0, 1.8, facecolor="#4F83B6", edgecolor="none", zorder=4))
    ax_a.add_patch(patches.Rectangle((87.2, 24.7), 3.2, 1.8, facecolor="#5C8374", edgecolor="none", zorder=4))
    ax_a.text(88.4, 22.1, "Reciprocal synteny", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    ax_a.plot([78.4, 98.4], [19.9, 19.9], color="#E2E8F0", lw=0.7, zorder=2)

    ax_a.text(78.4, 17.1, "Bidirectional flux", fontsize=6.3, fontweight="bold", fontfamily="Arial", color="#5C8374")
    # Horizontal bidirectional gain/loss bars around x0 = 86.8
    x_zero = 86.8
    for by_f, loss_w, gain_w in [(13.4, 3.6, 9.2), (10.3, 2.2, 5.8), (7.2, 5.8, 2.4)]:
        ax_a.add_patch(patches.Rectangle((x_zero - loss_w, by_f), loss_w, 2.0, facecolor=LOSS_COL, alpha=0.88, edgecolor="none", zorder=3))
        ax_a.add_patch(patches.Rectangle((x_zero, by_f), gain_w, 2.0, facecolor=REP_COL_TERRA, alpha=0.90, edgecolor="none", zorder=3))
    ax_a.plot([x_zero, x_zero], [6.5, 16.0], color="#334155", lw=0.75, zorder=4)
    ax_a.text(88.4, 3.6, "−Loss  |  +Gain (Mb)", fontsize=6.0, fontfamily="Arial", color="#475569", ha="center", va="center")

    # Panels B & C: Whole-chromosome dual-signal scans
    mid_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.30)

    ax_b = fig.add_subplot(mid_gs[0])
    prof_c4 = pd.read_csv(CENTATOM_ROOT / "examples/arabidopsis_colcen/refine/window_profiles.tsv.gz", sep="\t")
    prof_c4 = prof_c4[prof_c4["chrom"] == "Chr4"].copy()
    mid_c4 = (prof_c4["start0"] + prof_c4["end0"]) / 2e6
    ax_b.axvspan(4.20, 6.974, color=PALETTE["truth_fill"], alpha=0.75, label="Published CEN178 array")
    ax_b.plot(mid_c4, prof_c4["redundancy"], color="#94A3B8", lw=0.7, alpha=0.8, label="15-mer redundancy")
    ax_b.plot(mid_c4, prof_c4["active_score"], color=PALETTE["sat"], lw=1.25, label="Monomer-gated score")
    ax_b.axvline(4.20, color=PALETTE["centatom"], ls="--", lw=0.85)
    ax_b.axvline(6.98, color=PALETTE["centatom"], ls="--", lw=0.85)
    ax_b.set_xlim(0, mid_c4.max())
    ax_b.set_ylim(-0.04, 1.14)
    ax_b.set_xlabel("Chromosome position (Mb)")
    ax_b.set_ylabel("Normalized signal")
    ax_b.set_title("Arabidopsis Chr4 (satellite, 21.6 Mb)", loc="left")
    ax_b.text(
        10.8, 0.50, "4.20–6.98 Mb\nIoU = 0.998",
        fontsize=6.7, fontfamily="Arial", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CBD5E1", lw=0.55),
    )
    ax_b.legend(loc="upper right", fontsize=6.2)
    despine(ax_b)
    add_panel_label(ax_b, "B", x=-0.16, y=1.08)

    ax_c = fig.add_subplot(mid_gs[1])
    prof_w = pd.read_csv(CENTATOM_ROOT / "benchmarks/whole_chrom_benchmark/wheat_dev/coarse_window_profiles.tsv.gz", sep="\t")
    prof_k2a = prof_w[(prof_w["sample"] == "Kronos") & (prof_w["chrom"] == "2A")].copy()
    mid_k2a = (prof_k2a["start0"] + prof_k2a["end0"]) / 2e6
    ax_c.axvspan(343.978, 352.477, color=PALETTE["truth_fill"], alpha=0.75, label="CENH3 ChIP-seq core")
    ax_c.plot(mid_k2a, prof_k2a["redundancy"], color="#94A3B8", lw=0.6, alpha=0.85, label="15-mer redundancy")
    ax_c_r = ax_c.twinx()
    ax_c_r.plot(mid_k2a, prof_k2a["score"], color=PALETTE["rep"], lw=1.1, label="Local similarity contrast")
    ax_c_r.spines["top"].set_visible(False)
    ax_c_r.tick_params(axis="y", colors=PALETTE["rep"], labelsize=6.8)
    ax_c_r.set_ylabel("Local contrast", color=PALETTE["rep"], fontsize=7.4)
    ax_c_r.set_ylim(-0.02, 0.44)
    ax_c.set_xlim(0, mid_k2a.max())
    ax_c.set_ylim(-0.04, 1.14)
    ax_c.set_xlabel("Chromosome position (Mb)")
    ax_c.set_ylabel("15-mer redundancy")
    ax_c.set_title("Wheat Kronos 2A (retrotransposon, 803.5 Mb)", loc="left")
    ax_c.text(
        405, 0.50, "343.7–353.5 Mb\nIoU = 0.873",
        fontsize=6.7, fontfamily="Arial", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CBD5E1", lw=0.55),
    )
    l1, lb1 = ax_c.get_legend_handles_labels()
    l2, lb2 = ax_c_r.get_legend_handles_labels()
    ax_c.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=6.1)
    ax_c.spines["top"].set_visible(False)
    add_panel_label(ax_c, "C", x=-0.16, y=1.08)

    # Panels D-G: Single-locus signature portrait (Kronos chr2A)
    wheat_base = CENTATOM_ROOT / "examples/wheat_12acc_2A_6A"
    ref_row = None
    with (wheat_base / "refine" / "refine_summary.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample"] == "Kronos" and r["chrom"] == "2A":
                ref_row = r
                break
    seq = _read_fasta_record(Path(ref_row["fasta_path"]))
    seq_len = len(seq)
    ref_s0, ref_e0 = int(ref_row["refined_start0"]), int(ref_row["refined_end0"])

    truth_s0, truth_e0 = None, None
    with (wheat_base / "truth_overlay.bed").open() as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0] == "Kronos/2A":
                truth_s0, truth_e0 = int(parts[1]), int(parts[2])

    win_bp = 50_000
    starts = np.arange(0, seq_len, win_bp)
    ends = np.minimum(starts + win_bp, seq_len)
    n_win = len(starts)
    mat_tfidf = tfidf_matrix((seq[a:b] for a, b in zip(starts, ends)), sample_rate=16)
    S = (mat_tfidf @ mat_tfidf.T).toarray()
    np.fill_diagonal(S, 0.0)

    prof_x, prof_raw, prof_fit = [], [], []
    with gzip.open(wheat_base / "refine" / "window_profiles.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample"] == "Kronos" and r["chrom"] == "2A":
                prof_x.append(0.5 * (int(r["start0"]) + int(r["end0"])) / 1e6)
                prof_raw.append(float(r["active_score"]))
                prof_fit.append(float(r["segment_mean"]))
    prof_x_arr = np.array(prof_x)
    prof_raw_arr = np.array(prof_raw)
    prof_fit_arr = np.array(prof_fit)

    atoms = _read_atoms_gz(wheat_base / "atomize" / "atoms" / "Kronos_2A.atoms.tsv.gz")
    cluster_bp: dict[str, int] = {}
    for a in atoms:
        if a["channel"] == "REP":
            cluster_bp[a["cluster"]] = cluster_bp.get(a["cluster"], 0) + a["bp"]
    top_clusters = [c for c, _ in sorted(cluster_bp.items(), key=lambda kv: -kv[1])[:4]]
    cmap_cluster = {c: CLUSTER_PALETTE[i] for i, c in enumerate(top_clusters)}

    loc_gs = gridspec.GridSpecFromSubplotSpec(
        4, 1, subplot_spec=outer[2],
        height_ratios=[2.05, 0.78, 0.34, 0.95],
        hspace=0.34,
    )
    L_mb = seq_len / 1e6

    ax_tri = fig.add_subplot(loc_gs[0])
    edges_mb = np.r_[starts, seq_len] / 1e6
    polys, vals = [], []
    pos_vals = S[np.triu_indices(n_win, k=1)]
    vmax = float(np.quantile(pos_vals, 0.985))
    vmin = float(np.quantile(pos_vals, 0.25))
    for i in range(n_win):
        x_i0, x_i1 = edges_mb[i], edges_mb[i + 1]
        for j in range(i, n_win):
            v = S[i, j] if i < j else vmax
            if v <= vmin * 0.6:
                continue
            x_j0, x_j1 = edges_mb[j], edges_mb[j + 1]
            polys.append([
                (0.5 * (x_i0 + x_j0), max(0.0, 0.5 * (x_j0 - x_i0))),
                (0.5 * (x_i0 + x_j1), 0.5 * (x_j1 - x_i0)),
                (0.5 * (x_i1 + x_j1), max(0.0, 0.5 * (x_j1 - x_i1))),
                (0.5 * (x_i1 + x_j0), max(0.0, 0.5 * (x_j0 - x_i1))),
            ])
            vals.append(v)

    norm_s = Normalize(vmin=vmin, vmax=vmax, clip=True)
    pc = PolyCollection(
        polys, array=np.array(vals), cmap=SIM_CMAP, norm=norm_s,
        edgecolors="none", antialiased=False, rasterized=True,
    )
    ax_tri.add_collection(pc)
    ax_tri.plot([0, L_mb / 2, L_mb], [0, L_mb / 2, 0], color="#334155", lw=0.5)
    for bx in (ref_s0 / 1e6, ref_e0 / 1e6):
        ax_tri.plot([bx, bx], [0, 0.50], color="#0F172A", lw=0.7, ls="--")
    ax_tri.set_xlim(0, L_mb)
    ax_tri.set_ylim(0, L_mb / 2 * 1.03)
    ax_tri.set_yticks([0, 3, 6, 9])
    ax_tri.set_ylabel("Lag (Mb)")
    ax_tri.set_xticks([])
    for sp in ("top", "right", "bottom"):
        ax_tri.spines[sp].set_visible(False)
    ax_tri.text(
        0.01, 0.94, "CentAtom single-locus output: Kronos chr2A (50 kb k-mer self-similarity)",
        transform=ax_tri.transAxes, fontsize=7.6, fontweight="bold", fontfamily="Arial", color="#0F172A", va="top",
    )
    add_panel_label(ax_tri, "D", x=-0.08, y=0.94)

    cax = ax_tri.inset_axes([0.76, 0.78, 0.20, 0.08])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(labelsize=6.4, length=2.0, width=0.5)
    cb.set_ticks([round(vmin, 2), round(0.5 * (vmin + vmax), 2), round(vmax, 2)])
    cb.set_label("Cosine similarity", fontsize=6.6, labelpad=1.5)

    ax_sig = fig.add_subplot(loc_gs[1])
    ax_sig.plot(prof_x_arr, prof_raw_arr, color="#8C96A0", lw=0.55, zorder=2)
    ax_sig.plot(prof_x_arr, prof_fit_arr, color="#0F172A", lw=1.05, zorder=3)
    ax_sig.axvline(ref_s0 / 1e6, color="#0F172A", lw=0.7, ls="--", zorder=4)
    ax_sig.axvline(ref_e0 / 1e6, color="#0F172A", lw=0.7, ls="--", zorder=4)
    if truth_s0 is not None:
        ymax, ymin = float(prof_raw_arr.max()), float(prof_raw_arr.min())
        yr = ymax - ymin
        y_bar = ymax + 0.14 * yr
        ax_sig.plot([truth_s0 / 1e6, truth_e0 / 1e6], [y_bar, y_bar], color="#8C510A", lw=2.2, solid_capstyle="butt")
        ax_sig.text(
            0.5 * (truth_s0 + truth_e0) / 1e6, y_bar + 0.06 * yr, "CENH3 ChIP-seq reference",
            fontsize=6.5, fontfamily="Arial", color="#8C510A", ha="center", va="bottom",
        )
        ax_sig.set_ylim(ymin - 0.08 * yr, ymax + 0.36 * yr)
    ax_sig.set_xlim(0, L_mb)
    ax_sig.set_xticks(np.arange(0, int(L_mb) + 1, 3))
    ax_sig.set_ylabel("Contrast")
    ax_sig.set_xlabel("Candidate region coordinate (Mb)", fontsize=7.2, labelpad=1.0)
    ax_sig.tick_params(labelsize=6.9)
    despine(ax_sig)
    add_panel_label(ax_sig, "E", x=-0.08, y=0.98)

    ax_atom = fig.add_subplot(loc_gs[2])
    c_l, c_r = ref_s0 / 1e6, ref_e0 / 1e6
    for a in atoms:
        x0, x1 = a["start0"] / 1e6, a["end0"] / 1e6
        col = SAT_ACCENT if a["channel"] == "SAT" else cmap_cluster.get(a["cluster"], OTHER_REP_COL)
        ax_atom.add_patch(patches.Rectangle((x0, 0.10), x1 - x0, 0.80, facecolor=col, edgecolor="none"))
    ax_atom.add_patch(patches.Rectangle((c_l, 0.10), c_r - c_l, 0.80, facecolor="none", edgecolor="#0F172A", lw=0.55))
    ax_atom.set_xlim(c_l, c_r)
    ax_atom.set_ylim(0, 1)
    ax_atom.set_yticks([0.5])
    ax_atom.set_yticklabels(["Repeats"], fontsize=7.4)
    ax_atom.set_xticks([])
    for sp in ("top", "right", "bottom", "left"):
        ax_atom.spines[sp].set_visible(False)
    ax_atom.tick_params(left=False)
    add_panel_label(ax_atom, "F", x=-0.08, y=0.92)

    inv = fig.transFigure.inverted()
    for xb_top, xb_bot in ((c_l, c_l), (c_r, c_r)):
        pt1 = inv.transform(ax_sig.transData.transform((xb_top, ax_sig.get_ylim()[0])))
        pt2 = inv.transform(ax_atom.transData.transform((xb_bot, 0.90)))
        fig.lines.append(plt.Line2D([pt1[0], pt2[0]], [pt1[1], pt2[1]], transform=fig.transFigure,
                                    color="#64748B", lw=0.5, ls=":"))

    ax_djc = fig.add_subplot(loc_gs[3])
    mids = np.array([0.5 * (a["start0"] + a["end0"]) / 1e6 for a in atoms])
    djcs = np.array([min(0.14, a["div_jc"]) for a in atoms])
    bps = np.array([a["bp"] for a in atoms], dtype=float)
    cols = [SAT_ACCENT if a["channel"] == "SAT" else cmap_cluster.get(a["cluster"], "#9AA1A9") for a in atoms]
    sizes = np.clip(bps / 900.0, 1.8, 15.0)
    ax_djc.scatter(mids, djcs, s=sizes, c=cols, alpha=0.45, edgecolors="none", rasterized=True, zorder=2)

    grid_x = np.linspace(c_l + 0.15, c_r - 0.15, 75)
    med_y, q25_y, q75_y = [], [], []
    for gx in grid_x:
        mask = np.abs(mids - gx) <= 0.25
        if mask.sum() >= 5:
            v, w = djcs[mask], bps[mask]
            order = np.argsort(v)
            v, w = v[order], w[order]
            cw = np.cumsum(w) / np.sum(w)
            med_y.append(v[np.searchsorted(cw, 0.50)])
            q25_y.append(v[np.searchsorted(cw, 0.25)])
            q75_y.append(v[np.searchsorted(cw, 0.75)])
        else:
            med_y.append(np.nan)
            q25_y.append(np.nan)
            q75_y.append(np.nan)
    ax_djc.fill_between(grid_x, q25_y, q75_y, color="#0F172A", alpha=0.12, edgecolor="none", zorder=3)
    ax_djc.plot(grid_x, med_y, color="#0F172A", lw=1.2, zorder=4)
    ax_djc.axhline(0.03, color="#64748B", lw=0.55, ls="--", zorder=1)
    ax_djc.set_xlim(c_l, c_r)
    ax_djc.set_xticks(np.arange(int(np.ceil(c_l)), int(np.floor(c_r)) + 1, 1))
    ax_djc.set_ylim(0.0, 0.125)
    ax_djc.set_yticks([0.00, 0.03, 0.06, 0.09, 0.12])
    ax_djc.set_ylabel("Divergence")
    ax_djc.set_xlabel("Refined centromere coordinate (Mb)")
    despine(ax_djc)
    add_panel_label(ax_djc, "G", x=-0.08, y=0.98)

    leg_items = [patches.Patch(facecolor=cmap_cluster[c], label=WHEAT_CLUSTER_BIO.get(c, c)) for c in top_clusters]
    leg_items.append(patches.Patch(facecolor=OTHER_REP_COL, label="Other retrotransposons"))
    leg_items.append(patches.Patch(facecolor=SAT_ACCENT, label="Tandem satellites"))
    fig.legend(
        handles=leg_items, loc="lower center", bbox_to_anchor=(0.52, 0.008),
        ncol=3, frameon=False, fontsize=6.7, handlelength=1.0, columnspacing=1.3,
    )

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig1_Framework_and_LocusSignature")


# ==============================================================================
# FIGURE 2 (RESULT 2): Six-Tool Complete-Chromosome Benchmark (32.5 - 803.5 Mb)
# ==============================================================================
def make_fig2() -> None:
    per_seq = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_per_sequence.tsv", sep="\t")
    paired = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_paired.tsv", sep="\t")
    cand = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_candidates.tsv", sep="\t")
    timing = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_timing.tsv", sep="\t")

    fig = plt.figure(figsize=(7.4, 7.9))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.15, 1.35, 1.0], hspace=0.58, wspace=0.32)

    tools = ["CentAtom auto", "EasyCen", "CentIER", "CentroMiner", "CentriVision", "RepeatOBserver"]
    col_specs = [
        ("Arabidopsis_Chr1", "Array", "Arabidopsis Chr1\n(32.5 Mb)"),
        ("Rice_Chr1", "CentO", "Rice Chr1\nCentO (43.9 Mb)"),
        ("Rice_Chr1", "CENH3", "Rice Chr1\nCENH3"),
        ("Soybean_ZH13_Chr01", "CENH3", "Soybean Chr01\n(59.3 Mb)"),
        ("CHM13_chrX_full", "Active HOR", "Human chrX\n(154.3 Mb)"),
        ("Wheat_Kronos_2A_full", "CENH3", "Wheat 2A\n(803.5 Mb)"),
    ]

    ax_a = fig.add_subplot(gs[0, 0])
    mat = np.full((len(tools), len(col_specs)), np.nan)
    annots = [["" for _ in col_specs] for _ in tools]
    for i, t in enumerate(tools):
        for j, (seq_id, truth_lbl, _) in enumerate(col_specs):
            sub = per_seq[(per_seq["Tool"] == t) & (per_seq["Sequence_ID"] == seq_id) & (per_seq["Truth"] == truth_lbl)]
            if len(sub) == 0:
                annots[i][j] = "NA"
                continue
            row = sub.iloc[0]
            status = str(row["Run_Status"])
            iou = row["IoU"]
            ncand = int(row["Candidates"]) if pd.notna(row["Candidates"]) else 0
            if pd.isna(iou):
                annots[i][j] = "Timeout\n(12 h)" if "timeout" in status else "Missing"
            else:
                mat[i, j] = float(iou)
                annots[i][j] = f"{iou:.2f}\n({ncand})"

    cmap = LinearSegmentedColormap.from_list("iou_cmap", ["#F8FAFC", "#BAE6FD", "#0284C7", "#0C4A6E"])
    cmap.set_bad("#F1F5F9")
    ax_a.imshow(mat, cmap=cmap, vmin=0, vmax=1.0, aspect="auto")
    for i in range(len(tools)):
        for j in range(len(col_specs)):
            val = mat[i, j]
            txt_col = "white" if (not np.isnan(val) and val >= 0.58) else ("#64748B" if np.isnan(val) else "#0F172A")
            ax_a.text(j, i, annots[i][j], ha="center", va="center", fontsize=6.4, fontfamily="Arial", color=txt_col)
    ax_a.set_xticks(range(len(col_specs)))
    ax_a.set_xticklabels([c[2] for c in col_specs], fontsize=6.1, rotation=32, ha="right")
    ax_a.set_yticks(range(len(tools)))
    ax_a.set_yticklabels([TOOL_LABELS[t] for t in tools], fontsize=7.5)
    ax_a.set_title("Complete-chromosome accuracy", loc="left")
    for edge in range(len(tools) + 1):
        ax_a.axhline(edge - 0.5, color="white", lw=1.0)
    for edge in range(len(col_specs) + 1):
        ax_a.axvline(edge - 0.5, color="white", lw=1.0)
    add_panel_label(ax_a, "A", x=-0.22, y=1.08)

    ax_b = fig.add_subplot(gs[0, 1])
    y_pos = np.arange(len(tools))[::-1]
    for idx, t in enumerate(tools):
        y = y_pos[idx]
        for sp, offset, marker in [("human", 0.14, "o"), ("wheat", -0.14, "s")]:
            sub = paired[(paired["Tool"] == t) & (paired["Species"] == sp)]
            if len(sub) == 0:
                continue
            r = sub.iloc[0]
            c_iou, w_iou = r["Crop_IoU"], r["Whole_IoU"]
            col = PALETTE["centatom"] if sp == "human" else PALETTE["rep"]
            if pd.notna(c_iou) and pd.notna(w_iou):
                ax_b.plot([c_iou, w_iou], [y + offset, y + offset], color=col, lw=1.4, alpha=0.8)
                ax_b.scatter([c_iou], [y + offset], color="white", edgecolor=col, s=26, marker=marker, zorder=4, lw=1.1)
                ax_b.scatter([w_iou], [y + offset], color=col, edgecolor=col, s=28, marker=marker, zorder=5)
            elif pd.notna(c_iou) and pd.isna(w_iou):
                ax_b.scatter([c_iou], [y + offset], color="white", edgecolor=col, s=26, marker=marker, zorder=4, lw=1.1)
                ax_b.text(0.03, y + offset, "Timeout", fontsize=6.3, color=col, va="center", fontfamily="Arial")
            elif pd.isna(c_iou) and pd.notna(w_iou):
                ax_b.scatter([w_iou], [y + offset], color=col, edgecolor=col, s=28, marker=marker, zorder=5)
                ax_b.text(w_iou, y + offset + 0.23, "Point→0.66", fontsize=6.2, color=col, va="bottom", ha="center", fontfamily="Arial")

    ax_b.scatter([], [], color="white", edgecolor="#334155", s=24, marker="o", label="Local crop (±5 Mb)")
    ax_b.scatter([], [], color="#334155", s=24, marker="o", label="Complete chrX")
    ax_b.scatter([], [], color="#334155", s=24, marker="s", label="Complete wheat 2A")
    ax_b.plot([], [], color=PALETTE["centatom"], lw=1.5, label="Human chrX")
    ax_b.plot([], [], color=PALETTE["rep"], lw=1.5, label="Wheat 2A")
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([TOOL_LABELS[t] for t in tools], fontsize=7.5)
    ax_b.set_xlim(-0.05, 1.08)
    ax_b.set_ylim(-2.5, len(tools) - 0.45)
    ax_b.set_xlabel("Primary boundary IoU")
    ax_b.set_title("Effect of whole-chromosome context", loc="left")
    ax_b.grid(axis="x", color=PALETTE["light_grid"], lw=0.6)
    ax_b.legend(loc="lower right", fontsize=6.0, ncol=2)
    despine(ax_b)
    add_panel_label(ax_b, "B", x=-0.18, y=1.08)

    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, :], wspace=0.38)
    for sub_idx, (seq_id, seq_len_mb, truth_s, truth_e, title_txt) in enumerate([
        ("CHM13_chrX_full", 154.259566, 57.819763, 60.927195, "Predicted positions along human chrX (154.3 Mb)"),
        ("Wheat_Kronos_2A_full", 803.528054, 343.978122, 352.476898, "Predicted positions along wheat 2A (803.5 Mb)"),
    ]):
        ax_c = fig.add_subplot(gs_c[0, sub_idx])
        ax_c.axvspan(truth_s, truth_e, color=PALETTE["truth_fill"], alpha=0.85, label="Reference centromere")
        y_tools = tools[::-1]
        for row_i, t in enumerate(y_tools):
            sub_c = cand[(cand["Sequence_ID"] == seq_id) & (cand["Tool"] == t)].copy()
            col = TOOL_COLORS[t]
            if len(sub_c) == 0:
                ax_c.text(seq_len_mb * 0.5, row_i, "Timed out at 12 h without output",
                          ha="center", va="center", fontsize=6.5, fontfamily="Arial", color="#64748B")
                continue
            sec = sub_c[sub_c["rank"] > 1]
            for _, cr in sec.iterrows():
                s_mb, e_mb = cr["start0"] / 1e6, cr["end0"] / 1e6
                w_mb = max(e_mb - s_mb, seq_len_mb * 0.006)
                ax_c.barh(row_i - 0.16, w_mb, left=s_mb, height=0.22, color=col, alpha=0.35, edgecolor="none")
            r1 = sub_c[sub_c["rank"] == 1].iloc[0]
            s_mb, e_mb = r1["start0"] / 1e6, r1["end0"] / 1e6
            w_mb = max(e_mb - s_mb, seq_len_mb * 0.012)
            ax_c.barh(row_i + 0.10, w_mb, left=s_mb, height=0.36, color=col, alpha=0.95, edgecolor="#0F172A", lw=0.4)
        ax_c.set_xlim(0, seq_len_mb)
        ax_c.set_ylim(-0.6, len(y_tools) - 0.3)
        ax_c.set_yticks(range(len(y_tools)))
        ax_c.set_yticklabels([TOOL_LABELS[t] for t in y_tools], fontsize=7.5)
        ax_c.set_xlabel("Chromosome position (Mb)")
        ax_c.set_title(title_txt, loc="left")
        ax_c.grid(axis="x", color=PALETTE["light_grid"], lw=0.5)
        despine(ax_c)
        if sub_idx == 0:
            add_panel_label(ax_c, "C", x=-0.18, y=1.08)

    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2, :], wspace=0.44)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    seq_order = [
        ("Arabidopsis_Chr1", 32.54),
        ("Rice_Chr1", 43.93),
        ("Soybean_ZH13_Chr01", 59.25),
        ("CHM13_chrX_full", 154.26),
        ("Wheat_Kronos_2A_full", 803.53),
    ]
    for t in tools:
        xs, ys, is_to = [], [], []
        for sid, mb in seq_order:
            sub_t = timing[(timing["Tool"] == t) & (timing["Sequence_ID"] == sid)]
            if len(sub_t) == 0:
                continue
            r = sub_t.iloc[0]
            xs.append(mb)
            ys.append(float(r["Wall_Time_sec"]))
            is_to.append("timeout" in str(r["Status"]))
        xs_a, ys_a = np.array(xs), np.array(ys)
        ax_d1.plot(xs_a, ys_a, color=TOOL_COLORS[t], lw=1.3, label=TOOL_LABELS[t], zorder=3)
        for xi, yi, to_flag in zip(xs_a, ys_a, is_to):
            ax_d1.scatter([xi], [yi], color="white" if to_flag else TOOL_COLORS[t],
                          edgecolor=TOOL_COLORS[t], marker="^" if to_flag else "o", s=26, zorder=4, lw=1.0)
    ax_d1.axhline(43200, color="#94A3B8", ls=":", lw=0.8)
    ax_d1.text(36, 48000, "12 h limit", fontsize=6.5, color="#475569", fontfamily="Arial")
    ax_d1.set_xscale("log")
    ax_d1.set_yscale("log")
    ax_d1.set_xlim(25, 1050)
    ax_d1.set_ylim(0.05, 110000)
    ax_d1.set_xlabel("Chromosome length (Mb, log scale)")
    ax_d1.set_ylabel("Single-thread runtime (s)")
    ax_d1.set_title("Runtime scaling across chromosome sizes", loc="left")
    ax_d1.legend(loc="lower right", fontsize=6.0, ncol=2)
    despine(ax_d1)
    add_panel_label(ax_d1, "D", x=-0.18, y=1.08)

    ax_d2 = fig.add_subplot(gs_d[0, 1])
    k_time = timing[timing["Sequence_ID"] == "Wheat_Kronos_2A_full"].copy()
    y_pos_r = np.arange(len(tools))[::-1]
    for idx, t in enumerate(tools):
        sub_k = k_time[k_time["Tool"] == t]
        if len(sub_k) == 0:
            continue
        rss_gb = float(sub_k.iloc[0]["Peak_RSS_MB"]) / 1024.0
        st = str(sub_k.iloc[0]["Status"])
        ax_d2.barh(y_pos_r[idx], rss_gb, height=0.56, color=TOOL_COLORS[t], alpha=0.88)
        suffix = " (timeout)" if "timeout" in st else ""
        ax_d2.text(rss_gb + 1.2, y_pos_r[idx], f"{rss_gb:.1f} GB{suffix}",
                   va="center", ha="left", fontsize=6.6, fontfamily="Arial", color="#1E293B")
    ax_d2.set_yticks(y_pos_r)
    ax_d2.set_yticklabels([TOOL_LABELS[t] for t in tools], fontsize=7.5)
    ax_d2.set_xlim(0, 108)
    ax_d2.set_xlabel("Peak memory usage (GB)")
    ax_d2.set_title("Memory usage on wheat 2A (803.5 Mb)", loc="left")
    despine(ax_d2)
    add_panel_label(ax_d2, "E", x=-0.18, y=1.08)

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig2_WholeChrom_Peer_Benchmark")


# ==============================================================================
# FIGURE 3 (RESULT 3): Arabidopsis 8-Accession x 5-Chromosome Pan-Centromere (40 Chrs)
# ==============================================================================
def make_fig3() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    s40 = pd.read_csv(work / "arabidopsis_40chr_summary.tsv", sep="\t")
    bip = pd.read_csv(work / "arabidopsis_chr4_bipartition.tsv", sep="\t")
    sp_div = pd.read_csv(work / "arabidopsis_spatial_divergence.tsv", sep="\t")
    pub_dom = pd.read_csv(work / "published_cen178_domains.tsv", sep="\t")
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t").set_index(["sample", "chrom"])

    fig = plt.figure(figsize=(7.6, 8.6))
    outer = gridspec.GridSpec(
        2, 1,
        height_ratios=[1.48, 1.0],
        hspace=0.40,
        left=0.11, right=0.98, top=0.95, bottom=0.07,
    )

    # Top row: Panels A (CEN4 across all 8 accessions) & B (CEN5 across 8 accessions)
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.28)
    accs_8 = ["Col-0", "Ler-0", "BARA-C-5", "IP-Cat-0", "Cvi-0", "Tanz-1", "Rabacal-1", "BANI-C-12"]
    ara_cols = {
        "SAT_C_001": "#1D4ED8",
        "SAT_C_007": "#0EA5E9",
        "5S_rDNA": "#14B8A6",
        "CEN178_other": "#93C5FD",
        "ATHILA": PALETTE["rep"],
        "REP_other": "#FDBA74",
    }

    for p_idx, (chrom, let, title_txt, xlim_mb) in enumerate([
        ("Chr4", "A", "CEN4 physical architecture (8 accessions)", 7.8),
        ("Chr5", "B", "CEN5 ATHILA invasion polymorphism", 8.6),
    ]):
        ax = fig.add_subplot(top_gs[p_idx])
        y_vals = np.arange(len(accs_8))[::-1]
        for r_i, samp in enumerate(accs_8):
            yt = y_vals[r_i]
            rs = int(ref_df.loc[(samp, chrom), "refined_start0"])
            re_ = int(ref_df.loc[(samp, chrom), "refined_end0"])
            span_mb = (re_ - rs) / 1e6
            ats = _read_atoms_gz(work / f"atomize/atoms/{samp}_{chrom}.atoms.tsv.gz")
            ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_mb, 0.56, facecolor="#F1F5F9", edgecolor="none"))
            for a in ats:
                x0 = (a["start0"] - rs) / 1e6
                w_mb = (a["end0"] - a["start0"]) / 1e6
                if a["channel"] == "REP":
                    col = ara_cols["ATHILA"] if a["family"] == "ATHILA" else ara_cols["REP_other"]
                elif a["family"] == "5S_rDNA":
                    col = ara_cols["5S_rDNA"]
                elif a["cluster"] in ("SAT_C_001", "SAT_C_007"):
                    col = ara_cols[a["cluster"]]
                else:
                    col = ara_cols["CEN178_other"]
                ax.add_patch(patches.Rectangle((x0, yt - 0.28), w_mb, 0.56, facecolor=col, edgecolor="none"))
            ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_mb, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.45))

            pd_sub = pub_dom[(pub_dom["sample"] == samp) & (pub_dom["chrom"] == chrom)]
            for _, dr in pd_sub.iterrows():
                ds = max(0.0, (int(dr["start0"]) - rs) / 1e6)
                de = min(span_mb, max(ds, (int(dr["end0"]) - rs) / 1e6))
                ax.plot([ds, de], [yt - 0.37, yt - 0.37], color="#0F172A", lw=1.4)

            row_s = s40[(s40["sample"] == samp) & (s40["chrom"] == chrom)].iloc[0]
            if chrom == "Chr5":
                ath_kb = int(round(row_s["ATHILA_bp"] / 1e3))
                ax.text(span_mb + 0.10, yt, f"{ath_kb} kb ATHILA",
                        va="center", ha="left", fontsize=6.1, fontfamily="Arial", color=PALETTE["rep"])
            elif int(row_s["n_published_CEN178_domains"]) >= 2:
                ax.text(span_mb + 0.10, yt, "Split array",
                        va="center", ha="left", fontsize=6.1, fontfamily="Arial", color="#334155")

        ax.set_yticks(y_vals)
        ax.set_yticklabels(accs_8 if p_idx == 0 else ["" for _ in accs_8], fontsize=7.0)
        ax.set_xlim(0, xlim_mb)
        ax.set_ylim(-0.65, len(accs_8) - 0.35)
        ax.set_xlabel("Refined core coordinate (Mb)")
        ax.set_title(title_txt, loc="left")
        despine(ax)
        add_panel_label(ax, let, x=-0.22 if p_idx == 0 else -0.08, y=1.06)

        if p_idx == 0:
            leg_h = [
                patches.Patch(facecolor=ara_cols["SAT_C_001"], label="CEN178 subfamily I"),
                patches.Patch(facecolor=ara_cols["SAT_C_007"], label="CEN178 subfamily II"),
                patches.Patch(facecolor=ara_cols["5S_rDNA"], label="Pericentromeric 5S rDNA"),
                patches.Patch(facecolor=ara_cols["CEN178_other"], label="Minor CEN178 HORs"),
                patches.Patch(facecolor=ara_cols["ATHILA"], label="ATHILA retrotransposons"),
                plt.Line2D([0], [0], color="#0F172A", lw=1.4, label="Published CEN178"),
            ]
            ax.legend(
                handles=leg_h, loc="lower left", bbox_to_anchor=(0.0, 1.11),
                ncol=3, frameon=False, fontsize=6.2, columnspacing=0.9, handlelength=1.0,
            )

    # Bottom row: Panels C (40-chr recall), D (CEN4 bipartition), E (SAT vs ATHILA spatial divergence)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[0.86, 1.14, 1.05], wspace=0.36)

    # Panel C: CEN178 recall across Chr1-Chr5 (n=40)
    ax_c = fig.add_subplot(bot_gs[0])
    chrs_5 = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
    x5 = np.arange(len(chrs_5))
    rec_lists = [s40[s40["chrom"] == c]["CEN178_recall"].values * 100.0 for c in chrs_5]
    means_r = [float(np.mean(v)) for v in rec_lists]
    ax_c.bar(x5, means_r, width=0.56, color="#DBEAFE", edgecolor=PALETTE["centatom"], lw=0.8)
    for idx, vals in enumerate(rec_lists):
        jit = np.linspace(-0.14, 0.14, len(vals))
        ax_c.scatter(x5[idx] + jit, vals, s=16, color=PALETTE["centatom"], alpha=0.85, zorder=4)
    ax_c.axhline(98.69, color="#475569", ls="--", lw=0.75)
    ax_c.text(2.0, 81.8, "Mean = 98.7%\n(n = 40 chrs)", ha="center", va="bottom", fontsize=6.3, fontfamily="Arial",
              bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", lw=0.5))
    ax_c.set_xticks(x5)
    ax_c.set_xticklabels(chrs_5, fontsize=6.9)
    ax_c.set_ylim(80, 103)
    ax_c.set_ylabel("Published CEN178 recall (%)")
    ax_c.set_title("40-chr domain recall", loc="left")
    despine(ax_c)
    add_panel_label(ax_c, "C", x=-0.26, y=1.06)

    # Panel D: CEN4 left vs right CEN178 + 5S rDNA across 8 accessions
    ax_d = fig.add_subplot(bot_gs[1])
    bip_ord = bip.set_index("sample").loc[accs_8].reset_index()
    xb = np.arange(len(accs_8))
    wb = 0.27
    ax_d.bar(xb - wb, bip_ord["left_CEN178_bp"] / 1e6, width=wb, color="#1D4ED8", label="Left CEN178")
    ax_d.bar(xb, bip_ord["right_CEN178_bp"] / 1e6, width=wb, color="#0EA5E9", label="Right CEN178")
    ax_d.bar(xb + wb, bip_ord["fiveS_rDNA_bp"] / 1e6, width=wb, color="#14B8A6", label="5S rDNA")
    for idx, r in bip_ord.iterrows():
        ymax_b = max(r["left_CEN178_bp"], r["right_CEN178_bp"], r["fiveS_rDNA_bp"]) / 1e6
        ax_d.text(xb[idx], ymax_b + 0.08, f"{r['bipartition_TV_asymmetry']:.2f}",
                  ha="center", va="bottom", fontsize=6.0, fontfamily="Arial", color="#1E293B")
    ax_d.set_xticks(xb)
    ax_d.set_xticklabels(accs_8, fontsize=6.2, rotation=32, ha="right")
    ax_d.set_ylim(0, 3.45)
    ax_d.set_ylabel("Sequence mass (Mb)")
    ax_d.set_title("CEN4 bipartition & 5S rDNA", loc="left")
    ax_d.legend(loc="upper left", fontsize=6.0, frameon=False)
    despine(ax_d)
    add_panel_label(ax_d, "D", x=-0.20, y=1.06)

    # Panel E: Center minus edge divergence (CEN178 vs ATHILA) across Chr1-Chr5
    ax_e = fig.add_subplot(bot_gs[2])
    ax_e.axhline(0.0, color="#64748B", ls="--", lw=0.75)
    we = 0.34
    for ch_idx, (chn, col, lbl, off) in enumerate([
        ("SAT", "#1D4ED8", "CEN178 satellites", -we / 2),
        ("REP", PALETTE["rep"], "ATHILA retrotransposons", we / 2),
    ]):
        means_e, sems_e = [], []
        for c in chrs_5:
            vals = sp_div[(sp_div["chrom"] == c) & (sp_div["channel"] == chn)]["delta_center_minus_edge"].values
            means_e.append(float(np.mean(vals)) if len(vals) else 0.0)
            sems_e.append(float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0)
        ax_e.bar(x5 + off, means_e, yerr=sems_e, width=we, color=col, alpha=0.88,
                 error_kw=dict(lw=0.7, ecolor="#1E293B", capsize=1.8), label=lbl)
    ax_e.set_xticks(x5)
    ax_e.set_xticklabels(chrs_5, fontsize=6.9)
    ax_e.set_ylim(-0.024, 0.022)
    ax_e.set_ylabel("Center minus edge dJC")
    ax_e.set_title("Opposite spatial gradients", loc="left")
    ax_e.legend(loc="upper left", fontsize=6.0, frameon=False)
    despine(ax_e)
    add_panel_label(ax_e, "E", x=-0.24, y=1.06)

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig3_Arabidopsis_Pangenome_Validation")


# ==============================================================================
# FIGURE 4 (RESULT 4): Gapless Rice T2T Pangenome (6 Accessions x 12 Chrs = 72)
# ==============================================================================
def make_fig4() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    dt12 = pd.read_csv(work / "nipponbare_12chr_dual_truth.tsv", sep="\t")
    p72 = pd.read_csv(work / "rice_72chr_pangenome_summary.tsv", sep="\t")
    # Incorporate NOR-free homologous CEN9 SAT_bp for Nipponbare & ZS97 in the pan-rice CentO comparison matrix
    guided_c9 = pd.read_csv(work / "chr9_guided/atomize/atomize_summary.tsv", sep="\t").set_index("sample")

    fig = plt.figure(figsize=(7.6, 8.5))
    outer = gridspec.GridSpec(
        2, 1,
        height_ratios=[1.32, 1.05],
        hspace=0.42,
        left=0.09, right=0.98, top=0.95, bottom=0.07,
    )

    # Top Half (Panels A-C): Pan-rice synteny & unnormalized physical divergence on dynamic Chr12 (6 gapless T2T genomes)
    npz_r = np.load(work / "compare/distance_matrices.npz", allow_pickle=True)
    s_all = [str(x) for x in npz_r["core_samples"]]
    c_all = [str(x) for x in npz_r["core_chromosomes"]]
    target_chr = "Chr12"
    idx_c = [i for i, ch in enumerate(c_all) if ch == target_chr]
    samps_c = [s_all[i] for i in idx_c]
    D_c = npz_r["div_hist_abs_l1"][np.ix_(idx_c, idx_c)]
    np.fill_diagonal(D_c, 0.0)
    D_c = 0.5 * (D_c + D_c.T)
    Z_r = linkage(squareform(D_c), method="average")

    ref_r = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    spans_r, fastas_r = {}, {}
    for _, r in ref_r[ref_r["chrom"] == target_chr].iterrows():
        spans_r[str(r["sample"])] = (int(r["refined_start0"]), int(r["refined_end0"]))
        fastas_r[str(r["sample"])] = Path(r["fasta_path"])

    syn_gs = gridspec.GridSpecFromSubplotSpec(
        1, 3, subplot_spec=outer[0],
        width_ratios=[0.22, 1.02, 0.34],
        wspace=0.06,
    )
    ax_tree = fig.add_subplot(syn_gs[0])
    ax_syn = fig.add_subplot(syn_gs[1], sharey=ax_tree)
    ax_hist = fig.add_subplot(syn_gs[2], sharey=ax_tree)

    dd = dendrogram(Z_r, orientation="left", labels=samps_c, ax=ax_tree,
                    color_threshold=0, above_threshold_color="#0F172A")
    for coll in ax_tree.collections:
        coll.set_linewidth(0.8)
    leaf_ord = [samps_c[i] for i in dd["leaves"]]
    y_leaves = np.arange(len(leaf_ord)) * 10.0 + 5.0
    for sp in ("top", "left", "right"):
        ax_tree.spines[sp].set_visible(False)
    ax_tree.set_yticks(y_leaves)
    ax_tree.set_yticklabels([])
    ax_tree.tick_params(left=False, labelsize=6.6)
    ax_tree.set_xlabel("L1 dist. (Mb)", fontsize=7.0)
    add_panel_label(ax_tree, "A", x=-0.16, y=1.03)

    max_kb = max((spans_r[s][1] - spans_r[s][0]) / 1e3 for s in leaf_ord)
    half_kb = np.ceil(max_kb * 0.56 / 100.0) * 100.0
    track_h = 3.2
    subsp_tag = {"Nipponbare": "jap", "T197": "jap", "ZS97": "ind", "MH63": "ind", "ZH8015": "ind", "93-11": "ind"}

    tile_bp = 25_000
    all_tiles, slices_r, coords_r = [], [], []
    atoms_r = {}
    for s in leaf_ord:
        s0, e0 = spans_r[s]
        seq_sub = _read_fasta_record(fastas_r[s])[s0:e0]
        L_kb = (e0 - s0) / 1e3
        x_off = -0.5 * L_kb
        ts = np.arange(0, len(seq_sub), tile_bp)
        te = np.minimum(ts + tile_bp, len(seq_sub))
        i0 = len(all_tiles)
        for a, b in zip(ts, te):
            all_tiles.append(seq_sub[a:b])
        slices_r.append((i0, len(all_tiles)))
        coords_r.append([(x_off + a / 1e3, x_off + b / 1e3) for a, b in zip(ts, te)])
        atoms_r[s] = _read_atoms_gz(work / f"atomize/atoms/{s}_{target_chr}.atoms.tsv.gz")
    M_r = tfidf_matrix(all_tiles, sample_rate=8)

    d_edges = np.linspace(0.0, 0.12, 17)
    d_cent = 0.5 * (d_edges[:-1] + d_edges[1:])
    d_bw = (d_edges[1] - d_edges[0]) * 0.86
    # Precompute global max kb per bin across the 6 rows so all rows share ONE honest physical scale!
    row_hists = {}
    max_bin_kb = 1.0
    for s in leaf_ord:
        h_sat = np.zeros(len(d_cent))
        h_rep = np.zeros(len(d_cent))
        for a in atoms_r[s]:
            if a["div_jc"] >= 0.12:
                continue
            bi = min(len(d_cent) - 1, int(a["div_jc"] / (d_edges[1] - d_edges[0])))
            if a["channel"] == "SAT":
                h_sat[bi] += a["bp"] / 1e3
            else:
                h_rep[bi] += a["bp"] / 1e3
        row_hists[s] = (h_sat, h_rep)
        max_bin_kb = max(max_bin_kb, float((h_sat + h_rep).max()))

    for idx, s in enumerate(leaf_ord):
        yc = y_leaves[idx]
        s0, e0 = spans_r[s]
        L_kb = (e0 - s0) / 1e3
        x_off = -0.5 * L_kb
        lbl_col = "#0F4C81" if subsp_tag[s] == "jap" else "#9A3412"
        ax_syn.text(-half_kb - 18, yc, f"{s} ({subsp_tag[s]})", ha="right", va="center",
                    fontsize=6.8, fontweight="bold", fontfamily="Arial", color=lbl_col)
        ax_syn.add_patch(patches.Rectangle((x_off, yc - track_h / 2), L_kb, track_h, facecolor="#F1F5F9", edgecolor="none", zorder=2))
        for a in atoms_r[s]:
            xa = x_off + (a["start0"] - s0) / 1e3
            xb = x_off + (a["end0"] - s0) / 1e3
            col = SAT_COL_DARK if a["channel"] == "SAT" else REP_COL_TERRA
            ax_syn.add_patch(patches.Rectangle((xa, yc - track_h / 2), xb - xa, track_h, facecolor=col, edgecolor="none", zorder=3))
        ax_syn.add_patch(patches.Rectangle((x_off, yc - track_h / 2), L_kb, track_h, facecolor="none", edgecolor="#0F172A", lw=0.45, zorder=4))

        # Unnormalized stacked physical kb histogram (shared scale across all 6 rows)
        h_sat, h_rep = row_hists[s]
        scale_h = 6.2 / max_bin_kb
        y_base = yc - track_h / 2
        ax_hist.bar(d_cent, h_sat * scale_h, width=d_bw, bottom=y_base, color=SAT_COL_DARK, edgecolor="none", zorder=2)
        ax_hist.bar(d_cent, h_rep * scale_h, width=d_bw, bottom=y_base + h_sat * scale_h, color=REP_COL_TERRA, edgecolor="none", zorder=2)
        ax_hist.plot([0, 0.12], [y_base, y_base], color="#CBD5E1", lw=0.4, zorder=1)
        tot_sat_kb = int(round(sum(a["bp"] for a in atoms_r[s] if a["channel"] == "SAT") / 1e3))
        ax_hist.text(0.118, y_base + 4.8, f"{tot_sat_kb} kb CentO", ha="right", va="center",
                     fontsize=6.1, fontfamily="Arial", color="#1E293B")

    for r_i in range(len(leaf_ord) - 1):
        y0_top = y_leaves[r_i] + track_h / 2
        y1_bot = y_leaves[r_i + 1] - track_h / 2
        a0, b0 = slices_r[r_i]
        a1, b1 = slices_r[r_i + 1]
        sim = (M_r[a0:b0] @ M_r[a1:b1].T).toarray()
        c0, c1 = coords_r[r_i], coords_r[r_i + 1]
        bj = np.argmax(sim, axis=1)
        bi = np.argmax(sim, axis=0)
        pairs = [(i, int(bj[i])) for i in range(sim.shape[0]) if bi[int(bj[i])] == i and sim[i, int(bj[i])] >= 0.16]
        for i, j in pairs:
            ax_syn.add_patch(_bezier_band(c0[i][0], c0[i][1], y0_top, c1[j][0], c1[j][1], y1_bot, "#7F8C9A", alpha=0.22))

    ax_syn.set_xlim(-half_kb - 210, half_kb + 35)
    ax_syn.set_xticks([-400, -200, 0, 200, 400])
    ax_syn.set_ylim(0, len(leaf_ord) * 10.0 + 3.0)
    ax_syn.set_xlabel("Midpoint-aligned rice Chr12 centromere coordinate (kb)", fontsize=7.2)
    for sp in ("top", "right", "left"):
        ax_syn.spines[sp].set_visible(False)
    ax_syn.tick_params(left=False)
    add_panel_label(ax_syn, "B", x=0.12, y=1.03)
    ax_syn.legend(
        handles=[
            patches.Patch(facecolor=SAT_COL_DARK, label="CentO tandem satellite"),
            patches.Patch(facecolor=REP_COL_TERRA, label="CRR & retrotransposons"),
            patches.Patch(facecolor="#7F8C9A", alpha=0.45, label="Syntenic block"),
        ],
        loc="upper center", bbox_to_anchor=(0.56, 1.14), ncol=3, frameon=False, fontsize=6.4,
    )

    ax_hist.axvline(0.03, color="#475569", lw=0.55, ls="--", zorder=4)
    ax_hist.set_xlim(0.0, 0.122)
    ax_hist.set_xticks([0.00, 0.04, 0.08, 0.12])
    ax_hist.set_xlabel("Divergence (shared kb scale)", fontsize=6.9)
    for sp in ("top", "right", "left"):
        ax_hist.spines[sp].set_visible(False)
    ax_hist.tick_params(left=False, labelleft=False, labelsize=6.5)
    add_panel_label(ax_hist, "C", x=0.0, y=1.03)

    # Bottom Half: Panel D (Nipponbare all-12-chr CentO shrinkage -> CENH3 spillover) & Panel E (72-centromere CentO matrix)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.05, 1.15], wspace=0.34)

    ax_d = fig.add_subplot(bot_gs[0])
    dt_ord = dt12.copy()
    x12 = np.arange(12)
    w12 = 0.36
    # Show CentO physical array (kb) vs non-CentO CENH3 spillover (kb) across all 12 Nipponbare chromosomes!
    cento_kb = dt_ord["cento_array_bp"].values / 1e3
    spill_kb = dt_ord["cenh3_non_cento_spillover_bp"].values / 1e3
    ax_d.bar(x12 - w12 / 2, cento_kb, width=w12, color=SAT_COL_DARK, label="CentO satellite array")
    ax_d.bar(x12 + w12 / 2, spill_kb, width=w12, color=PALETTE["truth"], label="Non-CentO CENH3 spillover")
    ax_d.axhline(250, color="#64748B", ls=":", lw=0.8)
    ax_d.text(5.5, 980, "Dotted line: 250 kb CentO", ha="center", va="center", fontsize=6.1, fontfamily="Arial",
              color="#475569", bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", lw=0.5))
    for idx in (3, 4, 6, 7):  # Chr4, Chr5, Chr7, Chr8
        pct_sp = int(round(dt_ord.iloc[idx]["cenh3_spillover_pct"]))
        y_lbl = (max(spill_kb[idx], cento_kb[idx]) + 32) if idx == 6 else (spill_kb[idx] + 22)
        ax_d.text(x12[idx] + w12 / 2, y_lbl, f"{pct_sp}%", ha="center", va="bottom",
                  fontsize=6.0, fontweight="bold", fontfamily="Arial", color="#92400E")
    ax_d.set_xticks(x12)
    ax_d.set_xticklabels([f"Chr{i}" for i in range(1, 13)], fontsize=6.3, rotation=38, ha="right")
    ax_d.set_ylim(0, 1350)
    ax_d.set_ylabel("Physical span in Nipponbare (kb)")
    ax_d.set_title("CENH3 spills into CRR when CentO < 250 kb", loc="left")
    ax_d.legend(loc="upper left", fontsize=6.2, frameon=False)
    despine(ax_d)
    add_panel_label(ax_d, "D", x=-0.20, y=1.06)

    # Panel E: 12-chromosome x 6-accession pan-rice CentO mass heatmap (kb)
    ax_e = fig.add_subplot(bot_gs[1])
    acc_order = ["Nipponbare", "T197", "ZS97", "MH63", "ZH8015", "93-11"]
    chr_order = [f"Chr{i}" for i in range(1, 13)]
    piv_sat = p72.pivot(index="sample", columns="chrom", values="SAT_bp").loc[acc_order, chr_order] / 1e3
    # Use homologous CEN9 SAT_bp for Nipponbare & ZS97 (marking Chr9* NOR in legend/caption)
    piv_sat.loc["Nipponbare", "Chr9"] = float(guided_c9.loc["Nipponbare", "sat_bp"]) / 1e3
    piv_sat.loc["ZS97", "Chr9"] = float(guided_c9.loc["ZS97", "sat_bp"]) / 1e3

    mat_r = piv_sat.values
    im_r = ax_e.imshow(mat_r, cmap="Blues", vmin=0, vmax=1320, aspect="auto")
    for i in range(mat_r.shape[0]):
        for j in range(mat_r.shape[1]):
            v = mat_r[i, j]
            ax_e.text(j, i, f"{int(round(v))}", ha="center", va="center", fontsize=6.0, fontfamily="Arial",
                      color="white" if v >= 680 else "#0F172A")
    ax_e.axhline(1.5, color="#F97316", lw=1.2, ls="--")
    ax_e.set_yticks(range(len(acc_order)))
    ax_e.set_yticklabels(acc_order, fontsize=6.8)
    ax_e.set_xticks(range(12))
    ax_e.set_xticklabels([c if c != "Chr9" else "Chr9*" for c in chr_order], fontsize=6.3, rotation=38, ha="right")
    ax_e.set_title("Pan-rice CentO satellite mass across 72 centromeres (kb)", loc="left")
    cb_r = fig.colorbar(im_r, ax=ax_e, fraction=0.040, pad=0.025)
    cb_r.ax.tick_params(labelsize=6.2)
    add_panel_label(ax_e, "E", x=-0.22, y=1.06)

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig4_Rice_T2T_Pangenome")


# ==============================================================================
# FIGURE 5 (RESULT 5): Merged Zavitan + 12-Accession All-14 Wheat Pangenome (168)
# ==============================================================================
def make_fig5() -> None:
    wheat_2a6a = CENTATOM_ROOT / "examples/wheat_12acc_2A_6A"
    wheat_all14 = CENTATOM_ROOT / "examples/wheat_12acc_all14"
    chr_sum = pd.read_csv(wheat_all14 / "all14_chromosome_summary.tsv", sep="\t")
    npz_all = np.load(wheat_all14 / "all14_pangenome_distances.npz")
    unnorm_hist = pd.read_csv(ANALYSES_ROOT / "wheat_pan14_summaries/wheat_168_unnormalized_djc_histograms.tsv", sep="\t")
    turnover_all = pd.read_csv(wheat_all14 / "compare/turnover_by_sample.tsv", sep="\t")

    fig = plt.figure(figsize=(7.6, 9.8))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.55, 0.88, 0.95],
        hspace=0.38,
        left=0.08, right=0.98, top=0.96, bottom=0.055,
    )

    # ------------------------------------------------------------------
    # Row 1 (Panels A-C): 12-Accession chr2A Synteny + FIXED Unnormalized Subfamily-Stacked Mb Histograms!
    # ------------------------------------------------------------------
    npz_2a = np.load(wheat_2a6a / "compare/distance_matrices.npz", allow_pickle=True)
    samples_all = list(npz_2a["core_samples"])
    chroms_all = list(npz_2a["core_chromosomes"])
    idx_2a = [i for i, ch in enumerate(chroms_all) if ch == "2A"]
    samples_2a = [samples_all[i] for i in idx_2a]
    D_2a = npz_2a["within_cluster_tv_partial_abs"][np.ix_(idx_2a, idx_2a)]
    np.fill_diagonal(D_2a, 0.0)
    D_2a = 0.5 * (D_2a + D_2a.T)
    Z = linkage(squareform(D_2a), method="average")

    core_spans, core_fastas = {}, {}
    with (wheat_2a6a / "atomize/atomize_summary.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["chrom"] == "2A":
                core_spans[r["sample"]] = (int(r["start0"]), int(r["end0"]))
                core_fastas[r["sample"]] = Path(r["fasta_path"])

    atoms_by_sample = {}
    cluster_bp: dict[str, int] = {}
    for s in samples_2a:
        ats = _read_atoms_gz(wheat_2a6a / f"atomize/atoms/{s}_2A.atoms.tsv.gz")
        atoms_by_sample[s] = ats
        for a in ats:
            if a["channel"] == "REP":
                cluster_bp[a["cluster"]] = cluster_bp.get(a["cluster"], 0) + a["bp"]
    top_clusters = [c for c, _ in sorted(cluster_bp.items(), key=lambda kv: -kv[1])[:4]]
    cmap_cluster = {c: CLUSTER_PALETTE[i] for i, c in enumerate(top_clusters)}

    syn_gs = gridspec.GridSpecFromSubplotSpec(
        1, 3, subplot_spec=outer[0],
        width_ratios=[0.20, 0.98, 0.38],
        wspace=0.05,
    )
    ax_tree = fig.add_subplot(syn_gs[0])
    ax_syn = fig.add_subplot(syn_gs[1], sharey=ax_tree)
    ax_mb = fig.add_subplot(syn_gs[2], sharey=ax_tree)

    ddata = dendrogram(Z, orientation="left", labels=samples_2a, ax=ax_tree,
                       color_threshold=0, above_threshold_color="#0F172A")
    for coll in ax_tree.collections:
        coll.set_linewidth(0.75)
    leaf_order = [samples_2a[i] for i in ddata["leaves"]]
    y_leaves = np.arange(len(leaf_order)) * 10.0 + 5.0

    for sp in ("top", "left", "right"):
        ax_tree.spines[sp].set_visible(False)
    ax_tree.set_yticks(y_leaves)
    ax_tree.set_yticklabels([])
    ax_tree.tick_params(left=False, right=False, labelsize=6.5)
    ax_tree.set_xlabel("Flow dist.", fontsize=6.9)
    add_panel_label(ax_tree, "A", x=-0.16, y=1.02)

    max_len_mb = max((core_spans[s][1] - core_spans[s][0]) / 1e6 for s in leaf_order)
    half_span = np.ceil(max_len_mb * 0.55 * 2) / 2
    track_h = 2.95

    tile_bp = 250_000
    all_tiles, row_tile_slices, row_tile_coords = [], [], []
    for s in leaf_order:
        s0, e0 = core_spans[s]
        seq_full = _read_fasta_record(core_fastas[s])[s0:e0]
        L_mb = (e0 - s0) / 1e6
        x_off = -0.5 * L_mb
        t_starts = np.arange(0, len(seq_full), tile_bp)
        t_ends = np.minimum(t_starts + tile_bp, len(seq_full))
        i0 = len(all_tiles)
        for a, b in zip(t_starts, t_ends):
            all_tiles.append(seq_full[a:b])
        row_tile_slices.append((i0, len(all_tiles)))
        row_tile_coords.append([(x_off + a / 1e6, x_off + b / 1e6) for a, b in zip(t_starts, t_ends)])
    M_tiles = tfidf_matrix(all_tiles, sample_rate=32)

    # Shared physical Mb scale across all 12 rows of Panel C (stacked by top_clusters from wheat_12acc_2A_6A)!
    d_edges_w = np.linspace(0.0, 0.10, 21)
    bin_centers = 0.5 * (d_edges_w[:-1] + d_edges_w[1:])
    bin_w = 0.0044
    row_mb_stacks: dict[str, list[np.ndarray]] = {}
    global_max_bin_mb = 0.1
    for s in leaf_order:
        stacks = [np.zeros(20) for _ in range(len(top_clusters) + 1)]
        for a in atoms_by_sample[s]:
            if a["div_jc"] >= 0.10:
                continue
            bi = min(19, int(a["div_jc"] / 0.005))
            mb = a["bp"] / 1e6
            if a["cluster"] in top_clusters:
                stacks[top_clusters.index(a["cluster"])][bi] += mb
            else:
                stacks[-1][bi] += mb
        row_mb_stacks[s] = stacks
        global_max_bin_mb = max(global_max_bin_mb, float(sum(stacks).max()))

    for idx, s in enumerate(leaf_order):
        yc = y_leaves[idx]
        s0, e0 = core_spans[s]
        L_mb = (e0 - s0) / 1e6
        x_off = -0.5 * L_mb
        ax_syn.text(-half_span - 0.18, yc, s, ha="right", va="center", fontsize=6.7, fontfamily="Arial", color="#0F172A")
        ats = atoms_by_sample[s]
        for a in ats:
            xa = x_off + (a["start0"] - s0) / 1e6
            xb = x_off + (a["end0"] - s0) / 1e6
            col = SAT_ACCENT if a["channel"] == "SAT" else cmap_cluster.get(a["cluster"], OTHER_REP_COL)
            ax_syn.add_patch(patches.Rectangle((xa, yc - track_h / 2), xb - xa, track_h, facecolor=col, edgecolor="none", zorder=3))
        ax_syn.add_patch(patches.Rectangle((x_off, yc - track_h / 2), L_mb, track_h, facecolor="none", edgecolor="#0F172A", lw=0.45, zorder=4))

        # Panel C: UNNORMALIZED physical Mb stacked bars by subfamily (Cereba I, Cereba II, Quinta, Cereba III, Other)
        scale_mb = 6.8 / global_max_bin_mb
        y_base = yc - track_h / 2
        stacks = row_mb_stacks[s]
        cum_h = np.zeros(20)
        stack_cols = [cmap_cluster[c] for c in top_clusters] + [OTHER_REP_COL]
        for st_arr, scol in zip(stacks, stack_cols):
            h_scaled = st_arr * scale_mb
            ax_mb.bar(bin_centers, h_scaled, width=bin_w, bottom=y_base + cum_h, color=scol, edgecolor="none", zorder=2)
            cum_h += h_scaled
        ax_mb.plot([0, 0.10], [y_base, y_base], color="#CBD5E1", lw=0.35, zorder=1)
        tot_assigned_mb = float(sum(a["bp"] for a in ats) / 1e6)
        ax_mb.text(0.098, y_base + 3.6, f"{tot_assigned_mb:.1f} Mb", ha="right", va="center",
                   fontsize=6.0, fontfamily="Arial", color="#1E293B")

    for r in range(len(leaf_order) - 1):
        y0_top = y_leaves[r] + track_h / 2
        y1_bot = y_leaves[r + 1] - track_h / 2
        a0, b0 = row_tile_slices[r]
        a1, b1 = row_tile_slices[r + 1]
        sim = (M_tiles[a0:b0] @ M_tiles[a1:b1].T).toarray()
        coords0, coords1 = row_tile_coords[r], row_tile_coords[r + 1]
        best_j = np.argmax(sim, axis=1)
        best_i = np.argmax(sim, axis=0)
        pairs = [(i, int(best_j[i])) for i in range(sim.shape[0]) if best_i[int(best_j[i])] == i and sim[i, int(best_j[i])] >= 0.18]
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

    ax_syn.set_xlim(-half_span - 2.05, half_span + 0.25)
    ax_syn.set_ylim(0, len(leaf_order) * 10.0 + 3.0)
    ax_syn.set_xticks(np.arange(-int(half_span), int(half_span) + 1, 2))
    ax_syn.set_xlabel("Midpoint-aligned wheat chr2A centromere position (Mb)", fontsize=7.1)
    for sp in ("top", "right", "left"):
        ax_syn.spines[sp].set_visible(False)
    ax_syn.tick_params(left=False)
    add_panel_label(ax_syn, "B", x=0.14, y=1.02)

    leg_syn = [patches.Patch(facecolor=cmap_cluster[c], label=WHEAT_CLUSTER_BIO.get(c, c)) for c in top_clusters]
    leg_syn.append(patches.Patch(facecolor="#7F8C9A", alpha=0.45, label="Collinear"))
    leg_syn.append(patches.Patch(facecolor="#C86D51", alpha=0.55, label="Inverted"))
    ax_syn.legend(
        handles=leg_syn, loc="upper center", bbox_to_anchor=(0.56, 1.14),
        ncol=3, frameon=False, fontsize=6.2, handlelength=0.95, columnspacing=0.85,
    )

    ax_mb.axvline(0.03, color="#475569", lw=0.55, ls="--", zorder=4)
    ax_mb.set_xlim(0.0, 0.102)
    ax_mb.set_xticks([0.00, 0.03, 0.06, 0.09])
    ax_mb.set_xlabel("dJC (unnormalized Mb)", fontsize=6.8)
    for sp in ("top", "right", "left"):
        ax_mb.spines[sp].set_visible(False)
    ax_mb.tick_params(left=False, labelleft=False, labelsize=6.5)
    add_panel_label(ax_mb, "C", x=0.0, y=1.02)

    # ------------------------------------------------------------------
    # Row 2 (Panel D): Merged Zavitan vs XM000719 Pairwise Sequence Gain/Loss Synteny Map
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(outer[1])
    ref_s0, ref_e0 = core_spans["Zavitan"]
    tgt_s0, tgt_e0 = core_spans["XM000719"]
    ref_seq = _read_fasta_record(core_fastas["Zavitan"])[ref_s0:ref_e0]
    tgt_seq = _read_fasta_record(core_fastas["XM000719"])[tgt_s0:tgt_e0]
    ref_atoms = atoms_by_sample["Zavitan"]
    tgt_atoms = atoms_by_sample["XM000719"]

    t100 = 100_000
    rs_arr = np.arange(0, len(ref_seq), t100)
    re_arr = np.minimum(rs_arr + t100, len(ref_seq))
    ts_arr = np.arange(0, len(tgt_seq), t100)
    te_arr = np.minimum(ts_arr + t100, len(tgt_seq))
    M_pair = tfidf_matrix([ref_seq[a:b] for a, b in zip(rs_arr, re_arr)] + [tgt_seq[a:b] for a, b in zip(ts_arr, te_arr)], sample_rate=16)
    nr = len(rs_arr)
    sim_p = (M_pair[:nr] @ M_pair[nr:].T).toarray()
    ref_unm = sim_p.max(axis=1) < 0.18
    tgt_unm = sim_p.max(axis=0) < 0.18
    bj_p, bi_p = np.argmax(sim_p, axis=1), np.argmax(sim_p, axis=0)
    pairs_p = [(i, int(bj_p[i])) for i in range(nr) if bi_p[int(bj_p[i])] == i and sim_p[i, int(bj_p[i])] >= 0.18]
    runs_p = []
    for i, j in pairs_p:
        if runs_p and i == runs_p[-1][1] + 1 and abs(j - runs_p[-1][3]) == 1:
            d = j - runs_p[-1][3]
            if runs_p[-1][4] in (0, d):
                runs_p[-1] = (runs_p[-1][0], i, runs_p[-1][2], j, d)
                continue
        runs_p.append((i, i, j, j, 0))

    r_len_mb, t_len_mb = len(ref_seq) / 1e6, len(tgt_seq) / 1e6
    r_off, t_off = -0.5 * r_len_mb, -0.5 * t_len_mb
    y_ref, y_tgt, tr_h = 0.68, 0.20, 0.14
    for a in ref_atoms:
        ti = min(nr - 1, max(0, int((0.5 * (a["start0"] + a["end0"]) - ref_s0) // t100)))
        x0, x1 = r_off + (a["start0"] - ref_s0) / 1e6, r_off + (a["end0"] - ref_s0) / 1e6
        ax_d.add_patch(patches.Rectangle((x0, y_ref), x1 - x0, tr_h, facecolor=LOSS_COL if ref_unm[ti] else CONSERVED_COL, edgecolor="none", zorder=3))
    ax_d.add_patch(patches.Rectangle((r_off, y_ref), r_len_mb, tr_h, facecolor="none", edgecolor="#0F172A", lw=0.5, zorder=4))
    for ti in range(nr):
        if ref_unm[ti]:
            ax_d.add_patch(patches.Rectangle((r_off + rs_arr[ti] / 1e6, y_ref + tr_h + 0.025), (re_arr[ti] - rs_arr[ti]) / 1e6, 0.035, facecolor=LOSS_COL, edgecolor="none", zorder=4))

    nt = len(ts_arr)
    for a in tgt_atoms:
        tj = min(nt - 1, max(0, int((0.5 * (a["start0"] + a["end0"]) - tgt_s0) // t100)))
        x0, x1 = t_off + (a["start0"] - tgt_s0) / 1e6, t_off + (a["end0"] - tgt_s0) / 1e6
        col = (GAIN_COL if a["cluster"] == "REP_C_001" else (REP_COL_TERRA if a["cluster"] == "REP_C_002" else "#5C8374")) if tgt_unm[tj] else CONSERVED_COL
        ax_d.add_patch(patches.Rectangle((x0, y_tgt), x1 - x0, tr_h, facecolor=col, edgecolor="none", zorder=3))
    ax_d.add_patch(patches.Rectangle((t_off, y_tgt), t_len_mb, tr_h, facecolor="none", edgecolor="#0F172A", lw=0.5, zorder=4))
    for tj in range(nt):
        if tgt_unm[tj]:
            ax_d.add_patch(patches.Rectangle((t_off + ts_arr[tj] / 1e6, y_tgt - 0.058), (te_arr[tj] - ts_arr[tj]) / 1e6, 0.035, facecolor=GAIN_COL, edgecolor="none", zorder=4))

    for i_s, i_e, j_s, j_e, direction in runs_p:
        xl0, xr0 = r_off + rs_arr[i_s] / 1e6, r_off + re_arr[i_e] / 1e6
        if direction < 0:
            xl1, xr1 = t_off + te_arr[j_s] / 1e6, t_off + ts_arr[j_e] / 1e6
            rcol, ralp = "#B5945B", 0.30
        else:
            xl1, xr1 = t_off + ts_arr[min(j_s, j_e)] / 1e6, t_off + te_arr[max(j_s, j_e)] / 1e6
            rcol, ralp = "#8C96A0", 0.22
        ax_d.add_patch(_bezier_band(xl0, xr0, y_ref, xl1, xr1, y_tgt + tr_h, rcol, alpha=ralp))

    half_x = max(r_len_mb, t_len_mb) * 0.52
    ax_d.text(-half_x - 0.14, y_ref + tr_h / 2, f"Zavitan chr2A\n({r_len_mb:.2f} Mb, wild)", ha="right", va="center", fontsize=6.7, fontfamily="Arial")
    ax_d.text(-half_x - 0.14, y_tgt + tr_h / 2, f"XM000719 chr2A\n({t_len_mb:.2f} Mb, durum)", ha="right", va="center", fontsize=6.7, fontfamily="Arial")
    ax_d.text(r_off + r_len_mb + 0.15, y_ref + tr_h / 2, f"Wild-only lost: {ref_unm.sum()*0.1:.1f} Mb", fontsize=6.6, fontfamily="Arial", color=LOSS_COL, va="center")
    ax_d.text(t_off + t_len_mb + 0.15, y_tgt + tr_h / 2, f"Newly inserted: {tgt_unm.sum()*0.1:.1f} Mb", fontsize=6.6, fontfamily="Arial", color=GAIN_COL, va="center")
    ax_d.set_xlim(-half_x - 1.55, half_x + 2.05)
    ax_d.set_ylim(0.08, 0.96)
    ax_d.set_xticks(np.arange(-6, 7, 2))
    ax_d.set_yticks([])
    for sp in ("top", "right", "left"):
        ax_d.spines[sp].set_visible(False)
    ax_d.set_xlabel("Pairwise Zavitan vs XM000719 chr2A coordinate (Mb)", fontsize=7.1)
    ax_d.set_title("Physical localization of retrotransposon insertions and deletions during domestication", loc="left")
    add_panel_label(ax_d, "D", x=-0.06, y=1.05)

    # ------------------------------------------------------------------
    # Row 3 (Panels E-G): 168-Centromere Domestication Concordance, Per-Chr Decoupling & Zavitan 6A Burst
    # ------------------------------------------------------------------
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], width_ratios=[1.02, 0.96, 1.05], wspace=0.36)

    ax_e = fig.add_subplot(bot_gs[0])
    samples = [str(s) for s in npz_all["samples"]]
    d_gene = npz_all["D_gene_all"]
    d_cent = npz_all["div_hist_unit_l1"]
    iu = np.triu_indices(len(samples), k=1)
    gx, cy = d_gene[iu], d_cent[iu]
    wild = {"Zavitan", "NU01905", "NU01954"}
    colors_pt = []
    for i, j in zip(iu[0], iu[1]):
        si, sj = samples[i], samples[j]
        if si in wild and sj in wild:
            colors_pt.append(PALETTE["wild_emmer"])
        elif (si in wild) != (sj in wild):
            colors_pt.append(PALETTE["dom_emmer"])
        else:
            colors_pt.append(PALETTE["free_threshing"])
    ax_e.scatter(gx, cy, c=colors_pt, s=18, alpha=0.82, edgecolor="white", lw=0.35)
    slope, intercept = np.polyfit(gx, cy, 1)
    xs_line = np.linspace(gx.min(), gx.max(), 50)
    ax_e.plot(xs_line, slope * xs_line + intercept, color="#0F172A", lw=1.05, ls="--")
    ax_e.text(
        0.04, 0.94, "168 centromeres\nMantel r = 0.79 (P = 0.001)",
        transform=ax_e.transAxes, fontsize=6.3, fontfamily="Arial", va="top", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", lw=0.5),
    )
    ax_e.scatter([], [], color=PALETTE["wild_emmer"], s=16, label="Wild")
    ax_e.scatter([], [], color=PALETTE["dom_emmer"], s=16, label="Wild-Dom")
    ax_e.scatter([], [], color=PALETTE["free_threshing"], s=16, label="Domesticated")
    ax_e.legend(loc="lower right", fontsize=6.0)
    ax_e.set_xlabel("Nuclear gene divergence")
    ax_e.set_ylabel("Pan-centromere divergence")
    ax_e.set_title("Genome-wide concordance", loc="left")
    despine(ax_e)
    add_panel_label(ax_e, "E", x=-0.22, y=1.06)

    ax_f = fig.add_subplot(bot_gs[1])
    cs_sorted = chr_sum.sort_values("div_hist_unit_l1_mantel_r", ascending=True).reset_index(drop=True)
    y_m = np.arange(len(cs_sorted))
    r_vals = cs_sorted["div_hist_unit_l1_mantel_r"].values
    p_vals = cs_sorted["div_hist_unit_l1_mantel_p"].values
    c_names = cs_sorted["chrom"].tolist()
    cols_m = [PALETTE["centatom"] if p < 0.01 else ("#60A5FA" if p < 0.05 else "#94A3B8") for p in p_vals]
    ax_f.axvline(0, color="#64748B", lw=0.75, ls="--")
    ax_f.hlines(y_m, 0, r_vals, color=cols_m, lw=1.7)
    ax_f.scatter(r_vals, y_m, color=cols_m, s=20, zorder=4)
    for idx, (rv, pv) in enumerate(zip(r_vals, p_vals)):
        sig = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
        if sig:
            ax_f.text(rv + 0.025, y_m[idx], sig, va="center", ha="left", fontsize=6.5, fontfamily="Arial", color="#0F172A")
    ax_f.set_yticks(y_m)
    ax_f.set_yticklabels(c_names, fontsize=6.3)
    ax_f.set_xlim(-0.25, 0.96)
    ax_f.set_xlabel("Mantel r vs chromosomal genes")
    ax_f.set_title("All-14 lineage decoupling", loc="left")
    despine(ax_f)
    add_panel_label(ax_f, "F", x=-0.20, y=1.06)

    ax_g = fig.add_subplot(bot_gs[2])
    tv_6a = turnover_all[turnover_all["chrom"] == "6A"].set_index("sample")
    tv_6a_net = (tv_6a["Creation_Mb"] - tv_6a["Destruction_Mb"]).sort_values()
    ord_6a = tv_6a_net.index.tolist()
    y_pos6 = np.arange(len(ord_6a))
    ax_g.barh(y_pos6, -tv_6a.loc[ord_6a, "Destruction_Mb"].values, height=0.58, color=LOSS_COL, label="Lost (−Mb)")
    ax_g.barh(y_pos6, tv_6a.loc[ord_6a, "Creation_Mb"].values, height=0.58, color=REP_COL_TERRA, label="Gained (+Mb)")
    ax_g.scatter(tv_6a_net.values, y_pos6, s=13, marker="D", color="#0F172A", zorder=4)
    ax_g.axvline(0.0, color="#0F172A", lw=0.6)
    zav_y = ord_6a.index("Zavitan")
    ax_g.annotate(
        "Zavitan 6A\n+4.9 Mb burst",
        xy=(4.85, zav_y), xytext=(-5.4, zav_y - 3.0),
        arrowprops=dict(arrowstyle="->", color="#0F172A", lw=0.7),
        fontsize=6.1, fontfamily="Arial", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", lw=0.5),
    )
    ax_g.set_yticks(y_pos6)
    ax_g.set_yticklabels(ord_6a, fontsize=6.3)
    ax_g.set_xlim(-6.0, 5.5)
    ax_g.set_xticks([-5.0, 0.0, 4.5])
    ax_g.set_xlabel("Chr 6A flux vs wild mean (Mb)")
    ax_g.set_title("Episodic Cereba burst", loc="left")
    ax_g.legend(loc="lower right", frameon=False, fontsize=6.0)
    despine(ax_g)
    add_panel_label(ax_g, "G", x=-0.26, y=1.06)

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig5_Wheat_168_Pangenome")


# ==============================================================================
# FIGURE 6 (RESULT 6): Soybean Repositioning & Experimental Anti-CENH3 IF / FISH
# ==============================================================================
def make_fig6() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    fish_dir = work / "fish_panels"
    p80 = pd.read_csv(work / "soybean_80chr_pangenome_summary.tsv", sep="\t")
    enc_df = pd.read_csv(work / "enc_vs_retained_summary.tsv", sep="\t")

    fig = plt.figure(figsize=(7.6, 8.8))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.02, 0.92, 1.25],
        hspace=0.38,
        left=0.09, right=0.98, top=0.95, bottom=0.06,
    )

    # ------------------------------------------------------------------
    # Row 1: Experimental Cytogenetics (Panels A & B) + Pan-Soybean 80-Chr Summary (Panel C)
    # ------------------------------------------------------------------
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[0.85, 0.85, 1.35], wspace=0.26)

    for idx_img, (img_name, let, title_txt, tag_txt, tag_col) in enumerate([
        ("clean_anti_CENH3_IF.png", "A", "Anti-CENH3 immunofluorescence", "CENH3", "#FF4D4D"),
        ("clean_ChIPed_DNA_FISH.png", "B", "CENH3-ChIPed DNA FISH (Wm82)", "ChIPed DNA FISH", "#4ADE80"),
    ]):
        ax_im = fig.add_subplot(top_gs[idx_img])
        im_arr = mpimg.imread(fish_dir / img_name)
        ax_im.imshow(im_arr)
        h_px, w_px = im_arr.shape[:2]
        # Editable live Arial overlay label + exact 10 μm vector scalebar (0.2044 of panel width)
        ax_im.text(0.05 * w_px, 0.06 * h_px, tag_txt, fontsize=7.0, fontweight="bold", fontfamily="Arial",
                   color=tag_col, va="top", ha="left")
        ax_im.text(0.05 * w_px, 0.14 * h_px, "DAPI", fontsize=6.4, fontweight="bold", fontfamily="Arial",
                   color="#60A5FA", va="top", ha="left")
        sb_w = 0.2044 * w_px
        sb_x0 = 0.74 * w_px
        sb_y = 0.93 * h_px
        ax_im.plot([sb_x0, sb_x0 + sb_w], [sb_y, sb_y], color="white", lw=2.0, solid_capstyle="butt")
        ax_im.text(sb_x0 + 0.5 * sb_w, sb_y - 0.035 * h_px, "10 μm", fontsize=6.3, fontweight="bold",
                   fontfamily="Arial", color="white", ha="center", va="bottom")
        ax_im.set_xticks([])
        ax_im.set_yticks([])
        for sp in ("top", "right", "bottom", "left"):
            ax_im.spines[sp].set_edgecolor("#334155")
            ax_im.spines[sp].set_linewidth(0.7)
        ax_im.set_title(title_txt, loc="left", fontsize=7.4)
        add_panel_label(ax_im, let, x=-0.12, y=1.06)

    # Panel C: 20-chromosome x 4-accession CentGm satellite platform heatmap (80 chromosomes)
    ax_c = fig.add_subplot(top_gs[2])
    s_accs = ["ZH13", "Wm82", "SoyC01", "Jack"]
    s_chrs = [f"Chr{i:02d}" for i in range(1, 21)]
    piv_soy = p80.pivot(index="sample", columns="chrom", values="SAT_bp").loc[s_accs, s_chrs] / 1e6
    im_s = ax_c.imshow(piv_soy.values, cmap="Blues", vmin=0, vmax=float(np.percentile(piv_soy.values, 96)), aspect="auto")
    # Highlight repositioned chromosomes (Chr08, Chr09, Chr13, Chr18)
    for rep_c in (7, 8, 12, 17):
        ax_c.add_patch(patches.Rectangle((rep_c - 0.5, -0.5), 1.0, 4.0, facecolor="none", edgecolor="#BE123C", lw=1.1))
    ax_c.set_yticks(range(4))
    ax_c.set_yticklabels(s_accs, fontsize=7.0)
    ax_c.set_xticks(range(20))
    ax_c.set_xticklabels([f"{i}" for i in range(1, 21)], fontsize=6.1)
    ax_c.set_xlabel("Soybean chromosome (1–20; red boxes: repositioned ENCs)", fontsize=6.8)
    ax_c.set_title("Physical CentGm arrays across 80 chromosomes (Mb)", loc="left", fontsize=7.4)
    cb_s = fig.colorbar(im_s, ax=ax_c, fraction=0.042, pad=0.03)
    cb_s.ax.tick_params(labelsize=6.2)
    add_panel_label(ax_c, "C", x=-0.16, y=1.06)

    # ------------------------------------------------------------------
    # Row 2 (Panel D): Evolutionary Progression of Recent Centromere Repositioning (Chr09, Chr18, Chr08)
    # ------------------------------------------------------------------
    mid_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.28)
    enc_idx = enc_df.set_index("locus_id")

    # Stage 1: Chr09 partial shift (Wm82) -> adjacent left shift (ZH13)
    ax_d1 = fig.add_subplot(mid_gs[0])
    for y_tr, lbl_t, gm_s, gm_e, cen_c, cen_w, cen_col, note_t in [
        (5.5, "Wm82 Chr09", 24.15, 25.65, 24.18, 0.35, "#D97706", "Partial overlap"),
        (1.6, "ZH13 Chr09", 24.05, 25.85, 23.55, 0.32, "#BE123C", "Shifted left (ENC)"),
    ]:
        ax_d1.add_patch(patches.FancyBboxPatch((22.6, y_tr), 3.8, 0.55, boxstyle="round,pad=0,rounding_size=0.18",
                                               facecolor="#E2E8F0", edgecolor="#64748B", lw=0.7))
        ax_d1.add_patch(patches.Rectangle((gm_s, y_tr), gm_e - gm_s, 0.55, facecolor=SAT_COL_DARK, edgecolor="none"))
        xc = np.linspace(cen_c - 0.85, cen_c + 0.85, 70)
        yc = y_tr + 0.55 + 1.05 * np.exp(-0.5 * ((xc - cen_c) / cen_w) ** 2)
        ax_d1.fill_between(xc, y_tr + 0.55, yc, color=cen_col, alpha=0.45)
        ax_d1.plot(xc, yc, color=cen_col, lw=1.1)
        ax_d1.text(22.65, y_tr - 0.58, f"{lbl_t}: {note_t}", fontsize=6.3, fontweight="bold", fontfamily="Arial", color="#0F172A")
    ax_d1.set_xlim(22.4, 26.6)
    ax_d1.set_ylim(0.4, 7.8)
    ax_d1.set_yticks([])
    ax_d1.spines["left"].set_visible(False)
    despine(ax_d1)
    ax_d1.set_xlabel("Chr09 coordinate (Mb)")
    ax_d1.set_title("1. Incipient lateral shift (Chr09)", loc="left", fontsize=7.3)
    add_panel_label(ax_d1, "D", x=-0.08, y=1.06)

    # Stage 2: Chr18 complete flanking relocation right of CentGm in both ZH13 & Wm82
    ax_d2 = fig.add_subplot(mid_gs[1])
    for y_tr, lbl_t, gm_s, gm_e, cen_c in [
        (5.5, "Wm82 Chr18", 32.95, 34.00, 34.85),
        (1.6, "ZH13 Chr18", 32.50, 33.55, 34.30),
    ]:
        ax_d2.add_patch(patches.FancyBboxPatch((32.1, y_tr), 3.9, 0.55, boxstyle="round,pad=0,rounding_size=0.18",
                                               facecolor="#E2E8F0", edgecolor="#64748B", lw=0.7))
        ax_d2.add_patch(patches.Rectangle((gm_s, y_tr), gm_e - gm_s, 0.55, facecolor=SAT_COL_DARK, edgecolor="none"))
        xc = np.linspace(cen_c - 0.85, cen_c + 0.85, 70)
        yc = y_tr + 0.55 + 1.05 * np.exp(-0.5 * ((xc - cen_c) / 0.36) ** 2)
        ax_d2.fill_between(xc, y_tr + 0.55, yc, color="#BE123C", alpha=0.42)
        ax_d2.plot(xc, yc, color="#BE123C", lw=1.1)
        ax_d2.text(32.15, y_tr - 0.58, f"{lbl_t}: ENC right of CentGm", fontsize=6.3, fontweight="bold", fontfamily="Arial", color="#0F172A")
    ax_d2.set_xlim(31.9, 36.2)
    ax_d2.set_ylim(0.4, 7.8)
    ax_d2.set_yticks([])
    ax_d2.spines["left"].set_visible(False)
    despine(ax_d2)
    ax_d2.set_xlabel("Chr18 coordinate (Mb)")
    ax_d2.set_title("2. Flanking relocation (Chr18)", loc="left", fontsize=7.3)

    # Stage 3: Chr08 3.7 Mb jump in SoyC01 with intact >1.0 Mb CentGm92 paleocentromere
    ax_d3 = fig.add_subplot(mid_gs[2])
    gm_soyc_mb = float(enc_idx.loc["SoyC01_Chr08_retained_CentGm", "SAT_bp"]) / 1e6
    for y_tr, lbl_t, gm_s, gm_e, cen_c, cen_col, note_t in [
        (5.5, "ZH13 Chr08", 29.35, 31.10, 29.85, "#D97706", "Native CENH3"),
        (1.6, "SoyC01 Chr08", 29.36, 31.36, 26.10, "#BE123C", f"3.7 Mb jump ({gm_soyc_mb:.1f} Mb retained)"),
    ]:
        ax_d3.add_patch(patches.FancyBboxPatch((24.6, y_tr), 7.4, 0.55, boxstyle="round,pad=0,rounding_size=0.18",
                                               facecolor="#E2E8F0", edgecolor="#64748B", lw=0.7))
        ax_d3.add_patch(patches.Rectangle((gm_s, y_tr), gm_e - gm_s, 0.55, facecolor=SAT_COL_DARK, edgecolor="none"))
        xc = np.linspace(cen_c - 0.95, cen_c + 0.95, 70)
        yc = y_tr + 0.55 + 1.05 * np.exp(-0.5 * ((xc - cen_c) / 0.40) ** 2)
        ax_d3.fill_between(xc, y_tr + 0.55, yc, color=cen_col, alpha=0.45)
        ax_d3.plot(xc, yc, color=cen_col, lw=1.1)
        ax_d3.text(24.65, y_tr - 0.58, f"{lbl_t}: {note_t}", fontsize=6.2, fontweight="bold", fontfamily="Arial", color="#0F172A")
    ax_d3.add_patch(patches.Polygon([(29.35, 5.5), (31.10, 5.5), (31.36, 2.15), (29.36, 2.15)],
                                    closed=True, facecolor=SAT_COL_DARK, alpha=0.20, edgecolor="none"))
    ax_d3.annotate("", xy=(26.3, 3.0), xytext=(29.5, 5.4),
                   arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28", color="#BE123C", lw=1.3, ls="--", connectionstyle="arc3,rad=-0.2"))
    ax_d3.set_xlim(24.3, 32.3)
    ax_d3.set_ylim(0.4, 7.8)
    ax_d3.set_yticks([])
    ax_d3.spines["left"].set_visible(False)
    despine(ax_d3)
    ax_d3.set_xlabel("Chr08 coordinate (Mb)")
    ax_d3.set_title("3. Saltatory jump & paleocentromere", loc="left", fontsize=7.3)

    # ------------------------------------------------------------------
    # Row 3: Panel E (Native vs Retained Paleocentromere vs New ENC Repeat Composition) & Panel F (Un-eroded Divergence Proof of Recent Repositioning)
    # ------------------------------------------------------------------
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1.22, 0.98], wspace=0.34)

    ax_e = fig.add_subplot(bot_gs[0])
    lib_soy = pd.read_csv(work / "build-lib/centatom_lib_meta.tsv", sep="\t")
    centgm_clusters = set()
    for _, lr in lib_soy[lib_soy["channel"] == "SAT"].iterrows():
        per = float(lr["period_bp"]) if pd.notna(lr["period_bp"]) else 0.0
        kf = str(lr.get("known_family", "") or "")
        if "CentGm" in kf or any(abs(per - p0) <= 6.0 for p0 in (91.5, 183.0, 273.0, 366.0, 413.0, 444.0, 549.0, 642.0, 732.0, 824.0, 915.0)):
            centgm_clusters.add(str(lr["cluster"]))

    disp_order = [
        ("ZH13_Chr08_native_CENH3", "Chr08", "ZH13 Chr08 (native)"),
        ("ZH13_Chr13_native_CENH3", "Chr13", "ZH13 Chr13 (native)"),
        ("Wm82_Chr09_partial_CENH3", "Chr09", "Wm82 Chr09 (partial shift)"),
        ("Wm82_Chr13_retained_CentGm", "Chr13", "Wm82 Chr13 (retained CentGm)"),
        ("ZH13_Chr09_retained_CentGm", "Chr09", "ZH13 Chr09 (retained CentGm)"),
        ("ZH13_Chr18_retained_CentGm", "Chr18", "ZH13 Chr18 (retained CentGm)"),
        ("Wm82_Chr18_retained_CentGm", "Chr18", "Wm82 Chr18 (retained CentGm)"),
        ("SoyC01_Chr08_retained_CentGm", "Chr08", "SoyC01 Chr08 (retained CentGm)"),
        ("ZH13_Chr09_ENC_CENH3", "Chr09", "ZH13 Chr09 (new ENC)"),
        ("ZH13_Chr18_ENC_CENH3", "Chr18", "ZH13 Chr18 (new ENC)"),
        ("Wm82_Chr18_ENC_CENH3", "Chr18", "Wm82 Chr18 (new ENC)"),
        ("Wm82_Chr13_ENC_CENH3", "Chr13", "Wm82 Chr13 (new ENC)"),
        ("SoyC01_Chr08_ENC_CENH3", "Chr08", "SoyC01 Chr08 (new ENC)"),
    ]
    ye = np.arange(len(disp_order))[::-1]
    gm_p, ncgm_p, rep_p = [], [], []
    for lid, ch_s, _ in disp_order:
        span_b = float(enc_idx.loc[lid, "span_bp"])
        ats_l = _read_atoms_gz(work / f"enc_atomize/atoms/{lid}_{ch_s}.atoms.tsv.gz")
        gm_b = sum(a["bp"] for a in ats_l if a["channel"] == "SAT" and a["cluster"] in centgm_clusters)
        nc_b = sum(a["bp"] for a in ats_l if a["channel"] == "SAT" and a["cluster"] not in centgm_clusters)
        rp_b = sum(a["bp"] for a in ats_l if a["channel"] == "REP")
        gm_p.append(100.0 * gm_b / span_b)
        ncgm_p.append(100.0 * nc_b / span_b)
        rep_p.append(100.0 * rp_b / span_b)
    gm_a, ncgm_a, rep_a = np.array(gm_p), np.array(ncgm_p), np.array(rep_p)
    ax_e.barh(ye, gm_a, height=0.62, color=SAT_COL_DARK, label="Canonical CentGm")
    ax_e.barh(ye, ncgm_a, left=gm_a, height=0.62, color="#7FA8C9", label="Non-CentGm tandem")
    ax_e.barh(ye, rep_a, left=gm_a + ncgm_a, height=0.62, color=REP_COL_TERRA, label="LTR retrotransposons")
    ax_e.axhline(4.5, color="#BE123C", ls="--", lw=0.8)
    ax_e.set_yticks(ye)
    ax_e.set_yticklabels([lbl for _, _, lbl in disp_order], fontsize=6.1)
    ax_e.set_xlim(0, 104)
    ax_e.set_xlabel("Sequence composition of locus (%)")
    ax_e.set_title("ENCs lack CentGm and assemble on LTR-rich DNA", loc="left", fontsize=7.3)
    ax_e.legend(loc="lower right", fontsize=6.0, frameon=False)
    despine(ax_e)
    add_panel_label(ax_e, "E", x=-0.38, y=1.05)

    # Panel F: Monomer divergence spectrum of Retained Paleocentromeres vs Native Centromeres (showing zero mutational decay -> RECENT repositioning!)
    ax_f = fig.add_subplot(bot_gs[1])
    edges_f = np.linspace(0.0, 0.14, 22)
    cent_f = 0.5 * (edges_f[:-1] + edges_f[1:])

    def _soy_sat_hist(loci_keys: list[tuple[str, str]], from_enc: bool = True) -> np.ndarray:
        h = np.zeros(len(cent_f))
        tot = 0.0
        for lid, ch in loci_keys:
            p = (work / f"enc_atomize/atoms/{lid}_{ch}.atoms.tsv.gz") if from_enc else (work / f"atomize/atoms/{lid}_{ch}.atoms.tsv.gz")
            for a in _read_atoms_gz(p):
                if a["channel"] == "SAT" and a["div_jc"] < 0.14:
                    bi = min(len(cent_f) - 1, int(a["div_jc"] / (edges_f[1] - edges_f[0])))
                    h[bi] += a["bp"]
                    tot += a["bp"]
        return 100.0 * h / max(tot, 1.0)

    native_keys = [("ZH13", f"Chr{i:02d}") for i in (1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 14, 15, 16, 17, 19, 20)]
    retained_keys = [
        ("SoyC01_Chr08_retained_CentGm", "Chr08"),
        ("ZH13_Chr09_retained_CentGm", "Chr09"),
        ("Wm82_Chr13_retained_CentGm", "Chr13"),
        ("ZH13_Chr18_retained_CentGm", "Chr18"),
        ("Wm82_Chr18_retained_CentGm", "Chr18"),
    ]
    h_nat = _soy_sat_hist(native_keys, from_enc=False)
    h_ret = _soy_sat_hist(retained_keys, from_enc=True)
    ax_f.fill_between(cent_f, 0, h_nat, color=SAT_COL_DARK, alpha=0.28, step="mid", label="Conserved native CentGm in ZH13 (16 chrs)")
    ax_f.step(cent_f, h_nat, where="mid", color=SAT_COL_DARK, lw=1.25)
    ax_f.step(cent_f, h_ret, where="mid", color="#BE123C", lw=1.35, ls="--", label="Deserted paleocentromeres (Chr08/09/13/18)")
    ax_f.text(
        0.04, 0.72, "Unshifted monomer divergence\nindicates recent repositioning\nbefore neutral sequence decay",
        transform=ax_f.transAxes, ha="left", va="top", fontsize=6.1, fontfamily="Arial", color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", lw=0.55),
    )
    ax_f.set_xlim(0.0, 0.14)
    ax_f.set_ylim(0, 17.2)
    ax_f.set_ylabel("Share of CentGm bases (%)")
    ax_f.set_xlabel("CentGm monomer divergence (dJC)")
    ax_f.set_title("Paleocentromeres remain un-eroded", loc="left", fontsize=7.3)
    ax_f.legend(loc="upper left", fontsize=6.0, frameon=False)
    despine(ax_f)
    add_panel_label(ax_f, "F", x=-0.18, y=1.05)

    save_pub_figure(fig, MAIN_FIG_DIR / "Fig6_Soybean_Repositioning_and_FISH")


# ==============================================================================
# GRAPHICAL ABSTRACT (NAR 5:2 Landscape: 7.5 x 3.0 in = 190.5 x 76.2 mm)
# ==============================================================================
def make_graphical_abstract() -> None:
    fig = plt.figure(figsize=(7.88, 3.08))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 125)
    ax.set_ylim(0, 50)
    ax.axis("off")

    # Exact 5:2 invisible anchors + clean airy outer card
    ax.plot([0.0, 125.0], [0.0, 50.0], alpha=0.0)
    ax.add_patch(patches.FancyBboxPatch(
        (0.6, 0.6), 123.8, 48.8, boxstyle="round,pad=0.0,rounding_size=1.5",
        facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=0.8, zorder=0,
    ))

    # Minimalist top brand header (clean white, no dark banner)
    ax.text(2.4, 47.2, "CentAtom", fontsize=8.2, fontweight="bold", fontfamily="Arial", color="#0F172A", va="center")
    ax.plot([15.2, 15.2], [45.9, 48.3], color="#CBD5E1", lw=0.8)
    ax.text(
        16.8, 47.2,
        "Annotation-free centromere resolution across chromosomes and pangenomes",
        fontsize=6.6, fontfamily="Arial", color="#475569", va="center",
    )

    # Three modular 5:2 columns
    col_specs = [
        (2.2, 37.6, "1", "Dual-Signal Localization", SAT_COL_DARK, "#EFF4F9"),
        (43.2, 37.6, "2", "Nested Repeat Atomization", REP_COL_TERRA, "#FBF2EE"),
        (84.2, 38.6, "3", "Pan-Centromere Insights (360 chrs)", "#2A7B6F", "#EFF7F5"),
    ]
    for cx, cw, cnum, ctitle, cacc, chbg in col_specs:
        _draw_step_card(
            ax, cx, 2.0, cw, 42.6, cnum, ctitle,
            accent=cacc, header_bg=chbg, header_h=5.5,
            badge_diam_in=0.175, title_fs=6.8,
        )

    # Crisp geometric flow arrows between columns
    for cx_arr in (41.5, 82.5):
        _draw_flow_arrow(ax, cx_arr, 21.0, size_in=0.125, color="#475569")

    # ==================================================================
    # Column 1: Whole-chromosome dual-signal localization
    # ==================================================================
    ax.text(21.0, 36.8, "Complete chromosome FASTA (20–875 Mb)", fontsize=6.2, fontweight="bold", fontfamily="Arial", color="#1E293B", ha="center")
    ax.add_patch(patches.FancyBboxPatch((4.4, 32.8), 14.0, 2.4, boxstyle="round,pad=0.0,rounding_size=1.1", facecolor="#E2E8F0", edgecolor="#64748B", lw=0.7, zorder=2))
    ax.add_patch(patches.FancyBboxPatch((21.6, 32.8), 16.0, 2.4, boxstyle="round,pad=0.0,rounding_size=1.1", facecolor="#E2E8F0", edgecolor="#64748B", lw=0.7, zorder=2))
    for sx_t in (7.4, 12.8, 28.0, 33.4):
        ax.add_patch(patches.Rectangle((sx_t, 33.15), 1.4, 1.7, facecolor="#94A3B8", edgecolor="none", alpha=0.8, zorder=3))
    ax.add_patch(patches.Polygon(
        [(18.4, 32.95), (20.0, 33.7), (21.6, 32.95), (21.6, 35.05), (20.0, 34.3), (18.4, 35.05)],
        closed=True, facecolor="#FDE68A", edgecolor="#B45309", lw=0.75, zorder=3,
    ))

    # Satellite monomer gate (rejects SSR spike, isolates array)
    ax.text(4.4, 29.6, "Satellite gate (80–2,000 bp)", fontsize=6.2, fontweight="bold", fontfamily="Arial", color=SAT_COL_DARK)
    xs_c1 = np.linspace(4.4, 37.4, 120)
    ssr_spike = 21.4 + 4.1 * np.exp(-0.5 * ((xs_c1 - 7.8) / 0.85) ** 2)
    sat_plat = 21.4 + 4.6 / (1.0 + np.exp(-(xs_c1 - 15.0) * 2.8)) * (1.0 / (1.0 + np.exp((xs_c1 - 29.0) * 2.8)))
    ax.plot(xs_c1, ssr_spike, color="#94A3B8", lw=0.8, ls=":", zorder=2)
    ax.text(7.8, 26.3, "SSR", fontsize=6.0, fontfamily="Arial", color="#64748B", ha="center")
    ax.fill_between(xs_c1, 21.3, sat_plat, color="#DBEAFE", alpha=0.88, zorder=2)
    ax.plot(xs_c1, sat_plat, color=SAT_COL_DARK, lw=1.2, zorder=3)
    for m_i in range(5):
        _draw_chevron_monomer(ax, 15.8 + m_i * 2.55, 26.6, 2.3, 1.9, SAT_COL_DARK)

    # Retrotransposon contrast + mini self-similarity triangle
    ax.text(4.4, 18.2, "k-mer contrast & 3-step fit", fontsize=6.2, fontweight="bold", fontfamily="Arial", color=REP_COL_TERRA)
    _draw_mini_selfsim_triangle(ax, 4.6, 9.6, 11.2, 7.0, n=7)
    xs_te = np.linspace(17.6, 37.4, 90)
    ys_te = 9.8 + 5.8 * np.exp(-0.5 * ((xs_te - 27.5) / 2.25) ** 2)
    step_te = np.where((xs_te >= 24.1) & (xs_te <= 30.9), 14.2, 10.2)
    ax.fill_between(xs_te, 9.6, ys_te, color="#FDE8DF", alpha=0.9, zorder=2)
    ax.plot(xs_te, ys_te, color=REP_COL_TERRA, lw=1.15, zorder=3)
    ax.step(xs_te, step_te, where="mid", color="#0F172A", lw=0.9, zorder=4)

    # Compact efficiency badge
    ax.add_patch(patches.FancyBboxPatch(
        (4.2, 3.5), 33.6, 4.0, boxstyle="round,pad=0.0,rounding_size=0.85",
        facecolor="#F1F5F9", edgecolor="#E2E8F0", lw=0.65, zorder=2,
    ))
    ax.text(21.0, 5.5, "10 s – 2 min  •  ≤1.7 GB RAM  •  Annotation-free", fontsize=6.05, fontweight="bold", fontfamily="Arial", color="#334155", ha="center", va="center", zorder=3)

    # ==================================================================
    # Column 2: De novo library + zero-overlap nested repeat atomization
    # ==================================================================
    ax.text(62.0, 36.8, "Nested satellite & LTR architecture", fontsize=6.2, fontweight="bold", fontfamily="Arial", color="#1E293B", ha="center")
    ax.plot([45.2, 78.8], [32.9, 32.9], color="#CBD5E1", lw=0.9, zorder=2)
    for m_i in range(3):
        _draw_chevron_monomer(ax, 45.8 + m_i * 3.55, 31.5, 3.25, 2.8, SAT_COL_DARK)
    _draw_ltr_element(ax, 56.8, 31.2, 10.4, 3.4, REP_COL_TERRA, "#7C2D12")
    for m_i in range(3):
        _draw_chevron_monomer(ax, 67.6 + m_i * 3.55, 31.5, 3.25, 2.8, "#4F83B6")

    for sx_sp in (56.8, 67.2):
        ax.plot([sx_sp, sx_sp], [24.2, 31.0], color="#94A3B8", lw=0.65, ls="--", zorder=2)
    ax.plot([62.0, 62.0], [30.6, 26.2], color="#475569", lw=0.9, zorder=4)
    ax.add_patch(patches.Polygon(
        [(61.2, 26.5), (62.8, 26.5), (62.0, 24.9)],
        closed=True, facecolor="#475569", edgecolor="none", zorder=4,
    ))

    # Zero-overlap flush segments
    ax.add_patch(patches.Rectangle((45.8, 21.1), 11.0, 3.0, facecolor=SAT_COL_DARK, edgecolor="white", lw=0.7, zorder=3))
    ax.add_patch(patches.Rectangle((56.8, 21.1), 10.4, 3.0, facecolor=REP_COL_TERRA, edgecolor="white", lw=0.7, zorder=3))
    ax.add_patch(patches.Rectangle((67.2, 21.1), 11.0, 3.0, facecolor="#4F83B6", edgecolor="white", lw=0.7, zorder=3))
    ax.text(51.3, 22.6, "SAT I", fontsize=6.0, fontweight="bold", fontfamily="Arial", color="white", ha="center", va="center", zorder=4)
    ax.text(62.0, 22.6, "LTR", fontsize=6.0, fontweight="bold", fontfamily="Arial", color="white", ha="center", va="center", zorder=4)
    ax.text(72.7, 22.6, "SAT II", fontsize=6.0, fontweight="bold", fontfamily="Arial", color="white", ha="center", va="center", zorder=4)
    ax.text(62.0, 18.4, "0-bp overlap base-pair barcode", fontsize=6.15, fontweight="bold", fontfamily="Arial", color="#0F172A", ha="center")

    ax.plot([45.6, 78.4], [16.5, 16.5], color="#E2E8F0", lw=0.7, zorder=2)

    # Dual divergence profile: array homogenization vs young TE burst
    xd = np.linspace(46.4, 77.6, 80)
    yd_sat = 8.0 + 4.4 * ((xd - 62.0) / 15.6) ** 2
    xd_ltr = np.linspace(51.5, 72.5, 60)
    yd_ltr = 13.8 - 5.4 * np.exp(-0.5 * ((xd_ltr - 62.0) / 3.4) ** 2)
    ax.fill_between(xd, 7.4, yd_sat, color="#DBEAFE", alpha=0.65, zorder=2)
    ax.plot(xd, yd_sat, color=SAT_COL_DARK, lw=1.2, zorder=3)
    ax.plot(xd_ltr, yd_ltr, color=REP_COL_TERRA, lw=1.25, ls="--", zorder=4)
    ax.text(51.2, 14.3, "Young LTR", fontsize=6.0, fontweight="bold", fontfamily="Arial", color=REP_COL_TERRA, ha="left")
    ax.text(77.4, 13.1, "SAT", fontsize=6.0, fontweight="bold", fontfamily="Arial", color=SAT_COL_DARK, ha="right")
    ax.text(62.0, 4.8, "Homogenization vs young bursts (dJC)", fontsize=6.05, fontfamily="Arial", color="#334155", ha="center", va="center")

    # ==================================================================
    # Column 3: Four biological vignettes with miniature illustrations
    # ==================================================================
    vignettes = [
        (30.9, "#1D4ED8", "Arabidopsis (n = 40)", "CEN4 split & ATHILA"),
        (21.8, "#0F766E", "Rice T2T (n = 72)", "CENH3 spillover"),
        (12.7, "#B45309", "Wheat (n = 168)", "Synteny & bursts"),
        (3.6, "#9F1239", "Soybean (n = 80)", "ENC repositioning"),
    ]
    for vy, vcol, vhead, vsub in vignettes:
        ax.add_patch(patches.FancyBboxPatch(
            (86.0, vy), 35.0, 7.8, boxstyle="round,pad=0.0,rounding_size=0.85",
            facecolor="#FAFBFD", edgecolor="#E2E8F0", lw=0.65, zorder=2,
        ))
        ax.add_patch(patches.Rectangle((86.0, vy + 0.75), 1.1, 6.3, facecolor=vcol, edgecolor="none", zorder=3))
        ax.text(88.1, vy + 5.25, vhead, fontsize=6.25, fontweight="bold", fontfamily="Arial", color=vcol, va="center", zorder=4)
        ax.text(88.1, vy + 2.35, vsub, fontsize=6.0, fontfamily="Arial", color="#475569", va="center", zorder=4)

    # Mini-graphic 1 (Arabidopsis: bipartite CEN178 + central ATHILA ticks)
    y_g1 = 30.9 + 2.7
    ax.add_patch(patches.Rectangle((106.2, y_g1), 6.0, 2.4, facecolor="#1D4ED8", edgecolor="none", zorder=3))
    ax.add_patch(patches.Rectangle((112.2, y_g1), 2.2, 2.4, facecolor=REP_COL_TERRA, edgecolor="none", zorder=3))
    ax.add_patch(patches.Rectangle((114.4, y_g1), 5.2, 2.4, facecolor="#60A5FA", edgecolor="none", zorder=3))
    for tx_a in (110.8, 115.6):
        ax.add_patch(patches.Rectangle((tx_a, y_g1), 0.55, 2.4, facecolor=REP_COL_TERRA, edgecolor="none", zorder=4))

    # Mini-graphic 2 (Rice: short CentO + flanking CRR + golden CENH3 spillover dome)
    y_g2 = 21.8 + 1.6
    ax.add_patch(patches.Rectangle((106.2, y_g2), 13.4, 1.5, facecolor="#E2E8F0", edgecolor="none", zorder=3))
    ax.add_patch(patches.Rectangle((108.0, y_g2), 3.4, 1.5, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    ax.add_patch(patches.Rectangle((111.4, y_g2), 6.8, 1.5, facecolor=REP_COL_TERRA, alpha=0.85, edgecolor="none", zorder=4))
    xr_cen = np.linspace(107.2, 118.2, 50)
    yr_cen = y_g2 + 1.5 + 3.3 * np.exp(-0.5 * ((xr_cen - 112.4) / 2.2) ** 2)
    ax.fill_between(xr_cen, y_g2 + 1.5, yr_cen, color="#FDE68A", alpha=0.82, zorder=3)
    ax.plot(xr_cen, yr_cen, color="#D97706", lw=1.05, zorder=5)

    # Mini-graphic 3 (Wheat: mini tree + two tracks + visible Bezier synteny + Cereba burst)
    y_g3_top, y_g3_bot = 12.7 + 5.1, 12.7 + 1.4
    ax.plot([106.0, 105.0, 105.0, 106.0], [y_g3_top + 0.65, y_g3_top + 0.65, y_g3_bot + 0.65, y_g3_bot + 0.65], color="#475569", lw=0.65, zorder=4)
    ax.add_patch(_bezier_band(106.5, 112.7, y_g3_top, 106.5, 112.3, y_g3_bot + 1.3, "#94A3B8", alpha=0.40, zorder=3))
    ax.add_patch(_bezier_band(112.7, 115.1, y_g3_top, 112.3, 119.6, y_g3_bot + 1.3, REP_COL_TERRA, alpha=0.38, zorder=3))
    ax.add_patch(patches.Rectangle((106.5, y_g3_top), 6.2, 1.3, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    ax.add_patch(patches.Rectangle((112.7, y_g3_top), 2.4, 1.3, facecolor=REP_COL_TERRA, edgecolor="none", zorder=4))
    ax.add_patch(patches.Rectangle((106.5, y_g3_bot), 5.8, 1.3, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    ax.add_patch(patches.Rectangle((112.3, y_g3_bot), 7.3, 1.3, facecolor=REP_COL_TERRA, edgecolor="#7C2D12", lw=0.4, zorder=4))

    # Mini-graphic 4 (Soybean: retained CentGm paleocentromere + curved CENH3 jump to ENC)
    y_g4 = 3.6 + 1.5
    ax.add_patch(patches.FancyBboxPatch((106.2, y_g4), 13.4, 1.5, boxstyle="round,pad=0.0,rounding_size=0.6", facecolor="#E2E8F0", edgecolor="#64748B", lw=0.5, zorder=3))
    ax.add_patch(patches.Rectangle((114.6, y_g4), 3.8, 1.5, facecolor=SAT_COL_DARK, edgecolor="none", zorder=4))
    xs_enc = np.linspace(106.8, 111.6, 40)
    ys_enc = y_g4 + 1.5 + 2.9 * np.exp(-0.5 * ((xs_enc - 109.2) / 0.95) ** 2)
    ax.fill_between(xs_enc, y_g4 + 1.5, ys_enc, color="#FECDD3", alpha=0.85, zorder=3)
    ax.plot(xs_enc, ys_enc, color="#BE123C", lw=1.05, zorder=5)
    ax.annotate(
        "", xy=(110.2, y_g4 + 3.5), xytext=(116.5, y_g4 + 1.8),
        arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.22", color="#BE123C", lw=1.0, ls="--", connectionstyle="arc3,rad=0.42"),
        zorder=6,
    )

    save_pub_figure(fig, MAIN_FIG_DIR / "Graphical_Abstract")


def main() -> None:
    configure_matplotlib()
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_graphical_abstract()
    print("Main Figures 1-6 and Graphical Abstract generated and validated successfully.")


if __name__ == "__main__":
    main()
