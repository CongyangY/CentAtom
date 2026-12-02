"""Shared publication figure styling and Adobe Illustrator vector validation utilities."""

from __future__ import annotations

import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/centatom_mpl_cache")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

SCRIPT_DIR = Path(__file__).resolve().parent
CENTATOM_ROOT = Path(os.environ.get("CENTATOM_ROOT", SCRIPT_DIR.parents[1]))
MANUSCRIPT_ROOT = Path(os.environ.get("CENTATOM_WORKFLOW_ROOT", SCRIPT_DIR.parent))
MAIN_FIG_DIR = MANUSCRIPT_ROOT / "figures" / "main"
SUPP_FIG_DIR = MANUSCRIPT_ROOT / "figures" / "supplementary"
TABLE_DIR = MANUSCRIPT_ROOT / "tables"

ARIAL_PATHS = [
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "/System/Library/Fonts/Supplemental/Arial Italic.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial_Italic.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold_Italic.ttf",
]

PALETTE = {
    "centatom": "#0072B2",
    "easycen": "#009E73",
    "centier": "#E69F00",
    "centrominer": "#CC79A7",
    "centrivision": "#56B4E9",
    "repeatobserver": "#D55E00",
    "sat": "#2B6CB0",
    "rep": "#D55E00",
    "unassigned": "#CBD5E0",
    "truth": "#E69F00",
    "truth_fill": "#FDE68A",
    "wild_emmer": "#1B9E77",
    "dom_emmer": "#D95F02",
    "free_threshing": "#7570B3",
    "muted": "#64748B",
    "dark": "#1E293B",
    "light_grid": "#E2E8F0",
}

TOOL_ORDER = [
    "CentAtom auto",
    "EasyCen",
    "CentIER",
    "CentroMiner",
    "CentriVision",
    "RepeatOBserver",
]

TOOL_LABELS = {
    "CentAtom auto": "CentAtom",
    "CentAtom v0.7": "CentAtom",
    "EasyCen": "EasyCen",
    "CentIER": "CentIER",
    "CentroMiner": "CentroMiner",
    "CentriVision": "CentriVision",
    "RepeatOBserver": "RepeatOBserver",
}

TOOL_COLORS = {
    "CentAtom auto": PALETTE["centatom"],
    "CentAtom v0.7": PALETTE["centatom"],
    "EasyCen": PALETTE["easycen"],
    "CentIER": PALETTE["centier"],
    "CentroMiner": PALETTE["centrominer"],
    "CentriVision": PALETTE["centrivision"],
    "RepeatOBserver": PALETTE["repeatobserver"],
}


def configure_matplotlib() -> None:
    """Configure Matplotlib for editable Arial vector output compatible with Adobe Illustrator."""
    for fpath in ARIAL_PATHS:
        if os.path.exists(fpath):
            fm.fontManager.addfont(fpath)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.usetex": False,
        "axes.unicode_minus": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.75,
        "axes.labelsize": 8.0,
        "axes.titlesize": 8.5,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "legend.fontsize": 7.5,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.06,
        "lines.linewidth": 1.2,
    })


def despine(ax: plt.Axes) -> None:
    """Remove top and right spines cleanly."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def add_panel_label(ax: plt.Axes, letter: str, x: float = -0.10, y: float = 1.06) -> None:
    """Place an uppercase bold Arial panel identifier."""
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        fontfamily="Arial",
        color="#0F172A",
        ha="left",
        va="bottom",
    )


def validate_svg_file(svg_path: Path) -> None:
    """Verify SVG uses editable Arial <text> objects and font sizes >= 6.0 pt."""
    tree = ET.parse(svg_path)
    root = tree.getroot()
    text_count = 0
    bad_fonts = []
    small_sizes = []

    for elem in root.iter():
        tag = elem.tag.split("}")[-1]
        if tag in ("text", "tspan"):
            if tag == "text":
                text_count += 1
            style = elem.attrib.get("style", "")
            font_attr = elem.attrib.get("font-family", "")
            size_attr = elem.attrib.get("font-size", "")

            m_font = re.search(r"font-family:\s*([^;]+)", style)
            font_val = m_font.group(1) if m_font else font_attr
            if font_val and not any(f in font_val for f in ("Arial", "Liberation Sans", "DejaVu Sans")):
                bad_fonts.append((font_val, "".join(elem.itertext())[:40]))

            m_size = re.search(r"font-size:\s*([0-9.]+)px", style)
            if not m_size:
                m_size = re.search(r"([0-9.]+)", size_attr) if size_attr else None
            if m_size:
                # matplotlib exports SVG user units at 72 px/in (= pt)
                pt_val = float(m_size.group(1))
                if pt_val < 5.99:
                    small_sizes.append((pt_val, "".join(elem.itertext())[:40]))

    if text_count == 0:
        raise AssertionError(f"SVG {svg_path.name} contains zero <text> elements.")
    if bad_fonts:
        raise AssertionError(f"SVG {svg_path.name} has non-Arial fonts: {bad_fonts[:5]}")
    if small_sizes:
        raise AssertionError(f"SVG {svg_path.name} has font size < 6 pt: {small_sizes[:5]}")


def save_pub_figure(fig: plt.Figure, out_stem: Path) -> None:
    """Export PDF, SVG, and 300-DPI PNG, then validate SVG text rules."""
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        target = out_stem.with_suffix(f".{ext}")
        fig.savefig(target, format=ext, dpi=300, bbox_inches="tight", pad_inches=0.06)
    validate_svg_file(out_stem.with_suffix(".svg"))
    plt.close(fig)
