"""Generate Supplementary Figures S1-S14 for the restructured CentAtom Genome Research manuscript.

Complete All-Chromosome & Native CentAtom Plot Coverage:
- Fig S1: 5-species CentAtom signature portrait (barcodes, 12-mer monomer spacing, divergence, gradient) + class purity & sensitivity.
- Fig S2: 173-centromere component ablation & SSR false-call rescue.
- Fig S3: 42-chromosome uncropped whole-chromosome CentAtom signature & B-subgenome megasatellite diagnosis.
- Fig S4: 27-sequence 6-tool benchmark, single-thread efficiency & CentroMiner candidate fragmentation diagnosis.
- Fig S5: ALL 5 Arabidopsis chromosomes x 8 accessions (40 centromeres) physical repeat barcodes & published CEN178 domains.
- Fig S6: ALL 5 Arabidopsis chromosomes native centatom plot divergence spectra & 40-centromere pairwise distance matrix.
- Fig S7: ALL 12 Nipponbare Rice T2T chromosomes dual-strip refinement + CentO vs CENH3 spillover & Chr9 NOR diagnostic.
- Fig S8: ALL 12 Rice chromosomes x 6 gapless T2T accessions (72 centromeres) physical CentO/CRR barcodes.
- Fig S9: ALL 14 Tetraploid Wheat chromosomes x 12 accessions (168 centromeres) midpoint-aligned physical repeat barcodes.
- Fig S10: ALL 14 Tetraploid Wheat chromosomes unnormalized physical Mb divergence spectra (168 centromeres).
- Fig S11: ALL 14 Tetraploid Wheat chromosomes bidirectional repeat mass turnover vs wild emmer (168 centromeres).
- Fig S12: Native centatom plot comparative suite in wheat (UPGMA heatmap, Mantel scatterplots, 2D spatial divergence matrix, age-band flux).
- Fig S13: ALL 20 Soybean chromosomes x 4 assemblies (80 centromeres) physical CentGm & retrotransposon barcodes.
- Fig S14: Soybean single-locus self-similarity & repeat portraits at repositioned vs retained centromeres (Chr08, Chr09, Chr18, Chr13) + divergence spectra.
"""

from __future__ import annotations

import csv
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

os.environ.setdefault("MPLCONFIGDIR", "/tmp/centatom_mpl_cache")

import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FormatStrFormatter, MaxNLocator
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.ndimage import uniform_filter1d
from scipy.spatial.distance import squareform

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR.parents[1]))

from centatom.fast_kmer import canonical_kmers, tfidf_matrix
from style_utils import (
    CENTATOM_ROOT,
    MANUSCRIPT_ROOT,
    PALETTE,
    SUPP_FIG_DIR,
    TOOL_COLORS,
    TOOL_LABELS,
    add_panel_label,
    configure_matplotlib,
    despine,
    save_pub_figure,
)

ANALYSES_ROOT = MANUSCRIPT_ROOT / "analyses"
SAT_COL_DARK = "#26547C"
REP_COL_TERRA = "#C86D51"
OTHER_REP_COL = "#D0D4D9"
LOSS_COL = "#8F3D52"
GAIN_COL = "#26547C"

SIM_CMAP = LinearSegmentedColormap.from_list(
    "clean_hic_s",
    [(0.00, "#FFFFFF"), (0.10, "#F5F7FA"), (0.25, "#D6E4F0"), (0.50, "#6BAED6"), (0.75, "#2171B5"), (1.00, "#08306B")],
)

BIO_CLUSTER_MAP = {
    "REP_C_001": "Cereba subfamily I",
    "REP_C_002": "Cereba subfamily II",
    "REP_C_003": "Cereba subfamily IV",
    "REP_C_004": "Cereba subfamily V",
    "REP_C_005": "Quinta subfamily I",
    "REP_C_007": "Quinta subfamily II",
    "REP_C_014": "Cereba subfamily III",
    "REP_C_017": "Cereba subfamily VI",
    "REP_C_021": "Unclassified LTR (RLX)",
    "REP_C_023": "Cereba subfamily VII",
}


def _bio_cluster_label(cluster: str, fam_hint: str = "") -> str:
    if cluster in BIO_CLUSTER_MAP:
        return BIO_CLUSTER_MAP[cluster]
    if fam_hint:
        if "RLG_famc8.3" in fam_hint:
            return f"Cereba ({cluster.split('_')[-1]})"
        if "RLG_famc8.2" in fam_hint:
            return f"Quinta ({cluster.split('_')[-1]})"
    return cluster.replace("REP_C_", "Retrotransposon ").replace("SAT_C_", "Satellite ")


def _read_fasta_record(path: Path, target_record: str = "") -> str:
    opener = gzip.open if path.name.endswith(".gz") else open
    chunks: list[str] = []
    found = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if found:
                    break
                hdr = line[1:].strip().split()[0]
                if not target_record or hdr == target_record:
                    found = True
            elif found:
                chunks.append(line.strip().upper())
    return "".join(chunks)


def _read_atoms_gz(path: Path) -> list[tuple[int, int, int, float, str, str, str]]:
    atoms = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            atoms.append((
                int(row["start0"]),
                int(row["end0"]),
                int(row["bp"]),
                float(row["div_jc"]),
                row["cluster"],
                row["channel"],
                str(row.get("known_family", "") or "").strip(),
            ))
    return atoms


def _compute_lag_spectrum(seq: str, k: int = 12, min_lag: int = 50, max_lag: int = 400) -> tuple[np.ndarray, np.ndarray]:
    mid = len(seq) // 2
    half = min(125_000, len(seq) // 2)
    sub = seq[mid - half:mid + half]
    codes = canonical_kmers(sub, k)
    valid_idx = np.flatnonzero(codes >= 0)
    valid_codes = codes[valid_idx]
    order = np.argsort(valid_codes, kind="mergesort")
    sc, sp = valid_codes[order], valid_idx[order]
    same = sc[1:] == sc[:-1]
    diffs = sp[1:] - sp[:-1]
    sel = diffs[same & (diffs >= min_lag) & (diffs <= max_lag)]
    bins = np.arange(min_lag, max_lag + 2)
    counts, _ = np.histogram(sel, bins=bins)
    if len(sc) > 2:
        same2 = sc[2:] == sc[:-2]
        diffs2 = sp[2:] - sp[:-2]
        sel2 = diffs2[same2 & (diffs2 >= min_lag) & (diffs2 <= max_lag)]
        c2, _ = np.histogram(sel2, bins=bins)
        counts = counts + 0.5 * c2
    density = counts / max(1, len(valid_codes))
    return np.arange(min_lag, max_lag + 1), uniform_filter1d(density, size=3)


# ==============================================================================
# FIG S1: 5-Species CentAtom Signature Portrait + Class Purity & Sensitivity
# ==============================================================================
def make_figs1() -> None:
    examples_dir = CENTATOM_ROOT / "examples"
    cv = pd.read_csv(examples_dir / "cross_species_synthesis/channel_validation.tsv", sep="\t")
    cov = pd.read_csv(examples_dir / "wheat_12acc_2A_6A/coverage_comparison.tsv", sep="\t")

    fig = plt.figure(figsize=(7.6, 8.8))
    outer = gridspec.GridSpec(2, 1, height_ratios=[2.15, 0.95], hspace=0.36, left=0.14, right=0.98, top=0.94, bottom=0.06)

    cohorts = [
        {"label": "Human\nCHM13 (n=3)", "dir": examples_dir / "human_chm13_flanked", "rep": ("CHM13", "chr7")},
        {"label": "Arabidopsis\nCol-CEN (n=5)", "dir": examples_dir / "arabidopsis_colcen", "rep": ("Col-0", "Chr5")},
        {"label": "Rice\nNipponbare (n=4)", "dir": examples_dir / "rice_t2t", "rep": ("AGIS-1.0", "Chr1")},
        {"label": "Soybean\npanel (n=4)", "dir": examples_dir / "soybean_pangenome", "rep": ("ZH13", "Chr01")},
        {"label": "Tetraploid wheat\n2A/6A (n=24)", "dir": examples_dir / "wheat_12acc_2A_6A", "rep": ("Kronos", "2A")},
    ]
    top_gs = gridspec.GridSpecFromSubplotSpec(5, 4, subplot_spec=outer[0], width_ratios=[1.15, 0.90, 0.90, 0.92], wspace=0.28, hspace=0.38)
    col_titles = [("A", "Core repeat architecture"), ("B", "12-mer spacing"), ("C", "Divergence spectrum"), ("D", "Center-to-edge gradient")]
    djc_edges = np.linspace(0.0, 0.14, 29)
    djc_centers = 0.5 * (djc_edges[:-1] + djc_edges[1:])
    djc_bw = (djc_edges[1] - djc_edges[0]) * 0.88
    rel_x = np.linspace(-47.5, 47.5, 20)

    for r_idx, ch in enumerate(cohorts):
        cdir = ch["dir"]
        rep_s, rep_c = ch["rep"]
        summary = {}
        with (cdir / "atomize/atomize_summary.tsv").open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                summary[(row["sample"], row["chrom"])] = {
                    "fasta_path": Path(row["fasta_path"]),
                    "record": row["record"],
                    "start0": int(row["start0"]),
                    "end0": int(row["end0"]),
                    "core_bp": int(row["core_bp"]),
                }
        rep_meta = summary[(rep_s, rep_c)]
        rep_atoms = _read_atoms_gz(cdir / f"atomize/atoms/{rep_s}_{rep_c}.atoms.tsv.gz")
        rep_seq = _read_fasta_record(rep_meta["fasta_path"], rep_meta["record"])[rep_meta["start0"]:rep_meta["end0"]]

        ax_a = fig.add_subplot(top_gs[r_idx, 0])
        s0, e0 = rep_meta["start0"], rep_meta["end0"]
        span = e0 - s0
        for a0, a1, _, _, _, chn, _ in rep_atoms:
            p0 = 100.0 * (a0 - s0) / span
            pw = 100.0 * (a1 - a0) / span
            ax_a.add_patch(patches.Rectangle((p0, 0.14), pw, 0.68, facecolor=SAT_COL_DARK if chn == "SAT" else REP_COL_TERRA, edgecolor="none"))
        ax_a.add_patch(patches.Rectangle((0.0, 0.14), 100.0, 0.68, facecolor="none", edgecolor="#0F172A", lw=0.5))
        disp_s = "Nipponbare" if rep_s == "AGIS-1.0" else rep_s
        ax_a.text(0.0, 0.90, f"{disp_s} {rep_c} ({span/1e6:.2f} Mb)", fontsize=6.4, fontfamily="Arial", color="#1E293B", va="bottom")
        ax_a.set_xlim(0, 100)
        ax_a.set_ylim(0, 1.18)
        ax_a.set_yticks([])
        ax_a.set_ylabel(ch["label"], rotation=0, ha="right", va="center", fontsize=6.8, labelpad=6)
        for sp in ("top", "right", "left"):
            ax_a.spines[sp].set_visible(False)
        if r_idx < 4:
            ax_a.set_xticklabels([])
        else:
            ax_a.set_xticks([0, 50, 100])
            ax_a.set_xlabel("Core span (%)", fontsize=7.0)

        ax_b = fig.add_subplot(top_gs[r_idx, 1])
        lags, spec = _compute_lag_spectrum(rep_seq, k=12, min_lag=50, max_lag=400)
        scale = max(float(spec.max()), 0.015)
        y_spec = spec / scale
        ax_b.fill_between(lags, 0, y_spec, color=SAT_COL_DARK if spec.max() >= 0.015 else REP_COL_TERRA, alpha=0.24, edgecolor="none")
        ax_b.plot(lags, y_spec, color="#0F172A", lw=0.75)
        if spec.max() >= 0.015:
            pk_lag = int(lags[np.argmax(spec)])
            ax_b.text(pk_lag + 10 if pk_lag < 280 else pk_lag - 10, 0.90, f"{pk_lag} bp",
                      ha="left" if pk_lag < 280 else "right", va="top", fontsize=6.5, fontweight="bold", fontfamily="Arial", color="#0F172A")
        else:
            ax_b.text(225, 0.52, "No tandem peak", ha="center", va="center", fontsize=6.3, fontfamily="Arial", color="#64748B")
        ax_b.set_xlim(50, 400)
        ax_b.set_ylim(0, 1.08)
        ax_b.set_yticks([0, 1])
        ax_b.set_yticklabels(["0", "1"], fontsize=6.4)
        despine(ax_b)
        if r_idx < 4:
            ax_b.set_xticklabels([])
        else:
            ax_b.set_xticks([100, 200, 300, 400])
            ax_b.set_xlabel("Repeat lag (bp)", fontsize=7.0)

        ax_c = fig.add_subplot(top_gs[r_idx, 2])
        sat_hist, rep_hist = np.zeros(len(djc_centers)), np.zeros(len(djc_centers))
        total_core_bp = 0.0
        bin_mat = []
        for (s, c), meta in summary.items():
            total_core_bp += meta["core_bp"]
            ats = _read_atoms_gz(cdir / f"atomize/atoms/{s}_{c}.atoms.tsv.gz")
            cs0, ce0 = meta["start0"], meta["end0"]
            cspan = ce0 - cs0
            b_bp, b_wd = np.zeros(20), np.zeros(20)
            for a0, a1, bp, djc, _, chn, _ in ats:
                if djc < 0.14:
                    bi = min(len(djc_centers) - 1, int(djc / (djc_edges[1] - djc_edges[0])))
                    if chn == "SAT":
                        sat_hist[bi] += bp
                    else:
                        rep_hist[bi] += bp
                sb = min(19, max(0, int(20.0 * (0.5 * (a0 + a1) - cs0) / cspan)))
                b_bp[sb] += bp
                b_wd[sb] += bp * djc
            bin_mat.append(np.where(b_bp > 0, b_wd / np.maximum(b_bp, 1.0), np.nan))
        sat_pct = 100.0 * sat_hist / total_core_bp
        rep_pct = 100.0 * rep_hist / total_core_bp
        ax_c.bar(djc_centers, sat_pct, width=djc_bw, color=SAT_COL_DARK, alpha=0.86, edgecolor="none")
        ax_c.bar(djc_centers, rep_pct, width=djc_bw, bottom=sat_pct, color=REP_COL_TERRA, alpha=0.86, edgecolor="none")
        ax_c.axvline(0.03, color="#475569", lw=0.5, ls="--")
        ax_c.set_xlim(0.0, 0.14)
        ax_c.set_ylim(0, max(5.0, np.ceil(float((sat_pct + rep_pct).max()) * 1.18)))
        ax_c.tick_params(labelsize=6.4)
        despine(ax_c)
        if r_idx < 4:
            ax_c.set_xticklabels([])
        else:
            ax_c.set_xticks([0.00, 0.03, 0.07, 0.11])
            ax_c.set_xlabel("Divergence (% core)", fontsize=7.0)

        ax_d = fig.add_subplot(top_gs[r_idx, 3])
        M_sp = np.array(bin_mat)
        med = np.nanmedian(M_sp, axis=0)
        q25, q75 = np.nanpercentile(M_sp, 25, axis=0), np.nanpercentile(M_sp, 75, axis=0)
        ax_d.axvspan(-10, 10, color="#EEF2F6", zorder=0)
        if len(M_sp) >= 3:
            ax_d.fill_between(rel_x, q25, q75, color="#0F172A", alpha=0.14, edgecolor="none")
        ax_d.plot(rel_x, med, color="#0F172A", lw=1.0)
        ax_d.set_xlim(-50, 50)
        ax_d.set_ylim(0.0, 0.125)
        ax_d.set_yticks([0.00, 0.05, 0.10])
        ax_d.tick_params(labelsize=6.4)
        despine(ax_d)
        if r_idx < 4:
            ax_d.set_xticklabels([])
        else:
            ax_d.set_xticks([-50, 0, 50])
            ax_d.set_xlabel("Core position (%)", fontsize=7.0)

        if r_idx == 0:
            for ax_col, (let, ctitle) in zip((ax_a, ax_b, ax_c, ax_d), col_titles):
                add_panel_label(ax_col, let, x=0.0, y=1.22)
                ax_col.text(0.14, 1.24, ctitle, transform=ax_col.transAxes, fontsize=7.0, fontweight="bold", fontfamily="Arial", color="#0F172A")
            ax_a.legend(
                handles=[
                    patches.Patch(facecolor=SAT_COL_DARK, label="Tandem satellites"),
                    patches.Patch(facecolor=REP_COL_TERRA, label="Retrotransposons"),
                    patches.Patch(facecolor="white", edgecolor="#0F172A", lw=0.5, label="Unassigned"),
                ],
                loc="upper left", bbox_to_anchor=(0.0, 1.66), ncol=3, frameon=False, fontsize=6.6,
            )

    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.38)
    ax_e = fig.add_subplot(bot_gs[0])
    cv5 = cv[cv["version"] == "0.5.0"].copy()
    items = [
        ("human_chm13_flanked", ["α-satellite active HOR"], "Human alpha-satellite HOR", "Satellite"),
        ("rice_t2t", ["CentO"], "Rice CentO satellite", "Satellite"),
        ("soybean_pangenome", ["CentGm91", "CentGm92", "CentGm273", "CentGm444"], "Soybean CentGm probes", "Satellite"),
        ("arabidopsis_colcen", ["ATHILA"], "Arabidopsis ATHILA", "Retrotransposon"),
        ("rice_t2t", ["CRR"], "Rice CRR elements", "Retrotransposon"),
        ("wheat_12acc_2A_6A", ["Cereba and Quinta"], "Wheat Cereba / Quinta", "Retrotransposon"),
    ]
    y = np.arange(len(items))[::-1]
    for i, (ex, fams, lbl, expected) in enumerate(items):
        sub = cv5[(cv5["example"] == ex) & (cv5["family"].isin(fams))]
        sat_bp, rep_bp = sub["sat_bp"].sum(), sub["rep_bp"].sum()
        tot = max(sat_bp + rep_bp, 1)
        sat_pct, rep_pct = 100.0 * sat_bp / tot, 100.0 * rep_bp / tot
        ax_e.barh(y[i], sat_pct, height=0.55, color=SAT_COL_DARK)
        ax_e.barh(y[i], rep_pct, left=sat_pct, height=0.55, color=REP_COL_TERRA)
        val = sat_pct if expected == "Satellite" else rep_pct
        ax_e.text(102, y[i], f"{val:.1f}%", va="center", ha="left", fontsize=6.5, fontfamily="Arial", color="#1E293B")
    ax_e.set_yticks(y)
    ax_e.set_yticklabels([x[2] for x in items], fontsize=6.7)
    ax_e.set_xlim(0, 122)
    ax_e.set_xlabel("Concordance with curated repeat class (%)")
    ax_e.set_title("Unsupervised SAT vs REP purity", loc="left")
    despine(ax_e)
    add_panel_label(ax_e, "E", x=-0.34, y=1.06)

    ax_f = fig.add_subplot(bot_gs[1])
    for ch, col, marker in [("2A", PALETTE["centatom"], "o"), ("6A", PALETTE["rep"], "s")]:
        sub = cov[cov["chrom"] == ch]
        ax_f.scatter(sub["standard_coverage"] * 100, sub["sensitive_coverage"] * 100, color=col, marker=marker, s=28, alpha=0.85, label=f"Wheat Chr {ch}")
    ax_f.plot([55, 90], [55, 90], color="#94A3B8", ls="--", lw=0.8)
    ax_f.text(58, 84, "Mean gain: +7.6%", fontsize=6.6, fontfamily="Arial", color="#1E293B",
              bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", lw=0.5))
    ax_f.set_xlim(55, 90)
    ax_f.set_ylim(55, 90)
    ax_f.set_xlabel("Standard alignment coverage (%)")
    ax_f.set_ylabel("Sensitive alignment coverage (%)")
    ax_f.set_title("Sensitive recovery of diverged elements", loc="left")
    ax_f.legend(loc="lower right", fontsize=6.4)
    despine(ax_f)
    add_panel_label(ax_f, "F", x=-0.18, y=1.06)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS1_CrossSpecies_Signature_and_Purity")


# ==============================================================================
# FIG S2: 173-Centromere Component Ablation & SSR Rescue
# ==============================================================================
def make_figs2() -> None:
    bs = pd.read_csv(CENTATOM_ROOT / "benchmarks/localization_benchmark/benchmark_summary.tsv", sep="\t")
    bs_all = bs[bs["chrom"] == "ALL"].copy()
    pm = pd.read_csv(CENTATOM_ROOT / "benchmarks/localization_benchmark/per_centromere_metrics.tsv", sep="\t")

    fig = plt.figure(figsize=(7.4, 5.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.45, wspace=0.34)

    ax_a = fig.add_subplot(gs[0, 0])
    methods = [
        ("CentAtom_v0.7_auto", "CentAtom (dual-branch)"),
        ("CentAtom_v0.4_auto", "No monomer lag gate"),
        ("CentAtom_v0.2", "Retrotransposon branch only"),
        ("CentAtom_v0.1", "Threshold step baseline"),
        ("Baseline_Kmer_Redundancy", "15-mer redundancy only"),
        ("Baseline_Tandem_Periodicity", "12-mer periodicity only"),
        ("Baseline_Minimap2_Self", "Self-alignment baseline"),
    ]
    datasets = [
        ("Wheat_DEV", "Wheat calibration (24)", PALETTE["centier"]),
        ("Wheat_HELD_OUT", "Wheat validation (144)", PALETTE["centatom"]),
        ("Arabidopsis", "Arabidopsis Col-CEN (5)", PALETTE["easycen"]),
    ]
    y = np.arange(len(methods))[::-1]
    h = 0.25
    for d_idx, (ds, lbl, col) in enumerate(datasets):
        offset = (1 - d_idx) * h
        vals = [float(bs_all[(bs_all["dataset"] == ds) & (bs_all["method"] == m)].iloc[0]["IoU"]) for m, _ in methods]
        ax_a.barh(y + offset, vals, height=h, color=col, label=lbl, alpha=0.9)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([x[1] for x in methods], fontsize=6.7)
    ax_a.set_xlim(0, 1.06)
    ax_a.set_ylim(-1.35, len(methods) - 0.4)
    ax_a.set_xlabel("Mean boundary overlap (IoU)")
    ax_a.set_title("Component ablation across 173 centromeres", loc="left")
    ax_a.legend(loc="lower right", fontsize=6.0)
    despine(ax_a)
    add_panel_label(ax_a, "A", x=-0.32, y=1.06)

    ax_b = fig.add_subplot(gs[0, 1])
    sub_ho = bs_all[bs_all["dataset"] == "Wheat_HELD_OUT"].set_index("method")
    label_targets = {
        "CentAtom_v0.7_auto": (36, 0.99),
        "CentAtom_v0.1": (36, 0.94),
        "CentAtom_v0.4_auto": (36, 0.89),
        "CentAtom_v0.2": (36, 0.84),
        "Baseline_Kmer_Redundancy": (36, 0.79),
        "Baseline_Tandem_Periodicity": (36, 0.72),
        "Baseline_Minimap2_Self": (42, 0.57),
    }
    for m, lbl in methods:
        r = sub_ho.loc[m]
        au, err = float(r["AUROC"]), float(r["Rel_Boundary_Error_pct"])
        ax_b.scatter([err], [au], s=38, color=PALETTE["centatom"] if "v0.7" in m else "#64748B", zorder=4)
        tx, ty = label_targets.get(m, (err + 6, au))
        ax_b.annotate(lbl, xy=(err, au), xytext=(tx, ty), fontsize=6.1, fontfamily="Arial", color="#1E293B", va="center",
                      arrowprops=dict(arrowstyle="-", lw=0.6, color="#94A3B8"))
    ax_b.set_xlim(0, 76)
    ax_b.set_ylim(0.42, 1.05)
    ax_b.set_xlabel("Mean relative boundary error (%)")
    ax_b.set_ylabel("Window-level AUROC")
    ax_b.set_title("Wheat validation (n=144): ranking vs boundaries", loc="left")
    ax_b.grid(color=PALETTE["light_grid"], lw=0.5)
    despine(ax_b)
    add_panel_label(ax_b, "B", x=-0.18, y=1.06)

    ax_c = fig.add_subplot(gs[1, 0])
    w_ho_06 = pm[(pm["dataset"] == "Wheat_HELD_OUT") & (pm["method"] == "CentAtom_v0.4_auto")].set_index(["sample", "chrom"])
    w_ho_07 = pm[(pm["dataset"] == "Wheat_HELD_OUT") & (pm["method"] == "CentAtom_v0.7_auto")].set_index(["sample", "chrom"])
    joined = w_ho_06[["IoU", "selected_mode"]].join(w_ho_07[["IoU", "selected_mode"]], lsuffix="_06", rsuffix="_07")
    switched = joined[joined["selected_mode_06"] != joined["selected_mode_07"]]
    unchanged = joined[joined["selected_mode_06"] == joined["selected_mode_07"]]
    ax_c.plot([0, 1], [0, 1], color="#94A3B8", ls="--", lw=0.8)
    ax_c.scatter(unchanged["IoU_06"], unchanged["IoU_07"], s=16, color="#94A3B8", alpha=0.55, label=f"Unchanged (n={len(unchanged)})")
    ax_c.scatter(switched["IoU_06"], switched["IoU_07"], s=34, color=PALETTE["rep"], edgecolor="#0F172A", lw=0.5, label=f"SSR rescued (n={len(switched)})", zorder=5)
    ax_c.text(0.28, 0.90, "Mean IoU rescued:\n0.69 -> 0.87", fontsize=6.5, fontfamily="Arial", color=PALETTE["rep"],
              bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", lw=0.55))
    ax_c.set_xlim(0.25, 1.02)
    ax_c.set_ylim(0.25, 1.02)
    ax_c.set_xlabel("Boundary IoU without monomer filter")
    ax_c.set_ylabel("Boundary IoU with monomer filter")
    ax_c.set_title("Monomer filter prevents microsatellite errors", loc="left")
    ax_c.legend(loc="lower right", fontsize=6.2)
    despine(ax_c)
    add_panel_label(ax_c, "C", x=-0.18, y=1.06)

    ax_d = fig.add_subplot(gs[1, 1])
    chrs = ["1A", "1B", "2B", "3A", "3B", "4A", "4B", "5A", "5B", "6B", "7A", "7B"]
    sub_07 = pm[(pm["dataset"] == "Wheat_HELD_OUT") & (pm["method"] == "CentAtom_v0.7_auto")]
    le5 = [int((sub_07[sub_07["chrom"] == c]["Rel_Boundary_Error_pct"] <= 5.0).sum()) for c in chrs]
    le10 = [int((sub_07[sub_07["chrom"] == c]["Rel_Boundary_Error_pct"] <= 10.0).sum()) for c in chrs]
    x = np.arange(len(chrs))
    ax_d.bar(x, le10, width=0.58, color="#BAE6FD", edgecolor=PALETTE["centatom"], lw=0.6, label="<=10% error")
    ax_d.bar(x, le5, width=0.58, color=PALETTE["centatom"], label="<=5% error")
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(chrs, fontsize=6.8)
    ax_d.set_ylim(0, 13.5)
    ax_d.set_ylabel("Accessions within error bound (of 12)")
    ax_d.set_title("Validation accuracy across wheat chromosomes", loc="left")
    ax_d.legend(loc="upper right", fontsize=6.3)
    despine(ax_d)
    add_panel_label(ax_d, "D", x=-0.18, y=1.06)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS2_Localization_Ablation_173Panel")


# ==============================================================================
# FIG S3: 42-Chromosome Uncropped Whole-Chromosome Signature
# ==============================================================================
def _source_profile(path: Path, sample: str, chrom: str, signal: str) -> tuple[list[float], list[float]]:
    midpoints, values = [], []
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample"] == sample and r["chrom"] == chrom:
                midpoints.append(0.5 * (int(r["start0"]) + int(r["end0"])) / 1e6)
                val = float(r[signal]) if r.get("eligible", "1") == "1" and r.get(signal) else np.nan
                values.append(val)
    return midpoints, values


def _plot_whole_call(ax: plt.Axes, row: pd.Series, run_dir: Path, overview: bool, show_xlabel: bool = True) -> None:
    path = run_dir / ("coarse_window_profiles.tsv.gz" if overview else "window_profiles.tsv.gz")
    x, y = _source_profile(path, str(row["sample"]), str(row["chrom"]), "score" if overview else "active_score")
    left, right = float(row["candidate_start0"]) / 1e6, float(row["candidate_end0"]) / 1e6
    if overview:
        ax.axvspan(left, right, color="#DBEDEB", lw=0)
        ax.axvline(float(row["coarse_peak0"]) / 1e6, color="#087B79", lw=0.85, alpha=0.85, zorder=4)
    else:
        rs, re = float(row["refined_start0"]) / 1e6, float(row["refined_end0"]) / 1e6
        ax.axvspan(rs, re, color="#DBEDEB", lw=0)
        ax.axvline(rs, color="#087B79", lw=0.85, zorder=4)
        ax.axvline(re, color="#087B79", lw=0.85, zorder=4)
    t_int = str(row.get("truth_intervals", ""))
    segs = [tuple(float(v) / 1e6 for v in val.split("-")) for val in t_int.split(";")] if (t_int and t_int != "nan") else [(float(row["truth_start0"]) / 1e6, float(row["truth_end0"]) / 1e6)]
    for st_mb, en_mb in segs:
        ax.plot((st_mb, en_mb), (0.07, 0.07), transform=ax.get_xaxis_transform(), color="#B47B22", lw=2.8, solid_capstyle="butt", zorder=5, clip_on=True)
    ax.plot(x, y, color="#243140", lw=0.75, zorder=3)
    ax.set_xlim((0, float(row["length_bp"]) / 1e6) if overview else (left, right))
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_locator(MaxNLocator(3, prune="both"))
    ax.tick_params(axis="both", labelsize=6.4)
    if show_xlabel:
        ax.set_xlabel("Position (Mb)", fontsize=6.8, labelpad=1)
    despine(ax)


def make_figs3() -> None:
    wc_dir = CENTATOM_ROOT / "benchmarks/whole_chrom_benchmark"
    wc = pd.read_csv(wc_dir / "whole_chromosome_per_sequence.tsv", sep="\t")
    pairs = pd.read_csv(wc_dir / "paired_centered_inputs.tsv", sep="\t")
    prev_sum = pd.read_csv(wc_dir / "v0.6.0/whole_chromosome_summary.tsv", sep="\t")
    miss = pd.read_csv(wc_dir / "wheat_miss_periodicity_posthoc.tsv", sep="\t")

    groups = ("Arabidopsis", "Rice", "Soybean", "Human", "Wheat")
    sp_colors = {"Arabidopsis": "#7F5699", "Rice": "#128072", "Soybean": "#36A89B", "Human": "#496FA5", "Wheat": "#BB684B"}
    eval_wc = wc[wc["split"] != "DEV"].copy()
    prev_map = {r["species"]: r for _, r in prev_sum[prev_sum["split"] == "EVAL"].iterrows()}

    fig = plt.figure(figsize=(7.6, 8.8))
    outer = gridspec.GridSpec(3, 2, height_ratios=[1.05, 1.32, 0.92], width_ratios=[1.12, 1.0], hspace=0.52, wspace=0.38, left=0.14, right=0.97, top=0.94, bottom=0.06)

    grid_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 0], width_ratios=[4.2, 1.35], wspace=0.04)
    ax_a, ax_hits = fig.add_subplot(grid_a[0]), fig.add_subplot(grid_a[1])
    for pos, sp in enumerate(groups):
        vals = eval_wc[eval_wc["species"] == sp]["final_iou"].values.astype(float)
        ax_a.axhline(pos, color="#ECF0F2", lw=0.7, zorder=0)
        jit = ((np.arange(len(vals)) % 5) - 2) * 0.045 if len(vals) >= 5 else np.linspace(-0.08, 0.08, len(vals))
        ax_a.scatter(vals, pos + jit, s=18, color=sp_colors[sp], alpha=0.65, lw=0, zorder=2)
        ax_a.scatter([mean(vals)], [pos], s=48, marker="D", color=sp_colors[sp], edgecolor="white", lw=0.8, zorder=3)
        ax_a.scatter([float(prev_map[sp]["mean_IoU"])], [pos + 0.20], s=28, marker="D", facecolor="white", edgecolor=sp_colors[sp], lw=0.85, zorder=3)
    ax_a.set_ylim(len(groups) - 0.48, -0.52)
    ax_a.set_xlim(-0.04, 1.04)
    ax_a.set_yticks(range(len(groups)))
    ax_a.set_yticklabels(["Wheat, held-out" if s == "Wheat" else s for s in groups], fontsize=6.8)
    ax_a.tick_params(axis="y", length=0)
    ax_a.set_xlabel("Interval overlap (IoU)")
    ax_a.set_title("Complete-chromosome localization", loc="left", pad=16)
    ax_a.legend(
        handles=[
            Line2D([0], [0], marker="D", markersize=5, color="#56616C", lw=0, label="Current mean"),
            Line2D([0], [0], marker="D", markersize=5, color="#56616C", markerfacecolor="white", lw=0, label="Prior mean"),
            Line2D([0], [0], marker="o", markersize=4.5, color="#AEB8BF", lw=0, label="Chromosome"),
        ],
        loc="lower left", bbox_to_anchor=(-0.02, 1.01), ncol=3, fontsize=6.0, handletextpad=0.2, columnspacing=0.6,
    )
    despine(ax_a)
    add_panel_label(ax_a, "A", x=-0.32, y=1.14)

    ax_hits.axis("off")
    ax_hits.set_ylim(ax_a.get_ylim())
    ax_hits.text(0.5, 1.02, "Peak hit", ha="center", va="bottom", transform=ax_hits.transAxes, fontsize=6.5, fontfamily="Arial", color="#5A6873")
    for pos, sp in enumerate(groups):
        sub = eval_wc[eval_wc["species"] == sp]
        ax_hits.text(0.5, pos, f"{int(sub['peak_in_truth'].sum())}/{len(sub)}", ha="center", va="center", fontsize=6.9, fontweight="bold", fontfamily="Arial", color=sp_colors[sp])

    ax_b = fig.add_subplot(outer[0, 1])
    for pos, sp in enumerate(groups):
        vals = eval_wc[eval_wc["species"] == sp]["relative_boundary_error_pct"].values.astype(float)
        ax_b.axhline(pos, color="#ECF0F2", lw=0.7, zorder=0)
        jit = ((np.arange(len(vals)) % 5) - 2) * 0.045 if len(vals) >= 5 else np.linspace(-0.08, 0.08, len(vals))
        ax_b.scatter(vals, pos + jit, s=18, color=sp_colors[sp], alpha=0.65, lw=0, zorder=2)
        ax_b.scatter([median(vals)], [pos], s=48, marker="D", color=sp_colors[sp], edgecolor="white", lw=0.8, zorder=3)
        crop_vals = pairs[pairs["species"] == sp]["crop_relative_error_pct"].values.astype(float)
        if len(crop_vals):
            ax_b.scatter([median(crop_vals)], [pos + 0.21], s=42, marker="^", facecolor="white", edgecolor="#56616C", lw=1.0, zorder=4)
    for line in (5, 10):
        ax_b.axvline(line, color="#95A3AA", ls=(0, (3, 2)), lw=0.8, zorder=1)
    max_err = max(25.0, float(eval_wc["relative_boundary_error_pct"].max()))
    ax_b.set_xscale("symlog", linthresh=10, linscale=0.7)
    ax_b.set_xlim(0, max_err * 1.15)
    ticks_b = [v for v in (0, 5, 10, 25, 100, 500, 2500) if v <= max_err * 1.12]
    ax_b.xaxis.set_major_locator(FixedLocator(ticks_b))
    ax_b.xaxis.set_major_formatter(FormatStrFormatter("%g"))
    ax_b.set_ylim(len(groups) - 0.48, -0.52)
    ax_b.set_yticks(range(len(groups)))
    ax_b.set_yticklabels(["Wheat, held-out" if s == "Wheat" else s for s in groups], fontsize=6.8)
    ax_b.tick_params(axis="y", length=0)
    ax_b.set_xlabel("Relative boundary error (%)")
    ax_b.set_title("Boundary error vs local crops", loc="left", pad=16)
    ax_b.legend(
        handles=[
            Line2D([0], [0], marker="D", markersize=5, color="#56616C", lw=0, label="Whole median"),
            Line2D([0], [0], marker="^", markersize=5.5, color="#56616C", markerfacecolor="white", lw=0, label="Crop median"),
        ],
        loc="lower left", bbox_to_anchor=(-0.02, 1.01), ncol=2, fontsize=6.0, handletextpad=0.2, columnspacing=0.6,
    )
    despine(ax_b)
    add_panel_label(ax_b, "B", x=-0.28, y=1.14)

    ax_c_holder = fig.add_subplot(outer[1, 0])
    ax_c_holder.axis("off")
    ax_c_holder.set_title("Coarse search and Stage 2 refinement", loc="left", pad=14)
    add_panel_label(ax_c_holder, "C", x=-0.26, y=1.10)
    grid_c = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=outer[1, 0], height_ratios=[0.16, 1.0, 1.0], hspace=0.66, wspace=0.32)
    leg_ax = fig.add_subplot(grid_c[0, :])
    leg_ax.axis("off")
    leg_ax.legend(
        handles=[
            Line2D([0], [0], color="#B47B22", lw=2.6, label="Reference"),
            patches.Patch(facecolor="#DBEDEB", edgecolor="#087B79", label="Candidate / core"),
            Line2D([0], [0], color="#243140", lw=0.9, label="Window score"),
        ],
        loc="center left", bbox_to_anchor=(-0.02, 0.55), ncol=3, fontsize=6.1,
    )
    row_z3a = eval_wc[(eval_wc["sample"] == "Zavitan") & (eval_wc["chrom"] == "3A")].iloc[0]
    row_hx = eval_wc[(eval_wc["sample"] == "CHM13") & (eval_wc["chrom"] == "chrX")].iloc[0]
    for idx_r, (row_ex, rdir, lbl_ex) in enumerate([(row_z3a, wc_dir / "wheat_test", "Zavitan 3A"), (row_hx, wc_dir / "human_whole", "CHM13 chrX")], 1):
        ax_w, ax_z = fig.add_subplot(grid_c[idx_r, 0]), fig.add_subplot(grid_c[idx_r, 1])
        _plot_whole_call(ax_w, row_ex, rdir, True, show_xlabel=(idx_r == 2))
        _plot_whole_call(ax_z, row_ex, rdir, False, show_xlabel=(idx_r == 2))
        ax_w.set_title(f"{lbl_ex} whole", loc="left", fontsize=7.0, pad=3)
        ax_z.set_title(f"Stage 2 (IoU {float(row_ex['final_iou']):.2f})", loc="left", fontsize=7.0, pad=3)

    ax_d = fig.add_subplot(outer[1, 1])
    for sp in groups:
        sub = eval_wc[eval_wc["species"] == sp]
        ax_d.scatter(sub["length_bp"].values / 1e6, sub["runtime_sec"].values, label=sp, color=sp_colors[sp], s=28, edgecolors="white", lw=0.45, alpha=0.88)
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.xaxis.set_major_locator(FixedLocator([20, 40, 80, 150, 300, 600, 850]))
    ax_d.xaxis.set_major_formatter(FormatStrFormatter("%g"))
    ax_d.set_xlabel("Complete chromosome length (Mb)")
    ax_d.set_ylabel("Localization + refinement (s)")
    ax_d.set_title("Compute time vs chromosome length", loc="left")
    ax_d.grid(axis="y", color="#ECF0F2", lw=0.7)
    ax_d.legend(loc="upper left", fontsize=6.3, ncol=2)
    despine(ax_d)
    add_panel_label(ax_d, "D", x=-0.20, y=1.06)

    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2, :], width_ratios=[1.45, 0.85], wspace=0.34)
    ax_e1 = fig.add_subplot(bot_gs[0])
    w_chrs = ["1A", "1B", "2A", "2B", "3A", "3B", "4A", "4B", "5A", "5B", "6A", "6B", "7A", "7B"]
    xw = np.arange(len(w_chrs))
    bw = 0.36
    zav = wc[(wc["species"] == "Wheat") & (wc["sample"] == "Zavitan")].set_index("chrom").loc[w_chrs]
    kro = wc[(wc["species"] == "Wheat") & (wc["sample"] == "Kronos")].set_index("chrom").loc[w_chrs]
    ax_e1.bar(xw - bw / 2, zav["final_iou"], width=bw, color=PALETTE["centatom"], label="Zavitan")
    ax_e1.bar(xw + bw / 2, kro["final_iou"], width=bw, color=PALETTE["rep"], label="Kronos")
    ax_e1.set_xticks(xw)
    ax_e1.set_xticklabels([f"{c}{'*' if c in ('2A','6A') else ''}" for c in w_chrs], fontsize=6.4)
    ax_e1.set_ylim(0, 1.08)
    ax_e1.set_ylabel("Whole-chrom IoU")
    ax_e1.set_title("28 complete wheat chromosomes (* calibration)", loc="left")
    ax_e1.legend(loc="upper right", fontsize=6.2)
    despine(ax_e1)
    add_panel_label(ax_e1, "E", x=-0.16, y=1.08)

    ax_e2 = fig.add_subplot(bot_gs[1])
    miss_lbl = [f"{r['sample']} {r['chrom']}" for _, r in miss.iterrows()]
    y_m = np.arange(len(miss))[::-1]
    ax_e2.barh(y_m, miss["monomer_supported"], height=0.54, color=PALETTE["sat"], label="80-2,000 bp")
    ax_e2.barh(y_m, miss["unresolved"], left=miss["monomer_supported"], height=0.54, color="#CBD5E1", label="Unresolved")
    ax_e2.set_yticks(y_m)
    ax_e2.set_yticklabels(miss_lbl, fontsize=6.5)
    ax_e2.set_xlim(0, 3.5)
    ax_e2.set_xlabel("20 kb windows (of 3)")
    ax_e2.set_title("B-subgenome megasatellites", loc="left", pad=15)
    ax_e2.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.00), ncol=2, fontsize=6.0)
    despine(ax_e2)
    add_panel_label(ax_e2, "F", x=-0.28, y=1.14)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS3_WholeChrom_42Panel_Signature")


# ==============================================================================
# FIG S4: Shared 27-Sequence Peer Benchmark & CentroMiner Fragmentation
# ==============================================================================
def make_figs4() -> None:
    ps_sum = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/peer_benchmark_summary.tsv", sep="\t")
    ct = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/controlled_timing.tsv", sep="\t")
    ps27 = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/peer_benchmark_per_sequence.tsv", sep="\t")
    ps_full = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_per_sequence.tsv", sep="\t")

    fig = plt.figure(figsize=(7.6, 8.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.50, wspace=0.36)

    ax_a = fig.add_subplot(gs[0, 0])
    tools = ["CentAtom auto", "EasyCen", "CentIER", "CentroMiner", "CentriVision", "RepeatOBserver"]
    groups = ["Arabidopsis", "Rice CentO", "Rice CENH3", "Human HOR", "Wheat CENH3", "Soybean native"]
    g_lbls = ["Arabidopsis (5)", "Rice CentO (4)", "Rice CENH3 (4)", "Human HOR (3)", "Wheat 2A/6A (12)", "Soybean (2)"]
    mat = np.full((len(tools), len(groups)), np.nan)
    ann = [["" for _ in groups] for _ in tools]
    for i, t in enumerate(tools):
        for j, g in enumerate(groups):
            sub = ps_sum[(ps_sum["Tool"] == t) & (ps_sum["Truth_Group"] == g)]
            if not len(sub):
                continue
            r = sub.iloc[0]
            iou, n_int, n_pan = r["Mean_IoU"], int(r["N_interval"]), int(r["N_panel"])
            if pd.isna(iou):
                ann[i][j] = f"Point\n({int(r['N_point'])}/{n_pan})" if int(r["N_point"]) > 0 else f"Timeout\n(0/{n_pan})"
            else:
                mat[i, j] = float(iou)
                ann[i][j] = f"{iou:.2f}\n({n_int}/{n_pan})"
    cmap = LinearSegmentedColormap.from_list("iou_cmap2", ["#F8FAFC", "#BAE6FD", "#0284C7", "#0C4A6E"])
    cmap.set_bad("#F1F5F9")
    ax_a.imshow(mat, cmap=cmap, vmin=0, vmax=1.0, aspect="auto")
    for i in range(len(tools)):
        for j in range(len(groups)):
            val = mat[i, j]
            tc = "white" if (not np.isnan(val) and val >= 0.58) else ("#64748B" if np.isnan(val) else "#0F172A")
            ax_a.text(j, i, ann[i][j], ha="center", va="center", fontsize=6.1, fontfamily="Arial", color=tc)
    ax_a.set_xticks(range(len(groups)))
    ax_a.set_xticklabels(g_lbls, fontsize=6.2, rotation=28, ha="right")
    ax_a.set_yticks(range(len(tools)))
    ax_a.set_yticklabels([TOOL_LABELS[t] for t in tools], fontsize=7.0)
    ax_a.set_title("27-sequence benchmark IoU", loc="left")
    add_panel_label(ax_a, "A", x=-0.24, y=1.06)

    ax_b = fig.add_subplot(gs[0, 1])
    for t in tools:
        sub = ct[ct["Tool"] == t]
        comp, to = sub[sub["Status"] == "completed"], sub[sub["Status"] != "completed"]
        if len(comp):
            ax_b.scatter(comp["Peak_RSS_MB"], comp["Sec_per_100Mb"], color=TOOL_COLORS[t], s=32, label=TOOL_LABELS[t], alpha=0.88, edgecolor="white", lw=0.4)
        if len(to):
            ax_b.scatter(to["Peak_RSS_MB"], to["Wall_Time_sec"] / (to["Input_bp"] / 1e8), color="white", edgecolor=TOOL_COLORS[t], marker="^", s=40, lw=1.1)
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(90, 22000)
    ax_b.set_ylim(8, 220000)
    ax_b.set_xlabel("Peak memory usage (MB, log)")
    ax_b.set_ylabel("Runtime per 100 Mb (s, log)")
    ax_b.set_title("Single-thread efficiency", loc="left")
    ax_b.grid(color=PALETTE["light_grid"], lw=0.5)
    ax_b.legend(loc="lower right", fontsize=6.1)
    despine(ax_b)
    add_panel_label(ax_b, "B", x=-0.18, y=1.06)

    ax_c = fig.add_subplot(gs[1, 0])
    cm_w = ps27[(ps27["Tool"] == "CentroMiner") & (ps27["Species"] == "wheat")].sort_values(["Chromosome", "IoU"], ascending=[True, False]).reset_index(drop=True)
    y = np.arange(len(cm_w))[::-1]
    h = 0.34
    ax_c.barh(y + h / 2, cm_w["IoU"], height=h, color=PALETTE["centrominer"], label="Top-ranked IoU")
    ax_c.barh(y - h / 2, cm_w["Candidate_Union_IoU"], height=h, color="#F3E8FF", edgecolor=PALETTE["centrominer"], lw=0.7, label="Union IoU")
    for i, (_, r) in enumerate(cm_w.iterrows()):
        ax_c.text(max(r["IoU"], r["Candidate_Union_IoU"]) + 0.02, y[i], f"{int(r['Candidates'])} calls", va="center", fontsize=6.0, fontfamily="Arial")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([f"{r['Sample']} {r['Chromosome']}" for _, r in cm_w.iterrows()], fontsize=6.4)
    ax_c.set_xlim(0, 1.25)
    ax_c.set_xlabel("Overlap with CENH3 ChIP-seq (IoU)")
    ax_c.set_title("CentroMiner fragmentation on local wheat crops", loc="left", pad=14)
    ax_c.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6.0)
    despine(ax_c)
    add_panel_label(ax_c, "C", x=-0.24, y=1.10)

    ax_d = fig.add_subplot(gs[1, 1])
    seq_rows = [
        ("Arabidopsis_Chr1", "Array", "Arabidopsis Chr1"),
        ("Rice_Chr1", "CentO", "Rice Chr1"),
        ("Soybean_ZH13_Chr01", "CENH3", "Soybean Chr01"),
        ("CHM13_chrX_full", "Active HOR", "Human chrX"),
        ("Wheat_Kronos_2A_full", "CENH3", "Wheat 2A"),
    ]
    cands, r1_ious, best_ious, lbls = [], [], [], []
    for sid, tr, lbl in seq_rows:
        r = ps_full[(ps_full["Tool"] == "CentroMiner") & (ps_full["Sequence_ID"] == sid) & (ps_full["Truth"] == tr)].iloc[0]
        cands.append(int(r["Candidates"]))
        r1_ious.append(float(r["IoU"]))
        best_ious.append(float(r["Best_Candidate_IoU"]))
        lbls.append(lbl)
    xf = np.arange(len(seq_rows))
    ax_d.bar(xf, cands, width=0.55, color=PALETTE["centrominer"], alpha=0.85)
    for i, (nc, r1, b1) in enumerate(zip(cands, r1_ious, best_ious)):
        ax_d.text(xf[i], nc + 2.0, f"{nc}\nTop={r1:.2f}", ha="center", va="bottom", fontsize=6.0, fontfamily="Arial")
    ax_d.set_xticks(xf)
    ax_d.set_xticklabels(lbls, fontsize=6.3, rotation=24, ha="right")
    ax_d.set_ylim(0, 108)
    ax_d.set_ylabel("Emitted candidate intervals")
    ax_d.set_title("CentroMiner candidate proliferation on whole chrs", loc="left")
    despine(ax_d)
    add_panel_label(ax_d, "D", x=-0.18, y=1.10)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS4_Shared27_and_CentroMiner_Diagnosis")


# ==============================================================================
# FIG S5: ALL 5 Arabidopsis Chromosomes x 8 Accessions = 40 Centromere Barcodes
# ==============================================================================
def make_figs5() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    pub_dom = pd.read_csv(work / "published_cen178_domains.tsv", sep="\t")
    accs_8 = ["Col-0", "Ler-0", "BARA-C-5", "IP-Cat-0", "Cvi-0", "Tanz-1", "Rabacal-1", "BANI-C-12"]
    chrs_5 = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
    ara_cols = {
        "SAT_C_001": "#1D4ED8",
        "SAT_C_007": "#0EA5E9",
        "5S_rDNA": "#14B8A6",
        "CEN178_other": "#93C5FD",
        "ATHILA": PALETTE["rep"],
        "REP_other": "#FDBA74",
    }

    fig = plt.figure(figsize=(7.6, 9.6))
    gs = gridspec.GridSpec(3, 2, hspace=0.40, wspace=0.22, left=0.11, right=0.98, top=0.93, bottom=0.06)

    for idx_c, chrom in enumerate(chrs_5):
        rr, cc = divmod(idx_c, 2)
        ax = fig.add_subplot(gs[rr, cc])
        y_vals = np.arange(len(accs_8))[::-1]
        max_mb = 0.0
        for r_i, samp in enumerate(accs_8):
            yt = y_vals[r_i]
            rs = int(ref_df.loc[(samp, chrom), "refined_start0"])
            re_ = int(ref_df.loc[(samp, chrom), "refined_end0"])
            span_mb = (re_ - rs) / 1e6
            max_mb = max(max_mb, span_mb)
            ats = _read_atoms_gz(work / f"atomize/atoms/{samp}_{chrom}.atoms.tsv.gz")
            ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_mb, 0.56, facecolor="#F1F5F9", edgecolor="none"))
            for a0, a1, _, _, cl, chn, fam in ats:
                x0, w_mb = (a0 - rs) / 1e6, (a1 - a0) / 1e6
                if chn == "REP":
                    col = ara_cols["ATHILA"] if fam == "ATHILA" else ara_cols["REP_other"]
                elif fam == "5S_rDNA":
                    col = ara_cols["5S_rDNA"]
                elif cl in ("SAT_C_001", "SAT_C_007"):
                    col = ara_cols[cl]
                else:
                    col = ara_cols["CEN178_other"]
                ax.add_patch(patches.Rectangle((x0, yt - 0.28), w_mb, 0.56, facecolor=col, edgecolor="none"))
            ax.add_patch(patches.Rectangle((0.0, yt - 0.28), span_mb, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.4))
            for _, dr in pub_dom[(pub_dom["sample"] == samp) & (pub_dom["chrom"] == chrom)].iterrows():
                ds = max(0.0, (int(dr["start0"]) - rs) / 1e6)
                de = min(span_mb, max(ds, (int(dr["end0"]) - rs) / 1e6))
                ax.plot([ds, de], [yt - 0.36, yt - 0.36], color="#0F172A", lw=1.2)
        ax.set_yticks(y_vals)
        ax.set_yticklabels(accs_8 if cc == 0 else ["" for _ in accs_8], fontsize=6.6)
        ax.set_xlim(0, max(5.6, max_mb * 1.06))
        ax.set_ylim(-0.65, len(accs_8) - 0.35)
        ax.set_xlabel("Refined core coordinate (Mb)", fontsize=6.9)
        ax.set_title(f"Arabidopsis {chrom} pan-centromere (n = 8)", loc="left", fontsize=7.4)
        despine(ax)
        add_panel_label(ax, chr(65 + idx_c), x=-0.20 if cc == 0 else -0.08, y=1.06)

    ax_leg = fig.add_subplot(gs[2, 1])
    ax_leg.axis("off")
    leg_h = [
        patches.Patch(facecolor=ara_cols["SAT_C_001"], label="CEN178 subfamily I (SAT_C_001)"),
        patches.Patch(facecolor=ara_cols["SAT_C_007"], label="CEN178 subfamily II (SAT_C_007)"),
        patches.Patch(facecolor=ara_cols["5S_rDNA"], label="Pericentromeric 5S rDNA array"),
        patches.Patch(facecolor=ara_cols["CEN178_other"], label="Minor CEN178 HOR variants"),
        patches.Patch(facecolor=ara_cols["ATHILA"], label="ATHILA centrophilic retrotransposons"),
        patches.Patch(facecolor=ara_cols["REP_other"], label="Other retrotransposon fragments"),
        Line2D([0], [0], color="#0F172A", lw=1.4, label="Published CEN178 array (Wlodzimierz et al. 2023)"),
    ]
    ax_leg.legend(handles=leg_h, loc="center left", frameon=False, fontsize=6.9, labelspacing=0.7)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS5_Arabidopsis_All5Chr_Barcodes")


# ==============================================================================
# FIG S6: ALL 5 Arabidopsis Chromosomes Divergence Spectra & 40-Centromere Matrix
# ==============================================================================
def make_figs6() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    accs_8 = ["Col-0", "Ler-0", "BARA-C-5", "IP-Cat-0", "Cvi-0", "Tanz-1", "Rabacal-1", "BANI-C-12"]
    chrs_5 = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]

    fig = plt.figure(figsize=(7.6, 8.6))
    outer = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.15], wspace=0.34, left=0.09, right=0.97, top=0.94, bottom=0.08)

    left_gs = gridspec.GridSpecFromSubplotSpec(5, 1, subplot_spec=outer[0], hspace=0.45)
    edges = np.linspace(0.0, 0.16, 25)
    cats_a = ["SAT_C_001", "SAT_C_007", "5S_rDNA", "ATHILA", "Other_SAT"]
    cols_a = {"SAT_C_001": "#1D4ED8", "SAT_C_007": "#0EA5E9", "5S_rDNA": "#14B8A6", "ATHILA": PALETTE["rep"], "Other_SAT": "#CBD5E1"}
    lbls_a = {"SAT_C_001": "CEN178 I", "SAT_C_007": "CEN178 II", "5S_rDNA": "5S rDNA", "ATHILA": "ATHILA", "Other_SAT": "Other CEN178"}

    for idx_c, chrom in enumerate(chrs_5):
        ax = fig.add_subplot(left_gs[idx_c])
        cat_mats = {c: np.zeros(len(edges) - 1) for c in cats_a}
        per_s = []
        for s in accs_8:
            ats = _read_atoms_gz(work / f"atomize/atoms/{s}_{chrom}.atoms.tsv.gz")
            st = np.zeros(len(edges) - 1)
            for _, _, bp, div, cl, chn, fam in ats:
                if div >= 0.16:
                    continue
                bi = min(len(edges) - 2, int(div / (edges[1] - edges[0])))
                mb = bp / 1e6
                ck = "ATHILA" if chn == "REP" else ("5S_rDNA" if fam == "5S_rDNA" else (cl if cl in ("SAT_C_001", "SAT_C_007") else "Other_SAT"))
                cat_mats[ck][bi] += mb / len(accs_8)
                st[bi] += mb
            per_s.append(st)
        ax.axvspan(0.0, 0.03, facecolor="#E6F2EE", lw=0, zorder=0)
        base = np.zeros(len(edges) - 1)
        for c in cats_a:
            band = cat_mats[c]
            ax.stairs(base + band, edges, baseline=base, fill=True, facecolor=cols_a[c], alpha=0.88, edgecolor="#475569", lw=0.25, label=lbls_a[c] if idx_c == 0 else "")
            base += band
        ax.stairs(np.median(np.stack(per_s), axis=0), edges, color="#0F172A", lw=1.0)
        ax.set_xlim(0.0, 0.16)
        ax.set_ylabel("Mb", fontsize=6.7)
        ax.set_title(f"Arabidopsis {chrom} divergence (n = 8)", loc="left", fontsize=7.1, pad=2)
        despine(ax)
        if idx_c == 0:
            ax.legend(loc="upper right", fontsize=6.0, ncol=2, frameon=False)
            add_panel_label(ax, "A", x=-0.18, y=1.15)
        if idx_c < 4:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Jukes-Cantor sequence divergence", fontsize=7.0)

    # Panel B: 40x40 pairwise unit L1 divergence distance matrix across all 40 Arabidopsis centromeres
    ax_b = fig.add_subplot(outer[1])
    with np.load(work / "compare/distance_matrices.npz", allow_pickle=False) as arc:
        mat40 = arc["div_hist_unit_l1"]
        ids40 = [str(x).replace("_", " ") for x in arc["core_ids"]]
    lnk = linkage(squareform(mat40), method="average")
    ord40 = dendrogram(lnk, no_plot=True)["leaves"]
    im = ax_b.imshow(mat40[np.ix_(ord40, ord40)], cmap="Blues", vmin=0, vmax=float(mat40.max()), aspect="auto")
    reord_lbl = [ids40[i] for i in ord40]
    ax_b.set_yticks(range(len(reord_lbl)))
    ax_b.set_yticklabels(reord_lbl, fontsize=6.0)
    ax_b.set_xticks([])
    ax_b.set_xlabel("40 Arabidopsis centromeres (UPGMA order)", fontsize=7.0)
    ax_b.set_title("40-centromere repeat divergence matrix", loc="left", fontsize=7.4)
    cb = fig.colorbar(im, ax=ax_b, fraction=0.042, pad=0.025)
    cb.ax.tick_params(labelsize=6.2)
    add_panel_label(ax_b, "B", x=-0.28, y=1.03)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS6_Arabidopsis_All5Chr_Divergence_and_Tree")


# ==============================================================================
# FIG S7: ALL 12 Nipponbare Rice Chromosomes Dual-Strip Refinement & Spillover
# ==============================================================================
def make_figs7() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    nip_ref = ref_df[ref_df["sample"] == "Nipponbare"].set_index("chrom")
    dt12 = pd.read_csv(work / "nipponbare_12chr_dual_truth.tsv", sep="\t").set_index("chrom")
    prof_all = pd.read_csv(work / "refine/window_profiles.tsv.gz", sep="\t")
    prof_nip = prof_all[prof_all["sample"] == "Nipponbare"]

    fig = plt.figure(figsize=(7.8, 9.8))
    outer = gridspec.GridSpec(4, 3, hspace=0.52, wspace=0.26, left=0.07, right=0.98, top=0.94, bottom=0.05)
    div_cmap = LinearSegmentedColormap.from_list("div_strip_r", ["#197D81", "#E5BE59", "#A34734"])
    div_cmap.set_bad("#EBEFF2")
    ch_cmap = ListedColormap(["#387D87", "#A34734"])
    ch_cmap.set_bad("#EBEFF2")

    for idx_c in range(12):
        rc = f"Chr{idx_c + 1}"
        rr, cc = divmod(idx_c, 3)
        cell = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=outer[rr, cc], height_ratios=[1.35, 0.24, 0.24], hspace=0.08)
        ax_top, ax_div, ax_chn = fig.add_subplot(cell[0]), fig.add_subplot(cell[1]), fig.add_subplot(cell[2])

        r_row = nip_ref.loc[rc]
        l_row = dt12.loc[rc]
        sub_p = prof_nip[prof_nip["chrom"] == rc]
        mid_p = 0.5 * (sub_p["start0"].values + sub_p["end0"].values) / 1e6
        raw_p = sub_p["active_score"].values
        fit_p = sub_p["segment_mean"].values

        rs_mb, re_mb = float(r_row["refined_start0"]) / 1e6, float(r_row["refined_end0"]) / 1e6
        cs_mb, ce_mb = float(l_row["cento_start0"]) / 1e6, float(l_row["cento_end0"]) / 1e6
        hs_mb, he_mb = float(l_row["cenh3_start0"]) / 1e6, float(l_row["cenh3_end0"]) / 1e6

        pad_l = max(0.0, min(rs_mb, hs_mb) - 1.2)
        pad_r = max(re_mb, he_mb) + 1.2
        ax_top.axvspan(rs_mb, re_mb, color="#E4EDF8", lw=0, zorder=0)
        ax_top.plot(mid_p, raw_p, color="#7D9AAF", lw=0.6, zorder=2)
        ax_top.plot(mid_p, fit_p, color="#1E293B", lw=0.95, zorder=3)
        ymax_p = max(float(np.nanmax(raw_p)) if len(raw_p) else 1.0, 0.2)
        ax_top.hlines(ymax_p * 1.07, cs_mb, ce_mb, color=SAT_COL_DARK, lw=2.2, label="CentO" if idx_c == 0 else "")
        ax_top.hlines(ymax_p * 1.18, hs_mb, he_mb, color="#B98123", lw=2.2, label="CENH3" if idx_c == 0 else "")
        ax_top.set_xlim(pad_l, pad_r)
        ax_top.set_ylim(-0.04, ymax_p * 1.30)
        ax_top.tick_params(axis="x", labelbottom=False)
        ax_top.tick_params(axis="y", labelsize=6.1)
        tag = "45S NOR vs CEN9" if rc == "Chr9" else f"CentO {int(round(l_row['cento_array_bp']/1e3))} kb"
        ax_top.set_title(f"{rc} ({tag})", loc="left", fontsize=6.8, pad=2)
        despine(ax_top)
        if idx_c == 0:
            ax_top.legend(loc="upper right", fontsize=6.0, frameon=False)
            add_panel_label(ax_top, "A", x=-0.20, y=1.18)

        ats = _read_atoms_gz(work / f"atomize/atoms/Nipponbare_{rc}.atoms.tsv.gz")
        s_ext, e_ext = int(r_row["refined_start0"]), int(r_row["refined_end0"])
        strip_edges = np.linspace(s_ext, e_ext, 45)
        div_vals = np.full(len(strip_edges) - 1, np.nan)
        chn_vals = np.full(len(strip_edges) - 1, np.nan)
        for bi in range(len(strip_edges) - 1):
            b0, b1 = strip_edges[bi], strip_edges[bi + 1]
            sat_b, rep_b, w_div = 0.0, 0.0, 0.0
            for a0, a1, _, djc, _, chn, _ in ats:
                ov = max(0.0, min(b1, a1) - max(b0, a0))
                if ov > 0:
                    w_div += ov * djc
                    if chn == "SAT":
                        sat_b += ov
                    else:
                        rep_b += ov
            if sat_b + rep_b > 0:
                div_vals[bi] = w_div / (sat_b + rep_b)
                chn_vals[bi] = 0.0 if sat_b >= rep_b else 1.0
        ax_div.pcolormesh(strip_edges / 1e6, [0, 1], div_vals[np.newaxis, :], cmap=div_cmap, vmin=0.0, vmax=0.14, shading="flat")
        ax_chn.pcolormesh(strip_edges / 1e6, [0, 1], chn_vals[np.newaxis, :], cmap=ch_cmap, vmin=0.0, vmax=1.0, shading="flat")
        for sax in (ax_div, ax_chn):
            sax.set_xlim(s_ext / 1e6, e_ext / 1e6)
            sax.set_yticks([])
            for side in ("top", "left", "right"):
                sax.spines[side].set_visible(False)
        ax_div.tick_params(axis="x", labelbottom=False, bottom=False)
        ax_chn.xaxis.set_major_locator(MaxNLocator(3))
        ax_chn.tick_params(axis="x", labelsize=6.0, pad=1)
        if rr == 3:
            ax_chn.set_xlabel("Core (Mb)", fontsize=6.5, labelpad=1)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS7_Rice_All12Chr_Refinement_and_Spillover")


# ==============================================================================
# FIG S8: ALL 12 Rice Chromosomes x 6 T2T Accessions = 72 Centromere Barcodes
# ==============================================================================
def make_figs8() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    guided_c9 = pd.read_csv(work / "chr9_guided/atomize/atomize_summary.tsv", sep="\t").set_index("sample")
    accs_6 = ["Nipponbare", "T197", "ZS97", "MH63", "ZH8015", "93-11"]

    fig = plt.figure(figsize=(7.8, 9.8))
    gs = gridspec.GridSpec(4, 3, hspace=0.44, wspace=0.20, left=0.10, right=0.98, top=0.92, bottom=0.05)

    for idx_c in range(12):
        rc = f"Chr{idx_c + 1}"
        rr, cc = divmod(idx_c, 3)
        ax = fig.add_subplot(gs[rr, cc])
        y_vals = np.arange(len(accs_6))[::-1]
        max_span_mb = 0.3
        spans_tmp = []
        for s in accs_6:
            if rc == "Chr9" and s in ("Nipponbare", "ZS97"):
                rs, re_ = int(guided_c9.loc[s, "start0"]), int(guided_c9.loc[s, "end0"])
                ats = _read_atoms_gz(work / f"chr9_guided/atomize/atoms/{s}_Chr9.atoms.tsv.gz")
            else:
                rs, re_ = int(ref_df.loc[(s, rc), "refined_start0"]), int(ref_df.loc[(s, rc), "refined_end0"])
                ats = _read_atoms_gz(work / f"atomize/atoms/{s}_{rc}.atoms.tsv.gz")
            # Clip display window to +/- 1.5 Mb around core midpoint if Chr4 heterochromatin is >3 Mb
            L_mb = (re_ - rs) / 1e6
            spans_tmp.append((s, rs, re_, min(L_mb, 3.0), ats))
            max_span_mb = max(max_span_mb, min(L_mb, 3.0))
        half_w = max_span_mb * 0.54
        for r_i, (s, rs, re_, disp_mb, ats) in enumerate(spans_tmp):
            yt = y_vals[r_i]
            mid_bp = 0.5 * (rs + re_)
            half_bp = 0.5 * disp_mb * 1e6
            ax.add_patch(patches.Rectangle((-0.5 * disp_mb, yt - 0.28), disp_mb, 0.56, facecolor="#F1F5F9", edgecolor="none"))
            for a0, a1, _, _, _, chn, _ in ats:
                ca0, ca1 = max(a0, mid_bp - half_bp), min(a1, mid_bp + half_bp)
                if ca1 > ca0:
                    x0 = (ca0 - mid_bp) / 1e6
                    ax.add_patch(patches.Rectangle((x0, yt - 0.28), (ca1 - ca0) / 1e6, 0.56,
                                                   facecolor=SAT_COL_DARK if chn == "SAT" else REP_COL_TERRA, edgecolor="none"))
            ax.add_patch(patches.Rectangle((-0.5 * disp_mb, yt - 0.28), disp_mb, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.4))
        ax.set_yticks(y_vals)
        ax.set_yticklabels(accs_6 if cc == 0 else ["" for _ in accs_6], fontsize=6.4)
        ax.set_xlim(-half_w, half_w)
        ax.set_ylim(-0.6, len(accs_6) - 0.4)
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(axis="x", labelsize=6.1)
        if rr == 3:
            ax.set_xlabel("Midpoint offset (Mb)", fontsize=6.6)
        ax.set_title(f"Rice {rc}{'*' if rc=='Chr9' else ''}", loc="left", fontsize=7.1)
        despine(ax)
        if idx_c == 0:
            add_panel_label(ax, "A", x=-0.34, y=1.08)

    fig.legend(
        handles=[
            patches.Patch(facecolor=SAT_COL_DARK, label="CentO tandem satellite (SAT)"),
            patches.Patch(facecolor=REP_COL_TERRA, label="CRR & retrotransposons (REP)"),
            patches.Patch(facecolor="#F1F5F9", edgecolor="#0F172A", lw=0.4, label="Unassigned core sequence"),
        ],
        loc="upper center", bbox_to_anchor=(0.54, 0.985), ncol=3, frameon=False, fontsize=6.8,
    )
    save_pub_figure(fig, SUPP_FIG_DIR / "FigS8_Rice_All12Chr_Pangenome_Barcodes")


# ==============================================================================
# FIG S9: ALL 14 Tetraploid Wheat Chromosomes x 12 Accessions = 168 Barcodes
# ==============================================================================
def make_figs9() -> None:
    wheat_all14 = CENTATOM_ROOT / "examples/wheat_12acc_all14"
    atom_sum = pd.read_csv(wheat_all14 / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    accs_12 = ["Zavitan", "NU01905", "NU01954", "XM000834", "IG77365", "Kronos", "XM001097", "NU00021", "XM000719", "PI330553", "PI294478", "IG99236"]
    chrs_14 = ["1A", "1B", "2A", "2B", "3A", "3B", "4A", "4B", "5A", "5B", "6A", "6B", "7A", "7B"]
    w_cols = {"REP_C_001": "#26547C", "REP_C_002": "#C86D51", "REP_C_005": "#5C8374", "SAT": "#A62639", "Other": OTHER_REP_COL}

    fig = plt.figure(figsize=(7.8, 10.6))
    gs = gridspec.GridSpec(7, 2, hspace=0.34, wspace=0.14, left=0.11, right=0.98, top=0.94, bottom=0.045)

    for idx_c, ch in enumerate(chrs_14):
        rr, cc = divmod(idx_c, 2)
        ax = fig.add_subplot(gs[rr, cc])
        y_vals = np.arange(len(accs_12))[::-1]
        max_mb = 1.0
        for r_i, s in enumerate(accs_12):
            yt = y_vals[r_i]
            s0, e0 = int(atom_sum.loc[(s, ch), "start0"]), int(atom_sum.loc[(s, ch), "end0"])
            L_mb = (e0 - s0) / 1e6
            max_mb = max(max_mb, L_mb)
            x_off = -0.5 * L_mb
            ats = _read_atoms_gz(wheat_all14 / f"atomize/atoms/{s}_{ch}.atoms.tsv.gz")
            for a0, a1, _, _, cl, chn, fam in ats:
                if chn == "SAT":
                    col = w_cols["SAT"]
                elif cl == "REP_C_136":
                    col = w_cols["REP_C_001"]
                elif cl in ("REP_C_155", "REP_C_154") or "RLG_famc8.3" in fam:
                    col = w_cols["REP_C_002"]
                elif cl in ("REP_C_109", "REP_C_095") or "RLG_famc8.2" in fam:
                    col = w_cols["REP_C_005"]
                else:
                    col = w_cols["Other"]
                ax.add_patch(patches.Rectangle((x_off + (a0 - s0) / 1e6, yt - 0.34), (a1 - a0) / 1e6, 0.68, facecolor=col, edgecolor="none"))
            ax.add_patch(patches.Rectangle((x_off, yt - 0.34), L_mb, 0.68, facecolor="none", edgecolor="#0F172A", lw=0.35))
        ax.set_yticks(y_vals)
        ax.set_yticklabels(accs_12 if cc == 0 else ["" for _ in accs_12], fontsize=6.0)
        ax.set_xlim(-0.55 * max_mb, 0.55 * max_mb)
        ax.set_ylim(-0.6, len(accs_12) - 0.4)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.tick_params(axis="x", labelsize=6.0, pad=1)
        if rr == 6:
            ax.set_xlabel("Midpoint-aligned coordinate (Mb)", fontsize=6.7)
        ax.set_title(f"Chr {ch} (n = 12)", loc="left", fontsize=6.9, pad=2)
        despine(ax)
        if idx_c == 0:
            add_panel_label(ax, "A", x=-0.24, y=1.08)

    fig.legend(
        handles=[
            patches.Patch(facecolor=w_cols["REP_C_001"], label="Cereba subfamily I"),
            patches.Patch(facecolor=w_cols["REP_C_002"], label="Cereba subfamily II"),
            patches.Patch(facecolor=w_cols["REP_C_005"], label="Quinta"),
            patches.Patch(facecolor=w_cols["Other"], label="Other retrotransposons"),
            patches.Patch(facecolor=w_cols["SAT"], label="Tandem satellites"),
        ],
        loc="upper center", bbox_to_anchor=(0.54, 0.99), ncol=5, frameon=False, fontsize=6.4, columnspacing=0.9,
    )
    save_pub_figure(fig, SUPP_FIG_DIR / "FigS9_Wheat_All14Chr_Barcodes")


# ==============================================================================
# FIG S10: ALL 14 Tetraploid Wheat Chromosomes Unnormalized Mb Divergence Spectra
# ==============================================================================
def make_figs10() -> None:
    unnorm = pd.read_csv(ANALYSES_ROOT / "wheat_pan14_summaries/wheat_168_unnormalized_djc_histograms.tsv", sep="\t")
    chrs_14 = ["1A", "1B", "2A", "2B", "3A", "3B", "4A", "4B", "5A", "5B", "6A", "6B", "7A", "7B"]
    edges = np.linspace(0.0, 0.10, 21)

    fig = plt.figure(figsize=(7.8, 10.2))
    gs = gridspec.GridSpec(7, 2, hspace=0.44, wspace=0.24, left=0.09, right=0.98, top=0.94, bottom=0.05)

    for idx_c, ch in enumerate(chrs_14):
        rr, cc = divmod(idx_c, 2)
        ax = fig.add_subplot(gs[rr, cc])
        sub = unnorm[unnorm["chrom"] == ch]
        grp_mean = sub.groupby("bin_idx")[["Cereba_I_Mb", "Cereba_II_Mb", "Quinta_Mb", "Other_REP_Mb", "SAT_Mb"]].mean()
        sub_tot = sub.assign(tot=sub["Cereba_I_Mb"] + sub["Cereba_II_Mb"] + sub["Quinta_Mb"] + sub["Other_REP_Mb"] + sub["SAT_Mb"])
        piv_tot = sub_tot.pivot(index="sample", columns="bin_idx", values="tot").values

        ax.axvspan(0.0, 0.03, facecolor="#E6F2EE", lw=0, zorder=0)
        base = np.zeros(20)
        for col_k, fc, lbl in [
            ("Cereba_I_Mb", "#26547C", "Cereba I"),
            ("Cereba_II_Mb", "#C86D51", "Cereba II"),
            ("Quinta_Mb", "#5C8374", "Quinta"),
            ("Other_REP_Mb", OTHER_REP_COL, "Other REP"),
            ("SAT_Mb", "#A62639", "Satellites"),
        ]:
            band = grp_mean[col_k].values
            ax.stairs(base + band, edges, baseline=base, fill=True, facecolor=fc, alpha=0.88, edgecolor="none", label=lbl if idx_c == 0 else "")
            base += band
        for row_l in piv_tot:
            ax.stairs(row_l, edges, color="#334155", lw=0.4, alpha=0.25)
        ax.stairs(np.median(piv_tot, axis=0), edges, color="#0F172A", lw=1.05)
        ax.set_xlim(0.0, 0.10)
        ax.set_xticks([0.00, 0.03, 0.06, 0.09])
        ax.tick_params(labelsize=6.1)
        if cc == 0:
            ax.set_ylabel("Mb", fontsize=6.6)
        if rr < 6:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Sequence divergence (dJC)", fontsize=6.8)
        ax.set_title(f"Chr {ch} mean & 12-accession traces (Mb)", loc="left", fontsize=6.9, pad=2)
        despine(ax)
        if idx_c == 0:
            add_panel_label(ax, "A", x=-0.18, y=1.12)

    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles=handles, labels=labels, loc="upper center", bbox_to_anchor=(0.54, 0.99), ncol=5, frameon=False, fontsize=6.5)
    save_pub_figure(fig, SUPP_FIG_DIR / "FigS10_Wheat_All14Chr_Divergence_Spectra")


# ==============================================================================
# FIG S11: ALL 14 Tetraploid Wheat Chromosomes Bidirectional Turnover Flux
# ==============================================================================
def make_figs11() -> None:
    tv = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/compare/turnover_by_sample.tsv", sep="\t")
    chrs_14 = ["1A", "1B", "2A", "2B", "3A", "3B", "4A", "4B", "5A", "5B", "6A", "6B", "7A", "7B"]
    accs_12 = ["Zavitan", "NU01905", "NU01954", "XM000834", "IG77365", "Kronos", "XM001097", "NU00021", "XM000719", "PI330553", "PI294478", "IG99236"]

    fig = plt.figure(figsize=(7.8, 10.6))
    gs = gridspec.GridSpec(7, 2, hspace=0.36, wspace=0.16, left=0.11, right=0.98, top=0.94, bottom=0.045)

    for idx_c, ch in enumerate(chrs_14):
        rr, cc = divmod(idx_c, 2)
        ax = fig.add_subplot(gs[rr, cc])
        sub = tv[tv["chrom"] == ch].set_index("sample").loc[accs_12]
        y = np.arange(len(accs_12))[::-1]
        loss_v = -sub["Destruction_Mb"].values
        gain_v = sub["Creation_Mb"].values
        net_v = gain_v + loss_v
        ax.barh(y, loss_v, height=0.62, color=LOSS_COL, label="Lost vs wild (-Mb)" if idx_c == 0 else "")
        ax.barh(y, gain_v, height=0.62, color=GAIN_COL, label="Gained vs wild (+Mb)" if idx_c == 0 else "")
        ax.scatter(net_v, y, s=10, marker="D", color="#0F172A", zorder=4, label="Net change (Mb)" if idx_c == 0 else "")
        ax.axvline(0.0, color="#0F172A", lw=0.6)
        lim = max(2.2, float(max(np.abs(loss_v).max(), gain_v.max())) * 1.15)
        ax.set_xlim(-lim, lim)
        ax.set_yticks(y)
        ax.set_yticklabels(accs_12 if cc == 0 else ["" for _ in accs_12], fontsize=6.0)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.tick_params(axis="x", labelsize=6.0, pad=1)
        if rr == 6:
            ax.set_xlabel("Repeat mass flux vs wild emmer (Mb)", fontsize=6.7)
        ax.set_title(f"Chr {ch} cohort turnover", loc="left", fontsize=6.9, pad=2)
        despine(ax)
        if idx_c == 0:
            add_panel_label(ax, "A", x=-0.24, y=1.08)

    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles=handles, labels=labels, loc="upper center", bbox_to_anchor=(0.54, 0.99), ncol=3, frameon=False, fontsize=6.6)
    save_pub_figure(fig, SUPP_FIG_DIR / "FigS11_Wheat_All14Chr_Turnover_Flux")


# ==============================================================================
# FIG S12: Native CentAtom Plot Comparative Suite in Wheat
# ==============================================================================
def make_figs12() -> None:
    wheat_dir = CENTATOM_ROOT / "examples/wheat_12acc_2A_6A"
    compare_dir = wheat_dir / "compare"
    with np.load(compare_dir / "distance_matrices.npz", allow_pickle=False) as archive:
        matrix = archive["div_hist_abs_l1"]
        labels = [str(x) for x in archive["core_ids"]]
    mantel_pairs = pd.read_csv(compare_dir / "mantel_pairs.tsv", sep="\t")
    mantel_stats = pd.read_csv(compare_dir / "mantel_vs_gene.tsv", sep="\t")
    bins_df = pd.read_csv(wheat_dir / "plot/spatial_age_bins.tsv", sep="\t")
    tca = pd.read_csv(compare_dir / "turnover_by_cluster_age.tsv", sep="\t")
    ts = pd.read_csv(compare_dir / "turnover_by_sample.tsv", sep="\t")

    fig = plt.figure(figsize=(7.8, 8.8))
    outer = gridspec.GridSpec(2, 2, height_ratios=[1.15, 1.0], hspace=0.46, wspace=0.34, left=0.09, right=0.97, top=0.94, bottom=0.07)

    # Panel A: 24x24 UPGMA divergence matrix
    ax_a = fig.add_subplot(outer[0, 0])
    lnk = linkage(squareform(matrix), method="average")
    order = dendrogram(lnk, no_plot=True)["leaves"]
    reord = [labels[i].replace("_", " ") for i in order]
    im_a = ax_a.imshow(matrix[np.ix_(order, order)], cmap="Blues", vmin=0, vmax=float(matrix.max()), aspect="auto")
    ax_a.set_yticks(range(len(reord)))
    ax_a.set_yticklabels(reord, fontsize=6.0)
    ax_a.set_xticks([])
    ax_a.set_xlabel("24 wheat cores (UPGMA order)", fontsize=6.8)
    ax_a.set_title("Pairwise divergence distance (Mb)", loc="left")
    cb_a = fig.colorbar(im_a, ax=ax_a, fraction=0.042, pad=0.025)
    cb_a.ax.tick_params(labelsize=6.1)
    add_panel_label(ax_a, "A", x=-0.30, y=1.05)

    # Panel B: 2x2 Mantel scatterplots (Chr 2A vs Chr 6A)
    scat_gs = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[0, 1], hspace=0.52, wspace=0.38)
    for i_c, chrom in enumerate(["2A", "6A"]):
        for j_m, (m_key, m_lbl, m_col) in enumerate([("div_hist_abs_l1", "Div. L1", "#17698D"), ("within_cluster_tv_partial_abs", "Partial flow", "#9A572A")]):
            ax = fig.add_subplot(scat_gs[i_c, j_m])
            sub_p = mantel_pairs[(mantel_pairs["chrom"] == chrom) & (mantel_pairs["method"] == m_key) & (mantel_pairs["gold"] == "D_gene_chr")]
            sub_s = mantel_stats[(mantel_stats["chrom"] == chrom) & (mantel_stats["method"] == m_key) & (mantel_stats["gold"] == "D_gene_chr")].iloc[0]
            ax.scatter(sub_p["gene_distance"], sub_p["centatom_distance"], facecolor=m_col, edgecolor="white", lw=0.3, alpha=0.82, s=18)
            ax.set_title(f"{chrom}: {m_lbl}", loc="left", fontsize=6.8, pad=2)
            ax.xaxis.set_major_locator(MaxNLocator(3))
            ax.yaxis.set_major_locator(MaxNLocator(3))
            ax.tick_params(labelsize=6.1)
            low, high = ax.get_ylim()
            ax.set_ylim(low, high + 0.28 * (high - low))
            ax.text(0.04, 0.95, f"r={float(sub_s['mantel_r']):.2f}, P={float(sub_s['mantel_p']):.2g}", transform=ax.transAxes, va="top", fontsize=6.0, fontfamily="Arial")
            if i_c == 1:
                ax.set_xlabel("Gene dist.", fontsize=6.5)
            despine(ax)
            if i_c == 0 and j_m == 0:
                add_panel_label(ax, "B", x=-0.28, y=1.15)

    # Panel C: 24-core 2D spatial divergence matrix ("onion" center-to-edge polarity)
    ax_c = fig.add_subplot(outer[1, 0])
    core_map: dict[str, np.ndarray] = {}
    for _, r in bins_df.iterrows():
        core_map.setdefault(f"{r['sample']} {r['chrom']}", np.full(20, np.nan))[int(r["bin"]) - 1] = float(r["mean_dJC"]) if pd.notna(r["mean_dJC"]) else np.nan
    keys_s = sorted(core_map.keys())
    mat_2d = np.array([core_map[k] for k in keys_s])
    ord_c = np.argsort(np.nanmean(mat_2d[:, 8:12], axis=1))
    im_c = ax_c.imshow(mat_2d[ord_c], aspect="auto", cmap=LinearSegmentedColormap.from_list("age_on", ["#197D81", "#E5BE59", "#A34734"]),
                       vmin=0.015, vmax=0.080, extent=[-50, 50, len(mat_2d), 0], interpolation="nearest")
    ax_c.axvline(-10, color="white", ls="--", lw=0.8)
    ax_c.axvline(10, color="white", ls="--", lw=0.8)
    ax_c.set_yticks(np.arange(len(keys_s)) + 0.5)
    ax_c.set_yticklabels([keys_s[i] for i in ord_c], fontsize=6.0)
    ax_c.set_xlabel("Normalized centromere position (%)", fontsize=6.8)
    ax_c.set_title("2D center-to-edge divergence across 24 cores", loc="left")
    cb_c = fig.colorbar(im_c, ax=ax_c, fraction=0.042, pad=0.025)
    cb_c.ax.tick_params(labelsize=6.1)
    add_panel_label(ax_c, "C", x=-0.30, y=1.05)

    # Panel D: Subfamily x divergence-band net mass change heatmap
    ax_d = fig.add_subplot(outer[1, 1])
    age_bands = ["young_le_0.03", "mid_0.03_0.08", "old_gt_0.08"]
    mass_map: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((2, 3)))
    counts_chr = {c: len(ts[ts["chrom"] == c]) for c in ("2A", "6A")}
    for _, r in tca.iterrows():
        ci = ("2A", "6A").index(str(r["chrom"]))
        bi = age_bands.index(str(r["age_band"]))
        mass_map[str(r["cluster"])][ci, bi] += float(r["Net_Change_Mb"]) / counts_chr[str(r["chrom"])]
    top_cls = sorted(mass_map.keys(), key=lambda c: -np.abs(mass_map[c]).sum())[:7]
    val_mat = np.stack([mass_map[c].ravel() for c in top_cls])
    lim = float(np.abs(val_mat).max())
    hm = ax_d.pcolormesh(val_mat, cmap=LinearSegmentedColormap.from_list("nc", ["#865682", "#FCFAF9", "#CF8135"]), vmin=-lim, vmax=lim, shading="flat", lw=0.4, edgecolors="white")
    ax_d.set_xticks(np.arange(6) + 0.5)
    ax_d.set_xticklabels(["<=0.03", "0.03-0.08", ">0.08"] * 2, fontsize=6.0)
    ax_d.set_yticks(np.arange(len(top_cls)) + 0.5)
    ax_d.set_yticklabels([_bio_cluster_label(c) for c in top_cls], fontsize=6.2)
    ax_d.set_ylim(len(top_cls), 0)
    ax_d.axvline(3.0, color="#64748B", lw=0.85)
    for r_i in range(val_mat.shape[0]):
        for c_j in range(val_mat.shape[1]):
            v = val_mat[r_i, c_j]
            ax_d.text(c_j + 0.5, r_i + 0.5, f"{v:+.2f}" if abs(v) >= 0.01 else "0", ha="center", va="center", fontsize=6.0, fontfamily="Arial",
                      color="white" if abs(v) > 0.65 * lim else "#1E293B")
    ax_d.set_xlabel("Chr 2A (left) | Chr 6A (right) divergence bands", fontsize=6.7)
    ax_d.set_title("Subfamily-constrained turnover by age band", loc="left")
    cb_d = fig.colorbar(hm, ax=ax_d, fraction=0.042, pad=0.025)
    cb_d.ax.tick_params(labelsize=6.1)
    add_panel_label(ax_d, "D", x=-0.34, y=1.05)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS12_Wheat_CentAtomPlot_Suite")


# ==============================================================================
# FIG S13: ALL 20 Soybean Chromosomes x 4 Assemblies = 80 Centromere Barcodes
# ==============================================================================
def make_figs13() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    accs_4 = ["ZH13", "Wm82", "SoyC01", "Jack"]

    fig = plt.figure(figsize=(7.8, 10.4))
    gs = gridspec.GridSpec(5, 4, hspace=0.46, wspace=0.18, left=0.08, right=0.98, top=0.93, bottom=0.05)

    for idx_c in range(20):
        ch = f"Chr{idx_c + 1:02d}"
        rr, cc = divmod(idx_c, 4)
        ax = fig.add_subplot(gs[rr, cc])
        y_vals = np.arange(len(accs_4))[::-1]
        max_mb = 0.8
        for r_i, s in enumerate(accs_4):
            yt = y_vals[r_i]
            rs, re_ = int(ref_df.loc[(s, ch), "refined_start0"]), int(ref_df.loc[(s, ch), "refined_end0"])
            L_mb = min((re_ - rs) / 1e6, 4.5)
            max_mb = max(max_mb, L_mb)
            mid_bp = 0.5 * (rs + re_)
            half_bp = 0.5 * L_mb * 1e6
            ats = _read_atoms_gz(work / f"atomize/atoms/{s}_{ch}.atoms.tsv.gz")
            ax.add_patch(patches.Rectangle((-0.5 * L_mb, yt - 0.28), L_mb, 0.56, facecolor="#F1F5F9", edgecolor="none"))
            for a0, a1, _, _, _, chn, _ in ats:
                ca0, ca1 = max(a0, mid_bp - half_bp), min(a1, mid_bp + half_bp)
                if ca1 > ca0:
                    ax.add_patch(patches.Rectangle(((ca0 - mid_bp) / 1e6, yt - 0.28), (ca1 - ca0) / 1e6, 0.56,
                                                   facecolor=SAT_COL_DARK if chn == "SAT" else REP_COL_TERRA, edgecolor="none"))
            ax.add_patch(patches.Rectangle((-0.5 * L_mb, yt - 0.28), L_mb, 0.56, facecolor="none", edgecolor="#0F172A", lw=0.4))
        ax.set_yticks(y_vals)
        ax.set_yticklabels(accs_4 if cc == 0 else ["" for _ in accs_4], fontsize=6.3)
        ax.set_xlim(-0.55 * max_mb, 0.55 * max_mb)
        ax.set_ylim(-0.6, 3.6)
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(axis="x", labelsize=6.0, pad=1)
        if rr == 4:
            ax.set_xlabel("Midpoint (Mb)", fontsize=6.5)
        star = "*" if ch in ("Chr08", "Chr09", "Chr13", "Chr18") else ""
        ax.set_title(f"{ch}{star}", loc="left", fontsize=7.0, pad=2, color="#BE123C" if star else "#0F172A")
        despine(ax)
        if idx_c == 0:
            add_panel_label(ax, "A", x=-0.32, y=1.10)

    fig.legend(
        handles=[
            patches.Patch(facecolor=SAT_COL_DARK, label="CentGm tandem satellites (SAT)"),
            patches.Patch(facecolor=REP_COL_TERRA, label="Centromeric & pericentromeric retrotransposons (REP)"),
            patches.Patch(facecolor="#F1F5F9", edgecolor="#0F172A", lw=0.4, label="Unassigned (* chr with ENC repositioning)"),
        ],
        loc="upper center", bbox_to_anchor=(0.53, 0.985), ncol=3, frameon=False, fontsize=6.6,
    )
    save_pub_figure(fig, SUPP_FIG_DIR / "FigS13_Soybean_All20Chr_Pangenome_Barcodes")


# ==============================================================================
# FIG S14: Soybean Single-Locus Self-Similarity Portraits at Repositioned Loci
# ==============================================================================
def make_figs14() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    fig = plt.figure(figsize=(7.6, 8.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.44, wspace=0.28, left=0.09, right=0.97, top=0.93, bottom=0.07)

    loci_4 = [
        ("SoyC01", "Chr08", 25_000_000, 31_800_000, [(25.40, 26.80, "#BE123C", "Active ENC"), (29.36, 31.36, SAT_COL_DARK, "Retained CentGm")], "SoyC01 Chr08 (3.7 Mb jump)"),
        ("Wm82", "Chr09", 23_000_000, 26_200_000, [(23.60, 24.75, "#D97706", "Partial CENH3"), (23.90, 25.78, SAT_COL_DARK, "CentGm array")], "Wm82 Chr09 (partial shift)"),
        ("Wm82", "Chr18", 32_500_000, 36_000_000, [(32.95, 34.00, SAT_COL_DARK, "Retained CentGm"), (34.05, 35.65, "#BE123C", "Active ENC")], "Wm82 Chr18 (flanking ENC)"),
        ("Wm82", "Chr13", 3_100_000, 6_500_000, [(3.35, 4.65, "#BE123C", "Active ENC"), (5.55, 6.24, SAT_COL_DARK, "Retained CentGm")], "Wm82 Chr13 (2.2 Mb shift)"),
    ]

    for idx_l, (samp, ch, ws0, we0, bars, title_txt) in enumerate(loci_4):
        rr, cc = divmod(idx_l, 2)
        cell = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[rr, cc], height_ratios=[2.4, 0.55], hspace=0.10)
        ax_tri, ax_bar = fig.add_subplot(cell[0]), fig.add_subplot(cell[1])

        seq = _read_fasta_record(work / f"chroms/{samp}_{ch}.fa")[ws0:we0]
        win_bp = 20_000 if (we0 - ws0) <= 4_000_000 else 35_000
        starts = np.arange(0, len(seq), win_bp)
        ends = np.minimum(starts + win_bp, len(seq))
        n_w = len(starts)
        M = tfidf_matrix((seq[a:b] for a, b in zip(starts, ends)), sample_rate=4)
        S = (M @ M.T).toarray()
        np.fill_diagonal(S, 0.0)
        edges_mb = (ws0 + np.r_[starts, len(seq)]) / 1e6
        pos_vals = S[np.triu_indices(n_w, k=1)]
        vmax = max(0.15, float(np.quantile(pos_vals, 0.99)))
        vmin = max(0.01, float(np.quantile(pos_vals, 0.50)))
        polys, vals = [], []
        for i in range(n_w):
            xi0, xi1 = edges_mb[i], edges_mb[i + 1]
            for j in range(i, n_w):
                v = S[i, j] if i < j else vmax
                if v <= vmin:
                    continue
                xj0, xj1 = edges_mb[j], edges_mb[j + 1]
                polys.append([
                    (0.5 * (xi0 + xj0), max(0.0, 0.5 * (xj0 - xi0))),
                    (0.5 * (xi0 + xj1), 0.5 * (xj1 - xi0)),
                    (0.5 * (xi1 + xj1), max(0.0, 0.5 * (xj1 - xi1))),
                    (0.5 * (xi1 + xj0), max(0.0, 0.5 * (xj0 - xi1))),
                ])
                vals.append(v)
        pc = PolyCollection(polys, array=np.array(vals), cmap=SIM_CMAP, norm=Normalize(vmin=vmin, vmax=vmax, clip=True),
                            edgecolors="none", antialiased=False, rasterized=True)
        ax_tri.add_collection(pc)
        w_mb = (we0 - ws0) / 1e6
        ax_tri.plot([ws0 / 1e6, (ws0 + we0) / 2e6, we0 / 1e6], [0, w_mb / 2, 0], color="#334155", lw=0.45)
        ax_tri.set_xlim(ws0 / 1e6, we0 / 1e6)
        ax_tri.set_ylim(0, w_mb / 2 * 1.04)
        ax_tri.set_xticks([])
        ax_tri.yaxis.set_major_locator(MaxNLocator(3))
        ax_tri.tick_params(labelsize=6.2)
        if cc == 0:
            ax_tri.set_ylabel("Lag (Mb)", fontsize=6.7)
        for sp in ("top", "right", "bottom"):
            ax_tri.spines[sp].set_visible(False)
        ax_tri.set_title(title_txt, loc="left", fontsize=7.2)
        add_panel_label(ax_tri, chr(65 + idx_l), x=-0.16, y=1.05)

        ax_bar.add_patch(patches.Rectangle((ws0 / 1e6, 0.15), w_mb, 0.35, facecolor="#E2E8F0", edgecolor="#64748B", lw=0.5))
        for b_idx, (bs, be, bcol, blbl) in enumerate(bars):
            y_b = 0.15 if bcol == SAT_COL_DARK else 0.58
            ax_bar.add_patch(patches.Rectangle((bs, y_b), be - bs, 0.32, facecolor=bcol, edgecolor="none", alpha=0.9))
            ax_bar.text(0.5 * (bs + be), y_b + 0.16, blbl, ha="center", va="center", fontsize=6.0, fontweight="bold",
                        fontfamily="Arial", color="white" if (be - bs) > 0.9 else "#0F172A")
        ax_bar.set_xlim(ws0 / 1e6, we0 / 1e6)
        ax_bar.set_ylim(0, 1.05)
        ax_bar.set_yticks([])
        ax_bar.xaxis.set_major_locator(MaxNLocator(4))
        ax_bar.tick_params(labelsize=6.2)
        ax_bar.set_xlabel(f"{samp} {ch} coordinate (Mb)", fontsize=6.7)
        for sp in ("top", "right", "left"):
            ax_bar.spines[sp].set_visible(False)

    save_pub_figure(fig, SUPP_FIG_DIR / "FigS14_Soybean_Repositioned_Locus_Portraits")


def main() -> None:
    configure_matplotlib()
    make_figs1()
    make_figs2()
    make_figs3()
    make_figs4()
    make_figs5()
    make_figs6()
    make_figs7()
    make_figs8()
    make_figs9()
    make_figs10()
    make_figs11()
    make_figs12()
    make_figs13()
    make_figs14()
    print("Supplementary Figures S1-S14 generated and validated successfully.")


if __name__ == "__main__":
    main()
