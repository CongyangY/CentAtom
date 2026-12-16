"""Headless PNG and vector PDF figures for the CentAtom result tables."""

import csv
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

try:
    from scipy.cluster.hierarchy import dendrogram, linkage
    from scipy.spatial.distance import squareform
    from scipy.stats import wilcoxon
except ImportError:
    from ._numerics import dendrogram, linkage, squareform, wilcoxon

from .io_utils import load_signal_tracks, read_bed, read_tsv, write_tsv


_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.labelcolor": "#273443",
    "axes.edgecolor": "#ABB6C0",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "semibold",
    "axes.titlesize": 10,
    "xtick.color": "#384857",
    "ytick.color": "#384857",
    "grid.color": "#DFE5EB",
    "grid.linewidth": 0.6,
    "text.color": "#273443",
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
}
_MAIN_COLORS = ("#17698D", "#CF801D", "#73619D", "#398E76")
_TRANSPORT = "#437A9E"
_CREATION = "#D58B35"
_DESTRUCTION = "#8F658A"
_LOW_DIV = "#147B82"
_HIGH_DIV = "#BF672E"
_AGE_EDGES = (0.03, 0.08)
_AGE_BANDS = ("young_le_0.03", "mid_0.03_0.08", "old_gt_0.08")
_AGE_LABELS = ("Young ≤0.03", "Mid 0.03–0.08", "Old >0.08")
_AGE_COLORS = ("#197D81", "#DFB95A", "#B06545")
_CHANNEL_COLORS = {"SAT": "#387D87", "REP": "#89567D"}
_MANTEL_METHODS = {
    "div_hist_abs_l1": ("Divergence histogram", "#17698D"),
    "within_cluster_tv_partial_abs": ("Same-cluster partial flow", "#9A572A"),
}


_OUTPUT_FORMATS = ("png", "pdf")
_ALLOWED_FORMATS = ("png", "pdf", "svg")


def _raster_dpi(fig):
    # Leave room for tight bounding boxes. Even very tall external panels must fit Agg.
    longest = max(1., fig.get_figwidth(), fig.get_figheight())
    return min(300, max(1, int(55_000 / longest)))


def _group_pages(keys, max_groups, max_rows):
    """Keep chromosomes together unless a single cohort exceeds the row limit."""
    groups = defaultdict(list)
    for key in keys:
        groups[key[1]].append(key)
    pages = []
    page = []
    count = 0
    for group in groups.values():
        for start in range(0, len(group), max_rows):
            block = group[start:start + max_rows]
            if count == max_groups or len(page) + len(block) > max_rows:
                pages.append(page)
                page, count = [], 0
            page.extend(block)
            count += 1
    if page:
        pages.append(page)
    return pages


def _page_stem(base, number, pages):
    return base if len(pages) == 1 else f"{base}_p{number}"


def _save(fig, output, stem):
    for suffix in _OUTPUT_FORMATS:
        fig.savefig(output / f"{stem}.{suffix}", dpi=_raster_dpi(fig) if suffix == "png" else None)
    plt.close(fig)


def _title(fig, text, subtitle):
    height = fig.get_figheight()
    fig.suptitle(text, x=0.035, y=1 - 0.08 / height, ha="left", fontsize=15, weight="semibold")
    fig.text(0.035, 1 - 0.37 / height, subtitle, va="top", fontsize=9, color="#526475")


def _panel(index, label):
    badge = ""
    while index >= 0:
        index, digit = divmod(index, 26)
        badge = chr(ord("A") + digit) + badge
        index -= 1
    return f"{badge}. {label}"


def _label(key, keys):
    sample, chrom = key
    if all(other_sample == sample for other_sample, _ in keys):
        return chrom
    if all(other_chrom == chrom for _, other_chrom in keys):
        return sample
    return f"{sample} / {chrom}"


def _dominant_family(families, channel):
    return min(families, key=lambda name: (-families[name], name)) if families else channel


def _read_atoms(atomize_dir, chromosomes):
    core_extents = {
        (row["sample"], row["chrom"]): (int(row["start0"]), int(row["end0"]))
        for row in read_tsv(atomize_dir / "atomize_summary.tsv")
    }
    if chromosomes:
        available = {chrom for _, chrom in core_extents}
        if unknown := chromosomes - available:
            raise ValueError(f"Unknown chromosomes to plot: {', '.join(sorted(unknown))}")
        core_extents = {key: extent for key, extent in core_extents.items() if key[1] in chromosomes}
    cores = {key: [] for key in sorted(core_extents, key=lambda key: key[::-1])}
    families = defaultdict(Counter)
    cluster_channels = {}
    for (sample, chrom), atoms in cores.items():
        path = atomize_dir / "atoms" / f"{sample}_{chrom}.atoms.tsv.gz"
        for row in read_tsv(path):
            cluster, channel, bp = row["cluster"], row["channel"], int(row["bp"])
            atoms.append((
                int(row["start0"]), int(row["end0"]), bp,
                float(row["div_jc"]), cluster, channel,
            ))
            cluster_channels[cluster] = channel
            if family := row.get("known_family", "").strip():
                families[cluster][family] += bp
    cluster_labels = {
        cluster: f"{cluster} ({_dominant_family(families[cluster], channel)})"
        for cluster, channel in cluster_channels.items()
    }
    return cores, core_extents, cluster_labels


def _weighted_quantile(values, weights, quantile):
    order = np.argsort(values)
    cumulative = np.cumsum(np.asarray(weights)[order])
    return np.asarray(values)[order[np.searchsorted(cumulative, quantile * cumulative[-1])]]


def _recent_summary(cores, cluster_labels, output):
    rows = {}
    for key, atoms in cores.items():
        mass = Counter()
        young_bp = 0
        for _, _, bp, divergence, cluster, _ in atoms:
            mass[cluster] += bp
            if divergence <= _AGE_EDGES[0]:
                young_bp += bp
        assigned = sum(mass.values())
        median = _weighted_quantile([a[3] for a in atoms], [a[2] for a in atoms], 0.5) if assigned else None
        dominant = min(mass, key=lambda c: (-mass[c], c)) if assigned else ""
        rows[key] = {
            "sample": key[0], "chrom": key[1], "assigned_bp": assigned, "young_bp": young_bp,
            "young_fraction": young_bp / assigned if assigned else None, "median_dJC": median,
            "dominant_cluster": dominant, "dominant_family": cluster_labels.get(dominant, ""),
        }
    write_tsv(output / "recent_burst_summary.tsv", list(next(iter(rows.values()))), rows.values())
    return rows


def _age_figure(cores, cluster_labels, output, stats=None):
    if stats is None:
        stats = _recent_summary(cores, cluster_labels, output)
    pages = _group_pages(cores, 24, 60)
    for number, keys in enumerate(pages, 1):
        _age_page({k: cores[k] for k in keys}, cluster_labels, output, stats,
                  _page_stem("fig1_age_landscape", number, pages))


def _age_page(cores, cluster_labels, output, stats, stem):
    totals = Counter()
    groups = defaultdict(list)
    all_div, all_bp = [], []
    for key, atoms in cores.items():
        groups[key[1]].append(key)
        for _, _, bp, div, cluster, channel in atoms:
            totals[cluster, channel] += bp
            all_div.append(div)
            all_bp.append(bp)
    percentile = _weighted_quantile(all_div, all_bp, 0.99) if all_div else 0.10
    recent_focus = bool(all_div) and np.average(np.asarray(all_div) <= 0.06, weights=all_bp) >= 0.65
    ceiling = 0.12 if recent_focus else 0.25
    upper = min(ceiling, max(0.10, np.ceil(percentile / 0.02) * 0.02))
    edges = np.linspace(0, upper, 26)
    histogram_edges = edges
    tick_step = 0.03 if upper <= 0.18 else 0.05
    ticks = np.arange(0, upper + 1e-12, tick_step)
    tick_labels = [f"{value:.2f}" for value in ticks]
    if all_div and max(all_div) >= upper:
        histogram_edges = np.r_[edges, np.nextafter(max(all_div), np.inf)]
        edges = np.r_[edges, upper + upper / 25]
        ticks = np.r_[ticks[ticks < upper - 1e-12], (upper + edges[-1]) / 2]
        tick_labels = [f"{value:.2f}" for value in ticks[:-1]] + [f"≥{upper:.2f}"]

    leading = sorted(totals, key=lambda key: (-totals[key], key))[:len(_MAIN_COLORS)]
    palette = {key: (cluster_labels[key[0]], color, "//" if key[1] == "SAT" else "")
               for key, color in zip(leading, _MAIN_COLORS)}
    for key in totals:
        if key not in palette:
            channel = key[1]
            palette.setdefault(("", channel), (f"Other {channel}", "#99AAB7" if channel == "SAT" else "#CAD2DA",
                                              "//" if channel == "SAT" else ""))
    palette_order = {key: i for i, key in enumerate(palette)}
    spectra = {}
    for key, atoms in cores.items():
        by_category = defaultdict(lambda: ([], []))
        for _, _, bp, div, cluster, channel in atoms:
            category = (cluster, channel) if (cluster, channel) in palette else ("", channel)
            values, weights = by_category[category]
            values.append(div)
            weights.append(bp / 1e6)
        bins = np.zeros((len(palette), len(edges) - 1))
        for category, (values, weights) in by_category.items():
            bins[palette_order[category]] = np.histogram(values, histogram_edges, weights=weights)[0]
        spectra[key] = bins

    age_cols = 2 if len(groups) > 6 else 1
    age_rows = (len(groups) + age_cols - 1) // age_cols
    height = max(4.2, 1.42 * age_rows, 0.235 * len(cores)) + 2.00
    width = 15.4 if age_cols == 1 else 21.2
    fig = plt.figure(figsize=(width, height))
    _title(fig, "Repeat divergence and recent-burst landscape",
           "Solid colors show mean cluster mass. Lines show per-core totals, the cohort median and its interquartile range.\n"
           "The highlighted interval marks low-divergence copies, which can reflect recent expansion or homogenization.")
    if palette:
        fig.legend(
            handles=[Patch(facecolor=color, label=name, hatch=hatch, edgecolor="#576773", linewidth=0.35)
                     for name, color, hatch in palette.values()],
            loc="upper left", ncol=3, bbox_to_anchor=(0.035, 1 - 0.76 / height), fontsize=8,
        )
    panel_grid = fig.add_gridspec(1, 2, width_ratios=[6.1 * age_cols, 7.0], left=0.073, right=0.97,
                                 top=1 - 1.72 / height, bottom=0.64 / height, wspace=0.28)
    site_grid = panel_grid[0, 0].subgridspec(age_rows, age_cols, hspace=0.58, wspace=0.28)
    panel_b = panel_grid[0, 1].subgridspec(1, 2, width_ratios=(2.15, 2), wspace=0.05)
    fig.text(panel_grid[0, 0].get_position(fig).x0, 1 - 1.37 / height,
             "A. Divergence by chromosome", weight="semibold")
    fig.text(panel_grid[0, 1].get_position(fig).x0, 1 - 1.37 / height,
             "B. Recent fraction and dominant cluster", weight="semibold")
    y_limit = 1.13 * max((v.sum(axis=0).max() for v in spectra.values()), default=0) or 0.1
    for i, (chrom, labels) in enumerate(groups.items()):
        row, col = divmod(i, age_cols)
        ax = fig.add_subplot(site_grid[row, col])
        samples = np.stack([spectra[key] for key in labels])
        means = samples.mean(axis=0)
        base = np.zeros(len(edges)-1)
        ax.axvspan(0, _AGE_EDGES[0], facecolor="#E6F2EE", lw=0, zorder=0)
        for (_, color, hatch), band in zip(palette.values(), means):
            ax.stairs(base + band, edges, baseline=base, fill=True, facecolor=color, alpha=0.82,
                      hatch=hatch, edgecolor="#4E5A65", linewidth=0.33)
            base += band
        if len(labels) > 1:
            totals_by_bin = samples.sum(axis=1)
            lower, median, high = np.quantile(totals_by_bin, [0.25, 0.5, 0.75], axis=0)
            for line in totals_by_bin:
                ax.stairs(line, edges, color="#344859", linewidth=0.55, alpha=0.24)
            ax.stairs(high, edges, baseline=lower, color="#344859", fill=True, linewidth=0, alpha=0.20)
            ax.stairs(median, edges, color="#223648", linewidth=1.4)
        available = [stats[key] for key in labels if stats[key]["assigned_bp"]]
        median, fraction = (np.median([r[field] for r in available])
                            for field in ("median_dJC", "young_fraction")) if available else (None, None)
        note = f"{fraction:.1%} ≤0.03  •  median dJC {median:.3f}" if available else "No assigned mass"
        ax.text(0.985, 0.965, note, transform=ax.transAxes, ha="right", va="top", fontsize=8,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.87, "pad": 1.5})
        ax.set_title(f"{chrom}   ·   n = {len(labels)}", loc="left", pad=3)
        ax.set(ylim=(0, y_limit), xlim=(0, edges[-1]))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
        ax.grid(axis="y", zorder=0)
        ax.set_axisbelow(True)
        ax.set_xticks(ticks, tick_labels)
        if row == age_rows - 1 or i + age_cols >= len(groups):
            ax.set_xlabel("Jukes–Cantor divergence (dJC)")
        else:
            ax.tick_params(labelbottom=False)
    fig.text(0.020, 0.50, "Assigned repeat mass per bin (Mb)", rotation=90, ha="center", va="center")

    ordered = list(cores)
    positions = np.arange(len(ordered))
    fraction_ax = fig.add_subplot(panel_b[0, 0])
    text_ax = fig.add_subplot(panel_b[0, 1], sharey=fraction_ax)
    for pos, key in enumerate(ordered):
        record = stats[key]
        if (fraction := record["young_fraction"]) is not None:
            fraction_ax.barh(pos, fraction * 100, color=_LOW_DIV, alpha=0.88, height=0.53)
            fraction_ax.text(min(fraction * 100 + 1.8, 98), pos, f"{fraction:.1%}",
                             va="center", ha="right" if fraction > 0.83 else "left",
                             color="white" if fraction > 0.83 else "#344859", fontsize=7.7)
            text_ax.text(0.02, pos, f"{record['median_dJC']:.3f}   {record['dominant_family']}",
                         fontsize=8, va="center")
        else:
            text_ax.text(0.02, pos, "No assigned repeat mass", fontsize=8, va="center")
    for j in range(1, len(ordered)):
        if ordered[j][1] != ordered[j - 1][1]:
            for ax in (fraction_ax, text_ax):
                ax.axhline(j - 0.5, lw=0.5, color="#BCC8D0")
    fraction_ax.set(yticks=positions, yticklabels=[_label(key, cores) for key in ordered],
                    xlim=(0, 100), ylim=(len(ordered)-0.3, -0.7),
                    xlabel="Assigned bp with dJC ≤ 0.03 (%)")
    fraction_ax.grid(axis="x", zorder=0)
    fraction_ax.set_axisbelow(True)
    fraction_ax.tick_params(axis="y", labelsize=8)
    text_ax.set_title("Median dJC    Dominant cluster or family", loc="left", fontsize=8, pad=6)
    text_ax.set_axis_off()
    _save(fig, output, stem)


def _mantel_panels(compare_dir, chromosomes):
    path = compare_dir / "mantel_pairs.tsv"
    if not path.exists():
        return {}, {}
    points = defaultdict(list)
    for row in read_tsv(path):
        if row["method"] in _MANTEL_METHODS and (not chromosomes or row["chrom"] in chromosomes):
            points[row["chrom"], row["method"], row["gold"]].append(
                (float(row["gene_distance"]), float(row["centatom_distance"]))
            )
    stats = {
        (row["chrom"], row["method"], row["gold"]): row
        for row in read_tsv(compare_dir / "mantel_vs_gene.tsv")
    }
    gold_order = {"D_gene_chr": 0, "divergence_chr": 1}
    available = defaultdict(set)
    for chrom, _, gold in points:
        available[chrom].add(gold)
    selected = {
        chrom: min(golds, key=lambda name: (gold_order.get(name, len(gold_order)), name))
        for chrom, golds in available.items()
    }
    return {k: v for k, v in points.items() if selected[k[0]] == k[2]}, stats


def _mantel_number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def _distance_figure(compare_dir, output, chromosomes, cores=None):
    with np.load(compare_dir / "distance_matrices.npz", allow_pickle=False) as archive:
        matrix = archive["div_hist_abs_l1"]
        labels = archive["core_ids"]
        selected = ~archive["zero_coverage"] if "zero_coverage" in archive else np.ones(len(labels), dtype=bool)
        if cores is not None and "core_samples" in archive:
            selected &= [key in cores for key in zip(archive["core_samples"], archive["core_chromosomes"])]
        elif chromosomes:
            selected &= np.isin(archive["core_chromosomes"], list(chromosomes))
        matrix, labels = matrix[np.ix_(selected, selected)], labels[selected]
        if not len(labels):
            return
    scatter, stats = _mantel_panels(compare_dir, chromosomes)
    groups = sorted({key[0] for key in scatter})
    n = len(labels)
    longest_label = max(map(len, labels))
    label_room = max(0.85, 0.061 * longest_label + 0.25)
    height = max(4.5 + label_room, 0.185 * n + 2.15 + label_room, 2.75 * len(groups) + 1.5)
    heat_width = max(5.4 if groups else 7.8, 0.19 * n + 2.6)
    # Bound the square raster's memory as well as its pixel dimensions.
    height, heat_width = min(40., height), min(40., heat_width)
    fig = plt.figure(figsize=(heat_width + (7.2 if groups else 0), height))
    subtitle = "Each heatmap cell compares two cores. Darker blue means greater difference in repeat mass and divergence."
    if groups:
        subtitle += "\nEach dot compares the same accession pair using repeat and independently estimated gene distances."
    _title(fig, "Centromere repeat divergence distances", subtitle)
    outer = fig.add_gridspec(1, 2 if groups else 1,
                             width_ratios=[heat_width, 7.2] if groups else [heat_width],
                             top=1 - 1.13 / height, bottom=max(0.19, label_room / height),
                             left=0.045, right=0.97 if groups else 0.91, wspace=0.21)
    label_width = 1.6 + 0.07 * max(0, longest_label - 15)
    distance_grid = outer[0, 0].subgridspec(1, 4, width_ratios=[1, label_width, 5, 0.22],
                                           wspace=0.09)
    tree = fig.add_subplot(distance_grid[0, 0])
    heatmap = fig.add_subplot(distance_grid[0, 2])
    scale = fig.add_subplot(distance_grid[0, 3])
    badge_y = 1 - 0.86 / height
    fig.text(tree.get_position().x0, badge_y, "A. Pairwise repeat divergence & UPGMA tree",
             fontsize=10, weight="semibold")

    order = [0]
    if len(matrix) > 1:
        link = linkage(squareform(matrix), method="average")
        order = dendrogram(
            link, orientation="left", no_labels=True, ax=tree,
            link_color_func=lambda _: "#647484",
        )["leaves"]
        for collection in tree.collections:
            collection.set_linewidth(1)
    tree.set_title("UPGMA", loc="left", pad=8, fontsize=8)
    tree.set_ylim(0, 10 * n)
    tree.set_axis_off()

    ticks = np.arange(n) * 10 + 5
    reordered = [labels[index] for index in order]
    edges = np.arange(n + 1) * 10
    artist = heatmap.pcolormesh(
        edges, edges, matrix[np.ix_(order, order)], cmap="Blues", vmin=0,
        vmax=float(matrix.max()) or 1, shading="flat",
    )
    heatmap.set_title("Absolute histogram distance", loc="left", pad=8)
    stride = max(1, (n + 199) // 200)
    heatmap.set_xticks(ticks[::stride], reordered[::stride], rotation=51, ha="right", rotation_mode="anchor")
    heatmap.set_yticks(ticks[::stride], reordered[::stride])
    heatmap.tick_params(axis="both", length=0, labelsize=8, pad=3)
    colorbar = fig.colorbar(artist, cax=scale)
    colorbar.solids.set_rasterized(False)
    scale.set_title("Mb", fontsize=8, pad=7)

    if groups:
        fig.text(outer[0, 1].get_position(fig).x0, badge_y,
                 "B. Correlation with independent gene lineage distance", fontsize=10, weight="semibold")
        scatter_grid = outer[0, 1].subgridspec(len(groups), len(_MANTEL_METHODS),
                                                wspace=0.43, hspace=0.69)
        for i, chrom in enumerate(groups):
            for j, (method, (label, color)) in enumerate(_MANTEL_METHODS.items()):
                ax = fig.add_subplot(scatter_grid[i, j])
                ax.set_title(f"{chrom} · {label}", loc="left", pad=8)
                key = next((k for k in scatter if k[:2] == (chrom, method)), None)
                if key is None:
                    ax.set_axis_off()
                    continue
                x, y = np.asarray(scatter[key]).T
                ax.scatter(x, y, facecolor=color, edgecolor="white", linewidth=0.35,
                           alpha=0.78, s=24)
                ax.set_xlabel("Gene lineage distance" if key[2] == "D_gene_chr" else key[2])
                ax.set_ylabel("L1 distance (Mb)" if j == 0 else "Flow objective")
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
                ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
                ax.ticklabel_format(axis="x", style="sci", scilimits=(-3, 3), useMathText=True)
                row = stats[key]
                statistics = [_mantel_number(row.get(field))
                              for field in ("mantel_r", "spearman_rho", "mantel_p")]
                r, rho, p_value = [f"{value:{form}}" if np.isfinite(value) else "NA"
                                   for value, form in zip(statistics, (".2f", ".2f", ".3g"))]
                low, high = ax.get_ylim()
                ax.set_ylim(low, high + 0.24 * (high - low))
                ax.text(0.03, 0.97, f"Mantel r = {r}   Spearman ρ = {rho}\nPermutation p = {p_value}   n = {row.get('n_samples') or 'NA'}",
                        transform=ax.transAxes, va="top", fontsize=7.5,
                        color="#526475")
    _save(fig, output, "fig2_distance_and_tree")


def _legacy_flow_labels(compare_dir, cores):
    path = compare_dir / "turnover_by_cluster.tsv"
    result = defaultdict(dict)
    if path.exists():
        for row in read_tsv(path):
            key = row["sample"], row["chrom"]
            if key in cores:
                for tag, field in (("creation", "Creation_Mb"), ("destruction", "Destruction_Mb")):
                    amount = float(row[field])
                    if amount > result[key].get(tag, (0, ""))[0]:
                        result[key][tag] = amount, row["cluster"]
    return result


def _age_changes(compare_dir, displayed_keys):
    path = compare_dir / "turnover_by_cluster_age.tsv"
    if not path.exists():
        return None
    bands = {name: i for i, name in enumerate(_AGE_BANDS)}
    changes = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = row["sample"], row["chrom"]
            if key in displayed_keys and (delta := float(row["Net_Change_Mb"])):
                changes[key].append((row["cluster"], bands[row["age_band"]], delta))
    return changes


def _age_change_matrix(compare_dir, displayed_keys, changes=None):
    if changes is None:
        changes = _age_changes(compare_dir, displayed_keys)
    if changes is None:
        return None
    sizes = Counter(chrom for _, chrom in displayed_keys)
    groups = sorted(sizes)
    indices = {chrom: i for i, chrom in enumerate(groups)}
    mass = defaultdict(lambda: np.zeros((len(groups), len(_AGE_BANDS))))
    for key in sorted(displayed_keys):
        for cluster, band, delta in changes.get(key, ()):
            mass[cluster][indices[key[1]], band] += delta
    group_sizes = np.array([sizes[chrom] for chrom in groups])[:, None]
    for matrix in mass.values():
        matrix /= group_sizes
    ordered = sorted(mass, key=lambda cluster: (-np.abs(mass[cluster]).sum(), cluster))
    top = [cluster for cluster in ordered if np.abs(mass[cluster]).sum() > 1e-12][:9]
    return groups, [(cluster, mass[cluster].ravel()) for cluster in top]


def _flux_figure(compare_dir, output, cores, cluster_labels):
    rows = [row for row in read_tsv(compare_dir / "turnover_by_sample.tsv")
            if (row["sample"], row["chrom"]) in cores]
    rows.sort(key=lambda row: (row["chrom"], row["sample"]))
    legacy = (_legacy_flow_labels(compare_dir, cores)
              if rows and "dominant_destruction_cluster" not in rows[0] else {})
    indexed = {(r["sample"], r["chrom"]): r for r in rows}
    changes = _age_changes(compare_dir, indexed)
    pages = _group_pages(indexed, 48, 48) or [[]]
    for number, keys in enumerate(pages, 1):
        flux = _age_change_matrix(compare_dir, keys, changes) if changes is not None else None
        _flux_page([indexed[k] for k in keys], cores, cluster_labels, legacy, flux, output,
                   _page_stem("fig3_turnover_flux", number, pages))


def _flux_page(rows, cores, cluster_labels, legacy, flux, output, stem):
    groups, changes = flux if flux is not None else ([], [])
    a_height = max(1.65, 0.35 * len(rows))
    b_height = max(1.65, 0.31 * len(changes)) if changes else 0.55
    height = a_height + b_height + 3.10
    fig = plt.figure(figsize=(max(14.2, len(groups) * 1.65 + 4.8), height))
    _title(fig, "Repeat mass turnover and divergence-band changes",
           "The left half of each bar is the reference and the right half is the target.\n"
           "Matched mass appears on both sides. The colored ends show unmatched mass.")
    fig.legend(
        handles=[Patch(color=color, label=label) for color, label in (
            (_TRANSPORT, "Matched mass"), (_DESTRUCTION, "Unmatched reference"), (_CREATION, "Unmatched target"))],
        ncol=3, loc="upper left", bbox_to_anchor=(0.03, 1 - 0.75 / height),
    )
    grids = fig.add_gridspec(2, 1, height_ratios=(a_height, b_height), left=0.047, right=0.96,
                            top=1 - 1.64 / height, bottom=0.77 / height,
                            hspace=1.23 / ((a_height + b_height) / 2))
    body = grids[0].subgridspec(1, 4, width_ratios=(3.10, 2.60, 5.1, 2.60), wspace=0.08)
    labels, losses, flow_ax, gains = [fig.add_subplot(body[0, i]) for i in range(4)]
    fig.text(labels.get_position().x0, 1 - 1.34 / height,
             "A. Bidirectional flow", weight="semibold")
    labels.set_title("Target and reference", loc="left", pad=3)
    losses.set_title("Top loss (−Mb)", loc="left", color="#764F72", pad=3)
    gains.set_title("Top gain (+Mb)", loc="left", color="#99551B", pad=3)
    transported, creation, destruction = [
        np.array([float(row[field]) for row in rows])
        for field in ("Transported_Mb", "Creation_Mb", "Destruction_Mb")
    ]
    y = np.arange(len(rows))
    flow_ax.barh(y, -transported, height=0.56, color=_TRANSPORT)
    flow_ax.barh(y, transported, height=0.56, color=_TRANSPORT)
    flow_ax.barh(y, -destruction, left=-transported, height=0.56, color=_DESTRUCTION)
    flow_ax.barh(y, creation, left=transported, height=0.56, color=_CREATION)
    flow_ax.axvline(0, color="#223648", linewidth=0.75)
    bound = max((max(float(r["Source_TE_Mb"]), float(r["Target_TE_Mb"])) for r in rows), default=0) or 1
    flow_ax.set_xlim(-bound * 1.03, bound * 1.03)
    ticks = MaxNLocator(nbins=3).tick_values(0, bound)
    ticks = ticks[(ticks > 0) & (ticks <= bound)]
    flow_ax.set_xticks(np.r_[-ticks[::-1], 0, ticks])
    flow_ax.xaxis.set_major_formatter(lambda value, _: f"{abs(value):.3g}")
    flow_ax.set_xlabel("← Reference core (Mb)       Target core (Mb) →")
    flow_ax.set_yticks([])
    flow_ax.grid(axis="x")
    flow_ax.set_axisbelow(True)
    for ax in (labels, losses, flow_ax, gains):
        ax.set_ylim(max(len(rows), 1) - 0.44, -0.56)
    for ax in (labels, losses, gains):
        ax.set_axis_off()

    if not rows:
        labels.text(0, 0, "No turnover comparisons", fontsize=8, va="center")
    for i, row in enumerate(rows):
        key = row["sample"], row["chrom"]
        labels.text(0, i - 0.15, _label(key, cores), va="center", fontsize=8.4, weight="semibold")
        labels.text(0, i + 0.18, f"Ref. {row['Reference']}", va="center", fontsize=7.2, color="#526475")
        for tag, ax, sign, color in (("destruction", losses, "−", "#764F72"),
                                     ("creation", gains, "+", "#99551B")):
            amount, cluster = legacy.get(key, {}).get(tag, (0, ""))
            if f"dominant_{tag}_mb" in row:
                amount = float(row[f"dominant_{tag}_mb"] or 0)
                cluster = row[f"dominant_{tag}_cluster"]
            if cluster and amount > 0:
                label = f"{cluster_labels.get(cluster, cluster)} ({sign}{amount:.2f})"
                if len(label) > 38:
                    family = cluster_labels.get(cluster, cluster).removeprefix(cluster).strip()
                    label = f"{cluster} ({sign}{amount:.2f})\n{family}"
                ax.text(0, i, label, fontsize=8, va="center", color=color, linespacing=0.94)
            else:
                ax.text(0, i, "—", fontsize=8, va="center", color="#7D8B95")
        if i and row["chrom"] != rows[i - 1]["chrom"]:
            for ax in (labels, losses, flow_ax, gains):
                ax.axhline(i - 0.48, color="#CDD6DF", linewidth=0.65)

    age_grid = grids[1].subgridspec(1, 3, width_ratios=(2.5, 9.1, 0.17), wspace=0.09)
    heat = fig.add_subplot(age_grid[0, 1])
    fig.text(labels.get_position().x0, heat.get_position().y1 + 0.38 / height,
             "B. Net mass change by cluster, divergence band and chromosome", weight="semibold")
    if not changes:
        heat.set_axis_off()
        message = "Age-band table unavailable" if flux is None else "Displayed pairs show no net change"
        heat.text(0, 0.85, message, fontsize=8, color="#526475")
    else:
        color_ax = fig.add_subplot(age_grid[0, 2])
        labels_b, numbers = zip(*changes)
        values = np.stack(numbers)
        limit = float(np.abs(values).max())
        cmap = LinearSegmentedColormap.from_list("net_change", ("#865682", "#FCFAF9", "#CF8135"))
        artist = heat.pcolormesh(values, cmap=cmap, vmin=-limit, vmax=limit,
                                 shading="flat", linewidth=0.45, edgecolors="white")
        scale = fig.colorbar(artist, cax=color_ax)
        scale.solids.set_rasterized(False)
        scale.set_ticks([-limit, 0, limit], labels=[f"−{limit:.2g}", "0", f"+{limit:.2g}"])
        color_ax.set_title("Mb", fontsize=8, pad=5)
        total_columns = len(_AGE_BANDS) * len(groups)
        short_labels = ("Young", "Mid", "Old")
        ticks = _AGE_LABELS if len(groups) == 1 else short_labels * len(groups)
        heat.set(xticks=np.arange(total_columns) + 0.5, xticklabels=ticks,
                 yticks=np.arange(len(changes)) + 0.5,
                 yticklabels=[cluster_labels.get(cluster, cluster) for cluster in labels_b],
                 ylim=(len(changes), 0))
        heat.tick_params(length=0, labelsize=8)
        for index, chrom in enumerate(groups):
            left = index * len(_AGE_BANDS)
            if index:
                heat.axvline(left, color="#7F8C98", linewidth=0.8)
            heat.text((left + len(_AGE_BANDS) / 2) / total_columns, 1.03, chrom, ha="center", va="bottom",
                      transform=heat.transAxes, fontsize=8.5, weight="semibold")
        if len(groups) <= 6:
            for i, row in enumerate(values):
                for j, value in enumerate(row):
                    heat.text(j + 0.5, i + 0.5, f"{value:+.3g}" if abs(value) > 1e-12 else "0",
                              ha="center", va="center", fontsize=8,
                              color="white" if abs(value) > 0.70 * limit else "#273443")
        bands = "   ·   ".join(_AGE_LABELS)
        heat.set_xlabel("Mean target minus reference (Mb per displayed pair)"
                        + (f"\n{bands}" if len(groups) > 1 else ""))
    _save(fig, output, stem)


def _bed_intervals(path):
    segments = defaultdict(list)
    if path is None:
        return segments
    for chrom, start, end, _ in read_bed(path):
        segments[chrom].append((start, end))
    return segments


def _boundary_metrics(call, reference):
    start, end = call
    ref_start, ref_end = reference
    overlap = max(0, min(end, ref_end) - max(start, ref_start))
    union = end - start + ref_end - ref_start - overlap
    error = 100 * (abs(start - ref_start) + abs(end - ref_end)) / (2 * (ref_end - ref_start))
    return overlap / union, error


def _plot_signal(ax, scoring, mode=None):
    mid = [(int(row["start0"]) + int(row["end0"])) / 2e6 for row in scoring]
    field = "redundancy_score" if mode == "satellite" else "score"
    raw = [float(row.get(field, row["score"])) for row in scoring]
    if scoring[0].get("segment_mean"):
        edges = [int(row["start0"]) / 1e6 for row in scoring]
        edges.append(int(scoring[-1]["end0"]) / 1e6)
        fit = [float(row["segment_mean"]) for row in scoring]
        ax.stairs(fit, edges, baseline=None, color="#3A556E", linewidth=1, zorder=4)
    else:
        fit = [float(row["smoothed_score"]) for row in scoring]
        ax.plot(mid, fit, color="#3A556E", linewidth=1, zorder=4)
    ax.plot(mid, raw, color="#7D9AAF", linewidth=0.6, zorder=3)
    if scoring[0].get("threshold"):
        threshold = float(scoring[0]["threshold"])
        ax.axhline(threshold, color="#787F86", linestyle=":", linewidth=0.7, zorder=3)
        fit.append(threshold)
    return min(min(raw), min(fit)), max(max(raw), max(fit))


def _binned_atoms(atoms, edges, *, top_cluster=""):
    """Allocate physical bp to each position and age bin by intersection length."""
    mass = np.zeros((2, len(_AGE_BANDS), len(edges) - 1))
    weighted_div = np.zeros((2, len(edges) - 1))
    top_mass = np.zeros_like(weighted_div)
    for start, end, _, div, cluster, channel in atoms:
        first = max(0, np.searchsorted(edges, start, side="right") - 1)
        last = min(len(edges) - 1, np.searchsorted(edges, end, side="left"))
        if first >= last:
            continue
        overlap = np.minimum(end, edges[first + 1:last + 1]) - np.maximum(start, edges[first:last])
        ch = int(channel == "REP")
        band = np.searchsorted(_AGE_EDGES, div, side="left")
        mass[ch, band, first:last] += overlap
        weighted_div[ch, first:last] += overlap * div
        if cluster == top_cluster:
            top_mass[ch, first:last] += overlap
    return mass, weighted_div, top_mass


def _fraction(numerator, denominator):
    numerator, denominator = np.broadcast_arrays(numerator, denominator)
    return np.divide(numerator, denominator, where=denominator > 0,
                     out=np.full_like(numerator, np.nan, dtype=float))


def _plot_strips(age_ax, channel_ax, atoms, extent, cmap):
    start, end = extent
    edges = np.linspace(start, end, 97)
    clusters = Counter()
    for _, _, bp, _, cluster, _ in atoms:
        clusters[cluster] += bp
    top = min(clusters, key=lambda key: (-clusters[key], key)) if clusters else ""
    mass, divergence, top_mass = _binned_atoms(atoms, edges, top_cluster=top)
    channel_mass = mass.sum(axis=1)
    assigned = channel_mass.sum(axis=0)
    divergence = _fraction(divergence.sum(axis=0), assigned)
    channel = channel_mass.argmax(axis=0)
    winner_mass = channel_mass[channel, np.arange(len(channel))]
    primary = top_mass[channel, np.arange(len(channel))] > winner_mass / 2
    colors = matplotlib.colors.ListedColormap(("#8BB3B9", "#387D87", "#BF9CB5", "#89567D"))
    classes = np.where(assigned > 0, 2 * channel + primary, np.nan)
    for ax, signal, palette, top_value in ((age_ax, divergence, cmap, .15), (channel_ax, classes, colors, 3)):
        ax.set_facecolor("#EBEFF2")
        ax.pcolormesh(edges / 1e6, [0, 1], signal[np.newaxis, :],
                      vmin=0, vmax=top_value, cmap=palette, shading="flat")
        ax.set(xlim=(start / 1e6, end / 1e6), yticks=[])
        for side in ("top", "left", "right"):
            ax.spines[side].set_visible(False)
    age_ax.tick_params(axis="x", labelbottom=False, bottom=False)
    channel_ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    channel_ax.tick_params(axis="x", labelsize=7, pad=1)
    return top


def _spatial_figure(cores, core_extents, refine_dir, truth, output):
    summary = {}
    profiles = defaultdict(list)
    if refine_dir is not None and (refine_dir / "refine_summary.tsv").is_file():
        summary = {(row["sample"], row["chrom"]): row for row in read_tsv(refine_dir / "refine_summary.tsv")
                   if (row["sample"], row["chrom"]) in cores}
    if summary and (refine_dir / "window_profiles.tsv.gz").is_file():
        for row in read_tsv(refine_dir / "window_profiles.tsv.gz"):
            key = row["sample"], row["chrom"]
            if key in cores:
                profiles[key].append(row)
    keys = list(cores)
    for start in range(0, len(keys), 24):
        page = {key: cores[key] for key in keys[start:start + 24]}
        stem = "fig4_spatial_refinement"
        if len(keys) > 24:
            stem += f"_p{start // 24 + 1}"
        _spatial_page(page, core_extents, summary, profiles, truth or {}, output, stem)


def _spatial_page(cores, core_extents, summary, profiles, truth, output, stem):
    ncols = min(len(cores), 4 if len(cores) > 9 else 3)
    nrows = (len(cores) + ncols - 1) // ncols
    height = 2.34 * nrows + 2.43
    fig = plt.figure(figsize=(max(10.8, 3.55 * ncols + 0.67), height))
    grids = fig.add_gridspec(nrows, ncols, left=0.082 if ncols == 1 else 0.067, right=0.98,
                            top=1 - 1.88 / height, bottom=0.57 / height, hspace=0.52, wspace=0.28)
    signal = ("Upper tracks show redundancy in satellite mode and self-similarity in TE mode. "
              if summary else "The supplied cores are shown on genomic coordinates. ")
    subtitle = signal + ("Gold marks the independent reference." if truth else "")
    _title(fig, "Centromere refinement and spatial repeat composition" if summary else "Spatial repeat composition",
           subtitle + "\nThe two lower strips zoom into each refined or supplied core. Gray marks bins without assigned repeats.")
    cmap = LinearSegmentedColormap.from_list("divergence", ("#197D81", "#E5BE59", "#A34734"))
    cmap.set_bad((0, 0, 0, 0))
    scale = fig.add_axes([0.775, 1 - 1.15 / height, 0.172, 0.10 / height])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=Normalize(0, .15), cmap=cmap), cax=scale,
                      orientation="horizontal", ticks=[0, .05, .10, .15])
    cb.solids.set_rasterized(False)
    cb.set_ticklabels(["0.00", "0.05", "0.10", "≥0.15"])
    cb.ax.tick_params(labelsize=7, length=2, pad=1)
    cb.ax.set_title("Mean dJC of assigned bp", fontsize=8, pad=2)
    legend = []
    if summary:
        legend = [
            Line2D([0], [0], color="#7D9AAF", label="Window signal"),
            Patch(facecolor="#E4EDF8", label="CentAtom core"),
        ]
    if any(rows[0].get("segment_mean") for rows in profiles.values() if rows):
        legend.extend([Line2D([0], [0], color="#3A556E", label="Fitted step levels"),
                       Line2D([0], [0], color="#7090AA", linestyle="--", label="Coarse boundary")])
    if any(rows[0].get("threshold") for rows in profiles.values() if rows):
        legend.extend([Line2D([0], [0], color="#3A556E", label="Legacy smoothed score"),
                       Line2D([0], [0], color="#787F86", linestyle=":", label="Legacy threshold")])
    if truth:
        legend.append(Line2D([0], [0], color="#B98123", linewidth=3, label="Reference interval"))
    if legend:
        fig.legend(handles=legend, loc="upper left", ncol=3, fontsize=8,
                   bbox_to_anchor=(0.027, 1 - 0.77 / height))
    fig.legend(handles=[Patch(color=color, label=label) for color, label in (
        ("#8BB3B9", "SAT"), ("#387D87", "SAT, dominant cluster"), ("#BF9CB5", "REP"),
        ("#89567D", "REP, dominant cluster"))], loc="upper left", ncol=4, fontsize=8,
        bbox_to_anchor=(0.027, 1 - 1.35 / height))

    for panel, (key, atoms) in enumerate(cores.items()):
        ix, iy = divmod(panel, ncols)
        cell = grids[ix, iy].subgridspec(4, 1, height_ratios=(1.15, 0.26, 0.16, 0.16), hspace=0.07)
        ax = fig.add_subplot(cell[0])
        age_ax = fig.add_subplot(cell[2])
        channel_ax = fig.add_subplot(cell[3], sharex=age_ax)
        ref = summary.get(key)
        scoring = profiles.get(key)
        mode = ref.get("selected_mode") if ref is not None and ref.get("method") != "threshold" else None
        low, high = _plot_signal(ax, scoring, mode) if scoring else (0, 1)
        scale_range = high - low or 1
        status = ", low confidence" if ref and ref.get("qc_status") == "low_confidence" else ""
        title = _panel(panel, _label(key, core_extents)) + (f"  [{mode}{status}]" if mode else "")
        ax.set_title(title, loc="left", pad=4)
        if ref is not None:
            call = core_extents[key]
            ax.axvspan(call[0] / 1e6, call[1] / 1e6, color="#E4EDF8", linewidth=0, zorder=0)
            if ref.get("method") == "changepoint" and ref.get("coarse_start0") and ref.get("coarse_end0"):
                coarse = int(ref["coarse_start0"]) / 1e6, int(ref["coarse_end0"]) / 1e6
                ax.vlines(coarse, low, high, colors="#7090AA", linestyles="--", linewidth=0.7, zorder=2)
            ax.set_xlim(int(ref["start0"]) / 1e6, int(ref["end0"]) / 1e6)
        else:
            start, end = core_extents[key]
            ax.set_xlim(start / 1e6, end / 1e6)
        sample, chrom = key
        spans = truth.get(f"{sample}/{chrom}", truth.get(f"{sample}_{chrom}", truth.get(chrom, ())))
        for first, last in spans:
            ax.hlines(high + 0.06 * scale_range, first / 1e6, last / 1e6,
                      linewidth=2.5, color="#B98123", alpha=0.85, zorder=5)
        if truth and ref is not None:
            qc = "IoU = NA | err = NA"
            if len(spans) == 1:
                iou, error = _boundary_metrics(call, spans[0])
                qc = f"IoU {iou:.2f}  ·  err {error:.1f}%"
            ax.text(0.985, 0.05, qc, transform=ax.transAxes, ha="right", va="bottom", fontsize=7,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.93, "pad": 1.1})
        ax.set_ylim(low - 0.04 * scale_range, high + 0.15 * scale_range)
        ax.tick_params(axis="both", labelsize=7.5, pad=1)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ticks = MaxNLocator(nbins=3).tick_values(low, high)
        ax.set_yticks(ticks[(ticks >= low) & (ticks <= high)] if scoring else [])
        if not scoring:
            ax.text(0.5, 0.5, "No refinement signal", ha="center", va="center", transform=ax.transAxes,
                    fontsize=8, color="#526475")
        top = _plot_strips(age_ax, channel_ax, atoms, core_extents[key], cmap)
        if top:
            channel_ax.text(0.99, 0.53, top, transform=channel_ax.transAxes, ha="right", va="center",
                            fontsize=6.8, bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.93, "pad": 0.55})
        if iy == 0:
            age_ax.set_ylabel("dJC", rotation=0, ha="right", va="center", fontsize=7.4, labelpad=2)
            channel_ax.set_ylabel("Channel", rotation=0, ha="right", va="center", fontsize=7.4, labelpad=2)
    fig.supxlabel("Genomic position (Mb)", y=0.10 / height)
    if summary:
        modes = {row.get("selected_mode", "te") for row in summary.values() if row.get("method") != "threshold"}
        satellite_only = modes == {"satellite"} and all(r.get("method") != "threshold" for r in summary.values())
        fig.supylabel("15-mer redundancy" if satellite_only else "15-mer window score", x=0.015)
    _save(fig, output, stem)


def _center_edge(weighted_div, mass):
    center = _fraction(weighted_div[8:12].sum(), mass[8:12].sum()).item()
    edges = _fraction(weighted_div[:2].sum() + weighted_div[-2:].sum(),
                      mass[:2].sum() + mass[-2:].sum()).item()
    return center, edges


def _gradient_data(cores, core_extents, output):
    values = {}
    bins, differences = [], []
    for (sample, chrom), atoms in cores.items():
        edges = np.linspace(*core_extents[sample, chrom], 21)
        ages, divergences, _ = _binned_atoms(atoms, edges)
        values[sample, chrom] = ages, divergences
        mass = ages.sum(axis=(0, 1))
        means = _fraction(divergences.sum(axis=0), mass)
        for i in range(len(mass)):
            bins.append({
                "sample": sample, "chrom": chrom, "bin": i + 1, "relative_start": i / 20 - 0.5,
                "relative_end": (i + 1) / 20 - 0.5, "bin_bp": edges[i+1] - edges[i],
                "assigned_bp": mass[i], "mean_dJC": means[i] if mass[i] else "",
                "SAT_bp": ages[0, :, i].sum(), "REP_bp": ages[1, :, i].sum(),
                **{f"{band}_bp": ages[:, j, i].sum() for j, band in enumerate(_AGE_BANDS)},
            })
        for channel, d, m in (
            ("all", divergences.sum(axis=0), mass), ("SAT", divergences[0], ages[0].sum(axis=0)),
            ("REP", divergences[1], ages[1].sum(axis=0)),
        ):
            center, edge = _center_edge(d, m)
            differences.append({
                "sample": sample, "chrom": chrom, "channel": channel,
                "center_dJC": center if np.isfinite(center) else "",
                "edge_dJC": edge if np.isfinite(edge) else "",
                "center_minus_edge_dJC": center - edge if np.isfinite(center) and np.isfinite(edge) else "",
            })
    write_tsv(output / "spatial_age_bins.tsv", list(bins[0]), bins)
    write_tsv(output / "spatial_age_center_edge.tsv", list(differences[0]), differences)
    return values


def _gradient_line(ax, series, color, label, x):
    per_core = np.stack([_fraction(divergence, mass) for mass, divergence in series])
    cover = np.flatnonzero(np.isfinite(per_core).any(axis=0))
    percentiles = np.full((3, len(x)), np.nan)
    if len(cover):
        percentiles[:, cover] = np.nanquantile(per_core[:, cover], [0.25, 0.50, 0.75], axis=0)
        low, median, high = percentiles
        ax.fill_between(x, low, high, color=color, alpha=0.20, linewidth=0)
        ax.plot(x, median, color=color, label=label, lw=1.35, marker="o", markersize=2.8)
    pairs = np.array([_center_edge(div, bp) for bp, div in series])
    pairs = pairs[np.isfinite(pairs).all(axis=1)]
    if not len(pairs):
        return f"{label} · no complete center–edge pairs"
    center, edge = np.median(pairs, axis=0)
    delta = pairs[:, 0] - pairs[:, 1]
    summary = f"{label} · center {center:.3f}   edge {edge:.3f}   Δ {np.median(delta):+.3f}   n={len(pairs)}"
    if len(pairs) >= 5:
        p = wilcoxon(delta).pvalue if np.any(delta) else 1.0
        summary += f"   paired p={p:.3g}"
    return summary


def _gradient_composition(ax, matrices, x):
    mass = np.sum(matrices, axis=0)
    assigned = mass.sum(axis=(0, 1))
    fractions = _fraction(mass.sum(axis=0), assigned)
    base = np.zeros(len(x))
    for color, band in zip(_AGE_COLORS, fractions):
        height = np.nan_to_num(band) * 100
        ax.bar(x, height, bottom=base, width=4.4, color=color)
        base += height
    ax.plot(x, _fraction(mass[0].sum(axis=0), assigned) * 100, color="#23384A", marker="o",
            ms=2.7, lw=1, linestyle="--")
    ax.set_ylim(0, 110)
    ax.set_ylabel("Assigned repeat bp (%)")
    ax.set_yticks([0, 25, 50, 75, 100])


def _gradient_figure(cores, core_extents, output, data=None):
    if data is None:
        data = _gradient_data(cores, core_extents, output)
    grouped = defaultdict(list)
    one_sample = len({sample for sample, _ in cores}) == 1
    for key in cores:
        grouped["All displayed cores" if one_sample else key[1]].append(data[key])
    groups = list(grouped)
    pages = [groups[i:i + 20] for i in range(0, len(groups), 20)]
    for number, page in enumerate(pages, 1):
        _gradient_page({g: grouped[g] for g in page}, one_sample, output,
                       _page_stem("fig5_spatial_age_gradient", number, pages))


def _gradient_page(grouped, one_sample, output, stem):
    height = 2.37 * len(grouped) + 2.18
    fig = plt.figure(figsize=(13.1, height))
    _title(fig, "Spatial repeat divergence from core edge to midpoint",
           "Every core is divided into 20 equal relative-position bins. Assigned repeat bp are allocated by exact overlap.\n"
           "Center comprises the middle 20% of each core. Edges pool the first and last 10%.")
    fig.legend(handles=[Patch(color=color, label=label) for color, label in zip(_AGE_COLORS, _AGE_LABELS)]
               + [Line2D([0], [0], color="#23384A", linestyle="--", marker="o", ms=3, label="SAT fraction")],
               loc="upper left", ncol=4, fontsize=8, bbox_to_anchor=(0.035, 1 - 0.78 / height))
    grid = fig.add_gridspec(len(grouped), 2, left=0.076, right=0.97,
                           top=1 - 1.67 / height, bottom=0.62 / height, wspace=0.30, hspace=0.54)
    for i, (group, pairs) in enumerate(grouped.items()):
        ax, bars = [fig.add_subplot(grid[i, j]) for j in range(2)]
        x = np.linspace(-47.5, 47.5, 20)
        if one_sample:
            lines = [_gradient_line(ax, [(a[ch].sum(axis=0), d[ch]) for a, d in pairs],
                                    _CHANNEL_COLORS[channel], channel, x)
                     for ch, channel in enumerate(("SAT", "REP"))]
        else:
            lines = [_gradient_line(ax, [(a.sum(axis=(0, 1)), d.sum(axis=0)) for a, d in pairs],
                                    _LOW_DIV, group, x)]
        low, high = ax.get_ylim()
        ax.set_ylim(max(0, low), high + (0.36 if one_sample else 0.26) * (high - low))
        ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=8,
                color="#526475")
        ax.axvspan(-10, 10, facecolor="#EDF3F5", zorder=0)
        ax.set_ylabel("Median of per-core mean dJC")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        if one_sample and ax.get_legend_handles_labels()[0]:
            ax.legend(loc="lower right", ncol=2, fontsize=8)
        for pos, panel in enumerate((ax, bars)):
            prefix = ("A. Divergence profile" if pos == 0 else "B. Divergence-band composition") if not i else ""
            panel.set_title(f"{prefix}  ·  {group}" if prefix else group, loc="left", pad=5)
            panel.axvline(0, color="#86939C", lw=0.65, linestyle=":")
            panel.set(xlim=(-50, 50), xticks=[-50, -25, 0, 25, 50])
            panel.set_axisbelow(True)
            panel.grid(axis="y")
            if i == len(grouped) - 1:
                panel.set_xlabel("Relative position (% of inferred core)")
            else:
                panel.tick_params(labelbottom=False)
        _gradient_composition(bars, [m for m, _ in pairs], x)
    _save(fig, output, stem)


_FIGURE_GUIDE = """# How to read the CentAtom figures | CentAtom 图表导读

## Fig. 0 · Whole-chromosome dual-signal scan | 全染色体双信号定位扫描图

Gray shows raw 15-mer redundancy. Blue shows the monomer-gated satellite score and terracotta shows local similarity contrast in TE mode. Each trace is scaled to its positive peak, retaining negative contrast. Dashed lines bound the refined core. The gold bar marks the supplied reference. IoU measures overlap with the union of its intervals. SNR comes from refinement. Score heights are relative within a locus.

灰线为原始 15-mer 冗余度，蓝线为经单体周期筛选的卫星重复评分，红褐线为转座元件模式下的局部相似性对比度。各曲线按自身正峰值归一化，保留负值。虚线标记精修边界，金色横条为外部参照。IoU 表示精修区间与参照区间并集的交并比，SNR 为精修信噪比。

A muted, dashed interval marked `low_confidence` has weak TE localization contrast. Collapsed or missing repeats can produce this pattern. Check assembly gaps and independent centromere evidence before interpreting the boundaries. Panels omit `no_signal` loci when other loci are available unless explicitly selected. The summary tables retain every core.

灰色虚线框标记的 `low_confidence` 区间具有较弱的转座元件定位信号，可能与重复阵列折叠或组装缺失有关。解读边界前请核对组装缺口和独立着丝粒证据。存在其他可显示区间时，图中默认省略未指定的 `no_signal` 记录，汇总表保留全部核心区。

## Fig. 1 · Repeat divergence landscape | 重复序列分化景观

**A.** Each chromosome panel shows mass assigned to each dJC bin in megabases. Colored stacks show the mean mass per cluster, and hatched stacks denote the SAT channel. Thin lines, the dark line and its shaded band show per-core total mass, its median and its interquartile range. A `≥` bin retains the high-divergence tail. If at least 65% of assigned bp have `dJC ≤ 0.06`, the main range is capped at 0.12 to expand the early peak. The highlighted band marks `dJC ≤ 0.03`. Annotations are medians of per-core summaries.

**B.** Each row reports the percentage of assigned bp at `dJC ≤ 0.03`, the bp-weighted median divergence and the dominant cluster by assigned bp. Parentheses give the predominant annotated family by bp, or the repeat channel when family annotations are unavailable. The underlying per-core values are in `recent_burst_summary.tsv`.

每条染色体展示参考共识序列的 Jukes–Cantor 分化度（dJC）与分配重复质量。堆叠按簇显示平均质量。细线为单个核心区，深色线和阴影为总质量中位数与四分位距。右侧逐核心区显示低分化比例、中位分化度和优势簇。低分化可见于近期扩增或序列均质化。dJC 是分化指标，无法单独推断年代。

## Fig. 2 · Repeat divergence distances | 重复序列距离

**A.** Each heatmap cell is the absolute histogram L1 distance (`div_hist_abs_l1`) between two cores. It sums the absolute differences in Mb across matched cluster × divergence bins. Differences in assigned repeat mass and in its distribution both contribute. The UPGMA tree groups cores using the same distances. `div_hist_unit_l1` in the comparison tables rescales each core to unit assigned mass before measuring L1, so it focuses on proportions across cluster and divergence bins.

**B.** Where independent gene distances are available, each dot is one pair of accessions on the labeled chromosome. The x-axis gives the gene-lineage distance. The y-axis shows the absolute histogram L1 distance or the exact within-cluster TV-partial flow objective. The latter matches repeat mass only within each cluster and considers divergence, integrity and the cost of unmatched mass. The panels give Mantel Pearson `r`, Spearman `ρ` and the Mantel label-permutation `p` value.

深色单元表示重复组成、分化分布或总量差异较大。按单位质量归一化后，可检验绝对距离是否主要随重复总量变化。右侧散点衡量重复差异与独立基因谱系距离的一致程度。UPGMA 是基于重复距离的聚类，图中的谱系一致性由散点和置换检验衡量。

## Fig. 3 · Repeat mass turnover | 重复质量周转

**A.** The row label identifies the target core and its named comparison reference. Source mass extends left and target mass extends right. Blue records the same matched mass on both sides. Purple and orange show unmatched source and target mass, respectively. The margins name the cluster with the largest unmatched mass on each side and its magnitude in Mb.

**B.** The heatmap shows target minus reference Mb for each cluster and divergence band. Within a chromosome, the plotted values average its displayed target-reference pairs. The shared cluster rows are ranked by the sum of absolute mean changes across chromosomes and bands. Purple denotes net loss, white zero and orange net gain. These differences in bp distribution come from `turnover_by_cluster_age.tsv`. Unmatched flow and signed mass differences are separate measures. Opposite changes within a chromosome can cancel in the mean.

每行给出目标核心区对应的参照名称。双向条形图显示同簇可匹配质量及参照和目标中的未匹配质量，两侧标出贡献最大的簇。热图在每条染色体内按低、中、高分化带显示目标减参照的平均质量差，并保留不同染色体间的变化方向。该差值反映碱基数分布，方向取决于参照。单靠差值无法判定生物学事件或年龄变化速率。

## Fig. 4 · Refinement and atom positions | 精修区间与原子位置

Satellite mode plots 15-mer redundancy. TE mode plots self-similarity contrast. The exported `rank_score` supports window-level classification.

Axes show 0-based genomic coordinates in Mb. Upper tracks give the active refinement signal, fitted step and coarse boundaries, or the smoothed legacy rank signal and its threshold. Blue shows the final call and gold marks the independent reference. Two strips below each signal zoom into the refined core or supplied core. The upper strip colors bp-weighted mean dJC per bin from teal to rust and saturates at 0.15. The lower strip shows the channel assigning the most bp within the bin. A dark channel color indicates that the core's top cluster supplies over half of that channel's bp in the bin. The cluster label in the lower strip names that core-wide top cluster. Gray bins are unassigned.

With one reference interval and an inferred core, **IoU** is intersection width divided by union width. **Relative boundary error** is the average absolute endpoint error divided by the reference width, multiplied by 100. `NA` denotes the absence of a single matching reference interval. With `--no-refine`, the supplied core defines the lower strips.

上方显示采用的精修信号和结果，卫星模式使用 15-mer 冗余度，TE 模式使用自相似对比度。蓝色为推断核心区，金色为独立参照。下方两条色带放大核心区，分别表示每个位置窗口的平均 dJC 和多数通道。深色表示该通道中超过半数碱基来自窗口所在核心区的优势簇。空白窗口无已分配重复。CENH3 活性域与物理重复边界可能不同。

## Fig. 5 · Core center-to-edge divergence | 核心区中心至边缘的分化梯度

**A.** Position runs from −50% at the left edge to +50% at the right edge, with the sequence midpoint at 0. Atoms crossing bins contribute physical bp in proportion to exact overlap. Lines show the median of per-core bp-weighted mean dJC with an interquartile band. Multi-accession cohorts are grouped by chromosome. Single-accession cohorts show SAT and REP separately. Center uses the middle 20% of each core. Edge pools its first and last 10%. Δ is the median paired center-minus-edge difference. The Wilcoxon signed-rank p-value describes paired cores when at least five complete pairs are available. In a single accession the chromosomes describe variation within that accession.

**B.** Stacks are the bp fraction of each divergence band within assigned bp in each position bin. The dashed curve is the SAT share of those same bp. Empty positions carry no composition estimate. The companion tables `spatial_age_bins.tsv` and `spatial_age_center_edge.tsv` retain the input to these summaries.

将每个核心区等分为 20 个相对位置窗口。曲线比较核心区平均 dJC 的中位数与四分位距；柱形比较各分化带占已分配碱基的比例，虚线表示卫星重复占比。中心取中间 20%，两侧各取 10% 合并为边缘。配对检验以核心区为单位，避免把单个重复原子当作独立生物学样本。梯度可以描述分化程度与位置的关系，尚不足以确立均质化方向或活性着丝粒边界。

## Fig. 6 · Physical repeat architecture & monomer periodicity | 物理结构条形码与单体周期谱

`fig6_repeat_architecture` renders non-overlapping base-pair repeat intervals across each core, distinguishing tandem satellite (`SAT`) subfamilies and nested retrotransposon (`REP`) insertions. When tandem satellites show significant 12-mer periodicity, `fig6b_monomer_periodicity` displays the normalized spacing spectrum from 50 to 400 bp, extending to 2,000 bp for long periods.

`fig6_repeat_architecture` 按物理坐标绘制零重叠重复序列结构条形码，区分主要卫星亚家族与嵌套逆转座子岛；当存在显著串联卫星周期信号时，同步生成 `fig6b_monomer_periodicity` 规范 12-mer 自间距单体周期谱。

## Fig. 6c · Experimental signal and repeat composition | 实验信号与重复组成

`fig6c_signal_track_overview` aligns the finest available bins of `--signal-track` with the physical repeat barcode. The bracket marks the inferred core. Overlapping signal also appears in portrait panel C, moving the barcode and divergence to D and E. Use `--signal-label` to name the measured quantity.

总览图将同一基因座分辨率最高的实验信号与重复序列条形码按基因组坐标对齐，括号标出精修核心区。肖像图的 C 轨展示重叠信号，条形码与分化度顺延至 D、E 轨。实验富集峰与重复序列边界可能不同。

## Single-Locus Portraits (`locus_portraits/`) & Pan-Centromere Synteny (`pangenome_synteny/`) | 单基因座肖像与泛着丝粒共线性主图

- **`locus_portraits/portrait_<sample>_<chrom>.{png,pdf}`** (emitted when underlying FASTA sequences are accessible): 4-track single-locus structural portrait combining (A) a 45°-rotated triangular `k-mer` TF-IDF cosine self-similarity heatmap (`Lag (Mb)`), (B) raw window signal and changepoint step fit, (C) zoomed core subfamily barcode, and (D) per-atom `dJC` divergence scatter with running median and interquartile ribbon.
- **`pangenome_synteny/synteny_<chrom>.{png,pdf}`** (emitted strictly in multi-sample pangenome mode for homologous chromosomes with ≥ 2 accessions and accessible FASTAs): combines (A) repeat-distance UPGMA tree, (B) midpoint-aligned physical repeat barcodes joined by reciprocal-best sequence synteny (gray) and inversion (terracotta) Bézier ribbons, and (C) shared-scale unnormalized physical `dJC` histograms. Single-genome runs omit pangenome distance, turnover, and synteny plots to avoid artificial cross-chromosome comparisons.

### Plotting Output Controls | 出图格式与单基因座肖像控制参数

- `--figure-formats png,pdf,svg`: Select any comma-separated subset of `png` (300 DPI), `pdf` (editable Type-42 Arial vector), and `svg` (editable Arial `<text>`). Defaults to `png,pdf`.
- `--no-locus-portraits` / `--portrait-chromosomes`: Skip per-locus self-similarity portraits (`locus_portraits/`) on very large genomes to save runtime, or restrict portraits to specific comma-separated chromosomes.
- `--max-portraits` limits portraits to 12 by default, cycling through chromosomes. Use 0 to render all.

"""


def _normalize_formats(formats) -> tuple[str, ...]:
    if isinstance(formats, str):
        items = [tok.strip().lower() for tok in formats.split(",") if tok.strip()]
    else:
        items = [str(tok).strip().lower() for tok in formats if str(tok).strip()]
    seen: list[str] = []
    for fmt in items:
        if fmt not in _ALLOWED_FORMATS:
            raise ValueError(f"Unsupported figure format '{fmt}'; expected subset of {', '.join(_ALLOWED_FORMATS)}")
        if fmt not in seen:
            seen.append(fmt)
    if not seen:
        raise ValueError("At least one figure format must be specified (subset of png, pdf, svg)")
    return tuple(seen)


def plot_results(
    atomize_dir,
    compare_dir,
    outdir,
    *,
    refine_dir=None,
    truth_bed=None,
    signal_track=None,
    signal_label="ChIP/input",
    chromosomes=None,
    formats=("png", "pdf"),
    locus_portraits: bool = True,
    portrait_chromosomes=None,
    max_portraits=12,
    threads=1,
    sequence_cache=None,
    gui_preview: bool = False,
):
    """Render publication-grade CentAtom figures with mode-aware and data-availability guardrails."""
    from . import plot_manuscript
    from .plot_manuscript import (
        render_locus_portraits_if_sequences_present,
        render_monomer_periodicity_if_present,
        render_pangenome_synteny_if_applicable,
        render_repeat_architecture_figure,
        render_signal_track_overview,
        render_whole_chrom_scan_if_profiles_present,
    )

    if threads < 1:
        raise ValueError("Plot requires at least one worker")
    fmt_tuple = _normalize_formats(formats)
    preview = gui_preview and fmt_tuple == ("png",)
    output = Path(outdir)
    output.mkdir(parents=True, exist_ok=True)
    atomize_path = Path(atomize_dir)
    compare_dir = Path(compare_dir)
    refine_dir = Path(refine_dir) if refine_dir is not None else None
    if isinstance(chromosomes, str):
        chromosomes = chromosomes.split(",")
    chromosomes = {chrom.strip() for chrom in chromosomes if chrom.strip()} if chromosomes else set()
    cores, core_extents, cluster_labels = _read_atoms(atomize_path, None)
    if not cores:
        raise ValueError("atomize_summary.tsv contains no cores to plot")

    available = {chrom for _, chrom in cores}
    if unknown := chromosomes - available:
        raise ValueError(f"Unknown chromosomes to plot: {', '.join(sorted(unknown))}")

    if isinstance(portrait_chromosomes, str):
        portrait_chromosomes = portrait_chromosomes.split(",")
    portrait_chrom_set = (
        {chrom.strip() for chrom in portrait_chromosomes if chrom.strip()}
        if portrait_chromosomes
        else set()
    )
    if portrait_chrom_set:
        if unknown := portrait_chrom_set - available:
            raise ValueError(f"Unknown chromosomes for locus portraits: {', '.join(sorted(unknown))}")

    # Only the visual selection changes. Tables always cover the full atomized input.
    stats = _recent_summary(cores, cluster_labels, output)
    gradients = _gradient_data(cores, core_extents, output)
    if chromosomes:
        cores = {k: v for k, v in cores.items() if k[1] in chromosomes}
    elif refine_dir is not None and (refine_dir / "refine_summary.tsv").is_file():
        flat = {(r["sample"], r["chrom"]) for r in read_tsv(refine_dir / "refine_summary.tsv")
                if r.get("qc_status") == "no_signal"}
        cores = {k: v for k, v in cores.items() if k not in flat or k[1] in portrait_chrom_set} or cores
    core_extents = {k: core_extents[k] for k in cores}
    multi_sample = len({sample for sample, _ in cores}) >= 2
    truth_intervals = _bed_intervals(truth_bed)
    signal_tracks = load_signal_tracks(signal_track) if signal_track else {}

    global _OUTPUT_FORMATS
    prev_plot_formats = _OUTPUT_FORMATS
    prev_ms_formats = plot_manuscript._OUTPUT_FORMATS
    _OUTPUT_FORMATS = fmt_tuple
    plot_manuscript._OUTPUT_FORMATS = fmt_tuple
    try:
        if not preview:
            with plt.rc_context(_STYLE):
                _age_figure(cores, cluster_labels, output, stats)
                if multi_sample:
                    _distance_figure(compare_dir, output, chromosomes, cores)
                    _flux_figure(compare_dir, output, cores, cluster_labels)
                _spatial_figure(cores, core_extents, refine_dir, truth_intervals, output)
                _gradient_figure(cores, core_extents, output, gradients)
            if refine_dir is not None:
                render_whole_chrom_scan_if_profiles_present(refine_dir, core_extents, truth_intervals, output,
                                                            chromosomes=chromosomes, formats=fmt_tuple)

        if signal_tracks:
            render_signal_track_overview(cores, core_extents, cluster_labels, refine_dir, signal_tracks, output,
                                         signal_label=signal_label, formats=fmt_tuple)
        if any(cores.values()):
            if not preview:
                render_repeat_architecture_figure(cores, core_extents, cluster_labels, truth_intervals, output)
            render_monomer_periodicity_if_present(cores, atomize_path, output)
            if locus_portraits:
                p_cores = {k: v for k, v in cores.items() if k[1] in portrait_chrom_set} if portrait_chrom_set else cores
                p_extents = {k: v for k, v in core_extents.items() if k[1] in portrait_chrom_set} if portrait_chrom_set else core_extents
                render_locus_portraits_if_sequences_present(
                    p_cores, p_extents, cluster_labels, atomize_path, refine_dir, truth_intervals, output,
                    threads=threads, sequence_cache=sequence_cache, max_portraits=max_portraits,
                    signal_tracks=signal_tracks, signal_label=signal_label,
                )
            if multi_sample:
                render_pangenome_synteny_if_applicable(
                    cores, core_extents, cluster_labels, atomize_path, compare_dir, refine_dir, output,
                    sequence_cache=sequence_cache,
                )
    finally:
        _OUTPUT_FORMATS = prev_plot_formats
        plot_manuscript._OUTPUT_FORMATS = prev_ms_formats

    if not preview:
        (output / "FIGURE_GUIDE.md").write_text(_FIGURE_GUIDE, encoding="utf-8")
    return output
