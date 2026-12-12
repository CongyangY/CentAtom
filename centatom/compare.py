"""Compare assigned repeat mass and solve exact within-cluster partial flow."""

import csv
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np

from .io_utils import open_text

try:
    from ot.lp import emd
except ImportError:
    from ._numerics import emd_standalone as emd

try:
    from scipy.cluster.hierarchy import linkage, to_tree
    from scipy.spatial.distance import pdist, squareform
    from scipy.stats import rankdata
except ImportError:
    from ._numerics import linkage, pdist, rankdata, squareform, to_tree


METHODS = ("div_hist_abs_l1", "div_hist_unit_l1", "within_cluster_tv_partial_abs")
FLOW_TOL = 1e-9
DIV_SCALE = 0.05
UNMATCHED_PENALTY = 0.5
DIV_CELL = 0.01
INTEGRITY_CELL_COUNT = 4


@dataclass(frozen=True)
class StateMass:
    """Occupied within-cluster cells, represented by their bp-weighted centroids."""

    mass_mb: np.ndarray
    div_jc: np.ndarray
    integrity: np.ndarray


@dataclass(frozen=True)
class Flow:
    source: float
    target: float
    transported: float
    creation: float
    destruction: float
    creation_div_mass: float
    destruction_div_mass: float
    value: float
    dual: float
    residual: float

    @property
    def gap(self):
        return abs(self.value - self.dual)


def exact_partial_flow(source, target, *, div_scale=DIV_SCALE, penalty=UNMATCHED_PENALTY):
    """Minimize transport cost plus a penalty for each Mb created or destroyed.

    One dummy node per side gives a balanced transportation problem. The input
    states must belong to one cluster. A match can save two unmatched penalties;
    at the default scale and penalty, identical integrity gives a cutoff of
    0.05 JC units. Equal-cost matches are treated as unmatched.
    """
    a, b = source.mass_mb, target.mass_mb
    source_total, target_total = float(a.sum()), float(b.sum())
    cutoff = 2.0 * penalty
    ground = (
        np.abs(source.div_jc[:, None] - target.div_jc[None, :]) / div_scale
        + 0.5 * np.abs(source.integrity[:, None] - target.integrity[None, :])
    )
    eligible = ground < cutoff
    if not eligible.any():
        value = penalty * (source_total + target_total)
        return Flow(
            source_total, target_total, 0.0, target_total, source_total,
            float(b @ target.div_jc), float(a @ source.div_jc), value, value, 0.0,
        )

    # Costs above the cutoff exclude those arcs from any optimal transport.
    # Keeping them in the balanced matrix allows use of the network simplex.
    cost = np.full((len(a) + 1, len(b) + 1), penalty)
    cost[:-1, :-1] = np.where(eligible, ground, 3.0 * penalty)
    cost[-1, -1] = 0.0
    full_a = np.r_[a, target_total]
    full_b = np.r_[b, source_total]
    full, result = emd(
        full_a, full_b, cost, log=True, numThreads=1, numItermax=1_000_000,
    )
    if result["warning"] is not None:
        raise RuntimeError(f"Partial-flow solver failed: {result['warning']}")
    plan = full[:-1, :-1]
    if np.any(plan[~eligible] != 0) or np.min(full) < 0 or not np.isfinite(full).all():
        raise RuntimeError("Partial-flow solver returned an infeasible transport plan")

    # The dummy arcs may carry roundoff from balancing equal input mass.
    roundoff = 8 * np.spacing(max(source_total, target_total))
    destroyed = np.where(full[:-1, -1] > roundoff, full[:-1, -1], 0.0)
    created = np.where(full[-1, :-1] > roundoff, full[-1, :-1], 0.0)
    transported = float(plan.sum())
    destruction, creation = float(destroyed.sum()), float(created.sum())
    value = float(np.sum(plan * ground) + penalty * (creation + destruction))

    # Certify against the original ground costs, including the rejected arcs.
    u, v = result["u"], result["v"]
    violation = max(
        0.0, float(np.max(u[:-1, None] + v[None, :-1] - ground)),
        float(np.max(u[:-1] + v[-1] - penalty)),
        float(np.max(u[-1] + v[:-1] - penalty)),
        float(u[-1] + v[-1]),
    )
    dual = float((u - violation) @ full_a + v @ full_b)
    residual = max(
        float(np.abs(full.sum(axis=1) - full_a).sum()),
        float(np.abs(full.sum(axis=0) - full_b).sum()),
        abs(source_total - transported - destruction),
        abs(target_total - transported - creation),
    )
    if not np.isfinite(dual) or abs(value - dual) >= FLOW_TOL or residual >= FLOW_TOL:
        raise RuntimeError(
            f"Partial-flow certificate failed (gap {abs(value - dual):.3g}, "
            f"mass residual {residual:.3g} Mb)"
        )
    return Flow(
        source_total, target_total, transported, creation, destruction,
        float(created @ target.div_jc), float(destroyed @ source.div_jc),
        value, dual, residual,
    )


EMPTY = StateMass(*(np.empty(0) for _ in range(3)))


def within_cluster_flow(source, target, *, div_scale=DIV_SCALE, penalty=UNMATCHED_PENALTY):
    """Solve independently over the union of explicit cluster IDs."""
    return {
        cluster: exact_partial_flow(
            source.get(cluster, EMPTY), target.get(cluster, EMPTY),
            div_scale=div_scale, penalty=penalty,
        )
        for cluster in sorted(source.keys() | target.keys())
    }


def _compress(rows):
    # Common cell boundaries, sample-specific mass-weighted node centroids.
    states = {}
    for cluster, data in rows.items():
        bp, div, integrity = np.asarray(data, dtype=float).T
        i = np.minimum((integrity * INTEGRITY_CELL_COUNT).astype(int), INTEGRITY_CELL_COUNT - 1)
        d = np.floor(div / DIV_CELL).astype(int)
        _, cell = np.unique(d * INTEGRITY_CELL_COUNT + i, return_inverse=True)
        mass = np.bincount(cell, weights=bp)
        states[cluster] = StateMass(
            mass / 1e6,
            np.bincount(cell, weights=bp * div) / mass,
            np.bincount(cell, weights=bp * integrity) / mass,
        )
    return states


def _read_atoms(atomize_dir):
    summary_path = atomize_dir / "atomize_summary.tsv"
    with open_text(summary_path) as handle:
        summary = list(csv.DictReader(handle, delimiter="\t"))
    cores = [(row["sample"], row["chrom"]) for row in summary]
    if len(set(cores)) != len(cores) or not cores:
        raise ValueError(f"Expected unique sample/chromosome pairs in {summary_path}")
    by_core = {key: {} for key in cores}
    atoms_dir = atomize_dir / "atoms"
    for sample, chrom in cores:
        path = atoms_dir / f"{sample}_{chrom}.atoms.tsv.gz"
        if not path.is_file():
            raise ValueError(f"Missing atom file for {(sample, chrom)}: {path}")
        with open_text(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = row["sample"], row["chrom"]
                if key not in by_core:
                    raise ValueError(f"Unknown sample/chromosome {key} in {path}")
                bp, div, integrity = int(row["bp"]), float(row["div_jc"]), float(row["integrity"])
                if bp <= 0 or not np.isfinite(div) or div < 0 or not 0 <= integrity <= 1:
                    raise ValueError(f"Invalid mass, divergence or integrity in {path}: {row}")
                by_core[key].setdefault(row["cluster"], []).append((bp, div, integrity))
    for key, row in zip(cores, summary):
        assigned = sum(atom[0] for atoms in by_core[key].values() for atom in atoms)
        if assigned != int(row["assigned_bp"]):
            raise ValueError(f"Atom mass differs from atomize_summary.tsv for {key}: {assigned} bp")
    return cores, list(by_core.values())


def _histograms(atom_rows, edges):
    clusters = sorted(set().union(*(row.keys() for row in atom_rows)))
    n_bins = len(edges) + 1
    hist = np.zeros((len(atom_rows), len(clusters) * n_bins))
    for i, rows in enumerate(atom_rows):
        for j, cluster in enumerate(clusters):
            if cluster in rows:
                bp, div, _ = np.asarray(rows[cluster]).T
                cell = np.searchsorted(edges, div, side="right")
                hist[i, j * n_bins:(j + 1) * n_bins] = np.bincount(cell, weights=bp / 1e6, minlength=n_bins)
    return hist


def _weighted_edges(atom_rows, n_bins):
    atoms = np.asarray([atom for rows in atom_rows for group in rows.values() for atom in group])
    if not atoms.size:
        return np.linspace(0, 0.25, n_bins + 1)[1:-1]
    bp, div, _ = atoms.T
    order = np.argsort(div, kind="stable")
    cdf = (np.cumsum(bp[order]) - 0.5 * bp[order]) / bp.sum()
    return np.unique(np.interp(np.arange(1, n_bins) / n_bins, cdf, div[order]))


def _write_table(path, fields, rows):
    with open_text(path, "wt") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _aggregate(flows):
    source = sum(flow.source for flow in flows)
    target = sum(flow.target for flow in flows)
    transported = sum(flow.transported for flow in flows)
    creation = sum(flow.creation for flow in flows)
    destruction = sum(flow.destruction for flow in flows)
    residual = max(
        max((flow.residual for flow in flows), default=0.0),
        abs(source - transported - destruction), abs(target - transported - creation),
    )
    value = sum(flow.value for flow in flows)
    dual = sum(flow.dual for flow in flows)
    if residual >= FLOW_TOL or abs(value - dual) >= FLOW_TOL:
        raise RuntimeError("Summed cluster flows failed mass conservation or optimality")
    return Flow(
        source, target, transported, creation, destruction,
        sum(flow.creation_div_mass for flow in flows),
        sum(flow.destruction_div_mass for flow in flows),
        value, dual, residual,
    )


TURNOVER_FIELDS = (
    "Source_TE_Mb", "Target_TE_Mb", "Transported_Mb", "Creation_Mb", "Destruction_Mb",
    "Turnover_Rate", "Creation_Div_JC", "Destruction_Div_JC", "Mass_Residual_Mb", "Duality_Gap",
)


def _flow_fields(flow):
    mass = flow.source + flow.target
    return dict(zip(TURNOVER_FIELDS, (
        flow.source, flow.target, flow.transported, flow.creation, flow.destruction,
        (flow.creation + flow.destruction) / mass if mass else 0.0,
        flow.creation_div_mass / flow.creation if flow.creation else "",
        flow.destruction_div_mass / flow.destruction if flow.destruction else "",
        flow.residual, flow.gap,
    )))


def _mean_reference(rows):
    pooled = {}
    for one_core in rows:
        for cluster, atoms in one_core.items():
            pooled.setdefault(cluster, []).extend(
                (bp / len(rows), div, integrity) for bp, div, integrity in atoms
            )
    return _compress(pooled)


_AGE_BANDS = ("young_le_0.03", "mid_0.03_0.08", "old_gt_0.08")
_AGE_ZEROS = np.zeros(len(_AGE_BANDS))


def _cluster_age_mass(rows):
    masses = {}
    for cluster, records in rows.items():
        bp, div, _ = np.asarray(records, dtype=float).T
        bins = np.searchsorted((0.03, 0.08), div, side="left")
        masses[cluster] = np.bincount(bins, weights=bp, minlength=len(_AGE_BANDS)) / 1e6
    return masses


def _dominant_change(flows, field):
    cluster = max(flows, key=lambda label: getattr(flows[label], field), default="")
    amount = getattr(flows[cluster], field) if cluster else 0.0
    return (cluster, amount) if amount > FLOW_TOL else ("", 0.0)


def _turnover(cores, atom_rows, states, outdir, references):
    samples = {sample for sample, _ in cores}
    selected = set(references or ())
    if selected - samples:
        raise ValueError(f"Reference sample(s) missing: {', '.join(sorted(selected - samples))}")
    summaries, details, age_details = [], [], []
    reference_state = {}
    age = [_cluster_age_mass(rows) for rows in atom_rows]
    for i, ((sample, chrom), target) in enumerate(zip(cores, states)):
        same_chrom = [j for j, (_, ch) in enumerate(cores) if ch == chrom]
        if selected:
            indices = tuple(j for j in same_chrom if cores[j][0] in selected)
            if not indices:
                raise ValueError(f"No specified reference samples on {chrom}")
            reference = ",".join(cores[j][0] for j in indices) + " (mean)"
        elif len(same_chrom) > 1:
            indices = tuple(j for j in same_chrom if j != i)
            reference = "Other samples (mean)"
        elif len(cores) > 1:
            indices = tuple(j for j in range(len(cores)) if j != i)
            reference = "Other chromosomes (mean)"
        else:
            indices = (i,)
            reference = "Self"
        if indices not in reference_state:
            reference_state[indices] = _mean_reference([atom_rows[j] for j in indices])
        source = reference_state[indices]
        flows = within_cluster_flow(source, target)
        common = dict(sample=sample, chrom=chrom, Reference=reference)
        for cluster, flow in flows.items():
            details.append(dict(**common, cluster=cluster, **_flow_fields(flow)))
        gain, gain_mb = _dominant_change(flows, "creation")
        loss, loss_mb = _dominant_change(flows, "destruction")
        summaries.append(dict(
            **common, **_flow_fields(_aggregate(list(flows.values()))),
            dominant_creation_cluster=gain, dominant_creation_mb=gain_mb,
            dominant_destruction_cluster=loss, dominant_destruction_mb=loss_mb,
        ))
        for cluster in flows:
            reference_mass = sum(age[j].get(cluster, _AGE_ZEROS) for j in indices) / len(indices)
            target_mass = age[i].get(cluster, _AGE_ZEROS)
            for band, x, y in zip(_AGE_BANDS, reference_mass, target_mass):
                age_details.append(dict(**common, cluster=cluster, age_band=band, Source_Mb=x,
                                        Target_Mb=y, Net_Change_Mb=y-x))
    prefix = ("sample", "chrom", "Reference")
    changes = ("dominant_creation_cluster", "dominant_creation_mb", "dominant_destruction_cluster", "dominant_destruction_mb")
    _write_table(outdir / "turnover_by_sample.tsv", prefix + TURNOVER_FIELDS + changes, summaries)
    _write_table(outdir / "turnover_by_cluster.tsv", prefix + ("cluster",) + TURNOVER_FIELDS, details)
    _write_table(outdir / "turnover_by_cluster_age.tsv",
                 prefix + ("cluster", "age_band", "Source_Mb", "Target_Mb", "Net_Change_Mb"), age_details)
    return summaries


def _newick_label(label):
    return "'" + label.replace("'", "''") + "'"


def _upgma(matrix, labels):
    names = [_newick_label(label) for label in labels]
    if len(names) == 1:
        return names[0] + ";"
    tree = to_tree(linkage(squareform(matrix, checks=False), method="average"))

    def encode(node, parent_height):
        height = node.dist / 2
        branch = f":{parent_height - height:.10g}"
        if node.is_leaf():
            return names[node.id] + branch
        return f"({encode(node.left, height)},{encode(node.right, height)})" + branch

    return encode(tree, tree.dist / 2).removesuffix(":0") + ";"


def _neighbor_joining(distance, labels):
    names = [_newick_label(label) for label in labels]
    if len(names) == 1:
        return names[0] + ";"
    matrix = distance.copy()
    while len(names) > 2:
        n = len(names)
        totals = matrix.sum(axis=1)
        criterion = (n - 2) * matrix - totals[:, None] - totals[None, :]
        i, j = np.triu_indices(n, 1)
        best = int(np.argmin(criterion[i, j]))
        a, b = int(i[best]), int(j[best])
        span = matrix[a, b]
        first = (span + (totals[a] - totals[b]) / (n - 2)) / 2
        name = f"({names[a]}:{first:.10g},{names[b]}:{span - first:.10g})"
        keep = [k for k in range(n) if k not in (a, b)]
        distances = (matrix[a, keep] + matrix[b, keep] - span) / 2
        matrix = np.block([
            [matrix[np.ix_(keep, keep)], distances[:, None]],
            [distances[None, :], np.zeros((1, 1))],
        ])
        names = [names[k] for k in keep] + [name]
    return f"({names[0]}:{matrix[0, 1] / 2:.10g},{names[1]}:{matrix[0, 1] / 2:.10g});"


def _pcoa(matrix):
    n = len(matrix)
    squared = matrix ** 2
    centered = -0.5 * (squared - squared.mean(0) - squared.mean(1, keepdims=True) + squared.mean())
    eigenvalues, eigenvectors = np.linalg.eigh(centered)
    coordinates = np.zeros((n, 2))
    for axis, i in enumerate(np.argsort(eigenvalues)[::-1][:2]):
        if eigenvalues[i] <= 0:
            continue
        vector = eigenvectors[:, i]
        sign = np.sign(vector[np.argmax(np.abs(vector))])
        coordinates[:, axis] = sign * vector * np.sqrt(eigenvalues[i])
    return coordinates


def _centered_unit(a):
    centered = a - a.mean(axis=-1, keepdims=True)
    norms = np.linalg.norm(centered, axis=-1, keepdims=True)
    return np.divide(centered, norms, out=np.zeros_like(centered), where=norms > 0)


def _mantel(x, y, permutations=9999, seed=20261127):
    tri = np.triu_indices(len(x), 1)
    a, b = x[tri], y[tri]
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return "", "", "", "", 0
    ar = _centered_unit(rankdata(a))
    br = _centered_unit(rankdata(b))
    a = _centered_unit(a)
    r = float(a @ _centered_unit(b))
    rho = float(ar @ br)
    # A label permutation changes both rows and columns together. The multiset
    # of pair distances never changes, so ranks can be computed once.
    rng = np.random.default_rng(seed)
    rank_matrix = squareform(rankdata(b))
    extreme_r = extreme_rho = 1
    for start in range(0, permutations, 256):
        batch = min(256, permutations - start)
        perm = np.array([rng.permutation(len(x)) for _ in range(batch)])
        ix = perm[:, tri[0]], perm[:, tri[1]]
        null_r = _centered_unit(y[ix]) @ a
        null_rho = _centered_unit(rank_matrix[ix]) @ ar
        extreme_r += np.count_nonzero(np.abs(null_r) >= abs(r) - 1e-12)
        extreme_rho += np.count_nonzero(np.abs(null_rho) >= abs(rho) - 1e-12)
    p, p_rho = extreme_r / (permutations + 1), extreme_rho / (permutations + 1)
    return r, rho, p, p_rho, permutations


def _gene_matrices(gene_dist, cores, labels):
    with np.load(gene_dist, allow_pickle=False) as gold:
        names = list(gold["samples"])
        if len(names) != len(set(names)):
            raise ValueError("Gene-distance samples must have unique labels")
        if "chromosomes" not in gold.files:
            indices = [i for i, label in enumerate(labels) if label in names]
            if len(indices) >= 2:
                order = [names.index(labels[i]) for i in indices]
                yield "all", "distance", indices, gold["distance"][np.ix_(order, order)]
            return
        chromosomes = list(gold["chromosomes"])
        for chrom in sorted({chrom for _, chrom in cores} & set(chromosomes)):
            indices = [i for i, (sample, ch) in enumerate(cores) if ch == chrom and sample in names]
            if len(indices) < 2:
                continue
            order = [names.index(cores[i][0]) for i in indices]
            for key in ("D_gene_chr", "divergence_chr"):
                if key in gold.files:
                    yield chrom, key, indices, gold[key][chromosomes.index(chrom)][np.ix_(order, order)]


def _gene_results(gene_dist, cores, labels, matrices, outdir):
    rows, pairs = [], []
    for chrom, name, indices, target in _gene_matrices(gene_dist, cores, labels):
        if not np.isfinite(target).all() or not np.allclose(target, target.T) or np.min(target) < 0:
            raise ValueError(f"Invalid gene-distance matrix for {chrom}/{name}")
        tri = np.triu_indices(len(indices), 1)
        for method, matrix in matrices.items():
            source = matrix[np.ix_(indices, indices)]
            r, rho, p, p_rho, n = _mantel(source, target)
            rows.append(dict(
                chrom=chrom, method=method, gold=name, n_samples=len(indices), n_pairs=len(tri[0]),
                mantel_r=r, spearman_rho=rho, mantel_p=p, spearman_p=p_rho, permutations=n,
            ))
            for i, j in zip(*tri):
                pairs.append(dict(
                    chrom=chrom, method=method, gold=name, sample_a=cores[indices[i]][0],
                    sample_b=cores[indices[j]][0], centatom_distance=source[i, j], gene_distance=target[i, j],
                ))
    if not rows:
        raise ValueError("No matching gene-distance labels and chromosomes were found")
    _write_table(outdir / "mantel_vs_gene.tsv", tuple(rows[0]), rows)
    _write_table(outdir / "mantel_pairs.tsv", tuple(pairs[0]), pairs)


def compare_atoms(atomize_dir, outdir, *, reference_samples=None, gene_dist=None, div_bins=20):
    """Compare all supplied cores and compare with labeled gene matrices by chromosome."""
    if div_bins < 1:
        raise ValueError("div_bins must be positive")
    outdir = Path(outdir)
    trees = outdir / "trees"
    trees.mkdir(parents=True, exist_ok=True)
    if isinstance(reference_samples, str):
        reference_samples = [sample.strip() for sample in reference_samples.split(",") if sample.strip()]
    cores, atom_rows = _read_atoms(Path(atomize_dir))
    samples, chromosomes = map(list, zip(*cores))
    if len(set(samples)) == 1:
        labels = chromosomes
    elif len(set(chromosomes)) == 1:
        labels = samples
    else:
        labels = [f"{sample}/{chrom}" for sample, chrom in cores]
    if gene_dist is None:
        for name in ("mantel_vs_gene.tsv", "mantel_pairs.tsv"):
            (outdir / name).unlink(missing_ok=True)
    states = [_compress(rows) for rows in atom_rows]
    edges = _weighted_edges(atom_rows, div_bins)
    hist = _histograms(atom_rows, edges)
    totals = hist.sum(axis=1, keepdims=True)
    unit = np.divide(hist, totals, out=np.zeros_like(hist), where=totals > 0)
    matrices = {
        METHODS[0]: squareform(pdist(hist, metric="cityblock")),
        METHODS[1]: squareform(pdist(unit, metric="cityblock")),
        METHODS[2]: np.zeros((len(cores), len(cores))),
    }

    pairs = []
    max_residual = 0.0
    max_gap = 0.0
    for i, j in combinations(range(len(cores)), 2):
        flow = _aggregate(list(within_cluster_flow(states[i], states[j]).values()))
        matrices[METHODS[2]][i, j] = matrices[METHODS[2]][j, i] = flow.value
        max_residual = max(max_residual, flow.residual)
        max_gap = max(max_gap, flow.gap)
        pairs.append(dict(
            sample_a=samples[i], chrom_a=chromosomes[i], sample_b=samples[j], chrom_b=chromosomes[j],
            core_a=labels[i], core_b=labels[j],
            **{method: matrix[i, j] for method, matrix in matrices.items()},
            Mass_Residual_Mb=flow.residual, Duality_Gap=flow.gap,
        ))
    _write_table(outdir / "pairwise_distances.tsv", (
        "sample_a", "chrom_a", "sample_b", "chrom_b", "core_a", "core_b", *METHODS,
        "Mass_Residual_Mb", "Duality_Gap",
    ), pairs)
    np.savez_compressed(
        outdir / "distance_matrices.npz", core_ids=labels, core_samples=samples,
        core_chromosomes=chromosomes, div_hist_edges=edges, **matrices,
    )

    ordination = []
    for method, matrix in matrices.items():
        (trees / f"{method}.nwk").write_text(_upgma(matrix, labels) + "\n", encoding="utf-8")
        (trees / f"{method}.nj.nwk").write_text(_neighbor_joining(matrix, labels) + "\n", encoding="utf-8")
        for label, (sample, chrom), point in zip(labels, cores, _pcoa(matrix)):
            ordination.append(dict(
                core_id=label, sample=sample, chrom=chrom, method=method, pcoa1=point[0], pcoa2=point[1],
            ))
    _write_table(outdir / "ordination.tsv", tuple(ordination[0]), ordination)
    summary = _turnover(cores, atom_rows, states, outdir, reference_samples)
    if gene_dist is not None:
        _gene_results(gene_dist, cores, labels, matrices, outdir)
    return {
        "cores": len(cores), "pairs": len(pairs),
        "max_mass_residual_mb": max(max_residual, *(r["Mass_Residual_Mb"] for r in summary)),
        "max_duality_gap": max(max_gap, *(r["Duality_Gap"] for r in summary)),
        "flow_div_scale": DIV_SCALE, "flow_unmatched_penalty": UNMATCHED_PENALTY,
        "flow_div_cell": DIV_CELL, "flow_integrity_cell_count": INTEGRITY_CELL_COUNT,
    }
