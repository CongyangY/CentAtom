"""Compare assigned repeat mass and solve exact within-cluster partial flow."""

import csv
from collections import defaultdict
from dataclasses import dataclass
from io import StringIO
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
    0.05 JC units. Among minimum-cost plans maximize actually matched mass.
    """
    a, b = source.mass_mb, target.mass_mb
    cutoff = 2.0 * penalty
    if a.size == b.size == 1:
        # A single arc transports the smaller mass whenever its cost is at
        # or below the two unmatched penalties, including the tie.
        x, y = float(a[0]), float(b[0])
        cost = abs(float(source.div_jc[0]) - float(target.div_jc[0])) / div_scale
        cost += 0.5 * abs(float(source.integrity[0]) - float(target.integrity[0]))
        moved = min(x, y) if cost <= cutoff else 0.
        created, destroyed = y - moved, x - moved
        value = moved * cost + penalty * (created + destroyed)
        return Flow(x, y, moved, created, destroyed, created * float(target.div_jc[0]),
                    destroyed * float(source.div_jc[0]), value, value, 0.)
    source_total, target_total = float(a.sum()), float(b.sum())
    ground = (
        np.abs(source.div_jc[:, None] - target.div_jc[None, :]) / div_scale
        + 0.5 * np.abs(source.integrity[:, None] - target.integrity[None, :])
    )
    eligible = ground <= cutoff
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
    # Every primary optimum uses only dual-tight arcs. Increasing matched
    # mass also increases dummy-to-dummy flow, and needs unmatched mass on
    # both sides. Solve on this face only, without perturbing primary costs.
    u, v = result["u"], result["v"]
    roundoff = 8 * np.spacing(max(source_total, target_total))
    if np.any(full[:-1, -1] > roundoff) and np.any(full[-1, :-1] > roundoff):
        slack = np.abs(cost - u[:, None] - v)
        # A long simplex basis can accumulate more than a few ulps. Measure
        # this on the known optimal support, which must remain feasible.
        tolerance = max(32 * np.spacing(max(1., cutoff)), slack[full > 0].max())
        tight = slack <= tolerance
        tight[:-1, :-1] &= eligible
        if tight[-1, -1] and np.any(tight[:-1, :-1] & (full[:-1, :-1] == 0)):
            # One extra dummy-dummy unit saves one. A forbidden arc costs two:
            # no simple transport cycle can use the dummy-dummy arc twice.
            secondary = np.where(tight, 0., 2.)
            secondary[-1, -1] = -1.
            candidate, tie = emd(full_a, full_b, secondary, log=True, numThreads=1, numItermax=1_000_000)
            if tie["warning"] is not None or np.any(candidate[~tight] > roundoff):
                raise RuntimeError("Partial-flow tie break left the primary optimal face")
            if candidate[-1, -1] > full[-1, -1] + roundoff:
                full = candidate
    plan = full[:-1, :-1]
    if np.any(plan[~eligible] != 0) or np.min(full) < 0 or not np.isfinite(full).all():
        raise RuntimeError("Partial-flow solver returned an infeasible transport plan")

    destroyed = np.where(full[:-1, -1] > roundoff, full[:-1, -1], 0.0)
    created = np.where(full[-1, :-1] > roundoff, full[-1, :-1], 0.0)
    transported = float(plan.sum())
    destruction, creation = float(destroyed.sum()), float(created.sum())
    value = float(np.sum(plan * ground) + penalty * (creation + destruction))

    # Certify against the original ground costs, including the rejected arcs.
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


def _unmatched(state, *, source, penalty=UNMATCHED_PENALTY):
    mass = float(state.mass_mb.sum())
    moment = float(state.mass_mb @ state.div_jc)
    cost = penalty * mass
    if source:
        return Flow(mass, 0., 0., 0., mass, 0., moment, cost, cost, 0.)
    return Flow(0., mass, 0., mass, 0., moment, 0., cost, cost, 0.)


def within_cluster_flow(source, target, *, div_scale=DIV_SCALE, penalty=UNMATCHED_PENALTY):
    """Solve independently over the union of explicit cluster IDs."""
    flows = {}
    for cluster in sorted(source.keys() | target.keys()):
        if cluster not in target:
            flows[cluster] = _unmatched(source[cluster], source=True, penalty=penalty)
        elif cluster not in source:
            flows[cluster] = _unmatched(target[cluster], source=False, penalty=penalty)
        else:
            flows[cluster] = exact_partial_flow(source[cluster], target[cluster], div_scale=div_scale, penalty=penalty)
    return flows


def _cell_sums(rows):
    """Keep the original integer cell IDs and sufficient statistics in bp."""
    cells = {}
    for cluster, data in rows.items():
        bp, div, integrity = np.asarray(data, dtype=float).T
        i = np.minimum((integrity * INTEGRITY_CELL_COUNT).astype(int), INTEGRITY_CELL_COUNT - 1)
        d = np.floor(div / DIV_CELL).astype(int)
        ids, cell = np.unique(d * INTEGRITY_CELL_COUNT + i, return_inverse=True)
        cells[cluster] = ids, np.column_stack([np.bincount(cell, weights=w) for w in (bp, bp * div, bp * integrity)])
    return cells


def _centroids(sums, count=1):
    bp, div, integrity = sums.T
    return StateMass(bp / (count * 1e6), div / bp, integrity / bp)


def _compress(rows):
    return {c: _centroids(sums) for c, (_, sums) in _cell_sums(rows).items()}


def _read_atoms(atomize_dir):
    summary_path = atomize_dir / "atomize_summary.tsv"
    with open_text(summary_path) as handle:
        summary = list(csv.DictReader(handle, delimiter="\t"))
    cores = [(row["sample"], row["chrom"]) for row in summary]
    if len(set(cores)) != len(cores) or not cores:
        raise ValueError(f"Expected unique sample/chromosome pairs in {summary_path}")
    by_core = {key: {} for key in cores}
    channels = {key: {"SAT": 0, "REP": 0} for key in cores}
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
                channel = row.get("channel")
                if channel in channels[key]:
                    channels[key][channel] += bp
                by_core[key].setdefault(row["cluster"], []).append((bp, div, integrity))
    for key, row in zip(cores, summary):
        assigned = sum(atom[0] for atoms in by_core[key].values() for atom in atoms)
        if assigned != int(row["assigned_bp"]):
            raise ValueError(f"Atom mass differs from atomize_summary.tsv for {key}: {assigned} bp")
        # Older tables may contain only the channel totals, or neither.
        if assigned != sum(channels[key].values()):
            channels[key] = {ch: int(row[ch.lower() + "_bp"]) if row.get(ch.lower() + "_bp") else None
                             for ch in ("SAT", "REP")}
    return cores, list(by_core.values()), list(channels.values())


def _histograms(atom_rows, edges):
    clusters = sorted(set().union(*(row.keys() for row in atom_rows)))
    n_bins = len(edges) + 1
    hist = np.zeros((len(atom_rows), len(clusters) * n_bins))
    for i, rows in enumerate(atom_rows):
        for j, cluster in enumerate(clusters):
            if cluster in rows:
                bp, div, _ = np.asarray(rows[cluster]).T
                cell = np.searchsorted(edges, div, side="right")
                hist[i, j * n_bins:(j + 1) * n_bins] = np.bincount(cell, weights=bp, minlength=n_bins) / 1e6
    return hist


def _hist_distances(hist):
    # For sparse profiles, update only pairs touched by a nonempty bin.
    # Accumulate in original column order, exactly as cityblock does.
    if hist.size and np.count_nonzero(hist) < hist.size / 32:
        distances = np.zeros((len(hist), len(hist)))
        for column in hist.T:
            rows = np.flatnonzero(column)
            if rows.size:
                delta = np.abs(column[rows, None] - column)
                distances[rows] += delta
                delta[:, rows] = 0  # Both occupied: already counted in the row update.
                distances[:, rows] += delta.T
        return distances
    return squareform(pdist(hist, metric="cityblock"))


def _weighted_edges(atom_rows, n_bins):
    atoms = np.asarray([atom for rows in atom_rows for group in rows.values() for atom in group])
    if not atoms.size:
        return np.linspace(0, 0.25, n_bins + 1)[1:-1]
    bp, div, _ = atoms.T
    values, inverse = np.unique(div, return_inverse=True)
    mass = np.bincount(inverse, weights=bp)
    cdf = (np.cumsum(mass) - 0.5 * mass) / mass.sum()
    return np.unique(np.interp(np.arange(1, n_bins) / n_bins, cdf, values))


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


def _pool_cells(cells, indices):
    by_cluster = defaultdict(list)
    for i in indices:
        for cluster, data in cells[i].items():
            by_cluster[cluster].append(data)
    pool = {}
    for cluster, pieces in by_cluster.items():
        ids, sums = zip(*pieces)
        unique, inverse = np.unique(np.concatenate(ids), return_inverse=True)
        total = np.zeros((len(unique), 3))
        np.add.at(total, inverse, np.concatenate(sums))
        pool[cluster] = unique, total
    return pool


def _leave_one_out(pooled, current, count):
    ids, sums = pooled
    own_ids, own = current
    remaining = sums.copy()
    remaining[np.searchsorted(ids, own_ids)] -= own
    return _centroids(remaining[remaining[:, 0] > 0], count)


def _tsv_line(values):
    """Quote identifiers once for reuse in the large, repetitive pair and age tables."""
    buffer = StringIO()
    csv.writer(buffer, delimiter="\t", lineterminator="\n").writerow(values)
    return buffer.getvalue()


def _turnover_rows(cluster, flow, source_age, target_age):
    detail = _tsv_line((cluster, *_flow_fields(flow).values()))
    ages = [_tsv_line((cluster, band, x, y, y - x)) for band, x, y in zip(_AGE_BANDS, source_age, target_age)]
    return detail, ages


class _ReferencePool:
    """One reference group. Only clusters present in the omitted core change."""

    def __init__(self, indices, cells, ages, channels, omit_self):
        self.omit_self = omit_self
        self.count = len(indices) - int(omit_self)
        self.cells = _pool_cells(cells, indices)
        self.ages = defaultdict(lambda: np.zeros(len(_AGE_BANDS)))
        for i in indices:
            for c, values in ages[i].items():
                self.ages[c] += values
        self.channels = {}
        for ch in ("SAT", "REP"):
            masses = [channels[i][ch] for i in indices]
            self.channels[ch] = sum(m or 0 for m in masses), masses.count(None)
        # Cache both the solution and the output fields for unchanged source-only clusters.
        self.flows, self.rows = {}, {}
        for c, (_, sums) in self.cells.items():
            flow = _unmatched(_centroids(sums, self.count), source=True)
            self.flows[c] = flow
            self.rows[c] = _turnover_rows(c, flow, self.ages[c] / self.count, _AGE_ZEROS)

    def channel_mean(self, target, ch):
        total, missing = self.channels[ch]
        if self.omit_self:
            total -= target[ch] or 0
            missing -= int(target[ch] is None)
        return "" if missing else total / (self.count * 1e6)

    def compare(self, target, cells, ages):
        flows = self.flows.copy()
        rows = self.rows.copy()
        for c, state in target.items():
            source_age = self.ages.get(c, _AGE_ZEROS)
            if self.omit_self:
                source = _leave_one_out(self.cells[c], cells[c], self.count)
                source_age = source_age - ages[c]
            elif c in self.cells:
                source = _centroids(self.cells[c][1], self.count)
            else:
                source = EMPTY
            flow = (exact_partial_flow(source, state) if source.mass_mb.size
                    else _unmatched(state, source=False))
            flows[c] = flow
            rows[c] = _turnover_rows(c, flow, source_age / self.count, ages[c])
        return flows, rows


def _turnover(cores, atom_rows, states, channels, outdir, references, homologous_only, *, cells=None):
    samples = {sample for sample, _ in cores}
    selected = set(references or ())
    if selected - samples:
        raise ValueError(f"Reference sample(s) missing: {', '.join(sorted(selected - samples))}")
    prefix = ("sample", "chrom", "Reference")
    summaries = []
    if cells is None:
        cells = [_cell_sums(rows) for rows in atom_rows]
    ages = [_cluster_age_mass(rows) for rows in atom_rows]
    by_chrom = defaultdict(list)
    for i, (_, chrom) in enumerate(cores):
        by_chrom[chrom].append(i)
    pools = {}
    with open_text(outdir / "turnover_by_cluster.tsv", "wt") as detail_file, \
            open_text(outdir / "turnover_by_cluster_age.tsv", "wt") as age_file:
        detail_file.write(_tsv_line(prefix + ("cluster",) + TURNOVER_FIELDS))
        age_file.write(_tsv_line(prefix + ("cluster", "age_band", "Source_Mb", "Target_Mb", "Net_Change_Mb")))
        for i, ((sample, chrom), target) in enumerate(zip(cores, states)):
            same_chrom = by_chrom[chrom]
            use_all = not selected and len(same_chrom) == 1 and len(cores) > 1 and not homologous_only
            group = None if use_all else chrom
            if group not in pools:
                indices = range(len(cores)) if use_all else same_chrom
                if selected:
                    indices = [j for j in indices if cores[j][0] in selected]
                    if not indices:
                        raise ValueError(f"No specified reference samples on {chrom}")
                    reference = ",".join(cores[j][0] for j in indices) + " (mean)"
                elif use_all:
                    reference = "Other chromosomes (mean)"
                elif len(indices) > 1:
                    reference = "Other samples (mean)"
                else:
                    reference = "Self"
                omit_self = not selected and len(indices) > 1
                pools[group] = reference, _ReferencePool(indices, cells, ages, channels, omit_self)
            reference, pool = pools[group]
            flows, rows = pool.compare(target, cells[i], ages[i])
            common = _tsv_line((sample, chrom, reference, ""))[:-1]
            ordered = {c: flows[c] for c in sorted(flows)}
            for cluster in ordered:
                detail, bands = rows[cluster]
                detail_file.write(common + detail)
                for band in bands:
                    age_file.write(common + band)
            gain, gain_mb = _dominant_change(ordered, "creation")
            loss, loss_mb = _dominant_change(ordered, "destruction")
            total = _aggregate(ordered.values())
            sat, rep = channels[i]["SAT"], channels[i]["REP"]
            summaries.append(dict(
                sample=sample, chrom=chrom, Reference=reference, **_flow_fields(total),
                Source_Assigned_Mb=total.source, Target_Assigned_Mb=total.target,
                Source_SAT_Mb=pool.channel_mean(channels[i], "SAT"),
                Source_REP_Mb=pool.channel_mean(channels[i], "REP"),
                Target_SAT_Mb="" if sat is None else sat / 1e6,
                Target_REP_Mb="" if rep is None else rep / 1e6,
                qc_status="ok" if target else "zero_coverage",
                dominant_creation_cluster=gain, dominant_creation_mb=gain_mb,
                dominant_destruction_cluster=loss, dominant_destruction_mb=loss_mb,
            ))
    changes = ("dominant_creation_cluster", "dominant_creation_mb", "dominant_destruction_cluster", "dominant_destruction_mb")
    assigned = ("Source_Assigned_Mb", "Target_Assigned_Mb", "Source_SAT_Mb", "Source_REP_Mb",
                "Target_SAT_Mb", "Target_REP_Mb", "qc_status")
    _write_table(outdir / "turnover_by_sample.tsv", prefix + TURNOVER_FIELDS + changes + assigned, summaries)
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
    work = np.empty(matrix.size)
    lower = np.tri(len(names), dtype=bool)
    while len(names) > 2:
        n = len(names)
        totals = matrix.sum(axis=1)
        criterion = np.multiply(n - 2, matrix, out=work[:n * n].reshape(n, n))
        criterion -= totals[:, None]
        criterion -= totals
        # Keep row-major tie order without rebuilding triangle indices at each step.
        np.copyto(criterion, np.inf, where=lower[:n, :n])
        a, b = (0, 1) if n == 3 else divmod(int(criterion.argmin()), n)
        span = matrix[a, b]
        first = (span + (totals[a] - totals[b]) / (n - 2)) / 2
        name = f"({names[a]}:{first:.10g},{names[b]}:{span - first:.10g})"
        keep = [k for k in range(n) if k not in (a, b)]
        distances = (matrix[a, keep] + matrix[b, keep] - span) / 2
        # Drop the joined rows/columns in order and reuse the last slot.
        reduced = np.empty((n - 1, n - 1))
        # Copy contiguous blocks instead of gathering every retained entry individually.
        for old, new in ((slice(0, a), slice(0, a)), (slice(a + 1, b), slice(a, b - 1)),
                         (slice(b + 1, n), slice(b - 1, n - 2))):
            reduced[new, :a] = matrix[old, :a]
            reduced[new, a:b - 1] = matrix[old, a + 1:b]
            reduced[new, b - 1:-1] = matrix[old, b + 1:]
        reduced[:-1, -1] = reduced[-1, :-1] = distances
        reduced[-1, -1] = 0.
        matrix = reduced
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
    # Bound both advanced-index arrays and floating-point temporaries.
    batch_size = max(1, min(256, 1_000_000 // len(a)))
    for start in range(0, permutations, batch_size):
        batch = min(batch_size, permutations - start)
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


def _gene_results(gene_dist, cores, labels, matrices, outdir, covered, homologous_only):
    rows, pairs = [], []
    matched = False
    for chrom, name, all_indices, gold in _gene_matrices(gene_dist, cores, labels):
        matched = True
        groups = {}
        for pos, idx in enumerate(all_indices):
            if covered[idx]:
                groups.setdefault(cores[idx][1] if homologous_only else chrom, []).append(pos)
        for group, positions in groups.items():
            if len(positions) < 2:
                continue
            indices = [all_indices[pos] for pos in positions]
            target = gold[np.ix_(positions, positions)]
            if not np.isfinite(target).all() or not np.allclose(target, target.T) or np.min(target) < 0:
                raise ValueError(f"Invalid gene-distance matrix for {chrom}/{name}")
            tri = np.triu_indices(len(indices), 1)
            for method, matrix in matrices.items():
                source = matrix[np.ix_(indices, indices)]
                r, rho, p, p_rho, n = _mantel(source, target)
                rows.append(dict(
                    chrom=group, method=method, gold=name, n_samples=len(indices), n_pairs=len(tri[0]),
                    mantel_r=r, spearman_rho=rho, mantel_p=p, spearman_p=p_rho, permutations=n,
                ))
                for i, j in zip(*tri):
                    pairs.append(dict(
                        chrom=group, method=method, gold=name, sample_a=cores[indices[i]][0],
                        sample_b=cores[indices[j]][0], centatom_distance=source[i, j], gene_distance=target[i, j],
                    ))
    if not matched:
        raise ValueError("No matching gene-distance labels and chromosomes were found")
    _write_table(outdir / "mantel_vs_gene.tsv", ("chrom", "method", "gold", "n_samples", "n_pairs", "mantel_r",
                                                 "spearman_rho", "mantel_p", "spearman_p", "permutations"), rows)
    _write_table(outdir / "mantel_pairs.tsv", ("chrom", "method", "gold", "sample_a", "sample_b",
                                               "centatom_distance", "gene_distance"), pairs)


def _pairwise(cores, states, labels, groups, matrices, path):
    """Stream all pairs. Only shared clusters require a transport solution."""
    # A single bit intersection rules out shared clusters before building any flows.
    cluster_ids = {}
    masks = [sum(1 << cluster_ids.setdefault(c, len(cluster_ids)) for c in st) for st in states]
    source_only = [{c: _unmatched(st[c], source=True) for c in sorted(st)} for st in states]
    target_only = [{c: Flow(0., f.source, 0., f.source, 0., f.destruction_div_mass, 0., f.value, f.dual, 0.)
                    for c, f in row.items()} for row in source_only]
    mass = [sum((f.source for f in row.values()), 0.) for row in source_only]
    absolute, unit, costs = (matrices[m] for m in METHODS)
    max_residual = max_gap = 0.
    pairs = 0
    # Every empty partner gives the same numeric columns, including the blank unit distance.
    empty = next((i for i, state in enumerate(states) if not state), None)
    if empty is not None:
        empty_cost = [UNMATCHED_PENALTY * m for m in mass]
        empty_tail = [f"{absolute[i, empty]}\t\t{cost}\t0.0\t0.0\n" for i, cost in enumerate(empty_cost)]
    names = [_tsv_line(key)[:-1] for key in cores]
    ids = [_tsv_line((label,))[:-1] for label in labels]
    with open_text(path, "wt") as handle:
        handle.write(_tsv_line(("sample_a", "chrom_a", "sample_b", "chrom_b", "core_a", "core_b", *METHODS,
                                "Mass_Residual_Mb", "Duality_Gap")))
        for group in groups.values():
            pairs += len(group) * (len(group) - 1) // 2
            for i, j in combinations(group, 2):
                left, right = states[i], states[j]
                prefix = f"{names[i]}\t{names[j]}\t{ids[i]}\t{ids[j]}\t"
                if not left or not right:
                    k = i if left else j
                    costs[i, j] = costs[j, i] = empty_cost[k]
                    handle.write(prefix + empty_tail[k])
                    continue
                if not (masks[i] & masks[j]):
                    value = UNMATCHED_PENALTY * (mass[i] + mass[j])
                    residual = gap = 0.
                else:
                    flows = source_only[i].copy()
                    flows.update(target_only[j])
                    for c in left.keys() & right.keys():
                        flows[c] = exact_partial_flow(left[c], right[c])
                    total = _aggregate([flows[c] for c in sorted(flows)])
                    value, residual, gap = total.value, total.residual, total.gap
                    max_residual = max(max_residual, residual)
                    max_gap = max(max_gap, gap)
                costs[i, j] = costs[j, i] = value
                handle.write(f"{prefix}{absolute[i, j]}\t{unit[i, j]}\t{value}\t{residual}\t{gap}\n")
    return pairs, max_residual, max_gap


def compare_atoms(atomize_dir, outdir, *, reference_samples=None, gene_dist=None, div_bins=20, homologous_only=False):
    """Compare all supplied cores and compare with labeled gene matrices by chromosome."""
    if div_bins < 1:
        raise ValueError("div_bins must be positive")
    outdir = Path(outdir)
    trees = outdir / "trees"
    trees.mkdir(parents=True, exist_ok=True)
    if isinstance(reference_samples, str):
        reference_samples = [sample.strip() for sample in reference_samples.split(",") if sample.strip()]
    cores, atom_rows, channels = _read_atoms(Path(atomize_dir))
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
    cells = [_cell_sums(rows) for rows in atom_rows]
    states = [{c: _centroids(sums) for c, (_, sums) in row.items()} for row in cells]
    edges = _weighted_edges(atom_rows, div_bins)
    hist = _histograms(atom_rows, edges)
    totals = hist.sum(axis=1, keepdims=True)
    unit = np.divide(hist, totals, out=np.zeros_like(hist), where=totals > 0)
    matrices = {
        METHODS[0]: _hist_distances(hist),
        METHODS[1]: _hist_distances(unit),
        METHODS[2]: np.full((len(cores), len(cores)), np.nan),
    }
    np.fill_diagonal(matrices[METHODS[2]], 0.)
    covered = totals[:, 0] > 0
    matrices[METHODS[1]][~covered, :] = np.nan
    matrices[METHODS[1]][:, ~covered] = np.nan
    groups = {}
    for i, chrom in enumerate(chromosomes):
        groups.setdefault(chrom if homologous_only else None, []).append(i)

    pairs, max_residual, max_gap = _pairwise(
        cores, states, labels, groups, matrices, outdir / "pairwise_distances.tsv")
    np.savez_compressed(
        outdir / "distance_matrices.npz", core_ids=labels, core_samples=samples,
        core_chromosomes=chromosomes, zero_coverage=~covered, div_hist_edges=edges, **matrices,
    )

    ordination = []
    for method, matrix in matrices.items():
        # One Newick per line in homologous mode. Never impute uncomputed
        # between-chromosome costs or place empty cores in a tree.
        upgma, nj = [], []
        for group in groups.values():
            indices = [i for i in group if covered[i]]
            if not indices:
                continue
            block = matrix[np.ix_(indices, indices)]
            names = [labels[i] for i in indices]
            upgma.append(_upgma(block, names) + "\n")
            nj.append(_neighbor_joining(block, names) + "\n")
            for i, point in zip(indices, _pcoa(block)):
                ordination.append(dict(core_id=labels[i], sample=samples[i], chrom=chromosomes[i],
                                       method=method, pcoa1=point[0], pcoa2=point[1]))
        (trees / f"{method}.nwk").write_text("".join(upgma), encoding="utf-8")
        (trees / f"{method}.nj.nwk").write_text("".join(nj), encoding="utf-8")
    _write_table(outdir / "ordination.tsv", ("core_id", "sample", "chrom", "method", "pcoa1", "pcoa2"), ordination)
    summary = _turnover(cores, atom_rows, states, channels, outdir, reference_samples, homologous_only, cells=cells)
    if gene_dist is not None:
        _gene_results(gene_dist, cores, labels, matrices, outdir, covered, homologous_only)
    return {
        "cores": len(cores), "pairs": pairs,
        "max_mass_residual_mb": max(max_residual, *(r["Mass_Residual_Mb"] for r in summary)),
        "max_duality_gap": max(max_gap, *(r["Duality_Gap"] for r in summary)),
        "flow_div_scale": DIV_SCALE, "flow_unmatched_penalty": UNMATCHED_PENALTY,
        "flow_div_cell": DIV_CELL, "flow_integrity_cell_count": INTEGRITY_CELL_COUNT,
    }
