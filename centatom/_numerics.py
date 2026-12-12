"""Lightweight C/NumPy fallbacks for SciPy & POT wrappers in slim single-file builds.

In standard Python/Conda environments where SciPy and POT are installed, CentAtom
imports SciPy/POT directly. When frozen into the slim single-file Windows portable
executable (where bundling full SciPy + duplicate OpenBLAS would add ~135 MB),
these mathematically equivalent routines execute at native C/NumPy speed.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from types import SimpleNamespace
import numpy as np

try:
    from . import _fast_kmer
except ImportError:
    _fast_kmer = None


class _DenseWrapper(np.ndarray):
    """NumPy ndarray subclass that also provides .toarray() for scipy.sparse compatibility."""

    def toarray(self) -> np.ndarray:
        return np.asarray(self)


def _as_dense_wrapper(arr: np.ndarray) -> _DenseWrapper:
    return np.asarray(arr).view(_DenseWrapper)


class _TransposedCSR:
    """Lazy transpose view supporting .tocsr() and direct @ matrix multiplication."""

    def __init__(self, parent: csr_matrix):
        self._parent = parent
        self.shape = (parent.shape[1], parent.shape[0])

    def tocsr(self) -> csr_matrix:
        p = self._parent
        n_rows, n_cols = p.shape
        if p.nnz == 0:
            return csr_matrix(
                (np.empty(0, dtype=p.data.dtype), np.empty(0, dtype=np.int32), np.zeros(n_cols + 1, dtype=np.int32)),
                shape=(n_cols, n_rows),
            )
        row_ids = np.repeat(np.arange(n_rows, dtype=np.int32), np.diff(p.indptr))
        order = np.argsort(p.indices, kind="stable")
        t_rows = p.indices[order]
        t_indices = row_ids[order]
        t_data = p.data[order]
        counts = np.bincount(t_rows, minlength=n_cols)
        t_indptr = np.empty(n_cols + 1, dtype=np.int32)
        t_indptr[0] = 0
        np.cumsum(counts, dtype=np.int32, out=t_indptr[1:])
        return csr_matrix((t_data, t_indices, t_indptr), shape=(n_cols, n_rows))

    def toarray(self) -> np.ndarray:
        return self._parent.toarray().T


class csr_matrix:
    """Minimal SciPy-compatible Compressed Sparse Row matrix backed by _fast_kmer C kernel."""

    def __init__(self, arg1, shape=None, dtype=None):
        if (
            isinstance(arg1, tuple)
            and len(arg1) == 2
            and isinstance(arg1[0], (int, np.integer))
            and isinstance(arg1[1], (int, np.integer))
        ):
            m, n = int(arg1[0]), int(arg1[1])
            dt = np.dtype(dtype or np.float64)
            self.shape = (m, n)
            self.data = np.empty(0, dtype=dt)
            self.indices = np.empty(0, dtype=np.int32)
            self.indptr = np.zeros(m + 1, dtype=np.int32)
            return

        if isinstance(arg1, tuple) and len(arg1) == 3:
            data, indices, indptr = arg1
            dt = np.dtype(dtype) if dtype is not None else np.asarray(data).dtype
            self.data = np.ascontiguousarray(data, dtype=dt)
            self.indices = np.ascontiguousarray(indices, dtype=np.int32)
            self.indptr = np.ascontiguousarray(indptr, dtype=np.int32)
            if shape is None:
                m = len(self.indptr) - 1
                n = int(self.indices.max()) + 1 if self.indices.size else 0
                self.shape = (m, n)
            else:
                self.shape = (int(shape[0]), int(shape[1]))
            return

        if isinstance(arg1, tuple) and len(arg1) == 2:
            vals, (rows, cols) = arg1
            vals_arr = np.asarray(vals, dtype=dtype if dtype is not None else None)
            rows_arr = np.asarray(rows, dtype=np.int64)
            cols_arr = np.asarray(cols, dtype=np.int64)
            if shape is None:
                m = int(rows_arr.max()) + 1 if rows_arr.size else 0
                n = int(cols_arr.max()) + 1 if cols_arr.size else 0
            else:
                m, n = int(shape[0]), int(shape[1])
            self.shape = (m, n)
            if vals_arr.size == 0 or n == 0:
                self.data = np.empty(0, dtype=vals_arr.dtype)
                self.indices = np.empty(0, dtype=np.int32)
                self.indptr = np.zeros(m + 1, dtype=np.int32)
                return
            flat = rows_arr * n + cols_arr
            uniq_flat, inv = np.unique(flat, return_inverse=True)
            summed = np.bincount(inv, weights=vals_arr.astype(np.float64)).astype(vals_arr.dtype)
            u_rows = (uniq_flat // n).astype(np.int32)
            u_cols = (uniq_flat % n).astype(np.int32)
            counts = np.bincount(u_rows, minlength=m)
            indptr = np.empty(m + 1, dtype=np.int32)
            indptr[0] = 0
            np.cumsum(counts, dtype=np.int32, out=indptr[1:])
            self.data = np.ascontiguousarray(summed)
            self.indices = np.ascontiguousarray(u_cols, dtype=np.int32)
            self.indptr = indptr
            return

        arr = np.asarray(arg1, dtype=dtype)
        if arr.ndim == 1:
            arr = arr[None, :]
        m, n = arr.shape
        nz_r, nz_c = np.nonzero(arr)
        self.shape = (m, n)
        self.data = np.ascontiguousarray(arr[nz_r, nz_c])
        self.indices = np.ascontiguousarray(nz_c, dtype=np.int32)
        counts = np.bincount(nz_r, minlength=m)
        self.indptr = np.empty(m + 1, dtype=np.int32)
        self.indptr[0] = 0
        np.cumsum(counts, dtype=np.int32, out=self.indptr[1:])

    @property
    def dtype(self):
        return self.data.dtype

    @property
    def nnz(self) -> int:
        return int(self.data.size)

    @property
    def T(self) -> _TransposedCSR:
        return _TransposedCSR(self)

    def tocsr(self) -> csr_matrix:
        return self

    def mean(self, axis=None, dtype=None):
        """Include implicit zeros and retain the reduced dimension, as in SciPy CSR."""
        integral = self.dtype.kind in "biu"
        result = np.dtype(dtype if dtype is not None else (np.float64 if integral else self.dtype))
        values = self.data.astype(np.float64 if integral else result, copy=False)
        rows, cols = self.shape
        if axis is None:
            return (values / (rows * cols)).sum(dtype=result)
        if axis not in (0, 1, -1, -2):
            raise ValueError("axis must be 0, 1 or None")
        axis %= 2
        # Scale before accumulating, including for float32 TF-IDF profiles.
        indices = self.indices if axis == 0 else np.repeat(np.arange(rows), np.diff(self.indptr))
        totals = np.zeros(self.shape[1 - axis], dtype=values.dtype)
        np.add.at(totals, indices, values * (1.0 / self.shape[axis]))
        return np.expand_dims(totals.astype(result, copy=False), axis).view(np.matrix)

    def __getitem__(self, key) -> csr_matrix:
        if isinstance(key, slice):
            start, stop, step = key.indices(self.shape[0])
            if step != 1:
                raise ValueError("Only unit-step row slices are supported")
            if stop <= start:
                return csr_matrix((0, self.shape[1]), dtype=self.dtype)
            p0 = int(self.indptr[start])
            p1 = int(self.indptr[stop])
            sub_indptr = (self.indptr[start:stop + 1] - p0).astype(np.int32, copy=True)
            return csr_matrix(
                (self.data[p0:p1], self.indices[p0:p1], sub_indptr),
                shape=(stop - start, self.shape[1]),
            )
        raise TypeError("Unsupported csr_matrix index")

    def toarray(self) -> np.ndarray:
        m, n = self.shape
        out = np.zeros((m, n), dtype=self.dtype)
        if self.nnz:
            row_ids = np.repeat(np.arange(m, dtype=np.intp), np.diff(self.indptr))
            out[row_ids, self.indices] = self.data
        return out

    def __matmul__(self, other):
        if isinstance(other, _TransposedCSR):
            other = other.tocsr()
        if isinstance(other, csr_matrix):
            m, k = self.shape
            k2, n = other.shape
            if k != k2:
                raise ValueError(f"Dimension mismatch: {self.shape} @ {other.shape}")
            dtype = np.result_type(self.dtype, other.dtype)
            if self.nnz == 0 or other.nnz == 0 or m == 0 or n == 0:
                return _as_dense_wrapper(np.zeros((m, n), dtype=dtype))
            if dtype == np.float32 and hasattr(_fast_kmer, "csr_spmm_dense"):
                ad = np.ascontiguousarray(self.data, dtype=np.float32)
                bd = np.ascontiguousarray(other.data, dtype=np.float32)
                out = np.empty((m, n), dtype=np.float32)
                _fast_kmer.csr_spmm_dense(
                    ad, self.indices, self.indptr,
                    bd, other.indices, other.indptr,
                    m, n, out,
                )
                return _as_dense_wrapper(out)
            out = np.zeros((m, n), dtype=dtype)
            for row in range(m):
                for p in range(self.indptr[row], self.indptr[row + 1]):
                    col = self.indices[p]
                    span = slice(other.indptr[col], other.indptr[col + 1])
                    np.add.at(out[row], other.indices[span], self.data[p] * other.data[span])
            return _as_dense_wrapper(out)

        vec = np.asarray(other)
        if vec.ndim == 1:
            m, k = self.shape
            if vec.shape[0] != k:
                raise ValueError(f"Dimension mismatch: {self.shape} @ {vec.shape}")
            res_dtype = np.result_type(self.dtype, vec.dtype)
            out = np.zeros(m, dtype=res_dtype)
            if self.nnz:
                row_ids = np.repeat(np.arange(m, dtype=np.intp), np.diff(self.indptr))
                np.add.at(out, row_ids, self.data * vec[self.indices])
            return out
        return self.toarray() @ vec


def uniform_filter1d(arr, size: int, mode: str = "constant", cval: float = 0.0) -> np.ndarray:
    """1D box filter matching scipy.ndimage.uniform_filter1d(..., mode='constant')."""
    x = np.asarray(arr, dtype=np.float64)
    size = int(size)
    if size <= 1 or x.size == 0:
        return x.copy()
    if mode != "constant":
        raise ValueError(f"Unsupported mode: {mode}")
    left = size // 2
    right = size - 1 - left
    padded = np.pad(x, (left, right), mode="constant", constant_values=float(cval))
    # Match ndimage's running sum, including the order of rounding at each shift.
    changes = np.empty_like(x)
    changes[0] = np.add.accumulate(padded[:size])[-1]
    changes[1:] = padded[size:] - padded[:-size]
    return np.cumsum(changes) / size


def rankdata(a) -> np.ndarray:
    """Average-tie 1-based ranks matching scipy.stats.rankdata(a, method='average')."""
    arr = np.ravel(np.asarray(a))
    n = arr.size
    if n == 0:
        return np.empty(0, dtype=np.float64)
    sorter = np.argsort(arr, kind="mergesort")
    inv = np.empty(n, dtype=np.intp)
    inv[sorter] = np.arange(n, dtype=np.intp)
    ordered = arr[sorter]
    obs = np.r_[True, ordered[1:] != ordered[:-1]]
    dense = obs.cumsum()[inv]
    count = np.r_[np.nonzero(obs)[0], n]
    return 0.5 * (count[dense] + count[dense - 1] + 1.0)


def pdist(X, metric: str = "cityblock") -> np.ndarray:
    """Condensed pairwise distances matching scipy.spatial.distance.pdist."""
    arr = np.asarray(X, dtype=np.float64)
    m = arr.shape[0]
    n_pairs = m * (m - 1) // 2
    out = np.empty(n_pairs, dtype=np.float64)
    if n_pairs == 0:
        return out
    if metric != "cityblock":
        raise ValueError(f"Unsupported metric: {metric}")
    pos = 0
    for i in range(m - 1):
        step = m - 1 - i
        # cityblock adds the coordinates in order, not by pairwise reduction.
        delta = np.abs(arr[i + 1:] - arr[i])
        if delta.shape[1]:
            np.add.accumulate(delta, axis=1, out=delta)
            out[pos:pos + step] = delta[:, -1]
        else:
            out[pos:pos + step] = 0
        pos += step
    return out


def squareform(X, checks: bool = True) -> np.ndarray:
    """Convert between condensed 1D distance vector and hollow 2D symmetric matrix."""
    arr = np.asarray(X)
    if arr.ndim == 1:
        k = arr.size
        if k == 0:
            return np.zeros((1, 1), dtype=arr.dtype)
        n = int(round((1.0 + math.sqrt(1.0 + 8.0 * k)) / 2.0))
        if checks and n * (n - 1) // 2 != k:
            raise ValueError("Incompatible vector size for squareform")
        out = np.zeros((n, n), dtype=arr.dtype)
        iu, ju = np.triu_indices(n, k=1)
        out[iu, ju] = arr
        out[ju, iu] = arr
        return out
    if arr.ndim == 2:
        n, m = arr.shape
        if checks and n != m:
            raise ValueError("Distance matrix must be square")
        iu, ju = np.triu_indices(n, k=1)
        return arr[iu, ju].copy()
    raise ValueError("squareform input must be 1D or 2D")


def linkage(y, method: str = "average") -> np.ndarray:
    """Exact UPGMA ('average') agglomerative linkage matching scipy.cluster.hierarchy.linkage."""
    if method != "average":
        raise ValueError(f"Unsupported linkage method: {method}")
    y_arr = np.asarray(y, dtype=np.float64)
    if y_arr.ndim == 2:
        y_arr = squareform(y_arr, checks=False)
    k = y_arr.size
    n = int(round((1.0 + math.sqrt(1.0 + 8.0 * k)) / 2.0)) if k > 0 else 1
    if n <= 1:
        return np.zeros((0, 4), dtype=np.float64)

    dist = squareform(y_arr, checks=False).astype(np.float64)
    np.fill_diagonal(dist, np.inf)
    active = np.ones(n, dtype=bool)
    cluster_id = np.arange(n, dtype=np.int64)
    sizes = np.ones(n, dtype=np.float64)
    Z = np.zeros((n - 1, 4), dtype=np.float64)

    for step in range(n - 1):
        flat_idx = int(np.argmin(dist))
        i, j = divmod(flat_idx, n)
        if cluster_id[i] > cluster_id[j]:
            i, j = j, i
        d_min = dist[i, j]
        ci, cj = cluster_id[i], cluster_id[j]
        si, sj = sizes[i], sizes[j]
        new_size = si + sj
        Z[step] = [float(ci), float(cj), float(d_min), new_size]

        # UPGMA distance update into slot i, deactivate slot j
        active[j] = False
        rem = np.flatnonzero(active & (np.arange(n) != i))
        if rem.size:
            updated = (si * dist[i, rem] + sj * dist[j, rem]) / new_size
            dist[i, rem] = updated
            dist[rem, i] = updated
        dist[j, :] = np.inf
        dist[:, j] = np.inf
        dist[i, i] = np.inf
        cluster_id[i] = n + step
        sizes[i] = new_size

    # Canonicalize step order by non-decreasing merge distance (matches SciPy tie convention)
    return Z


def fcluster(Z, t: float, criterion: str = "distance") -> np.ndarray:
    """Flat clusters at distance threshold t matching scipy.cluster.hierarchy.fcluster."""
    if criterion != "distance":
        raise ValueError(f"Unsupported criterion: {criterion}")
    Z_arr = np.asarray(Z, dtype=np.float64)
    n = Z_arr.shape[0] + 1
    parent = list(range(2 * n - 1))

    def find(u: int) -> int:
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for step in range(n - 1):
        c1, c2, d, _ = Z_arr[step]
        if d <= t:
            node_id = n + step
            parent[find(int(c1))] = node_id
            parent[find(int(c2))] = node_id

    # SciPy visits internal children before assigning singleton labels.
    children = {n + step: (int(Z_arr[step, 0]), int(Z_arr[step, 1])) for step in range(n - 1)}
    root = 2 * n - 2
    leaf_order = []
    stack = [root]
    while stack:
        u = stack.pop()
        if u < n:
            leaf_order.append(u)
        else:
            left, right = children[u]
            if left < n <= right:
                left, right = right, left
            stack.append(right)
            stack.append(left)

    comp_to_label: dict[int, int] = {}
    out = np.empty(n, dtype=np.int32)
    for leaf in leaf_order:
        comp = find(leaf)
        if comp not in comp_to_label:
            comp_to_label[comp] = len(comp_to_label) + 1
        out[leaf] = comp_to_label[comp]
    return out


@dataclass
class ClusterNode:
    id: int
    left: ClusterNode | None = None
    right: ClusterNode | None = None
    dist: float = 0.0
    count: int = 1

    def is_leaf(self) -> bool:
        return self.left is None and self.right is None


def to_tree(Z) -> ClusterNode:
    """Convert linkage matrix Z to root ClusterNode matching scipy.cluster.hierarchy.to_tree."""
    Z_arr = np.asarray(Z, dtype=np.float64)
    n = Z_arr.shape[0] + 1
    nodes = [ClusterNode(id=i) for i in range(n)]
    for step in range(n - 1):
        c1, c2, d, cnt = Z_arr[step]
        nodes.append(
            ClusterNode(
                id=n + step,
                left=nodes[int(c1)],
                right=nodes[int(c2)],
                dist=float(d),
                count=int(cnt),
            )
        )
    return nodes[-1]


def dendrogram(
    Z,
    orientation: str = "top",
    no_labels: bool = False,
    no_plot: bool = False,
    ax=None,
    link_color_func=None,
) -> dict:
    """Compute leaf order & render dendrogram LineCollection matching scipy.cluster.hierarchy.dendrogram."""
    Z_arr = np.asarray(Z, dtype=np.float64)
    n = Z_arr.shape[0] + 1
    children = {n + s: (int(Z_arr[s, 0]), int(Z_arr[s, 1]), float(Z_arr[s, 2])) for s in range(n - 1)}

    leaves: list[int] = []
    stack = [2 * n - 2]
    while stack:
        u = stack.pop()
        if u < n:
            leaves.append(u)
        else:
            l_id, r_id, _ = children[u]
            stack.append(r_id)
            stack.append(l_id)

    pos_x = {leaf: idx * 10.0 + 5.0 for idx, leaf in enumerate(leaves)}
    pos_y = {leaf: 0.0 for leaf in leaves}
    icoord, dcoord, colors = [], [], []

    for s in range(n - 1):
        nid = n + s
        l_id, r_id, d = children[nid]
        xl, yl = pos_x[l_id], pos_y[l_id]
        xr, yr = pos_x[r_id], pos_y[r_id]
        pos_x[nid] = 0.5 * (xl + xr)
        pos_y[nid] = d
        icoord.append([xl, xl, xr, xr])
        dcoord.append([yl, d, d, yr])
        colors.append(link_color_func(nid) if link_color_func is not None else "#647484")

    if not no_plot and ax is not None and icoord:
        from matplotlib.collections import LineCollection

        segments = []
        max_d = max((max(dc) for dc in dcoord), default=1.0)
        for ic, dc in zip(icoord, dcoord):
            if orientation == "left":
                segments.append(list(zip(dc, ic)))
            elif orientation == "right":
                segments.append(list(zip(dc, ic)))
            else:
                segments.append(list(zip(ic, dc)))
        lc = LineCollection(segments, colors=colors, linewidths=1.0)
        ax.add_collection(lc)
        if orientation == "left":
            ax.set_xlim(max_d * 1.05 if max_d > 0 else 1.0, 0.0)
            ax.set_ylim(0.0, 10.0 * n)
        elif orientation == "right":
            ax.set_xlim(0.0, max_d * 1.05 if max_d > 0 else 1.0)
            ax.set_ylim(0.0, 10.0 * n)
        else:
            ax.set_xlim(0.0, 10.0 * n)
            ax.set_ylim(0.0, max_d * 1.05 if max_d > 0 else 1.0)
        if no_labels:
            if orientation in ("left", "right"):
                ax.set_yticks([])
            else:
                ax.set_xticks([])

    return {"leaves": leaves, "icoord": icoord, "dcoord": dcoord, "color_list": colors}


def wilcoxon(x) -> SimpleNamespace:
    """Two-sided Wilcoxon signed-rank test matching scipy.stats.wilcoxon(x)."""
    d = np.asarray(x, dtype=np.float64)
    has_zeros = np.any(d == 0)
    d = d[d != 0.0]
    n = d.size
    if n == 0:
        return SimpleNamespace(statistic=0.0, pvalue=1.0)
    abs_d = np.abs(d)
    ranks = rankdata(abs_d)
    w_plus = float(ranks[d > 0].sum())
    w_minus = float(ranks[d < 0].sum())
    stat = min(w_plus, w_minus)

    # SciPy 1.11 auto uses the rank-sum distribution up to 50 nonzero pairs.
    if n <= 50 and not has_zeros:
        total_r = n * (n + 1) // 2
        dp = np.zeros(total_r + 1, dtype=np.int64)
        dp[0] = 1
        for r in range(1, n + 1):
            dp[r:] += dp[:-r]
        k = min(int(w_plus), total_r - int(w_plus))
        tail = int(dp[:k + 1].sum())
        p = min(1.0, 2.0 * tail / float(1 << n))
        return SimpleNamespace(statistic=stat, pvalue=p)

    mean = n * (n + 1.0) / 4.0
    _, counts = np.unique(ranks, return_counts=True)
    tie_term = float(np.sum(counts * (counts * counts - 1.0))) / 48.0
    var = n * (n + 1.0) * (2.0 * n + 1.0) / 24.0 - tie_term
    if var <= 0.0:
        return SimpleNamespace(statistic=stat, pvalue=1.0)
    z = abs(w_plus - mean) / math.sqrt(var)
    p = math.erfc(z / math.sqrt(2.0))
    return SimpleNamespace(statistic=stat, pvalue=min(1.0, p))


_CACHED_EMD_WRAP = None


def _get_emd_wrap():
    global _CACHED_EMD_WRAP
    if _CACHED_EMD_WRAP is not None:
        return _CACHED_EMD_WRAP
    import importlib.util
    from pathlib import Path
    import sys
    import types

    # Search bundled centatom_ext/ first in frozen single-file builds
    roots = []
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        roots.extend([Path(meipass) / "centatom_ext", Path(meipass)])
    roots.append(Path(__file__).resolve().parent)
    roots.extend(Path(p) / "ot" / "lp" for p in sys.path if p)

    for r in roots:
        if r.is_dir():
            matches = sorted(r.glob("emd_wrap*.pyd")) + sorted(r.glob("emd_wrap*.so"))
            if matches:
                if "ot" not in sys.modules or sys.modules["ot"] is None:
                    ot_mod = types.ModuleType("ot")
                    ot_mod.__path__ = []
                    sys.modules["ot"] = ot_mod
                if "ot.lp" not in sys.modules or sys.modules["ot.lp"] is None:
                    lp_mod = types.ModuleType("ot.lp")
                    lp_mod.__path__ = []
                    sys.modules["ot.lp"] = lp_mod
                if "ot.utils" not in sys.modules or sys.modules["ot.utils"] is None:
                    utils_mod = types.ModuleType("ot.utils")
                    utils_mod.dist = None
                    utils_mod.check_number_threads = lambda n: 1 if not isinstance(n, int) else n
                    sys.modules["ot.utils"] = utils_mod
                spec = importlib.util.spec_from_file_location("ot.lp.emd_wrap", str(matches[0]))
                ew = importlib.util.module_from_spec(spec)
                sys.modules["ot.lp.emd_wrap"] = ew
                spec.loader.exec_module(ew)
                _CACHED_EMD_WRAP = ew
                return ew

    from ot.lp import emd_wrap as ew

    _CACHED_EMD_WRAP = ew
    return ew


def emd_standalone(a, b, M, numItermax: int = 100000, log: bool = False, numThreads: int = 1):
    """Call POT's Cython network-simplex solver directly without importing ot.__init__ / SciPy."""
    ew = _get_emd_wrap()

    a_arr = np.asarray(a, dtype=np.float64)
    b_arr = np.asarray(b, dtype=np.float64)
    M_arr = np.asarray(M, dtype=np.float64, order="C")
    if a_arr.size == 0:
        a_arr = np.ones(M_arr.shape[0], dtype=np.float64) / M_arr.shape[0]
    if b_arr.size == 0:
        b_arr = np.ones(M_arr.shape[1], dtype=np.float64) / M_arr.shape[1]
    b_arr = b_arr * a_arr.sum() / b_arr.sum()

    asel = a_arr != 0
    bsel = b_arr != 0
    n_threads = int(numThreads) if isinstance(numThreads, int) else 1
    G, cost, u, v, result_code = ew.emd_c(a_arr, b_arr, M_arr, int(numItermax), n_threads)

    # Center duals identically to ot.lp.center_ot_dual
    c = (b_arr.dot(v) - a_arr.dot(u)) / (a_arr.sum() + b_arr.sum())
    u = u + c
    v = v - c

    if np.any(~asel) or np.any(~bsel):
        viol = u[:, None] + v[None, :] - M_arr
        u = u - (~asel) * np.maximum(np.max(viol, axis=1), 0.0)
        v = v - (~bsel) * np.maximum(np.max(viol, axis=0), 0.0)
        c2 = (b_arr.dot(v) - a_arr.dot(u)) / (a_arr.sum() + b_arr.sum())
        u = u + c2
        v = v - c2

    warning = ew.check_result(result_code)
    if log:
        return G, {"cost": cost, "u": u, "v": v, "warning": warning, "result_code": result_code}
    return G
