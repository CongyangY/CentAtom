"""Detect an enriched centromeric repeat platform and polish its two edges."""

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

try:
    from scipy.ndimage import uniform_filter1d
    from scipy.stats import rankdata
except ImportError:
    from ._numerics import rankdata, uniform_filter1d

from .fast_kmer import canonical_kmers, lag_histogram, tfidf_matrix
from .io_utils import (_fasta_index, _indexed_source, load_sequences, open_text, portrait_keys,
                       portrait_window, read_bed, write_tsv)
from .library import _lag_agreement

# These shared defaults apply identically to all organisms. See the DEV calibration.
_COARSE_WEIGHTS = (1.0, 1.0, 0.15, 1.0)
_COARSE_ABOVE_MEDIAN_WEIGHT = 0.01
_MIN_INPUT_FRACTION = 0.08
_MAX_ADAPTIVE_MIN_BP = 2_000_000
_FINE_RADIUS_BP = 500_000
_FINE_RADIUS_FRACTION = 0.20
_MAX_COARSE_WINDOWS = 1500
_SATELLITE_SMOOTH_BP = 250_000
_AUTO_PLATEAU_BP = 300_000
_AUTO_MIN_PEAK = 0.70
_AUTO_MAX_BASELINE = 0.30
_AUTO_MIN_CONTRAST = 0.45
_TELOMERE_GUARD_BP = 100_000
_COMPACT_SUPPORT_BP = 60_000
_COMPACT_MIN_BP = 80_000
_COMPACT_MAX_BP = 500_000
_COMPACT_MAX_BASELINE = 0.12
_COMPACT_MIN_MEAN = 0.65
_COMPACT_MIN_PEAK = 0.75
_COARSE_TRIGGER_BP = 70_000_000
_LOCATOR_WINDOW_BP = 250_000
_COARSE_FLANK_BP = 5_000_000
_NATIVE_TE_FLANK_BP = 8_000_000
_TOP_CANDIDATES = 3
_RAW_SEQUENCE_BUDGET = 2_400_000_000


def _redundancy(sequence):
    words = canonical_kmers(sequence, 15)
    words = words[words >= 0]
    return 1 - len(np.unique(words)) / len(words) if len(words) else 0.0


def _monomer_periodicity_check(subseq, min_period=80, max_period=2000):
    """Return True for monomer support, False for short-lag dominance, or None."""
    codes = canonical_kmers(subseq, 12)
    valid = codes >= 0
    max_period = min(max_period, len(codes) - 1)
    if max_period < min_period:
        return None

    def agreement(period):
        matched = np.count_nonzero(_lag_agreement(codes, period))
        return matched / np.count_nonzero(valid[:-period] & valid[period:]) if matched else 0.0

    short = max(agreement(period) for period in range(1, 51))
    if short > 0.90:
        return False
    counts = lag_histogram(subseq, 12, min_period, max_period)[min_period:]
    peaks = np.argsort(-counts, kind="stable")[:8]
    monomer = max((agreement(int(p) + min_period) for p in peaks if counts[p]), default=0.0)
    if monomer >= 0.15 and monomer - short >= 0.10:
        return True
    if short >= 0.35 and short >= 0.80 * monomer:
        return False
    return None


def _screen_satellite_windows(sequence, starts, ends, redundancy, eligible, min_period, max_period):
    """Preserve genuine and unresolved signal. Mask demonstrable short repeats."""
    filtered = redundancy.copy()
    confirmed = np.zeros(len(starts), dtype=bool)
    for i in np.flatnonzero(eligible & (redundancy >= _COMPACT_MIN_MEAN)):
        status = _monomer_periodicity_check(sequence[starts[i]:ends[i]], min_period, max_period)
        confirmed[i] = status is True
        if status is False:
            filtered[i] = 0.0
    return filtered, confirmed


def _window_features(sequence, window_bp, *, redundancy=False):
    starts = np.arange(0, len(sequence), window_bp)
    ends = np.minimum(starts + window_bp, len(sequence))
    n = len(starts)
    matrix = tfidf_matrix((sequence[start:end] for start, end in zip(starts, ends)),
                          sample_rate=1 if window_bp < 10_000 else 32)
    mean = np.zeros(n)
    top = np.zeros(n)
    local = np.zeros(n)
    if n > 1 and matrix.nnz:
        transpose = matrix.T.tocsr()
        top_n = max(1, int(np.ceil(0.10 * (n - 1))))
        for left in range(0, n, 256):
            right = min(left + 256, n)
            similarity = (matrix[left:right] @ transpose).toarray()
            rows = np.arange(right - left)
            indices = np.arange(left, right)
            similarity[rows, indices] = 0.0
            mean[left:right] = similarity.sum(axis=1, dtype=np.float64) / (n - 1)
            top[left:right] = np.partition(similarity, n - top_n, axis=1)[:, -top_n:].mean(axis=1)
            neighbors = np.zeros(right - left)
            for shift in (-2, -1, 1, 2):
                valid = (indices + shift >= 0) & (indices + shift < n)
                local[indices[valid]] += similarity[rows[valid], (indices + shift)[valid]]
                neighbors += valid
            local[left:right] /= neighbors
    repeated = np.zeros(n)
    if redundancy:
        for index, (start, end) in enumerate(zip(starts, ends)):
            repeated[index] = _redundancy(sequence[start:end])
    return starts, ends, np.column_stack((mean, top, local, repeated))


def _auto_statistics(redundancy, window_bp, interior=None, *, confirmed=None):
    # On short inputs a quarter of the observed span substitutes for the
    # physical plateau width. Baseline uses all windows, including flanks.
    region = redundancy if interior is None else redundancy[interior]
    width = min(max(1, len(region) // 4), max(1, (_AUTO_PLATEAU_BP + window_bp - 1) // window_bp))
    means = sliding_window_view(region, width).mean(axis=1)
    if confirmed is not None:
        supported = confirmed if interior is None else confirmed[interior]
        means = np.where(sliding_window_view(supported, width).any(axis=1), means, 0.0)
    peak = float(means.max())
    baseline = float(np.quantile(redundancy, 0.20))
    return peak, baseline, peak - baseline


def _auto_mode(peak, baseline, contrast):
    satellite = peak >= _AUTO_MIN_PEAK and baseline < _AUTO_MAX_BASELINE and contrast >= _AUTO_MIN_CONTRAST
    return "satellite" if satellite else "te"


def _satellite_interior(starts, ends, length, guard_bp):
    if length < 2_000_000 or guard_bp == 0:
        return slice(0, len(starts))
    left = int(np.searchsorted(starts, guard_bp, side="left"))
    right = int(np.searchsorted(ends, length - guard_bp, side="right"))
    if right <= left:
        raise ValueError("Telomere guard leaves no complete analysis windows")
    return slice(left, right)


def _compact_satellite_support(redundancy, window_bp, baseline, confirmed):
    width = (_COMPACT_SUPPORT_BP + window_bp - 1) // window_bp
    if baseline > _COMPACT_MAX_BASELINE or len(redundancy) < width:
        return 0
    runs = sliding_window_view(redundancy, width)
    qualifying = (runs.mean(axis=1) >= _COMPACT_MIN_MEAN) & (runs.max(axis=1) >= _COMPACT_MIN_PEAK)
    qualifying &= sliding_window_view(confirmed, width).any(axis=1)
    if not qualifying.any():
        return 0
    best = int(np.argmax(np.where(qualifying, runs.mean(axis=1), -1.0)))
    lo, hi = best, best + width
    while lo > 0 and redundancy[lo - 1] >= _COMPACT_MIN_MEAN:
        lo -= 1
    while hi < len(redundancy) and redundancy[hi] >= _COMPACT_MIN_MEAN:
        hi += 1
    return (hi - lo) * window_bp


def _contrast(features, weights=_COARSE_WEIGHTS, above_median=_COARSE_ABOVE_MEDIAN_WEIGHT):
    # Preserve below-median magnitude while damping tall, narrow repeat spikes.
    # The logarithmic upper tail preserves strict ordering for a single metric.
    scale = np.maximum(np.median(features, axis=0), 1e-10)
    relative = features / scale
    compressed = np.minimum(relative, 1) + above_median * np.log1p(np.maximum(relative - 1, 0))
    return compressed @ weights / sum(weights)


def _high_segment(signal, min_span, flank_guard=1):
    """Exact least-squares interval with a mean above both observed flanks."""
    n = len(signal)
    if n < 2 * flank_guard + min_span:
        return None
    prefix = np.r_[0.0, np.cumsum(signal - signal[0])]
    ends = np.arange(flank_guard + min_span, n - flank_guard + 1)
    right_mean = (prefix[n] - prefix[ends]) / (n - ends)
    optimum, best = -np.inf, None
    for first in range(flank_guard, n - flank_guard - min_span + 1, 128):
        starts = np.arange(first, min(first + 128, n - flank_guard - min_span + 1))
        left_mean = prefix[starts] / starts
        spans = ends[None, :] - starts[:, None]
        core_mean = (prefix[ends] - prefix[starts, None]) / np.maximum(spans, 1)
        valid = (spans >= min_span) & (core_mean > left_mean[:, None]) & (core_mean > right_mean)
        # Total sum of squares is constant across all boundaries.
        score = starts[:, None] * left_mean[:, None] ** 2 + spans * core_mean ** 2 + (n - ends) * right_mean ** 2
        score[~valid] = -np.inf
        row, col = np.unravel_index(score.argmax(), score.shape)
        if score[row, col] > optimum:
            optimum = score[row, col]
            best = int(starts[row]), int(ends[col])
    return best


def _step(signal, *, rising, min_side=2):
    """Exact two-segment least-squares switch with the expected direction."""
    n = len(signal)
    if n < 2 * min_side:
        return None
    split = np.arange(min_side, n - min_side + 1)
    prefix = np.r_[0.0, np.cumsum(signal - signal[0])]
    left_mean = prefix[split] / split
    right_mean = (prefix[-1] - prefix[split]) / (n - split)
    valid = (right_mean > left_mean) if rising else (right_mean < left_mean)
    if not valid.any():
        return None
    score = split * left_mean ** 2 + (n - split) * right_mean ** 2
    return int(split[np.argmax(np.where(valid, score, -np.inf))])


def _minimum_span(n, window_bp, minimum_bp):
    # Adapt the physical minimum only for short user inputs. Retain at least
    # one full coarse window between each flank's inner wall and its endpoint.
    adaptive_bp = min(_MAX_ADAPTIVE_MIN_BP, _MIN_INPUT_FRACTION * n * window_bp)
    minimum = int(np.ceil(max(minimum_bp, adaptive_bp) / window_bp))
    return min(max(1, minimum), max(1, n // 10))


def _guard(n, window_bp):
    return min(max(1, (100_000 + window_bp - 1) // window_bp), max(1, n // 20))


def _fit_interval(signal, window_bp, minimum_bp):
    n = len(signal)
    return _fit_enriched_interval(signal, _minimum_span(n, window_bp, minimum_bp), _guard(n, window_bp))


def _fit_enriched_interval(signal, minimum, guard):
    n = len(signal)
    result = _high_segment(signal, minimum, guard)
    if result is not None:
        return result
    # When one flank is unobserved, report the best observable two-segment
    # step with an edge-touching interval. A flat signal returns an edge hit.
    split = np.arange(guard, n - guard + 1)
    if len(split):
        prefix = np.r_[0.0, np.cumsum(signal - signal[0])]
        left = prefix[split] / split
        right = (prefix[n] - prefix[split]) / (n - split)
        valid = ((left > right) & (split >= minimum)) | ((left < right) & (n - split >= minimum))
        if valid.any():
            scores = split * left ** 2 + (n - split) * right ** 2
            i = np.argmax(np.where(valid, scores, -np.inf))
            return (0, int(split[i])) if left[i] > right[i] else (int(split[i]), n)
    return 0, n


def _fine_edge(sequence, start, end, fine_window_bp, *, left, radius_bp, radius_fraction):
    width = end - start
    edge = start if left else end
    radius = max(4 * fine_window_bp, min(radius_bp, int(radius_fraction * width)))
    lower = max(0, edge - radius)
    upper = min(len(sequence), edge + radius)
    if upper - lower < 4 * fine_window_bp or not lower < edge < upper:
        return edge
    interior_margin = min(radius, width // 3)
    if left:
        core = start + interior_margin, min(start + interior_margin + radius_bp, end - interior_margin // 2)
        flank = max(0, lower - radius_bp), lower
    else:
        core = max(end - interior_margin - radius_bp, start + interior_margin // 2), end - interior_margin
        flank = upper, min(len(sequence), upper + radius_bp)
    if min(core[1] - core[0], flank[1] - flank[0]) < 2 * fine_window_bp:
        return edge

    def tiles(span, stride):
        return [sequence[p:min(p + stride, span[1])] for p in range(*span, stride)]

    references = max(50_000, fine_window_bp)
    core_tiles = tiles(core, references)
    flank_tiles = tiles(flank, references)
    edges = tiles((lower, upper), fine_window_bp)
    matrix = tfidf_matrix((*core_tiles, *flank_tiles, *edges), sample_rate=16)
    first, last = len(core_tiles), len(core_tiles) + len(flank_tiles)
    profiles = [np.asarray(m.mean(axis=0)).ravel() for m in (matrix[:first], matrix[first:last])]
    norms = list(map(np.linalg.norm, profiles))
    if min(norms) == 0:
        return edge
    core_profile, flank_profile = (profile / norm for profile, norm in zip(profiles, norms))
    split = _step(matrix[last:] @ (core_profile - flank_profile), rising=left)
    return lower + split * fine_window_bp if split is not None else edge


def _smooth(signal, width):
    return uniform_filter1d(signal, size=width, mode="constant") / uniform_filter1d(
        np.ones(len(signal)), size=width, mode="constant"
    )


def _satellite_score(redundancy, window_bp, min_core_bp, interior, *, compact):
    local = redundancy[interior]
    n = len(local)
    smooth_bp = _COMPACT_SUPPORT_BP if compact else _SATELLITE_SMOOTH_BP
    width = min(max(1, n // 20) | 1, max(1, int(round(smooth_bp / window_bp)) | 1))
    smoothed = _smooth(local, width)
    # A physical minimum is enforced where enough windows are available.
    minimum = min(max(1, (min_core_bp + window_bp - 1) // window_bp), max(1, n // 4))
    lo, hi = _fit_enriched_interval(smoothed, minimum, 1)
    active = np.zeros(len(redundancy))
    active[interior] = smoothed
    return active, lo + interior.start, hi + interior.start


def _satellite_fine_edge(sequence, start, end, coarse_window_bp, fine_window_bp, *, left, guard_bp=0):
    edge = start if left else end
    radius = max(2 * fine_window_bp, min(coarse_window_bp * 2, (end - start) // 4))
    lower = max(guard_bp, edge - radius)
    upper = min(len(sequence) - guard_bp, edge + radius)
    if lower >= edge or upper <= edge:
        return edge
    starts = range(lower, upper, fine_window_bp)
    scores = np.array([_redundancy(sequence[p:min(p + fine_window_bp, upper)]) for p in starts])
    split = _step(scores, rising=left)
    return starts[split] if split is not None else edge


def _legacy_score(features, window_bp, smooth_bp, threshold_frac):
    n = len(features)
    scores = sum((rankdata(metric) - 1) / max(1, n - 1) for metric in features[:, :3].T) / 3
    width = min(n, max(1, round(smooth_bp / window_bp)))
    if width % 2 == 0:
        width = max(1, width - 1)
    smoothed = _smooth(scores, width)
    peak_index = int(np.argmax(smoothed))
    median = float(np.median(smoothed))
    peak = float(smoothed[peak_index])
    threshold = median + threshold_frac * (peak - median)
    lo = hi = peak_index
    while lo > 0 and smoothed[lo - 1] >= threshold:
        lo -= 1
    while hi + 1 < n and smoothed[hi + 1] >= threshold:
        hi += 1
    return scores, smoothed, lo, hi + 1, peak_index, median, threshold


def _segment_levels(signal, lo, hi):
    fitted = np.empty_like(signal)
    for left, right in ((0, lo), (lo, hi), (hi, len(signal))):
        if right > left:
            fitted[left:right] = signal[left:right].mean()
    return fitted


def _refine_candidate(sequence, *, window_bp=50_000, smooth_bp=1_000_000, threshold_frac=0.5,
                    method="changepoint", refine_mode="auto", fine_window_bp=None, min_core_bp=None,
                    telomere_guard_bp=_TELOMERE_GUARD_BP, min_period=80, max_period=2000):
    """Return candidate-relative [start, end) and profiles on the requested tile grid."""
    if not sequence or window_bp < 1 or smooth_bp < 1 or not 0 < threshold_frac <= 1:
        raise ValueError("Refine requires sequence, positive window and smoothing widths and 0 < fraction <= 1")
    if method not in {"changepoint", "threshold"} or refine_mode not in {"auto", "te", "satellite"}:
        raise ValueError("Invalid refinement method or mode")
    if ((fine_window_bp is not None and fine_window_bp < 0)
            or (min_core_bp is not None and min_core_bp < 1) or telomere_guard_bp < 0):
        raise ValueError("Invalid fine window, minimum core length or telomere guard")

    length = len(sequence)
    starts, ends, features = _window_features(sequence, window_bp, redundancy=True)
    redundancy = features[:, 3]
    contrast = _contrast(features)
    guard_bp = telomere_guard_bp if length >= 2_000_000 and method == "changepoint" else 0
    interior = _satellite_interior(starts, ends, length, guard_bp)
    peak_redundancy, baseline_redundancy, redundancy_contrast = _auto_statistics(redundancy, window_bp, interior)
    # A low lower-tail baseline alone also occurs in TE-rich candidates.
    # Require low redundancy across at least 70% of windows for the compact rule.
    compact_background = float(np.quantile(redundancy[interior], 0.70))
    selected = "te" if refine_mode == "auto" else refine_mode
    sat_score, compact_bp, compact = redundancy, 0, False
    confirmed = None
    if method == "changepoint" and refine_mode != "te":
        eligible = np.zeros(len(starts), dtype=bool)
        eligible[interior] = True
        sat_score, confirmed = _screen_satellite_windows(
            sequence, starts, ends, redundancy, eligible, min_period, max_period,
        )
        peak, _, _ = _auto_statistics(sat_score, window_bp, interior, confirmed=confirmed)
        initial = _auto_mode(peak, baseline_redundancy, peak - baseline_redundancy)
        compact_bp = _compact_satellite_support(
            sat_score[interior], window_bp, compact_background, confirmed[interior],
        )
        compact = initial == "te" and 0 < compact_bp < _COMPACT_MAX_BP
        if refine_mode == "auto" and (initial == "satellite" or compact_bp):
            selected = "satellite"
    minimum_core = min_core_bp if min_core_bp is not None else (_COMPACT_MIN_BP if selected == "satellite" else 500_000)
    raw_rank, rank, legacy_lo, legacy_hi, legacy_peak, rank_baseline, legacy_threshold = _legacy_score(
        features, window_bp, smooth_bp, threshold_frac)
    scan_bp, scan_starts, scan_ends = window_bp, starts, ends
    threshold = None
    if method == "threshold":
        selected = "te"
        score, active, scan_signal = raw_rank, rank, rank
        lo, hi, peak_index = legacy_lo, legacy_hi, legacy_peak
        baseline, threshold = rank_baseline, legacy_threshold
    elif selected == "satellite":
        score = sat_score
        active, lo, hi = _satellite_score(sat_score, window_bp, minimum_core, interior, compact=compact)
        scan_signal = active
        peak_index = lo + int(np.argmax(scan_signal[lo:hi]))
        baseline = float(np.median(scan_signal))
    else:
        score = active = scan_signal = contrast
        scan_bp *= max(1, (len(starts) + _MAX_COARSE_WINDOWS - 1) // _MAX_COARSE_WINDOWS)
        if scan_bp > window_bp:
            scan_starts, scan_ends, coarse_features = _window_features(sequence, scan_bp, redundancy=True)
            scan_signal = _contrast(coarse_features)
        lo, hi = _fit_interval(scan_signal, scan_bp, minimum_core)
        peak_index = lo + int(np.argmax(scan_signal[lo:hi]))
        baseline = float(np.median(scan_signal))
    coarse_start, coarse_end = int(scan_starts[lo]), int(scan_ends[hi - 1])

    if scan_bp > window_bp:
        # A very long TE candidate uses the v0.2 bounded coarse-to-local
        # optimization. Its exported profiles retain the requested grid.
        pad = max(scan_bp * 3, (coarse_end - coarse_start) // 5)
        left, right = max(0, coarse_start - pad), min(length, coarse_end + pad)
        local_bp = window_bp * max(1, (right - left + window_bp * _MAX_COARSE_WINDOWS - 1)
                                   // (window_bp * _MAX_COARSE_WINDOWS))
        local_starts, local_ends, local_features = _window_features(sequence[left:right], local_bp, redundancy=True)
        a, b = _fit_interval(_contrast(local_features), local_bp, minimum_core)
        crop_start = left + int(local_starts[a]) if a or left == 0 else coarse_start
        crop_end = left + int(local_ends[b - 1]) if b < len(local_ends) or right == length else coarse_end
        if crop_start < crop_end:
            coarse_start, coarse_end = crop_start, crop_end

    start, end = coarse_start, coarse_end
    if fine_window_bp is None:
        fine_window_bp = 5_000 if selected == "satellite" and end - start < _COMPACT_MAX_BP else 10_000
    if method == "changepoint" and 0 < fine_window_bp < window_bp:
        if selected == "satellite":
            start = _satellite_fine_edge(sequence, coarse_start, coarse_end, window_bp, fine_window_bp,
                                         left=True, guard_bp=guard_bp)
            end = _satellite_fine_edge(sequence, coarse_start, coarse_end, window_bp, fine_window_bp,
                                       left=False, guard_bp=guard_bp)
            if coarse_end - coarse_start >= _COMPACT_MAX_BP:
                if abs(start - coarse_start) > window_bp / 2:
                    start = coarse_start
                if abs(end - coarse_end) > window_bp / 2:
                    end = coarse_end
            if end - start < min(minimum_core, coarse_end - coarse_start):
                start, end = coarse_start, coarse_end
        else:
            start = _fine_edge(sequence, coarse_start, coarse_end, fine_window_bp, left=True,
                               radius_bp=_FINE_RADIUS_BP, radius_fraction=_FINE_RADIUS_FRACTION)
            end = _fine_edge(sequence, coarse_start, coarse_end, fine_window_bp, left=False,
                             radius_bp=_FINE_RADIUS_BP, radius_fraction=_FINE_RADIUS_FRACTION)
        if end <= start:
            start, end = coarse_start, coarse_end

    core_mean = float(scan_signal[lo:hi].mean())
    flank_means = [float(group.mean()) for group in (scan_signal[:lo], scan_signal[hi:]) if len(group)]
    step_contrast = core_mean - max(flank_means, default=core_mean)
    fitted_scan = _segment_levels(scan_signal, lo, hi)
    peak = float(scan_signal[peak_index])
    if method == "threshold":
        snr = (peak - baseline) / max(1e-12, float(np.std(scan_signal)))
        edge = lo == 0 or hi == len(starts)
    else:
        snr = step_contrast / max(1e-12, float(np.std(scan_signal - fitted_scan)))
        edge_guard = guard_bp + scan_bp if selected == "satellite" else scan_bp * _guard(len(scan_starts), scan_bp)
        edge = min(start, coarse_start, length - end, length - coarse_end) <= edge_guard
    if scan_bp == window_bp:
        fitted = fitted_scan
    else:
        native_lo, native_hi = np.searchsorted(starts + (ends - starts) // 2, (coarse_start, coarse_end))
        fitted = _segment_levels(active, native_lo, native_hi)

    qc = "edge_truncated" if edge else "ok"
    if step_contrast == 0 and np.ptp(scan_signal) == 0 and not (confirmed is not None and confirmed.any()):
        # A homogeneous array can have no changepoint yet retain a real period.
        if not redundancy.any() or not any(
            _monomer_periodicity_check(sequence[a:a + 50_000], min_period, max_period) is True
            for a in range(0, length, 50_000)
        ):
            qc = "no_signal"
    if (qc == "ok" and method == "changepoint" and selected == "te"
            and length >= 500_000 and window_bp >= 20_000
            and ((snr < 0.75 and step_contrast < 0.10)
                 or (snr < 0.50 and (end - start) / length >= 0.25))):
        qc = "low_confidence"

    return {
        "qc_status": qc,
        "start0": start, "end0": end, "coarse_start0": coarse_start, "coarse_end0": coarse_end,
        "peak_start0": int(scan_starts[peak_index]), "peak": peak, "baseline": baseline, "threshold": threshold,
        "snr": snr, "step_contrast": step_contrast, "edge_hit": int(edge), "method": method,
        "platform_fraction": (end - start) / length, "coarse_window_bp": scan_bp,
        "refine_mode": refine_mode, "selected_mode": selected, "peak_redundancy": peak_redundancy,
        "baseline_redundancy": baseline_redundancy, "redundancy_contrast": redundancy_contrast,
        "compact_support_bp": compact_bp, "compact_background": compact_background, "telomere_guard_bp": guard_bp,
        "starts": starts, "ends": ends, "score": score, "smoothed_score": active,
        "row_mean": features[:, 0], "top_mean": features[:, 1], "local_mean": features[:, 2],
        "redundancy": redundancy, "segment_mean": fitted, "redundancy_score": redundancy,
        "contrast_score": contrast, "rank_score": rank, "active_score": active,
    }


def _locator_redundancy(sequence, starts, ends, verify, min_period, max_period):
    """Measure redundancy on the 20 kb scale used to distinguish tandem arrays."""
    redundancy = np.zeros(len(starts))
    filtered = np.zeros(len(starts))
    confirmed = np.zeros(len(starts), dtype=bool)
    short_dominated = np.zeros(len(starts), dtype=bool)
    valid_fraction = np.zeros(len(starts))
    for i, (start, end) in enumerate(zip(starts, ends)):
        width = min(20_000, end - start)
        # Three distributed observations keep a coarse tile from being scored
        # by a single repeat insertion or assembly gap.
        anchors = sorted({(start + (end - start - width) * j // 4) for j in (0, 2, 4)})
        values, masked, valid = [], [], []
        for anchor in anchors:
            probe = sequence[anchor:anchor + width]
            words = canonical_kmers(probe, 15)
            observed = words[words >= 0]
            if len(observed):
                value = 1 - len(np.unique(observed)) / len(observed)
                values.append(value)
                status = None
                if verify[i] and value >= _COMPACT_MIN_MEAN and len(observed) >= 0.5 * len(words):
                    status = _monomer_periodicity_check(probe, min_period, max_period)
                confirmed[i] |= status is True
                masked.append(0.0 if status is False else value)
            valid.append(len(observed) / max(1, len(words)))
        redundancy[i] = np.median(values) if values else 0
        filtered[i] = np.median(masked) if masked else 0
        short_dominated[i] = sum(original > screened for original, screened in zip(values, masked)) > len(values) / 2
        valid_fraction[i] = np.mean(valid)
    return redundancy, valid_fraction, filtered, confirmed, short_dominated


def _local_specificity(sequence, starts, ends, eligible, local_bp, distant_bp):
    matrix = tfidf_matrix((sequence[a:b] for a, b in zip(starts, ends)), sample_rate=64)
    centers = starts + (ends - starts) // 2
    transpose = matrix.T.tocsr()
    local, distant = np.zeros(len(starts)), np.zeros(len(starts))
    for left in range(0, len(starts), 128):
        right = min(left + 128, len(starts))
        similarity = (matrix[left:right] @ transpose).toarray()
        spacing = np.abs(centers[left:right, None] - centers)
        nearby = (0 < spacing) & (spacing <= local_bp) & eligible
        far = (spacing > distant_bp) & eligible
        for mask, field in ((nearby, local), (far, distant)):
            field[left:right] = np.sum(similarity * mask, axis=1) / np.maximum(1, mask.sum(axis=1))
    return local, distant


def _native_compact_satellite(sequence, starts, ends, confirmed, guard, min_period, max_period):
    """Check 20 kb tiles near positive coarse probes, including adjacent coarse tiles."""
    length = len(sequence)
    width = min(20_000, int(ends[0]))
    fine_starts = np.arange(0, length, width)
    fine_ends = np.minimum(fine_starts + width, length)
    near = confirmed.copy()
    near[1:] |= confirmed[:-1]
    near[:-1] |= confirmed[1:]
    sampled = near[np.searchsorted(starts, fine_starts + (fine_ends - fine_starts) // 2, side="right") - 1]
    sampled &= (fine_starts >= guard) & (fine_ends <= length - guard)
    scores = np.zeros(len(fine_starts))
    raw, valid, filtered, supported, _ = _locator_redundancy(
        sequence, fine_starts[sampled], fine_ends[sampled], np.ones(sampled.sum(), dtype=bool),
        min_period, max_period,
    )
    scores[sampled] = filtered
    redundancy = np.full(len(fine_starts), np.nan)
    redundancy[sampled] = raw
    eligible = sampled.copy()
    eligible[sampled] = valid >= 0.50
    confirmed = np.zeros_like(eligible)
    confirmed[sampled] = supported
    # Physical support prevents single, highly repetitive tiles from redirecting
    # a large TE-rich chromosome, even when the origin of the short array is real.
    support_bp = max(_COMPACT_SUPPORT_BP, length // 200)
    span = (support_bp + width - 1) // width
    if span > len(scores):
        return None
    means = sliding_window_view(scores, span).mean(axis=1)
    maxima = sliding_window_view(scores, span).max(axis=1)
    qualifying = sliding_window_view(eligible, span).all(axis=1)
    qualifying &= sliding_window_view(confirmed, span).any(axis=1)
    qualifying &= (means >= _COMPACT_MIN_MEAN) & (maxima >= _COMPACT_MIN_PEAK)
    if not qualifying.any():
        return None
    first = int(np.argmax(np.where(qualifying, means, -np.inf)))
    peak_mask = np.zeros_like(eligible)
    peak_mask[first:first + span] = True
    return fine_starts, fine_ends, width, redundancy, scores, eligible, confirmed, peak_mask


def _ranked_coarse_candidates(starts, ends, score, eligible, peak_mask, alternative_mask, limit, top):
    """Preserve the primary call and suppress its threshold run before finding another peak."""
    background = float(np.median(score[eligible]))
    remaining = eligible.copy()
    candidates = []
    for rank in range(1, top + 1):
        possible = remaining & (peak_mask if rank == 1 else (alternative_mask & (score > background)))
        if not possible.any():
            break
        peak = int(np.argmax(np.where(possible, score, -np.inf)))
        cutoff = background + 0.35 * (score[peak] - background)
        inside = remaining & (score >= cutoff)
        lo, hi = peak, peak + 1
        while lo > 0 and inside[lo - 1]:
            lo -= 1
        while hi < len(score) and inside[hi]:
            hi += 1
        remaining[lo:hi] = False
        lo, hi = max(lo, peak - limit // 2), min(hi, peak + limit // 2 + 1)
        candidates.append((int(starts[lo]), int(ends[hi - 1]), int((starts[peak] + ends[peak]) // 2),
                           float(score[peak])))
    return candidates


def _te_profile(sequence, starts, ends, width, eligible):
    length = len(sequence)
    local_bp = min(5_000_000, max(4 * width, length // 75))
    distant_bp = min(30_000_000, max(2 * local_bp, length // 8))
    local, distant = _local_specificity(sequence, starts, ends, eligible, local_bp, distant_bp)
    smooth = max(1, round(local_bp / width)) | 1
    score = _smooth((local - distant) * eligible, smooth) / np.maximum(
        _smooth(eligible.astype(float), smooth), 1e-12,
    )
    return score, local, distant


def _strong_te_peak(score, eligible):
    # Only a positive outlier in local-minus-distant similarity warrants
    # a diagnostic. This never changes the primary locator or refinement.
    q1, q3 = np.quantile(score[eligible], [0.25, 0.75])
    return score > max(0.05, q3 + 1.5 * (q3 - q1))


def _native_locator(sequence, refine_mode, top_candidates, min_period, max_period):
    length = len(sequence)
    width = min(_LOCATOR_WINDOW_BP, max(1000, length // 80))
    starts = np.arange(0, length, width)
    ends = np.minimum(starts + width, length)
    sat_guard = min(500_000, length // 50)
    sat_eligible = (starts >= sat_guard) & (ends <= length - sat_guard)
    red, valid, filtered, confirmed, short_dominated = _locator_redundancy(
        sequence, starts, ends, sat_eligible & (refine_mode != "te"), min_period, max_period,
    )
    sat_eligible &= valid >= 0.50
    confirmed &= sat_eligible
    interior = red[sat_eligible]
    # A short satellite island can occur on a TE-rich chromosome arm. On
    # whole inputs the plateau must also occupy at least 0.5% of the record.
    support_bp = max(min(_AUTO_PLATEAU_BP, length // 10), length // 200)
    plateau_width = max(1, (support_bp + width - 1) // width)
    guard = min(5_000_000, length // 40)
    te_eligible = (starts >= guard) & (ends <= length - guard) & (valid >= 0.50) & ~short_dominated
    coarse = starts, ends, width, te_eligible & ~confirmed
    use_sat = False
    sat_peak_eligible = sat_eligible
    if confirmed.any() and len(interior) >= plateau_width:
        means = sliding_window_view(filtered, plateau_width).mean(axis=1)
        contiguous = sliding_window_view(sat_eligible, plateau_width).all(axis=1)
        contiguous &= sliding_window_view(confirmed, plateau_width).any(axis=1)
        start = int(np.argmax(np.where(contiguous, means, -np.inf)))
        peak = float(means[start]) if contiguous[start] else 0.0
        baseline = float(np.quantile(interior, 0.20))
        use_sat = _auto_mode(peak, baseline, peak - baseline) == "satellite"
        if use_sat:
            sat_peak_eligible = np.zeros_like(sat_eligible)
            sat_peak_eligible[start:start + plateau_width] = True
    # A fine-grid search recovers arrays smaller than two coarse tiles. Long
    # arrays are already resolved by the coarse scan, so keep its plateau rule.
    if (not use_sat and length // 200 < 2 * width and confirmed.any()
            and np.quantile(interior, 0.70) <= _COMPACT_MAX_BASELINE):
        compact = _native_compact_satellite(sequence, starts, ends, confirmed, sat_guard, min_period, max_period)
        if compact is not None:
            starts, ends, width, red, filtered, sat_eligible, confirmed, sat_peak_eligible = compact
            use_sat = True
    local = distant = None
    if refine_mode == "satellite" or (refine_mode == "auto" and use_sat):
        mode, score, eligible = "satellite", filtered, sat_eligible
    else:
        mode, eligible = "te", te_eligible
        score, local, distant = _te_profile(sequence, starts, ends, width, eligible)
    # Very short explicit native inputs may not fit integer coarse end guards.
    if not eligible.any():
        eligible = valid >= 0.50
    if not eligible.any():
        # Leave the full interval to refinement for an explicit no-signal QC call.
        return [], width, mode, None, None

    peak_mask = sat_peak_eligible if mode == "satellite" and use_sat else eligible
    if mode == "satellite" and confirmed.any():
        peak_mask = peak_mask & confirmed
    alternatives = confirmed if mode == "satellite" else eligible
    limit = max(1, min(30_000_000, length // 5) // width)
    candidates = _ranked_coarse_candidates(starts, ends, score, eligible, peak_mask, alternatives, limit, top_candidates)
    profile = dict(starts=starts, ends=ends, score=score, redundancy=red, local_similarity=local,
                   distant_similarity=distant, eligible=eligible)
    alternate = None
    if refine_mode == "auto" and mode == "satellite":
        # On the original coarse grid, mask confirmed tandem tracts so that
        # a second satellite island cannot masquerade as TE specificity.
        a, b, step, mask = coarse
        if mask.any():
            te, _, _ = _te_profile(sequence, a, b, step, mask)
            peaks = mask & _strong_te_peak(te, mask)
            alt_limit = max(1, min(30_000_000, length // 5) // step)
            other = _ranked_coarse_candidates(a, b, te, mask, peaks, peaks, alt_limit, 1)
            if other:
                alternate = ("te", other[0])
    elif refine_mode == "auto" and confirmed.any() and np.any(eligible & _strong_te_peak(score, eligible)):
        # An arm array may be too short to select the SAT branch on a long
        # chromosome. Report its confirmed peak without relaxing that rule.
        background = np.quantile(interior, 0.20)
        peaks = confirmed & (filtered >= _AUTO_MIN_PEAK) & (filtered - background >= _AUTO_MIN_CONTRAST)
        other = _ranked_coarse_candidates(starts, ends, filtered, sat_eligible, peaks, peaks, limit, 1)
        if other:
            alternate = ("satellite", other[0])
    if alternate:
        a, b = alternate[1][:2]
        if candidates[0][0] < b and a < candidates[0][1]:
            alternate = None
        else:
            rest = [c for c in candidates[1:] if c[1] <= a or c[0] >= b]
            candidates = [candidates[0], alternate[1], *rest][:top_candidates]
    return candidates, width, mode, profile, alternate


def refine_sequence(sequence, *, window_bp=None, smooth_bp=1_000_000, threshold_frac=0.5,
                    method="changepoint", refine_mode="auto", fine_window_bp=None, min_core_bp=None,
                    telomere_guard_bp=_TELOMERE_GUARD_BP, coarse_locator="auto",
                    coarse_trigger_bp=_COARSE_TRIGGER_BP, coarse_flank_bp=None,
                    coarse_interval=None, top_candidates=_TOP_CANDIDATES, min_period=80, max_period=2000):
    """Locate a whole input or refine a supplied candidate, in input-relative coordinates."""
    if coarse_locator not in {"auto", "native", "none", "bed"}:
        raise ValueError(f"Invalid coarse locator: {coarse_locator}")
    if refine_mode not in {"auto", "te", "satellite"}:
        raise ValueError(f"Invalid refinement mode: {refine_mode}")
    if not sequence or coarse_trigger_bp < 1 or (coarse_flank_bp is not None and coarse_flank_bp < 0):
        raise ValueError("Refine requires sequence, a positive coarse trigger and nonnegative flank")
    if not 80 <= min_period <= max_period <= 2000:
        raise ValueError("SAT periods must satisfy 80 <= min-period <= max-period <= 2000")
    if top_candidates < 1:
        raise ValueError("Top candidates must be positive")
    if coarse_interval is not None and coarse_locator in {"auto", "bed"}:
        coarse_locator = "bed"
    elif coarse_locator == "bed" or coarse_interval is not None:
        raise ValueError("Supply a coarse interval only with the auto or bed locator")
    elif coarse_locator == "auto":
        coarse_locator = "native" if len(sequence) > coarse_trigger_bp else "none"

    started = perf_counter()
    mode, profile, locator_width, peak = refine_mode, None, None, None
    candidates, alternate = [], None
    if coarse_locator == "native":
        candidates, locator_width, mode, profile, alternate = _native_locator(
            sequence, refine_mode, top_candidates, min_period, max_period,
        )
        if candidates:
            coarse_start, coarse_end, peak, _ = candidates[0]
        else:
            coarse_start, coarse_end = 0, len(sequence)
    elif coarse_locator == "bed":
        coarse_start, coarse_end = coarse_interval
        if not 0 <= coarse_start < coarse_end <= len(sequence):
            raise ValueError("Coarse BED interval is outside the input sequence")
        peak = (coarse_start + coarse_end) // 2
    if coarse_locator == "none":
        left, right = 0, len(sequence)
    else:
        if coarse_flank_bp is None:
            coarse_flank_bp = _NATIVE_TE_FLANK_BP if coarse_locator == "native" and mode == "te" else _COARSE_FLANK_BP
        left, right = max(0, coarse_start - coarse_flank_bp), min(len(sequence), coarse_end + coarse_flank_bp)
    located = perf_counter()
    if window_bp is None:
        window_bp = 20_000 if coarse_locator == "native" and mode == "satellite" else 50_000
    result = _refine_candidate(sequence[left:right], window_bp=window_bp, smooth_bp=smooth_bp,
                               threshold_frac=threshold_frac, method=method, refine_mode=mode,
                               fine_window_bp=fine_window_bp, min_core_bp=min_core_bp,
                               telomere_guard_bp=telomere_guard_bp, min_period=min_period, max_period=max_period)
    if left:
        for field in ("start0", "end0", "peak_start0", "starts", "ends", "coarse_start0", "coarse_end0"):
            result[field] += left
    result["stage2_coarse_start0"], result["stage2_coarse_end0"] = result["coarse_start0"], result["coarse_end0"]
    if coarse_locator != "none":
        result["coarse_start0"], result["coarse_end0"] = coarse_start, coarse_end
        result["platform_fraction"] = (result["end0"] - result["start0"]) / len(sequence)
    result.update(coarse_locator=coarse_locator, coarse_peak0=peak, candidate_start0=left,
                  candidate_end0=right, locator_window_bp=locator_width, coarse_profile=profile, refine_mode=refine_mode,
                  coarse_candidates=candidates, branch_conflict=int(alternate is not None),
                  alt_branch=alternate[0] if alternate else "",
                  alt_start0=alternate[1][0] if alternate else None,
                  alt_end0=alternate[1][1] if alternate else None,
                  locator_seconds=located - started if coarse_locator != "none" else 0,
                  refine_seconds=perf_counter() - located)
    result["runtime_sec"] = result["locator_seconds"] + result["refine_seconds"]
    return result


def _coarse_intervals(sources, path):
    names = {}
    for source in sources:
        for label in {source.key, source.chrom, source.record}:
            if label:
                names.setdefault(label, []).append(source.key)
    intervals = {}
    for name, start, end, label, extra in read_bed(path, with_extra=True):
        # The sixth field in CentAtom's candidate BED is a rank. Ordinary
        # BED6 files put strand here and continue to supply one row per source.
        if len(extra) >= 2 and extra[1].isdigit() and int(extra[1]) > 1:
            continue
        matches = names.get(label) if label in names and "/" in label else names.get(name)
        if not matches or len(matches) != 1:
            raise ValueError(f"{path}: ambiguous or unknown coarse BED sequence {name!r}; use sample/chrom")
        key, = matches
        if key in intervals:
            raise ValueError(f"{path}: supply one coarse interval for {key}")
        intervals[key] = start, end
    missing = {source.key for source in sources} - intervals.keys()
    if missing:
        raise ValueError(f"{path}: missing coarse BED intervals for {', '.join(sorted(missing))}")
    return intervals


def _refined_records(sources, threads, settings, intervals, sequence_cache, portraits, progress_callback=None):
    def refine(pair):
        source, sequence = pair
        interval = intervals.get(source.key)
        relative = tuple(u - source.start0 for u in interval) if interval is not None else None
        result = refine_sequence(sequence, coarse_interval=relative, **settings)
        if sequence_cache is not None:
            key = source.sample, source.chrom
            a, b = result["start0"], result["end0"]
            if key in portraits:
                a, b = portrait_window(0, len(sequence), a, b)
            sequence_cache[key] = source.start0 + a, sequence[a:b]
        return source, result

    total = len(sources)
    if threads > 1:
        # Manifests can omit end0. Use the plain FASTA index, or stream an
        # unknown-length gzip record alone rather than pre-reading it for sizing.
        largest = 1
        for src in sources:
            if src.end0 is None:
                if src.path.suffix == ".gz":
                    threads = 1
                    break
                src = _indexed_source(src, _fasta_index(src.path))
            largest = max(largest, src.end0 - src.start0)
        threads = max(1, min(threads, _RAW_SEQUENCE_BUDGET // largest))

    records = load_sequences(sources)
    if threads == 1:
        for done, result in enumerate(map(refine, records), 1):
            if progress_callback:
                progress_callback(done, total)
            yield result
        return

    # Only the executor owns raw input pairs. Keep completed results (not
    # sequences) until earlier loci are ready to write in input order.
    pending, ready = {}, {}
    submitted = written = 0
    with ThreadPoolExecutor(max_workers=threads) as executor:
        while written < total:
            while submitted < total and len(pending) < threads:
                pending[executor.submit(refine, next(records))] = submitted
                submitted += 1
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in finished:
                ready[pending.pop(future)] = future.result()
                if progress_callback:
                    progress_callback(submitted - len(pending), total)
            while written in ready:
                yield ready.pop(written)
                written += 1


def refine_sources(sources, outdir, *, window_bp=None, smooth_bp=1_000_000, threshold_frac=0.5,
                   method="changepoint", refine_mode="auto", fine_window_bp=None, min_core_bp=None,
                   telomere_guard_bp=_TELOMERE_GUARD_BP, threads=1, coarse_locator="auto",
                   coarse_trigger_bp=_COARSE_TRIGGER_BP, coarse_flank_bp=None, coarse_bed=None,
                   top_candidates=_TOP_CANDIDATES, min_period=80, max_period=2000,
                   sequence_cache=None, portrait_loci=None, progress_callback=None):
    if threads < 1:
        raise ValueError("Refinement requires at least 1 worker")
    worker_threads = min(threads, 8)
    if (coarse_locator == "bed" and not coarse_bed) or (coarse_bed and coarse_locator not in {"auto", "bed"}):
        raise ValueError("Supply --coarse-bed with the auto or bed locator")
    sources = list(sources)
    intervals = _coarse_intervals(sources, coarse_bed) if coarse_bed else {}
    if sequence_cache is not None and portrait_loci is None:
        portrait_loci = set(portrait_keys((s.sample, s.chrom) for s in sources))
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows, refined = [], []
    fields = ["sample", "chrom", "fasta_path", "record", "start0", "end0", "refined_start0",
              "refined_end0", "peak_start0", "peak", "baseline", "threshold", "snr", "platform_fraction",
              "coarse_start0", "coarse_end0", "step_contrast", "edge_hit", "method", "coarse_window_bp",
              "refine_mode", "selected_mode", "peak_redundancy", "baseline_redundancy", "redundancy_contrast",
              "compact_support_bp", "compact_background", "telomere_guard_bp", "coarse_locator", "coarse_peak0",
              "candidate_start0", "candidate_end0", "stage2_coarse_start0", "stage2_coarse_end0",
              "locator_window_bp", "locator_seconds", "refine_seconds", "runtime_sec",
              "qc_status", "branch_conflict", "alt_branch", "alt_start0", "alt_end0"]
    coordinates = {"peak_start0", "coarse_start0", "coarse_end0", "coarse_peak0", "candidate_start0",
                   "candidate_end0", "stage2_coarse_start0", "stage2_coarse_end0", "alt_start0", "alt_end0"}
    profile_metrics = ["score", "smoothed_score", "threshold", "row_mean", "top_mean", "local_mean",
                       "redundancy", "segment_mean", "contrast_score", "rank_score", "redundancy_score", "active_score"]
    locator_metrics = ("score", "redundancy", "local_similarity", "distant_similarity", "eligible")
    with (open_text(outdir / "refined_centromeres.bed", "wt") as bed,
          open_text(outdir / "coarse_candidates.bed", "wt") as candidates,
          open_text(outdir / "window_profiles.tsv.gz", "wt") as profiles,
          open_text(outdir / "coarse_window_profiles.tsv.gz", "wt") as coarse_profiles):
        profiles.write("\t".join(["sample", "chrom", "start0", "end0", *profile_metrics]) + "\n")
        coarse_profiles.write("\t".join(["sample", "chrom", "start0", "end0", *locator_metrics]) + "\n")
        settings = dict(window_bp=window_bp, smooth_bp=smooth_bp, threshold_frac=threshold_frac,
                        method=method, refine_mode=refine_mode, fine_window_bp=fine_window_bp,
                        min_core_bp=min_core_bp, telomere_guard_bp=telomere_guard_bp, coarse_locator=coarse_locator,
                        coarse_trigger_bp=coarse_trigger_bp, coarse_flank_bp=coarse_flank_bp,
                        top_candidates=top_candidates, min_period=min_period, max_period=max_period)
        for source, result in _refined_records(sources, worker_threads, settings, intervals, sequence_cache,
                                               portrait_loci, progress_callback):
            offset = source.start0
            start, end = (offset + result[key] for key in ("start0", "end0"))
            refined.append(replace(source, start0=start, end0=end, qc_status=result["qc_status"]))
            rows.append({
                "sample": source.sample, "chrom": source.chrom, "record": source.record,
                "fasta_path": str(source.path), "start0": offset, "end0": source.end0,
                "refined_start0": start, "refined_end0": end,
                **{key: offset + result[key] if key in coordinates and result[key] is not None else result[key]
                   for key in fields[8:]},
            })
            bed.write(f"{source.record}\t{start}\t{end}\t{source.key}\n")
            if result["coarse_locator"] == "native":
                for rank, (a, b, _, score) in enumerate(result["coarse_candidates"], 1):
                    branch = result["alt_branch"] if rank == 2 and result["branch_conflict"] else result["selected_mode"]
                    candidates.write(f"{source.record}\t{offset + a}\t{offset + b}\t{source.key}\t{score:.9g}\t{rank}\t{branch}\n")
            elif result["coarse_locator"] == "bed":
                candidates.write(f"{source.record}\t{offset + result['coarse_start0']}\t"
                                 f"{offset + result['coarse_end0']}\t{source.key}\n")
            if (profile := result["coarse_profile"]) is not None:
                for i, (a, b) in enumerate(zip(profile["starts"], profile["ends"])):
                    metrics = [profile[key][i] if profile[key] is not None else None for key in locator_metrics]
                    coarse_profiles.write(f"{source.sample}\t{source.chrom}\t{offset + a}\t{offset + b}\t"
                                          + "\t".join(f"{value:.9g}" if value is not None else "" for value in metrics) + "\n")
            for i, (left, right) in enumerate(zip(result["starts"], result["ends"])):
                metrics = [result[key] if key == "threshold" else result[key][i] for key in profile_metrics]
                profiles.write(f"{source.sample}\t{source.chrom}\t{offset + left}\t{offset + right}\t"
                               + "\t".join(f"{value:.9g}" if value is not None else "" for value in metrics) + "\n")
    write_tsv(outdir / "refine_summary.tsv", fields, rows)
    return refined
