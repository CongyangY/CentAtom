"""Strand-invariant k-mer codes and sparse, sublinear TF-IDF features."""

import numpy as np

try:
    from scipy.sparse import csr_matrix
except ImportError:
    from ._numerics import csr_matrix

try:
    from . import _fast_kmer
except ImportError:
    _fast_kmer = None

_LOOKUP = np.full(256, 4, dtype=np.uint8)
for _number, _bases in enumerate((b"Aa", b"Cc", b"Gg", b"Tt")):
    _LOOKUP[list(_bases)] = _number


def canonical_kmers(sequence, k, *, step=1, backend="auto"):
    """Return one code per selected start, using -1 for ambiguous windows."""
    if not 1 <= k <= 31 or step < 1:
        raise ValueError("k must be in [1, 31] and step must be positive")
    if backend not in {"auto", "c", "numpy"}:
        raise ValueError(f"Unknown k-mer backend: {backend}")
    sequence = sequence.encode("ascii") if isinstance(sequence, str) else bytes(sequence)
    size = max(0, 1 + (len(sequence) - k) // step)
    result = np.empty(size, dtype=np.int64)
    if backend != "numpy" and _fast_kmer is not None:
        _fast_kmer.encode(sequence, k, step, result)
        return result
    if backend == "c":
        raise RuntimeError("CentAtom's optional C k-mer extension is unavailable")
    if not size:
        return result
    bases = _LOOKUP[np.frombuffer(sequence, dtype=np.uint8)]
    forward = np.zeros(size, dtype=np.int64)
    reverse = np.zeros_like(forward)
    invalid = np.zeros(size, dtype=bool)
    for offset in range(k):
        values = bases[offset:offset + size * step:step]
        invalid |= values == 4
        values = (values & 3).astype(np.int64)
        forward = (forward << 2) | values
        reverse |= (3 - values) << (2 * offset)
    np.minimum(forward, reverse, out=result)
    result[invalid] = -1
    return result


def stable_mix(codes, k):
    """Deterministic 2k-bit mix, equal to mix30 for k=15."""
    words = np.asarray(codes, dtype=np.uint64)
    mask = (1 << (2 * k)) - 1
    half = k
    words = ((words ^ (words >> half)) * np.uint64(0x2C1B3C6D)) & mask
    words = ((words ^ (words >> max(1, half - 3))) * np.uint64(0x297A2D39)) & mask
    return words ^ (words >> half)


def encode_sampled(sequence, k, sample_rate, *, backend="auto"):
    """Return valid canonical words in genomic order after deterministic sampling."""
    if sample_rate < 1 or sample_rate & (sample_rate - 1):
        raise ValueError("sample_rate must be a positive power of two")
    sequence = sequence.encode("ascii") if isinstance(sequence, str) else bytes(sequence)
    if backend in {"auto", "c"} and _fast_kmer is not None:
        return np.frombuffer(_fast_kmer.encode_sampled(sequence, k, sample_rate), dtype=np.int64)
    codes = canonical_kmers(sequence, k, backend=backend)
    codes = codes[codes >= 0]
    if sample_rate > 1:
        codes = codes[(stable_mix(codes, k) & (sample_rate - 1)) == 0]
    return codes


def lag_histogram(sequence, k, min_lag, max_lag, *, backend="auto"):
    """Count consecutive occurrences of each canonical word at their original starts."""
    if not 0 <= min_lag <= max_lag:
        raise ValueError("Invalid lag range")
    sequence = sequence.encode("ascii") if isinstance(sequence, str) else bytes(sequence)
    if backend in {"auto", "c"} and _fast_kmer is not None:
        return np.frombuffer(_fast_kmer.lag_histogram(sequence, k, min_lag, max_lag), dtype=np.int64)
    codes = canonical_kmers(sequence, k, backend=backend)
    valid = np.flatnonzero(codes >= 0)
    order = valid[np.argsort(codes[valid], kind="stable")]
    near = np.diff(order)
    same_word = codes[order[1:]] == codes[order[:-1]]
    return np.bincount(near[same_word & (near >= min_lag) & (near <= max_lag)], minlength=max_lag + 1)


def tfidf_matrix(sequences, k=15, sample_rate=32):
    """Build L2-normalized CSR features. A mask selects one in sample_rate words."""
    keys, counts, offsets = [], [], [0]
    for sequence in sequences:
        codes = encode_sampled(sequence, k, sample_rate)
        words, frequencies = np.unique(codes, return_counts=True)
        keys.append(words)
        counts.append(frequencies)
        offsets.append(offsets[-1] + len(words))
    n_rows = len(keys)
    if not offsets[-1]:
        return csr_matrix((n_rows, 0), dtype=np.float32)
    vocabulary, columns, frequency = np.unique(
        np.concatenate(keys), return_inverse=True, return_counts=True
    )
    values = np.concatenate(counts).astype(np.float32)
    values = (1 + np.log(values)) * (1 + np.log((1 + n_rows) / (1 + frequency[columns])))
    row_ids = np.repeat(np.arange(n_rows), np.diff(offsets))
    norms = np.sqrt(np.bincount(row_ids, weights=values**2, minlength=n_rows))
    values /= norms[row_ids]
    return csr_matrix(
        (values.astype(np.float32), columns.astype(np.int32), offsets),
        shape=(n_rows, len(vocabulary)),
    )
