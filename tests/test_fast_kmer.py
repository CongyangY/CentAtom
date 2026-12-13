import numpy as np
import pytest

from centatom.fast_kmer import _fast_kmer, canonical_kmers, stable_mix, tfidf_matrix


@pytest.mark.parametrize("k", [1, 6, 12, 15, 31])
@pytest.mark.parametrize("step", [1, 3])
def test_c_numpy_and_reverse_complement(k, step):
    if _fast_kmer is None:
        pytest.skip("optional C extension unavailable")
    rng = np.random.default_rng(93)
    sequence = bytes(rng.choice(np.frombuffer(b"ACGTacgtNry", dtype=np.uint8), 1024))
    np.testing.assert_array_equal(canonical_kmers(sequence, k, step=step, backend="c"),
                                  canonical_kmers(sequence, k, step=step, backend="numpy"))
    sequence = b"AGTCCGATTTCGGACTCAGTCGATCAGCGATCCTGANCT"
    rc = sequence.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
    np.testing.assert_array_equal(canonical_kmers(sequence, k), canonical_kmers(rc, k)[::-1])
    assert not len(canonical_kmers(b"", k, step=step))


def test_tfidf_deterministic_sampled():
    sequence = b"AGTCCGATTTCGGACTCAGTCGATCAGCGATCCTGA" * 10
    other = sequence.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
    first = tfidf_matrix([sequence, other, b"N" * 500], sample_rate=8)
    second = tfidf_matrix([sequence, other, b"N" * 500], sample_rate=8)
    np.testing.assert_array_equal(first.toarray(), second.toarray())
    assert first.nnz
    np.testing.assert_allclose(first.toarray()[0], first.toarray()[1])
    assert (stable_mix(np.array([0, 1, 2]), 15) < 2**30).all()


@pytest.mark.parametrize("k", [1, 12, 15, 31])
def test_sampled_and_nearest_lags_exact(k):
    from centatom.fast_kmer import encode_sampled, lag_histogram

    if _fast_kmer is None:
        pytest.skip("optional C extension unavailable")
    rng = np.random.default_rng(101)
    motif = bytes(rng.choice(np.frombuffer(b"ACGTacgt", dtype=np.uint8), 178))
    for sequence in (b"", b"N" * 100, b"A" * 5000, motif * 18 + b"NN" + motif * 12):
        for rate in (1, 8, 32, 64):
            np.testing.assert_array_equal(encode_sampled(sequence, k, rate, backend="c"),
                                          encode_sampled(sequence, k, rate, backend="numpy"))
        for low, high in ((1, 2000), (80, 178), (0, 7)):
            np.testing.assert_array_equal(lag_histogram(sequence, k, low, high, backend="c"),
                                          lag_histogram(sequence, k, low, high, backend="numpy"))
