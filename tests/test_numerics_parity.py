"""Compare the portable engine with the regular Python entry points."""

from dataclasses import astuple
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np
import pytest


@pytest.mark.parametrize("dtype", [np.int32, np.float32, np.float64])
def test_sparse_means_do_not_materialize_input(dtype, monkeypatch):
    from centatom._numerics import csr_matrix

    dense = np.array([[0, 3, 0, 0], [0, 0, 0, 0], [2, 1, 0, 5]], dtype=dtype)
    matrix = csr_matrix(dense)
    monkeypatch.setattr(csr_matrix, "toarray", lambda self: pytest.fail("dense input"))
    for axis in (0, 1, None):
        expected = dense.mean(axis=axis, keepdims=axis is not None)
        actual = matrix.mean(axis=axis)
        assert actual.shape == expected.shape and actual.dtype == expected.dtype
        np.testing.assert_allclose(np.asarray(actual), expected)


def _results():
    from centatom import compare, fast_kmer, library, plot, refine

    if sys.modules.get("scipy") is None:
        for func in (fast_kmer.csr_matrix, refine.rankdata, library.linkage, compare.emd, plot.wilcoxon):
            assert func.__module__ == "centatom._numerics"
    matrix = fast_kmer.csr_matrix(np.array([[2, 0, 4], [0, 0, 0], [1, 7, 0]], dtype=np.float32))
    rng = np.random.default_rng(13)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    seq = bytes(rng.choice(bases, 1_020_000)) + bytes(rng.choice(bases, 20_000)) * 39
    seq += bytes(rng.choice(bases, 1_000_000))
    with patch.object(refine, "_step", wraps=refine._step) as split:
        te = refine.refine_sequence(seq, refine_mode="te", fine_window_bp=10_000)
        assert [call.kwargs["rising"] for call in split.call_args_list] == [True, False]
    distances = np.array([[0, .8, .7], [.8, 0, .1], [.7, .1, 0]])
    source = compare.StateMass(np.array([.3, .7]), np.array([0., .04]), np.ones(2))
    target = compare.StateMass(np.array([.4, .6]), np.array([0., .02]), np.ones(2))
    flow = compare.exact_partial_flow(source, target)
    assert flow.value == pytest.approx(.32)
    tests = [[1, -2, 3, 4, 5], np.arange(1, 32) - 8.25, [0, 1, -1, 2, 3] * 12]
    return {
        "interval": [te["start0"], te["end0"]],
        "profile": te["active_score"].tolist(),
        "row_mean": te["row_mean"].tolist(),
        "smooth": refine._smooth(te["active_score"], 5).tolist(),
        "cityblock": compare.pdist(distances, metric="cityblock").tolist(),
        "product": (matrix[1:] @ matrix.T.tocsr()).toarray().tolist(),
        "vector": (matrix @ np.arange(3.)).tolist(),
        "columns": np.asarray(matrix[:2].mean(axis=0)).tolist(),
        "rows": np.asarray(matrix.mean(axis=1)).tolist(),
        "mean": float(matrix.mean()),
        "clusters": np.asarray(library._hierarchy(distances, .2, .6)).tolist(),
        "flow": astuple(flow),
        "wilcoxon": [(w.statistic, w.pvalue) for w in map(plot.wilcoxon, tests)],
    }


def test_portable_numerics_and_both_te_edges():
    code = (
        "import json, runpy, sys; sys.modules['scipy'] = None; "
        "print(json.dumps(runpy.run_path(sys.argv[1])['_results']()))"
    )
    portable = json.loads(subprocess.check_output([sys.executable, "-c", code, str(Path(__file__))]))
    expected = _results()
    for key in expected:
        np.testing.assert_allclose(portable[key], expected[key], rtol=1e-6, atol=1e-10, err_msg=key)
