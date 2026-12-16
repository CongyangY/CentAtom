"""FASTA indexing, sidecar validation and interval reads."""

from dataclasses import replace
import gzip
from io import BytesIO
import os

import pytest

from centatom import io_utils as io


@pytest.mark.parametrize("compressed", [False, True])
def test_chunked_reader_handles_split_headers_and_irregular_whitespace(tmp_path, monkeypatch, compressed):
    path = tmp_path / ("样本.fa.gz" if compressed else "样本.fa")
    data = (" \r\n  >染色体1 description longer than a block\r\n AC gt\tN\n"
            "A\vCT\f G\n>two\nacgt" + "a" * 39 + "\n\n>third\nn \tca").encode()
    path.write_bytes(gzip.compress(data) if compressed else data)
    expected = [("染色体1", b"ACGTNACTG"), ("two", b"ACGT" + b"A" * 39), ("third", b"NCA")]
    for size in (1, 7, 16, 64):
        monkeypatch.setattr(io, "_FASTA_CHUNK", size)
        io._cached_index.cache_clear()
        assert list(io.read_fasta(path)) == expected
        sources = io.fasta_sources([path])
        assert [(s.record, s.end0) for s in sources] == [(n, len(seq)) for n, seq in expected]
        requests = [sources[2], replace(sources[0], start0=1, end0=8), sources[1], sources[0]]
        assert [seq for _, seq in io.load_sequences(requests)] == [
            b"NCA", b"CGTNACT", expected[1][1], expected[0][1],
        ]


@pytest.mark.parametrize("data,message", [
    (b"", "missing or empty FASTA record"),
    (b"\n>chr\n\t", "missing or empty FASTA record"),
    (b">a\n\n>b\nC", "empty FASTA record a"),
    (b">  \r\nACGT", "empty FASTA identifier"),
    (b">a one\nA\n>a two\nG", "duplicate FASTA record a"),
    (b" \nACGT\n>chr\nT", "sequence before the first FASTA header"),
])
def test_fasta_validation_matches_for_index_stream_and_gzip(tmp_path, monkeypatch, data, message):
    monkeypatch.setattr(io, "_FASTA_CHUNK", 3)
    for suffix, content in ((".fa", data), (".fa.gz", gzip.compress(data))):
        path = tmp_path / ("test" + suffix)
        path.write_bytes(content)
        for read in (lambda: io.fasta_sources([path]), lambda: list(io.read_fasta(path))):
            with pytest.raises(ValueError) as exc:
                read()
            assert str(exc.value) == f"{path}: {message}"


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"])
def test_valid_fai_seeks_only_requested_bytes(tmp_path, monkeypatch, newline):
    path = tmp_path / "sample.fa"
    a = b">A details" + newline
    first = a + b"acgt" + newline + b"ttag" + newline
    b = first + b">B" + newline
    data = b + b"ccta" + newline + b"gga"
    path.write_bytes(data)
    width = 4 + len(newline)
    path.with_suffix(".fa.fai").write_text(f"A\t8\t{len(a)}\t4\t{width}\nB\t7\t{len(b)}\t4\t{width}\n")
    monkeypatch.setattr(io, "_scan_fasta", lambda *_a, **_kw: pytest.fail("rescanned valid sidecar"))
    sources = io.fasta_sources([path])
    assert [s.end0 for s in sources] == [8, 7]
    reads = []

    class Reader(BytesIO):
        def read(self, n=-1):
            reads.append((self.tell(), n))
            return super().read(n)

    monkeypatch.setattr(io, "open", lambda *args: Reader(data), raising=False)
    requests = [replace(sources[1], start0=4), replace(sources[0], start0=1, end0=4),
                replace(sources[0], start0=3, end0=6), replace(sources[1], record="", end0=None)]
    assert [seq for _, seq in io.load_sequences(requests)] == [b"GGA", b"CGT", b"TTT", b"CCTAGGA"]
    assert reads == [(len(b) + width, 3), (len(a) + 1, 3), (len(a) + 3, 3 + len(newline)),
                     (len(b), 7 + len(newline))]


@pytest.mark.parametrize("bad", [
    b"", b"A\tx\t3\t4\t5\n", b"A\t8\t3\n", b"C\t8\t3\t4\t5\n",
    b"A\t8\t4\t4\t5\n", b"A\t8\t3\t4\t6\n", b"A\t9\t3\t4\t5\n", b"A\t9\t3\t9\t10\n",
    b"A\t8\t3\t4\t5\nA\t8\t3\t4\t5\n", b"\xff\t8\t3\t4\t5\n",
])
def test_malformed_fai_falls_back_to_scanner(tmp_path, bad):
    path = tmp_path / "input.fa"
    path.write_bytes(b">A\nacgt\nttaa\n")
    path.with_suffix(".fa.fai").write_bytes(bad)
    sources = io.fasta_sources([path])
    assert io._fasta_index(path)["A"].line_bases == 0
    assert list(io.load_sequences(sources)) == [(sources[0], b"ACGTTTAA")]


def test_stale_fai_and_index_cache_invalidation(tmp_path, monkeypatch):
    path = tmp_path / "input.fa"
    path.write_bytes(b">A\nacgt\nttaa\n")
    sidecar = path.with_suffix(".fa.fai")
    sidecar.write_text("A\t8\t3\t4\t5\n")
    modified = path.stat().st_mtime_ns
    os.utime(sidecar, ns=(modified - 2_000_000_000,) * 2)
    a = io.fasta_sources([path])[0]
    assert io._fasta_index(path)["A"].line_bases == 0
    with monkeypatch.context() as scoped:
        scoped.setattr(io, "_scan_fasta", lambda *_a, **_kw: pytest.fail("index not reused"))
        assert io.fasta_sources([path]) == [a]
        assert list(io.load_sequences([a])) == [(a, b"ACGTTTAA")]
    path.write_bytes(b">B\nACGT\nCCGG\n")
    os.utime(path, ns=(modified + 2_000_000_000,) * 2)
    assert io.fasta_sources([path])[0].record == "B"
    path.write_bytes(b">B\nACGT\nCCGGT\n")
    os.utime(path, ns=(modified + 2_000_000_000,) * 2)
    assert io.fasta_sources([path])[0].end0 == 9
    with pytest.raises(ValueError, match="FASTA record 'A' missing or ambiguous"):
        list(io.load_sequences([a]))


def test_cached_irregular_fasta_seeks_only_overlapping_blocks(tmp_path, monkeypatch):
    path = tmp_path / "irregular.fa"
    cache = tmp_path / "cache"
    body = (b"aCGt " * 11 + b"\r\nTTgGA\n") * 4000
    data = b">A\nacgt\n>B\n" + body
    path.write_bytes(data)
    expected = b"".join(body.split()).upper()
    monkeypatch.setattr(io, "_FASTA_CHUNK", 5011)
    src = io.fasta_sources([path], cache_dir=cache)[1]
    assert not path.with_suffix(".fa.fai").exists()
    io._cached_index.cache_clear()
    monkeypatch.setattr(io, "_scan_fasta", lambda *a, **kw: pytest.fail("rescanned FASTA"))
    entry = io._fasta_index(path, cache)["B"]
    reads = []

    class Reader(BytesIO):
        def read(self, n=-1):
            reads.append((self.tell(), n))
            return super().read(n)

    monkeypatch.setattr(io, "open", lambda *args: Reader(data), raising=False)
    boundary = entry.checkpoints[16]
    for a, b in [(boundary - 10, boundary), (boundary, boundary + 10),
                 (boundary - 1, boundary + 1), (len(expected) - 10, len(expected))]:
        request = replace(src, start0=a, end0=b)
        assert next(io.load_sequences([request]))[1] == expected[a:b]
    assert len(reads) == 4
    assert all(offset > entry.offset and 0 < n <= 2 * entry.stride for offset, n in reads)
