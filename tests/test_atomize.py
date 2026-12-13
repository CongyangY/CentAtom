import math

import pytest

from centatom.atomize import Hit, assign_atoms, parse_hit


def test_nonoverlap_exact_mass_and_clipped_reverse_eqx():
    tiles = {"tile": (20, 2000)}
    lengths = {"rep": 1000, "sat": 1400}
    good = parse_hit(
        "tile\t2000\t400\t700\t+\trep\t1000\t100\t400\t300\t300\t60\tcg:Z:300=",
        tiles, lengths,
    )
    reverse = parse_hit(
        "tile\t2000\t550\t970\t-\tsat\t1400\t0\t410\t210\t430\t60\tcg:Z:140=40X40=10D20I30=150X",
        tiles, lengths,
    )
    metadata = {
        "rep": {"length_bp": 1000, "cluster": "R", "supercluster": "R", "channel": "REP"},
        "sat": {"period_bp": 178, "cluster": "S", "supercluster": "S", "channel": "SAT"},
    }
    atoms, assigned, unassigned = assign_atoms([reverse, good], metadata, 2020)
    assert [(row["start0"], row["end0"]) for row in atoms] == [(420, 720), (720, 990)]
    assert assigned == 570
    assert assigned + unassigned == 2020
    assert atoms[0]["div_jc"] == 0.0 and atoms[0]["integrity"] == 0.3
    assert atoms[1]["matches"] == 210 and atoms[1]["mismatches"] == 40
    assert atoms[1]["div_jc"] == pytest.approx(-0.75 * math.log(1 - (4 / 3) * 40 / 250))
    assert atoms[1]["integrity"] == 1.0


def test_bad_cigar_coordinates_rejected():
    with pytest.raises(ValueError, match="spans disagree"):
        parse_hit("tile\t1000\t100\t400\t+\trep\t500\t0\t300\t298\t300\t10\tcg:Z:298=",
                  {"tile": (0, 1000)}, {"rep": 500})


def test_terminal_deletions_contribute_to_full_reference_span():
    hit = parse_hit("tile\t1000\t100\t300\t+\trep\t500\t0\t220\t200\t220\t60\tcg:Z:10D200=10D",
                    {"tile": (0, 1000)}, {"rep": 500})
    metadata = {"rep": {"length_bp": 500, "cluster": "R", "supercluster": "R", "channel": "REP"}}
    atoms, _, _ = assign_atoms([hit], metadata, 1000)
    assert atoms[0]["consensus_span_bp"] == 220
    assert atoms[0]["integrity"] == 220 / 500


def test_equal_tile_scale_alignment_retains_satellite_and_disjoint_rep():
    rep = {"length_bp": 5000, "cluster": "R", "supercluster": "R", "channel": "REP"}
    sat = {"period_bp": 155, "cluster": "S", "supercluster": "S", "channel": "SAT"}
    hits = [Hit(0, 5000, "rep", "+", 5000, 5000, 5000, 60, ((5000, "="),)),
            Hit(0, 5000, "sat", "+", 5000, 5000, 5000, 0, ((5000, "="),)),
            Hit(5000, 10000, "rep", "+", 5000, 5000, 5000, 60, ((5000, "="),))]
    atoms, assigned, unassigned = assign_atoms(hits, {"rep": rep, "sat": sat}, 10000)
    assert [(atom["channel"], atom["bp"], atom["integrity"]) for atom in atoms] == [
        ("SAT", 5000, 1.0), ("REP", 5000, 1.0),
    ]
    assert (assigned, unassigned) == (10000, 0)


def test_nested_rep_can_map_inside_large_satellite_query_insertion():
    sat = Hit(0, 6000, "sat", "+", 4000, 6000, 3000, 0, ((2000, "="), (2000, "I"), (2000, "=")))
    rep = Hit(2000, 4000, "rep", "+", 2000, 2000, 2000, 60, ((2000, "="),))
    metadata = {"sat": {"channel": "SAT", "period_bp": 155}, "rep": {"channel": "REP", "length_bp": 5000}}
    atoms, assigned, unassigned = assign_atoms([sat, rep], metadata, 6000)
    assert [(a["channel"], a["bp"], a["div_jc"]) for a in atoms] == [
        ("SAT", 2000, 0), ("REP", 2000, 0), ("SAT", 2000, 0),
    ]
    assert (assigned, unassigned) == (6000, 0)


def test_nested_sequences_base_precision_and_recall(tmp_path):
    import numpy as np
    from centatom.atomize import atomize_sources
    from centatom.io_utils import SequenceSource, read_tsv, write_fasta, write_tsv

    rng = np.random.default_rng(491)

    def dna(n):
        return bytes(rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), n))

    def rc(seq):
        return seq.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]

    sat, a, b = dna(178), dna(5000), dna(5000)
    # The 65 bp interruption is unassigned in the truth. B interrupts A,
    # and the nested block itself interrupts the satellite array.
    pieces = [(0, dna(500)), (1, sat * 50), (0, dna(65)), (1, sat * 46), (2, a[:2500]),
              (3, rc(b)), (2, a[2500:]), (1, sat * 40), (2, rc(a)), (1, sat * 35), (3, b), (0, dna(800))]
    truth = np.concatenate([np.full(len(seq), family, np.uint8) for family, seq in pieces])
    sequence = b"".join(seq for _, seq in pieces)
    write_fasta([("core", sequence)], tmp_path / "seq.fa")
    library = [("SAT", sat * 28), ("A", a), ("B", b)]
    write_fasta(library, tmp_path / "lib.fa")
    meta = [dict(lib_id=name, cluster=name, length_bp=len(seq), period_bp=178 if name == "SAT" else "",
                 channel="SAT" if name == "SAT" else "REP") for name, seq in library]
    write_tsv(tmp_path / "lib.tsv", list(meta[0]), meta)
    source = SequenceSource("test", "core", tmp_path / "seq.fa", "core")
    summary, = atomize_sources([source], tmp_path / "lib.fa", tmp_path / "lib.tsv", tmp_path)
    pred = np.zeros_like(truth)
    atoms = read_tsv(tmp_path / "atoms/test_core.atoms.tsv.gz")
    assert {"A", "B"} <= {row["lib_id"] for row in atoms if row["strand"] == "-"}
    for row in atoms:
        start, end = int(row["start0"]), int(row["end0"])
        assert not pred[start:end].any()
        pred[start:end] = ("", "SAT", "A", "B").index(row["lib_id"])
    assert np.count_nonzero(pred) == summary["assigned_bp"]
    assert summary["assigned_bp"] + summary["unassigned_bp"] == len(truth)
    for family in (1, 2, 3):
        tp = np.count_nonzero((pred == family) & (truth == family))
        precision = tp / np.count_nonzero(pred == family)
        recall = tp / np.count_nonzero(truth == family)
        assert min(precision, recall) >= .98, (family, precision, recall)


def test_batched_tiles_preserve_core_order_offsets_and_empty_core(tmp_path, monkeypatch):
    import gzip
    import numpy as np
    from centatom import atomize
    from centatom.io_utils import SequenceSource, write_fasta, write_tsv

    rng = np.random.default_rng(891)
    rep = bytes(rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), 5000))
    library, meta = tmp_path / "lib.fa", tmp_path / "meta.tsv"
    write_fasta([("r", rep)], library)
    row = dict(lib_id="r", channel="REP", cluster="r", length_bp=len(rep))
    write_tsv(meta, list(row), [row])
    seqs = [b"N" * 96_000 + rep + b"N" * 120_000, b"N" * 5000, rep * 2]
    path = tmp_path / "cores.fa"
    write_fasta([(str(i), seq) for i, seq in enumerate(seqs)], path)
    sources = [SequenceSource("s", str(i), path, str(i), 100) for i in range(3)]
    for src in sources:
        atomize.atomize_sources([src], library, meta, tmp_path / src.chrom)
    # Split a core across batches, then mix several cores with repeated tile names.
    monkeypatch.setattr(atomize, "_BATCH_TILES", 2)
    batch = tmp_path / "batch"
    rows = atomize.atomize_sources(sources, library, meta, batch, threads=8)
    assert [r["chrom"] for r in rows] == ["0", "1", "2"]
    assert rows[1]["qc_status"] == "zero_coverage" and rows[1]["median_div_jc"] == ""
    for src in sources:
        name = f"{src.name}.atoms.tsv.gz"
        with gzip.open(batch / "atoms" / name) as got, gzip.open(tmp_path / src.chrom / "atoms" / name) as ref:
            assert got.read() == ref.read()
