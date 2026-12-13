import csv

import numpy as np
import pytest

from centatom.library import _circular_words, _find_satellites, _Satellite, _satellite_representatives, build_library


def dna(rng, length):
    return "".join(rng.choice(list("ACGT"), size=length))


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@pytest.mark.parametrize("period", [80, 178, 566, 2000])
def test_satellite_period_consensus_and_phase_dereplication(tmp_path, period):
    rng = np.random.default_rng(420 + period)
    monomer = dna(rng, period)
    shifted = reverse_complement(monomer[37:] + monomer[:37])
    first = dna(rng, 1591) + monomer * 32 + dna(rng, 1774)
    second = dna(rng, 2312) + shifted * 30 + dna(rng, 1302)

    stats = build_library([("original", first), ("shifted_rc", second)], tmp_path)

    assert stats["sat_periods_bp"] == [period]
    assert stats["n_sat"] == 1
    with (tmp_path / "centatom_lib_meta.tsv").open() as handle:
        [row] = list(csv.DictReader(handle, delimiter="\t"))
    assert row["lib_id"] == "DENOVO_SAT_001"
    assert row["channel"] == "SAT"
    assert int(row["period_bp"]) == period
    assert 4000 <= int(row["length_bp"]) <= 6000
    assert int(row["source_array_bp"]) >= max(1500, 4 * period)
    multimer = "".join((tmp_path / "centatom_lib.fa").read_text().splitlines()[1:])
    unit = multimer[:period]
    assert multimer == unit * (len(multimer) // period)
    assert _circular_words(unit, 12) == _circular_words(monomer, 12)


def test_interspersed_clusters_and_optional_names(tmp_path):
    rng = np.random.default_rng(421)
    motif = dna(rng, 5000)
    records = [(f"source-{i}", motif + dna(rng, 5000)) for i in range(6)]
    reference = tmp_path / "reference.fa"
    reference.write_text(f">known classif=example\n{motif}\n")

    plain = tmp_path / "plain"
    named = tmp_path / "named"
    assert build_library(records, plain)["n_rep"] == 1
    assert build_library(records, named, annotate_lib=reference)["n_annotated"] == 1
    assert (plain / "centatom_lib.fa").read_bytes() == (named / "centatom_lib.fa").read_bytes()
    with (named / "centatom_lib_meta.tsv").open() as handle:
        [row] = list(csv.DictReader(handle, delimiter="\t"))
    assert row["known_family"] == "example"
    assert float(row["known_identity"]) == pytest.approx(1)


def test_satellite_narrow_period_search_keeps_background_estimate(tmp_path):
    monomer = dna(np.random.default_rng(600), 178)
    stats = build_library([("core", monomer * 12)], tmp_path, min_period=178, max_period=178)
    assert stats["sat_periods_bp"] == [178]


def test_spaced_trimers_do_not_count_as_one_tandem_array():
    rng = np.random.default_rng(500)
    period = 178
    monomer = dna(rng, period)
    genome = "".join(monomer * 3 + dna(rng, 2800) for _ in range(14))
    assert not _find_satellites([("short_motifs", genome)], 80, 2000)


def test_fragment_periodicity_rescues_tandem_and_keeps_interspersed_repeat(tmp_path):
    rng = np.random.default_rng(2026)
    unit = dna(rng, 1400)
    repeat = dna(rng, 5000)
    records = [(f"core-{i}", unit * 3 + dna(rng, 800) + repeat) for i in range(5)]
    stats = build_library(records, tmp_path)
    assert stats["n_sat_window_candidates"] == 0
    assert stats["n_sat_fragment_rescues"] == 5
    assert stats["sat_periods_bp"] == [1400]
    assert stats["n_sat"] == stats["n_rep"] == 1
    with (tmp_path / "centatom_lib_meta.tsv").open() as handle:
        [rep, sat] = csv.DictReader(handle, delimiter="\t")
    assert rep["channel"] == "REP" and rep["source_start0"] == "5000"
    assert sat["channel"] == "SAT" and sat["source_start0"] == "0"


def test_fragment_containment_excludes_disrupted_satellite_from_rep(tmp_path):
    rng = np.random.default_rng(2027)
    unit = dna(rng, 178)
    fragmented = "".join(unit + dna(rng, spacer) for spacer in range(220, 232))
    fragmented += dna(rng, 5000 - len(fragmented))
    template = (unit * 30)[:5000]
    stats = build_library([("array", template), *((f"broken-{i}", fragmented) for i in range(5))], tmp_path)
    assert stats["n_sat_containment_fragments"] == 6
    assert stats["n_rep_fragments"] == 0
    assert stats["n_rep"] == 0


def test_fragments_are_screened_against_one_satellite_consensus_at_a_time():
    from centatom.fast_kmer import canonical_kmers
    from centatom.library import _satellite_containment, _satellite_words

    rng = np.random.default_rng(2028)
    first, second = dna(rng, 200), dna(rng, 200)
    satellites = _satellite_representatives([_Satellite("core", 0, first, 1000, 5000),
                                             _Satellite("core", 5000, second, 1000, 5000)])
    membership = _satellite_words(satellites)
    mosaic = first * 5 + dna(rng, 3000) + second * 5
    assert not _satellite_containment(canonical_kmers(mosaic, 12), membership)
    assert _satellite_containment(canonical_kmers(first * 20, 12), membership)


@pytest.mark.parametrize("copies", [2, 10])
def test_higher_period_collapses_by_circular_containment(copies):
    rng = np.random.default_rng(481)
    unit = dna(rng, 171)
    longer = unit[9:] + unit[:9] + unit * (copies - 1) + dna(rng, 3)
    short = _Satellite("core", 0, unit, 10_000, 3500)
    harmonic = _Satellite("core", 500, longer, 3000, 2000)
    kept = _satellite_representatives([short, harmonic])
    assert [row[0] for row in kept] == [short]


def test_hierarchy_labels_rank_by_summed_support_then_first_member():
    from centatom.library import _mass_rank_labels

    pairs = [(7, 8), (4, 8), (7, 8), (3, 1), (9, 5), (2, 5)]
    # 7 and 4 tie at 10, 3 has 11. Superclusters 1 and 5 tie at 11.
    counts = [5, 10, 5, 11, 7, 4]
    assert _mass_rank_labels(pairs, counts) == [(2, 1), (3, 1), (2, 1), (1, 2), (4, 3), (5, 3)]


def test_manifest_permutations_preserve_tied_representatives_and_metadata(tmp_path):
    from centatom.io_utils import load_sequences, manifest_sources, write_fasta, write_tsv

    rng = np.random.default_rng(940)
    a, b, sat = dna(rng, 5000), dna(rng, 5000), dna(rng, 178)
    rows = []
    for i in range(6):
        name = f"sample{i}"
        write_fasta([("chr", a + b + sat * 30)], tmp_path / f"{name}.fa")
        rows.append(dict(sample=name, chrom="chr", fasta_path=f"{name}.fa", record="chr"))
    manifest = tmp_path / "panel.tsv"
    results = []
    for i, order in enumerate((rows, rows[::-1], rng.permutation(rows))):
        write_tsv(manifest, list(rows[0]), order)
        dest = tmp_path / str(i)
        records = load_sequences(manifest_sources(manifest))
        stats = build_library(((src.name, seq) for src, seq in records), dest)
        assert stats["n_rep"] == 2 and stats["n_sat"] == 1
        del stats["seconds"]
        results.append((stats, (dest / "centatom_lib.fa").read_bytes(), (dest / "centatom_lib_meta.tsv").read_bytes()))
    assert results[0] == results[1] == results[2]


def test_sparse_neighbors_and_representatives_match_dense_products():
    from centatom.fast_kmer import tfidf_matrix
    from centatom.library import _greedy_clusters, _rep_graph, _representative_distances

    rng = np.random.default_rng(943)
    motifs = [dna(rng, 450) for _ in range(45)]
    features = tfidf_matrix([motif + dna(rng, 100) for motif in motifs for _ in range(6)], sample_rate=8)
    dense = (features @ features.T.tocsr()).toarray()
    np.fill_diagonal(dense, 1)
    threshold, neighbors = _rep_graph(features)
    expected = np.clip(np.quantile(np.sort(dense)[:, -5], .35), .08, .15)
    assert threshold == expected
    for row, actual in zip(dense, neighbors):
        indices = np.flatnonzero(row >= expected)
        np.testing.assert_array_equal(actual, indices[np.argsort(-row[indices], kind="stable")])
    groups = _greedy_clusters(neighbors)
    assert groups == [(i, 6) for i in range(0, 270, 6)]
    indices = [i for i, _ in groups]
    distances = _representative_distances(features, indices)
    np.fill_diagonal(distances, 0)
    np.testing.assert_array_equal(distances, 1 - dense[np.ix_(indices, indices)])


def test_partial_short_repeat_does_not_exclude_an_informative_core(tmp_path):
    unit = dna(np.random.default_rng(942), 178)
    stats = build_library([("low", "GAA" * 6000 + unit * 25), ("flat", "GAA" * 6000)], tmp_path)
    assert stats["build_cores"] == ["low"]
    assert stats["sat_periods_bp"] == [178]
