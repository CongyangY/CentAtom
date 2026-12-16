import numpy as np
import pytest

from centatom.refine import refine_sequence


def test_exact_window_boundaries_with_phase_shift_and_reverse_complement():
    rng = np.random.default_rng(7)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    def random_dna(n):
        return bytes(rng.choice(bases, n))

    width = 1000
    repeat = random_dna(173)
    copies = []
    for i in range(12):
        shift = (41 * i) % len(repeat)
        unit = repeat[shift:] + repeat[:shift]
        if i % 2:
            unit = unit.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
        copies.append((unit * 6)[:width])
    sequence = random_dna(16 * width) + b"".join(copies) + random_dna(19 * width)
    result = refine_sequence(sequence, window_bp=width, smooth_bp=width)
    assert (result["start0"], result["end0"]) == (16 * width, 28 * width)


def test_three_segments_match_exhaustive_least_squares():
    from centatom.refine import _high_segment

    signal = np.random.default_rng(14).normal(size=42)
    candidates = []
    for start in range(2, len(signal) - 6):
        for end in range(start + 5, len(signal) - 1):
            regions = signal[:start], signal[start:end], signal[end:]
            means = [part.mean() for part in regions]
            if means[1] > max(means[0], means[2]):
                residual = sum(np.square(part - mean).sum() for part, mean in zip(regions, means))
                candidates.append((residual, start, end))
    assert _high_segment(signal, min_span=5, flank_guard=2) == min(candidates)[1:]


def test_global_step_bridges_valley_and_ignores_short_flank_spike():
    from centatom.refine import _high_segment

    signal = np.zeros(100)
    signal[2:7] = 1.5
    signal[25:47] = signal[51:77] = 1
    assert _high_segment(signal, min_span=14, flank_guard=2) == (25, 77)


def test_unobserved_flank_and_flat_sequence():
    from centatom.refine import _fit_interval

    assert _fit_interval(np.r_[np.ones(24), np.zeros(25)], 1000, 1000) == (0, 24)
    assert _fit_interval(np.full(24, 0.17), 1000, 1000) == (0, 24)
    result = refine_sequence(b"N" * 150_000, window_bp=1000)
    assert result["end0"] == 150_000
    assert result["edge_hit"] == 1
    assert result["step_contrast"] == 0


@pytest.mark.parametrize("mode", ("te", "satellite"))
def test_fine_polish_resolves_edges_within_one_fine_window(mode):
    rng = np.random.default_rng(91)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    def background(n):
        return bytes(rng.choice(bases, n))

    motif = background(179)
    sequence = background(92_500) + (motif * 600)[:96_500] + background(51_000)
    coarse = refine_sequence(sequence, window_bp=10_000, refine_mode=mode, fine_window_bp=0)
    polished = refine_sequence(sequence, window_bp=10_000, refine_mode=mode, fine_window_bp=2000)
    assert polished["coarse_start0"] == coarse["start0"]
    assert polished["coarse_end0"] == coarse["end0"]
    assert abs(polished["start0"] - 92_500) <= 2000
    assert abs(polished["end0"] - 189_000) <= 2000
    assert polished["step_contrast"] > 0
    assert polished["threshold"] is None
    assert polished["edge_hit"] == 0


def test_long_inputs_scan_coarsely_then_refit_on_cropped_grid():
    rng = np.random.default_rng(3)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    def random_dna(n):
        return bytes(rng.choice(bases, n))

    motif = random_dna(179)
    sequence = random_dna(520_000) + (motif * 3260)[:580_000] + random_dna(530_000)
    result = refine_sequence(sequence, window_bp=1000, refine_mode="te", fine_window_bp=0)
    assert result["coarse_window_bp"] == 2000
    assert len(result["starts"]) == len(result["rank_score"]) == len(result["contrast_score"]) == 1630
    assert abs(result["start0"] - 520_000) <= 1000
    assert abs(result["end0"] - 1_100_000) <= 1000
    legacy = refine_sequence(sequence, window_bp=1000, method="threshold")
    np.testing.assert_array_equal(result["rank_score"], legacy["smoothed_score"])


def test_auto_switches_on_plateau_redundancy_and_exports_independent_scores():
    rng = np.random.default_rng(119)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    def random_dna(n):
        return bytes(rng.choice(bases, n))

    flank = random_dna(380_000)
    flank2 = random_dna(380_000)
    element = random_dna(8000)
    # Dispersed copies share k-mers between tiles while each within-tile copy
    # contributes many distinct k-mers.
    te_like = flank + b"".join(element + random_dna(12_000) for _ in range(21)) + flank2
    sat_like = flank + (random_dna(171) * 2500)[:420_000] + flank2

    for seq, expected in ((te_like, "te"), (sat_like, "satellite")):
        auto = refine_sequence(seq, window_bp=20_000)
        fixed = refine_sequence(seq, window_bp=20_000, refine_mode=expected)
        legacy = refine_sequence(seq, window_bp=20_000, method="threshold")
        assert auto["refine_mode"] == "auto"
        assert auto["selected_mode"] == fixed["selected_mode"] == expected
        assert (auto["start0"], auto["end0"]) == (fixed["start0"], fixed["end0"])
        assert auto["peak_redundancy"] >= auto["baseline_redundancy"]
        np.testing.assert_array_equal(auto["rank_score"], legacy["smoothed_score"])
        np.testing.assert_array_equal(auto["active_score"], auto["smoothed_score"])
        assert not np.array_equal(auto["rank_score"], auto["active_score"])


def test_refinement_tsv_keeps_native_grid_and_record_offset(tmp_path):
    from centatom.io_utils import SequenceSource, read_tsv
    from centatom.refine import refine_sources

    rng = np.random.default_rng(11)
    pool = np.frombuffer(b"ACGT", dtype=np.uint8)
    motif = bytes(rng.choice(pool, 171))
    flanks = [bytes(rng.choice(pool, 20_000)) for _ in range(2)]
    record = flanks[0] + (motif * 200)[:32_000] + flanks[1]
    source = tmp_path / "sequence.fa"
    source.write_bytes(b">chr\n" + b"N" * 500 + record + b"\n")
    interval = SequenceSource("sample", "chr", source, "chr", 500, 500 + len(record))
    refine_sources([interval], tmp_path, window_bp=1000)
    summary = read_tsv(tmp_path / "refine_summary.tsv")[0]
    profiles = read_tsv(tmp_path / "window_profiles.tsv.gz")

    assert (summary["refine_mode"], summary["selected_mode"]) == ("auto", "satellite")
    assert int(profiles[0]["start0"]) == 500
    assert int(profiles[-1]["end0"]) == 500 + len(record)
    assert sum(int(row["end0"]) - int(row["start0"]) for row in profiles) == len(record)
    assert {"contrast_score", "rank_score", "redundancy_score", "active_score"} <= profiles[0].keys()


def test_compact_satellite_is_found_while_terminal_tandem_repeat_is_guarded():
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    rng = np.random.default_rng(732)
    backbone = bytes(rng.choice(bases, 2_160_000))
    motif = bytes(rng.choice(bases, 155))
    core = (motif * 775)[:120_000]
    terminal = b"TTTAGGG" * 14_285 + b"TTTAG"
    base_with_telomere = backbone[:-100_000] + terminal
    assert refine_sequence(base_with_telomere, window_bp=20_000)["selected_mode"] == "te"
    seq = base_with_telomere[:900_000] + core + base_with_telomere[1_020_000:]
    predicted = refine_sequence(seq, window_bp=20_000)
    forced = refine_sequence(seq, window_bp=20_000, refine_mode="satellite")
    assert predicted["selected_mode"] == forced["selected_mode"] == "satellite"
    assert predicted["compact_support_bp"] == 120_000
    assert predicted["telomere_guard_bp"] == 100_000
    assert predicted["start0"] == forced["start0"] == 900_000
    assert predicted["end0"] == forced["end0"] == 1_020_000
    assert 900_000 <= predicted["peak_start0"] < 1_020_000
    assert np.all(predicted["active_score"][-5:] == 0)


def test_native_localizes_a_small_te_core_in_a_chromosome_with_distributed_arm_repeats():
    rng = np.random.default_rng(842)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    def random_dna(n):
        return bytes(rng.choice(bases, n))

    ubiquitous, core_te = random_dna(12_000), random_dna(27_000)
    tiles = [ubiquitous * 3 + random_dna(44_000) for _ in range(80)]
    tiles[31:33] = [core_te * 2 + random_dna(26_000) for _ in range(2)]
    sequence = b"".join(tiles)
    start, end = 31 * 80_000, 33 * 80_000
    options = dict(window_bp=10_000, coarse_flank_bp=200_000, fine_window_bp=0)

    native = refine_sequence(sequence, coarse_locator="native", **options)
    assert native["selected_mode"] == "te"
    assert native["coarse_start0"] <= start < end <= native["coarse_end0"]
    assert start <= native["peak_start0"] < end
    assert abs(native["start0"] - start) <= 40_000
    assert abs(native["end0"] - end) <= 40_000


def test_native_satellite_ignores_chromosome_tip_and_auto_switches_by_length():
    rng = np.random.default_rng(65)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    motif = bytes(rng.choice(bases, 171))
    backbone = bytes(rng.choice(bases, 4_000_000))
    start, end = 1_500_000, 2_300_000
    sequence = backbone[:start] + (motif * 5000)[:end - start] + backbone[end:-80_000] + b"TTAGGG" * 13_333 + b"TT"
    options = dict(window_bp=20_000, coarse_flank_bp=300_000, coarse_trigger_bp=3_999_999)

    native = refine_sequence(sequence, coarse_locator="auto", **options)
    direct = refine_sequence(sequence, coarse_locator="none", **options)
    assert native["coarse_locator"] == "native"
    assert direct["coarse_locator"] == "none"
    assert direct["coarse_profile"] is None
    assert native["selected_mode"] == direct["selected_mode"] == "satellite"
    assert start <= native["coarse_peak0"] < end
    assert not native["coarse_profile"]["eligible"][-1]
    overlap = min(native["end0"], end) - max(native["start0"], start)
    union = max(native["end0"], end) - min(native["start0"], start)
    assert overlap / union >= 0.85


@pytest.fixture(scope="module")
def capped_chromosome():
    rng = np.random.default_rng(122)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    seq = bases[rng.integers(4, size=20_000_000, dtype=np.uint8)].tobytes()
    # Two distal arrays competing with any signal on the chromosome arms.
    left = (seq[:178] * 6000)[:1_000_000]
    right = (seq[-385:] * 2600)[:1_000_000]
    return seq[:500_000] + left + seq[1_500_000:18_500_000] + right + seq[19_500_000:]


def test_native_distal_satellite_without_interior_te_is_retained(capped_chromosome):
    result = refine_sequence(capped_chromosome, coarse_locator="native", coarse_flank_bp=500_000)
    assert result["selected_mode"] == "satellite"
    assert 500_000 <= result["coarse_peak0"] < 1_500_000
    assert 500_000 <= result["peak_start0"] < 1_500_000
    assert result["branch_conflict"] == 0


@pytest.mark.parametrize("span", [100_000, 750_000])
def test_native_interior_satellite_precedes_stronger_terminal_caps(capped_chromosome, span):
    seq = capped_chromosome
    start = 9_000_000
    seq = seq[:start] + (seq[2_000_000:2_000_566] * 1400)[:span] + seq[start + span:]
    options = dict(coarse_locator="native", coarse_flank_bp=500_000)
    result = refine_sequence(seq, **options)
    assert result["selected_mode"] == "satellite"
    assert start <= result["coarse_peak0"] < start + span
    assert start <= result["peak_start0"] < start + span
    forced = refine_sequence(seq, refine_mode="satellite", **options)
    assert 500_000 <= forced["peak_start0"] < 1_500_000


@pytest.mark.parametrize("mode", ["auto", "te"])
def test_native_te_peak_beats_tandem_caps(capped_chromosome, mode):
    seq = capped_chromosome
    # A repeated long element distinct from the background and the two caps.
    core = seq[3_000_000:3_045_000] * 45
    start = 11_000_000
    seq = seq[:start] + core + seq[start + len(core):]
    if mode == "te":
        # A second, interstitial 3 Mb tandem tract beyond the old 5 Mb guard.
        seq = seq[:5_250_000] + (seq[:178] * 17000)[:3_000_000] + seq[8_250_000:]
        # One positive probe inside the TE core must not split its flanking signal.
        seq = seq[:12_000_000] + (seq[:178] * 113)[:20_000] + seq[12_020_000:]
    result = refine_sequence(seq, refine_mode=mode, coarse_locator="native", coarse_flank_bp=750_000)
    assert result["selected_mode"] == "te"
    assert start <= result["coarse_peak0"] < start + len(core)
    assert start <= result["peak_start0"] < start + len(core)
    profile = result["coarse_profile"]
    assert not profile["eligible"][2:6].any() and not profile["eligible"][-6:-2].any()
    if mode == "auto":
        assert result["branch_conflict"] == 1 and result["alt_branch"] == "satellite"
        assert result["coarse_candidates"][1][:2] == (result["alt_start0"], result["alt_end0"])
        assert 500_000 <= result["coarse_candidates"][1][2] < 1_500_000
    else:
        assert not profile["eligible"][21:33].any()
        assert not profile["eligible"][48]
        assert result["coarse_start0"] < 12_000_000 < 12_250_000 < result["coarse_end0"]
        assert result["branch_conflict"] == 0


def test_native_forced_te_has_candidates_when_every_tile_is_tandem(capped_chromosome):
    result = refine_sequence(capped_chromosome[:178] * 12000, coarse_locator="native", refine_mode="te")
    assert result["selected_mode"] == "te" and result["coarse_candidates"]


def test_bed_locator_pads_candidate_and_preserves_record_coordinates(tmp_path):
    from centatom.io_utils import SequenceSource, read_tsv
    from centatom.refine import refine_sources

    rng = np.random.default_rng(207)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    flank = bytes(rng.choice(bases, 50_000))
    motif = bytes(rng.choice(bases, 171))
    path = tmp_path / "sample.fa"
    path.write_bytes(b">chr\n" + b"N" * 1000 + flank + (motif * 251)[:42_000] + flank + b"\n")
    bed = tmp_path / "base.bed"
    bed.write_text("chr\t52000\t92000\tsample/chr\n")
    output = tmp_path / "out"
    refine_sources([SequenceSource("sample", "chr", path, "chr", 1000)], output,
                   coarse_bed=bed, coarse_flank_bp=20_000, window_bp=1000)

    row, = read_tsv(output / "refine_summary.tsv")
    assert row["coarse_locator"] == "bed"
    assert (row["candidate_start0"], row["candidate_end0"]) == ("32000", "112000")
    assert (row["refined_start0"], row["refined_end0"]) == ("51000", "93000")
    assert (output / "coarse_candidates.bed").read_text() == bed.read_text()


@pytest.mark.parametrize("unit", (b"ATTCC", b"GAA", b"TTTAGGG", 92, 155, 171, 178))
def test_monomer_periodicity_separates_diverged_arrays_from_short_harmonics(unit):
    from centatom.refine import _monomer_periodicity_check

    rng = np.random.default_rng(20)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    is_monomer = isinstance(unit, int)
    motif = bytes(rng.choice(bases, unit)) if is_monomer else unit
    array = np.resize(np.frombuffer(motif, dtype=np.uint8), 20_000)
    mutated = rng.choice(len(array), size=800, replace=False)
    array[mutated] = rng.choice(bases, len(mutated))
    assert _monomer_periodicity_check(array.tobytes()) is is_monomer


@pytest.mark.parametrize("repeat", (b"ATTCC", b"GAA"))
def test_candidate_auto_rejects_microsatellite_and_recovers_genuine_monomer(repeat):
    rng = np.random.default_rng(95)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    backbone = rng.choice(bases, 1_800_000).tobytes()
    simple = (repeat * (360_000 // len(repeat)))[:360_000]
    sequence = backbone[:200_000] + simple + backbone[560_000:]
    control = refine_sequence(sequence, window_bp=20_000)
    assert control["peak_redundancy"] > 0.95
    assert control["selected_mode"] == "te"
    motif = rng.choice(bases, 178).tobytes()
    start, end = 1_000_000, 1_260_000
    sequence = sequence[:start] + (motif * 1500)[:end - start] + sequence[end:]
    result = refine_sequence(sequence, window_bp=20_000)
    assert result["selected_mode"] == "satellite"
    assert (result["start0"], result["end0"]) == (start, end)
    assert not np.any(result["active_score"][12:26])


@pytest.mark.parametrize(("repeat", "period"), ((b"ATTCC", 171), (b"GAA", 178)))
def test_native_compact_satellite_straddles_coarse_tiles_and_beats_short_array(repeat, period):
    rng = np.random.default_rng(138)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    backbone = rng.choice(bases, 8_000_000).tobytes()
    simple = repeat * (1_200_000 // len(repeat))
    motif = rng.choice(bases, period).tobytes()
    start, end = 3_960_000, 4_040_000
    sequence = (backbone[:800_000] + simple + backbone[2_000_000:start]
                + (motif * 500)[:end - start] + backbone[end:])
    result = refine_sequence(sequence, coarse_locator="native", window_bp=20_000, coarse_flank_bp=300_000)
    assert result["selected_mode"] == "satellite"
    assert result["locator_window_bp"] == 20_000
    assert start <= result["coarse_peak0"] < end
    assert (result["start0"], result["end0"]) == (start, end)


@pytest.mark.parametrize("repeat", (b"ATTCC", b"GAA"))
def test_native_te_recovers_core_from_imperfect_microsatellite_island(repeat):
    rng = np.random.default_rng(842)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    arm_te, core_te = (rng.choice(bases, n).tobytes() for n in (12_000, 27_000))
    width = 80_000
    tiles = [arm_te * 3 + rng.choice(bases, 44_000).tobytes() for _ in range(80)]
    tiles[31:35] = [core_te * 2 + rng.choice(bases, 26_000).tobytes() for _ in range(4)]
    island = np.resize(np.frombuffer(repeat, dtype=np.uint8), 11 * width)
    changed = rng.choice(len(island), len(island) // 25, replace=False)
    island[changed] = rng.choice(bases, len(changed))
    tiles[8:19] = [island[i:i + width].tobytes() for i in range(0, len(island), width)]
    result = refine_sequence(b"".join(tiles), coarse_locator="native", window_bp=10_000,
                             coarse_flank_bp=200_000, fine_window_bp=0)
    start, end = 31 * width, 35 * width
    assert result["selected_mode"] == "te"
    assert start <= result["coarse_peak0"] < end
    assert start <= result["peak_start0"] < end
    assert abs(result["start0"] - start) <= 40_000
    assert abs(result["end0"] - end) <= 40_000
    assert not result["coarse_profile"]["eligible"][8:19].any()


def test_native_candidates_bed_is_nonoverlapping_and_round_trips_primary(tmp_path):
    from centatom.io_utils import SequenceSource, read_tsv
    from centatom.refine import refine_sources

    rng = np.random.default_rng(45)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    backbone = rng.choice(bases, 3_200_000)
    arrays = [(480_000, 880_000), (1_360_000, 1_840_000), (2_360_000, 2_720_000)]
    for start, end in arrays:
        backbone[start:end] = np.resize(rng.choice(bases, 171), end - start)
    path = tmp_path / "test.fa"
    path.write_bytes(b">chr\n" + backbone.tobytes() + b"\n")
    source = SequenceSource("sample", "chr", path, "chr")
    native = tmp_path / "native"
    options = dict(window_bp=20_000, coarse_flank_bp=160_000)
    refine_sources([source], native, coarse_locator="native", **options)
    candidates_path = native / "coarse_candidates.bed"
    rows = [line.split("\t") for line in candidates_path.read_text().splitlines()]
    assert [int(row[5]) for row in rows] == [1, 2, 3]
    assert all(row[0] == "chr" and row[3] == "sample/chr" and float(row[4]) >= 0.65 for row in rows)
    intervals = sorted((int(row[1]), int(row[2])) for row in rows)
    assert all(right <= next_left for (_, right), (next_left, _) in zip(intervals, intervals[1:]))
    assert all(min(end, b) - max(start, a) >= 0.75 * (end - start)
               for (a, b), (start, end) in zip(intervals, arrays))

    primary = tmp_path / "primary"
    refine_sources([source], primary, coarse_locator="native", top_candidates=1, **options)
    assert (primary / "coarse_candidates.bed").read_text().splitlines() == ["\t".join(rows[0])]
    assert (primary / "refined_centromeres.bed").read_bytes() == (native / "refined_centromeres.bed").read_bytes()
    external = tmp_path / "external"
    refine_sources([source], external, coarse_bed=candidates_path, **options)
    summary, = read_tsv(external / "refine_summary.tsv")
    assert (summary["coarse_start0"], summary["coarse_end0"]) == tuple(rows[0][1:3])


def test_fasta_whitespace_and_utf8_coordinates(tmp_path):
    from centatom.io_utils import fasta_sources, load_sequences, open_text

    fasta = tmp_path / "样本.fa.gz"
    with open_text(fasta, "wt") as handle:
        handle.write(">染色体1 description\n AC GT\tac\nN  N\n")
    sources = fasta_sources([fasta])
    assert sources[0].end0 == 8
    assert sources[0].key == "样本/染色体1"
    assert list(load_sequences(sources)) == [(sources[0], b"ACGTACNN")]


def test_conflicting_native_branches_keep_primary_and_record_offset(tmp_path):
    from centatom.io_utils import SequenceSource, load_sequences, read_tsv, write_fasta
    from centatom.refine import refine_sources

    rng = np.random.default_rng(903)

    def dna(n):
        return rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), n).tobytes()

    sat, te = dna(178), dna(45_000)
    seq = dna(600_000) + (sat * 3000)[:500_000] + dna(2_100_000) + te * 18 + dna(2_200_000)
    source = SequenceSource("sample", "chr", tmp_path / "input.fa", "chr", 500)
    write_fasta([("chr", b"N" * 500 + seq)], source.path)
    cache = {}
    refined, = refine_sources([source], tmp_path, coarse_locator="native", top_candidates=2,
                              coarse_flank_bp=280_000, sequence_cache=cache)
    row, = read_tsv(tmp_path / "refine_summary.tsv")
    assert (row["selected_mode"], row["branch_conflict"], row["alt_branch"]) == ("satellite", "1", "te")
    first, second = [line.split("\t") for line in (tmp_path / "coarse_candidates.bed").read_text().splitlines()]
    assert (first[5:], second[5:]) == (["1", "satellite"], ["2", "te"])
    assert second[1:3] == [row["alt_start0"], row["alt_end0"]]
    assert int(first[2]) < int(second[1]) < 3_600_500 < int(second[2])
    forced = refine_sequence(seq, refine_mode="satellite", coarse_locator="native", coarse_flank_bp=280_000)
    assert (refined.start0, refined.end0) == (500 + forced["start0"], 500 + forced["end0"])
    assert len(cache["sample", "chr"][1]) < len(seq)
    assert list(load_sequences([refined], cache)) == list(load_sequences([refined]))

    # A higher repeat background keeps the TE branch primary. K=1 still
    # exposes the competing array in the summary without adding a BED row.
    flank = dna(12_000)
    seq = flank * 50 + (sat * 3000)[:500_000] + flank * 175 + te * 18 + flank * 185
    te_call = refine_sequence(seq, coarse_locator="native", top_candidates=1, coarse_flank_bp=280_000)
    assert te_call["selected_mode"] == "te" and len(te_call["coarse_candidates"]) == 1
    assert te_call["branch_conflict"] == 1 and te_call["alt_branch"] == "satellite"
    assert te_call["alt_start0"] < 850_000 < te_call["alt_end0"] < te_call["start0"]


def test_flat_qc_respects_monomer_period_range_and_never_discards_a_weak_step():
    unit = np.random.default_rng(2).choice(np.frombuffer(b"ACGT", dtype=np.uint8), 178).tobytes()
    array = unit * 200
    assert refine_sequence(array)["qc_status"] == "edge_truncated"
    assert refine_sequence(array, min_period=200, max_period=200)["qc_status"] == "no_signal"
    assert refine_sequence(b"N" * 150_000, coarse_locator="native")["qc_status"] == "no_signal"
    weak = refine_sequence(array * 8, refine_mode="satellite")
    assert 0 < weak["step_contrast"] < .01 and weak["qc_status"] != "no_signal"


@pytest.mark.parametrize("length,lo,hi,step,noise,expected", [
    (2_000_000, 12, 20, .06, .10, "low_confidence"),
    (2_000_000, 12, 22, .12, .30, "low_confidence"),
    (2_000_000, 12, 20, .12, .30, "ok"),
    (1_999_999, 12, 22, .06, .10, "low_confidence"),
    (2_000_000, 12, 22, .60, .10, "ok"),
    (2_000_000, 0, 10, .06, .10, "edge_truncated"),
    (2_000_000, 0, 40, .00, .00, "no_signal"),
])
def test_te_qc_uses_step_snr_and_span_without_moving_boundaries(monkeypatch, length, lo, hi, step, noise, expected):
    from centatom import refine

    # Alternate residual signs within each segment to give exactly the requested noise SD.
    signal = np.tile([noise, -noise], 20)
    signal[lo:hi] += step
    monkeypatch.setattr(refine, "_contrast", lambda features: signal)
    monkeypatch.setattr(refine, "_fit_interval", lambda *args: (lo, hi))
    result = refine._refine_candidate(b"N" * length, refine_mode="te", fine_window_bp=0)
    assert result["qc_status"] == expected
    assert (result["start0"], result["end0"]) == (lo * 50_000, hi * 50_000)
    if noise:
        assert result["snr"] == pytest.approx(step / noise)


def test_chromosome_scale_satellite_avoids_te_qc():
    rng = np.random.default_rng(131)
    flank = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), 800_000).tobytes()
    result = refine_sequence(flank + flank[:178] * 4000 + flank, refine_mode="satellite")
    assert result["selected_mode"] == "satellite"
    assert result["qc_status"] == "ok"


@pytest.mark.parametrize("length,width,expected", [
    (499_999, 50_000, "ok"),
    (500_000, 50_000, "low_confidence"),
    (525_692, 50_000, "low_confidence"),
    (520_000, 20_000, "low_confidence"),
    (520_000, 10_000, "ok"),
])
def test_weak_scaffold_te_qc_requires_both_size_and_grid(monkeypatch, length, width, expected):
    from centatom import refine

    def weak_step(features):
        signal = np.resize([.1, -.1], len(features))
        signal[4:6] += .04
        return signal

    monkeypatch.setattr(refine, "_contrast", weak_step)
    monkeypatch.setattr(refine, "_fit_interval", lambda *args: (4, 6))
    call = refine._refine_candidate(b"N" * length, window_bp=width, refine_mode="te", fine_window_bp=0)
    assert call["qc_status"] == expected
    assert call["snr"] < .75 and call["step_contrast"] < .10


@pytest.mark.parametrize("record_bp,limit", [(750_000_000, 3), (90_000_000, 8), (2_500_000_000, 1)])
def test_refinement_inflight_limit_and_completion_order(tmp_path, monkeypatch, record_bp, limit):
    import threading

    from centatom import refine
    from centatom.io_utils import SequenceSource

    sources = [SequenceSource("S", str(i), tmp_path / "w.fa", str(i), 0, record_bp) for i in range(10)]
    barrier = threading.Barrier(limit)
    first_completed = threading.Event()
    pending = set()
    peak = 0
    ticks = []

    def records(items):
        nonlocal peak
        for i, item in enumerate(items):
            pending.add(i)
            peak = max(peak, len(pending))
            yield item, bytes([i]) * 20

    def analyze(seq, **kwargs):
        i = seq[0]
        if i < limit:
            barrier.wait(timeout=5)
        if i == 0 and limit > 1:
            assert first_completed.wait(5)
        return {"start0": 5, "end0": 15, "index": i}

    def advance(done, total):
        ticks.append((done, total))
        first_completed.set()
        pending.pop()

    monkeypatch.setattr(refine, "load_sequences", records)
    monkeypatch.setattr(refine, "refine_sequence", analyze)
    cache = {}
    result = list(refine._refined_records(sources, 8, {}, {}, cache, set(), advance))
    assert peak == limit
    assert [s for s, _ in result] == sources
    assert [r["index"] for _, r in result] == list(range(10))
    assert ticks == [(i, 10) for i in range(1, 11)]
    assert cache == {("S", str(i)): (5, bytes([i]) * 10) for i in range(10)}


def test_refine_sources_progress_keeps_serial_output_order(tmp_path):
    from centatom.io_utils import fasta_sources, read_tsv, write_fasta
    from centatom.refine import refine_sources

    path = tmp_path / "chromosomes.fa"
    write_fasta([(c, b"ACGT" * 10000) for c in ("Chr2", "Chr10", "Chr1")], path)
    sources = fasta_sources([path])[::-1]
    progress = []
    reference = refine_sources(sources, tmp_path / "serial", threads=1)
    parallel = refine_sources(sources, tmp_path / "parallel", threads=14,
                              progress_callback=lambda i, n: progress.append((i, n)))
    assert parallel == reference
    assert progress == [(1, 3), (2, 3), (3, 3)]
    assert [r["chrom"] for r in read_tsv(tmp_path / "parallel/refine_summary.tsv")] == [s.chrom for s in sources]
    assert (tmp_path / "serial/refined_centromeres.bed").read_bytes() == (
        tmp_path / "parallel/refined_centromeres.bed").read_bytes()


def _refine_outputs(out):
    from centatom.io_utils import read_tsv

    rows = read_tsv(out / "refine_summary.tsv")
    for row in rows:
        for field in ("locator_seconds", "refine_seconds", "runtime_sec"):
            del row[field]
    return rows, [(out / name).read_bytes() for name in (
        "refined_centromeres.bed", "coarse_candidates.bed",
        "window_profiles.tsv.gz", "coarse_window_profiles.tsv.gz",
    )]


def _clear_refine_memory():
    from centatom import io_utils, refine

    refine._SCAN_CACHE.clear()
    refine._CANDIDATE_CACHE.clear()
    io_utils._cached_index.cache_clear()


def test_cross_mode_cache_matches_cold_outputs_and_avoids_full_reads(tmp_path, monkeypatch):
    from centatom import io_utils as io, refine

    rng = np.random.default_rng(123)
    dna = np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(4, size=6_400_000, dtype=np.uint8)].tobytes()
    te = dna[:2_400_000] + dna[800_000:845_000] * 16 + dna[3_120_000:]
    sat = dna[:3_000_000] + (dna[:178] * 4000)[:700_000] + dna[3_700_000:]
    path = tmp_path / "genome.fa"
    io.write_fasta([("Chr1", te), ("Chr2", sat)], path)

    def run(mode, out, **kw):
        sources = io.fasta_sources([path], cache_dir=out / ".centatom_cache")
        refine.refine_sources(sources, out, coarse_locator="native", coarse_flank_bp=250_000,
                              refine_mode=mode, threads=2, **kw)
        return _refine_outputs(out)

    expected = {}
    for mode in ("auto", "te", "satellite"):
        _clear_refine_memory()
        expected[mode] = run(mode, tmp_path / mode)
    assert [r["selected_mode"] for r in expected["auto"][0]] == ["te", "satellite"]

    _clear_refine_memory()
    out = tmp_path / "rerun"
    assert run("auto", out) == expected["auto"]
    reads = []
    original = io._read_interval

    def trace(handle, entry, start, end):
        reads.append((entry.name, start, end))
        return original(handle, entry, start, end)

    def forbidden(*args, **kwargs):
        pytest.fail("recomputed a cached scan")

    monkeypatch.setattr(io, "_read_interval", trace)
    monkeypatch.setattr(io, "_scan_fasta", forbidden)
    monkeypatch.setattr(refine, "_locator_redundancy", forbidden)
    monkeypatch.setattr(refine, "_te_profile", forbidden)
    _clear_refine_memory()
    assert run("te", out) == expected["te"]
    row = expected["te"][0][1]
    assert reads == [("Chr2", int(row["candidate_start0"]), int(row["candidate_end0"]))]
    assert reads[0][2] - reads[0][1] < len(sat)
    assert run("satellite", out) == expected["satellite"]
    reads.clear()
    monkeypatch.setattr(refine, "_refine_candidate", forbidden)
    fresh = tmp_path / "other"
    for directory in (fresh, out):
        for mode in ("auto", "te", "satellite", "auto"):
            if directory == out:
                _clear_refine_memory()
            assert run(mode, directory) == expected[mode]
    assert not reads
    windows = {}
    assert run("auto", fresh, sequence_cache=windows) == expected["auto"]
    assert len(reads) == 2
    for record, left, right in reads:
        seq = te if record == "Chr1" else sat
        assert right - left < len(seq)
        assert windows["genome", record] == (left, seq[left:right])


def test_satellite_first_reuses_compact_scan_and_isolates_arrays(tmp_path, monkeypatch):
    from centatom import io_utils as io, refine

    rng = np.random.default_rng(908)
    seq = np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(4, size=8_000_000, dtype=np.uint8)].tobytes()
    seq = seq[:3_960_000] + (seq[:178] * 500)[:80_000] + seq[4_040_000:]
    path = tmp_path / "compact.fa"
    io.write_fasta([("chr", b"N" * 153 + seq)], path)
    src = io.SequenceSource("s", "chr", path, "chr", 153, len(seq) + 153)
    cache = tmp_path / "cache"

    def call(mode):
        lazy = refine._SourceSequence(src, (cache,))
        return refine.refine_sequence(lazy, coarse_locator="native", coarse_flank_bp=200_000, refine_mode=mode)

    first = call("satellite")
    assert first["locator_window_bp"] == 20_000
    assert not list(cache.glob("te-*.npz"))
    starts = first["starts"].copy()
    raw = first["coarse_profile"]["redundancy"].copy()
    first["starts"][:] = -1
    first["coarse_profile"]["redundancy"][:] = -1
    monkeypatch.setattr(refine, "_locator_redundancy", lambda *a: pytest.fail("repeated tandem scan"))
    second = call("auto")
    assert second["selected_mode"] == "satellite"
    np.testing.assert_array_equal(second["starts"], starts)
    np.testing.assert_array_equal(second["coarse_profile"]["redundancy"], raw)
    assert len(list(cache.glob("te-*.npz"))) == 1
    _clear_refine_memory()
    monkeypatch.setattr(refine, "load_sequences", lambda *a: pytest.fail("read chromosome on disk hit"))
    third = call("auto")
    np.testing.assert_array_equal(third["starts"], starts)
    np.testing.assert_array_equal(third["coarse_profile"]["redundancy"], raw)


def test_refine_cache_invalidates_parameters_source_and_corrupt_entry(tmp_path, monkeypatch):
    import os
    from centatom import io_utils as io, refine

    path = tmp_path / "source.fa"
    path.write_bytes(b">chr\n" + b"ACGT" * 50_000)
    out = tmp_path / "run"
    counts = [0, 0]

    def count(fn, index):
        def measured(*args, **kw):
            counts[index] += 1
            return fn(*args, **kw)
        return measured

    monkeypatch.setattr(refine, "_locator_redundancy", count(refine._locator_redundancy, 0))
    monkeypatch.setattr(refine, "_refine_candidate", count(refine._refine_candidate, 1))

    def run(**kw):
        return refine.refine_sources(io.fasta_sources([path]), out, coarse_locator="native", refine_mode="te", **kw)

    run()
    run()
    assert counts == [1, 1]
    cache = out / ".centatom_cache"
    _clear_refine_memory()
    next(cache.glob("candidate-*.npz")).write_bytes(b"truncated")
    run()
    assert counts == [1, 2]
    run(window_bp=10_000)
    assert counts == [1, 3]
    run(min_period=100)
    assert counts == [2, 4]
    stamp = path.stat().st_mtime_ns
    path.write_bytes(b">chr\n" + b"N" * 200_000)
    os.utime(path, ns=(stamp + 2_000_000_000,) * 2)
    assert run()[0].qc_status == "no_signal"
    assert counts == [3, 5]
    path.write_bytes(b">chr\n" + b"T" * 210_000)
    os.utime(path, ns=(stamp + 2_000_000_000,) * 2)
    run()
    assert counts == [4, 6]


def test_cached_gzip_and_bed_skip_sequence_stream(tmp_path, monkeypatch):
    from centatom import io_utils as io, refine

    path = tmp_path / "input.fa.gz"
    io.write_fasta([("chr1", b"ACTG" * 50_000), ("chr2", b"CTGA" * 50_000)], path)
    bed = tmp_path / "intervals.bed"
    bed.write_text("chr1\t20000\t100000\nchr2\t70000\t110000\n")
    out = tmp_path / "calls"
    cache = out / ".centatom_cache"

    def run():
        refine.refine_sources(io.fasta_sources([path], cache_dir=cache), out, coarse_bed=bed, coarse_flank_bp=1000)
        return _refine_outputs(out)

    expected = run()
    _clear_refine_memory()
    monkeypatch.setattr(io, "_scan_fasta", lambda *a, **kw: pytest.fail("decompressed cached input"))
    assert run() == expected
