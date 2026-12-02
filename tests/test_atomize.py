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
