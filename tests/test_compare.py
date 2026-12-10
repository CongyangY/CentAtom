import csv
import gzip

import numpy as np
import pytest

from centatom.compare import METHODS, StateMass, compare_atoms, exact_partial_flow, within_cluster_flow


def _states(mass, div, integrity):
    return StateMass(*(np.array(values, dtype=float) for values in (mass, div, integrity)))


def test_exact_partial_flow_capacities_and_certificate():
    source = _states([0.3, 0.7], [0.0, 0.04], [1, 1])
    target = _states([0.4, 0.6], [0.0, 0.02], [1, 1])
    flow = exact_partial_flow(source, target)
    assert flow.value == pytest.approx(0.32)
    assert flow.transported == pytest.approx(1)
    assert flow.creation == pytest.approx(0)
    assert flow.destruction == pytest.approx(0)
    assert flow.residual < 1e-9
    assert flow.gap < 1e-9
    assert flow.source == pytest.approx(flow.transported + flow.destruction, abs=1e-9)
    assert flow.target == pytest.approx(flow.transported + flow.creation, abs=1e-9)
    assert exact_partial_flow(target, source).value == pytest.approx(flow.value)


def test_no_false_turnover_from_two_percent_drift_and_no_cross_cluster_transport():
    stable = _states([0.8], [0.09], [1])
    drifted = _states([0.8], [0.11], [0.5])
    moved = _states([0.2], [0.12], [1])
    flows = within_cluster_flow({"shared": stable, "source_only": moved},
                                {"shared": drifted, "target_only": moved})
    shared = flows["shared"]
    assert shared.value == pytest.approx(0.8 * (0.02 / 0.05 + 0.25))
    assert shared.transported == pytest.approx(0.8)
    assert shared.creation == shared.destruction == 0
    assert flows["source_only"].transported == flows["target_only"].transported == 0
    assert flows["source_only"].destruction == flows["target_only"].creation == 0.2
    assert flows["source_only"].destruction_div_mass == pytest.approx(0.2 * 0.12)
    assert flows["target_only"].creation_div_mass == pytest.approx(0.2 * 0.12)
    assert max(f.gap for f in flows.values()) < 1e-9
    assert max(f.residual for f in flows.values()) < 1e-9


def test_cost_at_or_above_threshold_is_unmatched():
    source = _states([0.2, 0.3], [0.0, 0.11], [1, 1])
    target = _states([0.4, 0.1], [0.05, 0.31], [1, 1])
    flow = exact_partial_flow(source, target)
    assert flow.transported == 0
    assert flow.creation == flow.destruction == 0.5
    assert flow.value == flow.dual == 0.5


def test_compare_outputs_symmetric_distances_and_gene_order(tmp_path):
    atomize = tmp_path / "atomize"
    atom_dir = atomize / "atoms"
    atom_dir.mkdir(parents=True)
    data = {"A": (1000, 0.05), "B": (2000, 0.05), "C": (4000, 0.05)}
    summary = "sample\tchrom\tcore_bp\tassigned_bp\n"
    for sample, (bp, div) in data.items():
        summary += f"{sample}\t2A\t10000\t{bp}\n"
        with gzip.open(atom_dir / f"{sample}_2A.atoms.tsv.gz", "wt") as handle:
            handle.write("sample\tchrom\tbp\tcluster\tdiv_jc\tintegrity\n")
            handle.write(f"{sample}\t2A\t{bp}\tcl1\t{div}\t1\n")
    (atomize / "atomize_summary.tsv").write_text(summary)
    gold = tmp_path / "gold.npz"
    order = ["C", "A", "B"]
    mass_order = np.array([data[sample][0] for sample in order], dtype=float)
    distance = np.abs(mass_order[:, None] - mass_order[None, :])
    np.savez(gold, samples=order, chromosomes=["2A"], D_gene_chr=distance[None, :, :])
    outdir = tmp_path / "compare"
    stats = compare_atoms(atomize, outdir, reference_samples="A,B", gene_dist=gold)
    assert stats["pairs"] == 3
    assert stats["max_mass_residual_mb"] < 1e-9
    assert stats["max_duality_gap"] < 1e-9
    with np.load(outdir / "distance_matrices.npz") as got:
        assert got["core_ids"].tolist() == ["A", "B", "C"]
        for method in METHODS:
            matrix = got[method]
            assert np.array_equal(matrix, matrix.T)
            assert np.all(matrix >= 0)
            assert np.all(np.diag(matrix) == 0)
        np.testing.assert_allclose(got[METHODS[0]][0], [0, 0.001, 0.003])
        np.testing.assert_array_equal(got[METHODS[1]], np.zeros((3, 3)))
        np.testing.assert_allclose(got[METHODS[2]], got[METHODS[0]] / 2)
    with (outdir / "mantel_vs_gene.tsv").open() as handle:
        rows = {row["method"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert float(rows[METHODS[0]]["mantel_r"]) == pytest.approx(1)
    assert float(rows[METHODS[2]]["spearman_rho"]) == pytest.approx(1)
    assert rows[METHODS[1]]["mantel_r"] == ""
    for method in METHODS:
        assert (outdir / "trees" / f"{method}.nwk").read_text().endswith(";\n")
        assert (outdir / "trees" / f"{method}.nj.nwk").read_text().endswith(";\n")
    with (outdir / "turnover_by_sample.tsv").open() as handle:
        rows = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert float(rows["C"]["Source_TE_Mb"]) == pytest.approx(0.0015)
    assert float(rows["C"]["Creation_Mb"]) == pytest.approx(0.0025)
    assert rows["A"]["dominant_destruction_cluster"] == "cl1"
    assert float(rows["A"]["dominant_destruction_mb"]) == pytest.approx(0.0005)
    assert rows["C"]["dominant_creation_cluster"] == "cl1"
    assert float(rows["C"]["dominant_creation_mb"]) == pytest.approx(0.0025)
    with (outdir / "turnover_by_cluster_age.tsv").open() as handle:
        ages = {(row["sample"], row["cluster"], row["age_band"]): row
                for row in csv.DictReader(handle, delimiter="\t")}
    mid = ages["C", "cl1", "mid_0.03_0.08"]
    assert float(mid["Source_Mb"]) == pytest.approx(0.0015)
    assert float(mid["Target_Mb"]) == pytest.approx(0.0040)
    assert float(mid["Net_Change_Mb"]) == pytest.approx(0.0025)


def test_age_bands_include_the_upper_boundary_in_young_and_mid():
    from centatom.compare import _cluster_age_mass

    values = {"cl1": [(100, 0.03, 1), (120, 0.031, 1), (140, 0.08, 1), (170, 0.081, 1)]}
    np.testing.assert_allclose(_cluster_age_mass(values)["cl1"], np.array([100,260,170])/1e6)


def test_compare_ignores_stale_atom_files(tmp_path):
    atomize = tmp_path / "atomize"
    atom_dir = atomize / "atoms"
    atom_dir.mkdir(parents=True)
    summary = "sample\tchrom\tcore_bp\tassigned_bp\n"
    for sample, bp in (("A", 1000), ("B", 2000)):
        summary += f"{sample}\t2A\t10000\t{bp}\n"
        with gzip.open(atom_dir / f"{sample}_2A.atoms.tsv.gz", "wt") as handle:
            handle.write("sample\tchrom\tbp\tcluster\tdiv_jc\tintegrity\n")
            handle.write(f"{sample}\t2A\t{bp}\tcl1\t0.05\t1\n")
    (atomize / "atomize_summary.tsv").write_text(summary)

    # Leftover atom file from a previous run should be completely ignored
    with gzip.open(atom_dir / "ghost_Chr9.atoms.tsv.gz", "wt") as handle:
        handle.write("sample\tchrom\tbp\tcluster\tdiv_jc\tintegrity\n")
        handle.write("ghost\tChr9\t500\tcl1\t0.01\t1\n")

    outdir = tmp_path / "compare_clean"
    compare_atoms(atomize, outdir)
    assert (outdir / "pairwise_distances.tsv").is_file()
