import numpy as np
from PIL import Image
import pytest

from centatom import plot as plot_module
from centatom.io_utils import write_tsv
from centatom.plot import _boundary_metrics, _read_atoms, plot_results


def _tsv(directory, name, rows):
    fields = list(rows[0])
    write_tsv(directory / name, fields, rows)


def test_plot_emits_all_five_families_as_300_dpi_png_and_pdf(tmp_path, monkeypatch):
    atomize_dir = tmp_path / "atomize"
    compare_dir = tmp_path / "compare"
    refine_dir = tmp_path / "refine"
    output = tmp_path / "plots"
    for directory in (atomize_dir / "atoms", compare_dir, refine_dir):
        directory.mkdir(parents=True)

    summary, refinement, windows, turnover, ages = [], [], [], [], []
    for index, sample in enumerate(("Ref", "SampleB", "SampleC")):
        chrom = "2A"
        key = {"sample": sample, "chrom": chrom}
        rep_bp = 150_000 if index == 2 else 80_000
        summary.append(dict(key, start0=50_000, end0=250_000, core_bp=200_000,
                            assigned_bp=50_000 + rep_bp + 200 * (index == 0)))
        refinement.append(dict(
            key, start0=0, end0=300_000, refined_start0=50_000, refined_end0=250_000,
            method="changepoint" if index else "threshold", coarse_start0=50_000, coarse_end0=200_000,
        ))
        for i, score in enumerate((0.11, 0.56, 0.85, 0.84, 0.62, 0.18)):
            if index:
                score *= 5  # Changepoint profiles need not lie within [0, 1].
            windows.append(dict(
                key, start0=i * 50_000, end0=(i + 1) * 50_000,
                score=score, smoothed_score=score, threshold="" if index else 0.51,
                segment_mean=(1.15 if i in (0, 5) else 2.42) if index else "",
            ))
        atoms = [
            dict(key, start0=50_000, end0=100_000, bp=50_000, div_jc=0.02 + index * 0.01,
                 cluster="C01", channel="SAT", known_family=""),
            dict(key, start0=100_000, end0=100_000 + rep_bp, bp=rep_bp, div_jc=0.07 + index * 0.01,
                 cluster="C02", channel="REP", known_family="RLG_famc8.3"),
        ]
        if index == 0:
            atoms.append(dict(key, start0=180_000, end0=180_200, bp=200, div_jc=3.2,
                              cluster="C02", channel="REP", known_family="other"))
        _tsv(atomize_dir / "atoms", f"{sample}_{chrom}.atoms.tsv.gz", atoms)
        turnover.append(dict(
            key, Reference="Ref", Source_TE_Mb=0.13, Target_TE_Mb=(50_000 + rep_bp) / 1_000_000,
            Transported_Mb=0.13 - index * 0.02,
            Creation_Mb=index * 0.02 + (rep_bp - 80_000) / 1_000_000, Destruction_Mb=index * 0.02,
            dominant_creation_cluster="C02" if index else "", dominant_creation_mb=index * 0.02,
            dominant_destruction_cluster="C01" if index else "", dominant_destruction_mb=index * 0.01,
        ))
        for band, value, cluster in (("young_le_0.03", -0.01, "C01"),
                                     ("mid_0.03_0.08", 0.01, "C02"), ("old_gt_0.08", 0.02, "C02")):
            ages.append(dict(key, Reference="Ref", age_band=band, Source_Mb=0.05, Target_Mb=0.05 + value,
                             Net_Change_Mb=value, cluster=cluster))
    _tsv(atomize_dir, "atomize_summary.tsv", summary)
    _tsv(refine_dir, "refine_summary.tsv", refinement)
    _tsv(refine_dir, "window_profiles.tsv.gz", windows)
    _tsv(compare_dir, "turnover_by_sample.tsv", turnover)
    _tsv(compare_dir, "turnover_by_cluster_age.tsv", ages)

    labels = np.array(["Ref", "SampleB", "SampleC", "Outside-selected-chromosomes"])
    distance_matrix = np.array([[0, 0.06, 0.12], [0.06, 0, 0.03], [0.12, 0.03, 0]])
    full_distance = np.pad(distance_matrix, ((0, 1), (0, 1)), constant_values=0.1)
    full_distance[-1, -1] = 0
    np.savez(compare_dir / "distance_matrices.npz", core_ids=labels,
             core_chromosomes=["2A", "2A", "2A", "1B"], div_hist_abs_l1=full_distance)
    mantel, mantel_pairs = [], []
    for method, coefficient in (("div_hist_abs_l1", 0.34), ("within_cluster_tv_partial_abs", 0.61)):
        key = {"chrom": "2A", "method": method, "gold": "D_gene_chr"}
        mantel.append(dict(key, mantel_r=coefficient, spearman_rho=coefficient, mantel_p=0.10))
        for i, j in ((0, 1), (0, 2), (1, 2)):
            mantel_pairs.append(dict(
                key, gene_distance=0.2 + 0.3 * i + 0.5 * j,
                centatom_distance=distance_matrix[i][j],
            ))
    _tsv(compare_dir, "mantel_vs_gene.tsv", mantel)
    _tsv(compare_dir, "mantel_pairs.tsv", mantel_pairs)
    bed = tmp_path / "truth.bed"
    bed.write_text("Ref/2A\t51000\t243000\n", encoding="utf-8")

    _, _, labels = _read_atoms(atomize_dir, {"2A"})
    assert labels == {"C01": "C01 (SAT)", "C02": "C02 (RLG_famc8.3)"}
    assert _boundary_metrics((50_000, 250_000), (51_000, 243_000)) == pytest.approx((0.96, 2.0833333))

    save = plot_module._save

    def verify_rendered_axes(fig, output, stem):
        if stem == "fig1_age_landscape":
            assert fig.axes[0].get_ylim()[1] > 0.15
            for tick, label in zip(fig.axes[0].get_xticks(), fig.axes[0].get_xticklabels()):
                if not label.get_text().startswith("≥"):
                    assert float(label.get_text()) == pytest.approx(tick)
        if stem == "fig3_turnover_flux":
            assert any(ax.get_title(loc="left") == "Top loss (−Mb)" for ax in fig.axes)
            assert any(ax.get_title(loc="left") == "Top gain (+Mb)" for ax in fig.axes)
        if stem == "fig5_spatial_age_gradient":
            assert len(fig.axes) == 2
        if stem == "fig2_distance_and_tree":
            assert {tick.get_text() for tick in fig.axes[1].get_xticklabels()} == {"Ref", "SampleB", "SampleC"}
        return save(fig, output, stem)

    monkeypatch.setattr(plot_module, "_save", verify_rendered_axes)
    assert plot_results(atomize_dir, compare_dir, output,
                        refine_dir=refine_dir, truth_bed=bed, chromosomes="2A") == output

    figures = [
        "fig1_age_landscape", "fig2_distance_and_tree", "fig3_turnover_flux",
        "fig4_spatial_refinement", "fig5_spatial_age_gradient", "fig6_repeat_architecture",
    ]
    for table in ("recent_burst_summary.tsv", "spatial_age_bins.tsv", "spatial_age_center_edge.tsv"):
        assert (output / table).stat().st_size > 100
    assert len(list(output.iterdir())) == 16
    assert not (output / "locus_portraits").exists()  # No FASTAs on disk -> must not fabricate portraits!
    assert not (output / "pangenome_synteny").exists()
    guide = (output / "FIGURE_GUIDE.md").read_text(encoding="utf-8")
    assert all(term in guide for term in ("图表导读", "TV-partial", "Relative boundary error", "div_hist_unit_l1", "Wilcoxon"))
    for name in figures:
        with Image.open(output / f"{name}.png") as image:
            assert image.width > 1000 and image.height > 450
            assert all(abs(dpi - 300) < 0.1 for dpi in image.info["dpi"])
            assert image.convert("L").getextrema()[0] < 130
        pdf = (output / f"{name}.pdf").read_bytes()
        assert pdf.startswith(b"%PDF-") and len(pdf) > 4000
        assert b"/Subtype /Image" not in pdf


def test_divergence_bins_allocate_crossings_and_thresholds():
    atoms = [
        (0, 8, 8, 0.03, "SAT_C_001", "SAT"),
        (8, 13, 5, 0.08, "REP_C_001", "REP"),
        (17, 20, 3, 0.09, "SAT_C_001", "SAT"),
    ]
    mass, numer, top = plot_module._binned_atoms(atoms, np.arange(0, 25, 5), top_cluster="SAT_C_001")
    np.testing.assert_array_equal(mass[0, 0], [5, 3, 0, 0])
    np.testing.assert_array_equal(mass[1, 1], [0, 2, 3, 0])
    np.testing.assert_array_equal(mass[0, 2], [0, 0, 0, 3])
    np.testing.assert_array_equal(top[0], [5, 3, 0, 3])
    assert mass.sum() == sum(a[2] for a in atoms)
    assert numer.sum() == pytest.approx(sum(a[2] * a[3] for a in atoms))


def test_balanced_cross_chromosome_turnover_retains_opposite_age_band_changes(tmp_path):
    _tsv(tmp_path, "turnover_by_cluster_age.tsv", [
        dict(sample="Sample", chrom="Chr1", cluster="SAT_C_001", age_band="young_le_0.03", Net_Change_Mb=0.22),
        dict(sample="Sample", chrom="Chr2", cluster="SAT_C_001", age_band="young_le_0.03", Net_Change_Mb=-0.22),
    ])
    groups, changes = plot_module._age_change_matrix(tmp_path, {("Sample", "Chr1"), ("Sample", "Chr2")})
    assert groups == ["Chr1", "Chr2"]
    assert changes[0][0] == "SAT_C_001"
    np.testing.assert_array_equal(changes[0][1], [0.22, 0.0, 0.0, -0.22, 0.0, 0.0])


def test_single_genome_vs_pangenome_manuscript_suites_and_mode_guardrails(tmp_path):
    from pathlib import Path
    from centatom import cli

    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(qdata.glob("*.fa.gz"))
    assert len(fastas) >= 2

    # 1. Single-genome run: MUST emit locus_portraits + fig6, MUST NOT emit fig2/fig3/pangenome_synteny!
    single_out = tmp_path / "single_run"
    assert cli.main(["run", "--fasta", str(fastas[0]), "--threads", "2", "--outdir", str(single_out)]) == 0
    s_plot = single_out / "plot"
    assert (s_plot / "fig1_age_landscape.pdf").is_file()
    assert (s_plot / "fig4_spatial_refinement.pdf").is_file()
    assert (s_plot / "fig5_spatial_age_gradient.pdf").is_file()
    assert (s_plot / "fig6_repeat_architecture.pdf").is_file()
    assert (s_plot / "fig6b_monomer_periodicity.pdf").is_file()
    assert any((s_plot / "locus_portraits").glob("portrait_*.pdf"))
    assert not (s_plot / "fig2_distance_and_tree.pdf").exists()
    assert not (s_plot / "fig3_turnover_flux.pdf").exists()
    assert not (s_plot / "pangenome_synteny").exists()

    # 2. Multi-sample pangenome run on homologous Chr1: MUST emit fig2, fig3, AND pangenome_synteny/synteny_Chr1!
    manifest = tmp_path / "pan_manifest.tsv"
    manifest.write_text(
        "sample\tchrom\tfasta_path\n"
        f"accA\tChr1\t{fastas[0]}\n"
        f"accB\tChr1\t{fastas[1]}\n",
        encoding="utf-8",
    )
    pan_out = tmp_path / "pan_run"
    assert cli.main(["run", "--manifest", str(manifest), "--threads", "2", "--outdir", str(pan_out)]) == 0
    p_plot = pan_out / "plot"
    assert (p_plot / "fig2_distance_and_tree.pdf").is_file()
    assert (p_plot / "fig3_turnover_flux.pdf").is_file()
    assert (p_plot / "fig6_repeat_architecture.pdf").is_file()
    assert (p_plot / "pangenome_synteny" / "synteny_Chr1.pdf").is_file()
    assert (p_plot / "pangenome_synteny" / "synteny_Chr1.png").is_file()


def test_plot_formats_and_portrait_flags(tmp_path):
    from pathlib import Path
    from centatom import cli

    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(qdata.glob("*.fa.gz"))
    run_out = tmp_path / "base_run"
    assert cli.main(["run", "--fasta", str(fastas[0]), "--threads", "2", "--outdir", str(run_out)]) == 0

    atom_dir = run_out / "atomize"
    comp_dir = run_out / "compare"
    ref_dir = run_out / "refine"

    svg_png_out = tmp_path / "plot_svg_png"
    plot_module.plot_results(
        atom_dir, comp_dir, svg_png_out, refine_dir=ref_dir, formats=("png", "svg")
    )
    assert (svg_png_out / "fig1_age_landscape.svg").is_file()
    assert (svg_png_out / "fig1_age_landscape.png").is_file()
    assert not (svg_png_out / "fig1_age_landscape.pdf").exists()
    assert (svg_png_out / "fig6_repeat_architecture.svg").is_file()
    assert any((svg_png_out / "locus_portraits").glob("portrait_*.svg"))

    no_port_out = tmp_path / "plot_no_portraits"
    plot_module.plot_results(
        atom_dir, comp_dir, no_port_out, refine_dir=ref_dir, locus_portraits=False
    )
    assert not (no_port_out / "locus_portraits").exists()

    with pytest.raises(ValueError, match="Unsupported figure format"):
        plot_module.plot_results(atom_dir, comp_dir, tmp_path / "plot_bad", formats=("bogus",))

    cli_svg_out = tmp_path / "plot_cli_svg"
    assert cli.main([
        "plot",
        "--atomize-dir", str(atom_dir),
        "--compare-dir", str(comp_dir),
        "--refine-dir", str(ref_dir),
        "--figure-formats", "svg",
        "--no-locus-portraits",
        "--outdir", str(cli_svg_out),
    ]) == 0
    assert (cli_svg_out / "fig1_age_landscape.svg").is_file()
    assert not (cli_svg_out / "fig1_age_landscape.png").exists()
    assert not (cli_svg_out / "fig1_age_landscape.pdf").exists()
    assert not (cli_svg_out / "locus_portraits").exists()


def test_lag_ticks_are_genomic_distances():
    from centatom.plot_manuscript import _set_lag_ticks

    fig, ax = plot_module.plt.subplots()
    _set_lag_ticks(ax, 18.0)
    assert ax.get_ylabel() == "Lag (Mb)"
    values = [float(t.get_text()) for t in ax.get_yticklabels()]
    np.testing.assert_allclose(values, 2 * ax.get_yticks())
    assert values[-1] == 18
    plot_module.plt.close(fig)


@pytest.mark.parametrize("count", [2, 3])
def test_undefined_mantel_compare_and_plot(tmp_path, count):
    from centatom.compare import compare_atoms

    atomize = tmp_path / "atomize"
    compare = tmp_path / "compare"
    (atomize / "atoms").mkdir(parents=True)
    names = ["A", "B", "C"][:count]
    summary = []
    for name in names:
        key = dict(sample=name, chrom="Chr1", start0=0, end0=10000)
        summary.append(dict(key, core_bp=10000, assigned_bp=10000))
        _tsv(atomize / "atoms", f"{name}_Chr1.atoms.tsv.gz", [
            dict(key, bp=10000, cluster="C1", channel="REP", div_jc=.01, integrity=1)
        ])
    _tsv(atomize, "atomize_summary.tsv", summary)
    gold = tmp_path / "gold.npz"
    np.savez(gold, samples=names, distance=1 - np.eye(count))
    compare_atoms(atomize, compare, gene_dist=gold)
    output = plot_results(atomize, compare, tmp_path / "plots", formats="svg")
    svg = (output / "fig2_distance_and_tree.svg").read_text(encoding="utf-8")
    assert "Mantel r = NA" in svg and "Permutation p = NA" in svg and f"n = {count}" in svg
    assert np.isnan(plot_module._mantel_number("unavailable"))
    compare_atoms(atomize, compare)
    assert not (compare / "mantel_pairs.tsv").exists()
    assert not (compare / "mantel_vs_gene.tsv").exists()


def test_triangle_vertices_and_colors_match_scalar_geometry():
    from centatom.plot_manuscript import _triangle_cells

    edges = np.array([2., 2.1, 2.2, 2.235])
    sim = np.array([[.1, .3, .14], [.3, 0., .4], [.14, .4, .2]], dtype=np.float32)
    polys, values = _triangle_cells(edges, sim, .2)
    expected, colors = [], []
    for i in range(3):
        for j in range(i, 3):
            if float(sim[i, j]) <= .12:
                continue
            corners = [(i, j), (i, j + 1), (i + 1, j + 1), (i + 1, j)]
            expected.append([(.5 * (edges[a] + edges[b]), max(0., .5 * (edges[b] - edges[a]))) for a, b in corners])
            colors.append(float(sim[i, j]))
    np.testing.assert_array_equal(polys, expected)
    np.testing.assert_array_equal(values, colors)


def test_spatial_refinement_paginates_large_cohorts(tmp_path, monkeypatch):
    from matplotlib import pyplot as plt

    cores = {("plant", f"chr{i}"): [] for i in range(25)}
    pages = {}

    def capture(fig, output, stem):
        assert fig.get_figheight() < 17
        pages[stem] = [ax.get_title(loc="left") for ax in fig.axes if ax.get_title(loc="left")]
        plt.close(fig)

    monkeypatch.setattr(plot_module, "_save", capture)
    plot_module._spatial_figure(cores, dict.fromkeys(cores, (0, 200_000)), None, None, tmp_path)
    assert list(pages) == ["fig4_spatial_refinement_p1", "fig4_spatial_refinement_p2"]
    assert [len(titles) for titles in pages.values()] == [24, 1]
    assert pages["fig4_spatial_refinement_p2"] == ["A. chr24"]
