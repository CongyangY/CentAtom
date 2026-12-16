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
            selected_mode="te", snr=6.8, qc_status="low_confidence" if index == 1 else "ok",
            method="changepoint" if index else "threshold", coarse_start0=50_000, coarse_end0=200_000,
        ))
        for i, score in enumerate((0.11, 0.56, 0.85, 0.84, 0.62, 0.18)):
            if index:
                score *= 5  # Changepoint profiles need not lie within [0, 1].
            windows.append(dict(
                key, start0=i * 50_000, end0=(i + 1) * 50_000,
                score=score, smoothed_score=score, threshold="" if index else 0.51,
                redundancy=0.15 + 0.02 * i,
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
        if stem == "fig4_spatial_refinement":
            assert any("[te, low confidence]" in ax.get_title(loc="left") for ax in fig.axes)
        if stem == "fig5_spatial_age_gradient":
            assert len(fig.axes) == 2
        if stem == "fig2_distance_and_tree":
            assert {tick.get_text() for tick in fig.axes[1].get_xticklabels()} == {"Ref", "SampleB", "SampleC"}
        return save(fig, output, stem)

    monkeypatch.setattr(plot_module, "_save", verify_rendered_axes)
    assert plot_results(atomize_dir, compare_dir, output,
                        refine_dir=refine_dir, truth_bed=bed, chromosomes="2A") == output

    figures = [
        "fig0_whole_chrom_scan", "fig1_age_landscape", "fig2_distance_and_tree", "fig3_turnover_flux",
        "fig4_spatial_refinement", "fig5_spatial_age_gradient", "fig6_repeat_architecture",
    ]
    for table in ("recent_burst_summary.tsv", "spatial_age_bins.tsv", "spatial_age_center_edge.tsv"):
        assert (output / table).stat().st_size > 100
    assert len(list(output.iterdir())) == 18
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
    assert (s_plot / "fig0_whole_chrom_scan.pdf").is_file()
    assert not (s_plot / "fig6c_signal_track_overview.png").exists()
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
    assert (cli_svg_out / "fig0_whole_chrom_scan.svg").is_file()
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


def test_synteny_totals_clear_the_divergence_overflow_bar(tmp_path, monkeypatch):
    from centatom import plot_manuscript as manuscript

    fasta = tmp_path / "chr.fa"
    fasta.write_bytes(b">Chr08\n" + b"ACGT" * 450_000)
    lengths = {"A": 1_229_266, "B": 1_794_728}
    _tsv(tmp_path, "core_manifest.tsv", [
        dict(sample=s, chrom="Chr08", fasta_path=fasta, start0=0, end0=n) for s, n in lengths.items()])
    np.savez(tmp_path / "distance_matrices.npz", core_ids=list(lengths), div_hist_abs_l1=[[0, 1], [1, 0]])
    cores = {(s, "Chr08"): [(0, n, n, 0.15, "S", "SAT")] for s, n in lengths.items()}
    extents = {(s, "Chr08"): (0, n) for s, n in lengths.items()}
    totals = []

    def capture(fig, stem, formats):
        fig.canvas.draw()
        ax = fig.axes[2]
        overflow = [bar for bar in ax.patches if bar.get_x() > 0.10 and bar.get_height() > 0]
        assert len(overflow) == 2
        for label in ax.texts:
            if label.get_text().endswith(" Mb"):
                totals.append(label.get_text())
                assert label.get_bbox_patch().get_window_extent().x1 < overflow[0].get_window_extent().x0
        manuscript.plt.close(fig)

    monkeypatch.setattr(manuscript, "_save_pub", capture)
    manuscript.render_pangenome_synteny_if_applicable(
        cores, extents, {}, tmp_path / "atomize", tmp_path, None, tmp_path)
    assert sorted(totals) == ["1.23 Mb", "1.79 Mb"]


@pytest.mark.parametrize("period,meta,expected", [
    (178, None, 400), (341, None, 800), (566, None, 1300), (2000, None, 2000),
    (178, 566, 400),  # Within 6% of 3 x 178, unlike 600 bp.
    (178, 600, 1300), (92, 420, 1000),
])
def test_periodicity_exact_peak_and_adaptive_range(tmp_path, monkeypatch, period, meta, expected):
    from centatom import plot_manuscript as manuscript
    from centatom.io_utils import write_fasta

    lib = tmp_path / "build-lib"
    lib.mkdir()
    rng = np.random.default_rng(2)
    unit = bytes(rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), period))
    write_fasta([("DENOVO_SAT_001", unit * 10)], lib / "centatom_lib.fa")
    if meta:
        _tsv(lib, "centatom_lib_meta.tsv", [dict(channel="SAT", period_bp=meta), dict(channel="REP", period_bp=1900)])
    saved = []

    def capture(fig, stem, formats):
        ax = fig.axes[0]
        assert ax.get_xlim() == (50, expected)
        assert [t.get_text() for t in ax.texts][0] == f"Dominant monomer: {period} bp"
        assert max(ax.lines[0].get_ydata()) == pytest.approx(1)
        saved.append(stem.name)
        manuscript.plt.close(fig)

    monkeypatch.setattr(manuscript, "_save_pub", capture)
    cores = {("A", "Chr1"): [(0, 20000, 20000, 0.01, "S", "SAT")]}
    manuscript.render_monomer_periodicity_if_present(cores, tmp_path / "atomize", tmp_path)
    assert saved == ["fig6b_monomer_periodicity"]


def test_short_monomer_harmonics_in_spectrum_and_metadata_keep_compact_axis(tmp_path, monkeypatch):
    from centatom import plot_manuscript as manuscript
    from centatom.io_utils import write_fasta

    lib = tmp_path / "build-lib"
    lib.mkdir()
    rng = np.random.default_rng(3)
    repeats = [(92, 75), (184, 18), (460, 8), (920, 4)]
    write_fasta([(f"DENOVO_SAT_{p}", rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), p).tobytes() * n)
                 for p, n in repeats], lib / "centatom_lib.fa")
    _tsv(lib, "centatom_lib_meta.tsv", [dict(channel="SAT", period_bp=p) for p, _ in repeats])
    observed = []

    def capture(fig, stem, formats):
        ax = fig.axes[0]
        observed.append(ax.get_xlim())
        dominant, dimer = ax.texts
        assert dominant.get_text() == "Dominant monomer: 92 bp"
        assert dimer.get_text() == "2× dimer (184 bp)"
        assert dimer.get_position()[0] > 184 and dimer.get_ha() == "left" and dimer.get_va() == "bottom"
        manuscript.plt.close(fig)

    monkeypatch.setattr(manuscript, "_save_pub", capture)
    cores = {("A", "Chr1"): [(0, 20000, 20000, 0.01, "S", "SAT")]}
    manuscript.render_monomer_periodicity_if_present(cores, tmp_path / "atomize", tmp_path)
    assert observed == [(50, 400)]


def test_signal_track_aliases_resolution_and_locus_priority(tmp_path):
    from centatom.io_utils import load_signal_tracks
    from centatom.plot_manuscript import _signal_bins

    bg = tmp_path / "signal.bedgraph"
    bg.write_text("# test\ntrack type=bedGraph\nbrowser position Chr1\n\n"
                  "Chr1 55 65 8.5\nChr1\t20\t30\t1\nA_Chr1\t20\t30\t2\nA/Chr1\t20\t30\t3\n")
    tracks = load_signal_tracks(bg)
    assert tracks[None, "Chr1"] == [(20, 30, 1), (55, 65, 8.5)]
    assert _signal_bins(tracks, ("A", "Chr1"), 20, 30) == [(20, 30, 3)]
    assert _signal_bins(tracks, ("B", "Chr1"), 30, 55) == []
    assert _signal_bins(tracks, ("B", "Chr1"), 59, 68) == [(59, 65, 8.5)]
    del tracks[None, "A/Chr1"]
    assert _signal_bins(tracks, ("A", "Chr1"), 20, 30) == [(20, 30, 2)]

    tsv = tmp_path / "window_tracks.tsv.gz"
    _tsv(tmp_path, tsv.name, [
        dict(Chromosome="Chr1", chromStart=start, chromEnd=start + kb * 1000, accession=acc,
             uniq_fe_ratio=44, FE_ratio=val, kb=kb)
        for acc, kb, start, val in [("A", 10, 0, 50), ("B", 10, 0, 7), ("A", 5, 5000, 4),
                                    ("A", 5, 0, 9), ("A", 10, 10000, 50)]
    ])
    tracks.update(load_signal_tracks(tsv))
    assert tracks["A", "Chr1"] == [(0, 5000, 9), (5000, 10000, 4)]
    assert tracks["B", "Chr1"] == [(0, 10000, 7)]
    assert _signal_bins(tracks, ("A", "Chr1"), 20, 30) == [(20, 30, 9)]
    _tsv(tmp_path, tsv.name, [dict(chr="Chr1", midpoint=10, bin_bp=bp, signal=bp, value=-1) for bp in (5, 10)])
    assert load_signal_tracks(tsv) == {(None, "Chr1"): [(10, 11, 5)]}
    bg.write_text("Chr1\t12\t20\tnan\n")
    with pytest.raises(ValueError, match=r"signal.bedgraph:1: invalid signal"):
        load_signal_tracks(bg)


def test_displaced_peak_extends_both_figures_beyond_cached_sequence(tmp_path, monkeypatch):
    from centatom import plot_manuscript as manuscript
    from centatom.io_utils import SequenceSource, load_sequences, portrait_window

    key = ("A", "Chr1")
    fasta = tmp_path / "A.fa"
    monomer = np.random.default_rng(7).choice(np.frombuffer(b"ACGT", dtype=np.uint8), 200).tobytes()
    seq = b"N" * 4_800_000 + monomer * 3000 + b"N" * 600_000
    fasta.write_bytes(b">chr01\n" + seq)
    _tsv(tmp_path, "refine_summary.tsv", [dict(sample="A", chrom="Chr1", record="chr01",
                                               start0=0, end0=len(seq), fasta_path=fasta)])
    core = (4_800_000, 5_400_000)
    cores = {key: [(*core, 600_000, 0.03, "S", "SAT")]}
    tracks = {key: [(1_200_000, 1_205_000, 60.9), (5_000_000, 5_005_000, 15.6)]}
    w0, w1 = portrait_window(0, len(seq), *core)
    cache = {key: (w0, seq[w0:w1])}
    source = SequenceSource(*key, fasta, "chr01", 850_000, w1)
    for partial_cache in (cache, {}):
        assert list(load_sequences([source], partial_cache)) == [(source, seq[850_000:w1])]
    windows = {}

    def capture(fig, stem, formats):
        if stem.name == "fig6c_signal_track_overview":
            signal, strip = fig.axes
            assert signal.get_xlim() == strip.get_xlim()
            assert any(list(line.get_ydata()) == [0.5, 0.5] for line in strip.lines)
        else:
            triangle, score, signal, barcode, divergence = fig.axes
            assert triangle.get_xlim() == score.get_xlim() == signal.get_xlim()
            assert barcode.get_xlim() == divergence.get_xlim() == (4.8, 5.4)
        assert "Peak 60.9×" in [label.get_text() for label in signal.texts]
        windows[stem.name] = signal.get_xlim()
        manuscript.plt.close(fig)

    monkeypatch.setattr(manuscript, "_save_pub", capture)
    manuscript.render_signal_track_overview(cores, {key: core}, {}, tmp_path, tracks, tmp_path)
    manuscript.render_locus_portraits_if_sequences_present(
        cores, {key: core}, {}, tmp_path / "atomize", tmp_path, {}, tmp_path,
        sequence_cache=cache, signal_tracks=tracks)
    assert windows == {"fig6c_signal_track_overview": (0.85, 5.67), "portrait_A_Chr1": (0.85, 5.67)}


def test_signal_window_respects_local_peak_strength_distance_and_span():
    from centatom.plot_manuscript import _signal_aware_window

    key = ("A", "Chr1")

    def window(*bins):
        return _signal_aware_window({key: bins}, key, 0, 25_000_000, 10_000_000, 11_000_000)

    default = (9_550_000, 11_450_000)
    inside = (10_000_000, 10_005_000, 1.0)
    assert window() == window(inside) == default
    assert window(inside, (14_000_000, 14_005_000, 1.4)) == default
    assert window(inside, (14_000_000, 14_005_000, 1.5)) == (9_550_000, 14_355_000)
    assert window((6_000_000, 6_005_000, 10), (22_000_000, 22_005_000, 100)) == (5_650_000, 11_450_000)
    assert window((3_000_000, 3_005_000, 10), (18_000_000, 18_005_000, 10)) == default


def test_cli_limits_and_signal_overlap_use_real_renderers(tmp_path):
    from pathlib import Path
    from centatom import cli

    quick = Path(__file__).resolve().parents[1] / "examples/quickstart"
    track = tmp_path / "track.tsv.gz"
    _tsv(tmp_path, track.name, [
        dict(sample=sample, chrom="Chr1", start0=start, end0=start + kb * 1000, kb=kb, fe_ratio=value)
        for sample, start, kb, value in [("accA", 300000, 10, 80), ("accA", 300000, 5, 4),
                                         ("accA", 305000, 5, .2), ("accB", 2000000, 5, 60)]
    ])
    options = ["--signal-track", str(track), "--signal-label", "CENH3 ChIP/input", "--figure-formats", "svg"]
    out = tmp_path / "run"
    assert cli.main(["run", "--manifest", str(quick / "panel.tsv"), "--max-portraits", "1",
                     "--outdir", str(out), *options]) == 0
    single, = (out / "plot/locus_portraits").glob("*.svg")
    assert single.stem == "portrait_accA_Chr1"
    assert "Peak 4.0×" in single.read_text()
    assert (out / "plot/fig0_whole_chrom_scan.svg").exists()
    plots = tmp_path / "replot"
    assert cli.main(["plot", "--atomize-dir", str(out / "atomize"), "--compare-dir", str(out / "compare"),
                     "--refine-dir", str(out / "refine"), "--outdir", str(plots), "--max-portraits", "0",
                     "--truth-bed", str(quick / "truth_centromeres.bed"), *options]) == 0
    assert len(list((plots / "locus_portraits").glob("*.svg"))) == 3
    scan = (plots / "fig0_whole_chrom_scan.svg").read_text()
    assert "IoU" in scan and "SNR" in scan and "Monomer-gated satellite score" in scan
    overview = (plots / "fig6c_signal_track_overview.svg").read_text()
    portrait = (plots / "locus_portraits" / single.name).read_text()
    for svg in (overview, portrait):
        assert "Peak 4.0×" in svg and "80.0×" not in svg and "CENH3 ChIP/input" in svg
        assert "Arial" in svg and "<image" not in svg
    assert "CentAtom core" in overview and "accB" not in overview
    assert ">E</text>" in portrait and "Lag (Mb)" in portrait
    for sample in ("accB", "accC"):
        svg = (plots / "locus_portraits" / f"portrait_{sample}_Chr1.svg").read_text()
        assert ">D</text>" in svg and ">E</text>" not in svg and "CENH3 ChIP/input" not in svg


def test_whole_record_scan_and_signal_pages(tmp_path, monkeypatch):
    from centatom import plot_manuscript as manuscript

    keys = [("A", f"Chr{i}") for i in range(1, 15)]
    summary = [dict(sample=s, chrom=c, selected_mode="te", start0=0, end0=3000, snr=2.25) for s, c in keys]
    for row in summary:
        row["qc_status"] = {"Chr1": "low_confidence", "Chr2": "edge_truncated"}.get(row["chrom"], "ok")
    _tsv(tmp_path, "refine_summary.tsv", summary)
    _tsv(tmp_path, "coarse_window_profiles.tsv.gz", [
        dict(sample="A", chrom="Chr1", start0=i * 1000, end0=i * 1000 + 1000, score=v, redundancy=i)
        for i, v in enumerate([-8, 4, 1])])
    _tsv(tmp_path, "window_profiles.tsv.gz", [
        dict(sample=s, chrom=c, start0=0, end0=3000, active_score=2, score=-3, redundancy=4) for s, c in keys])
    extents = dict.fromkeys(keys[:-1], (1000, 2000))
    saved = {}

    def capture(fig, stem, formats):
        saved[stem.name] = len(fig.axes)
        if stem.name == "fig0_whole_chrom_scan_p1":
            signals = [next(line for line in ax.lines if line.get_label() == "Local similarity contrast")
                       for ax in fig.axes]
            assert list(signals[0].get_ydata()) == [-2, -2, 1, .25, .25]
            assert list(signals[1].get_ydata()) == [1, 1, 1]
            assert "IoU 0.80" in fig.axes[0].texts[0].get_text()
            assert "low confidence" in fig.axes[0].texts[0].get_text()
            assert fig.axes[0].patches[0].get_linestyle() == "--"
            assert any("edge truncated" in ax.texts[0].get_text() for ax in fig.axes)
            assert fig.axes[0].get_ylim()[0] < -2
        if stem.name == "fig6c_signal_track_overview_p1":
            assert fig.axes[0].get_shared_x_axes().joined(*fig.axes[:2])
        manuscript.plt.close(fig)

    monkeypatch.setattr(manuscript, "_save_pub", capture)
    truth = {"A/Chr1": [(1000, 1500), (1300, 1800)]}
    manuscript.render_whole_chrom_scan_if_profiles_present(tmp_path, extents, truth, tmp_path)
    signals = dict.fromkeys(keys, [(500, 1500, 4), (1500, 2500, 1)])
    cores = dict.fromkeys(extents, [(1000, 2000, 1000, 0.4, "REP1", "REP")])
    manuscript.render_signal_track_overview(cores, extents, {}, tmp_path, signals, tmp_path)
    assert saved == {"fig0_whole_chrom_scan_p1": 12, "fig0_whole_chrom_scan_p2": 1,
                     "fig6c_signal_track_overview_p1": 24, "fig6c_signal_track_overview_p2": 2}


def test_paged_age_flux_gradient_and_architecture_stems(tmp_path, monkeypatch):
    from centatom import plot_manuscript as ms
    from centatom.io_utils import read_tsv

    saved = []

    def capture(fig, output, stem):
        saved.append(stem)
        plot_module.plt.close(fig)

    monkeypatch.setattr(plot_module, "_save", capture)
    monkeypatch.setattr(ms, "_save_pub", lambda fig, path: capture(fig, path.parent, path.name))
    keys = [("S", f"Chr{i:02}") for i in range(49)]
    atom = [(0, 2000, 2000, .04, "C", "REP")]
    extents = dict.fromkeys(keys, (0, 2000))
    labels = {"C": "C (REP)"}
    _tsv(tmp_path, "turnover_by_sample.tsv", [
        dict(sample=s, chrom=c, Reference="R", Source_TE_Mb=.01, Target_TE_Mb=.01,
             Creation_Mb=0, Destruction_Mb=0, Transported_Mb=.01, dominant_destruction_cluster="")
        for s, c in keys])
    for n, suffixes in [(48, [""]), (49, ["_p1", "_p2"])]:
        cores = dict.fromkeys(keys[:n], atom)
        plot_module._flux_figure(tmp_path, tmp_path, cores, labels)
        ms.render_repeat_architecture_figure(cores, extents, labels, {}, tmp_path)
        assert saved == [base + suffix for base in ("fig3_turnover_flux", "fig6_repeat_architecture")
                         for suffix in suffixes]
        saved.clear()

    cores = dict.fromkeys(keys[:25], atom)
    plot_module._age_figure(cores, labels, tmp_path)
    assert saved == ["fig1_age_landscape_p1", "fig1_age_landscape_p2"]
    assert len(read_tsv(tmp_path / "recent_burst_summary.tsv")) == 25
    saved.clear()
    cohort = [(f"S{i}", "Chr1") for i in range(61)]
    assert plot_module._group_pages(cohort, 24, 60) == [cohort[:60], cohort[60:]]
    multi = dict.fromkeys(keys[:21] + [("T", "Chr00")], atom)
    extents["T", "Chr00"] = (0, 2000)
    plot_module._gradient_figure(multi, extents, tmp_path)
    ms.render_repeat_architecture_figure(multi, extents, labels, {}, tmp_path)
    assert saved == ["fig5_spatial_age_gradient_p1", "fig5_spatial_age_gradient_p2",
                     "fig6_repeat_architecture_p1", "fig6_repeat_architecture_p2"]


def test_no_signal_only_filters_visuals_and_respects_requested_chromosomes(tmp_path, monkeypatch):
    from centatom.io_utils import read_tsv

    keys = [("S", "Chr1"), ("S", "Chr2")]
    seen = []
    monkeypatch.setattr(plot_module, "_read_atoms",
                        lambda *_: (dict.fromkeys(keys, []), dict.fromkeys(keys, (0, 2000)), {}))
    monkeypatch.setattr(plot_module, "_age_figure", lambda cores, *_: seen.append(list(cores)))
    monkeypatch.setattr(plot_module, "_gradient_figure", lambda cores, *_: seen.append(list(cores)))
    monkeypatch.setattr(plot_module, "_spatial_figure", lambda cores, *_: seen.append(list(cores)))
    for first, selection, expected in [("low_confidence", None, keys[:1]), ("ok", "Chr2", keys[1:]),
                                       ("no_signal", None, keys)]:
        _tsv(tmp_path, "refine_summary.tsv", [
            dict(sample="S", chrom="Chr1", qc_status=first), dict(sample="S", chrom="Chr2", qc_status="no_signal")])
        out = plot_results(tmp_path, tmp_path, tmp_path / "plot", refine_dir=tmp_path, chromosomes=selection)
        assert seen == [expected] * 3
        seen.clear()
        for name, rows in (("recent_burst_summary", 2), ("spatial_age_bins", 40), ("spatial_age_center_edge", 6)):
            table = read_tsv(out / f"{name}.tsv")
            assert len(table) == rows and {r["chrom"] for r in table} == {"Chr1", "Chr2"}


@pytest.mark.parametrize("inches", [10, 250, 1386.5])
def test_png_raster_ceiling_preserves_vector_output(tmp_path, monkeypatch, inches):
    from centatom import plot_manuscript as ms

    calls = []
    monkeypatch.setattr(plot_module, "_OUTPUT_FORMATS", ("png", "pdf"))
    for save in (lambda fig: plot_module._save(fig, tmp_path, "plot"),
                 lambda fig: ms._save_pub(fig, tmp_path / "publication", ("png", "svg"))):
        fig = plot_module.plt.figure(figsize=(5, inches))
        monkeypatch.setattr(fig, "savefig", lambda path, **kw: calls.append(kw["dpi"]))
        save(fig)
    dpi = min(300, int(55_000 / inches))
    assert calls == [dpi, None, dpi, None]
    assert dpi * inches <= 55_000
