import json

from centatom import cli
from centatom.io_utils import SequenceSource


def test_run_passes_comparison_directory_to_plot(tmp_path, monkeypatch):
    source = SequenceSource("sample", "chr1", tmp_path / "source.fa", "chr1", 10, 2000)
    args = cli._parser().parse_args(
        ["run", "--fasta", str(source.path), "--no-refine", "--outdir", str(tmp_path)]
    )
    monkeypatch.setattr(cli, "_input_sources", lambda args: [source])
    monkeypatch.setattr(cli, "_build", lambda *args: {"build_cores": [source.name]})
    monkeypatch.setattr(cli, "_atomize", lambda *args: None)

    def compare(args, atoms, out):
        assert atoms == tmp_path / "atomize"
        out.mkdir()
        (out / "comparison.tsv").touch()

    def plot(args, atoms, comparison, out, refine, sequence_cache):
        assert sequence_cache is None
        assert atoms == tmp_path / "atomize"
        assert (comparison / "comparison.tsv").is_file()
        assert out == tmp_path / "plot"
        assert refine is None

    monkeypatch.setattr(cli, "_compare", compare)
    monkeypatch.setattr(cli, "_plot", plot)
    cli._run_pipeline(args)
    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert manifest["n_cores"] == 1
    assert list(manifest["stage_seconds"]) == ["build-lib", "atomize_standard", "compare", "plot"]


def test_refine_mode_and_polishing_options_reach_refiner(tmp_path, monkeypatch):
    from centatom import refine

    monkeypatch.setattr(refine, "refine_sources", lambda sources, outdir, **kwargs: kwargs)
    parser = cli._parser()
    for command in ("refine", "run"):
        base = [command, "--fasta", "core.fa", "--outdir", str(tmp_path)]
        for mode in ("auto", "te", "satellite"):
            args = parser.parse_args([*base, "--refine-mode", mode, "--fine-window-bp", "0"])
            options = cli._refine(args, [], tmp_path)
            assert options["refine_mode"] == mode
            assert options["fine_window_bp"] == 0
        default = cli._refine(parser.parse_args(base), [], tmp_path)
        assert default["refine_mode"] == "auto"
        assert default["fine_window_bp"] is None


def test_locators_and_coarse_bed_reach_both_refinement_commands(tmp_path, monkeypatch):
    from centatom import refine

    monkeypatch.setattr(refine, "refine_sources", lambda sources, outdir, **kwargs: kwargs)
    parser = cli._parser()
    bed = tmp_path / "coarse.bed"
    for command in ("refine", "run"):
        base = [command, "--fasta", "chr.fa", "--outdir", str(tmp_path)]
        assert cli._refine(parser.parse_args(base), [], tmp_path)["coarse_locator"] == "auto"
        assert cli._refine(parser.parse_args(base), [], tmp_path)["top_candidates"] == 3
        for locator in ("native", "none", "bed"):
            flags = ["--coarse-bed", str(bed)] if locator == "bed" else []
            args = parser.parse_args([*base, "--coarse-locator", locator, "--coarse-trigger-bp", "7000",
                                      "--coarse-flank-bp", "2000", "--top-candidates", "2", *flags])
            options = cli._refine(args, [], tmp_path)
            assert options["coarse_locator"] == locator
            assert options["coarse_trigger_bp"] == 7000
            assert options["coarse_flank_bp"] == 2000
            assert options["coarse_bed"] == (bed if flags else None)
            assert options["top_candidates"] == 2


def test_plot_command_writes_the_mode_aware_figure_guide(tmp_path, monkeypatch):
    from centatom import plot

    output = tmp_path / "plot"
    monkeypatch.setattr(plot, "_read_atoms",
                        lambda *args: ({("Sample", "chr1"): []}, {}, {}))
    for name in ("_age_figure", "_distance_figure", "_flux_figure", "_spatial_figure", "_gradient_figure"):
        monkeypatch.setattr(plot, name, lambda *args: None)
    assert cli.main(["plot", "--atomize-dir", str(tmp_path), "--compare-dir", str(tmp_path),
                     "--outdir", str(output)]) == 0
    guide = (output / "FIGURE_GUIDE.md").read_text()
    assert "15-mer redundancy" in guide
    assert "rank_score" in guide


def test_threads_accepts_high_core_counts_and_rejects_nonpositive(capsys):
    import pytest
    from centatom import __version__

    assert __version__ == "1.2.0"
    parser = cli._parser()
    args = parser.parse_args(["refine", "--fasta", "chr.fa", "--threads", "32", "--outdir", "out"])
    assert args.threads == 32
    with pytest.raises(SystemExit):
        parser.parse_args(["refine", "--fasta", "chr.fa", "--threads", "0", "--outdir", "out"])
    with pytest.raises(SystemExit):
        parser.parse_args(["--version"])
    assert f"CentAtom {__version__}" in capsys.readouterr().out


def test_run_validates_options_before_io_and_removes_stale_success_on_failure(tmp_path):
    output = tmp_path / "output"
    args = ["run", "--fasta", str(tmp_path / "missing.fa"), "--outdir", str(output)]
    for invalid in (["--also-standard"], ["--figure-formats", "jpg"], ["--min-period", "50"],
                    ["--div-bins", "0"], ["--coarse-locator", "bed"], ["--smooth-bp", "0"]):
        assert cli.main(args + invalid) == 1
        assert not output.exists()
    output.mkdir()
    manifest = output / "run_manifest.json"
    manifest.write_text("{}")
    assert cli.main(args) == 1
    assert not manifest.exists()


def test_no_signal_does_not_enter_run_or_standalone_library(tmp_path):
    from centatom.io_utils import read_tsv, write_fasta

    path = tmp_path / "gap.fa"
    write_fasta([("gap", b"N" * 100_000)], path)
    out = tmp_path / "run"
    assert cli.main(["run", "--fasta", str(path), "--outdir", str(out)]) == 0
    row, = read_tsv(out / "refine/refine_summary.tsv")
    assert row["qc_status"] == "no_signal"
    status = json.loads((out / "run_manifest.json").read_text())
    assert status["library_records"] == [] and status["qc_status"] == "no_signal"
    assert not (out / "atomize").exists()
    lib = tmp_path / "standalone"
    write_fasta([("gap", b"N" * 100_000), ("poly", b"a" * 100_000), ("short", b"GAA" * 50_000)], path)
    assert cli.main(["build-lib", "--fasta", str(path), "--outdir", str(lib)]) == 0
    assert json.loads((lib / "build_lib_stats.json").read_text())["qc_status"] == "no_signal"
    assert not (lib / "centatom_lib.fa").exists()


def test_refine_periods_and_compare_scope_reach_engine(tmp_path, monkeypatch):
    from centatom import compare, refine

    monkeypatch.setattr(refine, "refine_sources", lambda *a, **kw: kw)
    monkeypatch.setattr(compare, "compare_atoms", lambda *a, **kw: kw)
    parser = cli._parser()
    for command in ("run", "refine"):
        args = parser.parse_args([command, "--fasta", "in.fa", "--outdir", "out", "--min-period", "120",
                                  "--max-period", "180"])
        options = cli._refine(args, [], tmp_path)
        assert (options["min_period"], options["max_period"]) == (120, 180)
    for command, source in (("run", "--fasta"), ("compare", "--atomize-dir")):
        args = parser.parse_args([command, source, "in", "--outdir", "out", "--compare-scope", "homologous"])
        assert cli._compare(args, tmp_path, tmp_path)["homologous_only"]
