"""Tests for CentAtom Desktop Studio GUI state, bundled minimap2 resolution, and multi-format exports."""

from __future__ import annotations

import json
import os
from pathlib import Path
import socket
import stat
import sys
import threading
import time
import urllib.error
import urllib.request
import zipfile

import pytest

from centatom import cli
from centatom.gui.plots_svg import render_svg_to_format, write_summary_xlsx
from centatom.gui.server import _GuiState, create_server
from centatom.io_utils import read_tsv, resolve_minimap2, write_tsv


def test_bundled_minimap2_meipass_priority(tmp_path, monkeypatch):
    fake_bin = tmp_path / "bundle" / "bin"
    fake_bin.mkdir(parents=True)
    exe_name = "minimap2.exe" if os.name == "nt" else "minimap2"
    fake_mm2 = fake_bin / exe_name
    fake_mm2.write_text("#!/bin/sh\necho 2.28-r1209\n", encoding="utf-8")
    fake_mm2.chmod(fake_mm2.stat().st_mode | stat.S_IXUSR)

    monkeypatch.delenv("MINIMAP2", raising=False)
    monkeypatch.setattr(sys, "_MEIPASS", str(tmp_path / "bundle"), raising=False)
    resolved = resolve_minimap2()
    assert Path(resolved) == fake_mm2.resolve()


def test_frozen_exe_with_no_args_launches_gui(monkeypatch):
    called = {}

    def fake_launch_gui(**kwargs):
        called.update(kwargs)
        return 0

    import centatom.gui.server as gui_server

    monkeypatch.setattr(gui_server, "launch_gui", fake_launch_gui)
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert cli.main([]) == 0
    assert called["host"] == "127.0.0.1"
    assert called["open_browser"] is True


def test_svg_exports_to_editable_svg_pdf_png_tiff_and_xlsx(tmp_path):
    import base64
    import io
    import matplotlib.pyplot as plt
    import numpy as np

    buf = io.BytesIO()
    plt.imsave(buf, np.zeros((4, 4, 4), dtype=np.uint8), format="png")
    tiny_png_b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    sample_svg = f"""
    <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 700 320">
      <rect x="70" y="54" width="560" height="196" fill="#f8fafc" stroke="#334155" stroke-width="1.2"/>
      <image x="80" y="60" width="240" height="100" preserveAspectRatio="none" href="data:image/png;base64,{tiny_png_b64}"/>
      <path d="M 75 245 Q 275 72 620 242" fill="none" stroke="#1d4ed8" stroke-width="2.4"/>
      <g transform="translate(295, 78)">
        <rect x="0" y="-14" width="186" height="26" rx="4" fill="#ffffff" stroke="#1d4ed8"/>
        <text x="6" y="3" font-family="Arial" font-size="11.5" font-weight="bold" fill="#1d4ed8">Dominant monomer: 178 bp</text>
      </g>
    </svg>
    """
    svg_bytes = render_svg_to_format(sample_svg, "svg")
    assert b"<text" in svg_bytes and b"Dominant monomer: 178 bp" in svg_bytes

    pdf_bytes = render_svg_to_format(sample_svg, "pdf")
    assert pdf_bytes.startswith(b"%PDF-")
    assert len(pdf_bytes) > 1000

    png_bytes = render_svg_to_format(sample_svg, "png", dpi=300)
    assert png_bytes.startswith(b"\x89PNG\r\n\x1a\n")

    tiff_bytes = render_svg_to_format(sample_svg, "tiff", dpi=300)
    assert tiff_bytes[:4] in (b"II*\x00", b"MM\x00*")

    xlsx_path = write_summary_xlsx(
        [{"sample": "accA", "chrom": "Chr1", "core_size_mb": 0.16, "median_div_jc": 0.028}],
        tmp_path / "summary.xlsx",
    )
    assert zipfile.is_zipfile(xlsx_path)


@pytest.fixture
def studio_http(tmp_path, monkeypatch):
    from io import BytesIO
    from types import SimpleNamespace
    from centatom.gui import server as gui

    monkeypatch.setattr(gui, "ThreadingHTTPServer", lambda addr, handler: SimpleNamespace(
        server_port=8765, RequestHandlerClass=handler))
    server = gui.create_server(workdir=tmp_path)

    def request(url, status=200, *, body=None):
        data = b"" if body is None else json.dumps(body, default=str).encode()
        method = "GET" if body is None else "POST"
        headers = (f"{method} {url} HTTP/1.0\r\nHost: 127.0.0.1:8765\r\n"
                   f"Origin: http://127.0.0.1:8765\r\nContent-Length: {len(data)}\r\n\r\n")
        response = bytearray()
        conn = SimpleNamespace(makefile=lambda *args: BytesIO(headers.encode() + data), sendall=response.extend)
        server.RequestHandlerClass(conn, ("127.0.0.1", 9999), server)
        head, data = bytes(response).split(b"\r\n\r\n", 1)
        assert head.startswith(f"HTTP/1.0 {status} ".encode()), data[:200]
        return data

    return server.gui_state, request


def test_status_is_lightweight_and_payload_is_versioned(studio_http):
    state, get = studio_http
    state.run_id = 3
    state.payload_version = 12
    state.payload = {"n_cores": 168, "tracks": "x" * 500_000}
    body = get("/api/status")
    status = json.loads(body)
    assert len(body) < 600 and "payload" not in status
    assert status["n_cores"] == 168
    payload = json.loads(get("/api/payload"))
    assert status["run_id"] == payload["run_id"] == 3
    assert status["payload_version"] == payload["payload_version"] == 12
    assert payload["payload"] == json.loads(get("/api/status?include_payload=1"))["payload"] == state.payload


def test_gui_pipeline_runner_and_payload_end_to_end(tmp_path, studio_http, monkeypatch):
    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(str(p) for p in qdata.glob("*.fa.gz"))
    assert len(fastas) >= 2

    state, request = studio_http
    run_outdir = tmp_path / "gui_cross_out"
    # Request 999 threads to verify strict clamping at host os.cpu_count()
    request("/api/run", body={
        "mode": "cross",
        "refine_mode": "auto",
        "threads": 999,
        "fastas": fastas[:2],
        "ref_fasta": fastas[0],
        "outdir": str(run_outdir),
    })

    final_status = None
    deadline = time.time() + 60.0
    while time.time() < deadline:
        st = state.snapshot()
        assert 1 <= st["threads"] <= max(1, os.cpu_count() or 1)
        assert st["cpu_pct"] >= 0.0
        assert st["mem_gb"] > 0.0
        if not st["running"]:
            final_status = st
            break
        time.sleep(0.2)

    assert final_status is not None
    assert final_status["error"] == ""
    assert final_status["overall_pct"] == 100
    assert all(s["status"] == "done" for s in final_status["step_states"])

    assert final_status["payload_version"] == 5
    payload = json.loads(request("/api/payload"))["payload"]
    assert payload["refine_mode"] == final_status["refine_mode"] == "auto"
    assert payload["n_cores"] == 2
    assert payload["n_samples"] == 2
    assert len(payload["table_rows"]) == 2
    assert len(payload["barcodes"]) == 2
    assert not {"locus_portrait_list", "spacing_list", "synteny", "synteny_groups"} & payload.keys()
    assert any(r["lost"] > 0 or r["gained"] > 0 for r in payload["turnover_groups"][0]["rows"])
    assert (run_outdir / "CentAtom_Summary.xlsx").is_file()
    assert (run_outdir / "refine" / "refined_centromeres.bed").is_file()

    assert "cli_figures" in payload
    cli_figs = payload["cli_figures"]
    assert len(cli_figs["locus_portrait"]) >= 1
    assert len(cli_figs["synteny_pan"]) >= 1
    plot = run_outdir / "plot"
    stems = {entry["stem"] for entries in cli_figs.values() for entry in entries}
    assert {p.relative_to(plot).as_posix() for p in plot.rglob("*.png")} == {f"{s}.png" for s in stems}
    assert {p.name for p in plot.glob("*.tsv")} == {
        "recent_burst_summary.tsv", "spatial_age_bins.tsv", "spatial_age_center_edge.tsv"}
    assert not list(plot.rglob("*.pdf")) and not list(plot.rglob("*.svg"))
    assert request("/api/download_xlsx") == (run_outdir / "CentAtom_Summary.xlsx").read_bytes()
    assert not (run_outdir / "refine" / "studio_locus_cache.json").exists()
    request("/api/figure_file?path=../test&fmt=pdf", 400)
    request("/api/figure_file?path=fig1_age_landscape&fmt=pdf", 400)

    # The handler must not run the full suite, render siblings or embed a PNG.
    from centatom.gui import server as gui
    monkeypatch.setattr(gui, "plot_results", lambda *a, **kw: pytest.fail("full plot rerun"))
    last_stem = cli_figs["locus_portrait"][-1]["stem"]
    last_png = plot / f"{last_stem}.png"
    expected = last_png.read_bytes()
    last_png.unlink()
    assert request(f"/api/figure_file?path={last_stem}&fmt=png") == expected
    generated = set()
    for kind in ("locus_portrait", "spacing_spec", "synteny_pan"):
        entry = cli_figs[kind][0]
        assert entry["formats"] == ["png", "pdf", "svg"]
        stem = entry["stem"]
        for fmt in ("pdf", "svg"):
            url = f"/api/figure_file?path={stem}&fmt={fmt}&download=1"
            data = request(url)
            path = plot / f"{stem}.{fmt}"
            generated.add(path)
            assert set(plot.rglob("*.pdf")) | set(plot.rglob("*.svg")) == generated
            assert path.read_bytes() == data
            if fmt == "pdf":
                assert data.startswith(b"%PDF-") and b"/Subtype /Image" not in data and b"/FontFile2" in data
            else:
                assert b"<svg" in data and b"<text" in data and b"<image" not in data
    monkeypatch.setattr(gui, "_render_cli_figure", lambda *a: pytest.fail("uncached export"))
    assert request(url) == data


def test_gui_http_server_loopback_when_permitted(tmp_path):
    try:
        server = create_server(host="127.0.0.1", port=0, workdir=tmp_path)
    except OSError:
        return
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/system", timeout=3) as resp:
                from centatom import __version__

                info = json.loads(resp.read().decode("utf-8"))
                assert info["version"] == __version__
        except (urllib.error.URLError, PermissionError, socket.error) as exc:
            # Skip socket connect assertion only if running inside a zero-network OS sandbox
            if "Operation not permitted" not in str(exc):
                raise
    finally:
        server.shutdown()
        server.server_close()


def test_gui_same_outdir_rerun_and_organelle_filtering(tmp_path, studio_http):
    """Re-running a new genome (with ChrM/ChrC) in the SAME outdir must purge stale atoms and skip organelles."""
    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(str(p) for p in qdata.glob("*.fa.gz"))
    shared_out = tmp_path / "Run_01"
    state, request = studio_http

    # Run #1: accA_Chr1 into Run_01
    request("/api/run", body={
        "mode": "single",
        "refine_mode": "te",
        "threads": 2,
        "fasta": fastas[0],
        "outdir": str(shared_out),
    })
    deadline = time.time() + 60.0
    while time.time() < deadline and state.snapshot()["running"]:
        time.sleep(0.15)
    assert state.snapshot()["error"] == ""
    assert state.snapshot()["overall_pct"] == 100
    assert state.snapshot()["refine_mode"] == state.payload["refine_mode"] == "te"
    assert json.loads((shared_out / "run_manifest.json").read_text())["refine_mode"] == "te"
    row, = read_tsv(shared_out / "refine/refine_summary.tsv")
    assert row["refine_mode"] == row["selected_mode"] == "te"

    # Build a synthetic multi-record FASTA with Chr1, Chr2 + ChrM + ChrC
    from centatom.io_utils import read_fasta, write_fasta

    _, seq_a = next(read_fasta(fastas[0]))
    _, seq_b = next(read_fasta(fastas[1]))
    col_like = tmp_path / "Col-CEN_v1.2.fasta"
    write_fasta([
        ("Chr1", seq_a * 3),
        ("Chr2", seq_b),
        ("unplaced", b"AT" * 1000),
        ("ChrM", b"ACGT" * 5000),
        ("ChrC", b"TGCA" * 5000),
    ], col_like)

    notes = shared_out / "plot" / "notes.txt"
    notes.write_text("keep this")
    stale = [notes.parent / name for name in ("fig1_age_landscape_p1.png", "fig3_turnover_flux_p1.pdf",
                                             "fig5_spatial_age_gradient_p2.png", "fig6_repeat_architecture_p1.pdf",
                                             "fig4_spatial_refinement_p2.svg", "fig0_whole_chrom_scan.pdf",
                                             "fig0_whole_chrom_scan_p1.png", "fig6c_signal_track_overview_p2.png")]
    for path in stale:
        path.touch()
    # Run #2: Re-use the EXACT SAME shared_out (Run_01)!
    state.start_job({
        "mode": "single",
        "threads": 2,
        "fasta": str(col_like),
        "outdir": str(shared_out),
    })
    deadline = time.time() + 60.0
    while time.time() < deadline and state.snapshot()["running"]:
        time.sleep(0.15)
    st2 = state.snapshot()
    assert st2["error"] == ""
    assert st2["overall_pct"] == 100
    # ChrM and ChrC must be excluded, leaving only Chr1 and Chr2!
    p2 = state.payload_snapshot()["payload"]
    assert st2["payload_version"] == 10
    assert notes.read_text() == "keep this"
    assert not any(p.exists() for p in stale)
    portraits = p2["cli_figures"]["locus_portrait"]
    assert [p["label"] for p in portraits] == ["Chr1", "Chr2"]
    for item in portraits:
        assert item["stem"] == f"locus_portraits/portrait_Col-CEN_v1.2_{item['label']}"
        assert item["formats"] == ["png", "pdf", "svg"]
    assert p2["n_cores"] == 2
    assert p2["n_samples"] == 1
    manifest = json.loads((shared_out / "run_manifest.json").read_text())
    assert manifest["refine_mode"] == p2["refine_mode"] == st2["refine_mode"] == "auto"
    assert manifest["input_filter"] == p2["input_filter"] == {
        "skipped_short_records": 1, "skipped_short_bp": 2000, "skipped_organelle_records": 2,
        "min_seq_bp_applied": 500_000,
    }
    assert sum(manifest["qc_counts"].values()) == 2
    assert [d["chrom"] for d in p2["dual_scan_list"]] == ["Chr1", "Chr2"]
    assert "selfsim_b64" not in json.dumps(p2)
    assert "turnover_groups" not in p2
    assert [d["chrom"] for d in p2["barcode_detail_list"]] == ["Chr1", "Chr2"]
    assert p2["barcode_detail_list"][0]["segments"][-1]["u1"] > 0.90
    assert [d["chrom"] for d in p2["div_hist_list"]] == ["ALL", "Chr1", "Chr2"]
    assert p2["div_hist_list"][0]["overflow_from"] == 0.10
    assert [d["chrom"] for d in p2["onion_2d_list"]] == ["ALL", "Chr1", "Chr2"]
    assert len(p2["onion_2d_list"][1]["sat_q25"]) == 20
    assert len(p2["onion_2d_list"][1]["young_pct"]) == 20


def test_studio_html_has_no_synthetic_data_and_marks_cli_figures():
    studio_path = Path(__file__).resolve().parent.parent / "centatom" / "gui" / "studio.html"
    text = studio_path.read_text(encoding="utf-8")
    forbidden = (
        "AG" + "D",
        "Zavitan",
        "IG99236",
        "NU01954",
        "Svevo",
        "Math.random",
        "Math.sin(",
        "Math.cos(",
        "Math.exp(",
        "Arabidopsis Chr4",
        "IoU = 0.998",
        '"DEMO"',
        "let unlockedStep = 4",
        "accA / Chr1",
    )
    for token in forbidden:
        assert token not in text, f"Unexpected hardcoded placeholder token {token!r} in studio.html"
    assert text.count("cliRendered: true") == 4
    assert 'id: "signal_overview"' in text and "liveData.cli_figures?.signal_overview?.length" in text
    assert 'id="advanced-options"' in text and "高级分析与论文出图选项" in text
    for field in ("refine_mode", "sensitivity", "annotate_lib", "truth_bed", "signal_track", "signal_label",
                  "gene_dist", "normalize_chroms"):
        assert f'id="{field}"' in text and f'{field}:' in text
    for key in ("refineMode", "refineAuto", "refineTE", "refineSatellite", "refineModeHint"):
        assert f'data-i18n="{key}"' in text and text.count(f'{key}: "') == 2
    assert 'refine_mode: document.getElementById("refine_mode").value' in text
    assert "Localization Mode" in text and "着丝粒定位模式" in text
    assert "反转录转座子着丝粒（TE：小麦等推荐）" in text
    assert text.count("Retrotransposon (TE — recommended for wheat, etc.)") == 2


def test_gui_figure_file_endpoint_when_permitted(tmp_path):
    import matplotlib.image as mpimg
    import numpy as np

    outdir = tmp_path / "run_out"
    portraits_dir = outdir / "plot" / "locus_portraits"
    portraits_dir.mkdir(parents=True)
    png_path = portraits_dir / "portrait_accA_Chr1.png"
    mpimg.imsave(png_path, np.full((6, 8, 4), [0.2, 0.4, 0.7, 1.0], dtype=float))

    try:
        server = create_server(host="127.0.0.1", port=0, workdir=tmp_path)
    except OSError:
        return
    server.gui_state.outdir = outdir  # type: ignore[attr-defined]
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        try:
            with urllib.request.urlopen(
                f"http://127.0.0.1:{port}/api/figure_file?path=locus_portraits/portrait_accA_Chr1&fmt=png",
                timeout=3,
            ) as resp:
                assert resp.status == 200
                assert resp.headers.get("Content-Type", "").startswith("image/png")
                body = resp.read()
                assert body.startswith(b"\x89PNG")

            with urllib.request.urlopen(
                f"http://127.0.0.1:{port}/api/figure_file?path=locus_portraits/portrait_accA_Chr1&fmt=tiff&download=1",
                timeout=3,
            ) as resp:
                assert resp.status == 200
                tiff_bytes = resp.read()
                assert tiff_bytes[:4] in (b"II*\x00", b"MM\x00*")
            assert (outdir / "studio_exports" / "CentAtom_portrait_accA_Chr1.tiff").is_file()

            with pytest.raises(urllib.error.HTTPError) as exc_info:
                urllib.request.urlopen(
                    f"http://127.0.0.1:{port}/api/figure_file?path=../../etc/passwd&fmt=png",
                    timeout=3,
                )
            assert exc_info.value.code == 400
        except (urllib.error.URLError, PermissionError, socket.error) as exc:
            if "Operation not permitted" not in str(exc):
                raise
    finally:
        server.shutdown()
        server.server_close()


def test_gui_checks_inputs_before_output_and_reserves_new_defaults(tmp_path):
    state = _GuiState(tmp_path)
    old = tmp_path / "Run_01"
    old.mkdir()
    marker = old / "run_manifest.json"
    marker.write_text("previous run")
    for config in ({"threads": "bad"}, {"mode": "other"}, {"fasta": "missing.fa"}, {"mode": "cross"}):
        with pytest.raises((ValueError, FileNotFoundError)):
            state.start_job(dict(config, outdir=str(old)))
        assert not state.running

    bad = tmp_path / "bad.fa"
    bad.write_text("not FASTA")
    inside = old / "input.fa"
    inside.write_text(">chr1\nACGT")
    with pytest.raises(ValueError, match="Input files must be outside"):
        state.start_job({"fasta": str(inside), "outdir": str(old)})
    assert not state.running and marker.exists()
    for out in (old, tmp_path / "new"):
        state.start_job({"fasta": str(bad), "outdir": str(out)})
        deadline = time.monotonic() + 5
        while state.running and time.monotonic() < deadline:
            time.sleep(.01)
        assert not state.running and state.error
        assert marker.read_text() == "previous run"
        assert inside.exists() and not (tmp_path / "new").exists()

    with pytest.raises(ValueError, match="Unsafe"):
        state._prepare_output(Path.home(), [inside])
    (old / "plot").symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="Unsafe"):
        state._prepare_output(old, [bad])
    assert marker.exists()
    assert state._prepare_output(None, [inside]) == tmp_path / "Run_02"
    assert state._prepare_output(None, [inside]) == tmp_path / "Run_03"
    state.mode = "cross"
    assert state._prepare_output(None, [inside]) == tmp_path / "Pangenome_01"


def test_gui_local_post_and_dotted_locus_exports(tmp_path, monkeypatch):
    # Exercise the actual HTTP request parser even when sandboxed without a loopback listener.
    from io import BytesIO
    from types import SimpleNamespace
    from centatom.gui import server as gui

    monkeypatch.setattr(gui, "ThreadingHTTPServer", lambda addr, handler: SimpleNamespace(
        server_port=8765, RequestHandlerClass=handler))
    server = gui.create_server(workdir=tmp_path)
    server.gui_state.outdir = tmp_path

    def post(url, host, origin, body):
        data = json.dumps(body).encode()
        headers = (f"POST {url} HTTP/1.0\r\nHost: {host}\r\nOrigin: {origin}\r\n"
                   f"Content-Length: {len(data)}\r\n\r\n")
        response = bytearray()
        conn = SimpleNamespace(makefile=lambda *args: BytesIO(headers.encode() + data), sendall=response.extend)
        server.RequestHandlerClass(conn, ("127.0.0.1", 9999), server)
        return bytes(response)

    host = "127.0.0.1:8765"
    for url in ("/api/run", "/api/export_figure", "/api/open_folder", "/api/dialog"):
        for source in ("http://example.org", "null", "http://127.0.0.1:9999"):
            assert b"403 Forbidden" in post(url, host, source, {})
        assert b"403 Forbidden" in post(url, "example.org", "http://example.org", {})
    monkeypatch.setattr(gui, "open_native_dialog", lambda mode, initial, kind: {"file_kind": kind})
    for kind in ("bed", "track", "npz", "fasta"):
        body = {"file_kind": kind} if kind != "fasta" else {}
        answer = post("/api/dialog", host, "http://" + host, body)
        assert json.loads(answer.split(b"\r\n\r\n")[1])["file_kind"] == kind
    assert b"400 Bad Request" in post("/api/dialog", host, "http://" + host, {"file_kind": "invalid"})
    for chrom in ("Chr1", "Chr2.1"):
        response = post("/api/export_figure", host, "http://" + host,
                        dict(plot_id="dual_scan", format="svg", locus=f"acc.v1/{chrom}", svg_markup="<svg/>"))
        name = f"CentAtom_dual_scan_acc.v1_{chrom}_Arial.svg"
        assert name.encode() in response
        assert (tmp_path / "studio_exports" / name).is_file()


def test_pairwise_concordance_filters_before_sampling_and_scales_both_axes(tmp_path):
    import numpy as np
    from centatom.gui.plots_svg import _turnover_payload

    table = [dict(sample="s", chrom=ch) for ch in ("A", "B", "C")]
    pairs = [dict(chrom_a="A", chrom_b="A", div_hist_abs_l1=i / 1000,
                  within_cluster_tv_partial_abs=(i if i < 300 else 1200) / 1000) for i in range(1, 301)]
    pairs += [dict(chrom_a="B", chrom_b="B", div_hist_abs_l1=x, within_cluster_tv_partial_abs=y)
              for x, y in [(0.1, 0.3), (0.2, 0.2), (0.3, 0.1), (0.4, ""), ("NaN", 0.5)]]
    pairs.append(dict(chrom_a="A", chrom_b="C", div_hist_abs_l1=55, within_cluster_tv_partial_abs=12))
    write_tsv(tmp_path / "pairwise_distances.tsv", list(pairs[0]), pairs)
    groups = _turnover_payload(tmp_path, table, "kb")["turnover_groups"]
    all_ch, a, b, c = groups
    assert all_ch["n_pairs"] == 303
    assert a["n_pairs"] == 300 and len(a["pair_dots"]) == 240
    assert a["pair_dots"][0] == {"x": 1, "y": 1} and a["pair_dots"][-1] == {"x": 300, "y": 1200}
    assert a["corr_r"] == pytest.approx(np.corrcoef(range(1, 301), [*range(1, 300), 1200])[0, 1])
    assert _turnover_payload(tmp_path, table, "kb")["turnover_groups"] == groups
    assert b["n_pairs"] == 3 and b["corr_r"] == pytest.approx(-1)
    assert b["pair_dots"][0] == {"x": 100, "y": 300}
    assert b["x_label"] == "Repeat L1 (kb)" and b["y_label"] == "Partial-flow OT (kb)"
    assert c["n_pairs"] == 0 and c["pair_dots"] == [] and c["corr_r"] is None


def test_gene_concordance_does_not_pool_methods_or_scale_gene_distance(tmp_path):
    from centatom.gui.plots_svg import _turnover_payload

    table = [dict(sample="s", chrom="A")]
    pairs = [dict(chrom="A", gene_distance=i / 10, centatom_distance=j / 1000, gold="D_gene_chr", method=method)
             for i in (1, 2, 3)
             for method, j in (("div_hist_abs_l1", 4 - i), ("within_cluster_tv_partial_abs", i))]
    write_tsv(tmp_path / "mantel_pairs.tsv", list(pairs[0]), pairs)
    group, = _turnover_payload(tmp_path, table, "kb")["turnover_groups"]
    assert group["n_pairs"] == 3 and group["corr_r"] == pytest.approx(1)
    assert group["pair_dots"][0] == {"x": 0.1, "y": 1.0}
    assert group["x_label"] == "Gene distance (D_gene_chr)"


@pytest.mark.parametrize("count", [600, 4073])
def test_whole_chromosome_scan_keeps_ends_negative_trough_and_peaks(count):
    from centatom.gui.plots_svg import _sample_scan

    rows = [dict(start0=i * 10000, end0=(i + 1) * 10000, redundancy=1, active_score="0") for i in range(count)]
    rows[-8]["active_score"] = "-9"
    rows[-7]["active_score"] = "3"
    rows[-6]["redundancy"] = 100
    rows[-1]["active_score"] = "-4"
    scan = _sample_scan(rows, count * 10000)
    x = scan["xs_mb"]
    assert x[0] == 0 and x[-1] == count / 100
    assert x == sorted(x) and len(x) <= 320
    assert min(scan["signal_norm"]) == -1 and max(scan["signal_norm"]) == 1 / 3
    assert scan["signal_norm"][-1] == -4 / 9
    assert scan["redundancy_norm"][x.index((count - 5.5) / 100)] == 1


def test_large_cohort_exposes_every_core_and_preserves_qc_between_stages(tmp_path, monkeypatch):
    from centatom.gui import plots_svg as studio

    for sub in ("refine", "atomize/atoms", "compare", "plot"):
        (tmp_path / sub).mkdir(parents=True)
    refined, summary, turnover = [], [], []
    for i in range(33):
        key = dict(sample=f"s{i:02}", chrom="Chr1")
        qc = {1: "edge_truncated", 2: "no_signal", 5: "low_confidence", 6: "low_confidence"}.get(i, "ok")
        refined.append(dict(key, start0=0, end0=700_000, refined_start0=100, refined_end0=200_100,
                            qc_status=qc, branch_conflict=int(i == 32)))
        covered = i not in (2, 3, 6)
        summary.append(dict(key, start0=100, end0=200_100, assigned_bp=200_000 if covered else 0,
                            qc_status="ok" if covered else "zero_coverage", median_div_jc="" if i == 4 else 0))
        if covered:
            atom = dict(start0=100, end0=200_100, bp=200_000, div_jc=0, channel="SAT", cluster="S")
            write_tsv(tmp_path / "atomize" / "atoms" / f"s{i:02}_Chr1.atoms.tsv.gz", list(atom), [atom])
        turnover.append(dict(key, Creation_Mb=0.05, Destruction_Mb=0.02))
    for path, rows in (("refine/refine_summary.tsv", refined), ("atomize/atomize_summary.tsv", summary),
                       ("compare/turnover_by_sample.tsv", turnover)):
        write_tsv(tmp_path / path, list(rows[0]), rows)

    reads = []
    monkeypatch.setattr(studio, "read_tsv", lambda p: reads.append(p.name) or read_tsv(p))
    p1 = studio.build_studio_payload(tmp_path, stage=1)
    assert p1["n_cores"] == 33 and reads == ["refine_summary.tsv"]
    p3 = studio.build_studio_payload(tmp_path, stage=3, previous=p1)
    assert p1["table_rows"][0]["median_div_jc"] == "NA"
    assert p3["dual_scan_list"] is p1["dual_scan_list"]
    monkeypatch.setattr(studio, "write_summary_xlsx", lambda *a: pytest.fail("Excel already written"))
    data = studio.build_studio_payload(tmp_path, stage=4, previous=p3)
    assert len(set(reads)) == len(reads)
    for key in ("table_rows", "dual_scan_list", "barcodes", "barcode_detail_list", "div_summary"):
        assert len(data[key]) == 33
    assert len(data["div_hist_list"]) == len(data["onion_2d_list"]) == 34
    assert data["div_hist_list"][-1]["chrom"] == "s32/Chr1"
    assert len(data["cli_figures"]["locus_portrait"]) == len(data["turnover_groups"][0]["rows"]) == 33
    table = data["table_rows"]
    assert [r["qc_status"] for r in table[:4]] == ["ok", "edge_truncated", "no_signal", "zero_coverage"]
    assert data["n_low_confidence"] == p1["n_low_confidence"] == p3["n_low_confidence"] == 2
    assert table[5]["qc_status"] == table[6]["qc_status"] == "low_confidence"
    assert table[6]["atom_qc"] == "zero_coverage"
    assert table[32]["branch_conflict"] and not table[0]["branch_conflict"]
    assert table[0]["median_div_jc"] == 0 and table[3]["median_div_jc"] == table[4]["median_div_jc"] == "NA"
    assert data["div_summary"][3]["median_djc"] is None
    json.dumps(data, allow_nan=False)


@pytest.mark.parametrize(("rep_bp", "channel"), [(22, "SAT"), (50, "SAT"), (51, "REP")])
def test_barcode_uses_majority_physical_coverage(rep_bp, channel):
    from centatom.gui.plots_svg import _compress_barcode_segments

    atoms = [dict(start0=0, end0=rep_bp, channel="REP", cluster="R"),
             dict(start0=rep_bp, end0=100, channel="SAT", cluster="S")]
    segment, = _compress_barcode_segments(atoms, 0, 100, 100, 0, n_bins=1)
    assert segment["ch"] == channel


def test_overflow_bin_conserves_mass_at_boundary_and_beyond():
    from centatom.gui.plots_svg import _build_div_hist_entry
    from centatom.plot_manuscript import divergence_stacks

    atoms = [dict(bp=bp, div_jc=d, channel=ch, cluster=ch)
             for bp, d, ch in [(1_500_001, 0.0999, "SAT"), (37, 0.10, "SAT"), (151, 3.2, "REP")]]
    stacks = divergence_stacks(((a["bp"], a["div_jc"], int(a["channel"] == "REP")) for a in atoms), 2)
    assert stacks[:, -1].tolist() == [37, 151]
    hist = _build_div_hist_entry(atoms, "A", "core")
    assert hist["unit"] == "Mb" and hist["overflow_from"] == 0.10
    assert hist["sat_bins"][-1] == 37e-6 and hist["rep_bins"][-1] == 151e-6
    assert round((sum(hist["sat_bins"]) + sum(hist["rep_bins"])) * 1e6) == hist["total_bp"] == stacks.sum()


def test_studio_gradient_equals_cli_per_core_bp_weighted_values(tmp_path):
    from centatom.gui.plots_svg import build_studio_payload
    from centatom.plot import _gradient_data, _read_atoms

    directory = tmp_path / "atomize"
    (directory / "atoms").mkdir(parents=True)
    summary = [dict(sample="s", chrom="c", start0=0, end0=1003)]
    write_tsv(directory / "atomize_summary.tsv", list(summary[0]), summary)
    atoms = [dict(start0=a, end0=b, bp=b-a, div_jc=d, channel=ch, cluster=ch)
             for a, b, d, ch in [(0, 7, 0.2, "SAT"), (7, 108, 0.02, "SAT"), (110, 438, 0.5, "REP"),
                                 (438, 455, 0.01, "SAT"), (455, 605, 0.08, "SAT"), (612, 1003, 0.01, "REP")]]
    write_tsv(directory / "atoms" / "s_c.atoms.tsv.gz", list(atoms[0]), atoms)
    cores, extents, _ = _read_atoms(directory, set())
    _gradient_data(cores, extents, tmp_path)
    gradient, = build_studio_payload(tmp_path)["onion_2d_list"]
    for row in read_tsv(tmp_path / "spatial_age_center_edge.tsv"):
        for metric in ("center_dJC", "edge_dJC", "center_minus_edge_dJC"):
            assert gradient["center_edge"][row["channel"]][metric] == float(row[metric])
    assert 0.01 < gradient["center_edge"]["SAT"]["center_dJC"] < 0.08


def test_windows_smoke_uses_only_indexed_cli_figure_keys(tmp_path):
    import re
    from centatom.gui.plots_svg import _collect_cli_figures

    script = Path(__file__).resolve().parents[1] / "packaging/windows/build_windows_portable.ps1"
    content = script.read_text(encoding="utf-8")
    keys = set(re.findall(r"\bcli_figures\.(\w+)", content))
    assert "locus_portrait" in keys
    assert keys <= _collect_cli_figures(tmp_path, [], True).keys()
    assert 'if (-not $FirstPortrait) { throw "No locus_portrait stem returned in cli_figures!" }' in content


def test_gui_sample_collisions_and_optional_normalization(tmp_path):
    paths = []
    for i, name in enumerate(("A.fa", "A.fa", "A_2.fa")):
        path = tmp_path / str(i) / name
        path.parent.mkdir()
        path.write_text(">chr01\nACGT\n")
        paths.append(path)
    state = _GuiState(tmp_path)
    sources, samples = state._prepare_sources(paths, normalize_chroms=True)
    assert [s.sample for s in sources] == list(samples.values()) == ["A", "A_2", "A_3"]
    assert all(s.chrom == "Chr1" and s.record == "chr01" for s in sources)
    sources, _ = state._prepare_sources([paths[0], paths[2], paths[1]])
    assert [s.sample for s in sources] == ["A", "A_2", "A_3"]
    assert all(s.chrom == "chr01" for s in sources)


@pytest.mark.parametrize("chrom,shared,can_normalize", [
    ("chr1", 0, True), ("Chr01", 1, False), ("scaffold_3", 0, False),
])
def test_gui_reports_unmatched_chromosome_names(tmp_path, chrom, shared, can_normalize):
    from centatom.gui.plots_svg import build_studio_payload

    ref = tmp_path / "refine"
    ref.mkdir()
    rows = [dict(sample=s, chrom=c, start0=0, end0=100, refined_start0=20, refined_end0=70)
            for s, c in (("A", "Chr01"), ("B", chrom))]
    write_tsv(ref / "refine_summary.tsv", list(rows[0]), rows)
    data = build_studio_payload(tmp_path)
    assert data["n_homologous_chroms"] == shared
    assert data["can_normalize_homologs"] is can_normalize
    assert data["cli_figures"]["signal_overview"] == []


def test_gui_validates_advanced_paths_before_output(tmp_path):
    state = _GuiState(tmp_path)
    files = sorted((Path(__file__).resolve().parents[1] / "examples/quickstart/data").glob("*.fa.gz"))
    out = tmp_path / "existing"
    out.mkdir()
    marker = out / "run_manifest.json"
    marker.write_text("previous")
    for field in ("annotate_lib", "signal_track", "truth_bed", "gene_dist"):
        with pytest.raises(FileNotFoundError, match=field):
            state.start_job({"mode": "cross", "fastas": files, field: tmp_path / "missing", "outdir": out})
    with pytest.raises(ValueError, match="sensitivity"):
        state.start_job({"mode": "single", "fasta": files[0], "sensitivity": "invalid"})
    assert not state.running and marker.read_text() == "previous"


def test_api_run_rejects_invalid_localization_before_preparing_output(tmp_path, studio_http):
    state, request = studio_http
    genome = tmp_path / "test.fa"
    genome.write_text(">Chr1\nACGT\n")
    out = tmp_path / "rejected"
    error = request("/api/run", 400, body=dict(fasta=genome, outdir=out, refine_mode="unknown"))
    assert "Localization mode" in json.loads(error)["error"]
    assert not state.running and not out.exists()


def test_advanced_options_and_signal_export_parity(tmp_path, studio_http):
    import gzip
    import numpy as np
    from centatom.io_utils import read_fasta, write_fasta

    state, request = studio_http
    data = Path(__file__).resolve().parents[1] / "examples/quickstart/data"
    files = []
    for name, chrom, path in zip("ABC", ("chr01", "Chr1", "1"), sorted(data.glob("*.fa.gz"))):
        _, seq = next(read_fasta(path))
        files.append(tmp_path / f"{name}.fa")
        write_fasta([(chrom, seq)], files[-1])
        if name == "A":
            write_fasta([("TestSAT", seq[280_000:285_000])], tmp_path / "known.fa")
    with gzip.open(tmp_path / "truth.bed.gz", "wt") as handle:
        handle.write("A/Chr1\t260000\t540000\n")
    track = tmp_path / "signal.bg"
    track.write_text("A/Chr1\t200000\t300000\t0.8\nA/Chr1\t300000\t400000\t4.2\n")
    np.savez(tmp_path / "genes.npz", samples=list("ABC"), chromosomes=["Chr1"],
             D_gene_chr=[[[0, .15, .3], [.15, 0, .2], [.3, .2, 0]]])
    options = dict(refine_mode="satellite", sensitivity="sensitive", annotate_lib=str(tmp_path / "known.fa"),
                   truth_bed=str(tmp_path / "truth.bed.gz"), normalize_chroms=True,
                   signal_track=str(track), signal_label="CENH3 ChIP/input", gene_dist=str(tmp_path / "genes.npz"))
    out = tmp_path / "studio"
    request("/api/run", body=dict(options, mode="cross", fastas=files, threads=2, outdir=out))
    deadline = time.monotonic() + 120
    while state.running and time.monotonic() < deadline:
        time.sleep(0.1)
    assert not state.running and not state.error, state.error
    manifest = json.loads((out / "run_manifest.json").read_text())
    assert {k: manifest[k] for k in options} == options
    assert {r["refine_mode"] for r in read_tsv(out / "refine/refine_summary.tsv")} == {"satellite"}
    assert "-k 11" in (out / "atomize/minimap2.log").read_text()
    assert [r["record"] for r in read_tsv(out / "core_manifest.tsv")] == ["chr01", "Chr1", "1"]
    assert any(row["permutations"] == "9999" for row in read_tsv(out / "compare/mantel_vs_gene.tsv"))
    data = json.loads(request("/api/payload"))["payload"]
    assert data["refine_mode"] == "satellite"
    assert data["n_homologous_chroms"] == 1 and not data["can_normalize_homologs"]
    assert data["turnover_groups"][0]["gene_distance"]
    assert data["barcode_detail_list"][0]["reference"]
    assert "TestSAT" in data["barcode_detail_list"][0]["sub_tracks"][0]["name"]
    figures = data["cli_figures"]
    assert len(figures["signal_overview"]) == 1
    assert not list((out / "plot").rglob("*.svg"))
    for kind in ("locus_portrait", "signal_overview"):
        stem = figures[kind][0]["stem"]
        url = f"/api/figure_file?path={stem}&fmt="
        png = out / "plot" / f"{stem}.png"
        preview = png.read_bytes()
        png.unlink()
        assert request(url + "png") == preview
        svg = request(url + "svg").decode()
        assert "CENH3 ChIP/input" in svg and "Peak 4.2×" in svg and "TestSAT" in svg
        assert "<text" in svg and "<image" not in svg and "Arial" in svg
        if kind == "locus_portrait":
            assert ">E</text>" in svg and "#8c510a" in svg
        else:
            assert "CentAtom core" in svg and "B / Chr1" not in svg
            assert request(url + "tiff").startswith(b"II*\x00")
        pdf = request(url + "pdf")
        assert pdf.startswith(b"%PDF-") and b"/FontFile2" in pdf and b"/Subtype /Image" not in pdf


def test_portable_output_can_contain_cwd_but_rejects_runtime_and_input(tmp_path, monkeypatch):
    state = _GuiState(tmp_path)
    project = tmp_path / "工作" / "20261216-ycy软件test"
    app = project / "CentAtom"
    app.mkdir(parents=True)
    monkeypatch.chdir(app)
    genome = tmp_path / "参考基因组及相关注释" / "wheat.fa"
    genome.parent.mkdir()
    genome.write_text(">1A\nACGT")
    runtime = tmp_path / "_MEI123"
    runtime.mkdir()
    monkeypatch.setattr(sys, "_MEIPASS", str(runtime), raising=False)
    for path in (project, app):
        assert state._prepare_output(path, [genome]) == path.resolve()
    link = tmp_path / "alias"
    link.symlink_to(project, target_is_directory=True)
    for unsafe in (link, Path.home(), Path.home().parent, Path(Path.cwd().anchor),
                   runtime, runtime / "child", runtime.parent):
        with pytest.raises(ValueError, match="Unsafe output directory"):
            state._prepare_output(unsafe, [])
    alias = app / "genome-link.fa"
    alias.symlink_to(genome)
    with pytest.raises(ValueError, match="Input files must be outside"):
        state._prepare_output(project, [alias])
    with pytest.raises(ValueError, match="Input files must be outside"):
        state._prepare_output(genome.parent, [alias])


def test_output_validation_precedes_worker_and_genome_scan(tmp_path, monkeypatch):
    from centatom.gui import server

    state = _GuiState(tmp_path)
    genome = tmp_path / "input.fa"
    genome.write_text(">1A\nACGT")
    out = tmp_path / "output"
    out.mkdir()
    marker = out / "run_manifest.json"
    marker.write_text("previous run")
    monkeypatch.setattr(server.threading.Thread, "start", lambda *_: pytest.fail("worker started"))
    monkeypatch.setattr(server, "fasta_sources", lambda *_: pytest.fail("FASTA scan started"))
    for config in [dict(outdir=genome.parent), dict(outdir=out, truth_bed=marker)]:
        with pytest.raises(ValueError, match="Input files must be outside"):
            state.start_job(dict(config, fasta=genome))

    def denied(*, dir):
        raise PermissionError(f"Cannot write {dir}")

    monkeypatch.setattr(server.tempfile, "TemporaryFile", denied)
    with pytest.raises(PermissionError, match="Cannot write"):
        state.start_job(dict(fasta=genome, outdir=out))
    assert not state.running and state.run_id == 0
    assert marker.read_text() == "previous run"


def test_studio_reports_indexing_and_record_progress_before_payload(tmp_path, monkeypatch):
    state = _GuiState(tmp_path)
    genome = tmp_path / "draft.fa"
    genome.write_text(">Chr1\n" + "N" * 10000 + "\n>Chr2\n" + "N" * 10000)
    indexing, resume, halfway, finish = (threading.Event() for _ in range(4))
    prepare = state._prepare_sources
    update = state._refine_progress

    def pause_scan(*args, **kwargs):
        indexing.set()
        assert resume.wait(10)
        return prepare(*args, **kwargs)

    def pause_progress(done, total):
        update(done, total)
        if done == 1:
            halfway.set()
            assert finish.wait(10)

    monkeypatch.setattr(state, "_prepare_sources", pause_scan)
    monkeypatch.setattr(state, "_refine_progress", pause_progress)
    try:
        state.start_job(dict(fasta=genome, threads=2))
        assert indexing.wait(5)
        snap = state.snapshot()
        assert snap["overall_pct"] == 8 and snap["step_states"][0]["time"] == "indexing..."
        assert Path(snap["outdir"]).is_dir()
        resume.set()
        assert halfway.wait(5)
        snap = state.snapshot()
        assert snap["overall_pct"] == 18 and snap["step_states"][0]["time"] == "1/2"
        assert snap["payload_version"] == 1
    finally:
        resume.set()
        finish.set()
    deadline = time.monotonic() + 10
    while state.running and time.monotonic() < deadline:
        time.sleep(.01)
    snap = state.snapshot()
    assert not snap["running"] and snap["overall_pct"] == 28
    assert snap["step_states"][0]["status"] == "done" and snap["step_states"][0]["time"].endswith("s")


def test_studio_reruns_keep_cache_and_refresh_figure_inputs(tmp_path, monkeypatch):
    from centatom.gui import server

    state = _GuiState(tmp_path)
    out = tmp_path / "result"
    fasta = Path(__file__).resolve().parents[1] / "examples/quickstart/data/accA_Chr1.fa.gz"
    truth = tmp_path / "truth.bed"
    truth.write_text("Chr1\t260000\t540000\n")
    jobs = []
    plot = server.plot_results

    def capture(*args, **kw):
        jobs.append(kw["truth_bed"])
        return plot(*args, **kw)

    monkeypatch.setattr(server, "plot_results", capture)

    def run(**options):
        state.start_job(dict(fasta=fasta, outdir=out, threads=2, refine_mode="te", **options))
        deadline = time.monotonic() + 60
        while state.running and time.monotonic() < deadline:
            time.sleep(0.05)
        assert not state.running and not state.error, state.error
        return json.loads((out / "run_manifest.json").read_text())["cache_reuse"]

    assert run() == {"build_lib": False, "atomize": False}
    primary = out / ".centatom_cache"
    assert (primary / "downstream_state.json").is_file()
    assert list((tmp_path / ".centatom_cache").glob("candidate-*.npz"))
    monkeypatch.setattr(server, "build_library", lambda *a, **kw: pytest.fail("unexpected build"))
    with monkeypatch.context() as scoped:
        scoped.setattr(server, "atomize_sources", lambda *a, **kw: pytest.fail("unexpected remap"))
        assert run(truth_bed=truth) == {"build_lib": True, "atomize": True}
    assert state.payload["barcode_detail_list"][0]["reference"]
    assert run(sensitivity="sensitive") == {"build_lib": True, "atomize": False}
    assert jobs == [None, truth, None]
    assert "-k 11" in (out / "atomize/minimap2.log").read_text()
    assert not state.payload["barcode_detail_list"][0]["reference"]


def test_studio_rejects_symlinked_cache_before_starting(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / ".centatom_cache").symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="Unsafe output folder"):
        _GuiState(tmp_path)._prepare_output(out, [])
