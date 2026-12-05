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

from centatom import cli
from centatom.gui.plots_svg import render_svg_to_format, write_summary_xlsx
from centatom.gui.server import _GuiState, create_server
from centatom.io_utils import resolve_minimap2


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


def test_gui_pipeline_runner_and_payload_end_to_end(tmp_path):
    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(str(p) for p in qdata.glob("*.fa.gz"))
    assert len(fastas) >= 2

    state = _GuiState(tmp_path)
    run_outdir = tmp_path / "gui_cross_out"
    # Request 999 threads to verify strict clamping at host os.cpu_count()
    state.start_job({
        "mode": "cross",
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
        assert st["ram_gb"] > 0.0
        if not st["running"]:
            final_status = st
            break
        time.sleep(0.2)

    assert final_status is not None
    assert final_status["error"] == ""
    assert final_status["overall_pct"] == 100
    assert all(s["status"] == "done" for s in final_status["step_states"])

    payload = final_status["payload"]
    assert payload["n_cores"] == 2
    assert payload["n_samples"] == 2
    assert len(payload["table_rows"]) == 2
    assert len(payload["barcodes"]) == 2
    assert payload["spacing"]["dom_period"] > 0
    assert len(payload["spacing"]["lags"]) == 351
    assert any(r["lost"] > 0 or r["gained"] > 0 for r in payload["turnover"]["rows"])
    assert (run_outdir / "CentAtom_Summary.xlsx").is_file()
    assert (run_outdir / "refine" / "refined_centromeres.bed").is_file()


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
                info = json.loads(resp.read().decode("utf-8"))
                assert info["version"] == "1.0.0"
        except (urllib.error.URLError, PermissionError, socket.error) as exc:
            # Skip socket connect assertion only if running inside a zero-network OS sandbox
            if "Operation not permitted" not in str(exc):
                raise
    finally:
        server.shutdown()
        server.server_close()


def test_gui_same_outdir_rerun_and_organelle_filtering(tmp_path):
    """Re-running a new genome (with ChrM/ChrC) in the SAME outdir must purge stale atoms and skip organelles."""
    repo_root = Path(__file__).resolve().parent.parent
    qdata = repo_root / "examples" / "quickstart" / "data"
    fastas = sorted(str(p) for p in qdata.glob("*.fa.gz"))
    shared_out = tmp_path / "Run_01"
    state = _GuiState(tmp_path)

    # Run #1: accA_Chr1 into Run_01
    state.start_job({
        "mode": "single",
        "threads": 2,
        "fasta": fastas[0],
        "outdir": str(shared_out),
    })
    deadline = time.time() + 60.0
    while time.time() < deadline and state.snapshot()["running"]:
        time.sleep(0.15)
    assert state.snapshot()["error"] == ""
    assert state.snapshot()["overall_pct"] == 100

    # Build a synthetic multi-record FASTA with Chr1, Chr2 + ChrM + ChrC
    from centatom.io_utils import read_fasta, write_fasta

    _, seq_a = next(read_fasta(fastas[0]))
    _, seq_b = next(read_fasta(fastas[1]))
    col_like = tmp_path / "Col-CEN_v1.2.fasta"
    write_fasta([
        ("Chr1", seq_a),
        ("Chr2", seq_b),
        ("ChrM", b"ACGT" * 5000),
        ("ChrC", b"TGCA" * 5000),
    ], col_like)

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
    p2 = st2["payload"]
    assert p2["n_cores"] == 2
    assert p2["n_samples"] == 1
    assert [d["chrom"] for d in p2["dual_scan_list"]] == ["Chr1", "Chr2"]
    assert [d["chrom"] for d in p2["locus_portrait_list"]] == ["Chr1", "Chr2"]
    assert p2["locus_portrait_list"][0]["selfsim_n"] == 240
    assert len(p2["locus_portrait_list"][0]["selfsim_b64"]) > 0
    assert [d["chrom"] for d in p2["spacing_list"]] == ["ALL", "Chr1", "Chr2"]
    assert [d["chrom"] for d in p2["barcode_detail_list"]] == ["Chr1", "Chr2"]
    assert p2["barcode_detail_list"][0]["segments"][-1]["u1"] > 0.90
    assert [d["chrom"] for d in p2["div_hist_list"]] == ["ALL", "Chr1", "Chr2"]
    assert p2["div_hist"]["n_bins"] == 28
    assert [d["chrom"] for d in p2["onion_2d_list"]] == ["ALL", "Chr1", "Chr2"]
    assert len(p2["onion_2d_list"][1]["sat_q25"]) == 20
    assert len(p2["onion_2d_list"][1]["young_pct"]) == 20
