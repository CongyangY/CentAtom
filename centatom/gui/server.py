"""Zero-dependency local HTTP + native OS dialog server for CentAtom Desktop Studio."""

from __future__ import annotations

import argparse
import ctypes
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback
import webbrowser

from .. import __version__
from ..atomize import atomize_sources
from ..compare import compare_atoms
from ..fast_kmer import _fast_kmer
from ..io_utils import (
    SequenceSource,
    check_minimap2_status,
    fasta_sources,
    load_sequences,
    write_tsv,
)
from ..library import build_library
from ..plot import plot_results
from ..refine import refine_sources
from .plots_svg import build_studio_payload, render_svg_to_format, write_summary_xlsx

FASTA_EXT_RE = re.compile(r"\.(fa|fasta|fna|fas)(\.gz)?$", re.IGNORECASE)


# ================= LIGHTWEIGHT CROSS-PLATFORM CPU & RAM MONITOR =================
class _SystemMonitor:
    """Samples real host CPU utilization (%) and process/system RAM (GB) without requiring psutil."""

    def __init__(self):
        self._lock = threading.Lock()
        self._prev_win_times = None
        self._psutil = None
        try:
            import psutil  # type: ignore

            self._psutil = psutil
            psutil.cpu_percent(interval=None)
        except Exception:
            self._psutil = None

    def sample(self) -> tuple[float, float]:
        with self._lock:
            cpu_pct = self._sample_cpu()
            ram_gb = self._sample_ram_gb()
            return round(cpu_pct, 1), round(ram_gb, 2)

    def _sample_cpu(self) -> float:
        if self._psutil is not None:
            try:
                return float(self._psutil.cpu_percent(interval=None))
            except Exception:
                pass
        if os.name == "nt":
            try:
                class FILETIME(ctypes.Structure):
                    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]

                idle, kernel, user = FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetSystemTimes(
                    ctypes.byref(idle), ctypes.byref(kernel), ctypes.byref(user)
                ):
                    def to_u64(ft):
                        return (ft.dwHighDateTime << 32) | ft.dwLowDateTime

                    cur = (to_u64(idle), to_u64(kernel), to_u64(user))
                    prev = self._prev_win_times
                    self._prev_win_times = cur
                    if prev is not None:
                        d_idle = cur[0] - prev[0]
                        d_total = (cur[1] - prev[1]) + (cur[2] - prev[2])
                        if d_total > 0:
                            return max(0.0, min(100.0, (1.0 - d_idle / d_total) * 100.0))
            except Exception:
                pass
        if hasattr(os, "getloadavg"):
            try:
                ncpu = max(1, os.cpu_count() or 1)
                return max(0.0, min(100.0, (os.getloadavg()[0] / ncpu) * 100.0))
            except OSError:
                pass
        return 0.0

    def _sample_ram_gb(self) -> float:
        if self._psutil is not None:
            try:
                proc = self._psutil.Process(os.getpid())
                rss = proc.memory_info().rss
                for child in proc.children(recursive=True):
                    try:
                        rss += child.memory_info().rss
                    except Exception:
                        pass
                return rss / (1024 ** 3)
            except Exception:
                pass
        if sys.platform != "win32":
            try:
                import resource

                ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                # macOS reports bytes; Linux reports kilobytes
                scale = (1024 ** 3) if sys.platform == "darwin" else (1024 ** 2)
                return max(0.05, ru / scale)
            except Exception:
                pass
        else:
            try:
                class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
                    _fields_ = [
                        ("cb", ctypes.c_uint32),
                        ("PageFaultCount", ctypes.c_uint32),
                        ("PeakWorkingSetSize", ctypes.c_size_t),
                        ("WorkingSetSize", ctypes.c_size_t),
                        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                        ("PagefileUsage", ctypes.c_size_t),
                        ("PeakPagefileUsage", ctypes.c_size_t),
                    ]

                pmc = PROCESS_MEMORY_COUNTERS()
                pmc.cb = ctypes.sizeof(PROCESS_MEMORY_COUNTERS)
                handle = ctypes.windll.kernel32.GetCurrentProcess()
                if ctypes.windll.psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                    return max(0.05, pmc.WorkingSetSize / (1024 ** 3))
            except Exception:
                pass
        return 0.25


# ================= NATIVE OS FILE & FOLDER PICKERS =================
def _scan_folder_fastas(folder: Path) -> list[str]:
    if not folder.is_dir():
        return []
    matched = []
    for entry in sorted(folder.iterdir()):
        if entry.is_file() and FASTA_EXT_RE.search(entry.name):
            matched.append(str(entry.resolve()))
    if not matched:
        for sub in sorted(folder.iterdir()):
            if sub.is_dir():
                for entry in sorted(sub.iterdir()):
                    if entry.is_file() and FASTA_EXT_RE.search(entry.name):
                        matched.append(str(entry.resolve()))
    return matched


def _file_info_list(paths: list[str]) -> list[dict]:
    items = []
    for p in paths:
        fp = Path(p)
        if fp.is_file():
            sz = fp.stat().st_size
            if sz >= 1024 * 1024:
                sz_str = f"{sz / (1024 * 1024):.1f} MB"
            elif sz >= 1024:
                sz_str = f"{sz / 1024:.1f} KB"
            else:
                sz_str = f"{sz} B"
            items.append({"name": fp.name, "path": str(fp.resolve()), "size": sz_str})
    return items


def open_native_dialog(dialog_mode: str, initial_dir: str | None = None) -> dict:
    """Open native Windows Explorer / macOS Finder / Tk file or folder dialog."""
    start_dir = str(Path(initial_dir).expanduser()) if initial_dir and Path(initial_dir).exists() else str(Path.home())

    # 1. macOS native Cocoa Finder dialog via osascript
    if sys.platform == "darwin":
        try:
            if dialog_mode == "single_file":
                script = 'POSIX path of (choose file with prompt "Select Genome FASTA (.fa / .fna / .fa.gz)")'
                proc = subprocess.run(["osascript", "-e", script], capture_output=True, text=True, check=False)
                if proc.returncode == 0 and proc.stdout.strip():
                    return {"files": _file_info_list([proc.stdout.strip()])}
                return {"cancelled": True, "files": []}
            if dialog_mode == "multi_files":
                script = (
                    'set picked to choose file with prompt "Select Genome FASTA Files (Cmd/Shift for multi-select)" '
                    "with multiple selections allowed\n"
                    'set out to ""\n'
                    "repeat with f in picked\n"
                    'set out to out & (POSIX path of f) & linefeed\n'
                    "end repeat\n"
                    "return out"
                )
                proc = subprocess.run(["osascript", "-e", script], capture_output=True, text=True, check=False)
                if proc.returncode == 0 and proc.stdout.strip():
                    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
                    return {"files": _file_info_list(lines)}
                return {"cancelled": True, "files": []}
            if dialog_mode in ("import_folder", "output_folder"):
                prompt = "Select Folder Containing Genome FASTAs" if dialog_mode == "import_folder" else "Choose Output Folder"
                script = f'POSIX path of (choose folder with prompt "{prompt}")'
                proc = subprocess.run(["osascript", "-e", script], capture_output=True, text=True, check=False)
                if proc.returncode == 0 and proc.stdout.strip():
                    folder = Path(proc.stdout.strip()).resolve()
                    if dialog_mode == "output_folder":
                        return {"folder": str(folder)}
                    return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
                return {"cancelled": True, "files": []}
        except Exception:
            pass

    # 2. Windows PowerShell WinForms native dialog (works even without tkinter in embedded Python)
    if os.name == "nt":
        try:
            if dialog_mode in ("single_file", "multi_files"):
                multi = "$true" if dialog_mode == "multi_files" else "$false"
                ps = (
                    "Add-Type -AssemblyName System.Windows.Forms; "
                    "$dlg = New-Object System.Windows.Forms.OpenFileDialog; "
                    f"$dlg.InitialDirectory = '{start_dir.replace(chr(39), chr(39)*2)}'; "
                    "$dlg.Filter = 'FASTA Assemblies (*.fa;*.fasta;*.fna;*.fas;*.gz)|*.fa;*.fasta;*.fna;*.fas;*.gz|All Files (*.*)|*.*'; "
                    f"$dlg.Multiselect = {multi}; "
                    "if ($dlg.ShowDialog() -eq 'OK') { $dlg.FileNames -join \"`n\" }"
                )
                proc = subprocess.run(
                    ["powershell", "-NoProfile", "-STA", "-Command", ps],
                    capture_output=True, text=True, check=False,
                )
                if proc.returncode == 0 and proc.stdout.strip():
                    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
                    return {"files": _file_info_list(lines)}
                return {"cancelled": True, "files": []}
            if dialog_mode in ("import_folder", "output_folder"):
                desc = "Select folder with FASTA genomes" if dialog_mode == "import_folder" else "Choose CentAtom output folder"
                ps = (
                    "Add-Type -AssemblyName System.Windows.Forms; "
                    "$dlg = New-Object System.Windows.Forms.FolderBrowserDialog; "
                    f"$dlg.Description = '{desc}'; "
                    "$dlg.ShowNewFolderButton = $true; "
                    "if ($dlg.ShowDialog() -eq 'OK') { $dlg.SelectedPath }"
                )
                proc = subprocess.run(
                    ["powershell", "-NoProfile", "-STA", "-Command", ps],
                    capture_output=True, text=True, check=False,
                )
                if proc.returncode == 0 and proc.stdout.strip():
                    folder = Path(proc.stdout.strip()).resolve()
                    if dialog_mode == "output_folder":
                        return {"folder": str(folder)}
                    return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
                return {"cancelled": True, "files": []}
        except Exception:
            pass

    # 3. Cross-platform Tkinter fallback
    try:
        import tkinter as tk
        from tkinter import filedialog

        root = tk.Tk()
        root.withdraw()
        try:
            root.attributes("-topmost", True)
        except Exception:
            pass
        filetypes = [
            ("FASTA files", "*.fa *.fasta *.fna *.fas *.fa.gz *.fasta.gz *.fna.gz *.fas.gz *.gz"),
            ("All files", "*.*"),
        ]
        if dialog_mode == "single_file":
            picked = filedialog.askopenfilename(initialdir=start_dir, filetypes=filetypes)
            root.destroy()
            return {"files": _file_info_list([picked])} if picked else {"cancelled": True, "files": []}
        if dialog_mode == "multi_files":
            picked = filedialog.askopenfilenames(initialdir=start_dir, filetypes=filetypes)
            root.destroy()
            return {"files": _file_info_list(list(picked))} if picked else {"cancelled": True, "files": []}
        folder_picked = filedialog.askdirectory(initialdir=start_dir)
        root.destroy()
        if not folder_picked:
            return {"cancelled": True, "files": []}
        folder = Path(folder_picked).resolve()
        if dialog_mode == "output_folder":
            return {"folder": str(folder)}
        return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
    except Exception as exc:
        return {"error": f"Native file dialog unavailable: {exc}", "files": []}


# ================= BACKGROUND PIPELINE RUNNER STATE =================
class _GuiState:
    def __init__(self, default_workdir: Path):
        self.lock = threading.Lock()
        self.monitor = _SystemMonitor()
        self.default_workdir = default_workdir
        self.running = False
        self.mode = "single"
        self.threads = max(1, min(os.cpu_count() or 4, 4))
        self.started_at = 0.0
        self.elapsed_sec = 0.0
        self.overall_pct = 0
        self.unlocked_step = 0
        self.error = ""
        self.outdir: Path | None = None
        self.step_states = [
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
        ]
        self.payload: dict | None = None

    def snapshot(self) -> dict:
        cpu_pct, ram_gb = self.monitor.sample()
        with self.lock:
            elapsed = (time.perf_counter() - self.started_at) if self.running else self.elapsed_sec
            return {
                "running": self.running,
                "mode": self.mode,
                "threads": self.threads,
                "elapsed_sec": round(elapsed, 1),
                "overall_pct": self.overall_pct,
                "unlocked_step": self.unlocked_step,
                "cpu_pct": cpu_pct,
                "ram_gb": ram_gb,
                "step_states": list(self.step_states),
                "error": self.error,
                "outdir": str(self.outdir) if self.outdir else "",
                "payload": self.payload,
            }

    def start_job(self, config: dict):
        with self.lock:
            if self.running:
                raise RuntimeError("A CentAtom pipeline run is already in progress.")
            max_cpu = max(1, os.cpu_count() or 1)
            self.running = True
            self.mode = config.get("mode", "single")
            self.threads = max(1, min(max_cpu, int(config.get("threads", 1))))
            self.started_at = time.perf_counter()
            self.elapsed_sec = 0.0
            self.overall_pct = 4
            self.unlocked_step = 0
            self.error = ""
            self.step_states = [
                {"status": "run", "time": ""},
                {"status": "wait", "time": ""},
                {"status": "wait", "time": ""},
                {"status": "wait", "time": ""},
            ]
            self.payload = None

        worker = threading.Thread(target=self._run_worker, args=(config,), daemon=True)
        worker.start()

    def _prepare_sources(self, fasta_paths: list[Path], outdir: Path) -> tuple[list[SequenceSource], dict[str, str]]:
        """Build SequenceSource list while safely disambiguating duplicate sample stems across folders."""
        raw_sources = []
        stem_counts: dict[str, int] = {}
        path_to_sample: dict[str, str] = {}
        for raw_p in fasta_paths:
            p = Path(raw_p).expanduser().resolve()
            if not p.is_file():
                raise FileNotFoundError(f"Input FASTA file not found: {p}")
            base = p.stem
            if p.suffix.lower() == ".gz":
                base = Path(base).stem
            base = re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("_") or "Sample"
            if base in stem_counts:
                stem_counts[base] += 1
                sample_id = f"{base}_{stem_counts[base]}"
            else:
                stem_counts[base] = 1
                sample_id = base
            path_to_sample[str(p)] = sample_id
            for src in fasta_sources([p]):
                raw_sources.append(
                    SequenceSource(sample_id, src.chrom, src.path, src.record, src.start0, src.end0)
                )
        if not raw_sources:
            raise ValueError("No valid FASTA sequences were provided.")
        return raw_sources, path_to_sample

    def _run_worker(self, config: dict):
        from threadpoolctl import threadpool_limits

        for key in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
        ):
            os.environ[key] = "1"

        try:
            outdir = Path(config.get("outdir") or (self.default_workdir / "Run_01")).expanduser().resolve()
            outdir.mkdir(parents=True, exist_ok=True)
            with self.lock:
                self.outdir = outdir

            if config.get("mode") == "cross":
                raw_files = [Path(x) for x in config.get("fastas", []) if str(x).strip()]
                if len(raw_files) < 2:
                    raise ValueError("Cross-Species / Pangenome mode requires at least 2 FASTA files.")
            else:
                single_fa = str(config.get("fasta", "")).strip()
                if not single_fa:
                    raise ValueError("Please select an input Genome FASTA file.")
                raw_files = [Path(single_fa)]

            sources, path_to_sample = self._prepare_sources(raw_files, outdir)
            ref_path = str(Path(config["ref_fasta"]).expanduser().resolve()) if config.get("ref_fasta") else ""
            ref_sample = path_to_sample.get(ref_path)

            threads = self.threads
            with threadpool_limits(limits=1, user_api="blas"):
                # Step 1: Whole-chromosome localization & boundary refinement
                t0 = time.perf_counter()
                refine_dir = outdir / "refine"
                refined = refine_sources(sources, refine_dir, threads=threads, refine_mode="auto", coarse_locator="auto")
                write_tsv(
                    outdir / "core_manifest.tsv",
                    ("sample", "chrom", "fasta_path", "record", "start0", "end0"),
                    (
                        dict(
                            sample=s.sample, chrom=s.chrom, fasta_path=s.path,
                            record=s.record, start0=s.start0, end0=s.end0,
                        )
                        for s in refined
                    ),
                )
                d1 = time.perf_counter() - t0
                p1 = build_studio_payload(outdir)
                with self.lock:
                    self.step_states[0] = {"status": "done", "time": f"{d1:.1f}s"}
                    self.step_states[1] = {"status": "run", "time": ""}
                    self.overall_pct = 28
                    self.unlocked_step = 1
                    self.payload = p1

                # Step 2: De novo satellite & retrotransposon library discovery
                t1 = time.perf_counter()
                lib_dir = outdir / "build-lib"
                build_library(((s.name, seq) for s, seq in load_sequences(refined)), lib_dir, threads=threads)
                d2 = time.perf_counter() - t1
                p2 = build_studio_payload(outdir)
                with self.lock:
                    self.step_states[1] = {"status": "done", "time": f"{d2:.1f}s"}
                    self.step_states[2] = {"status": "run", "time": ""}
                    self.overall_pct = 56
                    self.unlocked_step = 2
                    self.payload = p2

                # Step 3: Non-overlapping nested repeat atomization
                t2 = time.perf_counter()
                atom_dir = outdir / "atomize"
                atomize_sources(
                    refined,
                    lib_dir / "centatom_lib.fa",
                    lib_dir / "centatom_lib_meta.tsv",
                    atom_dir,
                    sensitivity="standard",
                    threads=threads,
                )
                d3 = time.perf_counter() - t2
                p3 = build_studio_payload(outdir)
                with self.lock:
                    self.step_states[2] = {"status": "done", "time": f"{d3:.1f}s"}
                    self.step_states[3] = {"status": "run", "time": ""}
                    self.overall_pct = 82
                    self.unlocked_step = 3
                    self.payload = p3

                # Step 4: Comparative turnover & publication vector plots
                t3 = time.perf_counter()
                comp_dir = outdir / "compare"
                compare_atoms(atom_dir, comp_dir, reference_samples=ref_sample)
                plot_results(atom_dir, comp_dir, outdir / "plot", refine_dir=refine_dir)
                p4 = build_studio_payload(outdir)
                d4 = time.perf_counter() - t3

                total_elapsed = time.perf_counter() - self.started_at
                (outdir / "run_manifest.json").write_text(
                    json.dumps(
                        {
                            "version": __version__,
                            "gui_mode": config.get("mode", "single"),
                            "threads": threads,
                            "stage_seconds": {
                                "refine": round(d1, 3),
                                "build-lib": round(d2, 3),
                                "atomize": round(d3, 3),
                                "compare_and_plot": round(d4, 3),
                            },
                            "total_seconds": round(total_elapsed, 3),
                            "n_cores": len(refined),
                        },
                        indent=2,
                    )
                    + "\n",
                    encoding="utf-8",
                )

                with self.lock:
                    self.step_states[3] = {"status": "done", "time": f"{d4:.1f}s"}
                    self.overall_pct = 100
                    self.unlocked_step = 4
                    self.elapsed_sec = total_elapsed
                    self.payload = p4
                    self.running = False

        except Exception as exc:
            traceback.print_exc()
            with self.lock:
                self.error = str(exc)
                self.elapsed_sec = time.perf_counter() - self.started_at
                for st in self.step_states:
                    if st["status"] == "run":
                        st["status"] = "wait"
                self.running = False


def _locate_quickstart_examples() -> tuple[str, list[dict]]:
    candidates = []
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        candidates.append(Path(meipass) / "examples" / "quickstart" / "data")
    if getattr(sys, "executable", None):
        candidates.append(Path(sys.executable).resolve().parent / "examples" / "quickstart" / "data")
    pkg_root = Path(__file__).resolve().parent.parent.parent
    candidates.append(pkg_root / "examples" / "quickstart" / "data")

    for data_dir in candidates:
        if data_dir.is_dir():
            files = _file_info_list(_scan_folder_fastas(data_dir))
            if files:
                return files[0]["path"], files
    return "", []


def create_server(host: str = "127.0.0.1", port: int = 0, workdir: Path | None = None) -> ThreadingHTTPServer:
    default_out = (Path(workdir) if workdir else (Path.home() / "CentAtom_Results")).resolve()
    gui_state = _GuiState(default_out)
    studio_html_path = Path(__file__).resolve().parent / "studio.html"

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            # Keep terminal quiet during 500ms telemetry polling
            return

        def _send_json(self, obj: dict, status: int = HTTPStatus.OK):
            body = json.dumps(obj).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _read_json(self) -> dict:
            length = int(self.headers.get("Content-Length") or "0")
            if length <= 0:
                return {}
            return json.loads(self.rfile.read(length).decode("utf-8"))

        def do_GET(self):
            path = self.path.split("?", 1)[0]
            if path in ("/", "/index.html"):
                html_bytes = studio_html_path.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", str(len(html_bytes)))
                self.end_headers()
                self.wfile.write(html_bytes)
                return

            if path == "/api/system":
                mm2_path, mm2_ver = check_minimap2_status()
                demo_single, demo_cross = _locate_quickstart_examples()
                self._send_json({
                    "version": __version__,
                    "max_cpus": max(1, os.cpu_count() or 1),
                    "minimap2_ready": bool(mm2_path),
                    "minimap2_path": mm2_path or "",
                    "minimap2_version": mm2_ver,
                    "fast_kmer": bool(_fast_kmer is not None),
                    "default_outdir": str((default_out / "Run_01").resolve()),
                    "default_cross_outdir": str((default_out / "Pangenome_01").resolve()),
                    "demo_single_fasta": demo_single,
                    "demo_cross_fastas": demo_cross,
                })
                return

            if path == "/api/status":
                self._send_json(gui_state.snapshot())
                return

            if path == "/api/download_xlsx":
                snap = gui_state.snapshot()
                outdir = Path(snap["outdir"]) if snap["outdir"] else None
                rows = (snap["payload"] or {}).get("table_rows") or []
                if outdir and rows:
                    xlsx_file = write_summary_xlsx(rows, outdir / "CentAtom_Summary.xlsx")
                    data = xlsx_file.read_bytes()
                    self.send_response(HTTPStatus.OK)
                    self.send_header(
                        "Content-Type",
                        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    )
                    self.send_header("Content-Disposition", 'attachment; filename="CentAtom_Summary.xlsx"')
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
                    return
                self._send_json({"error": "No completed summary table available yet."}, HTTPStatus.BAD_REQUEST)
                return

            self.send_error(HTTPStatus.NOT_FOUND)

        def do_POST(self):
            path = self.path.split("?", 1)[0]
            try:
                body = self._read_json()
            except Exception as exc:
                self._send_json({"error": f"Invalid JSON request: {exc}"}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/dialog":
                res = open_native_dialog(body.get("mode", "single_file"), body.get("initial_dir"))
                self._send_json(res)
                return

            if path == "/api/run":
                try:
                    gui_state.start_job(body)
                    self._send_json({"started": True})
                except Exception as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/export_figure":
                try:
                    fmt = str(body.get("format", "svg")).lower()
                    plot_id = re.sub(r"[^A-Za-z0-9_-]+", "_", str(body.get("plot_id", "figure")))
                    svg_markup = str(body.get("svg_markup", ""))
                    raw = render_svg_to_format(svg_markup, fmt, dpi=300)

                    # Also persist exported figure into outdir/studio_exports/ if a run outdir exists
                    snap = gui_state.snapshot()
                    if snap["outdir"]:
                        exp_dir = Path(snap["outdir"]) / "studio_exports"
                        exp_dir.mkdir(parents=True, exist_ok=True)
                        (exp_dir / f"CentAtom_{plot_id}_Arial.{fmt}").write_bytes(raw)

                    mime = {
                        "svg": "image/svg+xml; charset=utf-8",
                        "pdf": "application/pdf",
                        "png": "image/png",
                        "tiff": "image/tiff",
                    }.get(fmt, "application/octet-stream")
                    filename = f"CentAtom_{plot_id}_Arial.{fmt}"
                    self.send_response(HTTPStatus.OK)
                    self.send_header("Content-Type", mime)
                    self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
                    self.send_header("Content-Length", str(len(raw)))
                    self.end_headers()
                    self.wfile.write(raw)
                except Exception as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/open_folder":
                target = Path(body.get("folder") or str(default_out)).expanduser()
                target.mkdir(parents=True, exist_ok=True)
                try:
                    if os.name == "nt":
                        os.startfile(str(target))  # type: ignore[attr-defined]
                    elif sys.platform == "darwin":
                        subprocess.Popen(["open", str(target)])
                    else:
                        subprocess.Popen(["xdg-open", str(target)])
                    self._send_json({"opened": str(target)})
                except Exception as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

            self.send_error(HTTPStatus.NOT_FOUND)

    server = ThreadingHTTPServer((host, port), Handler)
    server.gui_state = gui_state  # type: ignore[attr-defined]
    return server


def _open_desktop_window(url: str):
    """Prefer standalone desktop app window mode (Edge/Chrome --app) on Windows, falling back to browser."""
    if os.name == "nt":
        edge_candidates = [
            shutil.which("msedge"),
            r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
            r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        ]
        for exe in edge_candidates:
            if exe and Path(exe).is_file():
                try:
                    subprocess.Popen([str(exe), f"--app={url}", "--window-size=1220,900"])
                    return
                except OSError:
                    pass
    webbrowser.open(url)


def launch_gui(
    host: str = "127.0.0.1",
    port: int = 0,
    open_browser: bool = True,
    workdir: Path | None = None,
) -> int:
    server = create_server(host=host, port=port, workdir=workdir)
    bound_host, bound_port = server.server_address[:2]
    url = f"http://{bound_host}:{bound_port}/"
    print(f"CentAtom Desktop Studio v{__version__} listening at {url}", flush=True)
    print("Press Ctrl+C in this terminal (or close the console window) to stop.", flush=True)
    if open_browser:
        threading.Timer(0.25, _open_desktop_window, args=(url,)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down CentAtom Desktop Studio...", flush=True)
    finally:
        server.server_close()
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="centatom-gui", description="Launch CentAtom Desktop Visual Studio.")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--workdir", type=Path)
    args = parser.parse_args(argv)
    return launch_gui(host=args.host, port=args.port, open_browser=not args.no_browser, workdir=args.workdir)


if __name__ == "__main__":
    raise SystemExit(main())
