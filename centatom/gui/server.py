"""Zero-dependency local HTTP + native topmost OS dialog server for CentAtom Desktop Studio."""

from __future__ import annotations

import argparse
from collections import Counter
from contextlib import suppress
import ctypes
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import traceback
from urllib.parse import parse_qs, urlsplit
import webbrowser

import numpy as np

from .. import __version__
from ..atomize import atomize_sources
from ..compare import METHODS, compare_atoms
from ..fast_kmer import _fast_kmer
from ..io_utils import (
    SequenceSource,
    _validate_sources,
    check_minimap2_status,
    fasta_sources,
    filter_assembly_sources,
    load_sequences,
    load_signal_tracks,
    write_tsv,
)
from ..library import build_library
from ..plot import _bed_intervals, _read_atoms, plot_results
from ..refine import refine_sources
from .plots_svg import _encode_rgb_tiff_bytes, build_studio_payload, render_svg_to_format, write_summary_xlsx

FASTA_EXT_RE = re.compile(r"\.(fa|fasta|fna|fas)(\.gz)?$", re.IGNORECASE)
_FILE_KINDS = {
    "fasta": ("FASTA sequences", "*.fa *.fasta *.fna *.fas *.gz"),
    "bed": ("Reference intervals", "*.bed *.bed.gz *.gz"),
    "track": ("Experimental signal", "*.bedgraph *.bedGraph *.bg *.tsv *.txt *.gz"),
    "npz": ("Nuclear gene distances", "*.npz"),
}


def _ensure_safe_stdio():
    """Redirect None or invalid (CREATE_NO_WINDOW) stdout/stderr handles on Windows to a UTF-8 log file."""
    def _broken(stream) -> bool:
        if stream is None:
            return True
        try:
            stream.write("")
            stream.flush()
            return False
        except Exception:
            return True

    bad_out = _broken(sys.stdout)
    bad_err = _broken(sys.stderr)
    if bad_out or bad_err:
        log_path = Path(tempfile.gettempdir()) / "CentAtom_Desktop.log"
        handle = open(log_path, "a", encoding="utf-8", errors="replace", buffering=1)
        if bad_out:
            sys.stdout = handle
        if bad_err:
            sys.stderr = handle


def _clean_path_str(raw: str) -> str:
    """Strip whitespace and surrounding quotes (e.g. from Windows 'Copy as path')."""
    return str(raw or "").strip().strip('"').strip("'").strip()


# ================= 64-BIT SAFE CROSS-PLATFORM CPU & RAM MONITOR =================
class _SystemMonitor:
    """Samples real host CPU utilization (%) and process RAM (GB) safely on 64-bit Windows/macOS/Linux."""

    def __init__(self):
        self._lock = threading.Lock()
        self._prev_win_times = None
        self._psutil = None
        self._psutil_proc = None
        try:
            import psutil  # type: ignore

            self._psutil = psutil
            self._psutil_proc = psutil.Process(os.getpid())
            psutil.cpu_percent(interval=None)
        except Exception:
            self._psutil = None
            self._psutil_proc = None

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
                from ctypes import wintypes

                class FILETIME(ctypes.Structure):
                    _fields_ = [("dwLowDateTime", wintypes.DWORD), ("dwHighDateTime", wintypes.DWORD)]

                GetSystemTimes = ctypes.windll.kernel32.GetSystemTimes
                GetSystemTimes.argtypes = [ctypes.POINTER(FILETIME), ctypes.POINTER(FILETIME), ctypes.POINTER(FILETIME)]
                GetSystemTimes.restype = wintypes.BOOL

                idle, kernel, user = FILETIME(), FILETIME(), FILETIME()
                if GetSystemTimes(ctypes.byref(idle), ctypes.byref(kernel), ctypes.byref(user)):
                    def to_u64(ft):
                        return (int(ft.dwHighDateTime) << 32) | int(ft.dwLowDateTime)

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
        if self._psutil_proc is not None:
            try:
                rss = self._psutil_proc.memory_info().rss
                for child in self._psutil_proc.children(recursive=True):
                    try:
                        rss += child.memory_info().rss
                    except Exception:
                        pass
                return max(0.05, rss / (1024 ** 3))
            except Exception:
                pass
        if sys.platform != "win32":
            try:
                import resource

                ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                scale = (1024 ** 3) if sys.platform == "darwin" else (1024 ** 2)
                return max(0.05, ru / scale)
            except Exception:
                pass
        else:
            try:
                from ctypes import wintypes

                class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
                    _fields_ = [
                        ("cb", wintypes.DWORD),
                        ("PageFaultCount", wintypes.DWORD),
                        ("PeakWorkingSetSize", ctypes.c_size_t),
                        ("WorkingSetSize", ctypes.c_size_t),
                        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                        ("PagefileUsage", ctypes.c_size_t),
                        ("PeakPagefileUsage", ctypes.c_size_t),
                    ]

                GetCurrentProcess = ctypes.windll.kernel32.GetCurrentProcess
                GetCurrentProcess.argtypes = []
                GetCurrentProcess.restype = wintypes.HANDLE

                GetProcessMemoryInfo = ctypes.windll.psapi.GetProcessMemoryInfo
                GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), wintypes.DWORD]
                GetProcessMemoryInfo.restype = wintypes.BOOL

                pmc = PROCESS_MEMORY_COUNTERS()
                pmc.cb = ctypes.sizeof(PROCESS_MEMORY_COUNTERS)
                if GetProcessMemoryInfo(GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
                    return max(0.05, pmc.WorkingSetSize / (1024 ** 3))
            except Exception:
                pass
        return 0.25


# ================= TOPMOST NATIVE OS FILE & FOLDER DIALOGS (NO POWERSHELL!) =================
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
        if not p:
            continue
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


def _win32_force_foreground(hwnd: int):
    """Force a local dialog owner HWND above the active browser window on Windows 10/11."""
    if os.name != "nt" or not hwnd:
        return
    try:
        from ctypes import wintypes

        user32 = ctypes.windll.user32
        kernel32 = ctypes.windll.kernel32

        user32.GetForegroundWindow.restype = wintypes.HWND
        user32.GetWindowThreadProcessId.argtypes = [wintypes.HWND, ctypes.POINTER(wintypes.DWORD)]
        user32.GetWindowThreadProcessId.restype = wintypes.DWORD
        kernel32.GetCurrentThreadId.restype = wintypes.DWORD
        user32.AttachThreadInput.argtypes = [wintypes.DWORD, wintypes.DWORD, wintypes.BOOL]
        user32.AttachThreadInput.restype = wintypes.BOOL
        user32.SetWindowPos.argtypes = [
            wintypes.HWND, wintypes.HWND, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, wintypes.UINT
        ]
        user32.SetForegroundWindow.argtypes = [wintypes.HWND]
        user32.BringWindowToTop.argtypes = [wintypes.HWND]

        fg_hwnd = user32.GetForegroundWindow()
        fg_tid = user32.GetWindowThreadProcessId(fg_hwnd, None) if fg_hwnd else 0
        cur_tid = kernel32.GetCurrentThreadId()
        attached = False
        if fg_tid and cur_tid and fg_tid != cur_tid:
            attached = bool(user32.AttachThreadInput(fg_tid, cur_tid, True))
        try:
            HWND_TOPMOST = wintypes.HWND(-1)
            SWP_NOMOVE = 0x0002
            SWP_NOSIZE = 0x0001
            SWP_SHOWWINDOW = 0x0040
            user32.SetWindowPos(wintypes.HWND(hwnd), HWND_TOPMOST, 0, 0, 0, 0, SWP_NOMOVE | SWP_NOSIZE | SWP_SHOWWINDOW)
            user32.SetForegroundWindow(wintypes.HWND(hwnd))
            user32.BringWindowToTop(wintypes.HWND(hwnd))
        finally:
            if attached:
                user32.AttachThreadInput(fg_tid, cur_tid, False)
    except Exception:
        pass


def _win32_ctypes_fallback_dialog(dialog_mode: str, start_dir: str, file_kind="fasta") -> dict:
    """Direct Win32 comdlg32.dll / shell32.dll UTF-16 fallback if Tkinter is absent."""
    from ctypes import wintypes

    user32 = ctypes.windll.user32
    ole32 = ctypes.windll.ole32
    comdlg32 = ctypes.windll.comdlg32
    shell32 = ctypes.windll.shell32

    ole32.CoInitializeEx(None, 0x2)  # COINIT_APARTMENTTHREADED
    user32.GetForegroundWindow.restype = wintypes.HWND
    owner_hwnd = user32.GetForegroundWindow()

    if dialog_mode in ("single_file", "multi_files"):
        class OPENFILENAMEW(ctypes.Structure):
            _fields_ = [
                ("lStructSize", wintypes.DWORD),
                ("hwndOwner", wintypes.HWND),
                ("hInstance", wintypes.HINSTANCE),
                ("lpstrFilter", wintypes.LPCWSTR),
                ("lpstrCustomFilter", wintypes.LPWSTR),
                ("nMaxCustFilter", wintypes.DWORD),
                ("nFilterIndex", wintypes.DWORD),
                ("lpstrFile", ctypes.c_void_p),
                ("nMaxFile", wintypes.DWORD),
                ("lpstrFileTitle", wintypes.LPWSTR),
                ("nMaxFileTitle", wintypes.DWORD),
                ("lpstrInitialDir", wintypes.LPCWSTR),
                ("lpstrTitle", wintypes.LPCWSTR),
                ("Flags", wintypes.DWORD),
                ("nFileOffset", wintypes.WORD),
                ("nFileExtension", wintypes.WORD),
                ("lpstrDefExt", wintypes.LPCWSTR),
                ("lCustData", wintypes.LPARAM),
                ("lpfnHook", ctypes.c_void_p),
                ("lpTemplateName", wintypes.LPCWSTR),
                ("pvReserved", ctypes.c_void_p),
                ("dwReserved", wintypes.DWORD),
                ("FlagsEx", wintypes.DWORD),
            ]

        GetOpenFileNameW = comdlg32.GetOpenFileNameW
        GetOpenFileNameW.argtypes = [ctypes.POINTER(OPENFILENAMEW)]
        GetOpenFileNameW.restype = wintypes.BOOL

        buf_len = 65536
        file_buf = ctypes.create_unicode_buffer(buf_len)
        title, patterns = _FILE_KINDS[file_kind]
        flt = f"{title}\0{patterns.replace(' ', ';')}\0All Files (*.*)\0*.*\0\0"
        OFN_EXPLORER = 0x00080000
        OFN_FILEMUSTEXIST = 0x00001000
        OFN_PATHMUSTEXIST = 0x00000800
        OFN_NOCHANGEDIR = 0x00000008
        OFN_ALLOWMULTISELECT = 0x00000200
        flags = OFN_EXPLORER | OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST | OFN_NOCHANGEDIR
        if dialog_mode == "multi_files":
            flags |= OFN_ALLOWMULTISELECT

        ofn = OPENFILENAMEW()
        ofn.lStructSize = ctypes.sizeof(OPENFILENAMEW)
        ofn.hwndOwner = owner_hwnd
        ofn.lpstrFilter = flt
        ofn.nFilterIndex = 1
        ofn.lpstrFile = ctypes.cast(file_buf, ctypes.c_void_p)
        ofn.nMaxFile = buf_len
        ofn.lpstrInitialDir = start_dir
        ofn.lpstrTitle = title
        ofn.Flags = flags

        if not GetOpenFileNameW(ctypes.byref(ofn)):
            return {"cancelled": True, "files": []}

        raw = ctypes.wstring_at(file_buf, buf_len)
        parts = [p for p in raw.split("\0") if p]
        if not parts:
            return {"cancelled": True, "files": []}
        if len(parts) == 1:
            picked = [parts[0]]
        else:
            directory = Path(parts[0])
            picked = [str(directory / name) for name in parts[1:]]
        return {"files": _file_info_list(picked)}

    # Folder dialog via SHBrowseForFolderW
    class BROWSEINFOW(ctypes.Structure):
        _fields_ = [
            ("hwndOwner", wintypes.HWND),
            ("pidlRoot", ctypes.c_void_p),
            ("pszDisplayName", wintypes.LPWSTR),
            ("lpszTitle", wintypes.LPCWSTR),
            ("ulFlags", wintypes.UINT),
            ("lpfn", ctypes.c_void_p),
            ("lParam", wintypes.LPARAM),
            ("iImage", ctypes.c_int),
        ]

    SHBrowseForFolderW = shell32.SHBrowseForFolderW
    SHBrowseForFolderW.argtypes = [ctypes.POINTER(BROWSEINFOW)]
    SHBrowseForFolderW.restype = ctypes.c_void_p

    SHGetPathFromIDListW = shell32.SHGetPathFromIDListW
    SHGetPathFromIDListW.argtypes = [ctypes.c_void_p, wintypes.LPWSTR]
    SHGetPathFromIDListW.restype = wintypes.BOOL

    ole32.CoTaskMemFree.argtypes = [ctypes.c_void_p]

    disp_buf = ctypes.create_unicode_buffer(260)
    bi = BROWSEINFOW()
    bi.hwndOwner = owner_hwnd
    bi.pszDisplayName = disp_buf
    bi.lpszTitle = "Select Folder Containing Genome FASTAs" if dialog_mode == "import_folder" else "Choose CentAtom Output Folder"
    bi.ulFlags = 0x00000001 | 0x00000040  # BIF_RETURNONLYFSDIRS | BIF_NEWDIALOGSTYLE

    pidl = SHBrowseForFolderW(ctypes.byref(bi))
    if not pidl:
        return {"cancelled": True, "files": []}
    try:
        out_buf = ctypes.create_unicode_buffer(32768)
        if not SHGetPathFromIDListW(pidl, out_buf):
            return {"cancelled": True, "files": []}
        folder = Path(out_buf.value).resolve()
        if dialog_mode == "output_folder":
            return {"folder": str(folder)}
        return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
    finally:
        ole32.CoTaskMemFree(pidl)


def _load_win_dialogs_dll():
    """Load bundled lightweight Win32 IFileOpenDialog helper DLL (~25 KB, zero Tcl/Tk)."""
    if os.name != "nt":
        return None
    roots = []
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        roots.extend([Path(meipass) / "bin", Path(meipass)])
    if getattr(sys, "executable", None):
        exe_dir = Path(sys.executable).resolve().parent
        roots.extend([exe_dir / "bin", exe_dir])
    pkg_dir = Path(__file__).resolve().parent.parent
    roots.extend([pkg_dir / "bin", pkg_dir.parent / "bin"])
    for r in roots:
        cand = r / "_win_dialogs.dll"
        if cand.is_file():
            try:
                dll = ctypes.CDLL(str(cand))
                dll.centatom_open_dialog.argtypes = [ctypes.c_int, ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_int]
                dll.centatom_open_dialog.restype = ctypes.c_int
                dll.centatom_close_active_dialog.argtypes = []
                dll.centatom_close_active_dialog.restype = None
                return dll
            except Exception:
                pass
    return None


class _DialogDispatcher:
    """Runs all OS native file/folder dialogs on a single dedicated STA thread so windows never hide or deadlock."""

    def __init__(self):
        self._req_q: queue.Queue = queue.Queue()
        self._busy_lock = threading.Lock()
        self._active_popup_hwnd: int = 0
        self._win_dll = _load_win_dialogs_dll()
        self._worker = threading.Thread(target=self._loop, name="CentAtomDialogSTA", daemon=True)
        self._worker.start()

    @property
    def is_busy(self) -> bool:
        return self._busy_lock.locked()

    def close_active_popup(self):
        """Send WM_CLOSE to any open file/folder dialog if the main app window closes."""
        if self._win_dll is not None:
            try:
                self._win_dll.centatom_close_active_dialog()
            except Exception:
                pass
        hwnd = self._active_popup_hwnd
        if os.name == "nt" and hwnd:
            try:
                from ctypes import wintypes

                PostMessageW = ctypes.windll.user32.PostMessageW
                PostMessageW.argtypes = [wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM]
                PostMessageW(wintypes.HWND(hwnd), 0x0010, 0, 0)  # WM_CLOSE
            except Exception:
                pass

    def open_dialog(self, dialog_mode: str, initial_dir: str | None = None, file_kind="fasta") -> dict:
        if not self._busy_lock.acquire(blocking=False):
            return {"busy": True, "cancelled": True, "files": []}
        try:
            reply_q: queue.Queue = queue.Queue(maxsize=1)
            self._req_q.put((dialog_mode, initial_dir, file_kind, reply_q))
            return reply_q.get()
        finally:
            self._busy_lock.release()

    def _loop(self):
        if os.name == "nt":
            try:
                ctypes.windll.ole32.CoInitializeEx(None, 0x2)
            except Exception:
                pass
        tk_root = None
        tk_filedialog = None
        if sys.platform != "darwin" and self._win_dll is None:
            try:
                import tkinter as tk
                from tkinter import filedialog

                tk_root = tk.Tk()
                tk_root.geometry("1x1+360+220")
                try:
                    tk_root.attributes("-alpha", 0.0)
                except Exception:
                    pass
                tk_root.withdraw()
                tk_filedialog = filedialog
            except Exception:
                tk_root = None
                tk_filedialog = None

        while True:
            dialog_mode, initial_dir, file_kind, reply_q = self._req_q.get()
            try:
                res = self._handle_one(dialog_mode, initial_dir, tk_root, tk_filedialog, file_kind)
            except Exception as exc:
                res = {"error": f"Native dialog failed: {exc}", "files": []}
            reply_q.put(res)

    def _handle_one(self, dialog_mode: str, initial_dir: str | None, tk_root, tk_filedialog, file_kind="fasta") -> dict:
        cleaned_init = _clean_path_str(initial_dir or "")
        if cleaned_init and Path(cleaned_init).is_file():
            cleaned_init = str(Path(cleaned_init).parent)
        start_dir = str(Path(cleaned_init).expanduser()) if cleaned_init and Path(cleaned_init).exists() else str(Path.home())

        # The bundled COM dialog hardcodes a FASTA filter. Other file types
        # use GetOpenFileNameW in portable builds without Tk.
        title, patterns = _FILE_KINDS[file_kind]
        if self._win_dll is not None and file_kind == "fasta":
            mode_id = {"single_file": 0, "multi_files": 1, "import_folder": 2, "output_folder": 3}.get(dialog_mode, 0)
            buf_cap = 131072
            out_buf = ctypes.create_unicode_buffer(buf_cap)
            rc = self._win_dll.centatom_open_dialog(mode_id, start_dir, out_buf, buf_cap)
            if rc == 1 and out_buf.value:
                lines = [ln.strip() for ln in out_buf.value.splitlines() if ln.strip()]
                if dialog_mode == "output_folder" and lines:
                    return {"folder": str(Path(lines[0]).resolve())}
                if dialog_mode == "import_folder" and lines:
                    folder = Path(lines[0]).resolve()
                    return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
                return {"files": _file_info_list(lines)}
            if rc == 0:
                return {"cancelled": True, "files": []}

        # 1. macOS Cocoa Finder via osascript
        if sys.platform == "darwin":
            if dialog_mode == "single_file":
                types = ", ".join(f'"{p[2:]}"' for p in patterns.split() if p.count(".") == 1)
                script = f'POSIX path of (choose file of type {{{types}}} with prompt "{title}")'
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
            prompt = "Select Folder Containing Genome FASTAs" if dialog_mode == "import_folder" else "Choose Output Folder"
            script = f'POSIX path of (choose folder with prompt "{prompt}")'
            proc = subprocess.run(["osascript", "-e", script], capture_output=True, text=True, check=False)
            if proc.returncode == 0 and proc.stdout.strip():
                folder = Path(proc.stdout.strip()).resolve()
                if dialog_mode == "output_folder":
                    return {"folder": str(folder)}
                return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
            return {"cancelled": True, "files": []}

        # 2. Windows / Linux persistent STA Tkinter (invokes modern Windows IFileOpenDialog!)
        if tk_root is not None and tk_filedialog is not None:
            done_evt = threading.Event()
            try:
                tk_root.deiconify()
                tk_root.attributes("-topmost", True)
                tk_root.lift()
                tk_root.update()

                top_hwnd = 0
                if os.name == "nt":
                    try:
                        frame_hex = tk_root.wm_frame()
                        top_hwnd = int(frame_hex, 16) if frame_hex and frame_hex != "0x0" else tk_root.winfo_id()
                    except Exception:
                        top_hwnd = tk_root.winfo_id()
                    _win32_force_foreground(top_hwnd)

                    def _pin_popup_loop():
                        from ctypes import wintypes

                        user32 = ctypes.windll.user32
                        user32.GetLastActivePopup.argtypes = [wintypes.HWND]
                        user32.GetLastActivePopup.restype = wintypes.HWND
                        for delay in (0.04, 0.10, 0.22, 0.45):
                            if done_evt.wait(delay):
                                return
                            try:
                                popup = user32.GetLastActivePopup(wintypes.HWND(top_hwnd))
                                if popup and int(popup) != int(top_hwnd):
                                    self._active_popup_hwnd = int(popup)
                                    _win32_force_foreground(int(popup))
                            except Exception:
                                pass

                    threading.Thread(target=_pin_popup_loop, daemon=True).start()

                tk_root.focus_force()

                filetypes = [(title, patterns), ("All files", "*.*")]
                if dialog_mode == "single_file":
                    picked = tk_filedialog.askopenfilename(
                        parent=tk_root, initialdir=start_dir, title=title, filetypes=filetypes
                    )
                    return {"files": _file_info_list([picked])} if picked else {"cancelled": True, "files": []}
                if dialog_mode == "multi_files":
                    picked = tk_filedialog.askopenfilenames(
                        parent=tk_root, initialdir=start_dir, title="Select Multiple Genome FASTA Files", filetypes=filetypes
                    )
                    return {"files": _file_info_list(list(picked))} if picked else {"cancelled": True, "files": []}

                title = "Select Folder Containing FASTA Files" if dialog_mode == "import_folder" else "Choose Output Folder"
                folder_picked = tk_filedialog.askdirectory(parent=tk_root, initialdir=start_dir, title=title)
                if not folder_picked:
                    return {"cancelled": True, "files": []}
                folder = Path(folder_picked).resolve()
                if dialog_mode == "output_folder":
                    return {"folder": str(folder)}
                return {"folder": str(folder), "files": _file_info_list(_scan_folder_fastas(folder))}
            except Exception:
                pass
            finally:
                done_evt.set()
                self._active_popup_hwnd = 0
                try:
                    tk_root.withdraw()
                except Exception:
                    pass

        # 3. Direct Win32 C-API fallback on Windows
        if os.name == "nt":
            return _win32_ctypes_fallback_dialog(dialog_mode, start_dir, file_kind)

        return {"error": "No graphical file dialog backend available on this system.", "files": []}


_DIALOG_DISPATCHER: _DialogDispatcher | None = None
_DIALOG_INIT_LOCK = threading.Lock()


def open_native_dialog(dialog_mode: str, initial_dir: str | None = None, file_kind="fasta") -> dict:
    global _DIALOG_DISPATCHER
    with _DIALOG_INIT_LOCK:
        if _DIALOG_DISPATCHER is None:
            _DIALOG_DISPATCHER = _DialogDispatcher()
    return _DIALOG_DISPATCHER.open_dialog(dialog_mode, initial_dir, file_kind)


# ================= BACKGROUND PIPELINE RUNNER STATE =================
class _GuiState:
    def __init__(self, default_workdir: Path):
        self.lock = threading.Lock()
        self.plot_lock = threading.Lock()
        self.payload_version = 0
        self.monitor = _SystemMonitor()
        self.default_workdir = default_workdir
        self.running = False
        self.run_id = 0
        self.mode = "single"
        self.threads = max(1, min(os.cpu_count() or 4, 4))
        self.started_at = 0.0
        self.elapsed_sec = 0.0
        self.overall_pct = 0
        self.unlocked_step = 0
        self.error = ""
        self.outdir: Path | None = None
        self.truth_bed: Path | None = None
        self.signal_track: Path | None = None
        self.signal_label = "ChIP/input"
        self.step_states = [
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
            {"status": "wait", "time": ""},
        ]
        self.payload: dict | None = None

    def payload_snapshot(self) -> dict:
        with self.lock:
            return {
                "run_id": self.run_id, "payload_version": self.payload_version,
                "unlocked_step": self.unlocked_step, "payload": self.payload,
            }

    def snapshot(self, *, include_payload=False) -> dict:
        cpu_pct, ram_gb = self.monitor.sample()
        with self.lock:
            elapsed = (time.perf_counter() - self.started_at) if self.running else self.elapsed_sec
            return {
                "running": self.running,
                "run_id": self.run_id,
                "payload_version": self.payload_version,
                "n_cores": (self.payload or {}).get("n_cores", 0),
                "mode": self.mode,
                "threads": self.threads,
                "elapsed_sec": round(elapsed, 1),
                "overall_pct": self.overall_pct,
                "unlocked_step": self.unlocked_step,
                "cpu_pct": cpu_pct,
                "mem_gb": ram_gb,
                "step_states": list(self.step_states),
                "error": self.error,
                "outdir": str(self.outdir) if self.outdir else "",
                **({"payload": self.payload} if include_payload else {}),
            }

    def next_outdir(self, mode: str) -> Path:
        prefix = "Pangenome" if mode == "cross" else "Run"
        index = 1
        while os.path.lexists(path := self.default_workdir / f"{prefix}_{index:02d}"):
            index += 1
        return path

    @staticmethod
    def _generated_outputs():
        # Remove only generated files, even when a user also keeps notes under plot/ etc.
        formats = ("png", "pdf", "svg")
        figures = ("fig1_age_landscape", "fig2_distance_and_tree", "fig3_turnover_flux",
                   "fig4_spatial_refinement", "fig5_spatial_age_gradient", "fig6_repeat_architecture",
                   "fig6b_monomer_periodicity", "fig1_age_landscape_p*", "fig3_turnover_flux_p*",
                   "fig4_spatial_refinement_p*", "fig5_spatial_age_gradient_p*", "fig6_repeat_architecture_p*",
                   "fig0_whole_chrom_scan*", "fig6c_signal_track_overview*")
        return {
            ".": ("run_manifest.json", "core_manifest.tsv", "CentAtom_Summary.xlsx"),
            "refine": ("refined_centromeres.bed", "coarse_candidates.bed", "refine_summary.tsv",
                       "window_profiles.tsv.gz", "coarse_window_profiles.tsv.gz", "studio_locus_cache.json"),
            "build-lib": ("centatom_lib.fa", "centatom_lib_meta.tsv", "build_lib_stats.json"),
            "atomize": ("atomize_summary.tsv", "minimap2.log"),
            "atomize/atoms": ("*.atoms.tsv.gz",),
            "compare": ("distance_matrices.npz", "pairwise_distances.tsv", "ordination.tsv",
                        "turnover_by_sample.tsv", "turnover_by_cluster.tsv", "turnover_by_cluster_age.tsv",
                        "mantel_pairs.tsv", "mantel_vs_gene.tsv"),
            "compare/trees": [f"{method}.{ext}" for method in METHODS for ext in ("nwk", "nj.nwk")],
            "plot": ("FIGURE_GUIDE.md", "recent_burst_summary.tsv", "spatial_age_bins.tsv",
                     "spatial_age_center_edge.tsv", *(f"{stem}.{ext}" for stem in figures for ext in formats)),
            "plot/locus_portraits": [f"portrait_*.{ext}" for ext in formats],
            "plot/pangenome_synteny": [f"synteny_*.{ext}" for ext in formats],
        }

    @staticmethod
    def _check_output_folder(folder):
        if folder.is_symlink() or (folder.exists() and (not folder.is_dir() or folder.resolve() != folder)):
            raise ValueError(f"Unsafe output folder: {folder}")

    def _prepare_output(self, requested: Path | None, inputs: list[Path], *, mode=None) -> Path:
        """Reserve and test the destination before any genome is opened."""
        automatic = requested is None
        while True:
            target = self.next_outdir(mode or self.mode) if automatic else requested
            outdir = target.resolve()
            if target.is_symlink() or outdir.parent == outdir or Path.home().resolve().is_relative_to(outdir):
                raise ValueError(f"Unsafe output directory: {target}")
            if meipass := getattr(sys, "_MEIPASS", None):
                runtime = Path(meipass).resolve()
                if outdir.is_relative_to(runtime) or runtime.is_relative_to(outdir):
                    raise ValueError(f"Unsafe output directory: {target}")
            if any(p.absolute().is_relative_to(outdir) or p.resolve().is_relative_to(outdir) for p in inputs):
                raise ValueError("Input files must be outside the output directory.")
            try:
                outdir.mkdir(parents=True, exist_ok=not automatic)
                break
            except FileExistsError:
                if not automatic:
                    raise
                # Another Studio instance reserved this number. Try the next one.

        for sub in (*self._generated_outputs(), "studio_exports"):
            folder = outdir / sub
            self._check_output_folder(folder)
            if folder.is_dir():
                # os.access cannot reliably detect Windows ACL restrictions.
                with tempfile.TemporaryFile(dir=folder):
                    pass
        return outdir

    def _clear_generated(self, outdir):
        # Keep previous results intact if FASTA validation fails. Recheck the
        # folders after indexing before removing any generated files.
        for sub, patterns in self._generated_outputs().items():
            folder = outdir / sub
            self._check_output_folder(folder)
            if folder.is_dir():
                for pattern in patterns:
                    for path in folder.glob(pattern):
                        path.unlink()

    def start_job(self, config: dict):
        with self.lock:
            if self.running:
                raise RuntimeError("A CentAtom pipeline run is already in progress.")
            mode = config.get("mode", "single")
            threads = int(config.get("threads", 1))
            if threads < 1:
                raise ValueError("Threads must be a positive integer.")
            if mode == "cross":
                paths = config.get("fastas")
                if not isinstance(paths, list) or len(paths) < 2:
                    raise ValueError("Cross-Species / Pangenome mode requires at least 2 FASTA files.")
            elif mode == "single":
                if not _clean_path_str(config.get("fasta")):
                    raise ValueError("Please select an input Genome FASTA file.")
                paths = [config.get("fasta")]
            else:
                raise ValueError(f"Unknown run mode: {mode}")
            files = [Path(_clean_path_str(p)).expanduser() for p in paths]
            for path in files:
                if not path.is_file():
                    raise FileNotFoundError(f"Input FASTA file not found: {path}")
            resolved_files = {p.resolve() for p in files}
            if len(resolved_files) != len(files):
                raise ValueError("Please select distinct FASTA files.")
            ref = _clean_path_str(config.get("ref_fasta")) if mode == "cross" else ""
            ref_path = str(Path(ref).expanduser().resolve()) if ref else ""
            if ref_path and Path(ref_path) not in resolved_files:
                raise ValueError("Reference FASTA must be one of the input files.")
            raw_out = _clean_path_str(config.get("outdir"))
            requested = Path(raw_out).expanduser() if raw_out else None
            sensitivity = config.get("sensitivity", "standard")
            if sensitivity not in ("standard", "sensitive"):
                raise ValueError("Alignment sensitivity must be standard or sensitive.")
            optional = {}
            for name in ("annotate_lib", "truth_bed", "signal_track", "gene_dist"):
                raw = _clean_path_str(config.get(name))
                if name == "gene_dist" and mode != "cross":
                    raw = ""
                if raw:
                    path = Path(raw).expanduser()
                    if not path.is_file():
                        raise FileNotFoundError(f"{name} file not found: {path}")
                    optional[name] = path

            with self.plot_lock:
                new_dir = requested is None or not requested.exists()
                outdir = self._prepare_output(requested, [*files, *optional.values()], mode=mode)
            self.mode = mode
            self.run_id += 1
            self.payload_version += 1
            self.truth_bed = optional.get("truth_bed")
            self.signal_track = optional.get("signal_track")
            self.signal_label = str(config.get("signal_label") or "").strip() or "ChIP/input"
            self.normalize_chroms = mode == "cross" and config.get("normalize_chroms") is True
            self.sensitivity = sensitivity
            self.threads = min(os.cpu_count() or 1, threads)
            self.outdir = outdir
            self.started_at = time.perf_counter()
            self.elapsed_sec = 0.0
            self.overall_pct = 8
            self.unlocked_step = 0
            self.error = ""
            self.step_states = [
                {"status": "run", "time": "indexing..."},
                {"status": "wait", "time": ""},
                {"status": "wait", "time": ""},
                {"status": "wait", "time": ""},
            ]
            self.payload = None

            worker = threading.Thread(target=self._run_worker, args=(files, ref_path, outdir, optional, new_dir),
                                      daemon=True)
            worker.start()
            self.running = True

    def _prepare_sources(self, fasta_paths: list[Path], *, normalize_chroms: bool = False
                         ) -> tuple[list[SequenceSource], dict[str, str]]:
        raw_sources = []
        used_samples: set[str] = set()
        path_to_sample: dict[str, str] = {}
        for raw_p in fasta_paths:
            p = Path(_clean_path_str(str(raw_p))).expanduser().resolve()
            if not p.is_file():
                raise FileNotFoundError(f"Input FASTA file not found: {p}")
            base = p.stem
            if p.suffix.lower() == ".gz":
                base = Path(base).stem
            base = re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("_") or "Sample"
            sample_id = base
            if base in used_samples:
                # If a generated A_2 now collides with a literal A_2.fa, continue A's series.
                root = re.sub(r"_\d+$", "", base)
                if root in used_samples:
                    base = root
                k = 2
                while f"{base}_{k}" in used_samples:
                    k += 1
                sample_id = f"{base}_{k}"
            used_samples.add(sample_id)
            path_to_sample[str(p)] = sample_id

            for src in fasta_sources([p]):
                raw_sources.append(
                    SequenceSource(sample_id, src.chrom, src.path, src.record, src.start0, src.end0)
                )
        if not raw_sources:
            raise ValueError("No valid FASTA sequences were provided.")
        raw_sources, self.input_filter = filter_assembly_sources(raw_sources)
        return _validate_sources(raw_sources, normalize_chroms=normalize_chroms), path_to_sample

    def _refine_progress(self, done, total):
        with self.lock:
            self.step_states[0] = {"status": "run", "time": f"{done}/{total}"}
            self.overall_pct = 8 + round(20 * done / total)

    def _run_worker(self, files: list[Path], ref_path: str, outdir: Path, optional: dict, new_dir: bool):
        try:
            from threadpoolctl import threadpool_limits

            for key in (
                "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
            ):
                os.environ[key] = "1"

            t0 = time.perf_counter()
            sources, path_to_sample = self._prepare_sources(files, normalize_chroms=self.normalize_chroms)
            ref_sample = path_to_sample.get(ref_path)
            with self.plot_lock:
                self._clear_generated(outdir)
            self._refine_progress(0, len(sources))

            threads = self.threads
            with threadpool_limits(limits=1, user_api="blas"):
                # Step 1: Whole-chromosome localization & boundary refinement
                refine_dir = outdir / "refine"
                sequence_cache = {}
                refined = refine_sources(sources, refine_dir, threads=threads, sequence_cache=sequence_cache,
                                         progress_callback=self._refine_progress)
                write_tsv(
                    outdir / "core_manifest.tsv",
                    ("sample", "chrom", "fasta_path", "record", "start0", "end0", "qc_status"),
                    (
                        dict(
                            sample=s.sample, chrom=s.chrom, fasta_path=s.path,
                            record=s.record, start0=s.start0, end0=s.end0, qc_status=s.qc_status,
                        )
                        for s in refined
                    ),
                )
                payload = build_studio_payload(outdir, stage=1)
                payload["input_filter"] = self.input_filter
                d1 = time.perf_counter() - t0
                with self.lock:
                    self.step_states[0] = {"status": "done", "time": f"{d1:.1f}s"}
                    self.step_states[1] = {"status": "run", "time": ""}
                    self.overall_pct = 28
                    self.unlocked_step = 1
                    self.payload = payload
                    self.payload_version += 1

                # Step 2: De novo satellite & retrotransposon library discovery
                t1 = time.perf_counter()
                lib_dir = outdir / "build-lib"
                selected = [s for s in refined if s.qc_status != "no_signal"]
                stats = build_library(((s.name, seq) for s, seq in load_sequences(selected, sequence_cache)),
                                      lib_dir, threads=threads, annotate_lib=optional.get("annotate_lib"))
                if stats.get("qc_status") == "no_signal":
                    with self.lock:
                        self.step_states[1] = {"status": "wait", "time": ""}
                        self.error = "no_signal: no informative cores for library discovery"
                        self.elapsed_sec = time.perf_counter() - self.started_at
                        self.running = False
                    return
                d2 = time.perf_counter() - t1
                with self.lock:
                    self.step_states[1] = {"status": "done", "time": f"{d2:.1f}s"}
                    self.step_states[2] = {"status": "run", "time": ""}
                    self.overall_pct = 56
                    self.unlocked_step = 2
                    self.payload_version += 1

                # Step 3: Non-overlapping nested repeat atomization
                t2 = time.perf_counter()
                atom_dir = outdir / "atomize"
                atomize_sources(
                    refined,
                    lib_dir / "centatom_lib.fa",
                    lib_dir / "centatom_lib_meta.tsv",
                    atom_dir,
                    sensitivity=self.sensitivity,
                    threads=threads, sequence_cache=sequence_cache,
                )
                payload = build_studio_payload(outdir, stage=3, previous=payload,
                                               truth_intervals=_bed_intervals(self.truth_bed))
                d3 = time.perf_counter() - t2
                with self.lock:
                    self.step_states[2] = {"status": "done", "time": f"{d3:.1f}s"}
                    self.step_states[3] = {"status": "run", "time": ""}
                    self.overall_pct = 82
                    self.unlocked_step = 3
                    self.payload = payload
                    self.payload_version += 1

                # Step 4: Comparative turnover and publication PNG previews
                t3 = time.perf_counter()
                comp_dir = outdir / "compare"
                compare_atoms(atom_dir, comp_dir, reference_samples=ref_sample, gene_dist=optional.get("gene_dist"))
                with self.plot_lock:
                    plot_results(
                        atom_dir, comp_dir, outdir / "plot", refine_dir=refine_dir, gui_preview=True,
                        formats=("png",), threads=threads, sequence_cache=sequence_cache,
                        truth_bed=self.truth_bed, signal_track=self.signal_track, signal_label=self.signal_label,
                    )
                payload = build_studio_payload(outdir, stage=4, previous=payload)
                d4 = time.perf_counter() - t3

                total_elapsed = time.perf_counter() - self.started_at
                (outdir / "run_manifest.json").write_text(
                    json.dumps(
                        {
                            "version": __version__,
                            "gui_mode": self.mode,
                            "threads": threads,
                            "sensitivity": self.sensitivity,
                            "normalize_chroms": self.normalize_chroms,
                            "signal_label": self.signal_label,
                            "ref_fasta": ref_path,
                            **{name: str(path.resolve()) for name, path in optional.items()},
                            "stage_seconds": {
                                "refine": round(d1, 3),
                                "build-lib": round(d2, 3),
                                "atomize": round(d3, 3),
                                "compare_and_plot": round(d4, 3),
                            },
                            "total_seconds": round(total_elapsed, 3),
                            "n_cores": len(refined),
                            "input_filter": self.input_filter,
                            "qc_counts": Counter(s.qc_status for s in refined),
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
                    self.payload = payload
                    self.payload_version += 1
                    self.running = False

        except Exception as exc:
            traceback.print_exc()
            if new_dir:
                # Only remove an empty reservation after an early input error.
                with suppress(OSError):
                    outdir.rmdir()
            with self.lock:
                self.error = str(exc)
                self.elapsed_sec = time.perf_counter() - self.started_at
                for st in self.step_states:
                    if st["status"] == "run":
                        st["status"] = "wait"
                self.running = False


def _render_cli_figure(outdir: Path, figures: dict, stem: str, fmt: str, *,
                       truth_bed=None, signal_track=None, signal_label="ChIP/input"):
    """Render only the indexed figure, using the cohort-wide publication colours."""
    from .. import plot_manuscript as manuscript

    match = next(((kind, entry) for kind, entries in figures.items() for entry in entries
                  if entry["stem"] == stem), None)
    if match is None:
        raise ValueError(f"Unknown Studio figure: {stem}")
    kind, entry = match
    atom_dir, refine_dir, output = outdir / "atomize", outdir / "refine", outdir / "plot"
    cores, extents, labels = _read_atoms(atom_dir, set())
    if kind in ("locus_portrait", "signal_overview"):
        tracks = load_signal_tracks(signal_track) if signal_track else {}
    if kind == "locus_portrait":
        manuscript.render_locus_portraits_if_sequences_present(
            cores, extents, labels, atom_dir, refine_dir, _bed_intervals(truth_bed), output,
            locus_key=(entry["sample"], entry["chrom"]), formats=(fmt,),
            signal_tracks=tracks, signal_label=signal_label,
        )
    elif kind == "signal_overview":
        manuscript.render_signal_track_overview(
            cores, extents, labels, refine_dir, tracks, output, signal_label=signal_label,
            formats=(fmt,), only_stem=stem,
        )
    elif kind == "spacing_spec":
        manuscript.render_monomer_periodicity_if_present(cores, atom_dir, output, formats=(fmt,))
    elif kind == "synteny_pan":
        manuscript.render_pangenome_synteny_if_applicable(
            cores, extents, labels, atom_dir, outdir / "compare", refine_dir, output,
            only_chrom=entry["chrom"], formats=(fmt,),
        )


def _locate_quickstart_examples() -> tuple[str, list[dict]]:
    candidates = []
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        candidates.append(Path(meipass) / "examples" / "quickstart" / "data")
    if getattr(sys, "executable", None):
        exe_parent = Path(sys.executable).resolve().parent
        candidates.extend([
            exe_parent / "examples" / "quickstart" / "data",
            exe_parent / "_internal" / "examples" / "quickstart" / "data",
        ])
    pkg_root = Path(__file__).resolve().parent.parent.parent
    candidates.append(pkg_root / "examples" / "quickstart" / "data")

    for data_dir in candidates:
        if data_dir.is_dir():
            files = _file_info_list(_scan_folder_fastas(data_dir))
            if files:
                return files[0]["path"], files
    return "", []


def create_server(
    host: str = "127.0.0.1",
    port: int = 0,
    workdir: Path | None = None,
    auto_exit_on_close: bool = False,
) -> ThreadingHTTPServer:
    _ensure_safe_stdio()
    default_out = (Path(workdir) if workdir else (Path.home() / "CentAtom_Results")).resolve()
    gui_state = _GuiState(default_out)
    studio_html_path = Path(__file__).resolve().parent / "studio.html"
    last_activity = [time.monotonic()]
    close_timer_lock = threading.Lock()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def _touch(self):
            last_activity[0] = time.monotonic()

        def _send_json(self, obj: dict, status: int = HTTPStatus.OK):
            body = json.dumps(obj).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Connection", "close")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _read_json(self) -> dict:
            length = int(self.headers.get("Content-Length") or "0")
            if length <= 0:
                return {}
            return json.loads(self.rfile.read(length).decode("utf-8"))

        def _local_request(self):
            port = self.server.server_port
            host = self.headers.get("Host", "").lower()
            origin = self.headers.get("Origin")
            if (host in (f"127.0.0.1:{port}", f"localhost:{port}")
                    and (origin is None or origin.lower() == f"http://{host}")
                    and self.headers.get("Sec-Fetch-Site", "none") in ("none", "same-origin")):
                return True
            self._send_json({"error": "Expected a local same-origin request."}, HTTPStatus.FORBIDDEN)
            return False

        def do_GET(self):
            self._touch()
            path = self.path.split("?", 1)[0]
            if path in ("/", "/index.html"):
                html_bytes = studio_html_path.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Connection", "close")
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
                    "default_outdir": str(gui_state.next_outdir("single")),
                    "default_cross_outdir": str(gui_state.next_outdir("cross")),
                    "demo_single_fasta": demo_single,
                    "demo_cross_fastas": demo_cross,
                })
                return

            if path in ("/api/status", "/api/payload", "/api/download_xlsx", "/api/figure_file") and not self._local_request():
                return
            if path == "/api/status":
                include = parse_qs(urlsplit(self.path).query).get("include_payload") == ["1"]
                self._send_json(gui_state.snapshot(include_payload=include))
                return
            if path == "/api/payload":
                self._send_json(gui_state.payload_snapshot())
                return
            if path == "/api/download_xlsx":
                with gui_state.lock:
                    outdir = gui_state.outdir
                    rows = (gui_state.payload or {}).get("table_rows")
                    step = gui_state.unlocked_step
                if outdir and rows:
                    xlsx_file = outdir / "CentAtom_Summary.xlsx"
                    if step < 3 or not xlsx_file.is_file():
                        write_summary_xlsx(rows, xlsx_file)
                    data = xlsx_file.read_bytes()
                    self.send_response(HTTPStatus.OK)
                    self.send_header(
                        "Content-Type",
                        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    )
                    self.send_header("Content-Disposition", 'attachment; filename="CentAtom_Summary.xlsx"')
                    self.send_header("Connection", "close")
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
                    return
                self._send_json({"error": "No completed summary table available yet."}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/figure_file":
                qs = parse_qs(urlsplit(self.path).query)
                rel = (qs.get("path") or [""])[0].strip().lstrip("/")
                fmt = (qs.get("fmt") or ["png"])[0].strip().lower()
                download = (qs.get("download") or ["0"])[0].strip().lower() in ("1", "true", "yes")
                if fmt not in ("png", "pdf", "svg", "tiff") or not rel:
                    self._send_json({"error": "Invalid figure path or format."}, HTTPStatus.BAD_REQUEST)
                    return

                with gui_state.lock:
                    outdir = gui_state.outdir
                    figures = (gui_state.payload or {}).get("cli_figures", {})
                    run_id = gui_state.run_id
                    truth_bed, signal_track = gui_state.truth_bed, gui_state.signal_track
                    signal_label = gui_state.signal_label
                if not outdir:
                    self._send_json({"error": "No active output directory."}, HTTPStatus.BAD_REQUEST)
                    return

                plot_root = (outdir / "plot").resolve()
                src_ext = "png" if fmt == "tiff" else fmt
                try:
                    target = (plot_root / f"{rel}.{src_ext}").resolve()
                except Exception:
                    self._send_json({"error": "Invalid figure path."}, HTTPStatus.BAD_REQUEST)
                    return
                if (plot_root != outdir / "plot" or not target.is_relative_to(plot_root)
                        or target != plot_root / f"{rel}.{src_ext}"):
                    self._send_json({"error": "Invalid figure path."}, HTTPStatus.BAD_REQUEST)
                    return

                try:
                    # Matplotlib uses process-wide rcParams. Concurrent downloads of the
                    # same stem must also wait until the first save has completed.
                    with gui_state.plot_lock:
                        if run_id != gui_state.run_id:
                            raise ValueError("The active run changed.")
                        if not target.is_file():
                            _render_cli_figure(outdir, figures, rel, src_ext, truth_bed=truth_bed,
                                               signal_track=signal_track, signal_label=signal_label)
                        if not target.is_file():
                            raise ValueError(f"Cannot render {rel}. Check the original FASTA and locus signal.")
                        if fmt != "tiff":
                            data = target.read_bytes()
                    if fmt == "tiff":
                        import matplotlib.image as mpimg

                        arr = np.asarray(mpimg.imread(str(target)))
                        if arr.dtype != np.uint8:
                            arr = np.clip(arr * 255.0, 0, 255).astype(np.uint8)
                        if arr.ndim == 2:
                            rgb = np.repeat(arr[:, :, None], 3, axis=2)
                        elif arr.shape[2] >= 4:
                            alpha = arr[:, :, 3:4].astype(np.float32) / 255.0
                            rgb = np.clip(
                                arr[:, :, :3].astype(np.float32) * alpha + 255.0 * (1.0 - alpha),
                                0,
                                255,
                            ).astype(np.uint8)
                        else:
                            rgb = arr[:, :, :3]
                        data = _encode_rgb_tiff_bytes(rgb, dpi=300)
                except (OSError, ValueError) as exc:
                    self._send_json({"error": f"Failed to load figure: {exc}"}, HTTPStatus.BAD_REQUEST)
                    return

                base_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", Path(rel).name) or "figure"
                filename = f"CentAtom_{base_name}.{fmt}"
                if download:
                    exp_dir = outdir / "studio_exports"
                    exp_dir.mkdir(parents=True, exist_ok=True)
                    (exp_dir / filename).write_bytes(data)

                mime = {
                    "svg": "image/svg+xml; charset=utf-8",
                    "pdf": "application/pdf",
                    "png": "image/png",
                    "tiff": "image/tiff",
                }.get(fmt, "application/octet-stream")
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", mime)
                self.send_header("Cache-Control", "no-store")
                if download:
                    self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
                self.send_header("Connection", "close")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            self.send_error(HTTPStatus.NOT_FOUND)

        def do_POST(self):
            if not self._local_request():
                return
            path = self.path.split("?", 1)[0]
            if path == "/api/client_closed":
                # Read and discard body, then check after 5s whether window truly closed (vs F5 reload)
                try:
                    _ = self._read_json()
                except Exception:
                    pass
                self._send_json({"ok": True})
                if auto_exit_on_close:
                    closed_at = time.monotonic()
                    if _DIALOG_DISPATCHER is not None:
                        _DIALOG_DISPATCHER.close_active_popup()

                    def _check_shutdown():
                        time.sleep(5.0)
                        with close_timer_lock:
                            dialog_busy = _DIALOG_DISPATCHER.is_busy if _DIALOG_DISPATCHER else False
                            if last_activity[0] <= closed_at and not gui_state.running and not dialog_busy:
                                server.shutdown()

                    threading.Thread(target=_check_shutdown, daemon=True).start()
                return

            self._touch()
            try:
                body = self._read_json()
            except Exception as exc:
                self._send_json({"error": f"Invalid JSON request: {exc}"}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/dialog":
                kind = body.get("file_kind", "fasta")
                if not isinstance(kind, str) or kind not in _FILE_KINDS:
                    self._send_json({"error": "Unknown file_kind."}, HTTPStatus.BAD_REQUEST)
                    return
                res = open_native_dialog(body.get("mode", "single_file"), body.get("initial_dir"), kind)
                self._send_json(res)
                return

            if path == "/api/run":
                try:
                    gui_state.start_job(body)
                    self._send_json({"started": True, "run_id": gui_state.run_id})
                except Exception as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/export_figure":
                try:
                    fmt = str(body.get("format", "svg")).lower()
                    plot_id = re.sub(r"[^A-Za-z0-9_-]+", "_", str(body.get("plot_id", "figure")))
                    locus = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(body.get("locus") or "ALL"))
                    filename = f"CentAtom_{plot_id}_{locus}_Arial.{fmt}"
                    svg_markup = str(body.get("svg_markup", ""))
                    with gui_state.plot_lock:
                        raw = render_svg_to_format(svg_markup, fmt, dpi=300)

                    snap = gui_state.snapshot()
                    if snap["outdir"]:
                        exp_dir = Path(snap["outdir"]) / "studio_exports"
                        exp_dir.mkdir(parents=True, exist_ok=True)
                        (exp_dir / filename).write_bytes(raw)

                    mime = {
                        "svg": "image/svg+xml; charset=utf-8",
                        "pdf": "application/pdf",
                        "png": "image/png",
                        "tiff": "image/tiff",
                    }.get(fmt, "application/octet-stream")
                    self.send_response(HTTPStatus.OK)
                    self.send_header("Content-Type", mime)
                    self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
                    self.send_header("Connection", "close")
                    self.send_header("Content-Length", str(len(raw)))
                    self.end_headers()
                    self.wfile.write(raw)
                except Exception as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

            if path == "/api/open_folder":
                raw_target = _clean_path_str(body.get("folder") or str(default_out))
                target = Path(raw_target).expanduser()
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
    """Open a clean, proxy-immune standalone desktop app window on Windows (zero extensions/proxy interference)."""
    if os.name == "nt":
        profile_dir = Path(os.environ.get("LOCALAPPDATA") or tempfile.gettempdir()) / "CentAtom" / "AppWindowProfile"
        profile_dir.mkdir(parents=True, exist_ok=True)
        browser_candidates = [
            shutil.which("msedge"),
            r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
            r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
            shutil.which("chrome"),
            r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        ]
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        for exe in browser_candidates:
            if exe and Path(exe).is_file():
                try:
                    subprocess.Popen(
                        [
                            str(exe),
                            f"--app={url}",
                            f"--user-data-dir={profile_dir}",
                            "--window-size=1240,900",
                            "--no-first-run",
                            "--no-default-browser-check",
                            "--disable-extensions",
                            "--no-proxy-server",
                        ],
                        stdin=subprocess.DEVNULL,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                        creationflags=flags,
                    )
                    return
                except OSError:
                    pass
    webbrowser.open(url)


def launch_gui(
    host: str = "127.0.0.1",
    port: int = 0,
    open_browser: bool = True,
    workdir: Path | None = None,
    auto_exit_on_close: bool | None = None,
) -> int:
    _ensure_safe_stdio()
    if auto_exit_on_close is None:
        auto_exit_on_close = bool(getattr(sys, "frozen", False) and os.name == "nt")
    server = create_server(host=host, port=port, workdir=workdir, auto_exit_on_close=auto_exit_on_close)
    bound_host, bound_port = server.server_address[:2]
    url = f"http://{bound_host}:{bound_port}/"
    print(f"CentAtom Desktop Studio v{__version__} listening at {url}", flush=True)
    if open_browser:
        threading.Timer(0.2, _open_desktop_window, args=(url,)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


def main(argv=None) -> int:
    _ensure_safe_stdio()
    parser = argparse.ArgumentParser(prog="centatom-gui", description="Launch CentAtom Desktop Visual Studio.")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--workdir", type=Path)
    args = parser.parse_args(argv)
    return launch_gui(host=args.host, port=args.port, open_browser=not args.no_browser, workdir=args.workdir)


if __name__ == "__main__":
    raise SystemExit(main())
