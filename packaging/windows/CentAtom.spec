# -*- mode: python ; coding: utf-8 -*-
"""Slim single-file PyInstaller spec for CentAtom engine (excludes SciPy & Tcl/Tk bloat)."""

from pathlib import Path
import sysconfig

ROOT = Path(SPECPATH).resolve().parent.parent
PLATLIB = Path(sysconfig.get_paths()["platlib"])

datas = [
    (str(ROOT / "centatom" / "gui" / "studio.html"), "centatom/gui"),
    *[(str(ROOT / "examples" / "quickstart" / "data" / f"acc{sample}_Chr1.fa.gz"),
       "examples/quickstart/data") for sample in "ABC"],
    (str(ROOT / "LICENSE"), "."),
]

# Bundle compiled C _fast_kmer*.pyd + POT's ~180 KB Cython emd_wrap*.pyd without full POT/SciPy
binaries = []
for fk_dir in (PLATLIB / "centatom", ROOT / "centatom"):
    if fk_dir.is_dir():
        for pyd in fk_dir.glob("_fast_kmer*"):
            if pyd.is_file() and pyd.suffix.lower() in {".pyd", ".so"}:
                binaries.append((str(pyd), "centatom"))
        if binaries:
            break

ot_lp_dir = PLATLIB / "ot" / "lp"
if ot_lp_dir.is_dir():
    for pyd in ot_lp_dir.glob("emd_wrap*"):
        if pyd.is_file() and pyd.suffix.lower() in {".pyd", ".so"}:
            binaries.append((str(pyd), "centatom_ext"))
for libs_dir_name in ("POT.libs", "ot.libs"):
    libs_dir = PLATLIB / libs_dir_name
    if libs_dir.is_dir():
        for dll in libs_dir.glob("*.dll"):
            binaries.append((str(dll), "."))

hiddenimports = [
    "centatom._fast_kmer",
    "centatom._numerics",
    "centatom.plot_manuscript",
    "centatom.gui",
    "centatom.gui.server",
    "centatom.gui.plots_svg",
    "psutil",
    "matplotlib.backends.backend_agg",
    "matplotlib.backends.backend_pdf",
    "matplotlib.backends.backend_svg",
    "threadpoolctl",
]

excludes = [
    "scipy",
    "ot",
    "tkinter",
    "_tkinter",
    "tcl",
    "tk",
    "PIL.ImageTk",
    "PIL.ImageQt",
    "matplotlib.backends._backend_tk",
    "matplotlib.backends.backend_tkagg",
    "matplotlib.backends.backend_qt",
    "matplotlib.backends.backend_qtagg",
    "matplotlib.tests",
    "numpy.f2py",
    "numpy.tests",
    "numpy.distutils",
    "pytest",
    "IPython",
    "notebook",
    "pandas",
    "openpyxl",
    "setuptools",
    "pip",
    "wheel",
    "pkg_resources",
    "sqlite3",
]

a = Analysis(
    [str(Path(SPECPATH) / "CentAtom_CLI.py")],
    pathex=[],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
)


def _keep_data(entry) -> bool:
    dest = entry[0].replace("\\", "/")
    low = dest.lower()
    if "/sample_data/" in low or low.startswith("mpl-data/sample_data"):
        return False
    if "mpl-data/fonts/pdfcorefonts" in low or "mpl-data/fonts/afm" in low:
        return False
    if "mpl-data/fonts/ttf/" in low:
        fname = Path(dest).name
        if fname.startswith(("STIX", "cm", "DejaVuSerif", "DejaVuSansMono")):
            return False
    if low.startswith(("_tcl_data", "_tk_data", "tcl/", "tk/")):
        return False
    if "/tests/" in low or low.endswith(".pdb"):
        return False
    return True


def _keep_binary(entry) -> bool:
    dest = entry[0].replace("\\", "/").lower()
    fname = Path(dest).name
    if fname.startswith(("tcl8", "tk8", "_tkinter")):
        return False
    if dest.endswith(".pdb"):
        return False
    return True


a.datas = [d for d in a.datas if _keep_data(d)]
a.binaries = [b for b in a.binaries if _keep_binary(b)]

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="centatom-engine",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=True,
)
