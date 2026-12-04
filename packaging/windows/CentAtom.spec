# -*- mode: python ; coding: utf-8 -*-
from pathlib import Path
from PyInstaller.utils.hooks import collect_submodules

ROOT = Path(SPECPATH).resolve().parent.parent
VENDOR_BIN = Path(SPECPATH).resolve() / "vendor" / "bin"

datas = [
    (str(ROOT / "centatom" / "gui" / "studio.html"), "centatom/gui"),
    (str(ROOT / "examples" / "quickstart"), "examples/quickstart"),
    (str(ROOT / "LICENSE"), "."),
]

binaries = []
if VENDOR_BIN.is_dir():
    for item in VENDOR_BIN.iterdir():
        if item.is_file():
            binaries.append((str(item), "bin"))

hiddenimports = [
    "centatom._fast_kmer",
    "centatom.gui",
    "centatom.gui.server",
    "centatom.gui.plots_svg",
    "matplotlib.backends.backend_agg",
    "matplotlib.backends.backend_pdf",
    "matplotlib.backends.backend_svg",
    "scipy.cluster.hierarchy",
    "scipy.spatial.distance",
    "scipy.stats",
    "threadpoolctl",
    "tkinter",
    "tkinter.filedialog",
]
hiddenimports += collect_submodules("ot")

a = Analysis(
    [str(Path(SPECPATH) / "CentAtom_Desktop.py")],
    pathex=[str(ROOT)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["pytest", "IPython", "notebook"],
    noarchive=False,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="CentAtom",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=True,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="CentAtom",
)
