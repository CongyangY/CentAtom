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
    "psutil",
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

gui_a = Analysis(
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
gui_pyz = PYZ(gui_a.pure)

# Pure Windows GUI executable: console=False -> ZERO black CMD window when double-clicked!
gui_exe = EXE(
    gui_pyz,
    gui_a.scripts,
    [],
    exclude_binaries=True,
    name="CentAtom",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
)

cli_a = Analysis(
    [str(Path(SPECPATH) / "CentAtom_CLI.py")],
    pathex=[str(ROOT)],
    binaries=[],
    datas=[],
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["pytest", "IPython", "notebook"],
    noarchive=False,
)
cli_pyz = PYZ(cli_a.pure)

# Companion console CLI executable sharing the exact same _internal folder for CMD/PowerShell users
cli_exe = EXE(
    cli_pyz,
    cli_a.scripts,
    [],
    exclude_binaries=True,
    name="centatom-cli",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=True,
)

coll = COLLECT(
    gui_exe,
    gui_a.binaries,
    gui_a.datas,
    cli_exe,
    cli_a.binaries,
    cli_a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="CentAtom",
)
