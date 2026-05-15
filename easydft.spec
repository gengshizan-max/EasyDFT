# PyInstaller spec file for EasyDFT desktop bundle.
#
# To build:  pip install pyinstaller && pyinstaller easydft.spec
# Result:    dist/easydft/easydft.exe (Windows) or dist/easydft/easydft (Linux/macOS)
#
# NOTES ON PACKAGING STREAMLIT:
# Streamlit isn't designed to be a desktop app; bundling it via PyInstaller is
# possible but produces a ~300-500 MB folder. RDKit's C++ extensions also
# need careful handling — we pre-collect their data files explicitly below.
#
# After building, ship the entire `dist/easydft/` folder; the user double-clicks
# `easydft.exe` and the GUI opens in their default browser.

# -*- mode: python ; coding: utf-8 -*-
from pathlib import Path
import sys

block_cipher = None
project_root = Path.cwd()

# Collect Streamlit + Streamlit-Ketcher static assets explicitly.
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

datas = []
datas += [(str(project_root / "easydft" / "templates"), "easydft/templates")]
datas += collect_data_files("streamlit")
datas += collect_data_files("streamlit_ketcher", include_py_files=True)
datas += collect_data_files("rdkit")
datas += collect_data_files("cclib")
datas += collect_data_files("py3Dmol")

hiddenimports = []
hiddenimports += collect_submodules("rdkit")
hiddenimports += collect_submodules("cclib")
hiddenimports += collect_submodules("streamlit")
hiddenimports += collect_submodules("streamlit_ketcher")
hiddenimports += [
    "easydft",
    "easydft.gui",
    "easydft.cli",
    "easydft.workflow_engine",
    "py3Dmol",
    "stmol",
]

# Optional: bundle xtb.exe so users get a fully-offline experience.
# Drop xtb.exe into ./bin/xtb.exe before building to include it.
binaries = []
xtb_path = project_root / "bin" / ("xtb.exe" if sys.platform == "win32" else "xtb")
if xtb_path.exists():
    binaries.append((str(xtb_path), "bin"))

a = Analysis(
    ["streamlit_app.py"],
    pathex=[str(project_root)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    runtime_hooks=[],
    excludes=["tkinter", "PyQt5", "PySide2"],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="easydft",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,            # UPX often makes RDKit segfault — leave off
    console=True,         # keep console open so users see the URL to open
    disable_windowed_traceback=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)
coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="easydft",
)
