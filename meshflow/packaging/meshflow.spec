# 在项目根目录执行：pyinstaller --noconfirm packaging/meshflow.spec
from pathlib import Path

from PyInstaller.utils.hooks import collect_all, collect_dynamic_libs

root = Path(SPECPATH).parent
launcher = root / "packaging" / "meshflow_launcher.py"
datas = []
binaries = []
hiddenimports = []
for package in ("pysmesh", "matplotlib", "h5py", "mcp"):
    package_datas, package_binaries, package_hidden = collect_all(package)
    datas += package_datas
    binaries += package_binaries
    hiddenimports += package_hidden
binaries += collect_dynamic_libs("meshflow")
hiddenimports += ["meshflow.gui_worker", "meshflow.fan", "meshflow.exchange"]

a = Analysis(
    [str(launcher)],
    pathex=[str(root / "src")],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    runtime_hooks=[],
    excludes=["PySide2", "PyQt5", "PyQt6"],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="MeshFlow",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
)
coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    name="MeshFlow",
)
