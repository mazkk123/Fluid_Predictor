# pyinstaller standalone/fluid.spec, run from the python folder
import sys
from pathlib import Path
from PyInstaller.utils.hooks import collect_data_files

root = Path(SPECPATH).parent
static = root / "fluid_app" / "static"
mac = sys.platform == "darwin"

# modules that the app does not need itself but a script may import
for_scripts = ["bisect", "cmath", "collections", "colorsys", "csv", "datetime", "decimal", "fractions", "functools", "glob", "heapq", "itertools",
               "json", "operator", "pathlib", "random", "re", "sqlite3", "statistics", "string", "textwrap", "time", "wave", "xml.etree.ElementTree",
               "numpy.fft", "numpy.linalg", "numpy.polynomial", "numpy.random"]

a = Analysis([str(root / "standalone" / "start.py")], pathex=[str(root)], datas=[(str(static), "fluid_app/static")] + collect_data_files("imageio_ffmpeg", include_py_files=False),
             hiddenimports=for_scripts, excludes=["tkinter", "matplotlib", "IPython", "pytest", "PIL", "scipy", "PyQt5", "PyQt6", "PySide6"])
exe = EXE(PYZ(a.pure), a.scripts, exclude_binaries=True, name="Fluid Predictor", console=False, upx=False, icon=str(static / "icon-512.png"))
files = COLLECT(exe, a.binaries, a.datas, name="Fluid Predictor", upx=False)
if mac:
    app = BUNDLE(files, name="Fluid Predictor.app", icon=str(static / "icon-512.png"), bundle_identifier="io.github.mazkk123.fluidpredictor", version="2.0.0",
                 # no Dock icon of its own: the window has one, and closing the window quits the app
                 info_plist=dict(LSUIElement=True, NSHighResolutionCapable=True, LSMinimumSystemVersion="12.0"))
