# PyInstaller recipe for EditBrowser on macOS, Windows and Linux.
#   pyinstaller --noconfirm packaging/editbrowser.spec      (run in the repo folder)
# Result: dist/EditBrowser.app (macOS) or dist/EditBrowser/ (Windows, Linux).
# The Rust helpers (editbrowser_rs) must be installed in the Python that runs this.
import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules

ROOT = Path(SPECPATH).parent
sys.path.insert(0, str(ROOT))
from editbrowser import __version__  # noqa: E402

MAC = sys.platform == "darwin"
WIN = sys.platform == "win32"
ICONS = ROOT / "editbrowser" / "assets" / "app_icon"

# app files that are not Python: icons, species pictures, shaders; samtools only on
# Windows (pysam does that work on macOS and Linux)
datas = collect_data_files("editbrowser", excludes=[
    "**/__pycache__/**", "**/*.py", "**/*.pyc",
    *([] if WIN else ["assets/samtools/**"])])
datas += collect_data_files("genome_vcs", excludes=["**/*.py", "**/*.pyc"])

# the app imports most of its modules only when a window or file type needs them
hidden = collect_submodules("editbrowser") + collect_submodules("genome_vcs")
hidden += ["editbrowser_rs"]
binaries = []
# optional parts, packed when this Python has them: pysam (BAM sort / index, CRAM;
# not on Windows), pyBigWig (faster bigWig writing), pyhmmer (BUSCO searches),
# keyring (Remember password for ssh servers)
for optional in ("pysam", "pyBigWig", "pyhmmer", "keyring"):
    try:
        __import__(optional)
    except ImportError:
        print(f"note: {optional} is not installed, the packed app goes without it")
        continue
    d, b, h = collect_all(optional)
    datas += d
    binaries += b
    hidden += h
    if optional == "pyhmmer":            # a folder without __init__: listed by hand
        import pkgutil

        import pyhmmer.platform
        hidden += [f"pyhmmer.platform.{m.name}"
                   for m in pkgutil.iter_modules(pyhmmer.platform.__path__)]

# Qt parts EditBrowser never uses (the app is a lot smaller without them)
excludes = [
    "tkinter", "matplotlib", "IPython", "pytest",
    "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.QtWebEngineQuick",
    "PySide6.QtWebChannel", "PySide6.QtWebSockets", "PySide6.QtQml", "PySide6.QtQuick",
    "PySide6.QtQuick3D", "PySide6.QtQuickWidgets", "PySide6.Qt3DCore", "PySide6.Qt3DRender",
    "PySide6.QtMultimedia", "PySide6.QtMultimediaWidgets", "PySide6.QtCharts",
    "PySide6.QtDataVisualization", "PySide6.QtGraphs", "PySide6.QtPdf",
    "PySide6.QtPdfWidgets", "PySide6.QtBluetooth", "PySide6.QtPositioning",
    "PySide6.QtLocation", "PySide6.QtSensors", "PySide6.QtSerialPort", "PySide6.QtSql",
    "PySide6.QtTest", "PySide6.QtDesigner", "PySide6.QtHelp", "PySide6.QtRemoteObjects",
    "PySide6.QtScxml", "PySide6.QtSpatialAudio", "PySide6.QtTextToSpeech",
    "PySide6.QtNfc", "PySide6.QtHttpServer", "cryptography",
]

a = Analysis(
    [str(ROOT / "packaging" / "editbrowser_main.py")],
    pathex=[str(ROOT)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hidden,
    excludes=excludes,
    noarchive=False,
)
if sys.platform.startswith("linux"):
    # every Linux has its own libgcc_s; the build machine's copy can need a newer glibc
    # than old cluster systems have (Ubuntu 22.04's needs 2.35, Rocky 9 has 2.34)
    a.binaries = [b for b in a.binaries if not Path(b[0]).name.startswith("libgcc_s.so")]
pyz = PYZ(a.pure)
exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="EditBrowser",
    console=False,
    icon=str(ICONS / ("editbrowser.icns" if MAC else "editbrowser.ico")),
    argv_emulation=False,
    target_arch=None,
)
coll = COLLECT(exe, a.binaries, a.datas, name="EditBrowser")

if MAC:
    app = BUNDLE(
        coll,
        name="EditBrowser.app",
        icon=str(ICONS / "editbrowser.icns"),
        bundle_identifier="io.github.qjiangzhao.editbrowser",
        version=__version__,
        info_plist={
            "CFBundleName": "EditBrowser",
            "CFBundleDisplayName": "EditBrowser",
            "CFBundleShortVersionString": __version__,
            "NSHighResolutionCapable": True,
            "LSMinimumSystemVersion": "11.0",
            "NSRequiresAquaSystemAppearance": False,
        },
    )
