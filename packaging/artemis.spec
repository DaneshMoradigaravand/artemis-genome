# PyInstaller spec for the Artemis desktop app.
#   pip install pyinstaller pillow && python packaging/make_icons.py
#   pyinstaller packaging/artemis.spec --noconfirm
# macOS -> dist/Artemis.app, Windows -> dist/Artemis/Artemis.exe, Linux -> dist/Artemis/Artemis
import re
import sys
from pathlib import Path

ROOT = Path(SPECPATH).resolve().parent
SRC = ROOT / "src"
VERSION = re.search(r'__version__ = "([^"]+)"', (SRC / "artemis_genome" / "__init__.py").read_text()).group(1)
ICONS = ROOT / "packaging" / "icons"
icon = str(ICONS / ("artemis.icns" if sys.platform == "darwin" else "artemis.ico"))

# Qt modules the app does not use; leaving them out keeps the bundle small.
EXCLUDES = [
    "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.QtWebEngineQuick", "PySide6.QtWebChannel",
    "PySide6.Qt3DCore", "PySide6.Qt3DRender", "PySide6.QtQuick", "PySide6.QtQml", "PySide6.QtQuick3D",
    "PySide6.QtMultimedia", "PySide6.QtCharts", "PySide6.QtDataVisualization", "PySide6.QtGraphs",
    "PySide6.QtBluetooth", "PySide6.QtNfc", "PySide6.QtPdf", "PySide6.QtPdfWidgets", "PySide6.QtSql",
    "PySide6.QtTest", "PySide6.QtDesigner", "PySide6.QtLocation", "PySide6.QtPositioning",
    "PySide6.QtSensors", "PySide6.QtSerialPort", "PySide6.QtSpatialAudio", "PySide6.QtTextToSpeech",
    "tkinter", "pytest", "pysam",
]

a = Analysis(
    [str(ROOT / "packaging" / "launch.py")],
    pathex=[str(SRC)],
    datas=[(str(SRC / "artemis_genome" / "resources"), "artemis_genome/resources")],
    hiddenimports=["PySide6.QtSvg"],
    excludes=EXCLUDES,
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="Artemis",
    console=False,
    icon=icon,
    target_arch=None,
)
coll = COLLECT(exe, a.binaries, a.datas, name="Artemis")

if sys.platform == "darwin":
    DOC_TYPES = [
        ("EMBL entry", ["embl", "emb", "tab"]),
        ("GenBank entry", ["gb", "gbk", "genbank", "gbff"]),
        ("GFF3 annotation", ["gff", "gff3"]),
        ("FASTA sequence", ["fa", "fasta", "fna", "fas", "ffn", "seq"]),
    ]
    app = BUNDLE(
        coll,
        name="Artemis.app",
        icon=icon,
        bundle_identifier="io.github.daneshmoradigaravand.artemis-genome",
        version=VERSION,
        info_plist={
            "CFBundleName": "Artemis",
            "CFBundleDisplayName": "Artemis",
            "CFBundleShortVersionString": VERSION,
            "CFBundleVersion": VERSION,
            "NSHighResolutionCapable": True,
            "LSMinimumSystemVersion": "11.0",
            "NSHumanReadableCopyright": "GPL-3.0-or-later",
            "LSApplicationCategoryType": "public.app-category.education",
            "CFBundleDocumentTypes": [
                {"CFBundleTypeName": name, "CFBundleTypeRole": "Editor", "CFBundleTypeExtensions": exts,
                 "LSHandlerRank": "Alternate", "CFBundleTypeIconFile": "artemis.icns"}
                for name, exts in DOC_TYPES
            ],
        },
    )
