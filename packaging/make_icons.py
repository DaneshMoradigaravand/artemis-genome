"""Render the SVG icon to PNG, .icns (macOS) and .ico (Windows).

    python packaging/make_icons.py      # needs PySide6 and Pillow
"""

import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PIL import Image  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtGui import QGuiApplication, QImage, QPainter  # noqa: E402
from PySide6.QtSvg import QSvgRenderer  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SVG = ROOT / "src/artemis_genome/resources/artemis.svg"
OUT = ROOT / "packaging/icons"


def render(size: int) -> Image.Image:
    r = QSvgRenderer(str(SVG))
    img = QImage(size, size, QImage.Format_ARGB32)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing)
    r.render(p)
    p.end()
    tmp = OUT / f"_tmp{size}.png"
    img.save(str(tmp))
    im = Image.open(tmp).convert("RGBA")
    im.load()
    tmp.unlink()
    return im


def main() -> int:
    QGuiApplication(sys.argv[:1])
    OUT.mkdir(parents=True, exist_ok=True)
    big = render(1024)
    big.save(OUT / "artemis.icns", sizes=[(16, 16), (32, 32), (64, 64), (128, 128), (256, 256), (512, 512), (1024, 1024)])
    render(256).save(OUT / "artemis.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
    render(512).save(OUT / "artemis-512.png")
    render(256).save(ROOT / "src/artemis_genome/resources/artemis-256.png")
    print("icons written to", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
