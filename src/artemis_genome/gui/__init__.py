"""Qt (PySide6) desktop interface. Install with ``pip install artemis-genome[gui]``."""

import sys


def run(paths=None, mode: str = "artemis") -> int:
    """Start the desktop app. With no ``paths``, files named on the command
    line are opened (so the ``artemis-gui`` launcher accepts files too)."""
    try:
        from .main_window import run as _run
    except ImportError as e:  # pragma: no cover
        raise SystemExit("The desktop app needs PySide6: pip install 'artemis-genome[gui]'") from e
    if paths is None:
        paths = [a for a in sys.argv[1:] if not a.startswith("-")]
    return _run(paths, mode)
