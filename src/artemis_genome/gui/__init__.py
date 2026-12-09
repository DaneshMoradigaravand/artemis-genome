"""Qt (PySide6) desktop interface. Install with ``pip install artemis-genome[gui]``."""

def run(paths=None) -> int:
    try:
        from .main_window import run as _run
    except ImportError as e:  # pragma: no cover
        raise SystemExit("The desktop app needs PySide6: pip install 'artemis-genome[gui]'") from e
    return _run(paths)
