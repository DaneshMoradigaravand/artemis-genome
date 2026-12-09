"""Entry point for the frozen desktop app (PyInstaller)."""

import sys

from artemis_genome.gui.main_window import run

if __name__ == "__main__":
    # macOS may pass a -psn_... process serial number argument; ignore flags.
    files = [a for a in sys.argv[1:] if not a.startswith("-")]
    sys.exit(run(files))
