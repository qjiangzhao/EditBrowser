"""Command line: ``editbrowser [genome.fa | session.rvgb]``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from editbrowser import __version__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="editbrowser", description=__doc__)
    parser.add_argument("file", nargs="?", type=Path,
                        help="reference FASTA or session (.ebsession, .rvgb, IGV .xml, JBrowse .jbrowse)")
    parser.add_argument("--version", action="version", version=f"EditBrowser {__version__}")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    from editbrowser.backends.genome_tracks import RUST_MISSING, rust_active

    if not rust_active():                # reads are drawn only through Rust
        print(RUST_MISSING, file=sys.stderr)
        return 1

    from editbrowser.app import run_app

    return run_app(args.file)
