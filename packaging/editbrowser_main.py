"""Entry point of the packed EditBrowser app (PyInstaller): the same as
``EditBrowser.py`` without its set-up steps, which a packed app does not need.

``EditBrowser --check`` prints what the packed app holds and exits (used after a
build to see that nothing is missing)."""

import multiprocessing
import sys


def _check() -> int:
    import importlib

    bad = 0
    for name in ("numpy", "PySide6.QtWidgets", "PySide6.QtSvg", "editbrowser_rs",
                 "pysam", "pyBigWig", "pyhmmer", "editbrowser.app",
                 "editbrowser.widgets.genome_browser_window"):
        try:
            mod = importlib.import_module(name)
            print(f"ok       {name} {getattr(mod, '__version__', '')}")
        except Exception as exc:  # noqa: BLE001 - report every part
            optional = name in ("pysam", "pyBigWig", "pyhmmer")
            bad += not optional
            print(f"{'optional' if optional else 'MISSING '} {name}: {exc}")
    from editbrowser.backends import samtools_cli

    print(f"ok       samtools: {samtools_cli.backend_name()}")
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication(["EditBrowser"])
    from editbrowser.app import set_app_icon

    set_app_icon(app)
    print("ok       Qt starts" if not app.windowIcon().isNull() else "MISSING  app icon")
    bad += app.windowIcon().isNull()
    return 1 if bad else 0


if __name__ == "__main__":
    import os

    if os.environ.get("EDITBROWSER_ASKPASS_ADDR"):
        # started by ssh to ask a password or code (sftp:// files): pass the
        # question to the running app and print its answer (sftp_askpass.py)
        from editbrowser.backends.sftp_askpass import main as askpass

        sys.exit(askpass(sys.argv))
    # BAM coverage runs in worker processes ("spawn"): in a packed app each worker
    # starts this program again, and freeze_support turns it into the worker
    multiprocessing.freeze_support()
    if sys.argv[1:2] == ["--check"]:
        sys.exit(_check())
    from editbrowser.cli import main

    sys.exit(main())
