#!/usr/bin/env python3
"""Launch EditBrowser: ``./EditBrowser.py [genome.fa | session.rvgb]``.

Works from any shell. When this Python lacks the app's libraries or its compiled Rust
helpers (``editbrowser_rs``, which EditBrowser cannot run without), the project's own
``.venv`` takes over; the first run creates it and builds the helpers there."""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
_HANDED_OVER = "EDITBROWSER_LAUNCHED"
_BUNDLED = "EDITBROWSER_BUNDLED"           # set inside the app bundle: do not start it again
_LIBS = "import numpy, PySide6.QtWidgets"
_RUST_API = 6                            # rust/src/lib.rs "API": built again when older
_PROBE = _LIBS + f", editbrowser_rs; assert editbrowser_rs.API >= {_RUST_API}"
_RUST_HELP = ("EditBrowser needs its Rust helpers and could not build them. Install Rust "
              "from https://rustup.rs, then run rust/build.sh in "
              f"{ROOT} and start EditBrowser again.")
if os.name == "nt":
    _RUST_HELP = ("EditBrowser needs its Rust helpers and could not build them. Install Rust "
                  "from https://rustup.rs (with the Visual Studio C++ build tools it asks "
                  "for), then start EditBrowser again.")


def _works(command: list[str], probe: str = _PROBE) -> bool:
    return subprocess.run([*command, "-c", probe], capture_output=True).returncode == 0


def _build_rust_windows(command: list[str]) -> None:
    """``rust/build.sh`` without bash: maturin builds the crate through pip."""
    import shutil

    if not shutil.which("cargo"):
        cargo_bin = Path.home() / ".cargo" / "bin"
        if not (cargo_bin / "cargo.exe").exists():
            raise SystemExit(_RUST_HELP)
        os.environ["PATH"] = str(cargo_bin) + os.pathsep + os.environ.get("PATH", "")
    print("Building EditBrowser's Rust helpers (first run or after an update, a few "
          "minutes)…", flush=True)
    if subprocess.call([*command, "-m", "pip", "install", "-q", "--upgrade",
                        "maturin>=1.5,<2"]) \
            or subprocess.call([*command, "-m", "pip", "install", "--force-reinstall",
                                "--no-deps", str(ROOT / "rust")]) \
            or not _works(command):
        raise SystemExit(_RUST_HELP)


def _build_rust(command: list[str]) -> None:
    """Build and install editbrowser_rs into the .venv (once; needs Rust)."""
    if os.name == "nt":
        _build_rust_windows(command)
        return
    build = ROOT / "rust" / "build.sh"
    if not build.exists():
        raise SystemExit(_RUST_HELP)
    print("Building EditBrowser's Rust helpers (first run or after an update, a few "
          "minutes)…", flush=True)
    # [arch -arm64] bash build.sh <python>: the build runs as the venv's Python does
    if subprocess.call([*command[:-1], "/bin/bash", str(build), command[-1]]) \
            or not _works(command):
        raise SystemExit(_RUST_HELP)


def _venv_command() -> list[str]:
    python = ROOT / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.exists():
        print("Setting up EditBrowser (first run only, this takes a minute)…", flush=True)
        try:
            subprocess.check_call([sys.executable, "-m", "venv", str(ROOT / ".venv")])
        except subprocess.CalledProcessError:
            raise SystemExit("Python could not make EditBrowser's environment (.venv). On "
                             "Debian or Ubuntu, install python3-venv (sudo apt install "
                             "python3-venv) and start again.") from None
        subprocess.check_call([str(python), "-m", "pip", "install", "-q", "-e", str(ROOT)])
    # an Intel Python on an Apple silicon Mac would start the venv's Python as Intel too
    for command in ([str(python)], ["/usr/bin/arch", "-arm64", str(python)]):
        if _works(command, _LIBS):
            if not _works(command):
                _build_rust(command)
            return command
    raise SystemExit(f"EditBrowser's environment does not work. Delete {ROOT / '.venv'} "
                     "and start again.")


def _mac_bundle(python: str) -> Path:
    """A small EditBrowser.app (kept in .app/, made once) that runs this script with
    ``python``. Started through it, macOS treats EditBrowser as a real app: it comes to
    the front at once, so pinch zoom and menus work without a first click."""
    app = ROOT / ".app" / "EditBrowser.app"
    exe = app / "Contents" / "MacOS" / "EditBrowser"
    script = (f'#!/bin/sh\nexport {_BUNDLED}=1\n'
              f'exec "{python}" "{Path(__file__).resolve()}" "$@"\n')
    if not exe.exists() or exe.read_text() != script:
        exe.parent.mkdir(parents=True, exist_ok=True)
        (app / "Contents" / "Info.plist").write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" '
            '"http://www.apple.com/DTDs/PropertyList-1.0.dtd">\n'
            '<plist version="1.0"><dict>'
            "<key>CFBundleExecutable</key><string>EditBrowser</string>"
            "<key>CFBundleIdentifier</key><string>io.github.qjiangzhao.editbrowser</string>"
            "<key>CFBundleName</key><string>EditBrowser</string>"
            "<key>CFBundlePackageType</key><string>APPL</string>"
            "<key>NSHighResolutionCapable</key><true/>"
            "</dict></plist>\n")
        exe.write_text(script)
        exe.chmod(0o755)
    return app


def _start_as_mac_app() -> None:
    """macOS: started from Terminal, a plain Python program stays in the background until
    clicked (recent macOS no longer lets it take the front by itself). So start again
    through ``open`` and the app bundle, waiting for it and keeping its messages in this
    terminal; quitting EditBrowser returns here as before."""
    if sys.platform != "darwin" or os.environ.get(_BUNDLED) or (os.environ.get("EDITBROWSER_PLAIN") or os.environ.get("GENOMEBROWSER_PLAIN")
            or os.environ.get("GENOMEFLOW_PLAIN")):
        return
    try:
        app = _mac_bundle(sys.executable)
    except OSError:
        return                                   # read-only folder: start as before
    args = [str(Path(a).resolve()) if Path(a).exists() else a for a in sys.argv[1:]]
    cmd = ["open", "-W", "-n", str(app)]
    for stream, flag in ((sys.stdout, "--stdout"), (sys.stderr, "--stderr")):
        try:
            if stream.isatty():
                cmd += [flag, os.ttyname(stream.fileno())]
        except (OSError, ValueError):
            pass
    if args:
        cmd += ["--args", *args]
    raise SystemExit(subprocess.call(cmd))


if __name__ == "__main__":
    try:
        import editbrowser_rs
        import numpy  # noqa: F401
        import PySide6.QtWidgets  # noqa: F401

        if getattr(editbrowser_rs, "API", 0) < _RUST_API:
            # built from an older rust/: the .venv's copy is built again below
            raise ImportError("editbrowser_rs is out of date", name="editbrowser_rs")
    except ImportError as exc:
        if os.environ.get(_HANDED_OVER):
            if exc.name == "editbrowser_rs":
                raise SystemExit(_RUST_HELP) from None
            raise
        os.environ[_HANDED_OVER] = "1"
        command = _venv_command()
        if os.name == "nt":
            # Windows has no real exec: wait for the app, so the window that started it
            # stays until EditBrowser quits
            raise SystemExit(subprocess.call([*command, str(Path(__file__).resolve()),
                                              *sys.argv[1:]]))
        os.execv(command[0], [*command, str(Path(__file__).resolve()), *sys.argv[1:]])

    _start_as_mac_app()

    from editbrowser.cli import main

    raise SystemExit(main())
