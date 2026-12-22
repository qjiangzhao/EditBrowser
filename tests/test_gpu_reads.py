"""Reads drawn on the GPU (Settings > Graphics > Use GPU acceleration): the switch,
the CPU fallback where no GPU can be used, and the read instances the GPU is given.

The GPU picture itself needs a real window system: run
``EDITBROWSER_GPU_PICTURE=1 xvfb-run -a python -m pytest tests/test_gpu_reads.py``
to compare it with the CPU picture as well."""

from __future__ import annotations

import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.ui import gpu_canvas as gc
from editbrowser.widgets import gpu_reads
from tests.test_genome_tracks_view import _open_bam, _snp_bam, _wait_reads, genome  # noqa: F401


def test_switch_is_saved_and_offscreen_keeps_the_cpu_view(qapp, genome, tmp_path,
                                                          monkeypatch):
    from PySide6.QtCore import QSettings

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    monkeypatch.setattr(gc, "default_on", lambda: False)
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    from editbrowser.widgets import contig_view as cv

    assert not gc.wanted()
    assert not hasattr(panel.layout_panel, "gpu_reads")   # Settings > Graphics only
    cv.apply_gpu_reads(True)
    assert QSettings().value(gc.SETTING) in (True, "true")
    assert gc.wanted()
    # no GPU window here: the view stays as it was and still draws reads
    assert not c.gpu_active()
    c.show_range(90, 230)
    _wait_reads(qapp, c)
    assert not c.grab().isNull()
    cv.apply_gpu_reads(False)
    assert not gc.wanted()


def test_on_by_default_everywhere_until_switched_off(qapp, monkeypatch):
    from PySide6.QtCore import QSettings

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    monkeypatch.delenv("EDITBROWSER_GPU_NATIVE", raising=False)
    QSettings().remove(gc.SETTING)
    monkeypatch.setattr(sys, "platform", "darwin")
    assert gc.wanted() and gc.native_wanted()
    QSettings().setValue(gc.SETTING, False)
    assert not gc.wanted()
    QSettings().remove(gc.SETTING)
    for system in ("linux", "win32"):          # on for all (qian 2026-12-16)
        monkeypatch.setattr(sys, "platform", system)
        assert gc.wanted() and not gc.native_wanted()
    monkeypatch.setenv("EDITBROWSER_GPU_NATIVE", "0")
    monkeypatch.setattr(sys, "platform", "darwin")
    assert not gc.native_wanted()


def test_env_wins_over_the_setting(qapp, monkeypatch):
    from PySide6.QtCore import QSettings

    QSettings().setValue(gc.SETTING, True)
    monkeypatch.setenv("EDITBROWSER_GPU", "0")
    assert not gc.wanted()
    monkeypatch.setenv("EDITBROWSER_GPU", "1")
    assert gc.wanted()
    assert not gc.enabled()            # offscreen: never tried


def test_settings_graphics_switch_is_saved_and_names_the_card(
        qapp, genome, tmp_path, monkeypatch):
    """The switch is saved and used from the next start (switching a wide, deep view
    live froze the window, qian 2026-12-16): open views keep their drawing, the grey
    line stays empty while a change waits, and Save asks whether to restart now."""
    from PySide6.QtCore import QSettings

    from editbrowser.widgets import settings_window as sw

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    monkeypatch.setattr(gc, "_DEVICE", None)
    monkeypatch.setattr(gc, "_FAILED", False)
    monkeypatch.setattr(gc, "_SOFTWARE", None)
    QSettings().remove(gc.SETTING)
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    views = [True]                                   # this view draws on the GPU
    monkeypatch.setattr(sw, "_views_gpu", lambda: list(views))
    w = sw.show_settings(None)
    try:
        assert w.gpu.isChecked() and w.gpu.isEnabled()          # on by default
        assert "named here" in w.gpu_note.text()
        vp = panel.canvas.viewport()
        w.gpu.setChecked(False)
        assert QSettings().value(gc.SETTING) in (False, "false")
        assert panel.canvas.viewport() is vp                    # nothing switched live
        assert w.restart_needed() and w.gpu_note.isHidden()
        qapp.processEvents()
        lay = w.layout()
        assert w.height() >= lay.totalHeightForWidth(w.width())   # nothing squeezed
        views[:] = [False]                                      # after a restart
        w.sync_gpu()
        assert w.gpu_note.isHidden()                            # off: nothing to say
        w.gpu.setChecked(True)                                  # back on
        assert w.gpu.isChecked() and gc.wanted()
        assert w.restart_needed() and w.gpu_note.isHidden()
        views[:] = [True]

        class _Info:
            deviceName = b"Test GPU"

        class _Rhi:
            def driverInfo(self):
                return _Info()

            def backendName(self):
                return "Metal"

        gc._note_device(_Rhi())  # noqa: SLF001
        w.sync_gpu()
        assert w.gpu_note.text() == "In use: Test GPU (Metal)."
        assert not w.gpu_note.isHidden()

        class _Soft(_Rhi):
            def driverInfo(self):
                class _I:
                    deviceName = b"llvmpipe (LLVM 20.1.2, 256 bits)"
                return _I()

        assert not gc._note_device(_Soft())  # noqa: SLF001 - software: CPU view
        views[:] = [False]                   # the view fell back to the CPU
        w.sync_gpu()
        assert "software renderer was found (llvmpipe)" in w.gpu_note.text()
        monkeypatch.setattr(gc, "_SOFTWARE", None)
        gc._note_failed()  # noqa: SLF001
        gc._DEVICE = None  # noqa: SLF001
        w.sync_gpu()
        assert "CPU" in w.gpu_note.text() and "Restart" not in w.gpu_note.text()
        monkeypatch.setenv("EDITBROWSER_GPU", "0")
        w.sync_gpu()
        assert not w.gpu.isEnabled() and not w.gpu.isChecked()
        assert "EDITBROWSER_GPU" in w.gpu_note.text()
    finally:
        w.close()


def test_save_asks_to_restart_after_a_gpu_change(qapp, monkeypatch):
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QMessageBox

    import editbrowser.app as app_mod
    from editbrowser.widgets import settings_window as sw

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    QSettings().remove(gc.SETTING)
    monkeypatch.setattr(sw, "_views_gpu", lambda: [True])
    asked, restarted = [], []
    answer = [QMessageBox.StandardButton.No]

    def question(_parent, title, text, *_a, **_k):
        asked.append((title, text))
        return answer[0]

    monkeypatch.setattr(QMessageBox, "question", staticmethod(question))
    monkeypatch.setattr(app_mod, "restart_app", lambda: restarted.append(1) or True)
    w = sw.show_settings(None)
    w.accept()                                 # nothing changed: no question
    qapp.processEvents()
    assert asked == []
    w = sw.show_settings(None)
    w.gpu.setChecked(False)
    w.accept()                                 # Save: No keeps it for the next start
    qapp.processEvents()
    assert len(asked) == 1 and "Restart EditBrowser now?" in asked[0][1]
    assert "on the CPU" in asked[0][1] and restarted == []
    assert QSettings().value(gc.SETTING) in (False, "false")
    w = sw.show_settings(None)
    answer[0] = QMessageBox.StandardButton.Yes
    w.reject()                                 # Esc / close button asks too
    qapp.processEvents()
    assert len(asked) == 2 and restarted == [1]


def test_restart_command_starts_editbrowser_the_same_way(tmp_path, monkeypatch):
    import editbrowser.app as app_mod

    script = tmp_path / "EditBrowser.py"
    script.write_text("")
    monkeypatch.delenv("EDITBROWSER_BUNDLED", raising=False)
    monkeypatch.delenv("GENOMEBROWSER_BUNDLED", raising=False)
    cmd = app_mod.restart_command([str(script), "genome.fa"], "/py", "linux")
    assert cmd == ["/py", str(script.resolve())]         # no file: reopens its tabs
    assert app_mod.restart_command(["-m"], "/py", "linux") == ["/py", "-m", "editbrowser"]
    bundle = tmp_path / ".app" / "EditBrowser.app"
    bundle.mkdir(parents=True)
    monkeypatch.setenv("EDITBROWSER_BUNDLED", "1")
    assert app_mod.restart_command([str(script)], "/py", "darwin") == [
        "/usr/bin/open", "-n", str(bundle)]


def test_right_click_on_the_gpu_window_opens_the_canvas_menu(qapp):
    """The native GPU window takes the mouse: a right-click there must still reach
    the canvas as a context menu (none opened while the GPU drew, 2026-12-16), and
    only one when Qt sends its own as well."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QContextMenuEvent, QMouseEvent
    from PySide6.QtWidgets import QWidget

    class Host(QWidget):
        def __init__(self):
            super().__init__()
            self.menus, self.presses = [], 0

        def mousePressEvent(self, e):  # noqa: N802
            self.presses += 1
            e.accept()                  # the canvas takes every click

        def contextMenuEvent(self, e):  # noqa: N802
            self.menus.append(e.pos())

    host = Host()
    win = gc._RhiWindow(host)
    kind = gc._menu_trigger()

    def click(extra=None):
        e = QMouseEvent(kind, QPointF(30, 40), QPointF(130, 140),
                        Qt.MouseButton.RightButton, Qt.MouseButton.RightButton,
                        Qt.KeyboardModifier.NoModifier)
        win.event(e)
        if extra is not None:
            win.event(extra)
        for _ in range(5):
            qapp.processEvents()

    click()
    assert len(host.menus) == 1 and host.menus[0].x() == 30 and host.menus[0].y() == 40
    host.menus.clear()
    from PySide6.QtCore import QPoint
    click(QContextMenuEvent(QContextMenuEvent.Reason.Mouse, QPoint(30, 40)))
    assert len(host.menus) == 1                         # Qt's own, not a second one
    host.menus.clear()
    left = QMouseEvent(QEvent.Type.MouseButtonPress, QPointF(5, 5), QPointF(5, 5),
                       Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
                       Qt.KeyboardModifier.NoModifier)
    win.event(left)
    qapp.processEvents()
    assert host.menus == []


def test_chunk_instances_hold_every_read_and_mismatch(qapp, genome, tmp_path):
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(90, 230)
    _wait_reads(qapp, c)
    t = c.tracks[0]
    ref = c.model.ref_id
    base = gpu_reads._track_key(c, t, ref)
    ch = gpu_reads._build(c, t, 0, base)
    d = ch.data
    assert d.shape[1] == gc.FIELDS and d.dtype == np.float32
    bars = d[d[:, 6] != gc.SHAPE_ABSOLUTE]
    # 16 reads of 60 bp from 100..130: every one has a bar starting at its start
    starts = {int(round(x)) for x in bars[:, 0]}
    assert {100 + 2 * i for i in range(16)} <= starts
    assert bars[:, 0].min() >= 100 and (bars[:, 0] + bars[:, 1]).max() <= 190 + 1
    from types import SimpleNamespace

    c._gpu_vp = SimpleNamespace(chunks=gc.ChunkCache())   # only its byte count is used
    try:
        gpu_reads._build_marks(c, t, ch, 0)
    finally:
        c._gpu_vp = None
    m = ch.mism
    at150 = m[np.round(m[:, 0]).astype(int) == 150]
    assert len(at150) == 8               # the odd reads carry the other base at 150


@pytest.mark.skipif(os.environ.get("EDITBROWSER_GPU_PICTURE") != "1",
                    reason="needs a window system with OpenGL/Metal (xvfb-run)")
def test_gpu_picture_matches_the_cpu_picture(genome, tmp_path):
    bam = _snp_bam(tmp_path)
    script = tmp_path / "shot.py"
    script.write_text(textwrap.dedent(f"""
        import sys, time
        from PySide6.QtWidgets import QApplication
        from PySide6.QtCore import QSettings, QElapsedTimer
        app = QApplication([])
        QSettings.setDefaultFormat(QSettings.Format.IniFormat)
        QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                          {str(tmp_path / ("s_" + "x"))!r} + sys.argv[2])
        from pathlib import Path
        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets import contig_view as cv
        s = Path({str(tmp_path)!r}) / ("v" + sys.argv[2] + ".rvgb")
        gt.write_session(s, Path({str(genome)!r}), [{{"path": {str(bam)!r}}}])
        p = cv.ContigViewPanel(s); p.resize(1000, 700); p.show()
        def settle(ms):
            t = QElapsedTimer(); t.start()
            while t.elapsed() < ms:
                app.processEvents(); time.sleep(0.002)
        settle(2000)
        c = p.canvas
        c.show_range(90, 230); settle(2500)
        c.viewport().update(); settle(800)
        print("GPU", c.gpu_active())
        vp = c.viewport()
        if hasattr(vp, "win"):
            # the native GPU window: only the screen holds the whole picture
            g = vp.mapToGlobal(vp.rect().topLeft())
            app.primaryScreen().grabWindow(0, g.x(), g.y(), vp.width(),
                                           vp.height()).toImage().save(sys.argv[1])
        else:
            vp.grab().toImage().save(sys.argv[1])
    """))
    out = {}
    for flag in ("0", "1"):
        png = tmp_path / f"p{flag}.png"
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env = dict(os.environ, EDITBROWSER_GPU=flag, QT_QPA_PLATFORM="xcb",
                   EDITBROWSER_GPU_SOFTWARE="1",
                   PYTHONPATH=os.pathsep.join(
                       [root] + [p for p in [os.environ.get("PYTHONPATH")] if p]))
        r = subprocess.run([sys.executable, str(script), str(png), flag], env=env,
                           capture_output=True, text=True, timeout=120)
        assert f"GPU {flag == '1'}" in r.stdout, r.stdout + r.stderr
        out[flag] = png
    from PySide6.QtGui import QImage

    a, b = QImage(str(out["0"])), QImage(str(out["1"]))
    assert a.size() == b.size()
    fa = np.frombuffer(a.convertToFormat(QImage.Format.Format_RGB32).constBits(),
                       np.uint8).astype(int)
    fb = np.frombuffer(b.convertToFormat(QImage.Format.Format_RGB32).constBits(),
                       np.uint8).astype(int)
    differ = (np.abs(fa - fb).reshape(-1, 4)[:, :3].sum(1) > 30).mean()
    assert differ < 0.001
