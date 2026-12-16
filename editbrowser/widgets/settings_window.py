"""Settings (EditBrowser > Settings… on macOS, File > Settings… elsewhere; Ctrl/Cmd+,):
what is set once for every genome (qian 2026-12-11, 2026-12-13): Appearance as
RepeatViewer's Settings > Appearance, Reads (Scroll wait, and Reads up to, Max reads and
the mark sizes, which the Display tab shows too, kept in step, qian 2026-12-14), Graphics
(GPU acceleration, on by default, with the graphics card in use in grey; Display >
Draw reads on the GPU kept in step, qian 2026-12-16) and Memory (unloading hidden tabs,
from View).

Theme: Same as system / Light / Dark. Background: the colour of the side panel, top
bar, name column and every window, from the tones of the theme in effect (light tones
in light mode, dark tones in dark mode; qian 2026-12-11: one plain row, no Colours row,
that choice stays in Display). Every change shows at once (theme_mode.switch_theme);
exported images stay light."""

from __future__ import annotations

from PySide6.QtCore import QRectF, QSettings, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import QApplication, QCheckBox, QGridLayout, QLabel, QWidget

from editbrowser.ui import theme_mode as tm
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets.dialogs import Dialog

_OPEN: list = []


def _swatch(fill: str, edge: str) -> QIcon:
    pix = QPixmap(28, 28)
    pix.fill(Qt.GlobalColor.transparent)
    p = QPainter(pix)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(QPen(QColor("#8a8f96"), 1.2))
    p.setBrush(QColor(fill))
    p.drawRoundedRect(QRectF(3, 3, 22, 22), 6, 6)
    p.end()
    return QIcon(pix)


class SettingsWindow(Dialog):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent, "Settings", width=420)
        self.setModal(False)
        self.heading("Appearance")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(8)
        grid.setColumnStretch(1, 1)
        self.body.addLayout(grid)

        self.theme = rs.combo(self)
        for label, key in tm.THEME_LABELS:
            self.theme.addItem(label, key)
        self.tone = rs.combo(self)
        self.tone.setToolTip("The colour of the side panel, the top bar, the name column "
                             "and the windows. The tracks stay white (dark in dark mode).")
        for r, (label, w) in enumerate((("Theme", self.theme), ("Background", self.tone))):
            lab = QLabel(label, self)
            if w is self.tone:
                lab.setToolTip(self.tone.toolTip())
            grid.addWidget(lab, r, 0, Qt.AlignmentFlag.AlignVCenter)
            grid.addWidget(w, r, 1)
        self.hint("Exported images stay light.")
        self._build_reads()
        self._build_gpu()
        self._build_memory()
        # every choice applies as it is made; Save closes (qian 2026-12-16)
        self.button("Save", self.accept, default=True)
        self.sync()
        self.theme.currentIndexChanged.connect(self._theme_picked)
        self.tone.currentIndexChanged.connect(self._tone_picked)

    # Reads and Memory (moved here from Display and View, qian 2026-12-13, plan
    # "Menus and side panel"): set once, for every genome. Reads up to, Max reads and
    # the mark sizes are on Display too, kept in step (qian 2026-12-14) ---------------
    _READS = (
        # key, label, (lo, hi, step), prefix, suffix, special, hint
        ("scroll", "Scroll wait", (0, 100, 10), "", " %", "",
         "Scrolling sideways at read zoom waits until this share of the read columns "
         "in view is drawn. 100 %: never a blank read column; 0 %: never waits."),
        ("window", "Reads up to", (10, 2000, 50), "", " kb", "",
         "The widest view that shows reads and splice junctions from reads. Wider "
         "views show the coverage only."),
        ("max", "Max reads", (100, 10_000, 250), "", " k", "",
         "The most reads one view may hold, in thousands. Where there are more, zoom "
         "in to see them."),
        ("mismatch", "Mismatches", (0, 1000, 50), "up to ", " kb", "Not show",
         "Mismatches are marked on the reads in views up to this wide. Turn marks on "
         "or off per track from the BAM track's right-click menu."),
        ("ins", "Insertions", (0, 10_000, 1), "> ", " bp", "",
         "Only insertions longer than this are marked."),
        ("gap", "Gaps", (0, 100_000, 1), "> ", " bp", "",
         "Deletions and splice junctions longer than this are marked with their length."),
    )

    def _build_reads(self) -> None:
        from editbrowser.widgets.spin_boxes import NoWheelSpinBox

        self.heading("Reads")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(8)
        grid.setColumnStretch(1, 1)
        self.body.addLayout(grid)
        self.reads: dict[str, NoWheelSpinBox] = {}
        qss = ("QSpinBox { border: 1px solid palette(midlight); border-radius: 6px;"
               " padding: 0px 6px; background: palette(base); min-height: 24px; }")
        for r, (key, label, (lo, hi, step), pre, suf, special, tip) in enumerate(self._READS):
            spin = NoWheelSpinBox(self)
            spin.setRange(lo, hi)
            spin.setSingleStep(step)
            spin.setPrefix(pre)
            spin.setSuffix(suf)
            if special:
                spin.setSpecialValueText(special)
            spin.setToolTip(tip)
            spin.setStyleSheet(qss)
            lab = QLabel(label, self)
            lab.setToolTip(tip)
            grid.addWidget(lab, r, 0, Qt.AlignmentFlag.AlignVCenter)
            grid.addWidget(spin, r, 1)
            self.reads[key] = spin
        self._read_values()
        for key, spin in self.reads.items():
            spin.valueChanged.connect(lambda _v, k=key: self._read_changed(k))

    def _build_gpu(self) -> None:
        from editbrowser.ui import gpu_canvas

        self.heading("Graphics")
        self.gpu = QCheckBox("Use GPU acceleration", self)
        self.gpu.setToolTip("Reads are kept on the graphics card, so zooming and scrolling "
                            "only move the picture instead of drawing the reads again. "
                            "The usual drawing is used when the graphics card cannot be. "
                            "Saved images are drawn the usual way.")
        self.body.addWidget(self.gpu)
        self.gpu_note = self.hint(gpu_canvas.status_text())
        self.sync_gpu()
        self.gpu.toggled.connect(self._gpu_toggled)

    def sync_gpu(self) -> None:
        """The saved choice and the graphics card in use (grey line under it)."""
        try:
            from editbrowser.ui import gpu_canvas

            self.gpu.blockSignals(True)
            self.gpu.setChecked(gpu_canvas.wanted())
            self.gpu.blockSignals(False)
            forced = gpu_canvas.env_forced()
            self.gpu.setEnabled(not forced)
            # the card in use; nothing while a change waits for the restart (asked
            # on Save, qian 2026-12-16)
            text = "" if self.restart_needed() else gpu_canvas.status_text()
            if forced:
                text = (text + " " if text else "") + "Set by EDITBROWSER_GPU."
            if text != self.gpu_note.text() or bool(text) == self.gpu_note.isHidden():
                self.gpu_note.setText(text)
                self.gpu_note.setVisible(bool(text))
                if self.isVisible():
                    self.fit()          # the window grows or shrinks; rows keep their size
        except Exception:  # noqa: BLE001, S110 - called from slots and timers
            pass

    def restart_needed(self) -> bool:
        """The box differs from how the open views draw their reads (they switch at
        the next start)."""
        try:
            from editbrowser.ui import gpu_canvas

            if gpu_canvas.env_forced():
                return False
            now = _views_gpu()
            if not now:
                return False
            if not self.gpu.isChecked():
                return any(now)
            no_card = gpu_canvas._FAILED or gpu_canvas._SOFTWARE  # noqa: SLF001
            return not all(now) and not no_card
        except Exception:  # noqa: BLE001
            return False

    def done(self, r: int) -> None:  # noqa: D401 - Save, Esc or the close button
        """A GPU change needs a restart: ask once whether to restart now (Yes: the
        windows close as on a normal quit and EditBrowser starts again with the same
        tabs; No: it applies at the next start)."""
        ask = False
        try:
            ask = self.restart_needed() and not getattr(self, "_asked", False)
            on = self.gpu.isChecked()
        except Exception:  # noqa: BLE001
            ask = False
        super().done(r)
        if not ask:
            return
        self._asked = True
        try:
            from PySide6.QtWidgets import QMessageBox

            owner = self.parentWidget()
            what = "on the GPU" if on else "on the CPU"
            yes = QMessageBox.question(
                owner, "Restart EditBrowser",
                f"Restart EditBrowser now?\n\nReads are drawn {what} after a restart. "
                "Your open genomes and tabs come back as they are. If you restart "
                "later, the change applies then.",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.Yes)
            if yes == QMessageBox.StandardButton.Yes:
                from PySide6.QtCore import QTimer

                from editbrowser.app import restart_app

                QTimer.singleShot(0, restart_app)
        except Exception:  # noqa: BLE001, S110 - from a slot: must not raise
            pass

    def _gpu_toggled(self, on: bool) -> None:
        try:
            from editbrowser.widgets import contig_view as cv

            cv.apply_gpu_reads(bool(on))
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _build_memory(self) -> None:
        self.heading("Memory")
        self.unload = QCheckBox("Unload tabs hidden for 10 minutes", self)
        self.unload.setToolTip("Frees the memory of genomes not in view; they load again "
                               "from their session when shown")
        self.unload.setChecked(_unload_on())
        self.unload.toggled.connect(self._unload_toggled)
        self.body.addWidget(self.unload)

    @staticmethod
    def _panels() -> list:
        """The Display panels of every open view (each holds the read fields, hidden)."""
        from editbrowser.widgets.layout_panel import LayoutPanel

        out = []
        for w in QApplication.allWidgets():
            try:
                if isinstance(w, LayoutPanel):
                    out.append(w)
            except RuntimeError:
                pass
        return out

    @classmethod
    def _front_panel(cls):
        """The Display panel of the active window, else of any window shown."""
        shown = []
        for p in cls._panels():
            try:
                win = p.window()
                if win is not None and win.isVisible():
                    if win.isActiveWindow():
                        return p
                    shown.append(p)
            except RuntimeError:
                pass
        return shown[0] if shown else None

    def _read_values(self, panel=None) -> None:
        """The values in effect: from ``panel`` (the Display tab just changed), else
        from the view in front, else from any shown view, else as saved. A panel of a
        window already closed but not yet deleted is never read."""
        from editbrowser.widgets import contig_view as cv
        from editbrowser.widgets import layout_panel as lp

        p = panel if panel is not None else self._front_panel()
        if p is not None:
            vals = {"scroll": p.scroll_reads.value(), "window": p.read_window.value(),
                    "max": p.max_reads.value(), "mismatch": p.mismatch_window.value(),
                    "ins": p.ins_over.value(), "gap": p.gap_over.value()}
        else:
            def num(key: str, default: int) -> int:
                try:
                    return int(cv._read_text(key, str(default)))  # noqa: SLF001
                except (TypeError, ValueError):
                    return default
            m = {**lp.READ_MARKS_DEFAULT, **(cv._read_json("read_marks", {}) or {})}  # noqa: SLF001
            vals = {"scroll": num("scroll_reads_pct", lp.SCROLL_READS_DEFAULT),
                    "window": num("read_window_kb", lp.READ_WINDOW_KB_DEFAULT),
                    "max": num("max_reads_k", lp.MAX_READS_K_DEFAULT),
                    "mismatch": int(m["window_kb"]), "ins": int(m["ins_over"]),
                    "gap": int(m["gap_over"])}
        for key, spin in self.reads.items():
            spin.blockSignals(True)
            spin.setValue(int(vals[key]))
            spin.blockSignals(False)

    def _read_changed(self, key: str) -> None:
        """Every open view takes the new value (through its hidden Display field,
        which applies and saves it); with no view open it is only saved."""
        try:
            from editbrowser.widgets import contig_view as cv

            v = int(self.reads[key].value())
            fields = {"scroll": "scroll_reads", "window": "read_window", "max": "max_reads",
                      "mismatch": "mismatch_window", "ins": "ins_over", "gap": "gap_over"}
            panels = self._panels()
            for p in panels:
                getattr(p, fields[key]).setValue(v)
            if panels:
                return
            if key == "scroll":
                cv._write("scroll_reads_pct", str(v))  # noqa: SLF001
            elif key in ("window", "max"):
                cv._write("read_window_kb" if key == "window" else "max_reads_k", str(v))  # noqa: SLF001
            else:
                from editbrowser.widgets import layout_panel as lp

                m = {**lp.READ_MARKS_DEFAULT, **(cv._read_json("read_marks", {}) or {})}  # noqa: SLF001
                m[{"mismatch": "window_kb", "ins": "ins_over", "gap": "gap_over"}[key]] = v
                cv._write_json("read_marks", m)  # noqa: SLF001
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _unload_toggled(self, on: bool) -> None:
        try:
            from editbrowser.widgets import genome_browser_window as gbw

            QSettings().setValue(gbw._UNLOAD_KEY, bool(on))  # noqa: SLF001
            for w in QApplication.topLevelWidgets():
                act = getattr(w, "unload_action", None)
                if act is not None:
                    act.setChecked(bool(on))
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _dark(self) -> bool:
        """Dark mode in effect now (Same as system: what the system shows)."""
        from editbrowser.ui import palette

        return palette.is_dark()

    def _fill_tones(self) -> None:
        """The tones of the theme in effect: light ones in light mode, dark in dark."""
        dark = self._dark()
        c = self.tone
        c.blockSignals(True)
        c.clear()
        for key, (label, fill, edge) in (tm.DARK_TONES if dark else tm.LIGHT_TONES).items():
            c.addItem(_swatch(fill, edge), label, key)
        c.setCurrentIndex(max(0, c.findData(tm.load_tone(dark))))
        c.blockSignals(False)

    def sync(self) -> None:
        """Show the saved choices."""
        self.theme.blockSignals(True)
        self.theme.setCurrentIndex(max(0, self.theme.findData(tm.load_theme_mode())))
        self.theme.blockSignals(False)
        self._fill_tones()
        if hasattr(self, "gpu"):
            self.sync_gpu()
        if hasattr(self, "reads"):
            self._read_values()
            self.unload.blockSignals(True)
            self.unload.setChecked(_unload_on())
            self.unload.blockSignals(False)

    # Qt slots: never raise (PySide 6.12 aborts on an exception in a handler)
    def _theme_picked(self, _i: int) -> None:
        try:
            tm.switch_theme(str(self.theme.currentData()))
        except Exception:  # noqa: BLE001
            pass

    def _tone_picked(self, _i: int) -> None:
        try:
            tm.save_tone(self._dark(), str(self.tone.currentData()))
            tm.switch_theme(tm.load_theme_mode(), save=False)
        except Exception:  # noqa: BLE001
            pass

    def theme_changed(self) -> None:
        """Called by theme_mode.switch_theme: the window's own look again."""
        from editbrowser.widgets.dialogs import colors, restyle
        from PySide6.QtWidgets import QPushButton

        self.c = colors(self)
        self._fill_tones()          # Same as system: the system may have switched
        for b in self.findChildren(QPushButton):
            restyle(b, self.c)
        for lab in self.findChildren(QLabel, "dialogHint"):
            lab.setStyleSheet(f"color: {self.c['muted'].name()}; font-size: 12px;")
        line = self.c["edge"].name()
        from PySide6.QtWidgets import QFrame

        for fr in self.findChildren(QFrame):
            if fr.height() == 1 and "background" in fr.styleSheet():
                fr.setStyleSheet(f"background: {line};")


def _views_gpu() -> list:
    """For each open view: whether its reads are drawn on the GPU now."""
    from editbrowser.widgets import contig_view as cv

    out = []
    for w in QApplication.allWidgets():
        try:
            if isinstance(w, cv.ContigViewPanel):
                out.append(w.canvas.gpu_active())
        except RuntimeError:
            pass
    return out


def _unload_on() -> bool:
    from editbrowser.widgets import genome_browser_window as gbw

    return bool(QSettings().value(gbw._UNLOAD_KEY, True, type=bool))  # noqa: SLF001


def show_settings(owner: QWidget | None) -> SettingsWindow:
    """One Settings window; shown again in front if it is open."""
    for w in list(_OPEN):
        try:
            if w.isVisible():
                w.sync()
                w.raise_()
                w.activateWindow()
                return w
        except RuntimeError:
            pass
        _OPEN.remove(w)
    w = SettingsWindow(owner)
    w.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
    _OPEN.append(w)
    w.finished.connect(lambda _r, w=w: _OPEN.remove(w) if w in _OPEN else None)
    w.show()
    return w
