"""Sessions section of the navigator rail: store the current view, load a saved one.

Lists ``.rvgb`` sessions under Gene editor. Store / Load open the same dialogs as
File > Save Session… / Open Session…; clicking a name opens it in place of the
genome in front, a middle click opens it in a new tab, and its right-click menu
also opens it in a new window.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QActionGroup, QFont
from PySide6.QtWidgets import (
    QApplication,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.widgets.genome_navigator import (RAIL_FIELD_H, _fit_list_scroll, _flat_sort_style,
                                                 _ListRow, _palette_colors, _PixelScrollArea,
                                                 _search_icon, _small_font, rail_button_qss)

SESSION_LIST_ROWS = 30      # sessions shown before the list scrolls
SESSION_ROW_H = 36          # one session row: name, folder under it

SORT_RECENT, SORT_NAME, SORT_SAVED = "recent", "name", "saved"
SORT_CHOICES = (("Recent", SORT_RECENT), ("Name", SORT_NAME), ("Saved date", SORT_SAVED))


def session_tip_lines(path: Path) -> list[str]:
    """Info-window lines of a session file: its name, where it is, the genome and
    tracks it opens, and when it was last saved."""
    import time

    from editbrowser.backends import genome_tracks as gt

    path = Path(path)
    lines = [path.name, str(path)]
    try:
        data = gt.read_session(path)
    except Exception:  # noqa: BLE001 - a damaged file still gets its name and path
        data = None
    if data:
        ref = Path(data.get("reference") or "")
        from editbrowser.backends import web_sessions as wsx

        url = wsx.genome_url_of(path)
        if url:
            lines.append(f"Online genome: {url}")
        elif ref.name:
            lines.append(f"Genome: {ref.name}")
        n = len(data.get("tracks") or ())
        lines.append(f"Tracks: {n:,}")
    try:
        lines.append("Saved: " + time.strftime("%Y-%m-%d %H:%M",
                                               time.localtime(path.stat().st_mtime)))
    except OSError:
        pass
    lines.append("Click to open; middle-click: new tab; right-click: more")
    return lines


class SessionsPanel(QWidget):
    """New / Save / Load, then the ``.rvgb`` sessions: count + sort like Sequences,
    a filter, current session bold, and right-click to open elsewhere, rename or remove."""

    loadRequested = Signal(object)   # Path | None (None → pick a file)
    storeRequested = Signal(object)  # Path | None (None → pick a file)
    newRequested = Signal()          # a new blank tab: choose its genome there
    renamed = Signal(object, object)  # old Path, new Path
    # Path, "replace" | "tab" | "window": in place of the genome in front, in a new
    # tab, or in a window of its own
    openInRequested = Signal(object, str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        muted = _palette_colors(self)[2].name()
        self._muted = muted
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)

        actions = QHBoxLayout()
        actions.setContentsMargins(0, 0, 0, 0)
        actions.setSpacing(4)
        from editbrowser.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self)
        self.new = QPushButton("New", self)
        self._hints.bind(self.new, "New session",
                         "A new blank tab: choose its genome there, then add files",
                         compact=False)
        self.new.clicked.connect(self.newRequested)
        self.store = QPushButton("Save", self)
        self._hints.bind(self.store, "Save the session",
                         "The genome, tracks, view and bookmarks, as a session file "
                         "that IGV can open too",
                         compact=False)
        self.store.clicked.connect(lambda: self.storeRequested.emit(None))
        self.load = QPushButton("Open…", self)
        self._hints.bind(self.load, "Open a session",
                         "Open a saved session (.rvgb, or an IGV session .xml)",
                         compact=False)
        self.load.clicked.connect(lambda: self.loadRequested.emit(None))
        # the same buttons as the rest of the side panel: all alike, none in colour
        for b, name in ((self.new, "sessNew"), (self.store, "sessSave"),
                        (self.load, "sessLoad")):
            b.setObjectName(name)
            b.setStyleSheet(rail_button_qss(name, "QPushButton"))
        for b in (self.new, self.store, self.load):
            b.setAutoDefault(False)
            b.setDefault(False)
            b.setFixedHeight(RAIL_FIELD_H)
            b.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            actions.addWidget(b, 1)
        box.addLayout(actions)

        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter sessions…")
        self.filter.setFixedHeight(RAIL_FIELD_H)
        self.filter.setClearButtonEnabled(True)
        self.filter.addAction(_search_icon(muted), QLineEdit.ActionPosition.LeadingPosition)
        self.filter.textChanged.connect(lambda _t: self._rebuild())
        box.addWidget(self.filter)

        # kept for callers: the current session's name (the list shows it on top)
        self.current = QLabel("", self)
        self.current.hide()

        # same row as Sequences: "N sessions" on the left, Sort on the right
        small = _small_font(self.font())
        count_row = QHBoxLayout()
        count_row.setContentsMargins(0, 0, 0, 0)
        self.count = QLabel("", self)
        self.count.setFont(small)
        self.count.setStyleSheet(f"color: {muted};")
        count_row.addWidget(self.count)
        count_row.addStretch(1)
        self.sort = QToolButton(self)
        self.sort.setObjectName("sessOrderBtn")
        self.sort.setText("Sort: Recent ▾")
        _flat_sort_style(self.sort, muted, small)
        self._hints.bind(self.sort, "Order of the sessions")
        sort_menu = QMenu(self.sort)
        self._sort_group = QActionGroup(sort_menu)
        self._sort_group.setExclusive(True)
        self._sort_actions: dict[str, object] = {}
        self._sort_key = SORT_RECENT
        for label, key in SORT_CHOICES:
            act = sort_menu.addAction(label)
            act.setCheckable(True)
            act.setData(key)
            self._sort_group.addAction(act)
            self._sort_actions[key] = act
            if key == SORT_RECENT:
                act.setChecked(True)
        self._sort_group.triggered.connect(self._sort_picked)
        self.sort.setMenu(sort_menu)
        count_row.addWidget(self.sort)
        box.addLayout(count_row)
        list_body = QWidget(self)
        self._list = QVBoxLayout(list_body)
        self._list.setContentsMargins(0, 0, 0, 0)
        self._list.setSpacing(2)
        self._list.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.scroll = _PixelScrollArea(self)
        self.scroll.setWidget(list_body)
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.viewport().setAutoFillBackground(False)
        box.addWidget(self.scroll)
        self.empty = QLabel("No stored sessions yet. Save the current view, or open "
                            "a session file.", self)
        self.empty.setWordWrap(True)
        self.empty.setStyleSheet(f"color: {muted};")
        box.addWidget(self.empty)
        self._current_path: Path | None = None
        self._paths: list[Path] = []
        self._selected: list[Path] = []
        self.setFocusPolicy(Qt.FocusPolicy.ClickFocus)   # Delete removes the picked
        # the same list in every window and tab: any change to the recent sessions
        # (saved, opened, renamed, removed anywhere) refreshes this one too
        from editbrowser.widgets import genome_browser_window as gbw

        gbw.recent_sessions_hub().changed.connect(self._recent_changed)

    def refresh(self, current: Path | None = None,
                recent: list[Path] | None = None) -> None:
        """Update the current session and the session list."""
        from editbrowser.widgets import genome_browser_window as gbw

        from editbrowser.backends import web_sessions as wsx

        wsx.hide_earlier_auto_sessions()       # once: opened-not-saved ones leave the list
        self._current_path = Path(current) if current else None
        cur = self._current_path
        if cur is not None and gbw.is_working_session(cur):
            cur = None           # a genome opened on its own: no session loaded
        if cur is not None and cur.is_file():
            self.current.setText(f"Current: {cur.name}")
        else:
            self.current.clear()
        paths = list(recent) if recent is not None else gbw.recent_sessions()
        # only sessions that were saved or loaded, not a genome's own working file
        paths = [p for p in paths if not gbw.is_working_session(p)]
        paths = self._move_online_out_of_cache(paths, cur)
        # recent order with the current session first (Sort: Recent)
        shown: list[Path] = []
        if cur is not None and cur.is_file():
            shown.append(cur)
        for p in paths:
            if p not in shown and p.is_file():
                shown.append(p)
        self._paths = shown
        self._selected = [p for p in getattr(self, "_selected", []) if p in shown]
        self._rebuild()

    def _move_online_out_of_cache(self, paths: list[Path], cur: Path | None) -> list[Path]:
        """Online sessions an earlier version saved in the web cache go to the online
        sessions folder (clearing the cache must not take them); the list follows."""
        from editbrowser.backends import web_sessions as wsx
        from editbrowser.widgets import genome_browser_window as gbw

        out = []
        for p in paths:
            new = None
            if p != cur:
                try:
                    new = wsx.move_out_of_cache(p)
                except Exception:  # noqa: BLE001 - it stays where it is
                    new = None
            if new is not None:
                self._refreshing = True
                try:
                    gbw.rename_recent_session(p, new)
                finally:
                    self._refreshing = False
                out.append(new)
            else:
                out.append(p)
        return out

    def _recent_changed(self) -> None:
        if not getattr(self, "_refreshing", False):
            self.refresh(self._current_path)

    def _sort_picked(self, action) -> None:
        key = str(action.data() or SORT_RECENT)
        self._sort_key = key if key in self._sort_actions else SORT_RECENT
        act = self._sort_actions.get(self._sort_key)
        if act is not None:
            act.setChecked(True)
        label = dict((k, t) for t, k in SORT_CHOICES).get(self._sort_key, "Recent")
        self.sort.setText(f"Sort: {label} ▾")
        self._rebuild()

    def set_sort(self, key: str) -> None:
        """Pick a sort from code (tests / callers); same keys as the Sort menu."""
        act = self._sort_actions.get(key) or self._sort_actions.get(SORT_RECENT)
        if act is not None:
            self._sort_picked(act)

    def _rebuild(self) -> None:
        while self._list.count():
            w = self._list.takeAt(0).widget()
            if w is not None:
                w.hide()          # off screen now, not only once Qt deletes it
                w.deleteLater()
        q = self.filter.text().strip().lower()
        rows = self._shown_paths()
        row_h = SESSION_ROW_H
        from editbrowser.backends import web_sessions as wsx

        online = {p for p in rows if wsx.is_online_session(p)}
        headed = bool(online)          # only local ones: no headings (as before)
        n_heads = 0
        for i, path in enumerate(rows):
            if headed and (i == 0 or (path in online and rows[i - 1] not in online)):
                head = QLabel("Online, genome from the web" if path in online
                              else "Local, genome on this computer", self.scroll.widget())
                head.setObjectName("sessGroup")
                f = _small_font(self.font())
                f.setBold(True)
                head.setFont(f)
                head.setStyleSheet(f"color: {self._muted}; padding: 4px 2px 0px 2px;")
                self._list.addWidget(head)
                n_heads += 1
            row = _ListRow(path.name, str(path.parent), name_first=True,
                           show_note=False, tip_delay_ms=0, parent=self.scroll.widget())
            if path in online:
                row.title.setText("🌐 " + row.title.full_text())
            if path == self._current_path:
                row.setProperty("current", True)        # its name stays bold
                # bold only, no blue tint: the row style tints a "current" row (the
                # Curate list's clicked gene), which is not meant for this list
                row.setStyleSheet("QFrame#navRow { border-radius: 6px; }"
                                  "QFrame#navRow:hover { background: palette(alternate-base); }")
            else:
                # only the session open now is in bold
                tf = row.title.font()
                tf.setWeight(QFont.Weight.Normal)
                row.title.setFont(tf)
            # the rounded info window: name, full path, genome, tracks, when saved
            self._hints.bind(row, *session_tip_lines(path), compact=False)
            if path in self._selected:
                # picked with Cmd / Shift for Remove from list
                row.setStyleSheet(
                    "QFrame#navRow { border-radius: 6px; background: rgba(61,123,224,0.16); }")
                row.setProperty("selected", True)
            row.clicked.connect(lambda p=path: self._row_clicked(p))
            row.middleClicked.connect(lambda p=path: self.openInRequested.emit(p, "tab"))
            row.menuRequested.connect(lambda pos, p=path: self._row_menu(p, pos))
            self._list.addWidget(row)
            row_h = max(row_h, row.sizeHint().height())
        _fit_list_scroll(self.scroll, len(rows) + (n_heads + 1) // 2,
                         row_h + self._list.spacing(), max_rows=SESSION_LIST_ROWS)
        n = len(self._paths)
        if n < 1:
            self.count.setText("")
        elif q:
            self.count.setText(f"{len(rows):,} of {n:,} sessions")
        elif n == 1:
            self.count.setText("1 session")
        else:
            self.count.setText(f"{n:,} sessions")
        self.empty.setText("Nothing matches." if q and not rows else
                           "No stored sessions yet. Save the current view, or open "
                           "a session file.")
        self.empty.setVisible(not rows)

    def _row_clicked(self, path: Path) -> None:
        """A click opens the session; Cmd / Ctrl-click picks it (or drops it) and
        Shift-click picks the range, for Remove from list (Delete key or menu)."""
        mods = QApplication.keyboardModifiers()
        rows = self._shown_paths()
        if mods & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier):
            self.select_sessions([p for p in self._selected if p != path]
                                 if path in self._selected else self._selected + [path])
            self._anchor = path
        elif mods & Qt.KeyboardModifier.ShiftModifier and path in rows:
            # the range from the last picked (or clicked) session, else from the top
            anchor = getattr(self, "_anchor", None)
            if anchor not in rows:
                anchor = self._selected[-1] if self._selected else rows[0]
                self._anchor = anchor
            a = rows.index(anchor)
            b = rows.index(path)
            self.select_sessions(rows[min(a, b):max(a, b) + 1])
        else:
            self._anchor = path
            if self._selected:
                self.select_sessions([])
            self.loadRequested.emit(path)
            return
        self.setFocus(Qt.FocusReason.MouseFocusReason)

    def _ordered_paths(self) -> list[Path]:
        """Paths in the active Sort order (Recent keeps current first)."""
        paths = list(self._paths)
        key = getattr(self, "_sort_key", SORT_RECENT) or SORT_RECENT
        if key == SORT_NAME:
            return sorted(paths, key=lambda p: p.name.lower())
        if key == SORT_SAVED:
            def _mtime(p: Path) -> float:
                try:
                    return p.stat().st_mtime
                except OSError:
                    return 0.0
            return sorted(paths, key=_mtime, reverse=True)
        return paths

    def _shown_paths(self) -> list[Path]:
        """Local sessions first, then online ones (their genome is a web address)."""
        from editbrowser.backends import web_sessions as wsx

        q = self.filter.text().strip().lower()
        rows = [p for p in self._ordered_paths() if not q or q in str(p).lower()]
        local = [p for p in rows if not wsx.is_online_session(p)]
        return local + [p for p in rows if p not in local]

    def select_sessions(self, paths: list[Path]) -> None:
        self._selected = [Path(p) for p in paths]
        self._rebuild()

    def keyPressEvent(self, event) -> None:  # noqa: N802
        if event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and self._selected:
            self.remove_sessions(list(self._selected))
            event.accept()
            return
        if event.key() == Qt.Key.Key_Escape and self._selected:
            self.select_sessions([])
            event.accept()
            return
        super().keyPressEvent(event)

    def _row_menu(self, path: Path, pos) -> None:
        """Right-click on a recent session: where to open it, rename, remove (all the
        picked sessions when it is one of several picked)."""
        if path in self._selected and len(self._selected) > 1:
            picked = list(self._selected)
            menu = QMenu(self)
            menu.addAction(f"Remove {len(picked)} sessions from list",
                           lambda: self.remove_sessions(picked))
            menu.exec(pos)
            return
        self.session_menu(path, more=True).exec(pos)

    def session_menu(self, path: Path, more: bool = False) -> QMenu:
        menu = QMenu(self)
        menu.addAction("Open", lambda: self.openInRequested.emit(path, "replace"))
        menu.addAction("Open in new tab", lambda: self.openInRequested.emit(path, "tab"))
        # sides show one genome only: another genome goes to a window of its own
        # (qian 2026-12-16; was Open to split window)
        menu.addAction("Open in new window",
                       lambda: self.openInRequested.emit(path, "window"))
        if more:
            menu.addSeparator()
            import platform as _platform

            from editbrowser.ui.platform import reveal_in_file_manager

            reveal = ("Reveal in Finder" if _platform.system() == "Darwin"
                      else "Show in Explorer" if _platform.system() == "Windows"
                      else "Show in File Manager")
            menu.addAction(reveal, lambda: reveal_in_file_manager(Path(path)))
            menu.addAction("Copy file path",
                           lambda: QApplication.clipboard().setText(str(path)))
            menu.addSeparator()
            menu.addAction("Rename…", lambda: self.rename_session(path))
            menu.addAction("Remove from list", lambda: self.remove_session(path))
        return menu

    def remove_session(self, path: Path) -> None:
        """Off the recent list; the file stays where it is."""
        self.remove_sessions([path])

    def remove_sessions(self, paths: list[Path]) -> None:
        """Several sessions off the recent list at once; the files stay."""
        from editbrowser.widgets import genome_browser_window as gbw

        for p in paths:
            gbw.forget_session(Path(p))
        self._selected = []
        self.refresh(self._current_path)

    def rename_session(self, path: Path, name: str | None = None) -> Path | None:
        """Rename the session file (in its folder); the recent list follows."""
        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets import genome_browser_window as gbw

        path = Path(path)
        if name is None:
            stem = path.name[:-len(gt.SESSION_SUFFIX)] if path.name.endswith(
                gt.SESSION_SUFFIX) else path.stem
            from editbrowser.widgets.dialogs import ask_text

            name, ok = ask_text(self, "Rename session", "Name", stem, width=480)
            if not ok:
                return None
        name = (name or "").strip()
        if not name or "/" in name or "\\" in name:
            return None
        keep = path.suffix if path.suffix.lower() == gt.IGV_SESSION_SUFFIX \
            else gt.SESSION_SUFFIX
        if not name.lower().endswith(keep.lower()):
            name += keep
        target = path.with_name(name)
        if target == path:
            return None
        if target.exists():
            QMessageBox.warning(self, "Rename session",
                                f"A session named {target.name} already exists.")
            return None
        try:
            path.rename(target)
        except OSError as exc:
            QMessageBox.warning(self, "Rename session", f"Could not rename the session.\n\n{exc}")
            return None
        gbw.rename_recent_session(path, target)
        if self._current_path == path:
            self._current_path = target
        self.renamed.emit(path, target)
        self.refresh(self._current_path)
        return target
