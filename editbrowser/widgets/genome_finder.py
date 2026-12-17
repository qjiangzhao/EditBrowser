"""Find a genome: a search box over every genome UCSC offers (``genome_catalog``),
shown in File › Open genome from the web under the Common genomes cards.

The list is read on a worker when the window opens (from the web cache after the
first time); typing filters it; a double-click (or Return) picks one."""

from __future__ import annotations

from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from editbrowser.backends import genome_catalog as gc

SHOWN = 200                      # results listed at most

_entries: list[gc.Entry] | None = None   # read once per run
_notes: list[str] = []
_loader = None                   # the last _Loader (kept: never destroyed running)


class _Loader(QThread):
    done = Signal(object, object)
    progressed = Signal(float)

    def __init__(self, refresh: bool = False) -> None:
        super().__init__()
        self.refresh = refresh

    def run(self) -> None:
        try:
            entries, notes = gc.load(progress=self.progressed.emit, refresh=self.refresh)
        except Exception as exc:  # noqa: BLE001 - shown under the box
            entries, notes = [], [str(exc) or type(exc).__name__]
        self.done.emit(entries, notes)


def slim_progress(parent: QWidget):
    """A thin bar in the app's progress look (as the progress windows), hidden.
    ``set_progress(bar, f)``: f in 0..1, below 0 a moving busy bar."""
    from PySide6.QtWidgets import QProgressBar

    from editbrowser.widgets import rail_style as rs

    bar = QProgressBar(parent)
    bar.setTextVisible(False)
    bar.setFixedHeight(4)
    bar.setRange(0, 0)
    bar.setStyleSheet(
        "QProgressBar { background: palette(midlight); border: none; border-radius: 2px; }"
        f"QProgressBar::chunk {{ background: {rs.ACCENT}; border-radius: 2px; }}")
    bar.hide()
    return bar


def set_progress(bar, f: float) -> None:
    if f < 0:
        bar.setRange(0, 0)
    else:
        if bar.maximum() != 1000:
            bar.setRange(0, 1000)
        bar.setValue(int(1000 * min(1.0, f)))
    bar.show()


def app_combo(parent: QWidget, like: QWidget | None = None):
    """The app's rounded white drop-down with a thin chevron (as in the side panel),
    sized like ``like`` (a field beside it) when given."""
    from editbrowser.widgets import rail_style as rs

    c = rs.combo(parent)
    c.setFont(parent.font())
    h = like.sizeHint().height() if like is not None else 0
    c.setFixedHeight(max(24, h))
    c.setStyleSheet(rs.RAIL_QSS[rs.RAIL_QSS.index("QComboBox#railCombo {"):]
                    .split("QScrollBar")[0])
    return c


def tick_box_qss() -> str:
    """The app's tick boxes for tree and table views. Any style sheet on a view
    makes Qt draw item tick boxes itself (black squares) unless they are set."""
    from editbrowser.ui.theme import item_view_checkbox_stylesheet

    q = item_view_checkbox_stylesheet()
    return q.replace("QListWidget::", "QTreeView::").replace("QTableWidget::",
                                                             "QTableView::")


def flat_view(view, row_h: int = 22) -> None:
    """A table or tree in the app's flat look: thin rounded frame, muted flat
    header, no grid, soft blue selection (as rail_style.flat_table)."""
    from editbrowser.widgets import rail_style as rs

    kind = type(view).__mro__[0].__name__
    for k in type(view).__mro__:
        if k.__module__.startswith("PySide6"):
            kind = k.__name__
            break
    m = rs.muted(view)
    if hasattr(view, "setShowGrid"):
        view.setShowGrid(False)
        view.verticalHeader().setDefaultSectionSize(row_h)
        head = view.horizontalHeader()
    else:
        head = view.header()
    view.setAlternatingRowColors(True)
    view.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
    head.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    head.setHighlightSections(False)
    hf = rs.small_font(view, 1.0)
    head.setFont(hf)
    view.setStyleSheet(
        f"{kind} {{ border: 1px solid palette(midlight); border-radius: 6px;"
        " background: palette(base); outline: 0; }"
        f"{kind}::item {{ padding: 0px 4px; border: none; }}"
        f"{kind}::item:selected {{ background: rgba(61,123,224,0.18);"
        " color: palette(text); }"
        f"QHeaderView {{ background: transparent; border: none; }}"
        f"QHeaderView::section {{ background: palette(base); color: {m}; border: none;"
        " border-bottom: 1px solid palette(midlight); padding: 3px 6px; }"
        "QTableCornerButton::section { background: transparent; border: none; }"
        + tick_box_qss())


class GenomeFinder(QWidget):
    picked = Signal(object)          # gc.Entry

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self.box = QLineEdit(self)
        self.box.setClearButtonEnabled(True)
        self.box.setPlaceholderText("Search all UCSC and GenArk genomes: a name, "
                                    "species, assembly or accession")
        self.box.setToolTip("Every genome of the UCSC Genome Browser and its GenArk "
                            "collection (about 55,000 assemblies). Try: zebrafish, "
                            "Arabidopsis, GRCm39, GCF_000001735.4")
        self.box.textChanged.connect(lambda _t: self._timer.start())
        lay.addWidget(self.box)
        self.status = QLabel("", self)
        self.status.setStyleSheet("color: #888; font-size: 11px;")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        self.bar = slim_progress(self)
        lay.addWidget(self.bar)
        self.results = QTreeWidget(self)
        self.results.setHeaderLabels(["Genome", "Species", "Assembly", "From"])
        self.results.setRootIsDecorated(False)
        self.results.setUniformRowHeights(True)
        self.results.setFixedHeight(180)
        self.results.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.results.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.results.setTextElideMode(Qt.TextElideMode.ElideRight)
        flat_view(self.results)
        head = self.results.header()
        head.setStretchLastSection(False)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Interactive)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Interactive)
        head.resizeSection(2, 120)
        head.resizeSection(3, 128)
        self.results.itemDoubleClicked.connect(lambda it, _c: self._pick(it))
        self.results.hide()
        lay.addWidget(self.results)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(150)
        self._timer.timeout.connect(self._search)
        if _entries is None:
            global _loader
            self.status.setText("Getting the list of genomes…")
            # one loader for the run, owned by no window: closing the window while
            # it reads must not destroy a running thread
            if _loader is None or not _loader.isRunning():
                _loader = _Loader()
                _loader.start()
            _loader.done.connect(self._loaded)
            _loader.progressed.connect(self._progress)
            set_progress(self.bar, -1)
        else:
            self._show_count()

    def _progress(self, f: float) -> None:
        try:
            set_progress(self.bar, f)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    # ------------------------------------------------------------------ list
    def _loaded(self, entries, notes) -> None:
        global _entries, _notes
        try:
            self.bar.hide()
            if entries:
                _entries, _notes = entries, list(notes)
            else:
                _notes = list(notes)
            self._show_count()
            self._search()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _show_count(self) -> None:
        if _entries:
            text = f"{len(_entries):,} genomes"
            if _notes:
                text += ". Not read: " + "; ".join(_notes)
            self.status.setText(text)
            self.status.setStyleSheet("color: #888; font-size: 11px;")
        else:
            self.status.setText("The list of genomes could not be read. "
                                + "; ".join(_notes))
            self.status.setStyleSheet("color: #c0392b; font-size: 11px;")

    def _search(self) -> None:
        try:
            text = self.box.text().strip()
            self.results.clear()
            if not text or not _entries:
                self.results.hide()
                if _entries is not None:
                    self._show_count()
                return
            hits = gc.search(_entries, text, limit=SHOWN + 1)
            items = []
            for e in hits[:SHOWN]:
                src = f"UCSC {e.key}" if e.source == "ucsc" else e.source_label()
                it = QTreeWidgetItem([e.name, e.scientific, e.assembly, src])
                it.setData(0, Qt.ItemDataRole.UserRole, e)
                tip = f"{e.title()}\n{e.detail()}\n\nDouble-click to open it"
                for c in range(4):
                    it.setToolTip(c, tip)
                if e.legacy:
                    for c in range(4):
                        it.setForeground(c, Qt.GlobalColor.gray)
                items.append(it)
            self.results.addTopLevelItems(items)
            more = len(hits) > SHOWN
            self.status.setText("No genome matches." if not hits else
                                f"{SHOWN}+ matches; type more to narrow them" if more
                                else f"{len(hits)} match{'es' if len(hits) > 1 else ''}"
                                     "; double-click one to open it")
            shown = not self.results.isHidden()
            self.results.setVisible(bool(hits))
            if hits:
                self.results.setCurrentItem(self.results.topLevelItem(0))
            if shown != bool(hits):
                QTimer.singleShot(0, self._fit_window)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _fit_window(self) -> None:
        try:
            w = self.window()
            if w.layout() is not None:
                w.layout().invalidate()
            if hasattr(w, "fit"):
                w.fit()
            else:
                w.adjustSize()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _pick(self, item: QTreeWidgetItem) -> None:
        e = item.data(0, Qt.ItemDataRole.UserRole)
        if e is not None:
            self.picked.emit(e)

    def has_focus(self) -> bool:
        return self.box.hasFocus() or self.results.hasFocus()

    def current(self) -> gc.Entry | None:
        it = self.results.currentItem()
        if it is None or self.results.isHidden() or not self.box.text().strip():
            return None
        return it.data(0, Qt.ItemDataRole.UserRole)


# --------------------------------------------------------------------------- favourites

FAV_KEY = "web/favourite_genomes"


def favourites() -> list[str]:
    from PySide6.QtCore import QSettings

    try:
        import json

        raw = QSettings().value(FAV_KEY, "")
        got = json.loads(raw) if raw else []
        return [str(x) for x in got if x]
    except Exception:  # noqa: BLE001
        return []


def set_favourite(key: str, on: bool) -> None:
    import json

    from PySide6.QtCore import QSettings

    fav = [k for k in favourites() if k != key]
    if on:
        fav.append(key)
    QSettings().setValue(FAV_KEY, json.dumps(fav))


# --------------------------------------------------------------------------- the window

from PySide6.QtCore import QAbstractTableModel, QModelIndex  # noqa: E402
from PySide6.QtWidgets import QHBoxLayout, QMenu, QTableView  # noqa: E402

from editbrowser.widgets.dialogs import Dialog  # noqa: E402

_COLS = ["", "Name", "Scientific name", "Organism", "Description", "From"]
STAR_ON, STAR_OFF = "★", "☆"


class _GenomeModel(QAbstractTableModel):
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.rows: list[gc.Entry] = []
        self.fav: set[str] = set(favourites())

    def set_rows(self, rows: list[gc.Entry]) -> None:
        self.beginResetModel()
        self.rows = rows
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()) -> int:  # noqa: N802, B008
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()) -> int:  # noqa: N802, B008
        return len(_COLS)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):  # noqa: N802
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return _COLS[section]
        return None

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        try:
            e = self.rows[index.row()]
        except IndexError:
            return None
        c = index.column()
        if role == Qt.ItemDataRole.DisplayRole:
            if c == 0:
                return STAR_ON if e.key in self.fav else STAR_OFF
            src = e.source_label()
            return [None, e.key, e.scientific, e.name, e.assembly,
                    src + (" (older)" if e.legacy else "")][c]
        if role == Qt.ItemDataRole.ForegroundRole:
            if c == 0 and e.key in self.fav:
                from PySide6.QtGui import QColor

                return QColor("#e08a1e")
            if e.legacy:
                return Qt.GlobalColor.gray
        if role == Qt.ItemDataRole.TextAlignmentRole and c == 0:
            return int(Qt.AlignmentFlag.AlignCenter)
        if role == Qt.ItemDataRole.ToolTipRole:
            if c == 0:
                return ("A favourite: listed under Favourites. Click to remove"
                        if e.key in self.fav else "Click to make it a favourite")
            return f"{e.title()}\n{e.detail()}\n\nDouble-click to open it"
        return None

    def toggle(self, row: int) -> None:
        e = self.rows[row]
        on = e.key not in self.fav
        set_favourite(e.key, on)
        (self.fav.add if on else self.fav.discard)(e.key)
        i = self.index(row, 0)
        self.dataChanged.emit(i, i)


LAST_GROUP_KEY = "web/genomes_last_group"   # the list picked last in Browse genomes


class AvailableGenomesDialog(Dialog):
    """Every genome UCSC offers, as a table to scroll or search: a group to show
    (Favourites, UCSC's browser genomes, a GenArk clade, all), a star per genome
    (favourites), double-click to open. ``picked`` is the genome to open."""

    def __init__(self, parent: QWidget | None = None, *, pick: str = "") -> None:
        """``pick``: the main button's text when a genome is chosen for something
        else than opening it (a Common genomes card, a link); no Add button then."""
        super().__init__(parent, "Browse online genomes",
                         subtitle="UCSC browser genomes, UCSC GenArk assemblies and "
                                  "Ensembl genomes", width=0)
        self._pick = pick
        self.picked: gc.Entry | None = None
        top = QHBoxLayout()
        self.search = QLineEdit(self)
        self.search.setClearButtonEnabled(True)
        self.search.setPlaceholderText("Search genomes: name, species, assembly or "
                                       "accession")
        self.search.textChanged.connect(lambda _t: self._timer.start())
        top.addWidget(self.search, 3)
        self.group = app_combo(self, self.search)
        self.group.setToolTip("Which genomes to list")
        self.group.currentIndexChanged.connect(lambda _i: self._refill())
        top.addWidget(self.group, 2)
        self.body.addLayout(top)
        self.status = QLabel("Getting the list of genomes…", self)
        self.status.setStyleSheet("color: #888; font-size: 11px;")
        self.body.addWidget(self.status)
        self.bar = slim_progress(self)
        self.body.addWidget(self.bar)
        self.model = _GenomeModel(self)
        self.table = QTableView(self)
        self.table.setModel(self.model)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().hide()
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        flat_view(self.table, 24)
        head = self.table.horizontalHeader()
        head.setHighlightSections(False)
        for c, w in enumerate((30, 150, 190, 170, 240, 130)):
            self.table.setColumnWidth(c, w)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
        head.setStretchLastSection(True)
        self.table.setMinimumSize(900, 440)
        self.table.clicked.connect(self._clicked)
        self.table.doubleClicked.connect(self._double)
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._menu)
        self.body.addWidget(self.table, 1)
        self.hint("☆ keeps a genome under Favourites.")
        if not pick:
            self.add_btn = self.button("Add to Common genomes", self._add_card, left=True)
        self.refresh_btn = self.button("Refresh lists", self._refresh, left=True)
        self.refresh_btn.setToolTip("Read the lists of genomes from UCSC and Ensembl "
                                    "again now (they are read again every week)")
        self.button("Cancel", self.reject)
        self.open_btn = self.button(pick or "Open", self._open, default=True)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(150)
        self._timer.timeout.connect(self._refill)
        if _entries is None:
            global _loader
            if _loader is None or not _loader.isRunning():
                _loader = _Loader()
                _loader.start()
            _loader.done.connect(self._loaded)
            _loader.progressed.connect(self._progress)
            set_progress(self.bar, -1)
        else:
            self._fill_groups()

    def _progress(self, f: float) -> None:
        try:
            set_progress(self.bar, f)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _refresh(self) -> None:
        global _loader
        try:
            if _loader is not None and _loader.isRunning():
                return
            _loader = _Loader(refresh=True)
            _loader.done.connect(self._loaded)
            _loader.progressed.connect(self._progress)
            self.refresh_btn.setEnabled(False)
            self.status.setText("Reading the lists of genomes again…")
            set_progress(self.bar, -1)
            _loader.start()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _loaded(self, entries, notes) -> None:
        global _entries, _notes
        try:
            self.bar.hide()
            if hasattr(self, "refresh_btn"):
                self.refresh_btn.setEnabled(True)
            if entries:
                _entries, _notes = entries, list(notes)
            else:
                _notes = list(notes)
            self._fill_groups()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _fill_groups(self) -> None:
        self.group.blockSignals(True)
        self.group.clear()
        for g in gc.groups(_entries or []):
            self.group.addItem(gc.group_label(g), g)
        # the list used last time (qian 2026-12-17); at first favourites when
        # there are some, else UCSC's own genomes
        from PySide6.QtCore import QSettings

        start = gc.FAVOURITES if favourites() else gc.UCSC_GROUP
        last = QSettings().value(LAST_GROUP_KEY, "")
        if last and self.group.findData(last) >= 0:
            start = last
        k = self.group.findData(start)
        self.group.setCurrentIndex(k if k >= 0 else 0)
        self.group.blockSignals(False)
        self._refill()

    def _refill(self) -> None:
        try:
            if not _entries:
                self.status.setText("The list of genomes could not be read. "
                                    + "; ".join(_notes))
                self.status.setStyleSheet("color: #c0392b; font-size: 11px;")
                return
            group = self.group.currentData() or gc.ALL
            from PySide6.QtCore import QSettings

            QSettings().setValue(LAST_GROUP_KEY, group)
            rows = gc.in_group(_entries, group, favourites())
            text = self.search.text().strip()
            if text:
                rows = gc.search(rows, text, limit=5000)
            self.model.fav = set(favourites())
            self.model.set_rows(rows)
            where = gc.group_label(group)
            if group == gc.FAVOURITES and not rows and not text:
                self.status.setText("No favourites yet: click ☆ beside a genome.")
            else:
                when = gc.lists_date()
                self.status.setText(f"{len(rows):,} genomes in {where}"
                                    + (f" matching “{text}”" if text else "")
                                    + (f"; lists read {when}" if when else "")
                                    + (". Not read: " + "; ".join(_notes) if _notes else ""))
            self.status.setStyleSheet("color: #888; font-size: 11px;")
            if rows:
                self.table.selectRow(0)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def current(self) -> gc.Entry | None:
        rows = self.table.selectionModel().selectedRows() if self.table.selectionModel() \
            else []
        if not rows:
            return None
        return self.model.rows[rows[0].row()]

    def _clicked(self, index) -> None:
        if index.column() == 0:
            self.model.toggle(index.row())

    def _double(self, index) -> None:
        if index.column() != 0:
            self._open()

    def _open(self) -> None:
        e = self.current()
        if e is None:
            return
        self.picked = e
        self.accept()

    def _menu(self, pos) -> None:
        try:
            index = self.table.indexAt(pos)
            if not index.isValid():
                return
            self.table.selectRow(index.row())
            e = self.model.rows[index.row()]
            # act after the menu has closed (Open closes this window; doing it
            # inside the menu's loop ends a macOS modal session early)
            m = QMenu(self)
            acts = {m.addAction(getattr(self, "_pick", "") or "Open"): self._open}
            fav = e.key in self.model.fav
            acts[m.addAction("Remove from favourites" if fav else "Add to favourites")] = \
                lambda r=index.row(): self.model.toggle(r)
            if not getattr(self, "_pick", ""):
                acts[m.addAction("Add to Common genomes")] = self._add_card
            act = m.exec(self.table.viewport().mapToGlobal(pos))
            m.deleteLater()
            if act in acts:
                QTimer.singleShot(0, acts[act])
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _add_card(self) -> None:
        try:
            e = self.current()
            if e is None:
                self.status.setText("Choose a genome in the list first.")
                return
            g = add_common_card(e)
            if g is None:
                self.status.setText(f"{e.title()} is already a card under Common "
                                    "genomes.")
            else:
                self.status.setText(f"Added {e.title()} to Common genomes (group "
                                    f"{g.group}).")
            self.status.setStyleSheet("color: #2e7d32; font-size: 11px;")
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self.status.setText(f"Could not add the genome: {exc}")
            self.status.setStyleSheet("color: #c0392b; font-size: 11px;")


def card_for(e: gc.Entry, g=None):
    """A Common genomes card (or ``g`` changed) for a catalogue genome: its name,
    label, genome, place to open at, an icon guessed from its name."""
    from editbrowser.widgets import common_genomes as cgm

    if g is None:
        g = cgm.new_genome(e.key if e.source != "ucsc" else "")
        # GenArk's clade gives the card's group (bacteria, fungi, ...)
        g.group = cgm.CLADE_GROUPS.get(e.group, g.group)
    g.name = (e.name.split(" (")[0] or e.key)[:30]
    if e.source == "ensembl":
        date = e.path.rsplit("/", 1)[-1].replace("_", "-")
        g.db, g.genome, g.assembly, g.position = "", e.genome_url, e.assembly, ""
        g.tracks = [(e.genes_url, f"Genes ({e.provider}, {date})")]
        g.label = e.assembly or e.key.split()[0]
        g.icon = cgm.icon_guess(" ".join((e.name, e.scientific))) or g.icon or "noto-dna"
        return g
    if e.source == "ucsc":
        g.db, g.genome, g.assembly = e.key, "", e.assembly
        g.position = e.default_pos
    else:
        g.db, g.genome, g.assembly, g.position = "", e.key, e.assembly, ""
    g.label = e.key
    g.icon = cgm.icon_guess(" ".join((e.name, e.scientific))) or g.icon or "noto-dna"
    return g


def add_common_card(e: gc.Entry):
    """A Common genomes card for a catalogue genome; the new card, or None when the
    genome already has one. Open Common genomes cards show it at once."""
    from PySide6.QtWidgets import QApplication

    from editbrowser.widgets import common_genomes as cgm

    g = card_for(e)
    items = cgm.genome_list()
    if any((x.db or x.genome) == (g.db or g.genome) for x in items):
        return None
    items.append(g)
    cgm.save_genome_list(items)
    # the Open genome from the web window behind: its cards were read before
    for w in QApplication.allWidgets():
        if isinstance(w, cgm.GenomeTiles):
            try:
                w.reload()
            except Exception:  # noqa: BLE001
                pass
    return g
