"""Curation report window (Curation > Report…, and Report… in History; qian 2026-11-25).

Every recorded change of the team copy, one row per change to a transcript, read two
ways: by transcript (gene -> transcript -> its changes, oldest first) or by position
(chromosome, then start). A row shows when, who, where (the part that changed), what,
before, after and its note. Under the list, the selected gene before and after: as the
team started vs now, or just before vs just after the selected change. Export writes
the rows shown as a table (.tsv) or as a web page with a picture for each gene (.html).

Read only: nothing here writes to the copy or the shared database. The data comes from
``genome_vcs.report``.
"""

from __future__ import annotations

import logging
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QBrush, QColor, QFont, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QScrollArea,
    QSplitter,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genome_vcs import report as rp
from editbrowser.widgets import rail_style as rs

log = logging.getLogger(__name__)

BY_TRANSCRIPT, BY_POSITION = 0, 1
START_NOW, THIS_CHANGE = 0, 1
_ROLE = Qt.ItemDataRole.UserRole

TX_HEAD = ("Gene / transcript / change", "When", "Who", "Where", "Before", "After", "Note")
POS_HEAD = ("Where", "Gene", "Transcript", "Change", "When", "Who", "Before", "After",
            "Note")


def _safe(fn):
    """Qt slots must never raise (PySide 6.12 crashes): log instead."""
    def run(*a, **k):
        try:
            return fn(*a, **k)
        except Exception:                 # noqa: BLE001
            log.exception("curation report")
            return None
    run.__name__ = getattr(fn, "__name__", "slot")
    return run


def _colour(key: str, fallback: str) -> QColor:
    try:
        from editbrowser.ui import palette

        got = palette.get(key)
        return QColor(got) if isinstance(got, str) else QColor(fallback)
    except Exception:                     # noqa: BLE001
        return QColor(fallback)


def _when(iso: str) -> str:
    from editbrowser.widgets.team_ui import _when as when

    return when(iso)


# ------------------------------------------------------------ before / after picture


class GeneCompareView(QWidget):
    """One gene, each transcript twice: before (grey) and after (strand colour).
    Exon bases the change added are underlined teal; bases it removed are hatched red
    on the before row (with a shape as well as a colour, for colour-blind eyes). The
    selected transcript's name is bold. Hover a part for its coordinates."""

    ROW_H = 18
    GAP = 10
    LEFT = 170
    TOP = 24

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.gene = ""
        self.focus = ""
        self.labels = ("Start", "Now")
        self.rows: list[tuple[str, dict | None, dict | None]] = []
        self.lo, self.hi = 0, 1
        self.empty = "Pick a change to see the gene before and after."
        self.setMouseTracking(True)
        self.setMinimumHeight(80)

    def set_gene(self, gene: str, before: str | None, after: str | None,
                 labels: tuple[str, str], focus: str = "") -> None:
        self.gene, self.labels, self.focus = gene, labels, focus
        self.rows = rp._pair_rows(rp.model_of(before), rp.model_of(after))
        parts = [p for _t, a, b in self.rows for m in (a, b) if m for p in m["exons"]]
        if parts:
            lo, hi = min(p[0] for p in parts), max(p[1] for p in parts)
            pad = max(1, (hi - lo) // 40)
            self.lo, self.hi = lo - pad, hi + pad
        self.updateGeometry()
        self.setMinimumHeight(self.sizeHint().height())
        self.update()

    def clear(self, text: str = "") -> None:
        self.gene, self.rows = "", []
        if text:
            self.empty = text
        self.setMinimumHeight(80)
        self.update()

    def sizeHint(self) -> QSize:  # noqa: N802
        return QSize(600, max(80, self.TOP + len(self.rows) * (2 * self.ROW_H + self.GAP)
                              + 8))

    def x(self, pos: float) -> float:
        w = max(10, self.width() - self.LEFT - 14)
        return self.LEFT + (pos - self.lo) / max(1, self.hi - self.lo) * w

    def _row_y(self, i: int, k: int) -> float:
        return self.TOP + i * (2 * self.ROW_H + self.GAP) + k * self.ROW_H

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        try:
            self._paint(p)
        except Exception:                 # noqa: BLE001 - never raise in paint
            log.exception("compare paint")
        finally:
            p.end()

    def _paint(self, p: QPainter) -> None:
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        muted = QColor(rs.muted(self))
        small = rs.small_font(self)
        p.setFont(small)
        if not self.rows:
            p.setPen(muted)
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, self.empty)
            return
        # axis: ticks with positions, faint lines down
        line = QColor(muted)
        line.setAlpha(50)
        for t in rp._ticks(self.lo, self.hi, max(2, (self.width() - self.LEFT) // 110)):
            xx = self.x(t)
            p.setPen(QPen(line, 1))
            p.drawLine(QPointF(xx, 16), QPointF(xx, self.height() - 4))
            p.setPen(muted)
            p.drawText(QRectF(xx - 50, 0, 100, 14), Qt.AlignmentFlag.AlignCenter, f"{t:,}")
        grey = QColor("#9aa0a6")
        gained = _colour("match", "#00a6a6")
        lost = _colour("problem", "#d7191c")
        bold = QFont(small)
        bold.setBold(True)
        for i, (tid, a, b) in enumerate(self.rows):
            for k, m in enumerate((a, b)):
                y = self._row_y(i, k)
                name = f"{tid} ({self.labels[k]})"
                p.setFont(bold if tid == self.focus else small)
                p.setPen(muted if k == 0 else self.palette().color(self.foregroundRole()))
                fm = p.fontMetrics()
                p.drawText(QRectF(4, y, self.LEFT - 10, self.ROW_H),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                           fm.elidedText(name, Qt.TextElideMode.ElideMiddle, self.LEFT - 12))
                p.setFont(small)
                if m is None:
                    p.setPen(muted)
                    other = b if k == 0 else a
                    x0 = self.x(other["start"]) if other else self.LEFT
                    p.drawText(QRectF(x0, y, 200, self.ROW_H),
                               Qt.AlignmentFlag.AlignVCenter,
                               "not there yet" if k == 0 else "removed")
                    continue
                col = grey if k == 0 else _colour(
                    "gene_rev" if m["strand"] == "-" else "gene_fwd",
                    "#3f7fbf" if m["strand"] == "-" else "#d9a21b")
                ex = m["exons"]
                mid = y + self.ROW_H / 2
                p.setPen(QPen(col, 1))
                p.drawLine(QPointF(self.x(ex[0][0]), mid), QPointF(self.x(ex[-1][1]), mid))
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(col)
                for s, e in ex:
                    p.drawRect(self._box(s, e, y + 5, self.ROW_H - 10))
                for s, e in rp._clip(m["cds"], ex):
                    p.drawRect(self._box(s, e, y + 2, self.ROW_H - 4))
            # what changed: gained bases under the after row, lost ones hatched on before
            got, gone = rp.changed_bases(a, b)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(gained)
            for s, e in got:
                p.drawRect(self._box(s, e, self._row_y(i, 1) + self.ROW_H - 2, 3, 2.0))
            for s, e in gone:
                r = self._box(s, e, self._row_y(i, 0) + 1, self.ROW_H - 2, 2.0)
                p.setBrush(QBrush(lost, Qt.BrushStyle.BDiagPattern))
                p.setPen(QPen(lost, 1))
                p.drawRect(r)
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(gained)

    def _box(self, s: int, e: int, y: float, h: float, least: float = 1.0) -> QRectF:
        x0, x1 = self.x(s - 0.5), self.x(e + 0.5)
        return QRectF(x0, y, max(least, x1 - x0), h)

    def tip_at(self, pos) -> str:
        for i, (tid, a, b) in enumerate(self.rows):
            for k, m in enumerate((a, b)):
                y = self._row_y(i, k)
                if not (y <= pos.y() < y + self.ROW_H) or m is None:
                    continue
                for n, (s, e) in enumerate(m["exons"]):
                    if self.x(s - 0.5) - 2 <= pos.x() <= self.x(e + 0.5) + 2:
                        num = n + 1 if m["strand"] != "-" else len(m["exons"]) - n
                        return (f"{tid} ({self.labels[k]})\nExon {num}: {s:,}-{e:,} "
                                f"({e - s + 1:,} bp)")
                if pos.x() >= self.LEFT:
                    cds = m["cds"]
                    more = (f"\nCDS {cds[0][0]:,}-{cds[-1][1]:,}" if cds else "")
                    return (f"{tid} ({self.labels[k]})\n{m['start']:,}-{m['end']:,}, "
                            f"{len(m['exons'])} exons" + more
                            + (f"\n{m['status']}" if m["status"] else ""))
        return ""

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        try:
            self.setToolTip(self.tip_at(event.position()))
        except Exception:                 # noqa: BLE001
            log.exception("compare tip")


def _legend(parent: QWidget) -> QLabel:
    gained = _colour("match", "#00a6a6").name()
    lost = _colour("problem", "#d7191c").name()
    lab = QLabel(
        f"<span style='color:#9aa0a6'>■</span> before &nbsp;&nbsp; "
        f"<span style='color:{_colour('gene_fwd', '#d9a21b').name()}'>■</span>"
        f"<span style='color:{_colour('gene_rev', '#3f7fbf').name()}'>■</span> after "
        f"(+ / − strand) &nbsp;&nbsp; <span style='color:{gained}'>▁</span> exon bases "
        f"added &nbsp;&nbsp; <span style='color:{lost}'>▨</span> exon bases removed "
        "&nbsp;&nbsp; thick: CDS", parent)
    lab.setFont(rs.small_font(parent))
    lab.setStyleSheet(f"color: {rs.muted(parent)};")
    return lab


def _fit_combo(c) -> None:
    """Wide enough for its longest item (the rail combo elides otherwise)."""
    fm = c.fontMetrics()
    longest = max((fm.horizontalAdvance(c.itemText(i)) for i in range(c.count())),
                  default=60)
    c.setMinimumWidth(min(340, longest + 72))


# ---------------------------------------------------------------------- the window


class ReportDialog(QDialog):
    """The curation report of ``repo`` (its current branch and unsaved edits).
    ``gene``: start with the search set to it. ``go_to(gene, transcript)`` shows a
    gene in the browser."""

    def __init__(self, parent, repo, gene: str | None = None, go_to=None,
                 ref: str | None = None) -> None:
        super().__init__(parent)
        from editbrowser.widgets import team_live as tl

        self.repo, self.go_to = repo, go_to
        self.setWindowTitle("Curation report")
        self.resize(1080, 760)
        from editbrowser.ui.busy_cursor import busy_cursor
        QApplication.setOverrideCursor(busy_cursor())
        try:
            self.full = rp.build(repo, ref=ref)
        finally:
            QApplication.restoreOverrideCursor()
        self.shown = self.full
        body, foot, c = tl._help_frame(self, "Curation report", self._sub(self.full))
        # search, view and filters on one line
        bar = QHBoxLayout()
        bar.setSpacing(8)
        self.search = QLineEdit(self)
        self.search.setPlaceholderText("Search gene, transcript, person, position…")
        self.search.setClearButtonEnabled(True)
        try:
            from editbrowser.widgets.genome_navigator import RAIL_FIELD_H, _search_icon

            self.search.setFixedHeight(RAIL_FIELD_H)
            self.search.addAction(_search_icon(rs.muted(self)),
                                  QLineEdit.ActionPosition.LeadingPosition)
        except Exception:                 # noqa: BLE001 - a plain box then
            pass
        bar.addWidget(self.search, 1)
        self.mode = rs.combo(self)
        self.mode.addItems(["By transcript", "By position"])
        self.mode.setToolTip("By transcript: gene, then transcript, then its changes.\n"
                             "By position: every change by chromosome and start.")
        self.who = rs.combo(self)
        self.who.addItems(["Everyone"] + self.full.summary()["people"])
        self.kind = rs.combo(self)
        present = {r.kind for r in self.full.rows}
        self.kind.addItems(["All changes"] + [k for k in rp.KINDS if k in present])
        for w in (self.mode, self.who, self.kind):
            _fit_combo(w)
            bar.addWidget(w)
        body.addLayout(bar)
        self.count = rs.note("", self, wrap=False)
        body.addWidget(self.count)

        split = QSplitter(Qt.Orientation.Vertical, self)
        split.setChildrenCollapsible(False)
        self.tree = QTreeWidget(self)
        self.tree.setUniformRowHeights(True)
        self.tree.setAlternatingRowColors(True)
        self.tree.setFont(rs.small_font(self))
        self.tree.header().setFont(rs.small_font(self, 2.5))
        self.tree.header().setDefaultAlignment(Qt.AlignmentFlag.AlignLeft)
        self.tree.setStyleSheet(
            "QTreeWidget { border: 1px solid palette(midlight); border-radius: 8px;"
            " background: palette(base); outline: 0; show-decoration-selected: 0; }"
            "QTreeWidget::item:selected { background: rgba(61,123,224,0.18);"
            " color: palette(text); }"
            "QTreeWidget::branch:selected { background: transparent; }"
            f"QHeaderView::section {{ background: transparent; color: {rs.muted(self)};"
            " border: none; border-bottom: 1px solid palette(midlight); padding: 2px 4px; }")
        split.addWidget(self.tree)

        lower = QWidget(self)
        lv = QVBoxLayout(lower)
        lv.setContentsMargins(0, 6, 0, 0)
        lv.setSpacing(4)
        head = QHBoxLayout()
        self.view_title = rs.subhead("Before and after", lower)
        head.addWidget(self.view_title)
        head.addStretch(1)
        self.compare = rs.combo(lower)
        self.compare.addItems(["As the team started → now",
                               "Just before → just after this change"])
        self.compare.setToolTip("Which two versions of the gene to draw")
        _fit_combo(self.compare)
        head.addWidget(self.compare)
        lv.addLayout(head)
        self.view = GeneCompareView(lower)
        self.scroll = QScrollArea(lower)
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.scroll.setWidget(self.view)
        lv.addWidget(self.scroll, 1)
        lv.addWidget(_legend(lower))
        split.addWidget(lower)
        split.setSizes([430, 260])
        body.addWidget(split, 1)

        self.go = tl._help_button("Go to gene", self, c)
        self.go.setToolTip("Show the selected gene in the browser (or double-click a row)")
        self.export = tl._help_button("Export…", self, c)
        self.export.setToolTip("Save the changes shown (search and filters apply) as a "
                               "table (.tsv) or as a web page with a picture of each "
                               "gene before and after (.html)")
        self.close_btn = tl._help_button("Close", self, c)
        self.close_btn.clicked.connect(self.accept)
        foot.addWidget(self.go)
        foot.addWidget(self.export)
        foot.addStretch(1)
        foot.addWidget(self.close_btn)
        self.go.setEnabled(go_to is not None)

        self.search.textChanged.connect(_safe(lambda _t: self._refilter()))
        for w in (self.mode, self.who, self.kind):
            w.currentIndexChanged.connect(_safe(lambda _i: self._refilter()))
        self.compare.currentIndexChanged.connect(_safe(lambda _i: self._show()))
        self.tree.currentItemChanged.connect(_safe(lambda *_a: self._show()))
        self.tree.itemDoubleClicked.connect(_safe(lambda *_a: self._go()))
        self.go.clicked.connect(_safe(lambda *_a: self._go()))
        self.export.clicked.connect(_safe(lambda *_a: self._export()))
        if gene:
            self.search.setText(gene)     # fills the list through _refilter
        else:
            self._refilter()
        self.tree.setFocus()

    # text -------------------------------------------------------------------

    @staticmethod
    def _sub(rep: rp.Report) -> str:
        s = rep.summary()
        if not s["rows"]:
            return "No changes recorded yet: the genes are as the team started."
        people = ", ".join(s["people"]) or "-"
        return (f"{s['rows']:,} changes to {s['transcripts']:,} transcripts in "
                f"{s['genes']:,} genes, by {people}, since {rp._day(rep.first)}. "
                "Pick a row to see the gene before and after.")

    def _count_text(self) -> str:
        s = self.shown.summary()
        if not s["rows"]:
            return "No changes match." if self.full.rows else ""
        kinds = ", ".join(f"{k} {n:,}" for k, n in sorted(
            s["kinds"].items(), key=lambda kv: -kv[1]))
        return f"{s['rows']:,} changes; {s['genes']:,} genes; {kinds}"

    # the list ---------------------------------------------------------------

    def _refilter(self) -> None:
        who = self.who.currentText() if self.who.currentIndex() > 0 else ""
        kind = self.kind.currentText() if self.kind.currentIndex() > 0 else ""
        self.shown = self.full.filtered(self.search.text(), who, kind)
        self.count.setText(self._count_text())
        self._fill()

    def _cells(self, r: rp.Row, by_pos: bool) -> list[str]:
        note = r.note + (" (merged at Sync)" if r.sync else "")
        when = _when(r.time) if r.commit != rp.NOT_SAVED else "Not saved yet"
        if by_pos:
            return [r.where, r.gene, r.transcript, r.what, when, r.who, r.before, r.after,
                    note]
        return [r.what, when, r.who, r.where, r.before, r.after, note]

    def _item(self, cells: list[str], data) -> QTreeWidgetItem:
        it = QTreeWidgetItem([str(x) for x in cells])
        it.setData(0, _ROLE, data)
        for col, text in enumerate(cells):
            if text and len(str(text)) > 40:
                it.setToolTip(col, str(text))
        return it

    def _fill(self) -> None:
        by_pos = self.mode.currentIndex() == BY_POSITION
        keep = self._selected()
        self.tree.setUpdatesEnabled(False)
        try:
            self.tree.clear()
            heads = POS_HEAD if by_pos else TX_HEAD
            self.tree.setColumnCount(len(heads))
            self.tree.setHeaderLabels(list(heads))
            self.tree.setRootIsDecorated(not by_pos)
            self.rows = []
            grey = QColor(rs.muted(self))
            if by_pos:
                items = []
                for r in self.shown.by_position():
                    self.rows.append(r)
                    items.append(self._item(self._cells(r, True), ("row", len(self.rows) - 1)))
                self.tree.addTopLevelItems(items)
            else:
                bold = QFont(self.tree.font())
                bold.setBold(True)
                tree = self.shown.by_transcript()
                for g, txs in tree:
                    seqid, s, e, strand = self.full.place_of(g)
                    n = sum(len(x) for _t, x in txs)
                    gi = self._item([g, "", "", f"{seqid}:{s:,}-{e:,} ({strand})" if seqid
                                     else "", "", "", f"{n} change{'s' if n != 1 else ''}"],
                                    ("gene", g))
                    gi.setFont(0, bold)
                    gi.setForeground(6, grey)
                    for t, rows in txs:
                        parent = gi
                        if t:
                            ti = self._item([t, "", "", "", "", "", f"{len(rows)} change"
                                             + ("s" if len(rows) != 1 else "")], ("tx", g, t))
                            ti.setForeground(6, grey)
                            gi.addChild(ti)
                            parent = ti
                        for r in rows:
                            self.rows.append(r)
                            parent.addChild(self._item(self._cells(r, False),
                                                       ("row", len(self.rows) - 1)))
                    self.tree.addTopLevelItem(gi)
                if len(tree) <= 30:
                    self.tree.expandAll()
                else:
                    for i in range(self.tree.topLevelItemCount()):
                        self.tree.topLevelItem(i).setExpanded(False)
            head = self.tree.header()
            head.setStretchLastSection(True)
            for col in range(len(heads)):
                self.tree.resizeColumnToContents(col)
                if self.tree.columnWidth(col) > 260:
                    self.tree.setColumnWidth(col, 260)
            head.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        finally:
            self.tree.setUpdatesEnabled(True)
        self._reselect(keep)
        if self.tree.currentItem() is None and self.tree.topLevelItemCount():
            self.tree.setCurrentItem(self.tree.topLevelItem(0))
        self._show()

    def _selected(self) -> tuple[str, str, int] | None:
        """(gene, transcript, row) of the current item, to find it again."""
        it = self.tree.currentItem()
        data = it.data(0, _ROLE) if it is not None else None
        if not data:
            return None
        if data[0] == "row" and 0 <= data[1] < len(self.rows):
            r = self.rows[data[1]]
            return (r.gene, r.transcript, id(r))
        if data[0] == "tx":
            return (data[1], data[2], 0)
        return (data[1], "", 0)

    def _reselect(self, keep) -> None:
        if not keep:
            return
        gene, tx, rid = keep
        best = None
        stack = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        while stack:
            it = stack.pop(0)
            data = it.data(0, _ROLE)
            if data and data[0] == "row" and id(self.rows[data[1]]) == rid:
                best = it
                break
            if best is None and data and data[0] == "gene" and data[1] == gene:
                best = it
            stack += [it.child(k) for k in range(it.childCount())]
        if best is not None:
            self.tree.setCurrentItem(best)

    def current(self) -> tuple[str, str, rp.Row | None]:
        """The selected gene, transcript and change ("" / None when not one)."""
        it = self.tree.currentItem()
        data = it.data(0, _ROLE) if it is not None else None
        if not data:
            return "", "", None
        if data[0] == "row":
            r = self.rows[data[1]]
            return r.gene, r.transcript, r
        if data[0] == "tx":
            return data[1], data[2], None
        return data[1], "", None

    # the picture -------------------------------------------------------------

    def _show(self) -> None:
        gene, tx, row = self.current()
        self.go.setEnabled(self.go_to is not None and bool(gene))
        trail = self.full.genes.get(gene) if gene else None
        if trail is None:
            self.view_title.setText("Before and after")
            self.view.clear("No picture: this change is not to the gene model."
                            if gene else "Pick a change to see the gene before and after.")
            return
        if self.compare.currentIndex() == THIS_CHANGE:
            step = None
            if row is not None:
                step = next((s for s in trail.steps if s[0] == row.commit), None)
            if step is None:
                step = trail.steps[-1] if trail.steps else None
            if step is not None:
                cid, when, who, a, b = step
                saved = cid != rp.NOT_SAVED
                stamp = _when(when) if saved else "not saved yet"
                self.view_title.setText(f"{gene}: the change by {who or 'someone'}, {stamp}")
                self.view.set_gene(gene, a, b, ("Before", "After"), tx)
                if rp.model_of(a) == rp.model_of(b):
                    self.view_title.setText(self.view_title.text()
                                            + " (the model itself did not change)")
                return
        self.view_title.setText(f"{gene}: as the team started and now")
        self.view.set_gene(gene, trail.start, trail.now, ("Start", "Now"), tx)

    # buttons -----------------------------------------------------------------

    def _go(self) -> None:
        gene, tx, _row = self.current()
        if gene and self.go_to is not None:
            self.go_to(gene, tx)

    def _export(self) -> None:
        path, flt = QFileDialog.getSaveFileName(
            self, "Export curation report", "curation_report.html",
            "Web page with pictures (*.html);;Table (*.tsv)")
        if not path:
            return
        order = "position" if self.mode.currentIndex() == BY_POSITION else "transcript"
        if path.lower().endswith(".tsv") or ("tsv" in (flt or "") and
                                             not path.lower().endswith((".html", ".htm"))):
            if not path.lower().endswith(".tsv"):
                path += ".tsv"
            Path(path).write_text(rp.to_tsv(self.shown, order), encoding="utf-8")
        else:
            if not path.lower().endswith((".html", ".htm")):
                path += ".html"
            Path(path).write_text(rp.to_html(self.shown), encoding="utf-8")
