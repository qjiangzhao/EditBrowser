"""Two genomes linked by synteny: a PAF between two genome tabs of a window draws
ribbons between them, keeps them in step and copies a gene model to the other
genome.

View > Synteny ribbons from PAF… (two genome tabs open): the genome in front and the
other genome of the PAF (else the next tab) are shown one above the other, with a
strip of ribbons between them; the one below leaves the tab row until the ribbons
are removed (sides show one genome only, qian 2026-12-16). Each ribbon joins an aligned block of
the genome on top to the same block of the genome below (blue: same orientation,
gold: inverted). With Link navigation on, moving one side takes the other to the
matching place through the alignment (not by sequence name). Right-click a gene >
Copy to <other genome> puts the gene, its exons carried over through the alignment,
into the edit track of the other genome as a new, not reviewed gene.

The window keeps the link while both genomes are in front; another genome in front
on either side shows a short note in the strip instead. Going back to one side
puts the genome below back in the tab row. The PAF is remembered with the window's tabs (open again at the next
start)."""

from __future__ import annotations

import time
import traceback
from functools import wraps
from pathlib import Path

from PySide6.QtCore import QObject, QPoint, QPointF, QRectF, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen, QPolygonF
from PySide6.QtWidgets import QFileDialog, QMenu, QMessageBox, QSizePolicy, QWidget

from editbrowser.backends import synteny as sy

STRIP_H = 84                 # height of the ribbon strip (the splitter can change it)
MAX_RIBBONS = 4000           # drawn at once; the largest ones when there are more
CHAIN_BP_PER_PX = 2000.0     # wider views draw chains, not single alignments
_DRIVEN_S = 0.4              # a side moved by the link does not move the other back


def _no_raise(fn):
    """Qt calls these: an exception must never reach PySide (it crashes, 6.12)."""
    @wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except Exception:  # noqa: BLE001
            traceback.print_exc()
            return None
    return wrapper


def _seqs(tab) -> dict[str, int]:
    """The genome's sequence names and lengths (.fai; else the names in the view)."""
    got = sy.read_fai(tab.reference)
    if got:
        return got
    panel = tab.panel
    if panel is not None:
        box = getattr(panel, "_contig", None)
        if box is not None:
            return {str(box.itemData(i)): 0 for i in range(box.count())}
    return {}


class _Reader(QThread):
    done = Signal(object, str)

    def __init__(self, path: Path, side0: dict, side1: dict, parent=None) -> None:
        super().__init__(parent)
        self.path, self.side0, self.side1 = path, side0, side1

    def run(self) -> None:
        try:
            got = sy.SyntenyMap.read(self.path, self.side0, self.side1)
        except (sy.SyntenyError, OSError, UnicodeError) as exc:
            self.done.emit(None, str(exc))
            return
        except Exception as exc:  # noqa: BLE001 - a broken file must not crash the app
            self.done.emit(None, f"Could not read {self.path.name}: {exc}")
            return
        self.done.emit(got, "")


class SyntenyLink(QObject):
    """The link between the genomes in front of the two sides of a window."""

    def __init__(self, win, path: Path, refs: tuple[Path, Path]) -> None:
        super().__init__(win)
        self.win = win
        self.path = Path(path)
        self.refs = (Path(refs[0]), Path(refs[1]))     # genome of map side 0, side 1
        self.smap: sy.SyntenyMap | None = None
        self.error = ""
        self._driven: dict[int, float] = {}
        self._reader: _Reader | None = None
        self._conns: list = []
        self.strip = SyntenyStrip(self)

    # ---------------------------------------------------------------- state

    def state(self) -> dict:
        return {"paf": str(self.path), "genomes": [str(r) for r in self.refs]}

    @property
    def ready(self) -> bool:
        return self.smap is not None

    def tabs(self):
        """(tab on top, tab below, map side of the one on top), or None when the two
        genomes of the link are not both in front."""
        win = self.win
        if len(win._panes) < 2:
            return None
        top, bottom = (win._tab(None, p) for p in win._panes[:2])
        if top is None or bottom is None or top.panel is None or bottom.panel is None:
            return None
        a, b = top.reference, bottom.reference
        if (a, b) == self.refs:
            return top, bottom, 0
        if (b, a) == self.refs:
            return top, bottom, 1
        return None

    def side_of(self, tab) -> int | None:
        got = self.tabs()
        if got is None:
            return None
        top, bottom, s0 = got
        if tab is top:
            return s0
        if tab is bottom:
            return 1 - s0
        return None

    def other_tab(self, tab):
        got = self.tabs()
        if got is None:
            return None
        top, bottom, _s = got
        return bottom if tab is top else top if tab is bottom else None

    # ---------------------------------------------------------------- loading

    def load(self, side0: dict, side1: dict, wait: bool = False) -> None:
        self._reader = _Reader(self.path, side0, side1, self)
        self._reader.done.connect(self._loaded)
        if wait:
            self._reader.run()
            return
        self._reader.start()

    @_no_raise
    def _loaded(self, smap, error: str) -> None:
        self._reader = None
        if self.win.synteny is not self:
            return
        if smap is None:
            self.error = error
            self.strip.update()
            QMessageBox.warning(self.win, "Synteny", error)
            self.win.remove_synteny()
            return
        self.smap = smap
        self.strip.update()
        if self.win.link_action.isChecked():
            got = self.tabs()
            if got is not None:
                self.follow(got[0])

    # ---------------------------------------------------------------- following

    def follow(self, src) -> bool:
        """``src`` moved: the other genome goes to the matching place. False when
        the link does not apply (the caller then links by sequence name)."""
        side = self.side_of(src)
        if side is None:
            return False
        if self.smap is None:
            return True                 # still reading: don't move by name meanwhile
        if time.monotonic() - self._driven.get(id(src.holder), 0.0) < _DRIVEN_S:
            return True                 # moved by us a moment ago
        dst = self.other_tab(src)
        if dst is None or not dst.loaded or dst.panel is None:
            return True
        c = src.panel.canvas
        m = c.model
        span = c.visible_span() if m is not None else None
        if span is None or c.wrap_active():
            return True
        mid = (span[0] + span[1]) // 2
        got = self.smap.map_pos(side, m.ref_id, mid)
        if got is None:
            return True                 # nothing aligned near: the other side stays
        name, pos, _strand = got
        half = max(1, (span[1] - span[0]) // 2)
        self._driven[id(dst.holder)] = time.monotonic()
        self.win._linking = True
        try:
            if not dst.panel._nav_select_chrom(name):
                return True
            dm = dst.panel.canvas.model
            if dm is None:
                return True
            a, b = max(0, pos - half), min(dm.length, pos + half)
            if b > a:
                dst.panel.canvas.show_range(a, b)
        finally:
            self.win._linking = False
        self.strip.update()
        return True

    def go_to_block(self, side_top: int, top_ab, bottom_ab, top, bottom) -> None:
        """Both sides show one block (a click on its ribbon)."""
        self.win._linking = True
        try:
            for tab, (a, b) in ((top, top_ab), (bottom, bottom_ab)):
                pad = max(50, (b - a) // 20)
                tab.panel.canvas.show_range(max(0, a - pad), b + pad)
                self._driven[id(tab.holder)] = time.monotonic()
        finally:
            self.win._linking = False
        self.strip.update()

    # ---------------------------------------------------------------- copying genes

    def copy_gene(self, src_tab, gene, tr=None) -> list[str]:
        """``gene`` (or only ``tr``) of ``src_tab`` into the edit track of the other
        genome, as a new gene; the other side shows it, selected."""
        from editbrowser.backends import gene_copy

        win = self.win
        side = self.side_of(src_tab)
        dst = self.other_tab(src_tab)
        if side is None or dst is None or self.smap is None:
            return []
        editor = dst.panel.genes
        t = editor.track()
        if t is None:
            QMessageBox.information(
                win, "Copy to other genome",
                f"{dst.reference.name} has no gene models open for editing.\n\n"
                "Right-click its gene annotation track and choose Edit gene models, "
                "then copy again.")
            return []
        try:
            new, notes = sy.lift_gene(self.smap, side, gene, tr)
        except sy.SyntenyError as exc:
            QMessageBox.information(win, "Copy to other genome",
                                    f"Could not copy {gene.name}.\n\n{exc}")
            return []
        seqid = t.seqid_for(new.seqid) if hasattr(t, "seqid_for") else new.seqid
        new.seqid = seqid
        warn = gene_copy.warning(t.doc, new, None, "new")
        say = ([warn] if warn else []) + notes[:6]
        if say and QMessageBox.question(
                win, "Copy to other genome",
                "\n".join(say) + "\n\nCopy anyway?") != QMessageBox.StandardButton.Yes:
            return []
        source = f"{src_tab.reference.name}"
        got = editor.run(lambda: gene_copy.copy_into(
            t.doc, new, None, "new", "", source, seqid=seqid), t) or []
        if got:
            pad = max(200, (new.end - new.start) // 5)
            self._driven[id(src_tab.holder)] = time.monotonic()
            win._linking = True
            try:
                dst.panel._nav_go(new.seqid, max(0, new.start - pad), new.end + pad)
            finally:
                win._linking = False
            editor._select(t, got[0])
        return got


class SyntenyStrip(QWidget):
    """The ribbons between the genome on top and the one below."""

    def __init__(self, link: SyntenyLink) -> None:
        super().__init__()
        self.link = link
        self.setObjectName("SyntenyStrip")
        self.setMinimumHeight(24)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.setMouseTracking(True)
        self._ribbons: list[tuple] = []          # (polygon, info) of the last paint
        self._hover = -1
        self._note = ""

    def sizeHint(self):  # noqa: N802
        from PySide6.QtCore import QSize

        return QSize(400, STRIP_H)

    # ---------------------------------------------------------------- geometry

    def _x_map(self, canvas):
        """Strip x of a reference position of ``canvas``; and the strip x range of its
        data columns."""
        vp = canvas.viewport()
        dx = vp.mapToGlobal(QPoint(0, 0)).x() - self.mapToGlobal(QPoint(0, 0)).x()
        lo = dx + canvas.label_w
        hi = dx + vp.width()
        return (lambda bp: dx + canvas.x_of(bp)), lo, hi

    def _collect(self):
        """The ribbons to draw now: (polygon, colour key, info) …, and a note."""
        link = self.link
        if link.smap is None:
            return [], (link.error or f"Reading {link.path.name}…")
        got = link.tabs()
        if got is None:
            names = " and ".join(r.name for r in link.refs)
            return [], f"Synteny links {names}: put one on each side."
        top, bottom, s0 = got
        tc, bc = top.panel.canvas, bottom.panel.canvas
        if tc.model is None or bc.model is None:
            return [], ""
        if tc.wrap_active() or bc.wrap_active():
            return [], "No ribbons while a side wraps its sequence."
        ts, bs = tc.visible_span(), bc.visible_span()
        if ts is None or bs is None:
            return [], ""
        tchr, bchr = tc.model.ref_id, bc.model.ref_id
        smap = link.smap
        chains = (ts[1] - ts[0]) / max(1.0, tc._data_w()) > CHAIN_BP_PER_PX
        b = smap.blocks(s0, tchr, ts[0], ts[1], other=bchr, chains=chains)
        b2 = smap.blocks(1 - s0, bchr, bs[0], bs[1], other=tchr, chains=chains)
        xt, tlo, thi = self._x_map(tc)
        xb, blo, bhi = self._x_map(bc)
        h = float(self.height())
        out = []
        seen = set()
        rows = [(int(b.start[k]), int(b.end[k]), int(b.ostart[k]), int(b.oend[k]),
                 int(b.strand[k]), float(b.ident[k])) for k in range(len(b))]
        rows += [(int(b2.ostart[k]), int(b2.oend[k]), int(b2.start[k]), int(b2.end[k]),
                  int(b2.strand[k]), float(b2.ident[k])) for k in range(len(b2))]
        if len(rows) > MAX_RIBBONS:
            rows.sort(key=lambda r: -(r[1] - r[0]))
            rows = rows[:MAX_RIBBONS]
        lim = 1e5
        for r in rows:
            if r[:4] in seen:
                continue
            seen.add(r[:4])
            s, e, os_, oe, st, ident = r
            x1, x2 = xt(s), xt(e)
            y1, y2 = (xb(os_), xb(oe)) if st > 0 else (xb(oe), xb(os_))
            if max(x1, x2) < tlo and max(y1, y2) < blo:
                continue
            if min(x1, x2) > thi and min(y1, y2) > bhi:
                continue
            x1, x2, y1, y2 = (max(-lim, min(lim, v)) for v in (x1, x2, y1, y2))
            if x2 - x1 < 1:
                x2 = x1 + 1
            if abs(y2 - y1) < 1:
                y2 = y1 + (1 if y2 >= y1 else -1)
            poly = QPolygonF([QPointF(x1, 0), QPointF(x2, 0), QPointF(y2, h),
                              QPointF(y1, h)])
            info = (tchr, s, e, bchr, os_, oe, st, ident)
            out.append((poly, info))
        left = min(tlo, blo)
        right = max(thi, bhi)
        self._clip = QRectF(left, 0, max(0.0, right - left), h)
        note = f"{tchr} ⇄ {bchr}"
        if not out:
            others = smap.other_names(s0, tchr)[:3]
            if others:
                note += "; no blocks here; " + tchr + " aligns to " + ", ".join(
                    n for n, _bp in others)
            else:
                note += "; " + tchr + " has no aligned blocks"
        return out, note

    # ---------------------------------------------------------------- painting

    @_no_raise
    def paintEvent(self, _event) -> None:  # noqa: N802
        from editbrowser.ui import palette

        p = QPainter(self)
        p.fillRect(self.rect(), self.palette().window())
        self._clip = QRectF(self.rect())
        self._ribbons, self._note = self._collect()
        p.save()
        p.setClipRect(self._clip)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        fwd = QColor(palette.get("gene_rev"))
        rev = QColor(palette.get("gene_fwd"))
        for k, (poly, info) in enumerate(self._ribbons):
            c = QColor(fwd if info[6] > 0 else rev)
            c.setAlpha(170 if k == self._hover else 70 + int(60 * max(0.0, info[7] - 0.8) / 0.2))
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(c)
            p.drawPolygon(poly)
        p.restore()
        # the note, in the name column
        if self._note:
            p.setPen(QColor(110, 110, 110))
            f = p.font()
            f.setPointSizeF(max(8.0, f.pointSizeF() - 1))
            p.setFont(f)
            w = max(60, int(self._clip.left()) - 8) if self._ribbons else self.width() - 16
            p.drawText(QRectF(6, 2, w, self.height() - 4),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
                       | Qt.TextFlag.TextWordWrap, self._note)
        p.setPen(QPen(QColor(0, 0, 0, 40)))
        p.drawLine(0, 0, self.width(), 0)
        p.drawLine(0, self.height() - 1, self.width(), self.height() - 1)
        p.end()

    def _hit(self, pos) -> int:
        pt = QPointF(pos)
        for k in range(len(self._ribbons) - 1, -1, -1):
            if self._ribbons[k][0].containsPoint(pt, Qt.FillRule.OddEvenFill):
                return k
        return -1

    @staticmethod
    def describe(info) -> str:
        tchr, s, e, bchr, os_, oe, st, ident = info
        return (f"{tchr}:{s + 1:,}–{e:,}\n{bchr}:{os_ + 1:,}–{oe:,} "
                f"({'same orientation' if st > 0 else 'inverted'})\n"
                f"{ident * 100:.1f}% identity; click to show both")

    @_no_raise
    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        k = self._hit(event.position())
        if k != self._hover:
            self._hover = k
            self.setToolTip(self.describe(self._ribbons[k][1]) if k >= 0 else "")
            self.setCursor(Qt.CursorShape.PointingHandCursor if k >= 0
                           else Qt.CursorShape.ArrowCursor)
            self.update()

    @_no_raise
    def leaveEvent(self, _event) -> None:  # noqa: N802
        if self._hover >= 0:
            self._hover = -1
            self.update()

    @_no_raise
    def mousePressEvent(self, event) -> None:  # noqa: N802
        if event.button() != Qt.MouseButton.LeftButton:
            return
        k = self._hit(event.position())
        got = self.link.tabs()
        if k < 0 or got is None:
            return
        top, bottom, s0 = got
        tchr, s, e, bchr, os_, oe, _st, _i = self._ribbons[k][1]
        self.link.go_to_block(s0, (s, e), (os_, oe), top, bottom)

    @_no_raise
    def contextMenuEvent(self, event) -> None:  # noqa: N802
        link = self.link
        win = link.win
        menu = QMenu(self)
        got = link.tabs()
        if got is not None and link.smap is not None:
            top, bottom, s0 = got
            tc = top.panel.canvas
            if tc.model is not None:
                sub = menu.addMenu(f"{tc.model.ref_id} aligns to")
                for name, bp in link.smap.other_names(s0, tc.model.ref_id)[:12]:
                    sub.addAction(f"{name} ({bp / 1e6:,.1f} Mb)",
                                  lambda n=name, t=top, b=bottom, s=s0:
                                  self._show_pair(t, b, s, n))
                sub.setEnabled(not sub.isEmpty())
            menu.addAction("Bottom side to the matching place",
                           lambda t=top: link.follow(t))
            menu.addAction("Top side to the matching place",
                           lambda b=bottom: link.follow(b))
            menu.addSeparator()
        menu.addAction(win.link_action)
        menu.addAction("Remove synteny ribbons", win.remove_synteny)
        menu.exec(event.globalPos())

    def _show_pair(self, top, bottom, s0: int, name: str) -> None:
        """The part of the chromosome on top that aligns to ``name``, on both sides."""
        smap = self.link.smap
        tc = top.panel.canvas
        b = smap.blocks(s0, tc.model.ref_id, 0, tc.model.length, other=name)
        if not len(b):
            return
        if not bottom.panel._nav_select_chrom(name):
            return
        self.link.go_to_block(s0, (int(b.start.min()), int(b.end.max())),
                              (int(b.ostart.min()), int(b.oend.max())), top, bottom)


# -------------------------------------------------------------------- the window


def fill_view_menu(win, menu) -> None:
    """View menu entries (after Link navigation)."""
    act = menu.addAction("Synteny ribbons from PAF…", lambda: choose_paf(win))
    act.setEnabled(len(win._panes) == 2 or len(_genomes(win)) >= 2)
    act.setToolTip("A whole-genome alignment (PAF) of the genome in front and another "
                   "open genome: the two one above the other with ribbons between, "
                   "following each other through it")
    if getattr(win, "synteny", None) is not None:
        menu.addAction("Remove synteny ribbons", win.remove_synteny)


def _genomes(win) -> list:
    """The genome tabs of the window (no blank tab)."""
    return [t for t in win.genome_tabs() if not t.blank]


def _show_below(win, front, refs=None) -> bool:
    """The other genome of the link (by ``refs``, else the tab after ``front``) goes
    below the genome in front, out of the tab row."""
    tabs = _genomes(win)
    others = [t for t in tabs if t is not front]
    if front is None or front.blank or not others:
        return False
    other = None
    if refs is not None:
        want = {Path(r) for r in refs} - {front.reference}
        other = next((t for t in others if t.reference in want), None)
        if other is None:
            return False
    if other is None:
        k = tabs.index(front)
        other = tabs[k + 1] if k + 1 < len(tabs) else tabs[k - 1]
    pane0, i = win._tab_place(other)
    if pane0 is None:
        return False
    win._home = i                    # its place in the row, back there afterwards
    pane0.removeTab(i)
    pane = win._add_pane()
    pane.addTab(other.holder, other.reference.name)
    win._label_tab(other)
    pane.setCurrentWidget(other.holder)
    other.hidden_since = None
    win.activate(front)
    win._update_tab_bars()
    if not other.loaded and win.isVisible():
        win._ensure_loaded(other)
    return True


def choose_paf(win, path: str | None = None):
    if len(win._panes) != 2 and len(_genomes(win)) < 2:
        return None
    if path is None:
        start = str(win._tab().reference.parent) if win._tab() is not None else ""
        path, _f = QFileDialog.getOpenFileName(
            win, "Synteny ribbons from PAF", start,
            "PAF alignments (*.paf *.paf.gz);;All files (*)")
        if not path:
            return None
    return start_synteny(win, Path(path))


def start_synteny(win, path: Path, wait: bool = False, refs=None):
    """Link the genome in front and another one through ``path``: the two one above
    the other with the ribbons between them."""
    if len(win._panes) == 1:
        front = win._main(win._tab())
        if not _show_below(win, front, refs):
            return None
    tabs = [win._main(win._tab(None, p)) for p in win._panes[:2]]
    if len(win._panes) != 2 or any(t is None or t.blank for t in tabs):
        return None
    top, bottom = tabs
    if refs is not None and (Path(refs[1]), Path(refs[0])) == (top.reference,
                                                                bottom.reference):
        top, bottom = bottom, top        # the same link as before, sides swapped
    remove_synteny(win, keep_layout=True)
    link = SyntenyLink(win, path, (top.reference, bottom.reference))
    win.synteny = link
    sp = win.splitter
    sp.setOrientation(Qt.Orientation.Vertical)
    sp.insertWidget(1, link.strip)
    sp.setCollapsible(1, False)
    link.strip.show()
    even_sides(win)
    QTimer.singleShot(0, win, lambda: even_sides(win))
    for p in win._panes[:2]:
        fn = (lambda _i=0, s=link.strip: s.update())
        p.currentChanged.connect(fn)
        link._conns.append((p, fn))
    if not win.link_action.isChecked():
        win.link_action.setChecked(True)     # in step through the alignment
    link.load(_seqs(top), _seqs(bottom), wait=wait)
    return link


def remove_synteny(win, keep_layout: bool = False) -> None:
    link = getattr(win, "synteny", None)
    if link is None:
        return
    win.synteny = None
    for p, fn in link._conns:
        try:
            p.currentChanged.disconnect(fn)
        except (RuntimeError, TypeError):
            pass
    link.strip.hide()
    link.strip.setParent(None)
    link.strip.deleteLater()
    if not keep_layout:
        win.splitter.setOrientation(Qt.Orientation.Horizontal)
        # the genome below goes back to its place in the tab row
        if len(win._panes) > 1:
            top, below = win._panes[0], win._panes[1]
            front = win._main(win._tab(None, top))
            home = getattr(win, "_home", -1)
            while below.count():
                w = below.widget(0)
                t = win._tabs.get(id(w))
                below.removeTab(0)
                top.insertTab(home if 0 <= home <= top.count() else -1, w,
                              t.reference.name if t is not None else "")
                if t is not None:
                    win._label_tab(t)
            win._remove_pane(below)
            if front is not None:
                win.activate(front)
        n = len(win._panes)
        width = max(win.splitter.width(), 2 * n)
        win.splitter.setSizes([width // n] * n)
        win._update_tab_bars()
    link.deleteLater()


def even_sides(win) -> bool:
    """Both genomes the same height, the strip between them; False when there is no
    synteny link (the window shares the width as usual)."""
    link = getattr(win, "synteny", None)
    if link is None or len(win._panes) < 2:
        return False
    total = max(win.splitter.height(), 3 * STRIP_H)
    side = (total - STRIP_H) // 2
    win.splitter.setSizes([side, STRIP_H, total - STRIP_H - side])
    return True


def view_changed(win, holder) -> None:
    link = getattr(win, "synteny", None)
    if link is not None:
        link.strip.update()


def fill_copy_menu(editor, menu, track, item) -> None:
    """Right-click on a gene (edit track or another gene track): Copy to <other
    genome>, when the window links two genomes by synteny."""
    try:
        win = editor.owner.window()
        link = getattr(win, "synteny", None)
        if link is None or link.smap is None:
            return
        src = next((t for t in win._visible_tabs() if t.panel is editor.owner), None)
        dst = link.other_tab(src) if src is not None else None
        if dst is None:
            return
        info = getattr(item, "info", None) or {}
        gene = tr = None
        if getattr(track, "editable", False) or hasattr(track, "doc"):
            doc = track.doc
            gid = info.get("_gid")
            tid = info.get("_tid")
            if tid and tid in doc.tx_gene:
                gene, tr = doc.find(tid)
            elif gid and gid in doc.genes:
                gene = doc.genes[gid]
        else:
            from editbrowser.backends import gene_copy

            got = gene_copy.source_gene(track, item)
            if got is not None:
                gene, tr = got
        if gene is None:
            return
        what = tr.id if tr is not None else gene.name
        act = menu.addAction(f"Copy {what} to {dst.reference.name}",
                             lambda: link.copy_gene(src, gene, tr))
        act.setToolTip("Through the synteny alignment, as a new gene in the edit track "
                       "of the other genome")
    except Exception:  # noqa: BLE001 - a menu entry less, never a crash
        traceback.print_exc()
