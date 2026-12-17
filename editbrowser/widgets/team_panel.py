"""The Team page of the rail: how far the team is, and what waits for you.

Top to bottom: who you are, one Sync button with a status line, a short list of what
waits for you (only when something does; a click opens it), the team's progress as one
bar with a piece per person, the members (photo, name, role; no bars or numbers, qian
2026-11-23; a click opens ``PersonDialog``) and where the shared database is. Each
person's numbers are in the Progress report. Blocks and stepping through genes live in the Curate page;
every command is in the Team menu of the menu bar.

Colours: each person keeps their colour (``TeamMore.color_of``, palette-rebound). The
full colour is "confirmed by a manager", the pale one "approved, waiting for a
manager", grey "not done": a difference in lightness, so it reads in every scheme."""

from __future__ import annotations

import datetime as _dt
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import (QColor, QFont, QGuiApplication, QPainter, QPainterPath,
                           QTextLayout, QTextOption)
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMenu,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genome_vcs import VCSError
from genome_vcs import team_files as tf
from genome_vcs.repository import SHARED, SUFFIX as HISTORY_SUFFIX, clean_name
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets import team_live as tl

# the green dot: they opened the team, synced or took a block in the last 30 minutes.
# Nothing is written between Syncs (qian 2026-11-24), so what others see of you is
# what your last Sync (or app start) recorded; 5 minutes made the dot vanish at once
LIVE_SECONDS = 1800
PALE = 0.42                 # approved, not confirmed yet: the person's colour, paler


def _n(k: int, one: str, many: str | None = None) -> str:
    return f"{k:,} {one if k == 1 else (many or one + 's')}"


def _recent(iso: str, seconds: int = LIVE_SECONDS) -> bool:
    try:
        when = _dt.datetime.fromisoformat(iso)
    except (TypeError, ValueError):
        return False
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    return (_dt.datetime.now(_dt.timezone.utc) - when).total_seconds() < seconds


def progress_model(team, repo, t) -> dict:
    """Everything the progress picture shows, as plain numbers.

    ``total`` genes, ``done`` (approved) and ``confirmed`` for the team, and one row
    per person: ``genes`` approved by them, ``confirmed`` of those, ``own`` (genes in
    the blocks they took), ``base`` (what their percentage is of: their blocks, or the
    whole genome when they hold none), ``live``, ``line`` (their last action)."""
    from editbrowser.widgets.team_ui import _ago

    d = tl.team_done(t.doc) if t is not None else {"genes": 0, "genes_all": 0}
    total = int(d["genes_all"])
    blocks = team.blocks(repo)
    folder = team.folder(repo)
    last: dict[str, dict] = {}
    try:
        for e in folder.activity(400) if folder is not None else []:
            last.setdefault(clean_name(e["name"]).lower(), e)
    except OSError:
        pass
    incoming: dict[str, dict] = {}       # genes a Sync would bring, per member
    try:
        from editbrowser.widgets.team_ui import BRANCH_PREFIX

        for m in team.overview()["mates"] if repo.remote else []:
            if m.get("genes") and m["branch"].startswith(BRANCH_PREFIX):
                incoming[m["branch"][len(BRANCH_PREFIX):].lower()] = m
    except (VCSError, OSError, KeyError, AttributeError):
        pass
    confirm: dict[str, list] = {}        # a manager sees each curator's checked genes
    try:
        if t is not None and repo.remote and team.is_manager(repo):
            ap = team.approval(t, repo)
            for u in ap["waiting"]:
                who = clean_name(ap["curator"].get(u, "")).lower()
                confirm.setdefault(who, []).append(u)
    except (VCSError, OSError, KeyError, AttributeError):
        pass
    rows = []
    for p in team.people(repo):
        g = p["progress"] or {}
        genes = max(0, int(g.get("genes", 0)))
        conf = min(genes, max(0, int(g.get("confirmed", 0))))
        own = 0
        if blocks is not None:
            for k in p["blocks"]:
                b = blocks.get(k)
                own += len(b.genes) if b is not None else 0
        base = max(own, genes) if own else max(total, genes)
        ev = last.get(clean_name(p["name"]).lower())
        bits = []
        if ev is not None:
            bits.append(str(ev.get("text", "")))
        if p["me"]:
            bits.append("you")
        elif ev is not None:
            bits.append(_ago(ev.get("at", "")))
        elif p["last"]:
            bits.append(f"active {_ago(p['last'])}")
        elif not p["joined"]:
            bits.append("has not joined yet")
        if p["new"]:
            bits.append(f"{p['new']} new")
        rows.append({
            "name": p["name"], "role": p["role"], "me": p["me"], "genes": genes,
            "confirmed": conf, "own": own, "base": base, "blocks": list(p["blocks"]),
            "transcripts": int(g.get("transcripts", 0)), "bp": int(g.get("bp", 0)),
            "joined": bool(p["joined"] or p["me"]), "new": p["new"],
            "live": bool(p["me"] or _recent(p["last"])),
            "line": ", ".join(x for x in bits if x),
            "incoming": None if p["me"] else incoming.get(clean_name(p["name"]).lower()),
            "to_confirm": len(confirm.get(clean_name(p["name"]).lower(), [])),
            "color": team.color_of(p["name"], repo), "person": p})
    summed = sum(r["genes"] for r in rows)
    done = min(total, max(int(d["genes"]), summed))
    conf_all = 0
    if t is not None:
        conf_all = len(team.approval(t, repo)["confirmed"])
    conf_all = min(done, max(conf_all, sum(r["confirmed"] for r in rows)))
    return {"total": total, "done": done, "confirmed": conf_all,
            "others": max(0, done - summed), "people": rows,
            "blocks": len(blocks) if blocks is not None else 0}


def _two_pcs(row: dict) -> list[dict]:
    """The computers a member opened or Synced on in the last 3 hours."""
    from editbrowser.widgets.team_ui import active_computers

    return active_computers((row.get("person") or {}).get("computers") or {})


def pct(a: int, b: int) -> int:
    return min(100, round(100 * a / b)) if b else 0


# ----------------------------------------------------------------------------- widgets

class ProgressBar(QWidget):
    """A flat rounded bar of pieces: ``(share 0..1, colour, pale, tip)`` from the left
    on a grey track, a 2 px gap between them; the piece under the mouse gives the
    tooltip."""

    def __init__(self, height: int = 10, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.pieces: list[tuple[float, str, bool, str]] = []
        self.rest_tip = ""
        self._spans: list[tuple[float, float, str]] = []
        self.setFixedHeight(height)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.setMinimumWidth(0)
        self.setMouseTracking(True)

    def set_pieces(self, pieces, rest_tip: str = "") -> None:
        self.pieces = [(max(0.0, float(s)), c, bool(pale), tip) for s, c, pale, tip in pieces]
        self.rest_tip = rest_tip
        self.update()

    def spans(self) -> list[tuple[float, float, str]]:
        """Where each piece is drawn: (x, width, tip), in pixels."""
        w, x, out = float(self.width()), 0.0, []
        for share, _c, _pale, tip in self.pieces:
            if share <= 0 or x >= w:
                continue
            pw = min(max(2.0, share * w), w - x)
            out.append((x, pw, tip))
            x += pw
        return out

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        r = QRectF(self.rect())
        clip = QPainterPath()
        clip.addRoundedRect(r, r.height() / 2, r.height() / 2)
        p.setClipPath(clip)
        track = QColor(rs.muted(self))
        track.setAlpha(56)
        p.fillRect(r, track)
        base = self.palette().window().color()
        drawn = [x for x in self.pieces if x[0] > 0]
        for (x, w, _tip), (_s, colour, pale, _t) in zip(self.spans(), drawn):
            c = QColor(colour)
            if pale:
                # mixed with the panel, not see-through: the same on every track
                c = QColor(round(c.red() * PALE + base.red() * (1 - PALE)),
                           round(c.green() * PALE + base.green() * (1 - PALE)),
                           round(c.blue() * PALE + base.blue() * (1 - PALE)))
            gap = 2.0 if x > 0 and w > 4 else 0.0
            if gap:
                p.fillRect(QRectF(x, 0, gap, r.height()), base)
            p.fillRect(QRectF(x + gap, 0, w - gap, r.height()), c)
        p.end()

    def tip_at(self, x: float) -> str:
        for x0, w, tip in self.spans():
            if x0 <= x < x0 + w:
                return tip
        return self.rest_tip

    def mouseMoveEvent(self, e) -> None:  # noqa: N802
        self.setToolTip(self.tip_at(e.position().x()))
        super().mouseMoveEvent(e)


class _LiveDot(QWidget):
    """The small green "working now" dot on a photo, ringed in the panel's colour."""

    def __init__(self, parent: QWidget) -> None:
        super().__init__(parent)
        self.setFixedSize(10, 10)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(self.palette().window().color())
        p.drawEllipse(0, 0, 10, 10)
        p.setBrush(QColor(rs.GREEN))
        p.drawEllipse(2, 2, 6, 6)
        p.end()


def _photo(name: str, parent: QWidget, size: int, color: str | None, live: bool,
           faded: bool = False) -> QWidget:
    from editbrowser.widgets.team_ui import _avatar

    host = QWidget(parent)
    host.setFixedSize(size + 2, size + 2)
    a = _avatar(name, host, size, color)
    a.move(0, 0)
    if faded:
        from PySide6.QtWidgets import QGraphicsOpacityEffect

        fx = QGraphicsOpacityEffect(a)
        fx.setOpacity(0.45)
        a.setGraphicsEffect(fx)
    host.avatar = a
    if live:
        d = _LiveDot(host)
        d.move(size - 8, size - 8)
        d.raise_()
    return host


class WrapLines(QWidget):
    """A short text on as many lines as it needs, up to ``max_lines``: it wraps at
    words and is never cut in the middle with "…" (qian 2026-11-25). Only a text that
    does not fit on the last line allowed ends with "…" there. The widget is as tall
    as its lines; ``lines()`` are the lines as drawn."""

    def __init__(self, text: str, parent: QWidget | None = None, max_lines: int = 3,
                 color: str = "") -> None:
        super().__init__(parent)
        self._text = text
        self.max_lines = max(1, int(max_lines))
        self.color = color
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.setMinimumWidth(0)
        self._fit()

    def full_text(self) -> str:
        return self._text

    def setText(self, text: str) -> None:          # noqa: N802 (Qt name)
        self._text = text
        self._fit()
        self.update()

    def lines(self, width: int | None = None) -> list[str]:
        w = self.width() if width is None else int(width)
        fm = self.fontMetrics()
        if w < 24 or not self._text:
            return [self._text] if self._text else []
        lay = QTextLayout(self._text, self.font())
        opt = QTextOption()
        opt.setWrapMode(QTextOption.WrapMode.WordWrap)
        lay.setTextOption(opt)
        out: list[str] = []
        lay.beginLayout()
        while True:
            line = lay.createLine()
            if not line.isValid():
                break
            line.setLineWidth(w)
            start = line.textStart()
            if len(out) == self.max_lines - 1:      # the last line: all that is left
                rest = self._text[start:].strip()
                out.append(fm.elidedText(rest, Qt.TextElideMode.ElideRight, w))
                break
            out.append(self._text[start:start + line.textLength()].rstrip())
        lay.endLayout()
        return out

    def _fit(self) -> None:
        n = max(1, len(self.lines()))
        h = n * self.fontMetrics().lineSpacing() + 2
        if h != self.height() or self.minimumHeight() != h:
            self.setFixedHeight(h)

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        if event.size().width() != event.oldSize().width():
            self._fit()

    def changeEvent(self, event) -> None:  # noqa: N802
        super().changeEvent(event)
        if event.type() == event.Type.FontChange:
            self._fit()

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        p.setFont(self.font())
        p.setPen(QColor(self.color) if self.color else self.palette().windowText().color())
        fm = self.fontMetrics()
        y = 1 + fm.ascent()
        for text in self.lines():
            p.drawText(QPointF(0, y), text)
            y += fm.lineSpacing()
        p.end()


class MemberRow(QFrame):
    """One member of the team: photo (green dot: working now), the name with the role
    in grey right after it, and under them what they synced, on up to three lines. No
    bar and no numbers (qian 2026-11-23). Click: their details (blocks, progress, last
    actions); right-click: what can be done."""

    NEWS_LINES = 3

    def __init__(self, row: dict, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        from editbrowser.widgets.genome_navigator import _ElidedLabel

        self.row = row
        self.name = row["name"]
        self.setObjectName("memberRow")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 2, 6, 2)
        lay.setSpacing(7)
        ghost = not row["joined"]
        news = self.news_text()
        lay.addWidget(_photo(row["name"], self, 20, row["color"], row["live"], ghost),
                      0, Qt.AlignmentFlag.AlignTop if news else Qt.AlignmentFlag.AlignVCenter)
        col = QVBoxLayout()
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(0)
        # name, then the role right after it (qian 2026-11-25: on one level, not in a
        # column of its own on the right); a long name gives way, the role does not
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        top.setSpacing(6)
        self.who = _ElidedLabel(row["name"], self)
        self.who.setSizePolicy(QSizePolicy.Policy.Maximum, QSizePolicy.Policy.Preferred)
        self.who.setMinimumHeight(self.who.fontMetrics().height() + 1)
        if ghost:
            self.who.setStyleSheet(f"color: {rs.muted(self)};")
        top.addWidget(self.who, 0)
        self.role = QLabel(self.role_text(), self)
        self.role.setFont(rs.small_font(self))
        self.role.setStyleSheet(f"color: {rs.muted(self)};")
        self.role.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Preferred)
        top.addWidget(self.role, 0, Qt.AlignmentFlag.AlignBaseline)
        # active on two computers: the red sign (qian 2026-11-26)
        self.two_pc = None
        live = _two_pcs(row)
        if len(live) >= 2:
            from editbrowser.widgets.team_ui import two_pc_text, warn_pixmap

            self.two_pc = QLabel(self)
            self.two_pc.setPixmap(warn_pixmap(12, self))
            title, text = two_pc_text(row["name"], live, bool(row.get("me")))
            self.two_pc.setToolTip(f"{title}\n{text}")
            top.addWidget(self.two_pc, 0, Qt.AlignmentFlag.AlignVCenter)
        top.addStretch(1)
        col.addLayout(top)
        # what they synced and you have not got yet, under their name (qian 2026-11-24:
        # here, not as a separate "new from teammates" row); it has the row's whole
        # width and wraps to at most three lines, never "…" in the middle
        self.news = None
        self.on_news = None
        self.on_confirm = None
        if news:
            self.news = WrapLines(news, self, self.NEWS_LINES, rs.VIOLET)
            self.news.setFont(rs.small_font(self))
            self.news._fit()
            col.addWidget(self.news)
        lay.addLayout(col, 1)
        self.setStyleSheet("QFrame#memberRow { border-radius: 6px; }"
                           "QFrame#memberRow:hover { background: palette(alternate-base); }")
        self.on_click = None
        self.on_menu = None
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.setMinimumWidth(0)

    def role_text(self) -> str:
        return "Manager" if self.row["role"] == tf.MANAGER else "Curator"

    def news_text(self) -> str:
        """The small line under the name: genes they synced that you have not got,
        and (for a manager) their checked genes waiting for Confirm."""
        inc = self.row.get("incoming") or {}
        n = int(inc.get("genes", 0))
        k = int(self.row.get("to_confirm", 0))
        bits = []
        if n:
            bits.append(f"{n} new gene{'' if n == 1 else 's'}")
        if k:
            bits.append(f"{k} to confirm")
        # no "synced just now" here (qian 2026-11-26); the hover card and the window
        # behind the line say when
        return ", ".join(bits)

    def tip(self) -> list[str]:
        r = self.row
        lines = []
        if r["me"]:
            lines.append("This is you")
        if not r["joined"]:
            lines.append("Has not opened the team yet")
        else:
            lines.append(f"{_n(len(r['blocks']), 'block')} taken"
                         if r["blocks"] else "No block taken")
            if r.get("line") and not r["me"]:
                lines.append(f"Last: {r['line']}")
            last = (r.get("person") or {}).get("last", "")
            if last and not r["me"]:
                from editbrowser.widgets.team_ui import _ago

                lines.append(f"Active {_ago(last)} (opened the team or synced). The green "
                             "dot means within the last 30 minutes.")
        inc = r.get("incoming") or {}
        if inc.get("genes"):
            n = int(inc["genes"])
            lines.append(f"{n} gene{'' if n == 1 else 's'} synced by {r['name']} "
                         "and not yet in your copy (Sync with team brings them in)")
        if r.get("to_confirm"):
            lines.append(f"{r['to_confirm']} checked gene"
                         f"{'' if r['to_confirm'] == 1 else 's'} waiting for your Confirm")
        if self.news is not None:
            lines.append("Click the line under the name to see the genes")
        lines.append("Click: blocks, progress and last actions. Right-click: more")
        return [f"{r['name']}, {self.role_text()}", "\n".join(lines)]

    def mousePressEvent(self, event) -> None:  # noqa: N802
        pos = event.globalPosition().toPoint()
        if event.button() == Qt.MouseButton.RightButton:
            if self.on_menu is not None:
                self.on_menu(pos)
        elif (self.news is not None
              and self.news.geometry().adjusted(0, -2, 0, 2).contains(
                  event.position().toPoint())):
            self.news_clicked(pos)
        elif self.on_click is not None:
            self.on_click(pos)


    def news_clicked(self, pos) -> None:
        """One thing on the line opens it; both: a small menu."""
        acts = []
        if (self.row.get("incoming") or {}).get("genes") and self.on_news is not None:
            acts.append(("New genes from " + self.name + "…", self.on_news))
        if self.row.get("to_confirm") and self.on_confirm is not None:
            acts.append(("Genes to confirm…", self.on_confirm))
        if len(acts) == 1:
            acts[0][1]()
        elif acts:
            menu = QMenu(self)
            for text, slot in acts:
                menu.addAction(text, slot)
            menu.exec(pos)


def short_path(path: str) -> str:
    """A path for one narrow line: the home folder as ~ (the label elides the middle)."""
    import os

    home = str(Path.home())
    if path == home or path.startswith((home + "/", home + os.sep)):
        return "~" + path[len(home):]
    return path


class TodoRow(QFrame):
    """One thing that waits for you: a count (or a dot), a few words, and › when a
    click opens it."""

    def __init__(self, text: str, count: int | None, color: str, slot,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.text = text
        self.count = count
        self.slot = slot
        self.setObjectName("todoRow")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 3, 6, 3)
        lay.setSpacing(6)
        self.num = None
        if count is None:
            lay.addWidget(rs.dot(color, self, 7), 0, Qt.AlignmentFlag.AlignVCenter)
        else:
            self.num = num = QLabel(f"{count:,}", self)
            f = rs.small_font(self)
            f.setWeight(QFont.Weight.DemiBold)
            num.setFont(f)
            num.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop)
            lay.addWidget(num, 0, Qt.AlignmentFlag.AlignTop)
        self.label = QLabel(text, self)
        self.label.setFont(rs.small_font(self))
        self.label.setWordWrap(True)
        self.label.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.label.setMinimumWidth(0)
        lay.addWidget(self.label, 1)
        if slot is not None:
            go = QLabel("›", self)
            go.setStyleSheet(f"color: {rs.muted(self)};")
            lay.addWidget(go, 0, Qt.AlignmentFlag.AlignVCenter)
            self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setMinimumWidth(0)

    def full_text(self) -> str:
        return (f"{self.count:,} " if self.count is not None else "") + self.text

    def mouseReleaseEvent(self, event) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton and self.slot is not None \
                and self.rect().contains(event.position().toPoint()):
            self.slot()


class TeamSettingsDialog(QDialog):
    """Team settings, in the Comment window's look: the shared database, the members,
    the block size and who you work as (the branch in grey), each with what it is now
    and one small button
    (qian 2026-11-23; merging/evidence and earlier work are in the Team menu only).
    A button runs its command (a ``TeamMenu`` method) with this window still open."""

    def __init__(self, team) -> None:
        super().__init__(team.owner)
        self.setWindowTitle("Team settings")
        self.team = team
        self.choice = ""
        self.buttons: dict[str, QPushButton] = {}
        self.values: dict[str, str] = {}
        self._labels: dict[str, tuple[QLabel, QLabel]] = {}
        rows = self._rows()
        body, foot, c = tl._help_frame(self, "Team settings", "")
        body.setSpacing(0)
        muted = f"color: {c['muted'].name()};"
        for i, (name, _now, _more, label, slot, _on) in enumerate(rows):
            if i:
                ln = QFrame(self)
                ln.setFixedHeight(1)
                ln.setStyleSheet(f"background: {c['edge'].name()};")
                body.addWidget(ln)
            row = QHBoxLayout()
            row.setContentsMargins(0, 9, 0, 9)
            row.setSpacing(12)
            head = QLabel(name, self)
            f = QFont(head.font())
            f.setWeight(QFont.Weight.DemiBold)
            head.setFont(f)
            head.setFixedWidth(128)
            row.addWidget(head, 0, Qt.AlignmentFlag.AlignTop)
            col = QVBoxLayout()
            col.setSpacing(1)
            val = QLabel("", self)
            val.setWordWrap(True)
            val.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            col.addWidget(val)
            sub = QLabel("", self)
            sub.setFont(rs.small_font(self))
            sub.setStyleSheet(muted)
            sub.setWordWrap(True)
            col.addWidget(sub)
            row.addLayout(col, 1)
            self._labels[slot] = (val, sub)
            if label:                   # a row without a button only tells
                btn = tl._help_button(label, self, c)
                btn.clicked.connect(lambda _on=False, s=slot: self._pick(s))
                self.buttons[slot] = btn
                row.addWidget(btn, 0, Qt.AlignmentFlag.AlignTop)
            body.addLayout(row)
        body.addStretch(1)
        foot.addStretch(1)
        self.close_btn = tl._help_button("Close", self, c)
        self.close_btn.clicked.connect(self.reject)
        foot.addWidget(self.close_btn)
        self.fill(rows)
        self.resize(540, self.sizeHint().height())

    def _rows(self) -> list[tuple]:
        """(title, what it is now, a grey line, button text, command, enabled)."""
        team = self.team
        repo = team.repo()
        shared = bool(repo is not None and repo.remote)
        boss = shared and team.is_manager(repo)
        folder = team.folder(repo) if repo is not None else None
        blocks = team.blocks(repo) if repo is not None else None
        try:
            size = folder.block_size() if folder is not None else 0
            taken = len(team.claims(repo, fresh=True)) if size else 0
            members = folder.members() if folder is not None else {}
            managers = [n for n in members if members[n].get("role") == tf.MANAGER]
        except OSError:
            size, taken, members, managers = 0, 0, {}, []
        if not shared:
            block_now, block_more = "", "Blocks come with a team"
        elif not size or blocks is None:
            block_now, block_more = "No blocks", ""
        else:
            block_now = _n(size, "gene")
            block_more = f"{_n(len(blocks), 'block')}, {taken:,} taken"
            if taken:
                block_more += ". A new size changes only the free blocks"
        if shared and not boss:
            block_more = (block_more + ". " if block_more else "") + "A manager sets it"
        path = Path(str(repo.remote)) if shared else None
        t = team._track() if repo is not None else None
        here = Path(t.path) if t is not None else None
        rows = [
            ("Shared team\ndatabase", path.name if path else "Not a team yet",
             short_path(str(path.parent)) if path else "", "Change…", "relink",
             repo is not None),
            ("Your local\nannotation", here.name if here else "",
             short_path(str(here.parent)) if here else "", "Change…", "change_local",
             repo is not None),
            ("Your local\ndatabase", (here.name + HISTORY_SUFFIX) if here else "",
             "Always kept next to your local annotation; it moves with it", "",
             "local_db", repo is not None),
            ("Members", (f"{_n(len(members), 'member')}, "
                         f"{_n(len(managers), 'manager')}") if members else "",
             "Names and roles", "Manage…", "curator_names", shared),
            ("Block size", block_now, block_more, "Change…", "set_block_size", boss),
            ("Working as", (f"{repo.user}, {'Manager' if boss else 'Curator'}"
                            if shared else (repo.user if repo is not None else "")),
             f"Branch {repo.head}" if repo is not None else "",
             "Switch…", "switch_member", shared and len(members) > 1),
        ]
        # history and going back (qian 2026-11-25): your own save points, and the
        # whole team's restore points
        try:
            log = repo.log() if repo is not None else []
        except Exception:                 # noqa: BLE001 - a settings row never fails
            log = []
        from editbrowser.widgets.team_ui import _when

        try:
            points = team.restore_points(repo) if shared else []
        except Exception:                 # noqa: BLE001
            points = []
        # one row, one window: save points and the team's restore points together
        # (qian 2026-11-25)
        now = (f"{_n(len(log), 'save point')}, last {_when(log[0].time)}"
               if log else "No save points yet")
        if points:
            now += f"; {_n(len(points), 'team restore point')}"
        rows.append(("History", now,
                     "Your save points and the whole team's restore points; restore "
                     "any of them", "Open…", "history", bool(log or points)))
        dirs = team.member_dirs(repo) if shared and hasattr(team, "member_dirs") else {}
        if here is not None and repo is not None and repo.user:
            dirs[repo.user] = str(here.parent)
        if len(dirs) > 1:              # each member's own folder on this computer
            names = sorted(dirs, key=str.lower)
            rows.append(("Member\nfolders", f"{len(names)} on this computer",
                         "\n".join(f"{n}: {short_path(dirs[n])}" for n in names), "",
                         "member_dirs", True))
        self._path = str(path) if path is not None else ""
        return rows

    def fill(self, rows: list[tuple] | None = None) -> None:
        """What each row says now (again after every command picked here)."""
        rows = rows if rows is not None else self._rows()
        self.values = {}
        for _name, now, more, _label, slot, on in rows:
            val, sub = self._labels[slot]
            val.setText(now)
            val.setVisible(bool(now))
            sub.setText(more)
            sub.setVisible(bool(more))
            if slot in self.buttons:
                self.buttons[slot].setEnabled(on)
            self.values[slot] = now + ("\n" + more if more else "")
        if self._path:
            self.values["path"] = self._path

    def _pick(self, slot: str) -> None:
        """Run the command of a row. This window stays open behind the one that
        command opens (qian 2026-11-23: it must not disappear), and shows the new
        values when that is done."""
        self.choice = slot
        if self._busy:
            return
        self._busy = True
        try:
            getattr(self.team, slot)()
        finally:
            self._busy = False
        if self.team.repo() is None:
            self.reject()
            return
        self.fill()
        self.raise_()
        self.activateWindow()

    _busy = False


def blocks_model(team, repo, t) -> dict:
    """Every block for the Blocks window: ``rows`` (number, where, sequence, genes,
    approved, confirmed, curator, finished, taken), ``size`` and the curators'
    colours."""
    blocks = team.blocks(repo)
    if blocks is None:
        return {"rows": [], "size": 0, "colors": {}}
    claims = team.claims(repo, fresh=True)
    genes = t.doc.genes if t is not None else {}
    try:
        confirmed = set(team.approval(t, repo)["confirmed"]) if t is not None else set()
    except (VCSError, OSError, KeyError, AttributeError):
        confirmed = set()
    colors: dict[str, str] = {}
    rows = []
    for b in blocks.blocks:
        held = claims.get(b.number)
        who = held["name"] if held else ""
        if who and who not in colors:
            colors[who] = team.color_of(who, repo)
        done = sum(1 for g in b.genes if g in genes and tl.gene_done(genes[g]))
        rows.append({"number": b.number, "where": b.where() if b.spans else "",
                     "seqid": b.spans[0][0] if b.spans else "", "genes": len(b.genes),
                     "approved": done, "confirmed": sum(1 for g in b.genes if g in confirmed),
                     "curator": who, "finished": bool(held and held.get("done")),
                     "taken": (held or {}).get("taken", ""), "block": b})
    return {"rows": rows, "size": blocks.size, "colors": colors}


class BlockGrid(QWidget):
    """The blocks in the Progress window (qian 2026-11-25): one rectangle per block
    in block-number order, wrapping; filled from the left in its curator's colour
    as its genes are approved, the curator's name under it. A click goes to the
    block, hover tells where it is, a right-click opens the block's menu (take it,
    give it back, …; qian 2026-11-27)."""

    W = 58
    H = 22
    NAME_H = 15
    GAP_X = 10
    GAP_Y = 8
    PAD = 5

    def __init__(self, rows: list[dict], colors: dict[str, str], parent=None) -> None:
        super().__init__(parent)
        self.rows = sorted(rows, key=lambda r: r["number"])
        self.colors = colors
        self.on_pick = None
        self.on_menu = None                 # (row, global position): the block's menu
        self.selected = 0
        self._cells: list[tuple[QRectF, dict]] = []
        self.setMouseTracking(True)
        self._layout(900)

    def _layout(self, width: int) -> int:
        sx, sy = self.W + self.GAP_X, self.H + self.NAME_H + self.GAP_Y
        # whole pixels and a margin of PAD all round, so the ring of a picked block
        # is the same on every side and never cut (qian 2026-11-25)
        pad = self.PAD
        per = max(1, int((width - 2 * pad + self.GAP_X) // sx))
        self._cells = [(QRectF(pad + (i % per) * sx, pad + (i // per) * sy, self.W, self.H),
                        r) for i, r in enumerate(self.rows)]
        lines = (len(self.rows) + per - 1) // per
        return 2 * pad + lines * sy

    def hasHeightForWidth(self) -> bool:  # noqa: N802
        return True

    def heightForWidth(self, w: int) -> int:  # noqa: N802
        return self._layout(w)

    def rows_height(self, width: int, most: int) -> int:
        """The height of the grid at ``width``, at most ``most`` lines of blocks."""
        sy = self.H + self.NAME_H + self.GAP_Y
        lines = max(1, (self._layout(width) - 2 * self.PAD) // sy)
        return 2 * self.PAD + min(lines, most) * sy

    def resizeEvent(self, event) -> None:  # noqa: N802
        h = self._layout(self.width())
        if self.minimumHeight() != h:
            self.setMinimumHeight(h)
        super().resizeEvent(event)

    def cell_at(self, pos) -> dict | None:
        for rect, r in self._cells:
            if rect.adjusted(-2, -2, 2, self.NAME_H).contains(pos):
                return r
        return None

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        r = self.cell_at(event.position())
        self.setToolTip(block_tip(r) if r is not None else "")
        self.setCursor(Qt.CursorShape.PointingHandCursor if r is not None
                       else Qt.CursorShape.ArrowCursor)

    def set_rows(self, rows: list[dict], colors: dict[str, str]) -> None:
        """The blocks again, after one was taken or given back."""
        self.rows = sorted(rows, key=lambda r: r["number"])
        self.colors = colors
        self._layout(self.width() if self.width() > 0 else 900)
        self.update()

    def mousePressEvent(self, event) -> None:  # noqa: N802
        r = self.cell_at(event.position())
        if r is not None:
            self.selected = r["number"]
            self.update()
            # a right-click only picks the block: its menu follows (contextMenuEvent)
            if event.button() == Qt.MouseButton.LeftButton and self.on_pick is not None:
                self.on_pick(r)

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        try:
            r = self.cell_at(QPointF(event.pos()))
            if r is None or self.on_menu is None:
                return
            self.selected = r["number"]
            self.update()
            self.on_menu(r, event.globalPos())
        except Exception:                    # noqa: BLE001 - a Qt handler never raises
            pass

    def paintEvent(self, _event) -> None:  # noqa: N802
        from PySide6.QtGui import QPen

        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        try:
            pal = self.palette()
            ink = pal.color(pal.ColorRole.WindowText)
            muted = QColor(ink)
            muted.setAlpha(140)
            free = QColor(ink)
            free.setAlpha(22)
            small = rs.small_font(self)
            p.setFont(small)
            fm = p.fontMetrics()
            for rect, r in self._cells:
                who = r["curator"]
                col = QColor(self.colors.get(who) or rs.ACCENT) if who else None
                p.setPen(Qt.PenStyle.NoPen)
                if col is None:
                    p.setBrush(free)
                    p.drawRoundedRect(rect, 4, 4)
                else:
                    light = QColor(col)
                    light.setAlpha(55)
                    p.setBrush(light)
                    p.drawRoundedRect(rect, 4, 4)
                    share = 1.0 if r["finished"] else (r["approved"] / r["genes"]
                                                       if r["genes"] else 0.0)
                    if share > 0:
                        p.save()
                        p.setClipRect(QRectF(rect.left(), rect.top(),
                                             max(2.0, rect.width() * share), rect.height()))
                        p.setBrush(col)
                        p.drawRoundedRect(rect, 4, 4)
                        p.restore()
                # the block number inside, its curator under it
                p.setPen(QColor("white") if col is not None and (
                    r["finished"] or r["approved"] >= r["genes"] / 2) else muted)
                p.drawText(rect, Qt.AlignmentFlag.AlignCenter,
                           f"{r['number']}" + (" ✓" if r["finished"] else ""))
                p.setPen(col.darker(115) if col is not None else muted)
                p.drawText(QRectF(rect.left() - 3, rect.bottom() + 1, rect.width() + 6,
                                  self.NAME_H),
                           Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop,
                           fm.elidedText(who, Qt.TextElideMode.ElideMiddle,
                                         int(rect.width() + 6)) if who else "")
                if r["number"] == self.selected:
                    # a 2 px ring 2 px off the block on every side
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QPen(QColor(rs.ACCENT), 2))
                    p.drawRoundedRect(rect.adjusted(-3, -3, 3, 3), 6, 6)
        except Exception:                    # noqa: BLE001 - a Qt handler never raises
            pass
        finally:
            p.end()


def block_tip(r: dict) -> str:
    who = (f"{r['curator']}" + (", finished" if r["finished"] else "")
           if r["curator"] else "Free")
    return (f"Block {r['number']} ({r['where']})\n{who}\n"
            f"{r['approved']:,} of {r['genes']:,} genes approved"
            f" ({_share(r['approved'], r['genes']) or '0%'}), {r['confirmed']:,} confirmed")


class ConfirmDialog(QDialog):
    """A yes/no question in the Comment window's look: what will happen as the title,
    the consequences under it, Cancel and the action as small grey buttons."""

    def __init__(self, parent, title: str, text: str, yes: str) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        body, foot, c = tl._help_frame(self, title, "")
        self.text = QLabel(text, self)
        self.text.setWordWrap(True)
        body.addWidget(self.text)
        body.addStretch(1)
        foot.addStretch(1)
        self.cancel = tl._help_button("Cancel", self, c)
        self.cancel.clicked.connect(self.reject)
        self.yes = tl._help_button(yes, self, c)
        self.yes.clicked.connect(self.accept)
        foot.addWidget(self.cancel)
        foot.addWidget(self.yes)
        self.resize(440, self.sizeHint().height())
        self.cancel.setFocus()


def confirm(parent, title: str, text: str, yes: str) -> bool:
    return ConfirmDialog(parent, title, text, yes).exec() == QDialog.DialogCode.Accepted


class DangerDialog(QDialog):
    """A big warning before a step that changes the whole team (qian 2026-11-25): a
    red headline, what happens, and a box to tick before the action can be clicked."""

    def __init__(self, parent, title: str, headline: str, text: str, tick: str,
                 yes: str) -> None:
        from PySide6.QtWidgets import QCheckBox

        super().__init__(parent)
        self.setWindowTitle(title)
        body, foot, c = tl._help_frame(self, title, "")
        self.headline = QLabel(f"⚠  {headline}", self)
        self.headline.setWordWrap(True)
        f = QFont(self.headline.font())
        f.setBold(True)
        f.setPointSizeF(f.pointSizeF() + 3)
        self.headline.setFont(f)
        self.headline.setStyleSheet(f"color: {rs.RED};")
        body.addWidget(self.headline)
        self.text = QLabel(text, self)
        self.text.setWordWrap(True)
        body.addWidget(self.text)
        self.tick = QCheckBox(tick, self)
        body.addWidget(self.tick)
        body.addStretch(1)
        foot.addStretch(1)
        self.cancel = tl._help_button("Cancel", self, c)
        self.cancel.clicked.connect(self.reject)
        self.yes = tl._help_button(yes, self, c)
        self.yes.setStyleSheet(self.yes.styleSheet() + f" QPushButton {{ color: {rs.RED}; }}")
        self.yes.setEnabled(False)
        self.tick.toggled.connect(self.yes.setEnabled)
        self.yes.clicked.connect(self.accept)
        foot.addWidget(self.cancel)
        foot.addWidget(self.yes)
        # wrapped text gets the height it needs at this width: nothing is cut off
        # (qian 2026-11-25)
        wide = 520
        for lab in (self.headline, self.text):
            lab.setMinimumWidth(wide)
            lab.setMinimumHeight(lab.heightForWidth(wide) + 4)
        self.setMinimumWidth(wide + 80)
        self.adjustSize()
        self.cancel.setFocus()


def danger(parent, title: str, headline: str, text: str, tick: str, yes: str) -> bool:
    return DangerDialog(parent, title, headline, text, tick, yes).exec() == \
        QDialog.DialogCode.Accepted


class SwitchMemberDialog(QDialog):
    """Pick the member to work as on this computer: name, role and where that name
    works from; the one you are now is marked and cannot be picked."""

    def __init__(self, parent, rows: list[dict], me: str = "") -> None:
        super().__init__(parent)
        self.rows = rows
        self.setWindowTitle("Switch member")
        body, foot, c = tl._help_frame(self, "Switch member", "")
        self.table = QTableWidget(len(rows), 3, self)
        self.table.setHorizontalHeaderLabels(["Name", "Role", "Works from"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        rs.flat_table(self.table, 24)
        self.table.setStyleSheet(
            self.table.styleSheet().replace("border-radius: 6px", "border-radius: 8px")
            + "QTableWidget { selection-background-color: rgba(61,123,224,0.18);"
              " selection-color: palette(text); }")
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        grey = QColor(rs.muted(self))
        for r, row in enumerate(rows):
            role = "Manager" if row["role"] == tf.MANAGER else "Curator"
            cells = (row["name"], role + (" (you now)" if row["me"] else ""), row["where"])
            for col, text in enumerate(cells):
                it = QTableWidgetItem(text)
                if row["me"]:
                    it.setForeground(grey)
                    it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsSelectable)
                self.table.setItem(r, col, it)
        self.table.itemSelectionChanged.connect(self._update)
        self.table.cellDoubleClicked.connect(lambda _r, _c: self._enter())
        body.addWidget(self.table, 1)
        self.note = QLabel(
            "Your unsaved edits are kept as a save point under your current name. "
            "The role and the branch change with the name.", self)
        self.note.setWordWrap(True)
        self.note.setFont(rs.small_font(self))
        self.note.setStyleSheet(f"color: {c['muted'].name()};")
        body.addWidget(self.note)
        foot.addStretch(1)
        self.cancel = tl._help_button("Cancel", self, c)
        self.cancel.clicked.connect(self.reject)
        self.ok = tl._help_button("Switch", self, c)
        self.ok.clicked.connect(self.accept)
        foot.addWidget(self.cancel)
        foot.addWidget(self.ok)
        self.resize(520, min(460, 230 + 24 * len(rows)))
        self._update()

    def picked(self) -> str:
        rows = sorted({i.row() for i in self.table.selectedItems()})
        if rows and not self.rows[rows[0]]["me"]:
            return self.rows[rows[0]]["name"]
        return ""

    def _update(self) -> None:
        name = self.picked()
        self.ok.setEnabled(bool(name))
        self.ok.setText(f"Work as {name}" if name else "Switch")

    def _enter(self) -> None:
        if self.picked():
            self.accept()


def ask_member(parent, rows: list[dict], me: str = "") -> str:
    """The Switch member window: the name picked, or "" when cancelled."""
    d = SwitchMemberDialog(parent, rows, me)
    return d.picked() if d.exec() == QDialog.DialogCode.Accepted else ""


def open_settings(team) -> None:
    """The Team settings window: it stays open while a command picked there runs."""
    TeamSettingsDialog(team).exec()


class AddUserDialog(QDialog):
    """Add a member: the name a new person picks when they join, and their role
    (Curator or Manager). In the look of the Comment window: title, a rounded field,
    the rail's chevron drop-down, small light grey buttons."""

    ROLES = ((tf.CURATOR, "Curator", "Curates genes and approves them."),
             (tf.MANAGER, "Manager", "A curator who also adds members and gives the final "
                                     "confirmation."))

    def __init__(self, parent, taken=()) -> None:
        super().__init__(parent)
        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        self.taken = {clean_name(n).lower() for n in taken}
        self.setWindowTitle("Add a member")
        # no grey line under the title (qian 2026-11-23)
        body, foot, c = tl._help_frame(self, "Add a member", "")
        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)
        muted = f"color: {c['muted'].name()};"
        for row, text in enumerate(("Name", "Role")):
            lab = QLabel(text, self)
            lab.setFont(rs.small_font(self))
            lab.setStyleSheet(muted)
            grid.addWidget(lab, row, 0)
        self.name = QLineEdit(self)
        self.name.setPlaceholderText("For example Anna Keller")
        self.name.setFixedHeight(RAIL_FIELD_H + 4)
        self.name.textChanged.connect(self._update)
        self.name.returnPressed.connect(self._enter)
        grid.addWidget(self.name, 0, 1)
        self.role = rs.combo(self)
        for key, text, _hint in self.ROLES:
            self.role.addItem(text, key)
        self.role.setFixedHeight(RAIL_FIELD_H + 4)
        self.role.currentIndexChanged.connect(self._update)
        grid.addWidget(self.role, 1, 1)
        self.hint = QLabel("", self)
        self.hint.setFont(rs.small_font(self))
        self.hint.setWordWrap(True)
        grid.addWidget(self.hint, 2, 1)
        grid.setColumnStretch(1, 1)
        body.addLayout(grid)
        body.addStretch(1)
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.add = tl._help_button("Add", self, c)
        self.add.clicked.connect(self.accept)
        foot.addWidget(cancel)
        foot.addWidget(self.add)
        self._muted = muted
        self.resize(420, 225)
        self._update()
        self.name.setFocus()

    def is_taken(self) -> bool:
        return clean_name(self.name.text().strip()).lower() in self.taken

    def _update(self) -> None:
        name = self.name.text().strip()
        if name and self.is_taken():
            self.hint.setText(f"The name \"{name}\" is in the team already.")
            self.hint.setStyleSheet(f"color: {rs.RED};")
        else:
            self.hint.setText(self.ROLES[max(0, self.role.currentIndex())][2])
            self.hint.setStyleSheet(self._muted)
        self.add.setEnabled(bool(name) and not self.is_taken())

    def _enter(self) -> None:
        if self.add.isEnabled():
            self.accept()

    def values(self) -> tuple[str, str]:
        return self.name.text().strip(), str(self.role.currentData())


def ask_user(parent, taken=()) -> tuple[str, str]:
    """The Add a member window: (name, role), or ("", "") when cancelled."""
    d = AddUserDialog(parent, taken)
    if d.exec() != QDialog.DialogCode.Accepted:
        return "", ""
    return d.values()


def add_user(team) -> str:
    """Managers: add a member with a role to the team. The name added, or ""."""
    repo = team.repo()
    folder = team.folder(repo) if repo is not None else None
    if folder is None or not team.is_manager(repo):
        return ""
    try:
        taken = list(folder.members())
    except OSError:
        taken = []
    name, role = ask_user(team.owner, taken)
    if not name:
        return ""
    try:
        folder.add_member(name, role, by=repo.user)
    except (ValueError, OSError) as exc:
        team._say(str(exc), True)
        return ""
    team.event(f"added {name} to the team"
               + (" as a manager" if role == tf.MANAGER else ""), kind="role")
    team.editor.refresh()
    return name


def _share(a: int, b: int) -> str:
    """"0.3%": one decimal under 10 %, none above; "" without a total."""
    if not b:
        return ""
    x = 100 * a / b
    return f"{x:.0f}%" if x >= 10 or x == 0 else f"{x:.1f}%" if x >= 0.05 else "<0.1%"


def report_model(team, repo, t) -> dict:
    """The detailed report, counted on this copy (everyone's work up to the last
    Sync): per person the genes approved (every transcript approved, credited to who
    approved them), how many a manager confirmed, transcripts approved, and the
    length of the approved genes; the same for the team, with the totals they are
    shares of (all genes, all transcripts, all genes' length, the genome)."""
    doc = t.doc
    confirmed = set(team.approval(t, repo)["confirmed"])
    names = {clean_name(p["name"]).lower(): p for p in team.people(repo)}
    rows: dict[str, dict] = {}

    def row(key: str, name: str) -> dict:
        return rows.setdefault(key, {"name": name, "genes": 0, "confirmed": 0,
                                     "transcripts": 0, "bp": 0})

    for key, p in names.items():
        row(key, p["name"])["role"] = p["role"]
    total = {"name": "Team", "genes": 0, "confirmed": 0, "transcripts": 0, "bp": 0}
    all_tx = all_bp = 0
    days: list[tuple[str, str]] = []
    for gid, g in doc.genes.items():
        span = max(0, int(g.end) - int(g.start))
        all_bp += span
        all_tx += len(g.transcripts)
        for tr in g.transcripts:
            if tr.tag in tl.DONE_TAGS:
                who = tl.credit(g, tr)
                key = clean_name(who).lower() if who else ""
                row(key, who or "No name")["transcripts"] += 1
                total["transcripts"] += 1
        if tl.gene_done(g):
            who = tl.credit(g)
            key = clean_name(who).lower() if who else ""
            r = row(key, who or "No name")
            for x in (r, total):
                x["genes"] += 1
                x["confirmed"] += gid in confirmed
                x["bp"] += span
            # the day the gene was done: its last transcript's approval
            day = max((str(x.attrs.get(tl.APPROVED_AT, ""))[:10] for x in g.transcripts),
                      default="")
            if day:
                days.append((day, r["name"]))
    order = sorted(rows.items(), key=lambda kv: (kv[0] == "", kv[0] not in names,
                                                 -kv[1]["genes"], kv[1]["name"].lower()))
    people = [r for k, r in order if k in names or r["genes"] or r["transcripts"]]
    try:
        blocks = team.blocks(repo)
    except (VCSError, OSError):
        blocks = None
    return {"people": people, "team": total, "genes_all": len(doc.genes),
            "transcripts_all": all_tx, "bp_all": all_bp, "genome_bp": team.genome_bp(),
            "days": sorted(days), "blocks_all": None if blocks is None else len(blocks)}


class ProgressCharts(QWidget):
    """The plots on top of the Progress window (qian 2026-11-25): the team's genes
    and gene length done, each person's genes (the confirmed part darker), and the
    genes approved over time, the team and each person."""

    LEFT_W = 110

    def __init__(self, model: dict, colors: dict[str, str], parent=None) -> None:
        super().__init__(parent)
        self.model = model
        self.colors = colors
        n = len(model["people"])
        self.setMinimumHeight(max(200, 64 + 20 * n))

    def color(self, name: str) -> QColor:
        return QColor(self.colors.get(name) or rs.ACCENT)

    # --- painting
    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        try:
            w, h = self.width(), self.height()
            gap = 18
            cw = (w - 2 * gap) / 3
            for i, draw in enumerate((self._team, self._people, self._time)):
                r = QRectF(i * (cw + gap), 0, cw, h)
                self._panel(p, r)
                draw(p, r.adjusted(12, 8, -12, -10))
        except Exception:                    # noqa: BLE001 - a Qt handler never raises
            pass
        finally:
            p.end()

    def _ink(self) -> tuple[QColor, QColor, QColor]:
        pal = self.palette()
        text = pal.color(pal.ColorRole.WindowText)
        muted = QColor(text)
        muted.setAlpha(150)
        track = QColor(text)
        track.setAlpha(28)
        return text, muted, track

    def _panel(self, p: QPainter, r: QRectF) -> None:
        pal = self.palette()
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(pal.color(pal.ColorRole.Base))
        p.drawRoundedRect(r, 8, 8)

    def _title(self, p: QPainter, r: QRectF, text: str) -> float:
        ink, _m, _t = self._ink()
        f = QFont(self.font())
        f.setWeight(QFont.Weight.DemiBold)
        p.setFont(f)
        p.setPen(ink)
        p.drawText(QRectF(r.left(), r.top(), r.width(), 20),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, text)
        p.setFont(rs.small_font(self))
        return r.top() + 26

    def _bar(self, p: QPainter, r: QRectF, parts: list[tuple[float, QColor]],
             total: float, track: QColor) -> None:
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(track)
        p.drawRoundedRect(r, 3, 3)
        if total <= 0:
            return
        # one bar: only its outer ends are round, the parts meet straight with no
        # gap (qian 2026-11-25)
        widths = [max(2.0, r.width() * n / total) if n > 0 else 0.0 for n, _c in parts]
        filled = QRectF(r.left(), r.top(), min(r.width(), sum(widths)), r.height())
        x = r.left()
        for (n, col), ww in zip(parts, widths):
            if ww <= 0:
                continue
            p.save()
            p.setClipRect(QRectF(x, r.top(), ww, r.height()))
            p.setBrush(col)
            p.drawRoundedRect(filled, 3, 3)
            p.restore()
            x += ww

    def parts(self) -> list[tuple[str, int, QColor]]:
        """The pie's slices: genes confirmed, approved (not confirmed yet), not yet."""
        m = self.model
        t = m["team"]
        # shades of the text colour, never a member's colour (qian 2026-11-25:
        # green and blue read as Jiangzhao and Anna)
        ink, _m, _track = self._ink()

        def shade(alpha: int) -> QColor:
            c = QColor(ink)
            c.setAlpha(alpha)
            return c

        return [("Confirmed", t["confirmed"], shade(235)),
                ("Approved", max(0, t["genes"] - t["confirmed"]), shade(120)),
                ("Not yet", max(0, m["genes_all"] - t["genes"]), shade(32))]

    def _team(self, p: QPainter, r: QRectF) -> None:
        """A pie of the team's genes (qian 2026-11-25: the bars are on the Team page
        already)."""
        m = self.model
        ink, muted, _track = self._ink()
        y = self._title(p, r, "Team genes")
        parts = self.parts()
        total = sum(n for _w, n, _c in parts)
        d = min(r.bottom() - y - 4, r.width() * 0.45)
        pie = QRectF(r.left(), y + (r.bottom() - y - d) / 2, d, d)
        p.setPen(Qt.PenStyle.NoPen)
        if total <= 0:
            p.setBrush(parts[-1][2])
            p.drawEllipse(pie)
        else:
            at = 90 * 16
            for k, (_w, n, col) in enumerate(parts):
                if n <= 0:
                    continue
                span = -max(16, round(360 * 16 * n / total))
                if k == len(parts) - 1 or all(x[1] <= 0 for x in parts[k + 1:]):
                    span = -(360 * 16 - (90 * 16 - at))     # close the circle
                p.setBrush(col)
                p.drawPie(pie, at, span)
                at += span
        # the hole, with the share done in it
        pal = self.palette()
        hole = pie.adjusted(d * 0.22, d * 0.22, -d * 0.22, -d * 0.22)
        p.setBrush(pal.color(pal.ColorRole.Base))
        p.drawEllipse(hole)
        f = QFont(self.font())
        f.setWeight(QFont.Weight.DemiBold)
        p.setFont(f)
        p.setPen(ink)
        p.drawText(hole, Qt.AlignmentFlag.AlignCenter,
                   _share(parts[0][1] + parts[1][1], total) or "0%")
        p.setFont(rs.small_font(self))
        # the legend, with the numbers
        x = pie.right() + 14
        ly = pie.center().y() - 3 * 22 / 2
        for word, n, col in parts:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            p.drawRoundedRect(QRectF(x, ly + 4, 10, 10), 2, 2)
            p.setPen(ink)
            p.drawText(QRectF(x + 16, ly - 1, r.right() - x - 16, 20),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, word)
            p.setPen(muted)
            p.drawText(QRectF(x + 16, ly - 1, r.right() - x - 16, 20),
                       Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                       f"{n:,}")
            ly += 22
        p.setPen(muted)
        p.drawText(QRectF(x, ly + 2, r.right() - x, 18),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   f"of {m['genes_all']:,} genes")

    def _people(self, p: QPainter, r: QRectF) -> None:
        ink, muted, track = self._ink()
        y = self._title(p, r, "Genes approved by person")
        people = self.model["people"]
        if not people:
            return
        top = max(1, max(x["genes"] for x in people))
        fm = p.fontMetrics()
        left = min(self.LEFT_W, r.width() * 0.4)
        nw = max(fm.horizontalAdvance(f"{x['genes']:,}") for x in people) + 6
        bw = max(10.0, r.width() - left - nw)
        for x in people:
            p.setPen(ink)
            p.drawText(QRectF(r.left(), y, left - 6, 16),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                       fm.elidedText(x["name"], Qt.TextElideMode.ElideMiddle, int(left - 6)))
            col = self.color(x["name"])
            light = QColor(col)
            light.setAlpha(110)
            self._bar(p, QRectF(r.left() + left, y + 3, bw, 10),
                      [(x["confirmed"], col), (x["genes"] - x["confirmed"], light)],
                      top, track)
            p.setPen(muted)
            p.drawText(QRectF(r.right() - nw, y, nw, 16),
                       Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                       f"{x['genes']:,}")
            y += 20
        p.setPen(muted)
        p.drawText(QRectF(r.left(), y + 2, r.width(), 16),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   "Darker part: confirmed by a manager")

    def series(self) -> tuple[list[str], dict[str, list[int]]]:
        """Days with work, and the running count of genes approved by each day:
        "Team" and each person."""
        days = sorted({d for d, _n in self.model["days"]})
        out: dict[str, list[int]] = {"Team": [0] * len(days)}
        at = {d: i for i, d in enumerate(days)}
        for d, name in self.model["days"]:
            for key in ("Team", name):
                out.setdefault(key, [0] * len(days))[at[d]] += 1
        for key, xs in out.items():
            run = 0
            for i, n in enumerate(xs):
                run += n
                xs[i] = run
        return days, out

    def _time(self, p: QPainter, r: QRectF) -> None:
        ink, muted, track = self._ink()
        y = self._title(p, r, "Genes approved over time")
        days, series = self.series()
        box = QRectF(r.left() + 30, y + 4, r.width() - 34, r.bottom() - y - 44)
        if not days:
            p.setPen(muted)
            p.drawText(box, Qt.AlignmentFlag.AlignCenter, "No approved genes yet")
            return
        top = max(1, series["Team"][-1])
        p.setPen(track)
        for v in sorted({0, top // 2, top} if top >= 4 else {0, top}):
            yy = box.bottom() - box.height() * v / top
            p.drawLine(int(box.left()), int(yy), int(box.right()), int(yy))
            p.setPen(muted)
            p.drawText(QRectF(r.left(), yy - 8, 26, 16),
                       Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                       f"{v:,}")
            p.setPen(track)
        n = len(days)

        def pt(i: int, v: int):
            from PySide6.QtCore import QPointF

            x = box.left() + (box.width() * i / (n - 1) if n > 1 else box.width() / 2)
            return QPointF(x, box.bottom() - box.height() * v / top)

        from PySide6.QtGui import QPen

        order = [k for k in series if k != "Team"] + ["Team"]
        for key in order:
            xs = series[key]
            col = ink if key == "Team" else self.color(key)
            pen = QPen(col, 2.2 if key == "Team" else 1.6)
            p.setPen(pen)
            if n == 1:
                p.setBrush(col)
                p.drawEllipse(pt(0, xs[0]), 3, 3)
                continue
            path = QPainterPath(pt(0, xs[0]))
            for i in range(1, n):
                path.lineTo(pt(i, xs[i]))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawPath(path)
        p.setPen(muted)
        p.drawText(QRectF(box.left(), box.bottom() + 4, box.width(), 16),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, days[0])
        if n > 1:
            p.drawText(QRectF(box.left(), box.bottom() + 4, box.width(), 16),
                       Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, days[-1])
        # which line is whose
        x, ly = r.left(), box.bottom() + 24
        fm = p.fontMetrics()
        for key in ["Team"] + [k for k in series if k != "Team"]:
            col = ink if key == "Team" else self.color(key)
            tw = fm.horizontalAdvance(key)
            if x + 18 + tw > r.right():
                break
            p.setPen(QPen(col, 2.2))
            p.drawLine(int(x), int(ly + 8), int(x + 12), int(ly + 8))
            p.setPen(muted)
            p.drawText(QRectF(x + 16, ly, tw + 2, 16),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, key)
            x += 16 + tw + 12


class ReportDialog(QDialog):
    """Progress (one window since qian 2026-11-25, was Progress and Progress
    report): plots, then one row per person, the team, and the totals; genes,
    transcripts, confirmed, length and the share of the genome, blocks, last active."""

    MAX_PEOPLE = 8                      # members shown before the table scrolls

    HEAD = (("Person", ""),
            ("Genes approved", "Genes whose every transcript is approved, credited to who "
                               "approved them. The percentage is of all genes"),
            ("Transcripts approved", "Approved transcripts. The percentage is of all "
                                     "transcripts"),
            ("Confirmed", "Of the approved genes, those a manager confirmed. The "
                          "percentage is of all genes"),
            ("Length of those genes", "Summed length of the approved genes, start to end. "
                                      "The percentage is of the summed length of all genes"),
            ("Of the genome", "That length as a share of the whole genome sequence"),
            ("Blocks", "Blocks of genes the person took"),
            ("Last active", "When the person last used the app"))

    def __init__(self, parent, model: dict, team=None, people: dict | None = None) -> None:
        super().__init__(parent)
        self.model = m = model
        # the Team page has no list of people (qian 2026-11-23): a person's
        # progress window opens from their row here
        self.team = team
        self.people = people or {}          # name -> their row of progress_model
        self.setWindowTitle("Progress")
        # no grey line under the title (qian 2026-11-25)
        body, foot, c = tl._help_frame(self, "Progress", "")
        colors = {}
        for r in m["people"]:
            row_ = self.people.get(r["name"])
            if row_ is not None and row_.get("color"):
                colors[r["name"]] = row_["color"]
        self.charts = ProgressCharts(m, colors, self)
        body.addWidget(self.charts)
        # the team's numbers and the totals on rows of their own (qian 2026-11-25)
        self.rows = ([self.cells(r) for r in m["people"]] + [self.cells(m["team"])]
                     + [self.total_cells()])
        self.table = QTableWidget(len(self.rows), len(self.HEAD), self)
        self.table.setHorizontalHeaderLabels([h for h, _tip in self.HEAD])
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection
                                    if self.people else
                                    QTableWidget.SelectionMode.NoSelection)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        rs.flat_table(self.table, 24)
        self.table.setStyleSheet(
            self.table.styleSheet().replace("border-radius: 6px", "border-radius: 8px")
            + "QTableWidget { selection-background-color: rgba(61,123,224,0.18);"
              " selection-color: palette(text); }")
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setStretchLastSection(True)
        for col, (_h, tip) in enumerate(self.HEAD):
            self.table.horizontalHeaderItem(col).setToolTip(tip)
        bold = QFont(self.table.font())
        bold.setWeight(QFont.Weight.DemiBold)
        grey = QColor(c["muted"])
        for r, cells in enumerate(self.rows):
            for col, text in enumerate(cells):
                it = QTableWidgetItem(text)
                it.setToolTip(self.HEAD[col][1])
                if r == len(self.rows) - 2:
                    it.setFont(bold)
                elif r == len(self.rows) - 1:
                    it.setForeground(grey)
                    it.setToolTip("All genes, transcripts and blocks, and the genome length")
                if self.person_at(r) is None:
                    it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsSelectable)
                elif col == 0:
                    it.setToolTip("Double-click: their progress in detail. "
                                  "Right-click: more")
                self.table.setItem(r, col, it)
        # the table as tall as its rows (no grey note under it, qian 2026-11-25)
        # up to 8 members (+ Team and Total) without a scroll bar (qian 2026-11-25)
        self.table.setFixedHeight(self.table.horizontalHeader().sizeHint().height() + 6
                                  + 24 * min(len(self.rows), self.MAX_PEOPLE + 2))
        body.addWidget(self.table)
        # every block under the table: who took it and how far it is; many blocks
        # scroll inside their area, which grows with the window (qian 2026-11-25)
        self.blocks = None
        brows = (m.get("block_rows") or {}).get("rows") or []
        if brows:
            bcolors = dict((m.get("block_rows") or {}).get("colors") or {})
            bcolors.update(colors)
            head = QLabel(f"Blocks ({len(brows):,})", self)
            head.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
            f = QFont(head.font())
            f.setWeight(QFont.Weight.DemiBold)
            head.setFont(f)
            body.addWidget(head)
            self.blocks = BlockGrid(brows, bcolors, self)
            self.blocks.on_pick = self.go_to_block
            self.blocks.on_menu = self.block_menu
            from PySide6.QtWidgets import QScrollArea

            area = QScrollArea(self)
            area.setWidgetResizable(True)
            area.setFrameShape(QFrame.Shape.NoFrame)
            area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            area.setWidget(self.blocks)
            # the area takes any spare height of the window, and the blocks start at
            # its top: no gaps above or below the heading (qian 2026-11-25)
            # as tall as its blocks, at most 3 lines; more scroll (qian 2026-11-25)
            area.setFixedHeight(self.blocks.rows_height(930, 3) + 2)
            area.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
            self.block_area = area
            body.addWidget(area)
        self.copy = tl._help_button("Copy table", self, c)
        self.copy.clicked.connect(
            lambda: QGuiApplication.clipboard().setText(self.table_text()))
        # no "Show their progress" button: a double-click on a member opens their
        # window (qian 2026-11-25)
        self.table.cellDoubleClicked.connect(lambda r, _c: self.open_row(r))
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._menu)
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.accept)
        foot.addWidget(self.copy)
        foot.addStretch(1)
        foot.addWidget(close)
        # the window as tall as what it shows (qian 2026-11-25)
        self.resize(980, 100)
        self.resize(980, self.sizeHint().height())

    def go_to_block(self, r: dict) -> None:
        if self.team is not None and r.get("block") is not None and r["block"].spans:
            self.team._go_to_block(r["block"])

    def block_menu_for(self, r: dict):
        """A block's right-click menu (qian 2026-11-27): go to it, list its genes in
        Curate, then what the track's block menu offers: take a free one, give yours
        back or mark it finished; a manager gives it to a member or clears it."""
        from PySide6.QtWidgets import QMenu

        menu = QMenu(self)
        team = self.team
        if team is None:
            return menu
        k = r["number"]
        if r.get("block") is not None and r["block"].spans:
            menu.addAction(f"Go to block {k}", lambda: self.go_to_block(r))
            menu.addAction(f"Show the genes of block {k} in Curate",
                           lambda: self.show_block_genes(r))
            menu.addSeparator()
        if hasattr(team, "fill_block_entries"):
            team.fill_block_entries(menu, k)
        return menu

    def block_menu(self, r: dict, pos) -> None:
        menu = self.block_menu_for(r)
        if menu.actions():
            menu.exec(pos)
            self.refresh_blocks()

    def show_block_genes(self, r: dict) -> None:
        """The Curate list shows this block's genes, and the view goes to it."""
        lst = getattr(getattr(self.team.editor, "panel", None), "list", None)
        if lst is not None and hasattr(lst, "set_scope"):
            lst.set_scope(f"block:{r['number']}")
        self.go_to_block(r)

    def refresh_blocks(self) -> None:
        """After a block changed hands: the grid and the Blocks column again."""
        team = self.team
        if team is None or self.blocks is None:
            return
        try:
            t = team._track()
            repo = team.repo()
            if t is None or repo is None:
                return
            got = blocks_model(team, repo, t)
            colors = dict(self.blocks.colors)
            colors.update(got.get("colors") or {})
            self.blocks.set_rows(got.get("rows") or [], colors)
            self.people = {x["name"]: x for x in progress_model(team, repo, t)["people"]}
            m = self.model
            col = [h for h, _tip in self.HEAD].index("Blocks")
            rows = [self.cells(x) for x in m["people"]] + [self.cells(m["team"])]
            for i, cells in enumerate(rows):
                self.rows[i][col] = cells[col]
                it = self.table.item(i, col)
                if it is not None:
                    it.setText(cells[col])
        except (VCSError, OSError, KeyError, ValueError, AttributeError, RuntimeError):
            pass

    def person_at(self, r: int) -> dict | None:
        """The person of a table row (None: the Team row, or work with no name)."""
        people = self.model["people"]
        if not 0 <= r < len(people):
            return None
        return self.people.get(people[r]["name"])

    def open_row(self, r: int) -> None:
        row = self.person_at(r)
        if row is not None and self.team is not None:
            open_person(self.team, row)

    def _menu(self, pos) -> None:
        row = self.person_at(self.table.rowAt(pos.y()))
        if row is not None and self.team is not None and row.get("person") is not None:
            self.team.person_menu(row["person"],
                                  self.table.viewport().mapToGlobal(pos), self)

    def cells(self, r: dict) -> list[str]:
        m = self.model

        def of(n: int, total: int, text: str | None = None) -> str:
            share = _share(n, total)
            return (text or f"{n:,}") + (f"  ({share})" if share else "")

        blocks = last = ""
        person = self.people.get(r["name"])
        if person is not None and person.get("person") is not None:
            p = person["person"]
            n = len(p.get("blocks") or [])
            blocks = f"{n} block{'' if n == 1 else 's'}"
            last = ("now" if p.get("me") else _ago_text(p.get("last", "")))
        elif r is m["team"] and m.get("blocks_all") is not None:
            taken = sum(len((x.get("person") or {}).get("blocks") or [])
                        for x in self.people.values())
            blocks = f"{taken} block{'' if taken == 1 else 's'}"
        return [r["name"] + (" (manager)" if r.get("role") == tf.MANAGER else ""),
                of(r["genes"], m["genes_all"]),
                of(r["transcripts"], m["transcripts_all"]),
                of(r["confirmed"], m["genes_all"]),
                of(r["bp"], m["bp_all"], tl.mb(r["bp"])),
                _share(r["bp"], m["genome_bp"]) or "no genome length", blocks, last]

    def total_cells(self) -> list[str]:
        """What the shares are of: all genes, transcripts, their length, the genome
        and the blocks."""
        m = self.model
        return ["Total", f"{m['genes_all']:,}", f"{m['transcripts_all']:,}", "",
                tl.mb(m["bp_all"]), tl.mb(m["genome_bp"]) if m["genome_bp"] else "",
                (f"{m['blocks_all']:,} blocks" if m.get("blocks_all") is not None else ""),
                ""]

    def table_text(self) -> str:
        return "\n".join("\t".join(x) for x in
                         [[h for h, _t in self.HEAD]] + self.rows)


def _ago_text(when: str) -> str:
    from editbrowser.widgets.team_ui import _ago

    return _ago(when) if when else ""


def open_report(team) -> None:
    t = team._track()
    repo = team.repo()
    if t is None or repo is None:
        return
    people = {r["name"]: r for r in progress_model(team, repo, t)["people"]}
    m = report_model(team, repo, t)
    try:
        m["block_rows"] = blocks_model(team, repo, t)
    except (VCSError, OSError):
        m["block_rows"] = {}
    ReportDialog(team.owner, m, team, people).exec()


def person_model(team, repo, t, name: str) -> dict:
    """One person's work in detail, counted on this copy: the genes they approved
    (``genes``, ``confirmed``, ``waiting``, ``transcripts``, ``bp``), their blocks
    (each: genes, approved, confirmed, with a problem, finished), and what they did
    lately. ``problem``/``left``: in their blocks."""
    from editbrowser.backends import gene_models as gm
    from editbrowser.widgets.team_ui import _ago

    doc = t.doc
    key = clean_name(name).lower()
    confirmed = set(team.approval(t, repo)["confirmed"])
    try:        # the Curate page's "With problem" list (checks), plus marked by hand
        flagged = set(team.editor.review.gene_ids())
    except AttributeError:
        flagged = set()

    def problem(gid: str, g) -> bool:
        return gid in flagged or any(gm.curator_flag(x) == "problem"
                                     for x in g.transcripts)

    out = {"name": name, "genes": 0, "confirmed": 0, "transcripts": 0, "bp": 0,
           "problem": 0, "left": 0, "own": 0, "blocks": [], "events": []}
    for gid, g in doc.genes.items():
        for tr in g.transcripts:
            if tr.tag in tl.DONE_TAGS and clean_name(tl.credit(g, tr)).lower() == key:
                out["transcripts"] += 1
        if tl.gene_done(g) and clean_name(tl.credit(g)).lower() == key:
            out["genes"] += 1
            out["confirmed"] += gid in confirmed
            out["bp"] += max(0, int(g.end) - int(g.start))
    out["waiting"] = out["genes"] - out["confirmed"]
    blocks = team.blocks(repo)
    claims = team.claims(repo) if blocks is not None else {}
    for k in sorted(n for n, c in claims.items() if clean_name(c["name"]).lower() == key):
        b = blocks.get(k)
        if b is None:
            continue
        row = {"number": k, "where": b.where(), "genes": 0, "approved": 0, "confirmed": 0,
               "problem": 0, "done": bool(claims[k].get("done")), "block": b}
        for gid in b.genes:
            g = doc.genes.get(gid)
            if g is None:
                continue
            row["genes"] += 1
            if tl.gene_done(g):
                row["approved"] += 1
                row["confirmed"] += gid in confirmed
            if problem(gid, g):
                row["problem"] += 1
        out["blocks"].append(row)
        out["own"] += row["genes"]
        out["problem"] += row["problem"]
        out["left"] += row["genes"] - row["approved"]
    folder = team.folder(repo)
    try:
        events = list((folder.person(name).get("events") or [])) if folder is not None else []
    except OSError:
        events = []
    for e in reversed(events[-8:]):
        if isinstance(e, dict) and e.get("text"):
            out["events"].append((str(e["text"]), _ago(e.get("at", ""))))
    out["genes_all"] = len(doc.genes)
    out["genome_bp"] = team.genome_bp()
    return out


class PersonDialog(QDialog):
    """A click on a person: their numbers, their blocks with how far each is, and
    what they did lately. A double-click on a block goes to it."""

    def __init__(self, team, row: dict, model: dict) -> None:
        super().__init__(team.owner)
        self.team, self.model = team, model
        m = model
        self.setWindowTitle(m["name"])
        bits = ["Manager" if row.get("role") == tf.MANAGER else "Curator"]
        if not row.get("joined", True):
            bits.append("has not joined yet")
        elif row.get("live"):
            bits.append("working now")
        bits.append("counted on your copy, up to your last Sync")
        body, foot, c = tl._help_frame(self, m["name"], ", ".join(bits))
        muted = f"color: {c['muted'].name()};"
        base = m["own"] or m["genes_all"]
        tiles = QHBoxLayout()
        tiles.setSpacing(22)
        self.tiles: dict[str, str] = {}
        for key, label, value, tip in (
                ("approved", "genes approved", f"{m['genes']:,}",
                 f"Genes whose every transcript they approved: {_share(m['genes'], base)} "
                 + (f"of the {base:,} genes in their blocks" if m["own"] else
                    f"of all {base:,} genes")),
                ("confirmed", "confirmed", f"{m['confirmed']:,}",
                 "Of those, the genes a manager confirmed"),
                ("waiting", "waiting for a manager", f"{m['waiting']:,}",
                 "Approved, not confirmed by a manager yet"),
                ("problem", "with a problem", f"{m['problem']:,}" if m["own"] else "–",
                 "Genes in their blocks marked ✕ Problem, by the checks or by hand"),
                ("left", "not done in their blocks", f"{m['left']:,}" if m["own"] else "–",
                 "Genes in their blocks not approved yet")):
            cell = QVBoxLayout()
            cell.setSpacing(0)
            num = QLabel(value, self)
            f = QFont(num.font())
            f.setPointSizeF((f.pointSizeF() or 13.0) + 6.0)
            f.setWeight(QFont.Weight.DemiBold)
            num.setFont(f)
            lab = QLabel(label, self)
            lab.setFont(rs.small_font(self))
            lab.setStyleSheet(muted)
            for w in (num, lab):
                w.setToolTip(tip)
                cell.addWidget(w)
            tiles.addLayout(cell)
            self.tiles[key] = value
        tiles.addStretch(1)
        body.addLayout(tiles)
        self.bar = ProgressBar(8, self)
        color = row.get("color") or rs.ACCENT
        self.bar.set_pieces([
            (m["confirmed"] / (base or 1), color, False, f"{m['confirmed']:,} confirmed"),
            (m["waiting"] / (base or 1), color, True,
             f"{m['waiting']:,} approved, waiting for a manager")],
            "not done yet")
        body.addWidget(self.bar)
        self.more = QLabel(
            f"{_n(m['transcripts'], 'transcript')} approved; their approved genes cover "
            f"{tl.mb(m['bp'])}"
            + (f" ({_share(m['bp'], m['genome_bp'])} of the genome)" if m["genome_bp"] else ""),
            self)
        self.more.setFont(rs.small_font(self))
        self.more.setStyleSheet(muted)
        body.addWidget(self.more)

        def head(text: str) -> None:
            body.addSpacing(4)
            body.addWidget(rs.subhead(text, self))

        head("BLOCKS")
        heads = ["Block", "Where", "Approved", "Confirmed", "Problems", ""]
        self.table = QTableWidget(len(m["blocks"]), len(heads), self)
        self.table.setHorizontalHeaderLabels(heads)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        rs.flat_table(self.table, 24)
        self.table.setStyleSheet(
            self.table.styleSheet().replace("border-radius: 6px", "border-radius: 8px")
            + "QTableWidget { selection-background-color: rgba(61,123,224,0.18);"
              " selection-color: palette(text); }")
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        for r, b in enumerate(m["blocks"]):
            cells = (f"Block {b['number']}", b["where"],
                     f"{b['approved']:,} of {b['genes']:,}  ({_share(b['approved'], b['genes'])})",
                     f"{b['confirmed']:,}", f"{b['problem']:,}",
                     "finished" if b["done"] else "")
            for col, text in enumerate(cells):
                self.table.setItem(r, col, QTableWidgetItem(text))
        self.table.itemDoubleClicked.connect(lambda _i: self._go())
        self.table.setVisible(bool(m["blocks"]))
        self.table.setMaximumHeight(34 + 24 * min(8, max(1, len(m["blocks"]))))
        body.addWidget(self.table)
        self.no_blocks = QLabel("Holds no block.", self)
        self.no_blocks.setFont(rs.small_font(self))
        self.no_blocks.setStyleSheet(muted)
        self.no_blocks.setVisible(not m["blocks"])
        body.addWidget(self.no_blocks)
        head("LATELY")
        self.lately = QLabel("\n".join(f"{text} ({ago})" if ago else text
                                       for text, ago in m["events"]) or "Nothing yet.", self)
        self.lately.setFont(rs.small_font(self))
        self.lately.setStyleSheet(muted)
        self.lately.setWordWrap(True)
        body.addWidget(self.lately)
        body.addStretch(1)
        # no "Go to block" button (qian 2026-11-25); a double-click on a block goes
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.accept)
        foot.addStretch(1)
        foot.addWidget(close)
        self.resize(640, self.sizeHint().height())

    def _go(self) -> None:
        rows = sorted({i.row() for i in self.table.selectedItems()})
        if rows:
            self.team._go_to_block(self.model["blocks"][rows[0]]["block"])
            self.accept()


def open_person(team, row: dict) -> None:
    """A member's details: a click on them in the Team page or in the Progress report."""
    t = team._track()
    repo = team.repo()
    if t is None or repo is None:
        return
    PersonDialog(team, row, person_model(team, repo, t, row["name"])).exec()


# ------------------------------------------------------------------------------- panel

class TeamPanel(QWidget):
    """The Team page of the navigator rail.

    Not in a team yet: what team work is, and Start / Join. In a team: who you are,
    Sync and its status line, what waits for you, the team's progress and the people."""

    def __init__(self, team_menu) -> None:
        super().__init__()
        from editbrowser.widgets.genome_navigator import _ElidedLabel
        from editbrowser.widgets.track_item_popup import HoverTipBinder

        self.team = team_menu
        self.hints = HoverTipBinder(self)
        self._people_key = None
        self._todo_key = None
        self._members_key = None
        self.member_rows: list[MemberRow] = []
        self.model: dict = {}
        self.todo_rows: list[TodoRow] = []
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(8)
        self.buttons: dict[str, QPushButton] = {}
        # no ⋯ menu any more; an empty, hidden widget for callers that still place it
        self.more = QWidget(self)
        self.more.setFixedSize(0, 0)
        self.more.hide()

        # ---- not in a team
        self.intro = QWidget(self)
        ib = QVBoxLayout(self.intro)
        ib.setContentsMargins(0, 0, 0, 0)
        ib.setSpacing(6)
        self.intro_text = rs.note(
            "Curate this annotation together with your team. Each curator edits a "
            "personal copy. A single shared file, kept in a folder everyone can access "
            "(for example Dropbox or a network drive), exchanges the work gene by gene "
            "whenever you Sync. No server or account required.", self)
        ib.addWidget(self.intro_text)
        self.buttons["setup"] = rs.button("Start a team project…", self)
        self.buttons["join"] = rs.button("Join a team…", self)
        ib.addWidget(self.buttons["setup"])
        ib.addWidget(self.buttons["join"])
        self.intro_hint = rs.note("", self)
        ib.addWidget(self.intro_hint)
        box.addWidget(self.intro)

        # ---- in a team
        self.body = QWidget(self)
        bb = QVBoxLayout(self.body)
        bb.setContentsMargins(0, 0, 0, 0)
        bb.setSpacing(8)
        me = QHBoxLayout()
        me.setSpacing(8)
        self.avatar_host = QHBoxLayout()
        self.avatar_host.setContentsMargins(0, 0, 0, 0)
        me.addLayout(self.avatar_host)
        col = QVBoxLayout()
        col.setSpacing(0)
        self.me = _ElidedLabel("", self)
        f = QFont(self.me.font())
        f.setWeight(QFont.Weight.DemiBold)
        self.me.setFont(f)
        name_row = QHBoxLayout()
        name_row.setContentsMargins(0, 0, 0, 0)
        name_row.setSpacing(5)
        # as wide as the name (cut in the middle when the panel is narrow), so the
        # sign sits right after it
        self.me.setSizePolicy(QSizePolicy.Policy.Maximum, QSizePolicy.Policy.Preferred)
        name_row.addWidget(self.me, 1)
        # your name active on two computers: a red sign after it (qian 2026-11-26)
        self.two_pc = QLabel(self)
        self.two_pc.setCursor(Qt.CursorShape.PointingHandCursor)
        self.two_pc.hide()
        name_row.addWidget(self.two_pc, 0, Qt.AlignmentFlag.AlignVCenter)
        name_row.addStretch(1)
        col.addLayout(name_row)
        self.role = _ElidedLabel("", self)
        self.role.setFont(rs.small_font(self))
        self.role.setStyleSheet(f"color: {rs.muted(self)};")
        col.addWidget(self.role)
        me.addLayout(col, 1)
        bb.addLayout(me)
        for w in (self.me, self.role):
            w.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
            w.customContextMenuRequested.connect(
                lambda pos, w=w: self._shared_menu(w.mapToGlobal(pos)))

        # only you, no shared file yet: one clear way to make it a team
        self.solo_box = QWidget(self)
        sb = QVBoxLayout(self.solo_box)
        sb.setContentsMargins(0, 0, 0, 0)
        sb.setSpacing(6)
        sb.addWidget(rs.note(
            "This is not a team yet: only you work on it. Make it a team to choose a "
            "shared folder (for example Dropbox or a network drive) for the team's file. "
            "You become the manager and can then add your curators.", self))
        self.make_team_btn = rs.button("Make it a team…", self)
        self.make_team_btn.clicked.connect(lambda: (self.team.make_team(), self.refresh()))
        sb.addWidget(self.make_team_btn)
        bb.addWidget(self.solo_box)

        self.buttons["sync"] = rs.button("Sync with team", self)
        bb.addWidget(self.buttons["sync"])
        srow = QHBoxLayout()
        srow.setContentsMargins(0, 0, 0, 0)
        srow.setSpacing(5)
        self.status_dot = rs.dot(rs.GREEN, self, 7)
        srow.addWidget(self.status_dot, 0, Qt.AlignmentFlag.AlignVCenter)
        self.status = _ElidedLabel("", self)
        self.status.setFont(rs.small_font(self))
        self.status.setStyleSheet(f"color: {rs.muted(self)};")
        self.status.setCursor(Qt.CursorShape.PointingHandCursor)
        self.status.mousePressEvent = lambda _e: self._status_click()
        srow.addWidget(self.status, 1)
        self.history_link = QLabel("History", self)
        self.history_link.setFont(rs.small_font(self))
        self.history_link.setStyleSheet(f"color: {rs.muted(self)};")
        self.history_link.setCursor(Qt.CursorShape.PointingHandCursor)
        self.history_link.mousePressEvent = lambda _e: (self.team.history(), self.refresh())
        self.hints.bind(self.history_link, "History",
                        "All save points, your own and merged ones. Undo a save point or "
                        "return to an earlier one.")
        srow.addWidget(self.history_link, 0)
        self.status_row = QWidget(self)
        self.status_row.setLayout(srow)
        bb.addWidget(self.status_row)

        # what waits for you: only there when something does
        self.todo_box = QFrame(self)
        self.todo_box.setObjectName("todoBox")
        self.todo = QVBoxLayout(self.todo_box)
        self.todo.setContentsMargins(0, 0, 0, 0)
        self.todo.setSpacing(0)
        bb.addWidget(self.todo_box)

        # the team's progress
        self.progress_box = QWidget(self)
        pb = QVBoxLayout(self.progress_box)
        pb.setContentsMargins(0, 2, 0, 0)
        pb.setSpacing(5)
        head = QHBoxLayout()
        head.setSpacing(6)
        self.percent = QLabel("", self)
        f = QFont(self.percent.font())
        f.setPointSizeF((f.pointSizeF() or 13.0) + 9.0)
        f.setWeight(QFont.Weight.DemiBold)
        self.percent.setFont(f)
        head.addWidget(self.percent, 0, Qt.AlignmentFlag.AlignBottom)
        self.total = _ElidedLabel("", self)
        self.total.setFont(rs.small_font(self))
        self.total.setStyleSheet(f"color: {rs.muted(self)}; padding-bottom: 4px;")
        head.addWidget(self.total, 1, Qt.AlignmentFlag.AlignBottom)
        pb.addLayout(head)
        self.team_bar = ProgressBar(10, self)
        pb.addWidget(self.team_bar)
        trow = QHBoxLayout()
        trow.setContentsMargins(0, 0, 0, 0)
        trow.setSpacing(6)
        self.total2 = _ElidedLabel("", self)
        self.total2.setFont(rs.small_font(self))
        self.total2.setStyleSheet(f"color: {rs.muted(self)};")
        trow.addWidget(self.total2, 1)
        self.report_link = QLabel("Report", self)
        self.report_link.setFont(rs.small_font(self))
        self.report_link.setStyleSheet(f"color: {rs.muted(self)};")
        self.report_link.setCursor(Qt.CursorShape.PointingHandCursor)
        self.report_link.mousePressEvent = lambda _e: open_report(self.team)
        self.hints.bind(self.report_link, "Progress",
                        "Genes, transcripts and genome share for each member and for the "
                        "team. Select a member's row to see their progress in detail.")
        trow.addWidget(self.report_link, 0)
        pb.addLayout(trow)
        # a click on the percentage, the line next to it or the bar opens the
        # Progress window too (qian 2026-11-25)
        for w in (self.percent, self.total, self.team_bar):
            w.setCursor(Qt.CursorShape.PointingHandCursor)
            w.mousePressEvent = self._open_progress
        self.hints.bind(self.total2, "Reading the numbers",
                        "The big percentage: approved genes of all genes in the "
                        "annotation. A gene is approved when every transcript of it is.\n"
                        "The bar has one colour per person (hover a piece for the "
                        "name); Report has the numbers of each person.\n"
                        "Colours: full colour = confirmed by a manager, pale = approved and "
                        "waiting for a manager, grey = not done yet")
        bb.addWidget(self.progress_box)

        # the members: photo, name and role, no bars or numbers (qian 2026-11-23);
        # a click opens the member's details (blocks, progress, last actions)
        self.members_head = rs.subhead("Members", self)
        bb.addWidget(self.members_head)
        self.mates = QVBoxLayout()
        self.mates.setSpacing(1)
        bb.addLayout(self.mates)
        self.mates_empty = rs.note("", self)
        bb.addWidget(self.mates_empty)
        self.add_name = rs.button("+ Add a member…", self)
        self.add_name.clicked.connect(lambda: (self.team.add_name(), self._forget(),
                                               self.refresh()))
        self.hints.bind(self.add_name, "Add a member",
                        "Adds a name and a role (Curator or Manager). The new member "
                        "selects this name when joining the team.")
        bb.addWidget(self.add_name)
        # where the shared database is: file name, then its folder; a click shows it
        self.shared_box = QFrame(self)
        self.shared_box.setObjectName("sharedBox")
        self.shared_box.setCursor(Qt.CursorShape.PointingHandCursor)
        sb = QVBoxLayout(self.shared_box)
        sb.setContentsMargins(8, 4, 8, 5)
        sb.setSpacing(0)
        self.shared_head = rs.subhead("Shared team database", self.shared_box)
        sb.addWidget(self.shared_head)
        self.shared_name = _ElidedLabel("", self.shared_box)
        self.shared_name.setFont(rs.small_font(self))
        sb.addWidget(self.shared_name)
        self.shared_dir = _ElidedLabel("", self.shared_box)
        self.shared_dir.setFont(rs.small_font(self))
        self.shared_dir.setStyleSheet(f"color: {rs.muted(self)};")
        sb.addWidget(self.shared_dir)
        # "not reachable" on a line of its own, so the path is never cut by it
        self.shared_state = rs.note("Not reachable now (drive not connected?)",
                                    self.shared_box)
        self.shared_state.setStyleSheet(f"color: {rs.RED};")
        self.shared_state.hide()
        sb.addWidget(self.shared_state)
        self.shared_box.mousePressEvent = self._shared_press
        self.shared_box.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.shared_box.setMinimumWidth(0)
        bb.addWidget(self.shared_box)
        # your own files on this computer, the same look (qian 2026-11-24)
        self.local_boxes: dict[str, tuple] = {}
        # no card for the local database: it is always the annotation's file name plus
        # "_history_db.sqlite" in the same folder (qian 2026-11-27, 2026-12-05); the annotation's hover says so
        for key, head in (("gff", "Your local annotation"),):
            got = self._file_box(head)
            bb.addWidget(got[0])
            self.local_boxes[key] = got
        self.settings_btn = rs.button("Team settings…", self)
        self.settings_btn.clicked.connect(lambda: (open_settings(self.team), self.refresh()))
        self.hints.bind(self.settings_btn, "Team settings",
                        "Shared file, members and roles, block size, merging and branch. "
                        "All other commands are in the Team menu of the menu bar.")
        bb.addWidget(self.settings_btn)
        box.addWidget(self.body)
        # nothing shown until refresh() knows whether this is a team (qian 2026-11-24:
        # the team page flashed under the intro while the tracks were loading)
        self.intro.hide()
        self.body.hide()

        self._tick_timer = QTimer(self)
        self._tick_timer.setInterval(60_000)      # others' blocks and "x min ago"
        self._tick_timer.timeout.connect(self._tick)
        self._tick_timer.start()

        # every command keeps a (hidden) button, so it can be enabled and triggered
        for key, _text, _slot in team_menu.COMMANDS:
            if key not in self.buttons:
                self.buttons[key] = QPushButton(self)
                self.buttons[key].hide()
        for key, _text, slot in team_menu.COMMANDS:
            self.buttons[key].clicked.connect(
                lambda _on=False, f=getattr(team_menu, slot): (f(), self.refresh()))
        for w in (self, self.intro_text, self.buttons["setup"], self.buttons["join"],
                  self.buttons["sync"], self.add_name, self.settings_btn,
                  self.make_team_btn):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)
        self.setStyleSheet(rs.RAIL_QSS + """
QFrame#todoBox { border: 1px solid palette(midlight); border-radius: 6px; }
QFrame#sharedBox { border: 1px solid palette(midlight); border-radius: 6px; }
QFrame#sharedBox:hover { background: palette(alternate-base); }
QFrame#todoRow:hover { background: palette(alternate-base); }
QFrame#todoLine { background: palette(midlight); border: none; }
""")

    # ------------------------------------------------------------------ small parts

    def _open_progress(self, event) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            open_report(self.team)

    def _tick(self) -> None:
        if self.isVisible() and self.team.repo() is not None:
            self.team.refresh_claims()
            self._people_key = None
            self.refresh()

    def shared_path(self) -> str:
        repo = self.team.repo()
        return str(repo.remote) if repo is not None and repo.remote else ""

    def reveal_shared(self) -> None:
        from editbrowser.ui.platform import reveal_in_file_manager

        path = self.shared_path()
        if path and Path(path).exists():
            reveal_in_file_manager(Path(path))

    def _photo_press(self, event) -> None:
        """Your photo in the header: a click chooses a photo, a right-click (or
        Control-click) shows the shared file (qian 2026-11-26: the hover says so)."""
        right = event.button() == Qt.MouseButton.RightButton or (
            event.button() == Qt.MouseButton.LeftButton
            and event.modifiers() & Qt.KeyboardModifier.MetaModifier)
        if right:
            self._shared_menu(event.globalPosition().toPoint())
            return
        self.team.my_photo()
        self._forget()
        self.refresh()

    def _shared_press(self, event) -> None:
        if event.button() == Qt.MouseButton.RightButton:
            self._shared_menu(event.globalPosition().toPoint())
        else:
            self.reveal_shared()

    def _file_box(self, head: str) -> tuple:
        """A small box for one file: a grey head, its name and its folder; a click
        shows it in the file manager, a right-click copies its path."""
        from editbrowser.widgets.genome_navigator import _ElidedLabel

        box_ = QFrame(self)
        box_.setObjectName("sharedBox")
        box_.setCursor(Qt.CursorShape.PointingHandCursor)
        lay = QVBoxLayout(box_)
        lay.setContentsMargins(8, 4, 8, 5)
        lay.setSpacing(0)
        lay.addWidget(rs.subhead(head, box_))
        name_ = _ElidedLabel("", box_)
        name_.setFont(rs.small_font(self))
        lay.addWidget(name_)
        dir_ = _ElidedLabel("", box_)
        dir_.setFont(rs.small_font(self))
        dir_.setStyleSheet(f"color: {rs.muted(self)};")
        lay.addWidget(dir_)
        box_.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        box_.setMinimumWidth(0)
        box_.path = ""

        def press(event, b=box_, what=head.lower()):
            from editbrowser.ui.platform import reveal_in_file_manager

            path = Path(b.path) if b.path else None
            if path is None:
                return
            if event.button() == Qt.MouseButton.RightButton:
                menu = QMenu(self)
                menu.addAction("Show in the file manager",
                               lambda: reveal_in_file_manager(path)).setEnabled(path.exists())
                menu.addAction(f"Copy the path of {what}",
                               lambda: QGuiApplication.clipboard().setText(str(path)))
                menu.exec(event.globalPosition().toPoint())
            elif path.exists():
                reveal_in_file_manager(path)
        box_.mousePressEvent = press
        return box_, name_, dir_

    def _fill_local(self, repo) -> None:
        files = {"gff": getattr(repo, "working", None), "db": getattr(repo, "path", None)}
        db = files["db"]
        tips = {"gff": "The annotation you edit on this computer. Changes reach the team "
                       "only when you Sync."
                       + (f"\nIts database ({Path(str(db)).name}) is always kept in the "
                          "same folder." if db else ""),
                "db": "All save points of your annotation and the team records from your "
                      "last Sync, stored on this computer."}
        for key, (box_, name_, dir_) in self.local_boxes.items():
            path = Path(str(files[key])) if files[key] else None
            box_.setVisible(path is not None)
            if path is None:
                continue
            box_.path = str(path)
            name_.setText(path.name)
            dir_.setText(short_path(str(path.parent)))
            name_.setToolTip(" ")
            dir_.setToolTip(" ")
            self.hints.bind(box_, "Your local annotation" if key == "gff" else "Your local database",
                            f"{path}\n{tips[key]}")    # no click hints (qian 2026-11-25)

    def _fill_shared(self, repo, solo: bool) -> None:
        self._fill_local(repo)
        self.shared_box.setVisible(not solo)
        if solo:
            return
        path = Path(str(repo.remote))
        there = path.exists()
        self.shared_name.setText(path.name)
        self.shared_dir.setText(short_path(str(path.parent)))
        self.shared_state.setVisible(not there)
        self.shared_dir.setToolTip(" ")       # the card below, not the plain tooltip
        self.shared_name.setToolTip(" ")
        self.hints.bind(self.shared_box, "Shared team database",
                        f"{path}\nThe team's shared file. Every Sync reads from and "
                        "writes to it." + ("" if there else "\nIt cannot be reached at "
                                           "the moment. Check that the drive is "
                                           "connected."))

    def _fill_members(self) -> None:
        team = self.team
        people = self.model.get("people", [])
        from editbrowser.widgets import team_ui

        if hasattr(team, "_update_badge"):
            team._update_badge()         # the Team tab's number follows what is shown
        key = repr([(r["name"], r["role"], r["me"], r["joined"], r["live"], r["color"],
                     r["blocks"], r["line"],
                     (r["incoming"] or {}).get("genes"), (r["incoming"] or {}).get("when"),
                     r["to_confirm"], len(_two_pcs(r)))
                    for r in people]) + repr(sorted(team_ui._PHOTOS))
        if key == self._members_key:
            return
        self._members_key = key
        self._clear(self.mates)
        self.member_rows = []
        for r in people:
            row = MemberRow(r, self)
            row.on_click = lambda _pos, r=r: open_person(team, r)
            if r.get("incoming") and hasattr(team, "mate_news_dialog"):
                row.on_news = lambda m=r["incoming"]: (team.mate_news_dialog(m),
                                                       self._forget(), self.refresh())
            if r.get("to_confirm"):
                row.on_confirm = lambda n=r["name"]: (team.approval_dialog(n),
                                                      self._forget(), self.refresh())
            row.on_menu = lambda pos, p=r["person"]: (team.person_menu(p, pos, self),
                                                      self._forget(), self.refresh())
            self.hints.bind(row, *row.tip())
            self.mates.addWidget(row)
            self.member_rows.append(row)
        self.members_head.setText(f"Members ({len(people)})")

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        """A right-click anywhere on the Team page that has no menu of its own (the
        space round Sync, the numbers): the Team menu of your name, not the rail's
        Expand all / Collapse all, which fold nothing here (qian 2026-11-27)."""
        try:
            self._shared_menu(event.globalPos())
        except Exception:                    # noqa: BLE001 - a Qt handler never raises
            pass
        event.accept()

    def _shared_menu(self, global_pos) -> None:
        """Right-click on your name or photo (qian 2026-11-26)."""
        menu = self.header_menu()
        if menu is not None:
            menu.exec(global_pos)

    def header_menu(self):
        """Your photo, the shared file and your own folder, and the team's everyday
        windows (the menu, not shown yet)."""
        import platform as _platform

        from editbrowser.ui.platform import reveal_in_file_manager
        from editbrowser.widgets.team_ui import _PHOTOS

        team = self.team
        repo = team.repo()
        if repo is None:
            return None
        menu = QMenu(self)
        system = _platform.system()
        finder = ("Finder" if system == "Darwin" else "Explorer" if system == "Windows"
                  else "the file manager")

        def then(fn):
            def go() -> None:
                fn()
                self._forget()
                self.refresh()
            return go

        team_on = bool(repo.remote)
        if team_on:
            menu.addAction("Choose a photo…", then(team.my_photo))
            if repo.user in _PHOTOS:
                menu.addAction("Remove my photo", then(lambda: team.remove_photo(repo.user)))
            menu.addSeparator()
            path = Path(repo.remote)
            menu.addAction(f"Show the shared file in {finder}",
                           lambda: reveal_in_file_manager(path)).setEnabled(path.exists())
            menu.addAction("Copy the shared file's path",
                           lambda: QGuiApplication.clipboard().setText(str(path)))
        mine = Path(repo.path)
        menu.addAction(f"Show my local folder in {finder}",
                       lambda: reveal_in_file_manager(mine)).setEnabled(mine.exists())
        if team_on:
            menu.addSeparator()
            menu.addAction("Sync with team", then(team.sync))
            menu.addAction("History…", then(team.history))
            menu.addAction("Members…", then(team.curator_names))
            menu.addAction("Team settings…", then(team.settings_window))
        return menu

    @staticmethod
    def _clear(lay) -> None:
        while lay.count():
            item = lay.takeAt(0)
            w = item.widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()
            elif item.layout() is not None:
                TeamPanel._clear(item.layout())

    def waiting_lines(self) -> list[str]:
        """The status line and every "waits for you" row, as text."""
        out = [self.status.full_text()] if not self.status_row.isHidden() else []
        return out + [r.full_text() for r in self.todo_rows]

    def _comments(self, threads: list[dict], at: QWidget) -> None:
        """Open the one comment, or choose among several."""
        if len(threads) == 1:
            self.team.open_thread(threads[0])
        elif threads:
            menu = QMenu(self)
            for h in threads[:12]:
                text = " ".join(str(h.get("text", "")).split())
                menu.addAction(f"{h.get('by', '?')}: {text[:60]}{'…' if len(text) > 60 else ''}",
                               lambda h=h: self.team.open_thread(h))
            menu.addSeparator()
            menu.addAction("New comment…", self.team.new_comment)
            menu.exec(at.mapToGlobal(at.rect().bottomLeft()))
        self._todo_key = None
        self.refresh()

    def _todo_items(self, state: dict, info: dict, repo) -> list[tuple]:
        """(text, count or None, colour, slot) for everything that waits."""
        team = self.team
        act = lambda f: (lambda: (f(), self.refresh()))     # noqa: E731
        out = []
        if info["remote"] and not Path(info["remote"]).is_file():
            out.append(("Shared file not found: connect its drive, or choose it again",
                        None, rs.RED, act(team.relink)))
        from editbrowser.widgets.team_ui import BRANCH_PREFIX, _who
        # teammates' new work shows under each member's name (MemberRow), not here

        if repo.head != BRANCH_PREFIX + clean_name(info["me"]):
            out.append((f"You are on {_who(repo.head)}'s branch; Sync shares onto it",
                        None, rs.AMBER, act(team.switch_branch)))
        n = state["conflicts"]
        if n:
            who = _who(info["merging"].removeprefix(SHARED)) or "a teammate"
            out.append((f"{'gene' if n == 1 else 'genes'} changed both by you and by {who}: "
                        "choose which stays", n, rs.AMBER, act(team.resolve)))
        two = state["two_mine"]
        if two and not n:
            others = sorted({w for x in two for w in (x.shown_by, x.kept_by)
                             if clean_name(w).lower() != clean_name(info["me"]).lower()})
            # called a Sync conflict (qian 2026-11-26)
            out.append((f"Sync conflict{'' if len(two) == 1 else 's'}"
                        + (f" (with {', '.join(others)})" if others else ""),
                        len(two), rs.VIOLET, act(team.resolve)))
        rest = len(state["two"]) - len(two)
        if rest:
            out.append((f"Sync conflict{'' if rest == 1 else 's'} for their curators",
                        rest, rs.VIOLET, act(team.resolve)))
        ap = team.approval(team._track(), repo)
        # genes returned to you are on the status line under Sync (qian 2026-11-25)
        if ap["waiting"] and repo.remote and team.is_manager(repo):
            # each member's count is under their name (qian 2026-11-24); only genes
            # whose curator is not a member stay here
            members = {clean_name(p["name"]).lower() for p in team.people(repo)}
            k = sum(1 for u in ap["waiting"]
                    if clean_name(ap["curator"].get(u, "")).lower() not in members)
            if k:
                out.append((f"checked {'gene' if k == 1 else 'genes'} to confirm "
                            "(curator not in the team)", k, rs.ACCENT,
                            act(team.approval_dialog)))
        # comments show only on the card of the gene or transcript selected
        # (qian 2026-11-24), never as a row here
        # your name on two computers: the red sign after your name says it now
        # (qian 2026-11-26), not a row here
        missing = team.missing_evidence(repo) if repo.remote else []
        if missing:
            out.append(("Add the team's evidence tracks: "
                        + ", ".join(p.name for p in missing[:3])
                        + (" and more" if len(missing) > 3 else ""), None, rs.ACCENT,
                        act(team.add_team_evidence)))
        return out

    def _fill_todo(self, items: list[tuple]) -> None:
        key = [(t, c, col, s is not None) for t, c, col, s in items]
        if key == self._todo_key:
            for row, item in zip(self.todo_rows, items):
                row.slot = item[3]
            return
        self._todo_key = key
        self._clear(self.todo)
        self.todo_rows = []
        for i, (text, count, color, slot) in enumerate(items):
            if i:
                line = QFrame(self.todo_box)
                line.setObjectName("todoLine")
                line.setFixedHeight(1)
                self.todo.addWidget(line)
            row = TodoRow(text, count, color, slot, self.todo_box)
            self.todo.addWidget(row)
            self.todo_rows.append(row)
        nums = [r.num for r in self.todo_rows if r.num is not None]
        wide = max((x.sizeHint().width() for x in nums), default=0)
        for x in nums:                      # the counts in one column, right-aligned
            x.setFixedWidth(wide)
        self.todo_box.setVisible(bool(items))

    def _returned_mine(self, repo) -> list[str]:
        t = self.team._track()
        try:
            return list(self.team.approval(t, repo)["returned_mine"]) if t else []
        except Exception:                 # noqa: BLE001 - the status line never fails
            return []

    def _status_click(self) -> None:
        repo = self.team.repo()
        if repo is not None and self._returned_mine(repo):
            self.team.returned_dialog()
        else:
            self.team.changes()
        self.refresh()

    def _fill_status(self, info: dict, repo) -> None:
        bits, color = [], rs.GREEN
        # a manager's return comes first, in red: it asks for work (qian 2026-11-25)
        back = self._returned_mine(repo)
        if back:
            k = len(back)
            bits.append(f"{k} approved gene{'' if k == 1 else 's'} returned to you")
            color = rs.RED
        amber = rs.RED if back else rs.AMBER
        if info["unsaved"]:
            bits.append(f"{_n(info['unsaved'], 'edit')} not shared")
            color = amber
        elif info["maybe_dirty"]:
            bits.append("Saved edits not shared")
            color = amber
        elif info["unshared"]:
            bits.append("Your work is not shared yet")
            color = amber
        names = [m["name"] for m in info["mates"] if m["new"]]
        if names:
            bits.append("New work from " + ", ".join(names))
            if color == rs.GREEN:
                color = rs.VIOLET
        text = "; ".join(bits) or "Up to date"
        self.status.setText(text)
        self.status_dot.setStyleSheet(f"background: {color}; border-radius: 3px;")
        more = []
        if info["fetched"]:
            more.append(f"Shared file checked {info['fetched']}")
        if self.team.last_result:
            more.append(self.team.last_result)
        self.hints.bind(self.status, text, "\n".join(more))
        # the words themselves turn red with a return, so it is not missed
        self.status.setStyleSheet(f"color: {rs.RED if back else rs.muted(self)};")
        self.hints.bind(self.buttons["sync"], "Sync with team",
                        "Saves a restore point of your edits, merges new changes from "
                        "other members gene by gene, and uploads your changes to the "
                        "shared file.",
                        self.team.last_result)

    def _fill_progress(self, repo) -> None:
        team = self.team
        m = progress_model(team, repo, team._track())
        key = repr([(k, v) for k, v in m.items() if k != "people"]) + repr(
            [{k: v for k, v in r.items() if k != "person"} for r in m["people"]]) + repr(
            [len(_two_pcs(r)) for r in m["people"]]) + repr(
            sorted(__import__("editbrowser.widgets.team_ui", fromlist=["_PHOTOS"])._PHOTOS))
        if key == self._people_key:
            return
        self._people_key = key
        self.model = m
        total = m["total"] or 1
        self.percent.setText(f"{pct(m['done'], m['total'])}%")
        self.total.setText(f"{m['done']:,} of {m['total']:,} genes approved")
        wait = m["done"] - m["confirmed"]
        self.total2.setText(f"{m['confirmed']:,} confirmed; {wait:,} waiting")
        pieces = []
        for r in m["people"]:
            w = r["genes"] - r["confirmed"]
            pieces.append((r["confirmed"] / total, r["color"], False,
                           f"{r['name']}: {_n(r['confirmed'], 'gene')} confirmed"))
            pieces.append((w / total, r["color"], True,
                           f"{r['name']}: {_n(w, 'gene')} approved, waiting for a manager"))
        if m["others"]:
            pieces.append((m["others"] / total, rs.muted(self), False,
                           f"{_n(m['others'], 'gene')} approved before the team started, "
                           "or with no name"))
        self.team_bar.set_pieces(pieces, f"{m['total'] - m['done']:,} genes not done yet")

    def _forget(self) -> None:
        self._people_key = None
        self._members_key = None
        self._todo_key = None

    # ------------------------------------------------------------------ filling

    def showEvent(self, e) -> None:  # noqa: N802
        if not self.intro.isVisibleTo(self) and not self.body.isVisibleTo(self):
            try:
                self.refresh()               # the right page from the first paint
            except Exception:                # noqa: BLE001 - never raise in a Qt handler
                self.intro.show()
        super().showEvent(e)

    def _fill_two_pc(self, team, solo: bool) -> None:
        """The red sign after your name while it is also active on another computer
        (as read at app open and at Sync)."""
        from editbrowser.widgets.team_ui import two_pc_text, warn_pixmap

        others = [] if solo else list(getattr(team, "_other_pcs", None) or [])
        self.two_pc.setVisible(bool(others))
        if others:
            self.two_pc.setPixmap(warn_pixmap(14, self))
            title, text = two_pc_text("", others, True)
            self.hints.bind(self.two_pc, title, text)
            self.two_pc.tip_title = title

    def refresh(self) -> None:
        from editbrowser.widgets.team_ui import set_photos

        team = self.team
        state = team.state()
        for key, b in self.buttons.items():
            b.setEnabled(state["enabled"].get(key, False))
        on = state["repo"] is not None
        self.intro.setVisible(not on)
        self.body.setVisible(on)
        if not on:
            self.intro_hint.setText(
                "" if state["enabled"]["setup"] else
                "To start a team project, first open an annotation for editing (right-click "
                "a GFF3 track > Edit gene models). Joining a team needs nothing open.")
            self.intro_hint.setVisible(bool(self.intro_hint.text()))
            return
        info = team.overview()
        repo = state["repo"]
        solo = not repo.remote
        boss = not solo and team.is_manager(repo)
        self.me.setText(info["me"])
        self._fill_two_pc(team, solo)
        self.role.setText("only you (no team yet)" if solo else
                          ("Manager" if boss else "Curator"))
        tip = [info["me"],
               ("Manager: adds names, makes other managers and gives the final approval"
                if boss else "Curator" if not solo else
                "Make it a team to share the work and add curators")]
        if not solo:
            tip.append(f"Shared file: {repo.remote}\nBranch: {repo.head}\n"
                       "Click the photo to choose a photo of you. Right-click the name "
                       "or the photo for more: your photo, the shared file, Sync, "
                       "History, Members and Team settings")
        for w in (self.me, self.role):
            self.hints.bind(w, *tip)
        folder = team.folder(repo)
        try:
            set_photos(folder.photos() if folder is not None else {})
        except OSError:
            pass
        self._clear(self.avatar_host)
        a = _photo(info["me"], self, 28, team.color_of(info["me"], repo) if not solo else None,
                   False)
        if not solo:
            a.setCursor(Qt.CursorShape.PointingHandCursor)
            a.mousePressEvent = self._photo_press
            self.hints.bind(a, *tip)
        self.avatar_host.addWidget(a)
        self.solo_box.setVisible(solo)
        n = state["conflicts"]
        self.buttons["sync"].setVisible(not n and not solo)
        self.status_row.setVisible(not solo)
        self._fill_status(info, repo)
        self._fill_todo(self._todo_items(state, info, repo))
        if not solo:
            team.live_start(repo)
        if team.block_info(repo) is not None:      # the band in the editing track
            team.show_blocks(team._track(), repo, team.blocks(repo), team.claims(repo))
        self.progress_box.setVisible(not solo)
        if solo:
            self.model = {}
            self._people_key = None
        else:
            self._fill_progress(repo)
        self._fill_members()
        self.members_head.setVisible(not solo)
        self._fill_shared(repo, solo)
        alone = not solo and len(self.model.get("people", ())) <= 1
        self.mates_empty.setVisible(alone)
        self.mates_empty.setText(
            "No members yet. Add each member by name below. They then join from their "
            "own computer by selecting the shared team file." if boss else
            "No one else has joined yet. Members appear here once they join.")
        self.add_name.setVisible(boss)
        self.settings_btn.setVisible(True)
