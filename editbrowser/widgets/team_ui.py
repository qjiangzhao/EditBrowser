"""The Team menu: curating gene models as a team with genome_vcs.

genome_vcs (a package of its own, beside editbrowser) keeps every version of the curated
annotation in ``<file>_history_db.sqlite`` next to it: commits, one branch per curator, and a merge
that works gene by gene, then transcript by transcript. A *shared copy* is one more
``_team_history_db.sqlite`` file in a folder everyone reaches (Dropbox or a network drive):
Share sends your branch there, Get others' work brings theirs back and merges it. No git,
no server, no account."""

from __future__ import annotations

import re

import functools
import os
import sqlite3
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, QSettings, Qt, QTimer
from PySide6.QtGui import (QColor, QFont, QGuiApplication, QIcon, QImage, QPainter, QPainterPath,
                           QPen, QPixmap)
from PySide6.QtWidgets import (
    QApplication,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genome_vcs import Repository, VCSError
from genome_vcs import repository as vrepo
from genome_vcs import diff as vdiff
from genome_vcs import serialization as vser
from genome_vcs import team_files as tf
from genome_vcs.repository import change_kind
from genome_vcs.merge import CONFLICT_ATTR, default_prefer
from genome_vcs.repository import SHARED, clean_name
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets import team_live as tl
from editbrowser.widgets.team_more import TeamMore
from editbrowser.widgets import team_safety as ts

BRANCH_PREFIX = "curator/"
_NAME_KEY = "team/name"
_COMPUTER_KEY = "team/computer_id"
DONE_TAGS = ("Approved", "Finished", "Confirmed")


def this_computer() -> tuple[str, str]:
    """(a lasting id of this computer, its name as people know it)."""
    import uuid

    cid = str(QSettings().value(_COMPUTER_KEY, "") or "")
    if not cid:
        cid = uuid.uuid4().hex[:12]
        QSettings().setValue(_COMPUTER_KEY, cid)
    return cid, computer_name()


@functools.lru_cache(maxsize=1)
def computer_name() -> str:
    """The computer's own name as people see it (macOS: "Qian's MacBook Pro", from
    System Settings > General > Sharing), not the network host name, which macOS
    often leaves at just "Mac" (qian 2026-11-25)."""
    import platform
    import socket
    import subprocess

    if platform.system() == "Darwin":
        try:
            got = subprocess.run(["/usr/sbin/scutil", "--get", "ComputerName"],
                                 capture_output=True, text=True, timeout=2).stdout.strip()
            if got:
                return got
        except (OSError, subprocess.SubprocessError):
            pass
    return (os.environ.get("COMPUTERNAME") or socket.gethostname().split(".")[0]
            or platform.node() or "this computer")


def login_name() -> str:
    """The account signed in to this computer ("" when unknown)."""
    import getpass

    try:
        return getpass.getuser()
    except Exception:                     # noqa: BLE001 - no account name is fine
        return ""


def works_from(c: dict, when: str = "last") -> str:
    """One computer of a member, for the Members tables: computer · account · the
    member's own folder, and the day ("Qian's MacBook Pro · qian · Anna_work, 24 Nov").
    Older records have only the host."""
    parts = [c.get("host") or "?"]
    if c.get("login"):
        parts.append(c["login"])
    if c.get("folder"):
        parts.append(Path(c["folder"]).name or c["folder"])
    day = _day(c.get(when, "")) if c.get(when) else ""
    return ", ".join(parts) + (f", {day}" if day else "")


TWO_PC_S = 3 * 3600          # a computer that opened or Synced a name in the last 3 h


def active_computers(comps) -> list[dict]:
    """A member's computers that opened the team or Synced in the last 3 hours,
    newest first (read at app open and at Sync only; nothing on a timer)."""
    from editbrowser.widgets.team_more import _age_s

    rows = ([dict(v, id=k) for k, v in comps.items()] if isinstance(comps, dict)
            else list(comps or []))
    live = [c for c in rows if _age_s(str(c.get("last", ""))) < TWO_PC_S]
    return sorted(live, key=lambda c: str(c.get("last", "")), reverse=True)


def two_pc_text(name: str, others: list[dict], me: bool) -> tuple[str, str]:
    """The warning for one name active on two computers: (title, text)."""
    where = "; ".join(f"{c.get('host') or 'another computer'} ({_ago(c.get('last', ''))})"
                      for c in others)
    who = "Your name" if me else name
    return (f"{who} is active on two computers",
            f"{'Also active on' if me else 'Active on'}: {where}. Each computer keeps its own copy and they merge "
            "only at Sync, so edits to the same gene can become Sync conflicts. Sync on "
            "the other computer first, then Sync here, and work on one computer at a "
            "time.")


def warn_pixmap(size: int = 14, parent=None) -> QPixmap:
    """A small red round warning sign with "!" (qian 2026-11-26)."""
    dpr = parent.devicePixelRatioF() if parent is not None else 2.0
    pm = QPixmap(int(size * dpr), int(size * dpr))
    pm.setDevicePixelRatio(dpr)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(rs.RED))
    p.drawEllipse(QPointF(size / 2, size / 2), size / 2 - 0.5, size / 2 - 0.5)
    p.setPen(QColor("#ffffff"))
    f = QFont()
    f.setPixelSize(int(size * 0.78))
    f.setBold(True)
    p.setFont(f)
    p.drawText(QRectF(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, "!")
    p.end()
    return pm


def _day(stamp: str) -> str:
    """"2026-11-13T08:10:00Z" -> "13 Nov"."""
    months = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct",
              "Nov", "Dec")
    try:
        return f"{int(stamp[8:10])} {months[int(stamp[5:7]) - 1]}"
    except (ValueError, IndexError):
        return stamp


CONFIRMED_VERSION = "Confirmed version (approved by a manager)"
NOTE_KEY = "curation_note"      # on a gene: why it was changed in someone else's block
BLOCK_FREE = "Not assigned"
_BLOCK_COLORS = ("#3d7be0", "#1e9e5a", "#c77700", "#7a5bd3", "#d6452f", "#0e9aa7",
                 "#b0497a", "#6b8e23", "#8a6d3b", "#4b5fc0")


def block_spans(blocks: tf.Blocks, lengths: dict[str, int] | None = None) -> dict:
    """``{block: [(seqid, start, end)]}`` covering whole sequences: the space between
    two blocks is split in the middle, the first block of a sequence starts at 1 and
    the last one runs to its end (when the length is known)."""
    lengths = lengths or {}
    per: dict[str, list] = {}
    for b in blocks.blocks:
        for seqid, start, end in b.spans:
            per.setdefault(seqid, []).append([start, end, b.number])
    out: dict[int, list] = {}
    for seqid, spans in per.items():
        spans.sort()
        bounds = [1]
        for (s0, e0, _k0), (s1, e1, _k1) in zip(spans, spans[1:]):
            cut = (e0 + s1) // 2
            bounds.append(min(max(cut, s0 + 1), e1))      # never past either block
        for i, (s, e, k) in enumerate(spans):
            a = bounds[i] if i == 0 else bounds[i] + 1
            z = bounds[i + 1] if i + 1 < len(spans) else max(e, lengths.get(seqid, e))
            out.setdefault(k, []).append((seqid, a, max(a, z)))
    return out


def _block_label(k: int, held: dict | None) -> str:
    """"Block 1 (Not assigned)", "Block 2 (Anna)", "Block 3 (Anna, finished)": the
    state in brackets (qian 2026-11-25)."""
    who = (held["name"] + (", finished" if held["done"] else "")) if held else BLOCK_FREE
    return f"Block {k} ({who})"


def blocks_gff(blocks: tf.Blocks, claims: dict[int, dict],
               lengths: dict[str, int] | None = None) -> str:
    """The Blocks track as GFF3: one feature per block and sequence, typed by who
    holds it, so it also opens as a plain annotation track."""
    out = ["##gff-version 3"]
    spans = block_spans(blocks, lengths)
    for b in blocks.blocks:
        held = claims.get(b.number)
        who = held["name"] if held else ""
        label = _block_label(b.number, held)
        for i, (seqid, start, end) in enumerate(spans.get(b.number, [])):
            attrs = [f"ID=block{b.number}.{i + 1}", f"Name={label}",
                     f"genes={len(b.genes)}", f"curator={who or 'no one yet'}"]
            if held:
                attrs.append(f"taken={_day(held['taken'])}")
                if held["done"]:
                    attrs.append(f"finished={_day(held['done'])}")
            kind = (who or BLOCK_FREE).replace("\t", " ")
            out.append("\t".join((seqid, "team", kind, str(start), str(end), ".", ".", ".",
                                  ";".join(a.replace(";", ",") for a in attrs))))
    return "\n".join(out) + "\n"


def make_block_track(path: Path, blocks: tf.Blocks, claims: dict[int, dict],
                     lengths: dict[str, int] | None = None):
    """The Blocks track: who holds which part of the genome, by name and colour."""
    from editbrowser.backends import genome_tracks as gt

    class BlockTrack(gt.Track):
        kind = gt.KIND_ANNOTATION
        format = "annotation"
        team_blocks = True

        def fill(self, blocks: tf.Blocks, claims: dict[int, dict],
                 lengths: dict[str, int] | None = None) -> None:
            per: dict[str, list] = {}
            spans = block_spans(blocks, lengths)
            for b in blocks.blocks:
                held = claims.get(b.number)
                who = held["name"] if held else ""
                label = _block_label(b.number, held)
                info = {"Block": str(b.number), "Genes": f"{len(b.genes):,}",
                        "Curator": who or "Not assigned (right-click: Take this block)"}
                if held:
                    if held.get("by"):
                        info["Given by"] = held["by"]
                    info["Taken"] = _day(held["taken"])
                    if held["done"]:
                        info["Finished"] = _day(held["done"])
                for seqid, start, end in spans.get(b.number, []):
                    per.setdefault(seqid, []).append(gt.TrackItem(
                        start - 1, end, ".", label, who or BLOCK_FREE, info=dict(info)))
            self._chroms = {k: gt.ChromIndex(v) for k, v in per.items()}
            self._alias = {}
            self._filtered = {}

        def feature_types(self) -> list[str]:
            return sorted({it.kind for ix in self._chroms.values() for it in ix.items})

        def _rows_of(self, ix, ref_id: str):
            # blocks never overlap: one row, end to end along the sequence
            return [0] * len(ix.items), (1 if ix.items else 0)

    track = BlockTrack(path, "Blocks (who works where)")
    track.fill(blocks, claims, lengths)
    return track


def _account_name() -> str:
    """This computer's user's full name (macOS / Linux), as a first guess."""
    try:
        import os
        import pwd

        full = pwd.getpwuid(os.getuid()).pw_gecos.split(",")[0].strip()
        return full
    except (ImportError, KeyError, OSError, AttributeError):
        return ""


def _short_path(path: str, keep: int = 60) -> str:
    """A long path shortened in the middle, for a message."""
    path = str(path)
    if len(path) <= keep:
        return path
    name = Path(path).name
    head = path[: max(10, keep - len(name) - 1)]
    return f"{head}…/{name}" if len(name) < keep - 10 else f"…{path[-keep:]}"


def _fit_height(dlg: QDialog, width: int) -> None:
    """A small window exactly as tall as what it shows (qian 2026-11-24: a blank
    region under the fields). Shared by every dialog: widgets/dialogs.py."""
    from editbrowser.widgets.dialogs import fit_height

    fit_height(dlg, width)


def member_file_name(file_name: str, user: str) -> str:
    """A member's own local file name (qian 2026-11-24): the name goes in before
    ".eb_curated" (or the old ".gb_curated" / ".curated"), else before the extension:
    bgh_dh14_v4.eb_curated.gff3 → bgh_dh14_v4.Jiangzhao.eb_curated.gff3; ann.gff3 →
    ann.Jiangzhao.gff3."""
    who = clean_name(user or "")
    if not who or f".{who}." in file_name:
        return file_name
    from editbrowser.backends.gene_models import curated_mark

    i = curated_mark(file_name)
    if i >= 0:
        return file_name[:i] + "." + who + file_name[i:]
    p = Path(file_name)
    return (p.stem + "." + who + p.suffix) if p.suffix else f"{file_name}.{who}"


def _folder_empty(p: Path) -> bool:
    """No files in it (hidden files such as .DS_Store do not count)."""
    try:
        return not any(not x.name.startswith(".") for x in p.iterdir())
    except OSError:
        return False


def _existing_copy(folder, shared) -> tuple[Path, str] | None:
    """Your own copy of the team ``shared`` already in ``folder``: (its annotation,
    the member it works as), or None. Join a team opens it again (qian 2026-11-29:
    the annotation track was removed by accident, and joining refused the folder)."""
    try:
        folder = Path(str(folder)).expanduser()
        if not str(shared) or not folder.is_dir():
            return None
        name = Path(str(shared)).name
        for path, user, remote in TeamMenu._copies_in(folder):
            if remote and Path(remote).name == name and path.is_file():
                return path, user
    except (OSError, VCSError, sqlite3.Error):
        pass
    return None


def _new_folder_state(text: str, *, avoid: dict | None = None) -> tuple[bool, str]:
    """A folder for a new local copy: it must be empty, or not exist yet (qian
    2026-11-24). ``avoid``: {folder: why} refused as they are."""
    if not text.strip():
        return False, ""
    p = Path(text.strip()).expanduser()
    for d, why in (avoid or {}).items():
        try:
            if d and p.resolve() == Path(d).expanduser().resolve():
                return False, why
        except OSError:
            pass
    if p.exists() and not p.is_dir():
        return False, "This is a file, not a folder."
    if not p.exists():
        # never made for you (qian 2026-11-24): you create it, so you know where it is
        return False, "Folder does not exist. Create it first, then choose it."
    if not _folder_empty(p):
        return False, "Folder is not empty. Choose an empty folder."
    return True, "✓ Empty folder"


def _path_row(dlg, body, c, title: str, value: str, hint: str, browse_title: str):
    """A bold title, a path box with Browse…, a state line, then the grey hint."""
    from PySide6.QtWidgets import QLineEdit

    from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

    head = QLabel(title, dlg)
    f = head.font()
    f.setBold(True)
    head.setFont(f)
    body.addWidget(head)
    row = QHBoxLayout()
    row.setSpacing(6)
    box = QLineEdit(value, dlg)
    box.setFixedHeight(RAIL_FIELD_H + 8)
    browse = tl._help_button("Browse…", dlg, c)
    browse.setFixedHeight(RAIL_FIELD_H + 8)

    def pick() -> None:
        start = box.text().strip()
        while start and not Path(start).expanduser().is_dir():
            up = str(Path(start).parent)
            start = up if up != start else ""
        got = QFileDialog.getExistingDirectory(dlg, browse_title, start or str(Path.home()))
        if got:
            box.setText(got)
    browse.clicked.connect(pick)
    row.addWidget(box, 1)
    row.addWidget(browse)
    body.addLayout(row)
    state = QLabel("", dlg)
    state.setWordWrap(True)
    state.hide()
    body.addWidget(state)
    expl = QLabel(hint, dlg)
    expl.setWordWrap(True)
    expl.setStyleSheet(f"color: {c['muted'].name()}; font-size: 12px;")
    body.addWidget(expl)
    return box, state


def _show_state(state: QLabel, ok: bool, text: str) -> None:
    state.setText(text)
    state.setStyleSheet(f"font-size: 12px; color: {rs.GREEN if ok else rs.RED};")
    state.setVisible(bool(text))


class MemberFolderDialog(QDialog):
    """Switch to a member with no folder on this computer yet (qian 2026-11-24): the
    member's own local folder, in a window with a path box. An empty (or new) folder
    gets a copy made from the shared file; a folder with that member's copy is used
    as it is; anything else is refused."""

    def __init__(self, parent, name: str, start: str, check) -> None:
        super().__init__(parent)
        self.check = check
        self.folder = ""
        title = f"Local folder for {name}"
        self.setWindowTitle(title)
        body, foot, c = tl._help_frame(self, title, "")
        self.box, self.state = _path_row(
            self, body, c, f"{name}'s local folder", start,
            f"Each member uses a separate folder. In an empty folder, {name}'s personal "
            f"copy is created from the shared team database. A folder that already "
            f"contains {name}'s copy is used as it is. The folder must already exist.",
            f"Local folder for {name}")
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.ok = tl._help_button(f"Work as {name}", self, c)
        self.ok.setDefault(True)
        self.ok.clicked.connect(self._done)
        foot.addWidget(cancel)
        foot.addWidget(self.ok)
        self.box.textChanged.connect(lambda _t: self._update())
        self._ready = False
        self._update()
        self._ready = True
        _fit_height(self, 520)

    def _update(self) -> bool:
        ok, text = self.check(self.box.text())
        _show_state(self.state, ok, text)
        self.ok.setEnabled(ok)
        if self._ready:
            _fit_height(self, 520)
        return ok

    def _done(self) -> None:
        if self._update():
            self.folder = str(Path(self.box.text().strip()).expanduser())
            self.accept()


def ask_member_folder(owner, name: str, start: str, check) -> str:
    """The member folder window; "" when cancelled. (Tests replace it.)"""
    d = MemberFolderDialog(owner, name, start, check)
    return d.folder if d.exec() == QDialog.DialogCode.Accepted else ""


class NameDialog(QDialog):
    """Your name in a team (qian 2026-11-24: the plain "Your name (for the history)"
    box was unclear). With the team's list: pick yours. Without one (you start the
    team): type it, with a hint when it reads like a team's name."""

    BLOCK_MIN = 200
    BLOCK_DEFAULT = 300

    def __init__(self, parent, title: str, subtitle: str, names: list[str] | None = None,
                 last: str = "", roles: dict | None = None, where: dict | None = None,
                 note: str = "", ask_name: bool = True, blocks: bool = False,
                 shared_stem: str | None = None, own_dir: str = "",
                 own_folder: str | None = None, made_from: str = "") -> None:
        super().__init__(parent)
        from PySide6.QtWidgets import QLineEdit, QListWidget, QListWidgetItem

        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        self.setWindowTitle(title)
        body, foot, c = tl._help_frame(self, title, subtitle)
        muted = c["muted"].name()
        self.name = ""
        self.names = list(names or [])
        self.list = None
        self.field = None
        if not ask_name:
            hint = ""
        elif self.names:
            self.list = QListWidget(self)
            self.list.setStyleSheet(
                "QListWidget { border: 1px solid #c9ced6; border-radius: 8px; padding: 4px;"
                " background: palette(base); }"
                "QListWidget::item { padding: 6px 8px; border-radius: 6px; }"
                "QListWidget::item:selected { background: rgba(61,123,224,0.18);"
                " color: palette(text); }"
                "QListWidget:focus { outline: none; }")
            self.list.setAttribute(Qt.WidgetAttribute.WA_MacShowFocusRect, False)
            for n in self.names:
                bits = [("Manager" if (roles or {}).get(n) == tf.MANAGER else "Curator")]
                if (where or {}).get(n):
                    bits.append(where[n])
                detail = ", ".join(bits)
                item = QListWidgetItem(f"{n}  \u2014  {detail}")
                item.setData(Qt.ItemDataRole.UserRole, n)
                self.list.addItem(item)
            pick = self.names.index(last) if last in self.names else 0
            self.list.setCurrentRow(pick)
            self.list.itemDoubleClicked.connect(lambda _i: self._done())
            rows = min(8, len(self.names))
            self.list.setFixedHeight(rows * 32 + 12)
            body.addWidget(self.list)
            hint = "Not in the list? Ask a manager to add your name."
        else:
            self.field = QLineEdit(last or _account_name(), self)
            self.field.setPlaceholderText("Your own name, e.g. Jiangzhao Qian")
            self.field.setFixedHeight(RAIL_FIELD_H + 8)
            self.field.selectAll()
            self.field.textChanged.connect(self._check)
            self.field.returnPressed.connect(self._done)
            body.addWidget(self.field)
            hint = ("Your own name, not the team's. Teammates see it on every change "
                    "you make.")
        self.hint = QLabel(note or hint, self)
        self.hint.setWordWrap(True)
        self.hint.setStyleSheet(f"color: {muted}; font-size: 12px;")
        self.hint.setVisible(bool(note or hint))
        body.addWidget(self.hint)
        self.genes_per_block = 0           # (not .size: QWidget.size())
        self.split = self.spin = None
        if blocks:
            # the block size, in the same window (qian 2026-11-24: no second window)
            from PySide6.QtWidgets import QSpinBox

            if ask_name:
                body.addSpacing(6)
            # a team always works in blocks (qian 2026-11-24): the size only, no tick box
            self.split = QLabel("Block size", self)
            self.spin = QSpinBox(self)
            self.spin.setRange(self.BLOCK_MIN, 100000)
            self.spin.setSingleStep(50)
            self.spin.setValue(self.BLOCK_DEFAULT)
            self.spin.setSuffix(" genes")
            self.spin.setFixedHeight(RAIL_FIELD_H + 8)
            self.spin.setMinimumWidth(130)
            row = QHBoxLayout()
            row.setSpacing(8)
            row.addWidget(self.split)
            row.addWidget(self.spin)
            row.addStretch(1)
            body.addLayout(row)
            why = QLabel("Each curator works on one block of genes at a time, and no two "
                         f"people edit the same genes. At least {self.BLOCK_MIN}; a manager "
                         "can change it later in Team settings.", self)
            why.setWordWrap(True)
            why.setStyleSheet(f"color: {muted}; font-size: 12px;")
            body.addWidget(why)
        self.warn = QLabel("", self)
        self.warn.setWordWrap(True)
        self.warn.setStyleSheet(f"color: {rs.RED};")
        self.warn.hide()
        body.addWidget(self.warn)
        # where the shared file goes, in this window too (qian 2026-11-24: no folder
        # window popping up after Continue)
        self.shared_folder = ""
        self.shared_stem = shared_stem
        self.own_dir = own_dir
        self.where = self.where_state = None
        if shared_stem is not None:
            if ask_name or blocks:
                body.addSpacing(10)
            head = QLabel("Shared folder", self)
            f = head.font()
            f.setBold(True)
            head.setFont(f)
            body.addWidget(head)
            row = QHBoxLayout()
            row.setSpacing(6)
            self.where = QLineEdit(str(QSettings().value(_SHARED_KEY, "") or ""), self)
            self.where.setFixedHeight(RAIL_FIELD_H + 8)
            self.where.setPlaceholderText("Choose a folder everyone reaches")
            browse = tl._help_button("Browse…", self, c)
            browse.setFixedHeight(RAIL_FIELD_H + 8)
            browse.clicked.connect(self._browse_shared)
            row.addWidget(self.where, 1)
            row.addWidget(browse)
            body.addLayout(row)
            self.where_state = QLabel("", self)
            self.where_state.setWordWrap(True)
            body.addWidget(self.where_state)
            expl = QLabel(f"The team's shared file ({shared_stem}{vrepo.SHARED_SUFFIX}) will be "
                          "created "
                          "in this folder. The folder must already exist, be empty, and be "
                          "accessible to all members (for example Dropbox or a network "
                          "drive). The file can also be created in a private folder and "
                          "moved to a shared location later." + (
                              f"\n\nThe new file is made from your local database "
                              f"({made_from}), not from the annotation alone. It holds the "
                              "members, roles, blocks, approvals, confirms, comments and "
                              "save points, with your work and the other members' work as "
                              "you received it at your last Sync. Work they have not "
                              "synced yet is not in it: they send it with their next Sync "
                              "to the new file. Each member then points to the new file "
                              "(Team settings > Shared team database > Change > Use an "
                              "existing one)." if made_from else ""), self)
            expl.setWordWrap(True)
            expl.setStyleSheet(f"color: {muted}; font-size: 12px;")
            body.addWidget(expl)
            self.where.textChanged.connect(lambda _t: self._update_ok())
        # your own local folder, empty (qian 2026-11-24): your copy is made there and
        # the file you opened stays as it is
        self.own_box = self.own_state = None
        self.own_folder = ""
        if own_folder is not None:
            body.addSpacing(10)
            self.own_box, self.own_state = _path_row(
                self, body, c, "Your local folder", own_folder,
                "Your personal copy of the annotation and its database will be created in "
                "this folder, named with your user name (for example "
                f"{member_file_name((shared_stem or 'annotation') + '.gff3', 'Jiangzhao')}). "
                "The folder must already exist and be empty. The original annotation file "
                "is not modified.", "Your local folder")
            self.own_box.textChanged.connect(lambda _t: self._update_ok())
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.ok = tl._help_button("Continue", self, c)
        self.ok.setDefault(True)
        self.ok.clicked.connect(self._done)
        foot.addWidget(cancel)
        foot.addWidget(self.ok)
        if self.field is not None:
            self._check(self.field.text())
        else:
            self._update_ok()
        self._width = 520 if shared_stem is not None else 440
        self._ready = True
        _fit_height(self, self._width)

    def _check(self, text: str) -> None:
        low = text.strip().lower()
        team_like = any(w in low for w in ("team", "project", "group", "lab"))
        self.warn.setText("This reads like a team's name. Use your own name here: the "
                          "team is the shared folder." if team_like else "")
        self.warn.setVisible(team_like)
        self._update_ok()
        if getattr(self, "_ready", False):
            _fit_height(self, self._width)

    def _browse_shared(self) -> None:
        start = self.where.text().strip()
        while start and not Path(start).is_dir():
            up = str(Path(start).parent)
            start = up if up != start else ""
        path = QFileDialog.getExistingDirectory(
            self, "Folder for the team's shared file", start or str(Path.home()))
        if path:
            self.where.setText(path)

    def shared_target(self) -> Path | None:
        folder = self.where.text().strip() if self.where is not None else ""
        if not folder:
            return None
        return Path(folder).expanduser() / (self.shared_stem + vrepo.SHARED_SUFFIX)

    def _shared_ok(self) -> bool:
        """The shared folder row: what the file will be, or why not (amber)."""
        if self.where is None:
            return True
        folder = self.where.text().strip()
        ok, text = False, ""
        if folder:
            p = Path(folder).expanduser()
            target = self.shared_target()
            if p.exists() and not p.is_dir():
                text = "This is a file, not a folder."
            elif not p.parent.is_dir():
                text = "No such place (is the shared drive connected?)"
            elif self.own_dir and p.resolve() == Path(self.own_dir).expanduser().resolve():
                text = ("This is your annotation's own folder: choose a folder everyone "
                        "reaches (Dropbox, a network drive).")
            elif target.exists():
                text = (f"{target.name} is there already: choose another folder, or use "
                        "Join a team to work in that team.")
            elif not p.is_dir():
                text = "Folder does not exist. Create it first, then choose it."
            elif not _folder_empty(p):
                text = "Folder is not empty. Choose an empty folder."
            else:
                ok = True
                text = "✓ The shared file: " + str(target)
        self.where_state.setText(text)
        self.where_state.setStyleSheet(f"font-size: 12px; color: "
                                       f"{rs.GREEN if ok else rs.RED};")
        self.where_state.setVisible(bool(text))
        if getattr(self, "_ready", False):
            _fit_height(self, self._width)
        return ok

    def _own_ok(self) -> bool:
        if self.own_box is None:
            return True
        avoid = {}
        if self.where is not None and self.where.text().strip():
            avoid[self.where.text().strip()] = ("This is the shared folder: your local copy "
                                                "goes in a folder of its own.")
        ok, text = _new_folder_state(self.own_box.text(), avoid=avoid)
        _show_state(self.own_state, ok, text)
        if getattr(self, "_ready", False):
            _fit_height(self, self._width)
        return ok

    def _update_ok(self) -> None:
        name_ok = self.field is None or bool(self.field.text().strip())
        where_ok = self._shared_ok()
        own_ok = self._own_ok()
        self.ok.setEnabled(name_ok and where_ok and own_ok)

    def _done(self) -> None:
        if self.list is not None:
            item = self.list.currentItem()
            self.name = str(item.data(Qt.ItemDataRole.UserRole)) if item else ""
        elif self.field is not None:
            self.name = self.field.text().strip()
        else:
            self.name = "-"                        # blocks only: no name asked
        if self.spin is not None:
            self.genes_per_block = self.spin.value()
        if self.where is not None:
            if not self._shared_ok():
                return
            self.shared_folder = str(Path(self.where.text().strip()).expanduser())
        if self.own_box is not None:
            if not self._own_ok():
                return
            self.own_folder = str(Path(self.own_box.text().strip()).expanduser())
        if self.name:
            self.accept()


_JOIN_KEY = "team/join_folder"
_SHARED_KEY = "team/shared_parent"      # the folder the last shared file was made in


def _dirs_store_key(shared) -> str:
    """The settings key of the team ``shared``'s member folders, by the shared file's
    new name; what was kept under its old name (<stem>.team.gvcs) is carried over."""
    path = vrepo.new_name(Path(str(shared)).expanduser().resolve())
    key = f"team/member_dirs/{path}"
    s = QSettings()
    if not s.contains(key) and path.name.endswith(vrepo.SHARED_SUFFIX):
        old = path.with_name(path.name[: -len(vrepo.SHARED_SUFFIX)]
                             + vrepo.OLD_SHARED_SUFFIX)
        old_key = f"team/member_dirs/{old}"
        if s.contains(old_key):
            s.setValue(key, s.value(old_key))
            last = old_key.replace("member_dirs", "join_last", 1)
            if s.contains(last):
                s.setValue(key.replace("member_dirs", "join_last", 1), s.value(last))
    return key


def _join_store(shared) -> tuple[str, dict]:
    """(settings key, {member: folder}) of the local folders used for the team
    ``shared`` on this computer: the store Switch member keeps too (member_dirs)."""
    import json

    key = _dirs_store_key(shared)
    try:
        got = json.loads(str(QSettings().value(key, "") or "{}"))
    except ValueError:
        got = {}
    return key, ({str(k): str(v) for k, v in got.items()} if isinstance(got, dict) else {})


def _remember_folder(shared, name: str, folder) -> None:
    """``name`` keeps their copy of the team ``shared`` in ``folder`` on this computer;
    Join a team offers that folder next time (qian 2026-11-30)."""
    import json

    if not str(shared) or not name or not str(folder):
        return
    try:
        key, dirs = _join_store(shared)
        dirs[name] = str(Path(str(folder)).expanduser())
        QSettings().setValue(key, json.dumps(dirs))
        QSettings().setValue(key.replace("member_dirs", "join_last", 1), name)
    except OSError:
        pass


def _remembered_folder(shared) -> tuple[str, str]:
    """(folder, member) to offer in Join a team for the team ``shared``: the folder of
    the member who joined it last on this computer, else of the name used last, else
    the only one known; only a folder that is still there. ("", "") when none."""
    try:
        key, dirs = _join_store(shared)
        dirs = {n: d for n, d in dirs.items() if d and Path(d).expanduser().is_dir()}
        for name in (str(QSettings().value(key.replace("member_dirs", "join_last", 1), "")
                         or ""), str(QSettings().value(_NAME_KEY, "") or "")):
            if name in dirs:
                return dirs[name], name
        if len(dirs) == 1:
            name = next(iter(dirs))
            return dirs[name], name
    except OSError:
        pass
    return _find_copy_near_last(shared)


def _find_copy_near_last(shared) -> tuple[str, str]:
    """A team joined before folders were remembered: your copy of shared in the
    folder used for the last join, or in a folder beside it (members' folders are
    usually kept side by side). The copy of the name used last comes first."""
    try:
        last = str(QSettings().value(_JOIN_KEY, "") or "")
        if not last:
            return "", ""
        here = Path(last).expanduser()
        places = [here] if here.is_dir() else []
        if here.parent.is_dir():
            places += sorted(x for x in here.parent.iterdir()
                             if x.is_dir() and x != here and not x.name.startswith("."))[:60]
        found = []
        for place in places:
            got = _existing_copy(place, shared)
            if got is not None:
                found.append((str(place), got[1]))
        me = clean_name(str(QSettings().value(_NAME_KEY, "") or "")).lower()
        for folder, name in found:
            if me and clean_name(name).lower() == me:
                return folder, name
        if found:
            return found[0]
    except OSError:
        pass
    return "", ""


def _default_join_folder(shared: str = "") -> str:
    """Your own copy's folder: the last one used, else Documents/EditBrowser teams/<team>."""
    last = str(QSettings().value(_JOIN_KEY, "") or "")
    if last:
        base = Path(last).parent
    else:
        base = Path.home() / "Documents" / "EditBrowser teams"
        old = Path.home() / "Documents" / "GenomeBrowser teams"   # before the rename
        if old.is_dir() and not base.exists():
            base = old
    if shared:
        stem = vrepo.strip_history_suffix(Path(shared).name)
        return str(base / stem)
    return last or str(base)


def _shared_file_name(shared: str) -> str:
    """The annotation's file name in a team file, read only (never writes to it)."""
    from genome_vcs.repository import FORMAT

    db = sqlite3.connect(f"file:{Path(shared).as_posix()}?mode=ro", uri=True, timeout=5)
    try:
        meta = dict(db.execute("SELECT key, value FROM meta").fetchall())
    finally:
        db.close()
    if meta.get("format") != FORMAT:
        raise VCSError("not a EditBrowser team file")
    return meta.get("file_name") or "annotation.gff3"


class JoinDialog(QDialog):
    """Join a team: both places in one window, each with what it is for (qian
    2026-11-24: two file windows in a row, with no word on what they were for)."""

    def __init__(self, parent, shared: str = "", folder: str = "") -> None:
        super().__init__(parent)
        from PySide6.QtWidgets import QLineEdit

        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        self.setWindowTitle("Join a team")
        body, foot, c = tl._help_frame(
            self, "Join a team", "")          # no subtitle (qian 2026-11-24)
        self._c = c
        muted = c["muted"].name()
        self._folder_touched = bool(folder)
        self.shared = self.folder = ""
        self.rows = {}
        texts = (
            ("shared", "Shared team file",
             "The team's shared file (ending in _team_history_db.sqlite), in the folder everyone shares (Dropbox, a "
             "network drive). Your manager tells you where it is."),
            ("folder", "Your own copy",
             "Your personal copy of the annotation and its database will be created in "
             "this folder. The folder must already exist and be empty, and it cannot be "
             "the shared folder. Your changes are stored here until you Sync. A folder "
             "that already holds your copy of this team is opened again."))
        for key, head, why in texts:
            if key == "folder":
                body.addSpacing(10)
            title = QLabel(head, self)
            f = title.font()
            f.setBold(True)
            title.setFont(f)
            body.addWidget(title)
            row = QHBoxLayout()
            row.setSpacing(6)
            field = QLineEdit(shared if key == "shared" else folder, self)
            field.setFixedHeight(RAIL_FIELD_H + 8)
            field.setPlaceholderText("Choose the team's shared file" if key == "shared"
                                     else "Choose a folder on this computer")
            browse = tl._help_button("Browse…", self, c)
            browse.setFixedHeight(RAIL_FIELD_H + 8)
            browse.clicked.connect(lambda _c=False, k=key: self._browse(k))
            row.addWidget(field, 1)
            row.addWidget(browse)
            body.addLayout(row)
            state = QLabel("", self)
            state.setWordWrap(True)
            state.setStyleSheet("font-size: 12px;")
            body.addWidget(state)
            expl = QLabel(why, self)
            expl.setWordWrap(True)
            expl.setStyleSheet(f"color: {muted}; font-size: 12px;")
            body.addWidget(expl)
            field.textChanged.connect(self._check)
            self.rows[key] = (field, state)
        self.rows["folder"][0].textEdited.connect(self._touched)
        # the folder this team was joined from before on this computer (qian 2026-11-30)
        self.rows["shared"][0].textChanged.connect(self._offer_folder)
        self._offer_folder()
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.ok = tl._help_button("Continue", self, c)
        self.ok.clicked.connect(self._done)
        foot.addWidget(cancel)
        foot.addWidget(self.ok)
        self._check()
        self._ready = True
        _fit_height(self, 520)

    def _touched(self, _t: str = "") -> None:
        self._folder_touched = True

    def _offer_folder(self, _t: str = "") -> None:
        """The shared file is chosen: your folder for this team on this computer, as
        remembered from the last join, unless you typed or chose one yourself."""
        if self._folder_touched:
            return
        shared = self.rows["shared"][0].text().strip()
        if not shared or not Path(shared).is_file():
            return
        folder, _name = _remembered_folder(shared)
        if folder and "folder" in self.rows:
            self.rows["folder"][0].setText(folder)

    def _browse(self, key: str) -> None:
        field = self.rows[key][0]
        start = field.text().strip()
        if key == "shared":
            path, _f = QFileDialog.getOpenFileName(
                self, "The team's shared file", str(Path(start).parent) if start else "",
                f"Team projects (*{vrepo.SHARED_SUFFIX} *.gvcs)")
            if path:
                field.setText(path)
                if not self._folder_touched and not self.rows["folder"][0].text().strip():
                    self.rows["folder"][0].setText(_default_join_folder(path))
        else:
            parent = start
            while parent and not Path(parent).is_dir():
                parent = str(Path(parent).parent) if Path(parent).parent != Path(parent) \
                    else ""
            path = QFileDialog.getExistingDirectory(
                self, "Where to keep your own copy", parent or str(Path.home()))
            if path:
                self._folder_touched = True
                field.setText(path)

    def _say(self, key: str, text: str, ok: bool) -> None:
        label = self.rows[key][1]
        label.setText(text)
        label.setStyleSheet(f"font-size: 12px; color: "
                            f"{rs.GREEN if ok else rs.RED};")
        label.setVisible(bool(text))
        if getattr(self, "_ready", False):
            _fit_height(self, 520)

    def _check(self, _t: str = "") -> bool:
        shared = self.rows["shared"][0].text().strip()
        folder = self.rows["folder"][0].text().strip()
        good_shared = good_folder = False
        file_name = ""
        self.existing = None             # (annotation, member) of a copy already there
        if not shared:
            self._say("shared", "", False)
        elif not Path(shared).is_file():
            self._say("shared", "No such file (is the shared drive connected?)", False)
        elif not vrepo.is_history_name(shared):
            self._say("shared", "This is not a team file (it ends in "
                      f"{vrepo.SHARED_SUFFIX}).", False)
        else:
            try:
                file_name = _shared_file_name(shared)       # read only
                folder_ = tf.TeamFolder(shared)
                n = len(folder_.members()) if folder_.exists() else 0
                self._say("shared", f"\u2713 Team of {n} member{'' if n == 1 else 's'}, "
                          f"annotation {file_name}" if n else
                          f"\u2713 Annotation {file_name}", True)
                good_shared = True
            except (VCSError, OSError, sqlite3.Error) as exc:
                self._say("shared", f"This is not a team file ({exc}).", False)
        if not folder:
            self._say("folder", "", False)
        elif shared and Path(folder).expanduser().resolve() == \
                Path(shared).expanduser().resolve().parent:
            self._say("folder", "This is the shared folder: choose a folder of your own.",
                      False)
        elif Path(folder).exists() and not Path(folder).is_dir():
            self._say("folder", "This is a file, not a folder.", False)
        elif not Path(folder).expanduser().is_dir():
            # never made for you (qian 2026-11-24)
            self._say("folder", "Folder does not exist. Create it first, then choose it.",
                      False)
        elif not _folder_empty(Path(folder).expanduser()):
            # your copy of this team is here already: it is opened again
            got = _existing_copy(folder, shared) if good_shared else None
            if got is not None:
                self.existing = got
                self._say("folder", f"\u2713 Your copy of this team is already here "
                          f"({got[0].name}" + (f", member {got[1]}" if got[1] else "")
                          + "). It will be opened again; nothing is copied.", True)
                good_folder = True
            else:
                self._say("folder", "Folder is not empty. Choose an empty folder.", False)
        else:
            self._say("folder", "\u2713 Your copy goes in " + folder, True)
            good_folder = True
        ok = good_shared and good_folder
        self.ok.setEnabled(ok)
        self.ok.setText("Open my copy" if ok and self.existing is not None else "Continue")
        return ok

    def _done(self) -> None:
        if not self._check():
            return
        self.shared = self.rows["shared"][0].text().strip()
        self.folder = str(Path(self.rows["folder"][0].text().strip()).expanduser())
        self.accept()


def ask_join_paths(owner) -> tuple[str, str]:
    """The Join window: (shared file, your folder), or ("", "") when cancelled.
    (Tests route it to the two QFileDialogs.)"""
    d = JoinDialog(owner, "", "")         # no default folder: you choose (qian 2026-11-24)
    if d.exec() != QDialog.DialogCode.Accepted:
        return "", ""
    QSettings().setValue(_JOIN_KEY, d.folder)
    return d.shared, d.folder


def ask_team_setup(owner, *, last: str = "", ask_name: bool = True, blocks: bool = True,
                   file_stem: str = "annotation", own_dir: str = "",
                   title: str = "", own_folder: str | None = None,
                   made_from: str = "") -> tuple:
    """Start a team: your name, the block size, the shared folder and (``own_folder``
    not None) your own empty local folder, in one window.
    (name, size, folder) or, with ``own_folder``, (name, size, folder, own);
    ("", None, "") when cancelled; size None: not asked. (Tests replace it.)"""
    # no subtitle under the heading (qian 2026-11-24: "remove this")
    d = NameDialog(owner, title or ("Start a team project" if ask_name else "Make it a team"),
                   "", last=last, ask_name=ask_name, blocks=blocks,
                   shared_stem=file_stem, own_dir=own_dir, own_folder=own_folder,
                   made_from=made_from)
    if d.exec() != QDialog.DialogCode.Accepted:
        return ("", None, "", "") if own_folder is not None else ("", None, "")
    QSettings().setValue(_SHARED_KEY, d.shared_folder)
    got = (("" if d.name == "-" else d.name),
           (d.genes_per_block if blocks else None), d.shared_folder)
    return got + (d.own_folder,) if own_folder is not None else got


def ask_name_window(owner, *, title: str, subtitle: str, names: list[str] | None = None,
                    last: str = "", roles: dict | None = None, where: dict | None = None,
                    note: str = "") -> str:
    """The name window; "" when cancelled. (Tests route it to QInputDialog.)"""
    d = NameDialog(owner, title, subtitle, names, last, roles, where, note)
    return d.name if d.exec() == QDialog.DialogCode.Accepted else ""


class MembersDialog(QDialog):
    """Members: who is in the team, who is a manager, and from which computers
    each name works. Managers add names and name other managers."""

    def __init__(self, team_menu: "TeamMenu", folder: tf.TeamFolder, me: str):
        super().__init__(team_menu.owner)
        self.team, self.folder, self.me = team_menu, folder, me
        self.setWindowTitle("Members")
        self.resize(600, 400)
        # the Comment window's look (qian 2026-11-23)
        body, foot, c = tl._help_frame(self, "Members", "")
        self.note = QLabel("", self)
        self.note.setWordWrap(True)
        self.note.setFont(rs.small_font(self))
        self.note.setStyleSheet(f"color: {c['muted'].name()};")
        self.table = QTableWidget(0, 3, self)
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
        self.table.itemSelectionChanged.connect(self._update)
        body.addWidget(self.table, 1)
        body.addWidget(self.note)
        self.add = tl._help_button("Add a member…", self, c)
        self.add.clicked.connect(self._add)
        self.role = tl._help_button("Make manager", self, c)
        self.role.clicked.connect(self._role)
        self.remove = tl._help_button("Remove…", self, c)
        self.remove.clicked.connect(self._remove)
        self.restore = tl._help_button("Restore", self, c)
        self.restore.clicked.connect(self._restore)
        self.become = tl._help_button("Become manager", self, c)
        self.become.clicked.connect(self._become)
        self.close_btn = tl._help_button("Close", self, c)
        self.close_btn.clicked.connect(self.accept)
        for b in (self.add, self.role, self.remove, self.restore, self.become):
            foot.addWidget(b)
        foot.addStretch(1)
        foot.addWidget(self.close_btn)
        self._members = 0
        self.fill()

    def names(self) -> list[str]:
        """The members (the removed names under them are not counted)."""
        return [self.table.item(r, 0).text() for r in range(self._members)]

    def removed_names(self) -> list[str]:
        return [self.table.item(r, 0).text()
                for r in range(self._members, self.table.rowCount())]

    def current(self) -> str:
        r = self.table.currentRow()
        return self.table.item(r, 0).text() if r >= 0 else ""

    def fill(self, pick: str = "") -> None:
        members = self.folder.members()
        people = self.folder.everyone()
        gone = self.folder.removed_members()
        keep = pick or self.current()
        names = sorted(members, key=lambda n: (members[n].get("role") != tf.MANAGER,
                                               n.lower()))
        self._members = len(names)
        self.table.clearSelection()
        self.table.setRowCount(len(names) + len(gone))
        grey = QColor(rs.muted(self))
        # removed names stay in sight, grey, so a removal can be undone (qian)
        for r, name in enumerate(sorted(gone, key=str.lower), len(names)):
            info = gone[name]
            where = f"removed {_day(str(info.get('at', '')))}" + (
                f" by {info['by']}" if info.get("by") else "") + "; their work is kept"
            for col, text in enumerate((name, "Removed", where)):
                item = QTableWidgetItem(text)
                item.setForeground(grey)
                self.table.setItem(r, col, item)
            if name == keep:
                self.table.selectRow(r)
        for r, name in enumerate(names):
            comps = people.get(name, {}).get("computers", {})
            where = "; ".join(works_from(c) for c in comps.values()) or "has not joined yet"
            role = "Manager" if members[name].get("role") == tf.MANAGER else "Curator"
            for col, text in enumerate((name, role, where)):
                self.table.setItem(r, col, QTableWidgetItem(text))
            live = active_computers(comps)
            if len(live) >= 2:            # one name on two computers (qian 2026-11-26)
                item = self.table.item(r, 0)
                item.setIcon(QIcon(warn_pixmap(14, self)))
                mine = name == self.me
                cid, _host = this_computer()
                title, text = two_pc_text(
                    name, [c for c in live if not mine or c.get("id") != cid] or live, mine)
                item.setToolTip(f"{title}\n{text}")
            if name == keep:
                self.table.selectRow(r)
        self._update()

    def _update(self) -> None:
        boss = self.folder.is_manager(self.me) and self.folder.role(self.me) == tf.MANAGER
        orphan = not self.folder.managers()
        who = self.current()
        gone = 0 <= self._members <= self.table.currentRow()     # a removed name
        self.note.setText(
            (f"{who} was removed. Their edits, history, approvals and comments are "
             "kept. Restore brings them back.") if gone and boss else
            "Each member picks their own name with Team > Join a team…" if boss else
            "This team has no manager. Become manager to add names and do the final "
            "approval." if orphan else
            "Only managers (" + ", ".join(self.folder.managers()) + ") can add or "
            "remove members and change roles.")
        self.add.setVisible(boss)
        self.role.setVisible(boss and not gone)
        self.remove.setVisible(boss and not gone)
        self.restore.setVisible(boss and gone)
        self.become.setVisible(orphan)
        is_boss = self.folder.role(who) == tf.MANAGER
        self.role.setEnabled(bool(who) and who != self.me)
        self.role.setText("Make curator" if is_boss else "Make manager")
        self.remove.setEnabled(bool(who) and who != self.me)

    def _add(self) -> None:
        from editbrowser.widgets import team_panel as tp

        name, role = tp.ask_user(self, list(self.folder.members()))
        if not name:
            return
        self.folder.add_member(name, role, by=self.me)
        self.fill(name)

    def _role(self) -> None:
        who = self.current()
        if who:
            now = self.folder.role(who)
            try:
                self.folder.set_role(who, tf.CURATOR if now == tf.MANAGER else tf.MANAGER,
                                     by=self.me)
            except ValueError as exc:
                QMessageBox.warning(self, "Members", str(exc))
            self.fill()

    def _remove(self) -> None:
        from editbrowser.widgets import team_panel as tp

        who = self.current()
        if not who or who == self.me:
            return
        if not tp.confirm(
                self, f"Remove {who}?",
                f"{who} leaves the team's list, and the blocks they hold become "
                "free. Their edits, history, approvals and comments are kept, and "
                "their name stays on them. You can undo this with Restore.",
                f"Remove {who}"):
            return
        try:
            self.folder.remove_member(who, by=self.me)
        except (ValueError, OSError) as exc:
            QMessageBox.warning(self, "Members", str(exc))
        else:
            self._told(f"took {who} off the team")
        self.fill(who)                  # the removed name stays picked: Restore is there

    def _restore(self) -> None:
        who = self.current()
        if not who:
            return
        try:
            self.folder.restore_member(who, by=self.me)
        except (ValueError, OSError) as exc:
            QMessageBox.warning(self, "Members", str(exc))
        else:
            self._told(f"brought {who} back to the team")
        self.fill(who)

    def _told(self, text: str) -> None:
        """A line for the team's activity list, and the blocks read again."""
        try:
            self.team.event(text, kind="role")
            self.team.claims(self.team.repo(), fresh=True)
        except Exception:               # noqa: BLE001 (never in the way of the list)
            pass

    def _become(self) -> None:
        self.folder.add_member(self.me, tf.MANAGER, by=self.me)
        self.fill()


def _where(place) -> str:
    seqid, start, end, _s = place
    return f"{seqid}:{start:,}-{end:,}" if seqid else ""


class ConflictDialog(QDialog):
    """Genes both curators changed differently: what each side did, and which to keep."""

    def __init__(self, items, go_to, parent=None) -> None:
        super().__init__(parent)
        from editbrowser.widgets import dialogs

        self.setWindowTitle("Resolve conflicts")
        self.resize(820, 420)
        box, foot, _c = dialogs.frame(self, "Resolve conflicts")
        n = len(items)
        box.addWidget(QLabel(
            f"You and the other curator changed {n:,} gene{'' if n == 1 else 's'} in "
            "different ways. Pick the version to keep for each. Go to shows the gene; "
            "the track shows your version until you apply.", self, wordWrap=True))
        self.table = QTableWidget(len(items), 6, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "You changed",
                                              "They changed", "Keep", ""])
        self.table.verticalHeader().setVisible(False)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.choice: dict[str, QComboBox] = {}
        for r, c in enumerate(items):
            where = _where(c.place)

            def said(text):
                if text is None:
                    return "deleted it" if c.base is not None else "-"
                if c.base is None:
                    return "added it"
                return "; ".join(vdiff.describe(c.base, text)) or "-"

            mine, theirs = said(c.ours), said(c.theirs)
            for col, text in enumerate((c.unit, where, mine, theirs)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(r, col, item)
            combo = QComboBox(self)
            combo.addItem("Mine" + ("" if c.ours is not None else " (deleted)"), "ours")
            combo.addItem("Theirs" + ("" if c.theirs is not None else " (deleted)"), "theirs")
            if c.base is not None:
                combo.addItem("As it was before both", "base")
            self.table.setCellWidget(r, 4, combo)
            self.choice[c.unit] = combo
            go = QPushButton("Go to", self)
            go.clicked.connect(lambda _on=False, w=where: go_to(w))
            self.table.setCellWidget(r, 5, go)
        box.addWidget(self.table, 1)
        buttons = QDialogButtonBox(self)
        buttons.addButton("Apply and finish the merge", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        dialogs.footer(self, foot, buttons)

    def choices(self) -> dict[str, str]:
        return {gid: combo.currentData() for gid, combo in self.choice.items()}


class TwoVersionsDialog(QDialog):
    """Sync conflicts: genes two members changed in different ways. Mainly a list
    (qian 2026-11-26): one row per gene; selecting a row shows the gene on the
    track, where both versions sit as separate transcripts, and the Keep buttons
    choose one. Anyone in the team may solve one; deleting the other version's
    transcript on the track does the same."""

    def __init__(self, team_menu: "TeamMenu", repo: Repository):
        super().__init__(team_menu.owner)
        self.team, self.repo = team_menu, repo
        from editbrowser.widgets import dialogs

        self.setWindowTitle("Sync conflicts")
        self.resize(620, 360)
        box, foot, c = dialogs.frame(
            self, "Sync conflicts",
            "Select a gene to see both versions on the track, then keep one. "
            "Deleting the other transcript on the track also solves it.")
        self._c = c
        self._filling = False
        self.note = QLabel("", self)              # kept for older callers; hidden
        self.note.hide()
        self.table = QTableWidget(0, 4, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "With", "Note"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        rs.flat_table(self.table, 24)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for col in (1, 2, 3):
            head.setSectionResizeMode(col, QHeaderView.ResizeMode.ResizeToContents)
        self.table.itemSelectionChanged.connect(self._picked)
        self.table.itemDoubleClicked.connect(lambda _i: self._go())
        box.addWidget(self.table, 1)
        self.empty = QLabel("No Sync conflicts. Every gene has one version.", self)
        self.empty.setStyleSheet(f"color: {c['muted'].name()};")
        box.addWidget(self.empty)
        row = QHBoxLayout()
        self.keep = tl._help_button("Keep mine", self, c)
        self.keep.clicked.connect(lambda: self._settle("shown"))
        self.other = tl._help_button("Keep theirs", self, c)
        self.other.clicked.connect(lambda: self._settle("kept"))
        self.ask = tl._help_button("Ask a manager", self, c)
        self.ask.setToolTip("Put this gene on the managers' list to decide")
        self.ask.clicked.connect(self._ask)
        self.go = tl._help_button("Go to", self, c)       # double-click does the same
        self.go.clicked.connect(self._go)
        self.go.hide()
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.accept)
        for btn in (self.keep, self.other, self.ask):
            row.addWidget(btn)
        row.addStretch(1)
        row.addWidget(close)
        foot.addLayout(row, 1)
        self.items: list = []
        self.fill()

    def _name(self, x) -> str:
        """The gene's name without the other version's copies ("t2", not "t2,
        t2.Alice")."""
        t = self.team.editor.track()
        g = t.doc.genes.get(x.unit) if t is not None else None
        if g is None:
            return x.unit
        names = [tr.name or tr.id for tr in g.transcripts
                 if conflict_name_of(tr) in ("", x.shown_by)]
        return ", ".join(dict.fromkeys(names)) or ts.gene_label(g)

    def fill(self) -> None:
        keep = self.current().unit if self.current() else ""
        self._filling = True
        self.items = list(self.team.two_versions(self.repo))
        self.table.setRowCount(len(self.items))
        me = clean_name(self.repo.user or "").lower()
        for r, x in enumerate(self.items):
            others = [clean_name(n) for n in (x.shown_by, x.kept_by)
                      if clean_name(n).lower() != me]
            cells = (self._name(x), _where(x.place), ", ".join(dict.fromkeys(others)) or "-",
                     self._asked(x))
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(r, col, item)
            if x.unit == keep:
                self.table.selectRow(r)
        if self.items and self.table.currentRow() < 0:
            self.table.selectRow(0)
        self._filling = False
        self.table.setVisible(bool(self.items))
        self.empty.setVisible(not self.items)
        self._update()

    def _asked(self, x) -> str:
        if not x.ask:
            return ""
        return ("Open for a week, managers decide" if self.team.two_is_old(x)
                else f"{clean_name(x.ask)} asked a manager")

    def current(self):
        r = self.table.currentRow()
        return self.items[r] if 0 <= r < len(self.items) else None

    def _picked(self) -> None:
        """A row the user picks shows its gene on the track (not while filling)."""
        self._update()
        if not self._filling and self.table.selectedItems():
            self._go()

    def _update(self) -> None:
        x = self.current()
        mine = x is not None and self.team.two_is_mine(self.repo, x)
        me = clean_name(self.repo.user or "").lower()
        if x is not None:
            for btn, who in ((self.keep, x.shown_by), (self.other, x.kept_by)):
                name = clean_name(who)
                btn.setText("Keep mine" if name.lower() == me else f"Keep {name}'s")
                btn.setToolTip(f"Keep {'your' if name.lower() == me else name + chr(39) + 's'} "
                               "transcript and delete the other one")
        self.go.setEnabled(x is not None)
        self.keep.setEnabled(mine)
        self.other.setEnabled(mine)
        self.ask.setEnabled(bool(mine and x is not None and not x.ask
                                 and not self.team.is_manager(self.repo)))

    def _go(self) -> None:
        x = self.current()
        if x is not None:
            self.team._go_to(_where(x.place))

    def _settle(self, keep: str) -> None:
        x = self.current()
        if x is not None and self.team.settle_two(x.unit, keep):
            self.fill()

    def _ask(self) -> None:
        x = self.current()
        if x is not None and self.team.ask_manager(x.unit):
            self.fill()


class ReviewDialog(QDialog):
    """Approval. Curators check genes (Approved / Finished); a manager then confirms
    them, or returns one to its curator with a note. The confirmed genes are the
    team's official result."""

    VIEWS = (("Checked, waiting for a manager", "waiting"),
             ("Returned to the curator", "returned"),
             ("Confirmed", "confirmed"))

    def __init__(self, team_menu: "TeamMenu", t, repo: Repository, curator: str = ""):
        super().__init__(team_menu.owner)
        self.team, self.t, self.repo = team_menu, t, repo
        self.boss = team_menu.is_manager(repo)
        self.setWindowTitle("Approval")
        self.resize(900, 460)
        body, foot, c = tl._help_frame(self, "Approval", "")     # no subtitle (qian)
        self._c = c
        muted = f"color: {c['muted'].name()};"
        top = QHBoxLayout()
        top.setSpacing(8)
        self.view = rs.combo(self)
        for text, key in self.VIEWS:
            self.view.addItem(text, key)
        self.view.setMinimumWidth(self.view.fontMetrics().horizontalAdvance(
            max((v[0] for v in self.VIEWS), key=len)) + 76)      # never "Che…ger"
        self.view.currentIndexChanged.connect(self.fill)
        top.addWidget(self.view)
        who = QLabel("Curator", self)
        who.setFont(rs.small_font(self))
        who.setStyleSheet(muted)
        top.addSpacing(8)
        top.addWidget(who)
        self.who = rs.combo(self)
        self.who.setMinimumWidth(130)
        self.who.addItem("everyone", "")
        self.who.currentIndexChanged.connect(self.fill)
        top.addWidget(self.who)
        top.addStretch(1)
        self.count = QLabel("", self)
        self.count.setFont(rs.small_font(self))
        self.count.setStyleSheet(muted)
        top.addWidget(self.count)
        body.addLayout(top)
        self.table = QTableWidget(0, 4, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "Curator", "What"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        rs.flat_table(self.table, 24)
        self.table.setStyleSheet(self.table.styleSheet().replace(
            "border-radius: 6px", "border-radius: 8px")
            + "QTableWidget { selection-background-color: rgba(61,123,224,0.18);"
              " selection-color: palette(text); }")
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        self.table.itemDoubleClicked.connect(lambda _i: self._go())
        body.addWidget(self.table, 1)
        self.go = tl._help_button("Go to", self, c)
        self.go.clicked.connect(self._go)
        self.confirm = tl._help_button("Confirm", self, c)
        self.confirm.clicked.connect(lambda: self._word(vser.CONFIRMED, self.picked()))
        self.confirm_all = tl._help_button("Confirm all listed", self, c)
        self.confirm_all.clicked.connect(lambda: self._word(vser.CONFIRMED, list(self.rows)))
        self.ret = tl._help_button("Return to curator…", self, c)
        self.ret.clicked.connect(lambda: self._word(vser.RETURNED, self.picked()))
        self.back = tl._help_button("Take back", self, c)
        self.back.setToolTip("Remove the manager's decision from the genes selected")
        self.back.clicked.connect(lambda: self._word("", self.picked()))
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.accept)
        for b in (self.go, self.confirm, self.confirm_all, self.ret, self.back):
            b.setVisible(self.boss or b is self.go)      # a curator only looks
            foot.addWidget(b)
        foot.addStretch(1)
        foot.addWidget(close)
        self.rows: list[str] = []
        if not self.boss and team_menu.approval(t, repo)["returned_mine"]:
            self.view.setCurrentIndex(1)
        if curator:                     # opened from a member's "N to confirm"
            self.who.addItem(curator, curator)
            self.who.setCurrentIndex(1)
        self.fill()

    def _subtitle(self) -> str:
        if self.boss:
            return "Confirm what the curators checked, or return a gene with a note."
        folder = self.team.folder(self.repo)
        names = ", ".join(folder.managers()) if folder is not None else ""
        return ("A manager" + (f" ({names})" if names else "") + " confirms the genes "
                "you checked, or returns one with a note. Fix a returned gene and "
                "approve it again.")

    LIMIT = 2000

    def fill(self) -> None:
        data = self.team.approval(self.t, self.repo)
        key = self.view.currentData()
        units = data[key]
        names = sorted({data["curator"].get(u, "") for u in units} - {""}, key=str.lower)
        want = self.who.currentData() or ""
        self.who.blockSignals(True)
        self.who.clear()
        self.who.addItem("everyone", "")
        for n in names:
            self.who.addItem(n, n)
        self.who.setCurrentIndex(max(0, self.who.findData(want)))
        self.who.blockSignals(False)
        want = self.who.currentData() or ""
        units = [u for u in units if not want or data["curator"].get(u, "") == want]
        self.rows = units
        shown = units[:self.LIMIT]
        self.table.setRowCount(len(shown))
        reviews = data["reviews"]
        for r, u in enumerate(shown):
            g = self.t.doc.genes.get(u)
            where = f"{g.seqid}:{g.start + 1:,}-{g.end:,}" if g is not None else "deleted"
            rv = reviews.get(u)
            if key == "waiting":
                line, details = self.team.gene_note(self.t, g) if g is not None else ("", [])
                what = "; ".join([line] + details[:3])
                if rv is not None and not rv.current:
                    what = f"changed since {rv.by} {rv.state} it; " + what
            else:
                what = f"{rv.state} by {rv.by}, {_day(rv.at)}" + \
                    (f": {rv.note}" if rv.note else "")
            name = ts.gene_label(g) if g is not None else u
            for col, text in enumerate((name, where, data["curator"].get(u, ""), what)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                item.setData(Qt.ItemDataRole.UserRole, u)
                self.table.setItem(r, col, item)
        self.count.setText(f"{len(units):,} gene{'' if len(units) == 1 else 's'}"
                           + (f" (first {self.LIMIT:,} shown)" if len(units) > self.LIMIT
                              else ""))
        self._update()

    def picked(self) -> list[str]:
        rows = sorted({i.row() for i in self.table.selectedItems()})
        return [self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) for r in rows]

    def _update(self) -> None:
        key = self.view.currentData()
        some = bool(self.picked())
        self.go.setEnabled(some)
        self.confirm.setEnabled(self.boss and some and key != "confirmed")
        self.confirm_all.setEnabled(self.boss and bool(self.rows) and key == "waiting")
        self.ret.setEnabled(self.boss and some)
        self.back.setEnabled(self.boss and some and key != "waiting")

    def _go(self) -> None:
        units = self.picked()
        g = self.t.doc.genes.get(units[0]) if units else None
        if g is not None:
            self.team._go_to(f"{g.seqid}:{g.start + 1}-{g.end}")

    def _word(self, state: str, units: list[str]) -> None:
        if units and self.team.review_genes(units, state):
            self.fill()


class ReturnedDialog(QDialog):
    """Genes a manager returned to you (qian 2026-11-25: a return is an important
    message, not only a comment): each gene, who returned it, when, and the note."""

    def __init__(self, team_menu: "TeamMenu", t, repo: Repository):
        super().__init__(team_menu.owner)
        self.team, self.t, self.repo = team_menu, t, repo
        self.setWindowTitle("Returned genes")
        self.resize(820, 400)
        body, foot, c = tl._help_frame(self, "Returned genes", "")
        self.table = QTableWidget(0, 5, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "Returned by", "When",
                                              "Note"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        rs.flat_table(self.table, 24)
        self.table.setStyleSheet(self.table.styleSheet().replace(
            "border-radius: 6px", "border-radius: 8px")
            + "QTableWidget { selection-background-color: rgba(61,123,224,0.18);"
              " selection-color: palette(text); }")
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        self.table.itemDoubleClicked.connect(lambda _i: self._go())
        body.addWidget(self.table, 1)
        self.note = QLabel("Correct each gene and approve it again. At your next Sync it "
                           "goes back to the manager for confirmation.", self)
        self.note.setWordWrap(True)
        self.note.setFont(rs.small_font(self))
        self.note.setStyleSheet(f"color: {c['muted'].name()};")
        body.addWidget(self.note)
        self.go = tl._help_button("Go to", self, c)
        self.go.clicked.connect(self._go)
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.accept)
        foot.addWidget(self.go)
        foot.addStretch(1)
        foot.addWidget(close)
        self.rows: list[str] = []
        self.fill()

    def fill(self) -> None:
        data = self.team.approval(self.t, self.repo)
        self.rows = list(data["returned_mine"])
        self.table.setRowCount(len(self.rows))
        for r, u in enumerate(self.rows):
            g = self.t.doc.genes.get(u)
            rv = data["reviews"].get(u)
            where = f"{g.seqid}:{g.start + 1:,}-{g.end:,}" if g is not None else "deleted"
            cells = (ts.gene_label(g) if g is not None else u, where,
                     rv.by if rv else "", _day(rv.at) if rv else "",
                     (rv.note if rv else "") or "No note")
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                item.setData(Qt.ItemDataRole.UserRole, u)
                self.table.setItem(r, col, item)
        if self.rows:
            self.table.selectRow(0)
        self._update()

    def picked(self) -> str:
        r = self.table.currentRow()
        return self.rows[r] if 0 <= r < len(self.rows) else ""

    def _update(self) -> None:
        self.go.setEnabled(bool(self.picked()))

    def _go(self) -> None:
        g = self.t.doc.genes.get(self.picked())
        if g is not None:
            self.team._go_to(f"{g.seqid}:{g.start + 1}-{g.end}")


class ContributionsDialog(QDialog):
    """Who did what since the team started, from this copy (Sync first to count
    everyone's latest work): a row per curator, and the genes of the row selected."""

    HEAD = ["Curator", "Approved, unchanged", "Modified", "New genes", "Deleted",
            "What was modified"]

    def __init__(self, team_menu: "TeamMenu", data: dict, start: int, total: int):
        super().__init__(team_menu.owner)
        self.team, self.data = team_menu, data
        from editbrowser.widgets import dialogs

        self.setWindowTitle("Contributions")
        self.resize(820, 560)
        box, foot, _c = dialogs.frame(self, "Contributions")
        touched = sum(p["approved"] + p["modified"] + p["deleted"] + p["marked"]
                      for p in data.values())
        top = QLabel(f"The team started with {start:,} genes; there are {total:,} now. "
                     f"{max(0, start - touched):,} of the starting genes are untouched. "
                     "A gene is counted for the curator who edited it last.", self)
        top.setWordWrap(True)
        box.addWidget(top)
        self.names = sorted(data, key=lambda n: -sum(
            data[n][k] for k in ("approved", "modified", "new", "deleted")))
        self.table = QTableWidget(len(self.names), len(self.HEAD), self)
        self.table.setHorizontalHeaderLabels(self.HEAD)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(5, QHeaderView.ResizeMode.Stretch)
        for r, name in enumerate(self.names):
            for col, text in enumerate(self.row(name)):
                self.table.setItem(r, col, QTableWidgetItem(text))
        self.table.itemSelectionChanged.connect(self._show)
        box.addWidget(self.table, 1)
        self.details = QPlainTextEdit(self)
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Select a curator to list their genes.")
        box.addWidget(self.details, 2)
        row = QHBoxLayout()
        save = QPushButton("Save as table…", self)
        save.clicked.connect(self._save)
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        row.addWidget(save)
        row.addStretch(1)
        row.addWidget(close)
        dialogs.footer(self, foot, row)
        if self.names:
            self.table.selectRow(0)

    def row(self, name: str) -> list[str]:
        p = self.data[name]
        what = ", ".join(f"{k} {n:,}" for k, n in sorted(p["what"].items(),
                                                        key=lambda kv: -kv[1]))
        return [name, f"{p['approved']:,}", f"{p['modified']:,}", f"{p['new']:,}",
                f"{p['deleted']:,}", what]

    def _show(self) -> None:
        r = self.table.currentRow()
        if not 0 <= r < len(self.names):
            return self.details.setPlainText("")
        lines = []
        for gene, kind, details in self.data[self.names[r]]["genes"][:2000]:
            lines.append(f"{gene}  ({kind})")
            lines += [f"    {d}" for d in details]
        self.details.setPlainText("\n".join(lines))

    def table_text(self) -> str:
        """Two tables, tab-separated: the counts, then one line per gene."""
        out = ["\t".join(self.HEAD)]
        out += ["\t".join(self.row(n)) for n in self.names]
        out += ["", "\t".join(["Curator", "Gene", "Kind", "Changes"])]
        for n in self.names:
            for gene, kind, details in self.data[n]["genes"]:
                out.append("\t".join([n, gene, kind, "; ".join(details)]))
        return "\n".join(out) + "\n"

    def _save(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save contributions", "contributions.tsv",
                                               "Table (*.tsv)")
        if path:
            Path(path).write_text(self.table_text(), encoding="utf-8")


class PendingChange:
    """A gene you changed since your last save point and have not synced: one History
    row, so it can be put back quickly (qian 2026-11-26)."""

    def __init__(self, change, name: str, at: str, edits=None, user: str = ""):
        self.change, self.unit, self.name = change, change.unit, name
        self.at = self.time = at                  # aware ISO of the latest edit, or ""
        self.edits = list(edits or [])             # (index in doc.done, Edit), oldest first
        self.user = user
        self.id = "pending:" + change.unit
        self.parent = self.parent2 = None

    @property
    def words(self) -> str:
        kind = {"added": "Added", "removed": "Deleted"}.get(self.change.kind, "Modified")
        n = len(self.edits)
        return f"{kind} {self.name}" + (f" ({n} edits)" if n > 1 else "")


def _edit_iso(e) -> str:
    """An undo-journal edit's time (local, no zone) as an aware ISO time."""
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(e.time)
    except (TypeError, ValueError):
        return ""
    if when.tzinfo is None:
        when = when.astimezone()                  # the journal keeps local time
    return when.isoformat()


def _same_lines(text: str | None, g) -> bool:
    """True when gene ``g`` is the saved unit text (stamps and line order aside)."""
    from genome_vcs import serialization as _ser
    from editbrowser.backends.gene_models import gene_lines

    if g is None or text is None:
        return g is None and text is None
    a = {f.without_stamps().line() for f in _ser.features(text)}
    b = {f.without_stamps().line() for f in _ser.features("\n".join(gene_lines(g)) + "\n")}
    return a == b


def _after_save_point(e, ch, since: float) -> bool:
    """Whether journal edit ``e`` came after the save point made at ``since``. Times
    are whole seconds, so an edit in the save point's own second counts unless it
    left the gene just as the save point keeps it (that edit went into the save)."""
    when = _entry_time({"at": _edit_iso(e)})
    if when != since:
        return when > since
    try:
        return not _same_lines(ch.old, e.after.get(ch.unit))
    except Exception:                     # noqa: BLE001 - count it, rather than hide it
        return True


def pending_changes(t, repo) -> list:
    """The genes changed since the last save point, newest edit first (manager words
    and kept versions left out: they are not a gene's edits)."""
    try:
        changes = repo.status()
    except Exception:                     # noqa: BLE001 - the history shows anyway
        return []
    head = repo.head_commit()
    since = 0.0
    if head:
        try:
            since = _entry_time(repo.get_commit(head))
        except Exception:                 # noqa: BLE001
            since = 0.0
    doc = getattr(t, "doc", None)
    rows = []
    for ch in changes:
        if ch.unit.startswith("#"):
            continue
        edits = []
        if doc is not None:
            try:
                edits = [(k, e) for k, e in doc.gene_history(ch.unit)
                         if _after_save_point(e, ch, since)]
            except Exception:             # noqa: BLE001
                edits = []
        g = doc.genes.get(ch.unit) if doc is not None else None
        if g is None:
            g = next((e.before.get(ch.unit) for _k, e in edits
                      if e.before.get(ch.unit) is not None), None)
        name = ts.gene_label(g) if g is not None else ch.unit
        at = _edit_iso(edits[-1][1]) if edits else ""
        rows.append(PendingChange(ch, name, at, edits, repo.user or ""))
    rows.sort(key=lambda x: _entry_time({"at": x.at}) if x.at else float("inf"),
              reverse=True)
    return rows


SOLVED_LABEL = "Sync conflict solved"

GRAPH_ROLE = Qt.ItemDataRole.UserRole + 7
DOT_ROLE = Qt.ItemDataRole.UserRole + 8        # the member's colour of a row's dot
JUMP_ROLE = Qt.ItemDataRole.UserRole + 9       # a restore's dashed jump through a row
_LINE_GREY = "#9aa3ad"
_JUMP_COLOUR = "#e08a1e"
_RESTORE_RE = re.compile(r"^Restore .* from ([0-9a-f]{6,})\s*$")


def _row_key(x) -> str:
    if isinstance(x, PendingChange):
        return ""
    if isinstance(x, dict):
        return str(x.get("commit") or "")
    return getattr(x, "id", "") or ""


def _row_when(x) -> str:
    if isinstance(x, dict):
        return _when(x.get("at", ""))
    return _when(getattr(x, "time", "") or getattr(x, "at", ""))


def restore_jumps(repo, rows) -> list[tuple[int, int]]:
    """(restore row, row it went back to) for each restore whose point is in the
    list (qian 2026-11-26: see where a restore went)."""
    keys = [_row_key(x) for x in rows]
    out = []
    for r, k in enumerate(keys):
        if not k:
            continue
        x = rows[r]
        msg = getattr(x, "message", None)
        if msg is None:
            try:
                msg = repo.get_commit(k).message
            except Exception:             # noqa: BLE001 - not a save point here
                continue
        m = _RESTORE_RE.match((msg or "").strip().splitlines()[0] if msg else "")
        if not m:
            continue
        to = next((j for j in range(r + 1, len(keys))
                   if keys[j] and keys[j].startswith(m.group(1))), None)
        if to is not None:
            out.append((r, to))
    return out


def jump_marks(jumps, n: int) -> tuple[dict[int, list], int]:
    """Each row's part of the jumps as (lane, "start" | "mid" | "end"), and how many
    jump lanes there are (jumps that overlap side by side)."""
    ends: list[int] = []
    marks: dict[int, list] = {}
    for s, e in sorted(jumps):
        lane = next((i for i, last in enumerate(ends) if last < s), None)
        if lane is None:
            lane = len(ends)
            ends.append(e)
        else:
            ends[lane] = e
        marks.setdefault(s, []).append((lane, "start"))
        for r in range(s + 1, e):
            marks.setdefault(r, []).append((lane, "mid"))
        marks.setdefault(e, []).append((lane, "end"))
    return marks, len(ends)
_LANE_W = 12
_LANE_COLOURS = ("#3d7be0", "#8e5bd6", "#2e9e5b", "#e08a1e", "#d04b6b", "#1f9bb0",
                 "#7a7f2a", "#a0522d")


def history_graph(repo, rows, pending_head: str | None = None) -> list[tuple]:
    """The path of the save points, as ``git log --graph`` draws it (qian
    2026-11-26): for each row (newest first) its lane, the lanes coming in from
    above and going on below, and the lanes of its parents. Rows not on the graph
    (a restore point whose save point this copy does not have) get lane None."""
    def key(x):
        if isinstance(x, PendingChange):
            return x.id
        if isinstance(x, dict):
            return x.get("commit") or ""
        return x.id

    keys = [key(x) for x in rows]
    shown = set(k for k in keys if k)
    cache: dict[str, object] = {}

    def commit(cid):
        if cid not in cache:
            try:
                cache[cid] = repo.get_commit(cid)
            except Exception:             # noqa: BLE001 - a save point not here
                cache[cid] = None
        return cache[cid]

    def seen_parents(cid) -> list[str]:
        """The nearest shown save points behind ``cid`` (folded ones skipped)."""
        c = commit(cid)
        start = [p for p in ((c.parent, c.parent2) if c else ()) if p]
        out, todo, been, steps = [], list(start), set(), 0
        while todo and steps < 4000:
            steps += 1
            x = todo.pop(0)
            if x in been:
                continue
            been.add(x)
            if x in shown:
                if x not in out:
                    out.append(x)
                continue
            cx = commit(x)
            if cx is not None:
                todo += [p for p in (cx.parent, cx.parent2) if p]
        return out

    pend = [k for k in keys if k.startswith("pending:")]
    parents: dict[str, list[str]] = {}
    for i, k in enumerate(pend):
        nxt = pend[i + 1] if i + 1 < len(pend) else None
        if nxt:
            parents[k] = [nxt]
        else:
            head = pending_head
            parents[k] = [head] if head in shown else (seen_parents(head) if head else [])
    lanes: list[str | None] = []
    out = []
    done_keys: set[str] = set()
    for k in keys:
        if not k or k in done_keys or (k not in parents and commit(k) is None):
            out.append((None, [], [], []))
            continue
        done_keys.add(k)
        ps = parents.get(k)
        if ps is None:
            ps = seen_parents(k)
        if k in lanes:
            col = lanes.index(k)
        else:
            col = lanes.index(None) if None in lanes else len(lanes)
            if col == len(lanes):
                lanes.append(None)
            lanes[col] = k
        before = list(lanes)
        for i, x in enumerate(lanes):
            if x == k:
                lanes[i] = None
        mine = []
        for j, p in enumerate(ps):
            if p in lanes:
                mine.append(lanes.index(p))
                continue
            at = col if j == 0 else (lanes.index(None) if None in lanes else len(lanes))
            if at == len(lanes):
                lanes.append(None)
            lanes[at] = p
            mine.append(at)
        while lanes and lanes[-1] is None:
            lanes.pop()
        out.append((col, before, list(lanes), mine, k))
    return [x if len(x) == 5 else (None, [], [], [], "") for x in out]


class _GraphDelegate(QStyledItemDelegate):
    """The When cell with the path of the save points drawn on its left."""

    def __init__(self, parent, width_lanes: int, jump_lanes: int = 0) -> None:
        super().__init__(parent)
        self.lanes = max(1, width_lanes)
        self.w = 6 + (self.lanes + jump_lanes) * _LANE_W

    def sizeHint(self, option, index):
        size = super().sizeHint(option, index)
        size.setWidth(size.width() + self.w)
        return size

    def paint(self, painter, option, index) -> None:
        g = index.data(GRAPH_ROLE)
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        r = option.rect
        lane_area = r.adjusted(0, 0, -(r.width() - self.w), 0)
        if opt.state & QStyle.StateFlag.State_Selected:
            painter.fillRect(lane_area, QColor(61, 123, 224, 46))
        elif opt.features & QStyleOptionViewItem.ViewItemFeature.Alternate:
            painter.fillRect(lane_area, opt.palette.alternateBase())
        if g and g[0] is not None:
            col, before, after, mine, k = g
            painter.save()
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            top, bottom, mid = r.top(), r.bottom() + 1, r.center().y()

            def x(i):
                return r.left() + 8 + i * _LANE_W

            def pen(_i):
                # the lines are grey; the dot carries the member's colour
                return QPen(QColor(_LINE_GREY), 1.6)

            for i, v in enumerate(before):
                if v is None:
                    continue
                painter.setPen(pen(i))
                if v == k:
                    painter.drawLine(QPointF(x(i), top), QPointF(x(col), mid))
                elif i < len(after) and after[i] == v:
                    painter.drawLine(QPointF(x(i), top), QPointF(x(i), bottom))
                else:
                    painter.drawLine(QPointF(x(i), top), QPointF(x(i), mid))
            for i in mine:
                painter.setPen(pen(i))
                painter.drawLine(QPointF(x(col), mid), QPointF(x(i), bottom))
            for i, v in enumerate(after):
                if v is not None and i not in mine and not (
                        i < len(before) and before[i] == v):
                    painter.setPen(pen(i))
                    painter.drawLine(QPointF(x(i), mid), QPointF(x(i), bottom))
            dot = QColor(index.data(DOT_ROLE) or _LINE_GREY)
            jumps = index.data(JUMP_ROLE) or []
            jp = QPen(QColor(_JUMP_COLOUR), 1.6, Qt.PenStyle.DashLine)
            for lane, kind in jumps:
                jx = x(self.lanes + lane)
                painter.setPen(jp)
                painter.setBrush(Qt.BrushStyle.NoBrush)
                if kind == "mid":
                    painter.drawLine(QPointF(jx, top), QPointF(jx, bottom))
                elif kind == "start":
                    painter.drawLine(QPointF(x(col) + 4, mid), QPointF(jx, mid))
                    painter.drawLine(QPointF(jx, mid), QPointF(jx, bottom))
                else:                      # into the point it went back to
                    painter.drawLine(QPointF(jx, top), QPointF(jx, mid))
                    painter.drawLine(QPointF(jx, mid), QPointF(x(col) + 6, mid))
                    painter.setPen(QPen(QColor(_JUMP_COLOUR), 1.6))
                    tip = x(col) + 5
                    painter.drawLine(QPointF(tip, mid), QPointF(tip + 4, mid - 3))
                    painter.drawLine(QPointF(tip, mid), QPointF(tip + 4, mid + 3))
            painter.setPen(QPen(dot.darker(120), 1.4))
            painter.setBrush(QColor("#ffffff") if k.startswith("pending:") else dot)
            painter.drawEllipse(QPointF(x(col), mid), 4.2, 4.2)
            painter.restore()
        shifted = QStyleOptionViewItem(option)
        shifted.rect = r.adjusted(self.w, 0, 0, 0)
        super().paint(painter, shifted, index)


def conflict_name_of(tr) -> str:
    """Whose version a transcript is in a Sync conflict shown as two ("" when none)."""
    from urllib.parse import unquote

    return unquote(tr.attrs.get(CONFLICT_ATTR, "")) if hasattr(tr, "attrs") else ""


def conflict_names_of(g) -> set[str]:
    return {n for n in (conflict_name_of(tr) for tr in g.transcripts) if n}


def conflict_tag(name: str) -> str:
    from genome_vcs import merge as _mg

    return _mg._tag_of(name)


class HistoryDialog(QDialog):
    """The commits of this branch: what each changed, and going back (revert one commit,
    or restore the annotation as it was at one)."""

    def __init__(self, team_menu: "TeamMenu", repo: Repository, gene: str | None = None,
                 ref: str | None = None, pending: list | None = None):
        super().__init__(team_menu.owner)
        self.again = None                 # older callers: never set now
        self._ref, self._with_pending = ref, pending is not None
        self._outer = QVBoxLayout(self)
        self._outer.setContentsMargins(0, 0, 0, 0)
        self._outer.setSpacing(0)
        self._page = None
        self.resize(760, 480)
        self._build(team_menu, repo, gene, ref, pending)

    def _build(self, team_menu, repo, gene, ref, pending) -> None:
        """The window's content on one page, so a restore can build it again in
        place (qian 2026-11-26: the window stays open, nothing closes)."""
        self.team, self.repo, self.gene = team_menu, repo, gene
        self._lit = None
        title = (f"History of {gene}" if gene else
                 f"{_who(ref)}'s save points" if ref else "History")
        self.setWindowTitle(title)
        page = QWidget(self)
        if gene:
            self.rows = [c for c, _t in repo.history(gene)]
        else:
            tip = (repo.ref(SHARED + ref) or ref) if ref else None
            self.rows = repo.log(tip)
        n = len(self.rows)
        # the team's restore points in the same list (qian 2026-11-25: one window)
        self.points: list[dict] = []
        self.boss = False
        if not gene and not ref and repo.remote:
            try:
                self.points = list(team_menu.restore_points(repo))
                self.boss = team_menu.is_manager(repo)
            except Exception:             # noqa: BLE001 - the history shows anyway
                self.points = []
        # a point made at one of your own Syncs is that save point: one row, marked
        # as a team restore point (qian 2026-11-25: every push is one)
        ids = {c.id for c in self.rows}
        self.point_of: dict[str, dict] = {}
        for p in self.points:
            if p.get("commit") in ids:
                self.point_of.setdefault(p["commit"], p)
        extra = [p for p in self.points if p.get("commit") not in self.point_of
                 or self.point_of[p["commit"]] is not p]
        extra = [p for p in extra if p.get("commit") not in ids]
        if self.points:
            self.rows = sorted(self.rows + extra, key=_entry_time, reverse=True)
        # two kinds of going back (qian 2026-11-25): a save point not synced yet only
        # changes your copy; a synced one is the whole team's, for a manager only
        self.synced: set[str] = set()
        if not gene and not ref and repo.remote:
            try:
                tip_ = repo.ref(SHARED + repo.head)
                self.synced = repo.ancestors(tip_) if tip_ else set()
            except Exception:             # noqa: BLE001
                self.synced = set()
        # synced save points fold into the Sync that shared them (qian 2026-11-26):
        # your steps since the last Sync stay one by one; a click on a Sync row shows
        # every step it carried
        self.shares: dict = {}
        self._share_details: dict = {}
        if not gene and not ref and repo.remote:
            try:
                folder = team_menu.folder(repo)
                self.shares = folder.shares() if folder is not None else {}
            except Exception:             # noqa: BLE001 - the history shows anyway
                self.shares = {}
            folded: set[str] = set()
            for commit in self.shares:
                got = self._detail(commit)
                if got:
                    folded |= {c.id for c in got["commits"]}
            keep = set(self.shares) | set(self.point_of)
            self.rows = [c for c in self.rows if isinstance(c, dict) or c.id in keep
                         or c.id not in folded or c.id not in self.synced]
        # the genes changed since your last save point, one row each, on top (qian
        # 2026-11-26: see the changed genes before Sync and put one back quickly)
        self.pending = list(pending or []) if not gene and not ref and repo.remote else []
        self.rows = self.pending + self.rows
        k = len(self.points)
        n = len([c for c in self.rows if not isinstance(c, (dict, PendingChange))])
        count = "No save points yet" if not n else f"{n:,} save point" + ("s" if n != 1 else "")
        if k:
            count += f" and {k:,} team restore point" + ("s" if k != 1 else "")
        if self.pending:
            m = len(self.pending)
            count = f"{m:,} gene" + ("s" if m != 1 else "") + " changed since your last " \
                "Sync, " + count[0].lower() + count[1:]
        sub = (f"{count} that changed this gene. Pick one to see what it changed."
               if gene else
               f"{count}, the newest first. Pick one to see what it changed." if ref else
               f"{count}, the newest first. Violet ⬆ rows are Syncs that brought a "
               "member's new work to the team. Bold rows are team restore points. Each dot "
               "has its member's colour; an orange dashed line is a restore going back "
               "to its point."
               + (" Not synced genes can be put back one by one." if self.pending else ""))
        # the Comment window's look (qian 2026-11-23): title + a grey line, a table
        # without grid, a rounded box for the details, small grey buttons
        body, foot, c = tl._help_frame(page, title, sub)
        self._team_mode = not gene and not ref and bool(repo.remote)
        # the save point's number (its short ID) last (qian 2026-11-26)
        heads = ["When", "Who", "What"] + (["Shared"] if self._team_mode else []) + ["ID"]
        self.table = QTableWidget(len(self.rows), len(heads), self)
        self.table.setHorizontalHeaderLabels(heads)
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
        # the Syncs that brought a member's new work to the team (qian 2026-11-25; a
        # Sync that only takes from the team is not one)
        shares = self.shares
        violet = QColor(rs.VIOLET)
        tint = QColor(violet)
        tint.setAlpha(34)
        # the path of the save points, as a git tree, left of the time (qian
        # 2026-11-26)
        try:
            graph = history_graph(repo, self.rows, repo.head_commit())
        except Exception:                 # noqa: BLE001 - the list shows anyway
            graph = [(None, [], [], [], "")] * len(self.rows)
        width = max([len(g[1]) for g in graph] + [len(g[2]) for g in graph] + [1])
        # a restore jumps back to the point it restored (qian 2026-11-26): a dashed
        # line from the restore row to that row; the rows it took back are greyed
        self._jumps = restore_jumps(repo, self.rows)
        marks, n_jump = jump_marks(self._jumps, len(self.rows))
        self._set_aside = {r: s for s, e in self._jumps for r in range(s + 1, e)}
        self.table.setItemDelegateForColumn(0, _GraphDelegate(self.table, width, n_jump))

        def dot_of(name: str) -> str:
            """Each member's own colour, as on their avatar (qian 2026-11-26)."""
            try:
                return team_menu.color_of(name, repo) if name else _LINE_GREY
            except Exception:             # noqa: BLE001
                return _LINE_GREY
        id_col = len(heads) - 1
        for r, cm in enumerate(self.rows):
            cid = ("" if isinstance(cm, PendingChange) else
                   str(cm.get("commit", ""))[:8] if isinstance(cm, dict) else cm.short)
            item = QTableWidgetItem(cid)
            item.setForeground(grey)
            item.setToolTip(f"Save point {cid}" if cid else "Not in a save point yet")
            self.table.setItem(r, id_col, item)
            if isinstance(cm, PendingChange):
                self._pending_row(r, cm, grey)
                self.table.item(r, 0).setData(GRAPH_ROLE, graph[r])
                self.table.item(r, 0).setData(DOT_ROLE, dot_of(cm.user))
                continue
            point = cm if isinstance(cm, dict) else self.point_of.get(cm.id)
            if isinstance(cm, dict):           # a team restore point
                sh = self._share_of(cm.get("commit"))
                label = (f"⬆ {sh['name']}'s Sync shared {_share_size(sh)} with the team"
                         if sh else "Team restore point: " + team_menu.point_label(cm))
                cells = (_when(cm.get("at", "")), cm.get("by", ""), label)
                tip = (f"{team_menu.point_label(cm)}, {cm.get('by', '')}"
                       + (f" on {cm['host']}" if cm.get("host") else "")
                       + f", save point {str(cm.get('commit', ''))[:8]}")
            else:
                sh = self._share_of(cm.id)
                words = _commit_words(cm)
                if sh:
                    words = f"⬆ {sh['name']}'s Sync shared {_share_size(sh)} with the team"
                elif point is not None:
                    words = "Team restore point: " + team_menu.point_label(point)
                cells = (_when(cm.time), sh["name"] if sh else cm.author, words)
                tip = cm.message
            if point is not None:
                tip += "\nA team restore point: the whole team as it was then"
            synced_in = (shares.get(cm.get("commit")) is not None if isinstance(cm, dict)
                         else cm.id in shares)
            aside = r in self._set_aside
            if aside:
                tip += "\nTaken back by the restore of " + _row_when(self.rows[self._set_aside[r]])
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if col == 0:
                    item.setForeground(grey)
                    item.setToolTip(_when(cm.get("at", ""), full=True) if isinstance(cm, dict)
                                    else f"{_when(cm.time, full=True)}, save point {cm.short}")
                else:
                    item.setToolTip(tip + ("\nA Sync that brought new work to the team"
                                           if synced_in else ""))
                if point is not None:
                    f = item.font()
                    f.setBold(True)
                    item.setFont(f)
                if synced_in:
                    item.setBackground(tint)
                    if col == 2:
                        item.setForeground(violet)
                if aside:                  # taken back by a later restore
                    item.setForeground(grey)
                    f = item.font()
                    f.setItalic(True)
                    item.setFont(f)
                if col == 0:
                    item.setData(GRAPH_ROLE, graph[r])
                    item.setData(DOT_ROLE, dot_of(cells[1]))
                    item.setData(JUMP_ROLE, marks.get(r, []))
                self.table.setItem(r, col, item)
            if self._team_mode:
                on = isinstance(cm, dict) or cm.id in self.synced
                item = QTableWidgetItem("Synced" if on else "Not synced")
                item.setForeground(grey if on else QColor(rs.AMBER))
                item.setToolTip("Shared with the team: only a manager can bring the whole "
                                "team back to it" if on else
                                "Only on your copy so far: you can restore your copy to it")
                self.table.setItem(r, 3, item)
        self.table.itemSelectionChanged.connect(self._show)
        body.addWidget(self.table, 3)
        self.details = QPlainTextEdit(self)
        self.details.setReadOnly(True)
        self.details.setFont(rs.small_font(self))
        # read only: no blue focus edge
        self.details.setStyleSheet(tl._text_box_qss(c).split("QPlainTextEdit:focus")[0])
        self.details.setPlaceholderText("Pick a save point to see what it changed.")
        body.addWidget(self.details, 2)
        # no "Undo this save point" (qian 2026-11-25): undoing one save point out of
        # order could break approvals and confirms; restoring a whole point is safe
        # one Restore button (qian 2026-11-25): a save point not synced yet restores
        # your copy; a synced point brings the whole team back (managers, big warning)
        self.restore = tl._help_button(f"Restore {gene} to this save point" if gene
                                       else "Restore…", self, c)
        self.restore.clicked.connect(self._restore_any)
        self.export = tl._help_button("Export as GFF3…", self, c)
        self.export.clicked.connect(self._export)
        # the curation report under History (qian 2026-11-25)
        self.report_btn = tl._help_button("Report…", self, c)
        self.report_btn.setToolTip("Every change by transcript and by position, with "
                                   "the genes before and after")
        # History is modal: it closes first, so the report can stay open beside
        # the browser
        self.report_btn.clicked.connect(lambda: (self.accept(), QTimer.singleShot(
            0, lambda: team_menu.curation_report(gene))))
        self.close_btn = tl._help_button("Close", self, c)
        self.close_btn.clicked.connect(self.accept)
        for btn in (self.restore, self.export, self.report_btn):
            foot.addWidget(btn)
        foot.addStretch(1)
        foot.addWidget(self.close_btn)
        self._own = ref is None                    # going back: your own branch
        self.restore.setEnabled(self._own and bool(self.rows))
        self.export.setEnabled(bool(self.rows))
        self._outer.addWidget(page)
        self._page = page
        if self.rows:
            self.table.selectRow(0)

    def _pending_row(self, r: int, cm: "PendingChange", grey: QColor) -> None:
        """A gene changed and not synced yet."""
        first = (cm.change.plain() or [""])[0]
        cells = (_when(cm.at) if cm.at else "Now", cm.user, cm.words,
                 "Not synced")
        tip = (f"{cm.words}: on your copy only.\nPick it and Restore… to put this gene "
               "back as it was at your last Sync.")
        for col, text in enumerate(cells):
            item = QTableWidgetItem(text)
            if col == 0:
                item.setForeground(grey)
                item.setToolTip(_when(cm.at, full=True) if cm.at else "")
            elif col == 3:
                item.setForeground(QColor(rs.AMBER))
                item.setToolTip("Only on your copy so far")
            else:
                item.setToolTip(tip + (f"\n{first}" if first else ""))
            self.table.setItem(r, col, item)

    def _show_pending(self, c: "PendingChange") -> None:
        # plain words, what is different now; no field names, no list of the single
        # edits (qian 2026-11-26: too complicated)
        n = len(c.edits)
        when = (f", {n} edit{'' if n == 1 else 's'} (last {_when(c.at)})" if n else "")
        self.details.setPlainText(
            self._plain_block(c.change) + f"\n\n{c.user}{when}, not synced yet")

    def _gene_name(self, unit: str) -> str:
        t = self.team.editor.track() if hasattr(self.team, "editor") else None
        genes = getattr(getattr(t, "doc", None), "genes", {}) or {}
        return ts.gene_label(genes[unit]) if unit in genes else unit

    def _plain_block(self, x, indent: str = "") -> str:
        """One gene's change in plain words: "Modified BLGH_06968-mRNA-1 ·
        scaffold_7:1,715,804-1,719,117" and a short line for each difference."""
        if x.old is None and x.new is None:           # a manager's word, two versions
            return f"{indent}{self._gene_name(x.unit)}: " + "; ".join(x.details)
        kind = {"added": "Added", "removed": "Deleted"}.get(x.kind, "Modified")
        head = f"{indent}{kind} {self._gene_name(x.unit)}" + \
            (f" ({x.where()})" if x.where() else "")
        lines = [] if x.kind == "removed" else x.plain()
        return "\n".join([head] + [f"{indent}  {ln}" for ln in lines])

    def _restore_pending(self, c: "PendingChange") -> None:
        """One gene back to your last save point (your copy only)."""
        if not self.team.ask_yes(
                "Restore this gene",
                f"Put {c.name} back as it was at your last save point?\n\nOnly this gene "
                "changes, on your copy. Your other changes stay. You can undo it "
                "(Edit > Undo)."):
            return
        if self.team.restore_pending(c):
            self._restored()

    def _restored(self) -> None:
        """After a restore the window stays open (qian 2026-11-26): the same window,
        its list built again in place, the new restore row on top."""
        t = self.team.editor.track() if hasattr(self.team, "editor") else None
        if t is not None:
            try:
                self.team.editor.save_track(t)
            except Exception:             # noqa: BLE001 - the list shows anyway
                pass
        pending = None
        if self._with_pending:
            pending = pending_changes(t, self.repo) if t is not None else []
        old = self._page
        self.setUpdatesEnabled(False)
        try:
            if old is not None:
                old.hide()
                self._outer.removeWidget(old)
                old.deleteLater()
            self._build(self.team, self.repo, self.gene, self._ref, pending)
        finally:
            self.setUpdatesEnabled(True)

    def _detail(self, commit: str | None) -> dict | None:
        """What the Sync that shared ``commit`` changed (counted once, then kept)."""
        if commit not in self._share_details:
            sh = self.shares.get(commit)
            try:
                got = self.team.share_detail(self.repo, sh, self.shares) if sh else None
            except Exception:             # noqa: BLE001 - the history shows anyway
                got = None
            self._share_details[commit] = got
        return self._share_details[commit]

    def _share_of(self, commit: str | None) -> dict | None:
        """A member's share at ``commit`` with its kinds (from the save points when
        the Sync did not record them; qian 2026-11-26)."""
        sh = self.shares.get(commit)
        if sh is None or any(k in sh for k in ("added", "changed", "deleted")):
            return sh
        got = self._detail(commit)
        if got:
            sh = dict(sh, **{k: got[k] for k in ("added", "changed", "deleted")})
            sh["genes"] = max(int(sh.get("genes") or 0),
                              got["added"] + got["changed"] + got["deleted"])
        return sh

    def _share_lines(self, commit: str | None) -> str:
        """The genes a Sync shared, for the details box."""
        if self.shares.get(commit) is None:
            return ""
        got = self._detail(commit)
        if got is None:
            return ("\n\nThe genes this Sync shared show here after your next Sync "
                    "(this copy does not have them yet).")
        steps = []
        for cm in got.get("commits") or []:
            changes = [] if cm.parent2 or not cm.parent else \
                self.repo.diff(cm.parent, cm.id)
            steps.append(f"{_when(cm.time)}; {_commit_words(cm)}"
                         + "".join("\n" + self._plain_block(x, "    ")
                                   for x in changes))
        return ("\n\nEvery step in this Sync, oldest first:\n"
                + "\n\n".join(steps)) if steps else ""

    def current(self):
        r = self.table.currentRow()
        return self.rows[r] if 0 <= r < len(self.rows) else None

    def _light_target(self) -> None:
        """A restore row picked: the row it went back to is tinted (qian 2026-11-26)."""
        if self._lit is not None:
            r, old = self._lit
            for col, brush in old:
                it = self.table.item(r, col)
                if it is not None:
                    it.setForeground(brush)
            self._lit = None
        row = self.table.currentRow()
        to = next((e for s_, e in getattr(self, "_jumps", []) if s_ == row), None)
        if to is None:
            return
        old = []
        for col in range(self.table.columnCount()):   # the table's style keeps
            it = self.table.item(to, col)               # backgrounds: colour the text
            if it is not None:
                old.append((col, it.foreground()))
                it.setForeground(QColor(_JUMP_COLOUR))
        self._lit = (to, old)

    def _show(self) -> None:
        c = self.current()
        if c is None:
            return
        self._light_target()
        if isinstance(c, PendingChange):
            self.restore.setEnabled(self._own)
            # the hint lives on the button, not in the details (qian 2026-11-26)
            self.restore.setToolTip("Puts only this gene back as it was at your last "
                                    "save point. Your other changes stay.")
            self.export.setEnabled(False)
            self._show_pending(c)
            return
        self.export.setEnabled(True)
        shared = self.is_synced(c)
        # a curator's click on a synced row explains the rule instead of a dead
        # button (qian 2026-11-26)
        self.restore.setEnabled(self._own)
        self.restore.setToolTip(
            "" if not self._team_mode else
            "Synced: brings the whole team back to this point" if shared and self.boss else
            "Synced: only a manager can bring the whole team back to it" if shared else
            "Not synced yet: brings your copy only back to this save point. The later "
            "changes can be brought back from History.")
        if isinstance(c, dict):
            self.details.setPlainText(
                f"Team restore point: {self.team.point_label(c)}\n"
                f"{c.get('by', '')}" + (f" on {c['host']}" if c.get("host") else "")
                + f", {_when(c.get('at', ''), full=True)}"
                + f", save point {str(c.get('commit', ''))[:8]}\n\n"
                "The whole team as it was then: every gene, the managers' confirmations, "
                "the members, roles and blocks. "
                + ("Restoring it brings every member back to this point at their next "
                   "Sync." if self.boss else
                   "Only a manager restores the team; you can export it as GFF3.")
                + self._share_lines(c.get("commit")))
            return
        if c.id in self.shares and self._detail(c.id):
            # a Sync row: what it shared, then every step it carried (qian 2026-11-26)
            self.details.setPlainText(
                f"{self.table.item(self.table.currentRow(), 2).text()}\n"
                f"{self.shares[c.id].get('name', c.author)}, "
                f"{_when(c.time, full=True)}, save point {c.short}, synced"
                + self._share_lines(c.id))
            return
        changes = self.repo.diff(c.parent, c.id) if c.parent else []
        if self.gene:
            changes = [x for x in changes if x.unit == self.gene]
        head = (f"{_commit_words(c)}\n{c.author}, {_when(c.time, full=True)}, "
                f"save point {c.short}"
                + ((", synced" if shared else ", not synced yet") if self._team_mode
                   else "") + "\n\n")
        if (c.message or "").startswith("Restore ") and c.parent:
            # how to take a restore back (qian 2026-11-26)
            to = next((e for s_, e in getattr(self, "_jumps", [])
                       if s_ == self.table.currentRow()), None)
            if to is not None:
                head += (f"Went back to: {_row_when(self.rows[to])}, save point "
                         f"{_row_key(self.rows[to])[:8]} (in orange; the dashed line "
                         "shows the jump, the grey rows between are what it took back).\n")
            try:
                before = self.repo.get_commit(c.parent)
                head += (f"Before this restore: save point {before.short} "
                         f"({_when(before.time, full=True)}). To bring back what this "
                         "restore took away, pick that row and Restore.\n\n")
            except Exception:             # noqa: BLE001
                pass
        body = "\n\n".join(self._plain_block(x) for x in changes)
        self.details.setPlainText(head + (body or "First version." if not c.parent else
                                          body or "-")
                                  + self._share_lines(c.id))

    def _export(self) -> None:
        c = self.current()
        if isinstance(c, PendingChange):
            return
        if isinstance(c, dict):
            self.team.export_point(c)
        elif c is not None:
            self.team.export_version(c.id, f"{c.author}, {c.time[:16].replace('T', ' ')}")

    def is_synced(self, c) -> bool:
        """Shared with the team already (a team restore point, or a save point the
        last Sync carried)."""
        return isinstance(c, dict) or (c is not None and c.id in self.synced)

    def _restore_any(self) -> None:
        c = self.current()
        if isinstance(c, PendingChange):
            self._restore_pending(c)
        elif c is not None and self.is_synced(c) and not self.boss:
            self.team._say(
                "This point is synced, so it is the whole team's work. Going back to it "
                "would change every member's genes, so only a manager can restore it, "
                "for the whole team.\n\nTo undo your change to one gene, edit the gene "
                "back (or ask a manager). Export as GFF3… saves this point as a file.")
        elif c is not None and self.is_synced(c):
            self._restore_team()
        else:
            self._restore()

    def _restore(self) -> None:
        """Your copy only: a save point made since your last Sync."""
        c = self.current()
        if c is None or isinstance(c, dict) or self.is_synced(c):
            return
        # the changes made after that point go away from your copy: say which, and
        # how to get them back (qian 2026-11-26: Restore is not Undo)
        later = self._later_genes(c)
        when = _when(c.time, full=True)
        if later:
            shown = ", ".join(later[:8]) + (f" and {len(later) - 8} more" if len(later) > 8
                                            else "")
            what = (f"\n\nEverything changed after that point is taken back: "
                    f"{len(later)} gene" + ("s" if len(later) != 1 else "") + f" ({shown}).")
        else:
            what = "\n\nNothing was changed after that point."
        back = ("\n\nTo bring the changes back later: your copy as it is now is kept as "
                "a save point first. Open History, pick the row just below the restore, "
                "and Restore again.")
        if self.gene:
            text = f"Restore {self.gene} to the save point of {when} ({c.author})?" + \
                what + back
        else:
            text = f"Restore your copy to the save point of {when}?" + what + \
                "\nOnly your copy changes; the team is not affected." + back
        if not self.team.ask_yes("Restore my copy", text):
            return
        if self.team.restore(c.id, [self.gene] if self.gene else None):
            self._restored()

    def _later_genes(self, c) -> list[str]:
        """The genes changed since save point ``c`` (your copy as it is now, edits not
        saved as a point yet included), as the track names them."""
        try:
            changes = self.repo.diff(c.id, None)
        except Exception:                 # noqa: BLE001 - the question shows anyway
            return []
        units = [x.unit for x in changes if not x.unit.startswith("#")
                 and (not self.gene or x.unit == self.gene)]
        t = self.team.editor.track() if hasattr(self.team, "editor") else None
        genes = getattr(getattr(t, "doc", None), "genes", {}) or {}
        return [ts.gene_label(genes[u]) if u in genes else u for u in units]

    def _restore_team(self) -> None:
        """The whole team back to a synced point: a manager only, after a serious
        mistake, with a strong warning first (qian 2026-11-25)."""
        from editbrowser.widgets import team_panel as tp

        c = self.current()
        if c is None or not self.boss or not self.is_synced(c):
            return
        p = c if isinstance(c, dict) else self.point_of.get(c.id) or {
            "commit": c.id, "kind": "sync", "by": c.author, "at": c.time}
        when = _when(p.get("at", ""), full=True)
        blocks = ""
        try:
            fp = self.team.team_files_point(self.repo, p)
        except Exception:                 # noqa: BLE001 - the warning shows anyway
            fp = None
        if fp is None:
            blocks = ("\n\nNo restore point before this one kept the members and "
                      "blocks, so they stay as they are now.")
        elif fp is not p:
            blocks = ("\n\nThis point kept no copy of the members and blocks, so they "
                      "go back to the nearest restore point before it: "
                      f"{self.team.point_label(fp)}, {_when(fp.get('at', ''), full=True)}.")
        if not tp.danger(
                self, "Restore the whole team",
                "This changes the work of every member",
                f"This point is synced, so it belongs to the whole team. Every member goes "
                f"back to the team as it was on {when}: all genes, approvals, "
                "confirmations, members and blocks. Everything anyone did after that "
                f"point is undone for the whole team at their next Sync.{blocks}"
                "\n\nUse this only "
                "after a serious mistake, when the whole team has to start again from "
                "one point. Tell the team before you do it. A restore point is made "
                "first, so it can be taken back.",
                "I understand that every member goes back to this point",
                "Restore the whole team"):
            return
        if self.team.restore_point(p):
            self._restored()


def _share_size(sh: dict) -> str:
    """"3 genes (2 modifications, 1 deletion)", "1 gene (1 addition) and 2 manager
    decisions" (the kinds only for Syncs that recorded them; qian 2026-11-26)."""
    g, w = int(sh.get("genes") or 0), int(sh.get("words") or 0)
    parts = []
    if g:
        kinds = [f"{k} {word}{'' if k == 1 else 's'}" for k, word in (
            (int(sh.get("added") or 0), "addition"),
            (int(sh.get("changed") or 0), "modification"),
            (int(sh.get("deleted") or 0), "deletion")) if k]
        parts.append(f"{g} gene{'' if g == 1 else 's'}"
                     + (f" ({', '.join(kinds)})" if kinds else ""))
    if w:
        parts.append(f"{w} manager decision{'' if w == 1 else 's'}")
    return " and ".join(parts) or "changes"


def _entry_time(x) -> float:
    """A save point or a team restore point, for sorting by time."""
    import datetime as _dt

    iso = x.get("at", "") if isinstance(x, dict) else x.time
    try:
        when = _dt.datetime.fromisoformat(str(iso).replace("Z", "+00:00"))
    except (TypeError, ValueError):
        return 0.0
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    return when.timestamp()


def _commit_words(cm) -> str:
    """A save point's line: a Sync that merged a teammate's work says so ("Sync:
    brought in Anna's changes") instead of "Merge curator/Anna"."""
    msg = cm.message or ""
    if cm.parent2 and msg.startswith("Merge "):
        branch = msg[len("Merge "):].split(" (")[0]
        rest = msg[len("Merge ") + len(branch):].strip()
        who = branch.split("/")[-1] or "another member"
        return f"Sync: brought in {who}'s changes" + (f" {rest}" if rest else "")
    if cm.parent2:
        return f"Sync: {msg}" if msg else "Sync"
    return msg


def _who(branch: str) -> str:
    """curator/Alice -> Alice; other branches keep their name."""
    return branch[len(BRANCH_PREFIX):] if branch.startswith(BRANCH_PREFIX) else branch


def _when(iso: str, full: bool = False) -> str:
    """A save point's time in local time: "Today 19:35", "Yesterday 14:17",
    "21 Nov 14:17" (with the year when it is another year); full = "23 Nov 2026 19:35"."""
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(iso)
    except (TypeError, ValueError):
        return str(iso or "").replace("T", " ")[:16]
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    when = when.astimezone()
    hm = when.strftime("%H:%M")
    day = f"{when.day} {when.strftime('%b')}"
    if full:
        return f"{day} {when.year} {hm}"
    days = (_dt.datetime.now().astimezone().date() - when.date()).days
    if days == 0:
        return f"Today {hm}"
    if days == 1:
        return f"Yesterday {hm}"
    if when.year != _dt.datetime.now().year:
        return f"{day} {when.year} {hm}"
    return f"{day} {hm}"


def _ago(iso: str) -> str:
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(iso)
    except (TypeError, ValueError):
        return ""
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    s = (_dt.datetime.now(_dt.timezone.utc) - when).total_seconds()
    if s < 90:
        return "just now"
    if s < 3600:
        return f"{int(s // 60)} min ago"
    if s < 86400:
        return f"{int(s // 3600)} h ago"
    if s < 86400 * 2:
        return "yesterday"
    return when.astimezone().strftime("%d %b")


# the team's photos (photos/<name>.png in the team folder), set by the Team panel
_PHOTOS: dict[str, Path] = {}
_PHOTO_CACHE: dict[tuple, QPixmap] = {}


def set_photos(photos: dict[str, Path]) -> None:
    _PHOTOS.clear()
    _PHOTOS.update(photos)


def _round_photo(path: Path, size: int, ratio: float) -> QPixmap | None:
    try:
        key = (str(path), path.stat().st_mtime_ns, size, ratio)
    except OSError:
        return None
    got = _PHOTO_CACHE.get(key)
    if got is not None:
        return got
    img = QImage(str(path))
    if img.isNull():
        return None
    px = round(size * ratio)
    img = img.scaled(px, px, Qt.AspectRatioMode.KeepAspectRatioByExpanding,
                     Qt.TransformationMode.SmoothTransformation)
    out = QPixmap(px, px)
    out.fill(Qt.GlobalColor.transparent)
    p = QPainter(out)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    clip = QPainterPath()
    clip.addEllipse(0, 0, px, px)
    p.setClipPath(clip)
    p.drawImage((px - img.width()) // 2, (px - img.height()) // 2, img)
    p.end()
    out.setDevicePixelRatio(ratio)
    _PHOTO_CACHE[key] = out
    return out


def avatar_pixmap(name: str, size: int, color: str, ratio: float = 2.0) -> QPixmap:
    """A person's round mark as a picture: their photo, else their first letter on
    their colour (drawn on tracks, where no widget can go)."""
    photo = _PHOTOS.get(tf.file_name(name).lower())
    if photo is not None:
        pm = _round_photo(photo, size, ratio)
        if pm is not None:
            return pm
    px = round(size * ratio)
    out = QPixmap(px, px)
    out.fill(Qt.GlobalColor.transparent)
    p = QPainter(out)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(color))
    p.drawEllipse(0, 0, px, px)
    f = QFont()
    f.setPixelSize(round(px * 0.62))
    f.setWeight(QFont.Weight.DemiBold)
    p.setFont(f)
    p.setPen(QColor("white"))
    p.drawText(out.rect(), Qt.AlignmentFlag.AlignCenter, (name[:1] or "?").upper())
    p.end()
    out.setDevicePixelRatio(ratio)
    return out


def _avatar(name: str, parent, size: int = 22, color: str | None = None) -> QLabel:
    from editbrowser.widgets.genome_navigator import BOOKMARK_COLORS

    photo = _PHOTOS.get(tf.file_name(name).lower())
    if photo is not None:
        ratio = parent.devicePixelRatioF() if parent is not None else 1.0
        pm = _round_photo(photo, size, max(ratio, 2.0))
        if pm is not None:
            a = QLabel(parent)
            a.setFixedSize(size, size)
            a.setPixmap(pm)
            return a
    color = color or BOOKMARK_COLORS[sum(map(ord, name)) % len(BOOKMARK_COLORS)]
    a = QLabel((name[:1] or "?").upper(), parent)
    a.setFixedSize(size, size)
    a.setAlignment(Qt.AlignmentFlag.AlignCenter)
    f = rs.small_font(parent, 1.0)
    f.setWeight(QFont.Weight.DemiBold)
    a.setFont(f)
    a.setStyleSheet(f"background: {color}; color: white; border-radius: {size // 2}px;")
    return a


class _MateRow(QFrame):
    """One teammate: who, how much new work they have for you, when they last saved."""

    def __init__(self, name: str, detail: str, new: int, parent=None) -> None:
        super().__init__(parent)
        self.setObjectName("mateRow")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 4)
        lay.setSpacing(8)
        lay.addWidget(_avatar(name, self, 20))
        col = QVBoxLayout()
        col.setSpacing(0)
        who = QLabel(name, self)
        f = QFont(self.font())
        f.setWeight(QFont.Weight.DemiBold)
        who.setFont(f)
        col.addWidget(who)
        col.addWidget(rs.note(detail, self, wrap=False))
        lay.addLayout(col, 1)
        if new:
            badge = QLabel(f"{new} new", self)
            badge.setFont(rs.small_font(self, 2.5))
            badge.setStyleSheet(f"color: white; background: {rs.ACCENT}; border-radius: 8px;"
                                " padding: 1px 7px;")
            lay.addWidget(badge, 0, Qt.AlignmentFlag.AlignVCenter)
        self.setStyleSheet("QFrame#mateRow { border-radius: 6px; }"
                           "QFrame#mateRow:hover { background: palette(alternate-base); }")
        self.on_click = None

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if self.on_click is not None:
            self.on_click(event.globalPosition().toPoint())


class TeamMenu(TeamMore):
    """The Team commands, for the editing track of a ``GeneEditor``."""

    COMMANDS = (("setup", "Start a team project…", "setup"),
                ("join", "Join a team…", "join"),
                ("make_team", "Make it a team…", "make_team"),
                ("photo", "My photo…", "my_photo"),
                ("add_name", "Add a member…", "add_name"),
                ("sync", "Sync with team", "sync"),
                ("preview", "Preview Sync…", "preview_sync"),
                ("undo_sync", "Undo last Sync", "undo_last_sync"),
                ("name_version", "Name this version…", "name_version"),
                ("versions", "Restore points…", "restore_points_dialog"),
                ("commit", "Make a save point…", "commit"),
                ("push", "Share my work only", "push"),
                ("get", "Get one teammate's work…", "get_work"),
                ("resolve", "Two versions…", "resolve"),
                ("changes", "What did I change?", "changes"),
                ("history", "History…", "history"),
                ("report", "Curation report…", "curation_report"),
                ("gene", "History of this gene…", "gene_history"),
                ("member", "Switch member…", "switch_member"),
                ("branch", "Switch branch…", "switch_branch"),
                ("export", "Export curated annotation…", "export_current"),
                ("stats", "Contributions…", "contributions"),
                ("review", "Manager confirm…", "approval_dialog"),
                ("confirm_gene", "Confirm this gene", "confirm_gene"),
                ("return_gene", "Return this gene to its curator…", "return_gene"),
                ("take", "Take next block", "take_block"),
                ("take_here", "Take the block in view", "take_block_here"),
                ("done_block", "Finished / not finished: my block in view", "finish_block"),
                ("give_back", "Give back my block in view", "give_back_block"),
                ("block_size", "Block size…", "set_block_size"),
                ("names", "Manage members…", "curator_names"),
                ("progress", "Progress…", "progress_dialog"),
                ("comment", "New comment…", "new_comment"),
                ("next_mine", "Next unchecked gene in my region", "next_unchecked_gene"),
                ("settings", "Team settings…", "settings_window"),
                ("merging", "Merging and evidence…", "team_settings"),
                ("bring", "Bring in my earlier work…", "bring_own_dialog"),
                ("relink", "Change shared database…", "relink"))

    def __init__(self, editor) -> None:
        self.editor = editor
        self.last_result = ""          # one line under Sync: what the last step did
        self._overview_key = None
        self._overview = None
        self.more_init()
        # the track adds the curator's name to a model's label (qian 2026-11-26)
        canvas = getattr(editor, "canvas", None)
        if canvas is not None:
            canvas.curator_labels = self.curator_labels

    @property
    def owner(self):
        return self.editor.owner

    # helpers ------------------------------------------------------------------

    def _say(self, text: str, warn: bool = False) -> None:
        (QMessageBox.warning if warn else QMessageBox.information)(self.owner, "Team", text)

    def _track(self):
        t = self.editor.track()
        if t is None:
            self._say("Open an annotation for editing first (right-click a GFF3 track: "
                      "Edit gene models).")
        return t

    def repo(self, t=None) -> Repository | None:
        t = t or self.editor.track()
        if t is None:
            return None
        got = t.__dict__.get("_vcs", ...)
        if got is ... or (got is not None and not got.path.is_file()):
            try:
                got = Repository.find(t.path)
            except VCSError:
                got = None
            t._vcs = got
            if got is not None and got.user:
                t.doc.curator = got.user
                t.doc.id_tag = clean_name(got.user)   # new genes: IDs of their own
            if got is not None and got.remote:
                QTimer.singleShot(0, self._safe(lambda: self.live_start()))
                QTimer.singleShot(0, self._safe(lambda: self.show_old_conflicts(t)))
        if got is not None and got.remote and getattr(t.doc, "after_edit", 0) is None:
            # a note at the change of a gene in someone else's block (qian 2026-11-26)
            t.doc.after_edit = functools.partial(self._after_edit, t)
        return got

    def show_old_conflicts(self, t) -> list[str]:
        """Older Sync conflicts (the other version hidden) drawn as two transcripts
        too (qian 2026-11-26)."""
        repo = t.__dict__.get("_vcs")
        if repo is None or not repo.remote or repo.merging():
            return []
        if not any(not x.both for x in repo.two_versions()):
            return []
        self.editor.save_track(t)
        try:
            done = repo.show_old_twos(repo.user)
        except (VCSError, OSError):
            return []
        if done:
            self._reload(t)
        return done

    @staticmethod
    def folder(repo: Repository | None) -> tf.TeamFolder | None:
        """The team's records (rows in your own copy, Sync carries them; None: no
        shared copy)."""
        if repo is None or not repo.remote:
            return None
        return tf.TeamFolder(repo.remote, local=repo.path)

    def is_manager(self, repo: Repository | None) -> bool:
        folder = self.folder(repo)
        if folder is None:
            return True
        try:
            return folder.is_manager(repo.user)
        except OSError:
            return False

    def _seen(self, repo: Repository) -> str:
        """Note in the shared database that this name works from this computer; a line
        for the result when the same name is (newly) in use on another computer."""
        folder = self.folder(repo)
        if folder is None or not folder.exists() or not repo.user:
            return ""
        cid, host = this_computer()
        try:
            others = folder.seen(repo.user, cid, host, share=True, login=login_name(),
                                 local=str(Path(repo.path).parent))
        except OSError:
            return ""
        key = f"team/known_computers/{repo.path}"
        known = set(str(QSettings().value(key, "") or "").split(","))
        new = [o for o in others if o["id"] not in known]
        QSettings().setValue(key, ",".join(sorted(known | {o["id"] for o in others})))
        if not new:
            return ""
        return (f" {repo.user} also works from "
                + ", ".join(f"{works_from(o, '')} (since {_day(o.get('first', ''))})"
                            for o in new)
                + ". If that is not you, tell a manager.")

    # what happened to a gene (the hover card of the editing track) ------------------

    def gene_note(self, t, g) -> tuple[str, list[str]]:
        """One line on a gene's curation, and what was changed: "Original, not
        changed", "Original, approved by Alice, 12 Nov", "Changed by Alice, 12 Nov"
        (+ the changes), "New gene by Bob". Compared with the version the team
        started from; outside a team, with the file as it was opened."""
        from editbrowser.backends import gene_models as gm

        cache = t.__dict__.setdefault("_gene_notes", {})
        got = cache.get(g.id)
        if got is not None and got[0] is g:
            return got[1]
        who = gm.unescape(g.attrs.get("last_curator", ""))
        when = _day(gm.unescape(g.attrs.get("last_edited", "")))
        by = (f" by {who}" if who else "") + (f", {when}" if who and when else "")
        repo = self.repo(t)
        note: tuple[str, list[str]]
        if repo is None:
            edits = t.doc.gene_history(g.id)
            note = ((f"Changed here ({len(edits)} edit{'' if len(edits) == 1 else 's'})"
                     if edits else "Not changed"), [])
        else:
            start = t.__dict__.get("_start_state")
            if start is None:
                row = repo.db.execute("SELECT id FROM commits WHERE parent IS NULL "
                                      "ORDER BY time, id LIMIT 1").fetchone()
                start = t._start_state = dict(repo.state(row[0])) if row else {}
            h = start.get(g.id)
            now = "\n".join(g.raw if g.raw is not None else gm.gene_lines(g)) + "\n"
            if h is None:
                note = ("New gene" + by, [])
            else:
                before = repo.blob(h)
                if vser.semantic(before) == vser.semantic(now):
                    note = ("Original, not changed", [])
                else:
                    details = vdiff.describe(before, now)
                    kinds = {change_kind(d) for d in details}
                    if kinds <= {"status"}:
                        tags = {x.tag for x in g.transcripts if x.tag}
                        word = ("approved" if tags and tags <= set(DONE_TAGS)
                                else "marked " + ", ".join(sorted(tags)) if tags
                                else "status removed")
                        note = (f"Original, {word}" + by, [])
                    else:
                        note = ("Changed" + by,
                                [d for d in details if change_kind(d) != "status"])
        cache[g.id] = (g, note)
        if len(cache) > 4000:
            cache.clear()
        return note

    def hover_rows(self, t, item) -> list[tuple[str, str]] | None:
        """The hover card of a gene or transcript on the editing track."""
        info = getattr(item, "info", None) or {}
        if "_history" in info:
            return self.history_rows(t, item)
        gid = info.get("_gid")
        tid = info.get("_tid")
        doc = t.doc
        if tid and tid in doc.tx_gene:
            g, tr = doc.find(tid)
        elif gid and gid in doc.genes:
            g, tr = doc.genes[gid], None
        else:
            return None
        rows = [("Gene", g.name if g.name else g.id)]
        if tr is not None:
            rows.append(("Transcript", tr.name or tr.id))
            if tr.tag:
                rows.append(("Status", tr.tag))
        line, details = self.gene_note(t, g)
        rows.append(("Curation", line))
        repo = self.repo(t)
        x = next((x for x in self.two_versions(repo) if x.unit == g.id), None) \
            if repo is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is not None:
            k = blocks.of(g.id, (g.seqid, g.start + 1, g.end, g.strand))
            held = self.claims(repo).get(k)
            if k:
                rows.append(("Block", f"{k} ({held['name']})" if held else f"{k} ({BLOCK_FREE})"))
        rv = self.approval(t, repo)["reviews"].get(g.id) if repo is not None else None
        if rv is not None:
            rows.append(("Approval",
                         (f"{rv.state.capitalize()} by {rv.by}, {_day(rv.at)}"
                          + (f": {rv.note}" if rv.note else "")) if rv.current else
                         f"Changed since {rv.by} {rv.state} it: waits for a manager again"))
        note = g.attrs.get(NOTE_KEY, "")
        if note:
            from editbrowser.backends import gene_models as gm
            rows.append(("Note", gm.unescape(note)))
        if x is not None:
            rows.append(("Two versions", f"{x.shown_by}'s is shown, {x.kept_by}'s is "
                                         "kept: settle in Team"))
        if repo is not None and repo.remote:
            word = self.gene_word(t, g, tr)
            if word is not None:
                rows.append(("Approval" if rv is None else "", word[0]))
            if tr is not None and tr.attrs.get(tl.APPROVED_BY):
                used = tl.unescape(tr.attrs.get(tl.APPROVED_WITH, ""))
                first = tl.unescape(tr.attrs[tl.APPROVED_BY])
                if tr.tag in tl.DONE_TAGS:
                    rows.append(("", f"Approved by {first}"
                                     + (f" with {used.replace(',', ', ')}" if used else "")))
                else:
                    rows.append(("", f"First approved by {first}"))
            rows += self.comment_rows(t, g.id)
        for k, d in enumerate(details[:4]):
            rows.append(("What" if k == 0 else "", d))
        if len(details) > 4:
            rows.append(("", f"and {len(details) - 4} more"))
        return rows

    def curator_names(self) -> None:
        """Team menu > Curator names: the list of names, roles and computers."""
        t, repo = self._ready()
        if repo is None:
            return
        folder = self.folder(repo)
        if folder is None or not folder.reachable():
            return self._say("The shared copy cannot be reached right now, and the "
                             "list of names lives beside it.", True)
        if not folder.exists():
            # a team from before there were names lists: its curators, no manager yet
            for n in repo.branches() + [b[len(SHARED):] for b in repo.branches(shared=True)]:
                if n.startswith(BRANCH_PREFIX):
                    try:
                        folder.add_member(_who(n), tf.CURATOR)
                    except ValueError:
                        pass
            if repo.user and not folder.role(repo.user):
                folder.add_member(repo.user, tf.CURATOR)
        MembersDialog(self, folder, repo.user).exec()

    def _busy(self, work):
        """Run a step with a busy cursor; a refusal is shown, not raised."""
        from editbrowser.ui.busy_cursor import busy_cursor
        QGuiApplication.setOverrideCursor(busy_cursor())
        try:
            return work(), None
        except (VCSError, OSError) as exc:
            return None, str(exc)
        finally:
            QGuiApplication.restoreOverrideCursor()

    def _ready(self):
        """The track and its repository, with the edits on disk; (None, None) if not."""
        t = self._track()
        if t is None:
            return None, None
        repo = self.repo(t)
        if repo is None:
            self._say("This annotation is not in a team project yet: Team > Start a team "
                      "project (or Join a team).")
            return None, None
        self.editor.save_track(t)
        return t, repo

    def _commit_pending(self, t, repo) -> None:
        """Edits not committed yet become a commit before a step that needs it."""
        if not repo.merging():
            repo.commit(f"Curation by {repo.user}")
            self._mark_clean(t)

    def _reload(self, t) -> None:
        """The file changed under the track (another branch, a merge): read it again."""
        t.reload()
        self._mark_clean(t)
        self._overview_key = None
        self.editor.canvas.gene_track_changed(t)
        self.editor.refresh()

    def _ask_name(self, taken: set[str] | None = None) -> str:
        """Your name for the history and your branch. ``taken``: names (as branch
        names, lower case) already used in the team. One of those is yours only when
        you say so (the same curator on a second computer, who carries on with their
        own branch); otherwise it is refused, since it names someone else's branch."""
        taken = taken or set()
        last = str(QSettings().value(_NAME_KEY, "") or "")
        if clean_name(last).lower() in taken:
            last = ""
        note = ""
        while True:
            name = ask_name_window(
                self.owner, title="Your name in the team",
                subtitle="", last=last, note=note)
            if not name:
                return ""
            if clean_name(name).lower() not in taken or self._is_me(name):
                QSettings().setValue(_NAME_KEY, name)
                return name
            self._say(f"Someone in this team already uses the name \"{name}\". Each "
                      "curator needs a name of their own (it names their branch).", True)
            note, last = ("That name is taken in this team: choose one no one uses yet "
                          "(it names your branch)."), ""

    def _is_me(self, name: str, computers: list[dict] | None = None) -> bool:
        box = QMessageBox(self.owner)
        box.setWindowTitle("Team")
        box.setIcon(QMessageBox.Icon.Question)
        box.setText(f"\"{name}\" is already in this team.")
        used = "".join(f"{name} works from {works_from(c, '')}, last on "
                       f"{_day(c.get('last', ''))}.\n" for c in computers or [])
        box.setInformativeText(
            used + ("\n" if used else "") +
            "Is that you, on another computer? Then this copy carries on with your own "
            "branch and everything you shared from the other computer. Sync on each "
            "computer before you switch, so neither misses the other's work.\n\n"
            "If it is someone else, choose a different name.")
        me = box.addButton("Yes, that's me", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("No, another name", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(me)
        box.exec()
        return box.clickedButton() is me

    def _pick_name(self, folder: tf.TeamFolder) -> str:
        """Join: your name from the manager's list (no typing, so no typos). A name
        already at work on another computer is yours only when you say so."""
        names = sorted(folder.members(), key=str.lower)
        if not names:
            return ""
        last = str(QSettings().value(_NAME_KEY, "") or "")
        cid, _host = this_computer()
        members = folder.members()
        roles = {n: members[n].get("role", tf.CURATOR) for n in names}
        where = {}
        for n in names:
            comps = folder.computers(n)
            where[n] = ("works from " + "; ".join(works_from(c, "") for c in comps)
                        if comps else "has not joined yet")
        while True:
            name = ask_name_window(
                self.owner, title="Join a team", subtitle="",
                names=names, last=last, roles=roles, where=where)
            if not name:
                return ""
            others = [c for c in folder.computers(name) if c["id"] != cid]
            if not others or self._is_me(name, others):
                QSettings().setValue(_NAME_KEY, name)
                return name

    @staticmethod
    def _team_names(shared: Path) -> set[str]:
        """The curator names already in a shared copy, lower case."""
        try:
            other = Repository.open(shared)
        except VCSError:
            return set()
        try:
            return {n[len(BRANCH_PREFIX):].lower() for n in other.branches()
                    if n.startswith(BRANCH_PREFIX)}
        finally:
            other.close()

    def _my_branch(self, repo: Repository) -> str:
        """Work on the curator's own branch, made from here when new."""
        branch = BRANCH_PREFIX + clean_name(repo.user)
        if repo.head != branch:
            if not repo.ref(branch):
                if repo.ref(SHARED + branch):
                    pass                                   # theirs-before: switch takes it
                else:
                    repo.create_branch(branch)
            repo.switch(branch)
        return branch

    def state(self) -> dict:
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        on = repo is not None
        n = len(repo.conflicts()) if on else 0
        if t is None:
            label = "Join a team, or open an annotation for editing to start one."
        elif not on:
            label = f"{t.path.name} is not in a team project yet."
        else:
            label = f"{repo.user or '?'}, branch {repo.head}" + (
                f", shared copy: {Path(repo.remote).name}" if repo.remote
                else ", not shared yet")
        enabled = {k: on for k, _t, _s in self.COMMANDS}
        enabled["setup"] = t is not None and not on
        enabled["join"] = True
        boss = on and bool(repo.remote) and self.is_manager(repo)
        enabled["confirm_gene"] = enabled["return_gene"] = \
            boss and bool(t.genes_sel or t.selected)
        enabled["block_size"] = boss
        enabled["make_team"] = on and not repo.remote
        enabled["photo"] = on and bool(repo.remote)
        enabled["add_name"] = boss
        enabled["preview"] = on and bool(repo.remote)
        enabled["undo_sync"] = on and bool(self.last_sync(repo))
        enabled["name_version"] = boss
        enabled["versions"] = on and bool(repo.remote)
        has_blocks = on and self.blocks(repo) is not None
        for key in ("take", "take_here", "done_block", "give_back"):
            enabled[key] = has_blocks
        two = self.two_versions(repo) if on else []
        enabled["resolve"] = bool(n) or bool(two)
        # History of this gene: also outside a team (the edits since opening)
        enabled["gene"] = t is not None and bool(t.genes_sel or t.selected)
        return {"label": label, "enabled": enabled, "conflicts": n,
                "two": two, "two_mine": [x for x in two if self.two_is_mine(repo, x)],
                "repo": repo if on else None}

    # two versions of a gene ---------------------------------------------------------

    def _prefer(self, repo: Repository):
        """Which of two versions is shown until its curators settle it."""
        return default_prefer(self.block_owner(repo))

    def block_owner(self, repo: Repository):
        """``unit -> name`` of the curator who holds the gene's block (None: no blocks)."""
        blocks = self.blocks(repo)
        if blocks is None:
            return None
        claims = self.claims(repo)

        def owner(unit: str) -> str:
            held = claims.get(blocks.of(unit))
            return held["name"] if held else ""
        return owner

    # history models: a gene's earlier versions on the track -------------------------------

    HISTORY_MAX = 8

    def gene_versions(self, t, gid: str) -> list[dict]:
        """A gene's earlier versions that differ from the one on the track, newest
        first: ``{"label", "who", "when", "text", "commit", "then", "now", "kept"}``
        (``then``: what was changed to make it; ``now``: how it differs from the
        gene as it is; ``kept``: the other of two versions, not settled yet)."""
        from editbrowser.backends import gene_models as gm

        repo = self.repo(t)
        if repo is None:
            return []
        g = t.doc.genes.get(gid)
        current = ("\n".join(g.raw if g.raw is not None else gm.gene_lines(g)) + "\n"
                   if g is not None else None)
        out, seen = [], {vser.semantic(current)}
        x = next((x for x in self.two_versions(repo) if x.unit == gid), None)
        if x is not None and x.kept and vser.semantic(x.kept) not in seen:
            seen.add(vser.semantic(x.kept))
            out.append({"label": f"{x.kept_by}'s version (kept)", "who": x.kept_by,
                        "when": x.since, "text": x.kept, "commit": None, "kept": True,
                        "then": vdiff.describe(x.base, x.kept) if x.base else [],
                        "now": vdiff.describe(x.kept, current) if current else []})
        hist = repo.history(gid)                  # newest first
        for i, (c, text) in enumerate(hist):
            if text is None:
                continue
            sem = vser.semantic(text)
            # the same version reached again (a merge, a restore) is shown once, at
            # the save point that first made it
            older = [(c2, t2) for c2, t2 in hist[i + 1:] if t2 is not None
                     and vser.semantic(t2) == sem]
            if sem in seen:
                continue
            seen.add(sem)
            first_c = older[-1][0] if older else c
            j = next(n for n, (c2, _t2) in enumerate(hist) if c2.id == first_c.id)
            before = next((t2 for _c2, t2 in hist[j + 1:] if t2 is not None), None)
            original = first_c.parent is None
            who = vser.author_of(text) or first_c.author
            out.append({"label": "Original" if original else f"{_day(first_c.time)}, {who}",
                        "who": "" if original else who, "when": first_c.time,
                        "text": text, "commit": first_c.id, "kept": False,
                        "then": [] if original or before is None
                        else vdiff.describe(before, text),
                        "now": vdiff.describe(text, current) if current else []})
        return out[:self.HISTORY_MAX]

    def toggle_history_models(self, t, gid: str) -> None:
        """Right-click a gene > Show history models: its earlier versions drawn under
        it in grey, each named by its date and curator."""
        from editbrowser.backends import genome_tracks as gt

        if gid in t.__dict__.get("history_models", {}):
            t.set_history_models(gid, None)
        else:
            self.editor.save_track(t)
            versions = self.gene_versions(t, gid)
            if not versions:
                return self._say("This gene has no earlier version: it is as it was "
                                 "when the team started.")
            items = []
            for k, v in enumerate(versions):
                st = vdiff.structure(v["text"])
                txs = list(st.transcripts.items()) if st is not None else []
                for tid, lines in txs:
                    head = lines[0]
                    exons = sorted((f.start - 1, f.end) for f in lines[1:]
                                   if f.type == "exon") or [(head.start - 1, head.end)]
                    cds = sorted((f.start - 1, f.end) for f in lines[1:] if f.type == "CDS")
                    name = v["label"] + (f" ({tid})" if len(txs) > 1 else "")
                    items.append(gt.TrackItem(
                        exons[0][0], exons[-1][1], head.strand, name, "history",
                        info={"ID": name, "Parent": gid, "_preview": f"history {k}",
                              "_history": k},
                        blocks=[(s, e, 0) for s, e in exons], thick=cds))
            t.__dict__.setdefault("_history_versions", {})[gid] = versions
            t.set_history_models(gid, items)
        self.editor.canvas.gene_track_changed(t)

    def history_rows(self, t, item) -> list[tuple[str, str]] | None:
        """The hover card of a history model."""
        gid = item.info.get("Parent")
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        k = item.info.get("_history")
        if not isinstance(k, int) or k >= len(versions):
            return None
        v = versions[k]
        rows = [("Earlier version", v["label"]),
                ("Gene", gid)]
        if v["kept"]:
            rows.append(("", "the other of two versions: settle in Team"))
        for i, d in enumerate(v["then"][:3]):
            rows.append(("Changed then" if i == 0 else "", d))
        for i, d in enumerate(v["now"][:4]):
            rows.append(("To get to now" if i == 0 else "", d))
        rows.append(("", "Right-click: Restore this version"))
        return rows

    def fill_history_menu(self, menu: QMenu, t, item) -> None:
        gid = item.info.get("Parent")
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        k = item.info.get("_history")
        if isinstance(k, int) and k < len(versions):
            v = versions[k]
            head = menu.addAction(f"{gid}: {v['label']}")
            head.setEnabled(False)
            menu.addAction("Restore this version",
                           lambda: self.restore_version(t, gid, k))
        menu.addAction("Hide history models", lambda: self.toggle_history_models(t, gid))

    def restore_version(self, t, gid: str, k: int) -> bool:
        """The gene becomes this earlier version again, as a new save point (so the
        version it replaces stays in the history too)."""
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        if k >= len(versions):
            return False
        v = versions[k]
        if v["kept"]:
            return self.settle_two(gid, "kept")
        return self.restore(v["commit"], [gid])

    # approval: the managers' word -------------------------------------------------------

    def approval(self, t, repo: Repository) -> dict:
        """Where every gene stands: ``waiting`` (checked by a curator, no manager's word
        on this version yet), ``returned`` (and ``returned_mine``), ``confirmed``; the
        managers' words (``reviews``) and each gene's curator."""
        from editbrowser.backends import gene_models as gm

        key = (str(repo.path), repo.head_commit(), id(t.doc), t.revision)
        if getattr(self, "_approval_key", None) == key:
            return self._approval
        try:
            reviews = repo.reviews()
        except VCSError:
            reviews = {}
        curator, waiting = {}, []
        for gid, g in t.doc.genes.items():
            who = gm.unescape(g.attrs.get("last_curator", ""))
            if who:
                curator[gid] = who
            rv = reviews.get(gid)
            if rv is not None and rv.current:
                continue
            if g.transcripts and all(x.tag in DONE_TAGS for x in g.transcripts):
                waiting.append(gid)
        returned = sorted(u for u, r in reviews.items()
                          if r.state == vser.RETURNED and r.current)
        confirmed = sorted(u for u, r in reviews.items()
                           if r.state == vser.CONFIRMED and r.current)
        me = clean_name(repo.user).lower()
        self._approval = {
            "reviews": reviews, "curator": curator, "waiting": waiting,
            "returned": returned, "confirmed": confirmed,
            "returned_mine": [u for u in returned
                              if clean_name(curator.get(u, "")).lower() == me]}
        self._approval_key = key
        return self._approval

    def curator_labels(self, t=None) -> dict[str, str]:
        """What the track adds after a gene's model names (qian 2026-11-26): the
        curator's name, unless that curator holds the gene's block (a gene in a free
        block or curated by someone else shows it); a gene in Two versions shows
        "Sync conflict: <shown>, <kept>". Empty outside a team."""
        try:
            t = t or self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is None or not repo.remote:
                return {}
            info = self.approval(t, repo)
            claims = self.claims(repo)
            two = self.two_versions(repo)
            key = (id(info), id(claims), id(two))
            if getattr(self, "_labels_key", None) == key:
                return self._labels
            blocks = self.blocks(repo)
            out: dict[str, str] = {}
            for gid, who in info["curator"].items():
                k = blocks.of(gid) if blocks is not None else 0
                held = (claims.get(k) or {}).get("name", "") if k else ""
                if held and clean_name(held).lower() == clean_name(who).lower():
                    continue                     # the block's own curator: no name
                out[gid] = clean_name(who)
            genes = t.doc.genes
            for x in two:
                g = genes.get(x.unit)
                marked = [(tr.id, conflict_name_of(tr)) for tr in (g.transcripts if g else [])
                          if conflict_name_of(tr)] if getattr(x, "both", False) else []
                if marked:
                    # each version's own transcript says whose it is (qian 2026-11-26)
                    for tid, who in marked:
                        out[tid] = f"Sync conflict: {clean_name(who)}'s version"
                    out.pop(x.unit, None)
                    continue
                names = [clean_name(n) for n in (x.shown_by, x.kept_by) if n]
                out[x.unit] = "Sync conflict: " + ", ".join(dict.fromkeys(names))
            self._labels, self._labels_key = out, key
            return out
        except Exception:                 # noqa: BLE001 - only the names are lost
            return {}

    def confirmed_count(self, t=None) -> int:
        t = t or self.editor.track()
        repo = self.repo(t) if t is not None else None
        return len(self.approval(t, repo)["confirmed"]) if repo is not None else 0

    def review_genes(self, units: list[str], state: str, note: str | None = None) -> bool:
        """A manager confirms genes, returns them with a note, or takes the word back."""
        t, repo = self._ready()
        if repo is None or not units:
            return False
        if not self.is_manager(repo):
            folder = self.folder(repo)
            self._say("Only a manager confirms or returns genes ("
                      + (", ".join(folder.managers()) if folder is not None else "") + ").")
            return False
        if state == vser.RETURNED and note is None:
            n = len(units)
            note, ok = QInputDialog.getText(
                self.owner, "Return to curator",
                f"What should be looked at again in {units[0] if n == 1 else f'these {n} genes'}?")
            note = note.strip() if ok else ""
            if not note:
                return False
        _c, err = self._busy(lambda: (self._commit_pending(t, repo),
                                      repo.review(units, state, repo.user, note or ""))[1])
        self._overview_key = None
        if err:
            self._say(err, True)
            return False
        n = len(units)
        word = {vser.CONFIRMED: "Confirmed", vser.RETURNED: "Returned"}.get(state, "Took back")
        if state == vser.RETURNED and note:
            # the manager's note is a comment thread: the curator answers in it
            cur = self.approval(t, repo)["curator"]
            for u in units[:50]:
                g = t.doc.genes.get(u)
                self.comment_on("gene", u, f"{g.seqid}:{g.start + 1:,}" if g else "",
                                to=cur.get(u, "Everyone"), text=f"Returned: {note}")
        if state:
            names = ", ".join(units[:3]) + (", …" if n > 3 else "")
            self.event(f"{word.lower()} {n} gene{'' if n == 1 else 's'} ({names})", units[0],
                       state, self._blocks_of(units))
        self._share_due = True
        self.last_result = (f"{word} {n:,} gene{'' if n == 1 else 's'}. Sync shares it "
                            "with the team.")
        self.editor.refresh()
        return True

    def _picked_genes(self, t) -> list[str]:
        got = list(t.genes_sel)
        for tid in t.selected:
            if tid in t.doc.tx_gene:
                gid = t.doc.find(tid)[0].id
                if gid not in got:
                    got.append(gid)
        return got

    def confirm_gene(self) -> None:
        t = self._track()
        if t is not None:
            self.review_genes(self._picked_genes(t), vser.CONFIRMED)

    def return_gene(self) -> None:
        t = self._track()
        if t is not None:
            self.review_genes(self._picked_genes(t), vser.RETURNED)

    def returned_dialog(self) -> None:
        """The genes a manager returned to you, with each note."""
        t, repo = self._ready()
        if repo is None:
            return
        ReturnedDialog(self, t, repo).exec()
        self._overview_key = None
        self.editor.refresh()

    def approval_dialog(self, curator: str = "") -> None:
        """Approval; ``curator``: only that curator's checked genes at first."""
        t, repo = self._ready()
        if repo is None:
            return
        ReviewDialog(self, t, repo, curator).exec()
        self._overview_key = None
        self.editor.refresh()

    # blocks: who works where ----------------------------------------------------------

    def blocks(self, repo: Repository | None) -> tf.Blocks | None:
        """The team's blocks (None: no shared copy, or the manager set no size)."""
        folder = self.folder(repo)
        if folder is None:
            return None
        try:
            size, layout = folder.block_setup()
        except OSError:
            old = getattr(self, "_blocks_key", None) or ("", 0, "")
            size, layout = old[1], getattr(self, "_blocks_layout", None)
        if not size:
            return None
        key = (str(repo.path), size, repr(layout))
        if getattr(self, "_blocks_key", None) != key:
            self._blocks = tf.Blocks(repo.start_places(), size, layout)
            self._blocks_key = key
            self._blocks_layout = layout
        return self._blocks

    def claims(self, repo: Repository | None, fresh: bool = False) -> dict[int, dict]:
        """Who holds which block: read from the shared folder (again when ``fresh``)."""
        folder = self.folder(repo)
        if folder is None:
            return {}
        key = str(repo.path)
        if fresh or getattr(self, "_claims_key", None) != key:
            try:
                self._claims = folder.claims()
                # a claim on a block that is gone (taken on a computer that had not
                # seen a new block size yet) holds nothing
                blocks = self.blocks(repo)
                if blocks is not None and blocks.layout:
                    self._claims = {k: c for k, c in self._claims.items()
                                    if blocks.get(k) is not None}
            except OSError:
                self._claims = getattr(self, "_claims", {}) if \
                    getattr(self, "_claims_key", None) == key else {}
            self._claims_key = key
        return self._claims

    def _is_my_name(self, repo: Repository, name: str) -> bool:
        return clean_name(name).lower() == clean_name(repo.user).lower()

    def my_blocks(self, repo: Repository) -> list[int]:
        return sorted(k for k, c in self.claims(repo).items()
                      if self._is_my_name(repo, c["name"]))

    def refresh_claims(self) -> None:
        """Look at everyone's blocks again (each minute, and after every step here). A
        block someone took a moment before you is theirs: you are told once."""
        t = self._track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            return
        claims = self.claims(repo, fresh=True)
        folder = self.folder(repo)
        lost = [(k, c["name"]) for k, c in claims.items()
                if any(self._is_my_name(repo, n) for n in c["also"])]
        for k, who in lost:
            try:
                folder.give_back(repo.user, k)
            except OSError:
                continue
            self.last_result = (f"{who} took block {k} a moment before you, so it is "
                                f"{who}'s. Your edits there are kept; choose another free "
                                "block.")
        if lost:
            claims = self.claims(repo, fresh=True)
        self.show_blocks(t, repo, blocks, claims)

    SHOW_BLOCKS_KEY = "team/show_blocks"

    def blocks_shown(self) -> bool:
        return str(QSettings().value(self.SHOW_BLOCKS_KEY, "true")).lower() != "false"

    def set_blocks_shown(self, on: bool) -> None:
        QSettings().setValue(self.SHOW_BLOCKS_KEY, "true" if on else "false")
        self._blocks_sig = None
        t = self._track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is not None:
            self.show_blocks(t, repo, blocks, self.claims(repo))

    def ensure_blocks(self, t) -> None:
        """Put the blocks band on the edited track when it has none yet (or drop it
        when Show blocks is off): checked once per track, then kept by Sync, Take,
        the Team page and the right-click menu."""
        key = (id(t), self.blocks_shown())
        if getattr(self, "_blocks_checked", None) == key:
            return
        self._blocks_checked = key
        repo = self.repo(t)
        if repo is None or not repo.remote:
            return
        blocks = self.blocks(repo)
        if blocks is not None:
            self.show_blocks(t, repo, blocks, self.claims(repo))

    def show_blocks(self, t, repo, blocks, claims) -> None:
        """The blocks on the edited track itself: a band under its genes, one bar per
        block in its curator's colour (grey: Not assigned) with their photo or letter
        at its right end. Right-click on the track shows or hides it."""
        canvas = self.editor.canvas
        on = self.blocks_shown()
        sig = (id(t), on, len(blocks), tuple(sorted(
            (k, c["name"], bool(c["done"])) for k, c in claims.items())))
        if getattr(self, "_blocks_sig", None) == sig and \
                bool(getattr(t, "overlay_spans", None)) == on:
            return
        self._blocks_sig = sig
        # the separate Blocks track of before (and its file) give way to the band
        old = [i for i, x in enumerate(canvas.tracks) if getattr(x, "team_blocks", False)
               or str(x.path).endswith(".blocks.gff3")]
        if old:
            canvas.remove_tracks(old)
        Path(t.path.with_name(t.path.name.removesuffix(".gff3") + ".blocks.gff3")) \
            .unlink(missing_ok=True)
        t.overlay_spans = self.block_overlay(blocks, claims, repo) if on else None
        # the band takes the track's top row: the genes move one row down (or up)
        t.revision = getattr(t, "revision", 0) + 1
        canvas._tracks_changed()
        canvas.viewport().update()

    def block_overlay(self, blocks, claims, repo) -> dict:
        """{seqid: [(start, end, colour, mark, label)]} for the edited track's block
        band (the label goes under the bar: "Block 3 (Alice)")."""
        from PySide6.QtGui import QPixmap

        marks: dict[str, QPixmap] = {}

        def mark(name: str) -> QPixmap:
            if name not in marks:
                marks[name] = avatar_pixmap(name, 14, self.color_of(name, repo))
            return marks[name]

        out: dict[str, list] = {}
        for k, spans in block_spans(blocks, self._seq_lengths()).items():
            held = claims.get(k)
            color = self.color_of(held["name"], repo) if held else "#c3c9d0"
            for seqid, start, end in spans:
                out.setdefault(seqid, []).append(
                    (start - 1, end, color, mark(held["name"]) if held else None,
                     _block_label(k, held)))
        for v in out.values():
            v.sort()
        return out

    def _seq_lengths(self) -> dict[str, int]:
        fai = getattr(self.owner, "_fai", None) or {}
        out = {}
        for name, e in fai.items():
            try:
                out[str(name)] = int(e.length)
            except (AttributeError, TypeError, ValueError):
                pass
        return out

    def block_info(self, repo: Repository) -> dict | None:
        """For the panel: my blocks in words, and how many are free."""
        blocks = self.blocks(repo)
        if blocks is None:
            return None
        claims = self.claims(repo)
        mine = self.my_blocks(repo)
        done = sum(1 for c in claims.values() if c["done"])
        lines = []
        for k in mine:
            b = blocks.get(k)
            if b is None:
                continue
            lines.append(f"Block {k}: {len(b.genes):,} genes, {b.where()}"
                         + (" (finished)" if claims[k]["done"] else ""))
        if not lines:
            lines.append("You hold no block yet.")
        free = len(blocks) - len(claims)
        lines.append(f"{len(claims)} of {len(blocks)} blocks taken, {done} finished, "
                     f"{free} free.")
        return {"text": "\n".join(lines), "mine": mine, "free": free}

    def _block_in_view(self, blocks: tf.Blocks) -> int:
        canvas = self.editor.canvas
        m = getattr(canvas, "model", None)
        span = canvas.visible_span() if m is not None else None
        if m is None or span is None:
            return 0
        return blocks.at(m.ref_id, (span[0] + span[1]) // 2 + 1)

    def go_to_block_of_mode(self, key: str) -> None:
        """After Show ▾ > Blocks > Block N: the view goes to that block."""
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        b = blocks.get(int(key[6:])) if blocks is not None and key[6:].isdigit() else None
        if b is not None and b.spans:
            self._go_to_block(b)

    def _go_to_block(self, b: tf.Block) -> None:
        seqid, start, end = b.spans[0]
        self._go_to(f"{seqid}:{start}-{end}")

    def go_to_my_block(self) -> None:
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        mine = self.my_blocks(repo) if blocks is not None else []
        if not mine:
            return
        claims = self.claims(repo)
        # the first one not finished yet, else the first
        k = next((k for k in mine if not claims[k]["done"]), mine[0])
        self._go_to_block(blocks.get(k))

    def _blocks_ready(self):
        """(track, repo, blocks, folder) with fresh claims; None when the team has no
        blocks or the shared folder is away."""
        t, repo = self._ready()
        if repo is None:
            return None
        blocks = self.blocks(repo)
        folder = self.folder(repo)
        if blocks is None:
            self._say("This team has no blocks yet. A manager sets how many genes make a "
                      "block with Team menu > Block size…")
            return None
        if not folder.reachable():
            self._say("The shared folder cannot be reached right now, and the blocks "
                      "are kept there.", True)
            return None
        self.claims(repo, fresh=True)
        return t, repo, blocks, folder

    def _take(self, k: int, go: bool = True) -> bool:
        got = self._blocks_ready()
        if got is None:
            return False
        t, repo, blocks, folder = got
        b = blocks.get(k)
        if b is None:
            return False
        try:
            ok = folder.take(repo.user, k)
        except OSError as exc:
            self._say(f"The block could not be taken: {exc}", True)
            return False
        claims = self.claims(repo, fresh=True)
        if not ok:
            self._say(f"Block {k} is {claims[k]['name']}'s already.")
            return False
        self.last_result = (f"Your block: Block {k} ({len(b.genes):,} genes), "
                            f"{b.where()}.")
        self.event(f"took block {k} ({b.where()})", b.where(), "block", [k])
        self._absorb()
        self.show_blocks(t, repo, blocks, claims)
        if go:
            self._go_to_block(b)
        return True

    def take_block(self) -> None:
        """Take the next free block (each curator is offered them in an order of their
        own, so two rarely reach for the same one)."""
        got = self._blocks_ready()
        if got is None:
            return
        _t, repo, blocks, _folder = got
        k = blocks.next_free(repo.user, self.claims(repo))
        if not k:
            return self._say("Every block is taken.")
        self._take(k)

    def take_block_here(self) -> None:
        got = self._blocks_ready()
        if got is None:
            return
        _t, repo, blocks, _folder = got
        k = self._block_in_view(blocks)
        if not k:
            return self._say("There is no block at this place.")
        self._take(k)

    def _my_block_in_view(self):
        got = self._blocks_ready()
        if got is None:
            return None
        t, repo, blocks, folder = got
        k = self._block_in_view(blocks)
        if k not in self.my_blocks(repo):
            mine = self.my_blocks(repo)
            if len(mine) != 1:
                self._say("Go to one of your blocks first (the Blocks track shows them).")
                return None
            k = mine[0]
        return t, repo, blocks, folder, k

    def finish_block(self) -> None:
        got = self._my_block_in_view()
        if got is None:
            return
        t, repo, blocks, folder, k = got
        done = not self.claims(repo)[k]["done"]
        try:
            folder.set_done(repo.user, k, done)
        except OSError as exc:
            return self._say(str(exc), True)
        self.last_result = (f"Block {k} is marked finished." if done
                            else f"Block {k} is open again.")
        self.event(f"finished block {k}" if done else f"opened block {k} again", "",
                   "block", [k])
        self.show_blocks(t, repo, blocks, self.claims(repo, fresh=True))

    def give_back_block(self) -> None:
        got = self._my_block_in_view()
        if got is None:
            return
        t, repo, blocks, folder, k = got
        try:
            folder.give_back(repo.user, k)
        except OSError as exc:
            return self._say(str(exc), True)
        self.last_result = f"Block {k} is free again. Your edits in it stay."
        self.event(f"gave back block {k}", "", "block", [k])
        self.show_blocks(t, repo, blocks, self.claims(repo, fresh=True))

    def set_block_size(self) -> None:
        """Managers: how many genes make a block. With blocks taken already, those
        keep their genes; only the free ones are cut again (qian 2026-11-23)."""
        t, repo = self._ready()
        if repo is None:
            return
        folder = self.folder(repo)
        if folder is None or not folder.reachable():
            return self._say("The shared copy cannot be reached right now.", True)
        if not self.is_manager(repo):
            return self._say("A manager sets the block size ("
                             + (", ".join(folder.managers()) or "none yet") + ").")
        now = folder.block_size()
        taken = len(folder.claims()) if now else 0
        size = self._ask_block_size(now or 300, taken)
        if size is None:
            return
        try:
            kept, free = folder.resize_free_blocks(repo.start_places(), size)
        except OSError:
            return self._say("The shared copy cannot be reached right now.", True)
        if kept:
            self.last_result = (f"Free blocks now hold {size:,} genes ({free:,} free "
                                f"blocks); the {kept:,} taken ones stay as they are.")
        self._blocks_key = None
        self._claims_key = None
        self._blocks_sig = None
        self.refresh_claims()

    MIN_BLOCK_GENES = 200       # smaller blocks are not offered (qian 2026-11-23)

    def _ask_block_size(self, start: int = 300, taken: int = 0) -> int | None:
        low = self.MIN_BLOCK_GENES
        if taken:
            text = (f"{taken:,} block{' is' if taken == 1 else 's are'} taken already and "
                    "stay as they are. The blocks nobody has taken are cut again.\n"
                    f"Genes in a free block (at least {low}):")
        else:
            text = ("Curators take the genome one block at a time, so no two work on the "
                    f"same genes.\nGenes in a block (at least {low}):")
        size, ok = QInputDialog.getInt(self.owner, "Block size", text,
                                       max(low, start), low, 100000, 50)
        return int(size) if ok else None

    def _after_edit(self, t, label: str, gene_ids) -> None:
        """After an edit: a gene changed in a block someone else holds gets a warning,
        once per block (qian 2026-11-26: a warning at the change, no note, nothing at
        Sync)."""
        pend = self.__dict__.setdefault("_warn_due", {})
        pend.setdefault(id(t), (t, set()))[1].update(gene_ids)
        QTimer.singleShot(0, self._safe(lambda: self.warn_outside(t)))
        if label != SOLVED_LABEL and any(
                len(conflict_names_of(t.doc.genes[g])) == 1
                for g in gene_ids if g in t.doc.genes):
            ids = list(gene_ids)
            QTimer.singleShot(0, self._safe(lambda: self.solve_conflicts(t, ids)))

    def solve_conflicts(self, t, gene_ids) -> list[str]:
        """Genes shown as two versions where one version's transcripts were deleted:
        the marks go and a copy gets its own ID back; the conflict is over (qian
        2026-11-26: anyone solves it by deleting the other transcripts)."""
        done = []
        for gid in gene_ids:
            g = t.doc.genes.get(gid)
            if g is None or len(conflict_names_of(g)) != 1:
                continue
            who = next(iter(conflict_names_of(g)))
            tag = conflict_tag(who)

            def change(work, gid=gid, tag=tag) -> None:
                gene = work[gid]
                ids = {tr.id for tr in gene.transcripts}
                for tr in gene.transcripts:
                    if not tr.attrs.pop(CONFLICT_ATTR, None):
                        continue
                    base, dot, rest = tr.id.rpartition(".")
                    if dot and rest.startswith(tag) and base not in ids and \
                            base not in t.doc.tx_gene:
                        ids.discard(tr.id)
                        tr.id = base
                        ids.add(base)

            t.doc._edit(SOLVED_LABEL, [gid], change)
            done.append(gid)
        if done:
            t.sync()
            self.editor.canvas.gene_track_changed(t)
            self.editor.save_track(t)
            self.editor.refresh()
            names = ", ".join(ts.gene_label(t.doc.genes[g]) for g in done if g in t.doc.genes)
            self.last_result = f"Sync conflict solved: {names}. Sync shares it with the team."
        return done

    def outside_genes(self, t, repo: Repository, gene_ids) -> list[tuple[str, str, int]]:
        """Of ``gene_ids``, the genes in a block someone else holds: (gene, holder,
        block)."""
        blocks = self.blocks(repo)
        if blocks is None:
            return []
        claims = self.claims(repo)
        out = []
        for u in sorted(set(gene_ids)):
            if u not in t.doc.genes:
                continue
            k = blocks.of(u)
            held = claims.get(k) if k else None
            if held and not self._is_my_name(repo, held["name"]):
                out.append((u, held["name"], k))
        return out

    def free_block_genes(self, t, repo: Repository, gene_ids) -> list[tuple[str, int]]:
        """Of ``gene_ids``, the genes in a block nobody has taken: (gene, block)."""
        blocks = self.blocks(repo)
        if blocks is None:
            return []
        claims = self.claims(repo)
        out = []
        for u in sorted(set(gene_ids)):
            if u not in t.doc.genes:
                continue
            k = blocks.of(u)
            if k and not claims.get(k):
                out.append((u, k))
        return out

    def ask_take_block(self, gene: str, k: int) -> bool:
        """"Take block K?" after an edit in a block nobody has (qian 2026-11-26)."""
        box = QMessageBox(self.owner)
        box.setIcon(QMessageBox.Icon.Question)
        box.setWindowTitle("Block not taken")
        box.setText(f"{gene} is in block {k}, which nobody has taken.")
        box.setInformativeText("Take this block so the team knows you are working on "
                               "it? Your edit is kept either way.")
        take = box.addButton("Take block", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Not now", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(take)
        box.exec()
        return box.clickedButton() is take

    def warn_outside(self, t) -> str:
        """The warning for genes just changed in others' blocks (each block once a
        session); the text shown, "" when none."""
        pend = self.__dict__.setdefault("_warn_due", {})
        _t, ids = pend.pop(id(t), (t, set()))
        repo = self.repo(t)
        if not ids or repo is None or not repo.remote:
            return ""
        seen = self.__dict__.setdefault("_warned_blocks", set())
        # a block nobody has: offer to take it, once per block a session (qian
        # 2026-11-26)
        free = [(u, k) for u, k in self.free_block_genes(t, repo, ids) if k not in seen]
        if free:
            u, k = free[0]
            seen.update(k for _u, k in free)
            label = ts.gene_label(t.doc.genes[u])
            if self.ask_take_block(label, k):
                self._take(k, go=False)
            return f"{label} is in block {k}, which nobody has taken."
        new = [(u, w, k) for u, w, k in self.outside_genes(t, repo, ids) if k not in seen]
        if not new:
            return ""
        seen.update(k for _u, _w, k in new)
        u, w, k = new[0]
        text = (f"{ts.gene_label(t.doc.genes[u])} is in {w}'s block {k}. You are "
                "editing in another member's block.")
        if len(new) > 1:
            text += f" ({len(new) - 1} more gene{'' if len(new) == 2 else 's'} too.)"
        self._say(text, True)
        return text

    def two_versions(self, repo: Repository) -> list:
        """The genes kept in two versions (read again only after a new save point)."""
        key = (str(repo.path), repo.head, repo.head_commit())
        if getattr(self, "_two_key", None) != key:
            try:
                self._two = repo.two_versions()
            except VCSError:
                self._two = []
            self._two_key = key
        # shown as two transcripts and one version's deleted since: over already
        # (the save point at the next Sync records it; qian 2026-11-26)
        t = self.editor.track()
        genes = getattr(getattr(t, "doc", None), "genes", {}) or {}
        return [x for x in self._two if not getattr(x, "both", False) or x.unit not in genes
                or len(conflict_names_of(genes[x.unit])) >= 2]

    @staticmethod
    def two_is_old(x) -> bool:
        """Open for a week: it goes on the managers' list."""
        import datetime as dt
        try:
            then = dt.datetime.fromisoformat(x.since)
        except ValueError:
            return False
        return (dt.datetime.now(dt.timezone.utc) - then).days >= 7

    def two_is_mine(self, repo: Repository, x) -> bool:
        """The two curators involved settle it; a manager has the last word (and gets
        the ones a curator asked about or that stayed open for a week)."""
        # everyone can solve a Sync conflict (qian 2026-11-26)
        return bool(repo.user)

    def settle_two(self, unit: str, keep: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        _c, err = self._busy(lambda: repo.settle(unit, keep))
        self._reload(t)
        if err:
            self._say(err, True)
            return False
        self.last_result = f"Settled {unit}. Sync shares it with the team."
        return True

    def ask_manager(self, unit: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        _c, err = self._busy(lambda: repo.ask_manager(unit, repo.user))
        self._overview_key = None
        if err:
            self._say(err, True)
            return False
        self.last_result = f"A manager is asked about {unit}. Sync sends the question."
        self.editor.refresh()
        return True

    # what the panel shows ---------------------------------------------------------

    def start_count(self, t=None) -> int:
        """Genes the team started from (the first save point); 0 outside a team."""
        t = t or self.editor.track()
        if t is None:
            return 0
        got = t.__dict__.get("_start_count")
        if not got:
            repo = self.repo(t)
            try:
                got = repo.start_units() if repo is not None else 0
            except Exception:       # noqa: BLE001 — only the count is lost
                got = 0
            t._start_count = got
        return got

    def teammates(self, repo: Repository) -> list[str]:
        """Branches of other curators (and main), as last seen in the shared copy or
        here: everything one could merge."""
        names = {n[len(SHARED):] for n in repo.branches(shared=True)} | set(repo.branches())
        names.discard(repo.head)
        names.discard(BRANCH_PREFIX + clean_name(repo.user or ""))   # never yourself
        return sorted(names, key=lambda n: (n == "main", n.lower()))

    def _tip(self, repo: Repository, name: str) -> tuple[str | None, str]:
        """The newest known commit of a teammate's branch, and the name to merge it by
        (the shared copy's version when there is one)."""
        shared = repo.ref(SHARED + name)
        if shared:
            return shared, SHARED + name
        return repo.ref(name), name

    @staticmethod
    def _mark_clean(t) -> None:
        """The working file now matches a save point (or a merge in progress)."""
        try:
            t._team_clean = t.path.stat().st_mtime_ns
        except OSError:
            pass

    @staticmethod
    def _maybe_dirty(t, repo: Repository) -> bool:
        """Saved edits since the last save point? Known when this window made that save
        point; else a guess from the file's time (the real answer reads the whole
        annotation, too slow to ask on every click)."""
        import datetime as _dt

        try:
            mtime = t.path.stat().st_mtime_ns
        except OSError:
            return False
        clean = t.__dict__.get("_team_clean")
        if clean is not None:
            return mtime != clean
        cid = repo.head_commit()
        if cid is None:
            return True
        try:
            when = _dt.datetime.fromisoformat(repo.get_commit(cid).time).timestamp()
        except (ValueError, VCSError):
            return False
        return mtime / 1e9 > when + 2

    def overview(self) -> dict:
        t = self.editor.track()
        repo = self.repo(t)
        try:
            key = (str(repo.path), repo.path.stat().st_mtime_ns, repo.head,
                   t.path.stat().st_mtime_ns)
        except OSError:
            key = None
        if key is None or key != self._overview_key:
            graph = repo._graph()
            mine = repo.head_commit()
            have = repo.ancestors(mine, graph) if mine else set()
            mates = []
            for name in self.teammates(repo):
                tip, _ref = self._tip(repo, name)
                if not tip:
                    continue
                new = len(repo.ancestors(tip, graph) - have)
                try:
                    c = repo.get_commit(tip)
                    when, author, at = _ago(c.time), c.author, c.time
                except VCSError:
                    when, author, at = "", "", ""
                if name == "main" and not new:
                    continue             # the starting point: only when it moved on
                genes = 0
                if new:                  # genes a Sync would bring (as its preview says)
                    try:
                        genes = len(sum(self.incoming_genes(repo, tip, mine), []))
                    except VCSError:
                        genes = 0
                mates.append({"branch": name, "name": _who(name), "new": new,
                              "genes": genes, "when": when, "at": at,
                              "author": author})
            shared = repo.ref(SHARED + repo.head)
            unshared = (len(have - repo.ancestors(shared, graph)) if shared
                        else len(have)) if repo.remote else 0
            fetched = str(QSettings().value(f"team/fetched/{repo.path}", "") or "")
            self._overview = {"me": repo.user or "?", "remote": repo.remote,
                              "mates": mates, "unshared": unshared,
                              "fetched": _ago(fetched) if fetched else "",
                              "maybe_dirty": self._maybe_dirty(t, repo)}
            self._overview_key = key
        out = dict(self._overview)
        out["unsaved"] = t.doc.unsaved
        out["merging"] = repo._get("merge_state", "branch") if repo.merging() else ""
        gid = t.genes_sel[0] if t.genes_sel else (t.primary()[0].id if t.primary() else None)
        out["gene"] = None
        if gid:
            g = t.doc.genes.get(gid)
            hist = repo.history(gid)
            name = ts.gene_label(g) if g is not None else gid
            if hist:
                c = hist[0][0]
                out["gene"] = (f"{name}: {len(hist)} save point{'' if len(hist) == 1 else 's'}"
                               f", last by {c.author} {_ago(c.time)}")
            else:
                out["gene"] = f"{name}: as it was when the team started"
        return out

    def export_version(self, what: str, label: str = "") -> bool:
        """Write the annotation as it is at a save point or on a branch (a teammate's,
        or the shared copy's) to a GFF3 file of its own; nothing else changes."""
        t = self.editor.track()
        repo = self.repo(t)
        if repo is None:
            return False
        from genome_vcs import serialization as ser

        if what != repo.head and repo.remote and Path(repo.remote).is_file() and (repo.ref(SHARED + what) or repo.ref(what)):
            self._busy(repo.fetch)              # a teammate's newest, not the last seen
        try:
            cid = repo.ref(what) if what == repo.head else (
                repo.ref(SHARED + what) or repo.resolve_ref(what))
        except VCSError as exc:
            self._say(str(exc), True)
            return False
        stem = t.path.name.removesuffix(".gff3")
        tag = clean_name(label or what[:8])
        path, _f = QFileDialog.getSaveFileName(
            self.owner, "Export as GFF3", str(t.path.with_name(f"{stem}.{tag}.gff3")),
            "GFF3 (*.gff3 *.gff)")
        if not path:
            return False

        def work():
            state = repo.state(cid)
            # the managers' confirmations ride along on the gene lines (team_safety)
            Path(path).write_text(ser.join_units(self.with_confirmations(repo, state, cid)),
                                  encoding="utf-8")
            return len(state)

        n, err = self._busy(work)
        if err:
            self._say(err, True)
            return False
        self._say(f"Exported {n:,} genes to {path}.")
        return True

    def mate_menu(self, branch: str, pos, parent) -> None:
        """Click on a teammate: get their work, or read their history."""
        menu = QMenu(parent)
        who = _who(branch)
        menu.addAction(f"Get {who}'s work", lambda: (self.merge_one(branch),
                                                    self.editor.refresh()))
        menu.addAction(f"{who}'s save points…", lambda: self.history(branch))
        menu.addAction(f"Export {who}'s version as GFF3…",
                       lambda: self.export_version(branch, who))
        menu.exec(pos)

    # commands -----------------------------------------------------------------

    def setup(self) -> None:
        t = self._track()
        if t is None:
            return
        if self.repo(t) is not None:
            return self._say("This annotation is in a team project already.")
        last = str(QSettings().value(_NAME_KEY, "") or "")
        stem = Path(t.path).stem
        got = ask_team_setup(
            self.owner, last=last, file_stem=stem, own_dir=str(Path(t.path).parent),
            own_folder="")                  # no default: you choose where it goes
        name, size, where = got[:3]
        own = got[3] if len(got) > 3 else ""
        if not name:
            return
        QSettings().setValue(_NAME_KEY, name)
        self._setup_block = size            # used when the shared file is made
        self.editor.save_track(t)
        # your copy goes into your own empty folder (qian 2026-11-24); the file you
        # opened stays as it was
        base = Path(t.path).name
        work_path = Path(own) / member_file_name(base, name) if own else Path(t.path)

        def work():
            if own:
                import shutil

                Path(own).mkdir(parents=True, exist_ok=True)
                shutil.copy2(str(t.path), str(work_path))
                # your edit history so far comes along (qian 2026-11-30)
                hist = Repository.path_for(Path(t.path))
                if hist.is_file() and not Repository.path_for(work_path).exists():
                    shutil.copy2(str(hist), str(Repository.path_for(work_path)))
            repo = Repository.init(work_path, name, file_name=base)
            self._my_branch(repo)
            return repo

        repo, err = self._busy(work)
        if err:
            return self._say(err, True)
        t._vcs = repo
        t.doc.curator = name
        carried, _e = self._busy(lambda: self.carry_confirmations(t, repo))
        if carried:
            self._reload(t)                 # the two attributes left the file
        self._mark_clean(t)
        shared = self._choose_shared(repo, where) if where else ""
        self.__dict__.pop("_setup_block", None)   # not a team now: asked again later
        solo = self.solo_to_team(t, repo) if shared else ""
        if shared:
            self.live_start(repo)
        if own:                             # from now on you edit your own copy
            if shared:
                self._remember_my_dir(repo, Path(own))
            self._reopen_local(t, work_path)
        # short (qian 2026-11-24): no branch, no name of your own copy
        if shared:
            self._say("Team project created. You are the manager.\n\n"
                      "Add more members in the Team tab.\n\n"
                      f"Shared file: {_short_path(shared)}"
                      + (f"\n\n{solo}" if solo else "")
                      + (f"\n\n{carried:,} confirmed gene{'' if carried == 1 else 's'} "
                         "stay confirmed." if carried else ""))
        else:
            self._say("The shared file could not be made, so this is not a team yet. "
                      "Try again with Make it a team in the Team tab.", True)

    def make_team(self) -> None:
        """A copy with no shared file yet becomes a team: choose the shared folder;
        whoever does this is the team's first manager."""
        t, repo = self._ready()
        if repo is None:
            return
        if repo.remote:
            return self._say(f"This is a team already; its shared file is\n{repo.remote}")
        shared = self._choose_shared(repo)
        if not shared:
            return
        solo = self.solo_to_team(t, repo)
        self.live_start(repo)
        self._overview_key = None
        self._say("Team project created. You are the manager.\n\n"
                  "Add more members in the Team tab.\n\n"
                  f"Shared file: {_short_path(shared)}"
                  + (f"\n\n{solo}" if solo else ""))

    def _remote_ok(self, repo: Repository) -> bool:
        """The shared copy is where it was; else say what to do (False)."""
        if not repo.remote or Path(repo.remote).is_file():
            return True
        # moved on purpose (made in one place, then put in Dropbox) or not connected:
        # one click points to where it is now (qian 2026-11-24)
        box = QMessageBox(self.owner)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setWindowTitle("Shared team file not found")
        box.setText("Shared team file not found")
        box.setInformativeText(
            "The shared team file could not be found at its last location:\n"
            f"{_short_path(str(repo.remote))}\n\n"
            "\u2022 If it was moved, choose Find it and select it in its new folder.\n"
            "\u2022 If it was deleted, choose Make a new one from my copy to rebuild it "
            "from your local database, including everyone's work up to your last Sync.\n"
            "\u2022 If its drive or Dropbox folder is disconnected, reconnect it and try "
            "again.\n\n"
            "Your local copy is not affected.")
        find = box.addButton("Find it…", QMessageBox.ButtonRole.AcceptRole)
        remake = box.addButton("Make a new one from my copy…",
                               QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Close)
        box.setDefaultButton(find)
        box.exec()
        if box.clickedButton() is find:
            return self.use_shared(repo)
        if box.clickedButton() is remake:
            got = self._choose_shared(repo)
            if got:
                self._overview_key = None
                try:
                    self.live_start(repo)
                except (OSError, RuntimeError):
                    pass
                self._say(f"New shared team file: {_short_path(got)}\n\nIt holds your "
                          "work, everyone's work as you last synced it, and the team's "
                          "names, blocks and comments. Teammates choose Find it at their "
                          "next Sync and pick this file.")
            return False              # the Sync goes ahead next time, from the new file
        return False

    def use_shared(self, repo: Repository, path: str = "") -> bool:
        """Sync uses the shared file at ``path`` from now on (asked when empty): the
        same team's file after it moved, or a new one a teammate made."""
        if not path:
            start = str(Path(repo.remote).parent) if repo.remote else ""
            while start and not Path(start).is_dir():
                up = str(Path(start).parent)
                start = up if up != start else ""
            path, _f = QFileDialog.getOpenFileName(
                self.owner, "The team's shared file", start,
                f"Team projects (*{vrepo.SHARED_SUFFIX} *.gvcs)")
            if not path:
                return False
        try:
            theirs = _shared_file_name(path)
        except (VCSError, OSError, sqlite3.Error) as exc:
            self._say(f"This is not a team file ({exc}).", True)
            return False
        mine = repo._get("meta", "file_name") or ""
        if mine and theirs != mine:
            self._say(f"This team file is for {theirs}, not {mine}: pick this "
                      "annotation's team file.", True)
            return False
        old = repo.remote

        def work():
            repo.remote = str(Path(path).resolve())
            return repo.fetch()

        _n, err = self._busy(work)
        if err:
            repo.remote = old
            self._say(err, True)
            return False
        self._fetched(repo)
        self._overview_key = None
        try:
            self.live_start(repo)          # watch it in its new place
        except (OSError, RuntimeError):
            pass
        self._say(f"Sync now uses {path}.\n\nTeammates who joined before it moved: "
                  "they choose Find it the next time they Sync.")
        return True

    # your local annotation and database (qian 2026-11-24): they always sit side by
    # side (<annotation> and <annotation>_history_db.sqlite), so they move together

    LOCAL_SIDES = ("", vrepo.SUFFIX, vrepo.SUFFIX + "-wal", vrepo.SUFFIX + "-shm",
                   ".gvcs", ".journal", ".gvcs-wal", ".gvcs-shm")

    def change_local(self) -> None:
        """Team settings > Your local annotation / database > Change…: move your copy
        to another folder, or open another local copy."""
        t, repo = self._ready()
        if repo is None:
            return
        box = QMessageBox(self.owner)
        box.setWindowTitle("Change your local copy")
        box.setText("Change where your local annotation and database are kept")
        box.setInformativeText(
            f"Now: {_short_path(str(t.path), 70)}\n\nThe annotation and its database "
            "always stay together in one folder. Move them to another folder, or open "
            "another copy of yours (only a copy in your own name is accepted).")
        move = box.addButton("Move to another folder…", QMessageBox.ButtonRole.AcceptRole)
        use = box.addButton("Use another copy…", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        if box.clickedButton() is move:
            folder = QFileDialog.getExistingDirectory(
                self.owner, "Move your local annotation and database to", str(t.path.parent))
            if folder:
                self.move_local(Path(folder))
        elif box.clickedButton() is use:
            path, _f = QFileDialog.getOpenFileName(
                self.owner, "Open another local annotation", str(t.path.parent),
                "Annotation (*.gff3 *.gff *.gtf);;All files (*)")
            if path:
                self.use_local(Path(path))

    def change_local_db(self) -> None:
        """The database row of Team settings: it moves with the annotation."""
        self.change_local()

    def _reopen_local(self, t, path: Path) -> None:
        """The editing track now reads ``path`` (the old track goes, the new opens)."""
        view = self.owner
        try:
            i = view.canvas.tracks.index(t)
        except (AttributeError, ValueError):
            i = -1
        if i >= 0:
            view._remove_tracks([i])
        view._load_tracks([path], [{"editable": True}])

    def move_local(self, folder: Path) -> bool:
        """Your annotation, its database and its edit journal into ``folder``; nothing
        is moved when a file of the same name is there already."""
        import json
        import shutil

        t, repo = self._ready()
        if repo is None:
            return False
        if repo.merging():
            self._say("Two versions are still open (a merge is not finished). Settle "
                      "them first, then move your copy.", True)
            return False
        folder = Path(folder).expanduser()
        src = Path(t.path)
        if folder.resolve() == src.parent.resolve():
            return False                        # already there
        if repo.remote and folder.resolve() == Path(repo.remote).resolve().parent:
            self._say("Keep your local copy outside the shared folder: the shared folder "
                      "should only hold the team's shared file.", True)
            return False
        if not folder.is_dir():
            self._say(f"The folder {folder} does not exist.", True)
            return False
        moves = [(src.with_name(src.name + end), folder / (src.name + end))
                 for end in self.LOCAL_SIDES]
        moves = [(a, b) for a, b in moves if a.exists()]
        there = [b.name for _a, b in moves if b.exists()]
        if there:
            self._say(f"{folder} already holds {', '.join(there)}. Nothing was moved; "
                      "choose another folder, or use that copy with Use another copy.",
                      True)
            return False
        self.editor.save_track(t)
        self._commit_pending(t, repo)
        dirs = self.member_dirs(repo) if repo.remote and repo.user else None
        user, key = repo.user, (self._dirs_key(repo) if repo.remote else "")
        repo.close()
        t._vcs = ...
        done = []
        try:
            for a, b in moves:
                shutil.move(str(a), str(b))
                done.append((a, b))
        except OSError as exc:
            for a, b in reversed(done):         # put back what moved
                try:
                    shutil.move(str(b), str(a))
                except OSError:
                    pass
            self._say(f"Could not move your copy: {exc}. Nothing was changed.", True)
            return False
        if dirs is not None:                    # your folder, as Switch knows it
            dirs[user] = str(folder)
            QSettings().setValue(key, json.dumps(dirs))
        self._reopen_local(t, folder / src.name)
        self.last_result = f"Your local copy is now in {folder}."
        return True

    def use_local(self, path: Path) -> bool:
        """Edit another local copy of yours: only a copy with its team database next to
        it, of this team, and in your own name (qian 2026-11-24: never a database or
        annotation that does not match the user)."""
        t, repo = self._ready()
        if repo is None:
            return False
        path = Path(path).expanduser()
        if vrepo.is_history_name(path):
            path = path.with_name(vrepo.strip_history_suffix(path.name))
        if path.resolve() == Path(t.path).resolve():
            return False
        if not path.is_file():
            self._say(f"{path} does not exist.", True)
            return False
        try:
            other = Repository.find(path)
        except VCSError:
            other = None
        if other is None:
            self._say(f"{path.name} has no team database next to it ({path.name}{vrepo.SUFFIX}), "
                      "so it cannot be your copy. Nothing was changed.", True)
            return False
        try:
            user, remote = other.user or "", str(other.remote or "")
        finally:
            other.close()
        me = repo.user or ""
        if clean_name(user).lower() != clean_name(me).lower():
            self._say(f"{path.name} is {user or 'nobody'}'s copy, not yours ({me}). Each "
                      "member works only in their own copy: use Switch… to work as "
                      f"{user}." if user else f"{path.name} has no member name, so it "
                      "cannot be your copy. Nothing was changed.", True)
            return False
        if not remote or Path(remote).name != Path(str(repo.remote or "")).name:
            self._say(f"{path.name} belongs to another team (it shares through "
                      f"{Path(remote).name if remote else 'no shared file'}). Nothing was "
                      "changed.", True)
            return False
        self.editor.save_track(t)
        self._commit_pending(t, repo)
        self._remember_my_dir(repo, path.parent)
        self._reopen_local(t, path)
        self.last_result = f"Now editing {path.name}."
        return True

    def _remember_my_dir(self, repo, folder: Path) -> None:
        if repo is None or not repo.remote or not repo.user:
            return
        dirs = self.member_dirs(repo)
        dirs[repo.user] = str(folder)
        self._save_member_dirs(repo, dirs)

    def relink(self) -> None:
        """Change shared copy: a new one made from this copy (when the old one is lost
        or moves), or another existing one (a teammate made the new one)."""
        t, repo = self._ready()
        if repo is None:
            return
        box = QMessageBox(self.owner)
        box.setWindowTitle("Change shared copy")
        box.setText("Where should Sync exchange work from now on?")
        box.setInformativeText(f"Now: {repo.remote or 'no shared copy yet'}")
        make = box.addButton("Make a new shared copy…", QMessageBox.ButtonRole.AcceptRole)
        use = box.addButton("Use an existing one…", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        if box.clickedButton() is make:
            # unsaved edits go in too: a save point first, as Sync does
            _r, err = self._busy(lambda: self._commit_pending(t, repo))
            if err:
                return self._say(err, True)
            got = self._choose_shared(repo)
            if got:
                self._overview_key = None
                self._say(f"New shared copy: {got}\n\nIt holds your work and every "
                          "teammate's work as you last synced it. Tell your teammates to "
                          "point to it: Team settings > Shared team database > Change > Use an existing one.")
        elif box.clickedButton() is use:
            self.use_shared(repo)

    def _choose_shared(self, repo: Repository, folder: str = "") -> str:
        """Make the shared copy in a folder everyone reaches; '' when not now. Without
        ``folder``: one window asks for it (and, for a new team, the block size)."""
        stem = Path(repo._get("meta", "file_name") or "annotation.gff3").stem
        if not folder:
            new_team = tf._Rows(repo.path, False).get("team.json") is None
            _n, size, folder = ask_team_setup(
                self.owner, ask_name=False, blocks=new_team, file_stem=stem,
                own_dir=str(Path(repo.path).parent),
                title="Make it a team" if new_team else "New shared file",
                made_from="" if new_team else Path(repo.path).name)
            if not folder:
                return ""
            if size is not None:
                self._setup_block = size
        target = Path(folder) / (stem + vrepo.SHARED_SUFFIX)
        got, err = self._busy(lambda: repo.make_shared(target))
        if err:
            self._say(err, True)
            return ""
        # a lost shared copy made again: the members, roles, blocks and comments
        # came along inside your own copy (make_shared)
        folder_ = self.folder(repo)
        try:
            if not folder_.exists() and repo.user:
                # whoever makes the shared copy is the team's first manager
                folder_.add_member(repo.user, tf.MANAGER, by=repo.user)
                size = self.__dict__.pop("_setup_block", None)
                if size:
                    folder_.set_value("block_genes", size)
            self._seen(repo)
        except (OSError, ValueError):
            pass
        return str(got)

    def join(self) -> None:
        """Join a team: copy the shared copy here and open its annotation for editing
        (the genome stays the one open in this window)."""
        shared, folder = ask_join_paths(self.owner)
        if not shared or not folder:
            return
        got = _existing_copy(folder, shared)
        if got is not None:
            # your copy of this team is in the folder already (the track was removed,
            # or the app was started again): open it; nothing is copied or renamed
            path, name = got
            _remember_folder(shared, name, Path(path).parent)
            genome = self.check_genome(path)
            self.owner._load_tracks([path], [{"editable": True}])
            return self._say(
                "Your own copy of this team is open again"
                + (f", as {name}" if name else "") + ".\n\nNothing was copied: your "
                "edits and save points are as you left them."
                + (f"\n\n{genome}" if genome else ""), bool(genome))
        if Path(folder).resolve() == Path(shared).resolve().parent:
            return self._say("Keep your own copy outside the shared folder: the shared "
                             "folder should only hold the team's shared file. Your "
                             "annotation, its history database and the edit journal are yours "
                             "alone; Sync is what moves work through the shared file.",
                             True)
        folder_ = tf.TeamFolder(shared)
        if folder_.exists() and folder_.members():
            name = self._pick_name(folder_)
        else:
            name = self._ask_name(self._team_names(Path(shared)))
        if not name:
            return

        def work():
            repo = Repository.clone(Path(shared), Path(folder), name, working_name=(
                member_file_name(_shared_file_name(shared), name)))
            self._my_branch(repo)
            return repo

        repo, err = self._busy(work)
        if err:
            return self._say(err, True)
        path = repo.working
        _remember_folder(shared, name, folder)
        genome = self.check_genome(path)
        self._seen(repo)
        QSettings().setValue(f"team/known_computers/{repo.path}", ",".join(
            c["id"] for c in (folder_.computers(name) if folder_.exists() else [])))
        repo.close()
        self.owner._load_tracks([path], [{"editable": True}])
        self._say(f"You joined the team as {name}.\n\nUse Sync with team to send your "
                  "changes to the shared file and receive updates from other members."
                  + (f"\n\n{genome}" if genome else ""),
                  bool(genome))

    @staticmethod
    def _note(repo: Repository):
        """The history note of a Sync, written from what changed: "Bob: 3 genes
        (g1, g2, g7)". Every save point also carries its author's name."""
        def say(units: list[str]) -> str:
            genes = [u for u in units if not u.startswith("#")]
            n = len(genes)
            if not n:
                return f"Curation by {repo.user}"
            names = ", ".join(genes[:3]) + (", …" if n > 3 else "")
            return f"{repo.user}: {n} gene{'' if n == 1 else 's'} ({names})"
        return say

    def commit(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        if repo.merging():
            return self.resolve()
        msg, ok = QInputDialog.getText(self.owner, "Make a save point",
                                       "What did you change? (a short note)")
        if not ok:
            return
        done, err = self._busy(lambda: repo.commit(msg.strip() or self._note(repo)))
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._mark_clean(t)
        self._say("Save point made." if done else "Nothing new since the last save point.")

    def push(self) -> None:
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        if repo.merging():
            return self._say("Settle the conflicts first (Resolve conflicts).", True)
        if not repo.remote and not self._choose_shared(repo):
            return
        branch, err = self._busy(lambda: (self._commit_pending(t, repo), repo.push())[1])
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._say(f"Shared: your branch {branch} is in the shared copy.")

    def get_work(self) -> None:
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        if repo.merging():
            return self.resolve()
        names, err = self._busy(lambda: repo.fetch() if repo.remote else [])
        if err:
            return self._say(err, True)
        self._fetched(repo)
        others = [n for n in names if n != repo.head] + \
                 [n for n in repo.branches() if n != repo.head and n not in names]
        if not others:
            return self._say("There is no one else's work to get yet.")
        branch, ok = QInputDialog.getItem(self.owner, "Get others' work",
                                          "Merge this branch into yours:", others, 0, False)
        if not ok:
            return
        self.merge_one(branch, fetch=False)

    def _fetched(self, repo: Repository) -> None:
        from genome_vcs.repository import _now

        QSettings().setValue(f"team/fetched/{repo.path}", _now())
        self._overview_key = None

    def merge_one(self, branch: str, fetch: bool = True):
        """Bring one teammate's work into yours; conflicts open Resolve."""
        t, repo = self._ready()
        if repo is None:
            return None
        if repo.merging():
            return self.resolve()
        if fetch and repo.remote and Path(repo.remote).is_file():
            _n, err = self._busy(repo.fetch)
            if err:
                return self._say(err, True)
            self._fetched(repo)
        got, err = self._busy(lambda: (self._commit_pending(t, repo),
                                       repo.merge(branch, prefer=self._prefer(repo),
                                                  tolerance=self.tolerance(repo)))[1])
        if err:
            return self._say(err, True)
        self._reload(t)
        who = _who(branch.removeprefix(SHARED))
        warn = ("\n\nPlease check:\n" + "\n".join(got.warnings[:10])) if got.warnings else ""
        if got.kind == "conflicts":
            self._say(f"Merged {got.merged} gene(s) from {who}; {len(got.conflicts)} "
                      f"were changed differently on both sides." + warn)
            self.resolve()
        elif got.kind == "up to date":
            self._say(f"You have everything from {who} already.")
        elif got.two:
            self._say(f"Merged {who}: {got.merged} gene(s) came in. {len(got.two)} "
                      "were changed differently by both of you: both versions are kept "
                      "(Team: Settle)." + warn)
        else:
            self._say(f"Merged {who}: {got.merged} gene(s) came in, no conflicts." + warn)
        return got

    def sync(self, quiet: bool = False) -> bool:
        self.flush_confirms()
        return self.safe_sync(quiet)     # preview, lock, health check, undo (team_safety)

    def _sync(self, quiet: bool = False) -> bool:
        """Sync with team: a save point of your edits, every teammate's new work merged
        in (gene by gene; conflicts stop here for you to settle), then yours shared.
        ``quiet`` (merging by itself when idle): no questions; when one would be
        needed (a merge waits, a note for a change in someone else's block) nothing
        is done. True when it went through."""
        if quiet:
            t = self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is None or not repo.remote or not Path(repo.remote).is_file() \
                    or repo.merging():
                return False
            self.claims(repo, fresh=True)
            self.editor.save_track(t)
            say = lambda text, warn=False: setattr(self, "last_result", text)  # noqa: E731
        else:
            t, repo = self._ready()
            if repo is None or not self._remote_ok(repo):
                return False
            say = self._say
        if repo.merging():
            self.resolve()
            if repo.merging():
                return False
        if not repo.remote and not self._choose_shared(repo):
            return False
        self.claims(repo, fresh=True)
        shared_units: list[str] = []
        note_of = self._note(repo)

        def note(changed):
            shared_units[:] = [u for u in changed if not u.startswith("#")]
            return note_of(changed)
        made, err = self._busy(lambda: repo.commit(note)
                               if not repo.merging() else None)
        if err:
            say(err, True)
            return False
        _n, err = self._busy(repo.fetch)
        if err:
            say(err, True)
            return False
        self._mark_clean(t)
        self._fetched(repo)
        graph = repo._graph()
        got_from = []
        prefer = self._prefer(repo)
        tol = self.tolerance(repo)
        two: set[str] = set()
        near: set[str] = set()
        # first the shared copy's version of the branch you are on: someone else (or
        # you on another computer) may have shared onto it; then every teammate
        sources = [(repo.head, repo.ref(SHARED + repo.head), SHARED + repo.head)]
        sources += [(n, *self._tip(repo, n)) for n in self.teammates(repo)]
        for name, tip, ref in sources:
            mine = repo.head_commit()
            if not tip or (mine and tip in repo.ancestors(mine, graph)):
                continue
            res, err = self._busy(lambda r=ref: repo.merge(r, prefer=prefer,
                                                           tolerance=tol))
            if err:
                self._reload(t)
                say(err, True)
                return False
            graph = repo._graph()
            if res.kind == "conflicts":
                self._reload(t)
                self.last_result = (f"Stopped at {_who(name)}'s work: settle the conflicts, "
                                    "then Sync again.")
                if quiet:
                    return False
                self.resolve()
                if repo.merging():
                    return False
                continue
            two.update(res.two or [])
            near.update(res.near or [])
            k = res.merged
            got_from.append(f"{k} gene{'' if k == 1 else 's'} from {_who(name)}" if k
                            else f"{_who(name)}'s save points")
        if got_from:
            self._reload(t)
        _b, err = self._busy(repo.push)
        if err:
            say(err, True)
            return False
        self._overview_key = None
        import time as _time

        parts = []
        if made:
            parts.append("saved your edits")
        if got_from:
            parts.append("got " + ", ".join(got_from))
        parts.append("shared")
        self.last_result = (
            f"Synced {_time.strftime('%H:%M')}: " + ", ".join(parts) + "."
            + (f" {len(two)} gene{'' if len(two) == 1 else 's'} changed differently by "
               "two curators: both versions are kept." if two else "")
            + (f" {len(near)} gene{'' if len(near) == 1 else 's'} curated the same by two "
               f"people (only the ends ≤ {tol} bp apart): the first curator's stays."
               if near else "")
            + self._seen(repo))
        if shared_units:
            self.share_event(repo, shared_units)
        self._remote_new = False
        self._absorb()
        self.refresh_claims()
        return True

    def resolve(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        items = repo.conflicts()
        if not items:
            if not repo.two_versions():
                return self._say("No gene is kept in two versions.")
            TwoVersionsDialog(self, repo).exec()
            self._overview_key = None
            self.editor.refresh()
            return
        dialog = ConflictDialog(items, self._go_to, self.owner)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        def work():
            left = repo.resolve(dialog.choices())
            if not left:
                repo.finish_merge()
            return left

        left, err = self._busy(work)
        self._reload(t)
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._say("All conflicts settled; the merge is complete. Sync (or Share my work) "
                  "sends it to the team." if not left else f"{left} conflict(s) still to settle.")

    def changes(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        got, err = self._busy(repo.status)
        if err:
            return self._say(err, True)
        self._text("What I changed since my last commit",
                   "\n".join(str(c) for c in got) or "Nothing since the last commit.")

    def history(self, branch: str | None = None) -> None:
        t, repo = self._ready()
        if repo is not None:
            self._history_loop(lambda: HistoryDialog(
                self, repo, ref=branch,
                pending=pending_changes(t, repo) if branch is None else []))

    def _history_loop(self, make) -> None:
        """History, opened again after each restore (qian 2026-11-26: the window
        stays open)."""
        where = None
        while True:
            d = make()
            if where is not None:
                d.setGeometry(where)
            d.again = None
            d.exec()
            if d.again is None:
                return
            where = d.again
            t = self.editor.track()
            if t is not None:
                self.editor.save_track(t)

    def restore_pending(self, c: "PendingChange") -> bool:
        """One gene not synced yet back to the last save point, on your copy: through
        the undo journal when it holds the edits (so Undo takes it back), else as a
        restore of that gene (a new save point)."""
        t, repo = self._ready()
        if repo is None:
            return False
        if c.edits:
            try:
                k = c.edits[0][0]
                old = t.doc.done[k].before.get(c.unit)
                self.editor.run_quiet(lambda: t.doc.revert_gene(c.unit, k), t)
                last = t.doc.done[-1] if t.doc.done else None
                if last is not None and last.label == "Revert gene":
                    last.label = "Restore to last save point"
                new = t.doc.genes.get(c.unit)
                # the same gene as before: write its lines as the file had them, so
                # it is not "changed" only by the way it is written out
                if old is not None and new is not None and old.raw is not None and \
                        {x.id for x in new.transcripts} == {x.id for x in old.transcripts}:
                    new.raw = list(old.raw)
                    t.doc.unsaved += 1
                self.editor.save_track(t)
                if all(x.unit != c.unit for x in repo.status()):
                    self._say(f"{c.name} is back as it was at your last save point.")
                    return True
            except Exception:             # noqa: BLE001 - restore it from the save point
                pass
        head = repo.head_commit()
        return bool(head) and self.restore(head, [c.unit])

    def gene_history(self) -> None:
        """History of this gene: every change in detail, read only (qian 2026-11-30:
        no Restore, Export or Report; widgets/gene_history.py)."""
        from editbrowser.widgets import gene_history as gh

        t = self.editor.track()
        if t is not None and self.repo(t) is not None:
            self.editor.save_track(t)
        gh.open_for(self.editor)

    def curation_report(self, gene: str | None = None) -> None:
        """The curation report (widgets/curation_report.py): every recorded change by
        transcript and by position, and the genes before and after. It stays open
        beside the browser; Go to gene shows a gene. Read only."""
        from editbrowser.widgets import curation_report as cr

        t, repo = self._ready()
        if repo is None:
            return

        def go_to(gid: str, tid: str = "") -> None:
            tr = self.editor.track()
            if tr is None:
                return
            if tid and tid in tr.doc.tx_gene:
                return self.editor.go_to_transcript(tid)
            g = tr.doc.genes.get(gid)
            if g is not None and g.transcripts:
                self.editor.go_to_transcript(g.transcripts[0].id)

        old = self.__dict__.get("_report_dlg")
        if old is not None:
            try:
                old.close()
            except RuntimeError:            # already gone
                pass
        dlg = cr.ReportDialog(self.owner, repo, gene, go_to=go_to)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        self._report_dlg = dlg
        dlg.show()
        dlg.raise_()

    def revert(self, commit: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        got, err = self._busy(lambda: (self._commit_pending(t, repo), repo.revert(commit))[1])
        if err:
            self._say(err, True)
            return False
        self._reload(t)
        new, skipped = got
        self._say(("Undone with a new commit." if new else "Nothing to undo.") +
                  (f"\n\nLeft as they are (changed again since): {', '.join(skipped[:20])}"
                   if skipped else ""))
        return True

    def restore(self, commit: str, genes=None) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        new, err = self._busy(lambda: (self._commit_pending(t, repo),
                                       repo.restore(commit, genes))[1])
        if err:
            self._say(err, True)
            return False
        self._reload(t)
        self._say("Restored. The restore is kept as a new save point." if new else
                  "Nothing to restore: it is already as it was at that save point.")
        return True

    def contributions(self) -> None:
        """Team menu > Contributions: who approved, modified, created and deleted what."""
        t, repo = self._ready()
        if repo is None:
            return
        got, err = self._busy(lambda: repo.contributions(working=True))
        if err:
            return self._say(err, True)
        ContributionsDialog(self, got, repo.start_units(), len(t.doc.genes)).exec()

    def export_current(self) -> bool:
        """Curation > Export GFF3 (qian 2026-11-25): your annotation as it is now,
        edits not saved yet included; no version to choose."""
        t, repo = self._ready()
        if repo is None:
            return False
        _got, err = self._busy(lambda: self._commit_pending(t, repo))
        if err:
            self._say(err, True)
            return False
        return self.export_version(repo.head, repo.user or "")

    def export_pick(self) -> None:
        """Team menu > Export a version: yours, a teammate's, or the shared copy's."""
        t, repo = self._ready()
        if repo is None:
            return
        names = [CONFIRMED_VERSION, repo.head] + self.teammates(repo)
        branch, ok = QInputDialog.getItem(self.owner, "Export a version as GFF3",
                                          "Which version:", names, 1, False)
        if ok and branch == CONFIRMED_VERSION:
            self.export_confirmed()
        elif ok:
            self.export_version(branch, _who(branch))

    def export_confirmed(self) -> bool:
        """The official result: the genes a manager confirmed, as confirmed; every
        other gene as it was when the team started."""
        t, repo = self._ready()
        if repo is None:
            return False
        stem = t.path.name.removesuffix(".gff3")
        path, _f = QFileDialog.getSaveFileName(
            self.owner, "Export the confirmed version",
            str(t.path.with_name(f"{stem}.confirmed.gff3")), "GFF3 (*.gff3 *.gff)")
        if not path:
            return False

        def work():
            self._commit_pending(t, repo)
            state, n = repo.confirmed_state()
            Path(path).write_text(
                vser.join_units({k: repo.blob(h) for k, h in state.items()}),
                encoding="utf-8")
            return n, sum(1 for k in state if not k.startswith("#"))

        got, err = self._busy(work)
        if err:
            self._say(err, True)
            return False
        self._say(f"Exported the confirmed version to {path}: {got[1]:,} genes, "
                  f"{got[0]:,} of them confirmed by a manager; the others are as they "
                  "were when the team started.")
        return True

    def switch_member(self, name: str = "") -> bool:
        """Work as another member of the team on this computer (qian 2026-11-23): your
        unsaved edits become a save point under the name you leave, then the name, the
        role that comes with it and the branch (curator/<name>) change together."""
        from editbrowser.widgets import team_panel as tp

        t, repo = self._ready()
        if repo is None:
            return False
        folder = self.folder(repo)
        if folder is None:
            self._say("Switching member needs a team: use Make it a team first.")
            return False
        try:
            members = folder.members()
            people = folder.everyone()
        except OSError:
            self._say("The shared copy cannot be reached right now.", True)
            return False
        me = repo.user
        rows = []
        for n in sorted(members, key=lambda n: (members[n].get("role") != tf.MANAGER,
                                                n.lower())):
            comps = (people.get(n) or {}).get("computers") or {}
            rows.append({"name": n, "role": members[n].get("role", tf.CURATOR),
                         "me": clean_name(n).lower() == clean_name(me).lower(),
                         "where": "; ".join(works_from(c) for c in comps.values())
                         or "has not joined yet"})
        No = QMessageBox.StandardButton.No
        if not name:
            # warned twice (qian 2026-11-24): before choosing, and on the name chosen
            if QMessageBox.question(
                    self.owner, "Switch member",
                    "Work under another member's name?\n\nFrom now on, your edits are "
                    f"saved as that member's work.\n{me}'s work stays as it is.",
                    QMessageBox.StandardButton.Yes | No, No) != QMessageBox.StandardButton.Yes:
                return False
            name = tp.ask_member(self.owner, rows, me)
        if not name or clean_name(name).lower() == clean_name(me).lower():
            return False
        if name not in members:
            self._say(f"\"{name}\" is not a member of the team.", True)
            return False
        if repo.merging():
            self._say("Two versions are still open (a merge is not finished). Settle "
                      "them first, then switch member.", True)
            return False
        # trust-based (qian 2026-11-23): anyone may work as another name, after one
        # click, and everyone sees it in Activity
        role_word = "manager" if members[name].get("role") == tf.MANAGER else "curator"
        if QMessageBox.question(
                self.owner, "Switch member",
                f"Work as {name} ({role_word}) on this computer?\n\nFrom now on, your "
                f"edits are saved as {name}'s work.\n{me}'s work stays as it is.",
                QMessageBox.StandardButton.Yes | No,
                No) != QMessageBox.StandardButton.Yes:
            return False

        # each member has a local folder of their own, also on one computer (qian
        # 2026-11-24): your copy stays where it is with your edits; theirs is opened
        # from their folder (asked once, then remembered on this computer)
        _r, err = self._busy(lambda: self._commit_pending(t, repo))
        if err:
            self._say(err, True)
            return False
        dirs = self.member_dirs(repo)
        dirs[me] = str(Path(t.path).parent)
        path = self._member_copy(Path(dirs[name]), name, repo) if dirs.get(name) else None
        if path is None:
            got = self._new_member_folder(t, repo, name, dirs)
            if got is None:
                self._save_member_dirs(repo, dirs)
                return False
            path, where = got
            dirs[name] = str(where)
        self._save_member_dirs(repo, dirs)
        QSettings().setValue(_NAME_KEY, name)
        self._claims_key = None
        self._blocks_sig = None
        self._reopen_local(t, path)
        try:
            _cid, host = this_computer()
            folder.add_event(me, f"this computer ({host}) now works as {name}", kind="role",
                             share=True)
            folder.add_event(name, f"works on {host} now (was {me} there)", kind="role",
                             share=True)
        except OSError:
            pass
        self.last_result = (f"You now work as {name} ({role_word}), in {name}'s own "
                            f"folder {_short_path(str(path.parent), 50)}.")
        self.editor.refresh()
        return True

    # one local folder per member on this computer ------------------------------

    @staticmethod
    def _dirs_key(repo) -> str:
        return _dirs_store_key(repo.remote)

    def member_dirs(self, repo) -> dict[str, str]:
        """Member → their local folder on this computer (for this shared file)."""
        import json

        try:
            got = json.loads(str(QSettings().value(self._dirs_key(repo), "") or "{}"))
        except ValueError:
            got = {}
        return {str(k): str(v) for k, v in got.items()} if isinstance(got, dict) else {}

    def _save_member_dirs(self, repo, dirs: dict) -> None:
        import json

        QSettings().setValue(self._dirs_key(repo), json.dumps(dirs))

    @staticmethod
    def _copies_in(folder: Path) -> list[tuple[Path, str, str]]:
        """(annotation, its user, its shared file) of every local copy in ``folder``."""
        out = []
        try:
            files = sorted({*Path(folder).glob("*" + vrepo.SUFFIX),
                            *Path(folder).glob("*.gvcs")})
        except OSError:
            return out
        for db in files:
            if vrepo.is_shared_name(db) or (db.name.endswith(".gvcs")
                                            and vrepo.new_name(db).is_file()):
                continue
            try:
                r = Repository.open(db)
            except (VCSError, sqlite3.Error):
                continue
            try:
                out.append((db.with_name(vrepo.strip_history_suffix(db.name)),
                            r.user or "",
                            str(r.remote or "")))
            finally:
                r.close()
        return out

    def _member_copy(self, folder: Path, name: str, repo) -> Path | None:
        """``name``'s copy of this team in ``folder`` (None: there is none)."""
        if not folder.is_dir():
            return None
        shared = Path(str(repo.remote)).name
        for path, user, remote in self._copies_in(folder):
            if clean_name(user).lower() == clean_name(name).lower() and \
                    Path(remote).name == shared and path.is_file():
                return path
        return None

    def _new_member_folder(self, t, repo, name: str, dirs: dict):
        """Ask for ``name``'s own folder; their copy is made there from the shared file
        (or found there). (path, folder), or None when refused or cancelled."""
        start = dirs.get(name) or ""
        avoid = {d: f"This folder belongs to {o}." for o, d in dirs.items()
                 if clean_name(o).lower() != clean_name(name).lower()}
        if repo.remote:
            avoid[str(Path(repo.remote).parent)] = "This is the shared folder."

        def check(text: str) -> tuple[bool, str]:
            if text.strip() and self._member_copy(Path(text.strip()).expanduser(), name,
                                                  repo) is not None:
                return True, f"✓ {name}'s copy is here and will be used"
            return _new_folder_state(text, avoid=avoid)

        picked = ask_member_folder(self.owner, name, start, check)
        if not picked:
            return None
        where = Path(picked).expanduser()
        mine = {clean_name(n).lower() for n in (name,)}
        for other, d in dirs.items():
            if clean_name(other).lower() not in mine and d and \
                    Path(d).expanduser().resolve() == where.resolve():
                self._say(f"This folder belongs to {other}. Each member needs a local "
                          f"folder of their own: choose or make another one for {name}.",
                          True)
                return None
        if repo.remote and where.resolve() == Path(repo.remote).resolve().parent:
            self._say("Keep local copies outside the shared folder: the shared folder "
                      "should only hold the team's shared file.", True)
            return None
        found = self._member_copy(where, name, repo)
        if found is not None:
            return found, where
        others = [u for _p, u, _r in self._copies_in(where)
                  if clean_name(u).lower() != clean_name(name).lower()]
        if others:
            self._say(f"This folder holds {others[0]}'s local copy. Each member needs a "
                      f"local folder of their own: choose or make another one for {name}.",
                      True)
            return None
        ok, why = _new_folder_state(str(where))
        if not ok:
            self._say(why or "Choose an empty folder.", True)
            return None

        def make():
            r = Repository.clone(Path(str(repo.remote)), where, name, working_name=(
                member_file_name(_shared_file_name(str(repo.remote)), name)))
            try:
                self._my_branch(r)
                return r.working
            finally:
                r.close()

        path, err = self._busy(make)
        if err:
            self._say(err, True)
            return None
        return Path(path), where

    def switch_branch(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        names = [n for n in repo.branches() if n != repo.head] + \
                [n[len(SHARED):] for n in repo.branches(shared=True)
                 if n[len(SHARED):] != repo.head and not repo.ref(n[len(SHARED):])]
        if not names:
            return self._say("There is no other branch.")
        branch, ok = QInputDialog.getItem(self.owner, "Switch branch",
                                          f"You are on {repo.head}. Work on:", names, 0, False)
        if not ok:
            return
        _r, err = self._busy(lambda: (self._commit_pending(t, repo), repo.switch(branch)))
        if err:
            return self._say(err, True)
        self._reload(t)

    def _text(self, title: str, text: str) -> None:
        from editbrowser.widgets import dialogs

        d = dialogs.Dialog(self.owner, title, width=0)
        d.resize(620, 440)
        view = QPlainTextEdit(text, d)
        view.setReadOnly(True)
        d.body.addWidget(view, 1)
        d.button("Close", d.accept, default=True)
        d.exec()

    def _go_to(self, where: str) -> None:
        if where:
            self.owner._goto.setText(where)
            self.owner._go_to()

    # the menu -----------------------------------------------------------------

    def add_name(self) -> str:
        """Add a member…: a name and a role (Curator or Manager), managers only."""
        from editbrowser.widgets.team_panel import add_user

        return add_user(self)

    def settings_window(self) -> None:
        """Team settings: shared database, members, block size, branch, in one window."""
        from editbrowser.widgets.team_panel import open_settings

        open_settings(self)

    def fill(self, menu: QMenu) -> None:
        menu.clear()
        state = self.state()
        repo = state["repo"]
        if repo is None:
            label = "Not in a team project"
        else:
            # who you are, and the branch only when it is not your own: short, so the
            # menu stays narrow (the panel shows the shared copy)
            label = repo.user or "?"
            if repo.head != BRANCH_PREFIX + clean_name(repo.user or ""):
                label += f" (on {_who(repo.head)})"
        if len(label) > 36:
            label = label[:35] + "…"
        info = menu.addAction(label)
        info.setEnabled(False)
        menu.addSeparator()
        for key, text, slot in self.COMMANDS:
            if key == "resolve" and state["conflicts"]:  # a merge from before
                text = f"Resolve conflicts ({state['conflicts']})…"
            menu.addAction(text, getattr(self, slot)).setEnabled(state["enabled"][key])
            if key in ("join", "sync", "resolve", "gene"):
                menu.addSeparator()

    def fill_curation(self, menu: QMenu, part: str = "all") -> None:
        """The Curation menu of the window, after Bookmarks (qian 2026-11-25): every
        Curate and Team command in one place. The gene's status and stepping first,
        then Sync, history and progress, then blocks, members and the rest."""
        e = self.editor
        if part == "all":
            menu.clear()
        e._update_actions()
        state = self.state()
        on = state["repo"] is not None
        en = state["enabled"]
        cmd = {k: (text, slot) for k, text, slot in self.COMMANDS}

        def add(m: QMenu, key: str, text: str = "") -> None:
            label, slot = cmd[key]
            if key == "resolve" and state["conflicts"]:
                label = f"Resolve conflicts ({state['conflicts']})…"
            m.addAction(text or label, getattr(self, slot)).setEnabled(en[key])

        # parts for the window's Curation menu (qian 2026-11-29, in groups): "status"
        # the gene's status; "notes" its comment and history; "team" the Team
        # submenu (its export is in Export); "export" the team's Export GFF3…
        if part == "status":
            e._add(menu, "approve", "weak", "confirm", "return")
            menu.addAction("Clear status", lambda: e.set_tag(""))
            return
        if part == "notes":
            # in the Curation menu itself (qian 2026-11-30: no This gene submenu;
            # History of this gene, not Exons and history)
            if on:
                add(menu, "comment", "Comment on this gene…")
            add(menu, "gene")
            return
        if part == "export":
            if on:
                add(menu, "export")
            return
        # the selected gene ("gene": its status, comment, history and stepping, first
        # in the window's Curation menu; "team": the rest, last)
        if part in ("all", "gene"):
            e._add(menu, "approve", "weak", "confirm", "return")
            menu.addAction("Clear status", lambda: e.set_tag(""))
            menu.addSeparator()
            if on:
                add(menu, "comment", "Comment on this gene…")
            add(menu, "gene")
            menu.addSeparator()
            e._add(menu, "next", "prev")
            if part == "gene":
                return
            menu.addSeparator()
        if not on:
            add(menu, "setup")
            add(menu, "join")
            return
        # the team (qian 2026-11-25: Sync and the version commands live in the Team
        # panel; the menu keeps only History here)
        add(menu, "history")
        # every recorded change by transcript and position, with before / after
        # pictures (qian 2026-11-25)
        add(menu, "report")
        menu.addSeparator()
        add(menu, "review")
        # one Progress window (Progress report merged in); no Contributions
        # (qian 2026-11-25)
        add(menu, "progress")
        menu.addSeparator()
        # no More menu: only these three, in the menu itself (qian 2026-11-25);
        # Blocks and Members live in Team settings
        add(menu, "member")
        if part != "team":
            add(menu, "export")
        add(menu, "join")
        menu.addSeparator()
        add(menu, "settings")

    def fill_team_menu(self, menu: QMenu) -> None:
        """The window's Team menu, twin of the Team tab (qian 2026-12-13, plan "Menus
        and side panel"): Sync first, the team's windows, you and your files, Team
        settings, the export; without a team only Start and Join."""
        import platform as _platform

        from editbrowser.ui.platform import reveal_in_file_manager

        menu.clear()
        e = self.editor
        e._update_actions()
        state = self.state()
        repo = state["repo"]
        en = state["enabled"]
        cmd = {k: (text, slot) for k, text, slot in self.COMMANDS}

        def run(fn):
            def go() -> None:
                try:
                    fn()
                    panel = getattr(e, "team_panel", None)
                    if panel is not None and panel.isVisible():
                        panel.refresh()
                except Exception:  # noqa: BLE001 - a Qt slot must not raise
                    pass
            return go

        def add(key: str, text: str = "") -> None:
            label, slot = cmd[key]
            if key == "resolve" and state["conflicts"]:
                label = f"Resolve conflicts ({state['conflicts']})…"
            menu.addAction(text or label, run(getattr(self, slot))).setEnabled(en[key])

        if repo is None:
            add("setup")
            add("join")
            return
        shared = bool(repo.remote)
        add("sync")
        add("undo_sync")
        menu.addSeparator()
        add("history")
        add("report")
        add("progress")
        add("review")
        menu.addSeparator()
        add("names", "Members…")
        add("member")
        if shared:
            add("photo")
        system = _platform.system()
        finder = ("Finder" if system == "Darwin" else "Explorer" if system == "Windows"
                  else "the file manager")
        if shared:
            path = Path(repo.remote)
            menu.addAction(f"Show the shared file in {finder}",
                           run(lambda: reveal_in_file_manager(path))).setEnabled(path.exists())
        mine = Path(repo.path)
        menu.addAction(f"Show my local folder in {finder}",
                       run(lambda: reveal_in_file_manager(mine))).setEnabled(mine.exists())
        add("settings")
        menu.addSeparator()
        add("export")
        menu.addSeparator()
        add("join")


# the Team page of the rail lives in its own module (it imports this one lazily)
from editbrowser.widgets.team_panel import TeamPanel  # noqa: E402,F401
