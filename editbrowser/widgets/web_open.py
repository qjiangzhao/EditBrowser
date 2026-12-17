"""File › Open genome from the web… and Add tracks from the web… (qian 2026-12-08:
a genome and tracks open from two separate windows).

Open genome takes one address: a FASTA / gzipped FASTA / 2bit file, an assembly hub
(its own genome, then its tracks to pick), a GenArk accession, or a UCSC Genome
Browser link with db= (its hubs' tracks are offered too). Add tracks takes any
number of addresses for the genome in front: track files, track hubs, UCSC links
with hubUrl=. What each kind of address does:

- a genome: a 2bit, or a FASTA / bgzip FASTA with its .fai (and .gzi) on the
  server, opens at once and is read in pieces like IGV and JBrowse do (see
  ``backends/web_genome``); a FASTA without an index, or a plain-gzip one, is
  downloaded once into the web cache. It opens as a new tab (with the tracks on
  the other lines);
- track files: BAM, bigWig, VCF (read in pieces through the cache, see
  ``backends/web_files``), GFF, BED, bedGraph, bigBed, … (downloaded whole);
- a UCSC track hub or assembly hub (``hub.txt``), or a GenArk accession: its tracks
  are listed to pick from (what cannot be shown is greyed, with the reason);
- a UCSC Genome Browser link (``hgTracks?db=…``): its genome, its hubs, its place.

Paste (⌘V / Ctrl+V over the tracks) or drop links from a web browser to open the
same window with them filled in. Nothing here waits on the network in the window
thread: addresses are read, and genomes downloaded, by a worker with a progress
window; tracks then load through the browser's usual track loader.
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

from PySide6.QtCore import QEvent, QEventLoop, QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QFont, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTextEdit,
    QWidget,
)

from editbrowser.backends import track_hubs as th
from editbrowser.backends import web_files as wf
from editbrowser.backends import ucsc_session as us
from editbrowser.backends import web_genome as wg
from editbrowser.backends import web_sessions as wsx
from editbrowser.widgets.dialogs import Dialog, ProgressDialog

RECENT_KEY = "web/recent_addresses"
LIMIT_KEY = "web/cache_limit_gb"
MAX_RECENT = 20
TICK_MAX = 20            # hub tracks ticked at first, at most

GENOME = "genome"
TRACKS = "tracks"
GENOME_KEY = "web/recent_genome_addresses"
PLACEHOLDER = {
    GENOME: "Paste a web address (https://…), GenArk accession, UCSC link or file path",
    TRACKS: ("Paste track addresses, one a line: BAM, bigWig, VCF, GFF, BED, bigBed, "
             "a hub.txt or a UCSC link"),
}


# --------------------------------------------------------------------------- settings


def _recent_key(mode: str) -> str:
    return GENOME_KEY if mode == GENOME else RECENT_KEY


def recent_addresses(mode: str = TRACKS) -> list[str]:
    try:
        got = json.loads(QSettings().value(_recent_key(mode), "[]") or "[]")
    except (TypeError, ValueError):
        got = []
    return [str(x) for x in got if isinstance(x, str)][:MAX_RECENT]


def remember_addresses(lines: list[str], mode: str = TRACKS) -> None:
    keep = list(dict.fromkeys([*lines, *recent_addresses(mode)]))[:MAX_RECENT]
    QSettings().setValue(_recent_key(mode), json.dumps(keep))


def apply_saved_limit() -> None:
    try:
        gb = float(QSettings().value(LIMIT_KEY, wf.DEFAULT_LIMIT / 1024 ** 3))
    except (TypeError, ValueError):
        gb = wf.DEFAULT_LIMIT / 1024 ** 3
    wf.set_cache_limit(int(gb * 1024 ** 3))


def addresses_in(text: str) -> list[str]:
    """Web addresses (and GenArk accessions) in pasted or dropped text, in order."""
    out = []
    # spaces, quotes, angle brackets; and a comma right before another address
    for raw in re.split(r"[\s<>\"']+|,(?=\s*(?:https?|s?ftp)://)", text or ""):
        t = raw.strip().rstrip(",;")
        if wf.is_url(t) or re.fullmatch(r"GC[AF]_\d{9}\.\d+", t):
            out.append(t)
    return list(dict.fromkeys(out))


# --------------------------------------------------------------------------- worker


class _Job(QThread):
    tick = Signal(str, float)
    done = Signal(object, str)

    def __init__(self, fn, parent=None) -> None:
        super().__init__(parent)
        self._fn = fn
        self.cancelled = False

    def run(self) -> None:
        try:
            got = self._fn(lambda s, f: self.tick.emit(str(s), float(f)),
                           lambda: self.cancelled)
            self.done.emit(got, "")
        except Exception as exc:  # noqa: BLE001 - shown to the user
            self.done.emit(None, str(exc) or type(exc).__name__)


def run_with_progress(parent: QWidget | None, title: str, heading: str, fn, on_done) -> None:
    """``fn(progress, cancel)`` on a worker, with the progress window; then
    ``on_done(result, error)`` in the window thread."""
    dlg = ProgressDialog(parent, title, heading)
    job = _Job(fn, parent)

    def tick(status: str, frac: float) -> None:
        if dlg._canceled:  # noqa: SLF001
            job.cancelled = True
            return
        dlg.set_status(status)
        dlg.set_fraction(frac)

    def finished(result, error: str) -> None:
        dlg.close()
        dlg.deleteLater()
        if job.cancelled or error == "Cancelled.":
            return
        try:
            on_done(result, error)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            QMessageBox.warning(parent, title, f"Something went wrong.\n\n{exc}")

    dlg._cancel_btn.clicked.connect(lambda: setattr(job, "cancelled", True))  # noqa: SLF001
    job.tick.connect(tick)
    job.done.connect(finished)
    job.finished.connect(job.deleteLater)
    _jobs.append(job)
    job.finished.connect(lambda: _jobs.remove(job) if job in _jobs else None)
    dlg.show()
    job.start()


_jobs: list = []


# --------------------------------------------------------------------------- plan


log = logging.getLogger(__name__)


class Plan:
    """What the addresses ask for, worked out by the worker."""

    def __init__(self) -> None:
        self.genome_url = ""             # a genome to download and open
        self.genome_label = ""
        self.position = ""
        self.tracks: list[tuple[str, dict]] = []      # (address, settings)
        self.hubs: list[tuple[th.Hub, th.HubGenome]] = []
        self.notes: list[str] = []
        self.session_name = ""
        self.mode = TRACKS
        self.hub_ticked: set[str] | None = None     # tracks ticked in the hub picker


def _genome_for_db(db: str, progress, cancel) -> str:
    """A UCSC assembly's sequence: the 2bit when this app reads 2bit, else FASTA."""
    urls = th.ucsc_genome_urls(db)
    if not _twobit_supported():
        urls = urls[1:] + urls[:1]
    last = ""
    for u in urls:
        if cancel():
            raise wf.WebError("Cancelled.")
        try:
            info = wf.probe(u)
        except wf.WebError as exc:
            last = str(exc)
            if exc.kind in wf.CONNECTION_KINDS:
                raise                    # no network, or a certificate problem: say so
            continue
        if info.get("size"):
            if u.endswith(".2bit") and not _twobit_supported():
                continue
            return u
    raise wf.WebError(f"No genome sequence found on the UCSC server for {db}."
                      + (f" ({last})" if last else ""))


def _twobit_supported() -> bool:
    try:
        from editbrowser.backends import seq_files  # noqa: F401 - 2bit reader

        return hasattr(seq_files, "TWOBIT_SUFFIXES")
    except Exception:  # noqa: BLE001
        return False


def _hub_genome_choice(hub: th.Hub, db: str, current: str) -> th.HubGenome:
    """The hub genome for a UCSC db, else one named like the open genome, else the
    first one."""
    for want in (db, current):
        if want:
            for g in hub.genomes:
                if g.name == want or g.name.lower() == want.lower():
                    return g
    return hub.genomes[0]


USE_TRACKS = "This is a track file: add it with Tracks › Add tracks from the web…."
USE_GENOME = "This is a genome: open it with File › Open from the web…."


def _address_and_name(line: str) -> tuple[str, str]:
    """"<address>  <name>" (as in a Common genomes card's Tracks box) -> both; a
    line that is only an address (or a path with spaces) -> (line, "")."""
    parts = (line or "").strip().split(None, 1)
    if len(parts) == 2 and wf.is_url(parts[0]) and not addresses_in(parts[1]):
        return parts[0], parts[1].strip()
    return (line or "").strip(), ""


def _api_track_name(url: str) -> str:
    """The track name of a UCSC database table address (getData/track?…track=est),
    so a pasted one is not named "track"; "" for any other address."""
    import urllib.parse

    if "api.genome.ucsc.edu/getData/" not in url:
        return ""
    q = urllib.parse.urlsplit(url).query.replace(";", "&")
    return (urllib.parse.parse_qs(q).get("track") or [""])[0]


def resolve(lines: list[str], current_genome: str, progress, cancel,
            mode: str = TRACKS) -> Plan:
    """Read each address (hubs and trackDb files are fetched, small). ``mode``
    GENOME: one genome (and its hub's tracks); TRACKS: tracks for the open genome."""
    plan = Plan()
    plan.mode = mode
    n = max(1, len(lines))
    for i, line in enumerate(lines):
        if cancel():
            raise wf.WebError("Cancelled.")
        progress(f"Reading {wf.url_name(line) if wf.is_url(line) else line}", i / n)
        settings_file = _ucsc_settings_file(line)
        if settings_file is not None:           # UCSC settings saved from its browser
            try:
                text = settings_file.read_text(encoding="utf-8", errors="replace")
                _add_ucsc_session(plan, us.parse_settings(text), settings_file.stem,
                                  line, mode, progress, cancel)
            except wf.WebError as exc:
                if str(exc) == "Cancelled.":
                    raise
                plan.notes.append(f"{line}\n{exc}")
            except Exception as exc:  # noqa: BLE001
                plan.notes.append(f"{line}\n{exc or type(exc).__name__}")
            continue
        line, name = _address_and_name(line)
        link = th.parse_link(line)
        try:
            if link.kind == "genome" and mode == TRACKS:
                plan.notes.append(f"{line}\n{USE_GENOME}")
            elif link.kind == "track" and mode == GENOME:
                plan.notes.append(f"{line}\n{USE_TRACKS}")
            elif link.kind == "genome":
                if link.url.lower().endswith(".2bit") and not _twobit_supported():
                    plan.notes.append(f"{wf.url_name(link.url)}: 2bit genomes are not read "
                                      "yet; use the FASTA (.fa.gz) of the same genome.")
                    continue
                plan.genome_url = link.url
                plan.genome_label = wf.url_name(link.url)
            elif link.kind == "track":
                name = name or _api_track_name(link.url)
                plan.tracks.append((link.url, {"label": name} if name else {}))
            elif link.kind == "session" and us.session_ref(link.url) is not None:
                ref = us.session_ref(link.url)
                parts = us.parse_settings(us.fetch_settings(ref, progress, cancel), ref.host)
                _add_ucsc_session(plan, parts, ref.label, line, mode, progress, cancel)
            elif link.kind in ("session", "unknown"):
                plan.notes.append(f"{line}\n{link.note or 'Not a file this app can open.'}")
            elif link.kind == "hub":
                hub = th.read_hub(link.url)
                g = _hub_genome_choice(hub, "", current_genome)
                if mode == GENOME and not any(x.assembly_hub for x in hub.genomes):
                    plan.notes.append(
                        f"{line}\nThis hub has tracks for UCSC genomes ("
                        + ", ".join(x.name for x in hub.genomes[:6]) + ") but no genome "
                        "of its own. Open the genome first (a UCSC link with db=, or its "
                        "FASTA), then add the hub with Tracks › Add tracks from the web….")
                    continue
                if mode == GENOME and not g.assembly_hub:
                    g = next(x for x in hub.genomes if x.assembly_hub)
                th.load_tracks(g)
                plan.hubs.append((hub, g))
            elif link.kind == "ucsc":
                plan.position = link.position or plan.position
                hubs = []
                for hu in link.hubs:
                    hub = th.read_hub(hu)
                    g = _hub_genome_choice(hub, link.db, current_genome)
                    th.load_tracks(g)
                    hubs.append((hub, g))
                plan.hubs.extend(hubs)
                if mode == TRACKS:
                    if not hubs:
                        plan.notes.append(f"{line}\nThis link has no track hub (hubUrl=). "
                                          "To open its genome, use File › Open from "
                                          "the web….")
                    continue
                assembly = any(g.assembly_hub for _h, g in hubs)
                if not assembly and link.db:
                    plan.genome_url = _genome_for_db(link.db, progress, cancel)
                    plan.genome_label = link.db
        except wf.WebError as exc:
            if str(exc) == "Cancelled.":
                raise
            plan.notes.append(f"{line}\n{exc}")
        except Exception as exc:  # noqa: BLE001 - one bad address never stops the rest
            plan.notes.append(f"{line}\n{exc or type(exc).__name__}")
    progress("Done", 1.0)
    return plan


def _hub_track_settings(t) -> dict:
    st = {"label": t.label or t.name}
    if t.color_hex() and t.kind == "bigwig":
        st["color"] = t.color_hex()
    win = getattr(t, "windowing", "")
    if t.kind == "bigwig" and win:
        # the hub's windowingFunction: "mean" (and "mean+whiskers") as a mean,
        # "maximum" as the highest value under each column
        st["summary"] = "mean" if win.startswith("mean") else "max"
    if t.index_url:
        st["index_url"] = t.index_url
    return st


def _ucsc_settings_file(line: str) -> Path | None:
    """A file on this computer holding UCSC browser settings (My Sessions › Save
    settings to a local file), else None."""
    t = line.strip().strip("\"'")
    if not t or wf.is_url(t):
        return None
    try:
        p = Path(t).expanduser()
        if not p.is_file() or p.stat().st_size > 64 * 1024 ** 2:
            return None
        with open(p, "rb") as fh:
            head = fh.read(256 * 1024)
        if head[:2] == b"\x1f\x8b":
            return None
        return p if us.looks_like_settings(head.decode("utf-8", "replace")) else None
    except OSError:
        return None


def is_ucsc_session_file(path) -> bool:
    """A UCSC session saved to this computer (My Sessions › Save settings to a
    local file)."""
    return _ucsc_settings_file(str(path)) is not None


def open_ucsc_session_file(parent: QWidget | None, path) -> None:
    """Open Session… (or a dropped file) on a UCSC session file: its genome, place
    and tracks, as Open genome from the web does with it."""
    win = _window_of(parent)
    line = str(Path(path))
    current = _current_genome_name(win)
    run_with_progress(win or parent, _title(GENOME), "Reading the UCSC session",
                      lambda p, c: resolve([line], current, p, c, GENOME),
                      lambda plan, err: _after_resolve(win or parent, plan, err))


USE_SESSION = "This is a UCSC session: open it with File › Open from the web…."
SKIPPED_NOTE = ("These tracks of the UCSC session could not come over (they are kept "
                "only in UCSC's own database, or are not data files):")


def _add_ucsc_session(plan: Plan, parts, name: str, line: str, mode: str,
                      progress, cancel) -> None:
    """A UCSC session's genome, place and tracks, into ``plan`` (ucsc_session.py)."""
    if mode == TRACKS:
        plan.notes.append(f"{line}\n{USE_SESSION}")
        return
    plan.position = parts.position or plan.position
    plan.session_name = name
    skipped: list[str] = []
    have: set[str] = set()

    def add(url: str, st: dict) -> None:
        if url not in have:
            have.add(url)
            plan.tracks.append((url, st))

    gname = us.hub_genome_name(parts.db)
    assembly = None
    n = max(1, len(parts.hubs))
    for k, (hid, url) in enumerate(parts.hubs.items()):
        if cancel():
            raise wf.WebError("Cancelled.")
        progress(f"Reading the hub {wf.url_name(url)}", 0.5 + 0.3 * k / n)
        wanted = set(parts.hub_tracks.get(hid, []))
        try:
            hub = th.read_hub(url)
            g = _hub_genome_choice(hub, gname, "")
            th.load_tracks(g)
        except Exception as exc:  # noqa: BLE001 - one hub never stops the rest
            skipped.append(f"the hub {url} ({exc})")
            continue
        if g.assembly_hub and g.name == gname:
            assembly = g
        for t in g.all_tracks():
            if t.name not in wanted:
                continue
            if t.is_container:           # a composite switched on: its shown parts
                stack = list(t.children)
                while stack:
                    c = stack.pop(0)
                    stack.extend(c.children)
                    if c.url and c.visible and c.supported:
                        add(c.url, _hub_track_settings(c))
            elif t.url and t.supported:
                add(t.url, _hub_track_settings(t))
            elif t.url:
                skipped.append(t.label or t.name)
    if assembly is not None:
        plan.genome_url = assembly.twobit_url
        if not _twobit_supported():
            plan.genome_url = re.sub(r"\.2bit$", ".fa.gz", assembly.twobit_url)
        plan.genome_label = assembly.name
        plan.position = plan.position or assembly.default_pos
    else:
        plan.genome_url = _genome_for_db(gname, progress, cancel)
        plan.genome_label = gname
    progress("Finding UCSC's own tracks as files", 0.85)
    for tname in parts.native:
        if cancel():
            raise wf.WebError("Cancelled.")
        found = False
        for url, label in us.native_track_files(gname, tname):
            try:
                if wf.probe(url).get("size"):
                    add(url, {"label": label})
                    found = True
                    break
            except wf.WebError:
                continue
        if not found:
            skipped.append(tname)
    custom, sk = us.custom_tracks(parts)
    for url, st in custom:
        add(url, st)
    skipped += sk
    if skipped:
        shown = ", ".join(skipped[:40]) + (f" and {len(skipped) - 40} more"
                                           if len(skipped) > 40 else "")
        plan.notes.append(f"{name}\n{SKIPPED_NOTE} {shown}.")


# --------------------------------------------------------------------------- windows


class _LinkCard(QWidget):
    """The side panel's link card (Online tracks) for Open from the web: the
    genome file, "On this computer, not linked", a line on why, and Link to an
    online genome… (web_open.link_genome). Hidden for a web genome or a linked
    one."""

    changed = Signal()

    def __init__(self, dlg) -> None:
        from PySide6.QtWidgets import QFrame, QLabel, QVBoxLayout

        from editbrowser.widgets.genome_navigator import rail_button_qss

        super().__init__(dlg)
        self.dlg = dlg
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        frame = QFrame(self)
        frame.setObjectName("onlineLinkCard")
        pal = self.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        fill = win.lighter(118 if dark else 104).name()
        edge = (win.lighter(150) if dark else win.darker(115)).name()
        frame.setStyleSheet(
            f"QFrame#onlineLinkCard {{ background: {fill}; border: 1px solid {edge};"
            " border-radius: 8px; }"
            "QFrame#onlineLinkCard QLabel { background: transparent; border: none; }")
        card = QVBoxLayout(frame)
        card.setContentsMargins(10, 8, 10, 9)
        card.setSpacing(3)
        self.name = QLabel("", frame)
        f = self.name.font()
        f.setBold(True)
        self.name.setFont(f)
        card.addWidget(self.name)
        self.state = QLabel("On this computer, not linked", frame)
        self.state.setStyleSheet("color: palette(placeholder-text);")
        card.addWidget(self.state)
        self.text = QLabel("Link it to the same genome online to add UCSC tracks for "
                           "it.", frame)
        self.text.setWordWrap(True)
        self.text.setStyleSheet("color: palette(placeholder-text);")
        card.addWidget(self.text)
        card.addSpacing(4)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        self.btn = QPushButton("Link to an online genome…", frame)
        self.btn.setObjectName("railButton")
        self.btn.setStyleSheet(rail_button_qss("railButton", "QPushButton"))
        self.btn.setFixedHeight(24)
        self.btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.btn.setToolTip("Pick the genome online (UCSC, GenArk) that this file is; "
                            "its sequence names and lengths are checked")
        self.btn.clicked.connect(self._link)
        row.addWidget(self.btn)
        row.addStretch(1)
        card.addLayout(row)
        lay.addWidget(frame)
        self.hide()

    def _panel(self):
        win = _window_of(self.dlg.parent())
        return win, getattr(win, "panel", None)

    def reference(self) -> str:
        """The genome file on this computer, "" for a web genome or none."""
        win, panel = self._panel()
        if panel is None or genome_web_url(win):
            return ""
        sess = getattr(panel, "_session", None) or {}
        return str(sess.get("reference") or "")

    def refresh(self) -> None:
        from editbrowser.backends import genome_links as gl

        ref = self.reference()
        show = bool(ref) and not gl.key_for(ref)
        if show:
            self.name.setText(Path(ref).name)
            self.name.setToolTip(ref)
        self.setVisible(show)

    def _link(self) -> None:
        try:
            _win, panel = self._panel()
            if panel is not None:
                link_genome(panel)
            self.changed.emit()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Link card")


def _refit_window(w: QWidget) -> None:
    try:
        win = w.window()
        if win.isVisible():
            (getattr(win, "_refit", None) or getattr(win, "fit", win.adjustSize))()
    except RuntimeError:                     # deleted meanwhile
        pass


def _tiles_scroll(tiles, parent) -> QWidget:
    """The Common genomes cards, at most ``tiles.MAX_ROWS`` lines high; more lines
    scroll (qian 2026-12-17)."""
    from PySide6.QtWidgets import QFrame, QScrollArea

    area = QScrollArea(parent)
    area.setFrameShape(QFrame.Shape.NoFrame)
    area.setWidgetResizable(True)
    area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    area.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
    area.setStyleSheet("QScrollArea { background: transparent; }")
    area.setWidget(tiles)
    area.viewport().setAutoFillBackground(False)
    tiles.setAutoFillBackground(False)

    def fit() -> None:
        try:
            h = tiles.height_for_rows(tiles.MAX_ROWS)
            area.setFixedHeight(h)
            bar = area.verticalScrollBar().sizeHint().width()
            extra = bar if tiles.lines() > tiles.MAX_ROWS else 0
            area.setMinimumWidth(tiles.minimumWidth() + extra)
        except RuntimeError:                 # deleted meanwhile
            pass

    def refit() -> None:
        # new cards are shown on the next turn of the event loop (Qt shows a
        # widget added to a layout later), so measure again then; measured at
        # once they count as hidden and the area shrank to a sliver (qian
        # 2026-12-17, after adding a card)
        fit()
        QTimer.singleShot(0, fit)
        QTimer.singleShot(0, lambda: _refit_window(area))

    tiles.reloaded.connect(refit)
    fit()
    return area


class OpenFromWebDialog(Dialog):
    """One window, two tabs (qian 2026-12-17): Genome (one genome) and Tracks (track
    files and hubs for the genome in front). Each tab has a Public part and a
    Private part (your own server, sftp_login.add_server_section). ``mode`` is the
    tab in front; the per-tab boxes (``edit``, ``recent``, ``tiles``…) are those of
    the tab in front."""

    def __init__(self, parent: QWidget | None, text: str = "", mode: str = TRACKS,
                 genome_open: bool = True) -> None:
        from PySide6.QtWidgets import QStackedWidget, QVBoxLayout

        from editbrowser.widgets import rail_style as rs
        from editbrowser.widgets import sftp_login

        super().__init__(parent, "Open from the web", width=620)
        self.genome_open = genome_open
        self.pages: dict[str, dict] = {}
        self.tabs = rs.Segmented(["Genome", "Tracks"], self)
        self.tabs.setFixedWidth(220)
        trow = QHBoxLayout()
        trow.setContentsMargins(0, 0, 0, 4)
        trow.addWidget(self.tabs)
        trow.addStretch(1)
        self.body.addLayout(trow)
        self.stack = QStackedWidget(self)
        self.body.addWidget(self.stack, 1)
        outer = self.body
        for m in (GENOME, TRACKS):
            page = QWidget(self.stack)
            lay = QVBoxLayout(page)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.setSpacing(outer.spacing())
            self.body = lay                   # the builders add to this tab
            self.mode = m
            for k in ("edit", "recent", "recent_btn", "tiles", "common", "picked",
                      "finder", "server_combo", "_addr_at"):
                if hasattr(self, k):
                    delattr(self, k)
            self._build(m, text if m == mode else "")
            sftp_login.add_server_section(self)
            lay.addStretch(1)
            self.pages[m] = {k: getattr(self, k) for k in
                             ("edit", "recent", "recent_btn", "tiles", "server_combo")
                             if hasattr(self, k)}
            self.pages[m]["page"] = page
            self.stack.addWidget(page)
        self.body = outer
        self.common = None
        self.picked = None
        self.finder = None
        self.no_genome = self.hint("Open a genome first (Genome tab), then add tracks "
                                   "to it.")
        self.button("Cache…", lambda: WebCacheDialog(self).exec(), left=True)
        self.button("Cancel", self.reject)
        self.open_btn = self.button("Open", self.accept, default=True)
        self.tabs.changed.connect(lambda i: self.set_mode((GENOME, TRACKS)[i]))
        self.set_mode(mode)

    def set_mode(self, mode: str) -> None:
        """Bring the tab of ``mode`` to the front."""
        from PySide6.QtWidgets import QSizePolicy

        try:
            self.mode = mode
            for m, page in self.pages.items():
                pol = QSizePolicy.Policy.Preferred if m == mode else QSizePolicy.Policy.Ignored
                page["page"].setSizePolicy(pol, pol)
                for k, w in page.items():
                    if m == mode and k != "page":
                        setattr(self, k, w)
            self.stack.setCurrentWidget(self.pages[mode]["page"])
            self.tabs.set_current(0 if mode == GENOME else 1)
            self.open_btn.setText("Open" if mode == GENOME else "Add")
            blocked = mode == TRACKS and not self.genome_open
            self.open_btn.setEnabled(not blocked)
            self.no_genome.setVisible(blocked)
            self.edit.setFocus()
            lay = self.layout()
            if lay is not None:
                lay.invalidate()
                lay.activate()
            if self.isVisible():
                self._refit()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Open from the web tab")

    def _build(self, mode: str, text: str) -> None:
        if mode == GENOME:
            self.edit = QLineEdit(self)
            self.edit.setPlaceholderText(PLACEHOLDER[GENOME])
            self.edit.setClearButtonEnabled(True)
            self.edit.setText(text.strip().splitlines()[0] if text.strip() else "")
            # one click opens a model organism with its genes (common_genomes.py)
            from editbrowser.widgets.common_genomes import GenomeTiles

            self.common = None
            self.picked = None
            self.finder = None
            head = self.heading("Common genomes")
            # every UCSC and GenArk genome: the Browse online genomes window (qian
            # 2026-12-09: no search box here)
            # a grey button under the cards (qian 2026-12-11)
            from editbrowser.widgets.dialogs import footer_button

            browse = footer_button("Browse all genomes…", self, getattr(self, "c", None))
            browse.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)
            browse.setToolTip("All UCSC, GenArk and VGP genomes, by group, with "
                              "favourites (File › Browse online genomes…)")
            browse.clicked.connect(self._browse_all)
            self.tiles = GenomeTiles(self, address=lambda: self.edit.text())
            # heading row: Common genomes, Edit list right after it (qian 2026-12-11)
            self.tiles.edit_outside = True
            self.tiles.reload()
            i = self.body.indexOf(head)
            if i >= 0:
                self.body.takeAt(i)
                row = QHBoxLayout()
                row.setContentsMargins(0, 0, 0, 0)
                row.setSpacing(10)
                row.addWidget(head, 0, Qt.AlignmentFlag.AlignBottom)
                row.addWidget(self.tiles.edit_btn, 0, Qt.AlignmentFlag.AlignBottom)
                row.addStretch(1)
                self.body.insertLayout(i, row)
            self.tiles.chosen.connect(self._choose_common)
            self.body.addWidget(_tiles_scroll(self.tiles, self))
            brow = QHBoxLayout()
            brow.setContentsMargins(0, 2, 0, 0)
            brow.addWidget(browse)
            brow.addStretch(1)
            self.body.addLayout(brow)
            # the address box serves the web and your server alike, so it sits
            # below both parts (qian 2026-12-17); add_server_section puts Private
            # in at _addr_at
            self._addr_at = self.body.count()
            self.heading("Address (web or your server)")
        else:
            # Public: UCSC's tracks for this genome, as Browse all genomes… on the
            # Genome tab
            from editbrowser.widgets.dialogs import footer_button

            online = footer_button("Browse online tracks…", self, getattr(self, "c", None))
            online.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)
            online.setToolTip("UCSC's tracks for the genome in front (Tracks › Browse "
                              "online tracks…)")
            online.clicked.connect(self._browse_tracks)
            self.online_btn = online
            brow = QHBoxLayout()
            brow.setContentsMargins(0, 0, 0, 0)
            brow.addWidget(online)
            brow.addStretch(1)
            # a genome file not linked to its assembly online: the link card of the
            # side panel's Online tracks instead (qian 2026-12-17)
            self.link_card = _LinkCard(self)
            self.body.addWidget(self.link_card)
            self.body.addLayout(brow)
            self.link_card.changed.connect(self._show_online_part)
            self._show_online_part()
            self._addr_at = self.body.count()
            self.heading("Addresses (web or your server)")
            self.edit = QPlainTextEdit(self)
            self.edit.setPlaceholderText(PLACEHOLDER[TRACKS])
            self.edit.setMinimumHeight(110)
            self.edit.setPlainText(text)
        self.body.addWidget(self.edit)
        recent = recent_addresses(mode)
        if recent:
            # hidden until asked for (qian 2026-12-10): a grey button shows the list
            from editbrowser.widgets.genome_navigator import rail_button_qss

            self.recent_btn = QPushButton(f"Recent ({len(recent)})", self)
            self.recent_btn.setObjectName("recentBtn")
            self.recent_btn.setStyleSheet(rail_button_qss("recentBtn", "QPushButton"))
            self.recent_btn.setFixedHeight(24)
            self.recent_btn.setCursor(Qt.CursorShape.PointingHandCursor)
            self.recent_btn.setToolTip("The addresses you opened before")
            self.recent_btn.clicked.connect(self._toggle_recent)
            brow = QHBoxLayout()
            brow.setContentsMargins(0, 0, 0, 0)
            brow.addWidget(self.recent_btn)
            brow.addStretch(1)
            self.body.addLayout(brow)
            self.recent = QListWidget(self)
            self.recent.setMaximumHeight(min(140, 22 * len(recent) + 6))
            self.recent.setTextElideMode(Qt.TextElideMode.ElideMiddle)
            self.recent.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            if mode != GENOME:
                # several at once: Shift / Cmd-click, then Add adds them all
                self.recent.setSelectionMode(QListWidget.SelectionMode.ExtendedSelection)
            for r in recent:
                it = QListWidgetItem(r)
                it.setToolTip(r + ("\n\nDouble-click to use it" if mode == GENOME
                                   else "\n\nSelect several with Shift or ⌘-click; Add "
                                        "adds them with the addresses above"))
                self.recent.addItem(it)
            self.recent.itemDoubleClicked.connect(self._add_recent)
            self.body.addWidget(self.recent)
            self.recent.hide()
        if mode == GENOME:
            # the placeholder says what to paste; the detail is a hover card (qian
            # 2026-12-11: little text)
            examples = GENOME_EXAMPLES
        else:
            examples = ("Track files, track hubs (hub.txt) and UCSC links with "
                        "hubUrl=.\n\nPaste several addresses to add them together; one "
                        "that fails does not stop the others.\nBAM, bigWig, VCF, "
                        "bigBed and indexed GFF or BED files are read in pieces; "
                        "other files are downloaded once.")
        # rounded like the app's other fields (qian 2026-12-17: "not modern")
        from editbrowser.widgets import rail_style as rs

        self.edit.setObjectName("addressBox")
        kind = "QLineEdit" if mode == GENOME else "QPlainTextEdit"
        pad = "0px 8px" if mode == GENOME else "4px 4px"
        self.edit.setStyleSheet(
            f"{kind}#addressBox {{ border: 1px solid palette(mid); border-radius: 6px;"
            f" padding: {pad}; background: palette(base); }}"
            f"{kind}#addressBox:focus {{ border-color: {rs.ACCENT}; }}")
        if mode == GENOME:
            # as tall as the server drop-down and the buttons (qian 2026-12-17)
            self.edit.setFixedHeight(24)
        # hover: the whole address once one is in, the examples while empty (qian
        # 2026-12-17)
        edit = self.edit

        def tip(_t=None, edit=edit, examples=examples) -> None:
            try:
                text = (edit.text() if isinstance(edit, QLineEdit)
                        else edit.toPlainText()).strip()
                edit.setToolTip(text or examples)
            except RuntimeError:             # deleted meanwhile
                pass

        edit.textChanged.connect(tip)
        tip()

    def _show_online_part(self) -> None:
        """Tracks tab, Public: the link card while the genome file is not linked,
        else Browse online tracks…."""
        try:
            card = getattr(self, "link_card", None)
            if card is None:
                return
            card.refresh()
            self.online_btn.setVisible(card.isHidden())
            if self.isVisible():
                self._refit()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Link card")

    def _browse_tracks(self) -> None:
        """Close this window and open Browse online tracks."""
        try:
            win = _window_of(self.parent())
            self.reject()
            QTimer.singleShot(0, lambda: available_tracks(win))
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Browse online tracks")

    def _choose_common(self, genome) -> None:
        self.common = genome
        self.accept()

    def _choose_found(self, entry) -> None:
        self.picked = entry
        self.accept()

    def _browse_all(self) -> None:
        from editbrowser.widgets.genome_finder import AvailableGenomesDialog

        d = AvailableGenomesDialog(self)
        if d.exec() == Dialog.DialogCode.Accepted and d.picked is not None:
            self._choose_found(d.picked)
        else:
            self.tiles.reload()          # a card may have been added

    def _put_beside(self, label: QWidget, widget: QWidget) -> None:
        """``widget`` at the right end of the row of heading ``label``."""
        lay = self.body
        i = lay.indexOf(label)
        if i < 0:
            lay.addWidget(widget)
            return
        lay.takeAt(i)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(label, 1)
        row.addWidget(widget, 0, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignBottom)
        lay.insertLayout(i, row)

    def accept(self) -> None:  # noqa: D102 - Return in the search box opens its pick
        finder = getattr(self, "finder", None)
        if (finder is not None and self.picked is None and self.common is None
                and (finder.has_focus() or not self.edit.text().strip())):
            entry = finder.current()
            if entry is None and finder.has_focus():
                return                       # nothing found yet: stay open
            self.picked = entry
        super().accept()

    def _toggle_recent(self) -> None:
        try:
            show = self.recent.isHidden()
            self.recent.setVisible(show)
            n = self.recent.count()
            self.recent_btn.setText("Hide recent" if show else f"Recent ({n})")
            if not show:
                self.recent.clearSelection()     # hidden ones are not added
            self._refit()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Recent addresses")

    def _refit(self) -> None:
        """The height of what the tab in front shows: the page's own layout first,
        else a hidden list kept the window tall (qian 2026-12-17)."""
        page = self.pages.get(self.mode, {}).get("page") if hasattr(self, "pages") else None
        if page is not None and page.layout() is not None:
            page.layout().invalidate()
            page.layout().activate()
            page.updateGeometry()
        self.stack.updateGeometry()
        lay = self.layout()
        if lay is not None:
            lay.invalidate()
            lay.activate()
        self.fit()

    def _add_recent(self, item: QListWidgetItem) -> None:
        if self.mode == GENOME:
            self.edit.setText(item.text())
            return
        cur = self.edit.toPlainText().rstrip()
        self.edit.setPlainText((cur + "\n" if cur else "") + item.text())

    def lines(self) -> list[str]:
        text = self.edit.text() if self.mode == GENOME else self.edit.toPlainText()
        out = []
        for raw in text.splitlines():
            t = raw.strip()
            if not t or t.startswith("#"):
                continue
            # several links on one line (pasted with spaces or commas between them)
            found = addresses_in(t) if self.mode != GENOME else []
            out += found if len(found) > 1 else [t]
        if self.mode != GENOME and getattr(self, "recent", None) is not None:
            out += [it.text() for it in self.recent.selectedItems()]
        out = list(dict.fromkeys(out))
        return out[:1] if self.mode == GENOME else out


class HubTracksDialog(Dialog):
    """The tracks of one hub genome, to tick. Tracks this app cannot show are grey
    (their reason in the hover); the hub's own default tracks come ticked."""

    def __init__(self, parent, hub: th.Hub, genome: th.HubGenome, *,
                 genome_open: bool, mode: str = TRACKS, ticked: set | None = None,
                 title: str = "", action: str = "Add tracks") -> None:
        title = title or hub.label or hub.name or "Track hub"
        self._ticked = ticked          # tracks shown now (Available tracks), else None
        super().__init__(parent, title, subtitle=readable_subtitle(hub, genome), width=0)
        self.hub, self.genome = hub, genome
        from editbrowser.widgets.genome_finder import app_combo

        self.genome_box = app_combo(self)
        for g in hub.genomes:
            self.genome_box.addItem(f"{g.name}  {g.label}".strip(), g.name)
        self.genome_box.setCurrentIndex(max(0, [g.name for g in hub.genomes].index(genome.name)))
        self.genome_box.currentIndexChanged.connect(self._genome_changed)
        if len(hub.genomes) > 1:
            self.row("Genome", self.genome_box)
        else:
            self.genome_box.hide()       # not in the layout: it sat over the title
        self.open_genome = QCheckBox("Open the hub's genome (downloaded once)", self)
        self.body.addWidget(self.open_genome)
        from editbrowser.widgets.genome_navigator import _search_icon
        from editbrowser.widgets.track_tree import TrackTree

        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter tracks…")
        self.filter.setClearButtonEnabled(True)
        self.filter.addAction(_search_icon("#8a929c"), QLineEdit.ActionPosition.LeadingPosition)
        self.filter.textChanged.connect(self._apply_filter)
        self.body.addWidget(self.filter)
        self.tree = TrackTree(self, key=_file_key)
        self.tree.setMinimumWidth(520)
        self.tree.setStyleSheet(
            "QTreeWidget { background: palette(base); border: 1px solid palette(midlight);"
            " border-radius: 8px; outline: 0; padding: 4px; }")
        self.tree.toggled.connect(lambda _c: self._count())
        self.tree.itemExpanded.connect(lambda _i: self._fit_rows())
        self.tree.itemCollapsed.connect(lambda _i: self._fit_rows())
        from PySide6.QtWidgets import QHBoxLayout

        from editbrowser.widgets.track_tree import sort_button

        sort_row = QHBoxLayout()
        sort_row.setContentsMargins(0, 0, 0, 0)
        sort_row.addStretch(1)
        small = QFont(self.font())
        small.setPointSizeF(max(8.0, (small.pointSizeF() or 12.0) - 1.0))
        self.sort_btn = sort_button(self, self.tree, "#8a929c", small, after=self._sorted)
        sort_row.addWidget(self.sort_btn)
        self.body.addLayout(sort_row)
        self.body.addWidget(self.tree, 1)
        self.count = self.hint("")
        self.button("Cancel", self.reject)
        self.button(action, self.accept, default=True)
        self._genome_open_default = genome_open
        self._mode = mode
        self._fill()

    def _genome_changed(self, i: int) -> None:
        g = self.hub.genomes[i]
        if not g.tracks:
            try:
                th.load_tracks(g)     # a small file; a hub with several genomes
            except wf.WebError as exc:
                QMessageBox.warning(self, "Track hub", f"Cannot read the tracks of "
                                    f"{g.name}.\n\n{exc}")
                return
        self.genome = g
        self._fill()

    def _fill(self) -> None:
        g = self.genome
        # Open genome: the hub's genome always opens (no box); Add tracks: never
        self.open_genome.setVisible(False)
        self.open_genome.setChecked(g.assembly_hub and self._mode == GENOME)
        ticked = None if self._ticked is None else {_file_key(u) for u in self._ticked}
        self.tree.fill(g, ticked, default_max=TICK_MAX)
        if self._ticked is None:
            # the groups holding ticked tracks open
            for k in range(self.tree.topLevelItemCount()):
                it = self.tree.topLevelItem(k)
                if self.tree.topLevelItemCount() <= 3 or _holds_ticked(it):
                    it.setExpanded(True)
        self._fit_rows()
        self._count()

    def _sorted(self) -> None:
        self.tree.apply_filter(self.filter.text())
        if not self.filter.text().strip():
            for k in range(self.tree.topLevelItemCount()):
                it = self.tree.topLevelItem(k)
                if self.tree.topLevelItemCount() <= 3 or _holds_ticked(it):
                    it.setExpanded(True)
        self._fit_rows()

    def _fit_rows(self) -> None:
        """The window as tall as its list, growing and shrinking as groups open and
        close (qian 2026-12-09), up to most of the screen; then the list scrolls.
        The top edge stays where it is. Several opens at once fit once."""
        t = getattr(self, "_fit_timer", None)
        if t is None:
            t = self._fit_timer = QTimer(self)
            t.setSingleShot(True)
            t.setInterval(0)
            t.timeout.connect(self._fit_window)
        t.start()

    def _layout_height(self) -> int:
        lay = self.layout()
        w = max(self.width(), self.minimumSizeHint().width())
        if lay.hasHeightForWidth():
            return int(lay.totalHeightForWidth(w))
        return int(lay.totalSizeHint().height())

    def showEvent(self, event) -> None:  # noqa: N802
        super().showEvent(event)
        if not getattr(self, "_shown_fit", False):
            self._shown_fit = True       # fit again at the width it opens with
            self._fit_rows()

    def _fit_window(self) -> None:
        try:
            lay = self.layout()
            if lay is None:
                return
            screen = self.screen() or QGuiApplication.primaryScreen()
            avail = screen.availableGeometry().height() if screen is not None else 900
            lay.invalidate()
            lay.activate()
            # the list's part of the hint is its height set last (minimum = maximum);
            # wrapped text measured at the window's own width (at a narrower one the
            # count line took several lines: the window opened too tall)
            others = max(0, self._layout_height() - self.tree.minimumHeight())
            most = max(200, int(avail * 0.85) - others)
            h = max(140, min(most, self.tree.rows_height(most) + 10))
            self.tree.setMinimumHeight(h)
            self.tree.setMaximumHeight(h)
            lay.invalidate()
            lay.activate()
            top = self.geometry().top()
            self.setMinimumHeight(0)
            self.resize(self.width(), self._layout_height())
            if self.isVisible() and self.geometry().top() != top:
                g = self.geometry()
                g.moveTop(top)
                self.setGeometry(g)
        except RuntimeError:          # the window is gone
            pass

    def _apply_filter(self, text: str) -> None:
        self.tree.apply_filter(text)
        self._fit_rows()
        self._count()

    def chosen(self) -> list[th.HubTrack]:
        return self.tree.chosen()

    def _count(self) -> None:
        n = len(self.tree.ticked_keys())
        self.count.setText(f"{n:,} of {self.tree.total:,} tracks ticked. Tracks that "
                           "are not supported are in the grey rows at the end.")


def _holds_ticked(it) -> bool:
    if it.childCount() == 0:
        return it.flags() & Qt.ItemFlag.ItemIsUserCheckable and \
            it.checkState(0) == Qt.CheckState.Checked
    return any(_holds_ticked(it.child(k)) for k in range(it.childCount()))


def readable_subtitle(hub, genome) -> str:
    """The hub's long name, readable: GenArk's "maize/Zea mays/GCF_902167145.1_Zm-B73-
    REFERENCE-NAM-5.0 genome assembly" becomes "Zea mays, Zm-B73-REFERENCE-NAM-5.0
    (GCF_902167145.1)"."""
    text = hub.long_label or ""
    if text.count("/") >= 2:
        parts = [x.strip() for x in text.split("/")]
        sci, last = parts[1], parts[-1]
        last = re.sub(r"\s+genome assembly$", "", last)
        m = re.match(r"(GC[AF]_\d+\.\d+)_(.+)", last)
        asm = f"{m.group(2)} ({m.group(1)})" if m else last
        return f"{sci}, {asm}" if sci else asm
    return text or genome.label or wf.url_name(hub.url)


class WebCacheDialog(Dialog):
    """Web cache: where it is, how much it holds, its limit, and Clear."""

    def __init__(self, parent) -> None:
        super().__init__(parent, "Web cache", subtitle=str(wf.cache_root()))
        use = wf.cache_usage()
        self.text(f"Track pieces: {wf._mb(use['tracks'])}\n"  # noqa: SLF001
                  f"Downloaded genomes: {wf._mb(use['genomes'])}")  # noqa: SLF001
        self.limit = QSpinBox(self)
        self.limit.setRange(1, 2000)
        self.limit.setSuffix(" GB")
        self.limit.setValue(max(1, int(round(wf.cache_limit() / 1024 ** 3))))
        self.row("Keep track pieces up to", self.limit)
        self.hint("Past the limit, the pieces used longest ago are removed.")
        self.limit.setToolTip("Removed pieces are fetched again when needed. Genomes "
                              "read in pieces count here; genomes downloaded whole stay "
                              "until you clear them.")
        self.button("Clear tracks", self._clear_tracks, left=True)
        self.button("Clear all", self._clear_all, left=True)
        self.button("Cancel", self.reject)
        self.button("Save", self._save, default=True)

    def _save(self) -> None:
        QSettings().setValue(LIMIT_KEY, self.limit.value())
        apply_saved_limit()
        wf.enforce_limit()
        self.accept()

    def _clear_tracks(self) -> None:
        if QMessageBox.question(self, "Web cache", "Remove all fetched track pieces?\n\n"
                                "Web tracks open now keep working; their pieces are "
                                "fetched again.") == QMessageBox.StandardButton.Yes:
            _clear(False)
            self.accept()

    def _clear_all(self) -> None:
        if QMessageBox.question(self, "Web cache", "Remove all fetched track pieces and "
                                "the downloaded genomes?\n\nGenomes from the web that are "
                                "open must be downloaded again next time."
                                ) == QMessageBox.StandardButton.Yes:
            _clear(True)
            self.accept()


def _clear(genomes: bool) -> None:
    """Drop data of every mirror (open ones keep their files, so readers stay valid)."""
    folder = wf.tracks_dir()
    if folder.is_dir():
        for meta in folder.glob("*/*.gbweb"):
            data = meta.with_name(meta.name[:-len(".gbweb")])
            m = wf.mirror_for(data)
            if m is not None:
                m.drop_data()
    if genomes:
        import shutil

        open_refs = set()
        for w in QApplication.topLevelWidgets():
            for t in (getattr(w, "genome_tabs", lambda: [])() or []):
                ref = getattr(t, "reference", None)
                if ref is not None:
                    open_refs.add(Path(ref).parent)
        g = wf.genomes_dir()
        if g.is_dir():
            for d in g.iterdir():
                if d not in open_refs:
                    shutil.rmtree(d, ignore_errors=True)


# --------------------------------------------------------------------------- flow


def _window_of(widget: QWidget | None):
    w = widget.window() if widget is not None else QApplication.activeWindow()
    return w if hasattr(w, "genomeRequested") else None


def _current_genome_name(win) -> str:
    if win is None or getattr(win, "blank", True):
        return ""
    ref = getattr(win, "reference", None)
    return Path(ref).name.split(".")[0] if ref else ""


def _title(mode: str) -> str:
    return "Open genome from the web" if mode == GENOME else "Add tracks from the web"


def guess_mode(win, text: str) -> str:
    """For pasted or dropped addresses: a genome when no genome is open or when
    the first one is a genome, an assembly or a UCSC link with db=; else tracks."""
    if not _current_genome_name(win):
        return GENOME
    lines = addresses_in(text)
    if not lines:
        return TRACKS
    k = th.parse_link(lines[0])
    if k.kind == "genome" or (k.kind == "ucsc" and not k.hubs) or (
            k.kind == "hub" and "/hubs/GC" in k.url):
        return GENOME
    return TRACKS


LAST_TAB_KEY = "web/last_tab"          # the tab the window was closed on


def open_from_web(parent: QWidget | None, text: str = "", mode: str | None = None) -> None:
    """The window for ``mode`` (GENOME or TRACKS; None: guessed from ``text``), then
    everything it asks for."""
    try:
        win = _window_of(parent)
        if mode is None and not addresses_in(text):
            # the top bar's globe: Genome at first, then the tab it was closed on
            # (qian 2026-12-17)
            mode = str(QSettings().value(LAST_TAB_KEY, GENOME) or GENOME)
            if mode not in (GENOME, TRACKS):
                mode = GENOME
        mode = mode or guess_mode(win, text)
        has_genome = bool(_current_genome_name(win))
        if mode == TRACKS and not has_genome:
            mode = GENOME                    # the Tracks tab tells why it is grey
        dlg = OpenFromWebDialog(win or parent, text, mode, genome_open=has_genome)
        ok = dlg.exec() == Dialog.DialogCode.Accepted
        QSettings().setValue(LAST_TAB_KEY, dlg.mode)
        if not ok:
            return
        mode = dlg.mode                       # the tab in front
        entry = getattr(dlg, "picked", None)
        if entry is not None:                     # found under All genomes
            open_found(win or parent, entry)
            return
        common = getattr(dlg, "common", None)
        if common is not None:                    # a Common genomes tile
            from editbrowser.widgets.common_genomes import needs_resolve, plan_for

            if not needs_resolve(common):
                # straight to the genome with the card's own tracks; more are added
                # from the Online side tab (qian 2026-12-11: no track picker here)
                _after_resolve(win or parent, plan_for(common), "")
                return
            # one the user added: an accession, hub or UCSC link is read first
            current = _current_genome_name(win)
            run_with_progress(win or parent, _title(GENOME), "Reading the address",
                              lambda p, c: _resolve_common(common, current, p, c),
                              lambda plan, err: _after_resolve(win or parent, plan, err))
            return
        lines = dlg.lines()
        if not lines:
            return
        local = _local_path(lines[0]) if mode == GENOME else None
        if local is not None:
            # a path on this computer: open it as File › Open genome… does (qian
            # 2026-12-11 asked whether the box takes local addresses)
            if not local.is_file():
                QMessageBox.information(win or parent, _title(GENOME),
                                        f"There is no file at {local}.")
            elif win is not None and hasattr(win, "genomeRequested"):
                win.genomeRequested.emit(local)
            return
        remember_addresses(lines, mode)
        current = _current_genome_name(win)
        run_with_progress(win or parent, _title(mode), "Reading the addresses",
                          lambda p, c: resolve(lines, current, p, c, mode),
                          lambda plan, err: _after_resolve(win or parent, plan, err))
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(parent, _title(mode or TRACKS),
                            f"Something went wrong.\n\n{exc}")


# hover card of the genome address box: one checked example of each kind (qian
# 2026-12-11 asked for examples)
GENOME_EXAMPLES = (
    "Examples:\n"
    "2bit file (UCSC's compact genome file, opens at once)\n"
    "    https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit\n"
    "FASTA file (downloaded once; with a .fai beside it, opens at once)\n"
    "    https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/sacCer3.fa.gz\n"
    "GenArk accession (NCBI assembly)\n"
    "    GCF_018294505.1\n"
    "Assembly hub (lists its tracks too)\n"
    "    https://hgdownload.soe.ucsc.edu/hubs/GCF/000/001/735/GCF_000001735.4/hub.txt\n"
    "UCSC Genome Browser link (opens at its place)\n"
    "    https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr17:7661779-7687538\n"
    "File on this computer (opens as File › Open genome… does)\n"
    "    ~/genomes/my_genome.fa\n"
    "File on a server you reach with ssh (a Host in ~/.ssh/config works)\n"
    "    sftp://myserver/~/genomes/my_genome.fa"
)


def _local_path(text: str) -> Path | None:
    """A path on this computer (/…, ~/…, C:\\…, file://…), else None."""
    t = (text or "").strip().strip("'\"")
    if t.lower().startswith("file://"):
        import urllib.parse

        rest = t[7:]
        if rest.lower().startswith("localhost/"):
            rest = rest[9:]
        if re.match(r"^/?[A-Za-z]:[\\/]", rest):
            # Windows: file:///C:/x or file://C:\x (urlsplit took "C:" for a host)
            t = urllib.parse.unquote(rest.lstrip("/"))
        else:
            t = urllib.parse.unquote(urllib.parse.urlsplit(t).path)
    elif wf.is_url(t) or not (t.startswith(("/", "~")) or re.match(r"^[A-Za-z]:[\\/]", t)):
        return None
    return Path(t).expanduser()


def _resolve_common(common, current: str, progress, cancel) -> Plan:
    """A user's Common genome whose address is not a genome file: read it as the
    Open genome window would, then add its own tracks and start place."""
    plan = resolve([common.genome_url], current, progress, cancel, GENOME)
    plan.tracks += [(u, {"label": lab} if lab else {}) for u, lab in common.tracks]
    plan.position = common.position or plan.position
    plan.session_name = plan.session_name or common.name
    return plan


def ask_try_again(parent, title: str, heading: str, error: str) -> bool:
    """A web read failed: the plain reason (no system words) and Try again / Close.
    True: try again."""
    q = QMessageBox.StandardButton
    got = QMessageBox.warning(parent, title, f"{heading}\n\n{error or 'Unknown error.'}",
                              q.Retry | q.Close, q.Retry)
    return got == q.Retry


def _file_key(url: str) -> str:
    """One key for a file of UCSC's download servers or their fast copy, whichever
    address names it; the address itself for any other."""
    import urllib.parse

    u = wf.as_url(url)
    parts = urllib.parse.urlsplit(u)
    host = (parts.hostname or "").lower()
    if host.startswith("api.") and parts.query:
        return u                         # a UCSC table: the query names it
    if host in wf.UCSC_HOSTS:
        return parts.path
    if u.startswith(wf.UCSC_FAST + "/"):
        return u[len(wf.UCSC_FAST):]
    return u


def _step(progress, text: str, lo: float, hi: float):
    """A worker's ``progress(text, fraction)`` for one step: 0..1 -> lo..hi."""
    return lambda f: progress(text, lo + (hi - lo) * f) if f >= 0 else None


def _card_with_tracks(common, progress, cancel) -> Plan:
    """A Common genomes card of a UCSC or GenArk genome, opened as one picked under
    Browse online genomes (qian 2026-12-09): every track UCSC has for it is
    offered, the card's own tracks ticked."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets.common_genomes import plan_for

    plan = plan_for(common)
    progress("Reading the list of tracks", 0.2)
    try:
        got = gc.tracks_for(common.genome_url, cancel=cancel,
                            progress=_step(progress, "Reading the list of tracks", 0.2, 0.95))
    except Exception as exc:  # noqa: BLE001 - the card's own tracks still open
        if str(exc) == "Cancelled.":
            raise
        log.warning("track list of %s: %s", common.genome_url, exc)
        got = None
    if not got:
        return plan
    hub, g = got
    hub.label = plan.genome_label or hub.label
    offered = {_file_key(t.url) for t in g.data_tracks()}
    mine = [u for u, _st in plan.tracks if _file_key(u) in offered]
    plan.tracks = [(u, st) for u, st in plan.tracks if _file_key(u) not in offered]
    plan.hubs.append((hub, g))
    plan.hub_ticked = {_file_key(u) for u in mine}
    progress("Done", 1.0)
    return plan


def open_found(win, entry) -> None:
    """Open a genome of the catalogue (All genomes, Available genomes)."""
    remember_addresses([entry.key], GENOME)
    current = _current_genome_name(_window_of(win) if win is not None else None)
    run_with_progress(win, _title(GENOME), f"Reading {entry.title()}",
                      lambda p, c: resolve_found(entry, current, p, c),
                      lambda plan, err: _after_resolve(win, plan, err))


def available_genomes(parent: QWidget | None) -> None:
    """File › Browse online genomes…: the table of every UCSC and GenArk genome."""
    try:
        from editbrowser.widgets.genome_finder import AvailableGenomesDialog

        win = _window_of(parent)
        d = AvailableGenomesDialog(win or parent)
        if d.exec() == Dialog.DialogCode.Accepted and d.picked is not None:
            open_found(win or parent, d.picked)
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(parent, "Browse online genomes", f"Something went wrong.\n\n{exc}")


def genome_web_url(win) -> str:
    """The web address of the genome in front ("" for a local genome)."""
    from editbrowser.backends import web_sessions as wsx_

    if win is None or getattr(win, "blank", True):
        return ""
    sess = getattr(win, "session", None)
    url = wsx_.genome_url_of(sess) if sess else ""
    ref = getattr(win, "reference", None)
    if not url and ref is not None and wf.is_web_path(ref):
        url = wf.url_of(ref) or ""
    return url


def _shown_urls(panel) -> dict[str, int]:
    """Web address -> index, for the tracks open in ``panel``."""
    out: dict[str, int] = {}
    for i, t in enumerate(panel.canvas.tracks):
        u = (getattr(t, "settings", {}) or {}).get("url") or ""
        if not u:
            try:
                u = wf.url_of(t.path) or ""
            except Exception:  # noqa: BLE001
                u = ""
        if u:
            out.setdefault(wf.as_url(u), i)
    return out


def available_tracks(parent: QWidget | None) -> None:
    """Tracks › Browse online tracks…: every track UCSC has for the genome in front (a
    UCSC or GenArk genome), grouped; ticked ones are shown, unticking hides them."""
    from editbrowser.backends import genome_catalog as gc

    win = _window_of(parent)
    try:
        url = genome_web_url(win) or _linked_url(win)
        if gc.genome_source(url) is None:
            QMessageBox.information(win or parent, "Browse online tracks",
                                    "Browse online tracks lists UCSC's tracks for a UCSC or "
                                    "GenArk genome. Link this genome file to its "
                                    "assembly first: Tracks › Link to an online "
                                    "genome….")
            return
        got, err = run_and_wait(win or parent, "Browse online tracks", "Reading the list of "
                                "tracks", lambda p, c: gc.tracks_for(
                                    url, cancel=c,
                                    progress=_step(p, "Reading the list of tracks",
                                                   0.05, 0.95)))
        if err or not got:
            if err != "Cancelled.":
                QMessageBox.warning(win or parent, "Browse online tracks",
                                    f"Could not read the list of tracks.\n\n{err}")
            return
        hub, g = got
        panel = win.panel
        shown = _shown_urls(panel)
        offered = {t.url for t in g.data_tracks()}
        ticked = {u for u in shown if u in offered}
        d = HubTracksDialog(win, hub, g, genome_open=True, mode=TRACKS, ticked=ticked,
                            title="Browse online tracks", action="Show")
        if d.exec() != Dialog.DialogCode.Accepted:
            return
        want = {t.url: t for t in d.chosen()}
        gone = [shown[u] for u in ticked if u not in want]
        if gone:
            panel._remove_tracks(gone)  # noqa: SLF001
        new = [(u, _hub_track_settings(t)) for u, t in want.items() if u not in ticked]
        if new:
            _add_tracks(win, new)
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(win or parent, "Browse online tracks",
                            f"Something went wrong.\n\n{exc}")


def resolve_found(entry, current: str, progress, cancel) -> Plan:
    """A genome picked under All genomes: a GenArk one is read as its assembly hub;
    a UCSC browser genome gets its sequence and the tracks UCSC lists for it."""
    from editbrowser.backends import genome_catalog as gc

    if entry.source == "ensembl":
        # the dated gene set's own genome and genes (both bgzip with an index on
        # the server: read in pieces)
        plan = Plan()
        plan.mode = GENOME
        plan.genome_url = entry.genome_url
        plan.genome_label = f"{entry.name} {entry.assembly}".strip()
        date = entry.path.rsplit("/", 1)[-1].replace("_", "-")
        plan.tracks.append((entry.genes_url, {"label": f"Genes ({entry.provider}, "
                                                       f"{date})"}))
        plan.session_name = f"{entry.name} {entry.assembly} Ensembl".strip()
        progress("Done", 1.0)
        return plan
    if entry.source == "hub":
        # a genome of a collection's own hub: the hub, with this genome chosen
        plan = resolve([entry.path], entry.key, progress, cancel, GENOME)
        plan.session_name = plan.session_name or entry.title()
        return plan
    if entry.source != "ucsc":
        plan = resolve([entry.key], current, progress, cancel, GENOME)
        plan.session_name = plan.session_name or f"{entry.name} {entry.key}".strip()
        return plan
    plan = Plan()
    plan.mode = GENOME
    progress("Finding the genome sequence", 0.1)
    plan.genome_url = _genome_for_db(entry.key, progress, cancel)
    plan.genome_label = entry.key
    plan.position = entry.default_pos
    progress("Reading the list of tracks", 0.4)
    g = gc.ucsc_tracks(entry.key, cancel=cancel,
                       progress=_step(progress, "Reading the list of tracks", 0.4, 0.95))
    g.label = entry.title()
    hub = th.Hub(url=gc.API, name=entry.key, label=entry.title(),
                 long_label=entry.detail(), genomes=[g])
    plan.hubs.append((hub, g))
    plan.session_name = entry.title()
    progress("Done", 1.0)
    return plan


def open_genome_from_web(parent: QWidget | None, text: str = "") -> None:
    open_from_web(parent, text, GENOME)


def add_tracks_from_web(parent: QWidget | None, text: str = "") -> None:
    open_from_web(parent, text, TRACKS)


def _after_resolve(win, plan: Plan | None, err: str) -> None:
    if err or plan is None:
        QMessageBox.warning(win, _title(plan.mode if plan else TRACKS), err or "Nothing to open.")
        return
    # hub tracks: pick them
    title = _title(plan.mode)
    for hub, g in plan.hubs:
        genome_open = bool(_current_genome_name(win)) and not g.assembly_hub
        if plan.hub_ticked is not None:          # a Common genomes card
            ticked = {t.url for t in g.data_tracks() if _file_key(t.url) in plan.hub_ticked}
            d = HubTracksDialog(win, hub, g, genome_open=genome_open, mode=plan.mode,
                                ticked=ticked, title=hub.label, action="Open")
        else:
            d = HubTracksDialog(win, hub, g, genome_open=genome_open, mode=plan.mode)
        if d.exec() != Dialog.DialogCode.Accepted:
            continue
        g = d.genome
        if g.assembly_hub and d.open_genome.isChecked():
            plan.genome_url = g.twobit_url
            plan.genome_label = g.name
            plan.position = plan.position or g.default_pos
            if not _twobit_supported():
                # GenArk keeps a FASTA beside the 2bit
                plan.genome_url = re.sub(r"\.2bit$", ".fa.gz", g.twobit_url)
        plan.session_name = plan.session_name or (hub.label or hub.name or "hub")
        for t in d.chosen():
            plan.tracks.append((t.url, _hub_track_settings(t)))
    if plan.notes:
        QMessageBox.information(win, title,
                                "Some addresses were left out.\n\n" + "\n\n".join(plan.notes))
    if plan.genome_url:
        url = plan.genome_url

        def done(path, error: str) -> None:
            if error or path is None:
                if error != "Cancelled." and ask_try_again(
                        win, title, "Could not open the genome.", error):
                    start()
                return
            _open_genome_with_tracks(win, Path(path), plan)

        def start() -> None:
            run_with_progress(win, title, "Opening the genome",
                              lambda p, c: _genome_and_tracks(url, plan.tracks, p, c), done)

        start()
        return
    if plan.tracks:
        _add_tracks(win, plan.tracks, plan.position)


def _genome_and_tracks(url: str, tracks, progress, cancel):
    """The genome, with its web tracks got ready side by side meanwhile (not one
    after another once the genome is open: that was slow from far-away servers)."""
    from concurrent.futures import ThreadPoolExecutor

    from editbrowser.backends import web_tracks as wt

    with ThreadPoolExecutor(max_workers=1) as pool:
        ready = pool.submit(wt.prefetch_all, list(tracks), None, cancel)
        path = wg.open_genome(url, progress=progress, cancel=cancel)
        if not ready.done():
            progress("Getting the tracks ready…", 0.95)
        ready.result()
    return path


def _open_genome_with_tracks(win, fasta: Path, plan: Plan) -> None:
    """A session beside the downloaded genome (its tracks are web addresses), opened
    as a tab; the browser's own loader then opens the tracks."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.backends import genome_tracks as gt

    if plan.genome_label and gc.ensembl_source(plan.genome_url):
        wf.set_label(fasta, plan.genome_label)     # not "unmasked.fa.gz" on the tab

    if not plan.tracks:
        if win is not None:
            win.genomeRequested.emit(fasta)
        return
    stem = re.sub(r"[^\w.-]+", "_", plan.session_name or fasta.name).strip("_") or "web"
    # a working session only (not in the Sessions list): a session is listed once
    # the user saves it (qian 2026-12-09)
    if wf.is_web_path(fasta):
        # online: in its own folder, never in the cache (cleared at times)
        session = wsx.working_session_path(plan.session_name or fasta.name)
    else:
        session = fasta.with_name(f"{stem}_browser{gt.SESSION_SUFFIX}" if plan.session_name
                                  else fasta.name + "_browser" + gt.SESSION_SUFFIX)
    tracks = [{"path": url, "name": st.get("label") or wf.url_name(url), "settings": st,
               "url": url} for url, st in plan.tracks]
    gt.write_session(session, fasta, tracks, plan.position or "")
    if win is not None:
        win.genomeRequested.emit(session)


def _add_tracks(win, tracks: list[tuple[str, dict]], position: str = "") -> None:
    panel = getattr(win, "panel", None)
    if panel is None or getattr(win, "blank", False) or not panel._data.get("contigs"):  # noqa: SLF001
        QMessageBox.information(win, "Open from the web",
                                "Open a genome first, then add the tracks (or put the "
                                "genome's address on the first line).")
        return
    have = {str(Path(t.path)) for t in panel.canvas.tracks}
    paths, settings, dup = [], [], []
    for url, st in tracks:
        if str(wf.mirror_path(url)) in have:
            dup.append(wf.url_name(url))
            continue
        paths.append(Path(url))      # open_track reads it from the web
        settings.append(st)
    if dup:
        QMessageBox.information(win, "Open from the web",
                                "Already open:\n\n" + "\n".join(dup))
    if paths:
        panel._load_tracks(paths, settings, remember=True)  # noqa: SLF001
    if position and gt_locus(position):
        panel._goto.setText(position)  # noqa: SLF001
        QTimer.singleShot(0, panel._go_to)  # noqa: SLF001


def gt_locus(text: str):
    from editbrowser.backends import genome_tracks as gt

    return gt.parse_locus(text)


# --------------------------------------------------------------------------- paste, drop


def _is_text_input(w) -> bool:
    return isinstance(w, (QLineEdit, QTextEdit, QPlainTextEdit, QAbstractSpinBox)) or (
        isinstance(w, QComboBox) and w.isEditable())


def _web_urls(mime) -> list[str]:
    if mime is None:
        return []
    out = []
    if mime.hasUrls():
        out = [u.toString() for u in mime.urls() if not u.isLocalFile()
               and u.scheme().lower() in ("http", "https", "ftp", "sftp")]
    if not out and mime.hasText():
        out = addresses_in(mime.text())
    return out


class _WebEvents(QObject):
    """App-wide: ⌘V / Ctrl+V of web addresses (not in a text box), links dropped on a
    browser window, and redraws when web pieces land."""

    landed = Signal()

    def __init__(self, app) -> None:
        super().__init__(app)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(60)
        self._timer.timeout.connect(self._redraw)
        self.landed.connect(self._timer.start, Qt.ConnectionType.QueuedConnection)
        wf.add_listener(self.landed.emit)

    def _redraw(self) -> None:
        try:
            from editbrowser.widgets.genome_tracks_view import GenomeTracksMixin

            for w in QApplication.allWidgets():
                if isinstance(w, GenomeTracksMixin) and w.isVisible():
                    vp = getattr(w, "viewport", None)
                    (vp() if vp is not None else w).update()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        try:
            t = event.type()
            if t == QEvent.Type.KeyPress and event.matches(
                    QKeySequence.StandardKey.Paste):
                if _is_text_input(QApplication.focusWidget()):
                    return False
                win = _window_of(obj if isinstance(obj, QWidget) else None)
                if win is None or not win.isActiveWindow():
                    return False
                urls = addresses_in(QGuiApplication.clipboard().text())
                if urls:
                    QTimer.singleShot(0, lambda: open_from_web(win, "\n".join(urls)))
                    return True
            elif t in (QEvent.Type.DragEnter, QEvent.Type.DragMove):
                if isinstance(obj, QWidget) and _window_of(obj) is not None and \
                        _web_urls(event.mimeData()) and not _is_text_input(obj):
                    event.acceptProposedAction()
                    return True
            elif t == QEvent.Type.Drop:
                if isinstance(obj, QWidget) and _window_of(obj) is not None and \
                        not _is_text_input(obj):
                    urls = _web_urls(event.mimeData())
                    if urls:
                        event.acceptProposedAction()
                        win = _window_of(obj)
                        QTimer.singleShot(0, lambda: open_from_web(win, "\n".join(urls)))
                        return True
        except Exception:  # noqa: BLE001 - an event filter must never raise
            return False
        return False


_events: _WebEvents | None = None


# --------------------------------------------------------------------------- safety

ERROR_LOG = "errors.log"
_logged = [0]


def log_error(where: str) -> None:
    """The error being handled, to the terminal and to errors.log in the web cache
    (the first 50 of a run), so a report can say what went wrong."""
    import datetime
    import sys
    import traceback

    text = traceback.format_exc()
    try:
        sys.stderr.write(f"EditBrowser: error while {where} (drawing goes on)\n{text}")
    except Exception:  # noqa: BLE001
        pass
    if _logged[0] >= 50:
        return
    _logged[0] += 1
    try:
        path = wf.cache_root() / ERROR_LOG
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(f"--- {datetime.datetime.now().isoformat(timespec='seconds')} "
                     f"{where}\n{text}\n")
    except Exception:  # noqa: BLE001
        pass


def _guard_paint(cls, where: str) -> None:
    """An error inside a paintEvent left Qt's painter open ("endPaint() called with
    active painter") and PySide 6.12 then ends the app. The guarded paintEvent logs
    the error and returns normally (the painter is closed when its frame goes) and
    draws again a moment later."""
    orig = cls.__dict__.get("paintEvent")
    if orig is None or getattr(orig, "_gb_guarded", False):
        return

    def paintEvent(self, event, _orig=orig):  # noqa: N802
        try:
            _orig(self, event)
        except (KeyboardInterrupt, SystemExit):
            pass
        except BaseException:  # noqa: BLE001 - also a Rust panic (not an Exception)
            log_error(where)
            try:
                n = getattr(self, "_gb_paint_retries", 0)
                if n < 20:
                    self._gb_paint_retries = n + 1
                    vp = getattr(self, "viewport", None)
                    QTimer.singleShot(250, (vp() if vp is not None else self).update)
            except Exception:  # noqa: BLE001
                pass
        else:
            if getattr(self, "_gb_paint_retries", 0):
                self._gb_paint_retries = 0

    paintEvent._gb_guarded = True
    cls.paintEvent = paintEvent


def guard_painting() -> None:
    try:
        from editbrowser.widgets import contig_view as cv

        for name in ("ContigCanvas", "ContigOverview", "ContigLegend"):
            cls = getattr(cv, name, None)
            if cls is not None:
                _guard_paint(cls, f"drawing ({name})")
    except Exception:  # noqa: BLE001
        pass


def install(app) -> None:
    """Once, at start: the cache limit, paste and drop of links, redraws."""
    global _events
    apply_saved_limit()
    guard_painting()
    if _events is None and app is not None:
        _events = _WebEvents(app)
        app.installEventFilter(_events)
        app.aboutToQuit.connect(wf.flush_all)
        # files on a server over ssh: ssh's questions in the app's own window
        from editbrowser.widgets import sftp_login

        sftp_login.install(app)


def add_file_menu_action(win, menu, shortcut: bool = True):
    """File › Open from the web… (one item for the one window with Genome and Tracks
    tabs; qian 2026-12-17 "combine those two"): opens on the tab it was closed on."""
    act = menu.addAction("Open from the web…", lambda: open_from_web(win, "", None))
    act.setToolTip("A genome or tracks by web address, or files on your own server "
                   "(ssh)")
    third = menu.addAction("Browse online genomes…", lambda: available_genomes(win))
    third.setToolTip("Every genome of the UCSC Genome Browser and its GenArk "
                     "collection, by group, with favourites")
    if shortcut:
        act.setShortcut(QKeySequence("Ctrl+Shift+O"))
    return act


def add_tracks_menu_action(panel, menu) -> None:
    """Tracks › Add tracks from the web…, Browse online tracks… and Link to an online
    genome…"""
    menu.addAction("Add tracks from the web…", lambda: add_tracks_from_web(panel))
    act = menu.addAction("Browse online tracks…", lambda: available_tracks(panel))
    act.setToolTip("Every track UCSC has for this genome (a UCSC or GenArk genome, "
                   "or a genome file linked to one), by group: tick to show, untick "
                   "to hide")
    try:
        from editbrowser.backends import genome_catalog as gc

        win = _window_of(panel)
        web = genome_web_url(win)
        act.setEnabled(gc.genome_source(web or _linked_url(win)) is not None)
        if not act.isEnabled():
            act.setToolTip("Available for a UCSC or GenArk genome, or for a genome "
                           "file linked to one with Link to an online genome")
        if not web and win is not None and not getattr(win, "blank", True):
            link = menu.addAction("Link to an online genome…", lambda: link_genome(panel))
            link.setToolTip("Match this genome file to a UCSC or GenArk assembly of the "
                            "same species. Its sequence names are paired with the "
                            "assembly's, and the assembly's online tracks (genes, "
                            "repeats, conservation and more) can then be shown on your "
                            "genome from Browse online tracks and the Online tracks section")
    except Exception:  # noqa: BLE001
        pass


def _linked_url(win) -> str:
    """For a genome file on this computer: the address of its linked assembly."""
    panel = getattr(win, "panel", None)
    if panel is None:
        return ""
    try:
        from editbrowser.widgets import online_tracks as ot

        return ot.linked_url(panel)
    except Exception:  # noqa: BLE001
        return ""


def link_genome(panel) -> None:
    """Tracks › Link to an online genome… (qian 2026-12-09): pick the assembly this
    genome file is (Browse online genomes); its sequence names are checked
    against the assembly's (chromAlias: chr1 = NC_051336.1 …); then the Online tab
    and Available tracks offer its tracks."""
    from editbrowser.backends import genome_links as gl
    from editbrowser.widgets.genome_finder import AvailableGenomesDialog

    title = "Link to an online genome"
    try:
        sess = getattr(panel, "_session", None) or {}
        ref = str(sess.get("reference") or "")
        if not ref:
            return
        d = AvailableGenomesDialog(panel)
        d.setWindowTitle(title)
        if d.exec() != Dialog.DialogCode.Accepted or d.picked is None:
            return
        key = d.picked.key
        local = {str(c["id"]): int(c.get("length") or 0)
                 for c in (getattr(panel, "_data", None) or {}).get("contigs", [])}
        res, err = run_and_wait(panel, title, "Checking the sequence names and lengths",
                                lambda p, c: gl.check(key, local))
        if err == "Cancelled.":
            return
        groups = gl.cached_aliases(key) or []
        if res:
            text, right = gl.check_text(res, d.picked.title())
            if right:
                QMessageBox.information(panel, title, f"{text}\n\n{Path(ref).name} is "
                                        f"now linked to {d.picked.title()}.")
            else:
                q = (f"{text}\n\nThis file may be another assembly; tracks of "
                     f"{d.picked.title()} would be drawn in the wrong places.\n\nLink "
                     "it anyway?")
                if QMessageBox.question(panel, title, q) != QMessageBox.StandardButton.Yes:
                    return
        elif QMessageBox.question(
                panel, title, f"The names and lengths of {d.picked.title()} could not be "
                f"read, so the link cannot be checked.\n\n{err}\n\nLink it anyway?") \
                != QMessageBox.StandardButton.Yes:
            return
        gl.set_link(ref, key)
        from editbrowser.widgets import online_tracks as ot

        ot.sync(panel)
        win = _window_of(panel)
        rail = getattr(panel, "_rail", None)
        page = getattr(panel, "_online_page", None)
        if rail is not None and page is not None:
            rail.show_section(page.section)        # Browse, Online tracks opened
        if page is not None:
            page._show_link()  # noqa: SLF001
        if not groups and win is not None and not res:
            QMessageBox.information(panel, title, "Linked. The assembly's other sequence "
                                    "names could not be read, so tracks show only where "
                                    "the names are the same.")
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(panel, title, f"Something went wrong.\n\n{exc}")


class DownloadPlaceDialog(Dialog):
    """Where a download goes: a folder box with Browse… (the folder window opens
    only from Browse…, qian 2026-12-10), the file name and size, and a warning when
    a file of that name is there already."""

    def __init__(self, parent, title: str, name: str, size, *, intro: str = "",
                 action: str = "Download") -> None:
        super().__init__(parent, title, width=520)
        self.name = name
        if intro:
            self.text(intro)
        self.heading("Save in")
        start = str(QSettings().value("web/download_dir", "") or "") or \
            str(Path.home() / "Downloads")
        self.folder = QLineEdit(start, self)
        self.folder.setMinimumHeight(28)
        self.browse = self._browse_button()
        row = QHBoxLayout()
        row.setSpacing(6)
        row.addWidget(self.folder, 1)
        row.addWidget(self.browse)
        self.body.addLayout(row)
        how = wg.size_text(size) if size else "size not known"
        self.file_line = self.hint(f"File: {name} ({how})")
        from PySide6.QtWidgets import QLabel

        self.state = QLabel("", self)
        self.state.setWordWrap(True)
        self.state.setStyleSheet("color: #c0392b; font-size: 12px;")
        self.body.addWidget(self.state)
        self.folder.textChanged.connect(self._check)
        self.button("Cancel", self.reject)
        self.ok = self.button(action, self.accept, default=True)
        self._check()

    def _browse_button(self) -> QPushButton:
        from editbrowser.widgets.dialogs import footer_button

        b = footer_button("Browse…", self, self.c)
        b.clicked.connect(self._browse)
        return b

    def _browse(self) -> None:
        from PySide6.QtWidgets import QFileDialog

        try:
            start = self.folder.text().strip()
            while start and not Path(start).expanduser().is_dir():
                up = str(Path(start).parent)
                start = up if up != start else ""
            got = QFileDialog.getExistingDirectory(self, "Save in", start or str(Path.home()))
            if got:
                self.folder.setText(got)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Browse")

    def dest(self) -> Path | None:
        t = self.folder.text().strip()
        return Path(t).expanduser() / self.name if t else None

    def _check(self) -> None:
        try:
            d = self.dest()
            msg = ""
            if d is None:
                msg = "Choose a folder."
            elif d.parent.exists() and not d.parent.is_dir():
                msg = "This is a file, not a folder."
            elif d.exists():
                msg = f"{self.name} is in this folder already and will be replaced."
            self.state.setText(msg)
            self.state.setVisible(bool(msg))
            self.ok.setEnabled(d is not None and not (d.parent.exists()
                                                       and not d.parent.is_dir()))
            if self.isVisible():
                self.fit()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Download place")


def ask_download_place(parent, title: str, name: str, size, *, intro: str = "",
                       action: str = "Download") -> Path | None:
    """The file to download to (its folder made if needed), or None."""
    owner = parent if isinstance(parent, QWidget) else None
    d = DownloadPlaceDialog(owner, title, name, size, intro=intro, action=action)
    if d.exec() != Dialog.DialogCode.Accepted:
        return None
    dest = d.dest()
    if dest is None:
        return None
    try:
        dest.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        QMessageBox.warning(parent, title, f"Could not make the folder.\n\n{exc}")
        return None
    QSettings().setValue("web/download_dir", str(dest.parent))
    return dest



def download_genome(panel) -> None:
    """Right-click on the sequence › Download this genome to this computer… (qian
    2026-12-09): the genome file (and its index) into a folder; it stays linked to
    its assembly, and opens in a new tab with the same tracks."""

    from editbrowser.backends import genome_catalog as gc
    from editbrowser.backends import genome_links as gl
    from editbrowser.backends import genome_tracks as gt
    from editbrowser.widgets import online_tracks as ot

    title = "Download this genome"
    try:
        url = ot.web_genome_url(panel)
        if not url:
            return
        got, err = run_and_wait(panel, title, "Asking the server for the size",
                                lambda p, c: wf.probe(url))
        if err:
            if err != "Cancelled.":
                QMessageBox.warning(panel, title, f"Could not reach the genome.\n\n{err}")
            return
        size = (got or {}).get("size")
        name = wf.url_name(url)
        dest = ask_download_place(panel, title, name, size,
                                  intro=f"{name} is saved in this folder and opens from "
                                        "there, linked to its genome online.")
        if dest is None:
            return
        src = gc.genome_source(url)
        tracks = [t.to_json() for t in panel.canvas.tracks]
        try:
            locus = panel._current_locus()  # noqa: SLF001
        except Exception:  # noqa: BLE001
            locus = ""

        def work(progress, cancel) -> Path:
            import shutil

            whole = wf.genome_path(url)
            cached = whole.is_file() and wf._load_meta(whole) is not None  # noqa: SLF001
            part = wf.mirror_path(url)          # read in pieces: the parts seen so far
            mirror = wf.mirror_for(part) if part.is_file() else None
            if cached and not name.lower().endswith(".gz"):
                progress("Copying the genome already downloaded", 0.5)
                shutil.copyfile(whole, dest)
            elif mirror is not None and mirror.size:
                # qian 2026-12-13: what is stored already is not fetched again, only
                # the parts never looked at; then the file is copied
                if not mirror.complete:
                    def fill(done: int, total: int) -> None:
                        progress(f"Getting the rest: {wg.size_text(done)} of "
                                 f"{wg.size_text(total)} here", done / max(1, total))

                    mirror.ensure_all(progress=fill, cancel=cancel)
                progress("Copying the genome", 1.0)
                mirror.flush()
                shutil.copyfile(mirror.path, dest)
                if dest.stat().st_size != mirror.size:
                    raise wf.WebError("The copy is not complete.")
            else:
                def on(done: int, total: int) -> None:
                    total = total or size or 0
                    text = (f"{wg.size_text(done)} of {wg.size_text(total)}" if total
                            else wg.size_text(done))
                    progress(text, done / total if total else 0.0)

                wf.download(url, dest, progress=on, cancel=cancel)
            if not name.lower().endswith(".2bit"):
                for suffix in (".fai", ".gzi"):        # its index, when the server has it
                    near = part.with_name(part.name + suffix)
                    if near.is_file() and near.stat().st_size:     # stored already
                        shutil.copyfile(near, dest.with_name(dest.name + suffix))
                        continue
                    try:
                        wf.download(url + suffix, dest.with_name(dest.name + suffix),
                                    cancel=cancel)
                    except wf.WebError as exc:
                        if str(exc) == "Cancelled.":
                            raise
            progress("Getting the chromosome bands", 1.0)
            try:                    # bands beside it, when the genome has them
                from editbrowser.backends import cytobands

                cytobands.save_beside(url, dest)
            except Exception:  # noqa: BLE001, S110 - no bands is fine
                pass
            return dest

        def done(path, error: str) -> None:
            if error or path is None:
                if error != "Cancelled.":
                    QMessageBox.warning(panel, title, f"The download stopped.\n\n{error}")
                return
            path = Path(path)
            if src is not None:
                gl.set_link(path, src[1])       # its online tracks stay on offer
            session = path.with_name(path.name + "_browser" + gt.SESSION_SUFFIX)
            gt.write_session(session, path, tracks, locus)
            win = _window_of(panel)
            if win is not None:
                win.genomeRequested.emit(session)

        run_with_progress(panel, title, f"Downloading {name}", work, done)
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(panel, title, f"Something went wrong.\n\n{exc}")


# --------------------------------------------------------------------------- web genomes


def run_and_wait(parent: QWidget | None, title: str, heading: str, fn):
    """``run_with_progress`` that returns ``(result, error)`` when the work ends
    (the window stays usable meanwhile; Cancel gives error "Cancelled.")."""
    dlg = ProgressDialog(parent, title, heading)
    job = _Job(fn, None)
    loop = QEventLoop()
    out: list = [None, "Cancelled."]

    def tick(status: str, frac: float) -> None:
        if dlg._canceled:  # noqa: SLF001
            job.cancelled = True
            return
        dlg.set_status(status)
        dlg.set_fraction(frac)

    def finished(result, error: str) -> None:
        out[0], out[1] = result, ("Cancelled." if job.cancelled else error)
        loop.quit()

    dlg._cancel_btn.clicked.connect(lambda: setattr(job, "cancelled", True))  # noqa: SLF001
    job.tick.connect(tick)
    job.done.connect(finished)
    _jobs.append(job)
    dlg.show()
    job.start()
    loop.exec()
    job.wait()
    if job in _jobs:
        _jobs.remove(job)
    dlg.close()
    dlg.deleteLater()
    job.deleteLater()
    return out[0], out[1]


def reopen_session_genome(session: Path, parent: QWidget | None = None) -> Path | None:
    """An online session whose genome is not in this computer's web cache (cleared,
    or the session came from another computer): open the genome from its address
    again and point the session at it. The genome's path, or None."""
    url = wsx.genome_url_of(session)
    if not url:
        return None
    path, err = run_and_wait(parent, "Open session", f"Opening {wf.url_name(url)} "
                             "from the web", lambda p, c: wg.open_genome(url, progress=p,
                                                                         cancel=c))
    if err or path is None:
        if err != "Cancelled." and ask_try_again(
                parent, "Open session",
                f"Could not open the genome of {Path(session).name} from the web.", err):
            return reopen_session_genome(session, parent)
        return None
    try:
        wsx.set_reference(Path(session), Path(path))
    except (OSError, ValueError):
        pass
    return Path(path)


def whole_genome_ready(parent: QWidget | None, path) -> bool:
    """Work that reads every base (BUSCO search of the genome, …): a web genome read
    in pieces is fetched whole first, after asking. False when the person says no
    or the download fails."""
    try:
        missing = wg.missing_bytes(path)
    except Exception:  # noqa: BLE001
        return True
    if not missing:
        return True
    title = "Genome from the web"
    if QMessageBox.question(
            parent, title,
            f"This reads every base of the genome, and {wg.size_text(missing)} of it "
            "is not on this computer yet.\n\nDownload it now? It stays in the web "
            "cache for next time.") != QMessageBox.StandardButton.Yes:
        return False

    def work(progress, cancel):
        def tick(done: int, total: int) -> None:
            progress(f"Downloading {wf._mb(done)} of {wf._mb(total)}",  # noqa: SLF001
                     done / max(1, total))

        wg.fetch_all(path, progress=tick, cancel=cancel)

    _r, error = run_and_wait(parent, title, "Downloading the genome", work)
    if error and error != "Cancelled.":
        QMessageBox.warning(parent, title, f"Could not download the genome.\n\n{error}")
    return not error


class _SequencePost(QObject):
    ready = Signal(object, str, object, str)    # panel ref, name, bases or None, error


_seq_post: _SequencePost | None = None


def _sequence_post() -> _SequencePost:
    global _seq_post
    if _seq_post is None:
        _seq_post = _SequencePost()
        _seq_post.ready.connect(_apply_sequence)
    return _seq_post


VIEW_BASES_SPAN = 2_000_000    # views this wide or narrower fetch their bases


class _PartFetch:
    """Fetches one chromosome's bases block by block for a ``web_genome.PartRef``:
    the blocks asked last first, a few blocks at a time, in a thread of its own
    (the web pool's workers fetch the pieces it waits for). Each batch that lands
    is posted to the window as a new PartRef (its bytes spliced in here, off the
    window thread)."""

    RUN = 32                  # blocks fetched in one go (2 Mb)
    QUEUE = 256               # older asks beyond this are dropped
    POST_GAP = 0.8            # s between posts while more is still coming

    def __init__(self, pref, ref, entry, post) -> None:
        import threading

        self.pref, self.ref, self.entry, self.post = pref, Path(ref), entry, post
        self.lock = threading.Lock()
        self.queue: list[int] = []
        self.known: set[int] = set()
        self.busy = False
        self.failed_at = 0.0
        self.buf = None              # made by the worker when the first part comes
        self.current = wg.PartRef("N" * entry.length, (), self.want)

    def want(self, start: int, end: int, ahead: int = 0) -> None:
        import threading
        import time

        B = wg.PART_BLOCK
        n = self.current.n_blocks
        lo = max(0, (start - ahead) // B)
        hi = min(n - 1, (end + ahead - 1) // B)
        mid = (start + end) // 2 // B
        with self.lock:
            if time.monotonic() - self.failed_at < 10.0:
                return                      # the server failed just now: not again yet
            new = [i for i in range(lo, hi + 1)
                   if i not in self.known and i not in self.queue]
            if not new:
                return
            new.sort(key=lambda i: abs(i - mid))   # what is in view first
            self.queue[:0] = new
            del self.queue[self.QUEUE:]
            if self.busy:
                return
            self.busy = True
        threading.Thread(target=self._run, name="web-bases", daemon=True).start()

    def _take(self) -> list[int]:
        first = self.queue.pop(0)
        run = [first]
        for step in (1, -1):
            j = first + step
            while j in self.queue and len(run) < self.RUN:
                self.queue.remove(j)
                run.append(j)
                j += step
        return sorted(run)

    def _run(self) -> None:
        import time

        from editbrowser.backends import genome_tracks as gt

        B = wg.PART_BLOCK
        n = self.entry.length
        last_post = 0.0
        fresh = False
        try:
            while True:
                with self.lock:
                    if not self.queue or self.pref() is None:
                        self.busy = False
                        break
                    run = self._take()
                a, b = run[0] * B, min(n, (run[-1] + 1) * B)
                try:
                    seq = gt.fetch_sequence(self.ref, self.entry, a, b)
                except Exception as exc:  # noqa: BLE001 - shown in the window
                    with self.lock:
                        self.queue.clear()
                        self.busy = False
                        self.failed_at = time.monotonic()
                    self._emit(None, str(exc) or type(exc).__name__)
                    break
                piece = seq.encode("ascii", "replace")[:b - a]
                if self.buf is None:
                    self.buf = bytearray(b"N") * n
                self.buf[a:a + len(piece)] = piece
                with self.lock:
                    self.known.update(run)
                    more = bool(self.queue)
                fresh = True
                if not more or time.monotonic() - last_post >= self.POST_GAP:
                    self._post_current()
                    last_post = time.monotonic()
                    fresh = False
        except Exception:  # noqa: BLE001 - a worker thread must not raise
            with self.lock:
                self.busy = False
        if fresh:
            self._post_current()

    def _post_current(self) -> None:
        with self.lock:
            known = frozenset(self.known)
        self.current = wg.PartRef(self.buf.decode("ascii"), known, self.want)
        if self.current.complete:
            self.buf = bytearray()          # all here: the window's copy is enough
        self._emit(self.current, "")

    def _emit(self, seq, error: str) -> None:
        try:
            self.post.ready.emit(self.pref, self.entry.name, seq, error)
        except RuntimeError:
            pass


def web_sequence_later(panel, ref, entry):
    """Hook for the genome browser's chromosome model (contig_view._browser_model):
    None for a local genome, or when the chromosome's bases are all in the cache
    (it reads them as usual). For a web genome: a ``web_genome.PartRef`` at once
    (all N), whose bases are fetched only where they are looked at: the view when
    it is 2 Mb wide or less (and a little either side), and any stretch something
    reads. Each part is put into the model and drawn when it lands."""
    if ref is None or entry is None:
        return None
    try:
        if not wg.is_web_genome(ref) or wg.sequence_is_local(ref, entry):
            return None
    except Exception:  # noqa: BLE001
        return None
    import weakref

    try:
        pref = weakref.ref(panel)
    except TypeError:
        pref = (lambda p: (lambda: p))(panel)
    job = _PartFetch(pref, ref, entry, _sequence_post())
    canvas = getattr(panel, "canvas", None)
    sig = getattr(canvas, "viewChanged", None)
    if sig is not None and not getattr(panel, "_web_bases_hooked", False):
        try:
            sig.connect(lambda: _view_bases(pref))
            panel._web_bases_hooked = True
        except Exception:  # noqa: BLE001
            pass
    if sig is not None:
        QTimer.singleShot(0, lambda: _view_bases(pref))
    return job.current


def _view_bases(pref) -> None:
    """The view moved: ask for its bases when it is narrow enough to use them."""
    try:
        panel = pref()
        canvas = getattr(panel, "canvas", None) if panel is not None else None
        m = getattr(canvas, "model", None)
        ref = getattr(m, "reference", None)
        if not isinstance(ref, wg.PartRef) or ref.complete or ref.want is None:
            return
        span = canvas.visible_span()
        if span is None or span[1] - span[0] > VIEW_BASES_SPAN:
            return
        a, b = span
        # Each landing part is posted as a new copy of the whole chromosome (tens of
        # ms holding the interpreter, a hitch while scrolling). So when the view
        # (and half a view either side) misses bases, ask for two views either side
        # at once, at least 8 blocks: one post per few views scrolled, not per block.
        half = (b - a) // 2
        if ref.is_known(max(0, a - half), min(len(ref), b + half)):
            return
        ref.want(a, b, ahead=max(8 * wg.PART_BLOCK, 2 * (b - a)))
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        pass


def _apply_sequence(pref, name: str, seq, error: str) -> None:
    try:
        panel = pref()
        if panel is None:
            return
        models = getattr(panel, "_contig_models", None)
        mdl = models.get(name) if models is not None else None
        if mdl is None:
            return
        if seq is None:
            title = getattr(panel, "_title", None)
            if title is not None:
                title.setToolTip(f"The bases of {name} could not be fetched: {error}")
            return
        old = mdl.reference
        if old and not isinstance(old, wg.PartRef):
            return                          # read whole meanwhile
        if isinstance(old, wg.PartRef) and len(old.known) > len(seq.known):
            return                          # an older post that came late
        mdl.reference = seq
        canvas = panel.canvas
        if canvas.model is mdl:
            for t in getattr(canvas, "tracks", None) or []:
                getattr(t, "__dict__", {}).pop("_flag_cache", None)   # checks re-read
            B = wg.PART_BLOCK
            came = sorted(set(seq.known) - set(getattr(old, "known", ()) or ()))
            part = getattr(canvas, "_reference_parts_changed", None)
            if part is not None and isinstance(old, wg.PartRef) and came:
                # only the tiles over the parts that came are made again
                part([(i * B, (i + 1) * B) for i in came])
            else:
                fn = getattr(canvas, "_tracks_changed", None)
                if fn is not None:
                    fn()
            review = getattr(getattr(panel, "genes", None), "review", None)
            if review is not None and came:
                # genes checked before their bases were here: checked again
                review.bases_came([(i * B, (i + 1) * B) for i in came])
            canvas.viewport().update()
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        pass


# --------------------------------------------------------------------------- download


def track_url(t) -> str:
    """The web address a track is read from ("" for a file on this computer)."""
    u = (getattr(t, "settings", None) or {}).get("url") or ""
    m = getattr(t, "web", None)
    if not u and m is not None:
        u = getattr(m, "url", "") or ""
    if not u:
        try:
            u = wf.url_of(t.path) or ""
        except Exception:  # noqa: BLE001
            u = ""
    return wf.as_url(u) if u else ""


def _whole_copy(url: str, size: int | None) -> Path | None:
    """The cached copy of ``url`` when it holds the whole file already."""
    p = wf.mirror_path(url)
    try:
        parts = p.with_name(p.name + ".gbweb.parts")
        if size and p.is_file() and p.stat().st_size == size and not parts.exists():
            return p
        if parts.exists():
            meta = json.loads(wf.meta_path(p).read_text(encoding="utf-8"))
            m = wf.Mirror(p, meta)
            if m.complete:
                return p
    except (OSError, ValueError, KeyError):
        pass
    return None


def _index_of(url: str) -> Path | None:
    """The index downloaded beside the mirror (BAM / VCF / tabix), if any."""
    try:
        meta = json.loads(wf.meta_path(wf.mirror_path(url)).read_text(encoding="utf-8"))
        ip = meta.get("index")
        return Path(ip) if ip and Path(ip).is_file() else None
    except (OSError, ValueError):
        return None


def web_gene_models(t) -> bool | None:
    """None: not an online track. Else whether its gene models can be edited (once
    downloaded): a bigGenePred or BED12 bigBed, a GFF / GTF; not UCSC database
    tables (no file to download) or other kinds of data."""
    url = track_url(t)
    if not url:
        return None
    if "api.genome.ucsc.edu/getData/" in url:
        return False
    r = getattr(t, "reader", None)
    kind = getattr(r, "kind", None)
    table = str(getattr(r, "table", "") or "").lower()
    if "rmsk" in table or "rmsk" in wf.url_name(url).lower():
        return False                     # RepeatMasker's BED12 rows are not genes
    if kind is not None:
        return kind == "genepred" or (kind == "bed" and
                                      getattr(r, "field_count", 0) >= 12)
    name = wf.url_name(url).lower().removesuffix(".gz")
    return name.endswith((".gff", ".gff3", ".gtf"))


EDIT_INTRO = ("{name} is online. To edit its gene models, it is first downloaded "
              "to this computer.")


def download_track(panel, i: int, then=None, intro: str = "") -> None:
    """Track menu › Download to this computer… (qian 2026-12-09): the whole file
    (and its index) into a folder the user picks; the track then reads that copy.
    ``then(track, path)``: called with the download instead (Edit gene models)."""

    title = "Download to edit" if then else "Download to this computer"
    try:
        t = panel.canvas.tracks[i]
        url = track_url(t)
        if not url:
            return
        got, err = run_and_wait(panel, title, "Asking the server for the size",
                                lambda p, c: wf.probe(url))
        if err:
            if err != "Cancelled.":
                QMessageBox.warning(panel, title, f"Could not reach the file.\n\n{err}")
            return
        size = (got or {}).get("size")
        name = wf.url_name(url)
        if intro:
            from editbrowser.backends import gene_models as gm

            text = (intro.format(name=t.name) + " The file to edit, "
                    + gm.curated_path(Path(name)).name + ", is made beside it.")
        else:
            text = f"{name} is saved in this folder; the track then reads it from there."
        dest = ask_download_place(panel, title, name, size, intro=text,
                                  action="Download and edit" if then else "Download")
        if dest is None:
            return
        index = _index_of(url)

        def work(progress, cancel) -> Path:
            have = _whole_copy(url, size)
            if have is not None:
                import shutil

                progress("Copying the file already downloaded", 0.5)
                shutil.copyfile(have, dest)
            else:
                def on(done: int, total: int) -> None:
                    total = total or size or 0
                    text = (f"{wg.size_text(done)} of {wg.size_text(total)}" if total
                            else wg.size_text(done))
                    progress(text, done / total if total else 0.0)

                wf.download(url, dest, progress=on, cancel=cancel)
            if index is not None:
                import shutil

                shutil.copyfile(index, dest.with_name(dest.name + index.suffix))
            return dest

        def done(path, error: str) -> None:
            if error or path is None:
                QMessageBox.warning(panel, title, f"The download stopped.\n\n{error}")
                return
            if then is not None:
                then(t, Path(path))
            else:
                _use_local_copy(panel, t, Path(path))

        run_with_progress(panel, title, f"Downloading {name}", work, done)
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(panel, title, f"Something went wrong.\n\n{exc}")


def _use_local_copy(panel, t, path: Path) -> None:
    """The track reads the downloaded file from now on (same name and settings)."""
    tracks = panel.canvas.tracks
    if t not in tracks:
        return
    i = tracks.index(t)
    st = {k: v for k, v in (t.settings or {}).items() if k not in ("url", "index_url")}
    st.setdefault("label", t.name)
    panel._remove_tracks([i])  # noqa: SLF001
    panel._load_tracks([path], [st], remember=True)  # noqa: SLF001
