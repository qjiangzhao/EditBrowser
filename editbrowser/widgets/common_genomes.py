"""Common genomes in File › Open genome from the web… (qian 2026-12-08): one click
opens a model organism's current UCSC assembly, read in pieces from UCSC (see
``backends/web_genome``), with its gene annotation and, for human and mouse, a few
other key tracks.

Every address was checked on the UCSC download server (2026-12-08). Genes come as
UCSC's bigGenePred where there is one (human: GENCODE "knownGene", MANE; read in
pieces), otherwise as UCSC's NCBI RefSeq / GENCODE GTF (a few MB to 30 MB, downloaded
once). All use UCSC's chr1-style names, the same as the genome.

Plants (Arabidopsis, rice, maize, wheat, soybean, tomato) come from UCSC GenArk:
the RefSeq assembly's 2bit, NCBI RefSeq genes and RepeatMasker, all read in pieces;
their sequence names are NCBI's (NC_…).

The tiles are drawn here: a coloured square with the species' colour picture on a
white disc (Google's Noto Emoji, Apache 2.0, bundled in ``assets/species`` as
noto-*.svg so they look the same on every system; qian liked the emoji look,
2026-12-09), not UCSC's artwork. Users may instead pick a white line icon (Lucide and
Tabler, open licences, plus a few drawn in the same style; LICENSES.txt there) or a
picture file of their own.

The list is the user's own (qian 2026-12-09): add, edit, remove and reorder genomes
in the Common genomes window (``CommonGenomesDialog``); it is kept in QSettings
(``web/common_genomes``, JSON) and "Restore the original list" goes back to
``COMMON_GENOMES``.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

from PySide6.QtCore import QByteArray, QPointF, QRectF, QSettings, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (QColor, QFont, QIcon, QImage, QPainter, QPainterPath, QPen,
                           QPixmap)
from PySide6.QtWidgets import (QAbstractButton, QAbstractItemView, QColorDialog,
                               QComboBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel, QLayout,
                               QLineEdit, QListView, QListWidget, QListWidgetItem, QMenu,
                               QMessageBox, QPlainTextEdit, QPushButton, QSizePolicy, QVBoxLayout,
                               QWidget)

UCSC = "https://hgdownload.soe.ucsc.edu"


@dataclass
class CommonGenome:
    name: str                 # Human
    assembly: str             # GRCh38
    db: str                   # hg38 (UCSC)
    color: str
    tracks: list = field(default_factory=list)   # (address, label)
    position: str = ""
    icon: str = ""            # an emoji, a name in assets/species (dna), or a picture file
    group: str = "Animals"
    genome: str = ""          # the 2bit's address when not UCSC's goldenPath one
    note: str = ""
    label: str = ""           # the small text under the name (else db or assembly)
    origin: str = ""          # a built-in genome's key (its db): "Restore this genome"

    @property
    def genome_url(self) -> str:
        if self.genome or not self.db:
            return self.genome
        return f"{UCSC}/goldenPath/{self.db}/bigZips/{self.db}.2bit"

    @property
    def subtitle(self) -> str:
        return self.label or (self.db if (self.db and not self.genome) else self.assembly)

    def to_dict(self) -> dict:
        d = asdict(self)
        d["tracks"] = [[u, lab] for u, lab in self.tracks]
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "CommonGenome":
        names = {f.name for f in fields(cls)}
        kw = {k: v for k, v in d.items() if k in names}
        kw["tracks"] = [(str(t[0]), str(t[1]) if len(t) > 1 else "")
                        for t in d.get("tracks") or [] if t and str(t[0]).strip()]
        for k in ("name", "assembly", "db", "color"):
            kw[k] = str(kw.get(k) or "")
        return cls(**kw)

    def describe(self) -> str:
        if not self.db:                     # one the user added
            names = ", ".join(lab or u for u, lab in self.tracks)
            return (self.name + (f", {self.subtitle}" if self.subtitle else "") + ". "
                    + self.genome_url + (f"\nTracks: {names}" if names else "")
                    + (f"\n{self.note}" if self.note else ""))
        names = ", ".join(lab for _u, lab in self.tracks)
        src = "UCSC GenArk" if self.genome else "UCSC"
        return (f"{self.name}, {self.assembly} ({self.db}) from {src}. The genome is read "
                f"in pieces" + (f", with {names}." if names else ".")
                + (f" {self.note}" if self.note else ""))


def _genes_gtf(db: str, file: str) -> str:
    return f"{UCSC}/goldenPath/{db}/bigZips/genes/{file}"


PLANTS = "Plants"
MY_GENOMES = "My genomes"
# The groups a card can be put in (qian 2026-12-10: more than animals, fungi and
# plants); a name typed in the Group box makes a group of its own.
GROUPS = ["Animals", "Mammals", "Birds", "Fish", "Other vertebrates", "Invertebrates",
          PLANTS, "Algae", "Fungi", "Protists", "Bacteria", "Archaea", "Viruses",
          MY_GENOMES]
# GenArk's clades as card groups
CLADE_GROUPS = {"primates": "Mammals", "mammals": "Mammals", "birds": "Birds",
                "fish": "Fish", "vertebrate": "Other vertebrates",
                "invertebrate": "Invertebrates", "plants": PLANTS, "fungi": "Fungi",
                "bacteria": "Bacteria", "archaea": "Archaea", "viral": "Viruses"}


def _old_group(g: "CommonGenome") -> str:
    """Saved lists had one "Animals and fungi" group: yeast goes to Fungi."""
    fungus = g.db.startswith("sacCer") or "yeast" in g.name.lower()
    return "Fungi" if fungus else "Animals"
_GENARK_NOTE = ("Sequence names are NCBI's (for example NC_003070.9), as in NCBI's own "
                "files.")


def _genark(name: str, acc: str, asm: str, icon: str, color: str,
            assembly: str = "") -> "CommonGenome":
    """A plant genome from UCSC GenArk: its 2bit, NCBI RefSeq genes and RepeatMasker
    (both bigBed, read in pieces). Checked in GenArk's listings 2026-12-08."""
    d = f"{UCSC}/hubs/{acc[:3]}/{acc[4:7]}/{acc[7:10]}/{acc[10:13]}/{acc}"
    return CommonGenome(
        name, assembly or asm, acc, color,
        [(f"{d}/bbi/{acc}_{asm}.ncbiRefSeq.bb", "NCBI RefSeq genes"),
         (f"{d}/bbi/{acc}_{asm}.rmsk.bb", "RepeatMasker")],
        icon=icon, group=PLANTS, genome=f"{d}/{acc}.2bit", note=_GENARK_NOTE)


COMMON_GENOMES: list[CommonGenome] = [
    CommonGenome("Human", "GRCh38", "hg38", "#8e3b2f", [
        (f"{UCSC}/gbdb/hg38/knownGene.bb", "GENCODE genes"),
        (f"{UCSC}/gbdb/hg38/mane/mane.bb", "MANE Select"),
        (f"{UCSC}/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw",
         "Conservation (phyloP, 100 vertebrates)"),
    ], position="chr17:7,661,779-7,687,538", icon="noto-human"),
    CommonGenome("Mouse", "GRCm39", "mm39", "#b0483a", [
        # UCSC's GENCODE bigBed: gene names (its GTF holds only transcript IDs)
        (f"{UCSC}/gbdb/mm39/gencode/gencodeVM36.bb", "GENCODE genes"),
        (f"{UCSC}/goldenPath/mm39/phyloP35way/mm39.phyloP35way.bw",
         "Conservation (phyloP, 35 vertebrates)"),
    ], position="chr11:69,470,867-69,482,699", icon="noto-mouse"),
    CommonGenome("Rat", "mRatBN7.2", "rn7", "#a8574a", [
        (_genes_gtf("rn7", "ncbiRefSeq.gtf.gz"), "NCBI RefSeq genes"),
    ], icon="noto-rat"),
    CommonGenome("Zebrafish", "GRCz11", "danRer11", "#4f7d4a", [
        (_genes_gtf("danRer11", "danRer11.ncbiRefSeq.gtf.gz"), "NCBI RefSeq genes"),
    ], icon="noto-fish"),
    CommonGenome("Fruit fly", "BDGP6", "dm6", "#5b7591", [
        (_genes_gtf("dm6", "dm6.ncbiRefSeq.gtf.gz"), "NCBI RefSeq genes"),
    ], icon="noto-fly"),
    CommonGenome("Worm", "WBcel235", "ce11", "#3d4f8f", [
        (_genes_gtf("ce11", "ce11.ncbiRefSeq.gtf.gz"), "NCBI RefSeq genes"),
    ], icon="noto-worm"),
    CommonGenome("Yeast", "R64", "sacCer3", "#7a4a78", [
        (_genes_gtf("sacCer3", "sacCer3.ncbiRefSeq.gtf.gz"), "NCBI RefSeq genes"),
    ], icon="noto-microbe", group="Fungi"),
]

COMMON_GENOMES += [
    _genark("Arabidopsis", "GCF_000001735.4", "TAIR10.1", "noto-seedling", "#5d8a3a"),
    _genark("Rice", "GCF_001433935.1", "IRGSP-1.0", "noto-cooked-rice", "#8a7a3a"),
    _genark("Maize", "GCF_902167145.1", "Zm-B73-REFERENCE-NAM-5.0", "noto-corn", "#b08a2e",
            assembly="B73 v5"),
    _genark("Wheat", "GCF_018294505.1", "IWGSC_CS_RefSeq_v2.1", "noto-rice-plant", "#9a7b4f",
            assembly="CS v2.1"),
    _genark("Soybean", "GCF_000004515.6", "Glycine_max_v4.0", "noto-beans", "#7a6a3a",
            assembly="Wm82 v4"),
    _genark("Tomato", "GCF_036512215.1", "SLM_r2.1", "noto-tomato", "#b5473a"),
]


for _g in COMMON_GENOMES:
    _g.origin = _g.db


def original_of(g: CommonGenome) -> CommonGenome | None:
    """The built-in genome ``g`` came from (by its key; lists saved before keys
    existed match by name), as a fresh copy; None for one the user added."""
    for d in COMMON_GENOMES:
        if (g.origin and g.origin == d.origin) or (not g.origin and g.db and g.db == d.db):
            return CommonGenome.from_dict(d.to_dict())
    if not g.origin:
        for d in COMMON_GENOMES:
            if g.name == d.name:
                return CommonGenome.from_dict(d.to_dict())
    return None


def plan_for(g: CommonGenome):
    """The web_open Plan that opens ``g`` with its tracks."""
    from editbrowser.widgets.web_open import GENOME, Plan

    plan = Plan()
    plan.mode = GENOME
    plan.genome_url = g.genome_url
    plan.genome_label = f"{g.name} {g.subtitle}".strip()
    plan.position = g.position
    plan.session_name = plan.genome_label
    plan.tracks = [(u, {"label": lab} if lab else {}) for u, lab in g.tracks]
    return plan


def needs_resolve(g: CommonGenome) -> bool:
    """True when the genome address is not a genome file (a GenArk accession, an
    assembly hub, a UCSC link): the Open genome window reads it first."""
    from editbrowser.backends import track_hubs as th

    try:
        return th.parse_link(g.genome_url).kind != "genome"
    except Exception:  # noqa: BLE001
        return True




# --------------------------------------------------------------------------- the list

SETTINGS_KEY = "web/common_genomes"


def default_genomes() -> list[CommonGenome]:
    return [CommonGenome.from_dict(g.to_dict()) for g in COMMON_GENOMES]


_OLD_TRACKS = {
    "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/genes/mm39.knownGene.gtf.gz":
    "https://hgdownload.soe.ucsc.edu/gbdb/mm39/gencode/gencodeVM36.bb",
}


def genome_list() -> list[CommonGenome]:
    """The user's list (Common genomes window), else the original one."""
    try:
        raw = QSettings().value(SETTINGS_KEY, "")
        if raw:
            got = [CommonGenome.from_dict(d) for d in json.loads(raw) if isinstance(d, dict)]
            for g in got:
                if g.group in ("Animals and yeast", "Animals and fungi"):
                    g.group = _old_group(g)          # split (qian, 2026-12-10)
                # the mouse GTF had no gene names: UCSC's GENCODE bigBed instead
                g.tracks = [(_OLD_TRACKS.get(u, u), lab) for u, lab in g.tracks]
            return [g for g in got if g.name]
    except Exception:  # noqa: BLE001 - a broken setting falls back to the original
        pass
    return default_genomes()


def save_genome_list(genomes: list[CommonGenome]) -> None:
    QSettings().setValue(SETTINGS_KEY, json.dumps([g.to_dict() for g in genomes]))


def is_customised() -> bool:
    return bool(QSettings().value(SETTINGS_KEY, ""))


def restore_genome_list() -> None:
    QSettings().remove(SETTINGS_KEY)


# --------------------------------------------------------------------------- icons

ICON_DIR = Path(__file__).resolve().parent.parent / "assets" / "species"
_PICTURES = ("svg", "png", "jpg", "jpeg")


SPECIES_FIRST = ["noto-human", "noto-person", "noto-mouse", "noto-rat", "noto-fish", "noto-fly",
                 "noto-worm", "noto-microbe", "noto-seedling", "noto-cooked-rice",
                 "noto-corn", "noto-rice-plant", "noto-beans", "noto-tomato",
                 "human", "mouse", "rat", "fish", "fly", "worm", "yeast", "sprout", "rice",
                 "maize", "wheat", "bean", "tomato"]


def is_colour_icon(icon: str) -> bool:
    """A bundled colour picture (Noto Emoji): drawn as it is, on a white disc."""
    return icon.startswith("noto-") and (ICON_DIR / f"{icon}.svg").is_file()


def is_emoji(icon: str) -> bool:
    return bool(icon) and len(icon) <= 4 and not icon.isascii()


def icon_names() -> list[str]:
    """The bundled icons: the colour ones (species first, then A-Z), then the line
    ones (species first, then A-Z)."""
    have = sorted(p.stem for p in ICON_DIR.glob("*.svg"))
    colour = [n for n in have if n.startswith("noto-")]
    line = [n for n in have if not n.startswith("noto-")]
    first = [n for n in SPECIES_FIRST if n in have]
    return list(dict.fromkeys([n for n in first if n in colour] + colour
                              + [n for n in first if n in line] + line))


def icon_choices() -> list[str]:
    return icon_names()


def icon_file(icon: str) -> Path | None:
    if not icon or is_emoji(icon):
        return None
    p = ICON_DIR / f"{icon}.svg"
    if "/" not in icon and "\\" not in icon and p.is_file():
        return p
    q = Path(icon).expanduser()
    return q if q.is_file() else None


_PIX: dict = {}


def icon_image(icon: str, size: int, color: str = "#ffffff", dpr: float = 1.0) -> QImage | None:
    """``icon`` as a ``size`` px picture; line icons are drawn in ``color``. None
    when there is no such icon or it cannot be read."""
    key = (icon, size, color, round(dpr, 2))
    if key in _PIX:
        return _PIX[key]
    img = None
    path = icon_file(icon)
    try:
        if path is not None:
            px = max(1, int(round(size * dpr)))
            if path.suffix.lower() == ".svg":
                from PySide6.QtSvg import QSvgRenderer

                data = path.read_text(encoding="utf-8", errors="replace")
                r = QSvgRenderer(QByteArray(data.replace("currentColor", color).encode()))
                if r.isValid():
                    img = QImage(px, px, QImage.Format.Format_ARGB32_Premultiplied)
                    img.fill(0)
                    p = QPainter(img)
                    try:
                        p.setRenderHint(QPainter.RenderHint.Antialiasing)
                        vb = r.viewBoxF()
                        w, h = (vb.width(), vb.height()) if not vb.isEmpty() else (1, 1)
                        s = px / max(w, h)
                        r.render(p, QRectF((px - w * s) / 2, (px - h * s) / 2, w * s, h * s))
                    finally:
                        p.end()
            else:
                src = QImage(str(path))
                if not src.isNull():
                    img = src.scaled(px, px, Qt.AspectRatioMode.KeepAspectRatio,
                                     Qt.TransformationMode.SmoothTransformation)
            if img is not None:
                img.setDevicePixelRatio(dpr)
    except Exception:  # noqa: BLE001 - a bad picture shows the first letter instead
        img = None
    if len(_PIX) > 600:
        _PIX.clear()
    _PIX[key] = img
    return img


def _is_user_picture(icon: str) -> bool:
    p = icon_file(icon)
    return p is not None and p.parent != ICON_DIR


# --------------------------------------------------------------------------- tiles


class GenomeTile(QAbstractButton):
    """A coloured square: the species' icon in white, its name and the assembly."""

    W, H = 66, 74
    ICON = 28

    def __init__(self, genome: CommonGenome, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.genome = genome
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setToolTip(genome.describe())
        self.setFixedSize(self.sizeHint())
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def sizeHint(self) -> QSize:  # noqa: N802
        return QSize(self.W, self.H)

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        try:
            paint_tile(p, QRectF(self.rect()), self.genome, self.font(),
                       down=self.isDown(), hot=self.underMouse() or self.hasFocus(),
                       dpr=self.devicePixelRatioF())
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass
        finally:
            p.end()

    def enterEvent(self, event) -> None:  # noqa: N802
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self.update()
        super().leaveEvent(event)


def paint_tile(p: QPainter, rect: QRectF, g: CommonGenome, font: QFont, *,
               down: bool = False, hot: bool = False, dpr: float = 1.0) -> None:
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    r = rect.adjusted(1, 1, -1, -1)
    col = QColor(g.color) if QColor(g.color).isValid() else QColor("#5b7591")
    if down:
        col = col.darker(120)
    elif hot:
        col = col.lighter(115)
    path = QPainterPath()
    path.addRoundedRect(r, 8, 8)
    p.fillPath(path, col)
    s = GenomeTile.ICON
    box = QRectF(r.center().x() - s / 2, r.top() + 7, s, s)
    user_pic = _is_user_picture(g.icon) or is_colour_icon(g.icon)
    img = icon_image(g.icon, 22 if user_pic else s, col.name() if user_pic else "#ffffff", dpr)
    if is_emoji(g.icon):                   # the emoji on a light disc
        d = 32.0
        disc = QRectF(r.center().x() - d / 2, r.top() + 5, d, d)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(255, 255, 255, 235))
        p.drawEllipse(disc)
        f = QFont(font)
        f.setPixelSize(20)
        p.setFont(f)
        p.setPen(QColor("black"))
        p.drawText(disc, int(Qt.AlignmentFlag.AlignCenter), g.icon)
        box = QRectF(box.left(), disc.top(), s, d - 2)
    elif img is not None:
        if user_pic:                       # a colour picture: on a light disc
            d = 32.0
            box = QRectF(r.center().x() - d / 2, r.top() + 5, d, d)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(255, 255, 255, 235))
            p.drawEllipse(box)
            box = QRectF(box.left(), box.top(), d, d)
        w, h = img.width() / dpr, img.height() / dpr
        p.drawImage(QRectF(box.center().x() - w / 2, box.center().y() - h / 2, w, h), img)
        if user_pic:
            box = QRectF(box.left(), box.top(), s, box.height() - 2)
    else:                                  # no icon: the first letter
        f = QFont(font)
        f.setPixelSize(20)
        f.setBold(True)
        p.setFont(f)
        p.setPen(QColor("white"))
        p.drawText(box, int(Qt.AlignmentFlag.AlignCenter), (g.name or "?")[:1].upper())
    p.setPen(QColor("white"))
    f = QFont(font)
    f.setBold(True)
    name_r = QRectF(r.left() + 2, box.bottom() + 4, r.width() - 4, 15)
    for px in (11, 10, 9):                 # long names (Arabidopsis) a little smaller
        f.setPixelSize(px)
        p.setFont(f)
        if p.fontMetrics().horizontalAdvance(g.name) <= name_r.width():
            break
    p.drawText(name_r, int(Qt.AlignmentFlag.AlignCenter),
               p.fontMetrics().elidedText(g.name, Qt.TextElideMode.ElideRight,
                                          int(name_r.width())))
    f2 = QFont(font)
    f2.setPixelSize(9)
    p.setFont(f2)
    p.setPen(QColor(255, 255, 255, 215))
    low = QRectF(r.left() + 2, name_r.bottom(), r.width() - 4, 13)
    p.drawText(low, int(Qt.AlignmentFlag.AlignCenter),
               p.fontMetrics().elidedText(g.subtitle, Qt.TextElideMode.ElideRight,
                                          int(low.width())))


class _AddTile(QAbstractButton):
    """The dashed "+" square after the last tile: add a genome to the list."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setFixedSize(GenomeTile.W, GenomeTile.H)
        self.setToolTip("Add a genome to this list")

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        try:
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            c = self.palette().placeholderText().color()
            if self.underMouse():
                c = self.palette().text().color()
            pen = QPen(c, 1.2, Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawRoundedRect(QRectF(self.rect()).adjusted(1.5, 1.5, -1.5, -1.5), 8, 8)
            p.setPen(QPen(c, 2))
            cx, cy = self.width() / 2, 26.0
            p.drawLine(QPointF(cx - 8, cy), QPointF(cx + 8, cy))
            p.drawLine(QPointF(cx, cy - 8), QPointF(cx, cy + 8))
            f = QFont(self.font())
            f.setPixelSize(10)
            p.setFont(f)
            p.drawText(QRectF(0, 44, self.width(), 16), int(Qt.AlignmentFlag.AlignCenter), "Add")
        except Exception:  # noqa: BLE001
            pass
        finally:
            p.end()

    def enterEvent(self, event) -> None:  # noqa: N802
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self.update()
        super().leaveEvent(event)


def rounded_field(w: QWidget) -> None:
    """The app's text box look: rounded corners, light grey edge, blue edge while
    typing (one line 24 px high, like the drop-downs and buttons beside it)."""
    from editbrowser.widgets import rail_style as rs

    kind = "QPlainTextEdit" if isinstance(w, QPlainTextEdit) else "QLineEdit"
    if not w.objectName():
        w.setObjectName("roundedField")
    name = w.objectName()
    pad = "4px 4px" if kind == "QPlainTextEdit" else "0px 8px"
    w.setStyleSheet(
        f"{kind}#{name} {{ border: 1px solid palette(mid); border-radius: 6px;"
        f" padding: {pad}; background: palette(base); }}"
        f"{kind}#{name}:focus {{ border-color: {rs.ACCENT}; }}")
    if kind == "QLineEdit":
        w.setFixedHeight(24)


class GenomeTiles(QWidget):
    """The tiles by group (small groups share a line of up to 7), a "+" tile at the end and an
    "Edit list" button; ``chosen`` when one is clicked. Right-click a tile to edit
    or remove it. ``address`` (a callable) gives the address typed in the window,
    used to fill in a new genome."""

    chosen = Signal(object)
    reloaded = Signal()
    PER_ROW = 8
    MAX_ROWS = 2             # the window shows 2 lines, the rest scroll (qian 2026-12-17)

    def __init__(self, parent: QWidget | None = None, address=None) -> None:
        super().__init__(parent)
        self._address = address
        self._outer = QVBoxLayout(self)
        self._outer.setContentsMargins(0, 0, 0, 0)
        self._outer.setSpacing(4)
        self.tiles: list[GenomeTile] = []
        self.edit_btn = QPushButton("Edit list", self)
        self.edit_btn.setFlat(True)
        self.edit_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.edit_btn.setStyleSheet("QPushButton { color: palette(link); border: none; "
                                    "font-size: 11px; padding: 0 2px; }"
                                    "QPushButton:hover { text-decoration: underline; }")
        self.edit_btn.setToolTip("Add, change, remove or reorder the common genomes")
        self.edit_btn.clicked.connect(lambda: self.edit())
        # True when the window shows Edit list itself (beside its heading, qian)
        self.edit_outside = False
        self.reload()

    def _clear(self, lay) -> None:
        while lay.count():
            it = lay.takeAt(0)
            w = it.widget()
            if w is not None and w is not self.edit_btn:
                w.hide()
                w.setParent(None)
                w.deleteLater()
            elif it.layout() is not None:
                self._clear(it.layout())

    def reload(self) -> None:
        self._clear(self._outer)
        self.genomes = genome_list()
        self.tiles = []
        groups: dict[str, list] = {}
        for i, g in enumerate(self.genomes):
            groups.setdefault(g.group or "Other", []).append((i, g))
        if not groups:
            groups[""] = []
        names = list(groups)
        # small groups share a line, each with its name above its cards, while the
        # line holds at most PER_ROW cards (qian 2026-12-10); a bigger group takes
        # lines of its own
        lines: list[list] = []
        used = self.PER_ROW + 1
        for gi, name in enumerate(names):
            items = list(groups[name])
            if gi == len(names) - 1:
                items.append((-1, None))              # the "+" tile
            # cards flow on: a group starts in the room left on the line before it
            # and goes on to the next line (qian 2026-12-11), its name over its first
            # card on each line it starts on
            first = True
            while items or first:
                if used >= self.PER_ROW:
                    lines.append([])
                    used = 0
                chunk = items[:self.PER_ROW - used]
                items = items[len(chunk):]
                lines[-1].append((name, chunk))
                used += max(1, len(chunk))
                first = False
        # one grid for every line: room for a full line of cards at the same gap, so
        # no line is squeezed and the columns line up (qian 2026-12-11)
        self.setMinimumWidth(self.PER_ROW * GenomeTile.W + (self.PER_ROW - 1) * 6)
        for li, line in enumerate(lines):
            row = QHBoxLayout()
            row.setSpacing(6)
            for name, chunk in line:
                block = QVBoxLayout()
                block.setSpacing(4)
                lab = QLabel(name, self)
                lab.setStyleSheet("color: palette(placeholder-text); font-size: 11px;")
                block.addWidget(lab)
                self._fit_label(lab, len(chunk))
                tiles = QHBoxLayout()
                tiles.setSpacing(6)
                for i, g in chunk:
                    if g is None:
                        self.add_tile = _AddTile(self)
                        self.add_tile.clicked.connect(self.add)
                        tiles.addWidget(self.add_tile)
                        continue
                    t = GenomeTile(g, self)
                    t.clicked.connect(lambda _c=False, g_=g: self.chosen.emit(g_))
                    t.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
                    t.customContextMenuRequested.connect(
                        lambda pos, i_=i, t_=t: self._tile_menu(i_, t_, pos))
                    tiles.addWidget(t)
                    self.tiles.append(t)
                block.addLayout(tiles)
                row.addLayout(block)
            row.addStretch(1)
            if li == 0 and not self.edit_outside:
                row.addWidget(self.edit_btn, 0, Qt.AlignmentFlag.AlignTop)
            self._outer.addLayout(row)
        self._outer.invalidate()
        self._outer.activate()
        self.adjustSize()
        self.updateGeometry()
        self.reloaded.emit()
        w = self.window()
        if w is not None and w is not self and w.isVisible():
            from PySide6.QtCore import QTimer

            QTimer.singleShot(0, self._fit_window)

    def lines(self) -> int:
        return self._outer.count()

    def height_for_rows(self, n: int) -> int:
        """The height of the first ``n`` lines of cards (with their group names)."""
        hs = [self._outer.itemAt(i).sizeHint().height()
              for i in range(min(n, self._outer.count()))]
        m = self._outer.contentsMargins()
        return sum(hs) + self._outer.spacing() * max(0, len(hs) - 1) + m.top() + m.bottom()

    def _fit_label(self, lab: QLabel, cards: int) -> None:
        """A group name no wider than its cards (a long one ends in "…"), so the
        cards keep one grid across lines."""
        from PySide6.QtGui import QFont, QFontMetrics

        name = lab.text()
        f = QFont(lab.font())
        f.setPixelSize(11)
        w = cards * GenomeTile.W + (cards - 1) * 6
        short = QFontMetrics(f).elidedText(name, Qt.TextElideMode.ElideRight, w)
        if short != name:
            lab.setText(short)
            lab.setToolTip(name)
        lab.setMaximumWidth(w)

    def _fit_window(self) -> None:
        try:
            w = self.window()
            w.setMinimumHeight(0)
            w.setMaximumHeight(16777215)
            if w.layout() is not None:
                w.layout().invalidate()
            if hasattr(w, "fit"):
                w.fit()
            else:
                w.adjustSize()
        except Exception:  # noqa: BLE001
            pass

    def _tile_menu(self, index: int, tile: QWidget, pos) -> None:
        try:
            # act after the menu has closed: closing the Open genome window or
            # starting the editor from inside the menu's loop ends a macOS modal
            # session early ("modalSession has been exited prematurely")
            m = QMenu(self)
            acts = {m.addAction("Open"): lambda: self.chosen.emit(self.genomes[index])}
            m.addSeparator()
            acts[m.addAction("Edit…")] = lambda: self.edit(index)
            acts[m.addAction("Remove")] = lambda: self.remove(index)
            act = m.exec(tile.mapToGlobal(pos))
            m.deleteLater()
            if act in acts:
                QTimer.singleShot(0, acts[act])
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def edit(self, index: int | None = None, new: CommonGenome | None = None) -> bool:
        try:
            d = CommonGenomesDialog(self.window(), select=index, new=new)
            if d.exec() == d.DialogCode.Accepted:
                self.reload()
                return True
        except Exception as exc:  # noqa: BLE001
            QMessageBox.warning(self.window(), "Common genomes", f"Something went wrong.\n\n{exc}")
        return False

    def add(self) -> None:
        """+ Add: straight to the Common genomes window with a new empty card; its
        "Fill in from online genomes…" button picks one from the list (qian
        2026-12-10: one place instead of a two-item menu)."""
        try:
            self.add_custom()
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def add_from_list(self) -> None:
        g = pick_from_list(self.window())
        if g is not None:
            self.edit(new=g)

    def add_custom(self) -> None:
        addr = ""
        try:
            addr = (self._address() if callable(self._address) else "") or ""
        except Exception:  # noqa: BLE001
            addr = ""
        self.edit(new=new_genome(addr.strip()))

    def remove(self, index: int) -> None:
        try:
            gs = genome_list()
            if 0 <= index < len(gs):
                g = gs.pop(index)
                if QMessageBox.question(self.window(), "Common genomes",
                                        f"Remove {g.name} from the common genomes?") \
                        != QMessageBox.StandardButton.Yes:
                    return
                save_genome_list(gs)
                self.reload()
        except Exception:  # noqa: BLE001
            pass


_ICON_WORDS = [
    ("noto-human", ("human", "homo sapiens")), ("noto-monkey", ("chimp", "macaque",
     "gorilla", "orangutan", "monkey", "baboon", "marmoset", "lemur")),
    ("noto-rat", ("rat", "rattus")), ("noto-mouse", ("mouse", "mus musculus")),
    ("noto-fish", ("fish", "zebrafish", "danio", "salmon", "trout", "medaka", "cod")),
    ("noto-fly", ("fruit fly", "drosophila")), ("noto-mosquito", ("mosquito",
     "anopheles", "aedes")), ("noto-bee", ("bee", "apis")),
    ("noto-chicken", ("chicken", "gallus")), ("noto-bird", ("bird", "finch", "duck",
     "zebra finch", "turkey", "sparrow", "owl", "eagle")),
    ("noto-dog", ("dog", "canis")), ("noto-cat", ("cat", "felis")),
    ("noto-cow", ("cow", "cattle", "bos taurus")), ("noto-pig", ("pig", "sus scrofa")),
    ("noto-horse", ("horse", "equus")), ("noto-rabbit", ("rabbit", "oryctolagus")),
    ("noto-frog", ("frog", "xenopus")), ("noto-snake", ("snake",)),
    ("noto-microbe", ("yeast", "saccharomyces", "bacteria", "coli")),
    ("noto-mushroom", ("fungus", "mushroom", "aspergillus", "neurospora")),
    ("noto-corn", ("maize", "zea mays", "corn")), ("noto-rice-plant", ("rice", "oryza")),
    ("noto-tomato", ("tomato", "solanum lycopersicum")), ("noto-potato", ("potato",
     "solanum tuberosum")), ("noto-grapes", ("grape", "vitis")),
    ("noto-beans", ("soybean", "glycine max", "bean")), ("noto-seedling",
     ("arabidopsis", "thale cress")), ("noto-herb", ("wheat", "barley", "triticum",
     "hordeum")), ("noto-pine", ("pine", "spruce")), ("noto-tree", ("poplar", "tree")),
]


def icon_guess(text: str) -> str:
    """An icon for a genome from its names ("Rat", "Zea mays"), else ""."""
    low = f" {(text or '').lower()} "
    for icon, words in _ICON_WORDS:
        for w in words:
            if f" {w} " in low or f" {w}," in low or f"({w}" in low or f" {w})" in low:
                return icon if icon_file(icon) is not None else ""
    return ""


def pick_from_list(parent, g: CommonGenome | None = None) -> CommonGenome | None:
    """A card filled in from a genome picked in Browse online genomes (``g``
    changed when given), or None."""
    from editbrowser.widgets.genome_finder import AvailableGenomesDialog, card_for

    d = AvailableGenomesDialog(parent, pick="Use this genome")
    if d.exec() != d.DialogCode.Accepted or d.picked is None:
        return None
    return card_for(d.picked, g)


def new_genome(address: str = "") -> CommonGenome:
    """A new entry; ``address`` (a typed genome address) fills in the genome."""
    name = ""
    if address:
        name = Path(address.split("?")[0].rstrip("/")).name
        for suf in (".gz", ".2bit", ".fa", ".fasta", ".fna"):
            if name.lower().endswith(suf):
                name = name[: -len(suf)]
    return CommonGenome(name=name[:30], assembly="", db="", color=COLORS[len(name) % len(COLORS)],
                        genome=address, icon="noto-dna", group=MY_GENOMES, origin="user")


# --------------------------------------------------------------------------- the editor

COLORS = ["#8e3b2f", "#b0483a", "#b5473a", "#b08a2e", "#8a7a3a", "#5d8a3a", "#4f7d4a",
          "#2f7d74", "#5b7591", "#3d4f8f", "#7a4a78", "#6b6b6b"]


def _size(n: int) -> str:
    if n >= 1_000_000:
        return f"{n / 1e6:.1f} Mb"
    if n >= 1000:
        return f"{n / 1e3:.1f} kb"
    return f"{n} bp"


def _tracks_text(tracks) -> str:
    return "\n".join(f"{u}  {lab}".rstrip() for u, lab in tracks)


def parse_tracks(text: str) -> list[tuple[str, str]]:
    """One track a line: the address, then (after a space) its name."""
    out = []
    for raw in text.splitlines():
        t = raw.strip()
        if not t or t.startswith("#"):
            continue
        parts = t.split(None, 1)
        out.append((parts[0], parts[1].strip() if len(parts) > 1 else ""))
    return out


def _icon_for_list(icon: str, color: str) -> QIcon:
    img = icon_image(icon, 18, "#ffffff", 2.0)
    pm = QPixmap(48, 48)
    pm.setDevicePixelRatio(2.0)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    try:
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(color) if QColor(color).isValid() else QColor("#6b6b6b"))
        p.drawRoundedRect(QRectF(0, 0, 24, 24), 5, 5)
        if is_emoji(icon):
            p.setBrush(QColor(255, 255, 255, 235))
            p.drawEllipse(QRectF(2, 2, 20, 20))
            f = QFont()
            f.setPixelSize(13)
            p.setFont(f)
            p.setPen(QColor("black"))
            p.drawText(QRectF(0, 0, 24, 24), int(Qt.AlignmentFlag.AlignCenter), icon)
        elif img is not None and (is_colour_icon(icon) or _is_user_picture(icon)):
            p.setBrush(QColor(255, 255, 255, 235))
            p.drawEllipse(QRectF(1.5, 1.5, 21, 21))
            p.drawImage(QRectF(5, 5, 14, 14), img)
        elif img is not None:
            p.drawImage(QRectF(3, 3, 18, 18), img)
    finally:
        p.end()
    return QIcon(pm)


class _Swatch(QAbstractButton):
    def __init__(self, color: str, parent=None) -> None:
        super().__init__(parent)
        self.color = color
        self.setCheckable(True)
        self.setFixedSize(20, 20)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setToolTip(color)

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        try:
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(self.color))
            p.drawRoundedRect(QRectF(2, 2, 16, 16), 4, 4)
            if self.isChecked():
                p.setPen(QPen(self.palette().text().color(), 1.6))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRoundedRect(QRectF(0.8, 0.8, 18.4, 18.4), 5, 5)
        except Exception:  # noqa: BLE001
            pass
        finally:
            p.end()


def _dialog_base():
    from editbrowser.widgets.dialogs import Dialog

    return Dialog


_HEADER = Qt.ItemDataRole.UserRole + 1     # a group heading row (its group name)


def grouped(genomes: list) -> list:
    """The genomes with each group together, groups in the order of their first
    genome, list order within a group (how the cards show them)."""
    order: dict[str, int] = {}
    for g in genomes:
        order.setdefault(g.group or "Other", len(order))
    return sorted(genomes, key=lambda g: order[g.group or "Other"])   # stable


class _GroupedList(QListWidget):
    """The genome list of Edit list with a heading row over each group (qian
    2026-12-11). currentRow / setCurrentRow count genomes, not rows; headings
    cannot be picked or dragged."""

    genomeChanged = Signal(int)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.rows: list[int] = []            # genome index -> row
        self.currentRowChanged.connect(lambda r: self.genomeChanged.emit(self.genome_of(r)))

    def genome_of(self, row: int) -> int:
        try:
            return self.rows.index(row)
        except ValueError:
            return -1

    def currentRow(self) -> int:  # noqa: N802
        return self.genome_of(super().currentRow())

    def setCurrentRow(self, i: int) -> None:  # noqa: N802
        super().setCurrentRow(self.rows[i] if 0 <= i < len(self.rows) else -1)

    def add_header(self, name: str) -> None:
        it = QListWidgetItem(name or "Other")
        it.setFlags(Qt.ItemFlag.ItemIsEnabled)
        it.setData(_HEADER, name or "Other")
        f = QFont(self.font())
        f.setPointSizeF(max(8.0, f.pointSizeF() - 2))
        f.setBold(True)
        it.setFont(f)
        it.setForeground(QColor("#8a8a8a"))
        self.addItem(it)


class CommonGenomesDialog(_dialog_base()):
    """Edit the Common genomes: a list on the left (drag or ↑ ↓ to reorder), the
    selected genome's details on the right. Save keeps it; Restore the original
    list goes back to the list the app came with."""

    def __init__(self, parent: QWidget | None, *, select: int | None = None,
                 new: CommonGenome | None = None) -> None:
        super().__init__(parent, "Common genomes",
                         subtitle="The genomes shown at the top of Open from the web",
                         width=0)
        self.genomes = genome_list()
        self._loading = False
        row = QHBoxLayout()
        row.setSpacing(12)
        self.body.addLayout(row)
        # left: the list
        left = QVBoxLayout()
        left.setSpacing(6)
        self.list = _GroupedList(self)
        self.list.setIconSize(QSize(24, 24))
        self.list.setMinimumWidth(0)
        self.list.setMinimumHeight(360)
        self.list.setDragDropMode(QAbstractItemView.DragDropMode.InternalMove)
        # dragging a row: Qt moves it as remove + insert (no rowsMoved), so the order
        # is read back from the rows themselves (qian 2026-12-11: the cards kept the
        # old order)
        lm = self.list.model()
        for sig in (lm.rowsMoved, lm.rowsInserted, lm.rowsRemoved, lm.layoutChanged):
            sig.connect(lambda *_a: QTimer.singleShot(0, self._sync_order))
        self.list.genomeChanged.connect(self._show)
        left.addWidget(self.list, 1)
        btns = QHBoxLayout()
        btns.setSpacing(4)
        # four small square buttons, so the list column stays narrow (qian)
        self.add_btn = self._small("+", self._add, "Add a genome card")
        self.remove_btn = self._small("−", self._remove, "Remove the selected genome")
        self.up_btn = self._small("↑", lambda: self._move(-1), "Move up")
        self.down_btn = self._small("↓", lambda: self._move(1), "Move down")
        for b in (self.add_btn, self.remove_btn, self.up_btn, self.down_btn):
            b.setMinimumWidth(0)
            b.setStyleSheet(b.styleSheet() + " QPushButton#helpButton { padding: 0px; min-width: 30px; max-width: 30px;"
                            " font-size: 14px; }")
            b.setFixedSize(30, 24)
            btns.addWidget(b)
        btns.addStretch(1)
        left.addLayout(btns)
        holder = QWidget(self)
        holder.setLayout(left)
        left.setContentsMargins(0, 0, 0, 0)
        holder.setFixedWidth(190)
        row.addWidget(holder)
        # right: the details
        right = QVBoxLayout()
        right.setSpacing(6)
        form = QFormLayout()
        form.setHorizontalSpacing(10)
        form.setVerticalSpacing(6)
        form.setLabelAlignment(Qt.AlignmentFlag.AlignRight)
        self.name = QLineEdit(self)
        self.name.setPlaceholderText("The name on the card")
        self.label = QLineEdit(self)
        self.label.setPlaceholderText("hg38 (the small text under the name on the card)")
        # the app's rounded drop-down with a thin chevron (as in the side panel)
        from editbrowser.widgets import rail_style as rs

        self.group = rs.combo(self)
        self.group.setEditable(True)
        self.group.setFont(self.font())
        self.group.setFixedHeight(max(22, self.name.sizeHint().height()))
        qss = rs.RAIL_QSS[rs.RAIL_QSS.index("QComboBox#railCombo {"):]
        qss = qss[:qss.index("QComboBox#railCombo::down-arrow")]
        self.group.setStyleSheet(
            qss + "QComboBox#railCombo::down-arrow { image: none; width: 0px; height: 0px; }"
            " QComboBox#railCombo QLineEdit { border: none; background: transparent;"
            " padding: 0px; }")
        self.genome = QLineEdit(self)
        self.genome.setPlaceholderText("A 2bit or FASTA address, a GenArk accession, a hub "
                                       "or a UCSC link")
        self.position = QLineEdit(self)
        self.position.setPlaceholderText("Optional, for example chr17:7,661,779-7,687,538")
        self.position.setToolTip("The place the browser shows first when this genome "
                                 "opens: a chromosome and a range, such as "
                                 "chr17:7,661,779-7,687,538 (TP53 in human). Leave it "
                                 "empty to start at the first chromosome.")
        self.position_note = QLabel("", self)
        self.position_note.setStyleSheet("font-size: 11px;")
        self.position.textChanged.connect(self._check_position)
        self.tracks = QPlainTextEdit(self)
        self.tracks.setPlaceholderText("One track a line: its address, then its name\n"
                                       "https://example.org/genes.bb  Genes")
        self.tracks.setMinimumHeight(96)
        self.tracks.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        # the rounded look of the address boxes in Open from the web (qian
        # 2026-12-17)
        for w in (self.name, self.label, self.genome, self.position):
            rounded_field(w)
        rounded_field(self.tracks)
        self.group.setFixedHeight(24)
        # one clear way to fill the whole card from the online genomes list (qian)
        # right under the Name field (qian 2026-12-11)
        self.choose_btn = self._small("Fill in from online genomes…", self._choose_genome,
                                      "Pick a genome from the online genomes list (UCSC, "
                                      "GenArk, Ensembl and others). Fills in the name, the "
                                      "label, the group, the genome, where it "
                                      "opens and the icon.")
        form.addRow("Name", self.name)
        fill_row = QHBoxLayout()
        fill_row.setContentsMargins(0, 0, 0, 2)
        fill_row.addWidget(self.choose_btn)
        fill_row.addStretch(1)
        form.addRow("", fill_row)
        form.addRow("Label", self.label)
        form.addRow("Group", self.group)
        form.addRow("Genome", self.genome)
        pos_box = QVBoxLayout()
        pos_box.setSpacing(1)
        pos_box.addWidget(self.position)
        pos_box.addWidget(self.position_note)
        form.addRow("Opens at", pos_box)
        form.addRow("Tracks", self.tracks)
        # colour
        colours = QHBoxLayout()
        colours.setSpacing(2)
        self.swatches = []
        for c in COLORS:
            s = _Swatch(c, self)
            s.clicked.connect(lambda _c=False, c_=c: self._set_color(c_))
            colours.addWidget(s)
            self.swatches.append(s)
        # no "Other…" (qian 2026-12-11); a colour saved before still shows on its card
        colours.addStretch(1)
        form.addRow("Colour", colours)
        # icon
        self.icons = QListWidget(self)
        self.icons.setViewMode(QListView.ViewMode.IconMode)
        self.icons.setIconSize(QSize(24, 24))
        self.icons.setGridSize(QSize(32, 32))
        self.icons.setMovement(QListView.Movement.Static)
        self.icons.setResizeMode(QListView.ResizeMode.Adjust)
        # three whole rows in a framed box of its own height, so the button below
        # always keeps its own row (qian 2026-12-10: it overlapped on the Mac)
        self.icons.setFixedHeight(3 * 32 + 12)
        self.icons.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        self.icons.verticalScrollBar().setSingleStep(16)
        self.icons.setStyleSheet("QListWidget { border: 1px solid #d4d4d4; border-radius: 6px;"
                                 " background: palette(base); padding: 4px; }"
                                 "QListWidget::item { border-radius: 5px; }"
                                 "QListWidget::item:selected { background: palette(highlight); }")
        self.icons.setMinimumWidth(330)
        self.icons.setSpacing(0)
        self.icons.itemClicked.connect(lambda it: self._set_icon(it.data(Qt.ItemDataRole.UserRole)))
        for n in icon_choices():
            it = QListWidgetItem("")
            it.setData(Qt.ItemDataRole.UserRole, n)
            it.setToolTip(n.replace("noto-", "").replace("-", " ").capitalize())
            self.icons.addItem(it)
        # the grid and its button in a box of their own, as tall as both need, so
        # the button can never be drawn over the grid (qian 2026-12-11, on the Mac)
        icon_panel = QWidget(self)
        iconbox = QVBoxLayout(icon_panel)
        iconbox.setContentsMargins(0, 0, 0, 2)
        iconbox.setSpacing(10)
        iconbox.addWidget(self.icons)
        pic = QHBoxLayout()
        self.pic_btn = self._small("Add your own icons…", self._pick_picture,
                                   "An SVG or PNG file of your own")
        self.pic_btn.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)
        pic.addWidget(self.pic_btn)
        self.pic_label = QLabel("", self)
        self.pic_label.setStyleSheet("color: palette(placeholder-text); font-size: 11px;")
        pic.addWidget(self.pic_label, 1)
        iconbox.addLayout(pic)
        icon_panel.setMinimumHeight(self.icons.height() + 10 + self.pic_btn.sizeHint().height()
                                    + 6)
        icon_panel.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        form.addRow("Icon", icon_panel)
        right.addLayout(form)
        # a preview of the tile
        self.preview = _Preview(self)
        prow = QHBoxLayout()
        self.reset_btn = self._small("Restore this genome", self._reset_one,
                                     "Put this genome's links, name, tracks, colour and "
                                     "icon back as the app came with them")
        prow.setSpacing(8)
        prow.addWidget(self.reset_btn)
        prow.addStretch(1)
        prow.addWidget(QLabel("Looks like", self))
        prow.addWidget(self.preview)
        right.addLayout(prow)
        right.addStretch(1)
        row.addLayout(right, 1)
        self.hint("Tracks can be BAM, bigWig, bigBed, VCF, GFF and other track files. A "
                  "genome given as a GenArk accession, a hub or a UCSC link is read when "
                  "you open it. Drag a genome to reorder it within its group; drop it among "
                  "another group to move its whole group there.")
        for w in (self.name, self.label, self.genome, self.position):
            w.textEdited.connect(self._store)
        self.group.editTextChanged.connect(self._store)
        self.group.activated.connect(lambda *_a: QTimer.singleShot(
            0, lambda: self._regroup(self._current(), True)))
        if self.group.lineEdit() is not None:
            self.group.lineEdit().editingFinished.connect(
                lambda: self._regroup(self._current(), True))
        self.tracks.textChanged.connect(self._store)
        self.button("Restore the original list", self._restore, left=True)
        self.button("Cancel", self.reject)
        self.save_btn = self.button("Save", self.accept, default=True)
        # never smaller than the form needs, so no row is drawn over another
        self.setMinimumHeight(self.minimumSizeHint().height())
        if self.layout() is not None:     # and kept so after the Mac's fonts are applied
            self.layout().setSizeConstraint(QLayout.SizeConstraint.SetMinimumSize)
        self.resize(800, max(700, self.minimumHeight()))
        self._fill_list()
        if new is not None:
            self.genomes.append(new)
            self._fill_list()
            self.list.setCurrentRow(len(self.genomes) - 1)
            self.name.setFocus()
        else:
            self.list.setCurrentRow(select if select is not None and
                                    0 <= select < len(self.genomes) else 0)

    # helpers ------------------------------------------------------------------
    def _small(self, text: str, slot, tip: str = "") -> QPushButton:
        from editbrowser.widgets.dialogs import footer_button

        b = footer_button(text, self, self.c)
        # laid out by what is drawn: the Mac's button margins made rows overlap
        b.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)
        b.clicked.connect(lambda _c=False: slot())
        if tip:
            b.setToolTip(tip)
        return b

    def _current(self) -> CommonGenome | None:
        i = self.list.currentRow()
        return self.genomes[i] if 0 <= i < len(self.genomes) else None

    def _fill_list(self, select: CommonGenome | None = None) -> None:
        cur = self.list.currentRow()
        keep = select if select is not None else (
            self.genomes[cur] if 0 <= cur < len(self.genomes) else None)
        self.genomes = grouped(self.genomes)
        self._loading = True
        try:
            self.list.clear()
            self.list.rows = []
            last = None
            for g in self.genomes:
                if (g.group or "Other") != last:
                    last = g.group or "Other"
                    self.list.add_header(last)
                it = QListWidgetItem(_icon_for_list(g.icon, g.color), self._list_text(g))
                it.setToolTip(g.genome_url)
                it.setData(Qt.ItemDataRole.UserRole, id(g))
                it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsDropEnabled)
                self.list.rows.append(self.list.count())
                self.list.addItem(it)
            self._fill_groups()
        finally:
            self._loading = False
        if keep is not None and any(x is keep for x in self.genomes):
            self.list.setCurrentRow(next(k for k, x in enumerate(self.genomes) if x is keep))
        elif 0 <= cur < len(self.genomes):
            self.list.setCurrentRow(cur)
        self.remove_btn.setEnabled(bool(self.genomes))

    def _fill_groups(self) -> None:
        text = self.group.currentText()
        self.group.blockSignals(True)
        self.group.clear()
        seen = list(dict.fromkeys(GROUPS + [g.group for g in self.genomes if g.group]))
        self.group.addItems(seen)
        self.group.setEditText(text)
        self.group.blockSignals(False)

    def _refresh_item(self) -> None:
        g, it = self._current(), self.list.currentItem()
        if g is not None and it is not None:
            self._name_rows()
            it.setIcon(_icon_for_list(g.icon, g.color))
            it.setToolTip(g.genome_url)
        self.preview.genome = g
        self.preview.update()

    def _show(self, i: int) -> None:
        if self._loading:
            return
        g = self._current()
        self._loading = True
        try:
            for w in (self.name, self.label, self.genome, self.position, self.tracks,
                      self.group, self.icons, self.pic_btn):
                w.setEnabled(g is not None)
            g = g or CommonGenome("", "", "", COLORS[0])
            self.name.setText(g.name)
            self.label.setText(g.subtitle)
            self.group.setEditText(g.group)
            self.genome.setText(g.genome_url)
            self.position.setText(g.position)
            self.tracks.setPlainText(_tracks_text(g.tracks))
            self._mark_color(g.color)
            self._mark_icon(g.icon)
        finally:
            self._loading = False
        cur = self._current()
        orig = original_of(cur) if cur is not None else None
        self.reset_btn.setEnabled(orig is not None
                                  and orig.to_dict() != cur.to_dict())
        self.reset_btn.setVisible(orig is not None)   # only for the app's own genomes
        self.reset_btn.setToolTip(
            "Put this genome's links, name, tracks, colour and icon back as the app came "
            "with them" if orig is not None else "Only for the genomes the app came with")
        self.up_btn.setEnabled(i > 0)
        self.down_btn.setEnabled(0 <= i < len(self.genomes) - 1)
        self._refresh_item()

    def _mark_color(self, color: str) -> None:
        for s in self.swatches:
            s.setChecked(s.color.lower() == (color or "").lower())
        for k in range(self.icons.count()):
            it = self.icons.item(k)
            it.setIcon(_icon_for_list(it.data(Qt.ItemDataRole.UserRole), color))

    def _mark_icon(self, icon: str) -> None:
        self.icons.clearSelection()
        for k in range(self.icons.count()):
            it = self.icons.item(k)
            if it.data(Qt.ItemDataRole.UserRole) == icon:
                it.setSelected(True)
                self.icons.scrollToItem(it)
        self.pic_label.setText(Path(icon).name if _is_user_picture(icon) else "")

    # edits --------------------------------------------------------------------
    def _store(self, *_a) -> None:
        if self._loading:
            return
        g = self._current()
        if g is None:
            return
        g.name = self.name.text().strip()
        g.group = self.group.currentText().strip()
        g.position = self.position.text().strip()
        g.tracks = parse_tracks(self.tracks.toPlainText())
        addr = self.genome.text().strip()
        if addr != g.genome_url:            # a new address: no longer UCSC's own db
            g.genome, g.db = addr, ""
        lab = self.label.text().strip()
        if lab != g.subtitle:
            g.label = lab
        self._refresh_item()
        self._update_reset()
        if [id(x) for x in grouped(self.genomes)] != [id(x) for x in self.genomes]:
            QTimer.singleShot(0, lambda g_=g: self._regroup(g_))

    def _regroup(self, g, force: bool = False) -> None:
        try:
            if g is None or [id(x) for x in grouped(self.genomes)] == \
                    [id(x) for x in self.genomes]:
                return
            if not force and self.group.lineEdit() is not None \
                    and self.group.lineEdit().hasFocus():
                return                  # still typing the group: moved when done
            self._fill_list(select=g)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def _check_position(self, *_a) -> bool:
        """A note under Opens at: how wide the place is, or that it is not one.
        True when the text can be used (empty, a chromosome name, or chr:start-end)."""
        text = self.position.text().strip()
        ok, note, warn = True, "", False
        if text:
            from editbrowser.backends import genome_tracks as gt

            try:
                loc = gt.parse_locus(text)
            except Exception:  # noqa: BLE001
                loc = None
            if loc is not None:
                width = loc[2] - loc[1] + 1
                note = f"Shows {_size(width)} of {loc[0]}"
                if width > 5_000_000:
                    note += "; check the numbers if you meant a gene"
                    warn = True
            elif " " in text or ":" in text:
                ok, note, warn = False, ("Not a place the browser can read; use "
                                         "chromosome:start-end"), True
            else:
                note = f"Shows {text}"
        c = "#c0392b" if warn else "palette(placeholder-text)"
        self.position_note.setStyleSheet(f"font-size: 11px; color: {c};")
        self.position_note.setText(note)
        self.position_note.setVisible(bool(note))
        return ok

    def _update_reset(self) -> None:
        g = self._current()
        orig = original_of(g) if g is not None else None
        self.reset_btn.setEnabled(orig is not None and orig.to_dict() != g.to_dict())

    def _set_color(self, color: str) -> None:
        g = self._current()
        if g is None:
            return
        g.color = color
        self._mark_color(color)
        self._refresh_item()
        self._update_reset()

    def _pick_color(self) -> None:
        g = self._current()
        if g is None:
            return
        c = QColorDialog.getColor(QColor(g.color), self, "Tile colour")
        if c.isValid():
            self._set_color(c.name())

    def _set_icon(self, icon: str) -> None:
        g = self._current()
        if g is None or not icon:
            return
        g.icon = icon
        self._mark_icon(icon)
        self._refresh_item()
        self._update_reset()

    def _pick_picture(self) -> None:
        path, _f = QFileDialog.getOpenFileName(
            self, "Icon picture", str(Path.home()),
            "Pictures (" + " ".join(f"*.{e}" for e in _PICTURES) + ")")
        if path:
            self._set_icon(path)

    def _add(self) -> None:
        """+ : a new empty card; "Fill in from online genomes…" fills it."""
        try:
            self._add_custom()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _add_from_list(self) -> None:
        g = pick_from_list(self)
        if g is None:
            return
        cur = self._current()
        if cur is not None and cur.origin == "user":
            g.group = cur.group
        self.genomes.append(g)
        self._fill_list()
        self.list.setCurrentRow(len(self.genomes) - 1)

    def _choose_genome(self) -> None:
        g = self._current()
        if g is None:
            return
        if pick_from_list(self, g) is None:   # fills the whole card (qian)
            return
        self._show(self.list.currentRow())
        self._refresh_item()
        self._update_reset()

    def _add_custom(self) -> None:
        g = new_genome()
        cur = self._current()
        if cur is not None:
            g.group = cur.group
        self.genomes.append(g)
        self._fill_list()
        self.list.setCurrentRow(len(self.genomes) - 1)
        self.name.setFocus()

    def _remove(self) -> None:
        i = self.list.currentRow()
        if 0 <= i < len(self.genomes):
            self.genomes.pop(i)
            self._fill_list()
            self.list.setCurrentRow(min(i, len(self.genomes) - 1))
            self._show(self.list.currentRow())

    def _move(self, step: int) -> None:
        """↑ ↓: one place within the group; at the group's edge the whole group
        changes places with the group next to it."""
        i = self.list.currentRow()
        j = i + step
        if not (0 <= i < len(self.genomes) and 0 <= j < len(self.genomes)):
            return
        g = self.genomes[i]
        grp = g.group or "Other"
        if (self.genomes[j].group or "Other") == grp:
            self.genomes[i], self.genomes[j] = self.genomes[j], self.genomes[i]
        else:
            order = list(dict.fromkeys((x.group or "Other") for x in self.genomes))
            a = order.index(grp)
            b = a + (1 if step > 0 else -1)
            if not 0 <= b < len(order):
                return
            order[a], order[b] = order[b], order[a]
            rank = {name: n for n, name in enumerate(order)}
            self.genomes = sorted(self.genomes, key=lambda x: rank[x.group or "Other"])
        self._fill_list(select=g)

    def _list_text(self, g: CommonGenome) -> str:
        """The row's name; two genomes of the same name show their assembly too."""
        name = g.name or "(no name)"
        if sum(1 for x in self.genomes if x.name == g.name) > 1:
            what = g.label or g.db or g.assembly
            if what:
                name = f"{name} ({what})"
        return name

    def _name_rows(self) -> None:
        for k, row in enumerate(self.list.rows):
            it = QListWidget.item(self.list, row)
            if it is not None and k < len(self.genomes):
                it.setText(self._list_text(self.genomes[k]))

    def _sync_order(self) -> None:
        """After a drag: a genome moved within its group keeps its new place; one
        dropped among another group takes its whole group there instead (groups do
        not mix, qian 2026-12-11)."""
        try:
            if self._loading:
                return
            by = {id(g): g for g in self.genomes}
            keys = [QListWidget.item(self.list, k).data(Qt.ItemDataRole.UserRole)
                    for k in range(QListWidget.count(self.list))]
            keys = [k for k in keys if k is not None]
            if sorted(keys) != sorted(by):
                return
            new = [by[k] for k in keys]
            old = self.genomes
            if [id(g) for g in new] == [id(g) for g in old]:
                if self.list.rows != [QListWidget.row(self.list, QListWidget.item(
                        self.list, r)) for r in self.list.rows]:
                    self._fill_list()
                return
            moved = next((g for g in new if [x for x in new if x is not g]
                          == [x for x in old if x is not g]), None)
            if moved is None:
                self.genomes = new
                self._fill_list()
                return
            grp = moved.group or "Other"
            rest = [x for x in new if x is not moved]
            k = new.index(moved)
            prev = rest[k - 1] if k > 0 else None
            nxt = rest[k] if k < len(rest) else None
            same = [x for x in (prev, nxt) if x is not None and (x.group or "Other") == grp]
            if same:                          # within its own group
                self.genomes = new
            else:                             # among another group: move the group
                up = k < old.index(moved)
                target = (nxt if up else prev) or (prev if up else nxt)
                order = list(dict.fromkeys((g.group or "Other") for g in old))
                order.remove(grp)
                t = order.index(target.group or "Other") if target is not None else 0
                order.insert(t if up else t + 1, grp)
                rank = {name: n for n, name in enumerate(order)}
                self.genomes = sorted(old, key=lambda g: rank[g.group or "Other"])
            self._fill_list(select=moved)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def _reset_one(self) -> None:
        i = self.list.currentRow()
        if not 0 <= i < len(self.genomes):
            return
        orig = original_of(self.genomes[i])
        if orig is None:
            return
        orig.group = orig.group or self.genomes[i].group
        self.genomes[i] = orig
        self._fill_list()
        self.list.setCurrentRow(i)
        self._show(i)

    def _restore(self) -> None:
        if QMessageBox.question(self, "Common genomes",
                                "Go back to the list the app came with? Genomes you "
                                "added or changed are removed.") \
                != QMessageBox.StandardButton.Yes:
            return
        self.genomes = default_genomes()
        self._restored = True
        self._fill_list()
        self.list.setCurrentRow(0)

    def accept(self) -> None:
        self._sync_order()
        self.genomes = grouped(self.genomes)
        for i, g in enumerate(self.genomes):
            if not g.name or not g.genome_url:
                self.list.setCurrentRow(i)
                QMessageBox.information(self, "Common genomes",
                                        "Each genome needs a name and a genome address.")
                (self.name if not g.name else self.genome).setFocus()
                return
        for i, g in enumerate(self.genomes):
            self.list.setCurrentRow(i)
            if not self._check_position():
                QMessageBox.information(self, "Common genomes",
                                        f"{g.name}: Opens at is not a place the browser "
                                        "can read. Use chromosome:start-end, for example "
                                        "chr17:7,661,779-7,687,538, or leave it empty.")
                self.position.setFocus()
                return
        if getattr(self, "_restored", False) and \
                [g.to_dict() for g in self.genomes] == [g.to_dict() for g in default_genomes()]:
            restore_genome_list()
        else:
            save_genome_list(self.genomes)
        super().accept()


class _Preview(QWidget):
    def __init__(self, dlg) -> None:
        super().__init__(dlg)
        self.genome = None
        self.setFixedSize(GenomeTile.W, GenomeTile.H)

    def paintEvent(self, _e) -> None:  # noqa: N802
        if self.genome is None:
            return
        p = QPainter(self)
        try:
            paint_tile(p, QRectF(self.rect()), self.genome, self.font(),
                       dpr=self.devicePixelRatioF())
        except Exception:  # noqa: BLE001
            pass
        finally:
            p.end()
