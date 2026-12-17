"""Save session as, in the app's own window: the format, and the file (a path field
with Browse…). The macOS save panel hides its type menu, so the format is chosen
here (qian 2026-12-17); every format is listed, those that cannot hold this
session grey with the reason."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import (QDialog, QFileDialog, QLineEdit, QMessageBox, QSizePolicy,
                               QWidget)

from editbrowser.widgets import rail_style as rs
from editbrowser.widgets.dialogs import Dialog, footer_button

LAST_KEY = "sessions/save_format"

# one plain line per format, shown under the drop-down
WHAT = {
    ".ebsession": "Everything: tracks, settings, bookmarks and notes. Opens in EditBrowser.",
    ".xml": "Opens in IGV (File › Open Session). EditBrowser opens it with nothing lost.",
    ".jbrowse": "Opens in JBrowse Desktop (File › Open). EditBrowser opens it with "
                "nothing lost.",
}
ONLY_EDITBROWSER = ("IGV and JBrowse are grey: they cannot read files from your "
                    "server (sftp), which this session has.")


class SaveSessionDialog(Dialog):
    def __init__(self, parent: QWidget | None, formats, start: Path) -> None:
        super().__init__(parent, "Save session as", width=540)
        from editbrowser.backends import genome_tracks as gt

        self.gt = gt
        self.allowed = {suffix for _f, suffix in formats}
        self.box = box = rs.combo(self)
        model = box.model()
        for label, suffix in gt.SAVE_FORMATS:
            box.addItem(label.split(" (")[0] + f" ({suffix})", suffix)
            if suffix not in self.allowed:
                item = model.item(box.count() - 1)
                item.setEnabled(False)
                item.setToolTip(ONLY_EDITBROWSER)
        last = str(QSettings().value(LAST_KEY, "") or "")
        i = box.findData(last) if last in self.allowed else -1
        if i < 0:
            i = next(k for k in range(box.count()) if box.itemData(k) in self.allowed)
        box.setCurrentIndex(i)
        box.setMinimumWidth(260)
        self.row("Format", box)
        self.what = self.hint(WHAT.get(box.currentData(), ""))
        if len(self.allowed) < len(gt.SAVE_FORMATS):
            self.hint(ONLY_EDITBROWSER)

        self.field = QLineEdit(self)
        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        self.field.setFixedHeight(RAIL_FIELD_H + 8)
        browse = footer_button("Browse…", self, self.c)
        browse.clicked.connect(self._browse)
        browse.setMinimumWidth(browse.fontMetrics().horizontalAdvance("Browse…") + 32)
        browse.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        r = self.row("File", self.field, browse, stretch=False)
        r.setStretchFactor(self.field, 1)
        self.field.setText(str(self._with_ending(Path(start))))
        box.currentIndexChanged.connect(self._format_changed)
        self.ok_cancel("Save")

    def suffix(self) -> str:
        return str(self.box.currentData())

    def _with_ending(self, path: Path) -> Path:
        """``path`` with the chosen format's ending in place of any session ending."""
        return path.with_name(self.gt.session_stem(path) + self.suffix())

    def _format_changed(self, _i: int) -> None:
        self.what.setText(WHAT.get(self.suffix(), ""))
        text = self.field.text().strip()
        if text:
            self.field.setText(str(self._with_ending(Path(text).expanduser())))

    def _browse(self) -> None:
        label = next(f for f, s in self.gt.SAVE_FORMATS if s == self.suffix())
        cur = self.field.text().strip()
        got, _f = QFileDialog.getSaveFileName(self, "Save session as", cur, label)
        if got:
            self.field.setText(str(self._with_ending(Path(got))))

    def path(self) -> Path | None:
        text = self.field.text().strip()
        if not text:
            return None
        return self._with_ending(Path(text).expanduser())

    def accept(self) -> None:
        out = self.path()
        if out is None:
            return
        if not out.parent.is_dir():
            QMessageBox.warning(self, "Save session as",
                                f"The folder {out.parent} does not exist.")
            return
        if self.suffix() not in self.allowed:
            return
        if out.exists() and QMessageBox.question(
                self, "Save session as",
                f"{out.name} already exists. Replace it?") \
                != QMessageBox.StandardButton.Yes:
            return
        super().accept()


def ask_save_path(parent: QWidget | None, formats, start: Path) -> Path | None:
    """The file to save the session to, its ending that of the chosen format, or
    None when cancelled."""
    d = SaveSessionDialog(parent, formats, Path(start))
    ok = d.exec() == QDialog.DialogCode.Accepted
    out, suffix = d.path(), d.suffix()
    d.deleteLater()
    if not ok or out is None:
        return None
    if len(d.allowed) > 1:
        QSettings().setValue(LAST_KEY, suffix)
    return out
