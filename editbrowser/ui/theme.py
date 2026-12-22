"""Application-wide Qt stylesheet fragments."""

from __future__ import annotations

from pathlib import Path


def _icon_url(name: str) -> str:
    """Absolute filesystem path for Qt stylesheet ``image: url(...)``."""
    path = Path(__file__).resolve().parent.parent / "assets" / "icons" / name
    # Qt stylesheets expect a plain path (not file://); quote for spaces.
    return str(path).replace("\\", "/")


BROWSER_SCROLLBAR = 14          # px: the browser view's scroll bars (both ways; qian
#                                 2026-12-22: a little wider than 10)
# the bars' track and their corner: a faint tint of the view's own background (white /
# #18191b), so the bar is there without a strip of another colour (qian 2026-12-22)
BROWSER_SCROLL_TRACK_LIGHT = "#f7f8f9"
BROWSER_SCROLL_TRACK_DARK = "#1f2124"
# a clear 1 px line where a bar meets the view: left of the vertical bar, above the
# horizontal one, joined at the corner (qian 2026-12-22)
BROWSER_SCROLL_EDGE_LIGHT = "#d3d6da"
BROWSER_SCROLL_EDGE_DARK = "#3a3d42"


def browser_scrollbar_stylesheet(dark: bool, track: str = "transparent",
                                 edge: str | None = None) -> str:
    """The genome browser view's two scroll bars, the same both ways (qian 2026-12-22:
    the app's slim pale bar was hard to see and grab there): a clearly grey pill that
    floats 2 px inside the bar, darker on hover and while dragged; no arrow buttons.
    ``track`` is the bar's background (BROWSER_SCROLL_TRACK_LIGHT / _DARK in the
    browser view); ``edge``, when given, a 1 px line on the side facing the view (the
    bar stays BROWSER_SCROLLBAR thick, the pill centred in what is left)."""
    if dark:
        handle, hover, pressed = "#6b7178", "#858b92", "#9aa0a6"
    else:
        handle, hover, pressed = "#a9afb7", "#8a9099", "#6f7680"
    line = 1 if edge else 0
    w = BROWSER_SCROLLBAR                 # the line is inside this (Qt's bar box)
    r = (w - line - 4) // 2
    vline = f"border-left: 1px solid {edge};" if edge else ""
    hline = f"border-top: 1px solid {edge};" if edge else ""
    return f"""
    QScrollBar:vertical {{ border: none; {vline} background: {track}; width: {w}px;
        margin: 0px; }}
    QScrollBar:horizontal {{ border: none; {hline} background: {track}; height: {w}px;
        margin: 0px; }}
    QScrollBar::handle:vertical {{ background: {handle}; border: none;
        border-radius: {r}px; min-height: 28px; margin: 2px; }}
    QScrollBar::handle:horizontal {{ background: {handle}; border: none;
        border-radius: {r}px; min-width: 28px; margin: 2px; }}
    QScrollBar::handle:hover {{ background: {hover}; }}
    QScrollBar::handle:pressed {{ background: {pressed}; }}
    QScrollBar::sub-page, QScrollBar::add-page {{ background: transparent; }}
    QScrollBar::add-line, QScrollBar::sub-line {{ width: 0px; height: 0px; border: none;
        background: transparent; }}
    QScrollBar::up-arrow, QScrollBar::down-arrow, QScrollBar::left-arrow,
    QScrollBar::right-arrow {{ width: 0px; height: 0px; background: transparent; }}
    """


def item_view_checkbox_stylesheet() -> str:
    """White box + black tick for list/table item checkboxes.

    Selected rows set ``color: white`` (and Fusion uses HighlightedText), which
    makes the native checkmark nearly invisible on the light checkbox face.
    Local widget stylesheets can also block parent rules, so callers may need
    to append this fragment on the list/table itself.
    """
    check_off = _icon_url("checkbox-unchecked.svg")
    check_on = _icon_url("checkbox-checked.svg")
    return f"""
    QListWidget::indicator,
    QTableWidget::indicator {{
        width: 14px;
        height: 14px;
    }}
    QListWidget::indicator:unchecked,
    QListWidget::indicator:unchecked:selected,
    QListWidget::indicator:unchecked:hover,
    QTableWidget::indicator:unchecked,
    QTableWidget::indicator:unchecked:selected,
    QTableWidget::indicator:unchecked:hover {{
        image: url({check_off});
    }}
    QListWidget::indicator:checked,
    QListWidget::indicator:checked:selected,
    QListWidget::indicator:checked:hover,
    QTableWidget::indicator:checked,
    QTableWidget::indicator:checked:selected,
    QTableWidget::indicator:checked:hover {{
        image: url({check_on});
    }}
    """


def application_stylesheet(
    *,
    toolbar_font_pt: int,
    browser_panel_font_pt: int = 12,
    accent: str = "#3d6ea8",
) -> str:
    size = toolbar_font_pt
    size_lg = toolbar_font_pt + 14
    panel_size = browser_panel_font_pt
    radius = 8
    radius_sm = 6
    spin_up = _icon_url("spinbox-up.svg")
    spin_down = _icon_url("spinbox-down.svg")
    item_checks = item_view_checkbox_stylesheet()
    return f"""
    QMainWindow {{
        background: palette(window);
    }}
    /* Thin resize handles — no wide gutter between panels. */
    QMainWindow::separator {{
        width: 3px;
        height: 3px;
        background: palette(window);
        margin: 0px;
        padding: 0px;
    }}
    QMainWindow::separator:hover {{
        background: {accent};
    }}
    QWidget#BrowserCentral {{
        background: palette(window);
    }}
    QDockWidget {{
        font-weight: 600;
        border: 1px solid palette(mid);
        border-radius: {radius}px;
        background: palette(base);
        margin: 2px;
        titlebar-close-icon: none;
        titlebar-normal-icon: none;
    }}
    QDockWidget::title {{
        background: palette(midlight);
        padding: 5px 8px;
        border-bottom: 1px solid palette(mid);
        border-top-left-radius: {radius}px;
        border-top-right-radius: {radius}px;
    }}
    QWidget#BrowserDockTitleBar {{
        background: palette(midlight);
        border: none;
        border-bottom: 1px solid palette(mid);
        border-top-left-radius: {radius}px;
        border-top-right-radius: {radius}px;
        min-height: 24px;
        max-height: 24px;
    }}
    QWidget#FoldersPanel,
    QWidget#FilesPanel,
    QWidget#PreviewHost {{
        background: palette(base);
        border: none;
        border-bottom-left-radius: {radius}px;
        border-bottom-right-radius: {radius}px;
    }}
    QLabel#BrowserDockTitleLabel {{
        font-weight: 600;
        font-size: {panel_size}pt;
    }}
    QToolButton#BrowserDockChromeButton {{
        padding: 1px 0px 0px 0px;
        margin: 0px;
        border: 1px solid transparent;
        background: transparent;
        color: palette(text);
        border-radius: {radius_sm}px;
        min-width: 18px;
        max-width: 18px;
        min-height: 18px;
        max-height: 18px;
        font-size: 14px;
        font-weight: 600;
    }}
    QToolButton#BrowserDockChromeButton:hover {{
        background: palette(alternate-base);
        border-color: palette(mid);
    }}
    QWidget#FoldersDockTrailing, QWidget#FilesDockTrailing {{
        max-height: 18px;
    }}
    /* Do not set height here — it fights setFixedHeight and clips the bottom border. */
    QLineEdit#FileFilter, QLineEdit#FolderFilter {{
        border: 1px solid palette(mid);
        padding: 0px 6px;
        border-radius: {radius_sm}px;
        background: palette(base);
        color: palette(text);
    }}
    QToolButton#FileColumnsButton {{
        border: 1px solid palette(mid);
        padding: 0px 6px;
        border-radius: {radius_sm}px;
        background: palette(base);
    }}
    QLineEdit#FileFilter:focus, QLineEdit#FolderFilter:focus {{
        border-color: {accent};
    }}
    /* File-path inputs in tool dialogs. The generic QLineEdit rule below sets
       border-radius only, which leaves a frameless white strip; give path
       fields the same visible frame as the spin boxes beside them. */
    QLineEdit#PathField {{
        border: 1px solid palette(mid);
        padding: 1px 6px;
        border-radius: {radius_sm}px;
        background: palette(base);
    }}
    QLineEdit#PathField:focus {{
        border-color: {accent};
    }}
    QWidget#FolderNavigationBar QToolButton, QToolButton#FolderAddButton {{
        border: none;
        background: transparent;
        border-radius: {radius_sm}px;
        color: palette(text);
        font-size: 10px;
        min-width: 18px;
        max-width: 18px;
        min-height: 18px;
        max-height: 18px;
        padding: 0px;
    }}
    QToolButton#FolderAddButton {{
        font-size: 14px;
        font-weight: 600;
        padding-bottom: 2px;
    }}
    QWidget#FolderNavigationBar QToolButton:hover, QToolButton#FolderAddButton:hover {{
        background: palette(alternate-base);
    }}
    QWidget#FolderNavigationBar QToolButton:disabled {{
        color: palette(mid);
    }}
    QTreeWidget, QListWidget, QTableWidget {{
        border: none;
        border-radius: 0px;
        outline: none;
        font-size: {panel_size}pt;
        background: palette(base);
    }}
    QHeaderView::section {{
        border: none;
        border-right: 1px solid palette(mid);
        border-bottom: 1px solid palette(mid);
        padding: 1px 4px;
        background: palette(midlight);
        border-radius: 0px;
        min-height: 16px;
        max-height: 18px;
    }}
    QTableWidget#FileList QHeaderView::section {{
        padding: 0px 4px;
        min-height: 16px;
        max-height: 18px;
    }}
    QTreeWidget::item, QListWidget::item {{
        padding: 0px 3px;
    }}
    QTreeWidget#FolderTree {{
        show-decoration-selected: 0;
        border: none;
        padding-top: 2px;
        background: palette(base);
    }}
    QTreeWidget#FolderTree::item {{
        padding: 1px 3px;
        margin: 0px;
        min-height: 18px;
    }}
    QTreeWidget#FolderTree::branch {{
        background: transparent;
        border: none;
        image: none;
    }}
    QTreeWidget#FolderTree::branch:has-children:!has-siblings,
    QTreeWidget#FolderTree::branch:closed:has-children:has-siblings,
    QTreeWidget#FolderTree::branch:open:has-children:has-siblings {{
        image: none;
        border: none;
        background: transparent;
    }}
    QTreeWidget#FolderTree::item:selected {{
        background: transparent;
        color: white;
    }}
    QTreeWidget#FolderTree::item:hover:!selected {{
        background: transparent;
        color: palette(text);
    }}
    QListWidget::item:selected {{
        background: {accent};
        color: white;
        border-radius: {radius_sm}px;
    }}
    QListWidget::item:hover:!selected {{
        background: palette(alternate-base);
        border-radius: {radius_sm}px;
    }}
    {item_checks}
    /* Buttons and combo boxes are deliberately left to the native Fusion style.
       Setting border-radius here makes Qt draw the widget from the stylesheet
       instead of the style; anything left unspecified (frame, drop-down arrow)
       then isn't painted at all -- that produced frameless "text only" buttons
       and arrow-less combo boxes. Padding is safe; border-radius is not. */
    QPushButton {{
        padding: 2px 10px;
    }}
    QLineEdit, QSpinBox, QDoubleSpinBox {{
        border-radius: {radius_sm}px;
        background: palette(base);
    }}
    QSpinBox, QDoubleSpinBox {{
        border: 1px solid palette(mid);
        padding: 0px 4px;
        min-height: 18px;
        max-height: 20px;
    }}
    QSpinBox::up-button, QSpinBox::down-button, QDoubleSpinBox::up-button, QDoubleSpinBox::down-button {{
        border: none;
        background: palette(base);
        width: 14px;
        margin: 0px;
    }}
    QSpinBox::up-button, QDoubleSpinBox::up-button {{
        border-left: 1px solid palette(mid);
        border-top-right-radius: {radius_sm}px;
    }}
    QSpinBox::down-button, QDoubleSpinBox::down-button {{
        border-left: 1px solid palette(mid);
        border-bottom-right-radius: {radius_sm}px;
    }}
    QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {{
        image: url({spin_up});
        width: 8px;
        height: 5px;
    }}
    QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {{
        image: url({spin_down});
        width: 8px;
        height: 5px;
    }}
    QSpinBox::up-button:hover, QSpinBox::down-button:hover, QDoubleSpinBox::up-button:hover, QDoubleSpinBox::down-button:hover {{
        background: palette(alternate-base);
    }}
    QWidget#PreviewHeaderBar {{
        min-height: 24px;
        max-height: 24px;
        background: palette(base);
    }}
    QWidget#FastaTabStrip {{
        min-height: 22px;
        max-height: 22px;
    }}
    QPushButton#FastaPreviewTab {{
        padding: 0px 8px;
        margin: 0px;
        min-height: 20px;
        max-height: 22px;
        border: none;
        border-radius: 0px;
        background: transparent;
    }}
    QPushButton#FastaPreviewTab:checked {{
        font-weight: 600;
        border-bottom: 2px solid {accent};
    }}
    QFrame#PreviewHeaderDivider {{
        max-height: 1px;
        min-height: 1px;
        background: palette(mid);
    }}
    QWidget#AnnotationMapToolbar {{
        min-height: 26px;
        max-height: 28px;
        background: palette(window);
    }}
    QWidget#AnnotationMapToolbar QSpinBox {{
        min-height: 18px;
        max-height: 18px;
    }}
    QWidget#AnnotationMapToolbar QPushButton {{
        padding: 1px 8px;
        min-height: 18px;
        max-height: 20px;
    }}
    QWidget#AnnotationMapToolbar QLabel {{
        padding: 0px;
        color: palette(window-text);
    }}
    QTabWidget::pane {{
        border: none;
        border-radius: 0px;
        top: -1px;
    }}
    QTabBar::tab {{
        padding: 6px 12px;
        border-top-left-radius: {radius_sm}px;
        border-top-right-radius: {radius_sm}px;
    }}
    QTabBar::tab:selected {{
        font-weight: 600;
        border-bottom: 2px solid {accent};
    }}
    QTabBar#PreviewFileTabBar {{
        background: transparent;
        qproperty-drawBase: 0;
        qproperty-expanding: false;
        qproperty-usesScrollButtons: true;
        min-width: 0px;
    }}
    QTabBar#PreviewFileTabBar::tab {{
        padding: 0px 4px;
        margin: 0px 1px;
        border-radius: {radius_sm}px;
        border-bottom: none;
        min-width: 28px;
        max-width: 200px;
        max-height: 18px;
    }}
    QTabBar#PreviewFileTabBar::scroller {{
        width: 16px;
    }}
    QWidget#PreviewDockFileTabs {{
        min-width: 0px;
        background: transparent;
    }}
    QWidget#PreviewDockZoomHost {{
        background: transparent;
    }}
    QWidget#PreviewZoomBar {{
        background: transparent;
    }}
    QToolButton#PreviewActionsButton {{
        border: 1px solid palette(mid);
        background: palette(base);
        padding: 0px 8px;
        border-radius: {radius_sm}px;
    }}
    QToolButton#PreviewActionsButton:hover {{
        background: palette(alternate-base);
    }}
    QToolButton#PreviewActionsButton:pressed {{
        background: palette(mid);
    }}
    QToolButton#PreviewActionsButton::menu-indicator {{
        image: none;
        width: 0px;
    }}
    QWidget#annotationRailTabs {{
        background: transparent;
        margin: 0px;
        padding: 0px;
    }}
    QToolButton#AnnotationRailTabButton {{
        border: none;
        background: transparent;
        padding: 0px;
        margin: 0px;
    }}
    QTabBar#PreviewFileTabBar::tab:selected {{
        background: palette(highlight);
        color: palette(highlighted-text);
        font-weight: 600;
        border-bottom: none;
    }}
    QTabBar#PreviewFileTabBar::close-button {{
        margin: 1px;
    }}
    QWidget#PreviewTabs::pane {{
        border: none;
        top: 0px;
        margin: 0px;
        padding: 0px;
    }}
    QToolBar#FunctionsToolBar {{
        spacing: 1px;
        padding: 2px 6px;
        border-bottom: 1px solid palette(mid);
        background: palette(base);
    }}
    QToolBar#FunctionsToolBar QToolButton {{
        font-size: {size}pt;
        font-weight: 600;
        padding: 2px 8px;
        margin: 0px;
        border: none;
        background: transparent;
        border-radius: {radius_sm}px;
        text-align: center;
    }}
    QToolButton#ToolbarOverflowButton {{
        font-size: {size_lg}pt;
        font-weight: 700;
        min-width: 22px;
        padding: 0px 8px;
        margin-left: 2px;
        border-radius: {radius_sm}px;
    }}
    QToolButton#ToolbarOverflowButton::menu-indicator {{
        image: none;
        width: 0px;
    }}
    QToolButton#FileColumnsButton::menu-indicator {{
        image: none;
        width: 0px;
    }}
    QToolBar#FunctionsToolBar QToolButton:hover {{
        background: palette(alternate-base);
    }}
    QToolBar#FunctionsToolBar QToolButton:pressed {{
        background: palette(mid);
    }}
    QStatusBar {{
        border-top: 1px solid palette(mid);
    }}
    /* Scrollbars: slim pill thumb (same 8px size), soft track, no arrow buttons. */
    QScrollBar:vertical {{
        border: none;
        background: transparent;
        margin: 0px;
        width: 8px;
    }}
    QScrollBar:horizontal {{
        border: none;
        background: transparent;
        margin: 0px;
        height: 8px;
    }}
    QScrollBar::sub-page:horizontal, QScrollBar::add-page:horizontal,
    QScrollBar::sub-page:vertical, QScrollBar::add-page:vertical {{
        background: transparent;
    }}
    QScrollBar::handle:horizontal {{
        background: rgba(100, 110, 125, 0.35);
        border: none;
        border-radius: 4px;
        min-width: 20px;
        height: 6px;
        margin: 1px 1px;
    }}
    QScrollBar::handle:horizontal:hover {{
        background: rgba(100, 110, 125, 0.55);
    }}
    QScrollBar::handle:horizontal:pressed {{
        background: rgba(100, 110, 125, 0.75);
    }}
    QScrollBar::handle:vertical {{
        background: rgba(100, 110, 125, 0.35);
        border: none;
        border-radius: 4px;
        min-height: 20px;
        width: 6px;
        margin: 1px 1px;
    }}
    QScrollBar::handle:vertical:hover {{
        background: rgba(100, 110, 125, 0.55);
    }}
    QScrollBar::handle:vertical:pressed {{
        background: rgba(100, 110, 125, 0.75);
    }}
    QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal,
    QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {{
        width: 0px;
        height: 0px;
        border: none;
        background: transparent;
    }}
    QScrollBar::up-arrow:horizontal, QScrollBar::down-arrow:horizontal,
    QScrollBar::left-arrow:vertical, QScrollBar::right-arrow:vertical {{
        width: 0px;
        height: 0px;
        background: transparent;
    }}
    QSpinBox#previewZoomSpin {{
        min-width: 52px;
        max-width: 64px;
        padding: 0px 2px 0px 0px;
        /* Override global QSpinBox min/max-height so the bottom border is not clipped. */
        min-height: 0px;
        max-height: 18px;
    }}
    QWidget#previewScaleCluster {{
        background: transparent;
    }}
    QToolButton#previewScaleMenuButton {{
        border: 1px solid palette(mid);
        border-right: none;
        border-top-left-radius: {radius_sm}px;
        border-bottom-left-radius: {radius_sm}px;
        border-top-right-radius: 0px;
        border-bottom-right-radius: 0px;
        background: palette(base);
        padding: 0px;
        font-size: 8pt;
        min-width: 14px;
        max-width: 14px;
    }}
    QToolButton#previewScaleMenuButton:hover {{
        background: palette(alternate-base);
    }}
    QToolButton#previewScaleMenuButton:pressed {{
        background: palette(mid);
    }}
    QWidget#previewScaleCluster QSpinBox#previewZoomSpin {{
        border-top-left-radius: 0px;
        border-bottom-left-radius: 0px;
    }}
    QFrame#previewScaleSliderPopup {{
        border: 1px solid palette(mid);
        border-radius: {radius}px;
        background: palette(base);
    }}
    QSlider#previewScaleSlider::groove:vertical {{
        border: 1px solid palette(mid);
        background: palette(mid);
        width: 4px;
        border-radius: 2px;
    }}
    QSlider#previewScaleSlider::sub-page:vertical {{
        background: {accent};
        border: 1px solid {accent};
        width: 4px;
        border-radius: 2px;
    }}
    QSlider#previewScaleSlider::add-page:vertical {{
        background: palette(mid);
        border: 1px solid palette(mid);
        width: 4px;
        border-radius: 2px;
    }}
    QSlider#previewScaleSlider::handle:vertical {{
        background: {accent};
        border: 1px solid palette(text);
        height: 10px;
        width: 10px;
        margin: 0 -4px;
        border-radius: 5px;
    }}
    QSlider::groove:horizontal {{
        border: 1px solid palette(mid);
        background: palette(base);
        border-radius: 3px;
        height: 6px;
    }}
    QSlider::handle:horizontal {{
        background: {accent};
        border: 1px solid {accent};
        width: 14px;
        height: 14px;
        margin: -5px 0;
        border-radius: 7px;
    }}
    QSlider#annotationZoomSlider::groove:horizontal {{
        border: 1px solid palette(mid);
        background: palette(base);
        height: 4px;
        border-radius: 2px;
    }}
    QSlider#annotationZoomSlider::sub-page:horizontal {{
        background: {accent};
        border: 1px solid {accent};
        height: 4px;
        border-radius: 2px;
    }}
    QSlider#annotationZoomSlider::handle:horizontal {{
        background: {accent};
        border: 1px solid palette(text);
        width: 10px;
        height: 10px;
        margin: -4px 0;
        border-radius: 5px;
    }}
    /* Menus (menu bar, right-click, toolbar drop-downs): rounded popup with a soft
       rounded highlight. Safe as a stylesheet, unlike buttons and combo boxes: Qt
       paints the whole menu from it. Round corners need the translucent popup set
       in theme_mode._MenuStyle. Check marks and submenu arrows stay with Fusion. */
    QMenu {{
        background: palette(base);
        border: 1px solid palette(midlight);
        border-radius: {radius}px;
        padding: 5px;
    }}
    QMenu::item {{
        padding: 4px 14px 4px 10px;
        border-radius: 5px;
        background: transparent;
    }}
    QMenu::item:selected {{
        background: {accent};
        color: white;
    }}
    QMenu::item:disabled {{
        color: palette(mid);
        background: transparent;
    }}
    QMenu::separator {{
        height: 1px;
        background: palette(midlight);
        margin: 4px 8px;
    }}
    /* Combo-box drop-down lists: same rounded popup as menus. The panel is painted
       by theme_mode._PopupPainter on the container; the list is transparent on top
       (only the list view is styled here, never QComboBox itself -- see the note on
       buttons above). Completer lists get the same in theme_mode. */
    QComboBoxPrivateContainer {{
        background: transparent;
        border: none;
    }}
    QComboBox QAbstractItemView {{
        background: transparent;
        border: none;
        padding: 5px;
        outline: 0;
        selection-background-color: {accent};
        selection-color: white;
    }}
    QComboBox QAbstractItemView::item {{
        padding: 3px 8px;
        border-radius: 5px;
        min-height: 18px;
    }}
    QComboBox QAbstractItemView::item:selected {{
        background: {accent};
        color: white;
    }}
    /* Match HoverCard (figure-2) for any tip that still uses the system QToolTip. */
    QToolTip {{
        background: palette(base);
        color: palette(text);
        border: 1px solid palette(midlight);
        border-radius: 8px;
        padding: 10px 14px;
        font-size: 12px;
    }}
    """
