"""Slate + teal dark theme (Qt style sheet)."""
from __future__ import annotations

# Palette
BG = "#26282c"        # base
PANEL = "#2f3237"     # panels / group boxes
SUNK = "#1c1e21"      # inputs / lists / toolbar
BORDER = "#3a3d43"
BORDER_HI = "#4a4e56"
TEXT = "#e8e9eb"
TEXT_DIM = "#9a9ea6"
ACCENT = "#3f92ac"     # muted cyan-teal accent
ACCENT_DK = "#2d6b7f"  # pressed / darker accent


def stylesheet(font_size: int = 12) -> str:
    """The whole app stylesheet, parameterized on the base font size (px) --
    everything else in it is fixed palette/spacing. ``font_size`` is the
    Settings dialog's "Font size" tunable (``ui.font_size``); a function
    rather than a module-level constant so re-applying it (SettingsDialog._apply)
    picks up a changed value immediately, no restart needed."""
    return f"""
* {{
    font-family: "Segoe UI", "Ubuntu", "Helvetica Neue", sans-serif;
    font-size: {font_size}px;
}}
QMainWindow, QWidget {{ background-color: {BG}; color: {TEXT}; }}
QMainWindow::separator {{ background: {SUNK}; width: 4px; height: 4px; }}
QMainWindow::separator:hover {{ background: {ACCENT}; }}

QToolBar {{ background: {SUNK}; border: none; spacing: 5px; padding: 5px; }}
QToolButton {{
    background: #34373d; color: {TEXT};
    border: 1px solid {BORDER_HI}; border-radius: 5px; padding: 5px 11px;
}}
QToolButton:hover {{ background: #3c3f45; border-color: {ACCENT}; }}
QToolButton:pressed {{ background: {ACCENT_DK}; color: white; }}

QDockWidget {{ color: {TEXT}; titlebar-close-icon: none; titlebar-normal-icon: none; }}
QDockWidget::title {{
    background: {SUNK}; padding: 7px 10px; border-bottom: 2px solid {ACCENT};
    text-align: left; font-weight: bold; letter-spacing: 0.5px;
}}

QGroupBox {{
    border: 1px solid {BORDER}; border-radius: 7px;
    margin-top: 12px; padding: 10px 8px 8px 8px; background: {PANEL};
}}
QGroupBox::title {{
    subcontrol-origin: margin; left: 10px; padding: 0 5px;
    color: {ACCENT}; font-weight: bold;
}}

QLabel {{ color: {TEXT_DIM}; background: transparent; }}

QPushButton {{
    background: #34373d; color: {TEXT};
    border: 1px solid {BORDER_HI}; border-radius: 5px; padding: 5px 10px;
}}
QPushButton:hover {{ background: #3c3f45; border-color: {ACCENT}; }}
QPushButton:pressed {{ background: {ACCENT_DK}; color: white; }}
QPushButton:disabled {{ color: #6d6f74; background: {PANEL}; border-color: {BORDER}; }}

QLineEdit, QComboBox, QDoubleSpinBox, QSpinBox, QPlainTextEdit {{
    background: {SUNK}; color: {TEXT};
    border: 1px solid {BORDER_HI}; border-radius: 5px; padding: 0 7px;
    min-height: 22px;
    selection-background-color: {ACCENT}; selection-color: white;
}}
QLineEdit:focus, QComboBox:focus, QDoubleSpinBox:focus,
QSpinBox:focus, QPlainTextEdit:focus {{ border-color: {ACCENT}; }}
QLineEdit:disabled, QComboBox:disabled, QDoubleSpinBox:disabled,
QSpinBox:disabled, QPlainTextEdit:disabled {{
    background: {PANEL}; color: #6d6f74; border-color: {BORDER};
}}
QComboBox::drop-down {{ border: none; width: 20px; }}
QComboBox::down-arrow {{
    image: none; width: 0; height: 0; margin-right: 8px;
    border-left: 4px solid transparent; border-right: 4px solid transparent;
    border-top: 5px solid {TEXT_DIM};
}}
QComboBox::down-arrow:on {{ border-top-color: {ACCENT}; }}
QComboBox QAbstractItemView {{
    background: {SUNK}; color: {TEXT}; border: 1px solid {BORDER_HI};
    selection-background-color: {ACCENT}; selection-color: white; outline: none;
}}
QDoubleSpinBox::up-button, QSpinBox::up-button,
QDoubleSpinBox::down-button, QSpinBox::down-button {{
    background: #34373d; border: none; width: 15px;
}}
QDoubleSpinBox::up-button:hover, QSpinBox::up-button:hover,
QDoubleSpinBox::down-button:hover, QSpinBox::down-button:hover {{ background: {ACCENT}; }}

QToolButton#sectionHeader {{
    background: {PANEL}; color: {TEXT};
    border: 1px solid {BORDER_HI}; border-radius: 5px; padding: 0 10px;
    min-height: 28px;
    font-weight: bold; text-align: left;
}}
QToolButton#sectionHeader:hover {{ border-color: {ACCENT}; }}
QToolButton#sectionHeader:checked {{ background: {SUNK}; border-color: {ACCENT}; }}

QToolBox {{ background: transparent; border: none; }}
QToolBox::tab {{
    background: {PANEL}; color: {TEXT_DIM};
    border: 1px solid {BORDER}; border-radius: 5px; padding: 0 10px;
    min-height: 24px;
    font-weight: bold;
}}
QToolBox::tab:hover {{ border-color: {ACCENT}; }}
QToolBox::tab:selected {{ background: {SUNK}; color: {TEXT}; border-color: {ACCENT}; }}

QListWidget {{
    background: {SUNK}; border: 1px solid {BORDER}; border-radius: 5px; outline: none;
}}
QListWidget::item {{ padding: 4px; border-radius: 3px; }}
QListWidget::item:hover {{ background: #34373d; }}
QListWidget::item:selected {{ background: {ACCENT}; color: white; }}

QCheckBox {{ color: {TEXT}; spacing: 7px; background: transparent; }}
QCheckBox::indicator {{
    width: 15px; height: 15px; border-radius: 3px;
    border: 1px solid {BORDER_HI}; background: {SUNK};
}}
QCheckBox::indicator:hover {{ border-color: {ACCENT}; }}
QCheckBox::indicator:checked {{ background: {ACCENT}; border-color: {ACCENT}; }}

/* Structures list: the 'visible' checkbox sits inside a row that can itself
   be ACCENT-highlighted when selected, so checked-and-teal would read as one
   indistinct blob — keep this one checkbox off the ACCENT color. */
QCheckBox#structureVisibilityCheck::indicator:checked {{
    background: {TEXT}; border-color: {TEXT};
}}

QScrollArea {{ border: none; background: {BG}; }}
QScrollBar:vertical {{ background: {BG}; width: 11px; margin: 0; }}
QScrollBar:horizontal {{ background: {BG}; height: 11px; margin: 0; }}
QScrollBar::handle {{ background: {BORDER_HI}; border-radius: 5px; }}
QScrollBar::handle:vertical {{ min-height: 24px; }}
QScrollBar::handle:horizontal {{ min-width: 24px; }}
QScrollBar::handle:hover {{ background: {ACCENT}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; width: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: transparent; }}

QStatusBar {{ background: {SUNK}; color: {TEXT_DIM}; }}
QStatusBar::item {{ border: none; }}

QTabBar::tab {{
    background: {PANEL}; color: {TEXT_DIM};
    padding: 6px 12px; border: 1px solid {BORDER}; border-bottom: none;
    border-top-left-radius: 5px; border-top-right-radius: 5px;
}}
QTabBar::tab:selected {{ background: {SUNK}; color: {TEXT}; border-bottom: 2px solid {ACCENT}; }}

QToolTip {{ background: {SUNK}; color: {TEXT}; border: 1px solid {ACCENT}; padding: 3px; }}
QMessageBox, QFileDialog {{ background: {BG}; color: {TEXT}; }}

QMenu {{ background: {SUNK}; color: {TEXT}; border: 1px solid {BORDER_HI}; }}
QMenu::item {{ padding: 4px 8px; }}
QMenu::item:selected {{ background: {ACCENT}; color: white; }}
QMenu::item:disabled {{ color: #6d6f74; }}

QToolButton#helpButton {{
    background: {PANEL}; color: {TEXT_DIM};
    border: 1px solid {BORDER_HI}; border-radius: 9px;
    min-width: 16px; max-width: 16px; min-height: 16px; max-height: 16px;
    padding: 0; font-weight: bold;
}}
QToolButton#helpButton:hover {{ border-color: {ACCENT}; color: {ACCENT}; }}
QToolButton#helpButton::menu-indicator {{ image: none; width: 0; }}
"""


def apply_theme(app) -> None:
    from prothub.core import tunables
    app.setStyleSheet(stylesheet(tunables.value("ui.font_size")))
