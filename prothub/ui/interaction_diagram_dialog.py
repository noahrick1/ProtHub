"""A resizable, non-modal window showing the 2D ligand interaction diagram
(prothub.core.interaction_diagram.build_interaction_diagram_svg's output) as a
zoomable SVG. On screen it uses the dark palette; both exports (SVG, PNG) write
the light palette. Ctrl+wheel zooms; drag pans.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QByteArray, Qt
from PySide6.QtGui import QColor, QImage, QPainter
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QGraphicsSvgItem
from PySide6.QtWidgets import (QDialog, QGraphicsScene, QGraphicsView, QHBoxLayout,
                               QMessageBox, QPushButton, QVBoxLayout)

from .file_dialogs import QFileDialog    # remembers the last folder used

_VIEW_BG = "#1e1e1e"


class _DiagramView(QGraphicsView):
    def __init__(self, item, parent=None):
        super().__init__(parent)
        scene = QGraphicsScene(self)
        scene.addItem(item)
        self.setScene(scene)
        self._item = item
        self.setRenderHint(QPainter.Antialiasing)
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.setBackgroundBrush(QColor(_VIEW_BG))

    def _fit(self) -> None:
        self.fitInView(self._item, Qt.KeepAspectRatio)

    def showEvent(self, e):
        super().showEvent(e)
        self._fit()

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._fit()

    def wheelEvent(self, e):
        if e.modifiers() & Qt.ControlModifier:
            factor = 1.15 if e.angleDelta().y() > 0 else 1 / 1.15
            self.scale(factor, factor)
        else:
            super().wheelEvent(e)


class InteractionDiagramDialog(QDialog):
    def __init__(self, display_svg: str, export_svg: str, title: str,
                 resname: str = "diagram", parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setModal(False)   # a tool window that stays open alongside the main
                                # window, not a blocking prompt
        self._display_svg = display_svg
        self._export_svg = export_svg
        self._resname = resname

        self._renderer = QSvgRenderer(QByteArray(display_svg.encode("utf-8")))
        item = QGraphicsSvgItem()
        item.setSharedRenderer(self._renderer)

        lay = QVBoxLayout(self)
        lay.addWidget(_DiagramView(item, self))

        brow = QHBoxLayout()
        brow.addStretch(1)
        svg_btn = QPushButton("Export SVG…")
        svg_btn.clicked.connect(self._save_svg)
        png_btn = QPushButton("Export PNG…")
        png_btn.clicked.connect(self._save_png)
        brow.addWidget(svg_btn)
        brow.addWidget(png_btn)
        lay.addLayout(brow)

        self.resize(720, 760)

    def _save_svg(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export diagram as SVG", f"{self._resname}_diagram.svg", "SVG (*.svg)")
        if not path:
            return
        if not path.lower().endswith(".svg"):
            path += ".svg"
        try:
            Path(path).write_text(self._export_svg, encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, "Export failed", str(exc))
            return
        QMessageBox.information(self, "Diagram exported", f"Saved to {path}")

    def _save_png(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export diagram as image", f"{self._resname}_diagram.png", "PNG (*.png)")
        if not path:
            return
        if not path.lower().endswith(".png"):
            path += ".png"
        renderer = QSvgRenderer(QByteArray(self._export_svg.encode("utf-8")))
        size = renderer.defaultSize()
        # 2x the intrinsic size -- a crisp raster without asking the user for a DPI
        img = QImage(size.width() * 2, size.height() * 2, QImage.Format_ARGB32)
        img.fill(0xFFFFFFFF)
        painter = QPainter(img)
        renderer.render(painter)
        painter.end()
        if not img.save(path, "PNG"):
            QMessageBox.warning(self, "Export failed", f"Could not write {path}.")
            return
        QMessageBox.information(self, "Diagram exported", f"Saved to {path}")
