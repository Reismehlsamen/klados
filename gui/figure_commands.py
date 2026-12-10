"""Exporting the panels shown as one figure (gui/figure_export.py).

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QPoint
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QFileDialog, QMessageBox, QTableView, QWidget

from gui.figure_export import FigurePart, export_figure, map_part, sequence_part, table_part
from gui.icons import icon


class FigureCommands:
    """Exporting the panels shown as one figure."""

    def _build_figure_actions(self) -> None:
        self.export_figure_action = self._action(
            self.tr("Export &Figure..."), self._choose_and_export_figure
        )
        self.export_figure_action.setToolTip(
            self.tr("Export the panels shown, with letters and legends, as PNG, SVG or PDF")
        )
        self.export_figure_action.setIcon(icon("export"))

    def _figure_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("file", self.export_figure_action)]

    def figure_parts(self) -> list[FigurePart]:
        """The panels shown, as on screen: map and sequence as the view of the file
        chooses, the table of C only while C is open."""

        def left(panel: QWidget) -> float:
            return panel.mapTo(self, QPoint(0, 0)).x()

        parts = []
        if self.map_panel.isVisibleTo(self) and self.map_view.record is not None:
            area = self.map_scroll.viewport().size()
            parts.append(map_part(self.map_view, area, left(self.map_panel), self.map_panel.legend))
        if self.sequence_panel.isVisibleTo(self) and self.sequence_view.record is not None:
            parts.append(
                sequence_part(
                    self.sequence_view,
                    left(self.sequence_panel),
                    self.sequence_panel.legend,
                    single_strand=self._shows_single_strand(),
                )
            )
        table = self.tool_panel.current_panel()
        if (
            self.tool_panel.isVisibleTo(self)
            and table is not None
            and isinstance(table.body, QTableView)
        ):
            parts.append(table_part(table.body, left(self.tool_panel), self.tool_panel.legend))
        return parts

    def export_figure_to(self, path: Path) -> None:
        """Write the panels shown as one figure; see :func:`export_figure`."""
        export_figure(path, self.current_record.name, self.figure_parts())

    def _choose_and_export_figure(self) -> None:
        record = self.current_record
        if record is None:
            return
        filters = {
            self.tr("PNG image (*.png)"): ".png",
            self.tr("SVG drawing (*.svg)"): ".svg",
            self.tr("PDF document (*.pdf)"): ".pdf",
        }
        stem = "_".join(record.name.split()) or "figure"
        suggestion = self._last_directory / f"{stem}_figure.png"
        name, chosen = QFileDialog.getSaveFileName(
            self, self.tr("Export figure"), str(suggestion), ";;".join(filters)
        )
        if not name:
            return
        path = Path(name)
        if path.suffix.lower() not in filters.values():
            path = path.with_name(path.name + filters.get(chosen, ".png"))
        try:
            self.export_figure_to(path)
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, self.tr("Cannot export figure"), str(exc))
            return
        self._last_directory = path.parent
        self.statusBar().showMessage(self.tr("Exported {0}").format(str(path)), 10_000)
