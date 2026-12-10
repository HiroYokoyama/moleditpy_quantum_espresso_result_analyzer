"""Read-only tables with copy support, shared by the result windows.

Copied from the Gaussian Result Analyzer's bond_analysis module.
"""

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
)


class _CopyableTable(QTableWidget):
    """Read-only table whose selection copies (Ctrl+C) as multi-line TSV text.

    Optionally distributes column widths by per-column weights (so e.g. the
    Hybridization column can be wider than the rest).
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._col_weights = None

    def set_column_weights(self, weights):
        """Store the per-column width weights and re-apply them immediately."""
        self._col_weights = list(weights)
        self._apply_weights()

    def _apply_weights(self):
        """Resize each column proportionally to its stored weight."""
        if not self._col_weights:
            return
        total = sum(self._col_weights)
        if total <= 0:
            return
        width = self.viewport().width()
        for c, w in enumerate(self._col_weights):
            if c < self.columnCount():
                self.setColumnWidth(c, max(48, int(width * w / total)))

    def resizeEvent(self, event):
        """Re-apply the stored column weights when the table is resized."""
        super().resizeEvent(event)
        self._apply_weights()

    def keyPressEvent(self, event):
        """Copy the current selection as TSV on Ctrl+C, otherwise defer to Qt."""
        if event.matches(QKeySequence.StandardKey.Copy):
            self._copy_selection()
            return
        super().keyPressEvent(event)

    def _copy_selection(self):
        """Put the selected cells on the clipboard as tab-separated rows."""
        items = self.selectedItems()
        if not items:
            return
        rows = {}
        for it in items:
            rows.setdefault(it.row(), {})[it.column()] = it.text()
        lines = [
            "\t".join(cols[c] for c in sorted(cols)) for _, cols in sorted(rows.items())
        ]
        QApplication.clipboard().setText("\n".join(lines))


_TABLE_STYLE = """
    QTableWidget { gridline-color: #e6e6e6; background: #ffffff; }
    QTableWidget::item { padding: 7px 16px; }
    QTableWidget::item:selected { background: #cfe5ff; color: #000; }
    QHeaderView::section {
        background-color: #f3f3f3;
        padding: 7px 16px;
        border: none;
        border-bottom: 1px solid #cccccc;
        font-weight: bold;
    }
"""


def _make_table(headers, rows, weights=None):
    table = _CopyableTable(len(rows), len(headers))
    table.setHorizontalHeaderLabels(headers)
    table.verticalHeader().setVisible(False)
    table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
    table.setSelectionMode(QTableWidget.SelectionMode.ExtendedSelection)
    table.setAlternatingRowColors(True)
    table.setShowGrid(False)
    table.setStyleSheet(_TABLE_STYLE)
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            item = QTableWidgetItem(str(value))
            item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
            table.setItem(r, c, item)
    table.verticalHeader().setDefaultSectionSize(32)
    header = table.horizontalHeader()
    header.setHighlightSections(False)
    if weights:
        # Width distributed by weight (e.g. a wider Hybridization column).
        for c in range(len(headers)):
            header.setSectionResizeMode(c, QHeaderView.ResizeMode.Interactive)
        table.set_column_weights(weights)
    else:
        for c in range(len(headers)):
            header.setSectionResizeMode(c, QHeaderView.ResizeMode.Stretch)
    return table
