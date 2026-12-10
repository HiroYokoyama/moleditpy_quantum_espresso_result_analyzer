"""Colour and resolution of the 3D arrows (forces, mode displacements), saved in settings.json."""

from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QColorDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QWidget,
)

from .settings import load_section, save_section

#: Sides of the shaft and tip cones; pyvista's default is 20.
RESOLUTION_RANGE = (3, 100)


class ArrowStyle(QWidget):
    """A colour button and a resolution spin box; *on_change* is called after either changes.

    The choice is stored under *section* of *settings_file* and restored on
    the next opening.
    """

    def __init__(self, settings_file, section, default_colour, on_change, parent=None):
        super().__init__(parent)
        self.settings_file = settings_file
        self.section = section
        self.on_change = on_change
        saved = load_section(settings_file, section)
        colour = saved.get("colour")
        self._colour = (
            colour
            if isinstance(colour, str) and QColor(colour).isValid()
            else default_colour
        )
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(QLabel("Arrow colour:"))
        self.btn_colour = QPushButton()
        self.btn_colour.setFixedWidth(48)
        self.btn_colour.setToolTip("Colour of the arrows")
        self.btn_colour.clicked.connect(self.pick_colour)
        layout.addWidget(self.btn_colour)
        layout.addWidget(QLabel("Resolution:"))
        self.spin_resolution = QSpinBox()
        self.spin_resolution.setRange(*RESOLUTION_RANGE)
        self.spin_resolution.setToolTip(
            "Sides of each arrow's shaft and tip: higher is smoother, lower is faster "
            "for many atoms"
        )
        resolution = saved.get("resolution")
        self.spin_resolution.setValue(
            int(resolution)
            if isinstance(resolution, (int, float))
            and RESOLUTION_RANGE[0] <= resolution <= RESOLUTION_RANGE[1]
            else 20
        )
        self.spin_resolution.valueChanged.connect(self._changed)
        layout.addWidget(self.spin_resolution)
        self._show_colour()

    def colour(self):
        return self._colour

    def resolution(self):
        return self.spin_resolution.value()

    def pick_colour(self):
        chosen = QColorDialog.getColor(QColor(self._colour), self, "Arrow colour")
        if chosen.isValid():
            self._colour = chosen.name()
            self._show_colour()
            self._changed()

    def _show_colour(self):
        self.btn_colour.setStyleSheet(
            f"background-color: {self._colour}; border: 1px solid #888888;"
        )

    def _changed(self, *_args):
        # save_section logs a failure itself; the arrows are redrawn regardless.
        save_section(
            self.settings_file,
            self.section,
            {"colour": self._colour, "resolution": self.resolution()},
        )
        self.on_change()
