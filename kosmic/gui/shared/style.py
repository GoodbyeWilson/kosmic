# The application style: Fusion, with the sizes the stylesheet cannot set.
#
# A table's row height comes from its vertical header's default section
# size, which QHeaderView reads from the style when it is built. Setting it
# here gives every table in the app tokens.ROW_HEIGHT, including the ones
# pages build from a plain QTableWidget.
from __future__ import annotations

from PyQt6.QtWidgets import QProxyStyle, QStyle

from kosmic.gui.shared import tokens


class KosmicStyle(QProxyStyle):
    """Fusion, with table rows ``tokens.ROW_HEIGHT`` tall."""

    def __init__(self):
        super().__init__("Fusion")

    def pixelMetric(self, metric, option=None, widget=None):
        if metric == QStyle.PixelMetric.PM_HeaderDefaultSectionSizeVertical:
            return tokens.ROW_HEIGHT
        return super().pixelMetric(metric, option, widget)
