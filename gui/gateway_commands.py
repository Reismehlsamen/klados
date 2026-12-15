"""Gateway BP and LR: the command that opens its dialog.

A part of the main window (``MainWindow`` inherits it); its methods use the window's state
as ``self``. The dialog itself is ``gui/gateway_dialog.py``, and a finished product becomes a
file through ``open_construct`` of the ligation commands.
"""

from __future__ import annotations

from PySide6.QtGui import QAction

try:
    from gui.gateway_dialog import GatewayDialog
except ModuleNotFoundError:  # left out of the public release while its patent status is open
    GatewayDialog = None


class GatewayCommands:
    """Recombine two molecules of the open files by a BP or LR reaction."""

    def _build_gateway_actions(self) -> None:
        self.gateway_action = self._action(self.tr("Gate&way BP/LR..."), self._open_gateway)
        self.gateway_action.setToolTip(
            self.tr("Recombine att sites, see the clone and the byproduct with ccdB")
        )
        self.gateway_action.setVisible(GatewayDialog is not None)

    def _gateway_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("cloning", self.gateway_action)]

    def _open_gateway(self) -> None:
        dialog = GatewayDialog(self)
        dialog.exec()
        dialog.deleteLater()
