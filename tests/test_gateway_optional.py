"""Gateway without its module, as in the public release: the window hides its commands."""

from __future__ import annotations

import pytest


def test_the_window_leaves_its_commands_out(qapp, monkeypatch: pytest.MonkeyPatch) -> None:
    import gui.gateway_commands as commands
    import gui.primer_planning as planning
    from gui.main_window import MainWindow

    monkeypatch.setattr(commands, "GatewayDialog", None)
    monkeypatch.setattr(planning, "design_gateway_primers", None)
    window = MainWindow()
    paths = [entry.path for entry in window.commands.entries()]
    assert paths
    assert not [path for path in paths if "Gateway" in path]
    window.close()
