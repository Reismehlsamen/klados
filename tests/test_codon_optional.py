"""Codon optimisation without its module, as in the public release: the window hides it."""

from __future__ import annotations

import pytest


def test_the_window_leaves_its_command_out(qapp, monkeypatch: pytest.MonkeyPatch) -> None:
    import gui.codon_commands as commands
    from gui.main_window import MainWindow

    monkeypatch.setattr(commands, "CodonDialog", None)
    window = MainWindow()
    paths = [entry.path for entry in window.commands.entries()]
    assert paths
    assert not [path for path in paths if "Optimise Codons" in path]
    window.close()
