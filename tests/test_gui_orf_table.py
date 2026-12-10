"""The ORF tab of panel C: one row per ORF, a click selects it."""

from __future__ import annotations

from PySide6.QtCore import QLocale, Qt

from gui.main_window import MainWindow


def test_orf_table_lists_orfs_and_selects(window: MainWindow, reference_dir) -> None:
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    model = window.orf_model
    orfs = window.orfs
    assert orfs
    assert model.rowCount() == len(orfs)
    assert [model.headerData(c, Qt.Orientation.Horizontal) for c in range(5)] == [
        "Frame",
        "Start",
        "End",
        "Length (aa)",
        "Strand",
    ]
    orf = orfs[0]
    segments = orf.location.segments if orf.frame > 0 else orf.location.segments[::-1]
    assert [model.index(0, c).data() for c in range(5)] == [
        f"{orf.frame:+d}",
        QLocale().toString(segments[0].start + 1),
        QLocale().toString(segments[-1].end),
        str(orf.codons),
        "+" if orf.frame > 0 else "-",
    ]

    window.orf_view.clicked.emit(model.index(0, 0))
    assert window.selection.location == orf.location
    assert window.add_orf_action in window.orf_view.actions()
    assert window.add_orf_action.isEnabled()
