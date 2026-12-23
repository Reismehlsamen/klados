"""Messages users see from core/: codes, parameters and their place in the translation."""

from __future__ import annotations

import ast
import copy
import pickle
import string
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from core.analysis.primer import DesignSettings
from core.cloning.mutagenesis import design_mutagenesis_primers
from core.io import read_file, write_file
from core.io.fastq import parse_fastq
from core.messages import TEMPLATES, Message

ROOT = Path(__file__).resolve().parent.parent
CORE_FILES = sorted(path for path in (ROOT / "core").rglob("*.py") if path.name != "messages.py")


def _fields(template: str) -> set[str]:
    return {field for _, field, _, _ in string.Formatter().parse(template) if field}


def test_a_message_is_its_english_text() -> None:
    message = Message("io.not_utf8", file="a.gb")
    assert message == (
        "a.gb is not UTF-8 encoded; it was read as Windows-1252. "
        "Check special characters in names and notes."
    )
    assert isinstance(message, str)
    assert (message.code, dict(message.params)) == ("io.not_utf8", {"file": "a.gb"})
    assert "UTF-8" in message
    assert str(ValueError(message)) == message


def test_a_message_cannot_be_changed() -> None:
    message = Message("primer.region_empty")
    with pytest.raises(AttributeError):
        message.code = "other"  # type: ignore[misc]
    with pytest.raises(TypeError):
        message.params["x"] = 1  # type: ignore[index]


def test_a_message_can_be_copied_and_pickled() -> None:
    inner = Message("abif.tag_unreadable", tag="PCON2")
    message = Message("io.in_file", file="read.ab1", message=inner)
    for copied in (copy.deepcopy(message), pickle.loads(pickle.dumps(message))):
        assert copied == message
        assert (copied.code, copied.params["message"].code) == ("io.in_file", inner.code)


def test_an_unknown_code_or_missing_parameter_fails() -> None:
    with pytest.raises(KeyError):
        Message("no.such.code")
    with pytest.raises(KeyError):
        Message("io.not_utf8")


def _calls() -> list[tuple[Path, ast.Call]]:
    found = []
    for path in CORE_FILES:
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "Message"
            ):
                found.append((path, node))
    return found


def test_every_message_names_a_code_with_the_fields_of_its_template() -> None:
    calls = _calls()
    assert calls
    for path, call in calls:
        where = f"{path.relative_to(ROOT)}:{call.lineno}"
        assert call.args and isinstance(call.args[0], ast.Constant), where
        code = call.args[0].value
        assert code in TEMPLATES, where
        given = {keyword.arg for keyword in call.keywords}
        assert None not in given, f"{where}: no **parameters, they cannot be checked"
        assert given == _fields(TEMPLATES[code]), where


def test_every_code_is_used() -> None:
    constants = {
        node.value
        for path in CORE_FILES
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }
    if not (ROOT / "core" / "cloning" / "gateway.py").exists():  # the public release
        constants |= {code for code in TEMPLATES if code.startswith("gateway.")}
    if not (ROOT / "core" / "analysis" / "codon.py").exists():  # likewise
        constants |= {code for code in TEMPLATES if code.startswith("codon.")}
    assert set(TEMPLATES) - constants == set()


def test_every_template_is_in_the_german_translation_file() -> None:
    tree = ET.parse(ROOT / "gui" / "translations" / "klados_de.ts")
    sources = {
        message.findtext("source")
        for context in tree.getroot()
        if context.findtext("name") == "Message"
        for message in context.iter("message")
    }
    assert set(TEMPLATES.values()) - sources == set()


# What users see carries its code and parameters, one example per area.


def test_reading_a_file_reports_by_code(tmp_path: Path) -> None:
    path = tmp_path / "cp1252.fasta"
    path.write_bytes(b">x caf\xe9\nACGT\n")
    (warning,) = read_file(path).warnings
    assert (warning.code, dict(warning.params)) == ("io.not_utf8", {"file": "cp1252.fasta"})


def test_writing_a_file_reports_by_code(tmp_path: Path, reference_dir: Path) -> None:
    record = read_file(reference_dir / "pUC19_L09137.2.gb").records[0]
    warnings = write_file([record], tmp_path / "out.fasta").warnings
    assert [(w.code, dict(w.params)) for w in warnings] == [
        ("io.fasta_sequence_only", {"record": record.name})
    ]


def test_a_broken_fastq_record_names_its_problem_by_code() -> None:
    warnings: list[Message] = []
    parse_fastq(b"@r1\nACGT\n+\n!!II\n@r2\nAC\n", Path("reads.fastq"), warnings.append)
    broken = next(w for w in warnings if w.code == "fastq.record_broken")
    assert broken.params["number"] == 2 and broken.params["kept"] == 1
    assert broken.params["problem"].code == "fastq.cut_off"
    assert broken == (
        "reads.fastq: record 2 is cut off: the file ends inside it; it and everything after "
        "it are not read (1 reads kept)."
    )


def test_design_errors_carry_their_code() -> None:
    with pytest.raises(ValueError, match="the flank cannot be negative") as caught:
        DesignSettings(flank=-1)
    assert caught.value.args[0].code == "primer.negative_flank"
    with pytest.raises(ValueError, match="nothing would change") as caught:
        design_mutagenesis_primers("ACGT" * 20, 10, 10, "")
    assert caught.value.args[0].code == "mutagenesis.no_change"
