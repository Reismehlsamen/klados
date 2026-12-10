"""Guards for the project rules that can be checked mechanically."""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).parent.parent
FORBIDDEN_IN_CORE = {"PySide6", "shiboken6", "PyQt5", "PyQt6", "gui"}
SOURCE_DIRS = ("core", "gui", "installer", "tools")


def _python_files(*directories: str) -> list[Path]:
    return sorted(
        path for directory in directories for path in (PROJECT_ROOT / directory).rglob("*.py")
    )


def _imported_roots(tree: ast.AST) -> set[str]:
    roots = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            roots.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            roots.add(node.module.split(".")[0])
    return roots


@pytest.mark.parametrize(
    "path", _python_files("core"), ids=lambda p: str(p.relative_to(PROJECT_ROOT))
)
def test_core_does_not_import_the_user_interface(path: Path) -> None:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assert not _imported_roots(tree) & FORBIDDEN_IN_CORE


@pytest.mark.parametrize(
    "path", _python_files(*SOURCE_DIRS), ids=lambda p: str(p.relative_to(PROJECT_ROOT))
)
def test_text_files_are_opened_with_an_explicit_encoding(path: Path) -> None:
    """Windows defaults to a legacy code page, so the encoding must never be implicit."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    offenders = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        name = func.id if isinstance(func, ast.Name) else getattr(func, "attr", "")
        if name not in {"open", "read_text", "write_text"}:
            continue
        keywords = {keyword.arg for keyword in node.keywords}
        mode = next(
            (
                arg.value
                for arg in node.args
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str)
            ),
            "",
        )
        is_binary = "b" in mode and name == "open"
        if not is_binary and "encoding" not in keywords:
            offenders.append(node.lineno)
    assert not offenders, f"open/read_text/write_text without encoding= at lines {offenders}"


STRUCTURE_MODULE = PROJECT_ROOT / "core" / "analysis" / "structure.py"


@pytest.mark.parametrize(
    "path", _python_files(*SOURCE_DIRS), ids=lambda p: str(p.relative_to(PROJECT_ROOT))
)
def test_only_the_structure_module_imports_viennarna(path: Path) -> None:
    """ViennaRNA (module RNA) stays behind core/analysis/structure.py, so that it can be
    replaced: its licence does not fit the GPL."""
    if path == STRUCTURE_MODULE:
        return
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assert "RNA" not in _imported_roots(tree)


def test_the_structure_module_imports_viennarna() -> None:
    tree = ast.parse(STRUCTURE_MODULE.read_text(encoding="utf-8"))
    assert "RNA" in _imported_roots(tree)
    assert "seqfold" not in _imported_roots(tree)
