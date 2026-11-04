"""Compatibility helpers for trusted UFO models generated as Python 2 code.

The original UFO tree is never modified.  When legacy syntax is detected, a
copy is made in a temporary directory and only that copy is patched before the
isolated snapshot process imports it.
"""

from __future__ import annotations

import io
import re
import shutil
import tempfile
import tokenize
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator


@dataclass(slots=True)
class LegacyPatchReport:
    applied: bool = False
    files: list[str] = field(default_factory=list)
    transformations: dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> dict[str, object]:
        return {
            "applied": self.applied,
            "files": list(self.files),
            "transformations": dict(sorted(self.transformations.items())),
        }


def _read_python_file(path: Path) -> tuple[str, str]:
    try:
        with tokenize.open(path) as handle:
            return handle.read(), handle.encoding
    except (SyntaxError, UnicodeDecodeError):
        for encoding in ("latin-1", "cp1252"):
            try:
                return path.read_text(encoding=encoding), encoding
            except UnicodeDecodeError:
                continue
        raise


def _sub(code: str, pattern: str, replacement: str, name: str, counts: dict[str, int], *, flags: int = 0) -> str:
    code, count = re.subn(pattern, replacement, code, flags=flags)
    if count:
        counts[name] = counts.get(name, 0) + count
    return code


def _patch_runtime_tokens(code: str, counts: dict[str, int]) -> str:
    name_replacements = {
        "xrange": ("range", "xrange"),
        "raw_input": ("input", "raw_input"),
        "basestring": ("str", "basestring"),
        "unicode": ("str", "unicode"),
        "long": ("int", "long"),
    }
    attribute_replacements = {
        "iteritems": ("items", "dict_iteritems"),
        "iterkeys": ("keys", "dict_iterkeys"),
        "itervalues": ("values", "dict_itervalues"),
    }
    lines = code.splitlines(keepends=True)
    offsets = [0]
    for line in lines:
        offsets.append(offsets[-1] + len(line))

    replacements: list[tuple[int, int, str, str]] = []
    previous_significant = ""
    try:
        tokens = tokenize.generate_tokens(io.StringIO(code).readline)
        for token in tokens:
            replacement: tuple[str, str] | None = None
            if token.type == tokenize.NAME and token.string in name_replacements:
                replacement = name_replacements[token.string]
            elif (
                token.type == tokenize.NAME
                and token.string in attribute_replacements
                and previous_significant == "."
            ):
                replacement = attribute_replacements[token.string]
            elif token.type == tokenize.OP and token.string == "<>":
                replacement = ("!=", "not_equal")

            if replacement is not None:
                start = offsets[token.start[0] - 1] + token.start[1]
                end = offsets[token.end[0] - 1] + token.end[1]
                replacements.append((start, end, replacement[0], replacement[1]))

            if token.type not in {
                tokenize.ENCODING,
                tokenize.NL,
                tokenize.NEWLINE,
                tokenize.INDENT,
                tokenize.DEDENT,
                tokenize.COMMENT,
            }:
                previous_significant = token.string
    except (IndentationError, tokenize.TokenError):
        return code

    for start, end, replacement, name in reversed(replacements):
        code = code[:start] + replacement + code[end:]
        counts[name] = counts.get(name, 0) + 1
    return code


def patch_python2_source(code: str) -> tuple[str, dict[str, int]]:
    """Apply conservative source-level fixes used by legacy UFO generators."""

    counts: dict[str, int] = {}

    # ``raise UFOError, message`` -> ``raise UFOError(message)``.
    code = _sub(
        code,
        r"(?m)^(\s*)raise\s+([A-Za-z_][\w\.]*)\s*,\s*(.+?)\s*$",
        r"\1raise \2(\3)",
        "raise_statement",
        counts,
    )

    # ``except Error, exc:`` -> ``except Error as exc:``.
    code = _sub(
        code,
        r"(?m)^(\s*)except\s+([^:\n]+?)\s*,\s*([A-Za-z_]\w*)\s*:",
        r"\1except \2 as \3:",
        "except_statement",
        counts,
    )

    # Handle the common redirected print form before the generic print rule.
    code = _sub(
        code,
        r"(?m)^(\s*)print\s*>>\s*([^,\n]+)\s*,\s*(.+?)\s*$",
        r"\1print(\3, file=\2)",
        "print_redirect",
        counts,
    )
    code = _sub(
        code,
        r"(?m)^(\s*)print\s+(.+?)\s*$",
        r"\1print(\2)",
        "print_statement",
        counts,
    )

    # Runtime compatibility patterns are replaced token-by-token so values in
    # strings, comments, parameter expressions and LaTeX names remain intact.
    code = _patch_runtime_tokens(code, counts)

    return code, counts


def _scan_patches(root: Path) -> dict[Path, tuple[str, str, dict[str, int]]]:
    patches: dict[Path, tuple[str, str, dict[str, int]]] = {}
    for source in sorted(root.rglob("*.py")):
        code, encoding = _read_python_file(source)
        patched, counts = patch_python2_source(code)
        if patched != code:
            patches[source.relative_to(root)] = (patched, encoding, counts)
    return patches


@contextmanager
def prepared_ufo_tree(source: Path) -> Iterator[tuple[Path, LegacyPatchReport]]:
    """Yield a Python-3-compatible UFO path without modifying ``source``."""

    patches = _scan_patches(source)
    report = LegacyPatchReport(applied=bool(patches))
    if not patches:
        yield source, report
        return

    with tempfile.TemporaryDirectory(prefix="ufo_py3_") as temporary:
        patched_root = Path(temporary) / source.name
        shutil.copytree(source, patched_root)
        for relative, (patched, encoding, counts) in patches.items():
            target = patched_root / relative
            target.write_text(patched, encoding=encoding)
            report.files.append(relative.as_posix())
            for name, count in counts.items():
                report.transformations[name] = report.transformations.get(name, 0) + count
        yield patched_root, report
