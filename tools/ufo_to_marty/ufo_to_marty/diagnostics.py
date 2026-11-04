from __future__ import annotations

from dataclasses import asdict, dataclass
from enum import Enum
from typing import Iterable


class Severity(str, Enum):
    INFO = "info"
    WARNING = "warning"
    ERROR = "error"


@dataclass(frozen=True, slots=True)
class Diagnostic:
    severity: Severity
    code: str
    message: str
    context: str | None = None

    def to_dict(self) -> dict[str, str | None]:
        data = asdict(self)
        data["severity"] = self.severity.value
        return data


class DiagnosticBag:
    def __init__(self) -> None:
        self._items: list[Diagnostic] = []

    def add(
        self,
        severity: Severity,
        code: str,
        message: str,
        context: str | None = None,
    ) -> None:
        self._items.append(Diagnostic(severity, code, message, context))

    def info(self, code: str, message: str, context: str | None = None) -> None:
        self.add(Severity.INFO, code, message, context)

    def warning(self, code: str, message: str, context: str | None = None) -> None:
        self.add(Severity.WARNING, code, message, context)

    def error(self, code: str, message: str, context: str | None = None) -> None:
        self.add(Severity.ERROR, code, message, context)

    @property
    def items(self) -> tuple[Diagnostic, ...]:
        return tuple(self._items)

    @property
    def has_errors(self) -> bool:
        return any(item.severity is Severity.ERROR for item in self._items)

    def extend(self, items: Iterable[Diagnostic]) -> None:
        self._items.extend(items)
