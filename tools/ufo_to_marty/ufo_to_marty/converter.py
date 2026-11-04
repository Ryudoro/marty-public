from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .backend_marty import MartyBackend, MartyBackendOptions, MartyBackendResult
from .conventions import DEFAULT_CONVENTIONS, ConventionProfile
from .diagnostics import Diagnostic
from .errors import ConversionError
from .loader import load_ufo
from .validator import validate_model


@dataclass(frozen=True, slots=True)
class ConversionOptions:
    model_name: str
    namespace: str = "mty::ufo"
    strict: bool = True
    import_timeout: float = 60.0
    conventions: ConventionProfile = DEFAULT_CONVENTIONS


@dataclass(frozen=True, slots=True)
class ConversionResult:
    backend: MartyBackendResult
    diagnostics: tuple[Diagnostic, ...]


def convert_ufo(
    ufo_path: str | Path,
    output_dir: str | Path,
    options: ConversionOptions,
) -> ConversionResult:
    model = load_ufo(ufo_path, timeout=options.import_timeout)
    diagnostics = validate_model(
        model, strict=options.strict, conventions=options.conventions
    )
    if diagnostics.has_errors:
        messages = "\n".join(
            f"[{item.code}] {item.message}"
            for item in diagnostics.items
            if item.severity.value == "error"
        )
        raise ConversionError(f"UFO validation failed:\n{messages}")
    backend = MartyBackend(
        model,
        MartyBackendOptions(
            model_name=options.model_name,
            namespace=options.namespace,
            strict=options.strict,
            conventions=options.conventions,
        ),
        diagnostics,
    ).write(Path(output_dir).expanduser().resolve())
    return ConversionResult(backend=backend, diagnostics=diagnostics.items)
