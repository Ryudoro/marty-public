from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .conventions import ConventionProfile, DEFAULT_CONVENTIONS
from .converter import ConversionOptions, convert_ufo
from .errors import ConversionError
from .loader import load_ufo
from .validator import validate_model


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ufo-to-marty",
        description="Convert a UFO model directory into a MARTY C++ model.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    inspect = sub.add_parser("inspect", help="Inspect and validate a UFO model")
    inspect.add_argument("ufo", type=Path)
    inspect.add_argument("--json", action="store_true", dest="as_json")
    inspect.add_argument("--strict", action="store_true")
    inspect.add_argument("--timeout", type=float, default=60.0)
    inspect.add_argument(
        "--conventions", type=Path, help="JSON convention profile"
    )

    convert = sub.add_parser("convert", help="Generate MARTY C++ model files")
    convert.add_argument("ufo", type=Path)
    convert.add_argument("output", type=Path)
    convert.add_argument("--model-name", required=True)
    convert.add_argument("--namespace", default="mty::ufo")
    convert.add_argument(
        "--allow-unsupported",
        action="store_true",
        help="Skip unsupported vertices instead of failing the conversion",
    )
    convert.add_argument("--timeout", type=float, default=60.0)
    convert.add_argument(
        "--conventions", type=Path, help="JSON convention profile"
    )
    return parser


def _print_diagnostics(items) -> None:
    for item in items:
        context = f" ({item.context})" if item.context else ""
        print(f"[{item.severity.value.upper()}] {item.code}: {item.message}{context}")


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        conventions = (
            ConventionProfile.from_json_file(args.conventions)
            if args.conventions
            else DEFAULT_CONVENTIONS
        )
        if args.command == "inspect":
            model = load_ufo(args.ufo, timeout=args.timeout)
            diagnostics = validate_model(
                model, strict=args.strict, conventions=conventions
            )
            if args.as_json:
                print(
                    json.dumps(
                        {
                            "model": model.to_dict(),
                            "conventions": conventions.to_dict(),
                            "diagnostics": [item.to_dict() for item in diagnostics.items],
                        },
                        indent=2,
                        sort_keys=True,
                    )
                )
            else:
                print(f"Source: {model.source}")
                _print_diagnostics(diagnostics.items)
            return 1 if diagnostics.has_errors else 0

        result = convert_ufo(
            args.ufo,
            args.output,
            ConversionOptions(
                model_name=args.model_name,
                namespace=args.namespace,
                strict=not args.allow_unsupported,
                import_timeout=args.timeout,
                conventions=conventions,
            ),
        )
        _print_diagnostics(result.diagnostics)
        print(f"Header:   {result.backend.header_path}")
        print(f"Source:   {result.backend.source_path}")
        print(f"Manifest: {result.backend.manifest_path}")
        print(f"Verifier: {result.backend.verifier_path}")
        print(
            f"Generated {result.backend.generated_vertices} vertices; "
            f"skipped {result.backend.skipped_vertices}."
        )
        return 0
    except ConversionError as exc:
        print(f"ufo-to-marty: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
