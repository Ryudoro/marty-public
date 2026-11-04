from __future__ import annotations

import json
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any, Mapping

from .errors import ConversionError


@dataclass(frozen=True, slots=True)
class ConventionProfile:
    """Convention-sensitive choices used by the MARTY backend.

    Keeping these choices in a serialisable profile makes the importer easy to
    adapt without changing the UFO loader or the intermediate representation.
    """

    name: str = "ufo2-marty-direct-v1"
    all_momenta_incoming: bool = True
    ufo_leg_numbering_starts_at_one: bool = True
    coupling_contains_vertex_i: bool = True
    proj_m_is_left: bool = True
    conjugate_negative_pdg_member: bool = True

    def to_dict(self) -> dict[str, object]:
        return asdict(self)

    @classmethod
    def from_mapping(cls, values: Mapping[str, Any]) -> "ConventionProfile":
        allowed = {item.name for item in fields(cls)}
        unknown = sorted(set(values) - allowed)
        if unknown:
            raise ConversionError(
                "Unknown convention option(s): " + ", ".join(unknown)
            )
        merged = cls().to_dict()
        merged.update(values)
        for key, value in merged.items():
            if key == "name":
                if not isinstance(value, str) or not value.strip():
                    raise ConversionError("Convention profile 'name' must be non-empty")
            elif not isinstance(value, bool):
                raise ConversionError(
                    f"Convention option {key!r} must be a JSON boolean"
                )
        return cls(**merged)

    @classmethod
    def from_json_file(cls, path: str | Path) -> "ConventionProfile":
        source = Path(path).expanduser().resolve()
        try:
            payload = json.loads(source.read_text(encoding="utf-8"))
        except OSError as exc:
            raise ConversionError(f"Cannot read convention profile {source}: {exc}") from exc
        except json.JSONDecodeError as exc:
            raise ConversionError(
                f"Convention profile {source} is not valid JSON: {exc}"
            ) from exc
        if not isinstance(payload, dict):
            raise ConversionError("Convention profile must be a JSON object")
        return cls.from_mapping(payload)


DEFAULT_CONVENTIONS = ConventionProfile()
