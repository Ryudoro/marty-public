#!/usr/bin/env python3
"""Diagnose a Z' decays.py mismatch from manifest-level vertex couplings.

The script evaluates the public UFO parameters and couplings independently of
MARTY, reconstructs effective left/right Z' fermion couplings from the
manifest's Lorentz components, and compares the corresponding analytic 1->2
width with both decays.py and an optional MARTY result CSV.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

from prepare_public_decay_reference_benchmark import (
    alias_map,
    evaluate_expression,
    mass_of,
    resolve_parameters,
)


def _complex_text(value: complex) -> str:
    return f"{value.real:.17g}{value.imag:+.17g}j"


def _matching_vertices(
    manifest: dict[str, Any],
    parent: str,
    first: str,
    second: str,
) -> list[dict[str, Any]]:
    target = sorted((parent, first, second))
    return [
        vertex
        for vertex in manifest.get("vertices", [])
        if sorted(str(name) for name in vertex.get("particles", [])) == target
    ]


def _resolved_coupling(raw: Any, values: dict[str, Any]) -> complex:
    if isinstance(raw, dict) and set(raw) == {"__complex__"}:
        real, imag = raw["__complex__"]
        return complex(real, imag)
    if isinstance(raw, (int, float, complex)):
        return complex(raw)
    return evaluate_expression(str(raw), values)


def effective_chiral_couplings(
    vertices: list[dict[str, Any]],
    values: dict[str, Any],
) -> tuple[complex, complex, list[dict[str, Any]]]:
    g_left = 0j
    g_right = 0j
    components: list[dict[str, Any]] = []

    for vertex in vertices:
        lorentz = vertex.get("lorentz", [])
        for coupling in vertex.get("couplings", []):
            index = int(coupling.get("lorentz_index", -1))
            if index < 0 or index >= len(lorentz):
                continue
            item = lorentz[index]
            structure = str(item.get("structure", ""))
            raw = coupling.get("value", "0")
            value = _resolved_coupling(raw, values)

            if "ProjM" in structure:
                g_left += value
                kind = "left"
            elif "ProjP" in structure:
                g_right += value
                kind = "right"
            elif "Gamma" in structure:
                g_left += value
                g_right += value
                kind = "vector"
            else:
                kind = "unclassified"

            components.append(
                {
                    "vertex": vertex.get("name"),
                    "coupling": coupling.get("name"),
                    "raw_value": raw,
                    "resolved": _complex_text(value),
                    "lorentz": item.get("name"),
                    "structure": structure,
                    "classification": kind,
                }
            )

    return g_left, g_right, components


def analytic_vector_width(
    parent_mass: float,
    fermion_mass: float,
    g_left: complex,
    g_right: complex,
    color_factor: int = 1,
) -> float:
    if parent_mass <= 2.0 * fermion_mass:
        return 0.0
    ratio = (fermion_mass / parent_mass) ** 2
    beta = math.sqrt(max(0.0, 1.0 - 4.0 * ratio))
    bracket = (
        (abs(g_left) ** 2 + abs(g_right) ** 2) * (1.0 - ratio)
        + 6.0 * (g_left * g_right.conjugate()).real * ratio
    )
    return color_factor * parent_mass * beta * bracket / (24.0 * math.pi)


def unique_decay_reference(
    manifest: dict[str, Any],
    parent: str,
    first: str,
    second: str,
    values: dict[str, Any],
) -> tuple[float | None, list[str]]:
    expressions: list[str] = []
    values_found: list[float] = []
    target = sorted((first, second))
    for decay in manifest.get("decays", []):
        if decay.get("particle") != parent:
            continue
        for entry in decay.get("partial_widths", []):
            if sorted(entry.get("daughters", [])) != target:
                continue
            expression = str(entry.get("value", "0"))
            value = evaluate_expression(expression, values)
            if abs(value.imag) > 1.0e-10 * max(1.0, abs(value.real)):
                continue
            if expression not in expressions:
                expressions.append(expression)
                values_found.append(float(value.real))
    if not values_found:
        return None, expressions
    first_value = values_found[0]
    if any(
        abs(value - first_value) > 1.0e-12 * max(1.0, abs(first_value))
        for value in values_found[1:]
    ):
        raise RuntimeError(
            f"non-identical decays.py references for {parent} -> "
            f"{first} {second}: {values_found}"
        )
    return first_value, expressions


def load_integrated_results(
    path: Path | None,
) -> dict[tuple[str, str, str], float]:
    if path is None or not path.exists():
        return {}
    result: dict[tuple[str, str, str], float] = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row.get("model") != "anomaly_free_zprime":
                continue
            key = (row["parent"], row["first"], row["second"])
            result.setdefault(key, float(row["integrated"]))
    return result


def relative_error(lhs: float, rhs: float) -> float:
    return abs(lhs - rhs) / max(1.0e-30, abs(lhs), abs(rhs))


def amplitude_ratio(width_lhs: float, width_rhs: float) -> float:
    if width_lhs < 0.0 or width_rhs <= 0.0:
        return math.nan
    return math.sqrt(width_lhs / width_rhs)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text())
    values = resolve_parameters(manifest.get("parameters", []))
    aliases = alias_map(manifest)
    integrated = load_integrated_results(args.results)

    channels = (("Zp", "e-", "e+"), ("Zp", "mu-", "mu+"))
    report: dict[str, Any] = {
        "model": "anomaly_free_zprime",
        "channels": [],
    }
    marty_decays_amplitude_ratios: list[float] = []

    for parent, first, second in channels:
        vertices = _matching_vertices(manifest, parent, first, second)
        if not vertices:
            print(
                f"[Zp diagnostic] SKIP {parent} -> {first} {second}: "
                "no manifest vertex"
            )
            continue

        g_left, g_right, components = effective_chiral_couplings(vertices, values)
        parent_mass = mass_of(parent, aliases, values)
        first_mass = mass_of(first, aliases, values)
        if parent_mass is None or first_mass is None:
            raise RuntimeError(
                f"cannot resolve masses for {parent} -> {first} {second}"
            )

        analytic = analytic_vector_width(
            parent_mass,
            first_mass,
            g_left,
            g_right,
        )
        reference, expressions = unique_decay_reference(
            manifest,
            parent,
            first,
            second,
            values,
        )

        imported = integrated.get((parent, first, second))
        if imported is None:
            imported = integrated.get((parent, second, first))

        item: dict[str, Any] = {
            "parent": parent,
            "first": first,
            "second": second,
            "vertices": [vertex.get("name") for vertex in vertices],
            "components": components,
            "g_left": _complex_text(g_left),
            "g_right": _complex_text(g_right),
            "analytic_from_vertices": analytic,
            "ufo_decays_reference": reference,
            "marty_integrated": imported,
            "decays_expressions": expressions,
        }

        print(f"\n[Zp diagnostic] {parent} -> {first} {second}")
        print(f"  vertices: {item['vertices']}")
        for component in components:
            print(
                "  component "
                f"{component['vertex']}:{component['coupling']} "
                f"[{component['classification']}] "
                f"{component['lorentz']} = {component['resolved']} "
                f"raw={component['raw_value']}"
            )
            print(f"    structure: {component['structure']}")
        print(f"  gL={item['g_left']}  gR={item['g_right']}")
        print(f"  analytic from vertex couplings = {analytic:.17g} GeV")
        if reference is not None:
            print(f"  UFO decays.py                 = {reference:.17g} GeV")
            print(f"  vertex/decays ratio           = {analytic/reference:.17g}")
            item["vertex_vs_decays_relative_error"] = relative_error(
                analytic,
                reference,
            )
        if imported is not None:
            print(f"  MARTY integrated              = {imported:.17g} GeV")
            print(f"  MARTY/vertex ratio            = {imported/analytic:.17g}")
            item["marty_vs_vertex_relative_error"] = relative_error(
                imported,
                analytic,
            )
            if reference is not None:
                width_ratio = imported / reference
                amp_ratio = amplitude_ratio(imported, reference)
                print(f"  MARTY/decays ratio            = {width_ratio:.17g}")
                print(f"  MARTY/decays amplitude ratio  = {amp_ratio:.17g}")
                item["marty_vs_decays_relative_error"] = relative_error(
                    imported,
                    reference,
                )
                item["marty_vs_decays_width_ratio"] = width_ratio
                item["marty_vs_decays_amplitude_ratio"] = amp_ratio
                if math.isfinite(amp_ratio):
                    marty_decays_amplitude_ratios.append(amp_ratio)

        vertex_matches_decays = (
            reference is not None
            and relative_error(reference, analytic) < 5.0e-2
        )
        amplitude_is_doubled = (
            imported is not None
            and reference is not None
            and abs(amplitude_ratio(imported, reference) - 2.0) < 5.0e-2
        )

        if imported is not None and relative_error(imported, analytic) < 2.0e-7:
            item["diagnosis"] = "MARTY agrees with the UFO vertex couplings"
        elif amplitude_is_doubled and vertex_matches_decays:
            item["diagnosis"] = (
                "MARTY amplitude is approximately twice the UFO "
                "vertex/decays.py normalization"
            )
        elif amplitude_is_doubled:
            item["diagnosis"] = (
                "MARTY width is approximately four times decays.py; "
                "the manifest chiral decomposition is incomplete or "
                "convention-dependent for this channel"
            )
        elif reference is not None and relative_error(reference, analytic) < 2.0e-7:
            item["diagnosis"] = "decays.py agrees with the UFO vertex couplings"
        else:
            item["diagnosis"] = "inconclusive"
        print(f"  diagnosis: {item['diagnosis']}")
        report["channels"].append(item)

    if marty_decays_amplitude_ratios:
        mean_ratio = sum(marty_decays_amplitude_ratios) / len(
            marty_decays_amplitude_ratios
        )
        spread = max(
            abs(value - mean_ratio)
            for value in marty_decays_amplitude_ratios
        )
        report["summary"] = {
            "marty_vs_decays_amplitude_ratio_mean": mean_ratio,
            "marty_vs_decays_amplitude_ratio_max_deviation": spread,
            "interpretation": (
                "a common amplitude normalization close to two is present"
                if abs(mean_ratio - 2.0) < 5.0e-2
                else "no common factor-two amplitude normalization found"
            ),
        }
        print("\n[Zp diagnostic summary]")
        print(f"  mean MARTY/decays amplitude ratio = {mean_ratio:.17g}")
        print(f"  maximum channel deviation         = {spread:.17g}")
        print(f"  interpretation: {report['summary']['interpretation']}")

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        print(f"\n[Zp diagnostic] wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
