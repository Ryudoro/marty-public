#!/usr/bin/env python3
"""Generate a MARTY numerical-library source and UFO decays.py references."""

from __future__ import annotations

import argparse
import cmath
import csv
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

DEFAULT_MODELS = (
    "standard_model_nlo",
    "anomaly_free_zprime",
    "scalar_leptoquark",
    "alp_linear_eft",
)


@dataclass(frozen=True)
class Channel:
    model: str
    header: str
    qualified_class: str
    function: str
    parent: str
    first: str
    second: str
    parent_mass: float
    first_mass: float
    second_mass: float
    reference: float
    expression: str
    no_simplify: bool


def deserialize(value: Any) -> Any:
    if isinstance(value, dict) and set(value) == {"__complex__"}:
        real, imag = value["__complex__"]
        return complex(real, imag)
    return value


def evaluation_environment() -> dict[str, Any]:
    def theta_function(x: complex | float, y: complex | float = 1.0) -> complex | float:
        return y if float(x.real if isinstance(x, complex) else x) >= 0 else 0.0

    return {
        "cmath": cmath,
        "math": math,
        "pi": math.pi,
        "complex": complex,
        "abs": abs,
        "sqrt": cmath.sqrt,
        "complexconjugate": lambda value: complex(value).conjugate(),
        "conjugate": lambda value: complex(value).conjugate(),
        "re": lambda value: complex(value).real,
        "im": lambda value: complex(value).imag,
        "sec": lambda value: 1.0 / cmath.cos(value),
        "csc": lambda value: 1.0 / cmath.sin(value),
        "cot": lambda value: 1.0 / cmath.tan(value),
        "asec": lambda value: cmath.acos(1.0 / value),
        "acsc": lambda value: cmath.asin(1.0 / value),
        "theta_function": theta_function,
        "reglog": cmath.log,
        "cond": lambda condition, yes, no: yes if condition else no,
    }


def evaluate_expression(expression: str, values: dict[str, Any]) -> complex:
    env = evaluation_environment()
    env.update(values)
    return complex(eval(expression, {"__builtins__": {}}, env))  # noqa: S307 - trusted UFO data


def resolve_parameters(parameters: list[dict[str, Any]]) -> dict[str, Any]:
    values: dict[str, Any] = {}
    pending: list[dict[str, Any]] = []
    for parameter in parameters:
        value = deserialize(parameter.get("value"))
        if parameter.get("nature") == "external" and not isinstance(value, str):
            values[parameter["name"]] = value
        else:
            pending.append(parameter)

    for _ in range(len(pending) + 2):
        progress = False
        remaining: list[dict[str, Any]] = []
        for parameter in pending:
            value = deserialize(parameter.get("value"))
            if not isinstance(value, str):
                values[parameter["name"]] = value
                progress = True
                continue
            try:
                values[parameter["name"]] = evaluate_expression(value, values)
                progress = True
            except (NameError, TypeError, ZeroDivisionError, ValueError):
                remaining.append(parameter)
        pending = remaining
        if not pending or not progress:
            break
    return values


def alias_map(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    aliases: dict[str, dict[str, Any]] = {}
    for particle in manifest.get("particles", []):
        canonical = str(particle.get("canonical", ""))
        for alias in particle.get("aliases", []):
            aliases[str(alias["name"])] = {
                **particle,
                "conjugated": bool(alias.get("conjugated", False)),
            }
        if canonical and canonical not in aliases:
            aliases[canonical] = {
                **particle,
                "conjugated": False,
            }
    return aliases


def is_alp_particle(name: str, info: dict[str, Any]) -> bool:
    spin = abs(int(info.get("spin", 0)))
    color = abs(int(info.get("color", 1)))
    pdg = abs(int(info.get("pdg", 0)))
    canonical = str(info.get("canonical", name))
    named = bool(re.search(r"(?i)(^a$|^ax$|^a0$|alp|axion)", name)) or bool(
        re.search(r"(?i)(^a$|^ax$|^a0$|alp|axion)", canonical)
    )
    return (spin in {0, 1} and named) or (
        spin == 1 and color == 1 and pdg >= 9_000_000
    )


def is_vector_particle(name: str, info: dict[str, Any]) -> bool:
    if abs(int(info.get("spin", 0))) == 3:
        return True
    canonical = str(info.get("canonical", name))
    pattern = r"(?i)(A|photon|gamma|g|gluon|Z|Z0|W\+|W-|Wplus|Wminus)"
    return bool(re.fullmatch(pattern, name) or re.fullmatch(pattern, canonical))


def mass_of(alias: str, aliases: dict[str, dict[str, Any]], values: dict[str, Any]) -> float | None:
    particle = aliases.get(alias)
    if particle is None:
        return None
    symbol = particle.get("mass", "ZERO")
    if symbol in {None, "ZERO"}:
        return 0.0
    value = values.get(symbol)
    if value is None:
        return None
    number = complex(value)
    if abs(number.imag) > 1.0e-10:
        return None
    return float(number.real)


def channel_priority(model: str, parent: str, daughters: tuple[str, str], aliases: dict[str, dict[str, Any]]) -> int | None:
    pdgs = [abs(int(aliases.get(name, {}).get("pdg", 0))) for name in daughters]
    pinfo = aliases.get(parent, {})
    if model == "standard_model_nlo":
        preferred = {"W+": 0, "W-": 1, "Z": 2, "H": 3, "t": 4, "t~": 5}
        if parent not in preferred:
            return None
        bonus = 0
        if set(pdgs) & {11, 12}:
            bonus = -2
        elif set(pdgs) & {15}:
            bonus = -1
        return 10 * preferred[parent] + bonus
    if model == "anomaly_free_zprime":
        if not re.search(r"(?i)(^zp$|zprime|z_p|z')", parent):
            return None
        if sorted(abs(int(aliases.get(name, {}).get("spin", 0))) for name in daughters) != [2, 2]:
            return None
        return 0 if set(pdgs) == {11} else 1 if set(pdgs) == {13} else 2 if set(pdgs) == {6} else 5
    if model == "scalar_leptoquark":
        if abs(int(pinfo.get("spin", 0))) != 1 or abs(int(pinfo.get("color", 1))) not in {3, 6}:
            return None
        if not any(1 <= pdg <= 6 for pdg in pdgs) or not any(11 <= pdg <= 16 for pdg in pdgs):
            return None
        return 0 if 6 in pdgs else 1 if 5 in pdgs else 2
    if model == "alp_linear_eft":
        if not is_alp_particle(parent, pinfo):
            return None
        daughter_infos = [aliases.get(name, {}) for name in daughters]
        if not all(
            is_vector_particle(name, info)
            for name, info in zip(daughters, daughter_infos)
        ):
            return None
        sorted_pdgs = sorted(pdgs)
        if sorted_pdgs == [22, 22]:
            return 0
        if sorted_pdgs == [21, 21]:
            return 1
        colors = [abs(int(info.get("color", 1))) for info in daughter_infos]
        return 2 if colors == [1, 1] else 3 if all(color > 1 for color in colors) else None
    if model == "inert_doublet":
        spins = [abs(int(pinfo.get("spin", 0)))] + [abs(int(aliases.get(name, {}).get("spin", 0))) for name in daughters]
        return 0 if spins == [1, 1, 1] else None
    return None


def identifier(text: str) -> str:
    value = re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")
    return value or "channel"


def select_channels(manifest_path: Path, max_channels: int) -> list[Channel]:
    manifest = json.loads(manifest_path.read_text())
    model = manifest_path.parent.name
    values = resolve_parameters(manifest.get("parameters", []))
    aliases = alias_map(manifest)
    candidates: list[tuple[int, Channel]] = []
    serial = 0
    for decay in manifest.get("decays", []):
        parent = decay.get("particle")
        for entry in decay.get("partial_widths", []):
            daughters = tuple(entry.get("daughters", []))
            if len(daughters) != 2 or parent not in aliases or any(name not in aliases for name in daughters):
                continue
            priority = channel_priority(model, parent, daughters, aliases)
            if priority is None:
                continue
            masses = [mass_of(name, aliases, values) for name in (parent, *daughters)]
            if any(value is None for value in masses):
                continue
            parent_mass, first_mass, second_mass = (float(value) for value in masses)
            if parent_mass <= first_mass + second_mass:
                continue
            expression = str(entry.get("value", "0"))
            try:
                reference_complex = evaluate_expression(expression, values)
            except Exception:  # noqa: BLE001 - unsupported model expression is skipped and reported in inventory
                continue
            if abs(reference_complex.imag) > 1.0e-8 * max(1.0, abs(reference_complex.real)):
                continue
            reference = float(reference_complex.real)
            if not math.isfinite(reference) or reference <= 0.0:
                continue
            function = identifier(f"M2_{model}_{parent}_{daughters[0]}_{daughters[1]}_{serial}")
            serial += 1
            namespace = str(manifest.get("namespace", "mty::ufo"))
            class_name = str(manifest["class_name"])
            candidates.append(
                (
                    priority,
                    Channel(
                        model=model,
                        header=f"{model}.h",
                        qualified_class=f"{namespace}::{class_name}",
                        function=function,
                        parent=parent,
                        first=daughters[0],
                        second=daughters[1],
                        parent_mass=parent_mass,
                        first_mass=first_mass,
                        second_mass=second_mass,
                        reference=reference,
                        expression=expression,
                        no_simplify=model == "alp_linear_eft",
                    ),
                )
            )
    candidates.sort(key=lambda item: (item[0], item[1].parent, item[1].first, item[1].second))

    # Legacy UFO packages can import decays.py twice (once through the package
    # and once through an absolute Python-2-style import).  The resulting
    # manifest then contains byte-for-byte identical Decay objects twice.
    # Keep the first physical channel only; do not count duplicate metadata as
    # independent reference calculations or independent MARTY functions.
    unique: list[Channel] = []
    seen: set[tuple[Any, ...]] = set()
    for _, channel in candidates:
        key = (
            channel.model,
            channel.parent,
            channel.first,
            channel.second,
            channel.parent_mass,
            channel.first_mass,
            channel.second_mass,
            channel.reference,
            channel.expression,
            channel.no_simplify,
        )
        if key in seen:
            continue
        seen.add(key)
        unique.append(channel)
        if len(unique) >= max_channels:
            break
    return unique


def cpp_string(value: str) -> str:
    return value.replace("\\", "\\\\").replace('"', '\\"')


def render_cpp(channels: list[Channel]) -> str:
    headers = sorted({channel.header for channel in channels})
    lines = [*(f'#include "{header}"' for header in headers), "", "#include <marty.h>", "",
             "#include <filesystem>", "#include <iostream>", "#include <sstream>",
             "#include <stdexcept>", "#include <string>", "#include <string_view>", "", "namespace {", "",
             "std::string expressionText(csl::Expr const &expression)", "{", "    std::ostringstream output;", "    output << expression;", "    return output.str();", "}", "",
             "bool containsRawIndexedObjects(csl::Expr const &expression)", "{", "    const std::string text = expressionText(expression);", "    return !csl::Abbrev::getFreeStructure(expression).empty()", "        || text.find(\"gamma_{\") != std::string::npos", "        || text.find(\"sigma_{\") != std::string::npos", "        || text.find(\"P_L_{\") != std::string::npos", "        || text.find(\"P_R_{\") != std::string::npos", "        || text.find(\"C_{\") != std::string::npos;", "}", "",
             "template <class Model>", "csl::Expr squaredAmplitude(Model &model, std::string_view parent, std::string_view first, std::string_view second, bool simplify)", "{", "    mty::FeynOptions options;", "    options.simplifyAmplitudes = simplify;", "    auto amplitude = model.computeAmplitude(", "        mty::Order::TreeLevel,", "        {model.getUFOInsertion(parent, true), model.getUFOInsertion(first, false), model.getUFOInsertion(second, false)},", "        options);", "    if (amplitude.empty())", "        throw std::runtime_error(std::string(parent) + \" -> \" + std::string(first) + \" + \" + std::string(second) + \" generated no amplitude\");", "    csl::Expr squared = model.computeSquaredAmplitude(amplitude);", "    if (containsRawIndexedObjects(squared))", "        throw std::runtime_error(std::string(parent) + \" -> \" + std::string(first) + \" + \" + std::string(second) + \" has an unreduced squared amplitude\");", "    return squared;", "}", "", "} // namespace", "", "int main(int argc, char **argv)", "{", "    try {", "        if (argc != 2) {", "            std::cerr << \"Usage: \" << argv[0] << \" OUTPUT_ROOT\\n\";", "            return 2;", "        }", "        const std::filesystem::path outputRoot = std::filesystem::absolute(argv[1]);", "        const std::filesystem::path libraryDirectory = outputRoot / \"ufo_public_decay_references\";", "        std::filesystem::remove_all(libraryDirectory);", "        std::filesystem::create_directories(outputRoot);", "        mty::option::displayAbbreviations = false;", "        csl::LibraryGenerator::setQuadruplePrecision(false);", "        csl::LibraryGenerator library(\"ufo_public_decay_references\", outputRoot.string());", "        library.setOptimization(false);", "#ifdef UFO_MARTY_SOURCE_INCLUDE", "        library.addIPath(UFO_MARTY_SOURCE_INCLUDE);", "#endif", ""]
    grouped: dict[tuple[str, str], list[Channel]] = {}
    for channel in channels:
        grouped.setdefault((channel.model, channel.qualified_class), []).append(channel)
    for index, ((model, qualified_class), model_channels) in enumerate(sorted(grouped.items())):
        variable = f"model_{index}"
        lines += [f"        {qualified_class} {variable};", "        {", "            std::ostringstream validation;", f"            if (!{variable}.validateImportedModel(validation))", f"                throw std::runtime_error(\"{cpp_string(model)} validation failed: \" + validation.str());", "        }"]
        for channel in model_channels:
            lines += [
                f"        std::cout << \"[public decay reference] {cpp_string(channel.model)}: {cpp_string(channel.parent)} -> {cpp_string(channel.first)} {cpp_string(channel.second)}\\n\";",
                f"        library.addFunction(\"{cpp_string(channel.function)}\", squaredAmplitude({variable}, \"{cpp_string(channel.parent)}\", \"{cpp_string(channel.first)}\", \"{cpp_string(channel.second)}\", {'false' if channel.no_simplify else 'true'}), true);",
            ]
        lines.append("")
    lines += ["        library.print();", "        std::cout << \"[public decay reference] wrote numerical library to \" << libraryDirectory << '\\n';", "        return 0;", "    }", "    catch (std::exception const &error) {", "        std::cerr << \"[public decay reference] ERROR: \" << error.what() << '\\n';", "        return 1;", "    }", "}", ""]
    return "\n".join(lines)


def write_csv(path: Path, channels: list[Channel]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("function", "model", "parent", "first", "second", "parent_mass", "first_mass", "second_mass", "reference", "no_simplify"))
        for channel in channels:
            writer.writerow((channel.function, channel.model, channel.parent, channel.first, channel.second, f"{channel.parent_mass:.17g}", f"{channel.first_mass:.17g}", f"{channel.second_mass:.17g}", f"{channel.reference:.17g}", int(channel.no_simplify)))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--generated-root", type=Path, required=True)
    parser.add_argument("--models", nargs="+", default=list(DEFAULT_MODELS))
    parser.add_argument("--max-channels-per-model", type=int, default=4)
    parser.add_argument("--output-cpp", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    args = parser.parse_args()

    channels: list[Channel] = []
    missing: list[str] = []
    for model in args.models:
        manifest = args.generated_root / model / f"{model}.manifest.json"
        if not manifest.exists():
            missing.append(model)
            continue
        selected = select_channels(manifest, args.max_channels_per_model)
        print(f"[public decay reference] {model}: selected {len(selected)} decays.py channel(s)")
        channels.extend(selected)
    if missing:
        raise SystemExit("missing manifests: " + ", ".join(missing))
    if not channels:
        raise SystemExit("no evaluable positive two-body decays.py channels were selected")
    args.output_cpp.parent.mkdir(parents=True, exist_ok=True)
    args.output_cpp.write_text(render_cpp(channels))
    write_csv(args.output_csv, channels)
    print(f"[public decay reference] wrote {len(channels)} channels to {args.output_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
