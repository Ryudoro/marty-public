#!/usr/bin/env python3
"""Run a compact 1->2 amplitude matrix over several public UFO models."""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable

DEFAULT_MODELS = (
    "standard_model_nlo",
    "anomaly_free_zprime",
    "scalar_leptoquark",
    "alp_linear_eft",
    "inert_doublet",
)


@dataclass(frozen=True)
class Process:
    parent: str
    daughters: tuple[str, str]
    reason: str
    no_simplify: bool = False
    expected_diagrams: int = 1


@dataclass
class Result:
    model: str
    parent: str
    first: str
    second: str
    reason: str
    no_simplify: bool
    expected_diagrams: int
    returncode: int
    diagrams: int | None
    scalar_requested: bool
    scalar_pass: bool
    timed_out: bool
    stdout: str


def alias_info(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    aliases: dict[str, dict[str, Any]] = {}
    for particle in manifest.get("particles", []):
        canonical = str(particle.get("canonical", ""))
        common = {
            "pdg": int(particle.get("pdg", 0)),
            "spin": int(particle.get("spin", 0)),
            "color": int(particle.get("color", 1)),
            "canonical": canonical,
        }
        particle_aliases = list(particle.get("aliases", []))
        for alias in particle_aliases:
            aliases[str(alias["name"])] = {
                **common,
                "conjugated": bool(alias.get("conjugated", False)),
            }

        # Older/legacy UFOs do not always repeat the canonical MARTY name in
        # the alias vector.  Vertices, however, may use that canonical name.
        # Register it explicitly so selectors do not silently lose particles.
        if canonical and canonical not in aliases:
            aliases[canonical] = {**common, "conjugated": False}
    return aliases


def conjugate_names(manifest: dict[str, Any]) -> dict[str, str]:
    aliases = alias_info(manifest)
    by_canonical: dict[str, list[tuple[str, bool]]] = {}
    for name, info in aliases.items():
        by_canonical.setdefault(str(info.get("canonical", name)), []).append(
            (name, bool(info.get("conjugated", False)))
        )

    result: dict[str, str] = {}
    for entries in by_canonical.values():
        for name, conjugated in entries:
            opposite = next(
                (other for other, other_conjugated in entries
                 if other_conjugated != conjugated),
                name,
            )
            result[name] = opposite
    return result


def channel_vertex_count(
    manifest: dict[str, Any],
    parent: str,
    daughters: tuple[str, str],
) -> int:
    target = sorted((parent, *daughters))
    return sum(
        1
        for vertex in manifest.get("vertices", [])
        if len(vertex.get("particles", [])) == 3
        and sorted(str(name) for name in vertex.get("particles", [])) == target
    )


def trilinears(manifest: dict[str, Any]) -> list[tuple[str, tuple[str, str], str]]:
    result: list[tuple[str, tuple[str, str], str]] = []
    seen: set[tuple[str, tuple[str, str]]] = set()
    for vertex in manifest.get("vertices", []):
        particles = list(vertex.get("particles", []))
        if len(particles) != 3:
            continue
        for pos, parent in enumerate(particles):
            daughters = tuple(name for i, name in enumerate(particles) if i != pos)
            key = (parent, tuple(sorted(daughters)))
            if key in seen:
                continue
            seen.add(key)
            result.append((parent, daughters, str(vertex.get("name", "vertex"))))
    return result


def find_exact(
    candidates: Iterable[tuple[str, tuple[str, str], str]],
    parent: str,
    daughters: tuple[str, str],
) -> Process | None:
    target = sorted(daughters)
    for candidate_parent, candidate_daughters, source in candidates:
        if candidate_parent == parent and sorted(candidate_daughters) == target:
            return Process(parent, candidate_daughters, f"preferred:{source}")
    return None


def standard_model_processes(manifest: dict[str, Any]) -> list[Process]:
    candidates = trilinears(manifest)
    result: list[Process] = []
    preferred = (
        ("W+", ("e+", "ve")),
        ("Z", ("e-", "e+")),
        ("H", ("ta-", "ta+")),
        ("t", ("b", "W+")),
    )
    for parent, daughters in preferred:
        match = find_exact(candidates, parent, daughters)
        if match:
            result.append(match)
    return result


def zprime_processes(manifest: dict[str, Any]) -> list[Process]:
    aliases = alias_info(manifest)
    candidates = trilinears(manifest)
    mediators = {
        name
        for name, info in aliases.items()
        if abs(info["spin"]) == 3
        and re.search(r"(?i)(^zp$|zprime|z_p|z')", name)
    }
    ranked: list[tuple[int, Process]] = []
    for parent, daughters, source in candidates:
        if parent not in mediators:
            continue
        infos = [aliases.get(name, {}) for name in daughters]
        if sorted(abs(int(item.get("spin", 0))) for item in infos) != [2, 2]:
            continue
        pdgs = {abs(int(item.get("pdg", 0))) for item in infos}
        rank = 9
        if pdgs == {11}:
            rank = 0
        elif pdgs == {13}:
            rank = 1
        elif pdgs == {15}:
            rank = 2
        elif pdgs == {6}:
            rank = 3
        elif pdgs & {1, 2, 3, 4, 5}:
            rank = 4
        expected = max(1, channel_vertex_count(manifest, parent, daughters))
        ranked.append(
            (rank, Process(parent, daughters, f"zprime:{source}", False, expected))
        )
    ranked.sort(key=lambda item: (item[0], item[1].parent, item[1].daughters))
    return [item[1] for item in ranked[:6]]


def scalar_lq_processes(manifest: dict[str, Any]) -> list[Process]:
    aliases = alias_info(manifest)
    conjugates = conjugate_names(manifest)
    ranked: list[tuple[int, Process]] = []
    seen: set[tuple[str, tuple[str, str]]] = set()

    for parent, daughters, source in trilinears(manifest):
        pinfo = aliases.get(parent, {})
        if abs(int(pinfo.get("spin", 0))) != 1:
            continue
        if abs(int(pinfo.get("color", 1))) not in {3, 6}:
            continue
        infos = [aliases.get(name, {}) for name in daughters]
        pdgs = [abs(int(item.get("pdg", 0))) for item in infos]
        has_quark = any(1 <= pdg <= 6 for pdg in pdgs)
        has_lepton = any(11 <= pdg <= 16 for pdg in pdgs)
        if not (has_quark and has_lepton):
            continue

        flavour_rank = 0 if 6 in pdgs else 1 if 5 in pdgs else 2
        conjugate_parent = conjugates.get(parent, parent)
        conjugate_daughters = tuple(conjugates.get(name, name) for name in daughters)

        # UFO vertices are written with all fields incoming.  For a charged
        # scalar coupled to two fermions, the physical 1->2 channel may
        # therefore use either the conjugated scalar as parent or the
        # conjugated daughter pair.  Keep both orientations and let the smoke
        # runner stop at the first one accepted by MARTY.
        orientations = (
            (conjugate_parent, daughters, "crossed-parent"),
            (parent, conjugate_daughters, "crossed-daughters"),
            (parent, daughters, "direct"),
        )
        for orientation_rank, (physical_parent, physical_daughters, label) in enumerate(orientations):
            key = (physical_parent, tuple(sorted(physical_daughters)))
            if key in seen:
                continue
            seen.add(key)
            ranked.append(
                (
                    10 * flavour_rank + orientation_rank,
                    Process(
                        physical_parent,
                        physical_daughters,
                        f"scalar-lq:{source}:{label}",
                    ),
                )
            )

    ranked.sort(key=lambda item: (item[0], item[1].parent, item[1].daughters))
    return [item[1] for item in ranked[:24]]


def is_alp_particle(name: str, info: dict[str, Any]) -> bool:
    spin = abs(int(info.get("spin", 0)))
    color = abs(int(info.get("color", 1)))
    pdg = abs(int(info.get("pdg", 0)))
    canonical = str(info.get("canonical", name))
    named = bool(re.search(r"(?i)(^a$|^ax$|^a0$|alp|axion)", name)) or bool(
        re.search(r"(?i)(^a$|^ax$|^a0$|alp|axion)", canonical)
    )
    # The public linear ALP UFO uses a high BSM PDG identifier.  Keep that as
    # a fallback because old legacy exports can rename the field while
    # converting it to MARTY, even though the particle identity is preserved.
    high_pdg_scalar = spin == 1 and color == 1 and pdg >= 9_000_000
    return (spin in {0, 1} and named) or high_pdg_scalar


def is_vector_particle(name: str, info: dict[str, Any]) -> bool:
    if abs(int(info.get("spin", 0))) == 3:
        return True
    canonical = str(info.get("canonical", name))
    return bool(
        re.fullmatch(
            r"(?i)(A|photon|gamma|g|gluon|Z|Z0|W\+|W-|Wplus|Wminus)",
            name,
        )
        or re.fullmatch(
            r"(?i)(A|photon|gamma|g|gluon|Z|Z0|W\+|W-|Wplus|Wminus)",
            canonical,
        )
    )


def alp_processes(manifest: dict[str, Any]) -> list[Process]:
    aliases = alias_info(manifest)
    ranked: list[tuple[int, Process]] = []
    for parent, daughters, source in trilinears(manifest):
        pinfo = aliases.get(parent, {})
        if not is_alp_particle(parent, pinfo):
            continue

        infos = [aliases.get(name, {}) for name in daughters]
        if not all(
            is_vector_particle(name, info)
            for name, info in zip(daughters, infos)
        ):
            continue

        pdgs = sorted(abs(int(item.get("pdg", 0))) for item in infos)
        names = [name.lower() for name in daughters]

        if pdgs == [22, 22] or all(name in {"a", "photon", "gamma"} for name in names):
            rank = 0
        elif pdgs == [21, 21] or all(name in {"g", "gluon"} for name in names):
            rank = 1
        else:
            # The linear ALP UFO is old and some legacy manifests omit a PDG
            # alias for gauge bosons. A colourless or coloured vector pair is
            # still a useful epsilon-tensor smoke channel.
            colors = [abs(int(item.get("color", 1))) for item in infos]
            if colors == [1, 1]:
                rank = 2
            elif all(color > 1 for color in colors):
                rank = 3
            else:
                continue

        expected = max(1, channel_vertex_count(manifest, parent, daughters))
        ranked.append(
            (
                rank,
                Process(
                    parent,
                    daughters,
                    f"alp-epsilon:{source}",
                    True,
                    expected,
                ),
            )
        )
    ranked.sort(key=lambda item: (item[0], item[1].daughters))
    return [item[1] for item in ranked[:8]]


def inert_doublet_processes(manifest: dict[str, Any]) -> list[Process]:
    aliases = alias_info(manifest)
    ranked: list[tuple[int, Process]] = []
    for parent, daughters, source in trilinears(manifest):
        infos = [aliases.get(parent, {})] + [aliases.get(name, {}) for name in daughters]
        if any(abs(int(item.get("spin", 0))) != 1 for item in infos):
            continue
        daughter_pdgs = [abs(int(item.get("pdg", 0))) for item in infos[1:]]
        rank = 0 if parent in {"H", "h", "h1"} else 1
        if len(set(daughters)) == 1:
            rank -= 1
        ranked.append((rank, Process(parent, daughters, f"idm-scalar:{source}")))
    ranked.sort(key=lambda item: (item[0], item[1].parent, item[1].daughters))
    return [item[1] for item in ranked[:6]]


SELECTORS = {
    "standard_model_nlo": standard_model_processes,
    "anomaly_free_zprime": zprime_processes,
    "scalar_leptoquark": scalar_lq_processes,
    "alp_linear_eft": alp_processes,
    "inert_doublet": inert_doublet_processes,
}


def parse_diagrams(text: str) -> int | None:
    matches = re.findall(r"\[UFO amplitude\] diagrams:\s*(\d+)", text)
    return int(matches[-1]) if matches else None


def _timeout_text(value: str | bytes | None) -> str:
    if value is None:
        return ""
    if isinstance(value, bytes):
        return value.decode(errors="replace")
    return value


def run_process(
    executable: Path,
    model: str,
    process: Process,
    *,
    assert_scalar_square: bool,
    timeout: int,
) -> Result:
    command = [
        str(executable),
        "--incoming",
        process.parent,
        "--outgoing",
        process.daughters[0],
        "--outgoing",
        process.daughters[1],
        "--expect-diagrams",
        str(process.expected_diagrams),
    ]
    if process.no_simplify:
        command.append("--no-amplitude-simplify")
    if assert_scalar_square:
        command.append("--assert-scalar-square")

    try:
        completed = subprocess.run(
            command,
            text=True,
            capture_output=True,
            check=False,
            timeout=timeout,
        )
        output = completed.stdout + completed.stderr
        returncode = completed.returncode
        timed_out = False
    except subprocess.TimeoutExpired as error:
        output = _timeout_text(error.stdout) + _timeout_text(error.stderr)
        output += f"\n[public decay matrix] process timed out after {timeout} s\n"
        returncode = 124
        timed_out = True

    return Result(
        model=model,
        parent=process.parent,
        first=process.daughters[0],
        second=process.daughters[1],
        reason=process.reason,
        no_simplify=process.no_simplify,
        expected_diagrams=process.expected_diagrams,
        returncode=returncode,
        diagrams=parse_diagrams(output),
        scalar_requested=assert_scalar_square,
        scalar_pass=(
            "[UFO scalar square] PASS" in output
            if assert_scalar_square
            else True
        ),
        timed_out=timed_out,
        stdout=output,
    )


def write_outputs(results: list[Result], output_json: Path | None, output_csv: Path | None) -> None:
    if output_json:
        output_json.parent.mkdir(parents=True, exist_ok=True)
        output_json.write_text(json.dumps([asdict(item) for item in results], indent=2) + "\n")
    if output_csv:
        output_csv.parent.mkdir(parents=True, exist_ok=True)
        with output_csv.open("w", newline="") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=(
                    "model", "parent", "first", "second", "reason",
                    "no_simplify", "expected_diagrams", "returncode", "diagrams",
                    "scalar_requested", "scalar_pass", "timed_out",
                ),
            )
            writer.writeheader()
            for item in results:
                row = asdict(item)
                row.pop("stdout")
                writer.writerow(row)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--generated-root", type=Path, default=Path("build/ufo-real-models/generated"))
    parser.add_argument("--verifier-root", type=Path, default=Path("build-cmake/tools/ufo_to_marty"))
    parser.add_argument("--models", nargs="*", default=list(DEFAULT_MODELS))
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--output-csv", type=Path)
    parser.add_argument("--allow-missing", action="store_true")
    parser.add_argument(
        "--assert-scalar-square",
        action="store_true",
        help=(
            "Also square each amplitude and require complete scalarization. "
            "The default smoke mode stops after diagram generation."
        ),
    )
    parser.add_argument(
        "--max-processes-per-model",
        type=int,
        default=0,
        help=(
            "Stop after this many passing channels per model; zero runs every "
            "candidate. Failed alternative orientations do not consume the limit."
        ),
    )
    parser.add_argument(
        "--process-timeout",
        type=int,
        default=900,
        help="Timeout in seconds for each verifier subprocess.",
    )
    args = parser.parse_args()

    results: list[Result] = []
    failures: list[str] = []
    for model in args.models:
        manifest_path = args.generated_root / model / f"{model}.manifest.json"
        executable = args.verifier_root / f"ufo_real_{model}_verify"
        if not manifest_path.exists() or not executable.exists():
            message = f"{model}: missing manifest or verifier"
            if args.allow_missing:
                print("[public decay matrix] SKIP " + message)
                continue
            failures.append(message)
            continue
        manifest = json.loads(manifest_path.read_text())
        selector = SELECTORS.get(model)
        processes = selector(manifest) if selector else []
        if not processes:
            failures.append(f"{model}: no benchmark process discovered")
            continue
        target_passes = args.max_processes_per_model
        mode = "scalar-square" if args.assert_scalar_square else "amplitude"
        target_text = (
            f", stop after {target_passes} passing channel(s)"
            if target_passes > 0
            else ""
        )
        print(
            f"[public decay matrix] {model}: {len(processes)} candidate "
            f"process(es), mode={mode}{target_text}",
            flush=True,
        )
        model_results: list[Result] = []
        passed: list[Result] = []
        for process in processes:
            item = run_process(
                executable,
                model,
                process,
                assert_scalar_square=args.assert_scalar_square,
                timeout=args.process_timeout,
            )
            model_results.append(item)
            if (
                item.returncode == 0
                and item.diagrams == item.expected_diagrams
                and item.scalar_pass
            ):
                passed.append(item)
                if target_passes > 0 and len(passed) >= target_passes:
                    break
        results.extend(model_results)
        for item in model_results:
            state = "PASS" if item in passed else "FAIL"
            print(
                f"  {state} {item.parent} -> {item.first} + {item.second} "
                f"diagrams={item.diagrams}/{item.expected_diagrams} "
                f"scalar={item.scalar_pass if item.scalar_requested else 'not-requested'} "
                f"timeout={item.timed_out} ({item.reason})"
            )
        if not passed:
            failures.append(f"{model}: none of {len(model_results)} benchmark processes passed")

    write_outputs(results, args.output_json, args.output_csv)
    if failures:
        print("[public decay matrix] FAIL")
        for failure in failures:
            print("  - " + failure)
        return 1
    print(f"[public decay matrix] PASS: {sum(item.returncode == 0 for item in results)}/{len(results)} commands returned zero")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
