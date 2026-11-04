#!/usr/bin/env python3
"""Summarize public generated UFO models for quantitative 1->2 benchmarks."""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

DEFAULT_MODELS = (
    "standard_model_nlo",
    "anomaly_free_zprime",
    "scalar_leptoquark",
    "alp_linear_eft",
    "inert_doublet",
)


def aliases_by_name(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for particle in manifest.get("particles", []):
        for alias in particle.get("aliases", []):
            result[alias["name"]] = {
                "canonical": particle["canonical"],
                "pdg": particle["pdg"],
                "spin": particle["spin"],
                "color": particle["color"],
                "conjugated": bool(alias.get("conjugated", False)),
            }
    return result


def trilinear_candidates(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    aliases = aliases_by_name(manifest)
    candidates: list[dict[str, Any]] = []
    seen: set[tuple[str, tuple[str, str]]] = set()
    for vertex in manifest.get("vertices", []):
        particles = list(vertex.get("particles", []))
        if len(particles) != 3:
            continue
        for parent_pos, parent in enumerate(particles):
            daughters = [name for i, name in enumerate(particles) if i != parent_pos]
            key = (parent, tuple(sorted(daughters)))
            if key in seen:
                continue
            seen.add(key)
            candidates.append(
                {
                    "parent": parent,
                    "daughters": daughters,
                    "parent_info": aliases.get(parent, {}),
                    "daughter_info": [aliases.get(name, {}) for name in daughters],
                    "source_vertex": vertex.get("name", ""),
                    "lorentz": vertex.get("lorentz", []),
                    "couplings": vertex.get("couplings", []),
                }
            )
    return candidates


def classify(candidate: dict[str, Any]) -> list[str]:
    tags: list[str] = []
    parent = candidate.get("parent_info", {})
    daughters = candidate.get("daughter_info", [])
    pspin = abs(int(parent.get("spin", 0)))
    dspins = sorted(abs(int(item.get("spin", 0))) for item in daughters)
    dcolors = [abs(int(item.get("color", 1))) for item in daughters]
    if pspin == 3 and dspins == [2, 2]:
        tags.append("vector-to-fermions")
    if pspin == 1 and dspins == [2, 2]:
        tags.append("scalar-to-fermions")
    if pspin == 1 and dspins == [1, 1]:
        tags.append("scalar-to-scalars")
    if pspin == 1 and dspins == [3, 3]:
        tags.append("scalar-to-vectors")
    if 3 in dcolors or 6 in dcolors or 8 in dcolors:
        tags.append("colored-final-state")
    if any(abs(int(item.get("pdg", 0))) in {11, 12, 13, 14, 15, 16} for item in daughters):
        tags.append("leptonic")
    return tags


def summarize_model(manifest_path: Path) -> dict[str, Any]:
    manifest = json.loads(manifest_path.read_text())
    parameters = manifest.get("parameters", [])
    decays = manifest.get("decays", [])
    candidates = trilinear_candidates(manifest)
    for candidate in candidates:
        candidate["tags"] = classify(candidate)
    return {
        "id": manifest_path.parent.name,
        "manifest": str(manifest_path),
        "source": manifest.get("source"),
        "namespace": manifest.get("namespace"),
        "class_name": manifest.get("class_name"),
        "counts": manifest.get("counts", {}),
        "external_parameters": [
            item for item in parameters if item.get("nature") == "external"
        ],
        "internal_parameters": [
            item for item in parameters if item.get("nature") != "external"
        ],
        "ufo_decay_table": decays,
        "trilinear_candidates": candidates,
        "candidate_tag_counts": dict(
            Counter(tag for item in candidates for tag in item.get("tags", []))
        ),
    }


def print_summary(models: list[dict[str, Any]]) -> None:
    for model in models:
        print("\n" + "=" * 78)
        print(f"{model['id']}: {model.get('class_name')} ({model.get('namespace')})")
        print("=" * 78)
        counts = model.get("counts", {})
        print(
            "particles={canonical_marty_particles} parameters={parameters} "
            "vertices={generated_vertices} UFO-decays={ufo_decays}".format(
                canonical_marty_particles=counts.get("canonical_marty_particles", "?"),
                parameters=counts.get("parameters", "?"),
                generated_vertices=counts.get("generated_vertices", "?"),
                ufo_decays=counts.get("ufo_decays", 0),
            )
        )
        print("external parameters:")
        for item in model.get("external_parameters", []):
            print(
                f"  {item['name']}: value={item.get('value')!r} "
                f"LH={item.get('lhablock')}:{item.get('lhacode')}"
            )
        decays = model.get("ufo_decay_table", [])
        if decays:
            print("UFO decays.py channels:")
            for decay in decays:
                for channel in decay.get("partial_widths", []):
                    daughters = " + ".join(channel.get("daughters", []))
                    print(f"  {decay['particle']} -> {daughters}: {channel['value']}")
        else:
            print("UFO decays.py channels: none")
        print("recommended trilinear candidates:")
        recommended = [
            item
            for item in model.get("trilinear_candidates", [])
            if item.get("tags")
        ]
        for item in recommended[:80]:
            print(
                f"  {item['parent']} -> {' + '.join(item['daughters'])} "
                f"[{', '.join(item['tags'])}] ({item['source_vertex']})"
            )
        if len(recommended) > 80:
            print(f"  ... {len(recommended) - 80} additional candidates in JSON")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--generated-root",
        type=Path,
        default=Path("build/ufo-real-models/generated"),
    )
    parser.add_argument("--models", nargs="*", default=list(DEFAULT_MODELS))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--allow-missing", action="store_true")
    args = parser.parse_args()

    models: list[dict[str, Any]] = []
    missing: list[str] = []
    for model_id in args.models:
        path = args.generated_root / model_id / f"{model_id}.manifest.json"
        if not path.exists():
            missing.append(model_id)
            continue
        models.append(summarize_model(path))

    if missing and not args.allow_missing:
        raise SystemExit(
            "missing generated manifests: " + ", ".join(missing)
            + "; run external/run_real_ufo_tests.py first"
        )

    payload = {
        "schema_version": 1,
        "generated_root": str(args.generated_root),
        "missing_models": missing,
        "models": models,
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        print(f"Wrote benchmark inventory to {args.output}")
    print_summary(models)
    if missing:
        print("\nMissing models: " + ", ".join(missing))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
