#!/usr/bin/env python3
"""Opt-in integration tests against public UFO archives.

The normal unit suite remains fully offline. This runner downloads trusted,
public model archives, checks their UFO content and exercises ufo-to-marty.
It intentionally distinguishes a conversion failure from a diagnostic failure:
models containing unsupported objects must fail with explicit diagnostics, not
with an unhandled exception or silently missing content.
"""

from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.parse
import urllib.request
import zipfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

HERE = Path(__file__).resolve().parent
PACKAGE_ROOT = HERE.parents[1]
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

from ufo_to_marty.converter import ConversionOptions, convert_ufo  # noqa: E402
from ufo_to_marty.errors import ConversionError  # noqa: E402
from ufo_to_marty.loader import load_ufo  # noqa: E402
from ufo_to_marty.validator import validate_model  # noqa: E402

REQUIRED_UFO_FILES = {"particles.py", "parameters.py", "vertices.py", "object_library.py"}


class CheckFailure(RuntimeError):
    pass


@dataclass(slots=True)
class ModelResult:
    model_id: str
    title: str
    source_page: str
    ufo_directory: str = ""
    status: str = "failed"
    checks: list[dict[str, Any]] | None = None
    counts: dict[str, int] | None = None
    diagnostics: list[dict[str, Any]] | None = None
    generated: dict[str, Any] | None = None
    rule_samples: list[str] | None = None
    error: str | None = None

    def __post_init__(self) -> None:
        self.checks = [] if self.checks is None else self.checks
        self.counts = {} if self.counts is None else self.counts
        self.diagnostics = [] if self.diagnostics is None else self.diagnostics
        self.generated = {} if self.generated is None else self.generated
        self.rule_samples = [] if self.rule_samples is None else self.rule_samples

    def check(self, name: str, passed: bool, detail: str = "") -> None:
        self.checks.append({"name": name, "passed": passed, "detail": detail})
        if not passed:
            raise CheckFailure(f"{name}: {detail}")


def _load_catalog(path: Path) -> list[dict[str, Any]]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != 1:
        raise CheckFailure(f"Unsupported catalog schema in {path}")
    models = data.get("models")
    if not isinstance(models, list) or not models:
        raise CheckFailure("Catalog has no models")
    return models


def _archive_filename(url: str, model_id: str) -> str:
    name = Path(urllib.parse.urlparse(url).path).name
    return name or f"{model_id}.archive"


def _archive_cache_path(cache_dir: Path, url: str, model_id: str) -> Path:
    # Different GitHub repositories commonly expose the same basename
    # (notably ``main.zip``).  Isolating the cache by model prevents one UFO
    # archive from being silently reused for another model.
    return cache_dir / model_id / _archive_filename(url, model_id)


def _download(url: str, destination: Path, timeout: float, refresh: bool) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size > 0 and not refresh:
        return destination
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "MARTY-ufo-to-marty-real-model-tests/1.0"},
    )
    temporary = destination.with_suffix(destination.suffix + ".part")
    temporary.unlink(missing_ok=True)
    with urllib.request.urlopen(request, timeout=timeout) as response, temporary.open("wb") as out:
        shutil.copyfileobj(response, out)
    if temporary.stat().st_size == 0:
        raise CheckFailure(f"Downloaded empty archive from {url}")
    temporary.replace(destination)
    return destination


def _safe_target(root: Path, member_name: str) -> Path:
    candidate = (root / member_name).resolve()
    root_resolved = root.resolve()
    try:
        candidate.relative_to(root_resolved)
    except ValueError as exc:
        raise CheckFailure(f"Unsafe archive member: {member_name}") from exc
    return candidate


def _extract_archive(archive: Path, kind: str, destination: Path) -> None:
    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    if kind == "zip":
        with zipfile.ZipFile(archive) as handle:
            for member in handle.infolist():
                _safe_target(destination, member.filename)
            handle.extractall(destination)
        return
    if kind in {"tar.gz", "tgz"}:
        with tarfile.open(archive, "r:gz") as handle:
            for member in handle.getmembers():
                _safe_target(destination, member.name)
                if member.issym() or member.islnk():
                    raise CheckFailure(f"Archive links are not accepted: {member.name}")
            handle.extractall(destination)
        return
    raise CheckFailure(f"Unsupported archive kind: {kind}")


def _is_ufo_directory(path: Path) -> bool:
    if not path.is_dir():
        return False
    names = {item.name for item in path.iterdir() if item.is_file()}
    return REQUIRED_UFO_FILES.issubset(names)


def _candidate_directories(root: Path, patterns: Iterable[str]) -> list[Path]:
    candidates: list[Path] = []
    for path in [root, *root.rglob("*")]:
        if not _is_ufo_directory(path):
            continue
        relative = path.relative_to(root).as_posix()
        if any(fnmatch.fnmatch(relative, pattern) for pattern in patterns):
            candidates.append(path)
    if not candidates:
        candidates = [path for path in [root, *root.rglob("*")] if _is_ufo_directory(path)]
    return sorted(set(candidates), key=lambda item: (len(item.parts), str(item)))


def _particle_by_pdg(model) -> dict[int, Any]:
    return {particle.pdg_code: particle for particle in model.particles}


def _matching_vertex_names(model, names: list[str]) -> list[str]:
    expected = Counter(names)
    return [
        vertex.name
        for vertex in model.vertices
        if not (expected - Counter(vertex.particles))
    ]


def _has_vertex_subset(model, names: list[str]) -> bool:
    return bool(_matching_vertex_names(model, names))


def _format_ufo_rule(model, vertex) -> str:
    by_lorentz = {item.name: item for item in model.lorentz}
    by_coupling = {item.name: item for item in model.couplings}
    lines = [f"[{vertex.name}] {' '.join(vertex.particles)}"]
    for index, color in enumerate(vertex.color):
        lines.append(f"    color[{index}] = {color}")
    for index, name in enumerate(vertex.lorentz):
        item = by_lorentz.get(name)
        if item is None:
            lines.append(f"    lorentz[{index}] {name} = <missing>")
        else:
            lines.append(
                f"    lorentz[{index}] {name} spins={item.spins} = {item.structure}"
            )
    for mapping in vertex.couplings:
        coupling = by_coupling.get(mapping.coupling)
        if coupling is None:
            value = "<missing>"
            order = {}
        else:
            value = coupling.value
            order = coupling.order
        lines.append(
            "    component"
            f"(color={mapping.color_index}, lorentz={mapping.lorentz_index}) "
            f"{mapping.coupling} = {value}; order={order}"
        )
    return "\n".join(lines)


def _sample_ufo_rules(model, max_rules: int, focus_particles: list[str]) -> list[str]:
    if max_rules <= 0:
        return []
    focus = set(focus_particles)
    selected = [
        vertex
        for vertex in model.vertices
        if not focus or focus.intersection(vertex.particles)
    ]
    return [_format_ufo_rule(model, vertex) for vertex in selected[:max_rules]]


def _check_expectations(result: ModelResult, model, expect: dict[str, Any]) -> None:
    counts = {
        "particles": len(model.particles),
        "parameters": len(model.parameters),
        "couplings": len(model.couplings),
        "lorentz": len(model.lorentz),
        "vertices": len(model.vertices),
    }
    result.counts = counts
    for key, count_name in (
        ("min_particles", "particles"),
        ("min_parameters", "parameters"),
        ("min_couplings", "couplings"),
        ("min_lorentz", "lorentz"),
        ("min_vertices", "vertices"),
    ):
        if key in expect:
            minimum = int(expect[key])
            actual = counts[count_name]
            result.check(key, actual >= minimum, f"expected >= {minimum}, found {actual}")

    particle_names = {particle.name for particle in model.particles}
    missing_names = sorted(set(expect.get("particle_names", [])) - particle_names)
    result.check("particle_names", not missing_names, f"missing: {missing_names}")

    by_pdg = _particle_by_pdg(model)
    missing_pdgs = sorted(set(expect.get("pdg_codes", [])) - set(by_pdg))
    result.check("pdg_codes", not missing_pdgs, f"missing: {missing_pdgs}")

    bad_self_conjugate = [
        pdg
        for pdg in expect.get("self_conjugate_pdgs", [])
        if pdg not in by_pdg or not by_pdg[pdg].selfconjugate
    ]
    result.check(
        "self_conjugate_pdgs",
        not bad_self_conjugate,
        f"not self-conjugate or absent: {bad_self_conjugate}",
    )

    for pattern in expect.get("particle_name_regexes", []):
        regex = re.compile(pattern)
        matches = sorted(name for name in particle_names if regex.search(name))
        result.check(f"particle_regex:{pattern}", bool(matches), f"matches: {matches}")

    for subset in expect.get("vertex_subsets", []):
        matches = _matching_vertex_names(model, subset)
        detail = (
            f"matches: {matches[:8]}"
            if matches
            else "no matching vertex"
        )
        result.check(
            "vertex_subset:" + ",".join(subset),
            bool(matches),
            detail,
        )

    for group in expect.get("particle_partner_groups", []):
        anchor = group["anchor"]
        partners = set(group["any_of"])
        matches = [
            vertex.name
            for vertex in model.vertices
            if anchor in vertex.particles and partners.intersection(vertex.particles)
        ]
        detail = (
            f"matches: {matches[:8]}"
            if matches
            else f"no vertex joins {anchor} to any of {sorted(partners)}"
        )
        result.check(
            f"particle_partner_group:{anchor}",
            bool(matches),
            detail,
        )

    optional = model.metadata.get("optional_collections", {})
    optional_keys = expect.get("optional_collections_at_least_one_of", [])
    if optional_keys:
        observed = {key: int(optional.get(key, 0) or 0) for key in optional_keys}
        result.check(
            "optional_collections",
            any(value > 0 for value in observed.values()),
            f"observed: {observed}",
        )


def _diagnostic_dicts(items) -> list[dict[str, Any]]:
    return [item.to_dict() for item in items]


def _check_strict_policy(result: ModelResult, model, entry: dict[str, Any]) -> bool:
    diagnostics = validate_model(model, strict=True)
    result.diagnostics = _diagnostic_dicts(diagnostics.items)
    codes = {item.code for item in diagnostics.items if item.severity.value == "error"}
    policy = entry.get("strict_policy", "probe")
    if policy == "must_pass":
        result.check("strict_validation", not diagnostics.has_errors, f"error codes: {sorted(codes)}")
    elif policy == "must_fail_with":
        expected = set(entry.get("strict_error_codes", []))
        result.check(
            "strict_validation_fails",
            diagnostics.has_errors,
            f"error codes: {sorted(codes)}" if diagnostics.has_errors else "strict validation unexpectedly passed",
        )
        result.check(
            "strict_error_codes",
            expected.issubset(codes),
            f"expected {sorted(expected)}, observed {sorted(codes)}",
        )
    elif policy == "probe":
        result.check("strict_validation_completed", True, f"error codes: {sorted(codes)}")
    else:
        raise CheckFailure(f"Unknown strict policy: {policy}")
    return not diagnostics.has_errors


def _verify_manifest(result: ModelResult, model, manifest_path: Path) -> dict[str, Any]:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    counts = manifest.get("counts", {})
    generated = int(counts.get("generated_vertices", -1))
    skipped = int(counts.get("skipped_vertices", -1))
    source_vertices = int(counts.get("ufo_vertices", len(model.vertices)))
    result.check(
        "manifest_vertex_partition",
        generated >= 0 and skipped >= 0 and generated + skipped == source_vertices,
        f"generated={generated}, skipped={skipped}, source={source_vertices}",
    )
    result.check(
        "generated_files_nonempty",
        all(path.exists() and path.stat().st_size > 0 for path in [manifest_path]),
        str(manifest_path),
    )
    return manifest


def _run_conversion(
    result: ModelResult,
    model,
    ufo_dir: Path,
    entry: dict[str, Any],
    output_root: Path,
    strict_passed: bool,
) -> None:
    policy = entry.get("conversion_policy", "probe")
    permissive = policy == "permissive"
    should_attempt = (
        policy == "must_pass"
        or permissive
        or (policy == "probe" and strict_passed)
    )
    if policy == "diagnostic_only" or not should_attempt:
        result.generated = {
            "attempted": False,
            "reason": policy if policy == "diagnostic_only" else "strict validation failed",
        }
        return
    output_dir = output_root / entry["id"]
    if output_dir.exists():
        shutil.rmtree(output_dir)
    try:
        converted = convert_ufo(
            ufo_dir,
            output_dir,
            ConversionOptions(
                model_name=entry["id"],
                strict=not permissive,
                import_timeout=float(entry.get("import_timeout", 180.0)),
            ),
        )
    except ConversionError as exc:
        if policy in {"must_pass", "permissive"}:
            mode = "strict" if policy == "must_pass" else "permissive"
            raise CheckFailure(f"{mode} conversion failed: {exc}") from exc
        result.generated = {"attempted": True, "converted": False, "error": str(exc)}
        return

    backend = converted.backend
    for name, path in (
        ("header", backend.header_path),
        ("source", backend.source_path),
        ("manifest", backend.manifest_path),
        ("verifier", backend.verifier_path),
    ):
        result.check(f"generated_{name}", path.exists() and path.stat().st_size > 0, str(path))
    manifest = _verify_manifest(result, model, backend.manifest_path)
    result.generated = {
        "attempted": True,
        "converted": True,
        "header": str(backend.header_path),
        "source": str(backend.source_path),
        "manifest": str(backend.manifest_path),
        "verifier": str(backend.verifier_path),
        "generated_vertices": backend.generated_vertices,
        "skipped_vertices": backend.skipped_vertices,
        "manifest_counts": manifest.get("counts", {}),
    }


def _syntax_check(result: ModelResult, compiler: str | None, include_dirs: list[Path]) -> None:
    if not compiler or not result.generated.get("converted"):
        return
    source = Path(result.generated["source"])
    verifier = Path(result.generated["verifier"])
    command = [compiler, "-std=c++20", "-fsyntax-only", str(source), str(verifier)]
    for include in include_dirs:
        command.extend(["-I", str(include)])
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    result.check(
        "cxx_syntax",
        completed.returncode == 0,
        (completed.stdout + completed.stderr).strip()[-4000:],
    )
    result.generated["syntax_command"] = command


def _run_entry(
    entry: dict[str, Any],
    cache_dir: Path,
    work_dir: Path,
    output_dir: Path,
    timeout: float,
    refresh: bool,
    compiler: str | None,
    include_dirs: list[Path],
    dump_rules: int,
    focus_particles: list[str],
) -> ModelResult:
    result = ModelResult(entry["id"], entry["title"], entry["source_page"])
    try:
        archive = _download(
            entry["archive_url"],
            _archive_cache_path(cache_dir, entry["archive_url"], entry["id"]),
            timeout,
            refresh,
        )
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        extracted = work_dir / entry["id"]
        _extract_archive(archive, entry["archive_kind"], extracted)
        candidates = _candidate_directories(extracted, entry.get("ufo_globs", ["**/*"]))
        result.check("ufo_directory_found", bool(candidates), str(extracted))
        ufo_dir = candidates[0]
        result.ufo_directory = str(ufo_dir)
        model = load_ufo(ufo_dir, timeout=timeout)
        patch = model.metadata.get("legacy_python_patch", {})
        import_detail = model.metadata.get("import_mode", "")
        if patch.get("applied"):
            import_detail += "; Python 2 compatibility patch: " + ", ".join(
                patch.get("files", [])
            )
        result.check("loader_completed", True, import_detail)
        result.rule_samples = _sample_ufo_rules(model, dump_rules, focus_particles)
        _check_expectations(result, model, entry.get("expect", {}))
        strict_passed = _check_strict_policy(result, model, entry)
        _run_conversion(result, model, ufo_dir, entry, output_dir, strict_passed)
        _syntax_check(result, compiler, include_dirs)
        result.generated["archive_sha256"] = digest
        result.status = "passed"
    except Exception as exc:  # noqa: BLE001 - integration report must retain context
        result.error = str(exc)
        result.status = "failed"
    return result


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, default=HERE / "catalog.json")
    parser.add_argument("--model", action="append", default=[], help="model id; repeatable")
    parser.add_argument("--all", action="store_true", help="run every catalog entry")
    parser.add_argument("--cache-dir", type=Path, default=Path.home() / ".cache/marty-ufo-tests")
    parser.add_argument("--work-dir", type=Path, default=Path("build/ufo-real-models/sources"))
    parser.add_argument("--output-dir", type=Path, default=Path("build/ufo-real-models/generated"))
    parser.add_argument("--report", type=Path, default=Path("build/ufo-real-models/report.json"))
    parser.add_argument("--timeout", type=float, default=180.0)
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--compiler", help="optional C++ compiler for -fsyntax-only")
    parser.add_argument("--include", action="append", type=Path, default=[], help="C++ include directory")
    parser.add_argument(
        "--dump-rules",
        type=int,
        default=0,
        metavar="N",
        help="print up to N representative input UFO rules per model",
    )
    parser.add_argument(
        "--focus",
        action="append",
        default=[],
        metavar="PARTICLE",
        help="when dumping rules, keep vertices containing this particle; repeatable",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    entries = _load_catalog(args.catalog)
    selected_ids = set(args.model)
    if not args.all and not selected_ids:
        selected_ids = {"scalar_toy", "dark_photon", "heavy_n_majorana", "anomaly_free_zprime"}
    selected = [entry for entry in entries if args.all or entry["id"] in selected_ids]
    unknown = selected_ids - {entry["id"] for entry in entries}
    if unknown:
        print(f"Unknown model ids: {', '.join(sorted(unknown))}", file=sys.stderr)
        return 2

    args.cache_dir = args.cache_dir.expanduser().resolve()
    args.work_dir = args.work_dir.resolve()
    args.output_dir = args.output_dir.resolve()
    args.report = args.report.resolve()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    results: list[ModelResult] = []
    for entry in selected:
        print(f"\n=== {entry['id']}: {entry['title']} ===", flush=True)
        result = _run_entry(
            entry,
            args.cache_dir,
            args.work_dir,
            args.output_dir,
            args.timeout,
            args.refresh,
            args.compiler,
            [path.resolve() for path in args.include],
            args.dump_rules,
            args.focus,
        )
        results.append(result)
        print(f"[{result.status.upper()}] {result.model_id}")
        if result.counts:
            print("  counts:", ", ".join(f"{key}={value}" for key, value in result.counts.items()))
        if result.error:
            print(f"  error: {result.error}")
        if result.rule_samples:
            print("  representative UFO rules:")
            for sample in result.rule_samples:
                print("  " + sample.replace("\n", "\n  "))
        for check in result.checks:
            marker = "ok" if check["passed"] else "FAIL"
            detail = f" — {check['detail']}" if check["detail"] else ""
            print(f"  [{marker}] {check['name']}{detail}")

    payload = {
        "catalog": str(args.catalog.resolve()),
        "results": [
            {
                "model_id": item.model_id,
                "title": item.title,
                "source_page": item.source_page,
                "ufo_directory": item.ufo_directory,
                "status": item.status,
                "checks": item.checks,
                "counts": item.counts,
                "diagnostics": item.diagnostics,
                "generated": item.generated,
                "rule_samples": item.rule_samples,
                "error": item.error,
            }
            for item in results
        ],
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"\nReport: {args.report}")
    return 1 if any(item.status != "passed" for item in results) else 0


if __name__ == "__main__":
    raise SystemExit(main())
