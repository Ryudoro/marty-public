from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from .errors import UFOImportError
from .legacy_python import prepared_ufo_tree
from .ir import (
    CouplingIR,
    DecayChannelIR,
    DecayIR,
    LorentzIR,
    ModelIR,
    ParameterIR,
    ParticleIR,
    VertexCouplingIR,
    VertexIR,
)

_REQUIRED = ("object_library.py", "particles.py", "parameters.py", "vertices.py")


def load_ufo(path: str | Path, *, timeout: float = 60.0) -> ModelIR:
    ufo_path = Path(path).expanduser().resolve()
    if not ufo_path.is_dir():
        raise UFOImportError(f"UFO path is not a directory: {ufo_path}")
    missing = [name for name in _REQUIRED if not (ufo_path / name).exists()]
    if missing:
        raise UFOImportError(
            f"Directory {ufo_path} is not a complete UFO model; missing: "
            + ", ".join(missing)
        )

    command = [
        sys.executable,
        "-I",
        "-m",
        "ufo_to_marty._snapshot_worker",
        str(ufo_path),
    ]
    package_root = str(Path(__file__).resolve().parents[1])
    bootstrap = (
        "import runpy,sys;"
        f"sys.path.insert(0,{package_root!r});"
        "sys.argv=['ufo_to_marty._snapshot_worker']+sys.argv[1:];"
        "runpy.run_module('ufo_to_marty._snapshot_worker',run_name='__main__')"
    )
    command = [sys.executable, "-I", "-c", bootstrap, str(ufo_path)]
    try:
        with prepared_ufo_tree(ufo_path) as (prepared_path, patch_report):
            command[-1] = str(prepared_path)
            completed = subprocess.run(
                command,
                check=False,
                capture_output=True,
                text=True,
                timeout=timeout,
                env={"PATH": str(Path(sys.executable).parent)},
            )
    except subprocess.TimeoutExpired as exc:
        raise UFOImportError(
            f"UFO import exceeded the {timeout:g} s timeout: {ufo_path}"
        ) from exc

    payload_text = completed.stdout.strip().splitlines()
    if not payload_text:
        raise UFOImportError(
            f"UFO importer produced no output. stderr: {completed.stderr.strip()}"
        )
    try:
        payload = json.loads(payload_text[-1])
    except json.JSONDecodeError as exc:
        raise UFOImportError(
            "UFO importer returned invalid JSON. "
            f"stdout={completed.stdout!r}, stderr={completed.stderr!r}"
        ) from exc
    if completed.returncode != 0 or "error" in payload:
        patch_detail = ""
        if patch_report.applied:
            patch_detail = (
                "\nLegacy Python compatibility patch applied to: "
                + ", ".join(patch_report.files)
            )
        raise UFOImportError(
            f"Failed to import UFO model {ufo_path}: {payload.get('error', 'unknown error')}\n"
            f"{payload.get('traceback', completed.stderr)}{patch_detail}"
        )

    payload["source"] = str(ufo_path)
    payload.setdefault("metadata", {})["legacy_python_patch"] = patch_report.to_dict()

    return ModelIR(
        source=payload["source"],
        particles=[ParticleIR(**item) for item in payload["particles"]],
        parameters=[ParameterIR(**item) for item in payload["parameters"]],
        couplings=[CouplingIR(**item) for item in payload["couplings"]],
        lorentz=[LorentzIR(**item) for item in payload["lorentz"]],
        vertices=[
            VertexIR(
                name=item["name"],
                particles=item["particles"],
                color=item["color"],
                lorentz=item["lorentz"],
                couplings=[VertexCouplingIR(**entry) for entry in item["couplings"]],
            )
            for item in payload["vertices"]
        ],
        decays=[
            DecayIR(
                name=item["name"],
                particle=item["particle"],
                partial_widths=[
                    DecayChannelIR(**channel)
                    for channel in item.get("partial_widths", [])
                ],
            )
            for item in payload.get("decays", [])
        ],
        metadata=payload.get("metadata", {}),
    )
