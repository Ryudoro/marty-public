from __future__ import annotations

import importlib
import importlib.util
import json
import os
import sys
import traceback
from pathlib import Path
from typing import Any


def _name(value: Any) -> str:
    return str(getattr(value, "name", value))


def _serializable(value: Any) -> Any:
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    if isinstance(value, complex):
        return {"__complex__": [value.real, value.imag]}
    if isinstance(value, (list, tuple)):
        return [_serializable(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _serializable(item) for key, item in value.items()}
    return str(value)


def _object_library_score(module: Any) -> int:
    return sum(
        len(getattr(module, name, []))
        for name in (
            "all_particles",
            "all_parameters",
            "all_couplings",
            "all_lorentz",
            "all_vertices",
        )
    )


def _load_package(path: Path):
    init_file = path / "__init__.py"
    if not init_file.exists():
        raise ImportError("No __init__.py")
    package_name = "_ufo_model_snapshot"
    spec = importlib.util.spec_from_file_location(
        package_name,
        init_file,
        submodule_search_locations=[str(path)],
    )
    if spec is None or spec.loader is None:
        raise ImportError("Cannot create UFO package spec")
    module = importlib.util.module_from_spec(spec)
    sys.modules[package_name] = module
    sys.path.insert(0, str(path))  # compatibility with legacy absolute imports
    spec.loader.exec_module(module)
    # Some UFO __init__.py files omit optional collections even when the files
    # are present. Import decays explicitly so the object_library all_decays
    # list is populated for quantitative reference benchmarks.
    try:
        importlib.import_module(f"{package_name}.decays")
    except ModuleNotFoundError as exc:
        if exc.name not in {f"{package_name}.decays", "decays"}:
            raise

    candidates = []
    package_object_library = getattr(module, "object_library", None)
    if package_object_library is not None:
        candidates.append(package_object_library)
    for name in (f"{package_name}.object_library", "object_library"):
        loaded = sys.modules.get(name)
        if loaded is not None and loaded not in candidates:
            candidates.append(loaded)
    for name in (f"{package_name}.object_library", "object_library"):
        try:
            loaded = importlib.import_module(name)
        except ImportError:
            continue
        if loaded not in candidates:
            candidates.append(loaded)
    if not candidates:
        raise ImportError("The UFO package did not expose object_library")

    # Absolute imports in older UFOs can load object_library twice under two
    # module names. Select the instance that actually owns the populated lists.
    object_library = max(candidates, key=_object_library_score)
    return module, object_library


def _load_legacy(path: Path):
    sys.path.insert(0, str(path))
    object_library = importlib.import_module("object_library")
    for module_name in (
        "function_library",
        "parameters",
        "particles",
        "couplings",
        "lorentz",
        "vertices",
        "decays",
    ):
        try:
            importlib.import_module(module_name)
        except ModuleNotFoundError as exc:
            if exc.name == module_name:
                continue
            raise
    return None, object_library


def snapshot(path: Path) -> dict[str, Any]:
    os.chdir(path)
    try:
        package, obj = _load_package(path)
        import_mode = "package"
    except Exception as package_error:
        # Remove partially imported modules before trying the legacy layout.
        for module_name in list(sys.modules):
            if module_name == "_ufo_model_snapshot" or module_name.startswith(
                "_ufo_model_snapshot."
            ):
                del sys.modules[module_name]
        package, obj = _load_legacy(path)
        import_mode = f"legacy (package import failed: {package_error})"

    particles = []
    for particle in getattr(obj, "all_particles", []):
        particles.append(
            {
                "name": particle.name,
                "antiname": particle.antiname,
                "pdg_code": int(particle.pdg_code),
                "spin": int(particle.spin),
                "color": int(particle.color),
                "mass": _name(particle.mass),
                "width": _name(particle.width),
                "texname": str(getattr(particle, "texname", particle.name)),
                "antitexname": str(
                    getattr(particle, "antitexname", particle.antiname)
                ),
                "charge": float(getattr(particle, "charge", 0.0)),
                "selfconjugate": bool(
                    getattr(particle, "selfconjugate", False)
                    or particle.name == particle.antiname
                ),
                "ghost_number": int(getattr(particle, "GhostNumber", 0)),
                "lepton_number": int(getattr(particle, "LeptonNumber", 0)),
                "goldstone": bool(getattr(particle, "goldstoneboson", False)),
                "line": getattr(particle, "line", None),
            }
        )

    parameters = []
    for parameter in getattr(obj, "all_parameters", []):
        parameters.append(
            {
                "name": parameter.name,
                "nature": str(parameter.nature),
                "type": str(parameter.type),
                "value": _serializable(parameter.value),
                "texname": str(getattr(parameter, "texname", parameter.name)),
                "lhablock": getattr(parameter, "lhablock", None),
                "lhacode": _serializable(getattr(parameter, "lhacode", None)),
            }
        )

    couplings = []
    for coupling in getattr(obj, "all_couplings", []):
        couplings.append(
            {
                "name": coupling.name,
                "value": str(coupling.value),
                "order": {
                    str(key): int(value)
                    for key, value in getattr(coupling, "order", {}).items()
                },
            }
        )

    lorentz = []
    for item in getattr(obj, "all_lorentz", []):
        lorentz.append(
            {
                "name": item.name,
                "spins": [int(spin) for spin in item.spins],
                "structure": str(item.structure),
            }
        )

    vertices = []
    for vertex in getattr(obj, "all_vertices", []):
        mapping = []
        for key, coupling in vertex.couplings.items():
            color_index, lorentz_index = key
            mapping.append(
                {
                    "color_index": int(color_index),
                    "lorentz_index": int(lorentz_index),
                    "coupling": _name(coupling),
                }
            )
        vertices.append(
            {
                "name": vertex.name,
                "particles": [_name(item) for item in vertex.particles],
                "color": [str(item) for item in vertex.color],
                "lorentz": [_name(item) for item in vertex.lorentz],
                "couplings": mapping,
            }
        )

    decays = []
    for decay in getattr(obj, "all_decays", []):
        channels = []
        for daughters, value in getattr(decay, "partial_widths", {}).items():
            channels.append(
                {
                    "daughters": [_name(item) for item in daughters],
                    "value": str(value),
                }
            )
        channels.sort(key=lambda item: tuple(item["daughters"]))
        decays.append(
            {
                "name": str(getattr(decay, "name", _name(decay))),
                "particle": _name(decay.particle),
                "partial_widths": channels,
            }
        )

    return {
        "source": str(path),
        "particles": particles,
        "parameters": parameters,
        "couplings": couplings,
        "lorentz": lorentz,
        "vertices": vertices,
        "decays": decays,
        "metadata": {
            "import_mode": import_mode,
            "optional_collections": {
                "ct_vertices": len(getattr(obj, "all_CTvertices", [])),
                "ct_parameters": len(getattr(obj, "all_CTparameters", [])),
                "form_factors": len(getattr(obj, "all_form_factors", [])),
                "decays": len(getattr(obj, "all_decays", [])),
                "coupling_orders": len(getattr(obj, "all_orders", [])),
                "functions": len(getattr(obj, "all_functions", [])),
            },
        },
    }


def main() -> int:
    try:
        path = Path(sys.argv[1]).resolve()
        print(json.dumps(snapshot(path), sort_keys=True))
        return 0
    except Exception as exc:  # noqa: BLE001 - child process error transport
        print(
            json.dumps(
                {
                    "error": str(exc),
                    "traceback": traceback.format_exc(),
                }
            )
        )
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
