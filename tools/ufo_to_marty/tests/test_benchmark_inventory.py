from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parent / "external" / "write_quantitative_benchmark_inventory.py"
SPEC = importlib.util.spec_from_file_location("benchmark_inventory", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class BenchmarkInventoryTests(unittest.TestCase):
    def test_manifest_summary_keeps_parameters_decays_and_candidates(self) -> None:
        manifest = {
            "class_name": "Toy",
            "namespace": "mty::ufo",
            "source": "/tmp/toy",
            "counts": {
                "canonical_marty_particles": 3,
                "parameters": 2,
                "generated_vertices": 1,
                "ufo_decays": 1,
            },
            "parameters": [
                {"name": "M", "nature": "external", "type": "real", "value": 10.0},
                {"name": "g", "nature": "external", "type": "real", "value": 0.1},
            ],
            "particles": [
                {"canonical": "X", "pdg": 32, "spin": 3, "color": 1,
                 "aliases": [{"name": "X", "conjugated": False}]},
                {"canonical": "e-", "pdg": 11, "spin": 2, "color": 1,
                 "aliases": [{"name": "e-", "conjugated": False},
                             {"name": "e+", "conjugated": True}]},
            ],
            "vertices": [
                {"name": "V_1", "particles": ["e+", "e-", "X"],
                 "lorentz": ["FFV"], "couplings": ["GC_1"]}
            ],
            "decays": [
                {"name": "Decay_X", "particle": "X",
                 "partial_widths": [{"daughters": ["e-", "e+"], "value": "g**2*M/(12*pi)"}]}
            ],
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "toy" / "toy.manifest.json"
            path.parent.mkdir()
            path.write_text(json.dumps(manifest))
            summary = MODULE.summarize_model(path)
        self.assertEqual(summary["external_parameters"][0]["name"], "M")
        self.assertEqual(summary["ufo_decay_table"][0]["particle"], "X")
        candidates = summary["trilinear_candidates"]
        vector = next(item for item in candidates if item["parent"] == "X")
        self.assertIn("vector-to-fermions", vector["tags"])
        self.assertIn("leptonic", vector["tags"])


if __name__ == "__main__":
    unittest.main()
