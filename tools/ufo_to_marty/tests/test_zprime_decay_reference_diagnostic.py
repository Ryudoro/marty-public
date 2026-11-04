from __future__ import annotations

import importlib.util
import math
import sys
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).parent
    / "external"
    / "diagnose_zprime_decay_reference.py"
)
SPEC = importlib.util.spec_from_file_location("diagnose_zprime_reference", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
sys.path.insert(0, str(SCRIPT.parent))
SPEC.loader.exec_module(MODULE)


class ZPrimeDecayReferenceDiagnosticTests(unittest.TestCase):
    def test_massless_vector_width(self) -> None:
        mass = 100.0
        coupling = 0.2
        width = MODULE.analytic_vector_width(
            mass,
            0.0,
            complex(coupling),
            complex(coupling),
        )
        self.assertAlmostEqual(
            width,
            mass * coupling**2 / (12.0 * math.pi),
            places=14,
        )

    def test_width_ratio_maps_to_amplitude_ratio(self) -> None:
        self.assertAlmostEqual(
            MODULE.amplitude_ratio(4.0, 1.0),
            2.0,
            places=14,
        )

    def test_manifest_components_reconstruct_chiral_couplings(self) -> None:
        vertices = [
            {
                "name": "V_LR",
                "lorentz": [
                    {"name": "FFV_L", "structure": "Gamma(3,2,-1)*ProjM(-1,1)"},
                    {"name": "FFV_R", "structure": "Gamma(3,2,-1)*ProjP(-1,1)"},
                ],
                "couplings": [
                    {"lorentz_index": 0, "name": "GC_L", "value": "gL"},
                    {"lorentz_index": 1, "name": "GC_R", "value": "gR"},
                ],
            }
        ]
        left, right, components = MODULE.effective_chiral_couplings(
            vertices,
            {"gL": 0.1, "gR": -0.3},
        )
        self.assertEqual(left, complex(0.1))
        self.assertEqual(right, complex(-0.3))
        self.assertEqual(len(components), 2)


if __name__ == "__main__":
    unittest.main()
