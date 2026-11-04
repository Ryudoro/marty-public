from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parent / "external" / "run_public_decay_smoke_matrix.py"
SPEC = importlib.util.spec_from_file_location("public_decay_matrix", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def manifest(particles, vertices):
    return {"particles": particles, "vertices": vertices}


def particle(name, pdg, spin, color=1, aliases=None):
    alias_values = aliases or [(name, False)]
    normalized = [
        (value, False) if isinstance(value, str) else value
        for value in alias_values
    ]
    return {
        "canonical": name,
        "pdg": pdg,
        "spin": spin,
        "color": color,
        "aliases": [
            {"name": alias, "conjugated": conjugated}
            for alias, conjugated in normalized
        ],
    }


class PublicDecayMatrixTests(unittest.TestCase):
    def test_standard_model_preferred_channels(self):
        data = manifest(
            [
                particle("W+", 24, 3), particle("e+", -11, 2),
                particle("ve", 12, 2), particle("Z", 23, 3),
                particle("e-", 11, 2), particle("H", 25, 1),
                particle("ta-", 15, 2), particle("ta+", -15, 2),
                particle("t", 6, 2, 3), particle("b", 5, 2, 3),
            ],
            [
                {"name": "V_W", "particles": ["e+", "ve", "W+"]},
                {"name": "V_Z", "particles": ["e+", "e-", "Z"]},
                {"name": "V_H", "particles": ["ta+", "ta-", "H"]},
                {"name": "V_t", "particles": ["b", "W+", "t"]},
            ],
        )
        processes = MODULE.standard_model_processes(data)
        self.assertEqual(len(processes), 4)

    def test_scalar_lq_selection_tries_crossed_parent_first(self):
        data = manifest(
            [
                particle(
                    "R2",
                    9000001,
                    1,
                    3,
                    aliases=[("R2", False), ("R2~", True)],
                ),
                particle(
                    "t",
                    6,
                    2,
                    3,
                    aliases=[("t", False), ("t~", True)],
                ),
                particle(
                    "mu-",
                    13,
                    2,
                    aliases=[("mu-", False), ("mu+", True)],
                ),
            ],
            [{"name": "V_LQ", "particles": ["t~", "mu-", "R2"]}],
        )
        processes = MODULE.scalar_lq_processes(data)
        self.assertEqual(processes[0].parent, "R2~")
        self.assertEqual(processes[0].daughters, ("t~", "mu-"))

    def test_zprime_diagram_count_follows_matching_vertices(self):
        data = manifest(
            [particle("Zp", 32, 3), particle("mu-", 13, 2), particle("mu+", -13, 2)],
            [
                {"name": "V_Zp_L", "particles": ["mu+", "mu-", "Zp"]},
                {"name": "V_Zp_R", "particles": ["mu+", "mu-", "Zp"]},
            ],
        )
        processes = MODULE.zprime_processes(data)
        self.assertEqual(processes[0].expected_diagrams, 2)

    def test_single_zprime_vertex_expects_one_diagram(self):
        data = manifest(
            [particle("Zp", 32, 3), particle("e-", 11, 2), particle("e+", -11, 2)],
            [{"name": "V_Zp", "particles": ["e+", "e-", "Zp"]}],
        )
        processes = MODULE.zprime_processes(data)
        self.assertEqual(processes[0].expected_diagrams, 1)

    def test_alp_selection_registers_missing_canonical_alias(self):
        data = manifest(
            [
                particle("a", 9000005, 1, aliases=[("axion", False)]),
                particle("A", 22, 3),
            ],
            [{"name": "V_aAA", "particles": ["A", "A", "a"]}],
        )
        processes = MODULE.alp_processes(data)
        self.assertTrue(processes)
        self.assertTrue(processes[0].no_simplify)

    def test_alp_selection_uses_bsm_pdg_when_field_was_renamed(self):
        data = manifest(
            [
                particle("phiBSM", 9000005, 1, aliases=[("hidden_a", False)]),
                particle("PhotonField", 22, 3, aliases=[("A", False)]),
            ],
            [{"name": "V_hidden_AA", "particles": ["PhotonField", "PhotonField", "phiBSM"]}],
        )
        processes = MODULE.alp_processes(data)
        self.assertEqual(len(processes), 1)
        self.assertEqual(processes[0].parent, "phiBSM")
        self.assertTrue(processes[0].no_simplify)

class PublicDecayExecutionModeTests(unittest.TestCase):
    def test_amplitude_mode_does_not_require_scalar_marker(self):
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "verifier"
            executable.write_text(
                "#!/bin/sh\n"
                "echo '[UFO amplitude] diagrams: 1'\n"
                "exit 0\n"
            )
            executable.chmod(0o755)
            process = MODULE.Process("X", ("a", "b"), "unit")
            result = MODULE.run_process(
                executable,
                "unit_model",
                process,
                assert_scalar_square=False,
                timeout=5,
            )
            self.assertEqual(result.returncode, 0)
            self.assertEqual(result.diagrams, 1)
            self.assertFalse(result.scalar_requested)
            self.assertTrue(result.scalar_pass)

    def test_scalar_mode_still_requires_scalar_marker(self):
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "verifier"
            executable.write_text(
                "#!/bin/sh\n"
                "echo '[UFO amplitude] diagrams: 1'\n"
                "exit 0\n"
            )
            executable.chmod(0o755)
            process = MODULE.Process("X", ("a", "b"), "unit")
            result = MODULE.run_process(
                executable,
                "unit_model",
                process,
                assert_scalar_square=True,
                timeout=5,
            )
            self.assertTrue(result.scalar_requested)
            self.assertFalse(result.scalar_pass)

if __name__ == "__main__":
    unittest.main()
