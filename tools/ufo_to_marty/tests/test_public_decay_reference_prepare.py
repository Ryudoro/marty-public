from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parent / "external" / "prepare_public_decay_reference_benchmark.py"
SPEC = importlib.util.spec_from_file_location("prepare_public_decay_reference", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class PublicDecayReferencePrepareTests(unittest.TestCase):
    def test_parameter_resolution_and_sm_channel_selection(self) -> None:
        manifest = {
            "namespace": "mty::ufo",
            "class_name": "Standard_model_nlo",
            "parameters": [
                {"name": "MW", "nature": "external", "value": 80.0},
                {"name": "Me", "nature": "external", "value": 0.0},
                {"name": "g", "nature": "external", "value": 0.6},
                {"name": "width", "nature": "internal", "value": "g**2*MW/(48*pi)"},
            ],
            "particles": [
                {"canonical": "W+", "pdg": 24, "spin": 3, "color": 1,
                 "mass": "MW", "width": "ZERO", "charge": 1,
                 "selfconjugate": False,
                 "aliases": [{"name": "W+", "conjugated": False}]},
                {"canonical": "e-", "pdg": 11, "spin": 2, "color": 1,
                 "mass": "Me", "width": "ZERO", "charge": -1,
                 "selfconjugate": False,
                 "aliases": [{"name": "e+", "conjugated": True}]},
                {"canonical": "ve", "pdg": 12, "spin": 2, "color": 1,
                 "mass": "ZERO", "width": "ZERO", "charge": 0,
                 "selfconjugate": False,
                 "aliases": [{"name": "ve", "conjugated": False}]},
            ],
            "decays": [
                {"name": "Decay_W", "particle": "W+",
                 "partial_widths": [{"daughters": ["e+", "ve"], "value": "width"}]}
            ],
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "standard_model_nlo" / "standard_model_nlo.manifest.json"
            path.parent.mkdir()
            path.write_text(json.dumps(manifest))
            channels = MODULE.select_channels(path, 4)
        self.assertEqual(len(channels), 1)
        self.assertEqual(channels[0].parent, "W+")
        self.assertGreater(channels[0].reference, 0.0)
        cpp = MODULE.render_cpp(channels)
        self.assertIn("mty::ufo::Standard_model_nlo", cpp)
        self.assertIn("library.addFunction", cpp)

    def test_alp_channel_disables_default_amplitude_simplifier(self) -> None:
        aliases = {
            "alp": {"pdg": 9000005, "spin": 1},
            "A": {"pdg": 22, "spin": 3},
        }
        self.assertEqual(MODULE.channel_priority("alp_linear_eft", "alp", ("A", "A"), aliases), 0)

    def test_alp_channel_accepts_renamed_high_pdg_scalar(self) -> None:
        aliases = {
            "phiBSM": {"canonical": "phiBSM", "pdg": 9000005, "spin": 1, "color": 1},
            "PhotonField": {"canonical": "PhotonField", "pdg": 22, "spin": 3, "color": 1},
        }
        self.assertEqual(
            MODULE.channel_priority(
                "alp_linear_eft",
                "phiBSM",
                ("PhotonField", "PhotonField"),
                aliases,
            ),
            0,
        )


    def test_duplicate_legacy_decay_objects_are_deduplicated(self) -> None:
        manifest = {
            "namespace": "mty::ufo",
            "class_name": "Standard_model_nlo",
            "parameters": [
                {"name": "MW", "nature": "external", "value": 80.0},
                {"name": "g", "nature": "external", "value": 0.6},
            ],
            "particles": [
                {"canonical": "W+", "pdg": 24, "spin": 3, "color": 1,
                 "mass": "MW", "width": "ZERO", "charge": 1,
                 "selfconjugate": False,
                 "aliases": [{"name": "W+", "conjugated": False}]},
                {"canonical": "e-", "pdg": 11, "spin": 2, "color": 1,
                 "mass": "ZERO", "width": "ZERO", "charge": -1,
                 "selfconjugate": False,
                 "aliases": [{"name": "e+", "conjugated": True}]},
                {"canonical": "ve", "pdg": 12, "spin": 2, "color": 1,
                 "mass": "ZERO", "width": "ZERO", "charge": 0,
                 "selfconjugate": False,
                 "aliases": [{"name": "ve", "conjugated": False}]},
            ],
            "decays": [
                {"name": "Decay_W", "particle": "W+",
                 "partial_widths": [{"daughters": ["ve", "e+"],
                                      "value": "g**2*MW/(48*pi)"}]},
                {"name": "Decay_W", "particle": "W+",
                 "partial_widths": [{"daughters": ["ve", "e+"],
                                      "value": "g**2*MW/(48*pi)"}]},
            ],
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "standard_model_nlo" / "standard_model_nlo.manifest.json"
            path.parent.mkdir()
            path.write_text(json.dumps(manifest))
            channels = MODULE.select_channels(path, 4)
        self.assertEqual(len(channels), 1)


if __name__ == "__main__":
    unittest.main()
