from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path

from ufo_to_marty.conventions import ConventionProfile
from ufo_to_marty.converter import ConversionOptions, convert_ufo
from ufo_to_marty.errors import ConversionError
from ufo_to_marty.loader import load_ufo
from ufo_to_marty.validator import validate_model

FIXTURES = Path(__file__).parent / "fixtures"


class ConverterTests(unittest.TestCase):
    def test_load_and_validate_dark_photon(self) -> None:
        model = load_ufo(FIXTURES / "dark_photon_UFO")
        diagnostics = validate_model(model, strict=True)
        self.assertFalse(diagnostics.has_errors)
        self.assertEqual(len(model.particles), 4)
        self.assertEqual(len(model.vertices), 2)


    def test_legacy_absolute_import_ufo_layout(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            fixture = Path(directory) / "legacy_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", fixture)
            for source in fixture.glob("*.py"):
                text = source.read_text()
                text = text.replace("from .object_library", "from object_library")
                text = text.replace("from . import parameters", "import parameters")
                text = text.replace("from . import particles", "import particles")
                text = text.replace("from . import couplings", "import couplings")
                text = text.replace("from . import lorentz", "import lorentz")
                text = text.replace("from . import vertices", "import vertices")
                text = text.replace("from . import object_library", "import object_library")
                source.write_text(text)
            model = load_ufo(fixture)
            self.assertEqual(len(model.particles), 4)
            self.assertEqual(len(model.vertices), 2)
            self.assertFalse(validate_model(model, strict=True).has_errors)


    def test_python2_ufo_is_patched_in_temporary_copy(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            fixture = Path(directory) / "python2_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", fixture)
            object_library = fixture / "object_library.py"
            object_library.write_text(
                object_library.read_text()
                + "\ndef _legacy_python_probe(value):\n"
                + "    try:\n"
                + "        print value\n"
                + "        if value:\n"
                + "            raise RuntimeError, 'legacy UFO'\n"
                + "    except RuntimeError, exc:\n"
                + "        return str(exc)\n"
            )

            model = load_ufo(fixture)
            patch = model.metadata["legacy_python_patch"]
            self.assertTrue(patch["applied"])
            self.assertIn("object_library.py", patch["files"])
            self.assertEqual(model.source, str(fixture.resolve()))
            self.assertEqual(len(model.particles), 4)

            # The user-supplied UFO is never rewritten in place.
            original = object_library.read_text()
            self.assertIn("raise RuntimeError, 'legacy UFO'", original)
            self.assertIn("except RuntimeError, exc:", original)

    def test_generate_all_reference_models(self) -> None:
        cases = {
            "dark_photon_UFO": ("DarkPhoton", 2, 3),
            "zprime_UFO": ("ZPrime", 1, 2),
            "hnl_UFO": ("HNL", 2, 3),
            "qcd_UFO": ("QCDImport", 1, 2),
        }
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for fixture, (name, vertices, canonical_particles) in cases.items():
                output = root / name
                result = convert_ufo(
                    FIXTURES / fixture,
                    output,
                    ConversionOptions(model_name=name, strict=True),
                )
                self.assertEqual(result.backend.generated_vertices, vertices)
                manifest = json.loads(result.backend.manifest_path.read_text())
                self.assertEqual(manifest["counts"]["generated_vertices"], vertices)
                self.assertEqual(
                    manifest["counts"]["canonical_marty_particles"],
                    canonical_particles,
                )
                source = result.backend.source_path.read_text()
                header = result.backend.header_path.read_text()
                self.assertIn("AddExternalFeynmanRule", source)
                self.assertIn("beginExternalFeynmanRules", source)
                self.assertIn("validateImportedModel", source)
                self.assertIn("const auto physicalField = storedField.getConjugatedField();", source)
                self.assertIn("physicalField.isComplexConjugate()", source)
                self.assertIn("physicalField.getQuantumParent()", source)
                self.assertIn("expandedRule.getFieldProduct", source)
                self.assertIn("dumpImportedRules", source)
                self.assertIn("getImportedRules", source)
                self.assertIn("getUFOInsertion", source)
                verifier = result.backend.verifier_path.read_text()
                self.assertIn("--dump-rules", verifier)
                self.assertIn("--show-rules", verifier)
                self.assertIn("--show-amplitude", verifier)
                self.assertIn("--save-amplitude", verifier)
                self.assertIn("--squared-amplitude", verifier)
                self.assertIn("--assert-scalar-square", verifier)
                self.assertIn("[UFO scalar square] PASS", verifier)
                self.assertIn("--squared-per-diagram", verifier)
                self.assertIn("[UFO squared-per-diagram summary]", verifier)
                self.assertIn("computeAmplitude", verifier)
                self.assertIn("mty::Show(amplitude)", verifier)
                self.assertIn("buildDisplayableRuleGraph", verifier)
                self.assertIn(
                    "std::make_shared<mty::wick::Graph>(", verifier
                )
                self.assertIn("graph->contractionStep()", verifier)
                self.assertNotIn("WickCalculator", verifier)
                self.assertNotIn("mty::wick_s", verifier)
                self.assertIn("internal.getConjugatedField()", verifier)
                self.assertIn("mty::Show(displayGraphs, false)", verifier)
                self.assertIn(
                    "mty::SaveDiagrams(saveRulesPath, displayGraphs, false)",
                    verifier,
                )
                self.assertIn("--expect-diagrams", verifier)
                self.assertIn("mty::SaveDiagrams", verifier)
                self.assertIn("color", manifest["vertices"][0])
                self.assertIn("lorentz", manifest["vertices"][0])
                self.assertIn("couplings", manifest["vertices"][0])
                self.assertIn(
                    f"return {vertices};", header.split("getUFOVertexCount", 1)[1]
                )

    def test_symbolic_definitions_are_not_literal_values(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "dark_photon_UFO",
                directory,
                ConversionOptions(model_name="DarkPhoton", strict=True),
            )
            source = result.backend.source_path.read_text()

            # External independent inputs remain named constants with numerical
            # defaults.  Symbolic UFO couplings, however, must be stored as CSL
            # expressions: LiteralParent rejects Sum/Prod values at runtime.
            self.assertIn(
                'ufoParameters_.emplace("ee", csl::constant_s("ee",', source
            )
            self.assertIn('ufoCouplings_.emplace("GC_A",', source)
            self.assertIn('ufoCouplings_.emplace("GC_AP",', source)
            self.assertNotIn('csl::constant_s("GC_A",', source)
            self.assertNotIn('csl::constant_s("GC_AP",', source)

    def test_zprime_chiral_projectors(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "zprime_UFO",
                directory,
                ConversionOptions(model_name="ZPrime", strict=True),
            )
            source = result.backend.source_path.read_text()
            self.assertIn("mty::dirac4.P_L", source)
            self.assertIn("mty::dirac4.P_R", source)
            self.assertIn("mty::DiracIndex()", source)

    def test_qcd_generator_and_colour_group(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "qcd_UFO",
                directory,
                ConversionOptions(model_name="QCDImport", strict=True),
            )
            source = result.backend.source_path.read_text()
            self.assertIn('addGaugedGroup(mty::group::Type::SU, "C", 3)', source)
            self.assertIn('getGenerator("C", fields.at(', source)
            self.assertNotIn("colorAdjointReference", source)
            self.assertNotIn("colorFundamentalReference", source)

    def test_custom_convention_profile_is_applied(self) -> None:
        conventions = ConventionProfile(
            name="test-no-i",
            coupling_contains_vertex_i=False,
            all_momenta_incoming=False,
        )
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "dark_photon_UFO",
                directory,
                ConversionOptions(
                    model_name="DarkPhotonCustom",
                    strict=True,
                    conventions=conventions,
                ),
            )
            source = result.backend.source_path.read_text()
            manifest = json.loads(result.backend.manifest_path.read_text())
            self.assertIn("CSL_I * (ufoCouplings_.at", source)
            self.assertIn("field.setIncoming(false)", source)
            self.assertEqual(manifest["conventions"]["name"], "test-no-i")

    def test_cyclic_dependencies_fail_strict_and_fall_back_permissively(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture = root / "cyclic_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", fixture)
            parameters = fixture / "parameters.py"
            parameters.write_text(
                parameters.read_text()
                + "\ncycle_a = Parameter(name='cycle_a', nature='internal', "
                "type='real', value='cycle_b', texname='a')\n"
                + "cycle_b = Parameter(name='cycle_b', nature='internal', "
                "type='real', value='cycle_a', texname='b')\n"
            )
            couplings = fixture / "couplings.py"
            couplings.write_text(
                couplings.read_text()
                + "\nGC_C1 = Coupling(name='GC_C1', value='GC_C2', order={})\n"
                + "GC_C2 = Coupling(name='GC_C2', value='GC_C1', order={})\n"
            )
            with self.assertRaises(ConversionError):
                convert_ufo(
                    fixture,
                    root / "strict",
                    ConversionOptions(model_name="CyclicStrict", strict=True),
                )

            result = convert_ufo(
                fixture,
                root / "permissive",
                ConversionOptions(model_name="CyclicPermissive", strict=False),
            )
            source = result.backend.source_path.read_text()
            manifest = json.loads(result.backend.manifest_path.read_text())
            codes = {item["code"] for item in manifest["diagnostics"]}
            self.assertIn("cyclic-parameter-dependencies", codes)
            self.assertIn("cyclic-coupling-dependencies", codes)
            self.assertIn(
                'csl::constant_s("cycle_a", csl::ComplexProperty::Real)', source
            )
            self.assertIn(
                'csl::constant_s("GC_C1", csl::ComplexProperty::Complex)', source
            )

    def test_permissive_mode_skips_unsupported_particles_and_vertices(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture = root / "ghost_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", fixture)
            particles = fixture / "particles.py"
            particles.write_text(
                particles.read_text()
                + "\ngh = Particle(pdg_code=9000001, name='gh', antiname='gh', "
                "spin=-1, color=1, mass=Param.ZERO, width=Param.ZERO_WIDTH, "
                "texname='gh', antitexname='gh', charge=0.0, GhostNumber=1)\n"
            )
            vertices = fixture / "vertices.py"
            vertices.write_text(
                vertices.read_text()
                + "\nV_GH = Vertex(name='V_GH', particles=[P.gh, P.gh, P.ap], "
                "color=['1'], lorentz=[L.FFV1], couplings={(0,0): C.GC_AP})\n"
            )

            with self.assertRaises(ConversionError):
                convert_ufo(
                    fixture,
                    root / "strict",
                    ConversionOptions(model_name="GhostStrict", strict=True),
                )

            result = convert_ufo(
                fixture,
                root / "permissive",
                ConversionOptions(model_name="GhostPermissive", strict=False),
            )
            manifest = json.loads(result.backend.manifest_path.read_text())
            self.assertEqual(result.backend.generated_vertices, 2)
            self.assertEqual(result.backend.skipped_vertices, 1)
            self.assertEqual(manifest["counts"]["skipped_canonical_particles"], 1)
            self.assertEqual(manifest["counts"]["generated_vertices"], 2)
            self.assertEqual(manifest["counts"]["skipped_vertices"], 1)
            self.assertEqual(manifest["skipped_particles"][0]["canonical"], "gh")
            self.assertEqual(manifest["skipped_vertices"][0]["name"], "V_GH")

    def test_permissive_mode_records_skipped_vertex(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture = root / "unsupported_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", fixture)
            lorentz = fixture / "lorentz.py"
            lorentz.write_text(
                lorentz.read_text().replace("Gamma(3,2,1)", "Unsupported(3,2,1)")
            )
            with self.assertRaises(ConversionError):
                convert_ufo(
                    fixture,
                    root / "strict",
                    ConversionOptions(model_name="StrictFailure", strict=True),
                )
            result = convert_ufo(
                fixture,
                root / "permissive",
                ConversionOptions(model_name="Permissive", strict=False),
            )
            manifest = json.loads(result.backend.manifest_path.read_text())
            self.assertEqual(result.backend.generated_vertices, 0)
            self.assertEqual(result.backend.skipped_vertices, 2)
            self.assertEqual(manifest["counts"]["skipped_vertices"], 2)
            self.assertEqual(manifest["counts"]["generated_vertices"], 0)
            self.assertIn(
                "beginExternalFeynmanRules",
                result.backend.source_path.read_text(),
            )


if __name__ == "__main__":
    unittest.main()
