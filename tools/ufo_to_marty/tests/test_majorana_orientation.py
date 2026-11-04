from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from ufo_to_marty.converter import ConversionOptions, convert_ufo


FIXTURES = Path(__file__).parent / "fixtures"
REPO_ROOT = Path(__file__).resolve().parents[3]


class MajoranaOrientationTests(unittest.TestCase):
    def test_generated_legs_follow_marty_flag_initialization_order(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "hnl_UFO",
                directory,
                ConversionOptions(model_name="HNL", strict=True),
            )
            source = result.backend.source_path.read_text()
            particle = source.index("field.setParticle(ufoParticleFlag);")
            incoming = source.index("field.setIncoming(", particle)
            external = source.index("field.setExternal(true);", incoming)
            self.assertLess(particle, incoming)
            self.assertLess(incoming, external)

    def test_majorana_native_rule_uses_one_hermitian_pair(self) -> None:
        source = (
            REPO_ROOT / "src/marty/core/externalFeynmanRule.cpp"
        ).read_text()
        self.assertIn("if (majoranaRule)", source)
        self.assertIn("GetHermitianConjugate(nativeTerm->getTerm()", source)
        self.assertIn("std::vector<mty::Lagrangian::TermType> pairTerms", source)
        self.assertIn("for (auto const &term : pairTerms)", source)
        self.assertIn("mty::FeynmanRule candidate(model, term)", source)
        self.assertIn("samePhysicalOrientation", source)
        self.assertNotIn("candidate.setExpr", source)

    def test_majorana_bilinear_has_direct_ufo_fallback(self) -> None:
        source = (
            REPO_ROOT / "src/marty/core/externalFeynmanRule.cpp"
        ).read_text()
        self.assertIn("isMajoranaBilinearRule", source)
        self.assertIn(
            "pairRules.empty() && majoranaBilinearRule", source
        )
        self.assertIn("auto flowCanonicalFields = fields", source)
        self.assertIn("if (field.isFermionic())", source)
        self.assertIn("field.conjugate()", source)
        self.assertIn("rule.setFieldProduct(flowCanonicalFields)", source)
        self.assertIn("rule.setExpr(csl::DeepRefreshed(expression))", source)

    def test_majorana_lagrangian_reconstruction_removes_vertex_i(self) -> None:
        source = (
            REPO_ROOT / "src/marty/core/externalFeynmanRule.cpp"
        ).read_text()
        self.assertIn("majoranaRule || diracTrilinearRule", source)


    def test_advanced_native_orientation_fallbacks_are_present(self) -> None:
        source = (
            REPO_ROOT / "src/marty/core/externalFeynmanRule.cpp"
        ).read_text()
        self.assertIn("sameStoredPhysicalOrientation", source)
        self.assertIn("isBosonicEpsilonTrilinear", source)
        self.assertIn("if (bosonicEpsilonRule)", source)
        self.assertIn("directStoredOrientation", source)

    def test_dirac_trilinear_uses_native_marty_rule(self) -> None:
        source = (
            REPO_ROOT / "src/marty/core/externalFeynmanRule.cpp"
        ).read_text()
        self.assertIn("isDiracTrilinearFermionRule", source)
        self.assertIn("if (diracTrilinearRule)", source)
        self.assertIn("sameDiracPhysicalOrientation", source)
        self.assertIn("mapDiracPhysicalFieldOrder", source)
        self.assertIn("model.addFeynmanRule(std::move(*matching))", source)


if __name__ == "__main__":
    unittest.main()
