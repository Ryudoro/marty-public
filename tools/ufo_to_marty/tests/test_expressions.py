from __future__ import annotations

import unittest

from ufo_to_marty.conventions import ConventionProfile
from ufo_to_marty.expressions import CppExpressionTranslator
from ufo_to_marty.structures import ColorEmitter, LorentzEmitter, StructureContext


class ExpressionTests(unittest.TestCase):
    def test_scalar_expression(self) -> None:
        translator = CppExpressionTranslator({"g": "g", "x": "x"})
        result = translator.translate("complex(0,1)*g*complexconjugate(x)/2**0.5")
        self.assertIn("CSL_I", result.cpp)
        self.assertIn("GetComplexConjugate", result.cpp)
        self.assertEqual(result.dependencies, frozenset({"g", "x"}))

    def test_serialized_complex_default_is_numerical(self) -> None:
        translator = CppExpressionTranslator({})
        result = translator.translate({"__complex__": [0.01, 0.02]})
        self.assertEqual(
            result.cpp,
            "csl::complex_s(csl::float_s(0.01L), csl::float_s(0.02L))",
        )
        self.assertEqual(result.dependencies, frozenset())

    def test_ffv_projector(self) -> None:
        context = StructureContext(spins=[2, 2, 3], colors=[1, 1, 1])
        cpp = LorentzEmitter.parse("Gamma(3,2,-1)*ProjM(-1,1)", context)
        self.assertIn("dirac4.gamma", cpp)
        self.assertIn("dirac4.P_L", cpp)
        self.assertTrue(context.declarations())

    def test_repeated_dummy_lorentz_index_flips_variance(self) -> None:
        context = StructureContext(spins=[3, 3, 1], colors=[8, 8, 1])
        cpp = LorentzEmitter.parse(
            "P(1,2)*P(2,1) - P(-1,1)*P(-1,2)*Metric(1,2)",
            context,
        )
        self.assertIn("momenta.at(0)(ufo_mu_1)", cpp)
        self.assertIn("momenta.at(1)(+ufo_mu_1)", cpp)

    def test_projector_convention_can_be_swapped(self) -> None:
        context = StructureContext(
            spins=[2, 2],
            colors=[1, 1],
            conventions=ConventionProfile(proj_m_is_left=False),
        )
        cpp = LorentzEmitter.parse("ProjM(2,1)", context)
        self.assertIn("dirac4.P_R", cpp)

    def test_colour_generator_uses_particle_reference(self) -> None:
        context = StructureContext(spins=[2, 2, 3], colors=[-3, 3, 8])
        cpp = ColorEmitter.parse("T(3,2,1)", context)
        self.assertIn('getGenerator("C", fields.at(1).getQuantumParent())', cpp)

    def test_lorentz_epsilon_with_two_dummy_momenta(self) -> None:
        context = StructureContext(spins=[1, 3, 3], colors=[1, 1, 1])
        cpp = LorentzEmitter.parse(
            "Epsilon(2,3,-1,-2)*P(-1,2)*P(-2,3)", context
        )
        self.assertIn("getEpsilon", cpp)
        self.assertIn("momenta.at(1)", cpp)
        self.assertIn("momenta.at(2)", cpp)

    def test_sigma_pslash_gamma5_and_charge_conjugation(self) -> None:
        ffv = StructureContext(spins=[2, 2, 3], colors=[1, 1, 1])
        sigma = LorentzEmitter.parse(
            "Sigma(3,-1,2,-2)*ProjM(-2,1)*P(-1,3)", ffv
        )
        self.assertIn("dirac4.sigma", sigma)
        self.assertIn("dirac4.P_L", sigma)

        ffs = StructureContext(spins=[2, 2, 1], colors=[1, 1, 1])
        pslash = LorentzEmitter.parse("PSlash(3,2,-1)*ProjM(-1,1)", ffs)
        self.assertIn("dirac4.gamma", pslash)
        self.assertIn("momenta.at(2)", pslash)

        gamma5 = LorentzEmitter.parse("Gamma5(2,1)", ffs)
        self.assertIn("dirac4.gamma_chir", gamma5)

        diquark = StructureContext(spins=[1, 2, 2], colors=[-3, 3, 3])
        charge_conjugation = LorentzEmitter.parse(
            "C(2,-1)*ProjM(-1,3)", diquark
        )
        self.assertIn("dirac4.C_matrix", charge_conjugation)

    def test_colour_symmetric_and_epsilon_tensors(self) -> None:
        adjoint = StructureContext(spins=[3, 3, 1], colors=[8, 8, 8])
        symmetric = ColorEmitter.parse("d(1,2,3)", adjoint)
        self.assertIn("getD(3)", symmetric)

        fundamental = StructureContext(spins=[1, 2, 2], colors=[-3, 3, 3])
        epsilon = ColorEmitter.parse("Epsilon(1,2,3)", fundamental)
        epsilon_bar = ColorEmitter.parse("EpsilonBar(1,2,3)", fundamental)
        self.assertIn("getEpsilon", epsilon)
        self.assertIn("GetComplexConjugate", epsilon_bar)

    def test_two_independent_fermion_currents(self) -> None:
        context = StructureContext(spins=[2, 2, 2, 2], colors=[1, 1, 1, 1])
        cpp = LorentzEmitter.parse(
            "Gamma(-1,2,-2)*ProjM(-2,1)*"
            "Gamma(-1,4,-3)*ProjM(-3,3)",
            context,
        )
        self.assertEqual(cpp.count("dirac4.gamma"), 2)
        self.assertEqual(cpp.count("dirac4.P_L"), 2)


if __name__ == "__main__":
    unittest.main()
