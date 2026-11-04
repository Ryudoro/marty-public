"""Regression tests for real-UFO runtime code generation.

This file is intentionally separate from test_converter.py so the runtime
fix does not depend on the exact ordering/names of older converter tests.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from ufo_to_marty.converter import ConversionOptions, convert_ufo

FIXTURES = Path(__file__).parent / "fixtures"


class RuntimeCodegenRegressionTests(unittest.TestCase):
    def test_runtime_metadata_zero_and_trace_codegen(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "hnl_UFO",
                directory,
                ConversionOptions(model_name="HNL", strict=True),
            )
            source = result.backend.source_path.read_text()
            verifier = result.backend.verifier_path.read_text()

            self.assertIn("const std::size_t firstRule", source)
            self.assertIn("appendImportedRuleMetadata(firstRule)", source)
            self.assertIn("ufoNonZeroVertices_", source)
            self.assertIn("ufoVertexRuleCounts_", source)
            self.assertIn("ufoRuntimeZeroVertices_", source)
            self.assertIn("generatedRuleCount", source)
            self.assertIn("nonzero/runtime-zero vertex partition mismatch", source)
            self.assertIn("produced no new MARTY rule", source)
            self.assertIn("after canonicalization/deduplication", source)
            self.assertNotIn("Feynman-rule/runtime-zero partition mismatch", source)
            self.assertIn(
                "vertexExpression = csl::DeepRefreshed(vertexExpression)",
                source,
            )
            self.assertIn("vertexExpression == CSL_0", source)
            self.assertIn("MARTY_UFO_DEEP_VALIDATE", source)
            self.assertIn("MARTY_UFO_IMPORT_TRACE", source)
            self.assertIn(
                "csl::Abbrev::getFreeStructure(expression).empty()",
                verifier,
            )
            self.assertIn("mty::dirac4.sigma.get()", verifier)
            self.assertNotIn(
                'text.find("p_" + std::to_string(leg) + "_")',
                verifier,
            )


if __name__ == "__main__":
    unittest.main()
