from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from ufo_to_marty.converter import ConversionOptions, convert_ufo

FIXTURES = Path(__file__).parent / "fixtures"


class MajoranaFlowCodegenTests(unittest.TestCase):
    def test_hnl_requests_native_majorana_flow_canonicalization(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            result = convert_ufo(
                FIXTURES / "hnl_UFO",
                directory,
                ConversionOptions(model_name="HNL", strict=True),
            )
            source = result.backend.source_path.read_text()
            verifier = result.backend.verifier_path.read_text()

            self.assertIn(
                "const std::size_t firstRule = getFeynmanRules().size();",
                source,
            )
            self.assertIn("appendImportedRuleMetadata(firstRule);", source)
            self.assertIn(
                "const auto physicalField = storedField.getConjugatedField();",
                source,
            )
            self.assertNotIn(
                "std::vector<std::size_t> canonicalOrder",
                source,
            )
            self.assertNotIn("orderedParticles.push_back", source)
            self.assertIn("std::size_t expectedMinDiagrams = 0", verifier)
            self.assertIn("expectedMinDiagrams != 0", verifier)


if __name__ == "__main__":
    unittest.main()
