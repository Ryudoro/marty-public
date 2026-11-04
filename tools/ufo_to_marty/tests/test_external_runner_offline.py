from __future__ import annotations

import importlib.util
import unittest
import sys
from pathlib import Path

MODULE = Path(__file__).parent / "external" / "test_external_runner.py"
spec = importlib.util.spec_from_file_location("external_runner_tests", MODULE)
assert spec and spec.loader
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def load_tests(loader: unittest.TestLoader, tests: unittest.TestSuite, pattern: str):
    return loader.loadTestsFromModule(module)
