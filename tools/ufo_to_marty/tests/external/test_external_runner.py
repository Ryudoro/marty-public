from __future__ import annotations

import importlib.util
import io
import json
import shutil
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path

from ufo_to_marty.loader import load_ufo

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run_real_ufo_tests.py"
spec = importlib.util.spec_from_file_location("real_ufo_runner", RUNNER)
assert spec and spec.loader
runner = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = runner
spec.loader.exec_module(runner)
FIXTURES = HERE.parent / "fixtures"


class ExternalRunnerUnitTests(unittest.TestCase):
    def test_catalog_is_well_formed(self) -> None:
        models = runner._load_catalog(HERE / "catalog.json")
        ids = [item["id"] for item in models]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertIn("scalar_toy", ids)
        self.assertIn("dark_photon", ids)
        for item in models:
            self.assertIn(item["archive_kind"], {"zip", "tar.gz", "tgz"})
            self.assertTrue(item["archive_url"].startswith("https://"))
            self.assertTrue(item["source_page"].startswith("https://"))


    def test_cache_is_isolated_for_identical_archive_basenames(self) -> None:
        root = Path("/tmp/ufo-cache")
        scalar = runner._archive_cache_path(
            root,
            "https://github.com/example/scalar/archive/refs/heads/main.zip",
            "scalar_toy",
        )
        dark = runner._archive_cache_path(
            root,
            "https://github.com/example/dark/archive/refs/heads/main.zip",
            "dark_photon",
        )
        self.assertNotEqual(scalar, dark)
        self.assertEqual(scalar.name, "main.zip")
        self.assertEqual(dark.name, "main.zip")
        self.assertEqual(scalar.parent.name, "scalar_toy")
        self.assertEqual(dark.parent.name, "dark_photon")

    def test_candidate_discovery(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            target = root / "archive-main" / "DarkPhoton_UFO"
            shutil.copytree(FIXTURES / "dark_photon_UFO", target)
            found = runner._candidate_directories(root, ["*/DarkPhoton_UFO"])
            self.assertEqual(found, [target])

    def test_expectations_on_local_fixture(self) -> None:
        model = load_ufo(FIXTURES / "dark_photon_UFO")
        result = runner.ModelResult("local", "local", "local")
        runner._check_expectations(
            result,
            model,
            {
                "min_particles": 4,
                "min_vertices": 2,
                "particle_names": ["ap", "e-", "e+"],
                "pdg_codes": [9900022, 11, -11],
                "vertex_subsets": [["ap", "e-", "e+"]],
            },
        )
        self.assertTrue(all(item["passed"] for item in result.checks))
        vertex_check = next(
            item for item in result.checks if item["name"].startswith("vertex_subset:")
        )
        self.assertIn("matches:", vertex_check["detail"])

    def test_rule_dump_contains_ufo_tensor_and_coupling(self) -> None:
        model = load_ufo(FIXTURES / "dark_photon_UFO")
        samples = runner._sample_ufo_rules(model, 5, ["ap"])
        self.assertEqual(len(samples), 1)
        self.assertIn("[V_2] e+ e- ap", samples[0])
        self.assertIn("Gamma(3,2,1)", samples[0])
        self.assertIn("GC_AP", samples[0])
        self.assertIn("complex(0,1)*ee*eps", samples[0])

    def test_zip_path_traversal_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            archive = root / "bad.zip"
            with zipfile.ZipFile(archive, "w") as handle:
                handle.writestr("../escape.txt", "bad")
            with self.assertRaises(runner.CheckFailure):
                runner._extract_archive(archive, "zip", root / "out")

    def test_tar_link_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            archive = root / "bad.tgz"
            with tarfile.open(archive, "w:gz") as handle:
                info = tarfile.TarInfo("link")
                info.type = tarfile.SYMTYPE
                info.linkname = "/tmp/target"
                handle.addfile(info)
            with self.assertRaises(runner.CheckFailure):
                runner._extract_archive(archive, "tar.gz", root / "out")


if __name__ == "__main__":
    unittest.main()
