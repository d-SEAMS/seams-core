#!/usr/bin/env python3
"""Offline self-test for the live registry claims checker."""

import tempfile
import unittest
from pathlib import Path

from check_registry_claims import INDEX_FILES, check_registry_pages, scanned_registry_pages
from registry_claims import RegistryError, claims


class RegistryClaimsSelfTest(unittest.TestCase):
    def _make_page(self, text):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name) / "page.rst"
        path.write_text(text, encoding="utf-8")
        return path

    def test_live_lookup_reports_unpublished_version(self):
        page = self._make_page("Install with `pip install seams-core==9.9.9`.")

        def fake_live_versions(manager, package):
            self.assertEqual((manager, package), ("pip", "seams-core"))
            return {"2.14.1"}

        errors, files_scanned, claim_count, package_count = check_registry_pages(
            [(page, "page.rst")], resolve_versions=fake_live_versions
        )
        self.assertEqual(files_scanned, 1)
        self.assertEqual(claim_count, 1)
        self.assertEqual(package_count, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("unpublished install claim", errors[0])

    def test_luarocks_install_claims_match_the_registry(self):
        page = self._make_page(
            "Install with `luarocks install dseams`.\n"
            "Install with `luarocks install dseams 2.16.3-1`.\n"
            "Install with `luarocks install dseams 9.9.9-1`.\n"
        )

        def fake_live_versions(manager, package):
            self.assertEqual((manager, package), ("luarocks", "dseams"))
            return {"2.16.3-1"}

        errors, files_scanned, claim_count, package_count = check_registry_pages(
            [(page, "page.rst")], resolve_versions=fake_live_versions
        )
        self.assertEqual((files_scanned, claim_count, package_count), (1, 3, 1))
        self.assertEqual(len(errors), 1)
        self.assertIn("unpublished install claim: luarocks dseams 9.9.9-1", errors[0])

    def test_live_lookup_reports_registry_failure(self):
        page = self._make_page("Install with `pip install seams-core`.")

        def fake_live_versions(manager, package):
            raise RegistryError(f"{manager} {package} unreachable")

        errors, files_scanned, claim_count, package_count = check_registry_pages(
            [(page, "page.rst")], resolve_versions=fake_live_versions
        )
        self.assertEqual(files_scanned, 1)
        self.assertEqual(claim_count, 1)
        self.assertEqual(package_count, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("live registry check failed", errors[0])

    def test_luarocks_unversioned_command_with_html_punctuation(self):
        self.assertEqual(
            list(claims("luarocks install dseams . Load it")),
            [("luarocks", "dseams", "*")],
        )

    def test_luarocks_command_in_a_sentence_has_no_version(self):
        for text in (
            "with ~luarocks install dseams~ from",
            "with luarocks install dseams from yodaStruct 2.20.1",
        ):
            with self.subTest(text=text):
                self.assertEqual(list(claims(text)), [("luarocks", "dseams", "*")])

    def test_luarocks_version_forms_are_read(self):
        for version in ("2.20.1-1", "2.20.1", "scm-1", "v9.9.9"):
            with self.subTest(version=version):
                self.assertEqual(
                    list(claims(f"`luarocks install dseams {version}` from")),
                    [("luarocks", "dseams", version)],
                )

    def test_link_to_a_registry_page_is_a_claim(self):
        for link, claim in (
            ("https://pypi.org/project/pydseamslib/", ("pip", "pydseamslib", "*")),
            ("https://anaconda.org/conda-forge/eigen", ("conda", "eigen", "*")),
            ("https://crates.io/crates/dseams", ("cargo", "dseams", "*")),
            ("https://luarocks.org/modules/haozeke/dseams", ("luarocks", "dseams", "*")),
        ):
            for text in (f"[![b](badge.svg)]({link})", f"[[{link}][the package]]", f"See {link}."):
                with self.subTest(text=text):
                    self.assertEqual(list(claims(text)), [claim])

    def test_badge_of_an_unpublished_package_is_an_error(self):
        page = self._make_page("[![v](badge.svg)](https://anaconda.org/conda-forge/absent)")
        errors, _files, claim_count, _packages = check_registry_pages(
            [(page, "README.md")], resolve_versions=lambda manager, package: set()
        )
        self.assertEqual(claim_count, 1)
        self.assertEqual(
            errors, ["README.md:1: unpublished install claim: conda absent *"]
        )

    def test_index_files_are_read(self):
        missing = {"README.md", "llms.txt", *INDEX_FILES}
        for _path, rel, _text in scanned_registry_pages():
            missing.discard(rel)
            if not missing:
                break
        self.assertFalse(missing)

    def test_local_pip_install_is_not_a_registry_claim(self):
        self.assertEqual(list(claims("Build the wheel with `pip install .`.")), [])


if __name__ == "__main__":
    unittest.main()
