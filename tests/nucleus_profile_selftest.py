#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "pydseamslib==2.20.3", "rgsafemath==0.13.1"]
# ///
"""Check how the nucleus report distinguishes measured and missing levels."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import interface_order_nucleus as profile  # noqa: E402


class ProfileCrossings(unittest.TestCase):
    def test_missing_levels(self):
        radius = np.arange(3.0)
        for values in ([1.0, 0.8, 0.7], [0.8, 0.3, 0.0], [1.0, 1.0, 1.0]):
            with self.subTest(values=values):
                self.assertIsNone(profile.level_separation(radius, np.array(values)))
        self.assertEqual(profile.angstrom(None), "undefined")
        self.assertEqual(
            profile.render_csv({"density_width": None, "density_width_rays": 0}),
            "key,value\ndensity_width,\ndensity_width_rays,0\n",
        )

    def test_plateau_and_endpoint(self):
        mid = np.array([2.75, 3.75, 4.25, 4.75, 5.25])
        frac = np.array([1.0, 0.5, 0.5, 0.5, 1.0])
        self.assertEqual(profile.outward_level(mid, frac, 0.5, 2.75), 4.75)
        self.assertEqual(profile.outward_level(mid, frac, 0.5, 4.25), 4.75)
        self.assertIsNone(profile.outward_level(mid, frac, 0.5, 5.0))
        self.assertEqual(profile.outward_level(mid, frac, 1.0, 4.75), 5.25)
        self.assertIsNone(profile.outward_level(mid, np.ones(5), 1.0, 2.75))

    def test_crossings_on_a_single_segment(self):
        mid = np.array([0.0, 2.0])
        falling = np.array([1.0, 0.0])
        rising = falling[::-1]
        self.assertAlmostEqual(profile.level_separation(mid, falling, high_first=True), 1.6)
        self.assertAlmostEqual(profile.level_separation(mid, rising), 1.6)
        self.assertIsNone(profile.level_separation(mid, rising, high_first=True))
        self.assertIsNone(profile.outward_level(mid, falling, 0.9, 0.25))


if __name__ == "__main__":
    unittest.main()
