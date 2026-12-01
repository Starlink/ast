"""Tests for wcsdiff.py, the AST-against-wcslib differential harness."""

import math
import unittest
from pathlib import Path

import numpy as np

import wcsdiff

ORACLE = """# transform oracle
[wcsconv/inputs/a.head  nin=2 nout=2 dir=forward]
# axes: lon|rad lat|rad
  1 1  0.5 0.25
  2 2  BAD BAD

[wcsconv/inputs/a.head  nin=2 nout=2 dir=inverse]
  0.5 0.25  1 1

[simplify/x.map  nin=1 nout=1 dir=forward]
  1  2

[wcsconv/inputs/b.head  nin=1 nout=1 dir=forward]
  3  4
"""


class TestParse(unittest.TestCase):
    def test_sections_axes_and_bad(self):
        fx = wcsdiff.parse_oracle(ORACLE)
        self.assertEqual(sorted(fx), ["wcsconv/inputs/a.head", "wcsconv/inputs/b.head"])
        a = fx["wcsconv/inputs/a.head"]
        self.assertEqual(a.axes, [("lon", "rad"), ("lat", "rad")])
        self.assertEqual(a.forward.inputs.shape, (2, 2))
        self.assertTrue(np.isnan(a.forward.outputs[1]).all())
        self.assertEqual(a.inverse.outputs.tolist(), [[1.0, 1.0]])
        self.assertIsNone(fx["wcsconv/inputs/b.head"].axes)

    def test_read_cards_pads_truncates_and_skips_blank(self):
        p = Path("/tmp/wcsdiff_cards.head")
        p.write_text("SIMPLE  =                    T\n\n" + "X" * 90 + "\n")
        cards = wcsdiff.read_cards(p)
        self.assertEqual([len(c) for c in cards], [80, 80])
        self.assertEqual(cards[1], "X" * 80)

    def test_native_detection(self):
        self.assertTrue(wcsdiff.is_native(["BEGAST  = 'Begin FrameSet'".ljust(80)]))
        self.assertFalse(wcsdiff.is_native(["CTYPE1  = 'RA---TAN'".ljust(80)]))


class TestClassify(unittest.TestCase):
    def test_precedence_and_thresholds(self):
        r = wcsdiff.Result("x", sky_arcsec=2e-6)
        self.assertEqual(wcsdiff.classify(r, set()), "DIFF")
        r = wcsdiff.Result("x", mask_diff=1)
        self.assertEqual(wcsdiff.classify(r, set()), "MASK")
        r = wcsdiff.Result("x", mask_diff=1, inv_px=1e-2)
        self.assertEqual(wcsdiff.classify(r, set()), "DIFF")
        r = wcsdiff.Result("x", sky_arcsec=5.0)
        self.assertEqual(wcsdiff.classify(r, {"OFFSET"}), "OFFSET")
        self.assertEqual(wcsdiff.classify(r, {"NATIVE", "WCSLIB_REJECT"}), "NATIVE")
        self.assertEqual(wcsdiff.classify(wcsdiff.Result("x"), set()), "AGREE")
        self.assertEqual(wcsdiff.classify(wcsdiff.Result("x", other_rel=1e-8), set()), "DIFF")

    def test_missing_fixture_is_a_class(self):
        fx = wcsdiff.parse_oracle(ORACLE)["wcsconv/inputs/b.head"]
        r = wcsdiff.compare_fixture(fx, Path("/nonexistent"))
        self.assertEqual(r.cls, "MISSING")
        self.assertIn("b.head", r.note)


if __name__ == "__main__":
    unittest.main()
