"""Tests for sunpydiff.py, the comparison of the solar conversions with sunpy."""

import contextlib
import copy
import io
import tempfile
import unittest
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
import sunpydiff
from astropy.io import fits
from astropy.utils import iers
from wcsdiff import load_wcs, parse_oracle, read_cards

ROOT = Path(__file__).resolve().parent / "fixtures"
INPUTS = ROOT / "wcsconv" / "inputs"
ORACLE = ROOT / "oracle" / "conversions.oracle"
NAME = "wcsconv/inputs/solar-sdo-hmi.head@Carrington"


def setUpModule():
    warnings.simplefilter("ignore")
    iers.conf.auto_download = False


class TestObserver(unittest.TestCase):
    def observer(self, name):
        cards = read_cards(INPUTS / name)
        header = fits.Header.fromstring("".join(cards))
        time = sunpydiff.date_of(header)
        return time, sunpydiff.observer_of(header, load_wcs(cards)[0], time)

    def test_date_avg_is_used_before_date_beg(self):
        time, _ = self.observer("solar-dkist-visp.head")
        self.assertEqual(time.isot, "2022-10-24T19:47:33.351")

    def test_observer_far_from_the_earth(self):
        _, observer = self.observer("solar-stereo-hi1.head")
        self.assertGreater(abs(observer.lon.to_value(u.deg)), 90)

    def test_implausible_distance_is_replaced_by_one_au(self):
        _, observer = self.observer("solar-aditya-suit.head")
        self.assertAlmostEqual(observer.radius.to_value(u.au), 1.0, places=12)

    def test_carrington_position_without_distance_is_not_used(self):
        time, observer = self.observer("solar-kcor.head")
        earth = sunpydiff.get_earth(time)
        self.assertLess(observer.separation_3d(earth).to_value(u.km), 1.0)


class TestCompare(unittest.TestCase):
    def setUp(self):
        self.fixture = copy.deepcopy(parse_oracle(ORACLE.read_text())[NAME])

    def compare(self, name=NAME):
        return sunpydiff.compare(name, self.fixture, ROOT)

    def test_agrees(self):
        text, agrees = self.compare()
        self.assertTrue(agrees, text)

    def test_small_error_is_found(self):
        self.fixture.forward.outputs[5, 0] += np.radians(0.02 / 3600)
        self.assertFalse(self.compare()[1])

    def test_missing_position_is_found(self):
        self.fixture.forward.outputs[5] = np.nan
        text, agrees = self.compare()
        self.assertFalse(agrees)
        self.assertIn("1 without a position", text)

    def test_wrong_system_is_found(self):
        self.assertFalse(self.compare(NAME.replace("Carrington", "Stonyhurst"))[1])

    def test_unknown_system_is_not_agreement(self):
        self.assertFalse(self.compare(NAME.replace("Carrington", "GALACTIC"))[1])

    def test_empty_oracle_is_a_failure(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            empty = Path(tmp) / "empty.oracle"
            empty.write_text("# transform oracle\n")
            self.assertEqual(sunpydiff.main(["--oracle", str(empty)]), 1)


if __name__ == "__main__":
    unittest.main()
