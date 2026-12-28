#!/usr/bin/env python3
"""Cross-validate AST's conversions between solar coordinate systems with sunpy.

AST's side of the comparison is ``conversions.oracle``, which records what this
library gives when the pixels of a FITS header are converted to a coordinate
system other than the one that the header describes.  Nothing in this script's
side comes from AST: astropy's wcslib wrapper finds the coordinates that the
header describes, and sunpy converts them, for an observer and a date that are
found here from the keywords.  The rules for these are the ones that AST
documents, because sunpy's own differ in places: for instance, it takes the date
from DATE-OBS before DATE-AVG.

Each section must agree to within a limit, and AST and sunpy must agree about
which pixels have no position.

Dependencies: Python 3.12, numpy, astropy, sunpy.  Command::

    sunpydiff.py [--root DIR] [--oracle FILE]
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

# An isolated interpreter does not look in the directory of the script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

import astropy.units as u
import numpy as np
from astropy.coordinates import HCRS, EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from sunpy.coordinates import frames, get_earth
from wcsdiff import Fixture, load_wcs, parse_oracle, read_cards, sky_sep_arcsec

# The coordinate systems that can be compared, and the largest difference allowed
# (arcsec).  It has to allow for the rotation of the Sun, which the IAU gives in
# TDB: AST uses that, but sunpy uses TT, which makes a difference of 0.001 arcsec.
SYSTEMS = ("ICRS", "HPC", "HPR", "Carrington", "Stonyhurst")
LIMIT = 0.005

# A section must have at least this many positions that can be compared.
MIN_POINTS = 10

# The system of the axes that a header describes, from the start of its CTYPE.
NATIVE = {"HPLN": "HPC", "CRLN": "Carrington"}

RSUN = 695700e3 * u.m


def date_of(header: fits.Header) -> Time:
    """Date of observation, from the first keyword present in AST's order."""
    scale = str(header.get("TIMESYS", "UTC")).strip().lower()
    for key in ("MJD-AVG", "DATE-AVG", "MJD-BEG", "DATE-BEG", "MJD-OBS", "DATE-OBS"):
        value = header.get(key)
        if value not in (None, ""):
            if key.startswith("MJD"):
                return Time(value, format="mjd", scale=scale)
            return Time(value.rstrip("Z"), scale=scale)
    raise ValueError("the header has no date")


def observer_of(header: fits.Header, wcs: WCS, time: Time) -> SkyCoord:
    """Position of the observer in Stonyhurst coordinates, by AST's rules.

    A distance that puts the observer inside the Sun is ignored.  Without one, a
    Stonyhurst position is taken to be at 1 au and a Carrington one is not used.
    """
    stonyhurst = frames.HeliographicStonyhurst(obstime=time)
    aux = wcs.wcs.aux
    distance = aux.dsun_obs
    if distance is not None and distance * u.m < RSUN:
        distance = None
    if aux.hglt_obs is not None:
        if aux.hgln_obs is not None:
            place = (aux.hgln_obs * u.deg, aux.hglt_obs * u.deg, 1 * u.au if distance is None else distance * u.m)
            return SkyCoord(*place, frame=stonyhurst)
        if aux.crln_obs is not None and distance is not None:
            carrington = frames.HeliographicCarrington(obstime=time, observer="self")
            place = (aux.crln_obs * u.deg, aux.hglt_obs * u.deg, distance * u.m)
            return SkyCoord(*place, frame=carrington).transform_to(stonyhurst)
    if "OBSGEO-X" in header:
        site = EarthLocation.from_geocentric(*(header["OBSGEO-" + c] for c in "XYZ"), unit="m")
        return SkyCoord(site.get_itrs(time)).transform_to(stonyhurst)
    return SkyCoord(get_earth(time)).transform_to(stonyhurst)


def directions(points: SkyCoord, observer: SkyCoord, time: Time) -> np.ndarray:
    """ICRS longitude and latitude (deg) of points in space, seen by the observer."""
    frame = HCRS(obstime=time)
    offset = points.transform_to(frame).cartesian - observer.transform_to(frame).cartesian
    x, y, z = offset.xyz.to_value(u.m)
    return np.degrees([np.arctan2(y, x), np.arctan2(z, np.hypot(x, y))])


def convert(lonlat: np.ndarray, native: str, system: str, observer: SkyCoord, time: Time, rsun: u.Quantity) -> np.ndarray:
    """Convert longitudes and latitudes (deg, 2 by N) between two systems.

    A position that does not exist in the second system is NaN.
    """
    known = {
        "HPC": frames.Helioprojective(observer=observer.frame, obstime=time, rsun=rsun),
        "HPR": frames.HelioprojectiveRadial(observer=observer.frame, obstime=time, rsun=rsun),
        "Carrington": frames.HeliographicCarrington(observer=observer.frame, obstime=time, rsun=rsun),
        "Stonyhurst": frames.HeliographicStonyhurst(obstime=time, rsun=rsun),
    }
    on_sky = ("HPC", "HPR", "ICRS")
    if native in on_sky and system in on_sky:
        # A direction has no distance, so use any that is the same for all.
        points = SkyCoord(*(lonlat * u.deg), 5 * u.au, frame=known[native])
    else:
        points = SkyCoord(*(lonlat * u.deg), frame=known[native])

    if system == "ICRS":
        result = directions(points, observer, time)
    else:
        found = points.transform_to(known[system]).spherical
        result = np.array([found.lon.to_value(u.deg), found.lat.to_value(u.deg)])
    if native not in on_sky and system in on_sky:
        # The observer cannot see the far side of the Sun.
        result[:, ~points.transform_to(known["HPC"]).is_visible()] = np.nan
    return result


def compare(name: str, fixture: Fixture, root: Path) -> tuple[str, bool]:
    """Compare a section.  Returns a line that describes it, and whether it agrees."""
    path, _, system = name.partition("@")
    section = fixture.forward
    if section is None:
        return f"{name}: no forward section", False
    if [kind for kind, _ in fixture.axes or []] != ["lon", "lat"]:
        return f"{name}: the axes are not a longitude and a latitude", False
    cards = read_cards(root / path)
    wcs, reason, _ = load_wcs(cards)
    if wcs is None:
        return f"{name}: rejected by wcslib: {reason}", False
    header = fits.Header.fromstring("".join(cards))
    lng, lat = wcs.wcs.lng, wcs.wcs.lat
    native = NATIVE.get(wcs.wcs.ctype[lng][:4]) if lng >= 0 else None
    if native is None or system not in SYSTEMS:
        return f"{name}: this script does not know the systems", False

    time = date_of(header)
    observer = observer_of(header, wcs, time)
    # AST does not use a radius that is far from that of the photosphere.
    radius = wcs.wcs.aux.rsun_ref
    rsun = radius * u.m if radius and abs(radius * u.m / RSUN - 1) < 0.05 else RSUN
    world = wcs.wcs_pix2world(section.inputs, 1)[:, [lng, lat]].T
    want = convert(world, native, system, observer, time, rsun)
    got = np.degrees(section.outputs.T)

    good = np.isfinite(got).all(axis=0), np.isfinite(want).all(axis=0)
    both = good[0] & good[1]
    differ = int((good[0] != good[1]).sum())
    count = int(both.sum())
    worst = float(sky_sep_arcsec(*np.radians(got[:, both]), *np.radians(want[:, both])).max()) if count else np.nan
    agrees = differ == 0 and count >= MIN_POINTS and worst <= LIMIT
    text = f"{name}: {worst:.2g} arcsec at {count} of {len(both)} points"
    if differ:
        text += f", {differ} without a position in AST or sunpy only"
    if count < MIN_POINTS:
        text += f", fewer than {MIN_POINTS}"
    return text + ("" if agrees else "  DIFFERS"), agrees


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    default_root = Path(__file__).resolve().parent / "fixtures"
    parser.add_argument("--root", type=Path, default=default_root, help="fixture root")
    parser.add_argument("--oracle", type=Path, help="conversions.oracle (default: <root>/oracle/conversions.oracle)")
    args = parser.parse_args(argv)
    fixtures = parse_oracle((args.oracle or args.root / "oracle" / "conversions.oracle").read_text())

    # The dates are all covered by the tables that come with astropy.
    with warnings.catch_warnings(), iers.conf.set_temp("auto_download", False):
        warnings.simplefilter("ignore")
        results = [compare(name, fixtures[name], args.root) for name in sorted(fixtures)]
    for text, _ in results:
        print(text)
    agreed = sum(ok for _, ok in results)
    print(f"summary: {agreed} of {len(results)} conversions agree")
    return 0 if results and agreed == len(results) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
