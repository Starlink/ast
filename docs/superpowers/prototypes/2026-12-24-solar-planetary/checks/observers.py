"""A Solar Orbiter image converted to an Earth-based image of the same time: AST against sunpy.

The light that reaches the two observers left the Sun at different times.
AST follows a feature as the Sun rotates between these, and sunpy keeps the same point in space.
So sunpy is also made to do what AST does, by carrying the Carrington coordinates of each point from one observer to the other.

usage: observers.py DRIVER HEADERS
"""

import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from sunpy.coordinates import frames, get_earth

warnings.simplefilter("ignore")
source = next(Path(sys.argv[2]).glob("solo_LL02*"))
h = fits.Header.fromstring(source.read_text(errors="replace"), sep="\n")
time = Time(h["DATE-AVG"] if "DATE-AVG" in h else h["DATE-OBS"])
earth = get_earth(time)
rsun = h["RSUN_REF"]
cards = {"DATE-AVG": time.isot, "NAXIS": 2, "NAXIS1": 2048, "NAXIS2": 2048, "CTYPE1": "HPLN-TAN", "CTYPE2": "HPLT-TAN",
         "CUNIT1": "arcsec", "CUNIT2": "arcsec", "CRPIX1": 1024.5, "CRPIX2": 1024.5, "CRVAL1": 0.0, "CRVAL2": 0.0,
         "CDELT1": 1.0, "CDELT2": 1.0, "DSUN_OBS": earth.radius.to_value(u.m), "HGLN_OBS": 0.0,
         "HGLT_OBS": earth.lat.to_value(u.deg), "RSUN_REF": rsun}
g = fits.Header()
for key, value in cards.items():
    g[key] = value

observer = SkyCoord(h["HGLN_OBS"] * u.deg, h["HGLT_OBS"] * u.deg, h["DSUN_OBS"] * u.m,
                    frame=frames.HeliographicStonyhurst(obstime=time))
grid = np.linspace(-0.9, 0.9, 9) * np.degrees(np.arcsin(rsun / h["DSUN_OBS"]))
x, y = (z.ravel() * u.deg for z in np.meshgrid(grid, grid))
wcs = WCS(h).celestial
units = [u.Unit(str(c)) for c in wcs.wcs.cunit]
pixels = wcs.wcs_world2pix(np.c_[x.to_value(units[0]), y.to_value(units[1])], 1)
with tempfile.NamedTemporaryFile("w", suffix=".hdr") as tmp:
    tmp.write(g.tostring(sep="\n", endcard=False, padding=False))
    tmp.flush()
    out = subprocess.run([sys.argv[1], str(source), tmp.name], input="\n".join("%.12f %.12f" % tuple(p) for p in pixels),
                         capture_output=True, text=True)
lines = out.stdout.splitlines()
rows = np.array([[float(v) for v in line.split()] for line in lines if line[0] != "#"])
theirs = SkyCoord(x, y, frame=frames.Helioprojective(obstime=time, observer=observer, rsun=rsun * u.m)).transform_to(
    frames.Helioprojective(obstime=time, observer=earth, rsun=rsun * u.m))
carrington = SkyCoord(x, y, frame=frames.Helioprojective(obstime=time, observer=observer, rsun=rsun * u.m)).transform_to(
    frames.HeliographicCarrington(obstime=time, observer=observer, rsun=rsun * u.m))
rotated = SkyCoord(carrington.lon, carrington.lat, frame=frames.HeliographicCarrington(
    obstime=time, observer=earth, rsun=rsun * u.m)).transform_to(frames.Helioprojective(obstime=time, observer=earth, rsun=rsun * u.m))


def apart(columns, other):
    lon, lat = other.Tx.to_value(u.deg), other.Ty.to_value(u.deg)
    return np.hypot((columns[:, 0] - lon + 180) % 360 - 180, columns[:, 1] - lat) * 3600


surface = apart(rows[:, 2:], theirs)
visible = np.isfinite(theirs.Tx.to_value(u.deg)) & theirs.frame.is_visible()
ok = np.isfinite(surface) & visible
print("observers %.1f deg apart, light time %.1f s different" % (abs(h["HGLN_OBS"]), (earth.radius.to_value(u.m) - h["DSUN_OBS"]) / 299792458))
print("%d points, %d visible to both observers, %d undefined in AST or sunpy only" % (len(x), ok.sum(), (np.isfinite(surface) != visible).sum()))
print("through the surface: at most %.4g arcsec from sunpy" % surface[ok].max())
print("the same with the rotation of the Sun added to sunpy: at most %.4g arcsec" % apart(rows[:, 2:], rotated)[ok].max())
print("aligned in HPC, the default: %.4g to %.4g arcsec from sunpy" % (apart(rows[:, :2], theirs)[ok].min(), apart(rows[:, :2], theirs)[ok].max()))
print("\n".join(line for line in lines if line[0] == "#"))
print(out.stderr, end="")
sys.exit(int(bool(out.stderr) or surface[ok].max() > 0.6))
