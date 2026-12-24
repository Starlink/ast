"""A Solar Orbiter image converted to an Earth-based image of the same time: the prototype against sunpy.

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
lon, lat = theirs.Tx.to_value(u.deg), theirs.Ty.to_value(u.deg)


def apart(columns):
    return np.hypot((columns[:, 0] - lon + 180) % 360 - 180, columns[:, 1] - lat) * 3600


surface = apart(rows[:, 2:])
direction = apart(rows[:, :2])
ok = np.isfinite(surface) & theirs.frame.is_visible()
print("observers %.1f deg apart, %d points visible to both" % (abs(h["HGLN_OBS"]), ok.sum()))
print("through the surface: at most %.4g arcsec from sunpy" % surface[ok].max())
print("as directions: %.4g to %.4g arcsec from sunpy" % (direction[ok].min(), direction[ok].max()))
print("\n".join(line for line in lines if line[0] == "#"))
