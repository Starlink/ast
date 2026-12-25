"""Positions on the Sun as seen from the Earth: AST against SPICE.

SPICE supplies the rotation (pck00011) and the intersection with the surface (surfpt).
The light time is that of the point on the surface.
The direction of the Sun is first the one that Horizons gives, which allows for the motion of the Sun about the centre of mass
of the solar system while its light travels, and then the one that AST uses, which does not, like that of sunpy.

usage: spice.py DRIVER PCK LSK
"""

import subprocess
import sys

import numpy as np
import spiceypy as sp

driver, pck, lsk = sys.argv[1:]
sp.furnsh(pck)
sp.furnsh(lsk)
AU = 149597870.7
C = 299792.458

# Date (UTC), and astrometric ICRS RA and Dec (deg) and distance (au) of the Sun from the centre of the Earth, from JPL Horizons.
ROWS = [
    ("1996-07-01", 100.330025825, 23.100080656, 1.01667528320062),
    ("2035-01-10", 290.640445335, -22.079103066, 0.98342896704765),
]


def unit(lon, lat):
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def run(epoch, sky):
    out = subprocess.run([driver, "%.12f" % epoch], input="\n".join("%.17g %.17g" % tuple(s) for s in sky), capture_output=True, text=True)
    print(out.stderr, end="")
    return np.array([[float(v) for v in line.split()] for line in out.stdout.splitlines()])


for date, ra, dec, au in ROWS:
    et = sp.str2et(date + "T00:00:00")
    epoch = et / 86400 + 51544.5
    dist = au * AU
    radii = sp.bodvrd("SUN", "RADII", 3)[1]
    horizons = unit(np.radians(ra), np.radians(dec))
    own = unit(*np.radians(run(epoch, [])[0, :2]))
    print("Sun %s: centre %.4f arcsec from Horizons" % (date, np.degrees(np.linalg.norm(own - horizons)) * 3600))
    for label, centre in (("Horizons", horizons), ("AST", own)):
        east = np.cross([0, 0, 1], centre)
        east /= np.linalg.norm(east)
        north = np.cross(centre, east)
        grid = np.linspace(-1.05, 1.05, 21) * radii[0] / dist
        x, y = (z.ravel() for z in np.meshgrid(grid, grid))
        d = centre + x[:, None] * east + y[:, None] * north
        d /= np.linalg.norm(d, axis=1)[:, None]
        ast = run(epoch, np.degrees(np.c_[np.arctan2(d[:, 1], d[:, 0]), np.arcsin(d[:, 2])]))[1:]
        surface, onsky, edge = [], [], 0
        for i in range(len(d)):
            reach = dist
            for _ in range(6):
                m = sp.pxform("J2000", "IAU_SUN", et - reach / C)
                obs = m @ (-centre * dist)
                try:
                    point = sp.surfpt(obs, m @ d[i], *radii)
                except Exception:
                    point = None
                    break
                point = np.array(point[0] if isinstance(point, tuple) else point)
                reach = np.linalg.norm(point - obs)
            if (point is None) != np.isnan(ast[i, 0]):
                edge += 1
                continue
            if point is None:
                continue
            r = np.linalg.norm(point)
            mine = unit(np.radians(ast[i, 0]), np.radians(ast[i, 1]))
            surface.append(np.degrees(np.linalg.norm(point / r - mine)))
            onsky.append(np.degrees(np.linalg.norm(np.cross(d[i], m.T @ (r * mine - point))) / dist) * 3600)
        print("   Sun where %-8s puts it: %d of %d on the disc, %d undefined in AST or SPICE only, at most %.5f deg on the surface, "
              "%.5f arcsec in the image, there and back %.2g arcsec"
              % (label, len(surface), len(d), edge, max(surface), max(onsky), np.nanmax(ast[:, 2])))
