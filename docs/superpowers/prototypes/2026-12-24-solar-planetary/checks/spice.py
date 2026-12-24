"""Orientation and shape of the Sun, Mars, Jupiter and Saturn: the prototype against SPICE.

SPICE supplies the rotation (pck00011) and the intersection with the surface (surfpt).
The light time is that of the point on the surface.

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

# Astrometric ICRS RA and Dec (deg) and distance (au) of each body from the centre of the Earth, from JPL Horizons.
ROWS = [
    ("Sun", "1996-07-01", 100.330025825, 23.100080656, 1.01667528320062),
    ("Sun", "2035-01-10", 290.640445335, -22.079103066, 0.98342896704765),
    ("Mars", "1996-07-01", 71.609793248, 22.481953505, 2.32417879199319),
    ("Mars", "2022-10-24", 84.537745613, 23.499130366, 0.65767339899265),
    ("Jupiter", "2010-10-15", 356.315264522, -3.310979217, 4.04045447270954),
    ("Jupiter", "2022-10-24", 0.693045878, -1.423364072, 4.06821761708624),
    ("Saturn", "2022-10-24", 321.125146763, -16.586269248, 9.49937298503862),
    ("Saturn", "2035-01-10", 124.764885968, 19.972706327, 8.11416120901679),
]


def unit(lon, lat):
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


for name, date, ra, dec, au in ROWS:
    et = sp.str2et(date + "T00:00:00")
    dist = au * AU
    radii = sp.bodvrd(name.upper(), "RADII", 3)[1]
    centre = unit(np.radians(ra), np.radians(dec))
    east = np.array([-np.sin(np.radians(ra)), np.cos(np.radians(ra)), 0])
    north = np.cross(centre, east)
    grid = np.linspace(-1.05, 1.05, 21) * radii[0] / dist
    x, y = (z.ravel() for z in np.meshgrid(grid, grid))
    d = centre + x[:, None] * east + y[:, None] * north
    d /= np.linalg.norm(d, axis=1)[:, None]
    sky = np.degrees(np.c_[np.arctan2(d[:, 1], d[:, 0]), np.arcsin(d[:, 2])])
    args = [name, "%.12f" % (et / 86400 + 51544.5), "%.10f" % ra, "%.10f" % dec, "%.3f" % (dist * 1e3)]
    out = subprocess.run([driver, *args], input="\n".join("%.14f %.14f" % tuple(s) for s in sky), capture_output=True, text=True)
    ast = np.array([[float(v) for v in line.split()] for line in out.stdout.splitlines()])

    surface, onsky, graphic, edge = [], [], [], 0
    for i in range(len(d)):
        reach = dist
        point = None
        for _ in range(6):
            m = sp.pxform("J2000", "IAU_" + name.upper(), et - reach / C)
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
        surface.append(np.degrees(np.arccos(min(1, point / r @ mine))))
        onsky.append(np.degrees(np.linalg.norm(np.cross(d[i], m.T @ (r * mine - point))) / dist) * 3600)
        lon, lat, _ = sp.recpgr(name.upper(), list(point), radii[0], (radii[0] - radii[2]) / radii[0])
        dlon = (np.degrees(lon) - ast[i, 2] + 180) % 360 - 180
        graphic.append(max(abs(np.degrees(lat) - ast[i, 3]), abs(dlon) * np.cos(lat)))
    print(
        "%-8s %s: %3d on disc, %d disc-edge disagreements, max %.4f deg on surface, %.5f arcsec on sky, "
        "planetographic %.4f deg, round trip %.2g arcsec"
        % (name, date, len(surface), edge, max(surface), max(onsky), max(graphic), np.nanmax(ast[:, 4]))
    )
