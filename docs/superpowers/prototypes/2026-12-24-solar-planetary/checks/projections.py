"""Maps of Mars in 13 projections: AST against wcslib (pixel to native) and astropy (native to planetocentric).

astropy takes every planetographic longitude as positive to the east.
AST takes the direction from WCSNAME, and follows the IAU rule, which is west for Mars, if it is not there.
So the planetocentric positions are compared with those of astropy after changing the sign of the longitude in that case.

usage: projections.py DRIVER
"""

import subprocess
import sys
import tempfile
import warnings

import astropy.units as u
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import wcs_to_celestial_frame

warnings.simplefilter("ignore")
LIMIT = 1e-8
AZIMUTHAL = ("ARC", "AZP", "SIN", "STG", "TAN", "ZEA")
CONIC = ("COD", "COE", "COO")
CYLINDRICAL = ("CAR", "MER", "PCO", "SFL")
# WCSNAME, what AST should make of it, and the sign that turns its longitudes into ones to the east.
NAMES = (("Planetocentric (bodycentric)", "BodyFrame/Mars/Centric/East by default, 0 warnings", 1),
         ("Planetographic", "BodyFrame/Mars/Graphic/West by default, 1 warnings", -1),
         ("Planetographic, positive east", "BodyFrame/Mars/Graphic/East, 0 warnings", 1))
pixels = np.array([(x, y) for x in range(20, 360, 40) for y in range(10, 180, 20)], float)


def apart(a, b):
    """Largest distance (arcsec) between two sets of positions (deg)."""
    dlon = ((a[:, 0] - b[:, 0] + 180) % 360 - 180) * np.cos(np.radians(b[:, 1]))
    return np.hypot(dlon, a[:, 1] - b[:, 1]).max() * 3600


worst, points, maps, faults = [0.0, 0.0], 0, 0, 0
for proj in AZIMUTHAL + CONIC + CYLINDRICAL:
    for wcsname, kind, sign in NAMES:
        lat0 = 60.0 if proj in AZIMUTHAL else 45.0 if proj in CONIC else 0.0
        cards = dict(NAXIS=2, NAXIS1=360, NAXIS2=180, CTYPE1="MALN-" + proj, CTYPE2="MALT-" + proj, CUNIT1="deg",
                     CUNIT2="deg", CRPIX1=180.5, CRPIX2=90.5, CRVAL1=40.0, CRVAL2=lat0, CDELT1=0.2, CDELT2=0.2,
                     WCSNAME=wcsname, A_RADIUS=3396190.0, B_RADIUS=3396190.0, C_RADIUS=3376200.0)
        if proj in CONIC:
            cards.update(PV2_1=45.0, PV2_2=10.0)
        if proj == "AZP":
            cards.update(PV2_1=2.0, PV2_2=0.0)
        header = fits.Header()
        for key, value in cards.items():
            header[key] = value
        with tempfile.NamedTemporaryFile("w", suffix=".hdr") as tmp:
            tmp.write(header.tostring(sep="\n", endcard=False, padding=False))
            tmp.flush()
            out = subprocess.run([sys.argv[1], tmp.name], input="\n".join("%g %g" % tuple(p) for p in pixels),
                                 capture_output=True, text=True)
        rows = out.stdout.splitlines()
        if out.stderr or out.returncode or not rows or rows[0] != kind:
            print(proj, wcsname, "FAILED:", rows[:1], out.stderr[:3000])
            faults += 1
            continue
        ast = np.array([[float(v) for v in row.split()] for row in rows[1:]])
        wcs = WCS(header)
        native = wcs.wcs_pix2world(pixels, 1)
        frame = wcs_to_celestial_frame(wcs)
        rep = getattr(frame, "representation_type", None) or frame._default_representation
        xyz = rep(native[:, 0] * u.deg, native[:, 1] * u.deg).to_cartesian()
        centric = np.c_[sign * np.degrees(np.arctan2(xyz.y, xyz.x).to_value(u.rad)),
                        np.degrees(np.arctan2(xyz.z, np.hypot(xyz.x, xyz.y)).to_value(u.rad))]
        ok = np.isfinite(native[:, 1])
        if (ok != np.isfinite(ast[:, 1])).any():
            print(proj, wcsname, "FAILED: undefined at different pixels")
            faults += 1
        ok &= np.isfinite(ast[:, 1])
        e1, e2 = apart(ast[ok, :2], native[ok]), apart(ast[ok, 2:], centric[ok])
        worst, points, maps = [max(worst[0], e1), max(worst[1], e2)], points + ok.sum(), maps + 1
        print("%s %-52s %s" % (proj, rows[0], '%.2g" from wcslib, planetocentric %.2g" from astropy (%d points)'
                               % (e1, e2, ok.sum())))
print("worst of %d maps, %d points: %.2g arcsec from wcslib, %.2g arcsec from astropy" % (maps, points, *worst))
sys.exit(int(faults > 0 or max(worst) > LIMIT))
