"""Maps of Mars in 13 projections: the prototype against wcslib and astropy.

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
AZIMUTHAL = ("ARC", "AZP", "SIN", "STG", "TAN", "ZEA")
CONIC = ("COD", "COE", "COO")
CYLINDRICAL = ("CAR", "MER", "PCO", "SFL")
worst = [0.0, 0.0]
pixels = np.array([(x, y) for x in range(20, 360, 40) for y in range(10, 180, 20)], float)
for proj in AZIMUTHAL + CONIC + CYLINDRICAL:
    for wcsname in ("Planetocentric (bodycentric)", "Planetographic"):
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
        if out.returncode or not rows:
            print(proj, wcsname, "failed:", out.stderr[:150])
            continue
        ast = np.array([[float(v) for v in row.split()] for row in rows[1:]])
        wcs = WCS(header)
        native = wcs.wcs_pix2world(pixels, 1)
        ok = np.isfinite(native[:, 1])
        dlon = ((ast[ok, 0] - native[ok, 0] + 180) % 360 - 180) * np.cos(np.radians(native[ok, 1]))
        e1 = np.hypot(dlon, ast[ok, 1] - native[ok, 1]).max() * 3600
        frame = wcs_to_celestial_frame(wcs)
        rep = getattr(frame, "representation_type", None) or frame._default_representation
        xyz = rep(native[:, 0] * u.deg, native[:, 1] * u.deg).to_cartesian()
        centric = np.degrees(np.arctan2(xyz.z, np.hypot(xyz.x, xyz.y)).to_value(u.rad))
        e2 = np.abs(ast[ok, 3] - centric[ok]).max() * 3600
        worst = [max(worst[0], e1), max(worst[1], e2)]
        print("%s %-26s %s" % (proj, rows[0], '%.2g" from wcslib, planetocentric latitude %.2g" from astropy' % (e1, e2)))
print("worst: %.2g arcsec from wcslib, %.2g arcsec from astropy" % tuple(worst))
