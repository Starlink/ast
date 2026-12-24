"""Reference values for the permanent tests, from sunpy and SPICE.

usage: anchors.py PCK LSK
"""

import logging
import sys
import warnings

import astropy.units as u
import numpy as np
import spiceypy as sp
from astropy.coordinates import HCRS, EarthLocation, SkyCoord
from astropy.time import Time
from sunpy.coordinates import frames, get_earth

warnings.simplefilter("ignore")
logging.disable(logging.CRITICAL)

# One time, two points on the disc and each way in which a header can give the observer.
# The points are pixels (812.5, 62.5) and (-87.5, 712.5) of a 1 arcsec/pixel HPLN-TAN/HPLT-TAN image centred on (512.5, 512.5).
TIME = Time("2022-10-24T19:47:33")
RSUN = 695700e3 * u.m
TX = np.array([0.0833332746, -0.1666661966]) * u.deg
TY = np.array([-0.1249996695, 0.0555553031]) * u.deg
SITE = (-5466045.256954942, -2404388.737412784, 2242133.887690042)
stony = frames.HeliographicStonyhurst(obstime=TIME)
carrington = frames.HeliographicCarrington(obstime=TIME, observer="self")
OBSERVERS = {
    "none": get_earth(TIME),
    "DSUN_OBS=9.3489464e10 HGLN_OBS=-21.8 HGLT_OBS=3.5": SkyCoord(-21.8 * u.deg, 3.5 * u.deg, 9.3489464e10 * u.m, frame=stony),
    "DSUN_OBS=1.4893e11 CRLN_OBS=120.0 CRLT_OBS=4.9": SkyCoord(120 * u.deg, 4.9 * u.deg, 1.4893e11 * u.m, frame=carrington),
    "OBSGEO-X/Y/Z=%s" % (SITE,): SkyCoord(EarthLocation.from_geocentric(*SITE, unit="m").get_itrs(TIME)),
}
for name, observer in OBSERVERS.items():
    observer = SkyCoord(observer).transform_to(stony)
    print(name)
    print("  observer    %.6f %.6f %.1f" % (observer.lon.wrap_at("180d").deg, observer.lat.deg, observer.radius.to_value(u.m)))
    hpc = frames.Helioprojective(obstime=TIME, observer=observer, rsun=RSUN)
    points = SkyCoord(TX, TY, frame=hpc)
    carr = points.transform_to(frames.HeliographicCarrington(obstime=TIME, observer=observer, rsun=RSUN))
    hgs = points.transform_to(frames.HeliographicStonyhurst(obstime=TIME, rsun=RSUN))
    far = SkyCoord(TX, TY, 200 * u.R_sun, frame=hpc).transform_to(HCRS(obstime=TIME)).cartesian.xyz.to_value(u.m)
    d = far - observer.transform_to(HCRS(obstime=TIME)).cartesian.xyz.to_value(u.m).reshape(3, 1)
    d /= np.linalg.norm(d, axis=0)
    ra, dec = np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2]))
    for i in range(2):
        print("  ICRS        %.6f %.6f" % (ra[i], dec[i]))
        print("  Carrington  %.6f %.6f" % (carr.lon.deg[i], carr.lat.deg[i]))
        print("  Stonyhurst  %.6f %.6f" % (hgs.lon.wrap_at("180d").deg[i], hgs.lat.deg[i]))

# The first point as seen from the Earth at other dates.
for date in ("1996-07-01T00:00:00", "2010-10-15T00:00:00", "2035-01-10T00:00:00", "2050-04-01T00:00:00"):
    time = Time(date)
    earth = get_earth(time)
    hpc = frames.Helioprojective(obstime=time, observer=earth, rsun=RSUN)
    carr = SkyCoord(TX[0], TY[0], frame=hpc).transform_to(frames.HeliographicCarrington(obstime=time, observer=earth, rsun=RSUN))
    d = SkyCoord(TX[0], TY[0], 200 * u.R_sun, frame=hpc).transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)
    d = d - earth.transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)
    print("none, %s UTC (MJD %.9f TDB)" % (date, time.tdb.mjd))
    print("  ICRS        %.6f %.6f" % (np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2] / np.linalg.norm(d)))))
    print("  Carrington  %.6f %.6f" % (carr.lon.deg, carr.lat.deg))

# The points on the Sun seen by the second observer, as the Earth sees them.
second = list(OBSERVERS.values())[1]
seen = SkyCoord(TX, TY, frame=frames.Helioprojective(obstime=TIME, observer=second, rsun=RSUN))
seen = seen.transform_to(frames.Helioprojective(obstime=TIME, observer=get_earth(TIME), rsun=RSUN))
print("Second observer to the first, through the surface (HPC, deg)")
for lon, lat in zip(seen.Tx.deg, seen.Ty.deg):
    print("  %.9f %.9f" % ((lon + 180) % 360 - 180, lat))

# Jupiter seen from the Earth, for the conversion between directions and positions on a flattened body.
AU = 149597870.7
C = 299792.458
sp.furnsh(sys.argv[1])
sp.furnsh(sys.argv[2])


def unit(lon, lat):
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


ra, dec, dist = np.radians(356.315264522), np.radians(-3.310979217), 4.04045447270954 * AU
radii = sp.bodvrd("JUPITER", "RADII", 3)[1]
m = sp.pxform("J2000", "IAU_JUPITER", sp.str2et("2010-10-15T00:00:00") - (dist - radii[0]) / C)
pole_ra, pole_dec = np.arctan2(m[2][1], m[2][0]) % (2 * np.pi), np.arcsin(m[2][2])
node = np.array([-np.sin(pole_ra), np.cos(pole_ra), 0])
w = np.arctan2(-m[1] @ node, m[0] @ node) % (2 * np.pi)
observer = -unit(ra, dec) * dist
print("Jupiter: pole RA, pole Dec, W (rad), observer x, y, z, radii a, c (m)")
print("  " + " ".join("%.15g" % v for v in (pole_ra, pole_dec, w, *(observer * 1e3), radii[0] * 1e3, radii[2] * 1e3)))
for dx, dy in ((0, 0), (0.5, 0.6), (-0.3, -0.8), (0.8, 0.8)):
    a, b = ra + dx * radii[0] / dist / np.cos(dec), dec + dy * radii[0] / dist
    try:
        p = sp.surfpt(m @ observer, m @ unit(a, b), *radii)
        p = np.array(p[0] if isinstance(p, tuple) else p)
        text = "%.10f %.10f deg" % (np.degrees(np.arctan2(p[1], p[0])), np.degrees(np.arcsin(p[2] / np.linalg.norm(p))))
    except Exception:
        text = "no surface"
    print("  %.15g %.15g rad -> %s" % (a, b, text))
for name, a, c in (("Mars", 3396190.0, 3376200.0), ("Jupiter", 71492e3, 66854e3)):
    print("%s: planetographic 45 is planetocentric %.9f" % (name, np.degrees(np.arctan((c / a) ** 2))))
