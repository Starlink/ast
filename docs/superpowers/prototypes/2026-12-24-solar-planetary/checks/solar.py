"""Solar headers: AST against wcslib (pixel to native) and sunpy (native to everything else).

For each header this compares, in arcseconds,

- the native coordinates of 81 pixels in a grid over the disc of the Sun, and of 81 in a grid over the image, with wcslib;
- the other systems, and ICRS, at the same pixels with sunpy;
- the alternate RA/Dec description of the header, if there is one, with wcslib and with the primary description converted to ICRS;
- the header that AST writes, read by wcslib, with the original: the pixel at each of these positions, and the observer.

usage: solar.py DRIVER HEADER...
"""

import logging
import re
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import HCRS, EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.wcs.utils import wcs_to_celestial_frame
from sunpy.coordinates import frames, get_earth

warnings.simplefilter("ignore")
logging.disable(logging.CRITICAL)

RSUN = 695700e3
AU = 1.495978707e11
SYSTEMS = ("HPC", "CR", "HG", "ICRS")
# The largest differences allowed: arcsec, pixels, and the distance between two observers over that from the Sun.
LIMITS = {"wcslib": 1e-7, "ICRS": 0.005, "HPC": 0.005, "CR": 0.2, "HG": 0.2, "pixel": 1e-6, "observer": 1e-9,
          "observer (CR)": np.radians(0.2 / 3600)}


def read(file):
    text = Path(file).read_text(errors="replace")
    return fits.Header.fromstring("\n".join(s[:80] for s in text.split("\n")), sep="\n")


def date_of(h):
    """Time of observation, from the first keyword present in the order that AST uses."""
    for key in ("MJD-AVG", "DATE-AVG", "MJD-BEG", "DATE-BEG", "MJD-OBS", "DATE-OBS"):
        if h.get(key) not in (None, ""):
            return Time(h[key], format="mjd") if key[0] == "M" else Time(h[key].rstrip("Z"))
    return None


def celestial(h, key=" "):
    """WCS of the longitude and latitude axes, in that order, and the indices of these axes."""
    full = WCS(h, key=key)
    ilon, ilat = full.wcs.lng, full.wcs.lat
    wcs = full.celestial
    return wcs if wcs.wcs.lng == 0 else wcs.swapaxes(0, 1), ilon, ilat


def find_observer(h, aux, time):
    """Observer in Stonyhurst coordinates, found from the keywords by the rules that AST uses."""
    stony = frames.HeliographicStonyhurst(obstime=time)
    dist = aux.dsun_obs if aux.dsun_obs and aux.dsun_obs >= RSUN else None
    lat = aux.hglt_obs
    if aux.hgln_obs is not None and lat is not None:
        return "HG", SkyCoord(aux.hgln_obs * u.deg, lat * u.deg, (dist or AU) * u.m, frame=stony)
    if dist and aux.crln_obs is not None and lat is not None:
        carr = frames.HeliographicCarrington(obstime=time, observer="self")
        return "CR", SkyCoord(aux.crln_obs * u.deg, lat * u.deg, dist * u.m, frame=carr).transform_to(stony)
    if "OBSGEO-X" in h:
        site = EarthLocation.from_geocentric(*(h["OBSGEO-" + c] for c in "XYZ"), unit="m")
        return "GEO", SkyCoord(site.get_itrs(time)).transform_to(stony)
    return "Earth", SkyCoord(get_earth(time)).transform_to(stony)


def xyz(observer):
    """Position of an observer in metres."""
    return observer.cartesian.xyz.to_value(u.m)


def separation(a, b):
    """Largest distance (arcsec) between two sets of positions (deg), number of points bad on one side only, number compared."""
    a, b = np.radians(np.array(a)), np.radians(np.array(b))

    def vec(p):
        return np.array([np.cos(p[:, 1]) * np.cos(p[:, 0]), np.cos(p[:, 1]) * np.sin(p[:, 0]), np.sin(p[:, 1])])

    d = np.degrees(2 * np.arcsin(np.linalg.norm(vec(a) - vec(b), axis=0) / 2)) * 3600
    ok = np.isfinite(d)
    return d[ok].max() if ok.any() else np.nan, int((np.isnan(a[:, 0]) != np.isnan(b[:, 0])).sum()), int(ok.sum())


def directions(coord, observer, time):
    """ICRS directions (deg) from the observer to points in space."""
    d = coord.transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)
    d = d - observer.transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)[:, None]
    d /= np.linalg.norm(d, axis=0)
    return np.degrees(np.c_[np.arctan2(d[1], d[0]), np.arcsin(d[2])])


def expected(native, lonlat, theirs, observer, time):
    """Positions that sunpy gives in each system (deg), from native ones."""
    result = {}
    base = SkyCoord(lonlat * u.deg, frame=theirs[native])
    for name, frame in theirs.items():
        if name == native:
            result[name] = lonlat
            continue
        s = base.transform_to(frame)
        lon, lat = (s.Tx, s.Ty) if name == "HPC" else (s.lon, s.lat)
        result[name] = np.c_[lon.to_value(u.deg), lat.to_value(u.deg)]
        if name == "HPC":
            hidden = ~s.frame.is_visible()
            result["ICRS"] = directions(s, observer, time)
            result[name][hidden] = result["ICRS"][hidden] = np.nan
    if native == "HPC":
        # A direction has no distance, so use points far beyond the Sun as well as in front of it.
        far = SkyCoord(lonlat[:, 0] * u.deg, lonlat[:, 1] * u.deg, 5 * u.AU, frame=theirs["HPC"])
        result["ICRS"] = directions(far, observer, time)
    return result


def grids(h, native, wcs, ilon, ilat, disc):
    """Pixels on the disc of the Sun and over the image."""
    x, y = (z.ravel() for z in np.meshgrid(*[np.linspace(-0.9, 0.9, 9)] * 2))
    if native == "HPC":
        lonlat = np.c_[x, y] * disc
    else:
        lonlat = np.c_[wcs.wcs.crval[0] + x * 40, y * 40]
    size = [h["NAXIS%d" % (i + 1)] for i in (ilon, ilat)]
    x, y = (z.ravel() for z in np.meshgrid(*[np.linspace(1, n, 9) for n in size]))
    return np.array(wcs.wcs_world2pix(lonlat, 1)), np.c_[x, y]


def check(driver, file):
    """Lines of text for one header, and values as (check, name of the header, value, number of points)."""
    h, name = read(file), Path(file).name[:34]
    lines, values = [], []

    def record(what, value, bad, n, limit):
        over = not value <= LIMITS[limit]
        values.append((what, name, value, n, bad, over))
        return "%s %.3g (%d)%s%s" % (what, value, n, ", %d MASKED" % bad if bad else "", " OVER" if over else "")

    def run(ilon, ilat, pixels, new, same):
        text = "\n".join("%.17g %.17g" % tuple(p) for p in pixels)
        out = subprocess.run([driver, str(file), str(ilon), str(ilat), new, same], capture_output=True, text=True, input=text)
        lines.extend("  stderr: " + s for s in out.stderr.splitlines()[:40])
        if out.returncode:
            lines.append("  driver returned %d" % out.returncode)
        rows = {}
        for line in out.stdout.splitlines():
            if line.startswith("# read") or line.startswith("# warning") or line.startswith("# no conv"):
                lines.append("  AST: " + line[2:])
            elif line.startswith("# roundtrip"):
                _, _, what, value, n = line.split()
                lines.append("  " + record("there and back " + what, float(value), 0, int(n), "pixel") + " pixels")
            elif line[0] != "#":
                what, _, a, b = line.split()
                rows.setdefault(what, []).append((float(a), float(b)))
        return {k: np.array(v) for k, v in rows.items()}

    with tempfile.TemporaryDirectory() as tmp:
        new, same = tmp + "/new.hdr", tmp + "/same.hdr"
        ctype = [str(h.get("CTYPE%d" % i, "")) for i in range(1, 6)]
        time = date_of(h) if sum(bool(re.match("(HPL|CRL)[NT]", c)) for c in ctype) == 2 else None
        why = None
        try:
            wcs, ilon, ilat = celestial(h)
        except Exception as err:
            why = "wcslib: " + " ".join(str(err).split("\n")[-1].split() or [type(err).__name__])
        if not any(re.match("(HPL|CRL)[NT]", c) for c in ctype):
            why = "the axes are " + ", ".join(repr(c) for c in ctype[:2])
        elif not why and not time:
            why = "no date"
        if why:
            run(-1, -1, [], new, same)
            return ["%s not compared: %s" % (name, why)] + lines, values

        native = "HPC" if ctype[ilon].startswith("HP") else "CR"
        aux = wcs.wcs.aux
        rsun = (aux.rsun_ref if aux.rsun_ref and abs(aux.rsun_ref / RSUN - 1) < 0.05 else RSUN) * u.m
        source, obs = find_observer(h, aux, time)
        theirs = {
            "HPC": frames.Helioprojective(obstime=time, observer=obs.frame, rsun=rsun),
            "CR": frames.HeliographicCarrington(obstime=time, observer=obs.frame, rsun=rsun),
            "HG": frames.HeliographicStonyhurst(obstime=time, rsun=rsun),
        }
        dist = obs.radius.to_value(u.m)

        # Does sunpy itself take the same observer and date from the header?
        frame = wcs_to_celestial_frame(wcs)
        if getattr(frame, "observer", None) is None or isinstance(frame.observer, str):
            own = "none"
        else:
            seen = frame.observer.transform_to(frames.HeliographicStonyhurst(obstime=time))
            own = "%.1g of the distance away" % (np.linalg.norm(xyz(seen) - xyz(obs)) / dist)
        own += ", date %.3g s later" % ((frame.obstime - time).to_value(u.s))
        lines.insert(0, "%s %s, observer %s at %.3f au; sunpy's own: %s" % (name, native, source, dist / AU, own))

        sets = grids(h, native, wcs, ilon, ilat, np.degrees(np.arcsin(rsun.to_value(u.m) / dist)))
        pixels = np.concatenate(sets)
        # wcslib has converted all angles to degrees.
        lonlat = np.array(wcs.wcs_pix2world(pixels, 1))
        rows = run(ilon, ilat, pixels, new, same)
        want = expected(native, lonlat, theirs, obs, time)
        for label, part in (("disc ", slice(0, 81)), ("image", slice(81, 162))):
            text = []
            for what in SYSTEMS:
                if what not in rows:
                    text.append(what + " MISSING")
                    continue
                limit = "wcslib" if what == native else what
                kind = "%s %s, %s" % (native, "against wcslib" if what == native else "to %s against sunpy" % what, label.strip())
                value, bad, n = separation(rows[what][part], want[what][part])
                if n or bad:
                    text.append(record(kind, value, bad, n, limit))
                else:
                    text.append("%s: no point on the disc" % kind)
            lines.append("  " + "; ".join(text))

        # The alternate description of the header.
        if "ALT" in rows:
            alt, alon, alat = celestial(h, "A")
            where = pixels if (alon, alat) == (ilon, ilat) else pixels[:, ::-1]
            radec = np.array(alt.wcs_pix2world(where, 1))
            lines.append("  alternate %s: %.3g arcsec from wcslib (%d)" % ((h["CTYPE1A"],) + separation(rows["ALT"], radec)[::2]))
            for label, part in (("disc", slice(0, 81)), ("image", slice(81, 162))):
                ast = [separation(rows["ICRS"][i:i + 1], radec[i:i + 1])[0] for i in range(*part.indices(162))]
                sun = [separation(want["ICRS"][i:i + 1], radec[i:i + 1])[0] for i in range(*part.indices(162))]
                lines.append("  alternate to primary in ICRS, %-5s: AST %.4f to %.4f, sunpy %.4f to %.4f arcsec (%d)"
                             % (label, min(ast), max(ast), min(sun), max(sun), len(ast)))

        # What AST writes.
        for label, file2 in (("new", new), ("old", same)):
            h2 = read(file2)
            wcs2, ilon2, ilat2 = celestial(h2)
            # AST may exchange the two world axes, and wcslib gives the pixel axes in the same order as these.
            if {ilon2, ilat2} != {ilon, ilat}:
                raise ValueError("the written header uses other pixel axes")
            back = np.array(wcs2.wcs_world2pix(lonlat, 1))
            back = back if ilon2 == ilon else back[:, ::-1]
            d = np.hypot(*(back - pixels).T)
            text = [record("written header, pixels", np.nanmax(d), int(np.isnan(d).sum()), int(np.isfinite(d).sum()), "pixel")]
            time2 = date_of(h2)
            source2, obs2 = find_observer(h2, wcs2.wcs.aux, time2)
            # A Carrington position is written as a Stonyhurst one, which depends on where each of them puts the solar meridian.
            kind = "observer (CR)" if source == "CR" and source2 == "HG" else "observer"
            delta = np.linalg.norm(xyz(obs2) - xyz(obs)) / dist
            text.append(record("written header, observer from %s to %s" % (source, source2), delta, 0, 1, kind))
            text.append("RSUN_REF %s to %s, date %.2g s" % (aux.rsun_ref, wcs2.wcs.aux.rsun_ref, (time2 - time).to_value(u.s)))
            lines.append("  %s FitsChan: %s" % (label, "; ".join(text)))
    return lines, values


def safe(driver, file):
    try:
        return check(driver, file)
    except Exception as err:
        import traceback
        where = traceback.extract_tb(err.__traceback__)[-1]
        return ["%s FAILED, line %d, %s: %s" % (Path(file).name[:34], where.lineno, type(err).__name__, str(err)[:200])], [
            ("failures", Path(file).name[:34], np.inf, 0, 0, True)]


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as pool:
        results = list(pool.map(partial(safe, sys.argv[1]), sorted(sys.argv[2:])))
    everything = [v for r in results for v in r[1]]
    for r in results:
        print("\n".join(r[0]))
    print("\nlargest differences (arcsec, pixels, or parts of the distance from the Sun):")
    for what in sorted({v[0] for v in everything}):
        mine = [v for v in everything if v[0] == what]
        worst = max(mine, key=lambda v: v[2])
        print("  %-46s %9.3g  %2d headers, %4d points, %d bad on one side only, worst %s%s"
              % (what, worst[2], len({v[1] for v in mine}), sum(v[3] for v in mine), sum(v[4] for v in mine), worst[1],
                 "  OVER THE LIMIT" if any(v[5] for v in mine) else ""))
    print("%d headers read, %d compared" % (len(results), len({v[1] for v in everything})))
    sys.exit(int(any(v[5] or v[4] for v in everything)))
