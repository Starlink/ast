"""Solar headers: the prototype against wcslib (pixel to native) and sunpy (native to everything else).

usage: solar.py DRIVER HEADER...
"""

import logging
import re
import subprocess
import sys
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import HCRS, EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from sunpy.coordinates import frames, get_earth

warnings.simplefilter("ignore")
logging.disable(logging.CRITICAL)


def find_observer(h, aux, time):
    """Observer in Stonyhurst coordinates, found in the order the prototype uses."""
    stony = frames.HeliographicStonyhurst(obstime=time)
    if aux.dsun_obs and aux.hgln_obs is not None and aux.hglt_obs is not None:
        obs = SkyCoord(aux.hgln_obs * u.deg, aux.hglt_obs * u.deg, aux.dsun_obs * u.m, frame=stony)
        return "HG", obs
    if aux.dsun_obs and aux.crln_obs is not None and aux.hglt_obs is not None:
        carr = frames.HeliographicCarrington(obstime=time, observer="self")
        obs = SkyCoord(aux.crln_obs * u.deg, aux.hglt_obs * u.deg, aux.dsun_obs * u.m, frame=carr)
        return "CR", obs.transform_to(stony)
    if "OBSGEO-X" in h:
        site = EarthLocation.from_geocentric(*(h["OBSGEO-" + c] for c in "XYZ"), unit="m")
        return "GEO", SkyCoord(site.get_itrs(time)).transform_to(stony)
    return "Earth", get_earth(time).transform_to(stony)


def separation(rows, lon, lat):
    """Largest distance (arcsec), number of points bad on one side only, number of good points."""
    a = np.radians(np.array(rows))
    b = np.radians(np.c_[lon, lat])

    def vec(p):
        return np.array([np.cos(p[:, 1]) * np.cos(p[:, 0]), np.cos(p[:, 1]) * np.sin(p[:, 0]), np.sin(p[:, 1])])

    d = np.degrees(2 * np.arcsin(np.linalg.norm(vec(a) - vec(b), axis=0) / 2)) * 3600
    return np.nanmax(d), int((np.isnan(a[:, 0]) != np.isnan(b[:, 0])).sum()), int(np.isfinite(d).sum())


def check(driver, file):
    h = fits.Header.fromstring("\n".join(s[:80] for s in Path(file).read_text(errors="replace").split("\n")), sep="\n")
    ctype = [str(h.get(f"CTYPE{i}", "")) for i in range(1, 6)]
    axes = [i for i, c in enumerate(ctype) if re.match(r"(HPL[NT]|CRL[NT])", c)]
    if len(axes) != 2:
        return "skipped, CTYPE " + ",".join(c for c in ctype if c)[:45]
    date = next((h[k] for k in ("DATE-AVG", "DATE-BEG", "DATE-OBS") if h.get(k)), None)
    if not date:
        return "skipped, no date"
    time = Time(date.rstrip("Z"))
    wcs = WCS(h).celestial
    if wcs.wcs.lng != 0:
        wcs = wcs.swapaxes(0, 1)
    ilon = next(i for i in axes if ctype[i][2:4] == "LN")
    ilat = next(i for i in axes if ctype[i][2:4] == "LT")
    native = "HPC" if ctype[ilon].startswith("HP") else "CR"
    aux = wcs.wcs.aux
    rsun = (aux.rsun_ref or 695700e3) * u.m
    source, obs = find_observer(h, aux, time)
    obs = obs.frame if isinstance(obs, SkyCoord) else obs
    theirs = {
        "HPC": frames.Helioprojective(obstime=time, observer=obs, rsun=rsun),
        "CR": frames.HeliographicCarrington(obstime=time, observer=obs, rsun=rsun),
        "HG": frames.HeliographicStonyhurst(obstime=time, rsun=rsun),
    }

    dist = obs.radius.to_value(u.m)
    x, y = (z.ravel() for z in np.meshgrid(*[np.linspace(-0.9, 0.9, 9)] * 2))
    if native == "HPC":
        disc = np.degrees(np.arcsin(min(1, rsun.to_value(u.m) / dist)))
        lon, lat = x * disc, y * disc
    else:
        lon, lat = wcs.wcs.crval[0] + x * 40, y * 40
    unit = [u.Unit(str(c)) for c in wcs.wcs.cunit]
    pixels = np.array(wcs.wcs_world2pix(np.c_[(lon * u.deg).to_value(unit[0]), (lat * u.deg).to_value(unit[1])], 1))
    pixels = pixels[np.isfinite(pixels).all(1)]
    world = np.array(wcs.wcs_pix2world(pixels, 1))
    lon, lat = (world[:, 0] * unit[0]).to_value(u.deg), (world[:, 1] * unit[1]).to_value(u.deg)

    run = subprocess.run([driver, str(file), str(ilon), str(ilat)], capture_output=True, text=True, timeout=60,
                         input="\n".join("%.12f %.12f" % tuple(p) for p in pixels))
    rows, notes = {}, []
    for line in run.stdout.splitlines():
        if line[0] == "#":
            notes.append(line[2:])
        else:
            name, _, a, b = line.split()
            rows.setdefault(name, []).append((float(a), float(b)))
    if not rows:
        return "AST: " + (run.stderr.strip().splitlines() or notes or ["no result"])[0][:110]

    base = SkyCoord(lon * u.deg, lat * u.deg, frame=theirs[native])
    result = {}
    for name, frame in theirs.items():
        if name not in rows:
            continue
        if name == native:
            result[name] = separation(rows[name], lon, lat)
            continue
        s = base.transform_to(frame)
        a, b = (s.Tx, s.Ty) if name == "HPC" else (s.lon, s.lat)
        a, b = a.to_value(u.deg).copy(), b.to_value(u.deg).copy()
        if name == "HPC":
            a[~s.frame.is_visible()] = np.nan
            b[~s.frame.is_visible()] = np.nan
        result[name] = separation(rows[name], a, b)
    if native == "HPC" and "ICRS" in rows:
        far = SkyCoord(lon * u.deg, lat * u.deg, 200 * u.R_sun, frame=theirs["HPC"])
        d = far.transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)
        d = d - SkyCoord(obs).transform_to(HCRS(obstime=time)).cartesian.xyz.to_value(u.m)[:, None]
        d /= np.linalg.norm(d, axis=0)
        result["ICRS"] = separation(rows["ICRS"], np.degrees(np.arctan2(d[1], d[0])), np.degrees(np.arcsin(d[2])))
    text = "  ".join('%s %.3g" n%d%s' % (k, v[0], v[2], " MASK%d" % v[1] if v[1] else "") for k, v in result.items())
    return "%-5s %-5s %.3f au  %s | %s" % (native, source, dist / 1.495978707e11, text, "; ".join(notes))


for name in sys.argv[2:]:
    try:
        outcome = check(sys.argv[1], name)
    except Exception as err:
        outcome = "%s: %s" % (type(err).__name__, str(err).split("\n")[0][:90])
    print(Path(name).name[:34].ljust(35), outcome, flush=True)
