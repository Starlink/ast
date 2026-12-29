# The position of a spacecraft in OBSGEO is treated as a site on the rotating Earth

**Status:** open
**Date:** 28 December 2026
**Affects:** `src/fitschan.c` (`WcsSkyFrame`, `WcsSpectral`), `src/specmap.c` (`TopoVel`, `Rverot`) and `src/timeframe.c`, for headers from observatories in space.

## Summary

`FitsChan` converts `OBSGEO-X`, `OBSGEO-Y` and `OBSGEO-Z` to `ObsLon`, `ObsLat` and `ObsAlt`, whatever the distance from the Earth.
These attributes describe a site that rotates with the Earth once a day.
For JWST, 1.5 million km away, the site has a speed of up to about 110 km/s, and a conversion to or from the topocentric standard of rest is wrong by tens of km/s.
No warning is given.

For a satellite in low orbit the error goes the other way: the orbital speed of about 7.6 km/s is left out.

This is not new, and does not come from the work on solar coordinates.
Plain master gives the same numbers.

Nothing is wrong if the standard of rest is not changed to or from `Topocentric`.
JWST spectra are stored with `SPECSYS = 'BARYCENT'`, so reading and using them as they are is safe.

## Reproducer

An observer at the JWST distance, in a header with a barycentric wavelength axis:

```c
#include "ast.h"
#include <stdio.h>

int main( void ) {
   const char *cards[] = {
      "CTYPE1  = 'RA---TAN'", "CTYPE2  = 'DEC--TAN'", "CTYPE3  = 'WAVE'",
      "CRVAL1  = 80.0", "CRVAL2  = -10.0", "CRVAL3  = 2.0E-6",
      "CRPIX1  = 1.0", "CRPIX2  = 1.0", "CRPIX3  = 1.0",
      "CDELT1  = -1.0E-5", "CDELT2  = 1.0E-5", "CDELT3  = 1.0E-10",
      "CUNIT3  = 'm'", "RADESYS = 'ICRS'", "SPECSYS = 'BARYCENT'",
      "MJD-AVG = 60000.25", "OBSGEO-X= -1.2E9", "OBSGEO-Y= 8.0E8",
      "OBSGEO-Z= 4.0E8" };
   double in[ 3 ] = { 80.0*AST__DD2R, -10.0*AST__DD2R, 2.0E-6 }, out[ 3 ];
   int i, status = 0;
   AstFitsChan *fc;
   AstFrame *bary, *topo;
   astWatch( &status );
   fc = astFitsChan( NULL, NULL, " " );
   for( i = 0; i < 19; i++ ) astPutFits( fc, cards[ i ], 0 );
   astClear( fc, "Card" );
   bary = astGetFrame( (AstFrameSet *) astRead( fc ), AST__CURRENT );
   topo = astCopy( bary );
   astSet( topo, "StdOfRest(3)=Topocentric" );
   astTranN( astConvert( bary, topo, " " ), 1, 3, 1, in, 1, 3, 1, out );
   printf( "ObsAlt %s m, %.3f km/s\n", astGetC( bary, "ObsAlt" ),
           299792.458*( out[ 2 ]/in[ 2 ] - 1.0 ) );
   return status;
}
```

It prints `ObsAlt 1490286342.8492115 m, -53.357 km/s`.

The same calculation for other positions, giving the topocentric velocity of a line that is at rest relative to the barycentre:

| `OBSGEO-X`, `-Y`, `-Z` (m) | AST | Relative to no `OBSGEO` | What it should be, relative to the centre of the Earth |
| --- | --- | --- | --- |
| none | 24.727 km/s | – | – |
| Maunakea | 24.677 km/s | −0.049 km/s | the same |
| 4.5E6, 4.5E6, 2.7E6 (6900 km from the centre, like Hubble) | 24.379 km/s | −0.347 km/s | up to ±7.6 km/s, depending on where it is in its orbit |
| −1.2E9, 8.0E8, 4.0E8 (like JWST) | −53.357 km/s | −78.083 km/s | less than about 1 km/s |

The positions are made up, but have realistic distances.

Time scales are hardly affected.
Changing `ObsAlt` of a TimeFrame from 0 to 1.5E9 m changes TDB − TT by 45 µs.

astropy 8.1 has the same fault.
It gives 53.698 km/s for the conversion from topocentric to barycentric at the JWST-like position.
`astropy/wcs/wcsapi/fitswcs.py` has a comment that says it is still to be decided what to do about an observer on a spacecraft far from the Earth.

## What the standard and the observatories say

**FITS 4.0** defines `OBSGEO-X`, `OBSGEO-Y` and `OBSGEO-Z` (section 8.4.1) as the location "with respect to a standard, geocentric terrestrial reference frame", in metres, at `MJD-AVG` or `DATE-AVG`.
Section 9.2.3 calls them ITRS coordinates.
The axes rotate with the Earth, but the standard does not say that the observer does.
There is no keyword for the velocity of the observer.
Section 9.2.3 also allows two other ways to give the position:

- `OBSGEO-B`, `OBSGEO-L` and `OBSGEO-H`: geodetic latitude, longitude and height;
- `OBSORBIT`: the name of a file that holds the orbit.

`TREFPOS` says where the times are valid, so `TREFPOS = 'BARYCENTER'` means that they have already been corrected for light travel time.
AST ignores all of these.

**JWST** writes `OBSGEO-X`, `OBSGEO-Y` and `OBSGEO-Z` in metres.
The [definition](https://archive.stsci.edu/jwst/keyword/latest/meta_ephemeris_spatial_x_geo.html) contradicts itself: it says that they are "relative to the geocentric terrestrial reference frame", and then that they use "the J2000 (ECI) coordinate system".
The definition of the matching velocity, `OBSGEODX`, `OBSGEODY` and `OBSGEODZ` in m/s, says that this is "an Earth-centered inertial frame defined by the Earth's mean equator and equinox on 2000-Jan-01".
So the axes seem to be inertial, which is not what the FITS standard says.
JWST headers also hold the position and velocity relative to the barycentre of the solar system, in `JWST_X`, `JWST_Y`, `JWST_Z` (km) and `JWST_DX`, `JWST_DY`, `JWST_DZ` (km/s).

**Hubble** does not use the FITS keywords.
It has `POSTNSTX`, `POSTNSTY`, `POSTNSTZ` (km) and `VELOCSTX`, `VELOCSTY`, `VELOCSTZ` (km/s).
The keyword dictionary does not name the axes.

**Solar spacecraft** use `HGLN_OBS`, `HGLT_OBS` and `DSUN_OBS`, or the Carrington equivalents, which AST reads into `ObsX`, `ObsY` and `ObsZ`.

## Cause

- `FitsChan` passes any `OBSGEO` position to `eraGc2gd` and stores the longitude, latitude and height.
- `TopoVel` in `specmap.c` finds the velocity of the observer from the rotation of the Earth alone (`Rverot`), using the sidereal time and those three values.
  There is no way to give a velocity to a SpecFrame.

`YamlChan` stores the position in an ASDF `earthlocation` in the same way.

## Possible fixes

They can be done separately, and in this order.

1. **Recognise a position that is not on the ground.**
   If `OBSGEO` is more than, for instance, 100 km above the ellipsoid, issue a warning and do not set `ObsLon`, `ObsLat` and `ObsAlt`.
   The observer is then at the centre of the Earth, which is right to within 1 km/s for JWST, and is no worse than now for a satellite in low orbit.
   A header with such a position could no longer be written again with the same `OBSGEO` cards unless they are left in place.

2. **Keep the position.**
   Set `ObsX`, `ObsY` and `ObsZ`, which give a position anywhere in the solar system relative to the Sun, by adding the vector from the Sun to the Earth.
   This needs the axes to be known.
   A header with `OBSGEODX` comes from JWST or follows its conventions, and has inertial axes; otherwise the standard should be followed, and the axes rotated for the date.
   The position alone is enough for helioprojective coordinates, but not for spectra.

3. **Add the velocity of the observer.**
   Three more attributes beside `ObsX`, `ObsY` and `ObsZ`, on the same axes and relative to the same origin, would let a SpecFrame find the topocentric standard of rest for any observer.
   `SpecMap` needs a new conversion for this, since the present one takes a longitude, a latitude and a height.
   They can be set from the keywords of JWST and Hubble.
   A TimeFrame could use them for the small term in TDB that depends on the observer.

4. **Read `OBSGEO-B`, `OBSGEO-L` and `OBSGEO-H`**, and warn if a header has `OBSORBIT` or a `TREFPOS` that AST does not support.

## Not covered

`ObsX`, `ObsY` and `ObsZ` are ignored by SpecFrame and TimeFrame, and their documentation says so.
Setting them does not remove the error described here, and does not cause it.
