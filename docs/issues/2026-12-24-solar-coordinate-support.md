# Proposal: support solar and planetary coordinate systems

## Summary

AST should treat solar and planetary data as it treats other astronomical data: read the headers correctly, know which coordinate system they describe, and convert between systems when that is possible.
Today it does none of these reliably.

- Most solar headers are read, without an error, into **wrong positions**.
- Every solar and planetary system becomes `System=Unknown`, and any two unknown systems are silently treated as the same one.
  AST will align a map of Mars with a map of the Moon.
- `SlaMap` has had solar conversions since 2003, but nothing connects them to `SkyFrame` or `FitsChan`.

The proposal has two parts:

1. **Helioprojective coordinates are directions, so they become new `System` values of `SkyFrame`.**
2. **Heliographic and planetary coordinates are positions on a body, so they get a new class**, called `BodyFrame` here.
   The Sun, the Moon and the planets differ only in the numbers supplied to it.

Stages 1 to 4 of the [suggested stages](#suggested-stages) have been added to AST, as option 2 below, with `BodyFrame` derived from `SkyFrame`.
The result agrees closely with wcslib, sunpy and SPICE; see [Final comparison](#final-comparison).
A throwaway prototype came first, and led to several of the choices; see [What a prototype showed](#what-a-prototype-showed).

This text is the proposal, with notes added in several places on what has been done since.
The final comparison, the [proposed design](#proposed-design-under-option-2) and the answers that follow the [questions](#questions) describe AST as it is now.
Elsewhere, statements about what AST does describe it before this work (commit 68ece4ad), and so do the words "today" and "current".

**Comments are wanted on the split into two parts in particular**, and on the questions at the end.
Views from anyone who works with planetary data would be especially useful.

## What the solar community uses

Solar images are normally FITS files.
The convention is Thompson (2006), [Coordinate systems for solar image data](https://ui.adsabs.harvard.edu/abs/2006A%26A...449..791T/abstract), and the [SOLARNET recommendations](https://solarnet-metadata.readthedocs.io/en/v3.1.0/) build on it.
DKIST declares SOLARNET compliance in its headers.
The projections are the ordinary FITS-WCS ones, which AST already supported; it was the coordinate systems that were missing.

| System | CTYPE | What a position means |
|---|---|---|
| Helioprojective-Cartesian (HPC) | `HPLN`/`HPLT` | A direction seen by an observer, relative to disc centre and solar north. Longitude increases westwards. |
| Helioprojective-radial (HPR) | `HRLN`/`HRLT` | The same direction, as position angle and angular distance from disc centre minus 90°. |
| Stonyhurst heliographic (HGS) | `HGLN`/`HGLT` | A point on the Sun, with longitude measured from the meridian facing the Earth. |
| Carrington heliographic (HGC) | `CRLN`/`CRLT` | A point on the Sun, with longitude measured from a meridian that rotates with it. |

HPC and HPR depend on where the observer was, so headers carry the position:

- `DSUN_OBS`, `HGLN_OBS`, `HGLT_OBS`: distance (m) and Stonyhurst longitude and latitude (deg);
- `CRLN_OBS`, `CRLT_OBS`: the Carrington equivalents;
- `OBSGEO-X/Y/Z` for telescopes on the ground;
- `RSUN_REF`: the solar radius that was assumed (m).

If there is no position, Thompson says to assume the Earth.

I looked at 35 headers: the [DKIST ViSP header](https://github.com/DKISTDC/dkist/blob/HEAD/dkist/data/VISP_HEADER.hdr) and 34 from sunpy's test data (SDO, SOHO, STEREO, Solar Orbiter, Hinode, IRIS, GONG, PUNCH, GOES and others; 12 near-duplicates were left out).

| Axes | Headers | Notes |
|---|---|---|
| `HPLN`/`HPLT` | 21 | 19 in arcsec, 2 in degrees |
| `CRLN`/`CRLT` | 4 | One HMI map patch and three synoptic maps |
| Non-WCS names | 10 | `Solar-X`, `SOLAR-X`, `solar_x`, `GONGX`, `Long`, or blank |

Of the 21 helioprojective headers, 13 give the Stonyhurst position, 4 give only the Carrington one, DKIST gives only `OBSGEO`, and 3 give an incomplete position or none.

## What the planetary community uses

### Is it FITS?

Partly.
There are two traditions.

- **Surface mapping follows Earth practice.**
  Maps are usually GeoTIFF files, ISIS cubes or PDS products, handled by GIS software.
  Their coordinates are described as they are for the Earth: a reference ellipsoid, a map projection, and offsets in metres.
  There are [IAU_2015 coordinate system codes](https://www.hou.usra.edu/meetings/lpsc2025/pdf/1659.pdf) for planets, similar to the EPSG codes used on Earth.
- **Astronomers and some missions use FITS**, including Dawn, Hayabusa, Akatsuki and part of the Rosetta data.
  The headers may still say little or nothing about surface coordinates.

A few public products show the range (this is not a survey):

| Product | Format | Coordinates in the primary header or label |
|---|---|---|
| [Hubble OPAL](https://archive.stsci.edu/hlsp/opal) global map of Jupiter | FITS | None |
| Dawn Framing Camera image | FITS with a PDS label | Only `CDELT` |
| OSIRIS-REx PolyCam image of Bennu | FITS | RA/Dec pointing |
| [Dawn mosaic of Urvara crater, Ceres](https://sbnarchive.psi.edu/pds4/dawn/dwarf_planet-ceres.dawn-fc.urvara-mosaics/) | GeoTIFF with a PDS4 label | Polar stereographic, in metres, on a 470 km sphere |

### The FITS convention

FITS-WCS Paper II reserves axis names of the form `yzLN`/`yzLT` for the Sun, Moon and planets.
Marmo et al. (2018), [FITS Format for Planetary Surfaces](https://doi.org/10.1029/2018EA000388), turns this into a usable convention:

- body codes, such as `MALN`/`MALT` for Mars and `SELN`/`SELT` for the Moon;
- `A_RADIUS`, `B_RADIUS`, `C_RADIUS` for the reference ellipsoid (m);
- the FITS projections that suit maps, all of which AST already has.

wcslib 8 added these keywords, with `BLON_OBS`, `BLAT_OBS` and `BDIS_OBS` for the observer.
[astropy](https://arxiv.org/abs/2504.03820) and [GDAL](https://gdal.org/en/stable/drivers/raster/fits.html) read and write the convention.
It is a published proposal and not part of FITS 4.0.

astropy does not yet convert planetary coordinates to or from sky coordinates.
Its authors describe that as the next step.

### How it differs from the Earth

The [IAU working group report](https://doi.org/10.1007/s10569-017-9805-5) sets the rules.

- **Two kinds of latitude.**
  *Planetocentric* latitude is measured at the centre of the body.
  *Planetographic* latitude uses the normal to the ellipsoid, like geodetic latitude on Earth.
  They differ by up to 0.34° on Mars (20 km) and 3.8° on Jupiter.
- **Two directions of longitude.**
  Planetocentric longitude increases eastwards.
  Planetographic longitude is defined so that the longitude facing a distant observer increases with time.
  It therefore increases *westwards* on bodies with direct rotation (Mercury, Mars, Jupiter, Saturn, Neptune and most moons) and eastwards on the others.
  The Earth, Moon and Sun are exceptions, where east is positive.
  On dwarf planets, asteroids and comets longitude always increases eastwards, and the report does not use the word planetographic.
  NASA's current mapping of Mars is planetocentric and east-positive.
- **Shape.**
  Many maps use a sphere, and some bodies need three different radii.

The same IAU report gives a pole direction and rotation angle for the Sun and for each planet, in the same form.
The Sun's entry is Carrington longitude.

## What AST does today

All of this was measured with commit 68ece4ad of master, using wcslib (through astropy 8.0.3) and sunpy 8.0.2 as references.

### Reading

1. **`CUNIT` is ignored on celestial axes.**
   Values in arcsec are taken as degrees.
   In the DKIST header, pixel (1,1,1) has a latitude of 163.6″; AST gives −51.9°.
   All 18 arcsec headers that wcslib can also read come out wrong.
   The three in degrees that wcslib can read agree with it to better than 1e-9°.
   This is not only a solar problem: `RA---TAN` with `CUNIT='arcsec'` is misread in the same way.
   SUN/210 documents the behaviour, and FITS-WCS Paper II does require degrees, but Thompson (2006) allows arcsec for `HPLN-TAN`.

2. **`DATE-AVG`, `DATE-BEG` and `DATE-END` are ignored.**
   Only `DATE-OBS`, `MJD-OBS` and `MJD-AVG` set the Epoch.
   SOLARNET advises against `DATE-OBS`, so the DKIST header has no `DATE-OBS`, and its Epoch in AST defaults to J2000.
   Writing it back gives `VELOSYSA = -28745` m/s, but −656 m/s once the date is supplied.
   The header's own `OBS_VR` is −717 m/s.

3. **Observer and radius keywords are ignored**, except for `OBSGEO`.

4. **One bad alternate loses the whole header by default.**
   The GONG synoptic map has a good primary description and an odd alternate (`CTYPE1A='CRN-CEA'`), and `astRead` fails.
   Setting `IgnoreBadAlt=1` on the `FitsChan` skips the alternate and reads the header, so nothing new is needed.

### Converting

5. **Any two unknown systems align.**
   `astConvert` returns a UnitMap for each of these pairs:

   - an SDO image and a Solar Orbiter image, taken from different places;
   - a solar image in HPC and one in Carrington coordinates;
   - a map of Mars and a map of the Moon.

   Two maps of Mars, one planetocentric and one planetographic, are also treated as the same system, so longitudes measured east are matched with longitudes measured west.
   The `System` documentation says that no Mapping can be created if either system is unknown.
   `MakeSkyMapping` allows it deliberately, so that changing an attribute such as Title does not break a FrameSet.

6. **Solar systems cannot be converted to RA/Dec**, even though `SlaMap` can do it.

### What already exists in SlaMap

David Berry looked at the solar case more than twenty years ago.
The code entered the repository in January 2003 and has two parts:

- public `SlaMap` conversions between J2000 RA/Dec and HPC (`HPCEQ`, `EQHPC`) and HPR (`HPREQ`, `EQHPR`);
- a protected 3-D converter, `astSTPConv`, between heliographic, helioprojective and several Sun-centred systems.

`SkyFrame` gained `HELIOECLIPTIC` later in 2003, but not the others.
Nothing outside `slamap.c` calls `astSTPConv`, and no design note for the work was found in the repository.
If anyone has notes, or remembers why it stopped there, they would be very useful.

The code is a good foundation.
Given an observer in Stonyhurst coordinates, `astSTPConv` agrees with sunpy to better than 0.01″ for points on the photosphere.
Two things need fixing first:

- **The solar pole drifts.**
  `SolarPole` adds precession to the node of the solar equator, but uses the result in a fixed J2000 frame.
  The error in HPC to RA/Dec at 960″ from disc centre was 0.51″ in 2022 and will be 1.38″ in 2050.
  Without the term it is no more than 0.04″ at any date tried from 1996 to 2050.
  DKIST pixels are about 0.03″ to 0.05″.
  The pole is also rounded to 0.01°, which would shift Carrington longitudes by about 14″ (0.07″ on the sky).
- **HPR latitude has the opposite sign to FITS.**
  AST puts disc centre at latitude +90°; Thompson (2006) puts it at −90°.

## Can one design cover the Sun and the planets?

Yes, for positions on a body.
A first check, in Python, used the same equations for every body.
Its inputs were the IAU pole and rotation, the radii, and the position of the observer.

| Check | Result |
|---|---|
| Longitude and latitude at the centre of the disc, against JPL Horizons, for the Sun and seven planets on two dates each | within 0.003° (0.007″ on the disc) |
| Position of one off-centre point on each of Venus, Mars, Jupiter and Saturn, against Horizons | within 0.01″, about the rounding of the Horizons values |
| Carrington longitude from AST's own Earth position, against sunpy, 1975 to 2050 | within 0.2″ of heliographic longitude |

The Sun, Jupiter and Saturn differences in the first check are the size expected from counting light time to the centre of the body instead of its surface.

### Which conversions are possible

| Conversion | Exact? | Needs | No answer for |
|---|---|---|---|
| **Between directions** | | | |
| HPC ↔ HPR, same observer and time | yes | nothing | – |
| HPC or HPR ↔ ICRS, FK5, galactic etc. | yes | time, observer | – |
| **Between positions on one body** | | | |
| Planetocentric ↔ planetographic | yes | radii | – |
| Stonyhurst ↔ Carrington | yes | time, observer distance (light time) | – |
| **Between a direction and a position** | | | |
| Image → surface | assumes the point is on the surface | time, observer, radii | points off the disc |
| Surface → image | assumes the point is on the surface | time, observer, radii | the far side |
| **Between two bodies, or with `Unknown`** | no | – | everything |

Positions with no answer would become `AST__BAD`, as they do for a perspective projection in `WcsMap`.

For telescopes on the ground, the observer has to be the telescope and not the centre of the Earth.
The Sun's RA/Dec differs by up to 8.8″ between the two.

### Where the planets are harder than the Sun

Converting an image to surface coordinates needs the direction of the centre of the disc.

- **For the Sun**, AST can work this out from the date and the observer.
- **For a planet**, it cannot do so well enough.
  The planetary model already in the AST source (`eraPlan94`) has errors of up to 71″ in Jupiter's longitude, and Jupiter's disc is at most about 50″ across.
  `BLON_OBS` does not solve this: Jupiter turns through 36″ in a second, so a direction derived from it is only as good as the time.

A planetary image would therefore need the RA and Dec of the planet's centre as an extra input, and I know of no agreed FITS keyword for it.
Planetary *maps* do not have this problem, and they are the main subject of the FITS convention.

## Options

### Option 1: put everything in SkyFrame

`SkyFrame` gains System values for HPC, HPR, and positions on a body.

For:

- One call converts an image all the way: `astSet( fs, "System=CARRINGTON" )`.
- Spherical geometry, Regions, Plots, offset coordinates (`SkyRef`) and formatting work without new code.
- `AZEL` and `HELIOECLIPTIC` are precedents for systems that depend on the date or observer.

Against:

- `SkyFrame` would gain about a dozen attributes, most of them nothing to do with the sky: body, three radii, pole, rotation, latitude type, longitude direction.
- Most planetary maps have no connection to the sky, yet `SkyFrame` converts everything through FK5 J2000 and aligns in ICRS by default.
- Changing `System` could lose positions, which does not happen now.

For the Sun alone this would be the simplest choice.
Adding planets makes it a poor fit.

### Option 2: directions in SkyFrame, positions in a new BodyFrame (recommended)

HPC and HPR become `SkyFrame` systems.
`BodyFrame` describes longitude and latitude on a named body.

```c
/* Carrington coordinates for an image that is in any sky system */
conv = astConvert( image, astBodyFrame( "Body=Sun" ), " " );

/* Mars: planetographic to planetocentric */
conv = astConvert( marsmap, astBodyFrame( "Body=Mars,LatType=Centric" ), " " );
```

For:

- It follows the physics, and says clearly what a coordinate means.
- One class covers the Sun, the Moon, the planets, and any other body whose radii are supplied.
  Much of the work for the Sun also serves the planets.
- Two different bodies would never be aligned by accident.
- `SkyFrame` gains only the observer's position and the solar radius.
- `astConvert` already supports it.
  In the prototype, `BodyFrame` handles conversion in both directions by overriding `Match` and `SubFrame`, much as `DSBSpecFrame` does.
  `Frame`, `CmpFrame` and `FrameSet` were not changed.

Against:

- A new class is a lot of code: `timeframe.c` and `specframe.c` are about 7500 lines each.
  It also needs a loader, Fortran and other language bindings, documentation, and support in the Channels.
- Going from an image to the surface takes `astConvert` instead of one `astSet`.
- Aligning two images on the solar surface means converting each to a `BodyFrame` first.
  `AlignSystem` on a `SkyFrame` cannot ask for it.

**Parent class.**
`BodyFrame` could be derived from `SkyFrame` or directly from `Frame`.
Deriving it from `SkyFrame` is less work: it inherits the spherical geometry, and most of the 31 `astIsASkyFrame` tests in other source files are really asking "is this longitude and latitude in radians?".
The cost is that a position on Mars would claim to be a kind of sky position, and `BodyFrame` would have to override everything that depends on `System`.

### Option 3: a SolarFrame class for the Sun only

Heliographic and helioprojective systems go into one solar class.

For:

- All solar code and documentation are in one place.

Against:

- HPC would be separated from the other sky systems, although it converts exactly to them.
  The DKIST header has an HPC primary and an RA/Dec alternate, so its two descriptions would be different classes.
- It needs much the same work as `BodyFrame`, and planets would later need another class.

### Recommendation

Option 2, with `BodyFrame` derived from `SkyFrame`.
HPC and HPR do not depend on the new class, so work on DKIST images could start before the class is settled.

## What a prototype showed

The prototype added HPC to `SkyFrame`, a minimal `BodyFrame` derived from `SkyFrame`, and the FITS keywords, units and dates needed to read the headers.
It also converted images of planets to surface coordinates, given the position of the planet, which has not been added to AST (see stage 5).
It existed only to test the design, and has been removed.
The last commit that holds it, with the scripts for most of the [final comparison](#final-comparison), is "Compare the library with wcslib, sunpy and SPICE".
The scripts for the last five rows of [Other checks](#other-checks), which are the made-up headers and the 16 bodies, are not in the repository.

### Accuracy

| Check | Reference | Largest difference |
|---|---|---|
| Pixel → HPC, 20 solar headers | wcslib | 4e-8″ |
| HPC → ICRS, the same 20 headers | sunpy | 0.002″ |
| HPC → Carrington and Stonyhurst, 19 of them | sunpy | 0.11″ of heliographic angle, or 0.002″ in the image |
| Carrington map → HPC, one HMI header | sunpy | 0.0004″ |
| Mars maps in the 13 projections listed by Marmo et al., planetocentric and planetographic | wcslib | 3e-9″ |
| Planetographic → planetocentric latitude, the same maps | astropy | 2e-9″ |
| Image → surface for the Sun, Mars, Jupiter and Saturn, two dates each | SPICE | 0.002″ in the image, 0.008° on the surface |

- The solar checks used 81 points in each image.
  They include every `HPLN` header except IRIS, which wcslib rejects.
- The planetary images were simulated, with the planet's position taken from Horizons and between 257 and 293 points on each disc.
- Points off the disc became `AST__BAD` exactly where sunpy and SPICE found no surface.
- The header left out of the third row, from Aditya-L1, gives `DSUN_OBS` and `RSUN_REF` in km instead of m.
  AST was changed to ignore such values, with a warning.
- The prototype held the direction of the solar pole to four decimals of a degree, which causes most of the differences from sunpy.
  The library was given eight; see [Final comparison](#final-comparison).

### Behaviour

- Conversion works in both directions, and there and back simplifies to a UnitMap.
- It works inside a cube: (HPC, wavelength) converts to (frequency, Stonyhurst).
  The DKIST header, with its axes in the order latitude, wavelength, longitude, also works.
- Mars does not convert to the Moon or the Sun.
- `Plot` draws a Carrington grid over a solar image with no changes.
- Of the 4147 tests in the AST suite that ran, two failed.
  Both read the same COBE header, which has `DATE-BEG` but no `DATE-OBS` or `DATE-AVG`.
  Its Epoch changes from 1950 to 1989.9, as intended.

### What it changed in the design

1. **`SkyFrame` has to hold the solar radius as well as the observer.**
   Without `RSUN_REF`, surface positions for SDO and SOHO images were wrong by up to 286″ of heliographic angle.
   With it they agree with sunpy to 0.1″.

2. **Two HPC images should not be aligned in ICRS by default**, even when the observers are close together.
   HPC is centred on the Sun as each observer sees it, and the Sun's own direction differs between them.

   | From → to | Error if aligned in ICRS |
   |---|---|
   | SDO → centre of the Earth | 76″ (150 SDO pixels) |
   | Solar Orbiter → Earth, 21.8° apart | 22° |

   For SDO and the Earth, the HPC values of a point on the surface differ by no more than 0.4″.

3. **AST and sunpy would not agree exactly about two distant observers.**
   Converting a Solar Orbiter image to one from the Earth, through Carrington coordinates, differs from sunpy by 0.51″.
   The light left the Sun 183 s apart.
   AST would follow the same feature as the Sun rotates, and sunpy keeps the same point in space.
   Rotation over 183 s accounts for the difference.

4. **The direction of planetographic longitude is ambiguous in FITS.**
   For a Mars header without "bodycentric" in `WCSNAME`, astropy treats a longitude of 44° as 44° east.
   The IAU rule makes it 44° west.
   Marmo et al. say the pixel matrix resolves this, but the matrix shows only which way longitude increases in the image, not which way is east.

5. **The solar pole matters for DKIST.**
   With the current constants, HPC to RA/Dec for the ViSP header is wrong by up to 0.6″.
   With the corrected pole it agrees with sunpy to 0.001″.

### Not tried

HPR, writing FITS or native files, Regions, the Moon's orientation, bodies with three radii, Fortran, and use from several threads.

## Final comparison

These are the largest differences between AST, after stages 1 to 4, and other software: wcslib 8.6 (in astropy 8.0.3), sunpy 8.0.2 and SPICE (CSPICE N0067).

### Solar headers

The headers are the 35 described above.
Twenty images in HPC and two maps in Carrington coordinates could be compared.
Each was compared at 81 points in a grid over the disc of the Sun, whether or not the image covers it, and at 81 in a grid over the whole image.
One image (STEREO HI) reaches 91° from the Sun.
For a map, "disc" means the part within 36° of its reference longitude and of the equator.

| Check | Reference | Disc: points | Disc: largest difference | Image: points | Image: largest difference |
|---|---|---|---|---|---|
| Pixel → HPC, 20 headers | wcslib | 1620 | 3.2e-8″ | 1620 | 5.7e-8″ |
| Pixel → Carrington, 2 maps | wcslib | 162 | 2.3e-10″ | 162 | 2.7e-10″ |
| HPC → ICRS, 20 headers | sunpy | 1620 | 0.0010″ | 1620 | 0.0010″ |
| HPC → Carrington, 20 headers (19 for the image) | sunpy | 1220 | 0.0024″ of heliographic angle | 600 | 0.0012″ of heliographic angle |
| HPC → Stonyhurst, 20 headers (19 for the image) | sunpy | 1220 | 0.0017″ of heliographic angle | 600 | 0.0010″ of heliographic angle |
| Carrington → Stonyhurst, 2 maps | sunpy | 162 | 0.0010″ of heliographic angle | 162 | 0.0010″ of heliographic angle |
| Carrington → HPC, 2 maps | sunpy | 93 | 9e-7″ | 126 | 4e-6″ |
| Carrington → ICRS, 2 maps | sunpy | 93 | 0.0001″ | 126 | 0.0001″ |
| DKIST: HPC → RA/Dec | the RA/Dec alternate in the same header | 81 | 1.22″ to 2.41″ | 81 | 1.41″ to 1.44″ |

- Points off the disc have no heliographic position, and points on the far side of the Sun have no direction, so these are not counted.
  AST and sunpy always agreed about which they were.
- The remaining 0.001″ is mostly a difference of time scale.
  The IAU gives the rotation of the Sun in TDB, which AST uses, and sunpy uses TT.
  The two differ by up to 1.7 ms.
  For DKIST, sunpy also puts the telescope 459 m from where AST does.
- sunpy differs from the RA/Dec alternate of DKIST by the same amount as AST, to 0.001″, and the cause is not known.
  Most of the points on the disc are far outside that image.

Thirteen headers could not be compared:

- the ten with non-WCS axis names;
- IRIS, which wcslib rejects because its `CDELT3` is zero;
- the HMI and MDI synoptic maps, which wcslib rejects because of the unit `Sine Latitude`.

Two others needed care.
The GONG synoptic map was read with `IgnoreBadAlt=1`, because of its alternate description.
The Aditya-L1 header gives the distance of the observer in km, so AST ignores it, with a warning, and assumes 1 au; sunpy was given the same distance.

### Other checks

| Check | Reference | Points | Largest difference |
|---|---|---|---|
| Pixel positions in the headers that AST writes for the 22 solar headers, each to an empty `FitsChan` and over the original header | wcslib, reading the original | 7128, half of them on the disc | 4.3e-7 pixels |
| Position of the observer in the same written headers | sunpy, from the original | 44 headers | 5e-9 of the distance from the Sun |
| Solar Orbiter image → image from the Earth, 21.8° apart, through the surface of the Sun | sunpy | 60 on the disc, visible to both | 0.51″, or 3e-8″ if the rotation of the Sun is added to sunpy |
| RA/Dec → Carrington, for the Sun seen from the Earth in 1996 and 2035 | SPICE | 586 on the disc | 0.012″ in the image, 0.008° on the surface |
| Maps of Mars in the 13 projections listed by Marmo et al., with three forms of `WCSNAME` | wcslib | 3159 over the maps | 3.1e-10″ |
| The same maps → planetocentric, east-positive | astropy | 3159 | 3.1e-10″ |
| Maps of the Moon and eight planets in the same projections, 702 made-up headers | wcslib | 21059 over the maps | 6.2e-8″ |
| The same maps → planetocentric, east-positive | the IAU rule for longitude, and the formula for an ellipsoid | 21059 | 6.5e-8″ |
| The same maps, written by AST | wcslib | 21059 | 6.9e-8″ |
| Direction of longitude for 16 bodies, and planetographic ↔ planetocentric latitude for the 7 of them that were not given as spheres | SPICE | 2880 over the bodies | 5.7e-13° |
| Maps in the `CAR` projection, 3554 made-up headers | the definition of the projection in FITS-WCS | 31424 over the maps, and 562 left out | 2.5e-7″ |

- **Solar Orbiter.**
  The light that reached the two observers left the Sun 183 s apart.
  AST follows the surface as it rotates in that time, and sunpy does not.
- **SPICE.**
  The direction of the Sun was taken from JPL Horizons, which allows for the motion of the Sun while its light travels.
  AST does not, and neither does sunpy.
  With the direction that AST uses, the differences are 0.0018″ and 0.0004°.
- **Direction of planetographic longitude.**
  astropy takes it as east for every body, and AST follows the IAU rule, which is west for Mars.
  So the sign of the longitude from astropy was changed for the planetographic maps with a `WCSNAME` that does not give the direction.
- **Latitude.**
  The seven bodies are the Earth, Mars, Jupiter, Saturn, Uranus, Neptune and Phobos, which was given made-up radii.
  The two types of latitude are the same on a sphere.
- **`CAR` maps.**
  The points left out are beyond a pole, or 179.99° or more from the reference longitude.

## Proposed design under Option 2

AST follows this design, with these names.

**SkyFrame**

| Attribute | Meaning | Default |
|---|---|---|
| `System` | adds `HPC` and `HPR` | – |
| `ObsX`, `ObsY`, `ObsZ` (of every `Frame`) | vector from the centre of the Sun to the observer, in metres, on ICRS axes | unless all three are set, the observer is at `ObsLon`, `ObsLat` and `ObsAlt` if both `ObsLon` and `ObsLat` are set, otherwise at the Earth's centre |
| `SunRadius` | solar radius to use when converting to a `BodyFrame` | 695 700 km |

**BodyFrame**

| Attribute | Meaning | Default |
|---|---|---|
| `Body` | Sun, Moon, Mars, or any other name | Sun |
| `System` | `FIXED` rotates with the body (Carrington, for the Sun); `STONYHURST` is measured from the meridian facing the Earth | `FIXED` |
| `LatType` | `Centric` or `Graphic` | `Centric` |
| `LonDir` | `East` or `West` | the IAU rule for the body and `LatType` |
| `RadiusA`, `RadiusB`, `RadiusC` | reference ellipsoid; cannot be set for the Sun, which is a sphere of radius `SunRadius` | IAU values for known bodies |
| Observer | as for `SkyFrame`, for the Sun only | as for `SkyFrame` |

**Alignment.**
There is more than one sensible way to align two solar images, and `AlignSystem` can express them:

| Align in | Class | Meaning |
|---|---|---|
| ICRS (`SkyFrame` default) | `SkyFrame` | Same direction in space. Images a day apart do not overlap, because the Sun moves about 1° a day. |
| HPC (default for two HPC images) | `SkyFrame` | Same offset from disc centre as each observer sees it. In effect what happened before this work. |
| Stonyhurst | `BodyFrame` | Same point on the photosphere, relative to the Earth-facing meridian. |
| Fixed (Carrington) | `BodyFrame` | Same point on a surface that rotates rigidly. |

**Missing information.**
`UseDefs=0` makes `SkyFrame` report an error naming the missing attribute instead of using a default.
`UseDefs=0` also stops the observer being assumed when none is given.
So an application can ask for a conversion to succeed only if the header supports it.
If only some of `ObsX`, `ObsY` and `ObsZ` are set, they are ignored.

**The position of the observer.**
`ObsX`, `ObsY` and `ObsZ` belong to `Frame`, beside `ObsLon`, `ObsLat` and `ObsAlt`, because nothing about the position of a spacecraft is special to the Sun.
SPICE and Horizons give a position as a vector on inertial axes, and JWST headers hold one, although not with the same origin.
Stonyhurst coordinates are only used in solar headers, so `FitsChan` converts them when it reads and writes `HGLN_OBS`, `HGLT_OBS` and `DSUN_OBS`.
The conversion uses the date of the header.
`SpecFrame` and `TimeFrame` do not use the vector, since they also need the velocity of the observer (see [the report on OBSGEO](2026-12-28-obsgeo-spacecraft-position.md)).

**Presentation.**
HPC is formatted in arcsec, with west to the right.
`SkyFrame` reverses the longitude axis of every other system by default.

**FITS**

- The solar observer comes from, in order: Stonyhurst keywords, Carrington keywords, `OBSGEO`, the Earth.
- Planetary `CTYPE` codes set `Body`, with `OBJECT` naming moons, asteroids and comets.
- The convention has no keyword for `LatType` or `LonDir`.
  astropy looks for "bodycentric" in `WCSNAME` and otherwise assumes planetographic.
  AST does the same, but accepts any name containing "centric", because Marmo et al. suggest "ocentric".
- `LonDir` follows the IAU rule for the body unless `WCSNAME` contains "east" or "west", or is one of the two names that astropy writes, with a warning when the direction had to be assumed.
  AST always writes the direction in `WCSNAME`.
- All of these are written back.

**Existing data.**
Older versions of AST cannot read native dumps that use the new class or systems.

## Suggested stages

Stages 1 to 4 are done.

1. **Fixes that are needed whatever is decided here.**
   - **Read `DATE-AVG` and `DATE-BEG`** in addition to `DATE-OBS`; see below.
   - Honour `CUNIT` on celestial axes.
   - Correct the solar pole.
   - Stop unknown systems with different `CTYPE` codes from aligning.
2. **HPC and HPR in `SkyFrame`**, with the observer's position, conversion to RA/Dec, and FITS reading and writing.
   This is enough for DKIST images.
3. **`BodyFrame` for the Sun**, with conversion to and from `SkyFrame`.
4. **`BodyFrame` for the Moon and planets**: maps only, with the IAU radii and the FITS convention.
   This needs no observer or ephemeris, so it could come before stage 3.
   The attributes should be designed for both from the start.
5. **Later, if there is demand**: planetary images to surface coordinates, and other formats.
   STC defines solar and planetary frames, and DKIST distributes its dataset-level WCS as gWCS in ASDF with a sunpy frame that `YamlChan` does not recognise.

Stage 1 changes results for existing users, and needs a clear release note.
Headers with a `CUNIT` other than degrees will give different positions, headers with `DATE-AVG` or `DATE-BEG` may give a different Epoch, and some conversions that now succeed will not.

### Order of the date keywords

The Epoch would come from the first of these that is present, using the `MJD-` form before the `DATE-` form:

1. `DATE-AVG`, the middle of the observation;
2. `DATE-BEG`, the start of the observation;
3. `DATE-OBS`.

`DATE-OBS` comes last because its meaning has never been fixed.
Historically it did not have to be the start of data taking, and was often the time the telescope started to slew.
FITS 4.0 also gives it "no fixed definition".

The 35 solar headers show the same uncertainty:

- in PUNCH, `DATE-OBS` equals `DATE-AVG` and is 960 s after `DATE-BEG`;
- in the Solar Orbiter files, it equals `DATE-BEG`;
- in the Metis file, `DATE-AVG` is 862 s later than `DATE-OBS`.
  The Sun turns 0.14° in that time, which is about 7″ in the image.

sunpy's WCS code tries `DATE-AVG`, then `DATE-OBS`, then `DATE-BEG`.
Both orders give the same time for all 35 headers.

Writing needs care too.
AST left the `DATE-AVG` and `DATE-BEG` cards in the header, and wrote the Epoch to `MJD-OBS` and `DATE-OBS`.
If the Epoch had changed, the old date would then have been used when the header was read again.
So AST was changed to bring `DATE-AVG` up to date, and to add it if the header has only `DATE-BEG`.

## Not proposed

- Reading GeoTIFF, ISIS cubes or WKT. GDAL does this, and can write FITS with the planetary keywords, although it often gives the wrong position (see question 7 below).
- Shape models, or planetographic latitude on bodies with three different radii.
- Map coordinates in metres, beyond reading them as plain linear axes.
- 3-D or Cartesian systems (`SOLX`/`SOLY`, HEE, HEEQ, GSE and so on).
- Differential rotation of the Sun, or assumptions other than the photosphere for off-disc features.
- Look-up tables of more than one dimension (#26). Some solar scans and unprojected planetary images need them.

## Questions

The answers are those that AST uses, and can still be changed.

1. **Is the split in Option 2 right**, or is the convenience of one class worth more?
   *Answer used:* the split in Option 2.
2. **Would anyone use the planetary part?**
   No AST issue has asked for it, but wcslib, astropy and GDAL support the convention.
   If nobody would, Option 1 becomes attractive again.
   *Answer used:* it is included.
3. **Should `BodyFrame` be derived from `SkyFrame` or from `Frame`?**
   *Answer used:* from `SkyFrame`.
4. **Should two HPC images align in HPC by default?**
   It keeps the whole image, and is good to 0.3″ for observers no further away than geosynchronous orbit and to about 10″ at L1, but it is meaningless on the disc for observers far apart.
   Aligning on the surface is right for both, but loses everything off the disc.
   Should AST refuse, or report an error, when the observers are far apart?
   *Answer used:* they align in HPC, whatever the distance between the observers, and the manual says when that is useful.
5. **Should a conversion fail, rather than return mostly bad values,** when it can never be useful, such as a night-time RA/Dec image to Carrington?
   *Answer used:* it succeeds, and returns bad values.
6. **How should AST handle changes to the IAU values?** They are revised every few years, and maps made with older ones remain in use.
   *Answer used:* the 2015 values are built in.
   The radii can be changed, and are read from headers, but the rotation of the Sun cannot.
7. **Is there real data that breaks the IAU rule for planetographic longitude?**
   AST would follow the rule, so that longitude increases westwards on Mars and most other planets, unless `WCSNAME` gives the direction.
   astropy always uses east, and GDAL nearly always does, and neither says so in the header, so by the rule alone AST would read their planetographic maps of those planets the other way round, with a warning.
   Both can be recognised, astropy by its exact `WCSNAME` and GDAL by an unusual combination of keywords.
   That does not make GDAL's maps reliable: in tests of version 3.13.4, a map was only placed correctly if the body was a sphere, the central longitude of the projection was zero, and the image extended equally far above and below the origin of the projection.
   Version 3.2.2 writes the same headers, but with north and south exchanged.
   A `FitsChan` attribute could select the opposite convention if there is a need for it.
   [Duxbury et al. (2002)](https://www.isprs.org/proceedings/XXXIV/Part4/pdfpapers/521.pdf) noted that some software already combined planetographic latitude with east longitude, and called it "nonIAU-approved".
   astropy has an [open issue](https://github.com/astropy/astropy/issues/15438) about west longitudes.
   *Answer used:* the IAU rule, unless `WCSNAME` gives the direction, with a warning when it had to be assumed.
   A map with one of the two `WCSNAME` values that astropy writes is taken as east-positive.
   A map from GDAL is taken as east-positive if its three radii are equal, unless GDAL copied `WCSNAME` or `CUNIT` from another FITS file.
   If the radii are not equal, it may use one of the west-positive systems of the IAU, for which GDAL writes the same header, so the IAU rule applies.
   Either way there is a warning that the positions in the map may be wrong, and AST does not try to correct them.
   AST always writes the direction in `WCSNAME`.
8. **Should AST use the midpoint when a header has `DATE-BEG` and `DATE-END` but no `DATE-AVG`?**
   The COBE header is one: its data run from December 1989 to September 1990.
   *Answer used:* no, it uses `DATE-BEG`.
9. **Is `CUNIT` support acceptable as a change of behaviour,** or should a `FitsChan` attribute control it? Should AST write HPC in arcsec, which is normal solar practice?
   *Answer used:* `CUNIT` is always honoured, and AST writes degrees.
10. **Which older solar headers should AST handle next?**
    AST tries to cope with the headers that turn up in public archives, so this is intended as later work, after the standard headers.
    Ten of the 35 solar headers have non-WCS axis names.
    Six use some form of `Solar-X` (Hinode XRT, EIT, LASCO C3, TRACE and two from ASO-S), and Thompson (2006) says older files can be treated as `HPLN-TAN`.
    Recognising the names is not enough, because these headers also have dates such as `11-DEC-96`, `2002/05/21` and `01-May-23 13:07:58.713`, the time in `DATE_OBS` instead of `DATE-OBS`, units spelled `arcsecs`, or no units at all.
    The other four have `GONGX`, `Long` or blank names.
    The three Carrington maps of the whole Sun among the 35 use the standard `CRLN-CEA` and `CRLT-CEA`, but break the standard in other ways.
    HMI and MDI give the latitude step in units of `Sine Latitude`, so a reader that assumes degrees squeezes the map to within 1° of the equator, and sunpy ignores the sign of their longitude step.
    GONG gives the same kind of latitude step with no units, and has a second description with the axes `CRN-CEA` and `CRLT-CEA`, for which `astRead` reports an error.
    Examples from other archives would be welcome.
    *Answer used:* none of them yet.

## Testing

The prototype showed that there is an independent reference for each part of the work.

| Reference | Can check | Cannot check |
|---|---|---|
| wcslib | Projections, units, keyword parsing, and headers that AST writes | Conversions: it stores the observer and radius keywords, but does not use them |
| sunpy | All the solar conversions | Planets |
| astropy | Planetocentric ↔ planetographic | Image ↔ surface, or three different radii |
| SPICE | Orientation of the Sun and planets, and image ↔ surface | FITS |
| JPL Horizons | Position of a planet, and the longitude and latitude at the centre of its disc | Whole images |

A permanent test suite should not need any of these installed.
It would hold a small set of headers with reference values calculated in advance, and cover:

- pixel positions for real solar headers, compared with wcslib;
- solar conversions from 1996 to 2050, for observers at the Earth, on the ground, and at Solar Orbiter, compared with sunpy;
- planetary orientation, compared with SPICE;
- the DKIST primary (HPC) description converted to RA/Dec, compared with the header's own RA/Dec alternate.
  sunpy differs from that alternate by about 1.4″ over the image, which has not been explained;
- round trips through FITS, native, XML and YAML channels;
- simplification of a conversion there and back to a UnitMap.
