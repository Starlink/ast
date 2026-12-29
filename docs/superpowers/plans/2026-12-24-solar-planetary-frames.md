# Solar and Planetary Coordinate Systems Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Changed since:** the attributes `SunObsLon`, `SunObsLat` and `SunObsDist` of this plan were replaced by `ObsX`, `ObsY` and `ObsZ`, which belong to `Frame`; see the spec.

**Goal:** Read, convert and write solar and planetary coordinates in AST, with helioprojective systems in `SkyFrame` and positions on a body in a new `BodyFrame` class.

**Architecture:** Helioprojective coordinates are directions, so they become `SkyFrame` systems built on the existing `HPCEQ` and `HPREQ` conversions of `SlaMap`.
Positions on the Sun, Moon and planets go into `BodyFrame`, derived from `SkyFrame`, which overrides `Match` and `SubFrame` and uses two new pairs of `SlaMap` conversions.
A small module, `bodypos`, holds the orientation of the Sun and the position of the observer, and is shared by both classes and by `FitsChan`.

**Tech Stack:** C99 library, C11 tests, CMake and ctest, clang sanitizers, the vendored ERFA and PAL.

**Spec:** `docs/issues/2026-12-24-solar-coordinate-support.md` (option 2).
The prototype shows every calculation working; use it for the equations, not for the code.
The last commit that holds it is "Compare the library with wcslib, sunpy and SPICE".

## Five parts, five pull requests

Each part works on its own and can be merged before the next is started.

| Part | Tasks | What a user gets |
| --- | --- | --- |
| 1. Fixes needed whatever is decided | 1–5 | Correct Epochs, units and solar pole; unrelated unknown systems no longer align |
| 2. Helioprojective coordinates | 6–10 | DKIST, SDO and Solar Orbiter images convert to and from RA/Dec |
| 3. `BodyFrame` for the Sun | 11–14 | Carrington and Stonyhurst coordinates, to and from images |
| 4. `BodyFrame` for the Moon and planets | 15–17 | Maps following Marmo et al. (2018) |
| 5. Headers from GDAL and astropy | 18–19 | East-positive maps from those packages are read correctly |

## Decisions taken here

Tim confirmed option 2, and decided the order of the date keywords and the direction of planetographic longitude.
The proposal left the rest open; these are the plan's answers, to be corrected in review.

| Question in the proposal | Answer used here |
| --- | --- |
| 1. One class or two | Two, as option 2 describes. |
| 2. Demand for the planetary part | It is the last part, so it can be dropped without affecting the others. |
| 3. Parent class | `BodyFrame` is derived from `SkyFrame`. |
| 4. Default alignment of two HPC images | HPC, whatever the distance between the observers. The documentation says when that is wrong. |
| 5. Conversions that can never be useful | They succeed and return `AST__BAD`. |
| 6. Changes to IAU values | The IAU 2015 values are built in. Radii can be set; the Sun's rotation cannot. |
| 7. Planetographic longitude in FITS | The IAU rule for the body, unless `WCSNAME` gives the direction. A warning says when it was assumed. AST always writes it in `WCSNAME`. |
| 8. `DATE-BEG` with `DATE-END` | `DATE-BEG` is used, not the midpoint. |
| 9. `CUNIT` | Always honoured. AST still writes degrees. |
| 10. `Solar-X` and similar names | Not read by this work; intended as later work. |

## Global Constraints

- Follow `CLAUDE.md`: British spelling, C99, no new compiler warnings, clean under the sanitizers.
- Every changed file in `src/` gets an entry in its prologue history, dated the day of the change, in the style `24-DEC-2026 (TIMJ):`.
- Comments describe the code as it is, and never mention this plan, the prototype or earlier behaviour.
- Each part adds news fragments named `+<slug>.<type>`; once the pull request exists, rename them `<PR>.<type>[.<n>]`.
- New tests use only the public API in `ast.h`, need no other software, and add nothing to `DIST_MANIFEST`.
- Reference values come from `checks/anchors.txt` in the directory of the prototype, called `anchors.txt` below.
- Angles are held in radians and distances in metres, everywhere inside the library.
- Epochs are TDB Modified Julian Dates inside the library, as `astGetEpoch` returns them.
- Directions on the sky are ICRS unless a function says otherwise.
- Work in a new worktree, never push, and never post to GitHub.
- The manual has a new section, `\section{\xlabel{ss_solarsystem}\label{ss:solarsystem}Solar and Planetary Coordinate Systems}`, between the TimeFrame and CmpFrame sections.
  Parts 2 to 5 each extend it, in the style of the TimeFrame section, with every example in both C (`c+`/`c-`) and Fortran (`f+`/`f-`).
- The C code of every example in that section is also run as a test, in `static void test_manual( void )`, so that the manual cannot drift from the library.
- End every commit message with `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`.

### Build and test recipe

```shell
clean=(env -i HOME=$HOME PATH=/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin)
$clean cmake -S . -B build-dev -DCMAKE_C_COMPILER=/usr/bin/clang -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_C_FLAGS=-Wno-deprecated-declarations -DAST_ENABLE_WARNINGS=ON -DAST_ENABLE_SANITIZERS=ON -DAST_WARNINGS_AS_ERRORS=ON
$clean cmake --build build-dev --parallel 14
ctest --test-dir build-dev -R '^testsolar$' --output-on-failure   # one test
ctest --test-dir build-dev -j 12 --output-on-failure              # everything
```

The macOS SDK deprecates `sprintf`, which AST uses throughout, so that one warning is turned off; every other warning is an error.
"Run `X`" below means build, then run ctest for `X`.
Each part ends with the whole suite passing.

## Review Focus

Inputs the proposal implies but does not name, most likely to cause trouble first.

1. A header is read and written back with nothing changed: `DATE-AVG` must stay exactly as it was (Task 2).
2. A helioprojective header has no observer and no date, as IRIS files do: it must read without error, using the Earth and the default Epoch (Task 9).
3. A header gives its distances in kilometres, as Aditya-L1 does, which puts the observer inside the Sun: AST must warn and use the Earth (Task 9).
4. A row of pixels lies wholly off the disc: every result is `AST__BAD`, with no error and no NaN (Task 13).
5. A native dump holds a new `SlaMap` conversion with an argument missing: loading must report an error (Task 11).

## File structure

| File | Responsibility |
| --- | --- |
| `src/bodypos.c`, `src/bodypos.h` (new) | Orientation of the Sun, observer positions, and the table of bodies. No AST objects. |
| `src/bodyframe.c`, `src/bodyframe.h`, `src/fbodyframe.c` (new) | The `BodyFrame` class and its Fortran interface. |
| `src/slamap.c`, `src/slamap.h` | Solar pole, sign of HPR latitude, four new conversions. |
| `src/skyframe.c`, `src/skyframe.h` | `HPC` and `HPR` systems, four observer attributes, unknown systems. |
| `src/fitschan.c` | Dates, units, and the solar and planetary keywords. |
| `ast_tester/testsolar.c`, `ast_tester/testbodyframe.c` (new) | Tests for parts 2, 3 and 4. |
| `ast_tester/testfitschan.c`, `ast_tester/testslamap.c` | Tests for part 1 and the `SlaMap` changes. |
| `sun_master.tex` | Keyword tables near lines 18290, 18320 and 18504, and the new section on solar and planetary coordinates. |

---

## Part 1: fixes needed whatever is decided

### Task 1: Epoch from `DATE-AVG` and `DATE-BEG`

**Files:**
- Modify: `src/fitschan.c` (`FitsStore` near 2009; its initialisation near 11956 and 12727 and release near 12272; `ChooseEpoch` 6482; `SpecTrans` 33014; `WcsFcRead` 38113)
- Modify: `sun_master.tex:18320`, `ast_tester/fixtures/wcsconv/expected/cobe.native`
- Create: `newsfragments/+date-avg.behaviour`
- Test: `ast_tester/testfitschan.c`

**Interfaces:**
- Produces: `FitsStore` item `double ***mjdbeg`, and `mjdavg` filled from `DATE-AVG` when there is no `MJD-AVG`.

- [ ] **Step 1: Write the failing test**

Add `static void testepochkeywords( int *status )` and call it from `main`.
Use a minimal `RA---TAN` header with `RADESYS='ICRS'` and `TIMESYS='TDB'`, plus the cards below, and require `Epoch` to be `2000.0 + ( mjd - 51544.5 )/365.25` within `1.0E-8`.

```c
static const struct { const char *cards[ 4 ]; double mjd; } dates[] = {
   { { "DATE-OBS= '2020-01-01T00:00:00'" }, 58849.0 },
   { { "DATE-OBS= '2020-01-01T00:00:00'", "DATE-BEG= '2020-01-02T00:00:00'" }, 58850.0 },
   { { "DATE-OBS= '2020-01-01T00:00:00'", "DATE-BEG= '2020-01-02T00:00:00'",
       "DATE-AVG= '2020-01-03T00:00:00'" }, 58851.0 },
   { { "MJD-OBS = 58848.0", "DATE-BEG= '2020-01-02T00:00:00'" }, 58850.0 },
   { { "MJD-BEG = 58852.0", "DATE-BEG= '2020-01-02T00:00:00'" }, 58852.0 },
   { { "MJD-AVG = 58853.0", "DATE-AVG= '2020-01-03T00:00:00'" }, 58853.0 },
   { { "DATE-AVG= 'unknown'", "DATE-BEG= '2020-01-02T00:00:00'" }, 58850.0 } };
```

Also require that every `DATE-AVG`, `DATE-BEG` and `MJD-BEG` card is still in the `FitsChan` after the read.

- [ ] **Step 2: Run `testfitschan_c`**

Expected: FAIL on the second row, whose Epoch comes from `DATE-OBS`.

- [ ] **Step 3: Implement**

- `SpecTrans`: for the primary description only, convert `DATE-AVG` to `MJD-AVG` and `DATE-BEG` to `MJD-BEG` in `ret`, using `DateObs`, when the `MJD-` form is absent.
  Read the cards with `mark` 0, as the `DATE-OBS` block does for `MJD-OBS`, so that they stay in the header.
- `WcsFcRead`: read a primary `MJD-BEG` into `mjdbeg` with `mark = 0`, next to `MJD-AVG`.
- `ChooseEpoch`: take the first good value of secondary `mjdavg`, primary `mjdavg`, primary `mjdbeg`, secondary `mjdobs`, primary `mjdobs`.
  Update the order given in its prologue.

- [ ] **Step 4: Run `testfitschan_c`, then `ctest -R wcsconv`**

Expected: `testfitschan_c` passes.
`wcsconv_cobe_native` and `wcsconv_cobe_native_astequal` fail, and nothing else does.

- [ ] **Step 5: Correct the COBE reference**

In `cobe.native`, change only the `EPOCH_A` card, from `1950.0 / Besselian epoch` to `1989.9342933614491 / Julian epoch`, keeping its columns.
The header has `DATE-BEG = '08/12/89'` and no other usable date.
Run `ctest -R wcsconv` again; expected: all pass.

- [ ] **Step 6: Document and commit**

In the `MJD-OBS` entry of the FITS table, give the order `MJD-AVG`, `DATE-AVG`, `MJD-BEG`, `DATE-BEG`, `MJD-OBS`, `DATE-OBS`, and say why `DATE-OBS` is last: its meaning has never been fixed.

```shell
git add src/fitschan.c sun_master.tex ast_tester newsfragments
git commit -m "Read the Epoch from DATE-AVG and DATE-BEG"
```

### Task 2: Keep the header's dates consistent when writing

A read leaves `DATE-AVG` and `DATE-BEG` in the header, and they now take priority over the `MJD-OBS` that AST writes.

**Files:**
- Modify: `src/fitschan.c` (the six places that write `DATE-OBS`: near 4021, 4542, 7229, 20070, 25915 and 38617)
- Test: `ast_tester/testfitschan.c`

**Interfaces:**
- Consumes: the read order of Task 1.
- Produces: `static void UpdateDateAvg( AstFitsChan *this, double mjd, const char *method, const char *class, int *status );`
  where `mjd` is the date just written, in the timescale of `TIMESYS`.

- [ ] **Step 1: Write the failing test**

Add `static void testdatewriteback( int *status )`.
For each of the encodings `FITS-WCS`, `FITS-PC`, `FITS-IRAF`, `FITS-AIPS` and `FITS-AIPS++`, read the header of Task 1 with `DATE-OBS`, `DATE-BEG` and `DATE-AVG`, then:

| Case | Action before writing to the same `FitsChan` | Must hold afterwards |
| --- | --- | --- |
| Unchanged | none | the `DATE-AVG` card is identical, character for character |
| Changed | `astSet( fs, "Epoch=2010.0" )` | reading again gives Epoch 2010.0 within `1.0E-8` |
| Changed, no `DATE-AVG` in the header | the same | the same, and `DATE-BEG` is unchanged |
| Changed, only `DATE-OBS` in the header | the same | the same, and there is no `DATE-AVG` card |

- [ ] **Step 2: Run `testfitschan_c`**

Expected: FAIL in the second case, where reading again still gives the 2020 Epoch.

- [ ] **Step 3: Implement `UpdateDateAvg` and call it at the six places**

- If `MJD-AVG` or `DATE-AVG` is present, set each one that differs from `mjd` by more than `1.0E-7` days.
- Otherwise, if `MJD-BEG` or `DATE-BEG` is present and the first usable one differs by more than that, write `DATE-AVG`.
- Never change `DATE-BEG` or `MJD-BEG`.
- Use `HasCard`, `DateObs` and `MjdToDateObs`.
- In the FITS-WCS writer, pass `mjdavg` from the store when it is good, because that writer also writes `MJD-AVG`.

- [ ] **Step 4: Run `testfitschan_c` and `ctest -R wcsconv`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/fitschan.c ast_tester/testfitschan.c
git commit -m "Keep DATE-AVG consistent with the Epoch written to a header"
```

### Task 3: Honour `CUNIT` on celestial axes

**Files:**
- Modify: `src/fitschan.c` (`FitsToStore` 11883, `WcsCelestial` 36853, `ALLWARNINGS` 1840, the `Warnings` attribute near 44800)
- Modify: `sun_master.tex:18290`
- Create: `newsfragments/+celestial-cunit.behaviour`
- Test: `ast_tester/testfitschan.c`

**Interfaces:**
- Produces: `static int CelestialAxis( const char *ctype, char type[ 4 ] )`, which returns 1 for a longitude axis, 2 for a latitude axis and 0 otherwise.
  `type` receives `EQU`, `AZL`, or the letters before `LON`, `LAT`, `LN` or `LT`.
- Produces: `static void CelestialUnits( AstFitsChan *this, FitsStore *store, const char *method, const char *class, int *status )`.
- Produces: the warning name `BadUnit`.

- [ ] **Step 1: Write the failing test**

Add `static void testcelestialunits( int *status )`.
Read each header below, transform pixels (1,1), (50,50) and (100,20), and require the same sky positions as the header in degrees, within `1.0E-13` radians.
The degree header is `RA---TAN`/`DEC--TAN`, `CRVAL` 10 and 20, `CRPIX` 50, `CDELT` −0.001 and 0.001.

| Header | Values |
| --- | --- |
| arcsec with `CDELT` | `CRVAL` 36000 and 72000, `CDELT` −3.6 and 3.6 |
| arcmin with a `CD` matrix | `CRVAL` 600 and 1200, `CD1_1` −0.06, `CD2_2` 0.06 |
| arcsec on latitude, degrees on longitude | mixed |
| arcsec on a primary in degrees and an alternate `A` in arcsec | both descriptions |
| latitude, wavelength, longitude axis order in arcsec | the two celestial axes |
| `CUNIT='DEGREES'` | as the degree header, with no warning |
| `CUNIT='furlong'` | as the degree header, with one `BadUnit` warning when `Warnings=BadUnit` |

Then write the first FrameSet back to its own `FitsChan` and read it again: positions must not change, and no `CUNIT` card may say `arcsec`.

- [ ] **Step 2: Run `testfitschan_c`**

Expected: FAIL on the first row.

- [ ] **Step 3: Implement**

- Move the `CTYPE` tests in `WcsCelestial` into `CelestialAxis`, and call it from both places.
- Call `CelestialUnits` at the end of `FitsToStore`, for every encoding except DSS.
  For each description and celestial axis with a `CUNIT`, get the factor from `astUnitMapper( cunit, "deg", NULL, NULL )` and multiply `CRVAL` and `CDELT` in the store, taking a missing `CDELT` as 1.
- Skip an axis whose algorithm code is `TAB`: its units describe the table.
- Run the unit parser with `astReporting( 0 )`, and clear its error if it fails.
  The value is then taken to be in degrees, with a `BadUnit` warning.

- [ ] **Step 4: Run `testfitschan_c` and `ctest -R wcsconv`**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Replace "Ignored (assumed to be 'degrees')" in the table, and add `BadUnit` to the `Warnings` attribute.

```shell
git add src/fitschan.c sun_master.tex ast_tester/testfitschan.c newsfragments
git commit -m "Honour CUNIT on celestial axes"
```

### Task 4: Correct the solar pole

**Files:**
- Modify: `src/slamap.c:3441-3520` (`SolarPole`)
- Create: `newsfragments/+solar-pole.bugfix`
- Test: `ast_tester/testslamap.c`

- [ ] **Step 1: Write the failing test**

The observer is 21.8° from the Earth, in J2000 ecliptic coordinates, and the expected position is sunpy's.

```c
double hpc[ 4 ] = { 59876.825488222414, 92071721542.688446,
                    15389976737.684130, -5121190016.634470 };
check_cvt( "HPCEQ", 4, hpc, 0.0833332746*AST__DD2R, -0.1249996695*AST__DD2R,
           189.823416*AST__DD2R, -0.948012*AST__DD2R, 5.0E-8 );
```

- [ ] **Step 2: Run `testslamap`**

Expected: FAIL, by about 0.17″ in RA and 0.30″ in Dec.

- [ ] **Step 3: Implement**

Set the node to `75.7658` degrees, with no precession term, and the inclination to `7.2517` degrees.
The comment should say that these are the IAU 2015 pole (RA 286.13°, Dec 63.87°) in the fixed J2000 ecliptic frame, so they do not depend on the date.

- [ ] **Step 4: Run `testslamap` and `ctest -R 'simplify|oracle'`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/slamap.c ast_tester/testslamap.c newsfragments
git commit -m "Correct the direction of the solar rotation axis"
```

### Task 5: Stop different unknown systems from aligning

**Files:**
- Modify: `src/skyframe.c` (`SubFrame`, near 10283; the `System` attribute documentation)
- Create: `newsfragments/+unknown-systems.breaking`
- Test: `ast_tester/testfitschan.c`

**Interfaces:**
- Produces: `static int DifferentCodes( AstSkyFrame *a, AstSkyFrame *b, int *status );`
  It returns 1 if the Symbols of both longitude axes are set, both have the form `xxLN` or `xLON`, and the letters before `LN` or `LON` differ.

- [ ] **Step 1: Write the failing test**

Add `static void testunknownsystems( int *status )`, using headers with these `CTYPE` codes, which no part of this plan gives a meaning to.

```c
XXLN-CAR/XXLT-CAR to YYLN-CAR/YYLT-CAR    astConvert returns NULL
XXLN-CAR/XXLT-CAR to XXLN-CAR/XXLT-CAR    converts, and simplifies to a UnitMap
XXLN-CAR/XXLT-CAR to astSkyFrame( "System=Unknown" )    converts, as now
astSet( fs, "Title=Test" ) on the XXLN FrameSet    leaves its Mapping unchanged
astSet( fs, "Symbol(1)=YYLN,Symbol(2)=YYLT" )    succeeds, and leaves its Mapping unchanged
```

- [ ] **Step 2: Run `testfitschan_c`**

Expected: FAIL on the first line.

- [ ] **Step 3: Implement**

In `SubFrame`, set `match` to 0 instead of calling `MakeSkyMapping` when both systems are `AST__UNKNOWN`, `DifferentCodes` is true, and `AST__INTFLAG` is not set in the flags of the target.
That flag marks a FrameSet restoring its integrity, which must always succeed.

- [ ] **Step 4: Run the whole suite**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Say in the `System` documentation when two unknown systems are taken to be the same.
Update `PLAN.md` with the tests added to `testfitschan.c` in this part.

```shell
git add src/skyframe.c ast_tester/testfitschan.c newsfragments PLAN.md
git commit -m "Do not align unknown celestial systems with different FITS codes"
```

---

## Part 2: helioprojective coordinates

### Task 6: The `bodypos` module, and the sign of HPR latitude

**Files:**
- Create: `src/bodypos.c`, `src/bodypos.h`
- Modify: `CMakeLists.txt` (next to `src/unit.h` 704 and `src/unit.c` 992), `Makefile.am` (75, 169)
- Modify: `src/slamap.c` (transform cases 4116–4169; prologue 736–739)
- Create: `newsfragments/+hpr-latitude.breaking`
- Test: `ast_tester/testslamap.c`

**Interfaces:**
- Produces, as protected functions in the style of `unit.h`, with `STATUS_PTR` wrappers of the same names without the underscore:

```c
#define AST__SUNRAD 6.957E8    /* Nominal solar radius (m) */

/* Pole RA and Dec, and rotation angle W, of the Sun at a time (IAU 2015). */
void astSunOrient_( double mjd, double *ra, double *dec, double *w, int *status );
/* Matrix, by rows, from ICRS axes to axes fixed in a body. */
void astBodyAxes_( double ra, double dec, double w, double mat[ 9 ], int *status );
/* Carrington longitude of the meridian facing the Earth, for light that
   reaches an observer at distance "dist" at time "mjd". */
double astSunMeridian_( double mjd, double dist, int *status );
/* Vectors from the centre of the Sun, on ICRS axes. */
void astSunToEarth_( double mjd, double vec[ 3 ], int *status );
void astSunToGround_( double mjd, double lon, double lat, double alt, double vec[ 3 ], int *status );
void astSunToObs_( double mjd, double lon, double lat, double dist, double vec[ 3 ], int *status );
```

- `lon` and `lat` are geodetic in `astSunToGround_` and Stonyhurst in `astSunToObs_`.

- [ ] **Step 1: Write the failing test**

Thompson (2006) puts the centre of the disc at HPR latitude −90°.
Chain `HPCEQ` and `EQHPR` with the arguments of Task 4 and require HPC (0.0833332746°, −0.1249996695°) to become HPR (213.69006753°, −89.84976904°) within `1.0E-10` radians, and back again.

- [ ] **Step 2: Run `testslamap`**

Expected: FAIL, with latitude +89.84976904.

- [ ] **Step 3: Implement**

- `slamap.c`: negate the latitude on the way out of `STPConv` for `EQHPR` and on the way in for `HPREQ`, in both directions.
  Leave `astSTPConv` and its `AST__HPR` system alone, and state the FITS convention in the prologue.
- `bodypos.c`: the Sun has pole RA 286.13°, Dec 63.87° and `W = 84.176 + 14.1844*( mjd - 51544.5 )` degrees.
  The equations are `Elements`, `Fixed`, `FixedLon`, `astSpikeEarth`, `astSpikeGround` and `astSpikeHelio` in the prototype.
- Light leaves the surface at `mjd - ( dist - AST__SUNRAD )/299792458.0/86400.0`.
- The functions keep no state, so they are safe to use from several threads.

`bodypos` has no public interface, so its values are tested through Tasks 8, 9 and 13.

- [ ] **Step 4: Run `testslamap`, and `ctest -R 'simplify|oracle'`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/bodypos.c src/bodypos.h src/slamap.c CMakeLists.txt Makefile.am ast_tester/testslamap.c newsfragments
git commit -m "Add functions giving the position of a solar observer, and use the FITS sign for HPR latitude"
```

### Task 7: Observer attributes of `SkyFrame`

**Files:**
- Modify: `src/skyframe.c`, `src/skyframe.h`
- Create: `ast_tester/testsolar.c`
- Modify: `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am` (as for `testskyframe_c`, 131 and 330)

**Interfaces:**
- Consumes: `astSunToEarth`, `astSunToGround` and `astSunToObs` from Task 6.
- Produces: public attributes, each with `astClear`, `astGet`, `astSet` and `astTest` protected methods.

| Attribute | Text value | Held as | Default | Allowed |
| --- | --- | --- | --- | --- |
| `SunObsLon` | degrees | radians | 0 | any |
| `SunObsLat` | degrees | radians | 0 | −90 to 90 |
| `SunObsDist` | metres | metres | 1.495978707E11 | > 0 |
| `SunRadius` | metres | metres | `AST__SUNRAD` | > 0 |

- Produces: `void astSunObserver_( AstSkyFrame *this, double vec[ 3 ], int *status );`, protected and not virtual.
  It returns the vector from the Sun to the observer at the Frame's Epoch, from the first of these that applies:
  1. any of `SunObsLon`, `SunObsLat` or `SunObsDist` is set;
  2. `ObsLon` and `ObsLat` are both set;
  3. otherwise, the centre of the Earth.

- [ ] **Step 1: Write the failing test**

`testsolar.c` starts with a `check( const char *what, double got, double want, double tol )` helper that counts failures.
For each attribute, test setting, getting, testing and clearing, `astEqual` with and without it, a copy, a native dump and load through `astToString`, and `astOverlay` through `astConvert` onto a Frame without it.
Require `SunObsLat=95`, `SunObsDist=0` and `SunRadius=-1` to report `AST__ATTIN`.

- [ ] **Step 2: Run `testsolar`**

Expected: FAIL, "attribute name is invalid".

- [ ] **Step 3: Implement**

Follow `SkyTol` at every point where it appears in `skyframe.c`: `ClearAttrib` 1556, `GetAttrib` 2823, the vtab 5049, `Overlay` 8441, `SetAttrib` 9127, `TestAttrib` 10859, `Equal`, the documentation 11741, the accessor macros 11793, `Dump` 12241, initialisation 12507, and loading 12814.
The dump items are `SOLon`, `SOLat`, `SODist` and `SunRad`, which fit the eight characters of a FITS keyword.
A loaded value outside the allowed range reports `AST__BADIN`.

- [ ] **Step 4: Run `testsolar` and `ctest -R 'skyframe|loader|serial'`**

Expected: PASS, with no change to existing dumps, because unset attributes are not written.

- [ ] **Step 5: Commit**

```shell
git add src/skyframe.c src/skyframe.h ast_tester
git commit -m "Add attributes giving the position of a solar observer to SkyFrame"
```

### Task 8: `System=HPC` and `System=HPR`

**Files:**
- Modify: `src/skyframe.h:142-153`, `src/skyframe.c` (`LAST_SYSTEM` 429; `GetDirection` 2926; `GetFormat` 3490; `GetLabel` 3738; `GetSymbol` 4338; `GetTitle` 4757; `MakeSkyMapping` 6080; `SubFrame` 10283; `SystemCode` 10541; `SystemString` 10640)
- Create: `newsfragments/+helioprojective.feature`
- Test: `ast_tester/testsolar.c`

**Interfaces:**
- Consumes: `astSunObserver` from Task 7, and the HPR sign from Task 6.
- Produces: `#define AST__SKYHPC 13` and `#define AST__SKYHPR 14`.
  `slamap.h` already uses `AST__HPC` and `AST__HPR` for other values.

- [ ] **Step 1: Write the failing tests**

`static void test_sky( void )` uses the four observers in `anchors.txt` at `Epoch=MJD 59876.825488222414`, and the Earth at the four other dates given there.

```c
typedef struct Case {
   const char *obs;                          /* SkyFrame attributes */
   double icrs[ 2 ][ 2 ], carr[ 2 ][ 2 ], ston[ 2 ][ 2 ];      /* deg */
} Case;
static const double tx[ 2 ] = { 0.0833332746, -0.1666661966 };      /* deg */
static const double ty[ 2 ] = { -0.1249996695, 0.0555553031 };
```

- Copy the 24 positions from `anchors.txt`, and the ICRS and Carrington positions of the first point at the four other dates, 1996 to 2050.
  Give the third observer by its Stonyhurst position there, and the fourth as `ObsLon=-156.2564,ObsLat=20.7067,ObsAlt=3067`.
- HPC to ICRS must agree within 0.01″, and there and back must simplify to a `UnitMap`.
- HPC to HPR for the same observer must give the values of Task 6 for the first point.

`static void test_alignment( void )`:

```c
two HPC Frames with different observers and Epochs, AlignSystem not set    UnitMap
the same with AlignSystem=ICRS on both    not a UnitMap; the same as going through ICRS
HPC to HPR with different observers, AlignSystem not set    the values of Task 6
Galactic to ICRS with AlignSystem=HPC and different observers, same Epoch    not the plain Galactic to ICRS Mapping
HPC to System=Unknown    NULL
UseDefs=0 with no Epoch    an AST error that names Epoch
astSet( fs, "System=ICRS" ) on a FrameSet whose current Frame is HPC    pixels give the ICRS positions
```

`static void test_presentation( void )` requires, for `System=HPC`: `Direction(1)` 1, `Unit(1)` `arcseconds`, 163.6″ formatted as `163.60`, `Label(1)` `Helioprojective longitude`, and `Symbol` `Tx` and `Ty`.
For `System=HPR` it requires `Unit(1)` `degrees`, and `Symbol` `Psi` and `Delta`.

- [ ] **Step 2: Run `testsolar`**

Expected: FAIL, "bad System value".

- [ ] **Step 3: Implement**

- Add `static void AddHelio( AstSlaMap *slamap, AstSkyFrame *frm, double mjd, int tofk5, int *status )`, used by all four steps of `MakeSkyMapping`.
  It rotates `astSunObserver` on to J2000 ecliptic axes with `palEcmat( 51544.5, rmat )`, then adds `HPCEQ` or `HPREQ` followed by `HFK5Z`, or `FK5HZ` followed by the inverse.
  With the observer supplied on those axes, `HPCEQ` returns ICRS positions.
- Call `VerifyMSMAttrs` for `Epoch`, and for `SunObsLon` when no observer of any kind is set, so that `UseDefs=0` reports what is missing.
- The test that skips all four steps, and the one that drops steps 2 and 3 when the Epochs match, must also compare the two observers when a helioprojective system is involved.
- In `SubFrame`, align in `AST__SKYHPC` if the template's `AlignSystem` is not set and both systems are `HPC` or `HPR`.
- The default formats are `s.2` for HPC and `d.4` for HPR.

- [ ] **Step 4: Run `testsolar` and `ctest -R 'skyframe|simplify|plot'`**

Expected: PASS.

- [ ] **Step 5: Document and commit**

In the `System`, `AlignSystem` and new attribute documentation, say that:

- longitude in HPC increases to the west;
- the observer matters, and where it comes from;
- two helioprojective Frames align in HPC by default, which is good to about 0.4″ for observers near the Earth, but is meaningless on the disc for observers far apart.

```shell
git add src/skyframe.c src/skyframe.h ast_tester/testsolar.c newsfragments
git commit -m "Add helioprojective coordinate systems to SkyFrame"
```

### Task 9: Read helioprojective headers

**Files:**
- Modify: `src/fitschan.c` (`FitsStore`; `WcsFcRead` near 38124; `WcsSkyFrame` 40405; `ALLWARNINGS`; `Warnings`)
- Test: `ast_tester/testsolar.c`

**Interfaces:**
- Consumes: the attributes of Task 7, the systems of Task 8, and `astSunMeridian`.
- Produces: `FitsStore` items `dsunobs`, `hglnobs`, `hgltobs`, `crlnobs`, `crltobs` and `rsunref`, each `double ***`, held as written in the header and read with `mark = 0`.
- Produces: `static void SunObserver( AstFitsChan *this, FitsStore *store, AstSkyFrame *frm, double mjd, const char *method, const char *class, int *status );`, which sets the observer and `SunRadius` in `frm`.
- Produces: the warning name `BadSunObs`.

- [ ] **Step 1: Write the failing tests**

`static void test_read( void )` builds the header described at the top of `anchors.py`: `HPLN-TAN`/`HPLT-TAN`, 1″ pixels centred on (512.5, 512.5), `DATE-AVG` and `RSUN_REF`.
For each of the four observers, add the keywords named in `anchors.txt`, find ICRS with `astFindFrame`, and require pixels (812.5, 62.5) and (−87.5, 712.5) to give the reference positions within 0.01″.

Then, in `static void test_read_odd( void )`:

| Header | Must hold |
| --- | --- |
| no date and no observer | reads without error; `SunObsLon` is not set |
| `DSUN_OBS=1.5E8`, the distance in km | `BadSunObs` warning; `SunObsDist` is not set |
| `RSUN_REF=695700.0`, the radius in km | `BadSunObs` warning; `SunRadius` is not set |
| `DSUN_OBS` alone | `SunObsLon` is not set |
| `HGLN_OBS`, `DSUN_OBS` and `HGLT_OBS` with a different `CRLN_OBS` | the Stonyhurst position is used |
| `CRLN_OBS` with `HGLT_OBS` and no `CRLT_OBS`, as SDO writes | the Carrington position is used |
| `HPLT-TAN`, `AWAV`, `HPLN-TAN`, as DKIST writes | `System=ICRS` can be set, and gives the reference positions |
| primary `HPLN`, alternate `A` with `RA---TAN` | `astConvert` between the two Frames succeeds |
| `HRLN-ARC`/`HRLT-ARC` | `System` is `HPR` |

- [ ] **Step 2: Run `testsolar`**

Expected: FAIL, because `System` is `Unknown`.

- [ ] **Step 3: Implement**

- In `WcsSkyFrame`, codes `HP` and `HR` give `System` `HPC` and `HPR`.
- `SunObserver` uses, in order: `DSUN_OBS` with `HGLN_OBS` and `HGLT_OBS`; `DSUN_OBS` with `CRLN_OBS` and either `CRLT_OBS` or `HGLT_OBS`; otherwise nothing, leaving `ObsLon` and `ObsLat` from `OBSGEO` to apply.
- A Carrington longitude becomes a Stonyhurst one by subtracting `astSunMeridian( mjd, dsun_obs )`.
  If the header has no date, use the default Epoch of the Frame.
- Ignore the position, with a warning, if `DSUN_OBS` is less than `AST__SUNRAD`.
  Ignore `RSUN_REF`, with a warning, if it differs from `AST__SUNRAD` by more than 5%.

- [ ] **Step 4: Run `testsolar`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/fitschan.c ast_tester/testsolar.c
git commit -m "Read helioprojective coordinates and the solar observer from FITS headers"
```

### Task 10: Write helioprojective headers, and the other Channels

**Files:**
- Modify: `src/fitschan.c` (`SkySys` 30928, the FITS-WCS writer near 38617)
- Modify: `sun_master.tex` (a table of the solar keywords after the one ending near 18345; the new section, before line 9255)
- Modify: `PLAN.md`
- Test: `ast_tester/testsolar.c`

**Interfaces:**
- Consumes: the `FitsStore` items of Task 9.

- [ ] **Step 1: Write the failing tests**

`static void test_write( void )`:

- For each observer of `test_read`, write the FrameSet to an empty `FitsChan`.
  Require `CTYPE1` `HPLN-TAN`, and `DSUN_OBS`, `HGLN_OBS`, `HGLT_OBS` and `RSUN_REF` exactly when the matching attributes are set.
  Reading the result must give the same ICRS positions within `1.0E-10` radians.
- A FrameSet with two HPC descriptions and different observers writes the primary, and leaves out the alternate, because FITS has one set of observer keywords.
- `System=HPR` survives a round trip.

`static void test_channels( void )`, for an HPC Frame:

- native and `XmlChan` round trips are equal by `astEqual`;
- `YamlChan` writes nothing and reports no error, as for other systems it cannot describe;
- `StcsChan`, given a Circle, writes an ICRS circle of the same radius.

- [ ] **Step 2: Run `testsolar`**

Expected: FAIL, because no `DSUN_OBS` card is written.

- [ ] **Step 3: Implement**

- `SkySys` writes `HPLN`/`HPLT` or `HRLN`/`HRLT`, and stores the observer keywords from the first Frame that has them.
  For a later Frame with a different observer it returns 0, which leaves out that description.
- The writer converts the stored items to degrees and metres, for the primary description only.

- [ ] **Step 4: Run the whole suite**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Start the new section with these subsections:

1. *Directions and Positions*: which class describes which coordinates, and why a conversion between them needs an observer.
2. *Solar Images*: read the header of Task 9 into a FrameSet, convert it to RA/Dec with `astSet( fs, "System=ICRS" )`, and align two images with `astConvert`.
3. *The Position of the Observer*: the three sources in the order of Task 7, and setting `SunObsLon`, `SunObsLat` and `SunObsDist`.
4. *Points to Watch*: observers far apart (Task 8), and the `BadSunObs` warning.

`test_manual` in `testsolar.c` runs the code of subsections 2 and 3, and checks its results against `anchors.txt`.
Build the manual with `pdflatex` as its Makefile rules do, and check that there are no undefined references.
Add `testsolar` to `PLAN.md`.

```shell
git add src/fitschan.c sun_master.tex PLAN.md ast_tester/testsolar.c
git commit -m "Write helioprojective coordinates and the solar observer to FITS headers"
```

---

## Part 3: `BodyFrame` for the Sun

### Task 11: `SlaMap` conversions to and from the surface of a body

**Files:**
- Modify: `src/slamap.c` (`MAX_SLA_ARGS` 186; codes 170; `CvtCode` and `CvtString` 924–1180; pair cancellation 2878; `SWAP_CODES` 3046; `Transform` 4116; the prologue of `astSlaAdd`)
- Test: `ast_tester/testslamap.c`, `ast_tester/testloaderhardening.c`

**Interfaces:**
- Consumes: `astBodyAxes` from Task 6.
- Produces: two public pairs of conversions, and `MAX_SLA_ARGS` 8.

| Name | Arguments | Converts |
| --- | --- | --- |
| `HSURF` | `PRA, PDEC, W, OBSX, OBSY, OBSZ, A, C` | ICRS direction to planetocentric longitude (east) and latitude |
| `SURFH` | the same | the inverse |
| `GRACEN` | `A, C` | planetographic to planetocentric latitude, with longitude unchanged |
| `CENGRA` | the same | the inverse |

- Angles are in radians.
  `OBSX`, `OBSY` and `OBSZ` run from the centre of the body to the observer, on ICRS axes, in metres.
  `A` and `C` are the equatorial and polar radii in metres.

- [ ] **Step 1: Write the failing tests**

In `testslamap.c`, use the eight Jupiter arguments and four directions in `anchors.txt`.

- The first three directions must give SPICE's longitude and latitude within `1.0E-9` radians, and return to the original direction within `1.0E-12` radians.
- The fourth misses the planet: both results are `AST__BAD`, with no error.
- `SURFH` for (−24.8734119937°, 0°), on the far side of Jupiter, gives `AST__BAD`.
- `GRACEN` with Mars radii 3396190 and 3376200 takes latitude 45° to 44.661768047° within `1.0E-11` radians, and leaves ±90° unchanged.
- `HSURF` followed by `SURFH` with the same arguments simplifies to a `UnitMap`; with one argument changed it does not.

In `testloaderhardening.c`, a dump of an `HSURF` step without its item `Sla1h` must be rejected with `AST__BADIN`.

- [ ] **Step 2: Run `testslamap` and `testloaderhardening`**

Expected: FAIL, because the conversion name is unknown.

- [ ] **Step 3: Implement**

The equations are `FromSky` in the prototype: scale the body to a unit sphere, take the nearer root for the point where the ray meets it, and require the point to face the observer.
Simplifying `HSURF` with `SURFH` removes the limit to points on the disc, as merging a projection with its inverse does; say so in the prologue.

- [ ] **Step 4: Run both tests and `ctest -R 'simplify|oracle'`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/slamap.c ast_tester/testslamap.c ast_tester/testloaderhardening.c
git commit -m "Add SlaMap conversions to and from the surface of a body"
```

### Task 12: The `BodyFrame` class

**Files:**
- Create: `src/bodyframe.c`, `src/bodyframe.h`, `src/fbodyframe.c`, `ast_tester/testbodyframe.c`
- Modify, wherever `DSBSpecFrame` appears: `CMakeLists.txt`, `Makefile.am`, `builddocs.in`, `src/globals.c`, `src/globals.h`, `src/loader.c`, `ast_par.source`
- Modify: `sun_master.tex` (the class hierarchy near 17940 and the class lists), `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`
- Create: `newsfragments/+bodyframe.feature`

**Interfaces:**
- Consumes: `astSunMeridian` and `astSunObserver`.
- Produces: `AstBodyFrame *astBodyFrame( const char *options, ... )`, `astIsABodyFrame`, and the Fortran `AST_BODYFRAME` and `AST_ISABODYFRAME`.
- Produces: `#define AST__BODYFIX 101` and `#define AST__STONYHURST 102`, chosen to differ from every `SkyFrame` code.
- Produces, in this part:

| Attribute | Values | Default |
| --- | --- | --- |
| `Body` | `Sun` only; anything else reports `AST__ATTIN` | `Sun` |
| `System` | `FIXED`, with `CARRINGTON` as another name for it, or `STONYHURST` | `FIXED` |
| `AlignSystem` | the same | `FIXED` |
| `Domain` | | `BODY` |

- [ ] **Step 1: Write the failing tests**

`testbodyframe.c`, with the `check` helper of `testsolar.c`:

- The class: `astIsABodyFrame` and `astIsASkyFrame` are true; the defaults are as above; native dump, copy and `astEqual` work; `System=ICRS` reports `AST__ATTIN`.
- `FIXED` to `STONYHURST` at Epoch MJD 59876.825488222414 with the default observer: longitude 203.159480° becomes 19.658705° within `1.0E-7` radians, and latitude is unchanged.
- Two `STONYHURST` Frames one day apart: with `AlignSystem=STONYHURST` the Mapping is a `UnitMap`; by default the longitude changes by between 13.1° and 13.3°.
- Axes: `astPermAxes` followed by `astConvert` gives latitude first; `astPickAxes` for one axis returns a basic Frame.
- A `BodyFrame` in a `CmpFrame` with a `SpecFrame` converts, with the axes in either order.
- `astDistance` between (0°, 0°) and (0°, 90°) is π/2.
- `FIXED` has labels `Carrington longitude` and `Heliographic latitude`, and the default format is decimal degrees.
- `SkyRefIs=Origin` reports `AST__ATTIN`: offset coordinates are not supported.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL to compile, because `astBodyFrame` is not declared.

- [ ] **Step 3: Implement**

Use `src/dsbspecframe.c` as the model for a class derived from a Frame class, including its thread-specific data.
Override `GetSystem`, `SetSystem`, `SystemCode`, `SystemString`, `ValidateSystem`, `GetAlignSystem`, `GetDomain`, `GetLabel`, `GetSymbol`, `GetTitle`, `GetFormat`, `Overlay`, `Match`, `SubFrame`, `SetSkyRefIs`, `Dump` and the attribute functions.

- `static AstMapping *ToFixed( AstBodyFrame *this, int *status )` returns the Mapping from the Frame's own coordinates to `FIXED`, planetocentric, east-positive ones.
  Every conversion on one body is one of these followed by the inverse of another.
- `SubFrame` handles selection of both axes itself, without calling `MakeSkyMapping`, and passes other selections to the parent.
- In this task, `SubFrame` returns 0 for a template that is a `SkyFrame` but not a `BodyFrame`, and `Match` returns 0 for such a target.

- [ ] **Step 4: Run `testbodyframe`, `testloaderhardening` and `testcorruptinput`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src CMakeLists.txt Makefile.am builddocs.in ast_par.source sun_master.tex ast_tester newsfragments
git commit -m "Add a BodyFrame class for positions on the Sun"
```

### Task 13: Conversion between the sky and the surface

**Files:**
- Modify: `src/bodyframe.c` (`Match`, `SubFrame`)
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: `HSURF` and `SURFH` from Task 11, and `astSunOrient` and `astSunObserver`.
- Produces: `static AstMapping *FromSky( AstBodyFrame *this, int *status );`, from ICRS directions to `FIXED` coordinates.

- [ ] **Step 1: Write the failing tests**

Give both files the reference table of Task 8 by moving it to a new header, `ast_tester/solar_reference.h`, listed under `noinst_HEADERS` in `ast_tester/Makefile.am`.

`static void test_surface( void )`, for each observer, date and point:

- HPC to `FIXED` and to `STONYHURST` agrees with sunpy within 0.2″ of heliographic angle.
- Going back gives the original HPC position within `1.0E-12` radians.
- The result is the same with the `BodyFrame` as the source or as the target of `astConvert`, and with latitude first on either side.

`static void test_surface_edges( void )`:

| Input | Must hold |
| --- | --- |
| 11 points along 1200″ north of disc centre | every result is `AST__BAD`; no error |
| a point 180° in longitude from the disc centre | `AST__BAD` in HPC |
| an ICRS Frame at midnight, pointing away from the Sun | converts; every result is `AST__BAD` |
| `SunRadius=6.96E8` on the HPC Frame, not set on the `BodyFrame` | the result has `SunRadius` 6.96E8 |
| `System=Unknown` to `BodyFrame`, either way | `NULL` |
| (HPC, wavelength) to (frequency, `STONYHURST`) in `CmpFrame`s | converts and returns, as in the prototype |
| HPC to `FIXED` to HPC, simplified | `UnitMap` |
| both points of observer 2, to `FIXED`, to observer 1 | within 0.6″ of the two positions under "Second observer to the first" in `anchors.txt` |

The last row is not exact because the Sun rotates during the extra light time, which AST follows and sunpy does not; the proposal explains this.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL, because `astConvert` returns `NULL`.

- [ ] **Step 3: Implement**

- `Match`, for a target that contains a `SkyFrame` which is not a `BodyFrame`: match an ICRS `SkyFrame` that has the template's `Permute`, `MinAxes`, `MaxAxes`, `MatchEnd` and `Domain`, then add `FromSky` and the inverse of `ToFixed`.
- `SubFrame`, for a template that is a `SkyFrame` but not a `BodyFrame`: `ToFixed`, the inverse of `FromSky`, then the `astConvert` Mapping from ICRS to the template.
- The observer, `Epoch` and `SunRadius` come from the `SkyFrame` if set there, otherwise from the `BodyFrame`.
- Neither function calls `astConvert` between a `SkyFrame` and a `BodyFrame`, which would recurse.

- [ ] **Step 4: Run `testbodyframe`, `testsolar` and `ctest -R 'frame|convert'`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src/bodyframe.c ast_tester
git commit -m "Convert between directions on the sky and positions on the Sun"
```

### Task 14: Heliographic FITS headers, and the rest of AST

**Files:**
- Modify: `src/fitschan.c` (`IsASkyFrame` 1746; `WcsSkyFrame` 40405; WCSNAME 40282; `SkySys` 30928)
- Modify: `src/stcschan.c` (the `issky` tests near 691 and 6957), `src/xmlchan.c` (the STC functions that test `astIsASkyFrame`), `src/yamlchan.c:17820`
- Modify: `sun_master.tex`, `PLAN.md`
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: `SunObserver` from Task 9.
- Produces: `WcsSkyFrame` returns a `BodyFrame`, as an `AstSkyFrame *`, for codes `CR` and `HG`.

- [ ] **Step 1: Write the failing tests**

`static void test_fits( void )`:

- A full-disc map, `CRLN-CAR`/`CRLT-CAR` with 1° pixels, reads as a `BodyFrame` with `Body` `Sun` and `System` `FIXED`.
  `HGLN`/`HGLT` gives `STONYHURST`.
- `CRLN-CEA` with an SDO-style observer converts to HPC: Carrington (139.708944°, −23.123011°) gives HPC (0.0833332746°, −0.1249996695°) for observer 3, within 0.01″.
- Each header survives a round trip, with its `CTYPE`, observer and `RSUN_REF`.
- A header with an `HPLN` primary and a `CRLN` alternate reads into one FrameSet, and `astConvert` between its two Frames succeeds.
- `WCSNAME='Carrington Heliographic'` becomes the Title, and `Domain` stays `BODY`.

`static void test_other_classes( void )`, for a `FIXED` Frame:

- `astWrite` returns 0, without an error, when `YamlChan` is given the Frame and when `StcsChan` is given a Circle in it.
- Native and `XmlChan` round trips are equal.
- A Circle of 5° contains its centre; `astMapRegion` takes it from HPC to `FIXED`; `astOverlap` works between two such Regions.
- `astGrid` through `grf_log`, with the header of observer 1 converted to `FIXED`, draws without error.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL, because the Frame's class is `SkyFrame`.

- [ ] **Step 3: Implement**

- `IsASkyFrame` becomes true for a `BodyFrame` whatever its `Domain`.
- In the Channel files, make a test for `astIsASkyFrame` that is really asking about the sky exclude `BodyFrame`.
  Leave tests that ask only whether values are longitude and latitude in radians.
  The sites are listed below; look at each one and record the answer in the commit message.

```text
box.c:3911  moc.c:4466  plot.c:20549  polygon.c:1862,2839  region.c:3541
stcschan.c:691,2134  xmlchan.c:1599,1606,2606,2779,3082,3212,3841,6278
yamlchan.c:17413,17422,17820
```

- [ ] **Step 4: Run the whole suite**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Add `CRLN` and `HGLN` to the keyword table.
Add `(BodyFrames)` to the title of the new section, and these subsections before *Points to Watch*:

- *The BodyFrame Model* and *Creating a BodyFrame*, following the same subsections for the TimeFrame;
- *Positions on the Sun*: convert an image to Carrington coordinates, draw a Carrington grid over it with a Plot, and find where a feature seen by one observer appears to another.

Add to *Points to Watch* that positions off the disc become `AST__BAD`, and that the Sun is taken to rotate rigidly.
`test_manual` in `testbodyframe.c` runs this code.

```shell
git add src sun_master.tex PLAN.md ast_tester
git commit -m "Read and write heliographic coordinates in FITS headers"
```

---

## Part 4: the Moon and planets

### Task 15: Bodies, shapes and longitude conventions

**Files:**
- Modify: `src/bodypos.c`, `src/bodypos.h`, `src/bodyframe.c`, `src/bodyframe.h`
- Create: `newsfragments/+planetary-maps.feature`
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: `GRACEN` and `CENGRA` from Task 11, and `ToFixed` from Task 12.
- Produces, in `bodypos.h`:

```c
typedef struct AstBodyInfo {
   const char *name;       /* English name */
   const char *code;       /* FITS code */
   double a;               /* Equatorial radius (m) */
   double c;               /* Polar radius (m) */
   int west;               /* Planetographic longitude increases westwards? */
} AstBodyInfo;
/* Both return NULL if there is no match. A code shared by many bodies ("ST") never matches. */
const AstBodyInfo *astBodyByName_( const char *name, int *status );
const AstBodyInfo *astBodyByCode_( const char *code, int *status );
```

| Body | Code | a (km) | c (km) | West |
| --- | --- | --- | --- | --- |
| Sun | CR | 695700 | 695700 | no |
| Mercury | ME | 2439.4 | 2439.4 | yes |
| Venus | VE | 6051.8 | 6051.8 | no |
| Earth | EA | 6378.1366 | 6356.7519 | no |
| Moon | SE | 1737.4 | 1737.4 | no |
| Mars | MA | 3396.19 | 3376.20 | yes |
| Jupiter | JU | 71492 | 66854 | yes |
| Saturn | SA | 60268 | 54364 | yes |
| Uranus | UR | 25559 | 24973 | no |
| Neptune | NE | 24764 | 24341 | yes |

These are the values in the IAU report for 2015 (Archinal et al. 2018, tables 4 and 5).
For Mercury it recommends a sphere for maps, and gives 2440.53 and 2438.26 only for comparison; SPICE and PROJ use the latter.

The table also holds the moons whose rotation is in table 2 of that report, with code `ST` and both radii `AST__BAD`.
Longitude is westwards if the rate of `W` is positive, and eastwards if it is negative:

- west: Phobos, Deimos, Metis, Adrastea, Amalthea, Thebe, Io, Europa, Ganymede, Callisto, Pan, Atlas, Prometheus, Pandora, Epimetheus, Janus, Mimas, Enceladus, Tethys, Telesto, Calypso, Dione, Helene, Rhea, Titan, Iapetus, Phoebe, Naiad, Thalassa, Despina, Galatea, Larissa, Proteus;
- east: Cordelia, Ophelia, Bianca, Cressida, Desdemona, Juliet, Portia, Rosalind, Belinda, Puck, Miranda, Ariel, Umbriel, Titania, Oberon, Triton;
- east, because the report treats it as it does a dwarf planet: Charon.

- Produces these attributes, replacing the limit on `Body` in Task 12:

| Attribute | Values | Default |
| --- | --- | --- |
| `Body` | any name; those in the table are matched ignoring case, and returned as spelled there | `Sun` |
| `BodyCode` | two letters | from the table; blank for other bodies |
| `LatType` | `Centric` or `Graphic` | `Centric` |
| `LonDir` | `East` or `West` | `West` if `LatType` is `Graphic` and the table says so, otherwise `East` |
| `RadiusA`, `RadiusB`, `RadiusC` | metres, > 0 | from the table, with B equal to A; `SunRadius` for the Sun; `AST__BAD` for other bodies |

- [ ] **Step 1: Write the failing tests**

- Mars, `Graphic` (30° west, 45°) to `Centric`: (330° east, 44.661768047°) within `1.0E-11` radians, and back.
- Jupiter, the same latitude: 41.168393964°.
- Mars, `Graphic` and `LonDir=East`, to `Centric`: longitude is unchanged.
- The Moon, `Graphic` to `Centric`: a `UnitMap`.
- Mars to Moon, Mars to Sun, Mars to ICRS, and Mars to HPC all return `NULL`, in both directions.
- `Body=mars` is returned as `Mars`.
- With `LatType=Graphic`, `LonDir` is `West` for Mercury, Mars, Neptune, Io and Titan, and `East` for the Earth, the Moon, Venus, Uranus, Titania, Triton, Charon and Ceres.
  With `LatType=Centric` it is `East` for all of them.
- `Body=Ceres` with no radii: `Centric` to `Centric` converts, `Graphic` to `Centric` returns `NULL`, and does convert once `RadiusA` and `RadiusC` are set.
- `RadiusB` different from `RadiusA`: `Graphic` to `Centric` returns `NULL`.
- `System=STONYHURST` with `Body=Mars` reports `AST__ATTIN` when the Frame is converted.
- All attributes survive a native dump, a copy and `astEqual`.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL, because `Body=Mars` is refused.

- [ ] **Step 3: Implement**

`ToFixed` applies `LonDir`, then `GRACEN`, then the change from `STONYHURST`.
When the template and target give different radii, use each Frame's own.
Labels become, for example, `Mars planetographic longitude (west)`.

- [ ] **Step 4: Run `testbodyframe`**

Expected: PASS.

- [ ] **Step 5: Commit**

```shell
git add src ast_tester/testbodyframe.c newsfragments
git commit -m "Describe positions on the Moon and planets with BodyFrame"
```

### Task 16: Planetary FITS headers

**Files:**
- Modify: `src/fitschan.c` (`FitsStore`; `WcsFcRead`; `WcsSkyFrame`; `SkySys`; the FITS-WCS writer)
- Modify: `sun_master.tex`, `PLAN.md`
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: `astBodyByCode`, and the attributes of Task 15.
- Produces: `FitsStore` items `aradius`, `bradius` and `cradius`, each `double ***`, in metres.

- [ ] **Step 1: Write the failing tests**

Read a `MALN-CAR`/`MALT-CAR` header with `A_RADIUS=3396190.0`, `B_RADIUS=3396190.0`, `C_RADIUS=3376200.0`, `CRVAL1=40.0`, `CRPIX` (180.5, 90.5) and `CDELT` 0.2, with each of these names:

| `WCSNAME` | `LatType` | `LonDir` |
| --- | --- | --- |
| `Planetocentric body-fixed (bodycentric)` | `Centric` | `East` |
| `PLANETOCENTRIC` | `Centric` | `East` |
| `Planetographic` | `Graphic` | `West`, with a `NoLonDir` warning |
| `Planetographic, positive west` | `Graphic` | `West` |
| `Planetographic, East positive` | `Graphic` | `East` |
| `Bodycentric, positive west` | `Centric` | `West` |
| absent | `Graphic` | `West`, with a `NoLonDir` warning |

- Pixel (200.5, 90.5) has longitude 44° in every case.
  Converted to `Body=Mars` (planetocentric, east-positive), it is 44° where `LonDir` is `East` and 316° where it is `West`.
- With `VELN` and `WCSNAME='Planetographic'`, `LonDir` is `East` and there is no warning.
- With `STLN` and no `WCSNAME`, `OBJECT='Io'` gives `West` and `OBJECT='Titania'` gives `East`.
  An `OBJECT` that is not in the table gives `East`, with a `NoLonDir` warning.
- `f = astGetFrame( fs, AST__CURRENT ); astSet( f, "LonDir=East" );` on the header with no `WCSNAME` leaves the pixel at 44° and converts it to 44° east.
- Every header written states the direction: `Mars planetographic, positive west` for the third row.
- `LatType`, `LonDir`, `Body` and the radii survive a round trip.
- `SELN`, `MELN`, `VELN`, `JULN`, `SALN`, `URLN`, `NELN` and `EALN` give the bodies in the table.
- `ASLN` with `OBJECT='Ceres'` gives `Body` `Ceres` and `BodyCode` `AS`, and survives a round trip.
  With no `OBJECT`, `Body` is `AS`.
- A `BodyFrame` whose `BodyCode` is blank is not written: `astWrite` returns 0 without an error.
- A map of Mars written over a header that held a map of Jupiter leaves none of Jupiter's radii behind.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL, because `MALN` gives `System=Unknown`.

- [ ] **Step 3: Implement**

- `WcsSkyFrame` uses `astBodyByCode`, and takes the name from `OBJECT` for `ST`, `AS` and `CO`.
- `LatType` is `Centric` if `WCSNAME` contains `centric`, ignoring case, and `Graphic` if not.
  This accepts the `bodycentric` that astropy writes and the `ocentric` that Marmo et al. use.
  `WCSNAME` sets the Title but not the `Domain`.
- Set `LonDir` only if `WCSNAME` contains one of the words `east` and `west`, ignoring case, and not both.
  Otherwise leave it unset, so that the rule in `BodyFrame` applies.
- Issue `NoLonDir` if the direction was not given, `LatType` is `Graphic`, and either the rule gives `West` or the code is `ST` and the body is not in the table.
  The message names the body and the direction that was assumed.
  Add it to `ALLWARNINGS` and to the `Warnings` attribute.
- When writing, `WCSNAME` is `<Body> bodycentric` or `<Body> planetographic`, followed by `, positive east` or `, positive west`.
- Write all three radii when they are known, and `OBJECT` only for `ST`, `AS` and `CO` when the header has none.

- [ ] **Step 4: Run the whole suite**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Add the planetary keywords to the table, and a subsection *Maps of the Moon and Planets* to the new section.
It reads a map of Mars, converts it between planetographic and planetocentric coordinates, and explains the IAU rule for the direction of longitude.
Add this code to `test_manual`.
Say also, in *Points to Watch*, that:

- some software uses east for planetographic longitude and does not say so in the header, which the `NoLonDir` warning is there to catch;
- how to correct that, by setting `LonDir` through a pointer to the Frame and not to the FrameSet, as in the test;
- longitude on dwarf planets, asteroids and comets always increases eastwards;
- AST cannot tell Jupiter's rotation systems I, II and III apart, so it aligns maps that use different ones as if they were the same.

```shell
git add src/fitschan.c sun_master.tex PLAN.md ast_tester/testbodyframe.c
git commit -m "Read and write planetary maps in FITS headers"
```

### Task 16b: Figures of solar and planetary coordinate grids

**Files:**
- Create: `solargrid.pdf` and `marsgrid.pdf`, in both `sun210_figures/` and `sun211_figures/`, and `ast_tester/gen_manual_figures.c`, which draws them
- Modify: `sun_master.tex`, `Makefile.am`, `ast_tester/CMakeLists.txt`, `PLAN.md`
- Test: `ast_tester/testbodyframe.c`

The Plot class needs no change: grids of helioprojective, Stonyhurst and Carrington coordinates already draw correctly on images, on part of the disc, and on cylindrical, polar and orthographic maps.

- [ ] **Step 1: Draw the figures with PLplot**, which writes PDF directly

  - *The Sun*: an image of the whole disc, with helioprojective arcseconds around the border and a Stonyhurst grid with lines every 15° over the disc in a second colour.
    `Border=1` in the second Plot draws the limb.
  - *Mars*: an orthographic map with planetographic coordinates, read from a `MALN-SIN`/`MALT-SIN` header, with longitude increasing to the left.

  The generator is built only if PLplot is found, and is not run as a test.

- [ ] **Step 2: Show the statements that draw them in the manual**, in C and Fortran, and run the same statements in `test_manual`

  Say how to draw the limb and how to set the spacing of the lines.

- [ ] **Step 3: Check three crossings of grid lines in each figure** against sunpy and astropy, and look at the typeset pages

- [ ] **Step 4: Commit**

```shell
git add sun210_figures sun211_figures sun_master.tex Makefile.am PLAN.md ast_tester
git commit -m "Add figures of solar and planetary coordinate grids to the manual"
```

---

### Task 17: Compare with other software, and remove the prototype

**Files:**
- Modify, then delete: the directory of the prototype
- Modify: `docs/issues/2026-12-24-solar-coordinate-support.md`

- [ ] **Step 1: Point the drivers at the library**

In `checks/`, use the public `astBodyFrame` instead of the declaration in `common.h`, and change `BodySystem=Stonyhurst` to `System=Stonyhurst`.
Leave out the `spice` check of planetary images, which this plan does not support; Task 11 covers those equations.

- [ ] **Step 2: Run `checks/run.sh` as its README describes, against a `RelWithDebInfo` build**

Expected, for the headers listed in the proposal:

| Check | Largest difference allowed |
| --- | --- |
| `solar`, HPC against wcslib | `1.0E-7`″ |
| `solar`, ICRS against sunpy | 0.005″ |
| `solar`, `CR` and `HG` against sunpy | 0.2″, with no `MASK`; not the Aditya header (`SUT_T24…`), whose observer is now ignored |
| `projections`, against wcslib and astropy | `1.0E-8`″ |
| `observers`, through the surface | 0.6″ |

Also convert the primary HPC description of the DKIST header to RA/Dec and compare it with the header's own RA/Dec alternate.
Expected: about 1.4″ at every point, the same offset that sunpy shows.
The cause is not known, so record it and do not try to remove it.

- [ ] **Step 3: Write the library's own headers for wcslib to read**

Extend `solar.py` to write each FrameSet with AST, read it with `astropy.wcs.WCS`, and require the same pixel positions within `1.0E-6` pixels and the same `wcs.wcs.aux` observer within `1.0E-9` of its value.

- [ ] **Step 4: Record the results and remove the prototype**

Add the measured values to the proposal as a table headed "Final comparison", then delete the prototype directory.
Its history stays in git.

- [ ] **Step 5: Run the whole suite, on the sanitizer build and on a `Release` build, and commit**

```shell
git add docs
git commit -m "Record the comparison with wcslib and sunpy, and remove the prototype"
```

---

## Part 5: headers from GDAL and astropy

### Task 18: Recognise maps written by GDAL

GDAL does not name itself in a header, but writes a combination that nothing else is known to write.
Its positions are often wrong, in ways that cannot be put right from the header, so AST corrects the direction of longitude only.

**Files:**
- Modify: `src/fitschan.c` (`WcsSkyFrame`, `ALLWARNINGS`, the `Warnings` attribute)
- Modify: `sun_master.tex`, `PLAN.md`
- Create: `newsfragments/+gdal-maps.feature`
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: `NoLonDir` and the reading rules of Task 16.
- Produces: `static int IsGdalMap( AstFitsChan *this, const char *method, const char *class, int *status );`
  It returns 1 if the primary description has all of these:
  - `CTYPE1` and `CTYPE2` of the form `xxLN-` and `xxLT-`, with `xx` a code in the table of Task 15 other than `CR`;
  - `A_RADIUS`, `B_RADIUS` and `C_RADIUS`;
  - `PC1_1` equal to 1, `PC2_2` equal to −1, and `CDELT2` less than zero;
  - no `WCSNAME`, `CUNIT1` or `CUNIT2`.
- Produces: the warning name `BadGDAL`.

- [ ] **Step 1: Write the failing test**

Add `static void test_gdal( void )`, using this header, which GDAL 3.13.4 wrote for a global map of Mars.

```text
NAXIS1  =                  360
NAXIS2  =                  180
OBJECT  = 'Mars    '
A_RADIUS=             3396190.
B_RADIUS=             3396190.
C_RADIUS=             3396190.
CTYPE1  = 'MALN-CAR'
CTYPE2  = 'MALT-CAR'
CRVAL1  =                   0.
CRVAL2  =                   0.
CRPIX1  =                180.5
CRPIX2  =                 90.5
CDELT1  =                   1.
CDELT2  =                  -1.
PC1_1   =                   1.
PC1_2   =                   0.
PC2_1   =                  -0.
PC2_2   =                  -1.
```

- `LonDir` is `East`, and pixel (211, 131) converts to 30.5° east, 40.5° north in `Body=Mars`.
- With `Warnings=BadGDAL NoLonDir` there is one `BadGDAL` warning, and no `NoLonDir` warning.
- With `C_RADIUS=3376200.`, `LonDir` is `West`, with both warnings: GDAL gives the same header to a map in the west-positive IAU system, which always has an ellipsoid.
- Each of these changes alone makes `LonDir` `West`, with no `BadGDAL` warning: `PC2_2=1.` with `CDELT2=1.`; adding `CUNIT1='deg'`; adding `WCSNAME='Planetographic'`; removing `B_RADIUS`.
- With `OBJECT='Moon'` and `SELN`/`SELT`, there is a `BadGDAL` warning and `LonDir` is `East`.
- Writing the FrameSet to the same `FitsChan` and reading it again gives the same positions, and no `BadGDAL` warning.

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL, because `LonDir` is `West`.

- [ ] **Step 3: Implement**

- If `IsGdalMap` is true, issue `BadGDAL`, and set `LonDir` to `East` if `A_RADIUS` equals `C_RADIUS`.
- The warning says that the header seems to have been written by GDAL, and that its positions are only reliable for a map centred on longitude zero and the equator.
- Do not change any position.

- [ ] **Step 4: Run `testbodyframe`**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Add a subsection *Maps Written by GDAL* after *Points to Watch*, saying:

- how AST recognises them, and what it does;
- that in GDAL 3.3 and later (tested with 3.13.4) `CRPIX2` is wrong unless the map is centred on the equator, `CRPIX1` is wrong unless it is centred on longitude zero, and a central longitude above 180° is written 180° too small;
- that earlier versions store the rows in the opposite order with the same header, so that north and south are exchanged;
- that every body except the Moon and the planets is labelled as the Earth;
- that a map should therefore be checked against a known feature, or converted from its original format by other means.

```shell
git add src/fitschan.c sun_master.tex PLAN.md ast_tester/testbodyframe.c newsfragments
git commit -m "Recognise planetary maps written by GDAL"
```

### Task 19: Recognise maps written by astropy

**Files:**
- Modify: `src/fitschan.c` (`WcsSkyFrame`), `sun_master.tex`
- Create: `newsfragments/+astropy-maps.feature`
- Test: `ast_tester/testbodyframe.c`

**Interfaces:**
- Consumes: the reading rules of Task 16.

- [ ] **Step 1: Write the failing test**

`celestial_frame_to_wcs` in astropy writes exactly `WCSNAME = 'Planetographic Body-Fixed'` or `'Bodycentric Body-Fixed'`, and its longitudes are always east-positive.
Add `static void test_astropy( void )`, using the Mars header of Task 16:

| `WCSNAME` | `LatType` | `LonDir` | `NoLonDir` warning |
| --- | --- | --- | --- |
| `Planetographic Body-Fixed` | `Graphic` | `East` | no |
| `Bodycentric Body-Fixed` | `Centric` | `East` | no |
| `Planetographic body-fixed` | `Graphic` | `West` | yes |

- [ ] **Step 2: Run `testbodyframe`**

Expected: FAIL on the first row.

- [ ] **Step 3: Implement**

Compare the whole name, including case, and allow only trailing spaces.
The comment says that astropy writes this name, and always measures longitude eastwards.

- [ ] **Step 4: Run the whole suite, on the sanitizer build and on a `Release` build**

Expected: PASS.

- [ ] **Step 5: Document and commit**

Add to *Points to Watch* that AST recognises this name, and that astropy ignores the direction which AST writes in `WCSNAME`, so it reads a west-positive map from AST as east-positive.

```shell
git add src/fitschan.c sun_master.tex ast_tester/testbodyframe.c newsfragments
git commit -m "Recognise planetary maps written by astropy"
```

## Left out

These are in the proposal's stage 5 or its list of things not proposed, and no task covers them:

- planetary images to surface coordinates, which need the position of the planet;
- `Solar-X` and similar axis names, which are intended as later work (see question 10 of the proposal);
- the corrections that Carrington maps from HMI, MDI and GONG need, such as units of `Sine Latitude`, which are intended as later work too;
- the STC and gWCS descriptions of solar frames;
- offset coordinates (`SkyRef`) in a `BodyFrame`;
- a `FitsChan` attribute to read planetographic longitude as east-positive when the header does not say.
  It would sit beside `CarLin` and `PolyTan`, and can be added when real data need it or to compare directly with astropy.
