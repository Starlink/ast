# Plan: AST Test Coverage Enhancements

## Context

The CMake build originally had a single minimal installation test (`ast_test.c`).
The `ast_tester/` directory contains 10 C test programs and 32 Fortran test
programs that were only runnable via a Starlink-specific tcsh script. Many AST
classes had no C test coverage — their only tests were Fortran programs
depending on Starlink libraries (EMS, CHR, PSX). The goal is to:

1. Add the existing C tests to the CMake build
2. Convert Fortran tests to C to eliminate the Fortran/Starlink dependency

## Current status: 150 default tests + 21 conditional (PLplot) + 1 optional huge stress test

| Phase | Status |
|-------|--------|
| Phase 1: Add existing C tests to CMake | **Complete** |
| Phase 2 Batch 1: Simple Fortran conversions | **Complete** (8 tests) |
| Phase 2 Batch 2: Medium Fortran conversions | **Complete** (6 tests) |
| Phase 2 Batch 3: Larger Fortran conversions | **Complete** (5 tests) |
| Phase 2 Batch 4: Checkdump-pattern tests | **Complete** (4 tests) |
| Phase 2 Batch 5: Channel-callback tests | **Complete** |
| Phase 2 Batch 6: Huge/manual stress tests | **Complete** (1 test) |
| Phase 2 Batch 7: Final large tests | **Complete** (2 tests) |
| Phase 2 Batch 8: WCS-conversion regression harness | **Complete** (14 tests from wcsconverter.f) |
| Phase 2 Batch 9: Simplify regression harness | **Complete** (3 tests from simplify.f) |
| Phase 2 Batch 10: Plotter smoke tests | **Complete** (20 tests, conditional on PLplot) |
| Phase 2 Batch 11: .head native round-trip tests | **Complete** (20 wcsconv tests from .head files) |
| Phase 2 Batch 12: Grid smoke tests (no PLplot) | **Complete** (21 tests via logging GRF plugin) |
| Phase 2 Batch 13: Resample / QuadApprox coverage | **Complete** (1 test) |
| Phase 2 Batch 14: astMask sky-curvature coverage | **Complete** (1 test) |
| Phase 2 Batch 15: Plot3D logging tests (no PLplot) | **Complete** (32 tests via the logging grf and grf3d plugins) |
| Phase 3: CI integration | **Complete** (tests run via ctest) |

### Test inventory (150 default + 21 conditional PLplot + 1 optional)

**Original test (1):**
- ast_test — minimal installation check

**Existing C tests added to CMake (10):**
- testerror, testobject, testconvert, testresimp, testaxis, testframe,
  testunitnorm, testsplinemap_c, testyamlchan (conditional), testthreads (conditional)

**Fortran tests converted to C (59 default + 20 conditional + 1 optional):**
- Batch 1: testzoommap, testnormmap, testmapping, testskyframe, testcmpframe,
  testlutmap, testratemap, testchannel
- Batch 2: testrate, testspecframe, testflux, testspecflux, testcmpmap, testpolymap
- Batch 3: testchebymap, testunitnormmap, testtrangrid, testmoc, testfitstable
- Batch 4: testframeset, testswitchmap, testtime, testkeymap
- Batch 5: testmocchan, testxmlchan, testtable, teststcschan, testfitschan
- Batch 6: testregions, testrebinseq, testplotter (conditional on PLplot)
- Batch 7: testrebin, teststc
- Batch 8: 14 × wcsconv_* regression-diff tests driven by ported wcsconverter.c
- Batch 9: 3 × simplify_* + 3 × simplify_*_astequal regression-diff tests driven by ported simplify.c
- Batch 10: 20 × plotter_* smoke tests (conditional on PLplot) — run testplotter
  on each .head file with .attr/.fattr/.box companions to verify astGrid doesn't crash
- Batch 11: 20 × wcsconv_*_native_astequal tests — round-trip .head files through
  wcsconverter in native encoding and verify semantic equivalence via ast_astequal

**Grid smoke tests using logging GRF (21 default):**
- Batch 12: testgrid + 20 × grid_* smoke tests — run testgrid on each .head
  file using the logging GRF plugin (grf_log.c) which provides a virtual
  viewport with no PLplot dependency. Same .head/.attr/.fattr/.box fixtures
  as Batch 10.

**Coverage gap tests (3 default):**
- Batch 13: testresample — exercises astResampleD/F/I across 10 interpolation
  schemes (NEAREST, LINEAR, SINC, SINCSINC, SINCCOS, SINCGAUSS, GAUSS, SOMB,
  SOMBCOS, BLOCKAVE), plus bad-pixel handling, variance propagation,
  AST__NOBAD flag, and astQuadApprox.
- Batch 14: testregionmasking — verifies how astMask treats the great-circle
  edges of a Polygon defined in a SkyFrame. Establishes a projection-independent
  ground truth by classifying each pixel centre directly (map pixel to sky, ask
  the Polygon via astTran2), then compares against astMask. Confirms that for a
  CAR projection the default (SimpVertices=1) mask linearises the curved edges
  (wrong at 467/38036 interior pixels in the test geometry) while SimpVertices=0
  reproduces the curved boundary exactly; for TAN both agree because gnomonic
  maps great circles to straight lines. The CAR and TAN GRID<->SKY FrameSets are
  embedded as native serialised strings (read back with astFromString) so the
  test does not depend on the FitsChan class.
- Batch 15: testchebyinverse — exercises the protected building blocks of the
  ChebyMap iterative inverse (astGetJacobian and astLinearGuess), the
  evaluable domain reported by the public astChebyDomain, and the bounded
  solver in the ChebyMap class. Built
  with INTERNAL_HEADERS because it calls protected methods; checks the
  Chebyshev derivative basis against an independent T_n' = n U_(n-1)
  reference, the affine seed, endpoint and degenerate iteration domains, the
  bad-value and exhaustion behaviour of the bounded solver against the
  historical unbounded one, the singular-seed path against the closed-form
  positive root of an even quartic, the solver against the closed-form
  inverses of a cubic and of a two-dimensional quadratic shear, and cache
  transfer through copy, dump and astPolyTran.
- Batch 16: testmaskboundary — checks that astMask honours the Closed
  attribute. Box, Interval, Circle, Ellipse, Polygon and PointList Regions
  (and CmpRegions with components of differing Closed values) are placed so
  that their boundaries pass through pixel centres, and for every combination
  of Closed and Negated (Negated only for a PointList, which ignores Closed)
  the "inside" and "outside" masks must be complements of each other, with
  the returned counts matching them, and the "inside" mask must equal the
  membership given by astTran2. For a Polygon that comparison covers only
  the pixel centres within its bounding box, because astTran2 can misreport
  points beyond a vertex on the line from the interior reference point
  through it, and which points depends on the compiler (four beyond a vertex
  of the triangle here, 20 on a diagonal of the square elsewhere); the
  vertices sit at the corners of the bounding boxes so all such points are
  outside them. Scaled by 10, the bounding boxes exceed the 1024 pixels
  above which astResample simplifies the Region; the astTran2 comparison is
  then skipped for the Ellipse (simplification rounds its parameters). The
  Box and Circle are also scaled by 180 so that astMask classifies their
  bounding boxes in several chunks, and the case from issue 125 is
  reproduced: a Polygon in a SkyFrame masked through a TAN Mapping with 0.1
  arcsecond pixels, whose edges pass 4.8E-11 radians outside 40 pixel
  centres. Also checks that astMask leaves Closed and Negated unchanged.
- Batch 17: testmocboundary — checks that a Moc made by astAddRegion honours
  the Closed attribute of the Region at cell centres on its boundary. A
  Polygon with edges along the equator and along two meridians puts 11
  HEALPix order-5 cell centres on its boundary. It is used as supplied,
  negated and with its vertices in clockwise order, and so is the sky outside
  it and a second Polygon (a CmpRegion that is not negated but extends beyond
  the box round its boundary), for both values of Closed and with MinOrder
  both equal to MaxOrder and at its default. A Polygon ringing the north
  pole, searched in an XPH projection whose gore boundaries cut cells in
  half, covers the test points that are not on the sky when the cells
  outside it are found. At every one of the 12288 order-5 cell centres,
  found from the HEALPix ring formulae, the Moc must agree with astTran2 on
  the Region. With MinOrder two orders above MaxOrder, the Moc must hold
  every cell all of whose MinOrder centres are inside the Region and no cell
  none of which are, judged from a Moc at the finer order, for the Region
  and its negation. Also checks that astAddRegion leaves Closed and Negated
  unchanged.

**Plot3D coverage (32 default):**
- Batch 15: testgrf3dlog + testplot3dlog + 28 × plot3dlog_* cases — a logging
  grf3d plugin (grf3d_log.c) with no PLplot dependency logs every 3D graphics
  call and can draw an SVG through a camera. testgrf3dlog pins the module's
  log formats, attribute handling, text-plane metrics and SVG projection
  directly. testplot3dlog builds a Plot3D from a fixture, checks its
  serialisation round trip, and performs grid/border/text/mark/outline and
  frame-editing actions; each row of fixtures/plot3d/cases.txt compares the
  resulting log byte for byte and the dump through compare_dumps with
  committed references, covering every RootCorner value, Norm, per-plane and
  axis-3 attributes, ignored attributes, Gap/MinTick, a FITS spectral cube,
  SetCurrent and RemoveFrame, a non-unit graphics box, the refused Plot
  methods, a Plot3D over a Region and fixed-camera SVG pictures. The logs are
  the oracle for the Rust port's Plot3D. The cases exposed and now guard four
  fixes: two plot.c reads past supplied tick arrays, the Plot3D tick hand-off
  for corners whose sky-plane Plot fell back to interior labelling, and the
  missing CmpFrame Equal that made a Plot3D over a Region unequal to its own
  round trip (asserted directly in testcmpframe). Before committing a new `.dump` reference, run its test in a
  build configured with `-DCMAKE_C_FLAGS="-march=haswell -ffp-contract=fast"`
  (the `build-fma` recipe): compare_dumps allows 4 ULP, and a WinMap shift
  computed from a non-exact scale moves by more than that between fused and
  unfused builds. Choose box values with exact coefficients instead.
- Batch 15 (continued): testplot3dattr + testgrflog + the svg_erase case — the
  Rust port's review of the oracle found two Plot3D defects it recorded as
  correct: the _XZ and _YZ attribute suffixes reached each other's Plot, and a
  set Norm was dumped with its set flag clear so it never read back (and Equal
  did not compare Norm). Both are fixed; testplot3dattr reads the Plot3D's own
  dump to see which Plot a suffixed attribute reached and round-trips Norm, and
  the planes, norm and svg_behind references are regenerated. The logging
  modules' SVG gained what the port's SvgGrf draws: escaped text, 2D text
  turned the right way in whole degrees (the twenty plot/expected SVGs
  regenerated), and a black polygon under each text by default, as the
  PGPLOT backend erases (astGrfLogSetSvgErase( 0 ) and
  astGrf3DLogSetSvgErase( 0 ) turn it off; --no-erase in testgrid and
  testplot3dlog; a ninth cases.txt field, "0" for svg_noerase). testgrflog
  is the 2D module's SVG unit test.
  Plan: docs/superpowers/plans/2026-11-29-plot3d-oracle-fixes.md.

**New C-only regression tests (no Fortran original):**
- testplotattr — a newly created Plot reports no attribute as set: ForceExterior
  was never initialised as unset in astInitPlot, so astTest said it was set to
  zero and every Plot dump carried FrcExt = 0, which also stopped Plot3D from
  telling whether the user had chosen a value. Uses the logging GRF module.
- testslamap — SlaMap transform with an undefined (AST__BAD) conversion
  argument must return AST__BAD outputs rather than NaN; FK45Z and FK54Z agree
  with ERFA's eraFk45z and eraFk54z, including FK54Z away from B1950.
  PREC and EQECL agree with ERFA's IAU 2006 precession without frame bias, including PREC with an epoch of exactly 2000.0 and from 2000.0 to 2000.0.
- testspecmap — astSpecAdd reads only the arguments the caller supplies:
  TPF2HL's six documented arguments in a six-element array, which
  AddressSanitizer checks.
  astRate must match a numerical derivative for every conversion, in both directions and for a chain of them, and return AST__BAD where the conversion gives no value.
  Spectral FITS headers with units that have a prefix, such as km/s, must have the scale that CDELT gives.
- testwinmap — WinMap simplification with terms smaller than 1e-12, as a spectral axis in joules has: a small shift survives; ShiftMap(-CRPIX), ZoomMap(CDELT), ShiftMap(CRVAL) maps CRPIX to CRVAL; WinMaps whose small shifts differ are neither canceled nor astEqual; and scales of 1e-26 and 3e-26 are not replaced by a ZoomMap, nor are ShiftMaps, ZoomMaps and MatrixMaps with such terms astEqual.
  A shift that cancels to within its rounding error becomes zero where it is formed: on merging, even between terms of 7.7e6, or across a series of ShiftMaps whose larger shifts cancel first; on moving past a full MatrixMap; and in a WinMap built from the corners of two windows that differ only in scale.
  The difference between two large shifts that are four or more units in the last place apart is kept.
  Simplified Mappings must transform as the originals do.
- testgrismmap — GrismMap against FITS-WCS Paper III, for the KPNO MARS grism (with a non-zero epsilon and theta), the Hydra echelle in order 11 and an order -1 grating.
  It checks attribute defaults; wavelengths satisfying the grating equation in its implicit form (eqs. (68) and (69)); g = -tan(theta) at the reference wavelength (eq. (76)); round trips; and AST__BAD for bad input, an undispersed wavelength and a GrismMap with no dispersion.
  It checks astRate in both directions against numerical derivatives, each other and eq. (81), to a tolerance that allows for how close each ray is to grazing.
  It checks that astSimplify cancels a GrismMap with its own inverse, but not with the inverse of one that differs in its order or in a reference wavelength by less than 1e-12 m, and not if the GrismMap gives no values; and that it absorbs a ZoomMap.
  The simplified Mapping must always transform as the unsimplified one does.
  It checks astEqual, astCopy and native serialization.
- testimmutable — every Mapping class with a publicly settable attribute must
  allow the change while its reference count is one and report AST__IMMUT once
  it has been cloned, as SUN/210 requires, for both setting and clearing. Also
  checks that Invert stays settable on a shared Mapping. PermMap's PermSplit
  and WcsMap's FITSProj and LonCheck are excluded because they are protected
  and no astSet call reaches them.
- testxphmap — the XphMap loader: every projection name in its table, the Order
  and Type components surviving a dump/load/re-dump round trip, an unknown Type
  being rejected, and the forward transformation being invertible over a scan of
  the projection's grid. XphMap has no public constructor, so every XphMap in it
  comes from a dump, which is also the only route into the loader. The loader's
  fixed leak of the Type string is not asserted by any test: LeakSanitizer is
  unavailable on Darwin, and every test here suppresses leak reports because
  AST's memory system caches freed blocks. Running this test under
  `ASAN_OPTIONS=detect_leaks=1` on Linux is the manual check.
  For every projection type, at orders 0 to 3 and in both directions, it also checks that the number of pixel centres in the grid that are transformed is the number of HEALPix pixels on the sky, and that each makes the return trip.
  The inverse transformation must also accept the unused second copy of each pixel of the facet that an HPX grid splits between its two ends, and return it as the used copy.
  Positions too far from the grid for the index of a grid cell to fit in an integer, and positions that are not finite, must give AST__BAD.
  So must every position outside the grid being transformed, for every type and direction, which a scan of the grid and its surroundings at orders 0 to 3 checks, along with positions just beyond the grid at order 27.
  A position on the boundary of a used cell must be transformed to the position that continues the transformation of that cell or of another used cell that it bounds, and a position that bounds no used cell must give AST__BAD, which a scan of every cell corner and edge centre at orders 0 to 2 checks.
  Every position of a pole (the centre or the corners of an XPH grid, and the outer corner of each polar facet of an HPX grid) must be transformed to a position of the same pole, at orders 0, 1, 3 and 27.
  A position displaced off the edge of the sky by less than the margin the HPX projection allows for rounding must be transformed as the position on the edge is, and one displaced by much more must give AST__BAD.
  An Order outside the range 0 to 27 must be rejected by the loader with AST__LDERR, and pixels at both ends of the grid must be transformed at order 27.
  The conversion of the index of a far grid cell to an integer was undefined, which the test can mostly only detect under UndefinedBehaviorSanitizer.
- testwcsmap — WcsMap projections at the points where AST's wcslib fork has
  differed from upstream wcslib 8.10: QSC near a face centre, HPX poles, facet
  edges and non-default H and K, the ZPN far side for a degree-2 polynomial,
  PCO near the equator, COP at the poles, MER near the pole (the D2R macro's
  parentheses), CSC near the centres of the polar faces, the inverse of a TPN
  polynomial far from the reference point and on the axes, and native coordinates
  a little past a limit, which wcslib's per-projection tolerance accepts. Wanted values are upstream's output for the
  same projection and parameters.
  It also covers XPH at its poles and just below native longitude 180, where upstream 8.6 gives a NaN or uses the wrong facet.
- testcorruptinput — corrupt or malicious input must be rejected without a crash, memory corruption, or a run time or memory use out of proportion to its size.
  Each case is a small dump or FITS header of the kind a fuzzer produces by changing one value of a valid input, and each made the library do one of those things.
  It covers integers too large for an int, and the AST__MXAXES limit on the inputs, outputs and axes of a Mapping or Frame, in constructors and loaders.
  It covers component objects that are missing from a dump or belong to the wrong class, Regions whose defining points are missing or the wrong number or whose components have the wrong number of axes, a Polygon vertex with no value, and a PointSet that claims more values than a dump can hold.
  For a FrameSet it covers more Frames or nodes claimed than are present, node links that form a loop, and Mappings and Frames that disagree about the number of axes.
  It covers Frames with the wrong number of axes for their class, a SkyFrame whose axes are not described, loaders that carry on after an error, a PermMap that refers to a constant it does not have, a full MatrixMap with more elements than can be counted or named, a SplineMap given a position that is not a number, a KeyMap that asks for a huge hash table, a projection whose parameters are unusable (which must report an error every time it is used), and sky positions and Epochs too large to format or to bring into range one turn at a time.
  For FITS headers it covers a WCSAXES value that is not a usable number of axes, CTYPE values of fewer than three characters, an IRAF WAT card with no string value, a header whose transformation fails part of the way through a compound Mapping, a pixel size so small that its reciprocal is infinite, an axis with a blank label beside a spectral axis, an epoch of observation that has no calendar date (for which no DATE-OBS keyword is written), an axis whose CDELT keyword is missing or is not a number (which has the default pixel size of 1.0) or is zero (which is replaced by a millionth of CRVAL), and a celestial axis that has no partner (which is rejected with the same error whatever projection its CTYPE names, or ignored if the header holds nothing but its CTYPE).
  It covers text of any length (values, Labels, Domains and Units far longer than the fixed buffers that error messages, warnings, titles, default Labels and Symbols, dump comments and formatted values are written into), a Unit for which the search for a Mapping from the default Unit fails, a Table column name longer than astAddColumn allows, and a Format string that asks `sprintf` for values that are not there.
  It covers a TimeFrame date Format that asks for more decimal places than a seconds field can have, a time that has no calendar date, and the default Label of a local time.
  It covers a string attribute value of thousands of characters given to astSetC or astSet, and attribute names of hundreds of characters given to a CmpFrame, Prism, FrameSet or Plot3D.
  It covers a floating point FITS keyword value and an STC-S position written with hundreds of digits, an STC XML document with long text where a unit, a time scale or a time is expected, and a YAML mapping that repeats a long key.
  It covers astMapSplit on a compound Mapping in which a MatrixMap or WcsMap couples two of twelve axes, and FITS headers with twenty WCS axes and two pixel axes, both of which used to take a time that grew faster than the factorial of the number of axes.
  It covers a MathMap dump that states billions of functions and holds one, and a RateMap that a SwitchMap uses as a route in the direction the RateMap does not define.
  Run it with the sanitizers enabled, which is how most of the faults are detected.
  Some of the buffer overflows are inside a larger structure when AST is built thread-safe, where the sanitizers cannot see them; an optimized build with `_FORTIFY_SOURCE` traps on those.
- testmapmerge — simplifying a Mapping must not change what it does.
  Each case is a small compound Mapping for which the code that merges one class with its neighbours, or swaps it with them, used to give a Mapping that was not equivalent, report an error, or read or write memory it should not have.
  Every Mapping is simplified, and must keep its numbers of inputs and outputs and give the same results from its forward and inverse transformations.
  It covers a PermMap created without one of its permutation arrays, an inverted PermMap with more inputs than outputs, and a PermMap that supplies constants to two Mappings in parallel.
  It covers WcsMaps that differ only in the number of projection parameters, or only in parameters that have their default values or that the WcsMap does not use, an inverted PermMap beside a WcsMap, a PolyMap beside its own inverse, and a TimeMap conversion followed by its inverse.
  It covers a full MatrixMap that is really diagonal and is used inverted, a MatrixMap with no inverse that is used inverted, and diagonal MatrixMaps with different numbers of inputs and outputs beside a WinMap.
  It covers a WinMap beside a unit MatrixMap, beside two Mappings in parallel, with a scale of zero, and followed by a MatrixMap that discards an axis the WinMap shifts.
  It covers astEqual for MathMaps whose functions differ only in their last operation or are a single constant, since astEqual decides whether a Mapping cancels with the inverse of its neighbour, and a SwitchMap followed by the inverse of a SwitchMap with a different route.
  Run it with the sanitizers enabled, which is how the memory faults are detected.
- testmatrixinv — whether a matrix can be inverted must not depend on the units of its axes.
  A rotated cube with sky axes in radians and wavelength in metres has a matrix with a determinant of about 1e-22, which used to be taken as singular, so the header had no inverse transformation or was written out with the wrong CRPIX values.
  It covers rotated cubes with a spectral axis in m, nm, Hz and J, on each axis and with several pixel sizes, and headers with more WCS axes than pixel axes: each must recover its pixel positions, and be written as a FITS-WCS header that gives the same world coordinates.
  It covers integral-field images in which the spectral axis varies across the image at an angle to the pixel axes, and the fixtures `ifu.head` and `degen1.ast`, all of which must also be written correctly.
  It covers two invertible MatrixMaps that are merged by astSimplify, a matrix whose columns carry the units, and singular matrices at several scales, which must have no inverse.
  It covers matrices that must cancel with their inverses although their axes have very different units, and rotations by very small angles, which must not be lost.
  It covers a MatrixMap that is fed with a constant, whose contribution to the other axes must survive astSimplify.
  It covers a matrix whose inverse has an element that should be zero, which must not be changed by rounding errors.
  It covers the other functions that solve a matrix: the iterative inverses of PolyMap, SplineMap and ChebyMap must not depend on the units of the outputs, a PolyMap whose outputs are not independent must have no inverse position in two, three or four dimensions, astResample and astRebinSeq must conserve flux between 3-D grids of very different pixel size, and astQuadApprox must fit a quadratic exactly over a region of any size and offset.
- testgrfplplot (conditional on PLplot) — `astGAttr` in the PLplot module must return the value of each graphics attribute, so that a Plot can restore it.
  It draws text, markers, curves, a border and a grid with a Plot that has its own settings, and checks that the attributes are then the same as before.
- testalign — the Mapping that astConvert finds between the pixels of two images must be accurate.
  It covers images whose reference points differ by between a microarcsecond and 10 milliarcseconds, with pixels of several sizes.
  It must also be linear if the two images have the same projection and reference point: it covers headers of which only one has the LONPOLE and LATPOLE keywords or a projection parameter with its default value, or has values rounded to 14 digits.
- testfitswrite — an unusual FrameSet must be written to a FITS header without harm.
  A FrameSet that a foreign encoding cannot describe must simply not be written: astWrite returns zero, reports no error and leaves the FitsChan as it found it.
  Each case is a small FrameSet for which the library used to read or write memory it should not have, call itself without end, report an internal error, or write a header that did not describe the FrameSet.
  It covers a compound Mapping with an Ident, axes that could only be written as look-up tables where a world axis depends on two pixel axes or the Mapping has no inverse, and polynomial distortion beside axes that share a pixel axis.
  It covers polynomial distortion that has no linear terms, or has linear terms so large that the others are lost.
  It covers more Frames than there are version letters, an offset sky coordinate system beside a Frame that claims a letter through its Ident, and FITS-PC secondary axis descriptions that need a reference frame, projection parameters or a number of axes that the primary description does not have.
  It covers a FITS-CLASS cube with a fourth axis, a sky axis Symbol too long for a keyword comment, a Domain that differs from an axis Symbol only in its last character, and a write that fails after it has replaced cards that were already in the FitsChan (which must be put back).
  Run it with the sanitizers enabled, which is how the memory faults are detected.
- testfitssip — a FITS header with a SIP distortion must give the right positions, whichever A and B coefficients it has.
  The expected positions are worked out in the test from the definition of the SIP polynomials, which are corrections that are added to the pixel offsets, and from the equations of the TAN projection.
  It covers every combination of the quadratic terms that depend on one axis (A_2_0, A_0_2, B_2_0 and B_0_2), in a primary and in an alternate axis description, and again after the header has been written by astWrite and read back.
  It covers cross terms, terms that are linear in the other axis, and headers that have coefficients for only one of the two axes.
  It checks that the inverse is accurate wherever the reference pixel is, for each value of SipReplace, and that a header which is read and written again has the same reference pixel and gives the same positions.
  It checks that a polynomial is fitted for the inverse by default, and that iteration is used instead if SipReplace is negative, the image is small or of unknown size, or no fit is good enough.
  It checks that the AP and BP coefficients written for distortions of increasing strength are accurate over the whole image, or are left out.
  It checks that constant and linear terms are moved into the reference pixel and the matrix by astWrite, with an inverse from the header that must change to match.
  It covers every combination of AP_2_0, AP_0_2, BP_2_0 and BP_0_2, used as they are supplied, with and without coefficients for the forward direction, which must be undefined if there are none.
  It covers headers that have only AP and BP coefficients with the default SipReplace, for which astRead finds the forward transformation by iteration.
  It checks that a header written by astWrite has both A_ORDER and B_ORDER if either axis has coefficients, and the same for AP_ORDER and BP_ORDER.
  The values must be at least 2, must allow for the coefficients of every axis description, and must replace those of an old header.
- testfitsaxes — a FITS-WCS header must give the right world coordinates, whatever the number, order and units of the axes.
  Each case is a FrameSet that is written to a header, which must give the original coordinates when it is read back.
  It covers images, slits and spectra that are slices through a cube, with axes that are aligned with the pixel axes or tilted, that are constant, or that have a single pixel, two real slit spectrometers, and the fixtures `ifu.head`, `degen1.ast` and `degen-wcsaxes.head`.
  It covers the headers of eight real images of the Sun and two maps of Mars (`solar-*.head` and `mars-*.head`), in every coordinate system that each one describes.
  For some of these it also checks the values of the keywords.
  It covers axes on which the change in value from one pixel to the next is close to the rounding error in the value.
  It covers spectral axes in every system, linear in frequency, in wavelength in air or in vacuum, in velocity or in a logarithm, at radio, visible and X-ray frequencies.
  It covers a spectral axis that is not quite linear, and spectra in which the number of channels is not known when the header is written.
  It covers look-up tables for a spectral axis, a simple axis and a pair of celestial axes, for every order of the pixel and world axes.
  It covers FrameSets that must not be written: Mappings that are linear along each pixel axis but not as a whole, and arrays with a pixel axis that has no effect.
  It covers maps of the whole sky in which the coordinate system has been changed, where a position at one edge is also at another.
  It covers HPX maps of the whole sky, with and without their size, in which the edges of the polar facets pass through many of the pixel positions.
  It covers small and large images in every projection, with the reference point at several declinations, which must not be given LONPOLE and LATPOLE keywords that they do not need.
  It covers images with the reference point at or very close to a celestial pole, in projections that are not symmetrical about it, where only LONPOLE can describe the orientation.
  It covers images in which projection parameters shift the fiducial point.
  It covers CAR images whose reference pixel must be moved by whole turns, and images of the whole sky in which it must not be, even if the header does not give their size.
  With a directory as its argument it saves the headers, and the `wcsdiff_written` ctest then compares them with wcslib using `wcsdiff.py` (skipped if the Python found at configure time cannot import astropy and numpy).
- testcast — a Frame must be comparable with a Frame of an ancestral class before any Frame of an intermediate class has been used, and must be cast only into a class that it is an instance of.
  astConvert casts a template that does not match into the class of the target, and the CmpFrame, Region and FrameSet classes did so using a virtual function table that was only set up when an object of exactly that class was created.
  It covers two SpecFluxFrames with different Domains before any plain CmpFrame exists (so that case must stay first in the program), and a CmpFrame that holds a Region.
  The same three classes copied a Frame as if it were of any class derived from their own, so it also calls the protected astCast to require no result for a Frame that is not an instance of the class asked for (an StcSearchLocation into an StcObsDataLocation, a FrameSet into a Plot, a plain CmpFrame into a SpecFluxFrame), and a Frame of the right class for the casts that are possible.
- testloaderhardening — class loaders must enforce the invariants that their constructors guarantee.
  For PolyMap, LutMap, MathMap, WcsMap, SplineMap, Plot, Plot3D and Moc it loads a valid hand-crafted dump, then variants that each break one invariant, and requires every variant to be rejected with a specific error code.
  For a MathMap the variants have fewer forward functions than outputs or inverse functions than inputs, a negative number of functions, and a function that is missing from the dump.
  For each class of Mapping that can only have particular numbers of inputs and outputs, it changes Nin and Nout in the dump of a valid Mapping and requires the result to be rejected, and it checks that a Mapping, Frame or Region encapsulated by another Mapping cannot be left out of a dump or replaced by an object of another class.
  The DssMap check is made by testdssmap, since a DssMap has no public constructor.
  It also checks that objects built by the constructors survive a dump and load (including a WcsMap of type AST__WCSBAD, whose axis indices are not checked), that a LutMap loaded with fewer than two good table values has no inverse, that a SplineMap whose end knots are not coincident gives AST__BAD outside the interval over which its spline is defined, and that astMalloc, astCalloc, astRealloc and astGrow report an error for a size that overflows.
- testregionhardening — a Region made through the public interface must not make the library overrun an array, call a function without end, or loop for ever, whatever its shape or Frames.
  Each case used to do one of those things, and most do not change a result, so the test is only decisive under the sanitizers.
  It covers the grid of points inside a Box that has no width on an axis (in a Frame, a CmpFrame and a SkyFrame) or is far longer than it is wide, a string attribute value that holds a "%" character, a comma and an equals sign, or quotes (a Region must store what a Frame stores, and no other attribute may change), masking with a Region that has no upper limit and with a PointList on a grid with the wrong number of dimensions, and the overlap of a PointList, of two Intervals of which one excludes the range that the other includes, of a Region with more current Frame axes than base Frame axes, and of a Prism that has no boundary mesh (which must be reported as an overlap that cannot be determined).
  It covers the bounds of a PointList and a NullRegion, and the mesh of a Prism, after each has been mapped into a Frame with a different number of axes, an Ellipse used as the uncertainty of a Box (which must be moved without changing size), an Ellipse made from three points in a line (which must report the error on every use), and a Circle mapped so that no Ellipse can be fitted to its boundary.
  It covers a Polygon whose vertices all coincide, and Polygons with huge and infinite vertex values, which only have to be created without hanging.
  It maps a Box, a Circle and a PointList into a Frame with fewer axes, and masks with each through the same Mapping, requiring the Mapping to be unchanged afterwards and the Box and PointList masks to be those of the Region projected on to the remaining axis.
- testregionlogic — results that depend on how Regions keep and combine their state, each of which was wrong without any error being reported.
  An Interval given as the uncertainty of a Box must report the bounds of the position it was moved to.
  The overlap of a Prism with a Box that holds it, with the negation of that Box, with an equal Prism and with its own negation must be 2, 1, 5 and 6 (and 3, 1, 5 and 6 with the Regions in the other order).
  The intersection of two half-planes, one inside the other, must not be reported as bounded, and asking for its bounds must not be an error.
- testfields — astFields, astAbbrev and astCentre, which the Plot class uses on every numerical axis label, must stay within the text they are given and must not use a value that has not been set.
  They are protected functions, so the test defines astCLASS and uses the protected interface, as testaxis does.
  It covers a sky axis value with fewer fields than its Format, astAbbrev given a sky axis value that has no fields and nothing to compare it with, a value with leading spaces on a simple axis, and a sky axis value that has a leading plus sign and one field or is blank.
  For dates it requires astUnformat to refuse a month of zero or thirteen (and the Epoch attribute to reject one), while still reading a day of zero as the day before the first of the month.
  It requires TimeFrame astCentre to return the same values as before for a gap that changes the day or the time, the value it was given for a gap too small to change the formatted date, and a value within the gap for a gap that crosses the end of a month or year.
  The text of each case is held in memory of exactly its own size, so that the sanitizers see a read beyond it.
- testplotclip — a Plot must report an error raised while transforming positions into its clipping Frame without annulling the PointSet that its caller supplied.
  The clipping Frame is reached through an IntraMap that fails on request.
  The double annul is a use of freed memory, so the test is only decisive under AddressSanitizer.
- testplotcopy — a copy of a Plot must own its graphics context KeyMap: it starts with the original's contents, changes independently, and is released separately.
  It also copies a Plot3D and annuls the original and the copy in either order.
  Releasing the KeyMap twice is a use of freed memory, so that part of the test is only decisive under AddressSanitizer.
- testgridgap — a grid line that crosses a gap in the sky must not be drawn across it.
  It draws the grids of issue 114 (Galactic and FK5 over a whole-sky HPX image, FK5 over the rotated CHIPASS HPX image and FK5 over a whole-sky Aitoff image, which are the headers of the hpxsky, chipass and aitsky plot fixtures) through a Line function registered with astGrfSet.
  Every straight line drawn must have its middle, or a point just round it, on the sky, and the sky distance between its ends by way of its middle must be close to the direct distance.
  The second check is what catches a line across the seam at the edge of the Aitoff ellipse: that line lies inside the ellipse, so every point on it is on the sky, but its ends are close together on the sky while its middle is far from both.
  Lines shorter than the length below which the library draws a segment straight whatever lies under it (the square root of half of Tol, as a fraction of the longer side of the graphics box) are not checked, since a gap that narrow may be crossed by design.
  It also draws Galactic and FK5 grids over the oblique whole-sky HPX image of the projection sweep (plot/proj/hpx-oblique.head, reference point at Galactic (120, 45)), which moves the facet gaps so that a hop across one is about as long as the segments either side, which only a check of the segment against the curve itself rejects.
- testunit — astUnitAnalyser returns one power for each of the ten basic units into an array of ten, with the tenth the power of pixel, and writes nothing past it.
  A units string that holds only parentheses, such as "()", is reported as AST__BADUN by every function that parses one.
- testgridgeom — the geometry of every grid line astGrid draws is checked against the Mapping, with no stored reference, so the check holds on every platform however the curves are segmented.
  One ctest per row of fixtures/plot/geometry.txt: the plots of plot/cases.txt and a sweep of every projection WcsMap supports at an equatorial and an oblique reference point, each with a Galactic and an FK5 grid.
  Check A maps both ends of each drawn segment into the current Frame, samples the grid line between them, and requires the segment's midpoint to lie within 0.75 Tol of the sampled curve (Crv's own bound is Tol/sqrt(2); legitimate output reaches 0.46 Tol; a straight line across a gap in the sky scores from 0.8 Tol).
  Check B samples every line found across the plotting area and requires a segment of the same line within 2 Tol of each visible sample, and requires every multiple of the gap between the outermost lines to be a line.
  The row's level (gate, residual, report) says which checks may fail it; GRIDGEOM_DROP removes the longest polyline first as a self-test of check B.
- gen_proj_heads — writes the headers of the projection sweep under fixtures/plot/proj and prints the matching rows of geometry.txt; the headers are committed and this program exists so that they can be regenerated.
- testvpoly — the arithmetic of polynomials and Chebyshev series in src/vpoly.c.
  It compares every build that the processor can run bit for bit with plain evaluations that round where vpoly.c should.
- testvspline — the arithmetic of splines in src/vspline.c.
  It compares values and derivatives with the definition of a B-spline for all pairs of orders from one to six, with uneven and repeated knots, and requires the same bits from blocks of every size and every build that the processor can run, except that one without a fused multiply-add is checked by itself.
- testvmath — the vectorisable arctangent, sine and cosine in src/vmath.c.
  It compares them bit for bit with the Rust port's (fixtures/vmath/kernels.txt) and to 1 ULP with double-double references, and checks the limits of the arguments they accept.
- testsphmap — a rotation or reflection between two SphMaps must be simplified whenever the PolarLong values allow it.
  It tries every change of sign of the Cartesian axes with many pairs of PolarLong values, including those that differ by a whole number of turns, and checks that simplification does not change the results.
- testsphmapblock — a SphMap must give the same results however many points it transforms at once.
  It also compares them bit for bit with the Rust port's (fixtures/vmath/sphmap.txt), and checks bad values, poles, signed zeros, infinities, large angles, the PolarLong and Invert attributes, and transformations in place.
- testpolymapblock — a PolyMap must give the same results however many points it transforms at once.
  Eight or more points go through the blocked loop (points innermost) and fewer through the per-point loop; the test transforms the same points both ways and requires bit-for-bit agreement for a degree-2 PolyMap over several blocks, bad inputs at block edges and the rule that an output is bad only if a term uses a non-zero power of the bad input, an unused input full of bad values, a one-dimensional PolyMap, a bad coefficient, the inverse coefficients through Invert, the iterative inverse, a ChebyMap, seven and eight points, and a transformation in place.
  It also checks the round trip through the iterative inverse with one, two and three axes and with outputs too small for a determinant to be formed directly, the inverse of a PolyMap that has been copied, dumped or locked, points that have no inverse, an inverse of several batches of points, and a dump with no terms.
- testmatrixmapblock — a MatrixMap must give the same results however many points it transforms at once.
  It makes the same comparison for a full matrix, with bad inputs, zero, bad and negative elements, an infinite input, unequal numbers of inputs and outputs, the inverse, and a transformation in place.
- testchebymapblock — a ChebyMap must give the same results however many points it transforms at once, including points outside its box, which take the per-point loop.
  The blocked loop forms the Chebyshev polynomials of each input for a whole block; the test requires bit-for-bit agreement for a degree-3 ChebyMap with bad inputs, points outside and on the edge of the box, a NaN input, an output that uses no power of an out-of-box input, three-, two- and one-dimensional shapes, a legacy dump without scales and offsets, the inverse coefficients, the iterative inverse, seven and eight points, and a transformation in place.
- testsplinemapblock — a SplineMap must give the same results however many points it transforms at once.
  It transforms the same points in one call, in calls of seven and one, in place, and with arrays that overlap in part, for a cubic spline and other orders, for bad, NaN, infinite and outside positions in among good ones, and for knots that extend beyond the area covered.
- gen_manual_figures — draws the figures of solar and planetary coordinate grids (solargrid.pdf and marsgrid.pdf) in sun210_figures and sun211_figures, using PLplot; it is built if PLplot is found, and is not run as a test.
  It has the statements that the manual prints beside each figure, which testbodyframe also runs.
- testpolymapinv — a PolyMap must only offer an iterative inverse when it has a forward transformation to iterate.
  It checks the IterInverse default and TranInverse for PolyMaps with no coefficients, with inverse coefficients only and with forward coefficients only, that asking for an iterative inverse without a forward transformation is an error through the attribute and the constructor options while a dump recording one still loads with the value unset, and that the iterative inverse of a forward-only PolyMap still inverts it.
  A dump recording a negative NiterInverse or a TolInverse that is not positive and finite also loads, with both treated as unset.
- testsplinemapedge — SplineMap values on the edges of the area covered by its knots.
  A bilinear and a constant SplineMap with a single knot interval on each axis, and SplineMaps with one interval on one axis and two on the other, must give the exact spline value on every edge and corner, and AST__BAD just outside.
  A SplineMap whose knots are all equal on one axis covers no area and must give AST__BAD rather than NaN.
- testmathmap — a MathMap must give the same results when the output arrays are the input arrays as when they are separate.
  It transforms the same positions out of place and in place with astTran1 for a MathMap whose expressions hold constants (in both directions), the MathMap that converts "deg deg" to "rad" given by astConvert between Frames with active units (in both directions) and a MathMap with an intermediate result, with astTranN in place for a MathMap with two inputs and two outputs that each use both inputs (in both directions), and with astTran2 when the first output array is the second input array and when the two output arrays are the two input arrays swapped.
  It also evaluates expressions at a finite value, both infinities, a NaN and AST__BAD, and requires a NaN to be a bad value whether it is a coordinate or the result of an operation that has no value, and an infinity to be a good one.
- testdssmap — the DssMap class, which AST no longer creates and which can only be reached by loading a dump written by an older version.
  Using the dump in fixtures/serialisation/c_dssmap.ast, it checks the sky positions of pixels on the plate and the return trip, that sky positions on the far side of the sky from the plate centre and positions too large for the plate solution give AST__BAD, and that a dump is rejected if a required value is missing, if it does not have two inputs and two outputs, or if its plate centre or pixel offsets are too large for the DSS FITS keywords.
  It also checks that a DssMap absorbs a neighbouring WinMap on simplification only when the new pixel offsets are whole numbers of pixels that an integer can hold.
  The conversion of an oversized pixel offset to an integer was undefined, which the test can only detect under UndefinedBehaviorSanitizer.
- testmoccds — the Moc class against the CDS HEALPix library.
  The expected values were computed with cdshealpix 0.10.1 as used by cds-moc 0.19.3, the library that MOCPy is built on, and are held in tables in the test.
  The cells of each Circle and Polygon were found from the cell centres, because the cdshealpix 0.10.1 functions that cover a cone or a polygon returned wrong cells in some cases (cds-healpix-rust issue 33, fixed in cdshealpix 0.10.2, whose coverage functions agree with every table).
  It checks the cell that holds each of 20 sky positions at six orders from 0 to 27, many of them on a cell boundary, on a meridian where the HEALPix projections used by the Moc class are cut, or at a pole.
  It checks the cells of the Mocs of 65 Circles, including Circles centred on such positions, Circles that cover more than half the sky and Mocs with a MaxOrder of zero, and of the Mocs of 12 Polygons.
  It checks that string and JSON MOCs written by cds-moc are read correctly, and that AST writes a string MOC with spaces between its cells.
- testsolar — the solar coordinate systems of the SkyFrame, "HPC" and "HPR", against reference positions computed with sunpy and SPICE.
  It checks the attributes that give the solar observer, for every class of Frame and when some of them are missing; conversions to and from the other celestial systems for observers on the Earth, at its centre and in space; alignment in "HPC"; and Frames held in a CmpFrame, a Region or a FrameSet, or with permuted axes.
  It reads the solar keywords from FITS headers, including incomplete, implausible and valueless ones, and writes them for the date that will be read from the header, for every pair of observers in a primary and an alternate description, in each projection and axis order that AST can read, and to a FitsChan that already holds a header for another observer.
  Every round trip is compared through ICRS positions and the values of the attributes, because astEqual ignores the observer and the Epoch.
  It checks what the other FITS encodings and the other Channels do with these systems, and runs the C examples in the section of SUN/210 on solar coordinates.
- testbodyframe — the BodyFrame class, which describes positions on the surface of the Sun, a planet or any other body.
  It checks the attributes and their defaults, and that the radii of a body cannot be set for the Sun; conversion between the "FIXED" and "STONYHURST" systems against the reference positions of testsolar, including permuted axes, other Epochs and values of AlignSystem, and BodyFrames held in a CmpFrame or a FrameSet; and copies and dumps, comparing the values of the attributes as well as using astEqual.
  It checks the conversion between a BodyFrame and a SkyFrame against the same reference positions, for each observer and date and in both directions, including directions off the disc, positions on the far side and longitudes that change smoothly across the disc.
  It checks which of the two Frames gives the Epoch, the observer and the radius of the Sun for each combination of those that are set, that a Frame found by astFindFrame holds the values that were used, and the errors reported when UseDefs is zero.
  It checks that a CmpFrame or a FrameSet holding both kinds of Frame is matched like with like, and that no conversion is found if the System of the SkyFrame is Unknown or the Domains differ.
  It checks that Regions on a body and on the sky are not compared or combined.
  It checks that Regions, astNorm, astDistance, astOffset and the grid drawn by a Plot are the same as for a SkyFrame.
  It checks the bounds of Circles on Mars after the direction of longitude is changed, the values that astAxNorm returns for each axis, and astOffset2, astAngle and the bounds of a Polygon with permuted axes.
  It checks that a Box that reaches beyond the limb of the Sun can be mapped on to the sky.
  It checks that a Moc, a StcsChan, the ASDF encoding of a YamlChan and a SpecFrame reference position do not take positions on a body to be directions on the sky, and that a FITS encoding that cannot describe them writes nothing.
  It reads and writes the FITS-WCS headers of Carrington ("CRLN") and Stonyhurst ("HGLN") coordinates in every projection that AST can read, as "-TAB" axes, with SIP distortion and in a cube, and compares the positions with those from sunpy and wcslib.
  It writes linear maps of up to 360 degrees of longitude, with either sign of the step, either order of the axes, a rotation and a size that is known or not.
  It checks the date, the observer and the title that are read and written, including a title that does not fit on a card and an equinox that is not a date, headers with missing or unusable values, the alternate descriptions that are left out because the header would give them another date or observer, and writing to a FitsChan that already holds a header for another observer.
  It runs the C examples in the section of SUN/210 on the BodyFrame, positions on the Sun and maps of planets.
  It checks the known bodies, with their codes, radii and directions of longitude, and bodies with any other name; conversion between planetocentric and planetographic latitudes, with longitude to the east or to the west, against independent values; and which radii are used when they are set in one Frame, in both or in neither.
  It checks that no conversion is found between two bodies, between any body but the Sun and the sky, or when the radii that are needed are not known, and that a FrameSet is left as it was if a new attribute value would need such a conversion.
  It checks Regions, distances, offsets and the grid drawn by a Plot when longitude increases to the west, and a large Polygon converted between the surface and the sky with and without SimpVertices.
  It checks that no FITS-WCS header is written for coordinates that no axis type describes.
  It reads and writes the FITS-WCS headers of maps of the Moon, planets and other bodies ("MALN" and similar), and compares the positions with those from astropy in each projection, with either order of the axes and with a rotation.
  It checks the type of latitude and the direction of longitude found from WCSNAME, and the warning if the direction is not given; the name found from OBJECT; missing and unusable radii; the WCSNAME that is written, for Titles that do and do not describe the coordinates; the alternate descriptions that are left out because the header would give them other radii or another name; and writing to a FitsChan that already holds a header for another body.
  It checks that a map is only written with another type of latitude if the body is a sphere, or if the pixels are linear in the new latitudes and the size of the map is known, and that a change of the direction of longitude does not prevent it from being written.
  It checks that an image of the Sun that has been changed from helioprojective to heliographic coordinates is only written if it is small and its size is known, and that a map of the Sun is written with either sort of heliographic coordinates.
  It checks that the headers GDAL writes for maps of planets are recognised, with the direction of longitude and the warnings that follow from this, and that a header which lacks any one of their distinctive features is not; that only the warning follows if GDAL copied WCSNAME or CUNITi from another file; and that such a map has the same positions when it is written to a new header, or over the original one, and read again.
  It checks that longitude increases to the east if WCSNAME is exactly one of the two names that astropy writes, in the primary description or an alternate one, and not if the name differs in any letter; and that such a map has the same positions when it is written again, with the direction stated in words.
  It checks that a map written over a header with PCi_j cards is not rotated by the CROTAi, PCjjjiii or CDi_j cards that these hide, or by a repeated PCi_j card.
- testthreadexit (conditional on pthreads) — a thread's thread-specific data,
  which includes its copy of every class vtab, is released when the thread
  exits, while Objects it created stay usable after being unlocked and handed
  to another thread. Also checks that the resources classes keep for each
  thread (cached helper Objects, returned-string buffers, the memory cache)
  are released at exit, that an Object still locked by an exited thread can be
  annulled safely, and that a thread can read a FITS header with an MJD
  value after another thread has used the FitsChan class first. Its leak
  checks need LeakSanitizer, which the CMake build enables for this test on
  Linux only.
- testclassinit (conditional on pthreads) — several threads can use the same
  classes for the first time at once, and get the same results as a single
  thread. Most faults of this kind are only seen in a build configured with
  `AST_ENABLE_THREAD_SANITIZER`. A CI job runs all the tests that have the
  ctest label `threads` in such a build; a new test that uses threads should
  be added to `AST_THREAD_TESTS` in `ast_tester/CMakeLists.txt`.
- testthreadunload (conditional on pthreads and dladdr) — a thread that has used
  AST can exit after the module that brought AST into the process has been
  unloaded with dlclose.
- testlockcontention (conditional on pthreads) — several threads can compete for
  the lock on one Object, with and without waiting for it, without deadlocking,
  and unlocking an Object that is locked by another thread reports an error.

**Optional manual stress test:**
- testhuge_c

## Phase 1 details (complete)

Created stub headers for Starlink dependencies:
- `cmake/sae_par.h` — defines `SAI__OK` and `SAI__ERROR`
- `cmake/star/mers.h` — inline no-op stubs for `errMark`, `errRlse`, `errStat`, `errAnnul`, `errRep`

Created `ast_tester/CMakeLists.txt` with:
- `WHOLE_ARCHIVE` linking for satellite libraries (ast_err, ast_grf_*)
  to resolve symbols referenced by libast at runtime
- Conditional tests for YAML and pthreads support
- Data file copying for testsplinemap_c and testcmpmap

Fixed `testobject.c` to use `baseName()` for portable `__FILE__` comparison
and `__LINE__` captures instead of hardcoded line numbers.

Fixed `testsplinemap_c.c` to check `fscanf` return values.

Fixed `testthreads.c` to return NULL from `worker()` thread function. Later
reworked so each worker watches its own thread-local status and reports the
outcome back through the shared struct, replacing the Starlink EMS calls
(`errStat`/`errAnnul`) that are no-ops in the standalone build and so could
never detect the expected lock error.

### Exit-status audit

ctest decides pass/fail purely from each program's exit code (no pass/fail
regex), so a test that always returns 0 reports success even when its own
checks fail. Eight programs ran off the end of `main()` with no return
statement (an implicit `return 0` in C99) and so had been silently passing:
`testerror`, `testobject`, `testaxis`, `testframe`, `testunitnorm`,
`testsplinemap_c`, `testthreads`, `testyamlchan` (and `testregions`, which
returned a hardcoded 0). All now `return astOK ? 0 : 1`. Making the status
real exposed two genuine failures that had been masked:

- **testyamlchan**: its input data files (`imaging_wcs.asdf`, `tanSipWcs.txt`,
  `lsst_wcs.txt`) existed in the source tree but were never copied into the
  build directory; added the missing `configure_file` calls. Running the test
  under AddressSanitizer then exposed two pre-existing buffer overflows in
  `yamlchan.c`/`memory.c` (stack overrun in `ReadPoly`'s `dimd`/`dimw`, and a
  `str - 1` underread in `astChrSplit_`), fixed by cherry-picking the upstream
  fixes from PR #39.

## Phase 2 conversion approach

Each converted test:
- Uses the **public C API** (`ast.h`) only
- Uses standard C strings and `astMalloc`/`astFree` (no CHR/PSX)
- Uses `astWatch(&status)` + `astOK` for error checking (no EMS)
- Fortran `err_mark`/`err_rlse` simply omitted
- Fortran channel source/sink callbacks replaced by `astToString`/`astFromString`
  or Channel `SinkFile`/`SourceFile` attributes
- Fortran `psx_calloc`/`psx_free` replaced by `astMalloc`/`astFree`
- Fortran 1-based indices adjusted to C 0-based where needed (e.g. `astGetCell`)

### Known differences from Fortran originals

Each converted test file has a header comment documenting any differences.
Key issues:

- **testfitstable.c**: String column sizes differ because C `astMapPut1C`
  stores actual string content without padding, while Fortran CHARACTER
  variables are stored at their declared length. This affects `ColumnSize`,
  `ColumnLenC`, `NAXIS1`, `TFORM`, and `TDIM` header values. The test skips
  hardcoded size checks and verifies round-trips instead.
  **TODO**: Decide whether the C API should pad strings for FITS BINTABLE
  conventions.

- **testunitnormmap.c**: The `differ()` comparison function has an absolute
  tolerance floor of `1e-14` not present in the Fortran original, needed
  because near-zero values can differ between simplified and unsimplified
  Mappings.

- **testhuge.c**: This is a faithful C port of the original huge 64-bit
  stress test. It is built only when `AST_ENABLE_HUGE_TEST=ON` and should
  be treated as a manual test rather than a routine CI test. It allocates
  two `60001 x 60001` float arrays and can take a very long time to run,
  especially under sanitizers.

- **testzoommap.c**: Simplified immutability error recovery (checks `!astOK`
  rather than specific `AST__IMMUT` code).

- **testfitschan.c**: FITS card padding ignored during assertions to match Fortran string comparison rules. Fixed a `heap-use-after-free` bug in `astStore_` (memory.c) exposed by AddressSanitizer during `astConvert`.  Also carries C-only write cases with no Fortran counterpart.  The last of these use `fixtures/wcsconv/inputs/lsst2.ast`, whose pixel-to-sky Mapping contains a SplineMap, to pin two fitschan.c defects: `MakeIntWorld` applied the SIP CD values to `partmat` rows that the failed linearity test had left NULL, segfaulting whenever NAXIS1/NAXIS2 gave a box of about 1000 pixels or more and FitsTol was tight enough that the fit over it failed; and `SIPIntWorld` accepted a SIP description whose CRPIX values came back AST__BAD, so `astWrite` reported success while emitting SIP coefficients and no primary axis description.  A further case, built in the test rather than read from a fixture, pins a third defect: `SIPIntWorld` tested the Mapping following the SIP polynomial over a box centred on the reference point and with a tolerance in pixels, so a SIP description could be accepted, and its CRPIX and CD values fitted, over a region the image does not occupy.  It also checks the positions given by headers with the AIPS GLS projection, and that a projection with a shifted fiducial point is written correctly, or not at all, in the older encodings.  It covers a fiducial point that is close to a native pole, with expected values that were calculated to 60 digits, and every value of the VELREF keyword in the AIPS encodings.
  `testfiducialpoint` compares images whose fiducial point is moved by PVi_0, PVi_1 and PVi_2 with positions from WCSLIB 8.10, before and after a round trip, and `testzerofiducial` checks that a native latitude of zero is ignored, with a warning, in zenithal projections.  Cases built in the test also pin the reading and writing of date keywords (a date keyword with no value is treated as absent, which of `DATE-AVG`, `DATE-BEG` and `DATE-OBS` supplies the Epoch, that `DATE-AVG` agrees with the Epoch written to a header, and that no time of 24:00:00 is written in `DATE-OBS`), the use of `CUNIT` on celestial axes (in the primary and alternate descriptions, in `-TAB` axes, and when a header is written over one which held other units), that SkyFrames of two different unknown celestial systems are not aligned, while a FrameSet holding one can still be changed, and that an offset SkyFrame is read back as it was written whatever order is chosen for its axes.  Another case checks that a CAR map is put in the right place, in both directions, wherever its reference pixel is and in whatever form its matrix is given, with or without a SIP distortion or a size in the header, and that the same half of a map of the whole sky is used however the header describes it.  It also checks that a map with a SIP distortion gives the same positions after it has been written to a header, wherever the native pole is.

- **testskyframe.c**: C-only cases check the effect of a template on its AlignSystem, conversions between SkyFrames inside CmpFrames or at different sites, astAxNorm, and astOffset2, astAngle and astAxAngle with permuted axes.
  The case for astAxNorm compares it with astNorm on each axis of a SkyFrame, alone or in a CmpFrame, a FrameSet or a Region, with and without permuted axes, and checks the errors it reports.
  The case for astOffset2 compares positions, directions and distances with those for a SkyFrame that has the usual axes, all round the sky, and the case for astAngle and astAxAngle does the same for angles.

- **testregions.c**: Translated automatically and then fixed up to cast `astTranN` input arrays to `(const double *)`. Several automatic-translation defects were later corrected against `testregions.f`: the per-section "X tests failed" messages were printed unconditionally (the Fortran `if status != OK` guard had been dropped); `checkBox`/`checkCircle`/`checkEllipse` each used the wrong FITS header (a single unrelated block had been copied into all three); `checkdump` compared dump strings with `strcmp` instead of falling back to `astOverlap()==5` as the Fortran does; and four `frm1 = astFrame(...)` statements had been absorbed into `//` comments. The `astGetRegionDisc` check in `checkCmpRegion` uses tolerances relaxed to `1e-7` (from the Fortran's `1e-9`/`1e-8`) because that disc is fitted to a subsampled boundary mesh and so varies at the `~1e-8` level with build/optimisation settings; the Fortran test built against the autoconf AST passes the tight tolerance on the same machine. A C-only case checks that a Box is not changed into a Polygon if one of its corners has no position in the current Frame.  Another compares the bounds of Circles mapped on to the sky, from the pixels of a TAN image or a cube with permuted axes and by a Mapping that reverses longitude, with those of positions on their edges, north and south of the equator.  Another compares Circles, Ellipses and Polygons on a SkyFrame that has latitude as its first axis with those on one that has the usual axes: their bounds, the disc that contains them and the positions inside, and for Polygons the same after a dump and reload, if the axes are swapped later, or if a vertex is repeated.
- **testrebinseq.c**: Translated to use `astRebinSeq[I|F|D]` depending on the types of the in/out pointers.
  It also has a test that is not in the Fortran original: when one, two or three output pixels receive data, the others must be bad and `wlim` must be applied to the number of inputs that each receives.

- **testrebin.c**: Collapses 27 Fortran subroutines (9 test groups × 3 type
  variants each) into 9 parameterized C functions using a DataType enum.
  Tests astRebinD/F/I across 6 spread functions.

- **teststc.c**: Tests STC classes using 10 external XML data files. Uses
  safeGetC() wrapper and strcmpTrim() for Fortran trailing-space semantics.
  astTranN arrays use in[ncoord][npoint] layout (Fortran column-major order).

- **wcsconverter.c**: C port of the Fortran regression-diff harness. Not a
  self-validating test — it is a CLI (`wcsconverter <in> <encoding> <out>
  [<attrs>]`) driven by `ast_tester/CMakeLists.txt`'s `add_wcsconv_test()`
  helper, which registers one ctest per fixture that invokes the binary
  and diffs its output against a committed reference file. Replaces the
  16-row regression loop in the old `ast_tester` tcsh script (the two
  duplicate rows there collapse to 14 unique fixtures). The `timj.native`
  reference was regenerated during the port to absorb a 1-ulp noise-level
  drift in a single MatrixMap inverse cell between the 2018-era
  reference and current libast output.

- **simplify.c**: C port of the Fortran simplify harness. Like wcsconverter,
  it is a CLI (`simplify <in> <out>`) driven by `ast_tester/CMakeLists.txt`'s
  `add_simplify_test()` helper.  Each fixture reads a `.map` input, runs
  `astSimplify`, and diffs the output against a committed `.simp` reference.
  Both byte-level string diff and astEqual semantic comparison tests are
  registered, matching the wcsconverter pattern.  Three fixtures: brad,
  lsst1, rigby.

- **ast_astequal.c**: Generic semantic equivalence comparator (renamed from
  wcs_astequal.c). Reads two AST object files and exits 0 if astEqual
  reports them equivalent. Handles both AST dumps (via astChannel) and
  FITS encodings (via astFitsChan). Used by both wcsconverter and simplify
  test harnesses.

## Phase 2 remaining work

### Unconverted Fortran tests
- testplot3d.f (1357 lines) — Plot3D (requires PGPLOT; interactive/graphical
  test that cannot be fully converted without a graphics backend).
  A C port (testplot3d.c) exists and runs when PLplot is found.
- regression.f (1515 lines) — stdout-diff regression harness. Deferred;
  most functionality is already covered by individual class tests.

### Potential future improvements
- **joye_car_headers/**: Contains additional FITS WCS headers (CAR projection
  variants from W. Joye) that could be added to plotter and wcsconv tests.
  Note: 3 files (CAR_model, CHIPASS_Equ, cmap_3years_GP_D2) have non-FITS
  preamble lines ("FITS headers in ...") that would need stripping first.
- **Dead file cleanup**: The following files are no longer used and could be
  removed in a future pass:
  - Old build scripts: `doplot`, `makeplot`, `maketest`, `moctohtml`
  - Duplicate `2dspline.dat` (identical to `2dspline_c.dat`)
  - `asdftest.py` (standalone Python test, not integrated)
  - `regression.current`, `regression.out` (old diff targets)
  - `draw3d-test2.txt`, `draw3d-test3.txt` (unreferenced)
- **Moc memory for an explicit MinOrder**: astAddRegion and astAddPixelMask record every cell of the initial grid that is inside the Region individually, at 16 bytes each, until IncorporateCells merges them into ranges.
  When MinOrder has not been set the initial grid is capped at 262144 cells, but a MinOrder that has been set is used as given, so the memory is then proportional to the area of the Region in cells at MinOrder.
  An 80 degree Circle at MaxOrder 18 with MinOrder 13 takes over 4 GB and more than ten minutes.
  Bounding this would mean merging the cells of the initial grid into ranges as they are found, which is a change to the CellList design.

## Phase 3 details (complete)

The GitHub Actions workflow runs `ctest` which automatically picks up all
test targets. No workflow changes were needed. Tests conditional on YAML
and pthreads are handled by CMake options.

## Huge stress test

The original `testhuge.f` now has a C port in `ast_tester/testhuge.c`.
Because it is intentionally enormous, it is not built by default.

Enable it with:

```
cmake -B build-huge -DCMAKE_BUILD_TYPE=Debug -DAST_ENABLE_HUGE_TEST=ON
cmake --build build-huge --target testhuge_c
```

Run it manually:

```
./build-huge/ast_tester/testhuge_c
```

This test is a manual stress test, not a routine regression test. It can
consume tens of gigabytes of RAM and may take a very long time to complete.
It should not normally be combined with sanitizers.

## Transform output oracle

A tolerance-based, architecture-independent regression oracle records the
current numerical output of AST transforms over three corpora so that future
work (SIMD kernels, refactors) can be checked for unintended changes.  See
`docs/superpowers/specs/2026-06-27-transform-oracle-design.md`.

- `gen_transform_oracle` (built, not a test) scans the fixture tree and writes
  the committed reference files: `simplify_fixtures.oracle` (the
  `simplify/*.map` and `*.simp` native dumps), `headers.oracle` (the
  `*.head` FITS headers) and `framesets.oracle` (the `*.ast` FrameSet dumps).
  Headers and FrameSet dumps are sampled over their pixel grid.
  The headers include real images of the Sun and maps of Mars, whose origins are given in `wcsconv/cases.txt`; the oracle holds the coordinates of the primary description, and `wcsdiff` compares them with wcslib.
  A fourth file, `conversions.oracle`, holds the pixels of the headers listed in `oracle/conversions.txt` converted to other coordinate systems.
  `transform_oracle_conversions` checks it in every build, and `sunpydiff` compares it with sunpy in the one CI job that installs sunpy.
  Simplify dumps take inputs of either sign with magnitudes spread logarithmically from 1e-3 to 1e3, unless `oracle/transform_oracle_domains.txt` gives the fixture the range it is defined over (numbers, or `lon`/`lat` for angles); a `.simp` is sampled where its `.map` is.
- `check_transform_oracle` (the ctest gate) reads an oracle file as its sole
  manifest, reloads each named fixture, re-transforms the recorded inputs and
  compares within tolerance.  Four ctests: `transform_oracle_selftest` (parser),
  `transform_oracle_simplify`, `transform_oracle_headers`,
  `transform_oracle_framesets`.  `test_oracle_util` unit-tests the helpers.
- Checks: golden forward and golden inverse (every fixture; the inverse section's inputs are the forward outputs).
  `.map`/`.simp` equivalence at every sampled point, since simplification must not change values, with the overrides file accepting listed rows (`equiv-rows`) or a looser tolerance (`equiv-tol`) where needed.
  A pair fails if its two sections cannot be compared row by row, or if it agrees with a value (not AST__BAD) at fewer than two distinct inputs unless the overrides file accepts that too, with the same rule for a `.map` with no `.simp`.
  For the GRID-domain corpora, round-trip accuracy (`inverse(forward(P)) ~= P`) to an absolute pixel tolerance.
- `oracle/transform_oracle_overrides.txt` records per-fixture round-trip
  exceptions (currently `tnx-cheb.head`, whose distortion gives the same sky
  position to more than one pixel, so it has no unique inverse), and per-row golden
  exceptions for values that sit on a mathematical singularity (currently row
  2 of `neg_unitnormmap_inv_fwd_diffcentre.map`'s inverse section, which
  depends on whether the compiler contracts a multiply-add, and one inverse row of each CSC header).
- The recorded values are build-configuration dependent in the last bit or two.
  Regenerating `framesets.oracle` under a Debug sanitizer build reproduces the
  committed file except for about 60 latitude values differing by one ULP from
  the Release build it was captured with. That is what the 1e-7 tolerance is
  for, and both files pass the gate, so **do not commit a regeneration that
  only moves last digits** -- it is churn, not a change. Regenerate only when a
  transform has intentionally changed, and check the diff names the fixtures you
  expect.

Regenerate after an intentional transform change and commit the diff:

```
cmake --build build --target gen_transform_oracle
./build/ast_tester/gen_transform_oracle ast_tester/fixtures \
    ast_tester/fixtures/oracle/simplify_fixtures.oracle \
    ast_tester/fixtures/oracle/headers.oracle \
    ast_tester/fixtures/oracle/framesets.oracle \
    ast_tester/fixtures/oracle/conversions.oracle
```

## STC-S corpus

`fixtures/stcs/` holds STC-S documents, one row each in `corpus.txt`, with
the files that say what reading and writing each one gives; its `README.md`
gives the layout.  The tree is shared, byte for byte, with the Rust port of
AST, whose StcsChan is held to the same files.

- `check_stcs_corpus <fixtures-dir> <name>` checks one document: the error
  and message in its `.error` file, or the Native dumps of the object and
  the properties KeyMap read (`.native`, `.props.native`), the warnings
  (`.warnings`), the STC-S written at Indent 0 and StcsLength 70, Indent 1
  and StcsLength 20 and, for an `indent` row, Indent 1 and StcsLength 70
  (`.out`, `.out-20`, `.out-indent`) with the warnings of those writes
  (`.write-warnings`), and that each written text reads back to an object
  written as the `.out` text.  The comparison is byte for byte on
  Linux x86_64, where the files were captured, and by the rule of
  `compare_dumps.c`, which it includes, elsewhere.
- One ctest per row, `stcs_corpus_<name>`, registered from `corpus.txt` at
  configure time.  Two documents are listed in the program with the reason:
  `timeinterval-allsky` writes nothing, and the `.out` text of `position`
  is rejected by the reader; each is checked for still doing so.
- The corpus found the crash fixed in `stcschan.c` for a time sub-phrase
  starting with `Time` (`time-identifier`).
  Documents that still crash the reader (a redshift sub-phrase ending at
  `unit` or at its type, and the `SPHER3` and `UNITSPHER` flavours) are
  not in the corpus; the Rust port records them.

## XML corpus

`fixtures/xml/` holds Objects written through an XmlChan and documents read
by one, one row each in `corpus.txt`, with the files that say what writing
and reading each gives; its `README.md` gives the layout.  The tree is
shared, byte for byte, with the Rust port of AST, whose XmlChan is held to
the same files.

- `check_xml_corpus <fixtures-dir> <name>` checks one row: for an object
  row, the XML written in eight settings (`.<setting>.xml`) and that each
  reads back to the Object's Native dump (`.native`); for a rejected row,
  the error and message in its `.error` file; for a wrapped row, the Native
  dump of each Object read in turn (`.<k>.native`) and that the read after
  the last gives nothing.  The comparison is by the rule of
  `compare_dumps.c`, which it includes, as for the STC-S corpus.
- One ctest per row, `xml_corpus_<name>`, registered from `corpus.txt` at
  configure time, with `xml_corpus_negative` (a one-space change to an
  indented file is rejected) and `xml_corpus_write` (the capture
  reproduces the committed files and removes stale ones).
- Every fixture the `roundtrip_<name>` family dumps straight back is also
  written through a default XmlChan, read back through another and dumped,
  by `roundtrip --via xml`, as `roundtrip_xml_<name>`; the dump must be the
  fixture, byte for byte, as the direct family requires, so a difference is
  a value the XML writer or reader lost.  This is where the XmlChan meets
  every class the fixture tree holds, 1058 fixtures against the corpus's
  fourteen Objects.  Nothing is lost at the defaults, nor, swept by hand
  with the attributes `--via xml,<attributes>` passes to the writer, with
  `XmlFormat=quoted`, `Indent=1,Comment=1`, `XmlPrefix=ast`, `Full=1` or
  `Full=-1`, and with `XmlLength=60` since `OutputText` in `xmlchan.c`
  was fixed: it kept the last space and quote end across the lines it
  broke, so a chunk that began where the last line broke and ran past the
  limit without a space or quote, as a run of closing tags does, was
  broken at its own start, for ever, for 64 of the fixtures.  The corpus
  row `cmpmap-deep` and `testxmlchan.c` pin the fix.  The autotools
  `test_roundtrip.tap` runs the same two rows per fixture.
- The corpus found that a comment or processing instruction outside every
  element crashes the reader when the document has no prologue
  (`ReadContent` in `xml.c`); `wrapped/two-objects.xml` starts with an XML
  declaration to avoid it.

## YAML corpus

`fixtures/yaml/` holds ASDF documents read by a YamlChan, one row each in
`corpus.txt`, with the file that says what reading each gives; its
`README.md` gives the layout.  The tree is shared, byte for byte, with the
Rust port of AST, whose YamlChan is held to the same files.

- `check_yaml_corpus <fixtures-dir> <name>` checks one row: for an object
  row, the Native dump of the Object read (`.native`) and that YamlEncoding
  is ASDF after the read; for a rejected row, the error and first message
  in its `.error` file.  The dumps are compared by the rule of
  `compare_dumps.c`, which it includes, as for the STC-S corpus.
- One ctest per row, `yaml_corpus_<name>`, registered from `corpus.txt` at
  configure time when AST is built with libyaml, with `yaml_corpus_negative`
  (a one-space change to a dump is rejected).
- The corpus found that `healpix` and `healpix_polar` projections and the
  `barycentricmeanecliptic` reference frame were refused, and that a time given
  as a number in the `byear`, `jyear` or `jd` format was read as an MJD; these
  are fixed.  The README lists what the reader still does not do as the
  document says, and the rows keep what the library does.
- `testchanroundtrip` reads every Object of every `.map`, `.simp` and
  `.ast` file below `fixtures/` (1119 files, one Object each), writes it
  through an XmlChan with `XmlFormat=NATIVE` and through a YamlChan with
  `YamlEncoding=NATIVE`, reads it back through a fresh channel of the same
  kind, and requires the Native dump of the Object read back to be the
  dump of the Object first read, byte for byte.  Round trips known to fail
  are listed in the source, each with its reason, and one that passes
  fails the test.  The YamlChan half is skipped without a YAML backend,
  and the whole test in a cut-down distribution, which carries only some
  of the fixtures.

The defects that the port found in the C library while porting StcsChan and that are still open, each with a reproducer, are in `docs/issues/2026-12-02-stcschan-c-defects.md`.
It is a verbatim copy of the port's report, so it keeps the port's American spelling and its references to the port's tree.
- `teststcschan_c` compares the PROPS KeyMap of its third document with
  `programs/teststcschan/stcschan-test1-doc3-props.ast` as dump text, as
  astEqual compares only the class of two KeyMaps; the fixture was
  regenerated from what astRead returns.

## Verification

```
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```
Shows 106 default tests (+ 20 conditional PLplot plotter smoke tests),
all passing (minus pre-existing testresimp segfault).
