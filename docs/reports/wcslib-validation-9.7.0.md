# Validation of AST 9.7.0 against WCSLIB 8.10

This report describes how the interpretation of FITS-WCS headers by AST 9.7.0 has been compared with that of WCSLIB, what the comparison found, and where the two libraries still differ.
It was written for the release of AST 9.7.0, in December 2026, and is not updated for later versions.

## Summary

- AST and WCSLIB agree on every FITS-WCS projection that both support, to better than 1E-7 arcseconds.
  The CSC projection can differ by up to 0.02 arcseconds on the sky between two computers, but WCSLIB differs from itself in the same way.
- Of the 243 FITS headers in the test suite, 187 give the same coordinates in both libraries.
  The other 56 are all accounted for: 35 cannot be compared, 17 differ and 4 have pixels at the very edge of a map that only one library accepts.
- The 17 that differ all do so by design, usually because the header follows a convention that WCSLIB does not support or reads differently.
- WCSLIB gives the original coordinates for all 1873 headers that AST writes in a test of many kinds of image and spectrum.
- The comparison found faults in AST, which are now fixed.
  The most serious was that units other than degrees were ignored on celestial axes.
  The FITS Standard requires degrees, so a header with any other unit does not conform to it, but such headers are common and AST now accepts them.
- The comparison runs as part of the test suite, so a change that makes the libraries differ again will be noticed.

## Why compare them

WCSLIB was written by Mark Calabretta, an author of the FITS-WCS papers, and is used by astropy, so it determines what many users expect a header to mean.

AST does not use WCSLIB to interpret a header.
What the keywords mean is decided by the FitsChan class, which is AST's own code and follows the FITS-WCS papers and the FITS Standard directly.
The only code that AST has taken from WCSLIB is that for the map projections, which converts between native spherical coordinates and positions on the projection plane.

The projection code is based on that in WCSLIB 2.9, but this does not mean that AST uses old definitions of the projections.
HPX and XPH were added from later versions, and corrections made in WCSLIB releases up to 8.10 have been applied to the others.
AST has also made changes of its own, so the two copies can no longer be compared line by line, and the comparison in this report is of the results.

Agreement between the libraries is therefore a real test of the code that interprets a header, but a weaker one of the projections, for which AST has mostly the same formulae.

## Method

### Headers that AST reads

`ast_tester/wcsdiff.py` compares the two libraries for every FITS header in `ast_tester/fixtures`.

- The AST values are those in `headers.oracle`, a file of reference values that a separate test compares with the library.
- The WCSLIB values are found by astropy when the test is run.
  Those in this report are from astropy 8.1.0rc1, which contains WCSLIB 8.10.
- Each header is tested at 24 pixel positions, which are transformed to world coordinates, and those world coordinates are transformed back to pixels.
  This gives 5832 positions in each direction.
- The libraries agree if celestial positions are within 1E-6 arcseconds, other coordinates are within 1 part in 1E9, and pixel positions are within 0.001 pixels.
  They must also agree about which positions are valid.
- The limit for the CSC projection is 0.02 arcseconds, for the reason given [below](#the-csc-projection).

The headers include a pair for each projection, one with its reference point at the origin of the celestial coordinates and one with it elsewhere.
There are also headers from real instruments, examples from the FITS-WCS papers, and headers written to test a single feature.
The class of each header, the largest differences and the reason for any disagreement are in `ast_tester/fixtures/oracle/wcsdiff-expected.txt`.

### Headers that AST writes

`testfitsaxes` writes headers for images, spectra and cubes with many arrangements of their axes, in every projection and with many pairs of spectral quantities.
WCSLIB must read the original coordinates back from each one.
The limits are the same, except that values on spectral axes may differ by 1 part in 1E7 because the libraries use different formulae for the refractive index of air.

### Other checks

- `testwcsmap` compares the projections with values from WCSLIB 8.10 at positions where AST's copy of the code has differed from it, such as the edges of HPX facets and the centres of the faces of the cube in CSC and QSC.
- `testfitschan` compares images with a displaced fiducial point with values from WCSLIB 8.10.
  For a fiducial point close to a native pole it uses values that were calculated to 60 digits, with which WCSLIB agrees to 4E-6 arcseconds.
- `testfitschan` also compares the standard of rest and the type of velocity given by each value of the AIPS keyword VELREF with those from WCSLIB.
- `testfitssip` compares positions in images that have a SIP distortion with values calculated from the definition of the polynomials.
- The grism headers were compared with a separate implementation of the equations in FITS-WCS paper III, and agree to 2E-11 pixels.

## Results

| Result | Headers | Meaning |
| --- | --- | --- |
| `AGREE` | 187 | The same coordinates in both directions |
| `DIFF` | 17 | Different coordinates |
| `MASK` | 4 | The same coordinates, but a position is valid in only one library |
| `WCSLIB_REJECT` | 24 | WCSLIB or astropy cannot read the header |
| `OFFSET` | 7 | AST gives offsets from a reference position, as the header asks, and WCSLIB gives absolute positions |
| `AXES` | 2 | The libraries find different numbers of axes |
| `NATIVE` | 2 | The header holds an AST object, not FITS-WCS keywords |

In the 187 headers that agree, 186 have celestial positions within 1E-9 arcseconds, and the other is within 6E-8.
The largest difference on any other axis is 1.2E-13 of the value.

AST and WCSLIB have 28 projections in common: AIR, AIT, ARC, AZP, BON, CAR, CEA, COD, COE, COO, COP, CSC, CYP, HPX, MER, MOL, PAR, PCO, QSC, SFL, SIN, STG, SZP, TAN, TSC, XPH, ZEA and ZPN.
The headers for all of them agree, except that in those for PCO one position on the boundary of the map is valid only in AST.
The headers for the older AIPS codes GLS and NCP also agree.

## Faults that were found and fixed

All of these are fixed in AST 9.7.0.
The size is the largest error that was found in the tests.

| Fault | Size |
| --- | --- |
| Units given by CUNIT were ignored on celestial axes, so a header in arcseconds was read as if it were in degrees | 173 degrees |
| The AIPS GLS projection was read as an oblique SFL projection if its reference latitude was not zero | 84 degrees |
| PVi_1 and PVi_2, which give the native coordinates of the fiducial point, were ignored unless PVi_0 was also set | 40 degrees |
| Longitudes were wrong by 180 degrees if the fiducial point was the south pole of both coordinate systems | 180 degrees of longitude |
| The reference pixel of an image with a SIP distortion moved when its header was written | 5 pixels if the distortion has a constant term of that size, otherwise 0.01 |
| A SIP header was written with constant and linear terms, which the convention does not allow | None in software that uses such terms, but other software may ignore them |
| The inverse of a SIP distortion was a polynomial fitted over a region that did not always include the image | 36 pixels in a test with the reference pixel outside the image, 0.034 in a header from a real mosaic |
| The inverse of a TPV distortion could return a position on the wrong part of the polynomial in an image far from the reference point | Thousands of pixels, for half of the pixels in a test with a distortion of 42 arcseconds in a chip half a degree from the reference point |
| The inverse of a TPV distortion could be bad for a pixel in the same row or column as the reference pixel | No position for a tenth of the pixels in that row and column, in a test with random distortions like those that SCAMP writes |
| The AIPS keyword VELREF was ignored, so the standard of rest was unknown and optical velocities were taken to be radio velocities | 20 km/s |
| A fiducial point within 2 arcseconds of a native pole was treated as if it were at the pole | 2 arcseconds |
| An image with an SFL projection was not written if its fiducial point was the south pole of both coordinate systems, and CRVAL1 and LONPOLE were both 180 degrees | No header |
| The default value of LONPOLE did not include PVi_1 | 2.2 degrees |
| The CSC projection was calculated in single precision | 3 arcseconds near a pole, 0.03 at latitudes below 75 degrees |
| The scale of a non-linear spectral axis was found numerically | 1 part in 1E6 |

The change to CUNIT is the only one that is likely to affect many users.
It is not strictly the correction of a fault.
Section 8.2 of the FITS Standard (version 4.0) says that "Units for celestial coordinate systems defined in this Standard must be degrees", so a header with any other unit does not conform to it.
People do write such headers, though, and those for solar images commonly give positions in arcseconds.
WCSLIB accepts any unit of angle, and AST now does the same.

### The inverse of a SIP distortion

A SIP header gives a polynomial that takes pixel positions towards the sky, and can also give one for the other direction.
The second is often inaccurate: it is wrong by up to 0.13 pixels in the header from a real mosaic.
The SipReplace attribute says what AST does about this.

| SipReplace | Inverse | Error inside the image | Time for a million positions |
| --- | --- | --- | --- |
| 1 (the default) | A polynomial that AST fits to the forward one when it reads the header | At most 0.0008 pixels | 0.11 s |
| 0 | The polynomial in the header, or iteration if it has none | Depends on the header | 0.11 s for a polynomial |
| -1 | Iteration, as in the `all_world2pix` method of astropy | At most 4E-9 pixels | 0.13 to 0.16 s |

The errors and times are for the whole transformation from the sky to pixels, for seven headers, most of them for images from Spitzer, the Palomar Transient Factory and the Hubble Space Telescope.
About 0.1 s of each time is for the rest of that transformation, mostly the projection, so the iteration itself takes five to ten times as long as a polynomial.
The iteration is the one that the `IterInverse` attribute of a PolyMap provides, with `NiterInverse` set to 6 and `TolInverse` to 1E-8.
The fit adds between 0.2 and 4 milliseconds to the time taken to read a header.

The fit covers the image and a margin of a tenth of its size on each side.
It is rejected, and iteration used instead, if it is wrong by more than 0.01 pixels at any of 441 positions in that area.
Iteration is also used if the header does not say how large the image is, or if either dimension is less than 100 pixels.
A fitted polynomial is not reliable a long way from the image, so SipReplace should be set to -1 if such positions matter.

AST also writes the inverse polynomial to a header, for software that needs one.
If it has to fit one at that point, it checks it over the image in the same way, and leaves it out if it is wrong by more than 0.01 pixels anywhere.

### The CSC projection

The CSC projection is defined by polynomials that WCSLIB evaluates in single precision.
AST now has the same code as WCSLIB 8.10, and gives exactly the same bits at 720,000 positions in each direction when both are compiled in the same way.
The compiler matters, because the result depends on whether it uses fused multiply-add instructions.
WCSLIB then differs from itself by up to 0.016 arcseconds from pixels to the sky and 0.08 arcseconds from the sky to pixels, so two programs that use WCSLIB on different computers can differ by this much.

## Remaining differences

### Deliberate

| Headers | Reason |
| --- | --- |
| 7: `car1`, `car2` and `car4` (two copies of each), `total_hi` | AST moves the reference pixel of a CAR image by a whole number of turns so that the image is within 180 degrees of it. WCSLIB does not, so it gives no coordinates for part of such an image, or gives a pixel position one turn away. |
| 2: `projp-pv`, `alt-spectral` | PVi_1 and PVi_2 are both zero in a TAN image. Taken literally, this puts the image 90 degrees from the position given by CRVAL. AST ignores the values and issues a warning. |
| 2: `tan-polytan`, `tan-zeropv` | AST reads the parameters as the coefficients of a distortion polynomial, a convention that is older than the Standard. This can be changed with the PolyTan attribute. |
| 3: `class-write`, `class-spec`, `class-spec-hel` | The headers use the conventions of the CLASS software, in which CRVAL is an offset from the rest frequency. WCSLIB does not support them. |
| 2: `wave-gra`, `awav-gri` | The axis gives the wavelength in air and the grism is in a vacuum, or the reverse. AST converts between them with the formula in FITS-WCS paper III (IUGG 1999), and WCSLIB with that of Edlén (1953). The difference is 6.5E-7 of the wavelength. |
| 1: `sao-tan` | The header has a polynomial distortion written by SAO software. AST uses it and WCSLIB ignores it. |

The four `MASK` headers are harmless, since each concerns only positions at the very edge of a map.
AST accepts longitudes from -180 degrees up to, but not including, 180 degrees from the reference point of a CAR image, whereas WCSLIB includes both ends.
In the two PCO headers a single position on the boundary of the map is accepted by AST and rejected by WCSLIB.

Some deliberate differences are not found by the comparison.

An AIPS velocity axis (`VELO`, or a type such as `VELO-LSR`) in a header with no VELREF keyword is a radio velocity in AST and an optical velocity in WCSLIB.
This does not change the numbers on the axis.
AST wrote such headers for radio velocities before it included VELREF in them.

None of the headers that were compared has a GLS projection of either of these kinds:

- If a GLS header has a non-zero reference latitude and also has `CDi_j` or `PCiiijjj` keywords, AST reads it as an oblique SFL projection.
  That is what IRAF means by GLS, and the AIPS convention does not use those keywords.
  WCSLIB uses the AIPS definition for every GLS header.
- If the reference latitude of an AIPS GLS header is exactly 90 or -90 degrees, the longitudes given by WCSLIB differ by 180 degrees from those of the AIPS formula, which AST follows.

Most of the 24 headers that cannot be read by WCSLIB use codes that are not in the Standard but that AST supports: TPN, TNX, ZPX, ATF, axes of azimuth and elevation, and the spectral codes of a draft of FITS-WCS paper III.
The values that AST gives for four of those draft codes were compared with those of WCSLIB for the equivalent codes in the Standard, and agree to within 4E-11.

### Not deliberate

- CUNIT is still ignored on celestial axes that use look-up tables (the `-TAB` algorithm).

## Limits of the comparison

- Only the primary axis description of a header is compared.
  Alternate descriptions are checked by comparing the output of AST with reference files, and for a few headers in `testfitschan`.
- Only coordinates are compared.
  Differences in the metadata that goes with them, such as the reference frame, the equinox or the standard of rest, are not found.
- The headers that AST writes are compared for FITS-WCS only, and not for the older encodings.
- A fault that is common to both libraries would not be found, in particular in the formulae of a projection that AST took from WCSLIB.

## Repeating it

The comparison needs a CMake build and a Python that has numpy and astropy.
Without them the tests are reported as skipped.

```shell
cmake -B build && cmake --build build
ctest --test-dir build -R 'wcsdiff|fitsaxes' --output-on-failure
```

This command prints the result for each header, and writes the worst positions for each one that does not agree to the directory `details`:

```shell
python ast_tester/wcsdiff.py --details details
```
