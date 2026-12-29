# Performance of AST 9.7.0 compared with 9.6.0

This report describes how much faster AST 9.7.0 is than AST 9.6.0, how that was done, and how the results were shown to be as accurate as before.
It was written for the release of AST 9.7.0, in December 2026, and is not updated for later versions.
A [companion report](wcslib-validation-9.7.0.md) compares the coordinates that AST 9.7.0 finds with those of WCSLIB.

## Summary

- Finding the position on the sky of every pixel of a detector takes 1.3 seconds instead of 3.9 for the Wide Field Instrument of the Roman Space Telescope, and 1.1 seconds instead of 6.4 for LSSTCam at the Rubin Observatory, with one thread of an Apple M1 Ultra.
  On an AMD EPYC 7713 it takes 1.3 seconds instead of 5.4, and 1.6 instead of 13.
  [Two real cameras](#two-real-cameras) gives the details.
- The classes of Mapping that take most of the time for a modern camera are between 2 and 20 times faster for large numbers of points on an Apple M1 Ultra, between 3 and 37 times faster on an AMD EPYC 9555, between 3 and 31 times faster on an EPYC 7713, and between 3 and 25 times faster on an older EPYC 7702P: PolyMap, ChebyMap, SplineMap, MatrixMap and SphMap.
- Whole transformations between the pixels of an image and the sky are faster too.

  | Times faster | Direction | M1 Ultra | EPYC 9555 | EPYC 7713 | EPYC 7702P |
  | --- | --- | ---: | ---: | ---: | ---: |
  | LSSTCam, at the Vera C. Rubin Observatory | To sky | 5.9 | 9.6 | 7.8 | 7.1 |
  | | To pixels | 8.6 | 15.3 | 13.6 | 11.8 |
  | SIP distortion, from the Spitzer Space Telescope and a mosaic camera | To sky | 2.6 to 3.1 | 3.0 to 3.5 | 2.7 to 3.1 | 2.6 to 3.1 |
  | | To pixels | 2.7 to 2.9 | 3.3 to 3.4 | 3.4 to 3.5 | 3.2 to 3.3 |
  | A plain projection, typically | To sky | 1.5 | 2.3 | 2.0 | 1.9 |
  | | To pixels | 1.2 | 1.8 | 1.8 | 1.6 |

- No build option, special compiler or particular processor is needed.
- There has been no loss of accuracy.
  - Polynomials and matrices give the same results as before, to the last bit.
  - Inverses, spherical coordinates and splines differ from before only in the last digits, and are as close as before to values calculated to 60 digits.
  - In 94 images of the sky, no position has moved by more than 2E-10 arcseconds because of this work.
- Results are more consistent than before.
  On ARM processors, every transformation tested here gives the same bits with GCC and Clang, and on Linux and macOS.
- A few things are slower, and are [listed below](#what-is-slower).

## How the times were measured

`perf/compare_versions.py` builds two versions of AST in the same way, and runs the same benchmark programs with each.

- The versions are AST 9.6.0 and the development versions of 28 and 29 December 2026, which became 9.7.0.
- The computer is an Apple M1 Ultra, except where another is named.
  Both versions were built with Apple Clang 21 and the options of a normal release build (`-O3`).
- The two versions were run alternately, five times each, because other programs were also using the computer.
  Each time in the tables is the median, and each ratio is the median of the five ratios.
  They are repeatable to about 5 per cent, so smaller differences mean nothing.
- One thread is used.

Unless stated otherwise, times are nanoseconds for each point when 65536 points are transformed in one call.

## Results

### Two real cameras

These are the complete transformations between the pixels of one detector and the sky, as a pipeline would use them.

- **The Wide Field Instrument of the Roman Space Telescope**: a calibrated image (Level 2) of 4088 x 4088 pixels, whose WCS was written by the Python package `gwcs` and read from the ASDF file by AST.
  Its distortion is a polynomial of degree 5.
- **LSSTCam, the camera of the Vera C. Rubin Observatory**: an image from one of its 189 detectors, with 4072 x 4000 pixels, whose distortion is described by a polynomial and a cubic spline.
  The spline has to be inverted by iteration to go from the sky to pixels.

| Every pixel of one detector | Direction | M1 Ultra, 9.6.0 | 9.7.0 | Times faster | EPYC 7713, 9.6.0 | 9.7.0 | Times faster |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Roman, 16.7 million pixels | To sky | 3.91 s | 1.27 s | 3.1 | 5.40 s | 1.34 s | 4.1 |
| | To pixels | 3.91 s | 1.28 s | 3.1 | 5.38 s | 1.33 s | 4.1 |
| LSSTCam, 16.3 million pixels | To sky | 6.43 s | 1.05 s | 6.1 | 13.3 s | 1.65 s | 8.0 |
| | To pixels | 27.1 s | 3.17 s | 8.4 | 50.5 s | 3.58 s | 14.1 |

These times are for one thread.
The times for the EPYC 7713 are the medians of three runs, with GCC 11.5 on Linux.
Different threads can work on different images, or on parts of the same one, if each has its own copy of the FrameSet.
`perf/compare_versions.py --only scale` repeats the measurements of AST on another computer.
The figure, and the times given below it, are for the M1 Ultra, except where another processor is named.
The two rows of the figure have different vertical scales.

![Four charts of the millions of points transformed each second by AST 9.6.0 and 9.7.0, against the number of points in a call, for the Roman and LSSTCam images in each direction. The speed rises with the number of points up to about 4096, and is then constant up to 16 million. There it is 13 against 4.3 for Roman in both directions, 15 against 2.5 for LSSTCam from pixels to sky, and 5.1 against 0.6 from sky to pixels. The Python package gwcs, shown for Roman alone, is far slower for small calls, passes AST 9.6.0 at about 16 thousand points to the sky and 40 thousand to pixels, and reaches 7.8, which is less than AST 9.7.0.](performance-9.7.0-cameras.svg)

- **The speed is the same for 16 thousand points as for 16 million.**
  It varies by less than 5 per cent in that range, for both versions.
  On the EPYC 7713 this is true of the Roman image, but the LSSTCam image needs calls of 65 thousand points to reach full speed: calls of between 4 and 16 thousand take about 45 nanoseconds longer for each point to the sky, in both versions.
  AST passes the points through a chain of Mappings in batches of 8192, so the intermediate values stay in the cache of the processor, however large the call.
  A program does not need to divide an image into pieces to make this efficient.
  The same is true of a PolyMap, SplineMap, SphMap or full MatrixMap used alone.
  A MatrixMap with a diagonal matrix, which takes only 0.3 nanoseconds for each point, slows to 0.5 above a million points in both versions, because it is then waiting for memory.
- **Points should not be transformed one at a time.**
  A call for one point takes 18 microseconds with the Roman FrameSet, nearly all of it spent in preparing each of the Mappings.
  A call for 1024 points takes 91.
  So a catalogue of a thousand sources should be done in one call, not in a thousand, and an image done pixel by pixel would take five minutes instead of 1.3 seconds.
- **The coordinates are the same.**
  For a grid of 65536 positions on each detector, no position on the sky differs between the versions by more than 1E-10 arcseconds, and none on the detector by more than 5E-10 pixels.
- **AST 9.7.0 is faster than the Python package `gwcs` for calls of any size.**
  With version 1.0.3 of `gwcs`, the Roman image takes 2.1 seconds in each direction, compared with 1.3 for AST.
  AST 9.6.0 was slower than `gwcs` for calls of more than about 16 thousand points to the sky, or 40 thousand to pixels.
  Small calls differ much more: 1024 points take 1.6 milliseconds to the sky with `gwcs` and 0.09 with AST, and a single point takes 1.5 milliseconds and 0.018.
  `gwcs` read the same WCS from an ASDF file and used one thread, and its check that points are inside the image was turned off, because AST has no such check.
  For the grid of 65536 positions, AST and `gwcs` agree to 1.5E-10 arcseconds on the sky and 1E-9 pixels on the detector.
  The LSSTCam image cannot be compared in this way, because ASDF can only describe splines of one variable.
- **The Roman image gains less**, because its polynomial is no longer what takes the time.
  That took more than half of the time in 9.6.0 and takes a tenth of it now.
  More than half is now spent in four conversions between Cartesian and spherical coordinates, although they are faster than before too, and most of the rest in the simple steps between them.

### Mappings

| Mapping | Forward, 9.6.0 | 9.7.0 | Times faster | Inverse, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PolyMap, 1 axis, degree 3 | 9.19 | 0.97 | 9.6 | 83.1 | 17.6 | 4.8 |
| PolyMap, 2 axes, degree 1 | 18.5 | 1.00 | 18.5 | - | - | - |
| PolyMap, 2 axes, degree 2 | 34.7 | 2.14 | 16.4 | 235 | 20.7 | 11.3 |
| PolyMap, 2 axes, degree 5 | 127 | 7.25 | 17.3 | - | - | - |
| PolyMap, 3 axes, degree 2 | 37.8 | 2.06 | 18.5 | 470 | 72.2 | 6.4 |
| ChebyMap, 2 axes, degree 3 | 41.4 | 3.73 | 11.2 | - | 49.4 | - |
| SplineMap, cubic, 30 x 30 coefficients, pixel order | 207 | 16.9 | 12.2 | 1455 | 73.9 | 19.7 |
| SplineMap, the same, random order | 274 | 53.8 | 5.0 | 1968 | 173 | 11.3 |
| MatrixMap, 2 x 2 | 5.09 | 0.97 | 5.2 | 5.06 | 0.97 | 5.2 |
| MatrixMap, 3 x 3 | 11.4 | 2.02 | 5.7 | 11.4 | 2.02 | 5.6 |
| SphMap | 54.8 | 12.5 | 4.4 | 20.1 | 8.19 | 2.5 |
| RateMap of a PolyMap | 1909 | 1231 | 1.5 | - | - | - |
| Pixels of one image to those of another with the same projection, if only one header has `LONPOLE` | 120 | 0.32 | 380 | 119 | 0.36 | 328 |

The points are in random order, except for the lines marked "pixel order", in which neighbouring points are close together, as they are in an image.
The iterative inverse of a ChebyMap is new, so it has no earlier time.

### Other processors

The same comparison was made on three server processors.
The first is an AMD EPYC 9555, which has AVX-512, with GCC 11.5 on Linux.
Nothing else was using the computer.

| Mapping, on an EPYC 9555 | Forward, 9.6.0 | 9.7.0 | Times faster | Inverse, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PolyMap, 1 axis, degree 3 | 7.71 | 0.522 | 14.8 | 68.9 | 15.0 | 4.6 |
| PolyMap, 2 axes, degree 1 | 10.2 | 0.756 | 13.6 | - | - | - |
| PolyMap, 2 axes, degree 2 | 19.5 | 1.23 | 15.8 | 130 | 15.5 | 8.4 |
| PolyMap, 2 axes, degree 5 | 69.6 | 3.37 | 20.7 | - | - | - |
| PolyMap, 3 axes, degree 2 | 17.1 | 1.33 | 12.8 | 254 | 82.2 | 3.1 |
| ChebyMap, 2 axes, degree 3 | 24.6 | 2.14 | 11.5 | - | 40.0 | - |
| SplineMap, cubic, 30 x 30 coefficients, pixel order | 344 | 14.0 | 24.6 | 2330 | 63.5 | 36.7 |
| SplineMap, the same, random order | 370 | 45.8 | 8.1 | 2600 | 149 | 17.5 |
| MatrixMap, 2 x 2 | 2.73 | 0.849 | 3.2 | 2.76 | 0.851 | 3.2 |
| MatrixMap, 3 x 3 | 5.64 | 1.78 | 3.2 | 5.60 | 1.79 | 3.1 |
| SphMap | 34.9 | 3.49 | 10.0 | 30.8 | 2.49 | 12.4 |
| RateMap of a PolyMap | 1230 | 868 | 1.4 | - | - | - |
| Pixels of one image to those of another with the same projection, if only one header has `LONPOLE` | 74.4 | 0.627 | 118 | 74.4 | 0.616 | 121 |

The SphMap gains more than on the M1 Ultra because its loops use vectors of eight numbers on this processor, where those of the M1 Ultra hold two.
The SplineMap gains more because the old code was slower here than on the M1 Ultra, but the new code is faster.

The second is an AMD EPYC 7713, which has AVX2 but not AVX-512.
The compiler was the same.

| Mapping, on an EPYC 7713 | Forward, 9.6.0 | 9.7.0 | Times faster | Inverse, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PolyMap, 1 axis, degree 3 | 13.9 | 1.02 | 13.5 | 124 | 25.9 | 4.8 |
| PolyMap, 2 axes, degree 1 | 20.9 | 1.40 | 14.9 | - | - | - |
| PolyMap, 2 axes, degree 2 | 39.4 | 2.43 | 16.2 | 280 | 32.0 | 8.7 |
| PolyMap, 2 axes, degree 5 | 136 | 7.39 | 18.5 | - | - | - |
| PolyMap, 3 axes, degree 2 | 37.3 | 2.38 | 15.7 | 505 | 134 | 3.8 |
| ChebyMap, 2 axes, degree 3 | 51.2 | 4.28 | 11.9 | - | 77.5 | - |
| SplineMap, cubic, 30 x 30 coefficients, pixel order | 543 | 25.2 | 20.9 | 3700 | 120 | 30.8 |
| SplineMap, the same, random order | 601 | 73.9 | 8.1 | 4220 | 248 | 16.9 |
| MatrixMap, 2 x 2 | 6.41 | 1.31 | 4.8 | 6.22 | 1.32 | 4.7 |
| MatrixMap, 3 x 3 | 11.2 | 2.65 | 4.2 | 11.2 | 2.57 | 4.2 |
| SphMap | 54.1 | 10.5 | 5.2 | 49.3 | 7.58 | 6.5 |
| RateMap of a PolyMap | 2620 | 1700 | 1.5 | - | - | - |
| Pixels of one image to those of another with the same projection, if only one header has `LONPOLE` | 130 | 1.32 | 98.4 | 130 | 1.32 | 98.7 |

The third is an AMD EPYC 7702P, which is older and also has only AVX2.
The compiler was again the same.
The times varied more on this computer, but the median of the five is little affected.

| Mapping, on an EPYC 7702P | Forward, 9.6.0 | 9.7.0 | Times faster | Inverse, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PolyMap, 1 axis, degree 3 | 14.8 | 1.13 | 13.1 | 129 | 27.3 | 4.8 |
| PolyMap, 2 axes, degree 1 | 20.2 | 1.61 | 12.5 | - | - | - |
| PolyMap, 2 axes, degree 2 | 40.3 | 2.71 | 15.2 | 284 | 33.9 | 8.3 |
| PolyMap, 2 axes, degree 5 | 152 | 7.63 | 19.9 | - | - | - |
| PolyMap, 3 axes, degree 2 | 36.9 | 2.76 | 13.4 | 548 | 133 | 4.1 |
| ChebyMap, 2 axes, degree 3 | 51.2 | 4.65 | 11.1 | - | 83.2 | - |
| SplineMap, cubic, 30 x 30 coefficients, pixel order | 516 | 28.4 | 18.1 | 3460 | 132 | 25.3 |
| SplineMap, the same, random order | 587 | 79.4 | 7.3 | 4220 | 281 | 14.2 |
| MatrixMap, 2 x 2 | 5.34 | 1.50 | 3.5 | 5.28 | 1.47 | 3.6 |
| MatrixMap, 3 x 3 | 11.1 | 3.10 | 3.6 | 11.1 | 3.13 | 3.6 |
| SphMap | 57.0 | 11.6 | 4.9 | 51.2 | 9.73 | 5.3 |
| RateMap of a PolyMap | 2830 | 2340 | 1.2 | - | - | - |
| Pixels of one image to those of another with the same projection, if only one header has `LONPOLE` | 150 | 1.28 | 118 | 150 | 1.28 | 117 |

AVX2 has vectors of four numbers, so on both of these processors the gains for the SphMap lie between those of the M1 Ultra and the EPYC 9555.

The complete change since 9.6.0 was also measured with GCC 15 on Linux, in a virtual machine on the M1 Ultra.
The pattern is the same, which shows that it does not depend on one compiler.

| Times faster, GCC 15 on Linux | Forward | Inverse |
| --- | ---: | ---: |
| PolyMap, degree 1 | 9.0 | - |
| PolyMap, degree 2 | 10.7 | 7.2 |
| PolyMap, degree 5 | 10.9 | - |
| ChebyMap, degree 3 | 7.6 | - |
| SplineMap, pixel order | 13.8 | 22.4 |
| MatrixMap, 2 x 2 | 4.0 | - |
| MatrixMap, 3 x 3 | 3.0 | - |
| SphMap | 3.0 | 3.5 |
| LSSTCam, with a SplineMap | 5.6 | 9.9 |
| Spitzer IRAC, SIP distortion | 1.9 | 3.0 |
| Plain TAN projection, rotated | 1.4 | 1.3 |

### Small numbers of points

![Two charts of how many times faster AST 9.7.0 is than 9.6.0, against the number of points in a call. For one point there is little change, except for SplineMaps. The gain grows with the number of points and is nearly complete at 4096.](performance-9.7.0-speedup.svg)

| Times faster | 1 point | 8 | 64 | 512 | 4096 | 65536 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PolyMap, degree 2, forward | 1.0 | 1.2 | 3.5 | 10.8 | 15.4 | 16.4 |
| PolyMap, degree 2, inverse | 1.6 | 2.0 | 5.2 | 10.3 | 11.1 | 11.3 |
| ChebyMap, degree 3, forward | 1.0 | 1.3 | 3.6 | 8.5 | 11.0 | 11.2 |
| SplineMap, cubic, forward | 1.2 | 3.0 | 8.3 | 11.0 | 12.1 | 12.2 |
| SplineMap, cubic, inverse | 3.0 | 10.0 | 17.3 | 18.6 | 19.8 | 19.7 |
| MatrixMap, 3 x 3, forward | 1.0 | 1.0 | 2.1 | 5.4 | 7.0 | 7.2 |
| SphMap, forward | 0.9 | 1.0 | 1.1 | 1.2 | 3.8 | 4.4 |
| SphMap, inverse | 1.0 | 1.0 | 1.2 | 1.6 | 2.1 | 2.5 |

A call to `astTran2` or `astTranP` takes between 0.3 and 0.9 microseconds before any arithmetic is done, depending on the processor, and that has hardly changed.
For one point it is most of the time.
**A program that has many points to transform should pass them all in one call**, and this matters more than ever: a PolyMap of degree 2 takes 2.1 nanoseconds for each point in a call with 65536, and 610 nanoseconds in a call with one.

The sudden rise in the line for the SphMap has nothing to do with AST.
The old code contained branches, and a processor learns the pattern of branches if the same few points are transformed again and again, as they are in a benchmark.
In calls of 256 points, the old SphMap took 18 nanoseconds for each point if the points were the same in every call, but 57 if they were different.
The new one takes 15 in either case.
So for real data the gain with 256 points is a factor of 3.9, not the 1.2 in the chart.

### FITS headers and FrameSets

These are whole transformations from pixels to world coordinates and back, for a grid of 256 x 256 pixels that covers the image.

| Image | To world, 9.6.0 | 9.7.0 | Times faster | To pixels, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LSSTCam, with a SplineMap (`lsst2`) | 399 | 68.0 | 5.9 | 1705 | 199 | 8.6 |
| LSSTCam, with PolyMaps alone (`lsst`) | 183 | 49.1 | 3.8 | 811 | 144 | 5.6 |
| Spitzer IRAC, SIP distortion (`sip`) | 118 | 45.3 | 2.6 | 312 | 109 | 2.9 |
| Mosaic camera, SIP distortion (`sip-mosaic`) | 142 | 45.7 | 3.1 | 294 | 108 | 2.7 |
| KPNO mosaic camera, TNX distortion (`tnx`) | 98.1 | 53.0 | 1.9 | 234 | 179 | 1.3 |
| Mosaic camera, ZPX distortion (`zpx`) | 111 | 94.4 | 1.2 | 87.8 | 70.3 | 1.2 |
| JCMT spectral cube (`a20070718_00010_02_cube`) | 59.1 | 44.5 | 1.3 | 123 | 111 | 1.1 |
| Digitised Sky Survey plate (`dss`) | 94.5 | 53.9 | 1.8 | 228 | 177 | 1.3 |
| Plain TAN projection, rotated (`tan-rotated`) | 58.8 | 41.4 | 1.5 | 119 | 100 | 1.2 |
| Whole sky in HEALPix (`hpx-wholesky`) | 10.8 | 10.5 | 1.0 | 34.9 | 34.4 | 1.0 |

The gains are mostly larger on the three server processors.

| Image, on an EPYC 9555 | To world, 9.6.0 | 9.7.0 | Times faster | To pixels, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LSSTCam, with a SplineMap (`lsst2`) | 490 | 51.3 | 9.6 | 1890 | 124 | 15.3 |
| LSSTCam, with PolyMaps alone (`lsst`) | 140 | 34.9 | 4.0 | 472 | 74.7 | 6.3 |
| Spitzer IRAC, SIP distortion (`sip`) | 102 | 33.7 | 3.0 | 185 | 54.4 | 3.4 |
| Mosaic camera, SIP distortion (`sip-mosaic`) | 118 | 34.1 | 3.5 | 183 | 55.0 | 3.3 |
| KPNO mosaic camera, TNX distortion (`tnx`) | 98.9 | 58.1 | 1.7 | 236 | 196 | 1.2 |
| Mosaic camera, ZPX distortion (`zpx`) | 179 | 138 | 1.3 | 74.9 | 33.6 | 2.2 |
| JCMT spectral cube (`a20070718_00010_02_cube`) | 78.7 | 39.3 | 2.0 | 99.4 | 61.0 | 1.6 |
| Digitised Sky Survey plate (`dss`) | 96.8 | 57.7 | 1.7 | 232 | 192 | 1.2 |
| Plain TAN projection, rotated (`tan-rotated`) | 72.5 | 31.8 | 2.3 | 91.9 | 51.2 | 1.8 |
| Whole sky in HEALPix (`hpx-wholesky`) | 9.59 | 9.46 | 1.0 | 16.9 | 17.3 | 1.0 |

| Image, on an EPYC 7713 | To world, 9.6.0 | 9.7.0 | Times faster | To pixels, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LSSTCam, with a SplineMap (`lsst2`) | 832 | 106 | 7.8 | 3150 | 231 | 13.6 |
| LSSTCam, with PolyMaps alone (`lsst`) | 273 | 76.5 | 3.6 | 905 | 144 | 6.3 |
| Spitzer IRAC, SIP distortion (`sip`) | 195 | 72.4 | 2.7 | 349 | 99.2 | 3.5 |
| Mosaic camera, SIP distortion (`sip-mosaic`) | 231 | 74.5 | 3.1 | 342 | 99.7 | 3.4 |
| KPNO mosaic camera, TNX distortion (`tnx`) | 191 | 119 | 1.6 | 513 | 433 | 1.2 |
| Mosaic camera, ZPX distortion (`zpx`) | 309 | 244 | 1.3 | 135 | 64.9 | 2.1 |
| JCMT spectral cube (`a20070718_00010_02_cube`) | 154 | 91.1 | 1.7 | 180 | 120 | 1.5 |
| Digitised Sky Survey plate (`dss`) | 184 | 119 | 1.6 | 513 | 422 | 1.2 |
| Plain TAN projection, rotated (`tan-rotated`) | 135 | 69.0 | 2.0 | 160 | 92.0 | 1.8 |
| Whole sky in HEALPix (`hpx-wholesky`) | 19.0 | 18.7 | 1.0 | 31.5 | 31.9 | 1.0 |

| Image, on an EPYC 7702P | To world, 9.6.0 | 9.7.0 | Times faster | To pixels, 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LSSTCam, with a SplineMap (`lsst2`) | 816 | 114 | 7.1 | 3170 | 267 | 11.8 |
| LSSTCam, with PolyMaps alone (`lsst`) | 290 | 82.1 | 3.5 | 994 | 162 | 6.1 |
| Spitzer IRAC, SIP distortion (`sip`) | 206 | 77.6 | 2.6 | 385 | 118 | 3.3 |
| Mosaic camera, SIP distortion (`sip-mosaic`) | 242 | 79.1 | 3.1 | 381 | 120 | 3.2 |
| KPNO mosaic camera, TNX distortion (`tnx`) | 195 | 124 | 1.6 | 539 | 488 | 1.1 |
| Mosaic camera, ZPX distortion (`zpx`) | 304 | 236 | 1.3 | 150 | 76.5 | 2.0 |
| JCMT spectral cube (`a20070718_00010_02_cube`) | 163 | 100 | 1.6 | 201 | 142 | 1.4 |
| Digitised Sky Survey plate (`dss`) | 190 | 124 | 1.5 | 531 | 476 | 1.1 |
| Plain TAN projection, rotated (`tan-rotated`) | 139 | 73.7 | 1.9 | 179 | 112 | 1.6 |
| Whole sky in HEALPix (`hpx-wholesky`) | 20.0 | 19.8 | 1.0 | 38.7 | 38.5 | 1.0 |

`perf/bench_frameset` timed all 177 of the headers and FrameSets that the test suite uses for this.
The median gain is 1.34 from pixels to world coordinates and 1.14 in the other direction on the M1 Ultra, 2.2 and 1.8 on the EPYC 9555, 1.9 and 1.7 on the EPYC 7713, and 1.8 and 1.6 on the EPYC 7702P.
Most of these are simple images with a projection such as TAN, where the gain comes from the SphMap alone.

The projections themselves (the WcsMap class) are as fast as they were in 9.6.0, to within a few per cent, with one exception.
The polynomial distortion in a TPV, TNX or DSS header is faster if it has no terms above third order.
That change came after the EPYC processors were timed, so their tables do not show it for the TNX and DSS images.
They now take about half of the time for an ordinary image, so they are the place to look for the next improvement.
About a fifth of all the time goes on `fmod`.
Two thirds of that is in the projection code, which uses it to recognise angles that are exact multiples of 90 degrees, and the rest brings longitudes into the range from -180 to 180 degrees.

### Other operations

| Operation | 9.6.0 | 9.7.0 | Times faster |
| --- | ---: | ---: | ---: |
| Unlock and lock a FrameSet | 1.28 microseconds | 0.602 microseconds | 2.1 |
| Moc of a 2-degree Circle, `MaxOrder` 12, `MinOrder` 12 | 16.4 ms | 11.8 ms | 1.4 |
| Moc of a 2-degree Circle, `MaxOrder` 12, default `MinOrder` | 1.78 ms | 3.42 ms | 0.5 |
| `astMask` inside a Circle, 1024 x 1024 pixels | 5.34 ms | 6.87 ms | 0.8 |
| `astMask` outside a Circle, 1024 x 1024 pixels | 5.7 ms | 7.07 ms | 0.8 |
| Read the header of a Spitzer image with SIP distortion | 6.42 ms | 3.73 ms | 1.8 |
| Read the header of a mosaic camera with SIP distortion | 4.37 ms | 1.19 ms | 3.6 |
| Read the header of a plain TAN image | 0.242 ms | 0.253 ms | 0.95 |
| Read a dump of the LSSTCam FrameSet with a SplineMap | 1.26 ms | 1.24 ms | 1.03 |

### What is slower

- **A MathMap** is about 10 to 15 per cent slower, because it now treats a NaN from its expressions as a bad value.
  This was done to correct a fault.
  The cost is relatively greater for short expressions, such as those that describe a logarithmic spectral axis, which takes up to 30 per cent longer.
- **An image in which most pixels are outside the map**, such as an all-sky image with empty corners, can be slower: five of the 177 take 1.1 to 1.4 times as long from pixels to world coordinates for this reason, with between 48 and 81 per cent of their positions outside the map.
  The worst is a small image with a ZPN projection, at 35 nanoseconds for each pixel instead of 25.
  The old SphMap skipped a bad position almost for nothing.
  The new one does the arithmetic for a whole block of 256 if any position in it is good.
  On the EPYC processors the new arithmetic is quick enough to make up for this, and none of these images is slower.
- **Making a Moc from a simple Region** takes up to about twice as long as before with the default `MinOrder`, or 1.5 times on the EPYC processors.
  The old method was quicker because it could miss cells.
  For example, a Circle of radius 0.2 degrees gave an empty Moc if `MaxOrder` was 8 or 10.
  The new method is faster for complicated Regions, and if `MinOrder` is high.
- **`astMask`** takes 1 to 3 nanoseconds more for each pixel within the bounds of a Circle.
  It needs half as much memory for a large image, and it now treats pixels on the boundary as the `Closed` attribute says.
- **A call for a single point** typically takes about 10 nanoseconds longer on macOS, out of 500, 15 to 30 on the EPYC 9555, out of 300 to 500, and 10 to 40 on the EPYC 7702P, out of 900 or more.
  There was no clear difference on the EPYC 7713, where such a call takes 600 or more.
  This comes from a correction to the data that AST keeps for each thread, which used to leak.
  The largest difference is for a conversion between ICRS and ecliptic coordinates, which takes about 10 per cent longer on the EPYC processors.
- **Reading a header** takes about 2 per cent longer, though not on the EPYC 7713 or 7702P.
  It takes 6 to 10 per cent longer if the celestial axes have units other than degrees or a CAR projection, and up to 16 per cent longer for a GLS projection, because AST now does more to interpret these correctly.
  A header with SIP distortions is read in less time than before.

## How the gains were made

Nothing here needs a new build option, a particular compiler or a particular processor, and no code was written in assembler or with functions that belong to one kind of processor.
The code is ordinary C, arranged so that a compiler can use the processor well.
The ideas apply to any code that does the same calculation for many independent points.

### Why the old code was slow

The largest loss was in how the loops were nested.
AST 9.6.0 evaluated a polynomial like this, for one point after another:

```c
for( i = 0; i < npoint; i++ ) {
   xp[ 0 ] = yp[ 0 ] = 1.0;
   for( p = 1; p <= mxpow; p++ ) {        /* powers of this point */
      xp[ p ] = xp[ p - 1 ]*x[ i ];
      yp[ p ] = yp[ p - 1 ]*y[ i ];
   }
   sum = 0.0;
   for( k = 0; k < nterm; k++ ) {         /* terms at this point */
      sum += coeff[ k ]*xp[ px[ k ] ]*yp[ py[ k ] ];
   }
   out[ i ] = sum;
}
```

A modern processor can do two, four or eight of the same operation at once, on neighbouring numbers in memory (a vector), and can start several such operations in every clock cycle.
This code lets it do neither.

- Each addition to `sum` needs the result of the one before, so the processor must wait several cycles between them.
- The inner loop is over terms, whose powers come from scattered places, so there are no neighbouring numbers on which to do the same operation.
- The compiler may not rearrange the sum, as that would change its rounding.

The real code also asked if each value was bad, inside the inner loop.

### Put the loop over points innermost

The points do not depend on each other, so the loops can be exchanged:

```c
#define BLOCK 256

static void multiply( int n, const double *restrict a,
                      const double *restrict b, double *restrict out ) {
   for( int i = 0; i < n; i++ ) out[ i ] = a[ i ]*b[ i ];
}

static void add_term( int n, double c, const double *restrict xp,
                      const double *restrict yp, double *restrict out ) {
   for( int i = 0; i < n; i++ ) out[ i ] += c*xp[ i ]*yp[ i ];
}

for( start = 0; start < npoint; start += BLOCK ) {
   n = npoint - start < BLOCK ? npoint - start : BLOCK;
   for( p = 1; p <= mxpow; p++ ) {              /* one row for each power */
      multiply( n, xp[ p - 1 ], x + start, xp[ p ] );
      multiply( n, yp[ p - 1 ], y + start, yp[ p ] );
   }
   for( i = 0; i < n; i++ ) out[ start + i ] = 0.0;
   for( k = 0; k < nterm; k++ ) {               /* one pass for each term */
      add_term( n, coeff[ k ], xp[ px[ k ] ], yp[ py[ k ] ], out + start );
   }
}
```

For a polynomial of degree 2 with six terms, the first form takes 4.5 nanoseconds for each value on the M1 Ultra, and the second takes 1.9.

(If the polynomial is known when the program is compiled, a good compiler can do all of this by itself.
AST is given its polynomials when it runs.)

The important point is that **the results are the same to the last bit**.
Each point still has the same operations in the same order, and all that has changed is which point is worked on next.
This is why the compiler is allowed to use vectors here, when it was not allowed to before.
There is no need for an option such as `-ffast-math`, which lets a compiler change the order of a sum and so change the results.

`restrict` promises the compiler that the arrays do not overlap.
Without it, the compiler has to add a test, or give up.

PolyMap, ChebyMap and MatrixMap all work this way now.
A ChebyMap needs only a different rule for forming one row from those before it, so it shares the rest of the code with PolyMap.

### Work in blocks that fit in the cache

The example forms the powers for 256 points at a time, not for the whole array.
The rows of powers of a typical polynomial then take 14 to 26 kilobytes, which fits in the smallest and fastest cache of the processor, so every pass over the terms finds its data there.
On an AMD EPYC 7713P, blocks of 64, 256 and 1024 points were equally fast.
Blocks of 4096 were 8 to 16 per cent slower, and blocks of 65536 were 13 to 20 per cent slower.
AST therefore uses a fixed size, and does not ask the processor how large its caches are.

Setting up a block has a cost, so for fewer than eight points AST still does one at a time.

### Load and store less

In the example, each term loads and stores the whole row of sums.
Three smaller changes to the real code reduce that cost.

- **Terms are added in pairs.**
  `out[ i ] = ( out[ i ] + term1 ) + term2` gives the same bits as two passes, but loads and stores the sum once.
- **The rows start at a multiple of 64 bytes**, the size of a line of the cache and of the longest vectors.
  Otherwise each AVX-512 vector is split between two lines.
  This made polynomials up to 35 per cent faster on an EPYC 9555, and costs nothing.
- **A term is added in a single pass**, whatever its number of factors up to three, with no intermediate array.

The effect of each step can be seen by timing the library after each pull request.
These are nanoseconds for each of 65536 points, on the M1 Ultra.

| Mapping | 9.6.0 | Points innermost, in blocks | Bad values looked for once in each block | Fewer loads and stores, and aligned rows |
| --- | ---: | ---: | ---: | ---: |
| PolyMap, degree 1, forward | 18.6 | 3.3 | 2.4 | 1.0 |
| PolyMap, degree 2, forward | 35 | 6.9 | 5.7 | 2.1 |
| PolyMap, degree 5, forward | 127 | 24 | 24 | 7.5 |
| PolyMap, degree 2, inverse | 234 | 56 | 49 | 21 |
| ChebyMap, degree 3, forward | 41 | 41 | 7.5 | 3.8 |

The ChebyMap was not changed to work in blocks until the second step.
The last step for the inverse includes the changes described under [batches](#iterate-over-batches).

### Keep the exceptions out of the loop

Real data contain bad values, positions outside the valid area, and points at the poles.
Testing for them inside the loop costs time for every point, and usually stops the compiler from using vectors at all.
Each block is instead done in three steps:

1. Copy the inputs, with a harmless value such as 1.0 in place of any that needs special treatment, and count those.
   This is a loop of comparisons and selections (`ok ? value : 1.0`), so it uses vectors too.
2. Do the arithmetic for every point of the block, without looking for exceptions.
3. If the count is not zero, do those points again, one at a time, with the careful code.

This is also safer than letting the bad values through and correcting the results afterwards.
The value that AST uses as a flag is the most negative number that a `double` can hold, so arithmetic on it overflows, which stops a program that traps floating-point errors.
If all of the points in a block are bad, which is common at the edge of an image, the second step is left out.

### Replace calls to mathematical functions

A SphMap converts between Cartesian and spherical coordinates, and nearly every celestial transformation contains one or two.
All of its time went in `atan2`, `sin` and `cos`.
These come from the system's mathematical library, take one number at a time, and contain branches, because they choose a different formula for each range of their argument.
A call to such a function stops the compiler from using vectors.

There are vector versions of these functions, but none that is available on every system, and most give results that are less accurate and differ from one system to another.
AST now has its own, in `src/vmath.c`.
They use the published algorithms and constants of fdlibm, the library on which many system libraries are based, rewritten so that they have no branches:

- **Every branch becomes a selection.**
  The code finds the values for every range, and picks one with `?:`, which is a single instruction on a vector.
  This looks wasteful, but it lets four or eight points be done for little more than the cost of one.
- **Constants are selected, not looked up.**
  An index into a table that differs from point to point also prevents the use of vectors.
- **The nearest whole number is found by adding and subtracting 1.5 x 2^52**, which rounds without calling a function.
- **The square root and the arithmetic are left to the compiler**, which turns them into vector instructions by itself.
- **The functions cover only the usual arguments.**
  A companion test, also without branches, says if an argument is covered, and the others go to the system's library as described above.

Accuracy needed as much care as speed.
fdlibm itself can be wrong by up to 2 units in the last place, because the error made in rounding `y/x` carries through to the angle.
The new functions find that error exactly and correct for it, so that only the last addition rounds.
Each result is within 1 unit in the last place of the exact value.

### Use fused multiply-adds deliberately

Most processors can find `a*b + c` in a single instruction that rounds once instead of twice, which is faster and usually more accurate.
A compiler may use it wherever it sees that expression, and different compilers do so in different places.
That is why the same source can give results that differ in the last bit between computers.

The files of AST that contain these loops are compiled with this turned off, so the source says exactly where a fused operation is used.
For each class it was timed with and without, and kept only if it gave at least 5 per cent.

| Class | Gain | Decision |
| --- | --- | --- |
| SphMap | 6 to 31 per cent | Used |
| SplineMap | 13 per cent on an M4 Max, 10 on an EPYC 9555, 3 to 4 with AVX2 | Used |
| PolyMap and ChebyMap | At most 4.6 per cent | Not used, so the forward transformations give the same bits on all processors |

### Let the compiler write the vector code, and check that it does

The options for these files are few, and each has a reason.

| Option | Reason |
| --- | --- |
| `-ffp-contract=off` | Fused operations are used only where the source says so |
| `-fno-math-errno` | `sqrt` does not have to set `errno`, so it can be an instruction |
| `-fno-trapping-math` | Both sides of a selection may be evaluated |
| `-ftree-vectorize -fvect-cost-model=dynamic` | GCC otherwise uses few vectors at `-O2` |
| `-fno-thread-jumps` | Stops GCC from turning selections back into branches |
| `-mprefer-vector-width=512` | Uses the full length of AVX-512, where compilers often choose half of it |
| `-fno-fast-math` | Protects the arithmetic from a user's own flags |

None of them allows the compiler to change a result.

It is easy to write a loop that looks suitable and is not, for a reason as small as one `if` or one call to `floor`.
The compiler will say so if asked (`-Rpass-missed=loop-vectorize` with Clang, `-fopt-info-vec-missed` with GCC), and the machine code shows what was really done.
Both compilers were checked, for ARM and x86-64.

### Choose the instructions when the program runs

A program built for any x86-64 processor can use only SSE2, whose vectors hold two numbers.
Processors with AVX2 (since about 2013) have vectors of four, and those with AVX-512 have vectors of eight.
Users seldom build AST for their own processor, and packages never are.

Each loop is therefore compiled three times from the same source, and the library asks the processor which to use:

```c
static inline __attribute__((always_inline))
void kernel( int n, const double *x, double *out ) { /* the loop */ }

static void base( int n, const double *x, double *out ) {
   kernel( n, x, out );
}

static __attribute__((target("avx2,fma")))
void avx2( int n, const double *x, double *out ) {
   kernel( n, x, out );
}

void transform( int n, const double *x, double *out ) {
   if( __builtin_cpu_supports( "avx2" ) && __builtin_cpu_supports( "fma" ) ) {
      avx2( n, x, out );
   } else {
      base( n, x, out );
   }
}
```

`always_inline` matters, because it is what makes the compiler produce the loop again for each target.
The choice is made once for a block or a call, not for each point.
Every 64-bit ARM processor has vectors of two numbers, and Apple's make up for the short length by starting four operations in each cycle, so there is only one version for ARM.
The longer vectors of some ARM servers are not used.

### Do not calculate anything twice

Better loops cannot help with work that did not need to be done.
The SplineMap was the clearest example.
At each position, a cubic spline in two dimensions is a sum over 4 x 4 coefficients.
AST 9.6.0 found it with five separate evaluations of a spline in one dimension, for each of the two outputs, and each evaluation searched for the position in the list of knots, from the start.
The inverse also needs four derivatives, and did as much again for each.

But the knots are the same for all of these, and only the coefficients differ.
So the new code, for each axis and point:

1. finds the knot interval once, and tries that of the point before first, because neighbouring points are usually in the same one;
2. finds the four basis functions that are not zero in that interval, and their derivatives, which come almost free from the same recurrence;
3. uses them for both outputs and all four derivatives, as plain sums of products.

This made far more difference than the vectors did.
On an EPYC 9555 the forward transformation is 25 times faster than before, but only 1.3 of that comes from using AVX-512 instead of SSE2.

The iterative inverses had the same fault.
Each step of Newton's method needs the polynomial and its derivatives at the same point, and AST 9.6.0 formed the same powers for each.
They are now the outputs of one Mapping, which forms the powers once.

### Iterate over batches

An iterative inverse goes over all of its points several times.
For a large array, each pass had to fetch everything from main memory again.
Points are now taken in batches of 12000, whose arrays stay in the cache, and a batch stops when its own points have converged.

- The batches share one set of work arrays.
  When each batch allocated its own, the system took the memory back and supplied it again each time, and the inverse of a ChebyMap took up to twice as long on Linux.
- The size is not a power of two.
  Arrays with such a length can start at addresses that compete for the same places in the cache.
- The equations for one and two axes are solved in the loop itself, not by a call to a general function that takes a matrix.
- In a SplineMap, a point that has converged takes no further part.

### Use a better algorithm

Some of the gains did not come from loops at all.

- **Making a Moc from a Region** (`astAddRegion`) follows the boundary, and divides only the cells that the boundary passes through.
  The time grows with the length of the boundary and not with the area inside.
- **`astMask`** works through the pixels in chunks and writes directly into the array, so it does not need a copy of the whole image.
- **Mapping one image to another**, when both have the same projection, does not need the projection at all.
  AST always tried to cancel a projection with its inverse, but did not see that two were equivalent if only one of the headers gave the default value of a parameter, such as the `LONPOLE` that Astropy writes in every header.
- **`astLock`** spent half of its time comparing the names of classes as strings.
  It now compares addresses, and leaves early if there is nothing to do.

### What did not help

These were tried, or considered, and not used.

- `-ffast-math`, and the vector functions that come with some versions of GCC.
  They change results, are not available everywhere, and gave almost nothing with the compilers that build many scientific packages.
- Horner's rule, which needs fewer multiplications.
  It does not suit a polynomial in two variables from which many terms are missing, and it would change the results.
- Blocks chosen to fit the second level of cache, which were slower.
- Fused multiply-adds in polynomials, as described above.
- Several threads.
  AST leaves this to the program that calls it, which knows what else is running.

### A summary for your own code

1. Measure first, with a profiler and a real case, to see which part takes the time.
2. Remove repeated work, such as searches, powers and calls that give the same answer each time.
3. Make the innermost loop run over independent points, and keep the order of operations at each point, so that no result changes.
4. Work on blocks of a few hundred points, with one row of a block for each intermediate value.
5. Move bad values, edges and other exceptions out of that loop.
6. Replace a branch by a selection, and do not call functions from the loop unless they can be inlined.
7. Compile the loop for several kinds of processor, and choose between them when the program runs.
8. Test that a large call gives the same bits as many small ones.
   This finds nearly every mistake that these changes can introduce.

## Accuracy

A faster answer is of no use if it is a worse one, so each change had to show one of two things: that it gave the same bits as before, or that its results were as close to the exact ones.

### Results that have not changed

Changing the order in which points are processed does not change the arithmetic for any one point.

| Mapping | Results identical to those of 9.6.0 |
| --- | --- |
| MatrixMap | All |
| PolyMap, forward | All |
| ChebyMap, forward | All on x86-64 processors. On ARM, 99.9 per cent, because the compiler had used fused operations in 9.6.0 |
| PolyMap, iterative inverse | 99.8 per cent |
| SphMap | 94 to 96 per cent |
| SplineMap | 25 to 30 per cent |

A different last bit does not mean a worse answer, since the old result was rounded too.
To see which is better, both must be compared with the exact value.

### Compared with exact values

`perf/compare_versions.py accuracy` calculates each transformation to 60 digits from its definition, with an independent program that uses none of AST's code, and finds the error of each version.
For an inverse, the exact answer is found by Newton's method to more than 40 digits.
There are 16384 positions for each forward transformation and 4096 for each inverse.

| Mapping | Largest value | Largest error, 9.6.0 | 9.7.0 | RMS error, 9.6.0 | 9.7.0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| PolyMap, degree 1, forward | 2.79e+03 | 3.4E-13 | 3.4E-13 | 7.3E-14 | 7.3E-14 |
| PolyMap, degree 2, forward | 227 | 5.9E-14 | 5.9E-14 | 1.2E-14 | 1.2E-14 |
| PolyMap, degree 2, inverse | 2.05e+03 | 6.0E-13 | 6.0E-13 | 1.3E-13 | 1.3E-13 |
| PolyMap, degree 5, forward | 227 | 1.5E-13 | 1.5E-13 | 2.7E-14 | 2.7E-14 |
| ChebyMap, degree 3, forward | 2.79e+03 | 1.1E-12 | 1.1E-12 | 1.3E-13 | 1.3E-13 |
| ChebyMap, degree 3, inverse | 2.05e+03 | - | 1.1E-12 | - | 1.5E-13 |
| SplineMap, forward, pixel order | 2.05e+03 | 1.9E-12 | 1.2E-12 | 3.3E-13 | 2.5E-13 |
| SplineMap, inverse, pixel order | 2.05e+03 | 1.4E-12 | 1.4E-12 | 3.3E-13 | 3.2E-13 |
| SplineMap, forward, random order | 2.05e+03 | 1.1E-12 | 1.1E-12 | 1.5E-13 | 1.9E-13 |
| SplineMap, inverse, random order | 2.05e+03 | 1.2E-11 | 1.2E-11 | 2.6E-13 | 2.8E-13 |
| MatrixMap, 2 x 2 | 2.79e+03 | 3.4E-13 | 3.4E-13 | 6.5E-14 | 6.5E-14 |
| MatrixMap, 3 x 3 | 2.72e+03 | 5.5E-13 | 5.5E-13 | 7.1E-14 | 7.1E-14 |
| SphMap, to longitude and latitude | 3.14 | 2.2E-16 | 2.4E-16 | 7.0E-17 | 7.0E-17 |
| SphMap, to a unit vector | 1 | 1.4E-16 | 1.6E-16 | 3.3E-17 | 3.3E-17 |

The largest value is given to put the errors in proportion.
The numbers that a `double` can hold are 2.3E-13 apart just below 2048 and 4.5E-13 apart just above it, so an error of 1E-12 pixels is a few units in the last place.
An error of 2.4E-16 radians in a longitude or latitude is 5E-11 arcseconds.

- For polynomials, Chebyshev polynomials, matrices and their inverses, the errors of the two versions are the same.
- For the SphMap the typical errors are the same.
  The largest has grown by 2E-17 radians, which is 4E-12 arcseconds.
- The SplineMap is a little better for one set of points and a little worse for the other.
  In both versions the typical error is smaller than the distance between one `double` and the next at the edge of the image.
- The largest errors come from adding large terms that nearly cancel, which no order of loops can avoid.

The three functions that the SphMap uses were also tested by themselves, against values found with twice the precision of a `double`.
None is wrong by more than 1 unit in the last place.

### Whole FrameSets

The two versions were given identical FrameSets, made by 9.6.0 from 177 headers and dumps, and 4096 positions in each.

- From pixels to world coordinates, 94 per cent of 1.5 million values have the same bits.
  In the 94 that are two-dimensional images of the sky, the largest change of position is 1.5E-10 arcseconds.
- From world coordinates to pixels, 89 per cent of 1.4 million values have the same bits.
  The largest change is 2E-9 pixels, for an image whose distortion is a ChebyMap that has to be inverted by iteration, and it is within the tolerance requested.
  For all of the others it is below 5E-10 pixels.
- The same positions are bad in both versions.
- One header is left out of these figures.
  It uses the CSC projection, which has been [corrected](wcslib-validation-9.7.0.md#the-csc-projection) since 9.6.0, so its positions were expected to move.
  They moved by up to 4.3 arcseconds, or 2 per cent of a pixel.

Changes of this size cannot be seen in any real image.
A pixel of LSSTCam is 0.2 arcseconds across, which is more than a thousand million times larger.

### Consistency between computers

The outputs of all 16 transformations timed by `bench_transform` were compared on three platforms: Apple Clang 21 on macOS, and GCC 15 and Clang 21 on Linux, all for ARM processors.

- **All have the same bits on all three**, for every one of 421888 values.
- In 9.6.0 the SphMap gave different results on macOS and on Linux, because it used the system's own `sin`, `cos` and `atan2`.

The same comparison was made with a build for x86-64, run on the same computer by Apple's Rosetta translator.

| Mapping | Values with the same bits on x86-64 as on ARM |
| --- | ---: |
| PolyMap and ChebyMap, forward | All |
| SphMap and SplineMap, both directions, with AVX2 | All |
| SphMap, on a processor without fused multiply-adds | 99 per cent |
| SplineMap, on a processor without fused multiply-adds | 33 to 69 per cent |
| MatrixMap, 2 x 2 and 3 x 3 | 87 to 89 per cent |
| PolyMap, iterative inverse | 99 per cent |
| ChebyMap, iterative inverse | 79 per cent |

None of the values that differ does so by more than 1.4E-12 pixels.
Nearly every x86-64 processor since 2013 has AVX2 and fused multiply-adds.
The loops of the MatrixMap are still compiled with the compiler's usual options, so on ARM they use fused operations and on x86-64 they do not, as was the case in 9.6.0.

### Tests that keep it so

The checks above were made once, but the test suite repeats the most important of them for every change to AST, in builds with several compilers, operating systems and processors.

| Test | What it checks |
| --- | --- |
| `testvmath` | Each trigonometric function is within 1 unit in the last place of values found with twice the precision, and has the same bits as a separate implementation in Rust |
| `testvpoly`, `testvspline` | The loops for a block give the same results as a plain evaluation of the definition, in every version that the processor can run |
| `testsphmapblock`, `testpolymapblock`, `testchebymapblock`, `testmatrixmapblock`, `testsplinemapblock` | One large call gives the same bits as many small ones, with bad values, poles, infinities and edges in every position of a block, and raises no floating-point error |
| The oracle tests | Coordinates for every example header, and for hundreds of combinations of Mappings, agree with stored values |
| `wcsdiff` | Coordinates for every example header agree with WCSLIB |

The second group deserves a mention.
A mistake in this kind of code nearly always makes the result for a point depend on where it falls in a block, or on what its neighbours are.
Comparing a large call with small ones finds that at once, and needs no knowledge of the right answer.

## Limits of this report

- The times are for particular computers, and other programs were running on the M1 Ultra.
  The ratios are more reliable than the times.
- The total gain since 9.6.0 has been measured on ARM processors, and on three x86-64 processors made by AMD, one with AVX-512 and two with only AVX2.
  It has not been measured on a processor made by Intel.
- On the EPYC 9555 the time for a MatrixMap with a diagonal matrix is not repeatable.
  AST 9.6.0 nearly always took 0.92 nanoseconds for each point.
  The new version took between 0.64 and 0.92 in most runs, but between 2.4 and 3.7 in 4 runs out of 15, and in one of those the time changed part of the way through.
  The code for a diagonal matrix has not changed.
  It is a short loop with a branch for each value, which GCC does not turn into vector instructions, so the likely cause is how the processor predicts those branches, but this has not been proved.
  This was not seen on the EPYC 7713 or 7702P, where both versions took about 1.3 nanoseconds and did not differ by more than 11 per cent in any round.
  The effect is small compared with the time for a projection, which is typically 30 nanoseconds or more.
- The accuracy figures are for examples of each class with realistic coefficients.
  A polynomial whose terms cancel more strongly has larger errors, in both versions alike.

## Repeating it

```shell
python3 perf/compare_versions.py --old v9.6.0 --new HEAD --work ../ast-compare build time values accuracy report
```

This needs git, CMake, a C compiler, Python 3.6 or later and the Python package `mpmath`, and takes about 15 minutes.
It works on Linux and macOS, and changes nothing outside its working directory.
[`perf/README.md`](../../perf/README.md) describes the options and the benchmark programs.

The design of each change, with the alternatives that were considered and the timings that decided between them, is in `docs/superpowers/specs`: `2026-12-02-polymap-speed-up-design.md`, `2026-12-09-chebymap-speed-up-design.md`, `2026-12-25-sphmap-vectorisation-design.md`, `2026-12-25-polymap-vectorisation-design.md` and `2026-12-27-splinemap-vectorisation-design.md`.
