# Prototype: solar and planetary coordinate systems

This is a throwaway prototype of option 2 of [the proposal](../../../issues/2026-12-24-solar-coordinate-support.md).
It was written to find out whether the design works and how accurate it is.
It is not meant to be merged: it is terse, it has no error handling to speak of, and it does not write FITS headers or native dumps.
The library now has its own implementation of the design, so the patch is only a record.
The checks compare the library, and not the patch, with other software.
They give the figures for solar images and for maps of Mars in the table headed "Final comparison" in the proposal.

## Contents

- `prototype.patch` is the prototype itself, as changes to commit 68ece4ad.
  It adds `src/bodyframe.c` and `src/bodyframe.h`, adds helioprojective coordinates to `src/skyframe.c`, teaches `src/fitschan.c` to read the headers and corrects the solar pole in `src/slamap.c`.
- `checks/` holds small C drivers, the Python scripts that compare their output with other software, and `run.sh`, which builds and runs them all.

| Check | Compared with |
| --- | --- |
| `solar` | wcslib, for pixel to native coordinates and for the headers that AST writes; sunpy, for conversions |
| `spice` | SPICE, for the orientation and rotation of the Sun |
| `projections` | wcslib and astropy, for maps of Mars in 13 projections |
| `observers` | sunpy, for an image from Solar Orbiter converted to one from the Earth |
| `grid` | nothing: it draws a Carrington grid over an image, to be looked at |

`checks/anchors.py` is separate: it uses only sunpy and SPICE, and writes the reference values in `checks/anchors.txt` that the permanent tests use.

## Running it

Build the library outside the source tree, from the top directory of the repository:

```shell
cmake -S . -B ../ast-checks -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build ../ast-checks --parallel
```

The checks need Python with `sunpy`, `astropy`, `numpy` and `spiceypy`; versions 8.0.2 of sunpy, 8.0.3 of astropy (which holds wcslib 8.6) and 8.4.0 of spiceypy were used.
They also need two things that are not copied here:

- The headers, which come from the test data of [sunpy](https://github.com/sunpy/sunpy) (commit f652a3a) and [dkist](https://github.com/DKISTDC/dkist) (commit 6a7426e).
- The SPICE kernels `pck00011.tpc` and `naif0012.tls`, from the [NAIF generic kernels](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/).

```shell
cd docs/superpowers/prototypes/2026-12-24-solar-planetary/checks
python3 headers.py SUNPY_CLONE DKIST_CLONE HEADERS
sh run.sh BUILD HEADERS KERNELS
```

`BUILD` is the absolute path of the build directory, which is `../ast-checks` above.
`run.sh` takes a few seconds and prints every result.
It ends with the names of any checks that failed, and then has an exit status of 1.
The environment variables `PYTHON`, `CC` and `CFLAGS` select the interpreter, the compiler and extra compiler options, such as `-fsanitize=address,undefined` for a library that was built with the sanitizers.

## Reading the output

- `solar` prints the largest difference in arcseconds for each system, with the number of points compared.
  "Disc" is a grid of 81 points over the disc of the Sun, whether or not they are inside the image, and "image" is a grid of 81 points over the image.
  For a Carrington map, "disc" is the part within 36° of its reference longitude and of the equator.
  Points off the disc have no position on the Sun, and `MASKED` would appear if AST and sunpy disagreed about which those are.
  `OVER` marks a value that is over the limit set at the top of `solar.py`.
  The summary at the end gives the largest value of each kind over all the headers.
- `SUT_T24…` (Aditya-L1) gives `DSUN_OBS` and `RSUN_REF` in kilometres where the convention requires metres.
  AST ignores both, with a warning, and takes the observer to be 1 au from the Sun.
  `solar.py` gives sunpy the same observer.
- `gong_synoptic_header` cannot be read with the default settings because of its alternate axis description, so the driver sets `IgnoreBadAlt=1` for it.
- `spice` prints two results for each date, because AST does not allow for the motion of the Sun during the light time and JPL Horizons does.
- `observers` prints 0.51 arcseconds because AST follows a feature as the Sun rotates and sunpy does not, and then the difference when sunpy is made to do the same.
