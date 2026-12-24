# Prototype: solar and planetary coordinate systems

This is a throwaway prototype of option 2 of [the proposal](../../../issues/2026-12-24-solar-coordinate-support.md).
It was written to find out whether the design works and how accurate it is.
The checks here reproduce the accuracy table in the proposal, and the figures for Solar Orbiter.
The figures for SDO and the Earth, and the run of the AST test suite, were one-off measurements.
It is not meant to be merged: it is terse, it has no error handling to speak of, and it does not write FITS headers or native dumps.
The patch is kept here, not applied to `src/`, so that this branch still builds the unmodified library.

## Contents

- `prototype.patch` is the prototype itself, as changes to commit 68ece4ad.
  It adds `src/bodyframe.c` and `src/bodyframe.h`, adds helioprojective coordinates to `src/skyframe.c`, teaches `src/fitschan.c` to read the headers and corrects the solar pole in `src/slamap.c`.
- `checks/` holds small C drivers, the Python scripts that compare their output with other software, and `run.sh`, which builds and runs them all.

| Check | Compared with |
| --- | --- |
| `solar` | wcslib for pixel to native coordinates, sunpy for everything else |
| `spice` | SPICE, for the orientation and shape of the Sun, Mars, Jupiter and Saturn |
| `projections` | wcslib and astropy, for maps of Mars in 13 projections |
| `observers` | sunpy, for an image from Solar Orbiter converted to one from the Earth |
| `grid` | nothing: it draws a Carrington grid over an image, to be looked at |

`checks/anchors.py` is separate: it uses only sunpy and SPICE, and writes the reference values in `checks/anchors.txt` that the permanent tests are to use.

## Running it

Apply the patch to a scratch copy of the repository and build it:

```shell
git worktree add --detach ../ast-prototype 68ece4ad
patch=$PWD/docs/superpowers/prototypes/2026-12-24-solar-planetary/prototype.patch
git -C ../ast-prototype apply "$patch"
cmake -S ../ast-prototype -B ../ast-prototype/build -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build ../ast-prototype/build --parallel
```

The checks need Python with `sunpy`, `astropy`, `numpy` and `spiceypy`; versions 8.0.2 of sunpy and 8.0.3 of astropy were used.
They also need two things that are not copied here:

- The headers, which come from the test data of [sunpy](https://github.com/sunpy/sunpy) (commit f652a3a) and [dkist](https://github.com/DKISTDC/dkist) (commit 6a7426e).
- The SPICE kernels `pck00011.tpc` and `naif0012.tls`, from the [NAIF generic kernels](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/).

```shell
cd docs/superpowers/prototypes/2026-12-24-solar-planetary/checks
python3 headers.py SUNPY_CLONE DKIST_CLONE HEADERS
sh run.sh BUILD HEADERS KERNELS
```

`run.sh` takes a few seconds and prints every result.

## Reading the output

- `solar` prints the largest difference in arcseconds for each system, with the number of points compared.
  Points off the disc have no position on the Sun, and `MASK` would appear if the prototype and sunpy disagreed about which those are.
- `SUT_T24…` (Aditya-L1) gives `DSUN_OBS` in kilometres where the convention requires metres, so the prototype and sunpy both place it 1000 times too close to the Sun.
- `gong_synoptic_header` fails because of its alternate axis description, and can be read by setting `IgnoreBadAlt=1`.
- The environment variable `SPIKE_OLDPOLE` restores the solar pole that AST uses today, to show what correcting it does.
