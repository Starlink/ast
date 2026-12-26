# SphMap: portable vectorised trigonometry

Date: 2026-12-25
Branch: `u/timj/sphmap-vectorization`

## Intent

Nearly all the time in a SphMap goes on `atan2`, `sin` and `cos`, called one value at a time from the platform's libm.
Starlink/ast pull request 51 (E. Madison Bray) vectorises them with GCC's `libmvec`, `-ffast-math` and an opt-in build option.
As recorded in that pull request, this gives almost nothing with the conda-forge compilers that build the LSST stack, or on Rocky Linux 9, and `libmvec` does not exist on macOS.

The Rust port (`starlink-astrs`) gets its speed-up from branchless kernels, in ordinary code that the compiler vectorises.
This change ports those kernels to C and uses them in SphMap.
Every user gets the speed-up on every platform, and the kernels give the same bits on every processor with a fused multiply-add.

## Goals

- SphMap is faster in both directions on Linux and macOS, on arm64 and on x86-64 with AVX2 and FMA, with GCC and Clang, in a default optimised build from CMake or Autotools.
  On x86-64 without AVX2 (mostly processors from before 2013) the forward direction may be about 20 per cent slower than before.
- Values computed by the kernels are bit-for-bit the same on every platform whose processor has a fused multiply-add, and for every number of points in the call.
  x86-64 processors without one (from before about 2013) give a second set of values, which differ from the first by at most 3 ULP.
- Each arctangent, sine and cosine is within 1 ULP of the exact value, rounded.
- The treatment of bad values, the poles, the zero vector, signed zeros, infinities and NaN is unchanged.
- A bad value never enters the arithmetic, so a program that traps floating-point exceptions sees no new ones from it.
- Any other hotspot that profiling finds in `sphmap.c` is examined.

## Non-goals

- Other users of `palDcc2s` and `palDcs2c` (SkyFrame, SlaMap, SpecMap, XmlChan), and the WCSLIB projections.
  The kernels go in a file of their own so that these can use them later.
- Changes to the vendored PAL and ERFA code, which may be replaced by external libraries.
- Changes to PolyMap, MatrixMap or ChebyMap.
- Closing, editing or commenting on pull request 51.

## Anti-goals

- A build option, attribute or environment variable that selects the old arithmetic.
- Dependence on `libmvec`, OpenMP, `-ffast-math`, `target_clones` or CPU-specific intrinsics.
- A fallback that hides a plotting failure caused by the new values.

## Approaches

1. **Baseline build only.**
   One plain C loop, two lanes on x86-64 and arm64.
   Simplest, but on x86-64 the Rust port's forward direction ran at 0.79 of C's speed this way.
2. **Baseline plus an AVX2/FMA build of the same loop chosen at run time** (chosen, in two stages).
   Works with GCC and Clang on any x86-64 system and is compiled out elsewhere.
   It costs about 30 lines and a second path to test, and is what makes the forward direction faster on x86-64.
3. `libmvec`, as in pull request 51.
   Rejected: not portable.
4. `target_clones`, or intrinsics.
   Rejected: the first needs loader support that macOS lacks, and the second needs a version for each architecture.

Decided by the owner:

- always on, with no switch;
- approach 2, in stages, with the CPU's features detected at run time;
- a processor without AVX2 may be a little slower;
- the fault in `Crv` described under Plotting may be fixed on this branch;
- the owner runs the x86-64 benchmarks.

## Design

### The kernels: `src/vmath.c` and `src/vmath.h`

A port of `crates/starlink-ast/src/vmath/atan2.rs` and `sincos.rs` from `starlink-astrs`, keeping every operation and its order, the comments that explain the numerical argument, and the fdlibm notice.
The file includes no other AST header and does not use the inherited status, so that a test program can compile it directly.
The header is internal: nothing is added to `ast.h`.

It provides, with names left to the builder:

- `atan2` and its "covers" predicate;
- `sin_cos` and its "covers" predicate;
- a block function giving longitude and latitude from x, y and z;
- a block function giving x, y and z from longitude and latitude;
- a single-value form of each trigonometric function that uses the kernel where it is valid and libm elsewhere.

The block functions also classify the points, so that the classification gets the same compiler options and AVX2 build as the arithmetic.
The bad value and, for the forward direction, the longitude to use at the poles are passed as arguments.

Four things differ from the Rust source:

- **Quadrant selection.**
  Rust uses `floor`, a library call on x86-64 without SSE4.1, which stops the loop vectorising.
  Use the add-and-subtract rounding already used for `fnum`: `q = fnum - 4*nearest(fnum/4)`, which lies in [-2, 2], with -1 standing for 3 and -2 for 2.
  The results are bit-identical.
- **Predicates that cannot overflow.**
  Rust's `atan2_covers` multiplies by 2^996 and 2^1022, which overflows for ordinary values and would raise an exception.
  Split each scale factor between the two sides of the comparison.
  A vector with a component of magnitude 2^511 or more is rejected before anything is squared.
  Below that limit the C predicate accepts the pairs that Rust's does, except that |y/x| must be below 2^511 rather than 2^996, so that its square does not overflow.
- **Fused multiply-add.**
  `fma` is used throughout the kernels, by explicit calls, where the processor has it in hardware (arm64, or x86-64 with FMA).
  Elsewhere each operation is rounded separately, and the quotient's residual comes from Dekker's product, which gives the same bits as `fma`.
- **Unsuitable arithmetic.**
  The kernels need `FLT_EVAL_METHOD == 0` and arithmetic that the compiler does not rearrange.
  On a target without the first (32-bit x86 using x87), or where `__FAST_MATH__` is defined, the single-value forms call libm for everything and the block functions use only those.

### `sphmap.c`

`Transform` keeps its validation and `Invert` handling, and passes the points to the block functions 256 at a time.
Each block function works as follows:

1. Copy the inputs to local arrays.
   A point that needs special treatment has its copy replaced by a harmless value (1.0 on every axis) and is counted.
   Special means bad, at a pole by the existing `mxerr` test, or outside a kernel's domain, which includes any zero coordinate.
   Bad values are replaced before the other tests, since `1000.0*z` overflows for one.
2. Run the kernels from the local input arrays to local output arrays.
3. If the count is not zero, recompute the special points from the original inputs.
4. Copy the results to the output arrays.

Local arrays keep a transformation in place working, and let the compiler see that nothing overlaps.
The classification is written as selects and a sum, so that it vectorises too.
There is no separate path for small numbers of points, since a point's value must not depend on how many accompany it.

**Special points are recomputed value by value.**
The Rust SphMap gives the whole point to scalar ERFA code, so a point on the equator takes its longitude from the platform's libm.
That would leave exact zeros, which are common in gridded data, differing between platforms.
Here each arctangent, sine and cosine uses the kernel if its own arguments are covered, and libm only if they are not.
A zero argument then gives an exact or correctly rounded constant from libm.
The remaining platform dependence is limited to angles above 10^6 radians and components of extreme magnitude.
The conventions of `eraC2s` are kept: longitude is zero if x*x + y*y is zero, and latitude is zero if z is zero.
As a result `sphmap.c` no longer calls PAL.

This makes C differ from the Rust port in the last bit for such points until the port does the same, which is a follow-up for that repository.

### The AVX2/FMA build (stage 2)

The bodies of the two block functions become always-inline functions, each called from a baseline wrapper and from one marked `__attribute__((target("avx2,fma")))`.
The choice is made on each call with `__builtin_cpu_supports`.
Configuration tests that a program using both links and runs its check; if not, only the baseline is built.
It is also left out if the compiler target already has AVX2 and FMA.

NumPy uses the same technique: one binary holds several builds of a loop and picks one at run time, so a single conda-forge package serves every processor.
The wrappers are written so that another build can be added in a few lines.

### The AVX-512 build

A third pair of wrappers is compiled for AVX-512 (F, DQ and VL) with vectors of 512 bits, and is used in preference to the AVX2 pair where the processor has it.
It does the same fused arithmetic and so gives the same bits.
On an AMD EPYC 9555 (Turin) with GCC 11.5 it ran 1.8 (forward) and 1.9 (inverse) times as fast as the AVX2 build at 65536 points, and as fast for a single point.
`vmath.c` is compiled with `-mprefer-vector-width=512`, as compilers otherwise prefer 256 bits for processors that slow down when they use 512.
The build is left out if the compiler target already has AVX-512.
It has not been timed on such a processor.

### Fused arithmetic throughout (adopted after a trial)

The owner is willing to accept differences of a few ULP between processors with and without FMA, here and in the Rust port, if that gives a worthwhile further speed-up.
After stage 2, time kernels that use explicit fused multiply-adds in the polynomials and reductions too.
Explicit calls are used rather than the compiler's own contraction, so that every processor with FMA, on arm64 or x86-64, still gives the same bits with any compiler.
The gain over stage 2 was 10 per cent forward and 31 per cent inverse on an M-series Mac, and 6 and 23 per cent on an EPYC 7702P, so the owner adopted it on 2026-12-25.
About one per cent of SphMap values or fewer differ from those without it, by at most 1 ULP for longitude, latitude and z and 3 ULP for x and y.
The Rust port needs the same change to keep giving the same bits: `docs/superpowers/plans/2026-12-25-rust-fused-kernels.patch` changes its kernels, whose callers must then pass the `FMA` parameter to `sin_cos`.

### Compiler options

Applied only to `vmath.c`, each tested at configure time, in both build systems:

- `-ffp-contract=off`, for accuracy as well as consistency, since an unplanned fused operation breaks the error-free transformations;
- `-fno-fast-math`, so that a packager's flags do not break them either;
- `-fno-math-errno` and `-fno-trapping-math`, so that `sqrt` and the selects vectorise;
- `-ftree-vectorize` and `-fvect-cost-model=dynamic` for GCC, whose `-O2` otherwise does little or no vectorisation.

If contraction cannot be turned off by option, use `#pragma STDC FP_CONTRACT OFF`.
CMake can set these as source file properties.
Automake has no options for one source file, so `vmath.c` becomes a convenience library linked into `libast`.
The user's `CFLAGS` follow these options on the Automake command line; `-O2` there must not undo the vectorisation, which is to be checked.
A user's `-ffast-math` there would win, and is handled by the `__FAST_MATH__` test above.
A user's `-ffp-contract=fast` cannot be detected; `testvmath` fails in such a build, and the comment beside the options says so.

## Testing

- **`testvmath`** compiles `vmath.c` into the test.
  It checks each function against a double-double reference to 1 ULP, ported from the Rust `test_inputs.rs`, over random inputs, the interval boundaries and multiples of pi/4; the limits of each predicate; and, in stage 2, that the AVX2 build agrees bit for bit with fused arithmetic in the baseline build.
- **A fixture of kernel results from the Rust port**, a few thousand inputs and outputs in hexadecimal, compared bit for bit.
  This proves the port is faithful and, run in CI, that the platforms agree.
- **`testsphmapblock`** uses the public interface.
  It checks that each point gives the same bits alone and in any block, including at block edges; bad values, poles, the zero vector, signed zeros, infinities, NaN and angles above 10^6; transformation in place; and that bad values raise no overflow or invalid exception.
  Results for bad values, poles, the zero vector, signs, infinities and NaN must match the code before this change exactly.
  Other special points, such as those on the equator or with angles above 10^6, are compared with libm to a few ULP.
- **The existing suite**, in both build systems, with the developer profile, sanitizers and `-march=x86-64-v3`.
  The transform oracle's tolerance is 1e-7, so its fixtures should not need regenerating.
  A fixture that does change is examined, and regenerated only if the change is last-bit rounding.
- **Vectorisation is checked, not assumed**, from compiler reports or disassembly, for GCC and Clang on both architectures, at `-O2` and `-O3`.

### Plotting

This is the main risk.
The Rust port's `PLAN.md` records six oblique Galactic grids (`cyp`, `mer`, `cop`, `cod`, `coo`, `hpx`) that fail on macOS with too many breaks, because the sign of a rounding residual decides on which edge of the map a point falls.
The residual there came from the rotation matrix rather than SphMap, but C passes those cases only by luck.
The fault is in `Crv` and is described in `docs/issues/2026-12-24-grid-line-along-map-edge.md`: seven grids (those six and `pco`) already fail with GCC on arm64 in builds that do not fuse a multiplication and an addition.

Every plotting test must pass in every CI build before merging, and the GCC arm64 failures must get no worse.
If a CI grid fails, fix `Crv` on this branch by the first method in that note: when a line has too many breaks, draw it again with its constant coordinate moved by a very small amount.
The second method, which keeps the partial line and reports no error, is not to be used.
A fix is a commit of its own with a news fragment, uses the seven GCC arm64 grids as its failing tests, and updates the note.

## Performance

`perf/bench_transform` compares `sphmap_fwd` and `sphmap_inv` with a build of master, as `perf/README.md` describes.
The figures go in the pull request description, not the repository.

- **Expected:** the Rust port measured about 3x forward and 1.5x inverse on an M1 Ultra, and 2.4x and 3.5x with AVX2 on an AMD EPYC 7713P (`starlink-astrs/docs/perf/README.md`).
  Without AVX2 its forward direction ran at 0.79 of C's speed on that host.
- **Small calls:** at 1 to 8 points neither direction should be more than 20 per cent slower than master.
  If one is, report it to the owner rather than adding a separate path.
- **Special points:** also time inputs that are half bad, all bad, and all on the equator.
- **Remaining hotspots:** profile both directions after stage 1 and report what is left in `sphmap.c`.

### Stages

1. Kernels, block loop, tests and baseline build.
   Benchmark on this Mac; the owner benchmarks on x86-64.
   Make one attempt to reduce the cost of the forward direction with SSE2, for example with a cheaper residual that gives the same bits.
2. The AVX2/FMA build, as a separate commit.
   The owner benchmarks it on the same host.
   Both directions must be faster than master there.

Neither stage is merged without the other.

## Other files

- `CMakeLists.txt`, `Makefile.am`, `configure.ac`, and both `ast_tester` build files.
- The history in the prologue of `sphmap.c`.
- `PLAN.md`, for the new tests.
- `docs/issues/2026-12-24-grid-line-along-map-edge.md`, if `Crv` is changed.
- News fragments: `performance` for the speed-up and `behaviour` for the last-bit changes in results.
  Use the pull request number once there is one.

## Left to the builder

Function names, the layout of the double-double test code, the format of the Rust fixture, and the division into commits within each stage.
