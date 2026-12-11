# Performance benchmarks

This directory holds programs that time the library.
They are built with the tests, so that they keep compiling, but a benchmark is not a test and none of them is run by `ctest` except as a smoke test of the smallest point counts.

## bench_transform

`bench_transform` times `astTranP` over a sweep of point counts from 1 to 4088 x 4088, the Roman WFI science area, for the transforms that dominate a Roman WCS: SphMap both ways, two-dimensional PolyMaps of degree 2, 1 and 5, the iterative inverse of the degree-2 PolyMap, a degree-3 ChebyMap and its iterative inverse, a diagonal and a full 2x2 MatrixMap, and a full 3x3 MatrixMap.
It also times a series CmpMap of the full 2x2 MatrixMap, the degree-5 PolyMap and the full 2x2 MatrixMap, not simplified, because a series CmpMap passes its points to its components in batches of at most 8,192, so in a WCS pipeline no component sees more than that many points in one call.

Each measurement times a calibrated batch of repeated calls: the batch grows until it runs for at least 20 ms, and the amortised per-call time is recorded.
At small point counts a single call is dominated by call overhead and clock resolution, so batching is what makes those rows meaningful.
The inputs stay hot across a batch, so small and medium point counts measure compute-bound throughput and the largest counts, which exceed the last-level cache, measure bandwidth-bound throughput.
The figure reported for each point count is the median over the reps (`-r`, default 5).

```
bench_transform [-o output.csv] [-r nreps] [-N maxpoints]
                [-t name[,name...]] [-v default|scalar|simd]
                [--baseline baseline.csv] [--markdown]
```

- `-o` writes every measurement as a CSV row `transform,n_points,rep,time_s`.
- `-N` stops the sweep at the largest point count not above `maxpoints`; `-t` runs only the named transforms.
  Together they make a focused run take seconds rather than minutes.
- `-v` selects a code path through the `UseSIMD` attribute in a library that has one, and is refused otherwise.
- `--markdown` prints the summary as a Markdown table, ready for a pull request.

## Comparing with a baseline

Speed-ups and regressions are measured against a baseline: the CSV of an earlier run, on the same machine, of a build of the commit being compared against.
Build that commit in a separate worktree so the two builds can be run back to back, with the same compiler and options:

```shell
git worktree add --detach ../ast-base master
cmake -S ../ast-base -B ../ast-base/build -DCMAKE_BUILD_TYPE=Release -DAST_C_STANDARD=11
cmake --build ../ast-base/build --target bench_transform
../ast-base/build/perf/bench_transform -o base.csv

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DAST_C_STANDARD=11
cmake --build build --target bench_transform
build/perf/bench_transform -o new.csv --baseline base.csv --markdown
```

The summary then shows, for every transform and point count the two runs share, the baseline throughput, the new throughput and their ratio.
A ratio above 1 is a speed-up.

Some care is needed for the numbers to mean anything:

- Build both trees the same way.
  Compiler flags inherited from the environment (a conda environment sets `CFLAGS` and `LDFLAGS`, for instance) apply to both builds only if both are configured in the same shell.
- Run on an otherwise idle machine, and run the two benchmarks one after the other rather than at the same time, since the largest point counts are limited by memory bandwidth.
- Expect a few per cent of noise between runs.
  Re-run before believing a small difference, and read a change in a transform the commit did not touch as noise or as a change in code placement.
- Results are specific to one machine and compiler, so a baseline is not committed to the repository.
  Record the numbers that justify a change in its pull request, with the machine, compiler and build options.
