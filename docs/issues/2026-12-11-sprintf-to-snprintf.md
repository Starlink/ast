# Remaining sprintf calls should write with snprintf

Found on 2026-12-11 while reading the CI annotations on the compiler warnings gate (PR 132).

## Symptom

The `build (macos-latest, Debug, ON, OFF, ON)` job, which builds with Apple clang 21 and the sanitizers on, reports 1631 `'sprintf' is deprecated` lines under `-Wdeprecated-declarations`, two of them for `vsprintf`.
They come from 851 call sites in 58 files, 836 of them in `src/`.
Every other macOS job, the macos-26 gate included, reports none.
GitHub shows only the first ten annotations, which were the seven sites in `src/axis.c` and the first three in `src/channel.c`.

## Cause

Apple's SDK marks `sprintf` itself as deprecated.
When fortification is active the compiler sees the `__builtin___sprintf_chk` wrapper instead of the deprecated declaration, so an unsanitised build is silent.
The sanitizers switch fortification off, which exposes the deprecation at every call.

The warning is about the SDK rather than about any one call, but the calls are worth converting on their own merits.
Three `sprintf` or `vsprintf` overflows were fixed in the library in the autumn of 2026: the formatted values in `src/stcschan.c` (dbd9bc94), the warning text in `astAddWarning` in `src/channel.c`, and the keyword names in `DSSToStore` and `SAOTrans` in `src/fitschan.c`.
Each wrote into a fixed buffer whose size the call did not know.

## Extent

With `src/axis.c` and `src/channel.c` converted on PR 132, `rg -o '(^|[^n])\bsprintf\s*\(' src/*.c | wc -l` counts 858 calls in 58 files.
By destination they divide roughly as follows.

| Destination | Calls |
|---|---|
| Thread-local attribute buffers (`getattrib_buff`, `gettitle_buff` and the like) | about 280 |
| Named local arrays (`buff`, `buf`, `key`, `comment`, `keyname` and the like) | about 480 |
| A pointer, or pointer arithmetic into a larger buffer | about 20 |

The files with most sites are `fitschan.c` (188), `plot.c` (124), `keymap.c` (53), `frame.c` (47) and `skyframe.c` (32).

## Expected behaviour

Every formatted write names the size of its destination, so that an oversized value is truncated rather than written past the end of the buffer.
A new `sprintf` cannot be added to `src/` without failing CI.

## Suggested resolution

Convert the calls in a pull request of their own rather than on the warnings gate: the diff touches 58 files and changes behaviour wherever a value would have overflowed, so it deserves its own review.

- Where the destination is an array, write `snprintf( dest, sizeof( dest ), ... )`.
  Check at every site that the destination is an array and not a pointer, because `sizeof` a pointer compiles and truncates silently.
- Where the destination is a pointer, compute the room left from the allocation, as `ParseAxisFormat` in `src/axis.c` does since PR 132.
- Where the return value advances a pointer (`p += sprintf( p, ... )`), remember that `snprintf` returns the length the whole result would have had, so either bound the advance by the room left or grow the string with `astAppendString`.
- Once the count reaches zero, add a CI step that fails on a new `sprintf(` in `src/`.
  A grep is cheaper and more portable than relying on the SDK deprecation, which only a sanitizer build on macOS reports.
