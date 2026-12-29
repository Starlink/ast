# Memory leaks in the library that the tests reveal

**Status:** open. Three leaks that affected FITS headers and `astSimplify` were fixed on 28 December 2026. The others are listed below.
**Date:** 28 December 2026
**Affects:** `src/mocchan.c`, `src/nullregion.c`, `src/specframe.c`, `src/fitschan.c`, the XML and STC readers.

## Summary

Some functions do not release an Object or string that they have finished with.
`astEnd` does not release them either, because they were never given to the caller.
The amounts are small, but a program that calls one of these functions many times uses more and more memory.

The tests do not show this, because leak detection is switched off for most of them in `ast_tester/CMakeLists.txt`.
The reason given there is that AST caches memory for reuse, but it only does so if a program sets the `MemoryCaching` tuning parameter, and most of the tests do not.

## Fixed

| Function | What was lost |
| --- | --- |
| `MapMerge` in `cmpmap.c` | The Mapping formed by merging two parallel CmpMaps in series, if it was no simpler. This was by far the most common: it happened several times for many of the headers that `astWrite` creates. |
| `WorldAxes` in `fitschan.c` | The simplified Mapping, if it had no defined output positions within the image. |
| `MergeShifts` in `polymap.c` | The coefficients of an inverse polynomial. No release was affected, because the only caller did not use it for such a PolyMap. |

`testcmpmap` and `testfitschan` now compare the value of the `Nobject` attribute before and after.
On Linux, the sanitizer build runs `testcmpmap`, `testsphmap`, `testfitschan`, `testfitssip`, `testfitswrite` and `testfitsaxes` with leak detection.

## Still open

| Function | What is lost | Test |
| --- | --- | --- |
| `Read` in `mocchan.c` | Every line of text that `astGetNextText` returns to `Source1` | `testmocchan` |
| `MergeNullRegion` in `nullregion.c` | The base Frame, `bfrm` | `teststc` |
| `OriginStdOfRest` in `specframe.c` | The copy of the SpecFrame, `sf`, each time `StdOfRest` is changed while `SpecOrigin` is set | `testspecframe` |
| `NonLinSpecWcs` in `fitschan.c` | The Mapping `map1`, if the rate of change of the spectral axis at the reference point is zero or undefined | `testcorruptinput` |
| `AstroCoordsReader` in `xmlchan.c` | Part of an STC description that is not valid | `testcorruptinput` |
| `WriteIsA` in `channel.c` | The text of an Object, if an error occurs while it is written by `astToString` | `testcorruptinput` |

The cause of the first four was found by reading the code.
The last two happen only after an error, and have not been looked at in detail.

`testresimp`, `testfields`, `testmoc` and `testaxis` also leak, but only because the tests themselves do not annul the Objects that they create.
They use the internal interface of the library, and `astEnd` does not release an Object that was created in that way.

## How to find them

On macOS, in the `ast_tester` directory of a build without sanitizers:

```shell
MallocStackLogging=1 leaks --atExit -- ./testmocchan_c
```

This lists the call that allocated each block.
On 28 December 2026 it was run on every C test program except those for threads, and `testspecflux`, for which it gave no result.
It found no leaks in 93 of them.

## Suggested fix

Annul or free the items in the table, then switch leak detection on for all of the C tests on Linux and correct the tests that leak.
