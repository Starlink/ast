# ASDF polynomial with one coefficient per row is read as a polynomial of one input

**Status:** open
**Date:** 7 December 2026
**Affects:** `src/yamlchan.c` (`ReadPoly`, `ReadNDArray` and the YAML-to-KeyMap reader)

## Summary

An ASDF `polynomial-1.2.0` or `ortho_polynomial-1.0.0` transform of two inputs stores its coefficients as a two-dimensional array, one row per power of the first input and one column per power of the second.
An output that does not depend on the second input has a single column, `[[a], [b], [c]]`, which the ASDF schema allows.
AST's YAML reader cannot represent a sequence of one element: a KeyMap holds a vector of one element and a scalar identically, so each one-element row arrives as a scalar and the array as a flat list of three numbers.
`ReadPoly` reads a flat list as a polynomial of one input, which is the right reading of a genuinely one-dimensional array and the wrong one here.

AST has written such a polynomial with a second column of zeros since pull request 81, so its own files read back correctly.
`asdf-astropy` writes a square array for every `Polynomial2D`, so it does not produce the shape either.
The shape is legal, and another writer may use it.

## Reproduction

Write any two-input, two-output PolyMap whose outputs use only the first input through a YamlChan, then replace each padded row `[v, 0.0]` of the coefficient ndarrays with `[v]`:

```yaml
        - !transform/polynomial-1.2.0
          coefficients: !core/ndarray-1.0.0
            data:
            - [0.0]
            - [1.0]
            - [2.0]
```

Reading the file back fails inside the surrounding `concatenate` transform, because each polynomial now has one input:

```
astInitCmpMap(CmpMap): The number of output coordinates per point (4) for the first Mapping supplied does not match the number of input coordinates (2) for the second Mapping.
```

With the coefficients written as a plain list of lists rather than an ndarray, the whole array collapses to a flat vector and `ReadPoly` fails earlier:

```
astMapGet0A(KeyMap): The value of KeyMap key "coefficients" cannot be read using the requested data type.
```

In every arrangement tried the failure is an error rather than a silently wrong Mapping, because the polynomial of one input does not fit the two-axis frame around it.

## Fix options

An inline ndarray carries a `shape` entry, which `asdf` always writes and AST currently ignores.
`ReadNDArray` could honour it: a flat `data` list under `shape: [3, 1]` is a column, not a row.
A list of lists has no shape, but the transform has an `inputs` list, from which `ReadPoly` could take the number of inputs and treat a flat list under two inputs as a column.
Either change needs a reading test built from a hand-written document, as `test_ndarray_without_data` in `ast_tester/testyamlchan.c` is.
