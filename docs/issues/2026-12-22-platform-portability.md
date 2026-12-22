# Portability issues on 32-bit, big-endian and GNU Hurd systems

Found while building and testing AST 9.6.0 for Debian on i386, s390x
and GNU Hurd (PR 139).

## Summary

Several assumptions about integer sizes, byte order, floating-point
precision and the availability of system constants cause compilation
or test failures on platforms other than those covered by the current
CI configuration. Some of these affect the library itself, others
only the standalone test suite.

## 32-bit systems

HEALPix cell indices in `src/moc.c` were stored in `size_t` variables.
At order 15 the number of cells is 12 * 4^15, which wraps to zero
on systems with a 32-bit `size_t`. Range bounds and pixel limits
now use 64-bit integers independently of the native pointer size.

The standalone test suite also made inconsistent assumptions about
the sizes of `AstDim` and Fortran pointer arguments. In particular,
declaring `CNF_PVAL` as `INTEGER*8` when the corresponding C function
returns `intptr_t` causes subsequent arguments to be passed
incorrectly on i386. The declarations now match the corresponding
library interfaces.

The standalone definitions of `VAL__NBD`, `VAL__NBR` and `VAL__NBI`
have also been corrected to give the number of bytes per value.

## Floating-point precision

On i386 the x87 floating-point unit can retain intermediate results
at greater precision than a stored double. This exposes a problem
in `PolyPowers` in `src/chebymap.c`, where the normalisation of a
coordinate at the boundary of the domain can produce a value just
outside the closed interval [-1,1]. For example, 10 * 0.2 - 1 can
be slightly greater than 1.

The same problem can occur with ordinary double precision, particularly
when the scale and offset terms nearly cancel. The domain check now
allows for rounding errors dependent on the magnitude of the offset
and clamps such values to the nearest endpoint before evaluating
the Chebyshev recurrence.

The ChebyMap and WcsMap tests have also been adjusted to account for
differences in floating-point evaluation precision.

## Big-endian systems

`CleanExp` in `src/unit.c` could write a terminating null character
immediately before the allocated buffer when processing an empty
unit string. On s390x this corrupted the memory allocator's bookkeeping
information. A trailing space is now removed only if a character
has actually been written.

The serialisation of Moc range bounds in `src/moc.c` used a union
to access the two 32-bit words of a 64-bit integer. Their order
therefore depended on the host byte order. A range bound of 95
written on a little-endian system was read as 95 * 2^32 on s390x.

The Channel representation now explicitly stores the low-order
words in I and K and the high-order words in J and L, preserving
the existing little-endian representation.

Existing big-endian dumps contain no byte order marker and cannot
in general be distinguished from little-endian dumps.

## GNU Hurd

Several C tests used `PATH_MAX` to allocate buffers for the names
of test data files. GNU Hurd imposes no fixed limit on path lengths
and consequently does not define `PATH_MAX`.

The affected tests now construct file names dynamically using
`astAppendStringf`, or pass the formatted `SourceFile` attribute
directly to the Channel constructor.
