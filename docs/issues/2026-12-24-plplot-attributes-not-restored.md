# The PLplot module does not return the old value of a graphics attribute

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/grf_plplot.c` (`astGAttr`).

## Summary

`astGAttr` is meant to return the previous value of an attribute through its `old_value` argument.
The PLplot version ignores that argument for all five attributes (style, width, size, font and colour).
The Plot class saves the value that is returned and uses it later to restore the attribute, so an attribute set for one part of a plot changes the parts that are drawn after it.

## Reproducer

With PLplot running and the program linked with the PLplot module:

```c
double old = -99.0;
astGAttr( GRF__COLOUR, 2.0, NULL, GRF__TEXT );
astGAttr( GRF__COLOUR, AST__BAD, &old, GRF__TEXT );
printf( "%g\n", old );
```

This prints -99 where it should print 2.
The other four attributes behave in the same way.

## Impact

These are the results of drawing a grid over a TAN image with `astGrid`, using the `svg` device of PLplot.

| Plot attributes | Colour of the 16 labels | Colour they should have |
| --- | --- | --- |
| none | red (the default) | red |
| `Colour(border)=2` | yellow (2) | red |
| `Colour(grid)=3` | black (0, the background) | red |

In the last case the labels cannot be seen.

The size of text is affected as well.
If the first string drawn in a Plot is given its own `Size`, the size of the next one is set to zero.
Drawing a string that contains escape sequences then fails with the error "astGQch: Returned text heights are 0 and 0 but zero is illegal!".

The value used depends on what was drawn before.
It is zero if nothing has been stored by an earlier call, and otherwise the attribute may not be restored at all.
`DrawText` stores the old values in local variables that are never given a value, so what it restores is undefined.

## Possible fix

PLplot cannot be asked for these values, so keep the current value of each attribute in a static variable, as is already done for the colour (`current_color`), and return it.
With that change the labels in the table are red in all three cases.
A test that calls `astGAttr` for each attribute, and is built only if PLplot is available, would have found this.
