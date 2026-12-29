# The TPN inverse finds the wrong root for a TNX header of a mosaic chip

**Status:** open
**Date:** 29 December 2026
**Affects:** `wcslib/tpn.c` (`astTPNfwd`), `src/fitschan.c` (`WATCoeffs`, `Cheb2Poly`).

## Summary

`astTPNfwd` inverts the TPN polynomial with Newton's method.
Its starting guess is the solution of the linear part of the polynomial: the constant and first-order coefficients, with every higher coefficient taken to be zero (`wcslib/tpn.c:111`).

For a polynomial that FitsChan has made from a TNX Chebyshev surface, that guess can be a long way from the answer even if the distortion is only tens of arcseconds.
`Cheb2Poly` expands the Chebyshev series into powers about the origin, not about the centre of the range over which the series is defined.
For a mosaic chip whose range is 0.25 to 0.5 degrees from the reference point, the `y^2` and `y^3` terms are large and cancel within the chip, and the linear part by itself does not describe the polynomial there.
Newton's method then converges to another real root of the cubic equations.
The sky position transforms to a pixel position that is finite and wrong, and no error is reported.

This is not the fault described in `2026-12-27-tpn-inverse-at-reference-pixel.md`, which is about the test for convergence.

## Reproducer

Take `ast_tester/fixtures/wcsconv/inputs/tnx-cheb.head` and replace its `WAT1_*` and `WAT2_*` cards with these, which have the same coefficients multiplied by 0.1:

```text
WAT1_001= 'wtype=tnx axtype=ra lngcor = "1.0 4.0 4.0 2.0 0.005280549145776419 0'
WAT1_002= '.4887181432338267 0.2464122630921897 0.4920677651238937 -0.023529018'
WAT1_003= '8380298 0.00047201348285701015 -0.0001121960789613695 -0.00141495828'
WAT1_004= '0730338 0.001246754057675834 1.048124909467771e-05 0.000716857556847'
WAT1_005= '5282 -0.002778217836490202 -0.0016756688307076391 0.0025006485965429'
WAT1_006= '572 "'
WAT2_001= 'wtype=tnx axtype=dec latcor = "1.0 4.0 4.0 2.0 0.005280549145776419 '
WAT2_002= '0.4887181432338267 0.2464122630921897 0.4920677651238937 0.015319268'
WAT2_003= '20595278 -0.0002539369349529043 6.454692689700324e-05 4.863689582871'
WAT2_004= '599e-05 0.0003549715563706861 -0.0002061136945766966 -0.001644646641'
WAT2_005= '2993511 0.0009061645978984397 0.0005570842598401512 -0.0022403957217'
WAT2_006= '751523 "'
```

Read the header with a FitsChan, transform pixel positions to the sky with `astTran2`, and transform them back.
The Jacobian determinant of this polynomial is between 0.71 and 1.29 everywhere in the 2048 by 4096 image, so every sky position has one pixel position.

At `9175f378`, on a grid of 21 by 21 pixel positions that covers the image:

```text
0 of 441 recovered to within 0.001 pixel, 8 bad, 433 wrong (the worst by 17532 pixels)
(1024.5, 2048.5) -> sky -> (4424.041, 6925.625)
```

## How large a distortion is needed

These were measured in September 2026 at `5482428a`, with the coefficients of the fixture multiplied by different factors, on a grid of 5 by 5 pixel positions.
Only the 141 arcsecond row and the fixture have been run again at `9175f378`, and they gave the same counts.

| Correction at the edge of the chip | Jacobian determinant in the image | Pixels recovered |
| --- | --- | ---: |
| 3 arcsec, a smooth synthetic surface | 0.99 to 1.01 | 25 of 25 |
| 42 arcsec (coefficients times 0.03) | 0.91 to 1.09 | 11 of 25 |
| 141 arcsec (coefficients times 0.1) | 0.71 to 1.29 | 0 of 25 |
| 1408 arcsec (the fixture) | −1.47 to 2.15 | 1 of 25 |

Tens of arcseconds at the edge of a chip that is half a degree from the centre of the mosaic is ordinary for a wide-field camera, so headers in the NOAO Mosaic archive are affected.

For the 42 arcsecond case the polynomial has `PV1_2 = 0.68`, `PV2_1 = 0.41`, `PV1_6 = -1.84` and `PV1_10 = 1.62`.
Its linear part says that `xi` changes with `y` at a rate of 0.68 and `eta` at 0.41, but in the chip the rates are 0.0 and 1.0 to within a few per cent.

## WCSLIB gets these right

A `TPV` header with the same distortion is affected in the same way, and WCSLIB can read that.
The TNX headers with the coefficients multiplied by 0.01, 0.03 and 0.1 were written out as `TPV` headers and read by AST at `9175f378` and by WCSLIB 8.10.
The two agree from pixels to the sky to 1E-10 arcseconds.
On the grid of 21 by 21 pixel positions, WCSLIB recovers all 441 in each case, and AST recovers 441, 212 and none.

## The fixture itself cannot be inverted

The round-trip check of the transform oracle is switched off for `tnx-cheb.head` and its dump `tnx-cheb-head.ast` (`ast_tester/fixtures/oracle/transform_oracle_overrides.txt`), under a comment that says "KNOWN ROUND-TRIP FAILURE -- INVESTIGATE".
No method can invert that header everywhere.
The Jacobian determinant of its polynomial is negative in about 14% of the image, and pixels (1, 1) and (430, 556) have the same sky position.
The forward transformation is right: it agrees with an independent evaluation of the Chebyshev series to better than 0.0001 arcseconds.
The override should stay, and its comment should say that the header's polynomial does not have a unique inverse in the image.

## Possible fixes

1. Evaluate the polynomial at two guesses, the present one and the identity (`x = xi` and `y = eta`), and start from the one that gives the closer position.
   If that does not converge, start from the other.
   In a trial at `9175f378` this recovered all 441 positions for each of the three headers above.

   Always starting from the identity is not safe.
   It suits a polynomial that is the identity with a correction, but loses some positions that the present guess recovers if the cross terms are large, or if the first-order coefficients are much larger than one.
   The trial used 2000 polynomials of each kind with random coefficients, and 25 positions for each:

   | Polynomial | Present guess | Identity | The closer |
   | --- | ---: | ---: | ---: |
   | Chip 0.25 to 0.5 degrees from the reference point | 30 238 | 50 000 | 49 936 |
   | Like those SCAMP writes | 50 000 | 50 000 | 50 000 |
   | Cross terms up to 2 | 49 950 | 49 622 | 49 950 |
   | First-order coefficients of about 0.01 (a DSS header gives about 0.02) | 50 000 | 50 000 | 50 000 |
   | First-order coefficients of about 67 | 47 100 | 27 319 | 47 106 |

   No position that the present guess recovers was lost by choosing the closer one.
   The extra evaluations add about 60 ns to the 160 ns that a position takes for an ordinary polynomial.

   For the identity alone, a simulation in September 2026 with the coefficients that AST derives, on a grid of 21 by 21, gave:

   | Correction | Present guess | Identity |
   | --- | ---: | ---: |
   | 42 arcsec | 212 of 441 | 441 of 441 |
   | 141 arcsec | 0 of 441 | 441 of 441 |
   | 422 arcsec | 0 of 441 | 415 of 441 |
   | the fixture | 9 of 441 | 56 of 441 |

2. Keep the range of the Chebyshev series.
   `WATCoeffs` knows `xmin`, `xmax`, `ymin` and `ymax` when it reads the WAT cards, and they are lost in `Cheb2Poly`.
   If FitsChan made a ChebyMap, its iterative inverse would start from within the range.
   This changes the class of Mapping that a TNX header gives, and every dump of one, so it is a much larger change than the first.

## Tests

The header above should be added to `ast_tester/fixtures/wcsconv/inputs`, with the round-trip check on.
