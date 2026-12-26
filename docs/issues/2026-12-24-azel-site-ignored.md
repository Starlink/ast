# Converting between AZEL SkyFrames at two sites does nothing

**Status: fixed on 2026-12-24 on the `u/timj/solar-planetary-implementation` branch, by the change suggested below.**

The decision on SkyFrames with no site has been made: the sites are compared only when `ObsLon` and `ObsLat` are set in both SkyFrames.
A SkyFrame with no site is taken to be at the same site as the other, so the azimuth and elevation are unchanged, as before.
A destination that sets only one of the two attributes takes the other from the source, as before, so in that case the sites are compared as well.
`Dut1` is not compared.

The rest of this report describes AST before the fix.

Found on 2026-12-24 while adding helioprojective coordinates to `SkyFrame`.
All results are from unmodified AST 9.6.0 unless stated otherwise.

## Symptom

`astConvert` and `astFindFrame` return a `UnitMap` between two `System=AZEL` SkyFrames that have the same `Epoch` but different values of `ObsLon` and `ObsLat`.
No error is reported.
An azimuth and elevation measured at one telescope is returned unchanged as the azimuth and elevation at the other.

```c
#include "ast.h"
#include <stdio.h>

int main( void ) {
   int status = 0;
   double az = 60*AST__DD2R, el = 70*AST__DD2R, az2, el2;
   AstSkyFrame *a, *b;
   astWatch( &status );
   a = astSkyFrame( "System=AZEL,Epoch=J2022.8,ObsLon=-155.4681,ObsLat=19.8208" );
   b = astSkyFrame( "System=AZEL,Epoch=J2022.8,ObsLon=-70.7366,ObsLat=-30.2407" );
   astTran2( astConvert( a, b, " " ), 1, &az, &el, 1, &az2, &el2 );
   printf( "%.4f %.4f\n", az2*AST__DR2D, el2*AST__DR2D );
   return status;
}
```

The sites are Maunakea and Cerro Pachón.

| Route | Azimuth | Elevation |
| --- | --- | --- |
| `astConvert`, directly | 60.0000° | 70.0000° |
| `astConvert`, by way of an ICRS SkyFrame | 307.0763° | 4.5218° |
| `astConvert`, directly, with the Epochs 1 ms apart | 307.0763° | 4.5218° |
| astropy 8.0.3, by way of ICRS | 307.0763° | 4.5218° |

The direct result is wrong by 93°.
The third row shows that the conversion itself is sound, and is only skipped when the Epochs are exactly equal.

## Extent

`AlignSystem` defaults to `ICRS`, which asks for the position on the sky to be preserved, so the default behaviour is affected.
Setting `AlignSystem=ICRS` explicitly makes no difference.

| The two SkyFrames differ only in | Result | Error |
| --- | --- | --- |
| Site, both `AZEL` | `UnitMap` | 93° in the example above |
| `ObsAlt`, by 4200 m, both `AZEL` | `UnitMap` | 0.0002 arcsec |
| Site, `GALACTIC` to `ICRS` with `AlignSystem=AZEL` | plain `GALACTIC` to `ICRS` Mapping | alignment in `AZEL` is ignored |

There are two further consequences:

- `astEqual` returns 1 for two `AZEL` SkyFrames at different sites, because it asks whether the Mapping between them is a `UnitMap`.
- Changing the site of the current Frame of a FrameSet, for example with `astSet( fs, "ObsLon=-70.7366,ObsLat=-30.2407" )`, leaves the azimuth and elevation of each pixel unchanged, so its position on the sky moves by the same 93°.
  Changing `Epoch` in the same way does preserve the position on the sky.

A `UnitMap` is correct in two similar cases:

- When both SkyFrames have `AlignSystem=AZEL`, because that asks for equal azimuth and elevation to be matched.
- When they differ only in `Dut1`; see [Dut1](#dut1).

## Cause

`MakeSkyMapping` in `src/skyframe.c` has two shortcuts that skip conversions which would cancel.
They follow the comments "If the two epochs are the same, or if the alignment system is FK5 J2000, steps 2 and 3 are not needed" and "None are needed if the target and result SkyFrames have the same System, Epoch and Equinox".
Neither compares the site, although conversion to and from `AZEL` depends on it through the local apparent sidereal time, the latitude and the diurnal aberration.

The shortcuts were correct when written.
Commit c52895d4 added them on 2005-03-22, and commit 541a9f1b added `AZEL` on 2005-08-17 without changing them.
No existing test covers this: the suite passes with and without the change suggested below.

## Suggested resolution

Compare the site in both shortcuts when either system or the alignment system is `AZEL`:

```c
/* AZEL positions depend on the observer as well as on the Epoch. A SkyFrame
   with no site set is taken to be at the same site as the other. */
   same_site = 1;
   if( ( target_system == AST__AZEL || align_sys == AST__AZEL ) &&
       astTestObsLon( target ) && astTestObsLat( target ) &&
       astTestObsLon( result ) && astTestObsLat( result ) ) {
      same_site = ( astGetObsLon( result ) == astGetObsLon( target ) &&
                    astGetObsLat( result ) == astGetObsLat( target ) &&
                    astGetObsAlt( result ) == astGetObsAlt( target ) );
   }
```

`same_site` is then required wherever `result_epoch == target_epoch` is tested.
There is no need to test `result_system` as well, because the second shortcut already requires the two systems to be equal.

This was tried on a copy of the unmodified source.
It corrects every case above except `ObsAlt`, where the 0.0002 arcsec difference is still small enough for AST to return a `UnitMap`.
All 4147 enabled tests pass in a Release build, as they do without the change, so new tests are needed: the cases in the tables above, and the SkyFrames with no site described below.

## Dut1

UT1-UTC is a function of time, so two SkyFrames with the same `Epoch` cannot really have different values of `Dut1`.
The likely way for them to differ is that it is set in one and not in the other.
AST cannot look the value up, as astropy does from its IERS tables, so an unset `Dut1` means "not known" and is taken to be zero.

The suggested code therefore does not compare `Dut1`.
Comparing it would move the azimuth and elevation by 6.6 arcsec, in the example above with `Dut1=0.5`, when the only difference is that one SkyFrame has the value.
It would also change the azimuth and elevation of each pixel when a program sets `Dut1` through a FrameSet pointer.

`Dut1` still matters when the sites differ, because the sidereal time is then needed for each.
An error common to both sites cancels, but an error in one does not:

| `Dut1` of the source, and of the destination | Error with the suggested code |
| --- | --- |
| Both 0.5 s, or both unset | none |
| 0.5 s, unset | none, because the matched SkyFrame inherits the value |
| Unset, 0.5 s | 6.6 arcsec |

The last error could be as large as 13.5 arcsec for the greatest `Dut1` of 0.9 s.
Using the value that is set for both SkyFrames, when their Epochs are equal, would remove it.
That is a separate improvement and has not been tried.

## Decision needed: SkyFrames with no site

`ObsLon` and `ObsLat` default to zero, so a simpler comparison would treat a SkyFrame with no site as being at longitude 0, latitude 0.
That was also tried, and it changes results that are harmless today:

| Case | Today, and as suggested | Comparing the default values |
| --- | --- | --- |
| Maunakea to a SkyFrame with no site | 60°, 70° | 308.0597°, −38.9389° |
| Current Frame with no site, then `ObsLon` and `ObsLat` set through the FrameSet | 60°, 70° | 80.5990°, −3.4319° |

The second case matters most.
A program may do this to supply a telescope position that the header does not give, and the azimuths and elevations would silently change.
The suggested code therefore compares sites only when both SkyFrames have one.

The cost is an inconsistency with `Epoch`, whose default value is compared, and with conversions such as `AZEL` to `ICRS`, which do use the default site.

## Compatibility

Programs that change a site that has already been set, through a FrameSet pointer, will see the azimuth and elevation of each pixel change.
That is what already happens for `Epoch`, but it is a visible change and needs a news fragment.

The `u/timj/solar-planetary-implementation` branch changes the same two shortcuts, to compare the observers of helioprojective SkyFrames.
A fix made separately will conflict with it there, in a way that is simple to resolve.
