/*
 * testslamap: SlaMap regression tests (C only; no Fortran original).
 *
 * An SlaMap conversion whose stored argument is AST__BAD (e.g. an
 * ecliptic conversion with an undefined epoch) cannot be evaluated: its
 * transform must return AST__BAD for every point rather than propagating
 * NaN through the underlying PAL routines, and must not raise an AST
 * error.
 *
 * The FK4/FK5 conversions are checked against ERFA 2.0.1's eraFk54z and
 * eraFk45z, whose outputs for the same arguments are the wanted values.
 *
 * PREC and EQECL are checked against values formed from ERFA 2.0.1's
 * IAU 2006 precession-only matrices (the rp output of eraBp06, as
 * returned by pyerfa's bp06): PREC from EP0 to EP1 is rp(EP1)*rp(EP0)^T,
 * and EQECL at a date is Rx(eraObl06(date)) * rp(epoch of date), the
 * mean ecliptic of date with PAL's IAU 2006 obliquity.  These include no frame bias, so PREC is the identity
 * when its epochs are equal, and an epoch of exactly 2000.0 is not a
 * special case.
 *
 * HPCEQ and HPREQ are checked against sunpy 8.0.2's conversions of
 * helioprojective positions seen by observers away from the Earth, which
 * depend on the direction of the solar rotation axis.  The wanted values
 * also follow, to rounding, from the IAU 2015 RA and Dec of that axis and
 * the vector from the Sun to the observer.
 *
 * Conversions between HPC and HPR are checked against the relationship
 * between the two systems given by Thompson (2006, A&A 449, 791): HPR
 * longitude is the position angle about the centre of the solar disc, from
 * solar north through east, and HPR latitude is the angular distance from
 * the centre of the disc, less 90 degrees.
 *
 * HSURF and SURFH are checked against SPICE's positions on Jupiter seen
 * from the Earth, and by round trips from the surface of bodies with the
 * radii and distances of Mars and Pluto, which lose precision if the
 * intersection of the line of sight with the body is found carelessly.
 */
#include "ast.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed = 0;

/* Transform (ra, dec) radians forward through a one-step SlaMap with a
   single argument and compare the result with the wanted values. */
static void check_fk( const char *cvt, double bepoch, double ra, double dec,
                      double ra_want, double dec_want, double tol ) {
   AstSlaMap *sm;
   double args[ 1 ];
   double raout, decout;

   astBegin;
   sm = astSlaMap( 0, " " );
   args[ 0 ] = bepoch;
   astSlaAdd( sm, cvt, 1, args );
   astTran2( sm, 1, &ra, &dec, 1, &raout, &decout );
   if( !astOK ) {
      astClearStatus;
      printf( "Error: %s at B%g raised an AST error\n", cvt, bepoch );
      failed = 1;
   } else if( fabs( raout - ra_want ) > tol ||
              fabs( decout - dec_want ) > tol ) {
      printf( "Error: %s at B%g gives (%.17g,%.17g), expected "
              "(%.17g,%.17g)\n", cvt, bepoch, raout, decout, ra_want,
              dec_want );
      failed = 1;
   }
   astEnd;
}

/* Transform (ra, dec) radians forward through a one-step SlaMap with the
   supplied arguments and compare the result with the wanted values. */
static void check_cvt( const char *cvt, int nargs, const double *args,
                       double ra, double dec, double ra_want,
                       double dec_want, double tol ) {
   AstSlaMap *sm;
   double raout, decout;

   astBegin;
   sm = astSlaMap( 0, " " );
   astSlaAdd( sm, cvt, nargs, args );
   astTran2( sm, 1, &ra, &dec, 1, &raout, &decout );
   if( !astOK ) {
      astClearStatus;
      printf( "Error: %s (%g, ...) raised an AST error\n", cvt, args[ 0 ] );
      failed = 1;
   } else if( fabs( raout - ra_want ) > tol ||
              fabs( decout - dec_want ) > tol ) {
      printf( "Error: %s (%g, %g) gives (%.17g,%.17g), expected "
              "(%.17g,%.17g)\n", cvt, args[ 0 ], nargs > 1 ? args[ 1 ] : 0.0,
              raout, decout, ra_want, dec_want );
      failed = 1;
   }
   astEnd;
}

/* Transform one position (degrees) through the supplied SlaMap in the
   given direction and compare the result with the wanted values (degrees).
   The tolerance is in radians.  Bad values are not converted. */
static void check_map( const char *what, AstSlaMap *sm, int forward,
                       double lon, double lat, double lon_want,
                       double lat_want, double tol ) {
   double lonout, latout;

   if( lon != AST__BAD ) lon *= AST__DD2R;
   if( lat != AST__BAD ) lat *= AST__DD2R;
   if( lon_want != AST__BAD ) lon_want *= AST__DD2R;
   if( lat_want != AST__BAD ) lat_want *= AST__DD2R;

   astTran2( sm, 1, &lon, &lat, forward, &lonout, &latout );
   if( !astOK ) {
      astClearStatus;
      printf( "Error: %s raised an AST error\n", what );
      failed = 1;
   } else if( !( fabs( lonout - lon_want ) <= tol &&
                 fabs( latout - lat_want ) <= tol ) ) {
      printf( "Error: %s gives (%.10f,%.10f) deg, expected "
              "(%.10f,%.10f)\n", what, lonout*AST__DR2D, latout*AST__DR2D,
              lon_want*AST__DR2D, lat_want*AST__DR2D );
      failed = 1;
   }
}

static void check_prec( double ep0, double ep1, double ra_want,
                        double dec_want ) {
   double args[ 2 ];
   args[ 0 ] = ep0;
   args[ 1 ] = ep1;
   check_cvt( "PREC", 2, args, 1.0, 0.5, ra_want, dec_want, 1.0E-14 );
}

/* Pole, prime meridian, observer and radii of Jupiter seen from the Earth on
   2010-10-15, on ICRS axes, in radians and metres. */
static const double jupiter[ 8 ] = {
   4.67846106569466, 1.12568178626935, 0.381819565080114,
   -602186994780.897, 38780585631.0213, 34909828203.5509,
   71492000.0, 66854000.0 };

static void fail( const char *what ) {
   if( !astOK ) astClearStatus;
   printf( "Error: %s\n", what );
   failed = 1;
}

/* A one-step SlaMap. */
static AstSlaMap *onestep( const char *cvt, int nargs, const double *args ) {
   AstSlaMap *sm = astSlaMap( 0, " " );
   astSlaAdd( sm, cvt, nargs, args );
   return sm;
}

/* Check that a transformation of one point gives AST__BAD on both axes
   without an error. */
static void check_bad( const char *what, AstSlaMap *sm, int forward,
                       double lon, double lat ) {
   double lonout = 0.0, latout = 0.0;
   astTran2( sm, 1, &lon, &lat, forward, &lonout, &latout );
   if( !astOK || lonout != AST__BAD || latout != AST__BAD ) fail( what );
}

static void test_jupiter( void ) {
   static const double dirs[ 4 ][ 2 ] = {
      { 6.21887454102344, -0.0577874888017538 },
      { 6.21893377861126, -0.0577165223539287 },
      { 6.21883899847075, -0.0578821107321872 },
      { 6.21896932116395, -0.0576928668713204 } };
   static const double want[ 3 ][ 2 ] = {
      { 155.1265880063, 2.2391101029 },
      { 105.2073022505, 20.6609646290 },
      { -153.6808716815, -36.0103949411 } };
   AstSlaMap *hs, *sh;
   double lon, lat, ra, dec;
   int i;

   astBegin;
   hs = onestep( "HSURF", 8, jupiter );
   sh = onestep( "SURFH", 8, jupiter );

   for( i = 0; i < 3; i++ ) {
      astTran2( hs, 1, dirs[ i ], dirs[ i ] + 1, 1, &lon, &lat );
      if( !astOK || !( fabs( lon - want[ i ][ 0 ]*AST__DD2R ) <= 1.0E-9 &&
                       fabs( lat - want[ i ][ 1 ]*AST__DD2R ) <= 1.0E-9 ) ) {
         printf( "Jupiter direction %d: %.10f %.10f\n", i, lon*AST__DR2D,
                 lat*AST__DR2D );
         fail( "HSURF disagrees with SPICE" );
      }
      astTran2( hs, 1, &lon, &lat, 0, &ra, &dec );
      if( !astOK || !( fabs( ra - dirs[ i ][ 0 ] ) <= 1.0E-12 &&
                       fabs( dec - dirs[ i ][ 1 ] ) <= 1.0E-12 ) ) {
         fail( "inverse of HSURF does not return the direction" );
      }
      astTran2( sh, 1, &lon, &lat, 1, &ra, &dec );
      if( !astOK || !( fabs( ra - dirs[ i ][ 0 ] ) <= 1.0E-12 &&
                       fabs( dec - dirs[ i ][ 1 ] ) <= 1.0E-12 ) ) {
         fail( "SURFH does not return the direction" );
      }
   }

   check_bad( "HSURF off the planet", hs, 1, dirs[ 3 ][ 0 ], dirs[ 3 ][ 1 ] );
   check_bad( "inverse SURFH off the planet", sh, 0, dirs[ 3 ][ 0 ],
              dirs[ 3 ][ 1 ] );
   check_bad( "SURFH on the far side", sh, 1, -24.8734119937*AST__DD2R, 0.0 );
   check_bad( "inverse HSURF on the far side", hs, 0,
              -24.8734119937*AST__DD2R, 0.0 );

/* The direction away from the planet is along the same line. */
   check_bad( "HSURF looking away", hs, 1, dirs[ 0 ][ 0 ] - 180.0*AST__DD2R,
              -dirs[ 0 ][ 1 ] );

/* A bad value on either axis gives bad values on both. */
   check_bad( "HSURF bad lon", hs, 1, AST__BAD, dirs[ 0 ][ 1 ] );
   check_bad( "HSURF bad lat", hs, 1, dirs[ 0 ][ 0 ], AST__BAD );
   check_bad( "SURFH bad lon", sh, 1, AST__BAD, 0.0 );
   check_bad( "SURFH bad lat", sh, 1, 155.0*AST__DD2R, AST__BAD );
   astEnd;
}

/* Surface to direction to surface, for points near the centre of the disc
   (0.01 and 20 degrees from the sub-observer meridian) and near the limb
   (89.9 degrees from it), seen from a distance of many radii.

   The error allowed in the position is the one that an error of eight units
   in the last place of the right ascension causes. All the directions have a
   right ascension of about 3.84 radians (lon0 + PI), and one unit in the last
   place of a number between 2 and 4 is 2*DBL_EPSILON. At the body, an error
   of that angle is a distance of dist*2*DBL_EPSILON across the line of sight
   (2 mm for Pluto). Dividing by the radius gives the error in the position on
   the surface where it faces the observer, and dividing by the cosine of the
   angle between the line of sight and the normal to the surface gives it
   elsewhere. That angle is found as if the body were a sphere. */
static void test_distant( const char *what, double a, double c,
                          double dist ) {
   static const double dlon[ 4 ] = { 0.01, 20.0, -89.9, 89.9 };
   static const double lats[ 3 ] = { 0.0, 0.3, 0.1 };
   double args[ 8 ];
   double lon0 = 0.7, lat0 = 0.3;
   double lon, lat, ra, dec, lonout, latout, cosine, tol;
   AstSlaMap *hs;
   int i, j;

   astBegin;

/* With the pole at the ICRS pole, and the node of the equator on the X axis,
   the axes of the body are the ICRS axes. */
   args[ 0 ] = -90.0*AST__DD2R;
   args[ 1 ] = 90.0*AST__DD2R;
   args[ 2 ] = 0.0;
   args[ 3 ] = dist*cos( lat0 )*cos( lon0 );
   args[ 4 ] = dist*cos( lat0 )*sin( lon0 );
   args[ 5 ] = dist*sin( lat0 );
   args[ 6 ] = a;
   args[ 7 ] = c;
   hs = onestep( "HSURF", 8, args );

   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 3; j++ ) {
         lon = lon0 + dlon[ i ]*AST__DD2R;
         lat = lats[ j ];
         cosine = sin( lat0 )*sin( lat ) +
                  cos( lat0 )*cos( lat )*cos( lon - lon0 );
         tol = 8.0*( 2.0*DBL_EPSILON )*dist/( c*cosine );
         astTran2( hs, 1, &lon, &lat, 0, &ra, &dec );
         astTran2( hs, 1, &ra, &dec, 1, &lonout, &latout );
         if( !astOK || !( fabs( lonout - lon ) <= tol &&
                          fabs( latout - lat ) <= tol ) ) {
            printf( "%s at dlon %g lat %g: errors %g %g, limit %g\n", what,
                    dlon[ i ], lats[ j ], lonout - lon, latout - lat, tol );
            fail( "round trip from the surface is inaccurate" );
         }
      }
   }
   astEnd;
}

static void test_unusable( void ) {
   static const char *cvts[ 2 ] = { "HSURF", "SURFH" };
   static const char *lats[ 2 ] = { "GRACEN", "CENGRA" };
   const double values[ 4 ] = { AST__BAD, NAN, INFINITY, -INFINITY };
   double args[ 8 ];
   double lon = 6.21887454102344, lat = -0.0577874888017538;
   double lonin, latin;
   AstSlaMap *sm;
   int i, j, k, forward;

   for( k = 0; k < 2; k++ ) {
      lonin = k ? 2.7 : lon;
      latin = k ? 0.04 : lat;
      for( forward = 0; forward < 2; forward++ ) {
         astBegin;

/* Each argument undefined or not finite. */
         for( i = 0; i < 8; i++ ) {
            for( j = 0; j < 4; j++ ) {
               memcpy( args, jupiter, sizeof( args ) );
               args[ i ] = values[ j ];
               check_bad( "unusable HSURF argument",
                          onestep( cvts[ k ], 8, args ), forward, lonin, latin );
            }
         }

/* Radii that are not greater than zero. */
         for( i = 6; i < 8; i++ ) {
            memcpy( args, jupiter, sizeof( args ) );
            args[ i ] = 0.0;
            check_bad( "zero radius", onestep( cvts[ k ], 8, args ), forward,
                       lonin, latin );
            args[ i ] = -jupiter[ i ];
            check_bad( "negative radius", onestep( cvts[ k ], 8, args ),
                       forward, lonin, latin );
         }

/* An observer inside the body, at its centre, and on its surface. */
         memcpy( args, jupiter, sizeof( args ) );
         args[ 3 ] = 1.0E7;
         args[ 4 ] = args[ 5 ] = 0.0;
         check_bad( "observer inside", onestep( cvts[ k ], 8, args ), forward,
                    lonin, latin );
         args[ 3 ] = 0.0;
         check_bad( "observer at the centre", onestep( cvts[ k ], 8, args ),
                    forward, lonin, latin );
         args[ 0 ] = -90.0*AST__DD2R;
         args[ 1 ] = 90.0*AST__DD2R;
         args[ 2 ] = 0.0;
         args[ 3 ] = args[ 6 ];
         check_bad( "observer on the surface", onestep( cvts[ k ], 8, args ),
                    forward, lonin, latin );
         astEnd;
      }
   }

   for( k = 0; k < 2; k++ ) {
      for( forward = 0; forward < 2; forward++ ) {
         astBegin;
         for( i = 0; i < 2; i++ ) {
            for( j = 0; j < 4; j++ ) {
               args[ 0 ] = jupiter[ 6 ];
               args[ 1 ] = jupiter[ 7 ];
               args[ i ] = values[ j ];
               check_bad( "unusable GRACEN argument",
                          onestep( lats[ k ], 2, args ), forward, 1.0, 0.5 );
            }
            args[ 0 ] = jupiter[ 6 ];
            args[ 1 ] = jupiter[ 7 ];
            args[ i ] = 0.0;
            check_bad( "zero GRACEN radius", onestep( lats[ k ], 2, args ),
                       forward, 1.0, 0.5 );
            args[ i ] = -1.0;
            check_bad( "negative GRACEN radius", onestep( lats[ k ], 2, args ),
                       forward, 1.0, 0.5 );
         }
         args[ 0 ] = jupiter[ 6 ];
         args[ 1 ] = jupiter[ 7 ];
         sm = onestep( lats[ k ], 2, args );
         check_bad( "GRACEN bad lon", sm, forward, AST__BAD, 0.5 );
         check_bad( "GRACEN bad lat", sm, forward, 1.0, AST__BAD );
         astEnd;
      }
   }
}

/* Arguments of absurd size, for which the arithmetic overflows or
   underflows, give AST__BAD rather than a wrong position or a NaN. */
static void test_absurd( void ) {
   static const double cases[ 3 ][ 5 ] = {
/*      distance,  a,        c,       surface longitude and latitude */
      { 1.0E200,  7.0E7,    6.0E7,    0.3, 0.9 },
      { 1.0E10,   1.0E-308, 1.0E-308, 0.3, 0.9 },
      { 1.0E-100, 1.0E-200, 1.0E200,  0.3, 0.0 } };
   double args[ 8 ];
   AstSlaMap *sh, *hs;
   int i;

   astBegin;
   for( i = 0; i < 3; i++ ) {
      args[ 0 ] = -90.0*AST__DD2R;
      args[ 1 ] = 90.0*AST__DD2R;
      args[ 2 ] = 0.0;
      args[ 3 ] = 0.3*cases[ i ][ 0 ];
      args[ 4 ] = 0.4*cases[ i ][ 0 ];
      args[ 5 ] = 0.866*cases[ i ][ 0 ];
      if( i == 1 ) args[ 3 ] = args[ 4 ] = 0.0;
      if( i == 2 ) args[ 5 ] = 0.0;
      args[ 6 ] = cases[ i ][ 1 ];
      args[ 7 ] = cases[ i ][ 2 ];
      sh = onestep( "SURFH", 8, args );
      hs = onestep( "HSURF", 8, args );
      check_bad( "SURFH with absurd arguments", sh, 1, cases[ i ][ 3 ],
                 cases[ i ][ 4 ] );
      check_bad( "HSURF with absurd arguments", hs, 1, 4.0, -1.0 );
   }
   astEnd;
}

/* A value on either axis that is not finite gives bad values on both. */
static void test_nonfinite( void ) {
   static const char *cvts[ 4 ] = { "HSURF", "SURFH", "GRACEN", "CENGRA" };
   const double values[ 3 ] = { NAN, INFINITY, -INFINITY };
   double radii[ 2 ] = { 7.0E7, 6.0E7 };
   AstSlaMap *sm;
   int i, j, forward;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      sm = ( i < 2 ) ? onestep( cvts[ i ], 8, jupiter )
                     : onestep( cvts[ i ], 2, radii );
      for( j = 0; j < 3; j++ ) {
         for( forward = 0; forward < 2; forward++ ) {
            check_bad( "non-finite longitude", sm, forward, values[ j ], 0.7 );
            check_bad( "non-finite latitude", sm, forward, 0.1, values[ j ] );
         }
      }
   }
   astEnd;
}

static void test_graphic( void ) {
   static const double radii[ 3 ][ 2 ] = {
      { 3396190.0, 3376200.0 }, { 10.0, 1.0 }, { 1.0, 10.0 } };
   const double pole = 90.0*AST__DD2R;
   AstSlaMap *gc, *cg;
   double lon, lat, lonout, latout, lonback, latback, ratio, tol;
   int i, j;

   astBegin;
   gc = onestep( "GRACEN", 2, radii[ 0 ] );
   lon = 1.0;
   lat = 45.0*AST__DD2R;
   astTran2( gc, 1, &lon, &lat, 1, &lonout, &latout );
   if( !astOK || lonout != lon ||
       !( fabs( latout - 44.661768047*AST__DD2R ) <= 1.0E-11 ) ) {
      fail( "GRACEN at latitude 45" );
   }

   for( i = 0; i < 3; i++ ) {
      gc = onestep( "GRACEN", 2, radii[ i ] );
      cg = onestep( "CENGRA", 2, radii[ i ] );

/* The second conversion of a round trip multiplies the rounding error of the
   first by up to the square of the ratio of the larger radius to the
   smaller. */
      ratio = radii[ i ][ 0 ]/radii[ i ][ 1 ];
      if( ratio < 1.0 ) ratio = 1.0/ratio;
      tol = 1.0E-14*ratio*ratio;
      for( j = -90; j <= 90; j += 15 ) {
         lon = -4.0;
         lat = j*AST__DD2R;
         astTran2( gc, 1, &lon, &lat, 1, &lonout, &latout );
         astTran2( cg, 1, &lon, &latout, 1, &lonback, &latback );
         if( !astOK || lonout != lon || lonback != lon ||
             !( fabs( latout ) <= pole ) || !( fabs( latback - lat ) <= tol ) ) {
            fail( "GRACEN/CENGRA round trip" );
         }
         if( abs( j ) == 90 && ( latout != lat || latback != lat ) ) {
            fail( "GRACEN/CENGRA at a pole" );
         }
         astTran2( gc, 1, &lon, &latout, 0, &lonback, &latback );
         if( !astOK || !( fabs( latback - lat ) <= tol ) ) {
            fail( "inverse of GRACEN" );
         }
      }

/* Latitudes adjacent to the poles stay within them. */
      for( j = -1; j <= 1; j += 2 ) {
         lat = j*nextafter( pole, 0.0 );
         astTran2( gc, 1, &lon, &lat, 1, &lonout, &latout );
         astTran2( cg, 1, &lon, &lat, 1, &lonback, &latback );
         if( !astOK || !( fabs( latout ) <= pole && fabs( latback ) <= pole ) ) {
            fail( "GRACEN/CENGRA next to a pole" );
         }
      }
   }
   astEnd;
}

/* HSURF returns longitudes in the range -PI to PI. */
static void test_range( void ) {
   AstSlaMap *hs;
   double lon, lat, ra, dec, lonout, latout;
   int i;

   astBegin;
   hs = onestep( "HSURF", 8, jupiter );
   for( i = 0; i < 360; i += 10 ) {
      lon = i*AST__DD2R;
      lat = 0.1;
      astTran2( hs, 1, &lon, &lat, 0, &ra, &dec );
      if( ra == AST__BAD ) continue;
      astTran2( hs, 1, &ra, &dec, 1, &lonout, &latout );
      if( !astOK || !( fabs( lonout ) <= 180.0*AST__DD2R ) ||
          !( fabs( sin( 0.5*( lonout - lon ) ) ) < 1.0E-9 ) ) {
         fail( "HSURF longitude" );
      }
   }
   astEnd;
}

static int isunit( AstMapping *map ) {
   return astIsAUnitMap( astSimplify( map ) );
}

/* A pair of conversions cancels if one is the inverse of the other and all
   their arguments are equal. */
static void test_simplify( const char *name1, const char *name2, int nargs,
                           const double *args ) {
   const char *names[ 2 ];
   double other[ 8 ];
   AstSlaMap *sm1, *sm2, *both;
   int i1, i2, inv1, inv2, cancels, i;

   names[ 0 ] = name1;
   names[ 1 ] = name2;
   astBegin;
   for( i1 = 0; i1 < 2; i1++ ) {
      for( i2 = 0; i2 < 2; i2++ ) {
         for( inv1 = 0; inv1 < 2; inv1++ ) {
            for( inv2 = 0; inv2 < 2; inv2++ ) {
               sm1 = onestep( names[ i1 ], nargs, args );
               sm2 = onestep( names[ i2 ], nargs, args );
               if( inv1 ) astInvert( sm1 );
               if( inv2 ) astInvert( sm2 );
               cancels = ( ( i1 ^ inv1 ) != ( i2 ^ inv2 ) );
               if( isunit( (AstMapping *) astCmpMap( sm1, sm2, 1, " " ) ) !=
                   cancels || !astOK ) {
                  printf( "%s(%d) %s(%d)\n", names[ i1 ], inv1, names[ i2 ],
                          inv2 );
                  fail( "wrong simplification of a pair" );
               }
            }
         }
      }

/* Two steps within one SlaMap. */
      both = onestep( names[ i1 ], nargs, args );
      astSlaAdd( both, names[ !i1 ], nargs, args );
      if( !isunit( (AstMapping *) both ) ) fail( "pair in one SlaMap" );

/* Any one argument changed. */
      for( i = 0; i < nargs; i++ ) {
         memcpy( other, args, nargs*sizeof( double ) );
         other[ i ] *= 1.001;
         both = onestep( names[ i1 ], nargs, args );
         astSlaAdd( both, names[ !i1 ], nargs, other );
         if( isunit( (AstMapping *) both ) || !astOK ) {
            fail( "pair with a changed argument cancels" );
         }
      }
   }
   astEnd;
}

/* The arguments survive a dump, a copy and simplification of the steps
   around them. */
static void test_arguments( void ) {
   AstSlaMap *hs, *loaded, *longer;
   AstMapping *simple;
   double args[ 8 ];
   double ra = 6.21887454102344, dec = -0.0577874888017538;
   double lon, lat, lon2, lat2;
   char *dump;

   astBegin;
   hs = onestep( "HSURF", 8, jupiter );
   dump = astToString( hs );
   loaded = astFromString( dump );
   if( !astOK || !astEqual( hs, loaded ) || !strstr( dump, "Sla1h = " ) ) {
      fail( "dump of HSURF" );
   }
   dump = astFree( dump );

   memcpy( args, jupiter, sizeof( args ) );
   args[ 7 ] += 1.0;
   if( astEqual( hs, onestep( "HSURF", 8, args ) ) ) {
      fail( "SlaMaps differing in the last argument are equal" );
   }

   longer = onestep( "GALEQ", 0, NULL );
   astSlaAdd( longer, "EQGAL", 0, NULL );
   astSlaAdd( longer, "HSURF", 8, jupiter );
   simple = astSimplify( longer );
   astTran2( hs, 1, &ra, &dec, 1, &lon, &lat );
   astTran2( simple, 1, &ra, &dec, 1, &lon2, &lat2 );
   if( !astOK || !astEqual( simple, hs ) || lon != lon2 || lat != lat2 ) {
      fail( "simplification changes the arguments of HSURF" );
   }
   astEnd;
}

static void test_bodysurface( void ) {
   static const double mars[ 2 ] = { 3396190.0, 3376200.0 };

   test_jupiter();
   test_distant( "Mars", 3396190.0, 3376200.0, 3.5E11 );
   test_distant( "Pluto", 1188300.0, 1188300.0, 4.9E12 );
   test_unusable();
   test_absurd();
   test_nonfinite();
   test_graphic();
   test_range();
   test_simplify( "HSURF", "SURFH", 8, jupiter );
   test_simplify( "GRACEN", "CENGRA", 2, mars );
   test_arguments();
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;
   double args[ 1 ];
   double xin[ 1 ] = { 1.0 };
   double yin[ 1 ] = { 0.5 };
   double xout[ 1 ], yout[ 1 ];

   astWatch( status );
   astBegin;

   AstSlaMap *sm = astSlaMap( 0, " " );
   args[ 0 ] = AST__BAD;
   astSlaAdd( sm, "EQECL", 1, args );

   astTran2( sm, 1, xin, yin, 1, xout, yout );

   if( !astOK ) {
      printf( "Error 1: transform with BAD argument raised an AST error\n" );
   } else if( xout[ 0 ] != AST__BAD || yout[ 0 ] != AST__BAD ) {
      printf( "Error 2: got (%.17g,%.17g), expected AST__BAD\n",
              xout[ 0 ], yout[ 0 ] );
      *status = 1;
   }

   astEnd;

/* FK5 to FK4 away from B1950.  ERFA, like the Fortran SLALIB original,
   applies the fictitious proper motion to the Cartesian unit vector, where
   PAL's C version applied it linearly in (RA, Dec).  The two differ most
   for points carried close to a pole: at (0.6, -1.55) and B1980 by 7.1e-10
   radians in RA, and at (1.0, 0.5) by only 1e-14.  At B1950 they agree to
   rounding, and FK4 to FK5 differs only by rounding. */
   if( *status == 0 ) {
      check_fk( "FK54Z", 1980.0, 0.6, -1.55, 0.74967952758676781,
                -1.5538073132385521, 1.0E-12 );
      check_fk( "FK54Z", 1950.0, 1.0, 0.5, 0.98660250110964187,
                0.49734772100081265, 1.0E-14 );
      check_fk( "FK45Z", 1980.0, 1.0, 0.5, 1.0134307040454991,
                0.50259711081913927, 1.0E-14 );
      check_fk( "FK45Z", 1950.0, 1.0, 0.5, 1.0134306526650936,
                0.50259743655625932, 1.0E-14 );
      if( failed ) *status = 1;
   }

/* IAU 2006 precession.  A frame bias of up to 23 mas (1.1e-7 radians) or
   a reversed matrix product (6 mas between 1950 and 2050) would fail
   these by far more than the tolerance. */
   if( *status == 0 ) {
      check_prec( 2000.0, 2000.0, 1.0000000000000002, 0.5000000000000001 );
      check_prec( 2000.0, 2025.0, 1.0067112795780082, 0.5013055113074502 );
      check_prec( 2010.0, 2000.0, 0.9973178941015486, 0.4994739358685401 );
      check_prec( 1950.0, 2050.0, 1.0268929459157925, 0.5051393318180102 );

/* J2000 equatorial to the mean ecliptic of MJD 58849, which precesses
   from J2000 to the epoch of the date. */
      args[ 0 ] = 58849.0;
      check_cvt( "EQECL", 1, args, 1.0, 0.5, 1.0758075590444474,
                 0.14668872937582086, 1.0E-14 );
      if( failed ) *status = 1;
   }

/* Helioprojective-Cartesian to J2000 equatorial, for an observer 21.8
   degrees from the Earth, in J2000 ecliptic coordinates.  The first
   position is on the disc.  A solar pole that moves with the date would
   fail this.  The second is 99 degrees from the Sun, where an error in the
   position angle of the solar pole moves the position by the whole of the
   error. */
   if( *status == 0 ) {
      double hpc[ 4 ] = { 59876.825488222414, 92071721542.688446,
                          15389976737.684130, -5121190016.634470 };
      double hpr[ 4 ] = { 59876.825488222414, -2.0E10, 1.4E11, 1.0E10 };
      check_cvt( "HPCEQ", 4, hpc, 0.0833332746*AST__DD2R,
                 -0.1249996695*AST__DD2R, 3.3130436002044172,
                 -0.016545939097883888, 1.0E-10 );
      check_cvt( "HPCEQ", 4, hpc, 100.0*AST__DD2R, 20.0*AST__DD2R,
                 1.5246768487165669, 0.79764047405220584, 1.0E-9 );

/* Helioprojective-Radial to J2000 equatorial, 90 degrees from the Sun.
   Only the part of an error in the solar pole that is across the line of
   sight to the Sun has any effect.  This observer is 89 degrees from the
   other one, so an error of 0.005 arcseconds in any direction moves one of
   the two positions by at least 1.5E-8 radians in RA or Dec. */
      check_cvt( "HPREQ", 4, hpr, 40.0*AST__DD2R, 0.0, 5.9874682839746889,
                 0.70691911231152416, 1.0E-9 );

/* The same position in Helioprojective-Radial coordinates, by each of the
   two conversions in each direction.  The centre of the disc is at a
   latitude of -90 degrees. */
      astBegin;
      sm = astSlaMap( 0, " " );
      astSlaAdd( sm, "HPCEQ", 4, hpc );
      astSlaAdd( sm, "EQHPR", 4, hpc );
      check_map( "HPC to HPR", sm, 1, 0.0833332746, -0.1249996695,
                 213.69006753, -89.84976904, 1.0E-10 );
      check_map( "Inverse of HPC to HPR", sm, 0, 213.69006753, -89.84976904,
                 0.0833332746, -0.1249996695, 1.0E-10 );

      sm = astSlaMap( 0, " " );
      astSlaAdd( sm, "HPREQ", 4, hpc );
      astSlaAdd( sm, "EQHPC", 4, hpc );
      check_map( "HPR to HPC", sm, 1, 213.69006753, -89.84976904,
                 0.0833332746, -0.1249996695, 1.0E-10 );
      check_map( "Inverse of HPR to HPC", sm, 0, 0.0833332746, -0.1249996695,
                 213.69006753, -89.84976904, 1.0E-10 );

/* A position to the east of the centre of the disc.  The
   Helioprojective-Cartesian longitude is negative, but the
   Helioprojective-Radial longitude is always positive. */
      check_map( "HPR to HPC (east)", sm, 1, 71.56505118, -89.82431846,
                 -0.1666661966, 0.0555553031, 1.0E-10 );
      check_map( "Inverse of HPR to HPC (east)", sm, 0, -0.1666661966,
                 0.0555553031, 71.56505118, -89.82431846, 1.0E-10 );
      sm = astSlaMap( 0, " " );
      astSlaAdd( sm, "HPCEQ", 4, hpc );
      astSlaAdd( sm, "EQHPR", 4, hpc );
      check_map( "Inverse of HPC to HPR (east)", sm, 0, 71.56505118,
                 -89.82431846, -0.1666661966, 0.0555553031, 1.0E-10 );

/* A bad latitude stays bad. */
      sm = astSlaMap( 0, " " );
      astSlaAdd( sm, "HPREQ", 4, hpc );
      check_map( "HPR to J2000 (bad)", sm, 1, 213.69006753, AST__BAD,
                 AST__BAD, AST__BAD, 0.0 );
      check_map( "J2000 to HPR (bad)", sm, 0, 189.823416, AST__BAD,
                 AST__BAD, AST__BAD, 0.0 );
      astEnd;
      if( failed ) *status = 1;
   }

/* Conversions to and from the surface of a body. */
   if( *status == 0 ) {
      test_bodysurface();
      if( failed ) *status = 1;
   }

   if( *status == 0 ) {
      printf( " All SlaMap tests passed\n" );
   } else {
      printf( "SlaMap tests failed\n" );
   }
   return *status;
}
