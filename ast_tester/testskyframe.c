/*
 *  Test the SkyFrame class.
 *  Converted from the Fortran test testskyframe.f.
 *  The Fortran original has no equivalent of test_template, test_order,
 *  test_site, test_axnorm, test_offset2 or test_angle.
 */
#include "ast.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

static void stopit( int *status, const char *text ) {
   if( *status != 0 ) return;
   *status = 1;
   printf( "%s\n", text );
}

/* Get the SkyFrame that provides two axes of a CmpFrame. */
static AstFrame *sky_part( AstFrame *frm, int axis ) {
   int axes[ 2 ];
   axes[ 0 ] = axis;
   axes[ 1 ] = axis + 1;
   return astPickAxes( frm, 2, axes, NULL );
}

/* Using a SkyFrame as a template must not give it an AlignSystem value, nor
   change one that it has. The SkyFrame is inside a CmpFrame, with its axes in
   a different place from those of the target, so that it is also compared
   with axes that are not sky axes. */
static void test_template( int *status ) {
   AstFrame *spec;
   AstFrame *target;
   AstFrame *template;
   AstFrameSet *fs;
   AstSkyFrame *sky1;
   AstSkyFrame *sky2;
   int i;
   int isset;

   if( *status != 0 ) return;
   astBegin;

   spec = (AstFrame *) astSpecFrame( " " );
   for( i = 0; i < 4; i++ ) {
      isset = i/2;
      sky1 = astSkyFrame( "System=ICRS,Epoch=2015.0" );
      sky2 = astSkyFrame( "System=ICRS,Epoch=2016.0" );
      if( isset ) astSet( sky2, "AlignSystem=GALACTIC" );
      target = (AstFrame *) astCmpFrame( sky1, spec, " " );
      template = (AstFrame *) astCmpFrame( spec, sky2, " " );
      fs = ( i%2 ) ? astConvert( target, template, " " ) :
                     astFindFrame( target, template, " " );

/* Stop at the first failure, since "stopit" sets the AST error status. */
      if( !fs ) {
         stopit( status, "Error T0" );
      } else if( astTest( sky2, "AlignSystem" ) != isset ) {
         stopit( status, "Error T1" );
      } else if( astTest( sky_part( template, 2 ), "AlignSystem" ) !=
                 isset ) {
         stopit( status, "Error T2" );
      } else if( astTest( sky_part( astGetFrame( fs, AST__CURRENT ), 2 ),
                          "AlignSystem" ) != isset ) {
         stopit( status, "Error T3" );
      } else if( astTest( sky1, "AlignSystem" ) ) {
         stopit( status, "Error T4" );
      } else if( strcmp( astGetC( sky2, "AlignSystem" ),
                         isset ? "GALACTIC" : "ICRS" ) ) {
         stopit( status, "Error T5" );
      } else if( !astTest( sky2, "System" ) ) {
         stopit( status, "Error T6" );
      }
      if( *status != 0 ) break;
   }
   astEnd;
}

/* The conversion between two SkyFrames must not depend on whether they are
   inside CmpFrames, nor on the order of the axes in those CmpFrames. */
static void test_order( int *status ) {
   static const char *aligns[ 2 ] = { "GALACTIC", "AZEL" };
   AstFrame *spec;
   AstFrame *from;
   AstFrame *to;
   AstFrameSet *fs;
   AstSkyFrame *sky1;
   AstSkyFrame *sky2;
   double in[ 3 ];
   double out[ 3 ];
   double sky[ 2 ];
   int first;
   int i;

   if( *status != 0 ) return;
   astBegin;

   spec = (AstFrame *) astSpecFrame( "System=WAVE,Unit=Angstrom" );
   in[ 0 ] = 1.0;
   in[ 1 ] = 0.5;
   in[ 2 ] = 5000.0;
   for( i = 0; i < 4 && *status == 0; i++ ) {
      sky1 = astSkyFrame( "System=AZEL,Epoch=2015.0,ObsLon=10,ObsLat=50" );
      astSetC( sky1, "AlignSystem", aligns[ i/2 ] );
      sky2 = astSkyFrame( "System=GALACTIC,ObsLon=30,ObsLat=20" );
      fs = astConvert( sky1, sky2, " " );
      sky[ 0 ] = AST__BAD;
      sky[ 1 ] = AST__BAD;
      if( fs ) astTranN( fs, 1, 2, 1, in, 1, 2, 1, sky );

/* The index of the first sky axis in the second CmpFrame. */
      first = i%2;
      from = (AstFrame *) astCmpFrame( sky1, spec, " " );
      to = (AstFrame *) ( first ? astCmpFrame( spec, sky2, " " )
                                : astCmpFrame( sky2, spec, " " ) );
      fs = astConvert( from, to, " " );
      out[ 0 ] = AST__BAD;
      out[ 1 ] = AST__BAD;
      out[ 2 ] = AST__BAD;
      if( fs ) astTranN( fs, 1, 3, 1, in, 1, 3, 1, out );

      if( sky[ 0 ] == AST__BAD || out[ first ] == AST__BAD ) {
         stopit( status, "Error O0" );
      } else if( astDistance( sky2, sky, out + first ) > 1.0E-9 ) {
         stopit( status, "Error O1" );
      } else if( out[ first ? 0 : 2 ] != 5000.0 ) {
         stopit( status, "Error O2" );
      }
   }
   astEnd;
}

/* Find the position in the second of two SkyFrames, given by their attribute
   settings, that corresponds to a fixed position in the first. Returns one if
   the conversion is a UnitMap, zero if it is another Mapping, and minus one
   if there is no conversion. The position is in radians. */
static int convert( const char *from, const char *to, double out[ 2 ] ) {
   const double in[ 2 ] = { 60.0*AST__DD2R, 70.0*AST__DD2R };
   AstFrameSet *fs = astConvert( astSkyFrame( "%s", from ),
                                 astSkyFrame( "%s", to ), " " );

   out[ 0 ] = AST__BAD;
   out[ 1 ] = AST__BAD;
   if( !fs ) return -1;
   astTranN( fs, 1, 2, 1, in, 1, 2, 1, out );
   return astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) );
}

/* Is the distance on the sky between two positions less than a limit in
   radians? */
static int close_to( const double a[ 2 ], const double b[ 2 ], double tol ) {
   return a[ 0 ] != AST__BAD && b[ 0 ] != AST__BAD &&
          astDistance( astSkyFrame( " " ), a, b ) < tol;
}

/* The azimuth and elevation of a position depend on the site of the observer,
   so conversion between two sites changes them even if the Epochs are the
   same. No other system depends on the site. */
static void test_site( int *status ) {
#define DATE "Epoch=J2022.8"
#define MAUNAKEA "ObsLon=-155.4681,ObsLat=19.8208"
#define PACHON "ObsLon=-70.7366,ObsLat=-30.2407"

/* Pairs of SkyFrames for which conversion is a UnitMap. */
   static const char *unit[][ 2 ] = {

/* The same site. */
      { "System=AZEL," DATE "," MAUNAKEA, "System=AZEL," DATE "," MAUNAKEA },

/* A SkyFrame with no site is taken to be at the site of the other. */
      { "System=AZEL," DATE "," MAUNAKEA, "System=AZEL," DATE },
      { "System=AZEL," DATE, "System=AZEL," DATE "," MAUNAKEA },
      { "System=AZEL," DATE, "System=AZEL," DATE },

/* A difference in height changes the direction by much less than SkyTol. */
      { "System=AZEL," DATE "," MAUNAKEA,
        "System=AZEL," DATE "," MAUNAKEA ",ObsAlt=4200" },

/* Alignment in AZEL matches equal azimuth and elevation. */
      { "System=AZEL,AlignSystem=AZEL," DATE "," MAUNAKEA,
        "System=AZEL,AlignSystem=AZEL," DATE "," PACHON },

/* Systems that do not depend on the site. */
      { "System=ICRS," DATE "," MAUNAKEA, "System=ICRS," DATE "," PACHON },
      { "System=GAPPT," DATE "," MAUNAKEA, "System=GAPPT," DATE "," PACHON },
      { "System=GALACTIC," DATE "," MAUNAKEA,
        "System=GALACTIC," DATE "," PACHON }
   };

/* The azimuth and elevation at the second site, in radians, found using
   astropy. The second pair is for a site with the latitude of the first. */
   const double expected[ 2 ] = { 307.0763*AST__DD2R, 4.5218*AST__DD2R };
   const double partial[ 2 ] = { 292.2954*AST__DD2R, 30.4645*AST__DD2R };
   const double in[ 2 ] = { 60.0*AST__DD2R, 70.0*AST__DD2R };
   AstFrameSet *fs;
   AstMapping *route;
   AstSkyFrame *azel1;
   AstSkyFrame *azel2;
   AstSkyFrame *icrs;
   char text[ 40 ];
   double back[ 2 ];
   double out[ 2 ];
   double want[ 2 ];
   int i;

   if( *status != 0 ) return;
   astBegin;

   azel1 = astSkyFrame( "System=AZEL," DATE "," MAUNAKEA );
   azel2 = astSkyFrame( "System=AZEL," DATE "," PACHON );
   icrs = astSkyFrame( "System=ICRS," DATE );

/* Conversion between the sites gives the expected position, in agreement
   with conversion by way of ICRS, and can be inverted. */
   route = (AstMapping *) astCmpMap( astConvert( azel1, icrs, " " ),
                                     astConvert( icrs, azel2, " " ), 1, " " );
   astTranN( route, 1, 2, 1, in, 1, 2, 1, want );
   fs = astConvert( azel1, azel2, " " );
   astTranN( fs, 1, 2, 1, in, 1, 2, 1, out );
   astTranN( fs, 1, 2, 1, out, 0, 2, 1, back );
   if( !close_to( out, expected, 2.0E-6 ) ) {
      stopit( status, "Error S0" );
   } else if( !close_to( out, want, 1.0E-10 ) ) {
      stopit( status, "Error S1" );
   } else if( !close_to( back, in, 1.0E-10 ) ) {
      stopit( status, "Error S2" );
   } else if( astEqual( azel1, azel2 ) ) {
      stopit( status, "Error S3" );
   }

/* It makes no difference if AlignSystem is set to its default, or to any
   other system than AZEL. */
   if( *status == 0 ) {
      if( convert( "System=AZEL,AlignSystem=ICRS," DATE "," MAUNAKEA,
                   "System=AZEL,AlignSystem=ICRS," DATE "," PACHON, out ) ||
          !close_to( out, want, 1.0E-10 ) ) {
         stopit( status, "Error S4" );
      } else if( convert( "System=AZEL,AlignSystem=GALACTIC," DATE "," MAUNAKEA,
                          "System=AZEL,AlignSystem=GALACTIC," DATE "," PACHON,
                          out ) || !close_to( out, want, 1.0E-10 ) ) {
         stopit( status, "Error S5" );
      }
   }

   for( i = 0; i < (int)( sizeof( unit )/sizeof( *unit ) ) && *status == 0;
        i++ ) {
      if( convert( unit[ i ][ 0 ], unit[ i ][ 1 ], out ) != 1 ) {
         snprintf( text, sizeof( text ), "Error S6 (pair %d)", i );
         stopit( status, text );
      }
   }

/* With a small enough SkyTol the height matters, but only just. */
   if( *status == 0 ) {
      if( convert( "System=AZEL,SkyTol=1E-6," DATE "," MAUNAKEA,
                   "System=AZEL,SkyTol=1E-6," DATE "," MAUNAKEA ",ObsAlt=4200",
                   out ) || !close_to( out, in, 2.0E-9 ) ) {
         stopit( status, "Error S7" );
      }
   }

/* A destination that has a longitude but no latitude takes the latitude from
   the source, and the sites are then compared. */
   if( *status == 0 ) {
      if( convert( "System=AZEL,Epoch=2020.5,ObsLon=W155:28:37,"
                   "ObsLat=N19:49:32",
                   "System=AZEL,Epoch=2020.5,ObsLon=W70:24:15", out ) ||
          !close_to( out, partial, 2.0E-6 ) ) {
         stopit( status, "Error S12" );
      }
   }

/* Aligning two other systems in AZEL matches positions that have the same
   azimuth and elevation, each at its own site. */
   if( *status == 0 ) {
      route = (AstMapping *) astCmpMap(
                 astConvert( astSkyFrame( "System=GALACTIC," DATE ), azel1, " " ),
                 astConvert( azel2, icrs, " " ), 1, " " );
      astTranN( route, 1, 2, 1, in, 1, 2, 1, want );
      if( convert( "System=GALACTIC,AlignSystem=AZEL," DATE "," MAUNAKEA,
                   "System=ICRS,AlignSystem=AZEL," DATE "," PACHON, out ) ||
          !close_to( out, want, 1.0E-10 ) ) {
         stopit( status, "Error S8" );
      }
   }

/* If they are aligned in ICRS, the sites make no difference at all. */
   if( *status == 0 ) {
      convert( "System=GALACTIC," DATE, "System=ICRS," DATE, want );
      if( convert( "System=GALACTIC," DATE "," MAUNAKEA,
                   "System=ICRS," DATE "," PACHON, out ) ||
          out[ 0 ] != want[ 0 ] || out[ 1 ] != want[ 1 ] ) {
         stopit( status, "Error S9" );
      }
   }

/* Changing the site through a FrameSet leaves each pixel at the same position
   on the sky. Supplying a site where there was none leaves it at the same
   azimuth and elevation. */
   for( i = 0; i < 2 && *status == 0; i++ ) {
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      astAddFrame( fs, AST__BASE, astUnitMap( 2, " " ),
                   i ? astSkyFrame( "System=AZEL," DATE ) : azel1 );
      astSet( fs, PACHON );
      astTranN( fs, 1, 2, 1, in, 1, 2, 1, out );
      if( !close_to( out, i ? in : expected, 2.0E-6 ) ) {
         stopit( status, i ? "Error S11" : "Error S10" );
      }
   }
   astEnd;
#undef DATE
#undef MAUNAKEA
#undef PACHON
}

/* The text of the errors reported since it was last emptied. */
static char error_text[ 1000 ];

static void save_error( int status_value, const char *message ) {
   size_t used = strlen( error_text );
   (void) status_value;
   snprintf( error_text + used, sizeof( error_text ) - used, "%s\n", message );
}

/* Normalise two values on one axis of a Frame, and compare the results with
   those expected. */
static void check_norm( int *status, const char *what, void *frm, int axis,
                        int oper, double in1, double in2, double want1,
                        double want2 ) {
   double got[ 2 ];

   if( *status != 0 ) return;
   got[ 0 ] = in1;
   got[ 1 ] = in2;
   astAxNorm( frm, axis, oper, 2, got );
   if( *status != 0 || !( fabs( got[ 0 ] - want1 ) <= 1.0E-14 ) ||
       !( fabs( got[ 1 ] - want2 ) <= 1.0E-14 ) ) {
      printf( "astAxNorm: %s, axis %d, oper %d: %.17g and %.17g gave %.17g "
              "and %.17g, not %.17g and %.17g\n", what, axis, oper, in1, in2,
              got[ 0 ], got[ 1 ], want1, want2 );
      stopit( status, "Error N0" );
   }
}

/* Check that astAxNorm reports an error that names the function and a
   class. */
static void check_norm_error( int *status, void *frm, int axis, int oper,
                              int code, const char *text ) {
   double value = -0.5;
   int got;

   if( *status != 0 ) return;
   error_text[ 0 ] = 0;
   astSetPutErr( save_error );
   astAxNorm( frm, axis, oper, 1, &value );
   got = astStatus;
   astClearStatus;
   astSetPutErr( NULL );
   if( got != code || !strstr( error_text, text ) || value != -0.5 ) {
      printf( "astAxNorm: axis %d, oper %d: status %d, value %g\n%s", axis,
              oper, got, value, error_text );
      stopit( status, "Error N1" );
   }
}

/* Normalise values on each axis of a Frame that has a longitude axis, a
   latitude axis and perhaps an axis ("other") of some other sort. */
static void check_sky_norm( int *status, const char *what, void *frm, int lon,
                            int lat, int other ) {
   static const double lats[] = { -1.5, -0.5, 0.0, 0.5, 1.5, 7.0, AST__BAD };
   static const double lons[] = { -0.5, 0.5, 3.0, 4.0, 7.0, -7.0, 100.0, 0.0,
                                  -1.0E-17, AST__DPI, -AST__DPI,
                                  2.0*AST__DPI, AST__BAD };
   const int nlat = sizeof( lats )/sizeof( lats[ 0 ] );
   const int nlon = sizeof( lons )/sizeof( lons[ 0 ] );
   const double twopi = 2.0*AST__DPI;
   double got;
   double value;
   double want[ 3 ];
   int axis;
   int i;
   int j;
   int oper;

   for( oper = 0; oper < 2; oper++ ) {

/* Latitudes. One that is beyond a pole stays there. */
      check_norm( status, what, frm, lat, oper, -0.5, -0.6, -0.5, -0.6 );
      check_norm( status, what, frm, lat, oper, -0.5, 0.6, -0.5, 0.6 );
      check_norm( status, what, frm, lat, oper, twopi - 0.5, 0.5 - twopi,
                  -0.5, 0.5 );
      check_norm( status, what, frm, lat, oper, 2.0, -2.0, 2.0, -2.0 );

/* Bad and very large values are left as they are. */
      check_norm( status, what, frm, lat, oper, AST__BAD, 1.0E7, AST__BAD,
                  1.0E7 );
      check_norm( status, what, frm, lon, oper, AST__BAD, -1.0E7, AST__BAD,
                  -1.0E7 );

/* Values on any other axis never change. */
      if( other ) {
         check_norm( status, what, frm, other, oper, -0.5, 5000.0, -0.5,
                     5000.0 );
      }
   }

/* Longitudes that are close together, in each of the two ranges. */
   check_norm( status, what, frm, lon, 1, twopi - 0.1, 0.2, -0.1, 0.2 );
   check_norm( status, what, frm, lon, 1, -0.1, 0.2, -0.1, 0.2 );
   check_norm( status, what, frm, lon, 1, 3.0, -3.0, 3.0, twopi - 3.0 );

/* With "oper" set to zero, the results are exactly those of astNorm. */
   for( i = 0; i < nlat + nlon && *status == 0; i++ ) {
      axis = ( i < nlat ) ? lat : lon;
      value = ( i < nlat ) ? lats[ i ] : lons[ i - nlat ];
      for( j = 0; j < 3; j++ ) want[ j ] = 0.1;
      want[ axis - 1 ] = value;
      got = value;
      astNorm( frm, want );
      astAxNorm( frm, axis, 0, 1, &got );
      if( got != want[ axis - 1 ] ) {
         printf( "astAxNorm: %s, axis %d: %.17g gave %.17g, not %.17g\n",
                 what, axis, value, got, want[ axis - 1 ] );
         stopit( status, "Error N2" );
      }
   }
}

/* Normalising the values on one axis at a time. */
static void test_axnorm( int *status ) {
   static const char *settings[ 4 ] = { " ", "NegLon=1", "SkyRefIs=Origin",
                                        "SkyRefIs=Origin,NegLon=0" };
   static const int swap[ 2 ] = { 2, 1 };
   static const int cycle[ 3 ] = { 2, 3, 1 };
   AstCmpFrame *cmp;
   AstCmpFrame *deep;
   AstFrame *pixel;
   AstFrame *spec;
   AstFrameSet *fs;
   AstSkyFrame *sky;
   AstSkyFrame *swapped;
   double centre[ 2 ] = { 1.0, -0.5 };
   double radius = 0.1;
   int i;

   if( *status != 0 ) return;
   astBegin;

   spec = (AstFrame *) astSpecFrame( " " );
   pixel = astFrame( 1, " " );
   for( i = 0; i < 4; i++ ) {
      sky = astSkyFrame( "%s", settings[ i ] );
      check_sky_norm( status, settings[ i ], sky, 1, 2, 0 );
      swapped = astCopy( sky );
      astPermAxes( swapped, swap );
      check_sky_norm( status, "swapped axes", swapped, 2, 1, 0 );

/* In a FrameSet and a Region. */
      fs = astFrameSet( pixel, " " );
      astAddFrame( fs, AST__BASE, astPermMap( 1, NULL, 2, NULL, NULL, " " ),
                   sky );
      check_sky_norm( status, "FrameSet", fs, 1, 2, 0 );
      check_sky_norm( status, "Region",
                      astCircle( swapped, 1, centre, &radius, NULL, " " ), 2,
                      1, 0 );

/* In a CmpFrame. The axes of the CmpFrame are then put into the order
   latitude, other, longitude. */
      check_sky_norm( status, "CmpFrame of a FrameSet",
                      astCmpFrame( pixel, fs, " " ), 2, 3, 1 );
      check_sky_norm( status, "second in a CmpFrame",
                      astCmpFrame( spec, swapped, " " ), 3, 2, 1 );
      cmp = astCmpFrame( sky, spec, " " );
      check_sky_norm( status, "first in a CmpFrame", cmp, 1, 2, 3 );
      astPermAxes( cmp, cycle );
      check_sky_norm( status, "CmpFrame with permuted axes", cmp, 3, 1, 2 );

/* In a CmpFrame inside another, both with permuted axes. */
      deep = astCmpFrame( cmp, pixel, " " );
      check_norm( status, "nested", deep, 1, 1, -0.5, -0.6, -0.5, -0.6 );
      check_norm( status, "nested", deep, 4, 1, -0.5, 9.0, -0.5, 9.0 );
      deep = astCmpFrame( astFrame( 0, " " ), cmp, " " );
      astPermAxes( deep, cycle );
      check_sky_norm( status, "nested, with permuted axes", deep, 2, 3, 1 );
   }

/* An IsLatitude value that has been set in the longitude axis makes no
   difference, and is still there afterwards. */
   sky = astSkyFrame( " " );
   astSet( sky, "IsLatitude(1)=1" );
   check_sky_norm( status, "IsLatitude(1)=1", sky, 1, 2, 0 );
   if( *status == 0 && ( !astTest( sky, "IsLatitude(1)" ) ||
                         !astGetI( sky, "IsLatitude(1)" ) ||
                         astTest( sky, "IsLatitude(2)" ) ) ) {
      stopit( status, "Error N3" );
   }

/* A Frame that has only the latitude axis of a SkyFrame. */
   i = 2;
   check_norm( status, "latitude alone", astPickAxes( sky, 1, &i, NULL ), 1, 1,
               -0.5, -0.6, -0.5, -0.6 );

/* An axis or an operation that does not exist. */
   sky = astSkyFrame( " " );
   cmp = astCmpFrame( spec, astCmpFrame( sky, pixel, " " ), " " );
   for( i = -1; i < 4; i += 3 ) {
      check_norm_error( status, sky, 2, i, AST__OPRIN, "astAxNorm(SkyFrame)" );
      check_norm_error( status, cmp, 3, i, AST__OPRIN, "astAxNorm(CmpFrame)" );
      check_norm_error( status, cmp, 1, i, AST__OPRIN, "astAxNorm(CmpFrame)" );
   }
   for( i = 0; i < 2; i++ ) {
      check_norm_error( status, sky, 3*i, 1, AST__AXIIN,
                        "astAxNorm(SkyFrame)" );
      check_norm_error( status, cmp, 5*i, 1, AST__AXIIN,
                        "astAxNorm(CmpFrame)" );
   }

   astEnd;
}

/* Offsets in a SkyFrame that has latitude as its first axis, compared with the
   same offsets in one that has the usual axes. Angles are measured from the
   second axis towards the first, so the sum of the two angles that describe
   any one direction is 90 degrees. */
static void test_offset2( int *status ) {
   static const char *settings[ 2 ] = { "NegLon=0", "NegLon=1" };
   static const double offsets[ 3 ] = { 0.2, -1.0, 2.5 };
   static const int swap[ 2 ] = { 2, 1 };
   const double twopi = 2.0*AST__DPI;
   AstSkyFrame *sky;
   AstSkyFrame *swapped;
   double angle;
   double dir1;
   double dir2;
   double end1[ 2 ];
   double end2[ 2 ];
   double lolim;
   double start1[ 2 ];
   double start2[ 2 ];
   int iang;
   int ilat;
   int ilon;
   int ineg;
   int ioff;

   if( *status != 0 ) return;
   astBegin;
   for( ineg = 0; ineg < 2; ineg++ ) {
      lolim = ineg ? -AST__DPI : 0.0;
      sky = astSkyFrame( "%s", settings[ ineg ] );
      swapped = astCopy( sky );
      astPermAxes( swapped, swap );
      for( ilon = 0; ilon < 360; ilon += 15 ) {
         for( ilat = -80; ilat <= 80; ilat += 20 ) {
            start1[ 0 ] = ilon*AST__DD2R;
            start1[ 1 ] = ilat*AST__DD2R;
            start2[ 0 ] = start1[ 1 ];
            start2[ 1 ] = start1[ 0 ];
            for( iang = 5; iang < 360; iang += 30 ) {
               for( ioff = 0; ioff < 3 && *status == 0; ioff++ ) {
                  angle = iang*AST__DD2R;
                  dir1 = astOffset2( sky, start1, angle, offsets[ ioff ],
                                     end1 );
                  dir2 = astOffset2( swapped, start2, AST__DPIBY2 - angle,
                                     offsets[ ioff ], end2 );

/* The position, which is normalised. */
                  if( *status != 0 ||
                      !( fabs( end2[ 0 ] - end1[ 1 ] ) < 1.0E-12 ) ||
                      !( fabs( remainder( end2[ 1 ] - end1[ 0 ], twopi ) )
                         < 1.0E-12 ) ||
                      end2[ 1 ] < lolim || end2[ 1 ] > lolim + twopi ) {
                     stopit( status, "Error O1" );

/* The direction at the end. */
                  } else if( !( fabs( remainder( dir1 + dir2 - AST__DPIBY2,
                                                 twopi ) ) < 1.0E-12 ) ||
                             dir2 < 0.0 || dir2 > twopi ) {
                     stopit( status, "Error O2" );

/* The distance between the two positions. */
                  } else if( !( fabs( astDistance( swapped, start2, end2 ) -
                                      fabs( offsets[ ioff ] ) )
                                < 1.0E-12 ) ) {
                     stopit( status, "Error O3" );
                  }
                  if( *status != 0 ) {
                     printf( "(%s, from longitude %d, latitude %d by %g at %d "
                             "degrees: %.17g %.17g, direction %.17g; with "
                             "swapped axes %.17g %.17g, direction %.17g)\n",
                             settings[ ineg ], ilon, ilat, offsets[ ioff ],
                             iang, end1[ 0 ], end1[ 1 ], dir1, end2[ 1 ],
                             end2[ 0 ], dir2 );
                  }
               }
            }
         }
      }
   }

/* The end point can replace the starting point. */
   if( *status == 0 ) {
      start2[ 0 ] = -0.5;
      start2[ 1 ] = 2.0;
      (void) astOffset2( swapped, start2, 0.3, 0.2, end2 );
      (void) astOffset2( swapped, start2, 0.3, 0.2, start2 );
      if( start2[ 0 ] != end2[ 0 ] || start2[ 1 ] != end2[ 1 ] ) {
         stopit( status, "Error O4" );
      }
   }
   astEnd;
}

/* Angles in a SkyFrame that has latitude as its first axis, compared with the
   same angles in one that has the usual axes. An angle is positive if the
   rotation is from the second axis to the first, so swapping the axes changes
   its sign. */
static void test_angle( int *status ) {
   static const int swap[ 2 ] = { 2, 1 };
   const double twopi = 2.0*AST__DPI;
   AstSkyFrame *sky;
   AstSkyFrame *swapped;
   double a1[ 2 ];
   double a2[ 2 ];
   double ang1;
   double ang2;
   double b1[ 2 ];
   double b2[ 2 ];
   double c1[ 2 ];
   double c2[ 2 ];
   double end[ 2 ];
   int axis;
   int i;
   int ilat;
   int ilon;

   if( *status != 0 ) return;
   astBegin;
   sky = astSkyFrame( " " );
   swapped = astSkyFrame( " " );
   astPermAxes( swapped, swap );

/* The angle from a line to itself, and from the direction of increasing
   longitude (the second axis) to that of increasing latitude. */
   b2[ 0 ] = 0.0;
   b2[ 1 ] = 1.0;
   a2[ 0 ] = 0.0;
   a2[ 1 ] = 1.1;
   c2[ 0 ] = 0.1;
   c2[ 1 ] = 1.0;
   ang1 = astAngle( swapped, a2, b2, a2 );
   ang2 = astAngle( swapped, a2, b2, c2 );
   if( *status != 0 || !( fabs( ang1 ) < 1.0E-14 ) ||
       !( fabs( ang2 - AST__DPIBY2 ) < 1.0E-14 ) ) {
      printf( "astAngle: %.17g and %.17g\n", ang1, ang2 );
      stopit( status, "Error G1" );
   }

   for( ilon = 0; ilon < 360; ilon += 20 ) {
      for( ilat = -80; ilat <= 80; ilat += 20 ) {
         for( i = 0; i < 36 && *status == 0; i++ ) {
            b1[ 0 ] = ilon*AST__DD2R;
            b1[ 1 ] = ilat*AST__DD2R;
            a1[ 0 ] = b1[ 0 ] + 0.3 + 0.17*i;
            a1[ 1 ] = 1.4*sin( 1.0*i );
            c1[ 0 ] = b1[ 0 ] - 0.2 + 0.29*i;
            c1[ 1 ] = 1.4*cos( 2.0*i );
            a2[ 0 ] = a1[ 1 ];
            a2[ 1 ] = a1[ 0 ];
            b2[ 0 ] = b1[ 1 ];
            b2[ 1 ] = b1[ 0 ];
            c2[ 0 ] = c1[ 1 ];
            c2[ 1 ] = c1[ 0 ];
            ang1 = astAngle( sky, a1, b1, c1 );
            ang2 = astAngle( swapped, a2, b2, c2 );
            if( *status != 0 ||
                !( fabs( remainder( ang1 + ang2, twopi ) ) < 1.0E-12 ) ||
                !( fabs( ang2 ) <= AST__DPI ) ) {
               printf( "astAngle: %.17g, with swapped axes %.17g (%d, %d, "
                       "%d)\n", ang1, ang2, ilon, ilat, i );
               stopit( status, "Error G2" );
            }

/* The angle from each axis to a line. This is found from a position that is
   very close to the start of the line, so it is less precise. */
            for( axis = 1; axis < 3 && *status == 0; axis++ ) {
               ang1 = astAxAngle( sky, b1, c1, axis );
               ang2 = astAxAngle( swapped, b2, c2, 3 - axis );
               if( *status != 0 ||
                   !( fabs( remainder( ang1 + ang2, twopi ) ) < 1.0E-3 ) ) {
                  printf( "astAxAngle: %.17g, with swapped axes %.17g (%d, "
                          "%d, %d, axis %d)\n", ang1, ang2, ilon, ilat, i,
                          axis );
                  stopit( status, "Error G3" );
               }
            }

/* The angle from the second axis is the one that astOffset2 needs to get to
   the other end of the line. */
            if( *status == 0 ) {
               ang2 = astAxAngle( swapped, b2, c2, 2 );
               (void) astOffset2( swapped, b2, ang2,
                                  astDistance( swapped, b2, c2 ), end );
               if( *status != 0 ||
                   !( astDistance( swapped, end, c2 ) < 1.0E-3 ) ) {
                  printf( "astAxAngle: %.17g (%d, %d, %d)\n", ang2, ilon,
                          ilat, i );
                  stopit( status, "Error G4" );
               }
            }
         }
      }
   }
   astEnd;
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;
   AstSkyFrame *sf1, *sf2;
   AstFrameSet *fs;
   double vals[5];

   astWatch( status );

   sf1 = astSkyFrame( "system=fk5,epoch=2015.0" );
   sf2 = astSkyFrame( "system=fk5,epoch=2015.1" );
   fs = astConvert( sf1, sf2, "SKY" );
   if( !fs ) {
      stopit( status, "Error 0" );
   }

   if( fs && !astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 1" );
   }

   if( astGetD( sf1, "SkyTol" ) != 0.001 ) {
      stopit( status, "Error 2" );
   }

   astSetD( sf2, "SkyTol", 1.0e-6 );
   fs = astConvert( sf1, sf2, "SKY" );

   if( fs && astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 3" );
   }

   sf2 = astSkyFrame( "system=fk5,epoch=2016.6" );
   fs = astConvert( sf1, sf2, "SKY" );
   if( fs && astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 4" );
   }

   vals[0] = 6.1;
   vals[1] = 6.15;
   vals[2] = 6.2;
   vals[3] = 6.25;
   vals[4] = 6.3;
   astAxNorm( sf1, 1, 0, 5, vals );
   if( vals[0] != 6.1 ||
       vals[1] != 6.15 ||
       vals[2] != 6.2 ||
       vals[3] != 6.25 ||
       vals[4] != 6.3 - 2*AST__DPI ) {
      stopit( status, "Error 5" );
   }

   astAxNorm( sf1, 1, 1, 5, vals );
   if( fabs( vals[0] - (6.1 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[1] - (6.15 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[2] - (6.2 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[3] - (6.25 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[4] - (6.3 - 2*AST__DPI) ) > 1.0e-10 ) {
      stopit( status, "Error 6" );
   }

   test_template( status );
   test_order( status );
   test_site( status );
   test_axnorm( status );
   test_offset2( status );
   test_angle( status );

   if( *status == 0 ) {
      printf( " All SkyFrame tests passed\n" );
   } else {
      printf( "SkyFrame tests failed\n" );
   }
   return *status;
}
