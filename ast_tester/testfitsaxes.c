/*
*  Name:
*     testfitsaxes

*  Purpose:
*     Check that a FITS-WCS header gives the right world coordinates,
*     whatever the units of the axes.

*  Description:
*     This program creates FrameSets, writes each one to a FITS-WCS header,
*     reads the header back, and checks that this gives the world coordinates
*     that the original FrameSet gives, at positions spread over the array. It
*     also checks that the world coordinates give the original positions. The
*     cases are:
*
*       - Spectral axes that are linear in the quantity described or in
*         another one, with values that are very small or very large in the
*         units used, a spectral axis that is not quite linear, and spectra
*         in which the number of channels is not known.
*       - Axes on which the change in value from one pixel to the next is not
*         much larger than the rounding error in the value.

*  Notes:
*     - This is a native C test with no Fortran original.
*     - Public C API only.
*/

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ast.h"
#include "transform_oracle.h"

/* The most axes in any FrameSet used here, and the number of positions at
   which each one is checked. */
#define MXAX 4
#define NPOS 24

/* The largest acceptable error in a world coordinate value, as a fraction of
   the range of values in the array. A CRPIX value is written to the nearest
   millionth of a pixel, and most arrays have at least 30 pixels on an axis. */
#define TOL 1.0E-7

/* The largest acceptable error in a pixel position found from the world
   coordinates, in pixels. */
#define PIXTOL 1.0E-4

/* The rounding error allowed in a celestial position, in radians, and in any
   other value, as a fraction of the value. */
#define SKYERR 1.0E-12
#define ROUNDERR 1.0E-14

static int failures = 0;

static void fail( const char *test, const char *fmt, ... )
   __attribute__((format(printf, 2, 3)));
static void put( AstFitsChan *fc, const char *fmt, ... )
   __attribute__((format(printf, 2, 3)));

/* Report a failed test. */
static void fail( const char *test, const char *fmt, ... ) {
   va_list args;
   fprintf( stderr, "%s: ", test );
   va_start( args, fmt );
   vfprintf( stderr, fmt, args );
   va_end( args );
   fputc( '\n', stderr );
   failures++;
}

/* Append a card to a FitsChan. */
static void put( AstFitsChan *fc, const char *fmt, ... ) {
   char card[ 81 ];
   va_list args;
   va_start( args, fmt );
   vsnprintf( card, sizeof( card ), fmt, args );
   va_end( args );
   astPutFits( fc, card, 0 );
}

/* Read a FrameSet from a list of cards that ends with a NULL pointer. */
static AstFrameSet *readcards( const char *const cards[] ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   for( int i = 0; cards[ i ]; i++ ) astPutFits( fc, cards[ i ], 0 );
   astClear( fc, "Card" );
   return (AstFrameSet *) astRead( fc );
}

/* The Mapping from pixel to world coordinates. */
static AstMapping *mapping( AstFrameSet *fs ) {
   return astGetMapping( fs, AST__BASE, AST__CURRENT );
}

/* A FrameSet in which "map" goes from pixel coordinates to "frame". */
static AstFrameSet *frameset( AstMapping *map, AstFrame *frame ) {
   AstFrameSet *fs = astFrameSet( astFrame( astGetI( map, "Nin" ),
                                            "Domain=GRID" ), " " );
   astAddFrame( fs, AST__BASE, map, frame );
   return fs;
}

/* The rounding error to allow in the values on an axis, none of which are
   larger than "value". A velocity is found from the ratio of two frequencies,
   so its error depends on the speed of light. */
static double rounding( AstFrame *frame, int axis, double value ) {
   char attr[ 20 ];
   snprintf( attr, sizeof( attr ), "Domain(%d)", axis );
   const char *domain = astGetC( frame, attr );
   if( !strcmp( domain, "SKY" ) ) return SKYERR;
   if( !strcmp( domain, "SPECTRUM" ) ) {
      snprintf( attr, sizeof( attr ), "Unit(%d)", axis );
      const char *unit = astGetC( frame, attr );
      if( !strcmp( unit, "" ) ) value += 1.0;
      if( !strcmp( unit, "m/s" ) ) value += 3.0E8;
      if( !strcmp( unit, "km/s" ) ) value += 3.0E5;
   }
   return ROUNDERR*value;
}

/* Write a FrameSet that describes an array with the given dimensions to a
   FITS-WCS header. A negative dimension is not included in the header, so that
   the length of the axis is not known. Return NULL if the FrameSet is not
   written. */
static AstFitsChan *writeheader( const char *test, AstFrameSet *fs,
                                 const int dim[], int table ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,TabOK=%d",
                                  table );
   int nin = astGetI( fs, "Nin" );
   for( int i = 0; i < nin; i++ ) {
      if( dim[ i ] > 0 ) put( fc, "NAXIS%d  = %d", i + 1, dim[ i ] );
   }
   int nwrite = astWrite( fc, fs );
   if( !astOK ) {
      astClearStatus;
      fail( test, "astWrite reported an error" );
      return NULL;
   }
   return nwrite ? fc : NULL;
}

/* Check that the algorithm code in every CTYPE keyword is one that the
   FITS-WCS standard defines. In a code such as "-F2W", the two letters must be
   different. */
static void checkcodes( const char *test, AstFitsChan *fc, int nax ) {
   char keyword[ 20 ], *value;
   for( int i = 1; i <= nax; i++ ) {
      snprintf( keyword, sizeof( keyword ), "CTYPE%d", i );
      if( !astGetFitsS( fc, keyword, &value ) ) {
         fail( test, "there is no %s keyword", keyword );
      } else if( strlen( value ) == 8 && value[ 6 ] == '2' &&
                 value[ 5 ] == value[ 7 ] ) {
         fail( test, "%s has the value '%s'", keyword, value );
      }
   }
}

/* Write a FrameSet that describes an array with the given dimensions to a
   FITS-WCS header, read it back, and check that it gives the original world
   coordinates, and that they give the original pixel positions. The header may
   have the axes in a different order. A look-up table is only used if "table"
   is non-zero. The largest acceptable error in a world coordinate is "tol"
   times the range of values on the axis, and in a pixel position it is
   "pixtol". */
static void checkwrite( const char *test, AstFrameSet *fs, const int dim[],
                        int table, double tol, double pixtol ) {
   double in[ MXAX ][ NPOS ], world[ MXAX ][ NPOS ];
   double want[ MXAX ][ NPOS ], got[ MXAX ][ NPOS ], pixel[ MXAX ][ NPOS ];
   double lo[ MXAX ], hi[ MXAX ], *ptr[ MXAX ];
   int nin = astGetI( fs, "Nin" );
   int nout = astGetI( fs, "Nout" );

   int nfail = failures;
   AstFitsChan *fc = writeheader( test, fs, dim, table );
   if( !fc ) {
      if( failures == nfail ) fail( test, "the FrameSet was not written" );
      return;
   }

/* Read the header, together with any tables. Reading removes the cards. */
   checkcodes( test, fc, nout );
   AstKeyMap *tables = table ? astGetTables( fc ) : NULL;
   if( tables ) astPutTables( fc, tables );
   astClear( fc, "Card" );
   AstFrameSet *fs2 = (AstFrameSet *) astRead( fc );
   if( !astOK || !fs2 || astGetI( fs2, "Nin" ) != nout ||
       astGetI( fs2, "Nout" ) != nout ) {
      astClearStatus;
      fail( test, "the header written cannot be read back" );
      return;
   }

/* Find the original world coordinates at a set of positions, and put them
   into the coordinate system and axis order that the header describes. */
   for( int i = 0; i < nout; i++ ) {
      lo[ i ] = 1.0;
      hi[ i ] = ( i < nin ) ? abs( dim[ i ] ) : 1.0;
      ptr[ i ] = in[ i ];
   }
   oracle_sample_points( nout, lo, hi, NPOS, ptr );
   astTranN( fs, NPOS, nin, NPOS, in[ 0 ], 1, nout, NPOS, world[ 0 ] );
   AstFrame *frame = astGetFrame( fs2, AST__CURRENT );
   AstFrameSet *cvt = astConvert( astGetFrame( fs, AST__CURRENT ), frame,
                                  " " );
   if( !cvt ) {
      fail( test, "the header describes a different coordinate system" );
      return;
   }
   astTranN( cvt, NPOS, nout, NPOS, world[ 0 ], 1, nout, NPOS, want[ 0 ] );

/* Compare them with the world coordinates found from the header, using the
   Mapping as it was read and then after it has been simplified. */
   AstMapping *map = mapping( fs2 );
   for( int simple = 0; simple < 2; simple++ ) {
      const char *form = simple ? " (simplified)" : "";
      if( simple ) map = astSimplify( map );
      astTranN( map, NPOS, nout, NPOS, in[ 0 ], 1, nout, NPOS, got[ 0 ] );
      for( int i = 0; i < nout; i++ ) {
         double worst = 0.0, big = 0.0;
         lo[ i ] = want[ i ][ 0 ];
         hi[ i ] = want[ i ][ 0 ];
         for( int k = 0; k < NPOS; k++ ) {
            double error = fabs( astAxDistance( frame, i + 1, want[ i ][ k ],
                                                got[ i ][ k ] ) );
            if( !( error <= worst ) ) worst = error;
            lo[ i ] = fmin( lo[ i ], want[ i ][ k ] );
            hi[ i ] = fmax( hi[ i ], want[ i ][ k ] );
            big = fmax( big, fabs( want[ i ][ k ] ) );
         }
         if( !( worst <= tol*( hi[ i ] - lo[ i ] ) +
                         rounding( frame, i + 1, big ) ) ) {
            fail( test, "the header%s is wrong by %.2g on axis %d, which has a "
                  "range of %.2g", form, worst, i + 1, hi[ i ] - lo[ i ] );
         }
      }

/* The original world coordinates should give the original pixel positions. */
      if( !astGetI( map, "TranInverse" ) ) {
         fail( test, "the header%s has no inverse", form );
         continue;
      }
      astTranN( map, NPOS, nout, NPOS, want[ 0 ], 0, nout, NPOS, pixel[ 0 ] );
      for( int i = 0; i < nout; i++ ) {
         double worst = 0.0;
         for( int k = 0; k < NPOS; k++ ) {
            double error = fabs( pixel[ i ][ k ] - in[ i ][ k ] );
            if( !( error <= worst ) ) worst = error;
         }
         if( !( worst <= pixtol ) ) {
            fail( test, "the inverse of the header%s is wrong by %.2g pixels on "
                  "axis %d", form, worst, i + 1 );
         }
      }
   }
}

/* A cube with celestial axes, a spectral axis and (if "nax" is 4) an axis for
   the Stokes parameters. If "tilted" is non-zero, the celestial axes are
   rotated and the spectral axis also varies along the first two pixel
   axes. */
static AstFrameSet *cube( int nax, int tilted, const char *ctype,
                          const char *cunit, double crval, double cdelt ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   put( fc, "CTYPE1  = 'RA---TAN'" );
   put( fc, "CTYPE2  = 'DEC--TAN'" );
   put( fc, "CTYPE3  = '%s'", ctype );
   put( fc, "CUNIT3  = '%s'", cunit );
   put( fc, "CRPIX1  = 20.5" );
   put( fc, "CRPIX2  = 15.5" );
   put( fc, "CRPIX3  = 5.0" );
   put( fc, "CRVAL1  = 150.125" );
   put( fc, "CRVAL2  = 32.25" );
   put( fc, "CRVAL3  = %.15G", crval );
   put( fc, "CDELT1  = -5.0E-5" );
   put( fc, "CDELT2  = 5.0E-5" );
   put( fc, "CDELT3  = %.15G", cdelt );
   if( tilted ) {
      put( fc, "PC1_1   = 0.8" );
      put( fc, "PC1_2   = -0.6" );
      put( fc, "PC2_1   = 0.6" );
      put( fc, "PC2_2   = 0.8" );
      put( fc, "PC3_1   = 0.5" );
      put( fc, "PC3_2   = 0.25" );
   }
   if( nax == 4 ) {
      put( fc, "CTYPE4  = 'STOKES'" );
      put( fc, "CRPIX4  = 1.0" );
      put( fc, "CRVAL4  = 1.0" );
      put( fc, "CDELT4  = 1.0" );
   }
   put( fc, "RADESYS = 'ICRS'" );
   put( fc, "SPECSYS = 'BARYCENT'" );
   put( fc, "RESTFRQ = 1.420405752E+09" );
   astClear( fc, "Card" );
   return (AstFrameSet *) astRead( fc );
}

/* Check that a header has the values given by a list of cards. An element of
   the PC matrix may be missing if it has the default value. */
static void checkcards( const char *test, AstFitsChan *fc,
                        const char *const want[] ) {
   for( int i = 0; want[ i ]; i++ ) {
      char name[ 9 ];
      sscanf( want[ i ], "%8s", name );
      astClear( fc, "Card" );
      if( strchr( want[ i ], '\'' ) ) {
         char *text = " ", value[ 70 ] = "", target[ 70 ] = "";
         astGetFitsS( fc, name, &text );
         sscanf( text, "%69s", value );
         sscanf( strchr( want[ i ], '\'' ), "'%69[^ ']", target );
         if( strcmp( value, target ) ) {
            fail( test, "%s is '%s', but should be: %s", name, value, want[ i ] );
         }
      } else {
         double value, target;
         int row, col;
         sscanf( strchr( want[ i ], '=' ) + 1, "%lf", &target );
         if( !astGetFitsF( fc, name, &value ) ) {
            value = AST__BAD;
            if( sscanf( name, "PC%d_%d", &row, &col ) == 2 ) value = ( row == col );
         }
         if( !( fabs( value - target ) <= 1.0E-6*fabs( target ) + 1.0E-12 ) ) {
            fail( test, "%s is %.10G, but should be: %s", name, value, want[ i ] );
         }
      }
   }
}

/* An array in which the change along a world axis from one pixel to the next is
   not much larger than the rounding errors in its values. The other axis has a
   wavelength that is linear in frequency. Both axes vary along both pixel axes,
   and the rounding error in a date is equivalent to about a thousandth of a
   pixel. */
static void testsmall( void ) {
   static const char *const coupled[] = {
      "CTYPE1  = 'WAVE-F2W'", "CTYPE2  = 'MJD     '",
      "CUNIT1  = 'nm      '", "CUNIT2  = 'd       '",
      "CRPIX1  = 32.0", "CRPIX2  = 1.0", "CRVAL1  = 500.0", "CRVAL2  = 60000.0",
      "CDELT1  = 0.5", "CDELT2  = 1.0E-8",
      "PC1_2   = 0.1", "PC2_1   = 0.5", NULL };
   static const char *const wantcoupled[] = {
      "CTYPE1  = 'WAVE-F2W'", "CTYPE2  = 'MJD     '", NULL };
   static const int timedim[] = { 64, 100 };

   astBegin;
   AstFrameSet *fs = readcards( coupled );
   checkwrite( "small-coupled", fs, timedim, 0, 1.0E-4, 0.05 );
   AstFitsChan *fc = writeheader( "small-coupled", fs, timedim, 0 );
   if( fc ) checkcards( "small-coupled", fc, wantcoupled );
   astEnd;
}

/* A quadratic function of one variable. */
static AstMapping *quadratic( double c0, double c1, double c2 ) {
   double coeffs[] = { c0, 1.0, 0.0,
                       c1, 1.0, 1.0,
                       c2, 1.0, 2.0 };
   return (AstMapping *) astPolyMap( 1, 1, 3, coeffs, 0, NULL, "IterInverse=1,"
                                     "NiterInverse=20,TolInverse=1.0E-12" );
}

/* Spectral axes that describe one quantity and are linear in another. Each
   one is checked on its own and in a cube. */
static void testspectra( void ) {
   static const struct {
      const char *system, *unit;
   } spec[ 10 ] = { { "FREQ", "Hz" }, { "ENER", "J" }, { "WAVN", "1/m" },
                    { "WAVE", "m" }, { "AWAV", "m" }, { "VRAD", "m/s" },
                    { "VOPT", "km/s" }, { "ZOPT", " " }, { "BETA", " " },
                    { "VELO", "km/s" } };
   static const char *const linear[ 5 ] = { "FREQ", "WAVE", "AWAV", "VELO",
                                            "LOG" };
   static const double freq[ 3 ] = { 1.42E9, 5.0E14, 1.5E18 };
   static const char *const shape[ 2 ] = { "spectrum", "cube" };
   static const int dim[] = { 40, 30, 100 };
   static const int skyaxes[] = { 1, 2 };
   static const char *fwd[] = { "s=exp(x)" };
   static const char *inv[] = { "x=log(s)" };
   char test[ 100 ];
   int out[ 3 ];

/* The celestial axes. */
   astBegin;
   AstFrameSet *whole = cube( 3, 0, "WAVE", "m", 1.0, 1.0 );
   AstFrame *sky = astPickAxes( astGetFrame( whole, AST__CURRENT ), 2, skyaxes,
                                NULL );
   AstMapping *skymap;
   astMapSplit( mapping( whole ), 2, skyaxes, out, &skymap );

   for( int i = 0; i < 10; i++ ) {
      for( int j = 0; j < 5; j++ ) {
         for( int k = 0; k < 6; k++ ) {
            double f0 = freq[ k/2 ];
            int uselog = !strcmp( linear[ j ], "LOG" );
            const char *system = uselog ? spec[ i ].system : linear[ j ];

/* Conversions between wavelength in air and in vacuum are only defined for
   visible light. A logarithmic axis cannot have negative values. */
            if( k/2 != 1 && ( !strcmp( system, "AWAV" ) ||
                              !strcmp( spec[ i ].system, "AWAV" ) ) ) continue;
            if( uselog && i > 4 ) continue;

/* Create a spectral Frame that describes the linear quantity, and find its
   values at the two ends of the spectrum. The source is at the reference
   position of the celestial axes, if there are any. */
            astBegin;
            AstSpecFrame *frame = astSpecFrame( "System=FREQ,Unit=Hz,"
                                                "StdOfRest=Bary,"
                                                "RestFreq=%.15G Hz", f0 );
            if( k%2 ) astSet( frame, "RefRA=10:00:30,RefDec=32:15:00" );
            AstSpecFrame *linframe = astCopy( frame );
            astSet( linframe, "System=%s", system );
            astClear( linframe, "Unit(1)" );
            double one = 1.0, last = dim[ 2 ];
            double ends[ 2 ] = { 1.001*f0, 1.06*f0 };
            astTran1( astConvert( frame, linframe, " " ), 2, ends, 1, ends );

/* Create the spectrum, then change it to describe the required quantity. */
            if( uselog ) {
               ends[ 0 ] = log( ends[ 0 ] );
               ends[ 1 ] = log( ends[ 1 ] );
            }
            AstMapping *map = (AstMapping *) astWinMap( 1, &one, &last, ends,
                                                        ends + 1, " " );
            if( uselog ) {
               map = (AstMapping *) astCmpMap( map, astMathMap( 1, 1, 1, fwd, 1,
                                                                inv, " " ),
                                               1, " " );
            }
            AstFrameSet *fs = frameset( map, (AstFrame *) linframe );
            astSet( fs, "System=%s", spec[ i ].system );
            astSet( fs, "Unit(1)=%s", spec[ i ].unit );

/* If required, use it as the spectral axis of a cube. */
            if( k%2 ) {
               map = (AstMapping *) astCmpMap( skymap, mapping( fs ), 0, " " );
               fs = frameset( map, (AstFrame *) astCmpFrame( sky,
                                           astGetFrame( fs, AST__CURRENT ),
                                           " " ) );
            }

            snprintf( test, sizeof( test ), "%s-%s-%s-%.0EHz", shape[ k%2 ],
                      spec[ i ].system, linear[ j ], f0 );
            checkwrite( test, fs, ( k%2 ) ? dim : dim + 2, 0, TOL, PIXTOL );
            astEnd;
         }
      }
   }

/* A wavelength scale that departs from a straight line by a twentieth of a
   pixel is close enough to be written as linear. The header should still give
   the rest frame. */
   AstFrame *topo = (AstFrame *) astSpecFrame( "System=WAVE,Unit=nm,"
                                               "StdOfRest=Topo" );
   AstFrameSet *fs = frameset( quadratic( 500.0, 0.5, 1.0E-5 ), topo );
   checkwrite( "almost-linear", fs, dim + 2, 0, 1.0E-3, 0.1 );

/* The echo of a planetary radar. The range of frequencies is so small that
   the rounding errors in them are significant compared with the largest
   departure from a straight line that is usually allowed. The header should
   still use the original units. */
   static const double first = 1.0, last = 100.0;
   static const double lowfreq = 2.38E9, highfreq = 2.38E9 + 0.99;
   static const char *const radar[] = { "CTYPE1  = 'FREQ    '",
                                        "CUNIT1  = 'Hz      '",
                                        "SPECSYS = 'TOPOCENT'", NULL };
   topo = (AstFrame *) astSpecFrame( "System=FREQ,Unit=Hz,StdOfRest=Topo" );
   fs = frameset( (AstMapping *) astWinMap( 1, &first, &last, &lowfreq,
                                            &highfreq, " " ), topo );
   checkwrite( "narrow-spectrum", fs, dim + 2, 0, TOL, 1.0E-3 );
   AstFitsChan *fc = writeheader( "narrow-spectrum", fs, dim + 2, 0 );
   if( fc ) checkcards( "narrow-spectrum", fc, radar );

/* Radio spectra in which the frequency decreases from 1.4 GHz in steps of 10
   MHz. There are 100 channels, but if this is not known when the header is
   written then a larger number is assumed, and the frequency is not positive in
   some of those. The wavelength is infinite in one of them, and a velocity
   does not depend on the sign of the frequency. */
   static const int unknown[] = { -100 };
   static const double startfreq = 1.4E9, endfreq = 1.4E9 - 99.0E7;
   static const char *const widesys[] = { "WAVE", "VELO", "VOPT", "BETA" };
   for( int i = 0; i < 4; i++ ) {
      fs = frameset( (AstMapping *) astWinMap( 1, &first, &last, &startfreq,
                                               &endfreq, " " ),
                     (AstFrame *) astSpecFrame( "System=FREQ,Unit=Hz,"
                                                "StdOfRest=Topo,"
                                                "RestFreq=1.42E9 Hz" ) );
      astSet( fs, "System=%s", widesys[ i ] );
      snprintf( test, sizeof( test ), "wide-spectrum-%s", widesys[ i ] );
      checkwrite( test, fs, unknown, 0, TOL, PIXTOL );
   }

/* The same for cubes of unknown size, in which the spectral value changes along
   every pixel axis. */
   static const int smallcube[] = { -40, -30, -20 };
   for( int i = 0; i < 2; i++ ) {
      const char *ctype = i ? "FREQ-W2F" : "WAVE-F2W";
      fs = i ? cube( 3, 1, ctype, "Hz", 4.57E14, 4.0E12 )
             : cube( 3, 1, ctype, "m", 6.563E-7, 5.0E-9 );
      snprintf( test, sizeof( test ), "wide-cube-%s", ctype );
      checkwrite( test, fs, smallcube, 0, TOL, PIXTOL );
   }

/* The velocities in this cube differ by less than a millimetre per second, so
   the effect of rounding errors is not negligible. The header should not say
   that the velocity, which is linear in frequency, is related to frequency by
   a non-linear algorithm. */
   static const int shortcube[] = { 40, 30, 20 };
   static const char *const linvel[] = { "CTYPE3  = 'VRAD    '", NULL };
   fs = cube( 3, 1, "VRAD", "m/s", 1.5E6, 2.0E-6 );
   fc = writeheader( "tiny-velocity", fs, shortcube, 0 );
   if( fc ) checkcards( "tiny-velocity", fc, linvel );

/* The header of a cube with a single channel should still say that the
   wavelength is linear in frequency. */
   static const int onechan[] = { 40, 30, 1 };
   static const char *const f2w[] = { "CTYPE3  = 'WAVE-F2W'", NULL };
   fs = cube( 3, 0, "WAVE-F2W", "m", 6.563E-7, 2.5E-10 );
   checkwrite( "one-channel", fs, onechan, 0, TOL, PIXTOL );
   fc = writeheader( "one-channel", fs, onechan, 0 );
   if( fc ) checkcards( "one-channel", fc, f2w );
   astEnd;
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );

   testsmall();
   testspectra();

   if( !astOK ) fail( "testfitsaxes", "an AST error was reported" );
   if( failures ) {
      printf( " %d FITS axis tests failed\n", failures );
      return 1;
   }
   printf( " All FITS axis tests passed\n" );
   return 0;
}
