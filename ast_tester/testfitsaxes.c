/*
*  Name:
*     testfitsaxes

*  Purpose:
*     Check that a FITS-WCS header gives the right world coordinates.

*  Description:
*     This program creates a FrameSet, writes it to a FITS-WCS header, reads
*     the header back, and checks that this gives the world coordinates that
*     the original FrameSet gives, at positions spread over the array. It
*     also checks that the world coordinates give the original positions. The
*     FrameSet describes a spectral axis that is not quite linear.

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

/* A quadratic function of one variable. */
static AstMapping *quadratic( double c0, double c1, double c2 ) {
   double coeffs[] = { c0, 1.0, 0.0,
                       c1, 1.0, 1.0,
                       c2, 1.0, 2.0 };
   return (AstMapping *) astPolyMap( 1, 1, 3, coeffs, 0, NULL, "IterInverse=1,"
                                     "NiterInverse=20,TolInverse=1.0E-12" );
}

/* A wavelength scale that departs from a straight line by a twentieth of a
   pixel is close enough to be written as linear. The header should still give
   the rest frame. */
static void testspectra( void ) {
   static const int dim[] = { 100 };

   astBegin;
   AstFrame *topo = (AstFrame *) astSpecFrame( "System=WAVE,Unit=nm,"
                                               "StdOfRest=Topo" );
   AstFrameSet *fs = frameset( quadratic( 500.0, 0.5, 1.0E-5 ), topo );
   checkwrite( "almost-linear", fs, dim, 0, 1.0E-3, 0.1 );
   astEnd;
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );

   testspectra();

   if( !astOK ) fail( "testfitsaxes", "an AST error was reported" );
   if( failures ) {
      printf( " %d FITS axis tests failed\n", failures );
      return 1;
   }
   printf( " All FITS axis tests passed\n" );
   return 0;
}
