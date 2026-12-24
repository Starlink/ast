/*
*  Name:
*     testalign

*  Purpose:
*     Check the Mapping that aligns the pixels of two images.

*  Description:
*     astConvert uses the FITS-WCS headers of two images to find the Mapping
*     from the pixels of one to the pixels of the other. This program checks
*     that a small difference between the reference points of the two images is
*     not lost. It may be many pixels in an image made by very long baseline
*     interferometry.

*  Notes:
*     - This is a native C test with no Fortran original.
*     - Public C API only.
*/

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#include "ast.h"

/* The number of milliarcseconds in a degree. */
#define MAS 3.6E6

#define PI 3.1415926535897932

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

/* Create a FitsChan that holds the header of an image with the given
   projection, reference point (in degrees), pixel size (in degrees) and
   orientation (in degrees). The numbers are written with "digits" significant
   digits. */
static AstFitsChan *header( const char *proj, double ra, double dec,
                            double pixel, double angle, int digits ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   double c = pixel*cos( angle*PI/180.0 ), s = pixel*sin( angle*PI/180.0 );
   put( fc, "CTYPE1  = 'RA---%s'", proj );
   put( fc, "CTYPE2  = 'DEC--%s'", proj );
   put( fc, "CRPIX1  = %.*G", digits, 100.123456789012345 );
   put( fc, "CRPIX2  = %.*G", digits, 100.0 );
   put( fc, "CRVAL1  = %.*G", digits, ra );
   put( fc, "CRVAL2  = %.*G", digits, dec );
   put( fc, "CD1_1   = %.*G", digits, -c );
   put( fc, "CD1_2   = %.*G", digits, s );
   put( fc, "CD2_1   = %.*G", digits, s );
   put( fc, "CD2_2   = %.*G", digits, c );
   put( fc, "RADESYS = 'ICRS'" );
   return fc;
}

/* Return the simplified Mapping from the pixels of one image to the pixels of
   another. */
static AstMapping *align( const char *test, AstFitsChan *fc1,
                          AstFitsChan *fc2 ) {
   astClear( fc1, "Card" );
   astClear( fc2, "Card" );
   AstFrameSet *fs1 = (AstFrameSet *) astRead( fc1 );
   AstFrameSet *fs2 = (AstFrameSet *) astRead( fc2 );
   astInvert( fs1 );
   astInvert( fs2 );
   AstFrameSet *cvt = astConvert( fs1, fs2, " " );
   if( !astOK || !cvt ) {
      astClearStatus;
      fail( test, "the images cannot be aligned" );
      return (AstMapping *) astUnitMap( 2, " " );
   }
   return astSimplify( astGetMapping( cvt, AST__BASE, AST__CURRENT ) );
}

/* Two images that differ only in the position of the reference point. The first
   is moved by a known distance along one axis. */
static void testshift( void ) {
   static const struct { double pixel, shift; } image[] = {
      { 200.0, 1.0 }, { 200.0, 3.0 }, { 200.0, 10.0 }, { 14.0, 3.0 },
      { 0.1, 3.0 }, { 0.1, 0.01 }, { 1.0E-3, 1.0E-2 }, { 1.0E-3, 1.0E-3 } };
   static const double ra = 150.0, dec = 32.0;

   for( int i = 0; i < 16; i++ ) {
      double pixel = image[ i/2 ].pixel, shift = image[ i/2 ].shift;
      double x = 90.0, y = 120.0, xout, yout;
      double dx = 0.0, dy = 0.0;
      char test[ 80 ];

      astBegin;
      snprintf( test, sizeof( test ), "shift of %g mas in %s with pixels of "
                "%g mas", shift, ( i % 2 ) ? "Dec" : "RA", pixel );
      AstFitsChan *fc1 = header( "TAN", ra, dec, pixel/MAS, 0.0, 17 );
      AstFitsChan *fc2;
      if( i % 2 ) {
         fc2 = header( "TAN", ra, dec + shift/MAS, pixel/MAS, 0.0, 17 );
         dy = -shift/pixel;
      } else {
         fc2 = header( "TAN", ra + shift/MAS/cos( dec*PI/180.0 ), dec, pixel/MAS,
                       0.0, 17 );
         dx = shift/pixel;
      }
      astTran2( align( test, fc1, fc2 ), 1, &x, &y, 1, &xout, &yout );

/* The values in the header are accurate to about 1.0E-7 milliarcseconds. */
      double tol = 1.0E-4*shift/pixel + 1.0E-6/pixel;
      if( !( fabs( xout - x - dx ) < tol && fabs( yout - y - dy ) < tol ) ) {
         fail( test, "the shift is (%g,%g) pixels, not (%g,%g)", xout - x,
               yout - y, dx, dy );
      }
      astEnd;
   }
}

int main( void ) {
   int status = 0;
   astWatch( &status );

   testshift();

   if( !astOK ) fail( "testalign", "an AST error was reported" );
   if( failures ) {
      printf( " %d image alignment tests failed\n", failures );
      return 1;
   }
   printf( " All image alignment tests passed\n" );
   return 0;
}
