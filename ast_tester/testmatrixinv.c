/*
 *  Name:
 *     testmatrixinv

 *  Purpose:
 *     Test that whether a matrix can be inverted does not depend on the
 *     units of its axes.

 *  Description:
 *     The elements of the matrix in a MatrixMap carry the units of the axes
 *     that it connects. A cube with a pixel of 0.2 arcseconds and a channel
 *     of 0.25 nanometres has elements of order 1.0E-6 (radians) and 2.5E-10
 *     (metres), so its determinant is of order 1.0E-22, yet its inverse is
 *     as well defined as that of the same cube described in nanometres.
 *
 *     These tests check that:
 *
 *     - a FITS header for a rotated cube has an inverse transformation, and
 *       that it recovers the pixel position, whatever the spectral unit;
 *     - so does a header in which the wavelength varies across the image;
 *     - such a cube can be written out as a FITS-WCS header that describes
 *       the same transformation, with any order of the axes, and with more
 *       WCS axes than pixel axes;
 *     - simplifying two MatrixMaps that both have an inverse does not lose
 *       the inverse;
 *     - a matrix whose inputs, rather than outputs, have very different
 *       units has an inverse;
 *     - a singular matrix has no inverse, however large or small its
 *       elements are.
 */
#include "ast.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

/* The greatest acceptable error in a recovered pixel position. */
#define PIXTOL 1.0E-6

/* The greatest acceptable error in a world coordinate found from a header
   that has been written and read back, as a fraction of the range of the
   axis. */
#define WORLDTOL 1.0E-7

/* The most axes in any header used here. */
#define MXAX 4

static int failures = 0;

static void fail( const char *test, const char *message ) {
   fprintf( stderr, "%s: %s\n", test, message );
   failures++;
}

/* Read a FrameSet from a NULL-terminated list of cards. */
static AstFrameSet *readcards( const char *const cards[] ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   for( int i = 0; cards[ i ]; i++ ) astPutFits( fc, cards[ i ], 0 );
   astClear( fc, "Card" );
   return (AstFrameSet *) astRead( fc );
}

/* Check that a Mapping from pixels has an inverse and that it recovers a
   grid of pixel positions. */
static void checkinverse( const char *test, AstMapping *map ) {
   double in[ MXAX ], out[ MXAX ], back[ MXAX ], worst = 0.0;
   char message[ 100 ];
   int nin = astGetI( map, "Nin" );
   int nout = astGetI( map, "Nout" );

   if( !astGetI( map, "TranInverse" ) ) {
      fail( test, "there is no inverse transformation" );
      return;
   }
   for( int k = 0; k < 27; k++ ) {
      in[ 0 ] = 1.0 + 19.5*( k % 3 );
      in[ 1 ] = 1.0 + 9.5*( ( k/3 ) % 3 );
      in[ 2 ] = 1.0 + 49.5*( k/9 );
      in[ 3 ] = 1.0;
      astTranN( map, 1, nin, 1, in, 1, nout, 1, out );
      astTranN( map, 1, nout, 1, out, 0, nin, 1, back );
      for( int i = 0; i < nin; i++ ) {
         double error = fabs( back[ i ] - in[ i ] );
         if( !( error <= worst ) ) worst = error;
      }
   }
   if( !( worst <= PIXTOL ) ) {
      snprintf( message, sizeof( message ), "the inverse is wrong by %g pixels", worst );
      fail( test, message );
   }
}

/* Write a FrameSet as FITS-WCS, read it back, and check that the result
   gives the original world coordinates. Pixel axes that the original does
   not have are given the value 1.0. The difference on each WCS axis is
   compared with the range of values on that axis. */
static void checkwrite( const char *test, AstFrameSet *fs ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   AstFrameSet *fs2;
   double in[ MXAX ], out[ MXAX ], out2[ MXAX ];
   double lo[ MXAX ], hi[ MXAX ], worst[ MXAX ];
   char message[ 100 ];
   int nin = astGetI( fs, "Nin" );
   int nout = astGetI( fs, "Nout" );

   if( astWrite( fc, fs ) != 1 ) {
      fail( test, "the FrameSet could not be written" );
      return;
   }
   astClear( fc, "Card" );
   fs2 = (AstFrameSet *) astRead( fc );
   if( !fs2 || astGetI( fs2, "Nin" ) != nout || astGetI( fs2, "Nout" ) != nout ) {
      fail( test, "the header written cannot be read back" );
      return;
   }
   for( int k = 0; k < 27; k++ ) {
      in[ 0 ] = 1.0 + 19.5*( k % 3 );
      in[ 1 ] = 1.0 + 9.5*( ( k/3 ) % 3 );
      in[ 2 ] = 1.0 + 49.5*( k/9 );
      for( int i = nin; i < MXAX; i++ ) in[ i ] = 1.0;
      astTranN( fs, 1, nin, 1, in, 1, nout, 1, out );
      astTranN( fs2, 1, nout, 1, in, 1, nout, 1, out2 );
      for( int i = 0; i < nout; i++ ) {
         double error = fabs( out2[ i ] - out[ i ] );
         if( k == 0 || out[ i ] < lo[ i ] ) lo[ i ] = out[ i ];
         if( k == 0 || out[ i ] > hi[ i ] ) hi[ i ] = out[ i ];
         if( k == 0 || !( error <= worst[ i ] ) ) worst[ i ] = error;
      }
   }

/* CRPIX is written to the nearest millionth of a pixel, which is less than
   1.0E-7 of the range of any axis used here. */
   for( int i = 0; i < nout; i++ ) {
      if( !( worst[ i ] <= WORLDTOL*( hi[ i ] - lo[ i ] ) ) ) {
         snprintf( message, sizeof( message ), "the header written is wrong "
                   "by %.2g of the range of axis %d",
                   worst[ i ]/( hi[ i ] - lo[ i ] ), i + 1 );
         fail( test, message );
      }
   }
}

/* A cube rotated by 30 degrees on the sky, with square pixels of the given
   size in degrees and the given spectral axis. The spectral axis is FITS
   axis "spec", and the sky axes are the other two. */
static AstFrameSet *cube( double pixel, int spec, const char *ctype,
                          const char *cunit, double crval, double cdelt ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   char card[ 81 ];
   int lon = ( spec == 1 ) ? 2 : 1;
   int lat = ( spec == 3 ) ? 2 : 3;

#define PUT(...) \
   ( snprintf( card, sizeof( card ), __VA_ARGS__ ), astPutFits( fc, card, 0 ) )
   PUT( "CTYPE%d  = 'RA---TAN'", lon );
   PUT( "CTYPE%d  = 'DEC--TAN'", lat );
   PUT( "CTYPE%d  = '%s'", spec, ctype );
   PUT( "CUNIT%d  = 'deg'", lon );
   PUT( "CUNIT%d  = 'deg'", lat );
   PUT( "CUNIT%d  = '%s'", spec, cunit );
   PUT( "CRPIX%d  = 20.5", lon );
   PUT( "CRPIX%d  = 10.5", lat );
   PUT( "CRPIX%d  = 50.0", spec );
   PUT( "CRVAL%d  = 150.125", lon );
   PUT( "CRVAL%d  = 2.2", lat );
   PUT( "CRVAL%d  = %.15G", spec, crval );
   PUT( "CDELT%d  = %.15G", lon, -pixel );
   PUT( "CDELT%d  = %.15G", lat, pixel );
   PUT( "CDELT%d  = %.15G", spec, cdelt );
   PUT( "PC%d_%d   = 0.866025403784439", lon, lon );
   PUT( "PC%d_%d   = -0.5", lon, lat );
   PUT( "PC%d_%d   = 0.5", lat, lon );
   PUT( "PC%d_%d   = 0.866025403784439", lat, lat );
   PUT( "RADESYS = 'ICRS'" );
   PUT( "SPECSYS = 'BARYCENT'" );
   PUT( "DATE-OBS= '2026-01-15T03:00:00'" );
#undef PUT
   astClear( fc, "Card" );
   return (AstFrameSet *) astRead( fc );
}

/* The same cube with its spectral axis in different units. The energies in
   joules are the photon energies of the wavelengths. */
static void testunits( void ) {
   static const struct {
      const char *ctype, *cunit;
      double crval, cdelt;
   } spec[] = { { "WAVE", "m", 6.563E-7, 2.5E-10 },
                { "WAVE", "nm", 656.3, 0.25 },
                { "FREQ", "Hz", 4.5679E+14, -1.74E+11 },
                { "ENER", "J", 3.02675E-19, -1.153E-22 } };
   static const double pixel[] = { 2.778E-4, 5.556E-5, 1.111E-6 };
   char test[ 100 ];

   for( int i = 0; i < 4; i++ ) {
      for( int j = 0; j < 3; j++ ) {
         for( int axis = 1; axis <= 3; axis++ ) {
            astBegin;
            AstFrameSet *fs = cube( pixel[ j ], axis, spec[ i ].ctype,
                                    spec[ i ].cunit, spec[ i ].crval,
                                    spec[ i ].cdelt );
            snprintf( test, sizeof( test ), "%s cube in %s on axis %d, pixel %g deg",
                     spec[ i ].ctype, spec[ i ].cunit, axis, pixel[ j ] );
            checkinverse( test, (AstMapping *) fs );
            checkwrite( test, fs );
            astEnd;
         }
      }
   }
}

/* Headers with more WCS axes than pixel axes. */
static void testextra( void ) {

/* An integral-field image: the wavelength depends on both pixel axes. */
   static const char *const ifu[] = {
      "WCSAXES = 3", "CTYPE1  = 'RA---TAN'", "CTYPE2  = 'DEC--TAN'",
      "CTYPE3  = 'WAVE'", "CUNIT3  = 'm'", "CRPIX1  = 20.5",
      "CRPIX2  = 10.5", "CRVAL1  = 150.125", "CRVAL2  = 2.2",
      "CRVAL3  = 6.563E-7", "CDELT1  = -5.556E-5", "CDELT2  = 5.556E-5",
      "CDELT3  = 2.5E-10", "PC3_1   = 1.0", "PC3_2   = 0.2",
      "RADESYS = 'ICRS'", "SPECSYS = 'BARYCENT'", NULL };

/* A cube with a fourth WCS axis that depends on the third pixel axis, so
   that the missing column of the matrix has to be found from the other
   three. */
   static const char *const four[] = {
      "WCSAXES = 4", "CTYPE1  = 'RA---TAN'", "CTYPE2  = 'DEC--TAN'",
      "CTYPE3  = 'WAVE'", "CTYPE4  = 'OFFSET'", "CUNIT3  = 'm'",
      "CUNIT4  = 'm'", "CRPIX1  = 20.5", "CRPIX2  = 10.5",
      "CRPIX3  = 50.0", "CRVAL1  = 150.125", "CRVAL2  = 2.2",
      "CRVAL3  = 6.563E-7", "CRVAL4  = 0.0", "CDELT1  = -1.111E-6",
      "CDELT2  = 1.111E-6", "CDELT3  = 2.5E-10", "CDELT4  = 1.0E-10",
      "PC4_3   = 1.0", "RADESYS = 'ICRS'", "SPECSYS = 'BARYCENT'", NULL };
   AstFrameSet *fs;

   astBegin;
   fs = readcards( ifu );
   checkinverse( "integral-field image", (AstMapping *) fs );
   checkwrite( "integral-field image", fs );
   fs = readcards( four );
   checkinverse( "cube with four WCS axes", (AstMapping *) fs );
   checkwrite( "cube with four WCS axes", fs );
   astEnd;
}

/* A rotation followed by a scaling into radians and metres. Both have an
   inverse, so the CmpMap does, and so must its simplification. */
static void testsimplify( void ) {
   static const double rot[ 9 ] = { 0.8, -0.6, 0.0, 0.6, 0.8, 0.0,
                                    0.0, 0.0, 1.0 };
   static const double scale[ 3 ] = { -9.7E-7, 9.7E-7, 2.5E-10 };
   AstMatrixMap *m1, *m2;
   AstMapping *map, *simp;

   astBegin;
   m1 = astMatrixMap( 3, 3, 0, rot, " " );
   m2 = astMatrixMap( 3, 3, 1, scale, " " );
   map = (AstMapping *) astCmpMap( m1, m2, 1, " " );
   checkinverse( "rotation and scaling", map );
   simp = astSimplify( map );
   if( !astIsAMatrixMap( simp ) ) {
      fail( "simplified rotation and scaling", "the MatrixMaps did not merge" );
   }
   checkinverse( "simplified rotation and scaling", simp );
   astEnd;
}

/* A matrix from world coordinates to pixels. The columns carry the units,
   and the first row couples a sky axis in radians to an energy in joules. */
static void testcolumns( void ) {
   static const double matrix[ 9 ] = { 1.0E+6, 0.0, 8.7E+21,
                                       0.0, -1.0E+6, 0.0,
                                       2.0E+5, 0.0, 8.7E+21 };
   static const double in[ 3 ] = { 3.0E-6, 2.0E-6, 1.0E-21 };
   double out[ 3 ], back[ 3 ];
   AstMatrixMap *mm;

   astBegin;
   mm = astMatrixMap( 3, 3, 0, matrix, " " );
   if( !astGetI( mm, "TranInverse" ) ) {
      fail( "world to pixel matrix", "there is no inverse transformation" );
   } else {
      astTranN( mm, 1, 3, 1, in, 1, 3, 1, out );
      astTranN( mm, 1, 3, 1, out, 0, 3, 1, back );
      for( int i = 0; i < 3; i++ ) {
         if( !( fabs( back[ i ] - in[ i ] ) <= 1.0E-9*in[ i ] ) ) {
            fail( "world to pixel matrix", "the inverse is wrong" );
         }
      }
   }
   astEnd;
}

/* Matrices that are singular, at several scales. */
static void testsingular( void ) {
   static const double matrix[][ 9 ] = {
      { 1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 1.0, 0.0, 1.0 },
      { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 },
      { 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9 },
      { 1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 4.0, 5.0, 7.0 },
      { 1.0, 0.0, 3.0, 2.0, 0.0, 5.0, 4.0, 0.0, 7.0 } };
   static const double scale[] = { 1.0, 1.0E-3, 1.0E-6, 1.0E-20, 1.0E+20 };
   double scaled[ 9 ];
   char test[ 100 ];

   for( int i = 0; i < 5; i++ ) {
      for( int j = 0; j < 5; j++ ) {
         astBegin;
         for( int k = 0; k < 9; k++ ) scaled[ k ] = matrix[ i ][ k ]*scale[ j ];
         AstMatrixMap *mm = astMatrixMap( 3, 3, 0, scaled, " " );
         if( astGetI( mm, "TranInverse" ) ) {
            snprintf( test, sizeof( test ), "singular matrix %d, scale %g", i + 1, scale[ j ] );
            fail( test, "there is an inverse transformation" );
         }
         astEnd;
      }
   }
}

int main( void ) {
   int status = 0;
   astWatch( &status );

   testunits();
   testextra();
   testsimplify();
   testcolumns();
   testsingular();

   if( !astOK ) {
      fprintf( stderr, "Unexpected AST error %d\n", status );
      failures++;
   }
   if( failures ) {
      fprintf( stderr, "%d matrix inversion tests failed\n", failures );
      return 1;
   }
   puts( "All matrix inversion tests passed" );
   return 0;
}
