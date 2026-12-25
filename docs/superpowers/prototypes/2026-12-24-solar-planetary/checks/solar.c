/* Pixel positions of a header converted to HPC, Carrington, Stonyhurst and ICRS, and the header that AST writes.
   argv: header, index of the longitude axis, index of the latitude axis, two output headers; pixels on stdin.
   The first output holds what AST writes to an empty FitsChan, and the second what it writes to the one that was read. */
#include <math.h>
#include <stdlib.h>
#include "common.h"
#define N 400

/* The names of all the conditions that can give a warning. */
#define ALL "Warnings=BadAlt BadBody BadCel BadCTYPE BadKeyName BadKeyValue BadLat BadMat BadPV BadSunObs BadUnit BadVal " \
            "Distortion NoCTYPE NoEquinox NoLatpole NoLonDir NoLonpole NoMjd-obs NoRadesys Tnx Zpx"

/* Print the warnings from the last read, and return their number. */
static int warnings( AstFitsChan *fc, int print ) {
   AstKeyMap *km = astWarnings( fc );
   const char *text;
   int i, n = km ? astMapSize( km ) : 0;
   for( i = 0; print && i < n; i++ ) {
      if( astMapGet0C( km, astMapKey( km, i ), &text ) ) printf( "# warning %s\n", text );
   }
   return n;
}

int main( int c, char **v ) {
   static double x[ 9 ][ N ], w[ 2 ][ N ], p[ 2 ][ N ], r[ 2 ][ N ];
   const char *names[] = { "HPC", "CR", "HG", "ICRS", "ALT" };
   const double *in[ 9 ];
   double *out[ 2 ] = { w[ 0 ], w[ 1 ] };
   int status = 0, n = 0, i, k, nin, ax, ay, nwarn;
   AstFitsChan *fc, *fc2;
   AstFrameSet *fs, *fs2, *cv;
   AstFrame *t;

   if( c != 6 ) return 2;
   astWatch( &status );
   fc = open_header( v[ 1 ], " " );
   fs = astRead( fc );
   if( !astOK ) {
      astClearStatus;
      fc = open_header( v[ 1 ], "IgnoreBadAlt=1" );
      fs = astRead( fc );
      printf( "# read an error, but %s with IgnoreBadAlt=1\n", ( astOK && fs ) ? "read" : "not read either" );
   }
   if( !astOK || !fs ) return 1;
   nwarn = warnings( fc, 1 );
   fc2 = open_header( v[ 1 ], ALL );
   astSetI( fc2, "IgnoreBadAlt", astGetI( fc, "IgnoreBadAlt" ) );
   fs2 = astRead( fc2 );
   if( !astOK || !fs2 ) return 1;
   printf( "# read class %s, system %s, %d warnings, and %d of all kinds with %s FrameSet\n",
           astGetC( astGetFrame( fs, AST__CURRENT ), "Class" ), astGetC( fs, "System" ), nwarn, warnings( fc2, 0 ),
           astEqual( fs, fs2 ) ? "the same" : "ANOTHER" );

   ax = atoi( v[ 2 ] );
   ay = atoi( v[ 3 ] );
   if( ax < 0 ) return 0;
   while( n < N && 2 == scanf( "%lf %lf", p[ 0 ] + n, p[ 1 ] + n ) ) n++;
   nin = astGetI( fs, "Nin" );
   for( k = 0; k < nin; k++ ) {
      in[ k ] = x[ k ];
      for( i = 0; i < n; i++ ) x[ k ][ i ] = ( k == ax ) ? p[ 0 ][ i ] : ( k == ay ) ? p[ 1 ][ i ] : 1.0;
   }

   for( k = 0; k < 5; k++ ) {
      fs2 = astCopy( fs );

/* The last conversion starts from the alternate description "A" of the header, if there is one. */
      if( k == 4 ) {
         for( i = astGetI( fs, "Nframe" ); i > 0; i-- ) {
            if( !strcmp( astGetC( astGetFrame( fs, i ), "Ident" ), "A" ) ) break;
         }
         if( !i ) continue;
         astSetI( fs2, "Current", i );
      }
      if( k == 0 ) t = (AstFrame *) astSkyFrame( "System=HPC" );
      else if( k == 1 ) t = (AstFrame *) astBodyFrame( "System=Carrington" );
      else if( k == 2 ) t = (AstFrame *) astBodyFrame( "System=Stonyhurst" );
      else t = (AstFrame *) astSkyFrame( "System=ICRS" );
      astSet( t, "MaxAxes=9" );
      cv = astFindFrame( fs2, t, " " );
      if( !cv ) {
         printf( "# no conversion to %s\n", names[ k ] );
         continue;
      }
      astTranP( cv, n, nin, in, 1, 2, out );
      for( i = 0; i < n; i++ ) {
         int bad = ( w[ 0 ][ i ] == AST__BAD || w[ 1 ][ i ] == AST__BAD );
         printf( "%s %d %.17g %.17g\n", names[ k ], i, bad ? NAN : w[ 0 ][ i ]*AST__DR2D,
                 bad ? NAN : w[ 1 ][ i ]*AST__DR2D );
      }
      if( nin == 2 && k < 4 && astGetI( cv, "TranInverse" ) ) {
         const double *bin[ 2 ] = { w[ 0 ], w[ 1 ] };
         double *bout[ 2 ] = { r[ 0 ], r[ 1 ] };
         double e = 0;
         int ngood = 0;
         astTranP( cv, n, 2, bin, 0, 2, bout );
         for( i = 0; i < n; i++ ) {
            if( w[ 0 ][ i ] == AST__BAD ) continue;
            ngood++;
            e = fmax( e, ( r[ 0 ][ i ] == AST__BAD ) ? 1e30 : hypot( r[ 0 ][ i ] - x[ 0 ][ i ], r[ 1 ][ i ] - x[ 1 ][ i ] ) );
         }
         printf( "# roundtrip %s %.3g %d\n", names[ k ], e, ngood );
      }
   }

   printf( "# written %d", write_header( astFitsChan( NULL, NULL, " " ), fs, v[ 4 ] ) );
   printf( " %d\n", write_header( fc, fs, v[ 5 ] ) );
   return astOK ? 0 : 1;
}
