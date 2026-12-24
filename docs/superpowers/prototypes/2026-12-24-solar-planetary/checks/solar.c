/* Pixel positions of a header converted to HPC, Carrington, Stonyhurst and ICRS.
   argv: header, index of the longitude axis, index of the latitude axis; pixels on stdin. */
#include <math.h>
#include <stdlib.h>
#include "common.h"
#define N 400

int main( int c, char **v ) {
   static double x[ 9 ][ N ], w[ 2 ][ N ], p[ 2 ][ N ], r[ 2 ][ N ];
   const char *names[] = { "HPC", "CR", "HG", "ICRS" };
   const double *in[ 9 ];
   double *out[ 2 ] = { w[ 0 ], w[ 1 ] };
   int n = 0, i, k, nin, ax, ay;
   AstFrameSet *fs, *cv;
   AstFrame *t;

   if( c != 4 ) return 2;
   fs = read_header( v[ 1 ] );
   ax = atoi( v[ 2 ] );
   ay = atoi( v[ 3 ] );
   while( n < N && 2 == scanf( "%lf %lf", p[ 0 ] + n, p[ 1 ] + n ) ) n++;
   if( !astOK || !fs ) return 1;
   nin = astGetI( fs, "Nin" );
   for( k = 0; k < nin; k++ ) {
      in[ k ] = x[ k ];
      for( i = 0; i < n; i++ ) x[ k ][ i ] = ( k == ax ) ? p[ 0 ][ i ] : ( k == ay ) ? p[ 1 ][ i ] : 1.0;
   }

   for( k = 0; k < 4; k++ ) {
      if( k == 0 ) t = (AstFrame *) astSkyFrame( "System=HPC" );
      else if( k == 1 ) t = (AstFrame *) astBodyFrame( " " );
      else if( k == 2 ) t = (AstFrame *) astBodyFrame( "BodySystem=Stonyhurst" );
      else t = (AstFrame *) astSkyFrame( "System=ICRS" );
      astSet( t, "MaxAxes=9" );
      cv = astFindFrame( fs, t, " " );
      if( !cv ) {
         printf( "# no conversion to %s\n", names[ k ] );
         continue;
      }
      astTranP( cv, n, nin, in, 1, 2, out );
      for( i = 0; i < n; i++ ) {
         int bad = ( w[ 0 ][ i ] == AST__BAD );
         printf( "%s %d %.12f %.12f\n", names[ k ], i, bad ? NAN : w[ 0 ][ i ]*AST__DR2D,
                 bad ? NAN : w[ 1 ][ i ]*AST__DR2D );
      }
      if( nin == 2 && astGetI( cv, "TranInverse" ) ) {
         const double *bin[ 2 ] = { w[ 0 ], w[ 1 ] };
         double *bout[ 2 ] = { r[ 0 ], r[ 1 ] };
         double e = 0;
         astTranP( cv, n, 2, bin, 0, 2, bout );
         for( i = 0; i < n; i++ ) {
            if( w[ 0 ][ i ] == AST__BAD ) continue;
            e = ( r[ 0 ][ i ] == AST__BAD ) ? 1e30 : fmax( e, hypot( r[ 0 ][ i ] - x[ 0 ][ i ], r[ 1 ][ i ] - x[ 1 ][ i ] ) );
         }
         printf( "# roundtrip %s %.3g pix\n", names[ k ], e );
      }
   }
   return astOK ? 0 : 1;
}
