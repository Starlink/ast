/* ICRS directions converted to positions on the Sun and back, as seen from the centre of the Earth.
   argv: epoch (MJD, TDB); directions (deg) on stdin. The first line of output is the direction of the centre of the Sun. */
#include <math.h>
#include "common.h"

int main( int c, char **v ) {
   AstFrameSet *f, *g;
   AstSkyFrame *sky;
   double x = 0, y = 0, p, q, r, s;

   if( c != 2 ) return 2;
   sky = astSkyFrame( "System=ICRS,Epoch=MJD %s", v[ 1 ] );
   f = astConvert( sky, astBodyFrame( "System=Carrington,Epoch=MJD %s", v[ 1 ] ), " " );
   g = astConvert( astSkyFrame( "System=HPC,Epoch=MJD %s", v[ 1 ] ), sky, " " );
   if( !f || !g ) return 1;
   astTran2( g, 1, &x, &y, 1, &p, &q );
   printf( "%.17g %.17g 0\n", p*AST__DR2D, q*AST__DR2D );
   while( 2 == scanf( "%lf %lf", &x, &y ) ) {
      x *= AST__DD2R;
      y *= AST__DD2R;
      astTran2( f, 1, &x, &y, 1, &p, &q );
      astTran2( f, 1, &p, &q, 0, &r, &s );
      if( p == AST__BAD ) printf( "nan nan nan\n" );
      else printf( "%.17g %.17g %.3g\n", p*AST__DR2D, q*AST__DR2D,
                   hypot( remainder( r - x, 2*AST__DPI )*cos( y ), s - y )*AST__DR2D*3600 );
   }
   return astOK ? 0 : 1;
}
