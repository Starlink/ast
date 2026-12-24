/* ICRS directions converted to positions on a body and back.
   argv: body, epoch (MJD, TDB), ICRS RA and Dec (deg) and distance (m) of its centre; directions on stdin. */
#include <math.h>
#include "common.h"

int main( int c, char **v ) {
   AstSkyFrame *body, *graphic, *sky;
   AstFrameSet *f, *g;
   double x, y, p, q, r, s, gl, gb;

   if( c != 6 ) return 2;
   body = astBodyFrame( "Body=%s,Epoch=MJD %s", v[ 1 ], v[ 2 ] );
   astSet( body, "centre=%s %s %s", v[ 3 ], v[ 4 ], v[ 5 ] );
   sky = astSkyFrame( "System=ICRS,Epoch=MJD %s", v[ 2 ] );
   graphic = astCopy( body );
   astSet( graphic, "LatType=Graphic" );
   f = astConvert( sky, body, " " );
   g = astConvert( body, graphic, " " );
   if( !f || !g ) return 1;
   while( 2 == scanf( "%lf %lf", &x, &y ) ) {
      x *= AST__DD2R;
      y *= AST__DD2R;
      astTran2( f, 1, &x, &y, 1, &p, &q );
      astTran2( f, 1, &p, &q, 0, &r, &s );
      astTran2( g, 1, &p, &q, 1, &gl, &gb );
      if( p == AST__BAD ) printf( "nan nan nan nan nan\n" );
      else printf( "%.12f %.12f %.12f %.12f %.3g\n", p*AST__DR2D, q*AST__DR2D, gl*AST__DR2D, gb*AST__DR2D,
                   hypot( remainder( r - x, 2*M_PI )*cos( y ), s - y )*AST__DR2D*3600 );
   }
   return astOK ? 0 : 1;
}
