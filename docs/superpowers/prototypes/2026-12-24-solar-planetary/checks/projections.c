/* Pixels of a Mars map converted to its own coordinates, and to planetocentric ones with longitudes to the east.
   argv: header; pixels on stdin. */
#include <math.h>
#include "common.h"

int main( int c, char **v ) {
   double x, y, p, q, r, s;
   AstFrameSet *fs, *cv;
   AstFrame *f;
   AstFitsChan *fc;
   AstKeyMap *km;

   if( c != 2 || !( fc = open_header( v[ 1 ], " " ) ) || !( fs = astRead( fc ) ) ) return 1;
   f = astGetFrame( fs, AST__CURRENT );
   cv = astConvert( f, astBodyFrame( "Body=Mars,LatType=Centric,LonDir=East" ), " " );
   if( !astOK || !cv ) return 1;
   km = astWarnings( fc );
   printf( "%s/%s/%s/%s%s, %d warnings\n", astGetC( f, "Class" ), astGetC( f, "Body" ), astGetC( f, "LatType" ),
           astGetC( f, "LonDir" ), astTest( f, "LonDir" ) ? "" : " by default", km ? astMapSize( km ) : 0 );
   while( 2 == scanf( "%lf %lf", &x, &y ) ) {
      astTran2( fs, 1, &x, &y, 1, &p, &q );
      astTran2( cv, 1, &p, &q, 1, &r, &s );
      if( p == AST__BAD || q == AST__BAD || r == AST__BAD || s == AST__BAD ) printf( "nan nan nan nan\n" );
      else printf( "%.17g %.17g %.17g %.17g\n", p*AST__DR2D, q*AST__DR2D, r*AST__DR2D, s*AST__DR2D );
   }
   return astOK ? 0 : 1;
}
