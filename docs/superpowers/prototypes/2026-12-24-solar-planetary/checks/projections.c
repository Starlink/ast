/* Pixels of a Mars map converted to its own coordinates and to planetocentric ones.
   argv: header; pixels on stdin. */
#include "common.h"

int main( int c, char **v ) {
   double x, y, p, q, r, s;
   AstFrameSet *fs, *cv;
   AstFrame *f;

   if( c != 2 || !( fs = read_header( v[ 1 ] ) ) || !astOK ) return 1;
   f = astGetFrame( fs, AST__CURRENT );
   cv = astConvert( f, astBodyFrame( "Body=Mars,LonDir=East" ), " " );
   if( !astOK || !cv ) return 1;
   printf( "%s/%s/%s\n", astGetC( f, "Class" ), astGetC( f, "Body" ), astGetC( f, "LatType" ) );
   while( 2 == scanf( "%lf %lf", &x, &y ) ) {
      astTran2( fs, 1, &x, &y, 1, &p, &q );
      astTran2( cv, 1, &p, &q, 1, &r, &s );
      printf( "%.12f %.12f %.12f %.12f\n", p*AST__DR2D, q*AST__DR2D, r*AST__DR2D, s*AST__DR2D );
   }
   return astOK ? 0 : 1;
}
