/* Conversions between observers, bodies and compound Frames. argv: headerA headerB; pixels of A on stdin. */
#include <math.h>
#include "common.h"

static const char *kind( AstFrame *a, AstFrame *b ) {
   AstFrameSet *f = astConvert( a, b, " " );
   return f ? astGetC( astSimplify( astGetMapping( f, AST__BASE, AST__CURRENT ) ), "Class" ) : "no conversion";
}

int main( int c, char **v ) {
   AstFrameSet *a = read_header( v[ 1 ] ), *b = read_header( v[ 2 ] ), *direct, *ab, *bb;
   AstFrame *fa = astGetFrame( a, AST__CURRENT ), *fb = astGetFrame( b, AST__CURRENT );
   AstBodyFrame *car = astBodyFrame( " " ), *mars = astBodyFrame( "Body=Mars" ), *moon = astBodyFrame( "Body=Moon" );
   AstBodyFrame *graphic = astBodyFrame( "Body=Mars,LatType=Graphic" );
   AstSkyFrame *gal = astSkyFrame( "System=Galactic" );
   AstSpecFrame *wave = astSpecFrame( "System=AWAV,Unit=nm" );
   AstCmpFrame *cube, *bodycube;
   AstFrameSet *there, *back, *cc;
   AstMapping *rt;
   double x, y, p, q, r, s, t, w;
   (void) c;
   direct = astConvert( fa, fb, " " );
   ab = astConvert( fa, car, " " );
   bb = astConvert( astGetFrame( ab, AST__CURRENT ), fb, " " );
   while( 2 == scanf( "%lf %lf", &x, &y ) ) {
      astTran2( a, 1, &x, &y, 1, &p, &q );
      astTran2( direct, 1, &p, &q, 1, &r, &s );
      astTran2( ab, 1, &p, &q, 1, &t, &w );
      astTran2( bb, 1, &t, &w, 1, &t, &w );
      if( t == AST__BAD ) t = w = NAN;
      printf( "%.17g %.17g %.17g %.17g\n", r*AST__DR2D, s*AST__DR2D, t*AST__DR2D, w*AST__DR2D );
   }
   there = astConvert( fa, car, " " );
   back = astConvert( astGetFrame( there, AST__CURRENT ), fa, " " );
   rt = (AstMapping *) astCmpMap( astGetMapping( there, AST__BASE, AST__CURRENT ),
                                  astGetMapping( back, AST__BASE, AST__CURRENT ), 1, " " );
   printf( "# HPC -> Carrington -> HPC simplifies to %s\n", astGetC( astSimplify( rt ), "Class" ) );
   printf( "# Carrington -> HPC (template first): %s\n", kind( (AstFrame *) car, fa ) );
   printf( "# HPC -> Galactic: %s; Carrington -> Galactic: %s\n", kind( fa, (AstFrame *) gal ),
           kind( astGetFrame( there, AST__CURRENT ), (AstFrame *) gal ) );
   printf( "# Mars centric -> graphic: %s; Mars -> Moon: %s; Mars -> Sun: %s; Mars -> ICRS with no observer: %s\n",
           kind( (AstFrame *) mars, (AstFrame *) graphic ), kind( (AstFrame *) mars, (AstFrame *) moon ),
           kind( (AstFrame *) mars, (AstFrame *) car ), kind( (AstFrame *) mars, (AstFrame *) gal ) );
   cube = astCmpFrame( fa, wave, " " );
   bodycube = astCmpFrame( astSpecFrame( "System=FREQ,Unit=THz" ), astBodyFrame( "System=Stonyhurst" ), " " );
   cc = astConvert( cube, bodycube, " " );
   printf( "# (HPC, wavelength) -> (frequency, Stonyhurst): %s\n", cc ? "converts" : "no conversion" );
   if( cc ) {
      double i[ 3 ] = { 0.1*AST__DD2R, 0.05*AST__DD2R, 630.2 }, o[ 3 ], k[ 3 ];
      astTranN( cc, 1, 3, 1, i, 1, 3, 1, o );
      astTranN( cc, 1, 3, 1, o, 0, 3, 1, k );
      printf( "#    0.1 deg, 0.05 deg, 630.2 nm -> %.4f THz, %.4f, %.4f deg; back to %.6f %.6f %.4f\n", o[ 0 ],
              o[ 1 ]*AST__DR2D, o[ 2 ]*AST__DR2D, k[ 0 ]*AST__DR2D, k[ 1 ]*AST__DR2D, k[ 2 ] );
   }
   return astOK ? 0 : 1;
}
