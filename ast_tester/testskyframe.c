/*
 *  Test the SkyFrame class.
 *  Converted from the Fortran test testskyframe.f.
 *  The Fortran original has no equivalent of test_template or test_order.
 */
#include "ast.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

static void stopit( int *status, const char *text ) {
   if( *status != 0 ) return;
   *status = 1;
   printf( "%s\n", text );
}

/* Get the SkyFrame that provides two axes of a CmpFrame. */
static AstFrame *sky_part( AstFrame *frm, int axis ) {
   int axes[ 2 ];
   axes[ 0 ] = axis;
   axes[ 1 ] = axis + 1;
   return astPickAxes( frm, 2, axes, NULL );
}

/* Using a SkyFrame as a template must not give it an AlignSystem value, nor
   change one that it has. The SkyFrame is inside a CmpFrame, with its axes in
   a different place from those of the target, so that it is also compared
   with axes that are not sky axes. */
static void test_template( int *status ) {
   AstFrame *spec;
   AstFrame *target;
   AstFrame *template;
   AstFrameSet *fs;
   AstSkyFrame *sky1;
   AstSkyFrame *sky2;
   int i;
   int isset;

   if( *status != 0 ) return;
   astBegin;

   spec = (AstFrame *) astSpecFrame( " " );
   for( i = 0; i < 4; i++ ) {
      isset = i/2;
      sky1 = astSkyFrame( "System=ICRS,Epoch=2015.0" );
      sky2 = astSkyFrame( "System=ICRS,Epoch=2016.0" );
      if( isset ) astSet( sky2, "AlignSystem=GALACTIC" );
      target = (AstFrame *) astCmpFrame( sky1, spec, " " );
      template = (AstFrame *) astCmpFrame( spec, sky2, " " );
      fs = ( i%2 ) ? astConvert( target, template, " " ) :
                     astFindFrame( target, template, " " );

/* Stop at the first failure, since "stopit" sets the AST error status. */
      if( !fs ) {
         stopit( status, "Error T0" );
      } else if( astTest( sky2, "AlignSystem" ) != isset ) {
         stopit( status, "Error T1" );
      } else if( astTest( sky_part( template, 2 ), "AlignSystem" ) !=
                 isset ) {
         stopit( status, "Error T2" );
      } else if( astTest( sky_part( astGetFrame( fs, AST__CURRENT ), 2 ),
                          "AlignSystem" ) != isset ) {
         stopit( status, "Error T3" );
      } else if( astTest( sky1, "AlignSystem" ) ) {
         stopit( status, "Error T4" );
      } else if( strcmp( astGetC( sky2, "AlignSystem" ),
                         isset ? "GALACTIC" : "ICRS" ) ) {
         stopit( status, "Error T5" );
      } else if( !astTest( sky2, "System" ) ) {
         stopit( status, "Error T6" );
      }
      if( *status != 0 ) break;
   }
   astEnd;
}

/* The conversion between two SkyFrames must not depend on whether they are
   inside CmpFrames, nor on the order of the axes in those CmpFrames. */
static void test_order( int *status ) {
   static const char *aligns[ 2 ] = { "GALACTIC", "AZEL" };
   AstFrame *spec;
   AstFrame *from;
   AstFrame *to;
   AstFrameSet *fs;
   AstSkyFrame *sky1;
   AstSkyFrame *sky2;
   double in[ 3 ];
   double out[ 3 ];
   double sky[ 2 ];
   int first;
   int i;

   if( *status != 0 ) return;
   astBegin;

   spec = (AstFrame *) astSpecFrame( "System=WAVE,Unit=Angstrom" );
   in[ 0 ] = 1.0;
   in[ 1 ] = 0.5;
   in[ 2 ] = 5000.0;
   for( i = 0; i < 4 && *status == 0; i++ ) {
      sky1 = astSkyFrame( "System=AZEL,Epoch=2015.0,ObsLon=10,ObsLat=50" );
      astSetC( sky1, "AlignSystem", aligns[ i/2 ] );
      sky2 = astSkyFrame( "System=GALACTIC,ObsLon=30,ObsLat=20" );
      fs = astConvert( sky1, sky2, " " );
      sky[ 0 ] = AST__BAD;
      sky[ 1 ] = AST__BAD;
      if( fs ) astTranN( fs, 1, 2, 1, in, 1, 2, 1, sky );

/* The index of the first sky axis in the second CmpFrame. */
      first = i%2;
      from = (AstFrame *) astCmpFrame( sky1, spec, " " );
      to = (AstFrame *) ( first ? astCmpFrame( spec, sky2, " " )
                                : astCmpFrame( sky2, spec, " " ) );
      fs = astConvert( from, to, " " );
      out[ 0 ] = AST__BAD;
      out[ 1 ] = AST__BAD;
      out[ 2 ] = AST__BAD;
      if( fs ) astTranN( fs, 1, 3, 1, in, 1, 3, 1, out );

      if( sky[ 0 ] == AST__BAD || out[ first ] == AST__BAD ) {
         stopit( status, "Error O0" );
      } else if( astDistance( sky2, sky, out + first ) > 1.0E-9 ) {
         stopit( status, "Error O1" );
      } else if( out[ first ? 0 : 2 ] != 5000.0 ) {
         stopit( status, "Error O2" );
      }
   }
   astEnd;
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;
   AstSkyFrame *sf1, *sf2;
   AstFrameSet *fs;
   double vals[5];

   astWatch( status );

   sf1 = astSkyFrame( "system=fk5,epoch=2015.0" );
   sf2 = astSkyFrame( "system=fk5,epoch=2015.1" );
   fs = astConvert( sf1, sf2, "SKY" );
   if( !fs ) {
      stopit( status, "Error 0" );
   }

   if( fs && !astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 1" );
   }

   if( astGetD( sf1, "SkyTol" ) != 0.001 ) {
      stopit( status, "Error 2" );
   }

   astSetD( sf2, "SkyTol", 1.0e-6 );
   fs = astConvert( sf1, sf2, "SKY" );

   if( fs && astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 3" );
   }

   sf2 = astSkyFrame( "system=fk5,epoch=2016.6" );
   fs = astConvert( sf1, sf2, "SKY" );
   if( fs && astIsAUnitMap( astGetMapping( fs, AST__BASE, AST__CURRENT ) ) ) {
      stopit( status, "Error 4" );
   }

   vals[0] = 6.1;
   vals[1] = 6.15;
   vals[2] = 6.2;
   vals[3] = 6.25;
   vals[4] = 6.3;
   astAxNorm( sf1, 1, 0, 5, vals );
   if( vals[0] != 6.1 ||
       vals[1] != 6.15 ||
       vals[2] != 6.2 ||
       vals[3] != 6.25 ||
       vals[4] != 6.3 - 2*AST__DPI ) {
      stopit( status, "Error 5" );
   }

   astAxNorm( sf1, 1, 1, 5, vals );
   if( fabs( vals[0] - (6.1 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[1] - (6.15 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[2] - (6.2 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[3] - (6.25 - 2*AST__DPI) ) > 1.0e-10 ||
       fabs( vals[4] - (6.3 - 2*AST__DPI) ) > 1.0e-10 ) {
      stopit( status, "Error 6" );
   }

   test_template( status );
   test_order( status );

   if( *status == 0 ) {
      printf( " All SkyFrame tests passed\n" );
   } else {
      printf( "SkyFrame tests failed\n" );
   }
   return *status;
}
