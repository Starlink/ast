/*
*  Purpose:
*     Check that a Moc made from a Region honours the Closed attribute of
*     the Region when the centre of a cell lies on the boundary of the
*     Region.
*
*     A Moc made from a Region holds the cells at its maximum order whose
*     centre is inside the Region.  A closed Region contains the points on
*     its boundary and an open Region does not, whether or not the Region is
*     negated, so a point on the boundary of a closed Region is inside both
*     the Region and its negation.  astAddRegion finds the cells of a Region
*     that covers most of the sky by finding the cells of the rest of the
*     sky, so the test uses Regions whose boundaries pass through the
*     centres of cells and covers both of the cases in which astAddRegion
*     does that:
*
*     - a negated Polygon, and a Polygon whose vertices are in clockwise
*       order (which AST stores as a negated Polygon covering the area
*       outside the vertices);
*     - a CmpRegion holding the sky outside two Polygons, which is not
*       negated but covers most of the sky.
*
*     Each Region is used with Closed set to 1 and to 0, both negated and
*     not negated, at HEALPix order 5 with MinOrder equal to MaxOrder and
*     with the default MinOrder.  For every cell centre in the equatorial
*     zone of the HEALPix grid, which holds both Polygons, the Moc must
*     contain the centre if and only if astTran2 says that the Region does.
*     astAddRegion must also leave the Closed and Negated attributes of the
*     Region unchanged.
*
*  Notes:
*     - Public C API only, with astWatch/astOK for error checking.
*     - The cell centres in the equatorial zone are found from the HEALPix
*       ring formulae (Gorski et al. 2005, ApJ 622, 759): ring i, for
*       NSIDE <= i <= 3*NSIDE, is at z = 4/3 - 2i/(3*NSIDE) and holds the
*       centres at longitudes (j + s/2)*PI/(2*NSIDE) for j = 0 to
*       4*NSIDE - 1, where s is 1 if i - NSIDE is even and 0 otherwise.
*     - The first Polygon has an edge along the equator and edges along two
*       meridians that hold cell centres, so the centres of 11 cells lie on
*       its boundary.  A point within 1.0E-10 radians of an edge of a
*       Polygon in a SkyFrame is on the boundary, so the centres need not be
*       exact.
*/
#include "ast.h"

#include <math.h>
#include <stdio.h>

#define ORDER 5
#define NSIDE ( 1 << ORDER )
#define NCEN ( ( 2*NSIDE + 1 )*4*NSIDE )

/* The Regions used. */
enum { POLYGON, CLOCKWISE, CMPREGION, NSHAPE };

static int status = 0;
static const double d2r = 0.017453292519943295;

/* The centres of the cells in the equatorial zone, in radians. */
static double cenlon[ NCEN ];
static double cenlat[ NCEN ];

/* The longitude and latitude ranges, in degrees, of the two Polygons. The
   first has its corners at cell centres. */
static const double box1[ 4 ] = { 7.03125, 18.28125, 0.0, 8.0 };
static const double box2[ 4 ] = { 200.0, 210.0, -30.0, -20.0 };

static void find_centres( void ) {
   double pi = 4.0*atan( 1.0 );
   double s;
   double z;
   int i;
   int j;
   int n = 0;

   for( i = NSIDE; i <= 3*NSIDE; i++ ) {
      z = 4.0/3.0 - 2.0*i/( 3.0*NSIDE );
      s = ( ( i - NSIDE ) % 2 == 0 ) ? 1.0 : 0.0;
      for( j = 0; j < 4*NSIDE; j++ ) {
         cenlon[ n ] = ( j + 0.5*s )*pi/( 2*NSIDE );
         cenlat[ n ] = asin( z );
         n++;
      }
   }
}

/* A Polygon spanning the given ranges of longitude and latitude. Its
   vertices are anti-clockwise, so that it covers the area inside them,
   unless "clockwise" is non-zero. */
static AstRegion *polygon( const double box[ 4 ], int clockwise,
                           int closed ) {
   double lon[ 4 ] = { box[ 0 ], box[ 1 ], box[ 1 ], box[ 0 ] };
   double lat[ 4 ] = { box[ 3 ], box[ 3 ], box[ 2 ], box[ 2 ] };
   double pts[ 8 ];
   int i;
   int j;

   for( i = 0; i < 4; i++ ) {
      j = clockwise ? 3 - i : i;
      pts[ i ] = lon[ j ]*d2r;
      pts[ 4 + i ] = lat[ j ]*d2r;
   }
   return (AstRegion *) astPolygon( astSkyFrame( "System=ICRS" ), 4, 4,
                                    pts, NULL, "Closed=%d", closed );
}

static AstRegion *make_region( int shape, int closed ) {
   AstRegion *hole;
   AstRegion *result;

   if( shape == CMPREGION ) {
      result = polygon( box1, 0, closed );
      astNegate( result );
      hole = polygon( box2, 0, closed );
      astNegate( hole );
      result = (AstRegion *) astCmpRegion( result, hole, AST__AND, " " );
   } else {
      result = polygon( box1, shape == CLOCKWISE, closed );
   }
   return result;
}

/* Check that the test has cell centres on the boundary of the first
   Polygon: inside it when it is closed and outside it when it is open. */
static int check_boundary( void ) {
   static double xc[ NCEN ], yc[ NCEN ], xo[ NCEN ], yo[ NCEN ];
   int i;
   int nbound = 0;

   astBegin;
   astTran2( polygon( box1, 0, 1 ), NCEN, cenlon, cenlat, 1, xc, yc );
   astTran2( polygon( box1, 0, 0 ), NCEN, cenlon, cenlat, 1, xo, yo );
   for( i = 0; i < NCEN; i++ ) {
      if( xc[ i ] != AST__BAD && xo[ i ] == AST__BAD ) nbound++;
   }
   astEnd;

   if( nbound != 11 ) {
      printf( "Expected 11 cell centres on the boundary of the Polygon, "
              "found %d\n", nbound );
      return 1;
   }
   return 0;
}

static int check( int shape, int closed, int negated, int minorder ) {
   static double xr[ NCEN ], yr[ NCEN ], xm[ NCEN ], ym[ NCEN ];
   const char *name[ NSHAPE ] = { "Polygon", "clockwise Polygon",
                                  "sky outside two Polygons" };
   AstMoc *moc;
   AstRegion *reg;
   int closed0;
   int i;
   int inreg;
   int nfail = 0;
   int nin = 0;
   int nwrong = 0;
   int negated0;

   astBegin;
   reg = make_region( shape, closed );
   if( negated ) astNegate( reg );
   closed0 = astGetI( reg, "Closed" );
   negated0 = astGetI( reg, "Negated" );

   if( minorder ) {
      moc = astMoc( "MaxOrder=%d,MinOrder=%d", ORDER, ORDER );
   } else {
      moc = astMoc( "MaxOrder=%d", ORDER );
   }
   astAddRegion( moc, AST__OR, reg );

   astTran2( reg, NCEN, cenlon, cenlat, 1, xr, yr );
   astTran2( moc, NCEN, cenlon, cenlat, 1, xm, ym );
   for( i = 0; i < NCEN; i++ ) {
      inreg = ( xr[ i ] != AST__BAD );
      nin += inreg;
      if( inreg != ( xm[ i ] != AST__BAD ) ) nwrong++;
   }

   if( nwrong ) {
      printf( "%s, Closed=%d, Negated=%d, %s MinOrder: the Moc disagrees "
              "with the Region at %d of the %d cell centres in the "
              "equatorial zone (%d inside the Region)\n", name[ shape ],
              closed, negated, minorder ? "MaxOrder as" : "default",
              nwrong, NCEN, nin );
      nfail++;
   }
   if( astGetI( reg, "Closed" ) != closed0 ||
       astGetI( reg, "Negated" ) != negated0 ) {
      printf( "%s, Closed=%d, Negated=%d, %s MinOrder: astAddRegion "
              "changed Closed or Negated\n", name[ shape ], closed, negated,
              minorder ? "MaxOrder as" : "default" );
      nfail++;
   }
   astEnd;

   if( !astOK ) {
      printf( "%s, Closed=%d, Negated=%d: AST error\n", name[ shape ],
              closed, negated );
      astClearStatus;
      nfail++;
   }
   return nfail;
}

int main( void ) {
   int closed;
   int minorder;
   int negated;
   int nfail = 0;
   int shape;

   astWatch( &status );
   find_centres();
   nfail += check_boundary();

   for( shape = 0; shape < NSHAPE; shape++ ) {
      for( closed = 1; closed >= 0; closed-- ) {
         for( negated = 0; negated <= 1; negated++ ) {
            for( minorder = 1; minorder >= 0; minorder-- ) {
               nfail += check( shape, closed, negated, minorder );
            }
         }
      }
   }

   if( nfail ) {
      printf( "Moc boundary tests failed (%d failures)\n", nfail );
      return 1;
   }
   printf( "All Moc boundary tests passed\n" );
   return 0;
}
