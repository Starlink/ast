/*
 *  Tests of the BodyFrame class.
 */
#include "ast.h"
#include "solar_reference.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D2R ( AST__DPI/180.0 )

/* The Carrington longitude, latitude and Stonyhurst longitude of the first
   point for an observer, in degrees. */
#define CARR(i) ( cases[ i ].carr[ 0 ][ 0 ] )
#define LAT(i) ( cases[ i ].carr[ 0 ][ 1 ] )
#define STON(i) ( cases[ i ].ston[ 0 ][ 0 ] )

/* The number of checks that have failed. */
static int nfail = 0;

static void check( const char *what, double got, double want, double tol ) {
   if( !( fabs( got - want ) <= tol ) ) {
      printf( "%s: got %.17g, expected %.17g\n", what, got, want );
      nfail++;
   }
}

static void check_text( const char *what, const char *got,
                        const char *want ) {
   if( !got || strcmp( got, want ) ) {
      printf( "%s: got \"%s\", expected \"%s\"\n", what,
              got ? got : "<NULL>", want );
      nfail++;
   }
}

/* The text of the errors reported since it was last emptied. */
static char errors[ 2000 ];

static void save_error( int status_value, const char *message ) {
   size_t used = strlen( errors );
   (void) status_value;
   snprintf( errors + used, sizeof( errors ) - used, "%s\n", message );
}

/* Check that an error with the given value has been reported, and clear it. */
static void check_error( const char *what, int code ) {
   int got = astStatus;
   astClearStatus;
   if( got != code && errors[ 0 ] ) printf( "%s", errors );
   check( what, got, code, 0.0 );
   errors[ 0 ] = '\0';
}

/* Apply attribute settings separated by commas. */
static void set_all( AstObject *obj, const char *settings ) {
   char text[ 200 ];
   char *next;
   char *p;

   snprintf( text, sizeof( text ), "%s", settings );
   for( p = text; p; p = next ) {
      next = strchr( p, ',' );
      if( next ) *next++ = '\0';
      astSet( obj, "%s", p );
   }
}

/* Create a BodyFrame at the usual Epoch. */
static AstBodyFrame *body( const char *system, const char *settings ) {
   AstBodyFrame *result = astBodyFrame( EPOCH );
   astSetC( result, "System", system );
   set_all( (AstObject *) result, settings );
   return result;
}

/* Get the Mapping between two Frames, or NULL if there is none. */
static AstMapping *convert( void *from, void *to ) {
   AstFrameSet *fs = astConvert( (AstFrame *) from, (AstFrame *) to, " " );
   return fs ? astGetMapping( fs, AST__BASE, AST__CURRENT ) : NULL;
}

/* The class of a Mapping. */
static const char *mapping_class( AstMapping *map ) {
   return map ? astGetC( map, "Class" ) : "none";
}

/* Transform a position with up to four axes. */
static void transform( AstMapping *map, int nin, const double *in, int nout,
                       double *out ) {
   int i;
   for( i = 0; i < nout; i++ ) out[ i ] = AST__BAD;
   if( map ) astTranN( map, 1, nin, 1, in, 1, nout, 1, out );
}

/* Check the conversion of a position, in degrees, between two Frames with
   (longitude,latitude) axes. */
static void check_convert( const char *what, void *from, void *to,
                           double lonin, double latin, double lonout,
                           double latout, double tol ) {
   double in[ 2 ];
   double out[ 2 ];

   in[ 0 ] = lonin*D2R;
   in[ 1 ] = latin*D2R;
   transform( convert( from, to ), 2, in, 2, out );
   check( what, remainder( out[ 0 ] - lonout*D2R, 2.0*AST__DPI ), 0.0, tol );
   check( what, out[ 1 ], latout*D2R, tol );
}

/* Check that two SkyFrames or two BodyFrames have the same attributes, and that
   the same ones are set. astEqual only compares the coordinates that they
   describe. */
static void check_attributes( const char *what, void *got, void *want ) {
   static const char *const attribs[] = {
      "Class", "Body", "System", "AlignSystem", "Epoch", "NegLon", "Domain",
      "Title", "Label(1)", "Label(2)", "Symbol(1)", "Symbol(2)", "Format(1)",
      "Unit(1)", "Direction(1)", "ObsLon", "ObsLat", "ObsAlt", "SunObsLon",
      "SunObsLat", "SunObsDist", "SunRadius", "SkyRefIs", "LonAxis"
   };
   char text[ 200 ];
   char where[ 300 ];
   int i;

   for( i = 0; i < (int)( sizeof( attribs )/sizeof( attribs[ 0 ] ) ); i++ ) {
      snprintf( where, sizeof( where ), "%s, %s", what, attribs[ i ] );
      if( !got ) {
         check( where, 0, 1, 0.0 );
         return;
      }
      if( !strcmp( attribs[ i ], "Body" ) && !astIsABodyFrame( want ) ) {
         continue;
      }
      snprintf( text, sizeof( text ), "%s", astGetC( want, attribs[ i ] ) );
      check_text( where, astGetC( got, attribs[ i ] ), text );
      if( strcmp( attribs[ i ], "Class" ) &&
          strcmp( attribs[ i ], "LonAxis" ) ) {
         check( where, astTest( got, attribs[ i ] ),
                astTest( want, attribs[ i ] ), 0.0 );
      }
   }
}

/* The class and its attributes. */
static void test_class( void ) {
   AstBodyFrame *bf;
   AstBodyFrame *copy;
   AstBodyFrame *frm;
   AstSkyFrame *sf;
   char *dump;
   int i;

   astBegin;
   bf = astBodyFrame( " " );
   sf = astSkyFrame( " " );
   check( "astIsABodyFrame", astIsABodyFrame( bf ), 1, 0.0 );
   check( "astIsASkyFrame", astIsASkyFrame( bf ), 1, 0.0 );
   check( "astIsAFrame", astIsAFrame( bf ), 1, 0.0 );
   check( "astIsABodyFrame", astIsABodyFrame( sf ), 0, 0.0 );
   check( "Naxes", astGetI( bf, "Naxes" ), 2, 0.0 );

/* The defaults. */
   check_text( "Class", astGetC( bf, "Class" ), "BodyFrame" );
   check_text( "Body", astGetC( bf, "Body" ), "Sun" );
   check_text( "System", astGetC( bf, "System" ), "FIXED" );
   check_text( "AlignSystem", astGetC( bf, "AlignSystem" ), "FIXED" );
   check_text( "Domain", astGetC( bf, "Domain" ), "BODY" );
   check_text( "SkyRefIs", astGetC( bf, "SkyRefIs" ), "Ignored" );
   check( "Body", astTest( bf, "Body" ), 0, 0.0 );
   check( "System", astTest( bf, "System" ), 0, 0.0 );
   check( "AlignSystem", astTest( bf, "AlignSystem" ), 0, 0.0 );
   check( "Domain", astTest( bf, "Domain" ), 0, 0.0 );
   check( "NegLon", astTest( bf, "NegLon" ), 0, 0.0 );
   check( "NegLon", astGetI( bf, "NegLon" ), 0, 0.0 );
   check( "Direction(1)", astGetI( bf, "Direction(1)" ), 1, 0.0 );
   check( "Direction(2)", astGetI( bf, "Direction(2)" ), 1, 0.0 );
   astSet( bf, "System=Stonyhurst" );
   check( "NegLon", astGetI( bf, "NegLon" ), 1, 0.0 );
   check( "NegLon", astTest( bf, "NegLon" ), 0, 0.0 );

/* Setting and clearing. */
   check_text( "System", astGetC( bf, "System" ), "STONYHURST" );
   astSet( bf, "System=carrington" );
   check_text( "System", astGetC( bf, "System" ), "FIXED" );
   astSet( bf, "System=fixed,AlignSystem=stonyhurst,Body=SUN,NegLon=1" );
   check_text( "System", astGetC( bf, "System" ), "FIXED" );
   check_text( "AlignSystem", astGetC( bf, "AlignSystem" ), "STONYHURST" );
   check_text( "Body", astGetC( bf, "Body" ), "Sun" );
   check( "NegLon", astGetI( bf, "NegLon" ), 1, 0.0 );
   check( "Body", astTest( bf, "Body" ), 1, 0.0 );
   astClear( bf, "System,AlignSystem,Body,NegLon" );
   check_text( "AlignSystem", astGetC( bf, "AlignSystem" ), "FIXED" );
   check( "Body", astTest( bf, "Body" ), 0, 0.0 );
   check( "NegLon", astGetI( bf, "NegLon" ), 0, 0.0 );
   check_error( "attributes", 0 );

/* White space around a value is ignored. */
   bf = astBodyFrame( "System = STONYHURST, Body = Sun" );
   check_error( "Body = Sun", 0 );
   check( "Body = Sun", bf != NULL, 1, 0.0 );
   bf = astBodyFrame( " " );
   astSetC( bf, "Body", "  sun  " );
   check_error( "Body, sun", 0 );
   check( "Body, sun", astTest( bf, "Body" ), 1, 0.0 );
   check_text( "Body, sun", astGetC( bf, "Body" ), "Sun" );
   astSetC( bf, "Body", " Moon" );
   check_error( "Body, Moon", AST__ATTIN );
   astSetC( bf, "Body", " " );
   check_error( "Body, blank", AST__ATTIN );

/* Values that are not allowed leave the attribute as it was. */
   astSet( bf, "System=Stonyhurst,AlignSystem=Stonyhurst,Body=Sun" );
   astSet( bf, "System=ICRS" );
   check_error( "System=ICRS", AST__ATTIN );
   astSet( bf, "System=HPC" );
   check_error( "System=HPC", AST__ATTIN );
   astSet( bf, "AlignSystem=ICRS" );
   check_error( "AlignSystem=ICRS", AST__ATTIN );
   astSet( bf, "Body=Moon" );
   check_error( "Body=Moon", AST__ATTIN );
   check_text( "System", astGetC( bf, "System" ), "STONYHURST" );
   check_text( "AlignSystem", astGetC( bf, "AlignSystem" ), "STONYHURST" );
   check_text( "Body", astGetC( bf, "Body" ), "Sun" );
   frm = astBodyFrame( "System=GALACTIC" );
   check_error( "astBodyFrame", AST__ATTIN );
   check( "astBodyFrame", frm == NULL, 1, 0.0 );

/* The attribute and the systems belong to this class only. */
   astSet( sf, "System=FIXED" );
   check_error( "SkyFrame, System=FIXED", AST__ATTIN );
   astSet( sf, "Body=Sun" );
   check_error( "SkyFrame, Body=Sun", AST__BADAT );

/* Offset coordinates are not supported, but a reference point does no
   harm. */
   bf = body( "FIXED", "UseDefs=1" );
   astSet( bf, "SkyRefIs=Origin" );
   check_error( "SkyRefIs=Origin", AST__ATTIN );
   astSet( bf, "SkyRefIs=Pole" );
   check_error( "SkyRefIs=Pole", AST__ATTIN );
   check( "SkyRefIs", astTest( bf, "SkyRefIs" ), 0, 0.0 );
   astSet( bf, "SkyRefIs=Ignored" );
   check_error( "SkyRefIs=Ignored", 0 );
   astClear( bf, "SkyRefIs" );
   check_error( "SkyRefIs", 0 );
   astSetD( bf, "SkyRef(1)", 0.3 );
   astSetD( bf, "SkyRef(2)", 0.4 );
   astSet( bf, "System=Stonyhurst" );
   check( "SkyRef(1)",
          remainder( astGetD( bf, "SkyRef(1)" ) - 0.3 -
                     ( STON( 0 ) - CARR( 0 ) )*D2R, 2.0*AST__DPI ),
          0.0, 1.0E-7 );
   check( "SkyRef(2)", astGetD( bf, "SkyRef(2)" ), 0.4, 1.0E-14 );
   check_text( "Label(1)", astGetC( bf, "Label(1)" ), "Stonyhurst longitude" );
   check_text( "astSkyOffsetMap", mapping_class( astSkyOffsetMap( bf ) ),
               "UnitMap" );
   check_convert( "SkyRef", bf, body( "FIXED", "UseDefs=1" ), STON( 0 ),
                  10.0, CARR( 0 ), 10.0, 1.0E-7 );
   check_error( "SkyRef", 0 );

/* Attributes of a SkyFrame that mean nothing here keep the values that they
   have in a SkyFrame. */
   bf = astBodyFrame( " " );
   sf = astSkyFrame( "System=UNKNOWN" );
   check_text( "Equinox", astGetC( bf, "Equinox" ), "2000.0" );
   check( "SkyTol", astGetD( bf, "SkyTol" ), astGetD( sf, "SkyTol" ), 0.0 );
   check( "LonAxis", astGetI( bf, "LonAxis" ), 1, 0.0 );
   check( "LatAxis", astGetI( bf, "LatAxis" ), 2, 0.0 );
   check( "IsLatAxis(2)", astGetI( bf, "IsLatAxis(2)" ), 1, 0.0 );
   check_error( "SkyFrame attributes", 0 );

/* Copies and dumps. */
   for( i = 0; i < 5; i++ ) {
      frm = ( i == 0 ) ? astBodyFrame( " " ) :
                         body( ( i%2 ) ? "FIXED" : "STONYHURST",
                               cases[ i - 1 ].obs );
      if( i == 2 ) astSet( frm, "Body=Sun,AlignSystem=STONYHURST,NegLon=0" );
      if( i == 3 ) astSet( frm, "Title=A title,Label(2)=A label,Domain=SPOT" );
      if( i == 4 ) astSet( frm, "Epoch=MJD 55484.5,NegLon=1" );

      copy = astCopy( frm );
      check( "astCopy", astEqual( copy, frm ), 1, 0.0 );
      check_attributes( "astCopy", copy, frm );

      dump = astToString( frm );
      copy = astFromString( dump );
      check( "dump", copy && astEqual( copy, frm ), 1, 0.0 );
      check_attributes( "dump", copy, frm );
      dump = astFree( dump );
   }

/* Frames that differ. */
   check( "astEqual", astEqual( body( "FIXED", CRAFT ), body( "FIXED", OTHER )
          ), 1, 0.0 );
   check( "astEqual", astEqual( body( "FIXED", CRAFT ),
                                body( "STONYHURST", CRAFT ) ), 0, 0.0 );
   check( "astEqual", astEqual( astBodyFrame( " " ), astSkyFrame( " " ) ), 0,
          0.0 );
   check( "astEqual", astEqual( astSkyFrame( " " ), astBodyFrame( " " ) ), 0,
          0.0 );
   check_error( "class", 0 );
   astEnd;
}

/* Nothing is done if an error has already been reported. */
static void test_status( void ) {
   AstBodyFrame *bf;
   double pos[ 2 ] = { 7.0, 0.0 };

   astBegin;
   bf = astBodyFrame( " " );
   astSetStatus( AST__INTER );
   check( "bad status", astBodyFrame( " " ) == NULL, 1, 0.0 );
   astSet( bf, "System=Stonyhurst,Body=Moon" );
   check( "bad status", convert( bf, bf ) == NULL, 1, 0.0 );
   astNorm( bf, pos );
   check( "bad status", pos[ 0 ], 7.0, 0.0 );
   check_error( "bad status", AST__INTER );
   check_text( "bad status", astGetC( bf, "System" ), "FIXED" );
   astEnd;
}

/* Conversion between the two systems. */
static void test_systems( void ) {
   AstBodyFrame *fixed;
   AstBodyFrame *ground;
   AstBodyFrame *later;
   AstBodyFrame *ston;
   AstFrameSet *fs;
   AstMapping *back;
   AstMapping *map;
   double in[ 2 ] = { 1.0, 0.5 };
   double out[ 2 ];
   double out2[ 2 ];
   double step;
   int i;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      fixed = body( "FIXED", cases[ i ].obs );
      ston = body( "STONYHURST", cases[ i ].obs );
      check_convert( cases[ i ].obs, fixed, ston, CARR( i ),
                     LAT( i ), STON( i ), LAT( i ), 1.0E-7 );
      check_convert( cases[ i ].obs, ston, fixed, STON( i ),
                     LAT( i ), CARR( i ), LAT( i ), 1.0E-7 );

/* The latitude is not touched, and the two directions cancel exactly. */
      map = convert( fixed, ston );
      back = convert( ston, fixed );
      check_text( "FIXED to STONYHURST", mapping_class( map ), "ShiftMap" );
      transform( map, 2, in, 2, out );
      check( "latitude", out[ 1 ], in[ 1 ], 0.0 );
      check_text( "there and back",
                  mapping_class( astSimplify( astCmpMap( map, back, 1,
                                                         " " ) ) ),
                  "UnitMap" );

/* A system is the same as itself. */
      check_text( "FIXED", mapping_class( convert( fixed, fixed ) ),
                  "UnitMap" );
      check_text( "STONYHURST", mapping_class( convert( ston, ston ) ),
                  "UnitMap" );

/* The observer of the other Frame makes no difference to fixed
   coordinates. */
      check_convert( "observer", body( "FIXED", "UseDefs=1" ), ston,
                     CARR( i ), 0.0, STON( i ), 0.0, 1.0E-7 );
   }

/* The central meridian moves by about 13.2 degrees a day. */
   ston = body( "STONYHURST", "UseDefs=1" );
   later = body( "STONYHURST", "Epoch=MJD 59877.825488222414" );
   transform( convert( ston, later ), 2, in, 2, out );
   step = remainder( out[ 0 ] - in[ 0 ], 2.0*AST__DPI )/D2R;
   check( "one day", step, 13.2, 0.1 );
   check( "one day", out[ 1 ], in[ 1 ], 0.0 );
   check( "one day", astEqual( ston, later ), 0, 0.0 );
   astSet( later, "AlignSystem=STONYHURST" );
   check_text( "AlignSystem", mapping_class( convert( ston, later ) ),
               "UnitMap" );

/* The second Frame determines the alignment, even if by default. */
   transform( convert( later, ston ), 2, in, 2, out );
   check( "AlignSystem", remainder( out[ 0 ] - in[ 0 ], 2.0*AST__DPI )/D2R,
          -step, 1.0E-9 );

/* That is so even if the second Frame has no value for the Epoch, which is
   then not the same as that of the first. */
   ground = astBodyFrame( "System=STONYHURST" );
   fixed = astBodyFrame( " " );
   transform( convert( later, fixed ), 2, in, 2, out );
   transform( convert( fixed, ground ), 2, out, 2, out2 );
   transform( convert( later, ground ), 2, in, 2, out );
   check( "default Epoch", remainder( out[ 0 ] - out2[ 0 ], 2.0*AST__DPI ),
          0.0, 1.0E-13 );
   check( "default Epoch", fabs( out[ 0 ] - in[ 0 ] ) > 0.1, 1, 0.0 );
   check_text( "default Epoch", mapping_class( convert( ground, later ) ),
               "UnitMap" );

/* Alignment in Stonyhurst coordinates between Frames that are not. */
   astSet( later, "System=FIXED" );
   transform( convert( ston, later ), 2, in, 2, out );
   map = convert( body( "STONYHURST", "Epoch=MJD 59877.825488222414" ),
                  later );
   astClear( later, "AlignSystem" );
   back = convert( body( "STONYHURST", "Epoch=MJD 59877.825488222414" ),
                   later );
   transform( back, 2, in, 2, out2 );
   check( "AlignSystem", remainder( out[ 0 ] - out2[ 0 ], 2.0*AST__DPI ), 0.0,
          1.0E-13 );
   check_text( "AlignSystem", mapping_class( map ), "ShiftMap" );

/* A Frame made by astConvert has the attributes of the second Frame. */
   ston = body( "STONYHURST", CRAFT );
   check_attributes( "astConvert",
                     astGetFrame( astConvert( body( "FIXED", OTHER ), ston,
                                              " " ), AST__CURRENT ), ston );

/* An observer on the ground replaces one in space, and the other way round. */
   ground = body( "STONYHURST", GROUND );
   check_convert( "observers", ston, ground, STON( 1 ), 0.1,
                  CARR( 1 ) - CARR( 3 ) + STON( 3 ), 0.1,
                  1.0E-7 );
   check_convert( "observers", ground, ston, STON( 3 ), 0.1,
                  CARR( 3 ) - CARR( 1 ) + STON( 1 ), 0.1,
                  1.0E-7 );
   fs = astFindFrame( ston, ground, " " );
   check( "observers", astTest( astGetFrame( fs, AST__CURRENT ), "SunObsLon" ),
          0, 0.0 );
   transform( astGetMapping( fs, AST__BASE, AST__CURRENT ), 2, in, 2, out );
   transform( convert( ston, ground ), 2, in, 2, out2 );
   check( "observers", out[ 0 ], out2[ 0 ], 1.0E-14 );

/* One found by astFindFrame has those of the first Frame that are not set in
   the second. */
   later = astGetFrame( astFindFrame( ston,
                                      astBodyFrame( "System=FIXED,Body=Sun" ),
                                      " " ), AST__CURRENT );
   check_text( "astFindFrame", astGetC( later, "System" ), "FIXED" );
   check_text( "astFindFrame", astGetC( later, "Label(1)" ),
               "Carrington longitude" );
   check( "astFindFrame", astTest( later, "Body" ), 1, 0.0 );
   check( "astFindFrame", astGetD( later, "Epoch" ), astGetD( ston, "Epoch" ),
          0.0 );
   check( "astFindFrame", astGetD( later, "SunObsLon" ), -21.8, 1.0E-12 );
   check_error( "systems", 0 );
   astEnd;
}

/* If UseDefs is zero, a value that is needed must have been set. */
static void test_usedefs( void ) {
   AstBodyFrame *bf;
   AstBodyFrame *fixed;

   astBegin;
   fixed = astBodyFrame( "UseDefs=0" );
   bf = astBodyFrame( "UseDefs=0" );
   check_text( "UseDefs", mapping_class( convert( bf, fixed ) ), "UnitMap" );
   check_error( "UseDefs", 0 );
   astSet( bf, "System=STONYHURST" );
   check_text( "UseDefs", mapping_class( convert( bf, bf ) ), "UnitMap" );
   check_error( "UseDefs", 0 );
   convert( bf, fixed );
   check( "UseDefs", strstr( errors, "Epoch" ) != NULL, 1, 0.0 );
   check_error( "UseDefs", AST__NOVAL );
   astSet( bf, EPOCH );
   convert( bf, fixed );
   check( "UseDefs", strstr( errors, "SunObsDist" ) != NULL, 1, 0.0 );
   check( "UseDefs", strstr( errors, "\"ObsLon\"" ) != NULL, 1, 0.0 );
   check_error( "UseDefs", AST__NOVAL );
   set_all( (AstObject *) bf, GROUND );
   check_convert( "UseDefs", bf, fixed, STON( 3 ), 0.0, CARR( 3 ),
                  0.0, 1.0E-7 );
   check_error( "UseDefs", 0 );

/* An observer given by the SunObs... attributes is used in place of the one on
   the ground, and only its distance is needed. */
   astSet( bf, "SunObsLon=0.1,SunObsLat=1.0" );
   convert( bf, fixed );
   check( "SunObsDist", strstr( errors, "SunObsDist" ) != NULL, 1, 0.0 );
   check( "SunObsDist", strstr( errors, "\"ObsLon\"" ) == NULL, 1, 0.0 );
   check_error( "SunObsDist", AST__NOVAL );
   convert( fixed, bf );
   check_error( "SunObsDist", AST__NOVAL );
   astClear( bf, "SunObsLon,SunObsLat" );
   astSetD( bf, "SunObsDist", 9.3489464E10 );
   check_convert( "SunObsDist", bf, fixed, STON( 1 ), 0.0,
                  CARR( 1 ), 0.0, 1.0E-7 );
   check_error( "SunObsDist", 0 );
   astEnd;
}

/* Changes to the order and number of axes. */
static void test_axes( void ) {
   static const int perm[ 2 ] = { 2, 1 };
   static const int one[ 2 ] = { 1, 2 };
   AstBodyFrame *swapped;
   AstCmpFrame *cmp1;
   AstCmpFrame *cmp2;
   AstFrame *frm;
   AstFrameSet *fs;
   AstMapping *map;
   AstSpecFrame *freq;
   AstSpecFrame *wave;
   const double lon = CARR( 0 )*D2R;
   const double lat = LAT( 0 )*D2R;
   const double ston = STON( 0 )*D2R;
   double all[ 4 ];
   double in[ 3 ];
   double out[ 3 ];
   int body1;
   int body2;
   int i;
   int j;
   int match[ 2 ];

   astBegin;

/* Swapping the axes of either Frame. */
   for( i = 1; i < 4; i++ ) {
      frm = (AstFrame *) body( "FIXED", "UseDefs=1" );
      swapped = body( "STONYHURST", "UseDefs=1" );
      if( i & 1 ) astPermAxes( swapped, perm );
      if( i & 2 ) astPermAxes( frm, perm );
      check( "LonAxis", astGetI( swapped, "LonAxis" ), ( i & 1 ) ? 2 : 1,
             0.0 );
      in[ ( i & 2 ) ? 1 : 0 ] = lon;
      in[ ( i & 2 ) ? 0 : 1 ] = lat;
      map = convert( frm, swapped );
      transform( map, 2, in, 2, out );
      check( "swapped", remainder( out[ i & 1 ] - ston, 2.0*AST__DPI ), 0.0,
             1.0E-7 );
      check( "swapped", out[ 1 - ( i & 1 ) ], lat, 0.0 );
      if( i & 1 ) {
         check_text( "swapped", astGetC( swapped, "Label(1)" ),
                     "Heliographic latitude" );
         check_text( "swapped", astGetC( swapped, "Label(2)" ),
                     "Stonyhurst longitude" );
      }

/* The result of a search has the axis order of the template. */
      fs = astFindFrame( frm, swapped, " " );
      check( "astFindFrame", fs != NULL, 1, 0.0 );
      if( fs ) check_attributes( "astFindFrame",
                                 astGetFrame( fs, AST__CURRENT ), swapped );
   }

/* A single axis is no longer a position on a sphere. */
   for( i = 0; i < 2; i++ ) {
      frm = astPickAxes( body( "FIXED", CRAFT ), 1, one + i, &map );
      check_text( "astPickAxes", astGetC( frm, "Class" ), "Frame" );
      check( "astPickAxes", astGetI( frm, "Naxes" ), 1, 0.0 );
      check_text( "astPickAxes", astGetC( frm, "Label(1)" ),
                  i ? "Heliographic latitude" : "Carrington longitude" );
      check( "astPickAxes", astTest( frm, "System" ), 0, 0.0 );
      check_text( "astPickAxes", astGetC( frm, "Domain" ), "BODY" );
   }
   frm = astPickAxes( body( "FIXED", CRAFT ), 2, perm, &map );
   check_text( "astPickAxes", astGetC( frm, "Class" ), "BodyFrame" );
   check( "astPickAxes", astGetI( frm, "LonAxis" ), 2, 0.0 );
   check( "astPickAxes", astGetD( frm, "SunObsLon" ), -21.8, 1.0E-12 );
   check_error( "astPickAxes", 0 );

/* Together with a SpecFrame, in either order. */
   freq = astSpecFrame( "System=FREQ,Unit=Hz" );
   wave = astSpecFrame( "System=WAVELEN,Unit=m" );
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 2; j++ ) {
         frm = (AstFrame *) body( "FIXED", "UseDefs=1" );
         swapped = body( "STONYHURST", "UseDefs=1" );
         cmp1 = i ? astCmpFrame( freq, frm, " " ) :
                    astCmpFrame( frm, freq, " " );
         cmp2 = j ? astCmpFrame( wave, swapped, " " ) :
                    astCmpFrame( swapped, wave, " " );
         body1 = i ? 1 : 0;
         body2 = j ? 1 : 0;
         in[ body1 ] = lon;
         in[ body1 + 1 ] = lat;
         in[ i ? 0 : 2 ] = 2.0E14;
         transform( convert( cmp1, cmp2 ), 3, in, 3, out );
         check( "CmpFrame", remainder( out[ body2 ] - ston, 2.0*AST__DPI ),
                0.0, 1.0E-7 );
         check( "CmpFrame", out[ body2 + 1 ], lat, 1.0E-14 );
         check( "CmpFrame", out[ j ? 0 : 2 ], 299792458.0/2.0E14, 1.0E-18 );

/* The BodyFrame can be found in, or taken from, the CmpFrame. */
         astSetI( swapped, "MaxAxes", 3 );
         transform( astGetMapping( astFindFrame( cmp1, swapped, " " ),
                                   AST__BASE, AST__CURRENT ), 3, in, 2, out );
         check( "astFindFrame", remainder( out[ 0 ] - ston, 2.0*AST__DPI ),
                0.0, 1.0E-7 );
         check( "astFindFrame", out[ 1 ], lat, 1.0E-14 );
      }
   }

/* Next to a SkyFrame, each finds its own kind. */
   frm = (AstFrame *) body( "FIXED", "UseDefs=1" );
   swapped = body( "STONYHURST", "MaxAxes=4" );
   for( i = 0; i < 2; i++ ) {
      double pos[ 4 ] = { 0.1, 0.2, 0.1, 0.2 };
      cmp1 = i ? astCmpFrame( astSkyFrame( " " ), frm, " " ) :
                 astCmpFrame( frm, astSkyFrame( " " ), " " );
      pos[ 2*i ] = lon;
      pos[ 2*i + 1 ] = lat;
      transform( astGetMapping( astFindFrame( cmp1, swapped, " " ), AST__BASE,
                                AST__CURRENT ), 4, pos, 2, out );
      check( "with a SkyFrame", remainder( out[ 0 ] - ston, 2.0*AST__DPI ),
             0.0, 1.0E-7 );
      check( "with a SkyFrame", out[ 1 ], lat, 1.0E-14 );

      astMatchAxes( cmp1, frm, match );
      check( "astMatchAxes", match[ 0 ], 2*i + 1, 0.0 );
      check( "astMatchAxes", match[ 1 ], 2*i + 2, 0.0 );
      astMatchAxes( frm, astSkyFrame( " " ), match );
      check( "astMatchAxes", match[ 0 ], 1, 0.0 );
      check( "astMatchAxes", match[ 1 ], 2, 0.0 );
      astMatchAxes( frm, astSkyFrame( "System=UNKNOWN" ), match );
      check( "astMatchAxes", match[ 0 ], 0, 0.0 );
      check( "astMatchAxes", match[ 1 ], 0, 0.0 );

/* The two are paired correctly if they are in the other order. */
      cmp2 = i ? astCmpFrame( swapped, astSkyFrame( " " ), " " ) :
                 astCmpFrame( astSkyFrame( " " ), swapped, " " );
      transform( convert( cmp1, cmp2 ), 4, pos, 4, all );
      check( "with a SkyFrame", all[ 2*i ], 0.1, 1.0E-14 );
      check( "with a SkyFrame", all[ 2*i + 1 ], 0.2, 1.0E-14 );
      check( "with a SkyFrame", remainder( all[ 2 - 2*i ] - ston,
                                           2.0*AST__DPI ), 0.0, 1.0E-7 );
      check( "with a SkyFrame", all[ 3 - 2*i ], lat, 1.0E-14 );
   }
   check_error( "axes", 0 );
   astEnd;
}

/* Create a SkyFrame. */
static AstSkyFrame *sky( const char *system, const char *settings ) {
   AstSkyFrame *result = astSkyFrame( " " );
   astSetC( result, "System", system );
   set_all( (AstObject *) result, settings );
   return result;
}

/* Create a SkyFrame at the usual Epoch. */
static AstSkyFrame *sky_at( const char *system, const char *settings ) {
   AstSkyFrame *result = sky( system, EPOCH );
   set_all( (AstObject *) result, settings );
   return result;
}

/* Create a BodyFrame that has no value for the Epoch unless "settings" has. */
static AstBodyFrame *bare_body( const char *system, const char *settings ) {
   AstBodyFrame *result = astBodyFrame( " " );
   astSetC( result, "System", system );
   set_all( (AstObject *) result, settings );
   return result;
}

/* Get the Mapping from a Frame to the one that astFindFrame finds in it,
   which is returned in "found". */
static AstMapping *find( void *target, void *template, AstFrame **found ) {
   AstFrameSet *fs = astFindFrame( (AstFrame *) target, (AstFrame *) template,
                                   " " );
   *found = fs ? astGetFrame( fs, AST__CURRENT ) : NULL;
   return fs ? astGetMapping( fs, AST__BASE, AST__CURRENT ) : NULL;
}

/* Check that a position on the Sun, in radians, is within "tol" arc-seconds
   of another, in degrees. */
static void check_surface( const char *what, const double got[ 2 ],
                           const double want[ 2 ], double tol ) {
   AstBodyFrame *bf = astBodyFrame( " " );
   double pos[ 2 ];

   pos[ 0 ] = want[ 0 ]*D2R;
   pos[ 1 ] = want[ 1 ]*D2R;
   check( what, astDistance( bf, got, pos )/D2R*3600.0, 0.0, tol );
   bf = astAnnul( bf );
}

/* Check that two positions, in radians, are the same. Longitudes may differ by
   a multiple of 360 degrees. */
static void check_same( const char *what, const double got[ 2 ],
                        const double want[ 2 ], double tol ) {
   check( what, remainder( got[ 0 ] - want[ 0 ], 2.0*AST__DPI ), 0.0, tol );
   check( what, got[ 1 ], want[ 1 ], tol );
}

/* The two systems of a BodyFrame. */
static const char *const systems[ 2 ] = { "FIXED", "STONYHURST" };

/* Check the conversion of an image position, in degrees, to a position on the
   Sun, and back again, with the axes of the two Frames in either order. */
static void check_point( const char *what, AstSkyFrame *sf, AstBodyFrame *bf,
                         double lon, double lat, const double want[ 2 ] ) {
   static const int perm[ 2 ] = { 2, 1 };
   AstBodyFrame *frm2;
   AstMapping *back;
   AstMapping *map;
   AstSkyFrame *frm1;
   double again[ 2 ];
   double in[ 2 ];
   double out[ 2 ];
   double pos[ 2 ];
   int i;
   int swap1;
   int swap2;

/* An angle around the disc can be returned with 360 degrees added. */
   const double turn = ( lon > 180.0 ) ? 2.0*AST__DPI : 100.0;

   for( i = 0; i < 4; i++ ) {
      frm1 = astCopy( sf );
      frm2 = astCopy( bf );
      swap1 = i & 1;
      swap2 = i/2;
      if( swap1 ) astPermAxes( frm1, perm );
      if( swap2 ) astPermAxes( frm2, perm );
      in[ swap1 ] = lon*D2R;
      in[ 1 - swap1 ] = lat*D2R;

/* The BodyFrame as the target of astConvert, and as the source. */
      map = convert( frm1, frm2 );
      back = convert( frm2, frm1 );
      transform( map, 2, in, 2, out );
      pos[ 0 ] = out[ swap2 ];
      pos[ 1 ] = out[ 1 - swap2 ];
      check_surface( what, pos, want, 0.2 );
      transform( back, 2, out, 2, again );
      check( what, remainder( again[ 0 ] - in[ 0 ], turn ), 0.0, 1.0E-12 );
      check( what, remainder( again[ 1 ] - in[ 1 ], turn ), 0.0, 1.0E-12 );

/* Each of the two Mappings has both transformations. */
      if( map && back ) {
         astTranN( map, 1, 2, 1, out, 0, 2, 1, again );
         check( what, remainder( again[ 0 ] - in[ 0 ], turn ), 0.0, 1.0E-12 );
         check( what, remainder( again[ 1 ] - in[ 1 ], turn ), 0.0, 1.0E-12 );
         astTranN( back, 1, 2, 1, in, 0, 2, 1, again );
         check( what, again[ 0 ], out[ 0 ], 1.0E-12 );
         check( what, again[ 1 ], out[ 1 ], 1.0E-12 );

/* Together they do nothing. */
         check_text( what, mapping_class( astSimplify( astCmpMap( map, back,
                                                                  1, " " ) ) ),
                     "UnitMap" );
      }
   }
}

/* Conversion between directions on the sky and positions on the Sun. */
static void test_surface( void ) {
   AstMapping *map1;
   AstMapping *map2;
   AstMapping *map3;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   char what[ 200 ];
   const double *want;
   double direct[ 2 ];
   double dir[ 2 ];
   double pos[ 2 ];
   double tpos[ 2 ];
   int i;
   int j;
   int isys;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      hpc = sky_at( "HPC", cases[ i ].obs );
      icrs = sky_at( "ICRS", cases[ i ].obs );
      for( isys = 0; isys < 2; isys++ ) {
         for( j = 0; j < 2; j++ ) {
            snprintf( what, sizeof( what ), "%s, %s, point %d",
                      cases[ i ].obs, systems[ isys ], j );
            want = isys ? cases[ i ].ston[ j ] : cases[ i ].carr[ j ];
            check_point( what, hpc, body( systems[ isys ], cases[ i ].obs ),
                         tx[ j ], ty[ j ], want );

/* All other systems describe the same directions. */
            map1 = convert( hpc, body( systems[ isys ], cases[ i ].obs ) );
            map2 = convert( icrs, body( systems[ isys ], cases[ i ].obs ) );
            map3 = convert( hpc, icrs );
            tpos[ 0 ] = tx[ j ]*D2R;
            tpos[ 1 ] = ty[ j ]*D2R;
            transform( map1, 2, tpos, 2, direct );
            transform( map3, 2, tpos, 2, dir );
            check( what, dir[ 0 ]/D2R, cases[ i ].icrs[ j ][ 0 ], 1.0E-5 );
            check( what, dir[ 1 ]/D2R, cases[ i ].icrs[ j ][ 1 ], 1.0E-5 );
            transform( map2, 2, dir, 2, pos );
            check_same( what, pos, direct, 1.0E-9 );
         }
      }

/* The first point, in helioprojective-radial coordinates. */
      check_point( "HPR", sky_at( "HPR", cases[ i ].obs ),
                   body( "FIXED", cases[ i ].obs ), psi, delta,
                   cases[ i ].carr[ 0 ] );
   }

/* Other dates. */
   for( i = 0; i < (int)( sizeof( dates )/sizeof( dates[ 0 ] ) ); i++ ) {
      check_point( dates[ i ].epoch, sky( "HPC", dates[ i ].epoch ),
                   bare_body( "FIXED", dates[ i ].epoch ), tx[ 0 ], ty[ 0 ],
                   dates[ i ].carr );
   }
   check_error( "surface", 0 );
   astEnd;
}

/* The centre of the disc is the point below the observer. */
static void test_centre( void ) {
   static const struct {
      const char *obs;
      double lon;
      double lat;
   } centres[] = {
      { CRAFT, -21.8, 3.5 },
      { OTHER, -63.500847, 4.9 },
      { "SunObsLon=170,SunObsLat=-60,SunObsDist=5.0E9", 170.0, -60.0 },
      { "SunObsLon=0,SunObsLat=0,SunObsDist=1.5E12", 0.0, 0.0 }
   };
   AstBodyFrame *bf;
   AstBodyFrame *fixed;
   const double origin[ 2 ] = { 0.0, 0.0 };
   double back[ 2 ];
   double out[ 2 ];
   double want[ 2 ];
   int i;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      want[ 0 ] = centres[ i ].lon*D2R;
      want[ 1 ] = centres[ i ].lat*D2R;
      bf = body( "STONYHURST", centres[ i ].obs );
      transform( convert( sky_at( "HPC", centres[ i ].obs ), bf ), 2, origin,
                 2, out );
      check( centres[ i ].obs, out[ 0 ], want[ 0 ], 1.0E-9 );
      check( centres[ i ].obs, out[ 1 ], want[ 1 ], 1.0E-9 );
      transform( convert( bf, sky_at( "HPC", centres[ i ].obs ) ), 2, want, 2,
                 back );
      check( centres[ i ].obs, back[ 0 ], 0.0, 1.0E-9 );
      check( centres[ i ].obs, back[ 1 ], 0.0, 1.0E-9 );

/* The two systems agree about the meridian. */
      fixed = body( "FIXED", centres[ i ].obs );
      transform( convert( sky_at( "HPC", centres[ i ].obs ), fixed ), 2,
                 origin, 2, out );
      transform( convert( fixed, bf ), 2, out, 2, back );
      check_same( centres[ i ].obs, back, want, 1.0E-9 );
   }

/* The Earth is on the meridian. */
   transform( convert( sky_at( "HPC", "UseDefs=1" ),
                       body( "STONYHURST", "UseDefs=1" ) ), 2, origin, 2,
              out );
   check( "Earth", out[ 0 ], 0.0, 1.0E-9 );
   check( "Earth", out[ 1 ], 5.091836*D2R, 1.0E-7 );
   check_error( "centre", 0 );
   astEnd;
}

/* Longitudes do not jump by 360 degrees anywhere on the visible side. */
static void test_continuous( void ) {
   static const char *const obs[] = {
      "UseDefs=1", "SunObsLon=179,SunObsLat=5,SunObsDist=1.5E11",
      "SunObsLon=-90,SunObsLat=-30,SunObsDist=1.5E11"
   };
   AstBodyFrame *bf;
   AstMapping *map;
   AstSkyFrame *hpc;
   char what[ 200 ];
   double in[ 2 ];
   double last;
   double norm[ 2 ];
   double out[ 2 ];
   int date;
   int dir;
   int high;
   int i;
   int isys;
   int low;
   int ndate = (int)( sizeof( dates )/sizeof( dates[ 0 ] ) );
   int nzero = 0;
   int step;

   astBegin;
   for( date = 0; date < ndate; date++ ) {
      for( i = 0; i < 3; i++ ) {
         for( isys = 0; isys < 2; isys++ ) {
            hpc = sky( "HPC", dates[ date ].epoch );
            set_all( (AstObject *) hpc, obs[ i ] );
            bf = bare_body( systems[ isys ], dates[ date ].epoch );
            set_all( (AstObject *) bf, obs[ i ] );
            for( dir = 0; dir < 2; dir++ ) {
               snprintf( what, sizeof( what ), "%s, %s, %s, %d",
                         dates[ date ].epoch, obs[ i ], systems[ isys ], dir );
               map = dir ? convert( bf, hpc ) : convert( hpc, bf );
               if( map && dir ) astInvert( map );
               low = 0;
               high = 0;
               last = AST__BAD;
               for( step = -9; step <= 9; step++ ) {
                  in[ 0 ] = 100.0*step/3600.0*D2R;
                  in[ 1 ] = 0.0;
                  transform( map, 2, in, 2, out );
                  check( what, out[ 0 ] != AST__BAD, 1, 0.0 );
                  if( last != AST__BAD ) {
                     check( what, out[ 0 ] > last && out[ 0 ] < last + 0.6, 1,
                            0.0 );
                  }
                  last = out[ 0 ];
                  norm[ 0 ] = out[ 0 ];
                  norm[ 1 ] = out[ 1 ];
                  astNorm( bf, norm );
                  if( norm[ 0 ] < -90.0*D2R || norm[ 0 ] > 270.0*D2R ) high = 1;
                  if( norm[ 0 ] >= 0.0 && norm[ 0 ] < 90.0*D2R &&
                      isys == 0 ) low = 1;
                  if( norm[ 0 ] > 90.0*D2R && isys == 1 ) low = 1;
               }

/* Count the lines on which the normalised value does jump. */
               if( low && high ) nzero++;
            }
         }
      }
   }
   check( "lines with a jump", nzero > 3, 1, 0.0 );
   check_error( "continuous", 0 );
   astEnd;
}

/* Positions that cannot be seen, and other special cases. */
static void test_surface_edges( void ) {
   static const double second[ 2 ][ 2 ] = { { -0.046718750, -0.085397725 },
                                            { -0.187003896, 0.032937422 } };
   AstBodyFrame *bf;
   AstCmpFrame *cmp1;
   AstCmpFrame *cmp2;
   AstFrame *frm;
   AstMapping *map;
   AstSkyFrame *hpc;
   AstSkyFrame *sf;
   AstSpecFrame *freq;
   AstSpecFrame *wave;
   double again[ 3 ];
   double in[ 3 ];
   double lat[ 11 ];
   double lon[ 11 ];
   double mid[ 2 ];
   double out[ 3 ];
   double vacuum;
   double xin[ 11 ];
   double yin[ 11 ];
   int i;
   int isys;

   astBegin;
   for( isys = 0; isys < 2; isys++ ) {
      bf = body( systems[ isys ], "UseDefs=1" );
      hpc = sky_at( "HPC", "UseDefs=1" );
      map = convert( hpc, bf );
      check( "edges", map != NULL, 1, 0.0 );
      if( !map ) continue;

/* Off the disc. */
      for( i = 0; i < 11; i++ ) {
         xin[ i ] = ( i - 5 )*100.0/3600.0*D2R;
         yin[ i ] = 1200.0/3600.0*D2R;
         lon[ i ] = 0.0;
         lat[ i ] = 0.0;
      }
      astTran2( map, 11, xin, yin, 1, lon, lat );
      for( i = 0; i < 11; i++ ) {
         check( "off the disc", lon[ i ] == AST__BAD && lat[ i ] == AST__BAD,
                1, 0.0 );
      }
      check_error( "off the disc", 0 );

/* On the far side. */
      in[ 0 ] = 0.0;
      in[ 1 ] = 0.0;
      transform( map, 2, in, 2, out );
      check( "near side", out[ 0 ] != AST__BAD, 1, 0.0 );
      out[ 0 ] += AST__DPI;
      transform( convert( bf, hpc ), 2, out, 2, again );
      check( "far side", again[ 0 ] == AST__BAD && again[ 1 ] == AST__BAD, 1,
             0.0 );
      astTranN( map, 1, 2, 1, out, 0, 2, 1, again );
      check( "far side", again[ 0 ] == AST__BAD && again[ 1 ] == AST__BAD, 1,
             0.0 );

/* An image that points away from the Sun. */
      in[ 0 ] = cases[ 0 ].icrs[ 0 ][ 0 ]*D2R + AST__DPI;
      in[ 1 ] = -cases[ 0 ].icrs[ 0 ][ 1 ]*D2R;
      map = convert( sky_at( "ICRS", "UseDefs=1" ), bf );
      check( "midnight", map != NULL, 1, 0.0 );
      for( i = 0; i < 9; i++ ) {
         mid[ 0 ] = in[ 0 ] + ( i%3 - 1 )*0.1;
         mid[ 1 ] = in[ 1 ] + ( i/3 - 1 )*0.1;
         transform( map, 2, mid, 2, out );
         check( "midnight", out[ 0 ] == AST__BAD && out[ 1 ] == AST__BAD, 1,
                0.0 );
      }
      check_error( "midnight", 0 );

/* Unknown sky coordinates. */
      check( "Unknown", convert( sky_at( "UNKNOWN", "UseDefs=1" ), bf ) ==
                        NULL, 1, 0.0 );
      check( "Unknown", convert( bf, sky_at( "UNKNOWN", "UseDefs=1" ) ) ==
                        NULL, 1, 0.0 );
      check_error( "Unknown", 0 );
   }

/* The radius of either Frame, that of the SkyFrame having priority. */
   hpc = sky_at( "HPC", "SunRadius=6.96E8" );
   bf = body( "FIXED", "UseDefs=1" );
   map = find( hpc, bf, &frm );
   check( "SunRadius", frm && astTest( frm, "SunRadius" ), 1, 0.0 );
   if( frm ) check( "SunRadius", astGetD( frm, "SunRadius" ), 6.96E8, 0.0 );
   in[ 0 ] = 0.0;
   in[ 1 ] = 900.0/3600.0*D2R;
   transform( map, 2, in, 2, out );
   transform( convert( sky_at( "HPC", "UseDefs=1" ), bf ), 2, in, 2, again );
   check( "SunRadius", fabs( out[ 1 ] - again[ 1 ] ) > 1.0E-3, 1, 0.0 );
   transform( convert( sky_at( "HPC", "UseDefs=1" ),
                       body( "FIXED", "SunRadius=6.96E8" ) ), 2, in, 2,
              again );
   check( "SunRadius", again[ 1 ], out[ 1 ], 1.0E-13 );
   transform( convert( hpc, body( "FIXED", "SunRadius=6.9E8" ) ), 2, in, 2,
              again );
   check( "SunRadius", again[ 1 ], out[ 1 ], 1.0E-13 );

/* Together with a spectrum, and with the axes in a different order. */
   wave = astSpecFrame( "System=AWAV,Unit=nm" );
   freq = astSpecFrame( "System=FREQ,Unit=THz" );
   cmp1 = astCmpFrame( sky_at( "HPC", "UseDefs=1" ), wave, " " );
   cmp2 = astCmpFrame( freq, body( "STONYHURST", "UseDefs=1" ), " " );
   in[ 0 ] = tx[ 0 ]*D2R;
   in[ 1 ] = ty[ 0 ]*D2R;
   in[ 2 ] = 630.2;
   transform( convert( cmp1, cmp2 ), 3, in, 3, out );
   check_surface( "with a spectrum", out + 1, cases[ 0 ].ston[ 0 ], 0.2 );
   transform( convert( wave, freq ), 1, in + 2, 1, &vacuum );
   check( "with a spectrum", vacuum, 475.6, 0.1 );
   check( "with a spectrum", out[ 0 ], vacuum, 1.0E-9 );
   transform( convert( cmp2, cmp1 ), 3, out, 3, again );
   check( "with a spectrum", again[ 0 ], in[ 0 ], 1.0E-12 );
   check( "with a spectrum", again[ 1 ], in[ 1 ], 1.0E-12 );
   check( "with a spectrum", again[ 2 ], in[ 2 ], 1.0E-9 );

/* From one observer to another by way of the surface. The Sun rotates between
   the times at which the light that they see left it, which the reference
   values do not allow for. */
   hpc = sky_at( "HPC", CRAFT );
   sf = sky_at( "HPC", "UseDefs=1" );
   bf = bare_body( "FIXED", "UseDefs=1" );
   for( i = 0; i < 2; i++ ) {
      in[ 0 ] = tx[ i ]*D2R;
      in[ 1 ] = ty[ i ]*D2R;
      transform( convert( hpc, bf ), 2, in, 2, mid );
      transform( convert( bf, sf ), 2, mid, 2, out );
      check( "two observers", out[ 0 ]/D2R*3600.0, second[ i ][ 0 ]*3600.0,
             0.6 );
      check( "two observers", out[ 1 ]/D2R*3600.0, second[ i ][ 1 ]*3600.0,
             0.6 );
   }
   check_error( "edges", 0 );
   astEnd;
}

/* The ways in which the Epoch, observer and radius can be set in a Frame. */
#define LATER "Epoch=MJD 59879.25"

static const struct {
   const char *epoch;
   const char *obs;
   const char *radius;
} given[] = {
   { NULL, NULL, NULL },
   { EPOCH, NULL, NULL },
   { NULL, CRAFT, NULL },
   { EPOCH, CRAFT, NULL },
   { EPOCH, GROUND, "SunRadius=6.96E8" },
   { NULL, "SunObsDist=9.0E10", NULL },
   { LATER, OTHER, "SunRadius=6.9E8" },
   { LATER, NULL, NULL },
   { NULL, GROUND, "SunRadius=6.9E8" }
};
#define NGIVEN ( (int)( sizeof( given )/sizeof( given[ 0 ] ) ) )

/* Set the attributes of a Frame from entry "i" of the above list, using entry
   "j" for any that entry "i" does not have, unless "j" is negative. */
static void *give( void *frame, int i, int j ) {
   const char *epoch = given[ i ].epoch;
   const char *obs = given[ i ].obs;
   const char *radius = given[ i ].radius;

   if( !epoch && j >= 0 ) epoch = given[ j ].epoch;
   if( !obs && j >= 0 ) obs = given[ j ].obs;
   if( !radius && j >= 0 ) radius = given[ j ].radius;
   if( epoch ) set_all( frame, epoch );
   if( obs ) set_all( frame, obs );
   if( radius ) set_all( frame, radius );
   return frame;
}

/* Check that the attributes that describe an observation are the same in two
   Frames, and set in the same way. */
static void check_observation( const char *what, void *got, void *want ) {
   static const char *const attribs[] = {
      "Epoch", "ObsLon", "ObsLat", "ObsAlt", "SunObsLon", "SunObsLat",
      "SunObsDist", "SunRadius"
   };
   char text[ 100 ];
   int i;

   for( i = 0; i < 8; i++ ) {
      check( attribs[ i ], astTest( got, attribs[ i ] ),
             astTest( want, attribs[ i ] ), 0.0 );
      snprintf( text, sizeof( text ), "%s", astGetC( want, attribs[ i ] ) );
      check_text( what, astGetC( got, attribs[ i ] ), text );
   }
}

/* Each of the Epoch, the observer and the radius is taken from the SkyFrame if
   it is set there, and otherwise from the BodyFrame. The date and observer of
   Stonyhurst coordinates are those of the BodyFrame, if it has them. The same
   is done for all systems of the SkyFrame, so all the combinations are only
   tested for one of them. */
static void test_observation( void ) {
   static const char *const skies[] = { "HPC", "ICRS" };
   AstBodyFrame *bf;
   AstBodyFrame *fixed;
   AstBodyFrame *full_body;
   AstFrame *frm;
   AstFrameSet *fs;
   AstMapping *map;
   AstSkyFrame *full_sky;
   AstSkyFrame *sf;
   char what[ 200 ];
   const double centre[ 2 ] = { 0.05*D2R, 0.07*D2R };
   double back[ 2 ];
   double dir[ 2 ];
   double mid[ 2 ];
   double out[ 2 ];
   double want[ 2 ];
   int i;
   int isky;
   int isys;
   int j;

   astBegin;
   for( isky = 0; isky < 2; isky++ ) {
      for( isys = 0; isys < 2; isys++ ) {
         for( i = 0; i < NGIVEN; i++ ) {
            for( j = 0; j < NGIVEN; j++ ) {
               if( isky == 1 && i != 2 && i != 4 ) continue;
               snprintf( what, sizeof( what ), "%s with %d, %s with %d",
                         skies[ isky ], i, systems[ isys ], j );
               sf = give( sky( skies[ isky ], "UseDefs=1" ), i, -1 );
               bf = give( bare_body( systems[ isys ], "UseDefs=1" ), j, -1 );
               full_sky = give( sky( skies[ isky ], "UseDefs=1" ), i, j );
               full_body = give( bare_body( systems[ isys ], "UseDefs=1" ), j,
                                 i );

/* A direction towards the disc, and what should be found there. The first
   step uses Frames that agree, and the second is between two BodyFrames. */
               transform( convert( give( sky( "HPC", "UseDefs=1" ), i, j ),
                                   full_sky ), 2, centre, 2, dir );
               fixed = give( bare_body( "FIXED", "UseDefs=1" ), i, j );
               transform( convert( full_sky, fixed ), 2, dir, 2, mid );
               transform( convert( fixed, full_body ), 2, mid, 2, want );
               check( what, want[ 0 ] != AST__BAD, 1, 0.0 );

/* The Frames in the FrameSet are those that were given. */
               fs = astConvert( sf, bf, " " );
               check( what, fs != NULL, 1, 0.0 );
               if( !fs ) continue;
               check_attributes( what, astGetFrame( fs, AST__BASE ), sf );
               check_attributes( what, astGetFrame( fs, AST__CURRENT ), bf );
               transform( astGetMapping( fs, AST__BASE, AST__CURRENT ), 2, dir,
                          2, out );
               check_same( what, out, want, 1.0E-9 );
               transform( convert( bf, sf ), 2, want, 2, back );
               check_same( what, back, dir, 1.0E-9 );

/* A Frame that is found has all the values that were used, unless it has its
   own. */
               map = find( sf, bf, &frm );
               transform( map, 2, dir, 2, out );
               check_same( what, out, want, 1.0E-9 );
               check_observation( what, frm, full_body );
               check_text( what, astGetC( frm, "System" ), systems[ isys ] );
               check_text( what, astGetC( frm, "Domain" ), "BODY" );

/* So it can be used by itself. */
               transform( convert( frm, give( sky( skies[ isky ], "UseDefs=1" ),
                                              i, -1 ) ), 2, out, 2, back );
               check_same( what, back, dir, 1.0E-9 );
               transform( convert( full_body, sky( "HPC", "UseDefs=1" ) ), 2,
                          want, 2, mid );
               transform( convert( frm, sky( "HPC", "UseDefs=1" ) ), 2, out, 2,
                          back );
               check( what, back[ 0 ], mid[ 0 ], 1.0E-12 );
               check( what, back[ 1 ], mid[ 1 ], 1.0E-12 );
               if( j == 0 ) check_same( what, back, centre, 1.0E-9 );

/* The other way round. */
               map = find( bf, sf, &frm );
               transform( map, 2, want, 2, back );
               check_same( what, back, dir, 1.0E-9 );
               check_observation( what, frm, full_sky );
               check_text( what, astGetC( frm, "Class" ), "SkyFrame" );
               check_text( what, astGetC( frm, "System" ),
                           astGetC( full_sky, "System" ) );
               check_text( what, astGetC( frm, "Domain" ), "SKY" );
               transform( convert( frm, fixed ), 2, back, 2, out );
               transform( convert( full_sky, fixed ), 2, dir, 2, mid );
               check_same( what, out, mid, 1.0E-9 );
               transform( convert( frm, bare_body( "FIXED", "UseDefs=1" ) ), 2,
                          back, 2, out );
               check_same( what, out, mid, 1.0E-9 );
               check_error( what, 0 );
            }
         }
      }
   }
   astEnd;
}

/* If neither Frame has an Epoch, both use the default of the SkyFrame, which
   is B1950 rather than J2000 for some systems. */
static void test_default_epoch( void ) {
   static const char *const skies[ 2 ] = { "FK4", "ICRS" };
   static const char *const epochs[ 2 ] = { "Epoch=B1950", "Epoch=J2000" };
   AstBodyFrame *bf;
   AstFrame *frm;
   AstSkyFrame *sf;
   const double centre[ 2 ] = { 0.05*D2R, 0.07*D2R };
   double back[ 2 ];
   double dir[ 2 ];
   double out[ 2 ];
   double want[ 2 ];
   int i;
   int isys;

   astBegin;
   for( i = 0; i < 2; i++ ) {
      transform( convert( sky( "HPC", epochs[ i ] ),
                          sky( skies[ i ], epochs[ i ] ) ), 2, centre, 2, dir );
      for( isys = 0; isys < 2; isys++ ) {
         sf = sky( skies[ i ], "UseDefs=1" );
         bf = bare_body( systems[ isys ], "UseDefs=1" );
         transform( convert( sky( skies[ i ], epochs[ i ] ),
                             bare_body( systems[ isys ], epochs[ i ] ) ), 2,
                    dir, 2, want );
         check( epochs[ i ], want[ 0 ] != AST__BAD, 1, 0.0 );
         transform( convert( sf, bf ), 2, dir, 2, out );
         check_same( epochs[ i ], out, want, 1.0E-9 );
         transform( convert( bf, sf ), 2, want, 2, back );
         check_same( epochs[ i ], back, dir, 1.0E-9 );
         transform( find( bf, sf, &frm ), 2, want, 2, back );
         check_same( epochs[ i ], back, dir, 1.0E-9 );

/* A BodyFrame that is found can be used by itself. */
         transform( find( sf, bf, &frm ), 2, dir, 2, out );
         check_same( epochs[ i ], out, want, 1.0E-9 );
         transform( convert( frm, sky( "HPC", "UseDefs=1" ) ), 2, out, 2,
                    back );
         check( epochs[ i ], back[ 0 ], centre[ 0 ], 1.0E-9 );
         check( epochs[ i ], back[ 1 ], centre[ 1 ], 1.0E-9 );
      }
   }
   check_error( "default Epoch", 0 );
   astEnd;
}

/* The Frames returned by astFindFrame. */
static void test_found( void ) {
   static const int perm[ 2 ] = { 2, 1 };
   AstBodyFrame *bf;
   AstBodyFrame *want_body;
   AstFrame *frm;
   AstFrameSet *fs;
   AstSkyFrame *sf;
   AstSkyFrame *want_sky;
   double back[ 2 ];
   double in[ 2 ] = { 0.05*D2R, 0.07*D2R };
   double out[ 2 ];
   double swap[ 2 ];
   double want[ 2 ];

   astBegin;

/* The text that describes the axes comes from the template, or is that of the
   system which has been found. */
   sf = sky_at( "HPC", CRAFT );
   astSet( sf, "Title=An image,Label(1)=X,Symbol(2)=Y,Format(1)=ddd:mm" );
   bf = bare_body( "STONYHURST", "NegLon=0" );
   astSet( bf, "Label(2)=Up,MaxAxes=3,MinAxes=1" );
   find( sf, bf, &frm );
   want_body = body( "STONYHURST", CRAFT );
   astSet( want_body, "Label(2)=Up,NegLon=0" );
   check_attributes( "found BodyFrame", frm, want_body );
   check( "MaxAxes", frm && astTest( frm, "MaxAxes" ), 0, 0.0 );
   check( "MinAxes", frm && astTest( frm, "MinAxes" ), 0, 0.0 );

   astSet( bf, "Title=Spots,Symbol(1)=L" );
   set_all( (AstObject *) bf, EPOCH );
   set_all( (AstObject *) bf, GROUND );
   sf = sky( "GALACTIC", "SunRadius=6.96E8" );
   astSet( sf, "Label(1)=Longitude,MaxAxes=3" );
   find( bf, sf, &frm );
   want_sky = sky_at( "GALACTIC", GROUND );
   astSet( want_sky, "Label(1)=Longitude,SunRadius=6.96E8" );
   check_attributes( "found SkyFrame", frm, want_sky );
   check( "MaxAxes", frm && astTest( frm, "MaxAxes" ), 0, 0.0 );

/* The order of the axes is that of the template, or that of the target if the
   PreserveAxes attribute says so. */
   sf = sky_at( "HPC", CRAFT );
   bf = body( "STONYHURST", CRAFT );
   transform( convert( sf, bf ), 2, in, 2, want );
   astPermAxes( bf, perm );
   transform( find( sf, bf, &frm ), 2, in, 2, out );
   check( "LonAxis", frm && astGetI( frm, "LonAxis" ) == 2, 1, 0.0 );
   check( "LonAxis", out[ 1 ], want[ 0 ], 1.0E-14 );
   check( "LonAxis", out[ 0 ], want[ 1 ], 1.0E-14 );
   transform( find( bf, sf, &frm ), 2, out, 2, back );
   check( "LonAxis", frm && astGetI( frm, "LonAxis" ) == 1, 1, 0.0 );
   check( "LonAxis", back[ 0 ], in[ 0 ], 1.0E-12 );
   check( "LonAxis", back[ 1 ], in[ 1 ], 1.0E-12 );

   astSet( bf, "PreserveAxes=1,Label(1)=Latitude" );
   transform( find( sf, bf, &frm ), 2, in, 2, out );
   check( "PreserveAxes", frm && astGetI( frm, "LonAxis" ) == 1, 1, 0.0 );
   if( frm ) check_text( "PreserveAxes", astGetC( frm, "Label(2)" ),
                         "Latitude" );
   check( "PreserveAxes", out[ 0 ], want[ 0 ], 1.0E-14 );
   check( "PreserveAxes", out[ 1 ], want[ 1 ], 1.0E-14 );
   astSet( bf, "PreserveAxes=0" );
   astSet( sf, "PreserveAxes=1" );
   swap[ 0 ] = want[ 1 ];
   swap[ 1 ] = want[ 0 ];
   transform( find( bf, sf, &frm ), 2, swap, 2, back );
   check( "PreserveAxes", frm && astGetI( frm, "LonAxis" ) == 2, 1, 0.0 );
   check( "PreserveAxes", back[ 1 ], in[ 0 ], 1.0E-12 );
   check( "PreserveAxes", back[ 0 ], in[ 1 ], 1.0E-12 );

/* The Permute attribute of the template can forbid a change of order. */
   astSet( sf, "PreserveAxes=0,Permute=0" );
   check( "Permute", astFindFrame( bf, sf, " " ) == NULL, 1, 0.0 );
   astSet( bf, "Permute=0" );
   check( "Permute", astFindFrame( sf, bf, " " ) == NULL, 1, 0.0 );
   astPermAxes( bf, perm );
   check( "Permute", astFindFrame( sf, bf, " " ) != NULL, 1, 0.0 );
   check( "Permute", astFindFrame( bf, sf, " " ) != NULL, 1, 0.0 );

/* So can its Domain, or the list of domains. */
   sf = sky_at( "HPC", CRAFT );
   bf = body( "STONYHURST", CRAFT );
   check( "Domain", astFindFrame( sf, bf, "BODY" ) != NULL, 1, 0.0 );
   check( "Domain", astFindFrame( sf, bf, "SKY" ) == NULL, 1, 0.0 );
   check( "Domain", astFindFrame( bf, sf, "SKY" ) != NULL, 1, 0.0 );
   check( "Domain", astFindFrame( bf, sf, "BODY" ) == NULL, 1, 0.0 );
   astSet( bf, "Domain=BODY" );
   check( "Domain", astFindFrame( sf, bf, " " ) == NULL, 1, 0.0 );
   check( "Domain", convert( sf, bf ) != NULL, 1, 0.0 );
   check( "Domain", convert( bf, sf ) != NULL, 1, 0.0 );

/* A Domain that was given to describe an image is not one for the Sun. */
   astSet( sf, "Domain=HELIOPROJECTIVE" );
   astClear( bf, "Domain" );
   find( sf, bf, &frm );
   check_text( "Domain", frm ? astGetC( frm, "Domain" ) : NULL, "BODY" );
   check( "Domain", convert( sf, bf ) != NULL, 1, 0.0 );
   check( "Domain", convert( bf, sf ) != NULL, 1, 0.0 );

/* Offset coordinates are converted to a direction first. */
   sf = sky_at( "HPC", CRAFT );
   astSetD( sf, "SkyRef(1)", 0.001 );
   astSetD( sf, "SkyRef(2)", 0.002 );
   astSet( sf, "SkyRefIs=Origin" );
   bf = bare_body( "STONYHURST", "UseDefs=1" );
   in[ 0 ] = 0.0;
   in[ 1 ] = 0.0;
   transform( convert( sf, bf ), 2, in, 2, out );
   back[ 0 ] = 0.001;
   back[ 1 ] = 0.002;
   transform( convert( sky_at( "HPC", CRAFT ), bf ), 2, back, 2, want );
   check_same( "SkyRefIs", out, want, 1.0E-9 );
   transform( convert( bf, sf ), 2, want, 2, back );
   check_same( "SkyRefIs", back, in, 1.0E-12 );
   astSet( sf, "AlignOffset=1" );
   transform( convert( bf, sf ), 2, want, 2, back );
   check_same( "AlignOffset", back, in, 1.0E-12 );
   transform( find( bf, sf, &frm ), 2, want, 2, back );
   check_same( "AlignOffset", back, in, 1.0E-12 );
   if( frm ) check_text( "AlignOffset", astGetC( frm, "SkyRefIs" ), "Origin" );

/* Alignment in Stonyhurst coordinates is for the date of each Frame. */
   sf = sky_at( "HPC", "UseDefs=1" );
   bf = bare_body( "STONYHURST", LATER );
   astSet( bf, "AlignSystem=STONYHURST" );
   in[ 0 ] = 0.001;
   in[ 1 ] = 0.002;
   transform( convert( sf, bf ), 2, in, 2, out );
   transform( convert( sf, body( "STONYHURST", "UseDefs=1" ) ), 2, in, 2,
              want );
   check_same( "AlignSystem", out, want, 1.0E-9 );
   transform( convert( bf, sf ), 2, out, 2, back );
   check_same( "AlignSystem", back, in, 1.0E-12 );
   fs = astFindFrame( sf, bf, " " );
   check_text( "AlignSystem", fs ? astGetC( fs, "AlignSystem" ) : NULL,
               "STONYHURST" );
   check_error( "found", 0 );
   astEnd;
}

/* Join Frames in the order given by a list of letters: B for a BodyFrame, S
   for a SkyFrame, W for a SpecFrame. Each has values that show which it is. */
static AstFrame *join( const char *kinds ) {
   AstFrame *next;
   AstFrame *result = NULL;
   char title[ 20 ];
   int n = 0;

   for( ; *kinds; kinds++ ) {
      next = ( *kinds == 'B' ) ? (AstFrame *) body( "FIXED", CRAFT ) :
             ( *kinds == 'S' ) ? (AstFrame *) sky_at( "HPC", CRAFT ) :
                                 (AstFrame *) astSpecFrame( "System=WAVE" );
      snprintf( title, sizeof( title ), "%c%d", *kinds, ++n );
      astSetC( next, "Title", title );
      result = result ? (AstFrame *) astCmpFrame( result, next, " " ) : next;
   }
   return result;
}

/* Check which axes of a target are found by astFindFrame. The first of them is
   "axis", or zero if nothing should be found. */
static void check_found( const char *kinds, void *target, void *template,
                         int axis, const char *class ) {
   AstFrame *frm;
   AstFrame *picked = NULL;
   AstMapping *map;
   double in[ 6 ];
   double out[ 2 ];
   double want[ 2 ];
   int i;
   int picks[ 2 ];
   int n = astGetI( target, "Naxes" );

/* All the axes have the same good value, apart from those expected, which give
   a position that can be seen. */
   for( i = 0; i < n; i++ ) in[ i ] = 0.0002;
   if( axis ) {
      picks[ 0 ] = axis;
      picks[ 1 ] = axis + 1;
      picked = astPickAxes( target, 2, picks, NULL );
      if( astIsABodyFrame( picked ) ) {
         in[ axis - 1 ] = CARR( 1 )*D2R;
         in[ axis ] = LAT( 1 )*D2R;
      } else {
         in[ axis - 1 ] = 0.001;
         in[ axis ] = 0.002;
      }
   }
   map = find( target, template, &frm );
   check( kinds, map != NULL, axis > 0, 0.0 );
   if( !map || !axis ) return;
   check_text( kinds, astGetC( frm, "Class" ), class );
   transform( map, n, in, 2, out );
   transform( convert( picked, template ), 2, in + axis - 1, 2, want );
   check( kinds, want[ 0 ] != AST__BAD, 1, 0.0 );
   check( kinds, out[ 0 ], want[ 0 ], 1.0E-12 );
   check( kinds, out[ 1 ], want[ 1 ], 1.0E-12 );
}

/* A search prefers the kind of Frame that was asked for. */
static void test_prefer( void ) {
   static const struct {
      const char *kinds;                     /* The Frames in a CmpFrame */
      int sky;                               /* First axis for a SkyFrame */
      int body;                              /* First axis for a BodyFrame */
   } lists[] = {
      { "BS", 3, 1 }, { "SB", 1, 3 }, { "WBS", 4, 2 }, { "WSB", 2, 4 },
      { "BWS", 4, 1 }, { "SWB", 1, 4 }, { "BSW", 3, 1 }, { "SBW", 1, 3 },
      { "BBS", 5, 1 }, { "SSB", 1, 5 }, { "BW", 1, 1 }, { "WB", 2, 2 },
      { "SW", 1, 1 }, { "WS", 2, 2 }, { "BB", 1, 1 }, { "SS", 1, 1 },
      { "W", 0, 0 }, { "WW", 0, 0 }
   };
   static const double zoom = 1.0;
   AstBodyFrame *bf;
   AstFrame *cmp;
   AstFrame *grid;
   AstFrameSet *fs;
   AstSkyFrame *sf;
   char what[ 100 ];
   double in[ 4 ] = { 0.001, 0.002, 2.5, 0.2 };
   double out[ 4 ];
   double want[ 4 ];
   int i;
   int j;
   int k;
   int match[ 6 ];

   astBegin;
   sf = sky_at( "ICRS", CRAFT );
   astSet( sf, "MaxAxes=6,MinAxes=1" );
   bf = body( "STONYHURST", CRAFT );
   astSet( bf, "MaxAxes=6,MinAxes=1" );
   for( i = 0; i < (int)( sizeof( lists )/sizeof( lists[ 0 ] ) ); i++ ) {
      cmp = join( lists[ i ].kinds );
      check_found( lists[ i ].kinds, cmp, sf, lists[ i ].sky, "SkyFrame" );
      check_found( lists[ i ].kinds, cmp, bf, lists[ i ].body, "BodyFrame" );

/* The same with the CmpFrame inside a FrameSet. */
      j = astGetI( cmp, "Naxes" );
      fs = astFrameSet( astFrame( j, "Domain=PIXEL" ), " " );
      astAddFrame( fs, AST__BASE, astZoomMap( j, zoom, " " ), cmp );
      check_found( lists[ i ].kinds, fs, sf, lists[ i ].sky, "SkyFrame" );
      check_found( lists[ i ].kinds, fs, bf, lists[ i ].body, "BodyFrame" );

/* Matching the axes of two Frames makes the same choice. */
      astMatchAxes( cmp, sky_at( "HPC", CRAFT ), match );
      check( lists[ i ].kinds, match[ 0 ], lists[ i ].sky, 0.0 );
      astMatchAxes( cmp, body( "FIXED", CRAFT ), match );
      check( lists[ i ].kinds, match[ 0 ], lists[ i ].body, 0.0 );
      check_error( lists[ i ].kinds, 0 );
   }

/* A value that is only needed to use the wrong Frame is not needed, and a
   Frame that could not be converted to the wrong one is still found. */
   for( i = 0; i < 2; i++ ) {
      sf = astSkyFrame( "UseDefs=0,MaxAxes=4" );
      bf = astBodyFrame( "UseDefs=0,MaxAxes=4" );
      cmp = (AstFrame *) ( i ?
               astCmpFrame( astSkyFrame( "UseDefs=0" ),
                            astBodyFrame( "UseDefs=0" ), " " ) :
               astCmpFrame( astBodyFrame( "UseDefs=0" ),
                            astSkyFrame( "UseDefs=0" ), " " ) );
      check( "UseDefs", astFindFrame( cmp, sf, " " ) != NULL, 1, 0.0 );
      check( "UseDefs", astFindFrame( cmp, bf, " " ) != NULL, 1, 0.0 );
      check_error( "UseDefs", 0 );
      cmp = (AstFrame *) ( i ?
               astCmpFrame( astSkyFrame( "System=UNKNOWN" ),
                            astBodyFrame( " " ), " " ) :
               astCmpFrame( astBodyFrame( " " ),
                            astSkyFrame( "System=UNKNOWN" ), " " ) );
      sf = astSkyFrame( "System=UNKNOWN,MaxAxes=4" );
      check( "Unknown", astFindFrame( cmp, sf, " " ) != NULL, 1, 0.0 );
      sf = astSkyFrame( "System=ICRS,MaxAxes=4" );
      check( "Unknown", astFindFrame( cmp, sf, " " ) == NULL, 1, 0.0 );
   }

/* Two Frames of a FrameSet, either of which may be the current Frame. The
   current Frame is searched first, but only the other is of the right kind. */
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 2; j++ ) {
         grid = astFrame( 2, "Domain=PIXEL" );
         fs = astFrameSet( grid, " " );
         sf = sky_at( "HPC", CRAFT );
         bf = body( "FIXED", CRAFT );
         astAddFrame( fs, 1, astUnitMap( 2, " " ), ( i & 1 ) ? (AstFrame *) sf :
                                                             (AstFrame *) bf );
         astAddFrame( fs, 1, astUnitMap( 2, " " ), ( i & 1 ) ? (AstFrame *) bf :
                                                             (AstFrame *) sf );
         k = ( ( i & 1 ) == j ) ? 3 : 2;
         astSetI( fs, "Current", ( i & 2 ) ? 3 : 2 );
         check( "FrameSet", astFindFrame( fs, j ? (AstFrame *) bf :
                                                  (AstFrame *) sf, " " ) !=
                            NULL, 1, 0.0 );
         check( "FrameSet", astGetI( fs, "Current" ), k, 0.0 );

/* Alignment uses the Frame of the right kind too. It is recorded as the base
   Frame. */
         astSetI( fs, "Current", ( i & 2 ) ? 3 : 2 );
         check( "FrameSet", astConvert( fs, j ? (AstFrame *) bf :
                                                (AstFrame *) sf, " " ) !=
                            NULL, 1, 0.0 );
         check( "FrameSet", astGetI( fs, "Base" ), k, 0.0 );
         astSetI( fs, "Base", 1 );
         check( "FrameSet", astConvert( j ? (AstFrame *) bf : (AstFrame *) sf,
                                        fs, " " ) != NULL, 1, 0.0 );
         check( "FrameSet", astGetI( fs, "Base" ), k, 0.0 );
         astSetI( fs, "Base", 1 );

/* If there is only one Frame that can be used, it is. */
         astRemoveFrame( fs, k );
         check( "FrameSet", astFindFrame( fs, j ? (AstFrame *) bf :
                                                  (AstFrame *) sf, " " ) !=
                            NULL, 1, 0.0 );
         check( "FrameSet", astGetI( fs, "Current" ), 2, 0.0 );
         check( "FrameSet", convert( fs, j ? (AstFrame *) bf :
                                             (AstFrame *) sf ) != NULL, 1,
                0.0 );
      }
   }
   check_error( "FrameSet", 0 );

/* Like is paired with like, even if the axes of either CmpFrame may not be
   permuted. */
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 2; j++ ) {
         for( k = 0; k < 4; k++ ) {
            snprintf( what, sizeof( what ), "pairs %d %d %d", i, j, k );
            cmp = join( i ? "SB" : "BS" );
            grid = join( j ? "SB" : "BS" );
            if( ( k & 1 ) && i != j ) astSet( cmp, "Permute=0" );
            if( k & 2 ) astSet( grid, "Permute=0" );
            if( k == 3 && i != j ) continue;
            transform( convert( cmp, grid ), 4, in, 4, out );
            check( what, out[ 0 ], in[ ( i == j ) ? 0 : 2 ], 1.0E-12 );
            check( what, out[ 1 ], in[ ( i == j ) ? 1 : 3 ], 1.0E-12 );
            check( what, out[ 2 ], in[ ( i == j ) ? 2 : 0 ], 1.0E-12 );
            check( what, out[ 3 ], in[ ( i == j ) ? 3 : 1 ], 1.0E-12 );
         }
      }
   }

/* A component of a CmpFrame is matched with its own kind. */
   for( i = 0; i < 2; i++ ) {
      transform( convert( sky_at( "HPC", CRAFT ), join( i ? "SB" : "BS" ) ), 2,
                 in, 4, out );
      check( "component", out[ i ? 0 : 2 ], in[ 0 ], 1.0E-12 );
      check( "component", out[ i ? 2 : 0 ] == AST__BAD, 1, 0.0 );
      transform( convert( body( "FIXED", CRAFT ), join( i ? "SB" : "BS" ) ), 2,
                 in, 4, out );
      check( "component", out[ i ? 2 : 0 ], in[ 0 ], 1.0E-12 );
      check( "component", out[ i ? 0 : 2 ] == AST__BAD, 1, 0.0 );
   }

/* If there are not enough of either kind, Frames are paired in order. */
   in[ 0 ] = CARR( 1 )*D2R;
   in[ 1 ] = LAT( 1 )*D2R;
   in[ 2 ] = 0.001;
   in[ 3 ] = 0.002;
   transform( convert( join( "BS" ), join( "SS" ) ), 4, in, 4, out );
   transform( convert( body( "FIXED", CRAFT ), sky_at( "HPC", CRAFT ) ), 2, in,
              2, want );
   check( "BS to SS", want[ 0 ]/D2R, tx[ 0 ], 1.0E-6 );
   check( "BS to SS", out[ 0 ], want[ 0 ], 1.0E-12 );
   check( "BS to SS", out[ 1 ], want[ 1 ], 1.0E-12 );
   check( "BS to SS", out[ 2 ], in[ 2 ], 1.0E-12 );
   check( "BS to SS", out[ 3 ], in[ 3 ], 1.0E-12 );
   transform( convert( join( "SS" ), join( "BS" ) ), 4, out, 4, want );
   check( "SS to BS", remainder( want[ 0 ] - in[ 0 ], 2.0*AST__DPI ), 0.0,
          1.0E-9 );
   check( "SS to BS", want[ 1 ], in[ 1 ], 1.0E-9 );
   check( "SS to BS", want[ 2 ], in[ 2 ], 1.0E-12 );
   check_error( "prefer", 0 );
   astEnd;
}

/* The Mapping from the pixels of a picture to its coordinates, with position
   zero at pixel (100,100). It only has an inverse if "oneway" is zero. */
static AstMapping *pixel_map( double scale, int oneway ) {
   const char *inv[ 2 ] = { "a", "b" };
   const char *fwd[ 2 ];
   char text[ 2 ][ 60 ];
   double ina[ 2 ] = { 100.0, 100.0 };
   double inb[ 2 ] = { 101.0, 101.0 };
   double outa[ 2 ] = { 0.0, 0.0 };
   double outb[ 2 ];

   if( oneway ) {
      snprintf( text[ 0 ], sizeof( text[ 0 ] ), "x=(a-100)*%.10g", scale );
      snprintf( text[ 1 ], sizeof( text[ 1 ] ), "y=(b-100)*%.10g", scale );
      fwd[ 0 ] = text[ 0 ];
      fwd[ 1 ] = text[ 1 ];
      return (AstMapping *) astMathMap( 2, 2, 2, fwd, 2, inv, " " );
   }
   outb[ 0 ] = scale;
   outb[ 1 ] = scale;
   return (AstMapping *) astWinMap( 2, ina, inb, outa, outb, " " );
}

/* A picture of the Sun or the sky, with the pixels as Frame 1. */
static AstFrameSet *picture( const char *domain, void *frm, double scale ) {
   AstFrameSet *fs = astFrameSet( astFrame( 2, "Domain=%s", domain ), " " );
   astAddFrame( fs, 1, pixel_map( scale, 0 ), (AstFrame *) frm );
   return fs;
}

/* Two pictures are aligned through the coordinates that they have in common,
   which are considered in order. */
static void test_pictures( void ) {
   static const char *const domains[ 2 ] = { "GRID", "PIXEL" };
   static const char *const lists[] = { "", "SKY,,", "BODY,,", "SKY,BODY,," };
   const double pixel[ 2 ] = { 120.0, 130.0 };
   const double far_pixel[ 2 ] = { 600.0, 650.0 };
   AstBodyFrame *fixed;
   AstBodyFrame *ston;
   AstFrameSet *fs[ 2 ];
   AstMapping *map;
   AstMapping *tofixed;
   AstMapping *toicrs;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   char what[ 100 ];
   double centre[ 2 ] = { 0.5, 0.5 };
   double ends[ 2 ][ 2 ];
   double got[ 2 ];
   double pos[ 2 ];
   double want[ 2 ];
   int base;
   int cur;
   int i;
   int ibody;
   int inv;
   int isky;
   int k;
   int lone;
   int oneway;
   int way;

   astBegin;
   hpc = sky_at( "HPC", CRAFT );
   icrs = sky_at( "ICRS", CRAFT );
   ston = body( "STONYHURST", CRAFT );
   fixed = body( "FIXED", CRAFT );
   tofixed = convert( hpc, fixed );
   toicrs = convert( hpc, icrs );

/* An image of the sky and a map of the Sun, each with its pixels as the
   current Frame. The base Frames are considered first, so it does not matter
   if the Frames that describe the pixels could also be aligned. */
   pos[ 0 ] = 20.0E-5;
   pos[ 1 ] = 30.0E-5;
   transform( convert( hpc, ston ), 2, pos, 2, want );
   want[ 0 ] = 100.0 + want[ 0 ]/0.01;
   want[ 1 ] = 100.0 + want[ 1 ]/0.01;
   for( k = 0; k < 2; k++ ) {
      for( i = 0; i < 4; i++ ) {
         for( way = 0; way < 2; way++ ) {
            snprintf( what, sizeof( what ), "pictures, %s, \"%s\", %d",
                      domains[ k ], lists[ i ], way );
            fs[ 0 ] = picture( "GRID", hpc, 1.0E-5 );
            fs[ 1 ] = picture( domains[ k ], ston, 0.01 );
            astInvert( fs[ 0 ] );
            astInvert( fs[ 1 ] );
            map = (AstMapping *) astConvert( fs[ way ], fs[ 1 - way ],
                                             lists[ i ] );
            transform( map, 2, way ? want : pixel, 2, got );
            check( what, got[ 0 ], way ? pixel[ 0 ] : want[ 0 ], 1.0E-6 );
            check( what, got[ 1 ], way ? pixel[ 1 ] : want[ 1 ], 1.0E-6 );
            check( what, astGetI( fs[ 0 ], "Base" ), 2, 0.0 );
            check( what, astGetI( fs[ 1 ], "Base" ), 2, 0.0 );
         }
      }
   }

/* An image of the sky that also has positions on the Sun is converted to
   other coordinates of the sky without using those positions, which would lose
   all of the image that is off the disc. This does not depend on the order of
   the Frames, or on which are the base and current Frames. */
   for( ibody = 2; ibody < 4; ibody++ ) {
      isky = 5 - ibody;
      for( base = 1; base < 4; base++ ) {
         for( cur = 1; cur < 4; cur++ ) {
            for( inv = 0; inv < 2; inv++ ) {
               for( lone = 0; lone < 2; lone++ ) {
                  for( way = 0; way < 2; way++ ) {
                     if( cur == base ) continue;
                     snprintf( what, sizeof( what ),
                               "sky and Sun %d %d %d %d %d %d", ibody, base,
                               cur, inv, lone, way );
                     fs[ 0 ] = astFrameSet( astFrame( 2, "Domain=PIXEL" ),
                                            " " );
                     for( i = 2; i < 4; i++ ) {
                        map = pixel_map( 1.0E-5, 0 );
                        if( i == ibody ) {
                           map = (AstMapping *) astCmpMap( map, tofixed, 1,
                                                           " " );
                           astAddFrame( fs[ 0 ], 1, map, fixed );
                        } else {
                           astAddFrame( fs[ 0 ], 1, map, hpc );
                        }
                     }
                     if( inv ) astInvert( fs[ 0 ] );
                     astSetI( fs[ 0 ], "Base", base );
                     astSetI( fs[ 0 ], "Current", cur );
                     fs[ 1 ] = lone ? (AstFrameSet *) icrs :
                                      picture( "GRID", icrs, 1.0E-5 );

/* Use a pixel that is off the disc if it has a value in the current Frame. */
                     transform( pixel_map( 1.0E-5, 0 ), 2,
                                ( cur == ibody ) ? pixel : far_pixel, 2, pos );
                     transform( toicrs, 2, pos, 2, want );
                     transform( astGetMapping( fs[ 0 ], 1, cur ), 2,
                                ( cur == ibody ) ? pixel : far_pixel, 2, pos );
                     map = (AstMapping *) astConvert( fs[ way ], fs[ 1 - way ],
                                                      "" );
                     transform( map, 2, way ? want : pos, 2, got );
                     if( way && cur == 1 ) {
                        check( what, got[ 0 ], pos[ 0 ], 1.0E-6 );
                        check( what, got[ 1 ], pos[ 1 ], 1.0E-6 );
                     } else {
                        check_same( what, got, way ? pos : want, 1.0E-9 );
                     }
                     check( what, astGetI( fs[ 0 ], "Base" ), isky, 0.0 );

/* A search for a Frame of either kind finds one of that kind. */
                     astSetI( fs[ 0 ], "Base", base );
                     check( what, astFindFrame( fs[ 0 ], icrs, "" ) != NULL, 1,
                            0.0 );
                     check( what, astGetI( fs[ 0 ], "Current" ), isky, 0.0 );
                     astSetI( fs[ 0 ], "Current", cur );
                     check( what, astFindFrame( fs[ 0 ], ston, "" ) != NULL, 1,
                            0.0 );
                     check( what, astGetI( fs[ 0 ], "Current" ), ibody, 0.0 );
                  }
               }
            }
         }
      }
   }
   check_error( "sky and Sun", 0 );

/* The Frames that describe pixels do not take the place of the coordinates of
   the sky, even if they are considered earlier. */
   transform( pixel_map( 1.0E-5, 0 ), 2, far_pixel, 2, pos );
   for( i = 0; i < 4; i++ ) {
      for( way = 0; way < 2; way++ ) {
         snprintf( what, sizeof( what ), "pixels, \"%s\", %d", lists[ i ],
                   way );
         fs[ 0 ] = astFrameSet( astFrame( 2, "Domain=GRID" ), " " );
         map = pixel_map( 1.0E-5, 0 );
         astAddFrame( fs[ 0 ], 1, astCmpMap( map, toicrs, 1, " " ), icrs );
         astAddFrame( fs[ 0 ], 1, astCmpMap( map, tofixed, 1, " " ), fixed );
         astAddFrame( fs[ 0 ], 1, astShiftMap( 2, centre, " " ),
                      astFrame( 2, "Domain=PIXEL" ) );
         astSetI( fs[ 0 ], "Base", 3 );
         fs[ 1 ] = picture( "GRID", hpc, 2.0E-5 );
         astInvert( fs[ 1 ] );
         ends[ 0 ][ 0 ] = far_pixel[ 0 ] + 0.5;
         ends[ 0 ][ 1 ] = far_pixel[ 1 ] + 0.5;
         ends[ 1 ][ 0 ] = 100.0 + pos[ 0 ]/2.0E-5;
         ends[ 1 ][ 1 ] = 100.0 + pos[ 1 ]/2.0E-5;
         map = (AstMapping *) astConvert( fs[ way ], fs[ 1 - way ],
                                          lists[ i ] );
         transform( map, 2, ends[ way ], 2, got );
         check( what, got[ 0 ], ends[ 1 - way ][ 0 ], 1.0E-6 );
         check( what, got[ 1 ], ends[ 1 - way ][ 1 ], 1.0E-6 );
         check( what, astGetI( fs[ 0 ], "Base" ), 2, 0.0 );
         check( what, astGetI( fs[ 1 ], "Base" ), 2, 0.0 );
      }
   }
   check_error( "pixels", 0 );

/* The positions on the Sun are used if those on the sky would give a Mapping
   without an inverse, unless that is so for both. */
   for( oneway = 0; oneway < 4; oneway++ ) {
      snprintf( what, sizeof( what ), "no inverse %d", oneway );
      fs[ 0 ] = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      map = pixel_map( 1.0E-5, oneway & 1 );
      astAddFrame( fs[ 0 ], 1, astCmpMap( map, tofixed, 1, " " ), fixed );
      astAddFrame( fs[ 0 ], 1, pixel_map( 1.0E-5, oneway/2 ), hpc );
      astSetI( fs[ 0 ], "Base", 2 );
      astSetI( fs[ 0 ], "Current", 1 );
      map = (AstMapping *) astConvert( fs[ 0 ], icrs, "" );
      transform( map, 2, pixel, 2, got );
      transform( pixel_map( 1.0E-5, 0 ), 2, pixel, 2, pos );
      transform( toicrs, 2, pos, 2, want );
      check_same( what, got, want, 1.0E-9 );
      check( what, astGetI( fs[ 0 ], "Base" ), ( oneway == 2 ) ? 2 : 3, 0.0 );
      astSetI( fs[ 0 ], "Base", 1 );
      astSetI( fs[ 0 ], "Current", 2 );
      map = (AstMapping *) astFindFrame( fs[ 0 ], icrs, "" );
      transform( map, 2, pixel, 2, got );
      check_same( what, got, want, 1.0E-9 );
      check( what, astGetI( fs[ 0 ], "Current" ), ( oneway == 2 ) ? 2 : 3,
             0.0 );
   }
   check_error( "no inverse", 0 );
   astEnd;
}

/* If UseDefs is zero in either Frame, conversion between them needs a value
   for the Epoch and for every part of the position of the observer. A value
   in either Frame is enough. */
static void test_surface_usedefs( void ) {
   static const struct {
      const char *epoch;
      const char *obs;
      const char *missing;                   /* Attribute that is reported */
   } sets[] = {
      { NULL, NULL, "\"Epoch\"" },
      { NULL, CRAFT, "\"Epoch\"" },
      { EPOCH, NULL, "\"SunObsLon\"" },
      { EPOCH, "SunObsLat=1,SunObsDist=1.5E11", "\"SunObsLon\"" },
      { EPOCH, "SunObsLon=1,SunObsDist=1.5E11", "\"SunObsLat\"" },
      { EPOCH, "SunObsLon=1,SunObsLat=1", "\"SunObsDist\"" },
      { EPOCH, "SunObsLon=1,ObsLon=3,ObsLat=4", "\"SunObsLat\"" },
      { EPOCH, "ObsLon=3", "\"ObsLat\"" },
      { EPOCH, "ObsLat=3", "\"ObsLon\"" },
      { EPOCH, CRAFT, NULL },
      { EPOCH, GROUND, NULL },
      { EPOCH, "ObsLon=3,ObsLat=4", NULL }
   };
   static const char *const skies[] = { "HPC", "ICRS" };
   AstBodyFrame *bf;
   AstFrame *frm;
   AstMapping *map;
   AstSkyFrame *sf;
   char what[ 200 ];
   const char *missing;
   int i;
   int isky;
   int isys;
   int k;
   int way;

   astBegin;
   for( i = 0; i < (int)( sizeof( sets )/sizeof( sets[ 0 ] ) ); i++ ) {
      missing = sets[ i ].missing;
      for( isky = 0; isky < 2; isky++ ) {
         for( isys = 0; isys < 2; isys++ ) {

/* The Epoch and the observer are each put into one of the two Frames, and so
   is the zero value of UseDefs. */
            for( k = 0; k < 8; k++ ) {
               sf = sky( skies[ isky ], ( k & 1 ) ? "UseDefs=0" : "UseDefs=1" );
               bf = bare_body( systems[ isys ],
                               ( k & 1 ) ? "UseDefs=1" : "UseDefs=0" );
               if( sets[ i ].epoch ) {
                  set_all( ( k & 2 ) ? (AstObject *) sf : (AstObject *) bf,
                           sets[ i ].epoch );
               }
               if( sets[ i ].obs ) {
                  set_all( ( k & 4 ) ? (AstObject *) sf : (AstObject *) bf,
                           sets[ i ].obs );
               }
               for( way = 0; way < 4; way++ ) {
                  snprintf( what, sizeof( what ), "UseDefs %d %d %d %d %d", i,
                            isky, isys, k, way );
                  map = ( way == 0 ) ? convert( sf, bf ) :
                        ( way == 1 ) ? convert( bf, sf ) :
                        ( way == 2 ) ? find( sf, bf, &frm ) :
                                       find( bf, sf, &frm );
                  check( what, map != NULL, missing == NULL, 0.0 );
                  if( missing ) {
                     check( what, strstr( errors, missing ) != NULL, 1, 0.0 );
                     check_error( what, AST__NOVAL );
                  } else {
                     check_error( what, 0 );
                  }
               }
            }
         }
      }
   }
   astEnd;
}

/* A FrameSet that holds an image in both kinds of coordinates. */
static void test_surface_frameset( void ) {
   static const double scale = 5.0/3600.0*D2R;
   AstBodyFrame *bf;
   AstFrameSet *cvt;
   AstFrameSet *fs;
   AstSkyFrame *sf;
   const double x[ 2 ] = { 30.0, -20.0 };
   const char *const skies[] = { "ICRS", "HPR", "GALACTIC", "FK5", "HPC" };
   double dir[ 2 ];
   double lon0[ 2 ];
   double out[ 2 ];
   double pos[ 2 ];
   double shift;
   double want[ 2 ];
   int i;
   int isys;

   astBegin;
   for( isys = 0; isys < 2; isys++ ) {
      sf = sky_at( "HPC", GROUND );
      bf = body( systems[ isys ], GROUND );
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      astAddFrame( fs, 1, astZoomMap( 2, scale, " " ), sf );
      cvt = astConvert( sf, bf, " " );
      check( "FrameSet", cvt != NULL, 1, 0.0 );
      if( !cvt ) continue;
      astAddFrame( fs, 2, cvt, bf );

/* Change the system of the SkyFrame. The two Frames still agree. */
      transform( (AstMapping *) fs, 2, x, 2, pos );
      for( i = 0; i < 5; i++ ) {
         astSetI( fs, "Current", 2 );
         astSetC( fs, "System", skies[ i ] );
         transform( (AstMapping *) fs, 2, x, 2, dir );
         transform( convert( astGetFrame( fs, 2 ), astGetFrame( fs, 3 ) ), 2,
                    dir, 2, want );
         astSetI( fs, "Current", 3 );
         transform( (AstMapping *) fs, 2, x, 2, out );
         check_same( skies[ i ], out, pos, 1.0E-9 );
         check_same( skies[ i ], want, pos, 1.0E-9 );
      }

/* Change the system of the BodyFrame, and change it back. */
      shift = remainder( ( CARR( 3 ) - STON( 3 ) )*D2R, 2.0*AST__DPI );
      lon0[ 0 ] = pos[ 0 ] + ( isys ? shift : -shift );
      lon0[ 1 ] = pos[ 1 ];
      astSetC( fs, "System", systems[ 1 - isys ] );
      transform( (AstMapping *) fs, 2, x, 2, out );
      check_same( "System", out, lon0, 1.0E-7 );
      astSetI( fs, "Current", 2 );
      transform( (AstMapping *) fs, 2, x, 2, dir );
      check( "System", dir[ 0 ], x[ 0 ]*scale, 1.0E-12 );
      check( "System", dir[ 1 ], x[ 1 ]*scale, 1.0E-12 );
      transform( convert( astGetFrame( fs, 2 ), astGetFrame( fs, 3 ) ), 2, dir,
                 2, want );
      check_same( "System", want, out, 1.0E-9 );
      astSetI( fs, "Current", 3 );
      astSetC( fs, "System", systems[ isys ] );
      transform( (AstMapping *) fs, 2, x, 2, out );
      check_same( "System", out, pos, 1.0E-9 );

/* A new Epoch for the BodyFrame leaves each feature where it was. Its
   Stonyhurst longitude is then that at the new date. */
      set_all( (AstObject *) fs, LATER );
      transform( (AstMapping *) fs, 2, x, 2, out );
      transform( convert( bf, astGetFrame( fs, 3 ) ), 2, pos, 2, want );
      check_same( "Epoch", out, want, 1.0E-9 );
      check( "Epoch", fabs( remainder( out[ 0 ] - pos[ 0 ], 2.0*AST__DPI ) ) >
                      0.1, isys, 0.0 );
      set_all( (AstObject *) fs, EPOCH );

/* A new Epoch for the SkyFrame moves the image with the Sun on the sky, as
   when there is another SkyFrame in place of the BodyFrame. No pixel moves on
   the Sun. */
      astSetI( fs, "Current", 2 );
      set_all( (AstObject *) fs, LATER );
      transform( (AstMapping *) fs, 2, x, 2, out );
      check_same( "Epoch", out, dir, 1.0E-12 );
      astSetI( fs, "Current", 3 );
      transform( (AstMapping *) fs, 2, x, 2, out );
      check_same( "Epoch", out, pos, 1.0E-9 );
   }
   check_error( "FrameSet", 0 );
   astEnd;
}

/* If a BodyFrame has no date or observer of its own, the Frame returned by
   astFindFrame has those that were used. If that Frame is put into a FrameSet,
   the FrameSet stays right when the system of the Frame is changed. */
static void test_found_frameset( void ) {
   const double x[ 2 ] = { 30.0, -20.0 };
   AstFrame *frm;
   AstFrameSet *found;
   AstFrameSet *fs;
   AstSkyFrame *hpc;
   double out[ 2 ];
   double want[ 2 ];
   int isys;

   astBegin;
   for( isys = 0; isys < 2; isys++ ) {
      hpc = sky_at( "HPC", CRAFT );
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      astAddFrame( fs, 1, astZoomMap( 2, 5.0/3600.0*D2R, " " ), hpc );
      found = astFindFrame( hpc, bare_body( systems[ isys ], "UseDefs=1" ),
                            "" );
      check( "found", found != NULL, 1, 0.0 );
      if( !found ) continue;
      frm = astGetFrame( found, AST__CURRENT );
      check_observation( "found", frm, hpc );
      astAddFrame( fs, 2, found, frm );
      transform( astGetMapping( fs, 1, 2 ), 2, x, 2, out );
      transform( convert( hpc, bare_body( systems[ 1 - isys ], "UseDefs=1" ) ),
                 2, out, 2, want );
      check( "found", want[ 0 ] != AST__BAD, 1, 0.0 );
      astSetC( fs, "System", systems[ 1 - isys ] );
      transform( (AstMapping *) fs, 2, x, 2, out );
      check_same( "found", out, want, 1.0E-9 );
   }
   check_error( "found", 0 );
   astEnd;
}

/* Labels, symbols, titles and formatted values. */
static void test_text( void ) {
   AstBodyFrame *bf;
   AstBodyFrame *ston;
   AstFrame *frm;
   char long_text[ 1000 ];
   double pos[ 2 ] = { 0.0, 0.0 };
   double value;
   int n;

   astBegin;
   bf = astBodyFrame( " " );
   check_text( "Label(1)", astGetC( bf, "Label(1)" ), "Carrington longitude" );
   check_text( "Label(2)", astGetC( bf, "Label(2)" ),
               "Heliographic latitude" );
   check_text( "Symbol(1)", astGetC( bf, "Symbol(1)" ), "Lon" );
   check_text( "Symbol(2)", astGetC( bf, "Symbol(2)" ), "Lat" );
   check_text( "Title", astGetC( bf, "Title" ),
               "Carrington heliographic coordinates" );
   check( "Title", astTest( bf, "Title" ), 0, 0.0 );

   ston = body( "STONYHURST", "UseDefs=1" );
   check_text( "Label(1)", astGetC( ston, "Label(1)" ),
               "Stonyhurst longitude" );
   check_text( "Label(2)", astGetC( ston, "Label(2)" ),
               "Heliographic latitude" );
   check( "Title", !strncmp( astGetC( ston, "Title" ),
                             "Stonyhurst heliographic coordinates", 35 ), 1,
          0.0 );

/* Decimal degrees. */
   check_text( "astFormat", astFormat( bf, 1, 203.15948*D2R ), "203.1595" );
   check_text( "astFormat", astFormat( bf, 2, -22.914452*D2R ), "-22.9145" );
   check_text( "astFormat", astFormat( ston, 1, -40.123022*D2R ), "-40.1230" );
   pos[ 0 ] = -156.84052*D2R;
   astNorm( bf, pos );
   check_text( "astFormat", astFormat( bf, 1, pos[ 0 ] ), "203.1595" );
   pos[ 0 ] = 319.876978*D2R;
   astNorm( ston, pos );
   check_text( "astFormat", astFormat( ston, 1, pos[ 0 ] ), "-40.1230" );
   n = astUnformat( bf, 1, "203.15948", &value );
   check( "astUnformat", n, 9, 0.0 );
   check( "astUnformat", value, 203.15948*D2R, 1.0E-12 );

/* Values that are set are used in place of the defaults. */
   astSet( bf, "Label(1)=Longitude,Symbol(2)=B,Title=Spots" );
   astSet( bf, "Format(1)=ddd:mm" );
   check_text( "Label(1)", astGetC( bf, "Label(1)" ), "Longitude" );
   check_text( "Symbol(2)", astGetC( bf, "Symbol(2)" ), "B" );
   check_text( "Title", astGetC( bf, "Title" ), "Spots" );
   check_text( "astFormat", astFormat( bf, 1, 203.5*D2R ), "203:30" );
   astSet( bf, "Projection=orthographic" );
   astClear( bf, "Title" );
   check_text( "Title", astGetC( bf, "Title" ),
               "Carrington heliographic coordinates; orthographic projection" );

/* A Title that is too long is cut short. */
   memset( long_text, 'P', sizeof( long_text ) - 1 );
   long_text[ sizeof( long_text ) - 1 ] = '\0';
   astSetC( bf, "Projection", long_text );
   n = (int) strlen( astGetC( bf, "Title" ) );
   check( "long Title", n > 100 && n < (int) sizeof( long_text ), 1, 0.0 );

/* Text that describes one system is not given to another. */
   for( n = 0; n < 2; n++ ) {
      ston = body( systems[ n ], "UseDefs=1" );
      astSet( ston, "Label(1)=Mine,Title=Mine" );
      frm = astGetFrame( astFindFrame( ston, body( systems[ 1 - n ],
                                                   "UseDefs=1" ), " " ),
                         AST__CURRENT );
      check_text( "other system", astGetC( frm, "Label(1)" ),
                  n ? "Carrington longitude" : "Stonyhurst longitude" );
      check( "other system", astTest( frm, "Title" ), 0, 0.0 );
      frm = astGetFrame( astFindFrame( ston, body( systems[ n ],
                                                   "UseDefs=1" ), " " ),
                         AST__CURRENT );
      check_text( "same system", astGetC( frm, "Label(1)" ), "Mine" );
   }
   check_error( "text", 0 );
   astEnd;
}

/* Geometry on the sphere. */
static void test_sphere( void ) {
   static const double lons[] = { 0.0, 10.0, 179.0, 181.0, 359.0, 365.0, 725.0,
                                  -1.0, -179.0, -190.0, -400.0 };
   AstBodyFrame *bf;
   AstSkyFrame *sf;
   double a[ 2 ] = { 0.0, 0.0 };
   double b[ 2 ] = { 0.0, 90.0*D2R };
   double got[ 2 ];
   double want[ 2 ];
   double lo;
   int i;
   int ineg;
   int isys;

   astBegin;
   sf = astSkyFrame( "System=UNKNOWN" );
   for( isys = 0; isys < 2; isys++ ) {
      bf = body( isys ? "STONYHURST" : "FIXED", "UseDefs=1" );
      check( "astDistance", astDistance( bf, a, b ), AST__DPIBY2, 1.0E-14 );
      b[ 0 ] = 120.0*D2R;
      check( "astDistance", astDistance( bf, a, b ), AST__DPIBY2, 1.0E-14 );
      b[ 0 ] = 1.0;
      b[ 1 ] = 0.7;
      a[ 0 ] = 6.0;
      a[ 1 ] = -0.6;
      check( "astDistance", astDistance( bf, a, b ), astDistance( sf, a, b ),
             1.0E-14 );
      astOffset( bf, a, b, 0.4, got );
      astOffset( sf, a, b, 0.4, want );
      check( "astOffset", astDistance( sf, got, want ), 0.0, 1.0E-14 );
      check( "astOffset", astDistance( bf, a, got ), 0.4, 1.0E-14 );
      a[ 0 ] = 0.0;
      a[ 1 ] = 0.0;
      b[ 0 ] = 0.0;
      b[ 1 ] = 90.0*D2R;

/* Normalised longitudes, with NegLon at its default, and set to both
   values. */
      for( ineg = -1; ineg < 2; ineg++ ) {
         if( ineg >= 0 ) astSetI( bf, "NegLon", ineg );
         lo = ( ineg == 1 || ( ineg == -1 && isys == 1 ) ) ? -180.0 : 0.0;
         for( i = 0; i < (int)( sizeof( lons )/sizeof( lons[ 0 ] ) ); i++ ) {
            got[ 0 ] = lons[ i ]*D2R;
            got[ 1 ] = 0.3;
            astNorm( bf, got );
            check( "astNorm", got[ 0 ] >= lo*D2R - 1.0E-14 &&
                              got[ 0 ] <= ( lo + 360.0 )*D2R + 1.0E-14, 1,
                   0.0 );
            check( "astNorm", remainder( got[ 0 ] - lons[ i ]*D2R,
                                         2.0*AST__DPI ), 0.0, 1.0E-13 );
            check( "astNorm", got[ 1 ], 0.3, 0.0 );
         }

/* A position beyond a pole. */
         got[ 0 ] = 20.0*D2R;
         got[ 1 ] = 100.0*D2R;
         astNorm( bf, got );
         check( "astNorm", got[ 0 ], ( lo < 0.0 ? -160.0 : 200.0 )*D2R,
                1.0E-13 );
         check( "astNorm", got[ 1 ], 80.0*D2R, 1.0E-13 );
      }
   }
   check_error( "sphere", 0 );
   astEnd;
}

/* The Regions used by the tests below. */
#define NREGION 4

static const char *const names[ NREGION ] = { "Circle", "Box", "Polygon",
                                              "Ellipse" };

static AstRegion *region( int i, void *frame ) {
   static const double centre[ 2 ] = { 0.2, 1.1 };
   static const double corner[ 2 ] = { 0.9, 1.35 };
   static const double axes[ 2 ] = { 0.6, 0.3 };
   static const double angle = 0.4;
   static const double points[ 2 ][ 3 ] = { { 4.0, 2.2, 0.2 },
                                            { 1.1, 1.0, 0.9 } };

   if( i == 0 ) return (AstRegion *) astCircle( frame, 0, centre, corner,
                                                NULL, " " );
   if( i == 1 ) return (AstRegion *) astBox( frame, 0, centre, corner, NULL,
                                             " " );
   if( i == 2 ) return (AstRegion *) astPolygon( frame, 3, 3,
                                                 (const double *) points, NULL,
                                                 " " );
   return (AstRegion *) astEllipse( frame, 1, centre, axes, &angle, NULL,
                                    " " );
}

/* Regions are the same as those in a SkyFrame. */
static void test_regions( void ) {
   static const double triangle[ 2 ][ 3 ] = { { 0.9, 1.0, 1.1 },
                                              { 0.0, 0.2, 0.0 } };
   AstBodyFrame *bf;
   AstMapping *map;
   AstRegion *body_reg;
   AstRegion *reg;
   AstRegion *sky_reg;
   double lbnd1[ 2 ];
   double lbnd2[ 2 ];
   double out[ 6 ];
   double pos[ 2 ];
   double ubnd1[ 2 ];
   double ubnd2[ 2 ];
   int i;
   int inside;
   int j;
   int k;
   int step;

   astBegin;
   bf = body( "FIXED", "UseDefs=1" );
   map = convert( bf, body( "STONYHURST", "UseDefs=1" ) );
   for( i = 0; i < NREGION; i++ ) {
      body_reg = region( i, bf );
      sky_reg = region( i, astSkyFrame( "System=UNKNOWN" ) );
      check( names[ i ], astGetI( body_reg, "Bounded" ), 1, 0.0 );
      check( names[ i ], astGetI( body_reg, "Bounded" ),
             astGetI( sky_reg, "Bounded" ), 0.0 );

/* The Frame that a Region holds is a BodyFrame, and changing its system
   leaves the Region where it was. */
      check_text( names[ i ], astGetC( astGetRegionFrame( body_reg ),
                                       "Class" ), "BodyFrame" );
      reg = astCopy( body_reg );
      astSetC( reg, "System", "STONYHURST" );
      check_text( names[ i ], astGetC( reg, "Label(1)" ),
                  "Stonyhurst longitude" );

      inside = 0;
      for( j = 0; j < 36; j++ ) {
         for( k = -8; k <= 8; k++ ) {
            pos[ 0 ] = 10.0*j*D2R;
            pos[ 1 ] = 10.0*k*D2R;
            astTranN( body_reg, 1, 2, 1, pos, 1, 2, 1, out );
            astTranN( sky_reg, 1, 2, 1, pos, 1, 2, 1, out + 2 );
            astTranN( map, 1, 2, 1, pos, 1, 2, 1, pos );
            astTranN( reg, 1, 2, 1, pos, 1, 2, 1, out + 4 );
            step = ( out[ 0 ] != AST__BAD );
            check( names[ i ], step, out[ 2 ] != AST__BAD, 0.0 );
            check( names[ i ], step, out[ 4 ] != AST__BAD, 0.0 );
            inside += step;
         }
      }
      check( names[ i ], inside > 10 && inside < 400, 1, 0.0 );

      astGetRegionBounds( body_reg, lbnd1, ubnd1 );
      astGetRegionBounds( sky_reg, lbnd2, ubnd2 );
      check( names[ i ], lbnd1[ 0 ], lbnd2[ 0 ], 1.0E-12 );
      check( names[ i ], lbnd1[ 1 ], lbnd2[ 1 ], 1.0E-12 );
      check( names[ i ], ubnd1[ 0 ], ubnd2[ 0 ], 1.0E-12 );
      check( names[ i ], ubnd1[ 1 ], ubnd2[ 1 ], 1.0E-12 );

/* Overlap allows for the difference in system. */
      check( names[ i ], astOverlap( body_reg, reg ), 5, 0.0 );
      check_error( names[ i ], 0 );
   }

/* The vertices of a Polygon go clockwise around its inside, when longitude
   increases to the right. */
   reg = (AstRegion *) astPolygon( bf, 3, 3, (const double *) triangle, NULL,
                                   " " );
   pos[ 0 ] = 1.0;
   pos[ 1 ] = 0.1;
   astTranN( reg, 1, 2, 1, pos, 1, 2, 1, out );
   check( "vertices", out[ 0 ] != AST__BAD, 1, 0.0 );
   pos[ 0 ] = 4.0;
   astTranN( reg, 1, 2, 1, pos, 1, 2, 1, out );
   check( "vertices", out[ 0 ] == AST__BAD, 1, 0.0 );

/* A Region on the sky cannot be compared with one on a body. */
   check( "astOverlap", astOverlap( region( 0, bf ),
                                    region( 0, astSkyFrame( " " ) ) ), 0,
          0.0 );
   check_error( "regions", 0 );
   astEnd;
}

/* Create a FrameSet that gives the current Frame to an image that is centred
   on longitude 20 degrees and latitude 10 degrees, with one degree pixels. If
   "tan" is set, the image is a tangent plane projection. */
static AstFrameSet *image( void *frm, int tan ) {
   static const double ina[ 2 ] = { 50.0, 50.0 };
   static const double inb[ 2 ] = { 60.0, 60.0 };
   double outa[ 2 ] = { 20.0*D2R, 10.0*D2R };
   double outb[ 2 ] = { 30.0*D2R, 20.0*D2R };
   AstFrameSet *fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
   AstMapping *map;
   AstMapping *proj;

   if( tan ) {
      outa[ 0 ] = 0.0;
      outa[ 1 ] = 0.0;
      outb[ 0 ] = 10.0*D2R;
      outb[ 1 ] = 10.0*D2R;
   }
   map = (AstMapping *) astWinMap( 2, ina, inb, outa, outb, " " );
   if( tan ) {
      proj = (AstMapping *) astWcsMap( 2, AST__TAN, 1, 2, " " );
      astInvert( proj );
      map = (AstMapping *) astCmpMap( map, proj, 1, " " );
   }
   astAddFrame( fs, AST__BASE, map, (AstFrame *) frm );
   return fs;
}

/* Check whether conversions exist between two Frames. */
static void check_related( const char *what, void *a, void *b, int related ) {
   check( what, astConvert( a, b, " " ) != NULL, related, 0.0 );
   check( what, astConvert( b, a, " " ) != NULL, related, 0.0 );
   check( what, astConvert( a, b, "BODY,SKY," ) != NULL, related, 0.0 );
   check( what, astFindFrame( a, b, " " ) != NULL, related, 0.0 );
   check( what, astFindFrame( b, a, " " ) != NULL, related, 0.0 );
   check_error( what, 0 );
}

/* Check that a Region on a body cannot be used together with one on the sky.
   Neither describes all the positions of the other, since half of the body is
   hidden and most of the sky is not on its disc. */
static void check_regions_apart( const char *what, AstRegion *body_reg,
                                 AstRegion *sky_reg ) {
   AstKeyMap *coords;
   AstKeyMap *list;
   AstRegion *reg1;
   AstRegion *reg2;
   int i;

   for( i = 0; i < 2; i++ ) {
      reg1 = i ? body_reg : sky_reg;
      reg2 = i ? sky_reg : body_reg;
      check( what, astOverlap( reg1, reg2 ), 0, 0.0 );
      check_error( what, 0 );
      check( what, astCmpRegion( reg1, reg2, AST__AND, " " ) == NULL, 1, 0.0 );
      check_error( what, AST__INTRD );
      coords = astKeyMap( " " );
      astMapPut0A( coords, AST__STCVALUE, reg2, NULL );
      check( what, astStcSearchLocation( reg1, 1, &coords, " " ) == NULL, 1,
             0.0 );
      check_error( what, AST__STCKEY );
      list = astKeyMap( " " );
      astMapPut0A( list, "AREA", reg1, NULL );
      astMapPut0A( list, "COORDS", reg2, NULL );
      check( what, astWrite( astStcsChan( NULL, NULL, " " ), list ), 0, 0.0 );
      check_error( what, 0 );
   }
}

/* Positions on a body are not directions on the sky. One can be converted to
   the other if the system of the SkyFrame is known, but not if it is not, and
   nothing that needs a direction on the sky accepts a position on a body in
   its place. */
static void test_sky( void ) {
   static const struct {
      const char *settings;
      int known;                             /* Is the system known? */
      int domain;                            /* Is there a Domain? */
   } skies[] = {
      { "System=ICRS", 1, 0 }, { "System=HPC", 1, 0 },
      { "System=UNKNOWN", 0, 0 }, { "System=HPR,Domain=BODY", 1, 1 },
      { "Domain=BODY", 1, 1 }, { "System=AZEL,AlignSystem=AZEL", 1, 0 },
      { "SkyRefIs=Origin", 1, 0 }, { "System=UNKNOWN,Domain=BODY", 0, 1 }
   };
   static const struct {
      const char *settings;
      int domain;
   } bodies[] = {
      { "UseDefs=1", 0 }, { "System=STONYHURST", 0 }, { "Domain=SKY", 1 },
      { "System=STONYHURST,AlignSystem=STONYHURST", 0 }
   };
   AstBodyFrame *bf;
   AstFrame *any;
   AstFrame *grid;
   AstFrameSet *fs;
   AstFrameSet *fs2;
   AstSkyFrame *sf;
   AstSpecFrame *spec;
   AstRegion *reg;
   char what[ 200 ];
   int i;
   int ok;
   int ok_body;
   int ok_sky;
   int j;

   astBegin;
   spec = astSpecFrame( " " );
   for( i = 0; i < (int)( sizeof( skies )/sizeof( skies[ 0 ] ) ); i++ ) {
      for( j = 0; j < (int)( sizeof( bodies )/sizeof( bodies[ 0 ] ) ); j++ ) {
         snprintf( what, sizeof( what ), "%s and %s", skies[ i ].settings,
                   bodies[ j ].settings );
         sf = astSkyFrame( EPOCH );
         set_all( (AstObject *) sf, skies[ i ].settings );
         bf = body( "FIXED", bodies[ j ].settings );

/* Two Frames that each have a value for the Domain are only related if it is
   the same value. */
         ok = skies[ i ].known && !( skies[ i ].domain && bodies[ j ].domain );
         check_related( what, sf, bf, ok );
         check_text( what, astGetC( sf, "Class" ), "SkyFrame" );
         check_text( what, astGetC( bf, "Class" ), "BodyFrame" );

/* Held in other Objects. */
         check_related( what, astCmpFrame( sf, spec, " " ),
                        astCmpFrame( bf, spec, " " ), ok );
         check_related( what, astCmpFrame( spec, sf, " " ),
                        astCmpFrame( bf, spec, " " ), ok );
         check_related( what, astCmpFrame( sf, sf, " " ),
                        astCmpFrame( bf, bf, " " ), ok );
         check_related( what, image( sf, 0 ), bf, ok );
         check_related( what, sf, image( bf, 0 ), ok );
         check_related( what, region( 0, sf ), bf, ok );
         check_related( what, sf, region( 0, bf ), ok );
         check_related( what, region( 0, sf ), region( 0, bf ), ok );
         check_related( what, astCmpFrame( region( 0, sf ), spec, " " ),
                        astCmpFrame( bf, spec, " " ), ok );

/* The search of a CmpFrame for either. A CmpFrame does not have the Domain of
   one of its components. */
         astSetI( sf, "MaxAxes", 3 );
         astSetI( bf, "MaxAxes", 3 );
         ok_sky = skies[ i ].known && !skies[ i ].domain;
         ok_body = skies[ i ].known && !bodies[ j ].domain;
         check( what, astFindFrame( astCmpFrame( bf, spec, " " ), sf, " " )
                != NULL, ok_sky, 0.0 );
         check( what, astFindFrame( astCmpFrame( spec, bf, " " ), sf, " " )
                != NULL, ok_sky, 0.0 );
         check( what, astFindFrame( astCmpFrame( sf, spec, " " ), bf, " " )
                != NULL, ok_body, 0.0 );
         check( what, astFindFrame( astCmpFrame( spec, sf, " " ), bf, " " )
                != NULL, ok_body, 0.0 );
         check_error( what, 0 );

/* Regions. */
         check_regions_apart( what, region( 0, bf ), region( 1, sf ) );
      }
   }

/* FrameSets that both have a PIXEL Frame are aligned through that. */
   grid = astFrame( 2, "Domain=PIXEL" );
   fs = image( astSkyFrame( " " ), 0 );
   fs2 = image( astBodyFrame( " " ), 0 );
   check( "FrameSets", astConvert( fs, grid, "PIXEL" ) != NULL, 1, 0.0 );
   check( "FrameSets", astConvert( fs, fs2, "PIXEL" ) != NULL, 1, 0.0 );
   check( "FrameSets", astConvert( fs, fs2, "SKY,BODY" ) == NULL, 1, 0.0 );
   check_error( "FrameSets", 0 );

/* A basic Frame matches either, and takes no system from a BodyFrame. */
   any = astFrame( 2, " " );
   bf = body( "STONYHURST", "AlignSystem=STONYHURST" );
   fs = astConvert( any, bf, " " );
   check( "basic Frame", fs != NULL, 1, 0.0 );
   fs = astConvert( bf, any, " " );
   check( "basic Frame", fs != NULL, 1, 0.0 );
   if( fs ) {
      any = astGetFrame( fs, AST__CURRENT );
      check_text( "basic Frame", astGetC( any, "Class" ), "Frame" );
      check( "basic Frame", astTest( any, "System" ), 0, 0.0 );
      check( "basic Frame", astTest( any, "AlignSystem" ), 0, 0.0 );
   }
   check_error( "basic Frame", 0 );

/* Nor does a Region on a body accept a system of the sky. */
   reg = region( 0, bf );
   check_text( "Region", astGetC( reg, "System" ), "STONYHURST" );
   astSet( reg, "System=ICRS" );
   check_error( "Region", AST__ATTIN );
   check_text( "Region", astGetC( reg, "System" ), "STONYHURST" );
   astEnd;
}

/* Changes to the current Frame through a FrameSet. */
static void test_frameset( void ) {
   static const int perm[ 2 ] = { 2, 1 };
   AstBodyFrame *bf;
   AstFrameSet *fs;
   double shift;
   double x = 47.0;
   double y = 33.0;
   double lat;
   double lat0;
   double lon;
   double lon0;

   astBegin;
   shift = remainder( ( CARR( 1 ) - STON( 1 ) )*D2R,
                      2.0*AST__DPI );
   fs = image( body( "FIXED", CRAFT ), 0 );
   astTran2( fs, 1, &x, &y, 1, &lon0, &lat0 );
   astSet( fs, "System=STONYHURST" );
   check_text( "System", astGetC( fs, "System" ), "STONYHURST" );
   check_text( "Label(1)", astGetC( fs, "Label(1)" ),
               "Stonyhurst longitude" );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "longitude", remainder( lon0 - lon - shift, 2.0*AST__DPI ), 0.0,
          1.0E-7 );
   check( "latitude", lat, lat0, 1.0E-14 );

/* An unsupported system leaves the FrameSet as it was. */
   astSet( fs, "System=ICRS" );
   check_error( "System=ICRS", AST__ATTIN );
   check_text( "System", astGetC( fs, "System" ), "STONYHURST" );
   check( "Class", astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ), 1,
          0.0 );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "longitude", remainder( lon0 - lon - shift, 2.0*AST__DPI ), 0.0,
          1.0E-7 );
   astSet( fs, "SkyRefIs=Origin" );
   check_error( "SkyRefIs=Origin", AST__ATTIN );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "longitude", remainder( lon0 - lon - shift, 2.0*AST__DPI ), 0.0,
          1.0E-7 );

/* Going back restores the coordinates and the Mapping. */
   astClear( fs, "System" );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "longitude", lon, lon0, 1.0E-14 );
   check( "latitude", lat, lat0, 1.0E-14 );

/* The same, with latitude first. */
   astPermAxes( fs, perm );
   astSet( fs, "System=STONYHURST" );
   astTran2( fs, 1, &x, &y, 1, &lat, &lon );
   check( "permuted", remainder( lon0 - lon - shift, 2.0*AST__DPI ), 0.0,
          1.0E-7 );
   check( "permuted", lat, lat0, 1.0E-14 );
   astClear( fs, "System" );
   astPermAxes( fs, perm );

/* A new Epoch leaves the fixed coordinates of a pixel, and moves the others
   by the rotation. */
   astSet( fs, "Epoch=MJD 59877.825488222414" );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "Epoch", lon, lon0, 1.0E-14 );
   fs = image( body( "STONYHURST", CRAFT ), 0 );
   astTran2( fs, 1, &x, &y, 1, &lon0, &lat0 );
   astSet( fs, "Epoch=MJD 59877.825488222414" );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   check( "Epoch", ( lon - lon0 )/D2R, 13.2, 0.1 );

/* UseDefs does not stop a change that needs no value. */
   bf = astBodyFrame( "UseDefs=0" );
   fs = image( bf, 0 );
   astSet( fs, "NegLon=1,Label(1)=Longitude" );
   check_error( "UseDefs", 0 );
   astEnd;
}

/* Text written by a Channel, and the part of it that is still to be read. */
static char channel_text[ 40000 ];
static const char *channel_next;

static void put_line( const char *line ) {
   size_t used = strlen( channel_text );
   snprintf( channel_text + used, sizeof( channel_text ) - used, "%s\n",
             line );
}

static const char *get_line( void ) {
   static char line[ 2000 ];
   const char *end = strchr( channel_next, '\n' );

   if( !end ) return NULL;
   snprintf( line, sizeof( line ), "%.*s", (int)( end - channel_next ),
             channel_next );
   channel_next = end + 1;
   return line;
}

/* Create a Channel of one of several types that can hold any Object. */
#define NCHANNEL 4

static AstChannel *new_channel( int type ) {
   channel_text[ 0 ] = '\0';
   if( type == 0 ) return astChannel( get_line, put_line, " " );
   if( type == 1 ) return (AstChannel *) astXmlChan( get_line, put_line, " " );
   if( type == 2 ) return (AstChannel *) astFitsChan( NULL, NULL,
                                                      "Encoding=NATIVE" );
   return (AstChannel *) astYamlChan( get_line, put_line,
                                      "YamlEncoding=NATIVE" );
}

/* All types of Channel keep a BodyFrame, or refuse it. */
static void test_channels( void ) {
   static const char *const frames[] = {
      "UseDefs=1", CRAFT, GROUND, "System=STONYHURST,NegLon=0,Body=Sun",
      "Domain=SKY"
   };
   AstBodyFrame *bf;
   AstChannel *chan;
   AstFrameSet *fs;
   AstMoc *moc;
   AstObject *obj;
   AstRegion *reg;
   AstTimeFrame *tf;
   char what[ 100 ];
   double lower = 1.0;
   double upper = 2.0;
   int i;
   int j;
   int n;

   astBegin;
   for( i = 0; i < (int)( sizeof( frames )/sizeof( frames[ 0 ] ) ); i++ ) {
      bf = body( "FIXED", frames[ i ] );
      for( j = 0; j < NCHANNEL; j++ ) {
         snprintf( what, sizeof( what ), "Channel %d, %s", j, frames[ i ] );
         chan = new_channel( j );
         n = astWrite( chan, bf );
         if( astStatus == AST__NOYAML ) {
            astClearStatus;
            continue;
         }
         check( what, n, 1, 0.0 );
         channel_next = channel_text;
         if( j == 2 ) astClear( chan, "Card" );
         obj = astRead( chan );
         check( what, obj && astEqual( obj, bf ), 1, 0.0 );
         check_attributes( what, obj, bf );
         check_error( what, 0 );
      }

/* The IVOA format of an XmlChan is only used for reading. */
      chan = new_channel( 1 );
      astSet( chan, "XmlFormat=IVOA" );
      astWrite( chan, region( 0, bf ) );
      check_error( "IVOA", 0 );
      check( "IVOA", strstr( channel_text, "AstroCoord" ) == NULL &&
                     strstr( channel_text, "<SkyFrame" ) == NULL &&
                     strstr( channel_text, "<BodyFrame" ) != NULL, 1, 0.0 );

/* There is no Frame in the ASDF schema that could describe it. */
      channel_text[ 0 ] = '\0';
      chan = (AstChannel *) astYamlChan( NULL, put_line, "YamlEncoding=ASDF" );
      fs = image( bf, 0 );
      n = astWrite( chan, bf );
      if( astStatus == AST__NOYAML ) {
         astClearStatus;
      } else {
         check( "YamlChan", n, 0, 0.0 );
         check( "YamlChan", astWrite( chan, fs ), 0, 0.0 );
         check_text( "YamlChan", channel_text, "" );
         check( "YamlChan", astWrite( chan, image( astSkyFrame( " " ), 0 ) ),
                1, 0.0 );
      }
      check_error( "YamlChan", 0 );

/* STC-S has no frame for it, whatever the type of the Region. */
      for( j = 0; j < NREGION; j++ ) {
         reg = region( j, bf );
         channel_text[ 0 ] = '\0';
         chan = (AstChannel *) astStcsChan( NULL, put_line, " " );
         check( names[ j ], astWrite( chan, reg ), 0, 0.0 );
         check_text( names[ j ], channel_text, "" );
         check( names[ j ],
                astWrite( chan, region( j, astSkyFrame( " " ) ) ), 1, 0.0 );
         check_error( names[ j ], 0 );

/* A Moc holds directions on the sky. */
         moc = astMoc( "MaxOrder=5" );
         astAddRegion( moc, AST__OR, reg );
         check_error( names[ j ], AST__NOSKY );
         check( names[ j ], astGetI( moc, "MocLength" ), 0, 0.0 );
         astAddRegion( moc, AST__OR, astPrism( reg,
                       astInterval( astTimeFrame( " " ), &lower, &upper, NULL,
                                    " " ), " " ) );
         check_error( names[ j ], AST__NOSKY );
      }

/* Any other axes are written without it. */
      tf = astTimeFrame( " " );
      reg = (AstRegion *) astPrism( region( 0, bf ),
                                    astInterval( tf, &lower, &upper, NULL,
                                                 " " ), " " );
      channel_text[ 0 ] = '\0';
      chan = (AstChannel *) astStcsChan( NULL, put_line, " " );
      astWrite( chan, reg );
      check_error( "StcsChan", 0 );
      check( "StcsChan", strstr( channel_text, "Circle" ) == NULL &&
                         strstr( channel_text, "ICRS" ) == NULL, 1, 0.0 );
   }
   astEnd;
}

/* A pixel mask cannot be added to a Moc through a BodyFrame. */
static void test_moc( void ) {
   static const int dims[ 2 ] = { 10, 10 };
   static const double centre[ 2 ] = { 3.0, -0.5 };
   static const double radius = 0.2;
   static int array[ 100 ];
   AstMoc *moc;
   AstMoc *other;
   AstMoc *sky_moc;
   AstRegion *body_reg;
   AstRegion *sky_reg;
   int i;

   astBegin;
   array[ 55 ] = 1;
   moc = astMoc( "MaxOrder=5" );
   astAddPixelMaskI( moc, AST__OR, image( astBodyFrame( " " ), 1 ), 0.0,
                     AST__EQ, 0, 0, array, dims );
   check( "astAddPixelMask", astStatus, AST__NOSKY, 0.0 );
   check_error( "astAddPixelMask", AST__NOSKY );
   astAddPixelMaskI( moc, AST__OR, image( astSkyFrame( " " ), 1 ), 0.0,
                     AST__EQ, 0, 0, array, dims );
   check_error( "astAddPixelMask", 0 );

/* Any axes of the sky are found, whichever comes first. */
   sky_reg = region( 0, astSkyFrame( " " ) );
   sky_moc = astMoc( "MaxOrder=5" );
   astAddRegion( sky_moc, AST__OR, sky_reg );
   check( "Prism", astGetI( sky_moc, "MocLength" ) > 0, 1, 0.0 );
   other = astMoc( "MaxOrder=5" );
   astAddRegion( other, AST__OR, astCircle( astSkyFrame( " " ), 1, centre,
                                            &radius, NULL, " " ) );
   check( "Prism", astEqual( other, sky_moc ), 0, 0.0 );
   body_reg = (AstRegion *) astCircle( astBodyFrame( " " ), 1, centre, &radius,
                                       NULL, " " );
   for( i = 0; i < 2; i++ ) {
      moc = astMoc( "MaxOrder=5" );
      astAddRegion( moc, AST__OR, i ? astPrism( body_reg, sky_reg, " " ) :
                                      astPrism( sky_reg, body_reg, " " ) );
      check_error( "Prism", 0 );
      check( "Prism", astEqual( moc, sky_moc ), 1, 0.0 );
   }

/* Nor is a Moc the same as a Region on a body. */
   check( "astOverlap", astOverlap( moc, region( 0, astBodyFrame( " " ) ) ),
          0, 0.0 );
   check_error( "astOverlap", 0 );
   astEnd;
}

/* Has a FitsChan a card that contains the given text? */
static int has_text( AstFitsChan *fc, const char *text ) {
   char card[ 81 ];
   astClear( fc, "Card" );
   while( astFindFits( fc, "%f", card, 1 ) ) {
      if( strstr( card, text ) ) return 1;
   }
   return 0;
}

/* Nothing that is written to a FITS header suggests a position on the sky.
   The images are linear, a projection, and a projection written with the -TAB
   algorithm allowed. */
static void test_fits( void ) {
   static const char *const encodings[] = {
      "FITS-WCS", "FITS-PC", "FITS-IRAF", "FITS-AIPS", "FITS-AIPS++",
      "FITS-CLASS", "DSS"
   };
   static const char *const forbidden[] = {
      "-TAN", "RA-", "DEC-", "GLON", "HPLN", "HPLT", "RADESYS", "EQUINOX",
      "OBSGEO", "HGLN_OBS", "HGLT_OBS", "DSUN_OBS", "RSUN_REF", "SREF",
      "LONPOLE", "LATPOLE"
   };
   static const char *const frames[] = {
      ( "System=STONYHURST,SunRadius=6.96E8," GROUND ),
      ( "Domain=SKY," CRAFT )
   };
   static const double centre[ 2 ] = { -50.0, -50.0 };
   static const double fwd[] = { 1.0, 1, 1, 0,  2.0E-4, 1, 2, 0,
                                 1.0, 2, 0, 1,  1.0E-4, 2, 1, 1 };
   static const double inv[] = { 1.0, 1, 1, 0,  -2.0E-4, 1, 2, 0,
                                 1.0, 2, 0, 1,  -1.0E-4, 2, 1, 1 };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *map;
   AstMapping *proj;
   char ctype[ 80 ];
   char *value;
   char what[ 200 ];
   double got[ 2 ];
   double want[ 2 ];
   double x = 47.0;
   double y = 33.0;
   int i;
   int j;
   int k;
   int n;
   int tan;

   astBegin;
   for( i = 0; i < (int)( sizeof( frames )/sizeof( frames[ 0 ] ) ); i++ ) {
      bf = body( "FIXED", frames[ i ] );
      for( tan = 0; tan < 3; tan++ ) {
         fs = image( bf, tan > 0 );
         for( j = 0; j < (int)( sizeof( encodings )/sizeof( encodings[ 0 ] ) );
              j++ ) {
            if( tan == 2 && j > 0 ) break;
            snprintf( what, sizeof( what ), "%s, %s, %d", encodings[ j ],
                      frames[ i ], tan );
            fc = astFitsChan( NULL, NULL, " " );
            astSetC( fc, "Encoding", encodings[ j ] );
            astSetI( fc, "TabOK", tan == 2 );
            astSetFitsI( fc, "NAXIS1", 100, " ", 0 );
            astSetFitsI( fc, "NAXIS2", 100, " ", 0 );
            n = astWrite( fc, fs );
            check_error( what, 0 );
            for( k = 0; k < (int)( sizeof( forbidden )/
                                   sizeof( forbidden[ 0 ] ) ); k++ ) {
               if( has_text( fc, forbidden[ k ] ) ) {
                  printf( "%s has written %s\n", what, forbidden[ k ] );
                  nfail++;
               }
            }

/* The axes of a linear image have generic names. There is no way to write
   the projection of a sphere that is not the sky. */
            if( j == 0 ) {
               check( what, n, tan ? 0 : 1, 0.0 );
               if( tan == 0 ) {
                  astClear( fc, "Card" );
                  ctype[ 0 ] = '\0';
                  if( astGetFitsS( fc, "CTYPE1", &value ) ) {
                     snprintf( ctype, sizeof( ctype ), "%s", value );
                  }
                  check_text( what, ctype, "Lon" );
                  astClear( fc, "Card" );
                  back = astRead( fc );
                  check_error( what, 0 );
                  check( what, back != NULL, 1, 0.0 );
                  if( back ) {
                     frm = astGetFrame( back, AST__CURRENT );
                     check_text( what, astGetC( frm, "Class" ), "Frame" );
                     astTran2( fs, 1, &x, &y, 1, want, want + 1 );
                     astTran2( back, 1, &x, &y, 1, got, got + 1 );
                     check( what, got[ 0 ], want[ 0 ]/D2R, 1.0E-9 );
                     check( what, got[ 1 ], want[ 1 ]/D2R, 1.0E-9 );
                  }
               }
            }
         }

/* In the native encoding, nothing is lost. */
         fc = astFitsChan( NULL, NULL, "Encoding=NATIVE" );
         check( "NATIVE", astWrite( fc, fs ), 1, 0.0 );
         astClear( fc, "Card" );
         back = astRead( fc );
         check( "NATIVE", back && astEqual( back, fs ), 1, 0.0 );
         check_attributes( "NATIVE", back ? astGetFrame( back, AST__CURRENT ) :
                           NULL, bf );
      }
   }

/* A distorted image can be written for the sky, using SIP keywords. A reader
   would not use them for any other axes, so nothing is written. */
   for( i = 0; i < 3; i++ ) {
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      map = (AstMapping *) astCmpMap( astShiftMap( 2, centre, " " ),
                                      astPolyMap( 2, 2, 4, fwd, 4, inv, " " ),
                                      1, " " );
      map = (AstMapping *) astCmpMap( map, astZoomMap( 2, 2.0E-4, " " ), 1,
                                      " " );
      if( i == 0 ) {
         proj = (AstMapping *) astWcsMap( 2, AST__TAN, 1, 2, " " );
         astInvert( proj );
         map = (AstMapping *) astCmpMap( map, proj, 1, " " );
         astAddFrame( fs, AST__BASE, map, astSkyFrame( " " ) );
      } else {
         astAddFrame( fs, AST__BASE, map, body( "FIXED", i == 1 ? "UseDefs=1" :
                                                                  "Domain=SKY"
                                                ) );
      }
      fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,SipOK=1" );
      astSetFitsI( fc, "NAXIS1", 100, " ", 0 );
      astSetFitsI( fc, "NAXIS2", 100, " ", 0 );
      check( "SIP", astWrite( fc, fs ), i == 0, 0.0 );
      check( "SIP", has_text( fc, "A_ORDER" ), i == 0, 0.0 );
   }
   check_error( "FITS", 0 );
   astEnd;
}

/* The reference position of a spectrum is a direction on the sky. */
static void test_refpos( void ) {
   AstBodyFrame *bf;
   AstSpecFrame *spec;
   double lat = 0.0;
   double lon = 0.0;

   astBegin;
   bf = astBodyFrame( " " );
   spec = astSpecFrame( " " );
   astSetRefPos( spec, (AstSkyFrame *) bf, 1.0, 0.5 );
   check_error( "astSetRefPos", 0 );
   check( "astSetRefPos", astTest( spec, "RefRA" ), 0, 0.0 );
   astSetRefPos( spec, NULL, 1.0, 0.5 );
   astGetRefPos( spec, (AstSkyFrame *) bf, &lon, &lat );
   check_error( "astGetRefPos", 0 );
   check( "astGetRefPos", lon == AST__BAD && lat == AST__BAD, 1, 0.0 );
   astGetRefPos( spec, NULL, &lon, &lat );
   check( "astGetRefPos", lon, 1.0, 0.0 );
   astEnd;
}

/* The ends of the straight lines drawn by a Plot. */
#define MAXLINE 20000
static float lines[ MAXLINE ][ 2 ];
static int nline = 0;

static int record_line( AstKeyMap *grfcon, int n, const float *x,
                        const float *y ) {
   int i;
   (void) grfcon;
   for( i = 0; i < n && nline < MAXLINE; i++, nline++ ) {
      lines[ nline ][ 0 ] = x[ i ];
      lines[ nline ][ 1 ] = y[ i ];
   }
   return 1;
}

/* Draw the grid of an image, and return the number of positions saved. */
static int draw( void *frm, const char *options ) {
   static const float gbox[ 4 ] = { 0.0, 0.0, 1.0, 1.0 };
   static const double pbox[ 4 ] = { 0.5, 0.5, 100.5, 100.5 };
   AstPlot *plot = astPlot( image( frm, 1 ), gbox, pbox, "Grid=1,Grf=1" );

   set_all( (AstObject *) plot, options );
   astGrfSet( plot, "Line", (AstGrfFun) record_line );
   nline = 0;
   astGrid( plot );
   return nline;
}

/* A Plot draws the same grid as for a SkyFrame. */
static void test_plot( void ) {
   static const char *const bare = "Border=0,NumLab=0,TextLab=0,DrawTitle=0,"
                                   "MajTickLen=0,MinTickLen=0,Gap(1)=0.5,"
                                   "Gap(2)=0.5";
   static float saved[ MAXLINE ][ 2 ];
   double diff = 0.0;
   int i;
   int n;

   astBegin;
   n = draw( astSkyFrame( "System=UNKNOWN" ), bare );
   check( "astGrid", n > 100 && n < MAXLINE, 1, 0.0 );
   memcpy( saved, lines, sizeof( saved ) );
   check( "astGrid", draw( astBodyFrame( " " ), bare ), n, 0.0 );
   for( i = 0; i < n; i++ ) {
      diff += fabs( lines[ i ][ 0 ] - saved[ i ][ 0 ] );
      diff += fabs( lines[ i ][ 1 ] - saved[ i ][ 1 ] );
   }
   check( "astGrid", diff, 0.0, 1.0E-4 );

/* With labels, in both systems. */
   check( "astGrid", draw( body( "FIXED", CRAFT ), "Labelling=exterior" ) >
                     100, 1, 0.0 );
   check( "astGrid", draw( body( "STONYHURST", CRAFT ), "Labelling=interior" )
                     > 100, 1, 0.0 );
   check_error( "astGrid", 0 );
   astEnd;
}

/* Replace the first copy of some text in the dump of a Frame, and read the
   result. Check that this gives the error "code", or that it gives a Frame
   with the same attributes if "code" is zero. */
static void check_load( AstBodyFrame *bf, const char *old, const char *new,
                        int code ) {
   AstBodyFrame *copy;
   char *dump = astToString( bf );
   char *item = dump ? strstr( dump, old ) : NULL;
   char *text;

   check( old, item != NULL, 1, 0.0 );
   if( item ) {
      text = astMalloc( strlen( dump ) + strlen( new ) + 1 );
      sprintf( text, "%.*s%s%s", (int)( item - dump ), dump, new,
               item + strlen( old ) );
      copy = astFromString( text );
      check_error( new, code );
      check( new, copy == NULL, code != 0, 0.0 );
      if( !code ) check_attributes( new, copy, bf );
      text = astFree( text );
   }
   dump = astFree( dump );
}

/* Dumps that have been edited, most of them to give values that a BodyFrame
   cannot have. */
static void test_load( void ) {
   AstBodyFrame *bf;

   astBegin;
   bf = body( "STONYHURST", "Body=Sun,AlignSystem=STONYHURST" );
   astSet( bf, "SkyRefIs=Ignored" );
   check_load( bf, "Body = \"Sun\"", "Body = \" sun \"", 0 );
   check_load( bf, "Body = \"Sun\"", "Body = \"Moon\"", AST__ATTIN );
   check_load( bf, "System = \"STONYHURST\"", "System = \"ICRS\"",
               AST__ATTIN );
   check_load( bf, "AlSys = \"STONYHURST\"", "AlSys = \"ICRS\"",
               AST__ATTIN );
   check_load( bf, "SRefIs = \"Ignored\"", "SRefIs = \"Origin\"",
               AST__ATTIN );
   astEnd;
}

int main( void ) {
   astSetPutErr( save_error );
   test_class();
   test_status();
   test_systems();
   test_usedefs();
   test_axes();
   test_surface();
   test_centre();
   test_continuous();
   test_surface_edges();
   test_observation();
   test_default_epoch();
   test_found();
   test_prefer();
   test_pictures();
   test_surface_usedefs();
   test_surface_frameset();
   test_found_frameset();
   test_text();
   test_sphere();
   test_regions();
   test_sky();
   test_frameset();
   test_channels();
   test_moc();
   test_fits();
   test_refpos();
   test_plot();
   test_load();
   check_error( "end", 0 );

   if( nfail ) {
      printf( "%d check(s) failed\n", nfail );
      return 1;
   }
   printf( "All BodyFrame tests passed\n" );
   return 0;
}
