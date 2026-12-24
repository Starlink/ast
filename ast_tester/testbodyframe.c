/*
 *  Tests of the BodyFrame class. The reference positions on the Sun are
 *  those of testsolar.c, which were computed with sunpy.
 */
#include "ast.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D2R ( AST__DPI/180.0 )

/* The Epoch of the reference positions. */
#define EPOCH "Epoch=MJD 59876.825488222414"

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

/* Check that two Frames have the same attributes, and that the same ones are
   set. astEqual only compares the coordinates that the Frames describe. */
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
      snprintf( text, sizeof( text ), "%s", astGetC( want, attribs[ i ] ) );
      check_text( where, astGetC( got, attribs[ i ] ), text );
      if( strcmp( attribs[ i ], "Class" ) &&
          strcmp( attribs[ i ], "LonAxis" ) ) {
         check( where, astTest( got, attribs[ i ] ),
                astTest( want, attribs[ i ] ), 0.0 );
      }
   }
}

/* The attributes of a spacecraft, and of a telescope on the ground. */
#define CRAFT "SunObsLon=-21.8,SunObsLat=3.5,SunObsDist=9.3489464E10"
#define OTHER "SunObsLon=-63.500847,SunObsLat=4.9,SunObsDist=1.4893E11"
#define GROUND "ObsLon=-156.2564,ObsLat=20.7067,ObsAlt=3067"

/* The Carrington longitude, latitude and Stonyhurst longitude of a point on
   the Sun for several observers, in degrees. */
static const struct {
   const char *obs;
   double carr;
   double lat;
   double ston;
} cases[] = {
   { "UseDefs=1", 203.159480, -22.914452, 19.658705 },
   { CRAFT, 173.184102, -13.497293, -10.286385 },
   { OTHER, 139.708944, -23.123011, -43.791903 },
   { GROUND, 203.160411, -22.913047, 19.659639 }
};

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
                     ( cases[ 0 ].ston - cases[ 0 ].carr )*D2R, 2.0*AST__DPI ),
          0.0, 1.0E-7 );
   check( "SkyRef(2)", astGetD( bf, "SkyRef(2)" ), 0.4, 1.0E-14 );
   check_text( "Label(1)", astGetC( bf, "Label(1)" ), "Stonyhurst longitude" );
   check_text( "astSkyOffsetMap", mapping_class( astSkyOffsetMap( bf ) ),
               "UnitMap" );
   check_convert( "SkyRef", bf, body( "FIXED", "UseDefs=1" ), cases[ 0 ].ston,
                  10.0, cases[ 0 ].carr, 10.0, 1.0E-7 );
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
      check_convert( cases[ i ].obs, fixed, ston, cases[ i ].carr,
                     cases[ i ].lat, cases[ i ].ston, cases[ i ].lat, 1.0E-7 );
      check_convert( cases[ i ].obs, ston, fixed, cases[ i ].ston,
                     cases[ i ].lat, cases[ i ].carr, cases[ i ].lat, 1.0E-7 );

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
                     cases[ i ].carr, 0.0, cases[ i ].ston, 0.0, 1.0E-7 );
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
   check_convert( "observers", ston, ground, cases[ 1 ].ston, 0.1,
                  cases[ 1 ].carr - cases[ 3 ].carr + cases[ 3 ].ston, 0.1,
                  1.0E-7 );
   check_convert( "observers", ground, ston, cases[ 3 ].ston, 0.1,
                  cases[ 3 ].carr - cases[ 1 ].carr + cases[ 1 ].ston, 0.1,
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
   check_convert( "UseDefs", bf, fixed, cases[ 3 ].ston, 0.0, cases[ 3 ].carr,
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
   check_convert( "SunObsDist", bf, fixed, cases[ 1 ].ston, 0.0,
                  cases[ 1 ].carr, 0.0, 1.0E-7 );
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
   const double lon = cases[ 0 ].carr*D2R;
   const double lat = cases[ 0 ].lat*D2R;
   const double ston = cases[ 0 ].ston*D2R;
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

/* Labels, symbols, titles and formatted values. */
static void test_text( void ) {
   static const char *const systems[ 2 ] = { "FIXED", "STONYHURST" };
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

/* A SkyFrame Region cannot be compared with one on a body. */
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

/* Check that no conversion exists between two Frames. */
static void check_apart( const char *what, void *a, void *b ) {
   check( what, astConvert( a, b, " " ) == NULL, 1, 0.0 );
   check( what, astConvert( b, a, " " ) == NULL, 1, 0.0 );
   check( what, astConvert( a, b, "BODY,SKY," ) == NULL, 1, 0.0 );
   check( what, astFindFrame( a, b, " " ) == NULL, 1, 0.0 );
   check( what, astFindFrame( b, a, " " ) == NULL, 1, 0.0 );
   check_error( what, 0 );
}

/* Positions on a body are not directions on the sky. */
static void test_sky( void ) {
   static const char *const skies[] = {
      "System=ICRS", "System=HPC", "System=UNKNOWN", "System=HPR,Domain=BODY",
      "Domain=BODY", "System=AZEL,AlignSystem=AZEL", "SkyRefIs=Origin"
   };
   static const char *const bodies[] = {
      "UseDefs=1", "System=STONYHURST", "Domain=SKY",
      "System=STONYHURST,AlignSystem=STONYHURST"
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
   int j;

   astBegin;
   spec = astSpecFrame( " " );
   for( i = 0; i < (int)( sizeof( skies )/sizeof( skies[ 0 ] ) ); i++ ) {
      for( j = 0; j < (int)( sizeof( bodies )/sizeof( bodies[ 0 ] ) ); j++ ) {
         snprintf( what, sizeof( what ), "%s and %s", skies[ i ],
                   bodies[ j ] );
         sf = astSkyFrame( EPOCH );
         set_all( (AstObject *) sf, skies[ i ] );
         bf = body( "FIXED", bodies[ j ] );
         check_apart( what, sf, bf );
         check_text( what, astGetC( sf, "Class" ), "SkyFrame" );

/* Held in other Objects. */
         check_apart( what, astCmpFrame( sf, spec, " " ),
                      astCmpFrame( bf, spec, " " ) );
         check_apart( what, astCmpFrame( spec, sf, " " ),
                      astCmpFrame( bf, spec, " " ) );
         check_apart( what, astCmpFrame( sf, sf, " " ),
                      astCmpFrame( bf, bf, " " ) );
         check_apart( what, image( sf, 0 ), bf );
         check_apart( what, sf, image( bf, 0 ) );
         check_apart( what, region( 0, sf ), bf );
         check_apart( what, sf, region( 0, bf ) );
         check_apart( what, region( 0, sf ), region( 0, bf ) );
         check_apart( what, astCmpFrame( region( 0, sf ), spec, " " ),
                      astCmpFrame( bf, spec, " " ) );

/* The search of a CmpFrame for either. */
         astSetI( sf, "MaxAxes", 3 );
         astSetI( bf, "MaxAxes", 3 );
         check( what, astFindFrame( astCmpFrame( bf, spec, " " ), sf, " " )
                == NULL, 1, 0.0 );
         check( what, astFindFrame( astCmpFrame( spec, bf, " " ), sf, " " )
                == NULL, 1, 0.0 );
         check( what, astFindFrame( astCmpFrame( sf, spec, " " ), bf, " " )
                == NULL, 1, 0.0 );
         check( what, astFindFrame( astCmpFrame( spec, sf, " " ), bf, " " )
                == NULL, 1, 0.0 );
         check_error( what, 0 );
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
   shift = remainder( ( cases[ 1 ].carr - cases[ 1 ].ston )*D2R,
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
