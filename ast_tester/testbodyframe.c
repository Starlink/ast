/*
 *  Tests of the BodyFrame class.
 */
#include "ast.h"
#include "grf.h"
#include "solar_reference.h"
#include <ctype.h>
#include <float.h>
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

/* See if one string holds another. The first may be NULL. */
static int holds( const char *text, const char *part ) {
   return text && strstr( text, part );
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

/* Check the position of the observer in space that is held by an Object, in
   metres. If "want" is NULL there must be none. */
static void check_vector( const char *what, void *obj, const double *want,
                          double tol ) {
   static const char *const names[ 3 ] = { "ObsX", "ObsY", "ObsZ" };
   int i;

   if( !obj ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   for( i = 0; i < 3; i++ ) {
      check( what, astTest( obj, names[ i ] ), want != NULL, 0.0 );
      check( what, astGetD( obj, names[ i ] ), want ? want[ i ] : 0.0, tol );
   }
}

/* Get the attribute settings for an observer at a Stonyhurst longitude and
   latitude, in degrees, and a distance from the Sun, in metres, at a given
   Epoch. They are found by reading a FITS header. The returned string is
   replaced by the next call. */
static const char *observer_at( const char *epoch, double lon, double lat,
                                double dist ) {
   static const char *const cards[] = {
      "CTYPE1  = 'HPLN-TAN'", "CTYPE2  = 'HPLT-TAN'", "CRPIX1  = 1.0",
      "CRPIX2  = 1.0", "CRVAL1  = 0.0", "CRVAL2  = 0.0", "CDELT1  = 0.001",
      "CDELT2  = 0.001", "TIMESYS = 'TDB'"
   };
   static char result[ 150 ];
   AstFitsChan *fc;
   AstFrameSet *fs;
   double year;
   int i;

   astBegin;
   year = astGetD( astSkyFrame( "%s", epoch ), "Epoch" );
   fc = astFitsChan( NULL, NULL, " " );
   for( i = 0; i < (int)( sizeof( cards )/sizeof( *cards ) ); i++ ) {
      astPutFits( fc, cards[ i ], 0 );
   }
   astSetFitsF( fc, "MJD-OBS", 51544.5 + ( year - 2000.0 )*365.25, "", 0 );
   astSetFitsF( fc, "HGLN_OBS", lon, "", 0 );
   astSetFitsF( fc, "HGLT_OBS", lat, "", 0 );
   astSetFitsF( fc, "DSUN_OBS", dist, "", 0 );
   astClear( fc, "Card" );
   fs = astRead( fc );
   check( "observer", fs && astTest( fs, "ObsX" ), 1, 0.0 );
   result[ 0 ] = '\0';
   if( fs ) {
      snprintf( result, sizeof( result ), "ObsX=%.4f,ObsY=%.4f,ObsZ=%.4f",
                astGetD( fs, "ObsX" ), astGetD( fs, "ObsY" ),
                astGetD( fs, "ObsZ" ) );
   }
   astEnd;
   return result;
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

/* Transform a position with up to six axes. The result may replace the
   original position. */
static void transform( AstMapping *map, int nin, const double *in, int nout,
                       double *out ) {
   double work[ 6 ];
   int i;
   for( i = 0; i < nin; i++ ) work[ i ] = in[ i ];
   for( i = 0; i < nout; i++ ) out[ i ] = AST__BAD;
   if( map ) astTranN( map, 1, nin, 1, work, 1, nout, 1, out );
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
      "Class", "System", "AlignSystem", "Epoch", "NegLon", "Domain",
      "Title", "Label(1)", "Label(2)", "Symbol(1)", "Symbol(2)", "Format(1)",
      "Unit(1)", "Direction(1)", "ObsLon", "ObsLat", "ObsAlt", "ObsX",
      "ObsY", "ObsZ", "SunRadius", "SkyRefIs", "LonAxis"
   };
   static const char *const body_attribs[] = {
      "Body", "BodyCode", "LatType", "LonDir", "RadiusA", "RadiusB", "RadiusC"
   };
   const char *attrib;
   char text[ 1200 ];
   char where[ 300 ];
   int i;
   int n = (int)( sizeof( attribs )/sizeof( attribs[ 0 ] ) );
   int nbody = (int)( sizeof( body_attribs )/sizeof( body_attribs[ 0 ] ) );

   for( i = 0; i < ( astIsABodyFrame( want ) ? n + nbody : n ); i++ ) {
      attrib = i < n ? attribs[ i ] : body_attribs[ i - n ];
      snprintf( where, sizeof( where ), "%s, %s", what, attrib );
      if( !got ) {
         check( where, 0, 1, 0.0 );
         return;
      }
      snprintf( text, sizeof( text ), "%s", astGetC( want, attrib ) );
      check_text( where, astGetC( got, attrib ), text );
      if( strcmp( attrib, "Class" ) && strcmp( attrib, "LonAxis" ) ) {
         check( where, astTest( got, attrib ), astTest( want, attrib ), 0.0 );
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
   check_error( "Body, Moon", 0 );
   check_text( "Body, Moon", astGetC( bf, "Body" ), "Moon" );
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
   check_vector( "observers", fs, NULL, 0.0 );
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
   check_vector( "astFindFrame", later, craft_vec, 0.0 );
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
   check( "UseDefs", strstr( errors, "\"ObsX\"" ) != NULL, 1, 0.0 );
   check( "UseDefs", strstr( errors, "\"ObsLon\"" ) != NULL, 1, 0.0 );
   check_error( "UseDefs", AST__NOVAL );
   set_all( (AstObject *) bf, GROUND );
   check_convert( "UseDefs", bf, fixed, STON( 3 ), 0.0, CARR( 3 ),
                  0.0, 1.0E-7 );
   check_error( "UseDefs", 0 );

/* An observer in space is used in place of the one on the ground, but not if
   part of the position is missing. */
   astSet( bf, "ObsX=1.2E11,ObsY=1.0E10" );
   check_convert( "ObsX", bf, fixed, STON( 3 ), 0.0, CARR( 3 ), 0.0, 1.0E-7 );
   astClear( bf, "ObsLon,ObsLat" );
   convert( bf, fixed );
   check( "ObsX", strstr( errors, "\"ObsZ\"" ) != NULL, 1, 0.0 );
   check_error( "ObsX", AST__NOVAL );
   convert( fixed, bf );
   check_error( "ObsX", AST__NOVAL );
   set_all( (AstObject *) bf, GROUND );
   astSet( bf, CRAFT );
   check_convert( "ObsX", bf, fixed, STON( 1 ), 0.0, CARR( 1 ), 0.0, 1.0E-7 );
   check_error( "ObsX", 0 );

/* One at the centre of the Sun is an error. */
   astSet( bf, "ObsX=0,ObsY=0,ObsZ=0" );
   convert( bf, fixed );
   check_error( "ObsX", AST__ATTIN );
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
   check_vector( "astPickAxes", frm, craft_vec, 0.0 );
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

/* Create a BodyFrame for any body. */
static AstBodyFrame *planet( const char *name, const char *settings ) {
   AstBodyFrame *result = astBodyFrame( " " );
   astSetC( result, "Body", name );
   set_all( (AstObject *) result, settings );
   return result;
}

/* The bodies whose radii are known, with the values recommended by the IAU in
   its report for 2015. */
static const struct {
   const char *name;
   const char *code;
   double a;                /* Equatorial radius (m) */
   double c;                /* Polar radius (m) */
   const char *londir;      /* Planetographic longitude */
} planets[] = {
   { "Sun", "CR", 695700.0E3, 695700.0E3, "East" },
   { "Mercury", "ME", 2439.4E3, 2439.4E3, "West" },
   { "Venus", "VE", 6051.8E3, 6051.8E3, "East" },
   { "Earth", "EA", 6378.1366E3, 6356.7519E3, "East" },
   { "Moon", "SE", 1737.4E3, 1737.4E3, "East" },
   { "Mars", "MA", 3396.19E3, 3376.20E3, "West" },
   { "Jupiter", "JU", 71492.0E3, 66854.0E3, "West" },
   { "Saturn", "SA", 60268.0E3, 54364.0E3, "West" },
   { "Uranus", "UR", 25559.0E3, 24973.0E3, "East" },
   { "Neptune", "NE", 24764.0E3, 24341.0E3, "West" }
};
#define NPLANET ( (int)( sizeof( planets )/sizeof( planets[ 0 ] ) ) )

/* The other bodies for which a direction of longitude is known. */
static const char *const west_moons[] = {
   "Phobos", "Deimos", "Metis", "Adrastea", "Amalthea", "Thebe", "Io",
   "Europa", "Ganymede", "Callisto", "Pan", "Atlas", "Prometheus", "Pandora",
   "Epimetheus", "Janus", "Mimas", "Enceladus", "Tethys", "Telesto",
   "Calypso", "Dione", "Helene", "Rhea", "Titan", "Iapetus", "Phoebe",
   "Naiad", "Thalassa", "Despina", "Galatea", "Larissa", "Proteus"
};
static const char *const east_moons[] = {
   "Cordelia", "Ophelia", "Bianca", "Cressida", "Desdemona", "Juliet",
   "Portia", "Rosalind", "Belinda", "Puck", "Miranda", "Ariel", "Umbriel",
   "Titania", "Oberon", "Triton", "Charon"
};
#define NWEST ( (int)( sizeof( west_moons )/sizeof( west_moons[ 0 ] ) ) )
#define NEAST ( (int)( sizeof( east_moons )/sizeof( east_moons[ 0 ] ) ) )

/* Check the longitude convention of a body for both types of latitude. */
static void check_direction( const char *name, const char *londir ) {
   AstBodyFrame *bf = planet( name, "LatType=graphic" );

   check_text( name, astGetC( bf, "LatType" ), "Graphic" );
   check_text( name, astGetC( bf, "LonDir" ), londir );
   check( name, astTest( bf, "LonDir" ), 0, 0.0 );
   check( name, astGetI( bf, "Direction(1)" ), !strcmp( londir, "East" ), 0.0 );
   check( name, astGetI( bf, "Direction(2)" ), 1, 0.0 );
   astSet( bf, "LatType=CENTRIC" );
   check_text( name, astGetC( bf, "LatType" ), "Centric" );
   check_text( name, astGetC( bf, "LonDir" ), "East" );
   check( name, astGetI( bf, "Direction(1)" ), 1, 0.0 );
}

/* The attributes that describe a body, and their defaults. */
static void test_bodies( void ) {
   static const char *const radii[ 3 ] = { "RadiusA", "RadiusB", "RadiusC" };
   static const double bad_radii[] = { 0.0, -1.0, AST__BAD, HUGE_VAL,
                                       -HUGE_VAL, 1.0E200, DBL_MAX };
   static const char *const bad_codes[] = { "A", "ABC", "A1", " ", "A B", "4-" };
   static const char *const other_class[] = { "BodyCode=AS", "LatType=Graphic",
                                              "LonDir=West", "RadiusA=1.0E6",
                                              "RadiusB=1.0E6",
                                              "RadiusC=1.0E6" };
   AstBodyFrame *bf;
   AstSkyFrame *sf;
   char name[ 50 ];
   int i;
   int j;

   astBegin;
   for( i = 0; i < NPLANET; i++ ) {
      for( j = 0; j < 3; j++ ) {
         snprintf( name, sizeof( name ), j == 2 ? "  %s " : "%s",
                   planets[ i ].name );
         for( char *p = name; *p; p++ ) {
            if( j == 0 ) *p = (char) tolower( (unsigned char) *p );
            if( j == 1 ) *p = (char) toupper( (unsigned char) *p );
         }
         bf = planet( name, " " );
         check_text( name, astGetC( bf, "Body" ), planets[ i ].name );
         check( name, astTest( bf, "Body" ), 1, 0.0 );
      }
      check_text( name, astGetC( bf, "BodyCode" ), planets[ i ].code );
      check( name, astTest( bf, "BodyCode" ), 0, 0.0 );
      check_text( name, astGetC( bf, "LatType" ), "Centric" );
      check( name, astTest( bf, "LatType" ), 0, 0.0 );
      check( name, astGetD( bf, "RadiusA" ), planets[ i ].a, 1.0E-6 );
      check( name, astGetD( bf, "RadiusB" ), planets[ i ].a, 1.0E-6 );
      check( name, astGetD( bf, "RadiusC" ), planets[ i ].c, 1.0E-6 );
      for( j = 0; j < 3; j++ ) check( name, astTest( bf, radii[ j ] ), 0, 0.0 );
      check_direction( planets[ i ].name, planets[ i ].londir );
      check_error( name, 0 );
   }

/* Bodies of which less is known. */
   for( i = 0; i < NWEST + NEAST; i++ ) {
      snprintf( name, sizeof( name ), "%s", i < NWEST ? west_moons[ i ] :
                                            east_moons[ i - NWEST ] );
      bf = planet( name, " " );
      check_text( name, astGetC( bf, "Body" ), name );
      check_text( name, astGetC( bf, "BodyCode" ), "ST" );
      for( j = 0; j < 3; j++ ) {
         check( name, astGetD( bf, radii[ j ] ), AST__BAD, 0.0 );
      }
      check_direction( name, i < NWEST ? "West" : "East" );
   }
   check_error( "moons", 0 );

/* Any other name is kept as it was given, except for the space around it. */
   bf = planet( "  67P/Churyumov-Gerasimenko  ", " " );
   check_text( "comet", astGetC( bf, "Body" ), "67P/Churyumov-Gerasimenko" );
   check_direction( "Ceres", "East" );
   bf = planet( "Ceres", " " );
   check_text( "Ceres", astGetC( bf, "BodyCode" ), "" );
   check( "Ceres", astGetD( bf, "RadiusA" ), AST__BAD, 0.0 );
   check( "Ceres", astGetD( bf, "RadiusC" ), AST__BAD, 0.0 );
   astClear( bf, "Body" );
   check_text( "clear Body", astGetC( bf, "Body" ), "Sun" );
   check( "clear Body", astTest( bf, "Body" ), 0, 0.0 );
   astSet( bf, "Body=Vesta" );
   astSet( bf, "Body=Pallas" );
   check_text( "Pallas", astGetC( bf, "Body" ), "Pallas" );
   astSetC( bf, "Body", " " );
   check_error( "blank Body", AST__ATTIN );
   astSetC( bf, "Body", "" );
   check_error( "no Body", AST__ATTIN );
   check_text( "Pallas", astGetC( bf, "Body" ), "Pallas" );

/* The code. That of a body in the list is not changed by any value set, and
   nor can it be given to another body. */
   astSet( bf, "BodyCode=as" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "AS" );
   check( "BodyCode", astTest( bf, "BodyCode" ), 1, 0.0 );
   astSetC( bf, "BodyCode", " ko " );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "KO" );
   for( i = 0; i < (int)( sizeof( bad_codes )/sizeof( bad_codes[ 0 ] ) ); i++ ) {
      astSetC( bf, "BodyCode", bad_codes[ i ] );
      check_error( bad_codes[ i ], AST__ATTIN );
      check_text( bad_codes[ i ], astGetC( bf, "BodyCode" ), "KO" );
   }
   astSet( bf, "Body=Mars" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "MA" );
   astSet( bf, "BodyCode=SE" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "MA" );
   astSet( bf, "Body=Pallas" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "" );
   astSet( bf, "BodyCode=HG" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "" );
   astSet( bf, "BodyCode=ST" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "ST" );
   astClear( bf, "BodyCode" );
   check( "BodyCode", astTest( bf, "BodyCode" ), 0, 0.0 );
   bf = astBodyFrame( "System=STONYHURST" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "HG" );
   astClear( bf, "System" );
   check_text( "BodyCode", astGetC( bf, "BodyCode" ), "CR" );

/* The conventions. */
   bf = planet( "Mars", "LonDir= west ,LatType= graphic " );
   check_error( "conventions", 0 );
   check_text( "LonDir", astGetC( bf, "LonDir" ), "West" );
   check( "LonDir", astTest( bf, "LonDir" ), 1, 0.0 );
   check( "LatType", astTest( bf, "LatType" ), 1, 0.0 );
   astSet( bf, "LonDir=EAST" );
   check_text( "LonDir", astGetC( bf, "LonDir" ), "East" );
   check( "Direction(1)", astGetI( bf, "Direction(1)" ), 1, 0.0 );
   astSet( bf, "LonDir=North" );
   check_error( "LonDir=North", AST__ATTIN );
   astSet( bf, "LatType=Geodetic" );
   check_error( "LatType=Geodetic", AST__ATTIN );
   check_text( "LonDir", astGetC( bf, "LonDir" ), "East" );
   check_text( "LatType", astGetC( bf, "LatType" ), "Graphic" );
   astClear( bf, "LonDir" );
   check_text( "LonDir", astGetC( bf, "LonDir" ), "West" );
   astSet( bf, "Direction(1)=1" );
   check( "Direction(1)", astGetI( bf, "Direction(1)" ), 1, 0.0 );
   astClear( bf, "LatType,Direction(1)" );
   check_text( "LonDir", astGetC( bf, "LonDir" ), "East" );
   check( "LatType", astTest( bf, "LatType" ), 0, 0.0 );
   astSet( bf, "LonDir=West" );
   check( "Direction(1)", astGetI( bf, "Direction(1)" ), 0, 0.0 );

/* The Direction goes with the longitude if the axes are exchanged. */
   {
      static const int perm[ 2 ] = { 2, 1 };
      astPermAxes( bf, perm );
      check( "permuted", astGetI( bf, "Direction(1)" ), 1, 0.0 );
      check( "permuted", astGetI( bf, "Direction(2)" ), 0, 0.0 );
   }

/* The radii. */
   bf = planet( "Mars", "RadiusA=3.4E6" );
   check( "RadiusA", astGetD( bf, "RadiusA" ), 3.4E6, 0.0 );
   check( "RadiusB", astGetD( bf, "RadiusB" ), 3.4E6, 0.0 );
   check( "RadiusC", astGetD( bf, "RadiusC" ), 3376200.0, 1.0E-6 );
   check( "RadiusA", astTest( bf, "RadiusA" ), 1, 0.0 );
   check( "RadiusB", astTest( bf, "RadiusB" ), 0, 0.0 );
   astSet( bf, "RadiusB=3.41E6,RadiusC=3.3E6" );
   check( "RadiusA", astGetD( bf, "RadiusA" ), 3.4E6, 0.0 );
   check( "RadiusB", astGetD( bf, "RadiusB" ), 3.41E6, 0.0 );
   check( "RadiusC", astGetD( bf, "RadiusC" ), 3.3E6, 0.0 );
   for( i = 0; i < 3; i++ ) {
      double old = astGetD( bf, radii[ i ] );
      for( j = 0; j < (int)( sizeof( bad_radii )/sizeof( bad_radii[ 0 ] ) );
           j++ ) {
         astSetD( bf, radii[ i ], bad_radii[ j ] );
         check_error( radii[ i ], AST__ATTIN );
      }
      astSet( bf, "%s=nan", radii[ i ] );
      check_error( radii[ i ], AST__ATTIN );
      check( radii[ i ], astGetD( bf, radii[ i ] ), old, 0.0 );
   }
   astClear( bf, "RadiusA,RadiusB,RadiusC" );
   check( "RadiusB", astGetD( bf, "RadiusB" ), 3396190.0, 1.0E-6 );
   check( "RadiusC", astTest( bf, "RadiusC" ), 0, 0.0 );
   bf = astBodyFrame( "SunRadius=7.0E8" );
   check( "Sun", astGetD( bf, "RadiusA" ), 7.0E8, 0.0 );
   check( "Sun", astGetD( bf, "RadiusB" ), 7.0E8, 0.0 );
   check( "Sun", astGetD( bf, "RadiusC" ), 7.0E8, 0.0 );
   check_error( "radii", 0 );

/* The Sun is a sphere, whose size can only be set using SunRadius. The error
   message says so. */
   for( i = 0; i < 3; i++ ) {
      for( j = 0; j < 3; j++ ) {
         bf = astBodyFrame( j ? "Body=Sun,SunRadius=7.0E8" : "SunRadius=7.0E8" );
         if( j == 2 ) {
            astSet( bf, "%s=7.0E8", radii[ i ] );
         } else {
            astSetD( bf, radii[ i ], 6.9E8 );
         }
         check( radii[ i ], holds( errors, "SunRadius" ), 1, 0.0 );
         check( radii[ i ], holds( errors, radii[ i ] ), 1, 0.0 );
         check_error( radii[ i ], AST__ATTIN );
         check( radii[ i ], astTest( bf, radii[ i ] ), 0, 0.0 );
         check( radii[ i ], astGetD( bf, radii[ i ] ), 7.0E8, 0.0 );
         astClear( bf, radii[ i ] );
         check_error( radii[ i ], 0 );
      }
   }

/* A BodyFrame describes the Sun until Body is set, so that must come first. */
   bf = astBodyFrame( "RadiusA=3.4E6,Body=Mars" );
   check( "RadiusA", bf == NULL, 1, 0.0 );
   check_error( "RadiusA", AST__ATTIN );
   bf = astBodyFrame( "Body=Mars,RadiusA=3.4E6" );
   check( "RadiusA", astGetD( bf, "RadiusA" ), 3.4E6, 0.0 );

/* The radii of another body are not kept if it is replaced by the Sun, but
   they are if it is replaced by a third. */
   for( i = 0; i < 4; i++ ) {
      bf = planet( "Mars", "RadiusA=3.4E6,RadiusB=3.41E6,RadiusC=3.3E6" );
      if( i == 0 ) {
         astSet( bf, "Body=Moon" );
      } else if( i == 1 ) {
         astSet( bf, "Body= sun " );
      } else if( i == 2 ) {
         astClear( bf, "Body" );
      } else {
         astSet( bf, "Body=Sun" );
         astSet( bf, "Body=Mars" );
      }
      for( j = 0; j < 3; j++ ) {
         check( radii[ j ], astTest( bf, radii[ j ] ), i == 0, 0.0 );
      }
      check( "RadiusC", astGetD( bf, "RadiusC" ), i == 0 ? 3.3E6 : i == 3 ?
             3376200.0 : 6.957E8, 1.0E-6 );
   }
   check_error( "Body", 0 );

/* No other SkyFrame has these attributes. */
   sf = astSkyFrame( " " );
   for( i = 0; i < 6; i++ ) {
      astSet( sf, "%s", other_class[ i ] );
      check_error( other_class[ i ], AST__BADAT );
   }
   astEnd;
}

/* Conversion between conventions. The latitudes come from
   tan( planetocentric ) = (C/A)^2 tan( planetographic ), evaluated to 40
   digits. */
#define LATTOL 1.0E-11

static void test_conventions( void ) {
   static const struct {
      const char *name;
      const char *settings;
      double graphic;                      /* Planetographic latitude */
      double centric;                      /* Planetocentric latitude */
   } lats[] = {
      { "Mars", " ", 45.0, 44.661768046619 },
      { "Mars", " ", -20.0, -19.783565960593 },
      { "Mars", " ", 89.9, 89.898812325246 },
      { "Mars", " ", 90.0, 90.0 },
      { "Mars", " ", 0.0, 0.0 },
      { "Jupiter", " ", 45.0, 41.168393963771 },
      { "Saturn", " ", -20.0, -16.496776803957 },
      { "Earth", " ", 45.0, 44.807576643536 },
      { "Uranus", " ", 60.0, 58.835977644746 },
      { "Neptune", " ", 45.0, 44.013056939079 },
      { "Mars", "RadiusA=3.4E6,RadiusC=3.3E6", 60.0, 58.497060503653 },
      { "Ceres", "RadiusA=487300,RadiusC=454700", 45.0, 41.045340734245 },
      { "Ceres", "RadiusA=487300,RadiusB=487300,RadiusC=454700", 60.0,
        56.451443928505 }
   };
   static const char *const same[] = { "Moon", "Venus", "Mercury", "Sun" };
   static const double in[ 2 ] = { 0.7, 0.6123 };
   AstBodyFrame *centric;
   AstBodyFrame *east;
   AstBodyFrame *graphic;
   AstBodyFrame *west;
   AstMapping *back;
   AstMapping *map;
   char what[ 200 ];
   double out[ 2 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( lats )/sizeof( lats[ 0 ] ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s, %g", lats[ i ].name,
                lats[ i ].settings, lats[ i ].graphic );
      centric = planet( lats[ i ].name, lats[ i ].settings );
      east = astCopy( centric );
      astSet( east, "LatType=Graphic,LonDir=East" );
      west = astCopy( centric );
      astSet( west, "LatType=Graphic,LonDir=West" );
      check_convert( what, west, centric, 30.0, lats[ i ].graphic, 330.0,
                     lats[ i ].centric, LATTOL );
      check_convert( what, centric, west, 330.0, lats[ i ].centric, 30.0,
                     lats[ i ].graphic, LATTOL );
      check_convert( what, east, centric, 30.0, lats[ i ].graphic, 30.0,
                     lats[ i ].centric, LATTOL );
      check_convert( what, centric, east, 30.0, lats[ i ].centric, 30.0,
                     lats[ i ].graphic, LATTOL );
      check_convert( what, east, west, 30.0, lats[ i ].graphic, 330.0,
                     lats[ i ].graphic, 1.0E-14 );
      astSet( centric, "LonDir=West" );
      check_convert( what, west, centric, 30.0, lats[ i ].graphic, 30.0,
                     lats[ i ].centric, LATTOL );
      check_convert( what, east, centric, 30.0, lats[ i ].graphic, 330.0,
                     lats[ i ].centric, LATTOL );

/* The two directions cancel exactly. */
      map = convert( west, planet( lats[ i ].name, lats[ i ].settings ) );
      back = convert( planet( lats[ i ].name, lats[ i ].settings ), west );
      check_text( what, mapping_class( astSimplify( astCmpMap( map, back, 1,
                                                               " " ) ) ),
                  "UnitMap" );
      check_text( what, mapping_class( astSimplify( astCmpMap( back, map, 1,
                                                               " " ) ) ),
                  "UnitMap" );
      check( what, astEqual( west, centric ), 0, 0.0 );
      check( what, astEqual( west, east ), 0, 0.0 );
      check( what, astEqual( west, astCopy( west ) ), 1, 0.0 );
      check_error( what, 0 );
   }

/* The default direction of the longitude of Mars depends on the type of
   latitude. */
   check_convert( "Mars", planet( "Mars", "LatType=Graphic" ),
                  planet( "Mars", " " ), 30.0, 45.0, 330.0, 44.661768046619,
                  LATTOL );
   check_convert( "Mars", planet( "Mars", " " ),
                  planet( "Mars", "LatType=Graphic" ), 330.0, 44.661768046619,
                  30.0, 45.0, LATTOL );

/* The two latitudes are the same on a sphere, exactly. */
   for( i = 0; i < 4; i++ ) {
      centric = planet( same[ i ], " " );
      graphic = planet( same[ i ], "LatType=Graphic,LonDir=East" );
      check_text( same[ i ], mapping_class( convert( graphic, centric ) ),
                  "UnitMap" );
      check_text( same[ i ], mapping_class( convert( centric, graphic ) ),
                  "UnitMap" );
      astSet( graphic, "LonDir=West" );
      transform( convert( graphic, centric ), 2, in, 2, out );
      check( same[ i ], out[ 0 ], -in[ 0 ], 0.0 );
      check( same[ i ], out[ 1 ], in[ 1 ], 0.0 );
   }
   check_text( "Moon", mapping_class( convert( planet( "Moon",
               "LatType=Graphic" ), planet( "Moon", " " ) ) ), "UnitMap" );
   centric = planet( "Ceres", "RadiusA=5E5,RadiusB=5E5,RadiusC=5E5" );
   graphic = astCopy( centric );
   astSet( graphic, "LatType=Graphic" );
   check_text( "sphere", mapping_class( convert( graphic, centric ) ),
               "UnitMap" );

/* Permuted axes. */
   {
      static const int perm[ 2 ] = { 2, 1 };
      double pos[ 2 ] = { 45.0*D2R, 30.0*D2R };
      graphic = planet( "Mars", "LatType=Graphic" );
      astPermAxes( graphic, perm );
      transform( convert( graphic, planet( "Mars", " " ) ), 2, pos, 2, out );
      check( "permuted", out[ 0 ], -30.0*D2R, 1.0E-14 );
      check( "permuted", out[ 1 ], 44.661768046619*D2R, LATTOL );
      transform( convert( planet( "Mars", " " ), graphic ), 2, out, 2, out );
      check_same( "permuted", out, pos, LATTOL );
   }

/* A Frame that has no value for the conventions takes those of the other when
   it is the template of astFindFrame, but means the defaults when it is given
   to astConvert. */
   {
      AstFrame *found;
      graphic = planet( "Mars", "LatType=Graphic" );
      check_text( "template", mapping_class( find( graphic,
                  planet( "Mars", " " ), &found ) ), "UnitMap" );
      check_attributes( "template", found, graphic );
      map = find( graphic, planet( "Mars", "LonDir=East" ), &found );
      transform( map, 2, in, 2, out );
      check( "template", out[ 0 ], -in[ 0 ], 0.0 );
      check( "template", out[ 1 ], in[ 1 ], 0.0 );
      check_text( "template", found ? astGetC( found, "LatType" ) : NULL,
                  "Graphic" );
   }
   check_error( "conventions", 0 );
   astEnd;
}

/* The radii used for a conversion. */
static void test_radii( void ) {
   static const struct {
      const char *body;
      const char *from;
      const char *to;
      double lat;                          /* Latitude in "from" */
      double want;                         /* Latitude in "to", or -100 if
                                              there should be no conversion */
   } cases_r[] = {

/* A value in only one of the Frames is used for both. */
      { "Mars", "LatType=Graphic,RadiusA=3.4E6,RadiusC=3.3E6", " ", 45.0,
        43.290566534803 },
      { "Mars", "LatType=Graphic", "RadiusA=3.4E6,RadiusC=3.3E6", 45.0,
        43.290566534803 },
      { "Mars", "LatType=Graphic,RadiusA=3.4E6", "RadiusC=3.3E6", 45.0,
        43.290566534803 },
      { "Mars", "RadiusA=3.4E6", "LatType=Graphic,RadiusC=3.3E6", 45.0,
        46.709433465197 },
      { "Ceres", "LatType=Graphic,RadiusA=487300", "RadiusC=454700", 45.0,
        41.045340734245 },
      { "Ceres", "LatType=Graphic", "RadiusA=487300,RadiusC=454700", 45.0,
        41.045340734245 },

/* If both have a value, each uses its own. */
      { "Mars", "LatType=Graphic,RadiusA=3396190,RadiusC=3376200",
        "RadiusA=3.4E6,RadiusC=3.3E6", 45.0, 44.661768046619 },
      { "Mars", "RadiusA=3396190,RadiusC=3376200",
        "LatType=Graphic,RadiusA=3.4E6,RadiusC=3.3E6", 45.0, 46.709433465197 },
      { "Mars", "LatType=Graphic,RadiusA=3396190,RadiusC=3376200",
        "LatType=Graphic,RadiusA=3.4E6,RadiusC=3.3E6", 45.0, 46.371684567702 },

/* Nothing is needed if the latitudes are of the same type, on the same
   shape. */
      { "Ceres", " ", " ", 45.0, 45.0 },
      { "Ceres", "LatType=Graphic", "LatType=Graphic", 45.0, 45.0 },
      { "Ceres", "LatType=Graphic", "LatType=Graphic,LonDir=West", 45.0, 45.0 },
      { "Ceres", "LatType=Graphic,RadiusA=5E5", "LatType=Graphic", 45.0, 45.0 },
      { "Ceres", "RadiusA=5E5", "RadiusA=6E5,RadiusC=4E5", 45.0, 45.0 },
      { "Phobos", "LatType=Graphic", "LatType=Graphic,LonDir=East", 45.0,
        45.0 },
      { "Phobos", "LatType=Graphic,RadiusA=13000,RadiusB=11400,RadiusC=9100",
        "LatType=Graphic,RadiusA=13000,RadiusB=11400,RadiusC=9100", 45.0,
        45.0 },
      { "Phobos", "LatType=Graphic,RadiusA=13000,RadiusB=11400,RadiusC=9100",
        "LatType=Graphic", 45.0, 45.0 },
      { "Mars", "LatType=Graphic", "LatType=Graphic,RadiusC=3.3E6", 45.0,
        45.0 },

/* A radius is needed but is not known, or the equator is not a circle. */
      { "Ceres", "LatType=Graphic", " ", 45.0, -100.0 },
      { "Ceres", " ", "LatType=Graphic", 45.0, -100.0 },
      { "Ceres", "LatType=Graphic,RadiusA=487300", " ", 45.0, -100.0 },
      { "Ceres", "LatType=Graphic,RadiusC=454700", " ", 45.0, -100.0 },
      { "Ceres", "LatType=Graphic,RadiusB=487300,RadiusC=454700", " ", 45.0,
        -100.0 },
      { "Mars", "LatType=Graphic,RadiusB=3.3E6", " ", 45.0, -100.0 },
      { "Mars", "LatType=Graphic", "RadiusB=3.3E6", 45.0, -100.0 },
      { "Mars", "LatType=Graphic,RadiusA=3.4E6,RadiusB=3.3E6,RadiusC=3.4E6",
        " ", 45.0, -100.0 },
      { "Phobos", "LatType=Graphic,RadiusA=13000,RadiusB=11400,RadiusC=9100",
        "LatType=Graphic,RadiusA=13000,RadiusB=11400,RadiusC=9000", 45.0,
        -100.0 },
      { "Mars", "RadiusB=3.3E6", " ", 45.0, 45.0 },

/* The Sun is a sphere of the size given by SunRadius. */
      { "Sun", "LatType=Graphic,SunRadius=7E8", " ", 45.0, 45.0 },
      { "Sun", "LatType=Graphic,SunRadius=7E8", "SunRadius=6E8", 45.0, 45.0 }
   };
   AstBodyFrame *from;
   AstBodyFrame *to;
   AstFrame *found;
   AstMapping *map;
   char what[ 300 ];
   double in[ 2 ] = { 0.7, 0.0 };
   double out[ 2 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( cases_r )/sizeof( cases_r[ 0 ] ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s to %s", cases_r[ i ].body,
                cases_r[ i ].from, cases_r[ i ].to );
      from = planet( cases_r[ i ].body, cases_r[ i ].from );
      to = planet( cases_r[ i ].body, cases_r[ i ].to );
      if( cases_r[ i ].want == -100.0 ) {
         check( what, convert( from, to ) == NULL, 1, 0.0 );
         check( what, convert( to, from ) == NULL, 1, 0.0 );
      } else {
         in[ 1 ] = cases_r[ i ].lat*D2R;
         transform( convert( from, to ), 2, in, 2, out );
         check( what, out[ 1 ], cases_r[ i ].want*D2R,
                cases_r[ i ].want == cases_r[ i ].lat ? 0.0 : LATTOL );
         transform( convert( to, from ), 2, out, 2, out );
         check( what, out[ 1 ], in[ 1 ],
                cases_r[ i ].want == cases_r[ i ].lat ? 0.0 : 1.0E-14 );

/* The Frame found has the values that were used, and so gives the same answer
   by itself. */
         astSetC( to, "LatType", astGetC( to, "LatType" ) );
         map = find( from, to, &found );
         transform( map, 2, in, 2, out );
         check( what, out[ 1 ], cases_r[ i ].want*D2R,
                cases_r[ i ].want == cases_r[ i ].lat ? 0.0 : LATTOL );
         if( map ) {
            transform( convert( found, from ), 2, out, 2, out );
            check( what, out[ 1 ], in[ 1 ], 1.0E-14 );
         }
      }
      check_error( what, 0 );
   }

/* Conversion becomes possible once the radii are known. */
   from = planet( "Ceres", "LatType=Graphic" );
   to = planet( "Ceres", " " );
   check( "Ceres", convert( from, to ) == NULL, 1, 0.0 );
   astSet( from, "RadiusA=487300,RadiusC=454700" );
   check_convert( "Ceres", from, to, 30.0, 45.0, 30.0, 41.045340734245,
                  LATTOL );
   check_error( "Ceres", 0 );
   astEnd;
}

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
      { "ObsX=-2843283419.8930,ObsY=892995227.4099,ObsZ=-4014760132.0608",
        170.0, -60.0 },
      { "ObsX=1273561129779.6550,ObsY=769599907428.7325,"
        "ObsZ=189097940761.0122", 0.0, 0.0 }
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
   static const double place[ 3 ][ 2 ] = { { 0.0, 0.0 }, { 179.0, 5.0 },
                                           { -90.0, -30.0 } };
   AstBodyFrame *bf;
   AstMapping *map;
   AstSkyFrame *hpc;
   char obs[ 150 ];
   char what[ 300 ];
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
         snprintf( obs, sizeof( obs ), "%s", i == 0 ? "UseDefs=1" :
                   observer_at( dates[ date ].epoch, place[ i ][ 0 ],
                                place[ i ][ 1 ], 1.5E11 ) );
         for( isys = 0; isys < 2; isys++ ) {
            hpc = sky( "HPC", dates[ date ].epoch );
            set_all( (AstObject *) hpc, obs );
            bf = bare_body( systems[ isys ], dates[ date ].epoch );
            set_all( (AstObject *) bf, obs );
            for( dir = 0; dir < 2; dir++ ) {
               snprintf( what, sizeof( what ), "%s, %s, %s, %d",
                         dates[ date ].epoch, obs, systems[ isys ], dir );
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
   { NULL, "ObsX=1.27E11,ObsY=7.7E10,ObsZ=1.9E10", NULL },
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
      "Epoch", "ObsLon", "ObsLat", "ObsAlt", "ObsX", "ObsY", "ObsZ",
      "SunRadius"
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
   for the Epoch and for the position of the observer. A value in either Frame
   is enough. */
static void test_surface_usedefs( void ) {
   static const struct {
      const char *epoch;
      const char *obs;
      const char *missing;                   /* Attribute that is reported */
   } sets[] = {
      { NULL, NULL, "\"Epoch\"" },
      { NULL, CRAFT, "\"Epoch\"" },
      { EPOCH, NULL, "\"ObsX\"" },
      { EPOCH, "ObsY=1.0E10,ObsZ=1.0E9", "\"ObsX\"" },
      { EPOCH, "ObsX=1.5E11,ObsZ=1.0E9", "\"ObsY\"" },
      { EPOCH, "ObsX=1.5E11,ObsY=1.0E10", "\"ObsZ\"" },
      { EPOCH, "ObsX=1.5E11,ObsLon=3", "\"ObsLat\"" },
      { EPOCH, "ObsLon=3", "\"ObsLat\"" },
      { EPOCH, "ObsLat=3", "\"ObsLon\"" },
      { EPOCH, CRAFT, NULL },
      { EPOCH, GROUND, NULL },
      { EPOCH, "ObsLon=3,ObsLat=4", NULL },
      { EPOCH, "ObsX=1.5E11,ObsLon=3,ObsLat=4", NULL }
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
   char *text;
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

/* Nor is it kept when the System of a BodyFrame is changed. */
      astSet( ston, "Label(2)=Mine,Symbol(1)=M,System=%s", systems[ n ] );
      check_text( "same system", astGetC( ston, "Title" ), "Mine" );
      check_text( "same system", astGetC( ston, "Symbol(1)" ), "M" );
      frm = astCopy( ston );
      astSetC( frm, "System", systems[ 1 - n ] );
      check( "new system", astTest( frm, "Title" ), 0, 0.0 );
      check( "new system", astTest( frm, "Label(1)" ), 0, 0.0 );
      check( "new system", astTest( frm, "Label(2)" ), 0, 0.0 );
      check( "new system", astTest( frm, "Symbol(1)" ), 0, 0.0 );
      astClear( ston, "System" );
      check( "default system", astTest( ston, "Title" ), !n, 0.0 );
      check( "default system", astTest( ston, "Label(1)" ), !n, 0.0 );
   }

/* A dump keeps both the System and the text. */
   ston = body( "STONYHURST", "UseDefs=1" );
   astSet( ston, "Label(1)=Mine,Title=Mine" );
   text = astToString( ston );
   ston = text ? astFromString( text ) : NULL;
   text = astFree( text );
   check( "dump", ston != NULL, 1, 0.0 );
   if( ston ) {
      check_text( "dump", astGetC( ston, "System" ), "STONYHURST" );
      check_text( "dump", astGetC( ston, "Title" ), "Mine" );
      check_text( "dump", astGetC( ston, "Label(1)" ), "Mine" );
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
   static const double angle[ 2 ] = { 0.4, 0.0 };
   static const double points[ 2 ][ 3 ] = { { 4.0, 2.2, 0.2 },
                                            { 1.1, 1.0, 0.9 } };

   if( i == 0 ) return (AstRegion *) astCircle( frame, 0, centre, corner,
                                                NULL, " " );
   if( i == 1 ) return (AstRegion *) astBox( frame, 0, centre, corner, NULL,
                                             " " );
   if( i == 2 ) return (AstRegion *) astPolygon( frame, 3, 3,
                                                 (const double *) points, NULL,
                                                 " " );
   return (AstRegion *) astEllipse( frame, 1, centre, axes, angle, NULL,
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

/* The bounds of a Circle on Mars after the direction of longitude has been
   changed, north and south of the equator and at longitudes all round the
   planet. */
static void test_bounds( void ) {
   AstBodyFrame *east;
   AstBodyFrame *west;
   AstRegion *circle;
   AstRegion *reg;
   char what[ 100 ];
   double centre[ 2 ];
   double lbnd[ 2 ];
   double radius = 5.0*D2R;
   double ubnd[ 2 ];
   double width;
   int i;
   int lat;
   int lon;

   astBegin;
   west = planet( "Mars", "LonDir=West" );
   east = planet( "Mars", "LonDir=East" );
   for( lat = -70; lat <= 70; lat += 35 ) {

/* Half the range of longitude covered by the Circle. */
      width = asin( sin( radius )/cos( lat*D2R ) );
      for( lon = 0; lon < 360; lon += 15 ) {
         centre[ 0 ] = lon*D2R;
         centre[ 1 ] = lat*D2R;
         circle = (AstRegion *) astCircle( west, 1, centre, &radius, NULL,
                                           " " );
         for( i = 0; i < 2; i++ ) {
            snprintf( what, sizeof( what ), "bounds at %d W, latitude %d (%d)",
                      lon, lat, i );
            if( i == 0 ) {
               reg = astMapRegion( circle, convert( west, east ), east );
            } else {
               reg = astCopy( circle );
               astSet( reg, "LonDir=East" );
            }
            astGetRegionBounds( reg, lbnd, ubnd );
            check( what, lbnd[ 1 ], centre[ 1 ] - radius, 1.0E-4 );
            check( what, ubnd[ 1 ], centre[ 1 ] + radius, 1.0E-4 );
            check( what, remainder( lbnd[ 0 ] + centre[ 0 ] + width,
                                    2.0*AST__DPI ), 0.0, 1.0E-3 );
            check( what, ubnd[ 0 ] - lbnd[ 0 ], 2.0*width, 1.0E-3 );
         }
      }
   }
   check_error( "bounds", 0 );
   astEnd;
}

/* Normalising the values on one axis of a Frame. */
static void test_axnorm( void ) {
   static const char *const settings[] = { "HPC", "HPR", "FIXED",
                                           "STONYHURST" };
   static const int perm[ 2 ] = { 2, 1 };
   AstFrame *frm;
   char what[ 100 ];
   double lat[ 2 ];
   double lon[ 2 ];
   double want;
   int i;
   int oper;
   int swap;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      for( swap = 0; swap < 2; swap++ ) {
         frm = ( i < 2 ) ? (AstFrame *) astSkyFrame( " " )
                         : (AstFrame *) astBodyFrame( " " );
         astSetC( frm, "System", settings[ i ] );
         if( swap ) astPermAxes( frm, perm );

/* The default NegLon value is one for HPC and Stonyhurst longitudes. */
         want = ( i == 0 || i == 3 ) ? -0.5 : 2.0*AST__DPI - 0.5;
         for( oper = 0; oper < 2; oper++ ) {
            snprintf( what, sizeof( what ), "astAxNorm, %s, axes %s, oper %d",
                      settings[ i ], swap ? "swapped" : "in order", oper );
            lat[ 0 ] = -0.5;
            lat[ 1 ] = 2.0*AST__DPI - 0.6;
            astAxNorm( frm, 2 - swap, oper, 2, lat );
            check( what, lat[ 0 ], -0.5, 1.0E-14 );
            check( what, lat[ 1 ], -0.6, 1.0E-14 );
            lon[ 0 ] = -0.5;
            lon[ 1 ] = 0.4;
            astAxNorm( frm, 1 + swap, oper, 2, lon );
            check( what, lon[ 0 ], oper ? -0.5 : want, 1.0E-14 );
            check( what, lon[ 1 ], 0.4, 1.0E-14 );
         }
      }
   }

/* The error names the class of the Frame. */
   lat[ 0 ] = -0.5;
   astAxNorm( astBodyFrame( " " ), 2, 2, 1, lat );
   check( "astAxNorm", holds( errors, "astAxNorm(BodyFrame)" ), 1, 0.0 );
   check( "astAxNorm", lat[ 0 ], -0.5, 0.0 );
   check_error( "astAxNorm", AST__OPRIN );
   check_error( "astAxNorm", 0 );
   astEnd;
}

/* A BodyFrame that has latitude as its first axis, compared with one that has
   the usual axes. Angles are measured from the second axis towards the
   first. */
static void test_swapped( void ) {
   static const int perm[ 2 ] = { 2, 1 };
   static const double points1[ 2 ][ 4 ] = { { 1.9, 2.1, 2.1, 1.9 },
                                             { -0.05, -0.05, 0.15, 0.15 } };
   static const double points2[ 2 ][ 4 ] = { { -0.05, -0.05, 0.15, 0.15 },
                                             { 1.9, 2.1, 2.1, 1.9 } };
   static const double pole1[ 2 ] = { 0.0, 1.5 };
   static const double pole2[ 2 ] = { 1.5, 0.0 };
   AstBodyFrame *bf;
   AstBodyFrame *swapped;
   AstRegion *reg1;
   AstRegion *reg2;
   char what[ 100 ];
   double dir1;
   double dir2;
   double end1[ 2 ];
   double end2[ 2 ];
   double lbnd[ 2 ];
   double start1[ 2 ];
   double start2[ 2 ];
   double ubnd[ 2 ];
   int i;
   int lat;
   int lon;

   astBegin;
   for( i = 0; i < 3; i++ ) {
      bf = ( i < 2 ) ? planet( "Mars", i ? "LonDir=West" : "LonDir=East" )
                     : body( "STONYHURST", " " );
      swapped = astCopy( bf );
      astPermAxes( swapped, perm );
      for( lat = -60; lat <= 60; lat += 30 ) {
         for( lon = 0; lon < 360; lon += 30 ) {
            snprintf( what, sizeof( what ), "swapped axes (%d), longitude %d, "
                      "latitude %d", i, lon, lat );
            start1[ 0 ] = lon*D2R;
            start1[ 1 ] = lat*D2R;
            start2[ 0 ] = start1[ 1 ];
            start2[ 1 ] = start1[ 0 ];
            dir1 = astOffset2( bf, start1, 0.5, 0.2, end1 );
            dir2 = astOffset2( swapped, start2, AST__DPIBY2 - 0.5, 0.2, end2 );
            check( what, end2[ 0 ], end1[ 1 ], 1.0E-13 );
            check( what, end2[ 1 ], end1[ 0 ], 1.0E-13 );
            check( what, remainder( dir1 + dir2 - AST__DPIBY2, 2.0*AST__DPI ),
                   0.0, 1.0E-13 );
            check( what, astDistance( swapped, start2, end2 ), 0.2, 1.0E-13 );

/* The angle between the directions of two other positions. */
            dir1 = astAngle( bf, end1, start1, pole1 );
            dir2 = astAngle( swapped, end2, start2, pole2 );
            check( what, remainder( dir1 + dir2, 2.0*AST__DPI ), 0.0, 1.0E-13 );
         }
      }

/* A Polygon that crosses the equator. */
      snprintf( what, sizeof( what ), "Polygon with swapped axes (%d)", i );
      reg1 = (AstRegion *) astPolygon( bf, 4, 4, (const double *) points1,
                                       NULL, " " );
      reg2 = (AstRegion *) astPolygon( swapped, 4, 4, (const double *) points2,
                                       NULL, " " );
      check( what, astGetI( reg2, "Negated" ), astGetI( reg1, "Negated" ),
             0.0 );
      astGetRegionBounds( reg2, lbnd, ubnd );
      check( what, lbnd[ 0 ], -0.05, 1.0E-14 );
      check( what, ubnd[ 0 ], 0.15, 1.0E-14 );
      check( what, lbnd[ 1 ], 1.9, 1.0E-14 );
      check( what, ubnd[ 1 ], 2.1, 1.0E-14 );
   }
   check_error( "swapped axes", 0 );
   astEnd;
}

/* A Box on the Sun that reaches beyond the limb can be mapped on to the sky,
   although some of its corners have no direction there. Where it is on the
   disc, the same positions are inside it. */
static void test_limb( void ) {
   static const double centre[ 2 ][ 2 ] = { { 0.9, 0.0 }, { 0.0, 0.0 } };
   static const double corner[ 2 ][ 2 ] = { { 0.4, 0.2 }, { 3.2, 1.6 } };
   static const double lon[ 4 ] = { 0.5, 1.0, 0.3, 0.6 };
   static const double lat[ 4 ] = { 0.1, -0.1, 0.0, 0.3 };
   AstBodyFrame *bf;
   AstFrameSet *cvt;
   AstRegion *mapped;
   AstRegion *reg;
   AstSkyFrame *sf;
   double x[ 4 ];
   double xout[ 4 ];
   double y[ 4 ];
   double yout[ 4 ];
   const char *observer;
   int i;
   int j;

   astBegin;
   observer = observer_at( EPOCH, 0.0, 3.0, 1.5E11 );
   bf = body( "STONYHURST", observer );
   sf = astSkyFrame( EPOCH );
   astSet( sf, "System=HPC" );
   set_all( (AstObject *) sf, observer );
   cvt = astConvert( bf, sf, " " );
   astTran2( cvt, 4, lon, lat, 1, x, y );
   for( i = 0; i < 2; i++ ) {
      reg = (AstRegion *) astBox( bf, 0, centre[ i ], corner[ i ], NULL, " " );
      mapped = astMapRegion( reg, cvt, sf );
      check_text( "limb", astGetC( mapped, "Class" ), "Box" );
      check_text( "limb", astGetC( astSimplify( mapped ), "Class" ), "Box" );
      astTran2( mapped, 4, x, y, 1, xout, yout );
      for( j = 0; j < 4; j++ ) {
         check( "limb", x[ j ] != AST__BAD, 1, 0.0 );
         check( "limb", xout[ j ] != AST__BAD, i == 1 || j < 2, 0.0 );
      }
      check_error( "limb", 0 );
   }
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

/* Only positions on the same body can be converted to one another. */
static void test_other_bodies( void ) {
   static const char *const settings[] = {
      " ", "LatType=Graphic", "LonDir=West", "RadiusA=5E6,RadiusC=4E6"
   };
   static const char *const pairs[][ 2 ] = {
      { "Mars", "Moon" }, { "Mars", "Sun" }, { "Ceres", "Vesta" },
      { "Ceres", "Sun" }, { "Mars", "Marsh" }
   };
   static const char *const skies[] = { "ICRS", "HPC", "HPR", "AZEL",
                                        "UNKNOWN" };
   AstBodyFrame *mars;
   AstFrame *found;
   AstFrame *frm;
   AstFrame *other;
   AstFrame *spec;
   AstFrameSet *fs1;
   AstFrameSet *fs2;
   AstMapping *map;
   AstRegion *reg;
   char what[ 200 ];
   double in[ 5 ] = { 1.0, 0.5, 0.2, 0.3, 0.4 };
   double out[ 5 ];
   double pixel[ 2 ] = { 120.0, 130.0 };
   int i;
   int isys;
   int j;
   int swap;

   astBegin;
   spec = (AstFrame *) astSpecFrame( " " );
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 5; j++ ) {
         snprintf( what, sizeof( what ), "%s and %s, %s", pairs[ j ][ 0 ],
                   pairs[ j ][ 1 ], settings[ i ] );
         mars = planet( pairs[ j ][ 0 ], settings[ i ] );
         other = (AstFrame *) planet( pairs[ j ][ 1 ], " " );
         check_related( what, mars, other, 0 );
         check_related( what, astCmpFrame( mars, spec, " " ),
                        astCmpFrame( other, spec, " " ), 0 );
         check_related( what, astCmpFrame( mars, spec, " " ), other, 0 );
         check( what, astConvert( region( 0, mars ), other, " " ) == NULL, 1,
                0.0 );
         check( what, astConvert( other, region( 0, mars ), " " ) == NULL, 1,
                0.0 );
         check( what, astEqual( mars, other ), 0, 0.0 );
         check( what, astOverlap( region( 0, mars ), region( 0, other ) ), 0,
                0.0 );
         check_error( what, 0 );
      }
      for( j = 0; j < 5; j++ ) {
         snprintf( what, sizeof( what ), "Mars and %s, %s", skies[ j ],
                   settings[ i ] );
         mars = planet( "Mars", settings[ i ] );
         other = (AstFrame *) sky_at( skies[ j ], CRAFT );
         check_related( what, mars, other, 0 );
         check_related( what, astCmpFrame( mars, spec, " " ),
                        astCmpFrame( other, spec, " " ), 0 );
         check_related( what, astCmpFrame( spec, mars, " " ), other, 0 );
         check_regions_apart( what, region( 0, mars ), region( 0, other ) );
      }
   }

/* A name is the same whatever its case, and whatever space is around it. */
   check_related( "Mars", planet( "Mars", " " ), planet( " mARS ", " " ), 1 );
   check_related( "Ceres", planet( "Ceres", " " ), planet( " CERES", " " ),
                  1 );
   check_text( "Ceres", mapping_class( convert( planet( "ceres ", " " ),
               planet( "Ceres", " " ) ) ), "UnitMap" );
   check( "Mars", astEqual( planet( "Mars", " " ), planet( "MARS", " " ) ), 1,
          0.0 );

/* A Frame with no value for Body describes the Sun, except as the template of
   astFindFrame. It then finds any body. */
   for( i = 0; i < 3; i++ ) {
      mars = planet( i == 0 ? "Mars" : i == 1 ? "Ceres" : "Sun", " " );
      other = (AstFrame *) astBodyFrame( " " );
      snprintf( what, sizeof( what ), "unset Body, %d", i );
      check( what, convert( mars, other ) != NULL, i == 2, 0.0 );
      check( what, convert( other, mars ) != NULL, i == 2, 0.0 );
      check( what, astConvert( astCmpFrame( mars, spec, " " ),
                               astCmpFrame( other, spec, " " ), " " ) != NULL,
             i == 2, 0.0 );
      check( what, find( other, mars, &found ) != NULL, i == 2, 0.0 );
      check( what, find( mars, other, &found ) != NULL, 1, 0.0 );
      check_attributes( what, found, mars );
      astSet( other, "MaxAxes=3" );
      map = find( astCmpFrame( spec, mars, " " ), other, &found );
      check( what, map != NULL, 1, 0.0 );
      check_attributes( what, found, mars );
      find( astCmpFrame( spec, mars, " " ), astCmpFrame( other, spec, " " ),
            &found );
      check_text( what, found ? astGetC( found, "Body(1)" ) : NULL,
                  astGetC( mars, "Body" ) );
      check_error( what, 0 );
   }

/* A search among many axes finds those of the right body, in either order. */
   for( swap = 0; swap < 2; swap++ ) {
      mars = planet( "Mars", " " );
      other = (AstFrame *) planet( "Moon", " " );
      frm = (AstFrame *) astCmpFrame( swap ? other : (AstFrame *) mars,
                                      swap ? (AstFrame *) mars : other, " " );
      frm = (AstFrame *) astCmpFrame( frm, spec, " " );
      for( j = 0; j < 2; j++ ) {
         snprintf( what, sizeof( what ), "two bodies, %d %d", swap, j );
         map = find( frm, planet( j ? "Moon" : "Mars",
                                  "MaxAxes=5" ), &found );
         check_text( what, found ? astGetC( found, "Body" ) : NULL,
                     j ? "Moon" : "Mars" );
         transform( map, 5, in, 2, out );
         check( what, out[ 0 ], in[ j == swap ? 0 : 2 ], 0.0 );
         check( what, out[ 1 ], in[ j == swap ? 1 : 3 ], 0.0 );
      }
      check( what, find( frm, planet( "Vesta", "MaxAxes=5" ), &found ) == NULL,
             1, 0.0 );
      check( what, find( frm, sky_at( "ICRS", CRAFT ",MaxAxes=5" ), &found ) ==
                   NULL, 1, 0.0 );
      check( what, find( frm, planet( "Sun", CRAFT ",MaxAxes=5" ), &found ) ==
                   NULL, 1, 0.0 );

/* Directions on the sky are found from the axes of the Sun, not from those of
   another body. */
      other = (AstFrame *) body( "FIXED", CRAFT );
      frm = (AstFrame *) astCmpFrame( swap ? other : (AstFrame *) mars,
                                      swap ? (AstFrame *) mars : other, " " );
      map = find( frm, sky_at( "HPC", CRAFT ",MaxAxes=4" ), &found );
      check( what, map != NULL, 1, 0.0 );
      check_text( what, found ? astGetC( found, "System" ) : NULL, "HPC" );
      map = convert( frm, astCmpFrame( sky_at( "HPC", CRAFT ),
                                       planet( "Mars", " " ), " " ) );
      check( what, map != NULL, 1, 0.0 );
      frm = (AstFrame *) astCmpFrame( swap ? (AstFrame *) sky_at( "HPC", CRAFT )
                                           : (AstFrame *) mars,
                                      swap ? (AstFrame *) mars :
                                       (AstFrame *) sky_at( "HPC", CRAFT ),
                                      " " );
      map = find( frm, planet( "Sun", CRAFT ",MaxAxes=4" ), &found );
      check( what, map != NULL, 1, 0.0 );
      check_text( what, found ? astGetC( found, "Body" ) : NULL, "Sun" );
      check_error( what, 0 );
   }

/* Two pictures of unlike bodies are only aligned through their pixels, and
   only if the search reaches them. */
   fs1 = picture( "PIXEL", planet( "Mars", " " ), 1.0E-3 );
   fs2 = picture( "PIXEL", planet( "Moon", " " ), 2.0E-3 );
   check( "pictures", astConvert( fs1, fs2, "BODY" ) == NULL, 1, 0.0 );
   check( "pictures", astConvert( fs1, fs2, "BODY,SKY" ) == NULL, 1, 0.0 );
   map = (AstMapping *) astConvert( fs1, fs2, "BODY,PIXEL" );
   transform( map, 2, in, 2, out );
   check( "pictures", out[ 0 ], 2.0*in[ 0 ], 1.0E-12 );
   check( "pictures", out[ 1 ], 2.0*in[ 1 ], 1.0E-12 );
   map = (AstMapping *) astConvert( fs1, fs2, "" );
   transform( map, 2, in, 2, out );
   check( "pictures", out[ 0 ], 2.0*in[ 0 ], 1.0E-12 );
   astInvert( fs1 );
   astInvert( fs2 );
   check( "pictures", astConvert( fs1, fs2, "BODY" ) == NULL, 1, 0.0 );
   map = (AstMapping *) astConvert( fs1, fs2, "BODY,PIXEL" );
   transform( map, 2, pixel, 2, out );
   check( "pictures", out[ 0 ], pixel[ 0 ], 1.0E-12 );
   fs2 = picture( "GRID", planet( "Mars", "LonDir=West" ), 2.0E-3 );
   astInvert( fs2 );
   map = (AstMapping *) astConvert( fs1, fs2, "BODY,PIXEL" );
   transform( map, 2, pixel, 2, out );
   check( "pictures", out[ 0 ], 90.0, 1.0E-9 );
   check( "pictures", out[ 1 ], 115.0, 1.0E-9 );
   check( "pictures", astFindFrame( fs1, planet( "Moon", " " ), "" ) == NULL,
          1, 0.0 );
   check( "pictures", astFindFrame( fs1, sky_at( "HPC", CRAFT ), "" ) == NULL,
          1, 0.0 );
   check_error( "pictures", 0 );

/* The Stonyhurst system belongs to the Sun. This matters only when a
   conversion depends on it. */
   mars = planet( "Mars", "System=STONYHURST" );
   check_error( "Mars, STONYHURST", 0 );
   check_text( "Mars", mapping_class( convert( mars, astCopy( mars ) ) ),
               "UnitMap" );
   check_related( "Mars, STONYHURST", mars, planet( "Moon", " " ), 0 );
   check_related( "Mars, STONYHURST", mars, sky_at( "HPC", CRAFT ), 0 );
   check( "Mars", holds( astGetC( mars, "Title" ), "Stony" ), 0, 0.0 );
   for( i = 0; i < 4; i++ ) {
      frm = (AstFrame *) planet( "Mars", i > 1 ? "LonDir=West" : " " );
      if( i%2 ) {
         map = convert( mars, frm );
      } else {
         map = convert( frm, mars );
      }
      check_error( "Mars, STONYHURST", AST__ATTIN );
      check( "Mars, STONYHURST", map == NULL, 1, 0.0 );
      frm = astCopy( mars );
      astSet( frm, i > 1 ? "LonDir=West" : "LatType=Graphic" );
      convert( mars, frm );
      check_error( "Mars, STONYHURST", AST__ATTIN );
   }
   astSet( mars, "Body=Sun" );
   check_related( "Sun, STONYHURST", mars, body( "FIXED", "UseDefs=1" ), 1 );

/* For astConvert, a Frame with no value for Body describes the Sun. So it is
   not converted, and the System of the other body does not matter. */
   mars = planet( "Mars", "System=STONYHURST" );
   other = (AstFrame *) astBodyFrame( "System=FIXED" );
   check( "unset Body, STONYHURST", convert( mars, other ) == NULL, 1, 0.0 );
   check( "unset Body, STONYHURST", convert( other, mars ) == NULL, 1, 0.0 );
   check_error( "unset Body, STONYHURST", 0 );

/* A code in the template is used for the Frame that is found. */
   find( planet( "Vesta", "BodyCode=AA" ), planet( "Vesta", "BodyCode=VT" ),
         &found );
   check_text( "BodyCode", found ? astGetC( found, "BodyCode" ) : NULL, "VT" );

/* A search for the Stonyhurst system does not find another body. */
   check( "STONYHURST", find( planet( "Mars", " " ),
                              astBodyFrame( "System=STONYHURST" ), &found ) ==
                        NULL, 1, 0.0 );
   check_error( "STONYHURST", 0 );

/* A Region on another body. */
   reg = region( 0, planet( "Mars", " " ) );
   check( "Region", astFindFrame( reg, sky_at( "ICRS", CRAFT ), "" ) == NULL,
          1, 0.0 );
   check( "Region", astFindFrame( reg, planet( "Mars", "LatType=Graphic" ), ""
                                ) != NULL, 1, 0.0 );
   check_error( "Region", 0 );

/* The Sun, with its longitudes and latitudes in other forms. */
   for( isys = 0; isys < 2; isys++ ) {
      double centric[ 2 ];
      double pos[ 2 ] = { 1.0E-3, 1.5E-3 };
      snprintf( what, sizeof( what ), "Sun and sky, %s", systems[ isys ] );
      frm = (AstFrame *) sky_at( "HPC", CRAFT );
      other = (AstFrame *) body( systems[ isys ], CRAFT );
      transform( convert( frm, other ), 2, pos, 2, centric );
      check( what, centric[ 0 ] != AST__BAD, 1, 0.0 );
      other = (AstFrame *) body( systems[ isys ], CRAFT ",LonDir=West" );
      transform( convert( frm, other ), 2, pos, 2, out );
      check( what, out[ 0 ], -centric[ 0 ], 0.0 );
      check( what, out[ 1 ], centric[ 1 ], 0.0 );
      transform( convert( other, frm ), 2, out, 2, out );
      check( what, out[ 0 ], pos[ 0 ], 1.0E-14 );
      check( what, out[ 1 ], pos[ 1 ], 1.0E-14 );
      astSet( other, "LatType=Graphic" );
      for( i = 0; i < 2; i++ ) {
         map = i ? convert( frm, other ) : find( frm, other, &found );
         transform( map, 2, pos, 2, out );
         check( what, out[ 0 ], -centric[ 0 ], 0.0 );
         check( what, out[ 1 ], centric[ 1 ], 0.0 );
      }
      transform( convert( other, frm ), 2, out, 2, out );
      check( what, out[ 0 ], pos[ 0 ], 1.0E-14 );
      check( what, out[ 1 ], pos[ 1 ], 1.0E-14 );
      transform( convert( other, body( systems[ 1 - isys ], CRAFT ) ), 2,
                 in, 2, out );
      check( what, remainder( out[ 0 ] + in[ 0 ] - ( isys ? 1.0 : -1.0 )*
                              ( CARR( 1 ) - STON( 1 ) )*D2R, 2.0*AST__DPI ),
             0.0, 1.0E-7 );
      check( what, out[ 1 ], in[ 1 ], 1.0E-12 );
   }
   astEnd;
}

/* A change that cannot be made leaves a FrameSet as it was. */
static void test_unchanged( void ) {
   static const struct {
      const char *body;
      const char *settings;
      const char *change;
      int code;
   } bad[] = {
      { "Mars", "Title=Mine", "System=STONYHURST", AST__ATTIN },
      { "Mars", "LatType=Graphic,Label(1)=Mine", "Body=Moon", AST__ILOST },
      { "Mars", "Domain=SPOT", "Body=Sun", AST__ILOST },
      { "Mars", "Domain=SPOT", "Domain=MARK,Body=Moon", AST__ILOST },
      { "Mars", " ", "Domain=MARK,Body=Moon", AST__ILOST },
      { "Ceres", " ", "LatType=Graphic", AST__ILOST },
      { "Ceres", "RadiusA=5E5", "LatType=Graphic", AST__ILOST },
      { "Mars", "LatType=Graphic", "LatType=Centric,RadiusB=3.3E6",
        AST__ILOST },
      { "Mars", " ", NULL, AST__ILOST },
      { "Sun", " ", "RadiusA=7.0E8", AST__ATTIN },
      { "Sun", "LatType=Graphic", "RadiusC=6.9E8", AST__ATTIN }
   };
   static const struct {
      const char *change;
      int code;
   } lists[] = {
      { "LatType=Graphic,Body=Moon", AST__ILOST },
      { "LonDir=West,System=STONYHURST", AST__ATTIN },
      { "LatType=Graphic,RadiusA=-1", AST__ATTIN },
      { "LonDir=West,LatType=Neither", AST__ATTIN }
   };
   AstBodyFrame *bf;
   AstFrameSet *copy;
   AstFrameSet *fs;
   char what[ 200 ];
   const double x[ 2 ] = { 53.4, 33.0 };
   double got[ 2 ];
   double sign;
   double want[ 2 ];
   int i;
   int ireg;

   astBegin;
   for( i = 0; i < (int)( sizeof( bad )/sizeof( bad[ 0 ] ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s, %s", bad[ i ].body,
                bad[ i ].settings, bad[ i ].change ? bad[ i ].change :
                                                     "clear Body" );
      bf = planet( bad[ i ].body, bad[ i ].settings );
      for( ireg = 0; ireg < 2; ireg++ ) {
         fs = image( bf, 1 );
         if( ireg ) astAddFrame( fs, AST__CURRENT, astUnitMap( 2, " " ),
                                 region( 0, bf ) );
         astSet( astGetFrame( fs, AST__CURRENT ), "ID=map" );
         copy = astCopy( fs );
         transform( (AstMapping *) fs, 2, x, 2, want );
         if( bad[ i ].change ) {
            astSet( fs, "%s", bad[ i ].change );
         } else {
            astClear( fs, "Body" );
         }
         check_error( what, bad[ i ].code );
         transform( (AstMapping *) fs, 2, x, 2, got );
         check( what, got[ 0 ], want[ 0 ], 0.0 );
         check( what, got[ 1 ], want[ 1 ], 0.0 );

/* A Region keeps any value that was set before the one that failed. */
         check( what, astEqual( fs, copy ), !ireg ||
                !holds( bad[ i ].change, "Domain=" ), 0.0 );
         check_text( what, astGetC( fs, "Class" ), "FrameSet" );
         check( what, astGetI( fs, "Nframe" ), 2 + ireg, 0.0 );
         check( what, astGetI( fs, "Current" ), 2 + ireg, 0.0 );
         check_text( what, astGetC( astGetFrame( fs, AST__CURRENT ), "ID" ),
                     "map" );
         if( !ireg ) {
            check_attributes( what, astGetFrame( fs, AST__CURRENT ), bf );
         } else {
            check_text( what, astGetC( fs, "Body" ), bad[ i ].body );
            check_text( what, astGetC( astGetFrame( fs, AST__CURRENT ),
                                       "Class" ), "Circle" );
         }

/* It can still be used. */
         sign = strcmp( astGetC( fs, "LonDir" ), "West" ) ? -1.0 : 1.0;
         astSet( fs, "LonDir=West" );
         check_error( what, 0 );
         transform( (AstMapping *) fs, 2, x, 2, got );
         check( what, remainder( got[ 0 ] - sign*want[ 0 ], 2.0*AST__DPI ),
                0.0, 1.0E-13 );
      }
   }

/* If one of a list of changes fails, each pixel stays on the same point,
   whether or not the others were made. */
   for( i = 0; i < (int)( sizeof( lists )/sizeof( lists[ 0 ] ) ); i++ ) {
      for( ireg = 0; ireg < 2; ireg++ ) {
         snprintf( what, sizeof( what ), "%s, %d", lists[ i ].change, ireg );
         bf = planet( "Mars", " " );
         fs = image( bf, 1 );
         if( ireg ) astAddFrame( fs, AST__CURRENT, astUnitMap( 2, " " ),
                                 region( 0, bf ) );
         transform( (AstMapping *) fs, 2, x, 2, want );
         astSet( fs, "%s", lists[ i ].change );
         check_error( what, lists[ i ].code );
         transform( (AstMapping *) fs, 2, x, 2, got );
         transform( convert( astGetFrame( fs, AST__CURRENT ), bf ), 2, got, 2,
                    got );
         check_same( what, got, want, 1.0E-13 );
         check_error( what, 0 );
      }
   }

/* Changes that can be made keep each pixel on the same point. */
   fs = image( planet( "Mars", " " ), 1 );
   transform( (AstMapping *) fs, 2, x, 2, want );
   astSet( fs, "LatType=Graphic" );
   transform( (AstMapping *) fs, 2, x, 2, got );
   check( "Mars", remainder( got[ 0 ] + want[ 0 ], 2.0*AST__DPI ), 0.0,
          1.0E-13 );
   check( "Mars", tan( want[ 1 ] )/tan( got[ 1 ] ),
          ( 3376.2*3376.2 )/( 3396.19*3396.19 ), 1.0E-12 );
   check_text( "Mars", astGetC( fs, "Label(1)" ),
               "Mars planetographic longitude (west)" );
   astClear( fs, "LatType" );
   transform( (AstMapping *) fs, 2, x, 2, got );
   check_same( "Mars", got, want, 1.0E-13 );
   fs = image( planet( "Ceres", " " ), 1 );
   astSet( fs, "RadiusA=487300,RadiusC=454700,LatType=Graphic" );
   check_error( "Ceres", 0 );
   transform( (AstMapping *) fs, 2, x, 2, got );
   check( "Ceres", got[ 0 ], want[ 0 ], 0.0 );
   check( "Ceres", tan( want[ 1 ] )/tan( got[ 1 ] ),
          ( 454.7*454.7 )/( 487.3*487.3 ), 1.0E-12 );
   astSet( fs, "RadiusA=490000" );
   check_error( "Ceres", 0 );
   astEnd;
}

/* The Title, the Labels and the Symbols of a map of any body. */
static void check_words( const char *what, void *frm, const char *title,
                         const char *lon, const char *lat ) {
   check_text( what, astGetC( frm, "Title" ), title );
   check_text( what, astGetC( frm, "Label(1)" ), lon );
   check_text( what, astGetC( frm, "Label(2)" ), lat );
   check_text( what, astGetC( frm, "Symbol(1)" ), "Lon" );
   check_text( what, astGetC( frm, "Symbol(2)" ), "Lat" );
   check( what, astTest( frm, "Title" ), 0, 0.0 );
   check( what, astTest( frm, "Label(1)" ), 0, 0.0 );
}

static void test_words( void ) {
   static const struct {
      const char *body;
      const char *settings;
      const char *change;
      int kept;
   } changes[] = {
      { "Mars", " ", "Body=mars", 1 },
      { "Mars", " ", "Body=Moon", 0 },
      { "Vesta", " ", "Body= VESTA", 1 },
      { "Vesta", " ", "Body=Ceres", 0 },
      { "Sun", " ", "Body=Sun", 1 },
      { "Mars", " ", "LatType=Centric", 1 },
      { "Mars", " ", "LatType=Graphic", 0 },
      { "Moon", " ", "LatType=Graphic", 0 },
      { "Mars", "LatType=Graphic", "LatType=Graphic", 1 },
      { "Mars", "LatType=Graphic", "LonDir=West", 1 },
      { "Mars", "LatType=Graphic", "LonDir=East", 0 },
      { "Mars", " ", "LonDir=East", 1 },
      { "Mars", " ", "LonDir=West", 0 },
      { "Sun", " ", "LonDir=West", 0 },
      { "Mars", " ", "RadiusA=3.4E6", 1 },
      { "Vesta", " ", "BodyCode=AS", 1 },
      { "Mars", " ", "Epoch=2020", 1 }
   };
   static const char *const attribs[ 3 ] = { "Body", "LatType", "LonDir" };
   AstBodyFrame *bf;
   AstFrame *found;
   char long_name[ 1000 ];
   char *dump;
   char text[ 100 ];
   int i;
   int len;

   astBegin;
   check_words( "Mars", planet( "Mars", "LatType=Graphic" ),
                "Mars planetographic coordinates",
                "Mars planetographic longitude (west)",
                "Mars planetographic latitude" );
   check_words( "Mars", planet( "mars", " " ),
                "Mars planetocentric coordinates",
                "Mars planetocentric longitude (east)",
                "Mars planetocentric latitude" );
   check_words( "Moon", planet( "Moon", "LatType=Graphic" ),
                "Moon planetographic coordinates",
                "Moon planetographic longitude (east)",
                "Moon planetographic latitude" );
   check_words( "Ceres", planet( "Ceres", "Projection=polar,LonDir=West" ),
                "Ceres planetocentric coordinates; polar projection",
                "Ceres planetocentric longitude (west)",
                "Ceres planetocentric latitude" );

/* The Sun keeps the names of its own systems. */
   check_words( "Sun", astBodyFrame( " " ),
                "Carrington heliographic coordinates",
                "Carrington longitude", "Heliographic latitude" );
   check_words( "Sun", planet( "Sun", "LatType=Centric,LonDir=East" ),
                "Carrington heliographic coordinates",
                "Carrington longitude", "Heliographic latitude" );
   check_words( "Sun", planet( "Sun", "LonDir=West" ),
                "Carrington heliographic coordinates",
                "Carrington longitude (west)", "Heliographic latitude" );
   bf = planet( "Sun", "LatType=Graphic,System=STONYHURST" );
   check_text( "Sun", astGetC( bf, "Label(1)" ), "Stonyhurst longitude" );
   check_text( "Sun", astGetC( bf, "Label(2)" ),
               "Heliographic latitude (planetographic)" );

/* Words that describe other coordinates are not kept. */
   for( i = 0; i < (int)( sizeof( changes )/sizeof( changes[ 0 ] ) ); i++ ) {
      bf = planet( changes[ i ].body, changes[ i ].settings );
      astSet( bf, "Title=Mine,Label(1)=Mine,Label(2)=Mine,Symbol(1)=M,"
                  "Symbol(2)=M" );
      astSet( bf, "%s", changes[ i ].change );
      snprintf( text, sizeof( text ), "%s, %s", changes[ i ].settings,
                changes[ i ].change );
      check( text, astTest( bf, "Title" ), changes[ i ].kept, 0.0 );
      check( text, astTest( bf, "Label(1)" ), changes[ i ].kept, 0.0 );
      check( text, astTest( bf, "Label(2)" ), changes[ i ].kept, 0.0 );
      check( text, astTest( bf, "Symbol(1)" ), changes[ i ].kept, 0.0 );
      check( text, astTest( bf, "Symbol(2)" ), changes[ i ].kept, 0.0 );
   }
   for( i = 0; i < 6; i++ ) {
      bf = planet( i < 3 ? "Mars" : "Sun", "LatType=Centric,LonDir=East" );
      if( i == 1 || i == 2 ) astSet( bf, "%s", i == 1 ? "LatType=Graphic" :
                                                        "LonDir=West" );
      astSet( bf, "Title=Mine" );
      astClear( bf, attribs[ i%3 ] );
      check( attribs[ i%3 ], astTest( bf, "Title" ), i > 2, 0.0 );
   }

/* The same is true of a Frame that is found by a search. */
   bf = planet( "Mars", "Title=Mine,Label(1)=Mine" );
   find( bf, planet( "Mars", " " ), &found );
   check_text( "found", found ? astGetC( found, "Title" ) : NULL, "Mine" );
   find( bf, planet( "Mars", "LatType=Graphic" ), &found );
   check_words( "found", found, "Mars planetographic coordinates",
                "Mars planetographic longitude (west)",
                "Mars planetographic latitude" );
   find( bf, planet( "Mars", "LonDir=West" ), &found );
   check_words( "found", found, "Mars planetocentric coordinates",
                "Mars planetocentric longitude (west)",
                "Mars planetocentric latitude" );
   find( bf, planet( "Mars", "LatType=Graphic,Title=Yours" ), &found );
   check_text( "found", found ? astGetC( found, "Title" ) : NULL, "Yours" );
   check( "found", found ? astTest( found, "Label(1)" ) : 1, 0, 0.0 );

/* A long name is kept in full, but not in the Labels. */
   for( len = 60; len < 1000; len += 400 ) {
      memset( long_name, 'N', sizeof( long_name ) );
      long_name[ len ] = '\0';
      bf = planet( long_name, "LatType=Graphic" );
      check_text( "long name", astGetC( bf, "Body" ), long_name );
      check( "long name", holds( astGetC( bf, "Label(1)" ),
             "NNNNNNNNNN planetographic longitude (east)" ), 1, 0.0 );
      check( "long name", holds( astGetC( bf, "Label(2)" ),
             "NNNNNNNNNN planetographic latitude" ), 1, 0.0 );
      check( "long name", holds( astGetC( bf, "Title" ),
             "NNNNNNNNNN planetographic coordinates" ), 1, 0.0 );
      dump = astToString( bf );
      check_attributes( "long name", astFromString( dump ), bf );
      dump = astFree( dump );
      check_related( "long name", bf, astCopy( bf ), 1 );
   }
   check_error( "words", 0 );
   astEnd;
}

/* Regions and geometry on a map with longitude to the west. */
static void test_west( void ) {
   static const double triangle[ 2 ][ 3 ] = { { 0.9, 1.0, 1.1 },
                                              { 0.0, 0.2, 0.0 } };
   AstBodyFrame *east;
   AstBodyFrame *west;
   AstMapping *map;
   AstRegion *mapped;
   AstRegion *reg;
   AstRegion *simp;
   char what[ 100 ];
   double a[ 2 ] = { 0.1, -0.6 };
   double b[ 2 ] = { 6.2, 0.7 };
   double got[ 2 ];
   double pos[ 2 ];
   double vertices[ 2 ][ 3 ];
   double want[ 2 ];
   int graphic;
   int i;
   int in;
   int inside;
   int j;
   int k;

   astBegin;
   for( graphic = 0; graphic < 2; graphic++ ) {
      east = planet( "Mars", "LonDir=East" );
      west = planet( "Mars", graphic ? "LatType=Graphic" : "LonDir=West" );
      map = convert( west, east );
      for( i = 0; i < NREGION; i++ ) {
         snprintf( what, sizeof( what ), "%s, %d", names[ i ], graphic );
         reg = region( i, west );
         if( i == 2 ) astSet( reg, "SimpVertices=0" );
         mapped = astMapRegion( reg, map, east );
         simp = astSimplify( mapped );
         check_text( what, astGetC( mapped, "LonDir" ), "East" );
         check_text( what, astGetC( simp, "LonDir" ), "East" );
         if( !graphic ) check_text( what, astGetC( simp, "Class" ),
                                    names[ i ] );
         inside = 0;
         for( j = 0; j < 72; j++ ) {
            for( k = -17; k <= 17; k++ ) {
               pos[ 0 ] = 5.0*j*D2R;
               pos[ 1 ] = 5.0*k*D2R;
               in = astPointInRegion( reg, pos );
               inside += in;
               transform( map, 2, pos, 2, got );
               check( what, astPointInRegion( mapped, got ), in, 0.0 );
               check( what, astPointInRegion( simp, got ), in, 0.0 );
            }
         }
         check( what, inside > 20 && inside < 1600, 1, 0.0 );
         check( what, astOverlap( reg, mapped ), 5, 0.0 );
         check_error( what, 0 );
      }
   }

/* The vertices of a Polygon go the other way round. Those that go clockwise
   around the inside of a triangle, for longitudes to the east, go clockwise
   around the outside if the same places have longitudes to the west. */
   reg = (AstRegion *) astPolygon( east, 3, 3, (const double *) triangle, NULL,
                                   " " );
   pos[ 0 ] = 1.0;
   pos[ 1 ] = 0.1;
   check( "vertices", astPointInRegion( reg, pos ), 1, 0.0 );
   for( i = 0; i < 3; i++ ) {
      vertices[ 0 ][ i ] = -triangle[ 0 ][ i ];
      vertices[ 1 ][ i ] = triangle[ 1 ][ i ];
   }
   pos[ 0 ] = -1.0;
   reg = (AstRegion *) astPolygon( planet( "Mars", "LonDir=West" ), 3, 3,
                                   (const double *) vertices, NULL, " " );
   check( "vertices", astPointInRegion( reg, pos ), 0, 0.0 );
   for( i = 0; i < 3; i++ ) {
      vertices[ 0 ][ i ] = -triangle[ 0 ][ 2 - i ];
      vertices[ 1 ][ i ] = triangle[ 1 ][ 2 - i ];
   }
   reg = (AstRegion *) astPolygon( planet( "Mars", "LonDir=West" ), 3, 3,
                                   (const double *) vertices, NULL, " " );
   check( "vertices", astPointInRegion( reg, pos ), 1, 0.0 );
   pos[ 0 ] = 2.0;
   check( "vertices", astPointInRegion( reg, pos ), 0, 0.0 );

/* The distance between two points does not depend on the direction, and an
   offset from one towards the other is the same point. */
   west = planet( "Mars", "LonDir=West" );
   map = convert( west, east );
   check( "astDistance", astDistance( west, a, b ), astDistance( east, a, b ),
          1.0E-14 );
   astOffset( west, a, b, 0.4, got );
   check( "astOffset", astDistance( west, a, got ), 0.4, 1.0E-14 );
   transform( map, 2, got, 2, got );
   transform( map, 2, a, 2, a );
   transform( map, 2, b, 2, b );
   astOffset( east, a, b, 0.4, want );
   check_same( "astOffset", got, want, 1.0E-14 );
   for( i = -1; i < 2; i++ ) {
      pos[ 0 ] = 340.0*D2R + 2.0*AST__DPI*i;
      pos[ 1 ] = 0.3;
      astNorm( west, pos );
      check( "astNorm", pos[ 0 ], 340.0*D2R, 1.0E-14 );
      pos[ 0 ] = -20.0*D2R;
      astNorm( west, pos );
      check( "astNorm", pos[ 0 ], 340.0*D2R, 1.0E-14 );
   }
   check_error( "west", 0 );
   astEnd;
}

/* A large Polygon that is drawn on the Sun and converted to an image keeps
   its shape if SimpVertices is zero. */
static void test_simpvertices( void ) {
   static const double half = 10.0*D2R;
   static const double lat = 55.0*D2R;
   static const char *const epoch = "Epoch=2022.8";
   AstBodyFrame *bf;
   AstMapping *map;
   AstRegion *mapped;
   AstRegion *reg;
   AstSkyFrame *sf;
   const char *observer;
   double centre[ 2 ];
   double dir[ 2 ];
   double points[ 2 ][ 4 ];
   double pos[ 2 ];
   int i;
   int in;
   int inside;
   int j;
   int keep;
   int wrong;

   astBegin;
   observer = observer_at( epoch, 0.0, 0.0, 1.496E11 );
   bf = astBodyFrame( "System=STONYHURST" );
   astSet( bf, "%s", epoch );
   set_all( (AstObject *) bf, observer );
   sf = astSkyFrame( "System=HPC" );
   astSet( sf, "%s", epoch );
   set_all( (AstObject *) sf, observer );
   map = convert( bf, sf );
   for( i = 0; i < 4; i++ ) {
      points[ 0 ][ i ] = ( i == 1 || i == 2 ? -half : half )/cos( lat );
      points[ 1 ][ i ] = lat + ( i < 2 ? half : -half );
   }
   centre[ 0 ] = 0.0;
   centre[ 1 ] = lat;
   for( keep = 0; keep < 2; keep++ ) {
      reg = (AstRegion *) astPolygon( bf, 4, 4, (const double *) points, NULL,
                                      "SimpVertices=%d", keep );
      if( !astPointInRegion( reg, centre ) ) astNegate( reg );
      mapped = astMapRegion( reg, map, sf );
      inside = 0;
      wrong = 0;
      for( i = -100; i <= 100; i++ ) {
         for( j = 0; j <= 100; j++ ) {
            dir[ 0 ] = i*9.6/3600.0*D2R;
            dir[ 1 ] = j*9.6/3600.0*D2R;
            astTranN( map, 1, 2, 1, dir, 0, 2, 1, pos );
            if( pos[ 0 ] == AST__BAD ) continue;
            in = astPointInRegion( reg, pos );
            inside += in;
            wrong += ( in != astPointInRegion( mapped, dir ) );
         }
      }
      check( "SimpVertices", inside > 200, 1, 0.0 );
      check( "SimpVertices", wrong > inside/20, keep, 0.0 );
      if( !keep ) check( "SimpVertices", wrong, 0, 0.0 );
   }
   check_error( "SimpVertices", 0 );
   astEnd;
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
#define COMET "Body=67P/Churyumov-Gerasimenko,BodyCode=CG,LatType=Graphic," \
              "LonDir=West,RadiusA=2500,RadiusB=2000.5,RadiusC=1500"

static void test_channels( void ) {
   static const char *const frames[] = {
      "UseDefs=1", CRAFT, GROUND, "System=STONYHURST,NegLon=0,Body=Sun",
      "Domain=SKY", "Body=Mars,LatType=Graphic", "Body=Moon,LonDir=West",
      COMET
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

/* The date of the reference positions, and an image or a map of the Sun in
   the given coordinates (the first two characters of CTYPE) and projection,
   with the given position at its reference point and pixels of "scale"
   degrees. */
#define DATE_CARD "DATE-OBS= '2022-10-24T19:47:33'\n"
#define RADIUS_CARD "RSUN_REF= 695700000.0\n"

static const char *map_cards( const char *code, const char *proj, double lon,
                              double lat, double scale ) {
   static char text[ 1000 ];
   snprintf( text, sizeof( text ),
             "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
             "CTYPE1  = '%sLN-%s'\nCTYPE2  = '%sLT-%s'\n"
             "CUNIT1  = 'deg'\nCUNIT2  = 'deg'\n"
             "CRPIX1  = 180.5\nCRPIX2  = 90.5\n"
             "CRVAL1  = %.17g\nCRVAL2  = %.17g\n"
             "CDELT1  = %.17g\nCDELT2  = %.17g\n",
             code, proj, code, proj, lon, lat, scale, scale );
   return text;
}

/* The codes for the two systems of a BodyFrame. */
static const char *const codes[ 2 ] = { "CR", "HG" };

/* The cards that give the position of each observer in "cases". */
#define GROUND_CARDS \
   "OBSGEO-X= -5466045.256954942\n" \
   "OBSGEO-Y= -2404388.737412784\n" \
   "OBSGEO-Z= 2242133.887690042\n"

static const char *const observer_cards[ 4 ] = {
   "",
   "DSUN_OBS= 9.3489464E10\nHGLN_OBS= -21.8\nHGLT_OBS= 3.5\n",
   "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
   GROUND_CARDS
};

/* Put a string of cards, each followed by a newline, into a FitsChan. */
static void put_cards( AstFitsChan *fc, const char *cards ) {
   const char *end;
   char card[ 81 ];

   while( ( end = strchr( cards, '\n' ) ) ) {
      snprintf( card, sizeof( card ), "%.*s", (int)( end - cards ), cards );
      astPutFits( fc, card, 0 );
      cards = end + 1;
   }
}

/* Read a header from its start. */
static AstFrameSet *read_back( AstFitsChan *fc ) {
   AstObject *result;

   astClear( fc, "Card" );
   result = astRead( fc );
   check_error( "read", 0 );
   return (AstFrameSet *) result;
}

/* Read a header given as two strings of cards. */
static AstFrameSet *read_header( const char *cards, const char *more,
                                 AstFitsChan **fc ) {
   *fc = astFitsChan( NULL, NULL, " " );
   put_cards( *fc, cards );
   put_cards( *fc, more );
   return read_back( *fc );
}

/* Count the warnings from a read that include the given text. */
static int warnings_about( AstFitsChan *fc, const char *text ) {
   AstKeyMap *warnings = astWarnings( fc );
   const char *value;
   int i;
   int result = 0;

   if( !warnings ) return result;
   for( i = 0; i < astMapSize( warnings ); i++ ) {
      if( astMapGet0C( warnings, astMapKey( warnings, i ), &value ) &&
          strstr( value, text ) ) result++;
   }
   return result;
}

/* Get the number of cards for a keyword. */
static int card_count( AstFitsChan *fc, const char *name ) {
   int result = 0;

   astClear( fc, "Card" );
   while( astFindFits( fc, name, NULL, 1 ) ) result++;
   return result;
}

/* Get the value of a keyword, or AST__BAD if it has none. */
static double card_value( AstFitsChan *fc, const char *name ) {
   double result = AST__BAD;

   astClear( fc, "Card" );
   if( !astTestFits( fc, name, NULL ) ) return AST__BAD;
   astClear( fc, "Card" );
   return astGetFitsF( fc, name, &result ) ? result : AST__BAD;
}

/* The same, for a string. */
static const char *card_text( AstFitsChan *fc, const char *name ) {
   char *result = NULL;

   astClear( fc, "Card" );
   if( !astTestFits( fc, name, NULL ) ) return NULL;
   astClear( fc, "Card" );
   return astGetFitsS( fc, name, &result ) ? result : NULL;
}

/* Check that the cards that give the solar observer describe the position in
   the given Frame at the date of the header, or are absent if it has none. */
static void check_observer_cards( const char *what, AstFitsChan *fc,
                                  void *frm ) {
   static const char *const names[] = { "HGLN_OBS", "HGLT_OBS", "DSUN_OBS",
                                        "MJD-OBS", "TIMESYS" };
   AstFitsChan *copy;
   char card[ 81 ];
   double want[ 3 ];
   int i;
   int there = astTest( frm, "ObsX" ) && astTest( frm, "ObsY" ) &&
               astTest( frm, "ObsZ" );

   for( i = 0; i < 3; i++ ) {
      check( what, card_count( fc, names[ i ] ), there, 0.0 );
   }
   if( !there ) return;

/* Use only these cards and the date. */
   copy = astFitsChan( NULL, NULL, " " );
   put_cards( copy, "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\n"
                    "CRPIX1  = 1.0\nCRPIX2  = 1.0\nCRVAL1  = 0.0\n"
                    "CRVAL2  = 0.0\nCDELT1  = 0.001\nCDELT2  = 0.001\n" );
   for( i = 0; i < 5; i++ ) {
      astClear( fc, "Card" );
      if( astFindFits( fc, names[ i ], card, 0 ) ) astPutFits( copy, card, 0 );
   }
   want[ 0 ] = astGetD( frm, "ObsX" );
   want[ 1 ] = astGetD( frm, "ObsY" );
   want[ 2 ] = astGetD( frm, "ObsZ" );
   check_vector( what, read_back( copy ), want, 2.0 );
}

/* Check the type and units of the axes of one description. "version" is its
   letter, or an empty string. "proj" includes the hyphen. */
static void check_types( const char *what, AstFitsChan *fc,
                         const char *version, const char *code,
                         const char *proj ) {
   char name[ 20 ];
   char want[ 80 ];
   int axis;

   for( axis = 1; axis <= 2; axis++ ) {
      snprintf( name, sizeof( name ), "CTYPE%d%s", axis, version );
      snprintf( want, sizeof( want ), "%s%s%s", code, axis == 1 ? "LN" : "LT",
                proj );
      check_text( what, card_text( fc, name ), want );
      snprintf( name, sizeof( name ), "CUNIT%d%s", axis, version );
      check_text( what, card_text( fc, name ), "deg" );
   }
}

/* Write a FrameSet to a FitsChan, after any cards it has. */
static int write_to( AstFitsChan *fc, AstFrameSet *fs, const char *encoding ) {
   int result;

   astSetC( fc, "Encoding", encoding );
   astClear( fc, "Card" );
   result = fs ? astWrite( fc, fs ) : 0;
   check_error( encoding, 0 );
   return result;
}

/* Write a FrameSet as a FITS-WCS header, and check that it has none of the
   keywords that describe directions on the sky. */
static AstFitsChan *write_header( const char *what, AstFrameSet *fs ) {
   static const char *const absent[] = { "RADESYS", "EQUINOX" };
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   int i;

   check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   for( i = 0; i < 2 && fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT )
                                             ); i++ ) {
      check( absent[ i ], card_count( fc, absent[ i ] ), 0, 0.0 );
   }
   return fc;
}

/* The largest difference allowed, in radians, between a position and the same
   position after a FrameSet has been written and read. */
#define TRIPTOL 1.0E-10

/* Check that two FrameSets give the same positions to some pixels, with a
   tolerance in radians. */
static void check_pixels( const char *what, AstFrameSet *got,
                          AstFrameSet *want, double tol ) {
   static const double x[ 4 ] = { 180.5, 210.5, 100.0, 160.0 };
   static const double y[ 4 ] = { 90.5, 70.5, 110.0, 45.0 };
   AstFrameSet *fs[ 2 ];
   AstSkyFrame *sphere;
   double out[ 2 ][ 4 ];
   double pos[ 2 ][ 2 ];
   int i;
   int ilon;
   int j;

   if( !got || !want ||
       !astIsASkyFrame( astGetFrame( got, AST__CURRENT ) ) ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   fs[ 0 ] = got;
   fs[ 1 ] = want;
   sphere = astSkyFrame( " " );
   for( j = 0; j < 4; j++ ) {
      for( i = 0; i < 2; i++ ) {
         astTran2( fs[ i ], 1, x + j, y + j, 1, out[ i ], out[ i ] + 1 );
         ilon = astGetI( fs[ i ], "LonAxis" ) - 1;
         pos[ i ][ 0 ] = out[ i ][ ilon ];
         pos[ i ][ 1 ] = out[ i ][ 1 - ilon ];
      }
      check( what, pos[ 1 ][ 0 ] != AST__BAD, 1, 0.0 );
      check( what, astDistance( sphere, pos[ 0 ], pos[ 1 ] ), 0.0, tol );
   }
}

/* The numerical attributes that are kept by a header, with the difference
   allowed between a value and the same value read from a header. */
static const struct {
   const char *name;
   double tol;
} kept[] = {
   { "Epoch", 1.0E-10 }, { "ObsX", 0.5 }, { "ObsY", 0.5 }, { "ObsZ", 0.5 },
   { "SunRadius", 1.0E-5 }, { "ObsAlt", 1.0E-5 }
};

/* The same, with the attributes of the two current Frames. The default Title
   includes the projection, which a header always gives, so it is compared only
   if it has been set. */
static void check_round( const char *what, AstFrameSet *got,
                         AstFrameSet *want, double tol ) {
   static const char *const names[] = {
      "Class", "System", "Domain", "Title", "Label(1)", "Label(2)",
      "Symbol(1)", "NegLon", "ObsLon", "ObsLat"
   };
   AstFrame *frm1;
   AstFrame *frm2;
   char text[ 200 ];
   char where[ 400 ];
   int i;

   check_pixels( what, got, want, tol );
   if( !got || !want ) return;
   frm1 = astGetFrame( got, AST__CURRENT );
   frm2 = astGetFrame( want, AST__CURRENT );
   for( i = 0; i < (int)( sizeof( names )/sizeof( *names ) ); i++ ) {
      snprintf( where, sizeof( where ), "%s, %s", what, names[ i ] );
      if( !strcmp( names[ i ], "Title" ) ) {
         check( where, astTest( frm1, "Title" ), astTest( frm2, "Title" ),
                0.0 );
         if( !astTest( frm2, "Title" ) ) continue;
      }
      snprintf( text, sizeof( text ), "%s", astGetC( frm2, names[ i ] ) );
      check_text( where, astGetC( frm1, names[ i ] ), text );
   }
   for( i = 0; i < (int)( sizeof( kept )/sizeof( *kept ) ); i++ ) {
      snprintf( where, sizeof( where ), "%s, %s", what, kept[ i ].name );
      check( where, astTest( frm1, kept[ i ].name ),
             astTest( frm2, kept[ i ].name ), 0.0 );
      check( where, astGetD( frm1, kept[ i ].name ),
             astGetD( frm2, kept[ i ].name ), kept[ i ].tol );
   }
}

/* Get the position of a pixel, in degrees, with the longitude in the range 0
   to 360. */
static void pixel_position( AstFrameSet *fs, double x, double y,
                            double pos[ 2 ] ) {
   pos[ 0 ] = AST__BAD;
   pos[ 1 ] = AST__BAD;
   if( fs ) {
      astTran2( fs, 1, &x, &y, 1, pos, pos + 1 );
      if( pos[ 0 ] != AST__BAD ) {
         pos[ 0 ] = fmod( pos[ 0 ]/D2R + 720.0, 360.0 );
         pos[ 1 ] /= D2R;
      }
   }
}

/* Maps in both systems, with each way of giving the observer: the class and
   attributes, the conversion to helioprojective coordinates, and a round
   trip. */
static void test_fits( void ) {
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstFrameSet *hpc;
   char cards[ 300 ];
   char what[ 100 ];
   const double *point;
   double lat;
   double lon;
   double pos[ 2 ];
   double x;
   double y;
   int i;
   int j;
   int k;

   astBegin;
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 4; j++ ) {
         snprintf( what, sizeof( what ), "%sLN-CAR, observer %d", codes[ i ],
                   j );
         snprintf( cards, sizeof( cards ), "%s%s%s", DATE_CARD, RADIUS_CARD,
                   observer_cards[ j ] );

/* A map of the whole Sun. */
         fs = read_header( map_cards( codes[ i ], "CAR", 180.0, 0.0, 1.0 ),
                           cards, &fc );
         check( what, fs != NULL, 1, 0.0 );
         if( !fs ) continue;
         check( what, warnings_about( fc, "spherical" ), 0, 0.0 );
         check( what, warnings_about( fc, "_OBS" ), 0, 0.0 );
         frm = astGetFrame( fs, AST__CURRENT );
         check_text( what, astGetC( frm, "Class" ), "BodyFrame" );
         if( !astIsABodyFrame( frm ) ) continue;
         check_text( what, astGetC( frm, "Body" ), "Sun" );
         check_text( what, astGetC( frm, "System" ), systems[ i ] );
         check_text( what, astGetC( frm, "Domain" ), "BODY" );
         check( what, astTest( frm, "Domain" ), 0, 0.0 );
         check( what, astTest( frm, "Title" ), 0, 0.0 );
         pixel_position( fs, 210.5, 70.5, pos );
         check( what, pos[ 0 ], 210.0, 1.0E-9 );
         check( what, pos[ 1 ], -20.0, 1.0E-9 );

/* The date and the observer. */
         check( what, astGetD( frm, "Epoch" ),
                astGetD( astBodyFrame( EPOCH ), "Epoch" ), 1.0E-10 );
         check( what, astGetD( frm, "SunRadius" ), 6.957E8, 0.0 );
         check_vector( what, frm, j == 1 ? craft_vec : j == 2 ? other_vec : NULL,
                       j == 2 ? 3.0E4 : 1.0 );
         check( what, astTest( frm, "ObsLon" ), j == 3, 0.0 );

/* A map of a part of it, with the projection used by SDO. The pixel at each
   reference position is seen in the right direction. */
         fs = read_header( map_cards( codes[ i ], "CEA", i ? -23.0 : 160.0,
                                      -5.0, 0.5 ), cards, &fc );
         hpc = fs ? astFindFrame( fs, astSkyFrame( "System=HPC" ), " " ) : NULL;
         check( what, hpc != NULL, 1, 0.0 );
         for( k = 0; k < 2 && hpc; k++ ) {
            point = i ? cases[ j ].ston[ k ] : cases[ j ].carr[ k ];
            lon = point[ 0 ]*D2R;
            lat = point[ 1 ]*D2R;
            astTran2( fs, 1, &lon, &lat, 0, &x, &y );
            astTran2( hpc, 1, &x, &y, 1, pos, pos + 1 );
            check( what, remainder( pos[ 0 ], 2.0*AST__DPI )/D2R*3600.0,
                   tx[ k ]*3600.0, 0.01 );
            check( what, pos[ 1 ]/D2R*3600.0, ty[ k ]*3600.0, 0.01 );
         }

/* Write it, and read it back. */
         fc = write_header( what, fs );
         check_types( what, fc, "", codes[ i ], "-CEA" );
         check_observer_cards( what, fc, astGetFrame( fs, AST__CURRENT ) );
         check( what, card_count( fc, "OBSGEO-X" ), j == 3, 0.0 );
         check( what, card_value( fc, "RSUN_REF" ), 6.957E8, 0.0 );
         check( what, card_count( fc, "MJD-OBS" ), 1, 0.0 );
         check( what, card_count( fc, "WCSNAME" ), 0, 0.0 );
         check( what, card_count( fc, "CTYPE1A" ), 0, 0.0 );
         back = read_back( fc );
         check_round( what, back, fs, TRIPTOL );
      }
   }
   astEnd;
}

/* The position of the pixel (210.5,70.5) in a map with half degree pixels
   and the longitude 139 degrees at its reference point, from WCSLIB. The
   latitude there is zero in the first four and -23 degrees in the others. */
static const struct {
   const char *proj;
   double lon;
   double lat;
} projections[] = {
   { "CAR", 154.0, -10.0 },
   { "CEA", 154.0, -10.0514783946 },
   { "SFL", 154.2313991783, -10.0 },
   { "MOL", 155.7891583562, -9.0174367997 },
   { "TAN", 156.0751111526, -31.7334492522 },
   { "SIN", 157.0037382526, -32.1098524262 },
   { "ARC", 156.6716360781, -31.9763698684 },
   { "ZEA", 156.7517142919, -32.0086707295 },
   { "STG", 156.5157428648, -31.9132781701 }
};

/* Every projection can be read and written. */
static void test_fits_projections( void ) {
   static const char *const swapped =
      "CTYPE1  = 'CRLT-CAR'\nCTYPE2  = 'CRLN-CAR'\nCRPIX1  = 180.5\n"
      "CRPIX2  = 90.5\nCRVAL1  = 0.0\nCRVAL2  = 139.0\nCDELT1  = 0.5\n"
      "CDELT2  = 0.5\n";
   static const char *const rotated =
      "CTYPE1  = 'HGLN-TAN'\nCTYPE2  = 'HGLT-TAN'\nCRPIX1  = 180.5\n"
      "CRPIX2  = 90.5\nCRVAL1  = 139.0\nCRVAL2  = -23.0\nPC1_1   = 0.8\n"
      "PC1_2   = -0.6\nPC2_1   = 0.6\nPC2_2   = 0.8\nCDELT1  = 0.5\n"
      "CDELT2  = 0.5\n";
   AstFitsChan *fc;
   AstFrameSet *fs;
   char what[ 100 ];
   double pos[ 2 ];
   int i;
   int j;

   astBegin;
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < (int)( sizeof( projections )/sizeof( *projections ) );
           j++ ) {
         snprintf( what, sizeof( what ), "%sLN-%s", codes[ i ],
                   projections[ j ].proj );
         fs = read_header( map_cards( codes[ i ], projections[ j ].proj, 139.0,
                                      j < 4 ? 0.0 : -23.0, 0.5 ), DATE_CARD,
                           &fc );
         check_text( what, fs ? astGetC( fs, "System" ) : NULL, systems[ i ] );
         pixel_position( fs, 210.5, 70.5, pos );
         check( what, pos[ 0 ], projections[ j ].lon, 1.0E-9 );
         check( what, pos[ 1 ], projections[ j ].lat, 1.0E-9 );

         fc = write_header( what, fs );
         check_types( what, fc, "", codes[ i ], what + 4 );
         check_round( what, read_back( fc ), fs, TRIPTOL );
      }
   }

/* The latitude axis may be the first. */
   fs = read_header( swapped, DATE_CARD, &fc );
   check_text( "swapped", fs ? astGetC( fs, "System" ) : NULL, "FIXED" );
   if( fs ) check( "swapped", astGetI( fs, "LonAxis" ), 2, 0.0 );
   fc = write_header( "swapped", fs );
   check_text( "swapped", card_text( fc, "CTYPE1" ), "CRLT-CAR" );
   check_text( "swapped", card_text( fc, "CTYPE2" ), "CRLN-CAR" );
   check_round( "swapped", read_back( fc ), fs, TRIPTOL );

/* A rotated image. */
   fs = read_header( rotated, DATE_CARD, &fc );
   fc = write_header( "rotated", fs );
   check_types( "rotated", fc, "", "HG", "-TAN" );
   check_round( "rotated", read_back( fc ), fs, TRIPTOL );
   astEnd;
}

/* Images whose pixels are not related to the positions by a projection
   alone. */
static void test_fits_forms( void ) {
   static const char *bend_fwd = "u = x + 50*x*x";
   static const char *bend_inv = "x = 0.01*(sqrt(1 + 200*u) - 1)";
   static const char *const sip =
      "CTYPE1  = 'CRLN-TAN-SIP'\nCTYPE2  = 'CRLT-TAN-SIP'\n"
      "CRPIX1  = 180.5\nCRPIX2  = 90.5\nCRVAL1  = 139.0\nCRVAL2  = -23.0\n"
      "CD1_1   = 0.03\nCD1_2   = 0.0\nCD2_1   = 0.0\nCD2_2   = 0.03\n"
      "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
      "A_ORDER = 2\nA_0_2   = 2.0E-4\nA_1_1   = 1.0E-4\nB_ORDER = 2\n"
      "B_1_1   = 1.0E-4\n";

/* The positions of three pixels of this image, from WCSLIB. */
   static const double sip_pixels[ 3 ][ 2 ] = {
      { 210.5, 70.5 }, { 10.0, 20.0 }, { 300.0, 170.0 }
   };
   static const double sip_positions[ 3 ][ 2 ] = {
      { 139.9826613477, -23.5986862527 }, { 133.4464927779, -24.9746987519 },
      { 142.8910861471, -20.5444354322 }
   };
   static const double centre[ 2 ] = { -50.0, -50.0 };
   static const double fwd[] = { 1.0, 1, 1, 0,  2.0E-4, 1, 2, 0,
                                 1.0, 2, 0, 1,  1.0E-4, 2, 1, 1 };
   static const double inv[] = { 1.0, 1, 1, 0,  -2.0E-4, 1, 2, 0,
                                 1.0, 2, 0, 1,  -1.0E-4, 2, 1, 1 };
   static const char *const cube =
      "NAXIS   = 3\nCTYPE1  = 'CRLT-CAR'\nCTYPE2  = 'AWAV'\n"
      "CTYPE3  = 'CRLN-CAR'\nCUNIT1  = 'deg'\nCUNIT2  = 'nm'\n"
      "CUNIT3  = 'deg'\nCRPIX1  = 10.0\nCRPIX2  = 20.0\nCRPIX3  = 30.0\n"
      "CRVAL1  = 0.0\nCRVAL2  = 630.0\nCRVAL3  = 139.0\nCDELT1  = 0.5\n"
      "CDELT2  = 0.01\nCDELT3  = 0.5\nWCSNAME = 'A cube'\n";
   static const double cube_pixel[ 3 ] = { 12.0, 21.0, 34.0 };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *map;
   AstMapping *proj;
   char what[ 100 ];
   double out[ 3 ];
   double pos[ 2 ];
   int i;
   int j;

   astBegin;
   for( i = 0; i < 2; i++ ) {

/* A linear image is written with the projection that is linear, and so the
   units are those of longitude and latitude. */
      bf = body( systems[ i ], CRAFT );
      snprintf( what, sizeof( what ), "%s linear", systems[ i ] );
      fs = image( bf, 0 );
      astRemapFrame( fs, AST__BASE, astZoomMap( 2, 2.0, " " ) );
      fc = write_header( what, fs );
      check_types( what, fc, "", codes[ i ], "-CAR" );
      check_observer_cards( what, fc, bf );
      check_round( what, read_back( fc ), fs, TRIPTOL );

/* A tangent plane, whatever the Domain is. */
      fs = image( bf, 1 );
      astSet( fs, "Domain=SKY" );
      fc = write_header( what, fs );
      check_types( what, fc, "", codes[ i ], "-TAN" );
      astClear( fs, "Domain" );
      check_round( what, read_back( fc ), fs, TRIPTOL );

/* The "-TAB" algorithm. A position found from the table is good to a tenth
   of a pixel. */
      snprintf( what, sizeof( what ), "%s -TAB", systems[ i ] );
      map = (AstMapping *) astCmpMap( astMathMap( 1, 1, 1, &bend_fwd, 1,
                                                  &bend_inv,
                                                  "SimpFI=1,SimpIF=1" ),
                                      astUnitMap( 1, " " ), 0, " " );
      map = (AstMapping *) astCmpMap( astZoomMap( 2, 1.0E-4, " " ), map, 1,
                                      " " );
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      astAddFrame( fs, AST__BASE, map, bf );
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, fs, "FITS-WCS" ), 0, 0.0 );
      check( what, astGetI( fc, "Ncard" ), 0, 0.0 );
      fc = astFitsChan( NULL, NULL, "TabOK=1" );
      put_cards( fc, "NAXIS1  = 360\nNAXIS2  = 180\n" );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_types( what, fc, "", codes[ i ], "-TAB" );
      check_observer_cards( what, fc, bf );
      check_round( what, read_back( fc ), fs, 1.0E-5 );

/* SIP distortion. */
      snprintf( what, sizeof( what ), "%s -SIP", systems[ i ] );
      map = (AstMapping *) astCmpMap( astShiftMap( 2, centre, " " ),
                                      astPolyMap( 2, 2, 4, fwd, 4, inv, " " ),
                                      1, " " );
      map = (AstMapping *) astCmpMap( map, astZoomMap( 2, 2.0E-4, " " ), 1,
                                      " " );
      proj = (AstMapping *) astWcsMap( 2, AST__TAN, 1, 2, " " );
      astInvert( proj );
      fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
      astAddFrame( fs, AST__BASE, astCmpMap( map, proj, 1, " " ), bf );
      fc = astFitsChan( NULL, NULL, "SipOK=1" );
      put_cards( fc, "NAXIS1  = 100\nNAXIS2  = 100\n" );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_types( what, fc, "", codes[ i ], "-TAN-SIP" );
      check( what, card_count( fc, "A_ORDER" ), 1, 0.0 );
      check_round( what, read_back( fc ), fs, 1.0E-9 );
   }

   fs = read_header( sip, DATE_CARD, &fc );
   check_text( "-SIP", fs ? astGetC( fs, "System" ) : NULL, "FIXED" );
   for( j = 0; j < 3; j++ ) {
      pixel_position( fs, sip_pixels[ j ][ 0 ], sip_pixels[ j ][ 1 ], pos );
      check( "-SIP", pos[ 0 ], sip_positions[ j ][ 0 ], 1.0E-9 );
      check( "-SIP", pos[ 1 ], sip_positions[ j ][ 1 ], 1.0E-9 );
   }

/* A spectrum at each position. The name of the coordinates is that of the
   whole description. */
   fs = read_header( cube, observer_cards[ 1 ], &fc );
   check( "cube", fs && astGetI( fs, "Naxes" ) == 3, 1, 0.0 );
   if( fs ) {
      astTranN( fs, 1, 3, 1, cube_pixel, 1, 3, 1, out );
      check( "cube", out[ 0 ]/D2R, 1.0, 1.0E-9 );
      check( "cube", out[ 2 ]/D2R, 141.0, 1.0E-9 );
      frm = astGetFrame( fs, AST__CURRENT );
      check_text( "cube", astGetC( frm, "System(1)" ), "FIXED" );
      check_text( "cube", astGetC( frm, "System(2)" ), "AWAV" );
      check( "cube", astTest( frm, "RefRA(2)" ), 0, 0.0 );
      check( "cube", astTest( frm, "ObsX(1)" ), 1, 0.0 );
      check( "cube", astGetD( frm, "ObsX" ), astGetD( frm, "ObsX(1)" ), 0.0 );
   }
   for( i = 0; i < 2 && fs; i++ ) {

/* A reference direction for the spectrum is not a position on the Sun. */
      if( i == 1 ) astSet( fs, "RefRA(2)=12:39:18,RefDec(2)=-0:56:53" );
      fc = write_header( "cube", fs );
      check_text( "cube", card_text( fc, "CTYPE1" ), "CRLT-CAR" );
      check_text( "cube", card_text( fc, "CTYPE2" ), "AWAV" );
      check_text( "cube", card_text( fc, "CTYPE3" ), "CRLN-CAR" );
      check_text( "cube", card_text( fc, "CUNIT1" ), "deg" );
      check_text( "cube", card_text( fc, "CUNIT3" ), "deg" );
      check_text( "cube", card_text( fc, "WCSNAME" ), "A cube" );
      back = read_back( fc );
      check( "cube", back != NULL, 1, 0.0 );
      if( !back ) break;
      astTranN( back, 1, 3, 1, cube_pixel, 1, 3, 1, out );
      check( "cube", out[ 0 ]/D2R, 1.0, 1.0E-9 );
      check( "cube", out[ 2 ]/D2R, 141.0, 1.0E-9 );
      check_text( "cube", astGetC( back, "System(1)" ), "FIXED" );
   }
   check_error( "forms", 0 );
   astEnd;
}

/* The text that describes the coordinates. */
static void test_fits_text( void ) {
   static const char *const name_card = "WCSNAME = 'Carrington Heliographic'\n";
   static const char *const unnamed[] = { "", "WCSNAME = '   '\n" };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char title[ 200 ];
   int i;

   astBegin;
   fs = read_header( map_cards( "CR", "CEA", 139.0, -23.0, 0.03 ), name_card,
                     &fc );
   check( "WCSNAME", fs != NULL, 1, 0.0 );
   if( !fs ) {
      astEnd;
      return;
   }
   check_text( "WCSNAME", astGetC( fs, "Title" ), "Carrington Heliographic" );
   check_text( "WCSNAME", astGetC( fs, "Domain" ), "BODY" );
   check( "WCSNAME", astTest( fs, "Domain" ), 0, 0.0 );
   fc = write_header( "WCSNAME", fs );
   check( "WCSNAME", card_count( fc, "WCSNAME" ), 1, 0.0 );
   check_text( "WCSNAME", card_text( fc, "WCSNAME" ),
               "Carrington Heliographic" );
   back = read_back( fc );
   check_round( "WCSNAME", back, fs, TRIPTOL );

/* The Domain is not a name for the coordinates. */
   astSet( fs, "Domain=SPOT" );
   fc = write_header( "Domain", fs );
   check_text( "Domain", card_text( fc, "WCSNAME" ),
               "Carrington Heliographic" );
   astClear( fs, "Title" );
   fc = write_header( "Domain", fs );
   check( "Domain", card_count( fc, "WCSNAME" ), 0, 0.0 );

/* The name does not apply to another system. */
   for( i = 0; i < 2; i++ ) {
      fs = read_header( map_cards( codes[ i ], "CEA", 139.0, -23.0, 0.03 ),
                        DATE_CARD "WCSNAME = 'A name'\nCNAME1  = 'A label'\n",
                        &fc );
      if( !fs ) continue;
      check_text( "another system", astGetC( fs, "Title" ), "A name" );
      check_text( "another system", astGetC( fs, "Label(1)" ), "A label" );
      astSetC( fs, "System", systems[ i ] );
      check_text( "another system", astGetC( fs, "Title" ), "A name" );
      astSetC( fs, "System", systems[ 1 - i ] );
      check( "another system", astTest( fs, "Title" ), 0, 0.0 );
      check( "another system", astTest( fs, "Label(1)" ), 0, 0.0 );
      fc = write_header( "another system", fs );
      check_types( "another system", fc, "", codes[ 1 - i ], "-CEA" );
      check( "another system", card_count( fc, "WCSNAME" ), 0, 0.0 );
      check( "another system", card_count( fc, "CNAME1" ), 0, 0.0 );
   }

/* The System should be set first when they are given together. */
   check( "together", astTest( astBodyFrame( "Title=A name,System=STONYHURST" ),
                               "Title" ), 0, 0.0 );
   check_text( "together",
               astGetC( astBodyFrame( "System=STONYHURST,Title=A name" ),
                        "Title" ), "A name" );

/* The date is written even if it is that of the standard equinox. */
   for( i = 0; i < 2; i++ ) {
      fs = read_header( map_cards( codes[ i ], "CEA", 139.0, -23.0, 0.03 ),
                        "DATE-OBS= '2000-01-01T12:00:00'\n", &fc );
      check( "J2000", fs && astTest( fs, "Epoch" ), 1, 0.0 );
      if( !fs ) continue;
      fc = write_header( "J2000", fs );
      check( "J2000", card_count( fc, "DATE-OBS" ), 1, 0.0 );
      check( "J2000", card_value( fc, "MJD-OBS" ), 51544.5, 1.0E-9 );
   }

/* A header without a name. */
   for( i = 0; i < 2; i++ ) {
      fs = read_header( map_cards( "HG", "CAR", 0.0, 0.0, 1.0 ), unnamed[ i ],
                        &fc );
      check( "no name", fs && !astTest( fs, "Title" ), 1, 0.0 );
      if( fs ) {
         snprintf( title, sizeof( title ), "%s", astGetC( fs, "Title" ) );
         check( "no name", strstr( title, "Stonyhurst" ) != NULL, 1, 0.0 );
      }
   }
   check_error( "text", 0 );
   astEnd;
}

/* Headers with values that are absent, unusual or wrong can still be read. */
static void test_fits_odd( void ) {
   static const char *const bad[] = {
      DATE_CARD "DSUN_OBS= 'N/A'\nHGLN_OBS= 'N/A'\nHGLT_OBS= 'N/A'\n",
      DATE_CARD "DSUN_OBS= 1.5E11\nHGLN_OBS= 10.0\nHGLT_OBS= 95.0\n",
      DATE_CARD "CRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
      DATE_CARD "HGLN_OBS= 10.0\n",
      DATE_CARD "RSUN_REF= 0.0\n",
      DATE_CARD "RSUN_REF= 696.0\n"
   };

/* The cards of the synoptic maps from HMI. */
   static const char *const synoptic =
      "NAXIS   = 2\nNAXIS1  = 720\nNAXIS2  = 360\n"
      "CTYPE1  = 'CRLN-CEA'\nCTYPE2  = 'CRLT-CEA'\nCRPIX1  = 360.4\n"
      "CRPIX2  = 180.5\nCRVAL1  = 795420.0\nCRVAL2  = 0.0\n"
      "CDELT1  = -0.5\nCDELT2  = 0.25\nCUNIT1  = 'Degree'\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   double got[ 2 ];
   double lat;
   double lon;
   double x;
   double y;
   int i;
   int j;

   astBegin;

/* Most maps of the whole Sun do not say who observed it. */
   for( i = 0; i < 2; i++ ) {
      fs = read_header( map_cards( codes[ i ], "CAR", 180.0, 0.0, 1.0 ), "",
                        &fc );
      check( codes[ i ], fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT )
                                              ), 1, 0.0 );
      if( !fs ) continue;
      check( codes[ i ], astWarnings( fc ) == NULL, 1, 0.0 );
      for( j = 0; j < (int)( sizeof( kept )/sizeof( *kept ) ); j++ ) {
         check( kept[ j ].name, astTest( fs, kept[ j ].name ), 0, 0.0 );
      }
      fc = write_header( codes[ i ], fs );
      check( codes[ i ], card_count( fc, "MJD-OBS" ), 0, 0.0 );
      check( codes[ i ], card_count( fc, "RSUN_REF" ), 0, 0.0 );
      check_observer_cards( codes[ i ], fc, astGetFrame( fs, AST__CURRENT ) );
      check_round( codes[ i ], read_back( fc ), fs, TRIPTOL );
   }

/* A value that cannot be used gives a warning. */
   for( i = 0; i < (int)( sizeof( bad )/sizeof( *bad ) ); i++ ) {
      fs = read_header( map_cards( "CR", "CAR", 180.0, 0.0, 1.0 ), bad[ i ],
                        &fc );
      check( bad[ i ], fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ),
             1, 0.0 );
      check( bad[ i ], astWarnings( fc ) != NULL, 1, 0.0 );
      check( bad[ i ], fs && ( astTest( fs, "ObsX" ) ||
                               astTest( fs, "SunRadius" ) ), 0, 0.0 );
   }

/* A longitude may include whole rotations of the Sun. This one is 180
   degrees. */
   fs = read_header( synoptic, "CUNIT2  = 'Degree'\n", &fc );
   check( "rotations", fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT )
                                            ), 1, 0.0 );
   check( "rotations", astWarnings( fc ) == NULL, 1, 0.0 );
   for( i = 0; i < 2 && fs; i++ ) {
      x = 460.4;
      y = 60.5;
      astTran2( fs, 1, &x, &y, 1, got, got + 1 );
      astNorm( astGetFrame( fs, AST__CURRENT ), got );
      check( "rotations", got[ 0 ]/D2R, 130.0, 1.0E-9 );
      check( "rotations", got[ 1 ]/D2R, -31.5739613296, 1.0E-9 );
      lon = 130.0*D2R;
      lat = got[ 1 ];
      astTran2( fs, 1, &lon, &lat, 0, &x, &y );
      check( "rotations", x, 460.4, 1.0E-6 );
      check( "rotations", y, 60.5, 1.0E-6 );
      fc = write_header( "rotations", fs );
      back = read_back( fc );
      check_round( "rotations", back, fs, TRIPTOL );
      fs = back;
   }

/* The second axis of those maps is described as a sine. */
   fs = read_header( synoptic, "CUNIT2  = 'Sine Latitude'\n", &fc );
   check( "sine", fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ), 1,
          0.0 );
   check( "sine", warnings_about( fc, "CUNIT2='Sine Latitude' is not an angle" )
          > 0, 1, 0.0 );
   astEnd;
}

/* Create a SkyFrame or a BodyFrame from attribute settings that start with
   the System. */
static void *any_frame( const char *settings ) {
   AstFrame *result;

   if( !strncmp( settings, "System=FIXED", 12 ) ||
       !strncmp( settings, "System=STON", 11 ) ) {
      result = (AstFrame *) astBodyFrame( " " );
   } else {
      result = (AstFrame *) astSkyFrame( " " );
   }
   set_all( (AstObject *) result, settings );
   return result;
}

/* Add an alternate description, with the coordinates of the current Frame,
   which is left current. */
static void add_alternate( AstFrameSet *fs, const char *settings ) {
   int icurrent = astGetI( fs, "Current" );

   astAddFrame( fs, AST__CURRENT, astUnitMap( 2, " " ), any_frame( settings ) );
   astSetI( fs, "Current", icurrent );
}

/* Make the Frame that was read from the description with a given version
   letter current, if there is one. The base Frame is ignored. */
static int select_version( AstFrameSet *fs, const char *version ) {
   int i;

   for( i = 1; fs && i <= astGetI( fs, "Nframe" ); i++ ) {
      if( i != astGetI( fs, "Base" ) &&
          !strcmp( astGetC( astGetFrame( fs, i ), "Ident" ), version ) ) {
         astSetI( fs, "Current", i );
         return 1;
      }
   }
   return 0;
}

/* Check one description of a header that has been read against the Frame of
   the original FrameSet that it describes. Coordinates that rotate with the
   Sun, and directions among the stars, do not depend on the observer. */
static void check_version( const char *what, AstFrameSet *got,
                           const char *version, AstFrameSet *want,
                           int iframe ) {
   char system[ 50 ];
   int there;

   want = astCopy( want );
   astSetI( want, "Current", iframe );
   there = select_version( got, version );
   check( what, there, 1, 0.0 );
   if( there ) {
      snprintf( system, sizeof( system ), "%s", astGetC( want, "System" ) );
      check_text( what, astGetC( got, "System" ), system );
      if( strcmp( system, "FIXED" ) && strcmp( system, "ICRS" ) ) {
         check_round( what, got, want, TRIPTOL );
      } else {
         check_pixels( what, got, want, TRIPTOL );
      }
   }
}

#define FIXED_ "System=FIXED," EPOCH
#define STON_ "System=STONYHURST," EPOCH
#define HPC_ "System=HPC," EPOCH
#define ICRS_ "System=ICRS," EPOCH

/* Images with a primary and an alternate description. */
static const struct {
   const char *primary;        /* The attributes of the primary Frame */
   const char *alternate;      /* The attributes of the alternate Frame */
   int written;                /* Is the alternate written? */
   const char *obs;            /* The solar observer that is written */
} pairs[] = {

/* Coordinates that rotate with the Sun are always written, whatever the
   observer and the date are. */
   { HPC_ "," CRAFT, FIXED_ "," CRAFT, 1, CRAFT },
   { HPC_ "," CRAFT, FIXED_ "," OTHER, 1, CRAFT },
   { HPC_ "," CRAFT, "System=FIXED,Epoch=2015.0", 1, CRAFT },
   { HPC_, FIXED_ "," OTHER, 1, "" },
   { STON_ "," CRAFT, FIXED_ "," OTHER, 1, CRAFT },
   { FIXED_ "," CRAFT, "System=FIXED,Epoch=2015.0," OTHER, 1, CRAFT },
   { ICRS_ "," OTHER, FIXED_ "," CRAFT, 1, OTHER },
   { ICRS_, FIXED_ "," CRAFT, 1, CRAFT },
   { "System=ICRS", FIXED_ "," CRAFT, 1, CRAFT },

/* They give the observer to a description that depends on it. */
   { FIXED_ "," CRAFT, HPC_ "," CRAFT, 1, CRAFT },
   { FIXED_ "," CRAFT, HPC_ "," OTHER, 1, OTHER },
   { FIXED_ "," CRAFT, HPC_, 1, "" },
   { FIXED_ "," CRAFT, "System=HPR," EPOCH "," OTHER, 1, OTHER },
   { FIXED_ "," CRAFT, STON_ "," OTHER, 1, OTHER },
   { FIXED_ "," CRAFT, STON_, 1, "" },
   { FIXED_, HPC_ "," CRAFT, 1, CRAFT },
   { FIXED_, STON_ "," CRAFT, 1, CRAFT },
   { FIXED_ "," GROUND, HPC_ "," GROUND, 1, "" },
   { FIXED_ "," GROUND, HPC_ "," CRAFT "," GROUND, 1, CRAFT },
   { "System=FIXED," CRAFT, "System=HPC," OTHER, 1, OTHER },

/* Otherwise their own observer is written. */
   { FIXED_ "," CRAFT, ICRS_, 1, CRAFT },
   { FIXED_ "," CRAFT, ICRS_ "," OTHER, 1, CRAFT },
   { FIXED_, ICRS_ "," OTHER, 1, OTHER },
   { FIXED_, FIXED_ "," CRAFT, 1, CRAFT },

/* There is one date, which is that of the primary description, and one
   position on the Earth. */
   { FIXED_ "," CRAFT, "System=HPC,Epoch=2022.5," CRAFT, 0, CRAFT },
   { FIXED_ "," CRAFT, "System=STONYHURST,Epoch=2022.5," CRAFT, 0, CRAFT },
   { "System=FIXED", HPC_ "," CRAFT, 0, "" },
   { FIXED_, HPC_ "," GROUND, 0, "" },
   { FIXED_ "," GROUND, HPC_, 0, "" },

/* Coordinates that do not rotate with the Sun need the right date and
   observer. */
   { HPC_ "," CRAFT, STON_ "," CRAFT, 1, CRAFT },
   { HPC_, STON_, 1, "" },
   { STON_ "," CRAFT, HPC_ "," CRAFT, 1, CRAFT },
   { STON_ "," GROUND, STON_ "," GROUND, 1, "" },
   { "System=STONYHURST," CRAFT, "System=HPC," CRAFT, 1, CRAFT },
   { ICRS_, STON_ "," CRAFT, 1, CRAFT },
   { ICRS_ "," CRAFT, STON_ "," CRAFT, 1, CRAFT },
   { STON_ "," CRAFT, ICRS_ "," OTHER, 1, CRAFT },
   { HPC_ "," CRAFT, STON_ "," OTHER, 0, CRAFT },
   { HPC_ "," CRAFT, STON_, 0, CRAFT },
   { HPC_, STON_ "," CRAFT, 0, "" },
   { STON_ "," CRAFT, HPC_ "," OTHER, 0, CRAFT },
   { STON_, HPC_ "," CRAFT, 0, "" },
   { STON_ "," CRAFT, STON_ "," GROUND, 0, CRAFT },
   { ICRS_ "," OTHER, STON_ "," CRAFT, 0, OTHER },
   { HPC_ "," CRAFT, "System=STONYHURST,Epoch=2022.5," CRAFT, 0, CRAFT },
   { STON_ "," CRAFT, "System=STONYHURST," CRAFT, 0, CRAFT },
   { "System=STONYHURST," CRAFT, HPC_ "," CRAFT, 0, CRAFT }
};

/* The observer and the date in a header apply to all of its descriptions. */
static void test_fits_alternate( void ) {
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 300 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( pairs )/sizeof( *pairs ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s and %s", pairs[ i ].primary,
                pairs[ i ].alternate );
      fs = image( any_frame( pairs[ i ].primary ), 1 );
      add_alternate( fs, pairs[ i ].alternate );
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( what, card_count( fc, "CTYPE1" ), 1, 0.0 );
      check( what, card_count( fc, "CTYPE1A" ), pairs[ i ].written, 0.0 );
      check( what, card_count( fc, "MJD-OBS" ),
             strstr( pairs[ i ].primary, "Epoch" ) != NULL, 0.0 );
      check_observer_cards( what, fc, body( "FIXED", pairs[ i ].obs ) );
      back = read_back( fc );
      check_version( what, back, " ", fs, 2 );
      if( pairs[ i ].written ) check_version( what, back, "A", fs, 3 );
   }

/* Only the first description that depends on the observer decides it. */
   fs = image( any_frame( FIXED_ ), 1 );
   add_alternate( fs, FIXED_ "," OTHER );
   add_alternate( fs, HPC_ "," CRAFT );
   add_alternate( fs, STON_ "," OTHER );
   fc = write_header( "four", fs );
   check_types( "four", fc, "", "CR", "-TAN" );
   check_types( "four", fc, "A", "CR", "-TAN" );
   check_types( "four", fc, "B", "HP", "-TAN" );
   check( "four", card_count( fc, "CTYPE1C" ), 0, 0.0 );
   check_observer_cards( "four", fc, body( "FIXED", CRAFT ) );

/* One that is given by coordinates that rotate with the Sun is not decided by
   any that do not depend on it. */
   fs = image( any_frame( FIXED_ "," CRAFT ), 1 );
   add_alternate( fs, ICRS_ "," OTHER );
   add_alternate( fs, HPC_ "," OTHER );
   fc = write_header( "three", fs );
   check( "three", card_count( fc, "CTYPE1A" ), 1, 0.0 );
   check( "three", card_count( fc, "CTYPE1B" ), 1, 0.0 );
   check_observer_cards( "three", fc, body( "FIXED", OTHER ) );
   check_version( "three", read_back( fc ), "B", fs, 4 );

/* The first radius is written, and each description keeps its name. */
   fs = image( any_frame( FIXED_ ",SunRadius=6.96E8,Title=The Sun," CRAFT ),
               1 );
   add_alternate( fs, STON_ ",SunRadius=6.95E8,Title=A sun," CRAFT );
   fc = write_header( "SunRadius", fs );
   check( "SunRadius", card_count( fc, "RSUN_REF" ), 1, 0.0 );
   check( "SunRadius", card_value( fc, "RSUN_REF" ), 6.96E8, 0.0 );
   check_text( "Title", card_text( fc, "WCSNAME" ), "The Sun" );
   check_text( "Title", card_text( fc, "WCSNAMEA" ), "A sun" );
   astEnd;
}

/* Copy a FitsChan by way of the text of its cards, as if it had been written
   to a file. */
static AstFitsChan *through_text( AstFitsChan *fc ) {
   AstFitsChan *result = astFitsChan( NULL, NULL, " " );
   char card[ 81 ];

   astClear( fc, "Card" );
   while( astFindFits( fc, "%f", card, 1 ) ) astPutFits( result, card, 0 );
   return result;
}

/* Get a line of text for a Channel, with each "~" replaced by a line break. */
static const char *get_broken_line( void ) {
   static char line[ 2000 ];
   const char *text = get_line();
   char *p;

   if( !text ) return NULL;
   snprintf( line, sizeof( line ), "%s", text );
   for( p = line; *p; p++ ) if( *p == '~' ) *p = '\n';
   return line;
}

/* A Title of any length, with any characters, does not prevent a header from
   being written. */
static void test_fits_title( void ) {
   static const struct {
      int nx;                 /* Number of letters before the text */
      const char *text;
      int nkept;              /* Number of characters in the header, or -1 if
                                 the name is left out */
   } titles[] = {
      { 67, "", 67 }, { 68, "", 68 }, { 69, "", 68 }, { 200, "", 68 },
      { 65, "'", 66 }, { 66, "'", 67 }, { 67, "'", 67 }, { 66, "''", 67 },
      { 65, "'xx", 67 }, { 0, "''''''''''''''''''''''''''''''''''''x", 34 },
      { 10, "\fx", -1 }, { 10, "\tx", -1 }, { 10, "\303\274", -1 },
      { 70, "\f", -1 }, { 10, "\177", -1 }, { 10, " ~", 12 }
   };
   static const char *const versions[ 2 ] = { "", "A" };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char name[ 20 ];
   char title[ 300 ];
   char what[ 400 ];
   int i;
   int j;
   int ncard[ 2 ] = { 0, 0 };

   astBegin;

/* The primary description has a short name when the alternate is tested. */
   for( j = 0; j < 2; j++ ) {
      snprintf( name, sizeof( name ), "WCSNAME%s", versions[ j ] );
      for( i = -1; i < (int)( sizeof( titles )/sizeof( *titles ) ); i++ ) {
         memset( title, 'x', sizeof( title ) );
         if( i < 0 ) {
            strcpy( title, "Short" );
         } else {
            strcpy( title + titles[ i ].nx, titles[ i ].text );
         }
         snprintf( what, sizeof( what ), "%s, Title %d", name, i );
         fs = image( body( "FIXED", "Title=Primary" ), 1 );
         if( j ) add_alternate( fs, "System=FIXED" );
         astSetC( astGetFrame( fs, 2 + j ), "Title", title );
         fc = through_text( write_header( what, fs ) );
         check_error( what, 0 );
         check_types( what, fc, versions[ j ], "CR", "-TAN" );
         if( i < 0 ) {
            ncard[ j ] = astGetI( fc, "Ncard" );
            continue;
         }
         check( what, astGetI( fc, "Ncard" ),
                ncard[ j ] - ( titles[ i ].nkept < 0 ), 0.0 );
         back = read_back( fc );
         check( what, select_version( back, j ? "A" : " " ), 1, 0.0 );
         check_pixels( what, back, fs, TRIPTOL );
         if( !back ) continue;
         check( what, astTest( back, "Title" ), titles[ i ].nkept >= 0, 0.0 );
         if( titles[ i ].nkept < 0 ) continue;
         title[ titles[ i ].nkept ] = '\0';
         check_text( what, astGetC( back, "Title" ), title );
      }
   }

/* A line break cannot be given to astSet, but it can be read by an XmlChan. */
   astWrite( new_channel( 1 ), body( "FIXED", "Title=One~Two" ) );
   channel_next = channel_text;
   bf = astRead( astXmlChan( get_broken_line, NULL, " " ) );
   check_text( "line break", bf ? astGetC( bf, "Title" ) : NULL, "One\nTwo" );
   if( bf ) {
      fs = image( bf, 1 );
      fc = through_text( write_header( "line break", fs ) );
      check( "line break", astGetI( fc, "Ncard" ), ncard[ 0 ] - 1, 0.0 );
      check( "line break", card_count( fc, "WCSNAME" ), 0, 0.0 );
      check_pixels( "line break", read_back( fc ), fs, TRIPTOL );
   }
   check_error( "line break", 0 );
   astEnd;
}

/* These coordinates have no reference equinox, so one that is in the header
   does not say when they were observed. */
static void test_fits_equinox( void ) {
   static const char *const sys[] = { "CR", "HG", "HP", "HR" };
   static const char *const equinoxes[] = {
      "EQUINOX = 2000.0\n", "RADESYS = 'FK5'\n", "RADESYS = 'FK4'\n",
      "EQUINOX = 1950.0\nRADESYS = 'FK4'\n", "EQUINOX = 1.0E300\n"
   };
   static const char *const image_cards =
      "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\n"
      "CUNIT1  = 'arcsec'\nCUNIT2  = 'arcsec'\n"
      "CRPIX1  = 512.5\nCRPIX2  = 512.5\nCRVAL1  = 0.0\nCRVAL2  = 0.0\n"
      "CDELT1  = 1.0\nCDELT2  = 1.0\nDATE-AVG= '2022-10-24T19:47:33'\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *cvt;
   AstFrameSet *fs;
   char cards[ 200 ];
   char what[ 100 ];
   double x;
   double y;
   int i;
   int j;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < (int)( sizeof( equinoxes )/sizeof( *equinoxes ) );
           j++ ) {
         snprintf( what, sizeof( what ), "%s, %s", sys[ i ], equinoxes[ j ] );
         fc = astFitsChan( NULL, NULL, "Warnings=NoEquinox NoMJD-OBS" );
         put_cards( fc, map_cards( sys[ i ], "CAR", 0.0, 0.0, 1.0 ) );
         put_cards( fc, equinoxes[ j ] );
         fs = read_back( fc );
         check( what, fs != NULL, 1, 0.0 );
         check( what, astWarnings( fc ) == NULL, 1, 0.0 );
         if( !fs ) continue;
         check( what, astTest( fs, "Epoch" ), 0, 0.0 );
         check( what, astTest( fs, "Equinox" ), 0, 0.0 );
         fc = write_header( what, fs );
         check( what, card_count( fc, "DATE-OBS" ), 0, 0.0 );
         check( what, card_count( fc, "MJD-OBS" ), 0, 0.0 );
         back = read_back( fc );
         check( what, back && !astTest( back, "Epoch" ), 1, 0.0 );

/* A map without a date takes that of an image with which it is aligned. The
   Stonyhurst longitude is from sunpy. */
         if( i != 1 ) continue;
         back = read_header( image_cards, observer_cards[ 1 ], &fc );
         check( what, back != NULL, 1, 0.0 );
         if( !back ) continue;
         astInvert( back );
         astInvert( fs );
         cvt = astConvert( back, fs, " " );
         check( what, cvt != NULL, 1, 0.0 );
         if( !cvt ) continue;
         x = 812.5;
         y = 62.5;
         astTran2( cvt, 1, &x, &y, 1, &x, &y );
         check( what, x, 180.5 - 10.2864, 1.0E-4 );
      }

/* A date is used, whatever the equinox is. */
      snprintf( cards, sizeof( cards ), "%s%s", equinoxes[ 0 ], DATE_CARD );
      fs = read_header( map_cards( sys[ i ], "CAR", 0.0, 0.0, 1.0 ), cards,
                        &fc );
      check( sys[ i ], fs && astTest( fs, "Epoch" ), 1, 0.0 );
      if( !fs ) continue;
      check( sys[ i ], card_value( write_header( sys[ i ], fs ), "MJD-OBS" ),
             59876.0 + ( 19.0 + ( 47.0 + 33.0/60.0 )/60.0 )/24.0, 1.0E-8 );
   }

/* Other coordinates still take the date from the equinox. */
   fc = astFitsChan( NULL, NULL, "Warnings=NoMJD-OBS" );
   put_cards( fc, "CTYPE1  = 'GLON-CAR'\nCTYPE2  = 'GLAT-CAR'\n"
                  "CRPIX1  = 180.5\nCRPIX2  = 90.5\nCRVAL1  = 0.0\n"
                  "CRVAL2  = 0.0\nCDELT1  = -1.0\nCDELT2  = 1.0\n"
                  "EQUINOX = 2000.0\n" );
   fs = read_back( fc );
   check_text( "GALACTIC", fs ? astGetC( fs, "System" ) : NULL, "GALACTIC" );
   check( "GALACTIC", fs && astTest( fs, "Epoch" ), 1, 0.0 );
   check( "GALACTIC", warnings_about( fc, "date of observation" ), 1, 0.0 );
   astEnd;
}

/* The Mapping from the pixels of an image to longitude and latitude in
   radians, with the centre of the image at the given longitude on the
   equator. The pixels are one degree across. "sign" is the sign of the step
   in longitude, "angle" is a rotation in degrees, and if "swap" is set the
   first pixel axis is that of latitude. */
static AstMapping *flat_map( const int *dims, double lon, int sign,
                             double angle, int swap ) {
   const double c = cos( angle*D2R );
   const double s = sin( angle*D2R );
   double matrix[ 4 ];
   double shift1[ 2 ];
   double shift2[ 2 ];

   shift1[ 0 ] = -0.5*( 1 + dims[ 0 ] );
   shift1[ 1 ] = -0.5*( 1 + dims[ 1 ] );
   matrix[ swap ] = sign*c*D2R;
   matrix[ 1 - swap ] = -sign*s*D2R;
   matrix[ 2 + swap ] = s*D2R;
   matrix[ 3 - swap ] = c*D2R;
   shift2[ 0 ] = lon*D2R;
   shift2[ 1 ] = 0.0;
   return (AstMapping *) astCmpMap( astShiftMap( 2, shift1, " " ),
                    astCmpMap( astMatrixMap( 2, 2, 0, matrix, " " ),
                               astShiftMap( 2, shift2, " " ), 1, " " ),
                    1, " " );
}

/* Check that two FrameSets give the same positions to pixels all over an
   image, including its corners. */
static void check_image( const char *what, AstFrameSet *got,
                         AstFrameSet *want, const int *dims ) {
   AstFrameSet *fs[ 2 ];
   AstSkyFrame *sphere = astSkyFrame( " " );
   double out[ 2 ];
   double pos[ 2 ][ 2 ];
   double x;
   double y;
   int i;
   int ilon;
   int j;

   check( what, got != NULL, 1, 0.0 );
   if( !got ) return;
   fs[ 0 ] = got;
   fs[ 1 ] = want;
   for( i = 0; i < 49; i++ ) {
      x = 1 + ( i%7 )*( dims[ 0 ] - 1 )/6.0;
      y = 1 + ( i/7 )*( dims[ 1 ] - 1 )/6.0;
      for( j = 0; j < 2; j++ ) {
         astTran2( fs[ j ], 1, &x, &y, 1, out, out + 1 );
         ilon = astGetI( fs[ j ], "LonAxis" ) - 1;
         pos[ j ][ 0 ] = out[ ilon ];
         pos[ j ][ 1 ] = out[ 1 - ilon ];
      }
      check( what, astDistance( sphere, pos[ 0 ], pos[ 1 ] ), 0.0, TRIPTOL );
   }
}

/* A map that is linear in longitude and latitude can cover the whole Sun. */
static void test_fits_wide( void ) {
   static const int widths[] = { 100, 170, 190, 360 };
   static const double angles[] = { 0.0, 20.0 };
   static const double centres[ 2 ] = { 180.0, 0.0 };
   static const int cube_dims[ 3 ] = { 10, 360, 180 };
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstMapping *map;
   char cards[ 100 ];
   char name[ 20 ];
   char what[ 200 ];
   double in[ 3 ];
   double out[ 3 ];
   int bits;
   int dims[ 2 ];
   int height;
   int i;
   int k;
   int known;
   int rotated;
   int sign;
   int swap;
   int written;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      for( bits = 0; bits < 32; bits++ ) {
         k = bits & 1;
         sign = ( bits & 2 ) ? -1 : 1;
         swap = ( bits & 4 ) != 0;
         rotated = ( bits & 8 ) != 0;
         known = ( bits & 16 ) == 0;
         if( rotated && !known ) continue;

/* All of a rotated image is less than 90 degrees from the equator, and less
   than 180 degrees from the centre. If the size is not known, the area that
   is tested begins at the first pixel, so no pole should be near. */
         height = ( rotated || !known ) ? 60 : 180;
         dims[ swap ] = widths[ i ];
         dims[ 1 - swap ] = height;
         snprintf( what, sizeof( what ), "%s, %d degrees wide, step %d, "
                   "swap %d, rotated %d, size known %d", systems[ k ],
                   widths[ i ], sign, swap, rotated, known );
         fs = astFrameSet( astFrame( 2, "Domain=GRID" ), " " );
         astAddFrame( fs, AST__BASE, flat_map( dims, centres[ k ], sign,
                                               angles[ rotated ], swap ),
                      body( systems[ k ], CRAFT ) );
         fc = astFitsChan( NULL, NULL, " " );
         snprintf( cards, sizeof( cards ), "NAXIS1  = %d\nNAXIS2  = %d\n",
                   dims[ 0 ], dims[ 1 ] );
         if( known ) put_cards( fc, cards );
         written = write_to( fc, fs, "FITS-WCS" );
         check( what, written, 1, 0.0 );
         if( !written ) continue;
         snprintf( name, sizeof( name ), "%sLN-CAR", codes[ k ] );
         check_text( what, card_text( fc, swap ? "CTYPE2" : "CTYPE1" ), name );

/* The reference point is at the middle, which is as far as possible from the
   places where the projection ends. If the size is not known it is at the
   start of the pixel axis of longitude, and positions that are more than 180
   degrees from there are lost. */
         if( known ) {
            check( what, card_value( fc, "CRVAL1" ),
                   swap ? 0.0 : centres[ k ], 1.0E-9 );
            check( what, card_value( fc, "CRVAL2" ),
                   swap ? centres[ k ] : 0.0, 1.0E-9 );
            check( what, card_value( fc, "CRPIX1" ), 0.5*( 1 + dims[ 0 ] ),
                   1.0E-9 );
            check( what, card_value( fc, "CRPIX2" ), 0.5*( 1 + dims[ 1 ] ),
                   1.0E-9 );
         } else {
            check( what, card_value( fc, swap ? "CRPIX2" : "CRPIX1" ), 0.0,
                   0.0 );
         }
         if( known || widths[ i ] <= 170 ) {
            check_image( what, read_back( through_text( fc ) ), fs, dims );
         }
      }
   }

/* A spectrum at each position of a map. */
   map = (AstMapping *) astCmpMap( astZoomMap( 1, 0.01, " " ),
                                   flat_map( cube_dims + 1, 180.0, 1, 0.0, 0 ),
                                   0, " " );
   fs = astFrameSet( astFrame( 3, "Domain=GRID" ), " " );
   astAddFrame( fs, AST__BASE, map,
                astCmpFrame( astSpecFrame( "System=AWAV,Unit=nm" ),
                             body( "FIXED", CRAFT ), " " ) );
   fc = astFitsChan( NULL, NULL, " " );
   for( i = 0; i < 3; i++ ) {
      snprintf( name, sizeof( name ), "NAXIS%d", i + 1 );
      astSetFitsI( fc, name, cube_dims[ i ], NULL, 0 );
   }
   check( "cube", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check_text( "cube", card_text( fc, "CTYPE2" ), "CRLN-CAR" );
   fs = read_back( fc );
   check( "cube", fs != NULL, 1, 0.0 );
   if( fs ) {
      in[ 0 ] = 5.0;
      in[ 1 ] = 351.5;
      in[ 2 ] = 170.5;
      astTranN( fs, 1, 3, 1, in, 1, 3, 1, out );
      check( "cube", remainder( out[ 1 ]/D2R - 351.0, 360.0 ), 0.0, 1.0E-9 );
      check( "cube", out[ 2 ]/D2R, 80.0, 1.0E-9 );
   }

/* The reference point for coordinates on the sky does not depend on the size
   of the image. */
   dims[ 0 ] = 100;
   dims[ 1 ] = 60;
   fs = astFrameSet( astFrame( 2, "Domain=GRID" ), " " );
   astAddFrame( fs, AST__BASE, flat_map( dims, 180.0, 1, 0.0, 0 ),
                astSkyFrame( "System=GALACTIC" ) );
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, "NAXIS1  = 100\nNAXIS2  = 60\n" );
   check( "GALACTIC", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check( "GALACTIC", card_value( fc, "CRPIX1" ), 0.0, 0.0 );
   check( "GALACTIC", card_value( fc, "CRVAL1" ), 129.5, 1.0E-9 );
   check_error( "wide", 0 );
   astEnd;
}

/* Append the cards of one description to a string, with each "#" replaced by
   its version letter. */
static void add_version( char *text, size_t size, const char *cards,
                         char version ) {
   size_t used = strlen( text );

   for( ; *cards && used < size - 1; cards++ ) {
      text[ used++ ] = ( *cards == '#' ) ? version : *cards;
   }
   text[ used ] = '\0';
}

/* A header that describes both directions and positions on the Sun. Either can
   be converted to any other system, including the parts of the image that are
   not on the disc. */
static void test_fits_both( void ) {
   static const char *const hpln =
      "CTYPE1# = 'HPLN-TAN'\nCTYPE2# = 'HPLT-TAN'\n"
      "CUNIT1# = 'arcsec'\nCUNIT2# = 'arcsec'\nCRPIX1# = 512.5\n"
      "CRPIX2# = 512.5\nCRVAL1# = 0.0\nCRVAL2# = 0.0\nCDELT1# = 1.0\n"
      "CDELT2# = 1.0\n";
   static const char *const crln =
      "CTYPE1# = 'CRLN-CAR'\nCTYPE2# = 'CRLT-CAR'\n"
      "CUNIT1# = 'deg'\nCUNIT2# = 'deg'\nCRPIX1# = 512.5\n"
      "CRPIX2# = 512.5\nCRVAL1# = 160.0\nCRVAL2# = 0.0\nCDELT1# = 0.02\n"
      "CDELT2# = 0.02\n";

/* The first two are the pixels of the reference points, and the others are in
   the corona. */
   static const double x[ 4 ] = { 812.5, -87.5, 2212.5, 512.5 };
   static const double y[ 4 ] = { 62.5, 712.5, 512.5, -1387.5 };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *cvt;
   AstFrameSet *found;
   AstFrameSet *fs;
   AstFrameSet *lone;
   AstSkyFrame *icrs;
   char cards[ 1200 ];
   char what[ 100 ];
   double cur[ 2 ];
   double got[ 2 ];
   double want[ 2 ];
   int first;
   int i;
   int j;
   int k;

   astBegin;
   icrs = astSkyFrame( "System=ICRS" );
   for( first = 0; first < 2; first++ ) {
      for( i = 0; i < 4; i++ ) {
         snprintf( what, sizeof( what ), "%s primary, observer %d",
                   first ? "CRLN" : "HPLN", i );
         snprintf( cards, sizeof( cards ), "%s%s", DATE_CARD,
                   observer_cards[ i ] );
         add_version( cards, sizeof( cards ), hpln, first ? 'A' : ' ' );
         add_version( cards, sizeof( cards ), crln, first ? ' ' : 'A' );
         fs = read_header( cards, "", &fc );
         check( what, fs && astGetI( fs, "Nframe" ) == 3, 1, 0.0 );
         if( !fs || astGetI( fs, "Nframe" ) != 3 ) continue;
         check( what, astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ),
                first, 0.0 );

/* A conversion exists between the two Frames, both ways. */
         check( what, astConvert( astGetFrame( fs, 2 ), astGetFrame( fs, 3 ),
                                  " " ) != NULL, 1, 0.0 );
         check( what, astConvert( astGetFrame( fs, 3 ), astGetFrame( fs, 2 ),
                                  " " ) != NULL, 1, 0.0 );

/* The directions of the pixels, from either current Frame. The search for a
   conversion changes the base Frame of the FrameSet that is supplied. */
         lone = astCopy( fs );
         select_version( lone, first ? "A" : " " );
         astSet( lone, "System=ICRS" );
         for( j = 0; j < 2; j++ ) {
            select_version( fs, j ? "A" : " " );
            cvt = astConvert( astCopy( fs ), icrs, " " );
            found = astFindFrame( astCopy( fs ), icrs, " " );
            check( what, cvt && found, 1, 0.0 );
            if( !cvt || !found ) continue;
            for( k = 0; k < 4; k++ ) {
               pixel_position( lone, x[ k ], y[ k ], want );
               if( k < 2 ) {
                  check( what, want[ 0 ], cases[ i ].icrs[ k ][ 0 ],
                         0.01/3600.0 );
                  check( what, want[ 1 ], cases[ i ].icrs[ k ][ 1 ],
                         0.01/3600.0 );
               }
               astTran2( fs, 1, x + k, y + k, 1, cur, cur + 1 );
               pixel_position( cvt, cur[ 0 ], cur[ 1 ], got );
               check( what, got[ 0 ], want[ 0 ], 1.0E-8 );
               check( what, got[ 1 ], want[ 1 ], 1.0E-8 );
               pixel_position( found, x[ k ], y[ k ], got );
               check( what, got[ 0 ], want[ 0 ], 1.0E-8 );
               check( what, got[ 1 ], want[ 1 ], 1.0E-8 );
            }
         }

/* Both are written, whichever is the primary description. */
         for( j = 0; j < 2; j++ ) {
            astSetI( fs, "Current", j + 2 );
            fc = astFitsChan( NULL, NULL, " " );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            check_types( what, fc, "", j != first ? "CR" : "HP",
                         j != first ? "-CAR" : "-TAN" );
            check( what, card_count( fc, "CTYPE1A" ) +
                         card_count( fc, "CTYPE1B" ), 1, 0.0 );
            back = read_back( fc );
            check( what, back && astGetI( back, "Nframe" ) == 3, 1, 0.0 );
            check_round( what, back, fs, TRIPTOL );
         }
      }
   }
   astEnd;
}

/* An image of the Sun, in which each pixel is a direction, after a change to
   heliographic coordinates. The pixels are not linear in these, so a header
   can only describe an image of a small part of the Sun, and is only written
   if the size of the image is known. A map of the Sun is linear in both sorts
   of heliographic coordinates, and can always be described. */
static void test_fits_changed( void ) {
   static const char *const image_cards =
      "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\n"
      "CUNIT1  = 'arcsec'\nCUNIT2  = 'arcsec'\n"
      "CRVAL1  = 300.0\nCRVAL2  = -450.0\nCDELT1  = 0.1\nCDELT2  = 0.1\n";
   static const char *const cube_cards =
      "CTYPE1  = 'HPLT-TAN'\nCTYPE2  = 'AWAV'\nCTYPE3  = 'HPLN-TAN'\n"
      "CUNIT1  = 'arcsec'\nCUNIT2  = 'nm'\nCUNIT3  = 'arcsec'\n"
      "CRPIX1  = 1024.5\nCRPIX2  = 20.0\nCRPIX3  = 1024.5\n"
      "CRVAL1  = -450.0\nCRVAL2  = 630.0\nCRVAL3  = 300.0\n"
      "CDELT1  = 0.1\nCDELT2  = 0.01\nCDELT3  = 0.1\n";
   static const int widths[ 2 ] = { 2048, 20 };
   static const int map_dims[ 2 ] = { 360, 180 };
   static const struct {
      const char *settings;
      int written;
   } changes[] = {
      { " ", 1 }, { "System=STONYHURST", 1 }, { "System=FIXED", 1 },
      { "System=STONYHURST,System=FIXED", 1 },

/* No axis type describes these. */
      { "LonDir=West", 0 }
   };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstFrameSet *found;
   char cards[ 400 ];
   char more[ 300 ];
   char size[ 100 ];
   char what[ 200 ];
   double got[ 2 ];
   double want[ 2 ];
   double x;
   double y;
   int i;
   int j;
   int k;
   int n;
   int written;

   astBegin;
   snprintf( more, sizeof( more ), "%s%s", DATE_CARD, observer_cards[ 1 ] );
   for( k = 0; k < 2; k++ ) {
      bf = bare_body( systems[ k ], " " );

/* Images of two sizes. The header of the smaller one is right to a tenth of a
   pixel, and a pixel covers about 0.007 degrees on the Sun. */
      for( i = 0; i < 2; i++ ) {
         n = widths[ i ];
         snprintf( cards, sizeof( cards ), "%sCRPIX1  = %g\nCRPIX2  = %g\n",
                   image_cards, 0.5*( n + 1 ), 0.5*( n + 1 ) );
         for( j = 0; j < 3; j++ ) {
            snprintf( what, sizeof( what ), "%s, image of %d pixels, %d sizes",
                      systems[ k ], n, j );
            fs = read_header( cards, more, &fc );
            found = astFindFrame( fs, bf, " " );
            check( what, found != NULL, 1, 0.0 );
            if( !found ) continue;
            fc = astFitsChan( NULL, NULL, " " );
            snprintf( size, sizeof( size ), "NAXIS1  = %d\n", n );
            if( j > 0 ) put_cards( fc, size );
            snprintf( size, sizeof( size ), "NAXIS2  = %d\n", n );
            if( j > 1 ) put_cards( fc, size );
            written = ( i == 1 && j == 2 );
            check( what, write_to( fc, found, "FITS-WCS" ), written, 0.0 );
            check( what, card_count( fc, "CTYPE1" ), written, 0.0 );
            if( !written ) continue;
            back = read_back( fc );
            check( what, back != NULL, 1, 0.0 );
            if( !back ) continue;
            frm = astGetFrame( found, AST__CURRENT );
            check_text( what, astGetC( back, "System" ), systems[ k ] );
            for( x = 1.0; x <= n; x += n - 1 ) {
               for( y = 1.0; y <= n; y += n - 1 ) {
                  astTran2( found, 1, &x, &y, 1, want, want + 1 );
                  astTran2( back, 1, &x, &y, 1, got, got + 1 );
                  check( what, astDistance( frm, got, want )/D2R, 0.0,
                         0.0007 );
               }
            }
         }
      }

/* A cube, with a wavelength axis between the two directions. */
      snprintf( what, sizeof( what ), "%s, cube", systems[ k ] );
      fs = read_header( cube_cards, more, &fc );
      found = astFindFrame( fs, astCmpFrame( bf, astSpecFrame( " " ), " " ),
                            " " );
      check( what, found != NULL, 1, 0.0 );
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, found, "FITS-WCS" ), 0, 0.0 );
      check( what, card_count( fc, "CTYPE1" ), 0, 0.0 );

/* If the image has both descriptions, only its directions are written. */
      snprintf( what, sizeof( what ), "%s, both", systems[ k ] );
      snprintf( cards, sizeof( cards ), "%sCRPIX1  = 1024.5\n"
                "CRPIX2  = 1024.5\n", image_cards );
      fs = read_header( cards, more, &fc );
      found = astFindFrame( astCopy( fs ), bf, " " );
      check( what, found != NULL, 1, 0.0 );
      if( found ) {
         astAddFrame( fs, AST__BASE,
                      astGetMapping( found, AST__BASE, AST__CURRENT ),
                      astGetFrame( found, AST__CURRENT ) );
         astSetI( fs, "Current", 2 );
         fc = astFitsChan( NULL, NULL, " " );
         check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
         check_text( what, card_text( fc, "CTYPE1" ), "HPLN-TAN" );
         check( what, card_count( fc, "CTYPE1A" ), 0, 0.0 );
      }

/* Maps, with and without their size. */
      for( i = 0; i < (int)( sizeof( changes )/sizeof( *changes ) ); i++ ) {
         for( j = 0; j < 2; j++ ) {
            snprintf( what, sizeof( what ), "%s map, %s, %d", systems[ k ],
                      changes[ i ].settings, j );
            fs = read_header( map_cards( codes[ k ], "CAR", 180.0, 0.0, 1.0 ),
                              more, &fc );
            set_all( (AstObject *) fs, changes[ i ].settings );
            fc = astFitsChan( NULL, NULL, " " );
            if( j ) put_cards( fc, "NAXIS1  = 360\nNAXIS2  = 180\n" );
            written = changes[ i ].written;
            check( what, write_to( fc, fs, "FITS-WCS" ), written, 0.0 );
            check( what, card_count( fc, "CTYPE1" ), written, 0.0 );
            if( written ) check_image( what, read_back( fc ), fs, map_dims );
         }
      }
   }
   check_error( "changed", 0 );
   astEnd;
}

/* Offsets on the sky are described by two sets of axes, one of them absolute.
   A set of positions on the Sun is not part of that. */
static void test_fits_offset( void ) {
   static const char *const offset =
      "CTYPE1  = 'OFLN-TAN'\nCTYPE2  = 'OFLT-TAN'\nCRPIX1  = 180.5\n"
      "CRPIX2  = 90.5\nCRVAL1  = 0.0\nCRVAL2  = 0.0\nCDELT1  = 0.001\n"
      "CDELT2  = 0.001\n";
   static const char *const carrington =
      "CTYPE1B = 'CRLN-CAR'\nCTYPE2B = 'CRLT-CAR'\nCRPIX1B = 180.5\n"
      "CRPIX2B = 90.5\nCRVAL1B = 20.0\nCRVAL2B = 0.0\nCDELT1B = 0.1\n"
      "CDELT2B = 0.1\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char cards[ 600 ];
   double pos[ 2 ];
   int i;

   astBegin;

/* An image with offsets, written with a map of the Sun as an alternate. */
   fs = read_header( map_cards( "HP", "TAN", 0.0, 0.0, 0.001 ), DATE_CARD,
                     &fc );
   check( "offset", fs != NULL, 1, 0.0 );
   astSet( fs, "SkyRefIs=Origin,SkyRef(1)=0.002,SkyRef(2)=-0.001" );
   add_alternate( fs, FIXED_ );
   fc = astFitsChan( NULL, NULL, " " );
   check( "offset", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check_text( "offset", card_text( fc, "CTYPE1" ), "OFLN-TAN" );
   check( "offset", card_count( fc, "CTYPE1C" ), 0, 0.0 );
   back = read_back( fc );
   check( "offset", back && astGetI( back, "Nframe" ) == 3, 1, 0.0 );
   if( back && astGetI( back, "Nframe" ) == 3 ) {
      check_text( "offset", astGetC( back, "System" ), "HPC" );
      check_text( "offset", astGetC( back, "SkyRefIs" ), "Origin" );
      check_round( "offset", back, fs, TRIPTOL );
      for( i = 1; i <= 3; i++ ) {
         if( astIsABodyFrame( astGetFrame( back, i ) ) ) {
            astSetI( back, "Current", i );
         }
      }
      check_text( "offset", astGetC( back, "System" ), "FIXED" );
      astSetI( fs, "Current", 3 );
      check_pixels( "offset", back, fs, TRIPTOL );
   }

/* A header with offsets and nothing else but the map, which cannot be the
   absolute form of the offsets even if it says so. */
   for( i = 0; i < 2; i++ ) {
      snprintf( cards, sizeof( cards ), "%s%s", carrington,
                i ? "SREFISB = 'ORIGIN'\nSREF1B  = 0.3\nSREF2B  = 0.2\n" :
                    "" );
      fs = read_header( offset, cards, &fc );
      check( "offsets only", fs && astGetI( fs, "Nframe" ) == 3, 1, 0.0 );
      if( !fs || astGetI( fs, "Nframe" ) != 3 ) continue;
      check_text( "offsets only", astGetC( fs, "Domain" ), "SKY_OFFSETS" );
      check( "offsets only", select_version( fs, "B" ), 1, 0.0 );
      check_text( "offsets only", astGetC( fs, "System" ), "FIXED" );
      check_text( "offsets only", astGetC( fs, "Domain" ), "BODY" );
      check_text( "offsets only", astGetC( fs, "SkyRefIs" ), "Ignored" );
      pixel_position( fs, 190.5, 70.5, pos );
      check( "offsets only", pos[ 0 ], 21.0, 1.0E-9 );
      check( "offsets only", pos[ 1 ], -2.0, 1.0E-9 );
   }
   check_error( "offset", 0 );
   astEnd;
}

/* A header that has been read can be written again with another date or
   observer. */
static void test_fits_rewrite( void ) {
   static const char *const start[] = {
      "",
      "DSUN_OBS= 1.5E11\nHGLN_OBS= 10.0\nHGLT_OBS= -4.0\n",
      "HGLN_OBS= 10.0\nHGLT_OBS= -4.0\n",
      "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
      "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nHGLT_OBS= 4.9\n",
      "OBSGEO-X= 5327448.0\nOBSGEO-Y= -1718665.0\nOBSGEO-Z= 3051566.0\n",
      "DSUN_OBS=\nHGLN_OBS=\nHGLT_OBS=\nRSUN_REF=\n",
      "DSUN_OBS= 'N/A'\nHGLN_OBS= 'N/A'\nHGLT_OBS= 'N/A'\n",
      "DSUN_OBS= 1.5E11\nWCSNAME = 'A name'\nEQUINOX = 2000.0\n"
   };
   static const char *const observers[] = {
      "", CRAFT, OTHER, GROUND
   };
   static const char *const epochs[] = {
      "", "Epoch=MJD 55484.000766000", EPOCH
   };
   static const char *const names[ 6 ] = {
      "ObsLon", "ObsLat", "ObsAlt", "ObsX", "ObsY", "ObsZ"
   };
   static const char *bend_fwd[ 2 ] = { "u = x + x*x", "v = y + x*y" };
   static const char *bend_inv[ 2 ] = { "x", "y" };
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 300 ];
   char what[ 300 ];
   int crln;
   int i;
   int j;
   int k;
   int m;

   astBegin;
   for( m = 0; m < 2; m++ ) {
      for( i = 0; i < (int)( sizeof( start )/sizeof( *start ) ); i++ ) {
         for( j = 0; j < (int)( sizeof( observers )/sizeof( *observers ) );
              j++ ) {
            snprintf( what, sizeof( what ), "%s, %sto %s", systems[ m ],
                      start[ i ], observers[ j ] );
            snprintf( cards, sizeof( cards ), "%s%s", DATE_CARD, start[ i ] );
            fs = read_header( map_cards( codes[ m ], "CAR", 139.0, 0.0, 0.5 ),
                              cards, &fc );
            check( what, fs != NULL, 1, 0.0 );
            if( !fs ) continue;
            crln = card_count( fc, "CRLN_OBS" );

/* A position on the Earth that is not used is left as it is. */
            k = strstr( observers[ j ], "ObsX" ) ? 3 : 0;
            for( ; k < 6; k++ ) astClear( fs, names[ k ] );
            set_all( (AstObject *) fs, observers[ j ] );
            set_all( (AstObject *) fs, epochs[ j%3 ] );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            check( what, card_count( fc, "HGLN_OBS" ) < 2, 1, 0.0 );
            check( what, card_count( fc, "DSUN_OBS" ) < 2, 1, 0.0 );
            check( what, card_count( fc, "CRLN_OBS" ), crln, 0.0 );
            check_types( what, fc, "", codes[ m ], "-CAR" );
            check_round( what, read_back( fc ), fs, TRIPTOL );
         }
      }

/* If nothing is written, the header is not changed. */
      fs = read_header( map_cards( codes[ m ], "CAR", 139.0, 0.0, 0.5 ),
                        observer_cards[ 1 ], &fc );
      if( fs ) {
         set_all( (AstObject *) fs, OTHER );
         astAddFrame( fs, AST__CURRENT,
                      astMathMap( 2, 2, 2, bend_fwd, 2, bend_inv, " " ),
                      body( systems[ m ], OTHER ) );
         check( "nothing written", write_to( fc, fs, "FITS-WCS" ), 0, 0.0 );
         check( "nothing written", card_value( fc, "HGLN_OBS" ), -21.8, 0.0 );
         check( "nothing written", card_value( fc, "DSUN_OBS" ), 9.3489464E10,
                0.0 );
      }
   }
   astEnd;
}

/* The other FITS encodings cannot describe positions on the Sun or on any other
   body. */
static void test_fits_encodings( void ) {
   static const char *const encodings[ 6 ] = {
      "FITS-IRAF", "FITS-AIPS", "FITS-AIPS++", "FITS-CLASS", "DSS", "FITS-PC"
   };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *map;
   char what[ 200 ];
   int i;
   int j;
   int k;
   int tan;
   int written;

   astBegin;
   for( i = 0; i < 6; i++ ) {
      for( j = 0; j < 4; j++ ) {
         for( k = 0; k < 4; k++ ) {
            bf = k < 2 ? body( systems[ k ], cases[ j ].obs ) :
                         planet( k == 2 ? "Mars" : "Io", cases[ j ].obs );
            snprintf( what, sizeof( what ), "%s, %s, %s, %s", encodings[ i ],
                      astGetC( bf, "Body" ), k < 2 ? systems[ k ] : "",
                      cases[ j ].obs );
            for( tan = 0; tan < 2; tan++ ) {
               fs = image( bf, tan );
               fc = astFitsChan( NULL, NULL, "TabOK=1,SipOK=1" );
               check( what, write_to( fc, fs, encodings[ i ] ), 0, 0.0 );
               check( what, astGetI( fc, "Ncard" ), 0, 0.0 );
            }

/* With a spectral axis, which FITS-CLASS needs. */
            map = (AstMapping *) astCmpMap( astGetMapping( fs, AST__BASE,
                                                           AST__CURRENT ),
                                            astZoomMap( 1, 1.0E9, " " ), 0,
                                            " " );
            fs = astFrameSet( astFrame( 3, "Domain=GRID" ), " " );
            astAddFrame( fs, AST__BASE, map, astCmpFrame( bf,
                         astSpecFrame( "System=FREQ,Unit=Hz,StdOfRest=LSRK,"
                                       "RefRA=12:39:18,RefDec=-0:56:53" ),
                         " " ) );
            fc = astFitsChan( NULL, NULL, " " );
            check( what, write_to( fc, fs, encodings[ i ] ), 0, 0.0 );
            check( what, astGetI( fc, "Ncard" ), 0, 0.0 );
         }
      }

/* They still describe directions, and leave out a map of the Sun. FITS-CLASS
   needs a spectral axis as well. A DSS header cannot describe an image that is
   centred on the celestial pole, as those above are, with this orientation. */
      snprintf( what, sizeof( what ), "%s, FK5 and FIXED", encodings[ i ] );
      fs = read_header( "CTYPE1  = 'RA---TAN'\nCTYPE2  = 'DEC--TAN'\n"
                        "CRPIX1  = 50.0\nCRPIX2  = 50.0\n"
                        "CRVAL1  = 20.0\nCRVAL2  = 10.0\n"
                        "CDELT1  = -0.01\nCDELT2  = 0.01\n"
                        "RADESYS = 'FK5'\n", "", &fc );
      astSet( fs, CRAFT );
      add_alternate( fs, FIXED_ "," CRAFT );
      written = strcmp( encodings[ i ], "FITS-CLASS" ) != 0;
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, fs, encodings[ i ] ), written, 0.0 );
      check( what, has_text( fc, "CRLN" ), 0, 0.0 );
      check( what, card_count( fc, "HGLN_OBS" ), 0, 0.0 );
      if( written ) {
         back = read_back( fc );
         check( what, back && astGetI( back, "Nframe" ) == 2, 1, 0.0 );
         if( back ) check_text( what, astGetC( back, "System" ), "FK5" );
         check_pixels( what, back, fs, TRIPTOL );
      }
   }

/* In the native encoding, nothing is lost. */
   for( k = 0; k < 2; k++ ) {
      bf = body( systems[ k ], CRAFT );
      astSet( bf, "Domain=SPOT,Title=A title" );
      fs = image( bf, 1 );
      fc = astFitsChan( NULL, NULL, " " );
      check( "NATIVE", write_to( fc, fs, "NATIVE" ), 1, 0.0 );
      back = read_back( fc );
      check( "NATIVE", back && astEqual( back, fs ), 1, 0.0 );
      check_attributes( "NATIVE", back ? astGetFrame( back, AST__CURRENT ) :
                        NULL, bf );
   }
   astEnd;
}

/* No axis type is defined for these coordinates, so none is written for
   them, whether they are the only description of an image or one of two. */
static void test_fits_none( void ) {
   static const struct {
      const char *body;
      const char *settings;
      int written;
   } maps[] = {
      { "Mars", " ", 1 },
      { "Mars", "LatType=Graphic", 1 },
      { "Moon", " ", 1 },
      { "Ceres", "BodyCode=AS", 1 },
      { "Mars", "System=STONYHURST", 0 },
      { "Ceres", " ", 0 },
      { "Ceres", "BodyCode=CG", 0 },
      { "Ceres", "BodyCode=HP", 0 },
      { "Ceres", "BodyCode=OF", 0 },
      { "CG", "BodyCode=CG", 0 },
      { "XX", "BodyCode=XX", 0 },
      { "Sun", "LonDir=West", 0 },
      { "Sun", "System=STONYHURST,LonDir=West", 0 },
      { "Sun", "LatType=Graphic", 1 },
      { "Sun", "LatType=Graphic,SunRadius=7.0E8", 1 },
      { "Sun", "LatType=Centric,LonDir=East", 1 }
   };
   static const char *const absent[] = {
      "CRLN", "CRLT", "HGLN", "HGLT", "MALN", "SELN", "RSUN_REF", "A_RADIUS",
      "HGLN_OBS"
   };
   static const double pixels[ 2 ][ 2 ] = { { 100.0, 110.0 },
                                            { 160.0, 45.0 } };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 200 ];
   double got[ 2 ];
   double want[ 2 ];
   int alt;
   int i;
   int j;
   int k;
   int n;
   int tan;

   astBegin;
   for( i = 0; i < (int)( sizeof( maps )/sizeof( maps[ 0 ] ) ); i++ ) {
      bf = planet( maps[ i ].body, EPOCH );
      set_all( (AstObject *) bf, CRAFT );
      set_all( (AstObject *) bf, maps[ i ].settings );
      for( k = 0; k < ( maps[ i ].written ? 4 : 8 ); k++ ) {
         tan = k%2;
         alt = ( k/2 )%2;
         snprintf( what, sizeof( what ), "%s, %s, %d", maps[ i ].body,
                   maps[ i ].settings, k );
         fs = image( bf, tan );
         if( alt ) {
            fs = image( any_frame( FIXED_ "," CRAFT ), tan );
            astAddFrame( fs, AST__CURRENT, astUnitMap( 2, " " ), bf );
            astSetI( fs, "Current", 2 );
         }
         fc = astFitsChan( NULL, NULL, "TabOK=%d", k/4 );
         n = write_to( fc, fs, "FITS-WCS" );
         if( maps[ i ].written ) {
            check( what, n, 1, 0.0 );
            check( what, card_count( fc, "CTYPE1A" ), alt, 0.0 );
            back = read_back( fc );
            check( what, back != NULL, 1, 0.0 );
            if( alt ) select_version( back, "A" );
            if( back ) {
               check( what, astIsABodyFrame( astGetFrame( back,
                                                          AST__CURRENT ) ),
                      1, 0.0 );
               if( tan ) {
                  check_pixels( what, back, image( bf, tan ), TRIPTOL );

/* The header of an image that is a linear map of longitude and latitude only
   describes the pixels within 180 degrees of its reference pixel. */
               } else {
                  for( j = 0; j < 2; j++ ) {
                     transform( (AstMapping *) back, 2, pixels[ j ], 2, got );
                     transform( (AstMapping *) image( bf, tan ), 2,
                                pixels[ j ], 2, want );
                     check( what, remainder( got[ 0 ] - want[ 0 ],
                                             2.0*AST__DPI ), 0.0, TRIPTOL );
                     check( what, got[ 1 ], want[ 1 ], TRIPTOL );
                  }
               }
            }
         } else if( alt ) {
            check( what, n, 1, 0.0 );
            check( what, card_count( fc, "CTYPE1" ), 1, 0.0 );
            check( what, card_count( fc, "CTYPE1A" ), 0, 0.0 );
            back = read_back( fc );
            check( what, back && astGetI( back, "Nframe" ) == 2, 1, 0.0 );
         } else {
            for( j = 0; j < (int)( sizeof( absent )/sizeof( absent[ 0 ] ) );
                 j++ ) {
               check( absent[ j ], has_text( fc, absent[ j ] ), 0, 0.0 );
            }
            back = n ? read_back( fc ) : NULL;
            check( what, back && astIsASkyFrame( astGetFrame( back,
                                                 AST__CURRENT ) ), 0, 0.0 );
         }
         check_error( what, 0 );
      }

/* The native encoding holds all of them. */
      fs = image( bf, 1 );
      fc = astFitsChan( NULL, NULL, " " );
      check( "NATIVE", write_to( fc, fs, "NATIVE" ), 1, 0.0 );
      back = read_back( fc );
      check( "NATIVE", back && astEqual( back, fs ), 1, 0.0 );
      check_attributes( "NATIVE", back ? astGetFrame( back, AST__CURRENT ) :
                        NULL, bf );
      check_error( "NATIVE", 0 );
   }
   astEnd;
}

/* The radii of Mars that are used in most of the maps below, and a map with
   the longitude 40 degrees at its reference point and pixels of 0.2 degrees. */
#define MARS_RADII \
   "A_RADIUS= 3396190.0\nB_RADIUS= 3396190.0\nC_RADIUS= 3376200.0\n"

static AstFrameSet *planet_map( const char *code, const char *more,
                                AstFitsChan **fc ) {
   return read_header( map_cards( code, "CAR", 40.0, 0.0, 0.2 ), more, fc );
}

/* The number of warnings from a read, and part of the text of the one that is
   issued if the direction of longitude is not known. */
#define NO_DIRECTION "does not say whether longitudes"

static int warning_count( AstFitsChan *fc ) {
   AstKeyMap *warnings = astWarnings( fc );
   return warnings ? astMapSize( warnings ) : 0;
}

/* Check the value of a keyword, or if "want" is NULL that it is absent. */
static void check_keyword( const char *what, AstFitsChan *fc, const char *name,
                           const char *want ) {
   check( what, card_count( fc, name ), want != NULL, 0.0 );
   if( want ) check_text( what, card_text( fc, name ), want );
}

/* Check the coordinates that a FrameSet describes. */
static void check_planet( const char *what, AstFrameSet *fs, const char *name,
                          const char *code, const char *lattype,
                          const char *londir ) {
   if( !fs || !astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ) ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   check_text( what, astGetC( fs, "Body" ), name );
   check_text( what, astGetC( fs, "BodyCode" ), code );
   check_text( what, astGetC( fs, "LatType" ), lattype );
   check_text( what, astGetC( fs, "LonDir" ), londir );
   check_text( what, astGetC( fs, "System" ), "FIXED" );
   check( what, astTest( fs, "Domain" ), 0, 0.0 );
}

/* Check the radii. */
static void check_radii( const char *what, AstFrameSet *fs, double a, double b,
                         double c ) {
   if( !fs ) return;
   check( what, astGetD( fs, "RadiusA" ), a, 0.0 );
   check( what, astGetD( fs, "RadiusB" ), b, 0.0 );
   check( what, astGetD( fs, "RadiusC" ), c, 0.0 );
}

/* Check that two maps have the same coordinates and the same positions. */
static void check_maps( const char *what, AstFrameSet *got, AstFrameSet *want,
                        double tol ) {
   static const char *const names[] = {
      "Class", "Body", "BodyCode", "LatType", "LonDir", "RadiusA", "RadiusB",
      "RadiusC", "Domain", "System"
   };
   char text[ 200 ];
   char where[ 400 ];
   int i;

   check( what, got && want, 1, 0.0 );
   if( !got || !want ) return;
   for( i = 0; i < (int)( sizeof( names )/sizeof( *names ) ); i++ ) {
      snprintf( where, sizeof( where ), "%s, %s", what, names[ i ] );
      snprintf( text, sizeof( text ), "%s", astGetC( want, names[ i ] ) );
      if( strcmp( names[ i ], "Body" ) ) {
         check_text( where, astGetC( got, names[ i ] ), text );
      } else {
         check( where, astChrMatch( astGetC( got, names[ i ] ), text ), 1,
                0.0 );
      }
   }
   snprintf( where, sizeof( where ), "%s, Epoch", what );
   check( where, astTest( got, "Epoch" ), astTest( want, "Epoch" ), 0.0 );
   check( where, astGetD( got, "Epoch" ), astGetD( want, "Epoch" ), 1.0E-10 );
   check_pixels( what, got, want, tol );
}

/* Write a map, check its WCSNAME, and check that it is the same when it is
   read back, without any warning. Returns the header. */
static AstFitsChan *check_written( const char *what, AstFrameSet *fs,
                                   const char *name ) {
   AstFitsChan *fc = write_header( what, fs );
   AstFrameSet *back;

   check_keyword( what, fc, "WCSNAME", name );
   back = read_back( astCopy( fc ) );
   check_maps( what, back, fs, TRIPTOL );
   return fc;
}

/* The type of latitude and the direction of longitude are given by the name of
   the coordinates. */
static void test_planet_names( void ) {
   static const struct {
      const char *name;        /* Value of WCSNAME */
      const char *lattype;
      const char *londir;
      int warn;                /* Is there a warning? */
      const char *written;     /* WCSNAME when written, if different */
   } names[] = {
      { "Planetocentric body-fixed (bodycentric)", "Centric", "East", 0,
        "Mars bodycentric, positive east" },
      { "PLANETOCENTRIC", "Centric", "East", 0,
        "Mars bodycentric, positive east" },
      { "Planetographic", "Graphic", "West", 1,
        "Mars planetographic, positive west" },
      { "Planetographic, positive west", "Graphic", "West", 0, NULL },
      { "Planetographic, East positive", "Graphic", "East", 0, NULL },
      { "Bodycentric, positive west", "Centric", "West", 0, NULL },
      { NULL, "Graphic", "West", 1, "Mars planetographic, positive west" },

/* The names that astropy writes (see test_astropy). */
      { "Bodycentric Body-Fixed", "Centric", "East", 0,
        "Mars bodycentric, positive east" },
      { "Planetographic Body-Fixed", "Graphic", "East", 0,
        "Mars planetographic, positive east" },
      { "ocentric", "Centric", "East", 0, "Mars bodycentric, positive east" },

/* The direction has to be a word. Anything but a letter can be next to it. */
      { "positive-west", "Graphic", "West", 0, NULL },
      { "Planetographic (WEST)", "Graphic", "West", 0, NULL },
      { "EAST", "Graphic", "East", 0, NULL },
      { "lon_East2", "Graphic", "East", 0, NULL },
      { "bodycentric/east", "Centric", "East", 0, NULL },
      { "Planetocentric, positive east", "Centric", "East", 0,
        "Mars bodycentric, positive east" },
      { "Western hemisphere", "Graphic", "West", 1,
        "Mars planetographic, positive west" },
      { "Southeast, at least", "Graphic", "West", 1,
        "Mars planetographic, positive west" },
      { "Bodycentric, northwestern", "Centric", "East", 0,
        "Mars bodycentric, positive east" },
      { "From west to east", "Graphic", "West", 1,
        "Mars planetographic, positive west" },
      { "Western, positive east", "Graphic", "East", 0, NULL },
      { "   ", "Graphic", "West", 1, "Mars planetographic, positive west" }
   };
   static const double axis_ratio = 3376.2/3396.19;
   AstBodyFrame *mars;
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 300 ];
   char what[ 200 ];
   double lat;
   double pos[ 2 ];
   int given;
   int graphic;
   int i;
   int west;

   astBegin;
   mars = planet( "Mars", " " );
   for( i = 0; i < (int)( sizeof( names )/sizeof( *names ) ); i++ ) {
      snprintf( what, sizeof( what ), "WCSNAME=%s",
                names[ i ].name ? names[ i ].name : "(none)" );
      snprintf( cards, sizeof( cards ), names[ i ].name ?
                MARS_RADII "WCSNAME = '%s'\n" : MARS_RADII "%s",
                names[ i ].name ? names[ i ].name : "" );
      fs = planet_map( "MA", cards, &fc );
      check_planet( what, fs, "Mars", "MA", names[ i ].lattype,
                    names[ i ].londir );
      if( !fs || !astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ) ) continue;
      check_radii( what, fs, 3396190.0, 3396190.0, 3376200.0 );
      check( what, astTest( fs, "Title" ),
             names[ i ].name && names[ i ].name[ 0 ] != ' ', 0.0 );
      if( astTest( fs, "Title" ) ) {
         check_text( what, astGetC( fs, "Title" ), names[ i ].name );
      }

/* The direction is only set if the name gives it, so that it can follow a later
   change to the type of latitude. */
      given = !names[ i ].written ||
              holds( names[ i ].name, "positive east" ) ||
              holds( names[ i ].name, "Body-Fixed" );
      check( what, astTest( fs, "LonDir" ), given, 0.0 );

/* There is one warning, or none. */
      check( what, warning_count( fc ), names[ i ].warn, 0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), names[ i ].warn, 0.0 );
      check( what, warnings_about( fc, "on Mars" ), names[ i ].warn, 0.0 );
      check( what, warnings_about( fc, "west has been assumed" ),
             names[ i ].warn, 0.0 );
      check( what, card_count( fc, "ASTWARN" ) > 0, names[ i ].warn, 0.0 );

/* The position of a pixel, in the coordinates of the header, and to the east
   with planetocentric latitudes. */
      graphic = !strcmp( names[ i ].lattype, "Graphic" );
      west = !strcmp( names[ i ].londir, "West" );
      pixel_position( fs, 200.5, 90.5, pos );
      check( what, pos[ 0 ], 44.0, 1.0E-9 );
      check( what, pos[ 1 ], 0.0, 1.0E-9 );
      check_convert( what, astGetFrame( fs, AST__CURRENT ), mars, 44.0, 0.0,
                     west ? 316.0 : 44.0, 0.0, 1.0E-12 );
      lat = 30.0;
      if( graphic ) lat = atan( axis_ratio*axis_ratio*tan( 30.0*D2R ) )/D2R;
      check_convert( what, astGetFrame( fs, AST__CURRENT ), mars, 44.0, 30.0,
                     west ? 316.0 : 44.0, lat, 1.0E-12 );

/* Write it. */
      fc = check_written( what, fs, names[ i ].written ? names[ i ].written :
                                    names[ i ].name );
      check_types( what, fc, "", "MA", "-CAR" );
      check( what, card_value( fc, "A_RADIUS" ), 3396190.0, 0.0 );
      check( what, card_value( fc, "B_RADIUS" ), 3396190.0, 0.0 );
      check( what, card_value( fc, "C_RADIUS" ), 3376200.0, 0.0 );
      check( what, card_count( fc, "OBJECT" ), 0, 0.0 );
      check( what, card_count( fc, "RSUN_REF" ), 0, 0.0 );
      check( what, warning_count( fc ), 0, 0.0 );
   }

/* A direction that was assumed can be corrected, through a pointer to the
   Frame. The positions of the pixels do not change. */
   fs = planet_map( "MA", MARS_RADII, &fc );
   if( fs ) {
      AstFrame *f = astGetFrame( fs, AST__CURRENT );
      astSet( f, "LonDir=East" );
      pixel_position( fs, 200.5, 90.5, pos );
      check( "LonDir=East", pos[ 0 ], 44.0, 1.0E-9 );
      check_convert( "LonDir=East", astGetFrame( fs, AST__CURRENT ), mars,
                     44.0, 0.0, 44.0, 0.0, 1.0E-12 );
      check_written( "LonDir=East", fs, "Mars planetographic, positive east" );
   }

/* The conditions are reported by default, and can be turned off. */
   fc = astFitsChan( NULL, NULL, " " );
   check( "Warnings", strstr( astGetC( fc, "Warnings" ), "NoLonDir" ) != NULL,
          1, 0.0 );
   check( "Warnings", strstr( astGetC( fc, "Warnings" ), "BadBody" ) != NULL,
          1, 0.0 );
   check( "AllWarnings",
          strstr( astGetC( fc, "AllWarnings" ), " nolondir " ) != NULL, 1,
          0.0 );
   check( "AllWarnings",
          strstr( astGetC( fc, "AllWarnings" ), " badbody " ) != NULL, 1,
          0.0 );
   for( i = 0; i < 2; i++ ) {
      astSet( fc, i ? "Warnings=NoLonDir BadBody" : "Warnings=BadCel" );
      check_error( "Warnings", 0 );
      astEmptyFits( fc );
      put_cards( fc, map_cards( "MA", "CAR", 40.0, 0.0, 0.2 ) );
      read_back( fc );
      check( "Warnings", card_count( fc, "ASTWARN" ) > 0, i, 0.0 );
   }
   check_error( "names", 0 );
   astEnd;
}

/* The body is given by the code in CTYPE, and by OBJECT for a code that is
   shared by many bodies. */
static void test_planet_bodies( void ) {
   static const struct {
      const char *code;        /* Code in CTYPE */
      const char *cards;       /* Other cards */
      const char *body;
      const char *bodycode;
      const char *londir;
      const char *assumed;     /* The direction in any NoLonDir warning */
      int badbody;             /* Is there a warning about OBJECT? */
      const char *object;      /* The value of OBJECT when written */
   } maps[] = {
      { "ME", "", "Mercury", "ME", "West", "west", 0, NULL },
      { "VE", "", "Venus", "VE", "East", NULL, 0, NULL },
      { "VE", "WCSNAME = 'Planetographic'\n", "Venus", "VE", "East", NULL, 0,
        NULL },
      { "VE", "WCSNAME = 'Planetographic, west'\n", "Venus", "VE", "West",
        NULL, 0, NULL },
      { "EA", "", "Earth", "EA", "East", NULL, 0, NULL },
      { "SE", "", "Moon", "SE", "East", NULL, 0, NULL },
      { "MA", "", "Mars", "MA", "West", "west", 0, NULL },
      { "JU", "", "Jupiter", "JU", "West", "west", 0, NULL },
      { "SA", "", "Saturn", "SA", "West", "west", 0, NULL },
      { "UR", "", "Uranus", "UR", "East", NULL, 0, NULL },
      { "NE", "", "Neptune", "NE", "West", "west", 0, NULL },

/* OBJECT is only used for a code that needs it. */
      { "MA", "OBJECT  = 'Jupiter'\n", "Mars", "MA", "West", "west", 0, NULL },
      { "SE", "OBJECT  = ' '\n", "Moon", "SE", "East", NULL, 0, NULL },
      { "ST", "OBJECT  = 'Io'\n", "Io", "ST", "West", "west", 0, "Io" },
      { "ST", "OBJECT  = '  TITANIA '\n", "Titania", "ST", "East", NULL, 0,
        "Titania" },
      { "ST", "OBJECT  = 'Himalia'\n", "Himalia", "ST", "East", "east", 0,
        "Himalia" },
      { "ST", "OBJECT  = 'Himalia'\nWCSNAME = 'Bodycentric'\n", "Himalia",
        "ST", "East", NULL, 0, "Himalia" },
      { "ST", "", "ST", "ST", "East", "east", 0, NULL },
      { "AS", "OBJECT  = 'Ceres'\n", "Ceres", "AS", "East", NULL, 0, "Ceres" },
      { "AS", "OBJECT  = 433\n", "433", "AS", "East", NULL, 0, "433" },
      { "AS", "", "AS", "AS", "East", NULL, 0, NULL },
      { "AS", "OBJECT  =\n", "AS", "AS", "East", NULL, 0, NULL },
      { "CO", "OBJECT  = '67P/C-G'\n", "67P/C-G", "CO", "East", NULL, 0,
        "67P/C-G" },
      { "CO", "", "CO", "CO", "East", NULL, 0, NULL },
      { "DW", "OBJECT  = 'Pluto'\n", "Pluto", "DW", "East", NULL, 0, "Pluto" },

/* The Moon is a satellite too, but a map of it has a code of its own. */
      { "ST", "OBJECT  = 'moon'\n", "Moon", "SE", "East", NULL, 0, NULL },

/* An OBJECT that says nothing, or that disagrees with the code. */
      { "AS", "OBJECT  = '  '\n", "AS", "AS", "East", NULL, 1, NULL },
      { "ST", "OBJECT  = ''\n", "ST", "ST", "East", "east", 1, NULL },
      { "AS", "OBJECT  = 'Sun'\n", "AS", "AS", "East", NULL, 1, NULL },
      { "ST", "OBJECT  = 'mars'\n", "ST", "ST", "East", "east", 1, NULL },
      { "CO", "OBJECT  = 'Io'\n", "CO", "CO", "East", NULL, 1, NULL }
   };
   static const char *const moon =
      "CTYPE1# = 'STLN-CAR'\nCTYPE2# = 'STLT-CAR'\nCRPIX1# = 180.5\n"
      "CRPIX2# = 90.5\nCRVAL1# = 40.0\nCRVAL2# = 0.0\nCDELT1# = 0.2\n"
      "CDELT2# = 0.2\nWCSNAME#= 'Bodycentric'\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char all[ 1100 ];
   char cards[ 1000 ];
   char text[ 50 ];
   char what[ 200 ];
   const char *lattype;
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( maps )/sizeof( *maps ) ); i++ ) {
      snprintf( what, sizeof( what ), "%sLN, %s", maps[ i ].code,
                maps[ i ].cards );
      fs = planet_map( maps[ i ].code, maps[ i ].cards, &fc );
      lattype = strstr( maps[ i ].cards, "centric" ) ? "Centric" : "Graphic";
      check_planet( what, fs, maps[ i ].body, maps[ i ].bodycode, lattype,
                    maps[ i ].londir );
      if( !fs ) continue;
      check( what, warnings_about( fc, NO_DIRECTION ), maps[ i ].assumed != NULL,
             0.0 );
      check( what, warnings_about( fc, "OBJECT" ), maps[ i ].badbody, 0.0 );
      check( what, warning_count( fc ),
             maps[ i ].badbody + ( maps[ i ].assumed != NULL ), 0.0 );
      if( maps[ i ].assumed ) {
         snprintf( text, sizeof( text ), "%s has been assumed",
                   maps[ i ].assumed );
         check( what, warnings_about( fc, text ), 1, 0.0 );
      }

/* OBJECT is not specific to these coordinates, so it is not removed. */
      check( what, card_count( fc, "OBJECT" ),
             strstr( maps[ i ].cards, "OBJECT" ) != NULL, 0.0 );

/* Write it, on its own and into the same header. */
      fc = write_header( what, fs );
      snprintf( text, sizeof( text ), "%s", maps[ i ].bodycode );
      check_types( what, fc, "", text, "-CAR" );
      check_keyword( what, fc, "OBJECT", maps[ i ].object );
      back = read_back( fc );
      check_maps( what, back, fs, TRIPTOL );
      check( what, warning_count( fc ), 0, 0.0 );

      fs = planet_map( maps[ i ].code, maps[ i ].cards, &fc );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_maps( what, read_back( fc ), fs, TRIPTOL );
   }

/* The value of OBJECT may only be needed by a later description. It applies to
   all of them, so there is one warning. */
   cards[ 0 ] = '\0';
   add_version( cards, sizeof( cards ), moon, 'A' );
   add_version( cards, sizeof( cards ), moon, 'B' );
   snprintf( all, sizeof( all ), "WCSNAME = 'Bodycentric'\nOBJECT  = ' '\n%s",
             cards );
   fs = planet_map( "MA", all, &fc );
   check( "OBJECT", fs ? astGetI( fs, "Nframe" ) : 0, 4, 0.0 );
   check( "OBJECT", warnings_about( fc, "OBJECT" ), 1, 0.0 );
   check( "OBJECT", warning_count( fc ), 1, 0.0 );

/* A code is always in upper case, like the rest of CTYPE. */
   fs = planet_map( "ma", "", &fc );
   check( "maLN", fs && astIsASkyFrame( astGetFrame( fs, AST__CURRENT ) ), 1,
          0.0 );
   if( fs ) check_text( "maLN", astGetC( astGetFrame( fs, AST__CURRENT ),
                                         "Class" ), "SkyFrame" );
   check_error( "bodies", 0 );
   astEnd;
}

/* The radii of the body. */
static void test_planet_radii( void ) {
   static const struct {
      const char *cards;
      double a;
      double b;
      double c;
      int nwarn;               /* The number of warnings about a radius */
   } maps[] = {
      { "", 3396190.0, 3396190.0, 3376200.0, 0 },
      { "A_RADIUS= 3.0E6\nB_RADIUS= 2.9E6\nC_RADIUS= 2.8E6\n",
        3.0E6, 2.9E6, 2.8E6, 0 },
      { "A_RADIUS= 3396.19\nB_RADIUS= 3396.19\nC_RADIUS= 3376.2\n",
        3396.19, 3396.19, 3376.2, 0 },
      { "A_RADIUS= '3.0E6'\nB_RADIUS= 3000000\nC_RADIUS= 2800000\n",
        3.0E6, 3.0E6, 2.8E6, 0 },

/* A card with no value is the same as no card. */
      { "A_RADIUS=\nB_RADIUS=\nC_RADIUS=\n",
        3396190.0, 3396190.0, 3376200.0, 0 },

/* Values that cannot be used. The usual radii of the body are used if either
   the equatorial or the polar one is not known. */
      { "A_RADIUS= 3.0E6\nB_RADIUS=\nC_RADIUS= 2.8E6\n",
        3.0E6, 3.0E6, 2.8E6, 1 },
      { "A_RADIUS= 3.0E6\nC_RADIUS= 2.8E6\n", 3.0E6, 3.0E6, 2.8E6, 1 },
      { "A_RADIUS= 3.0E6\nB_RADIUS= 0.0\nC_RADIUS= 2.8E6\n",
        3.0E6, 3.0E6, 2.8E6, 2 },
      { "A_RADIUS= 3.0E6\nB_RADIUS= 3.0E6\n",
        3396190.0, 3396190.0, 3376200.0, 1 },
      { "A_RADIUS= 3.0E6\n", 3396190.0, 3396190.0, 3376200.0, 1 },
      { "A_RADIUS= -3.0E6\nB_RADIUS= 3.0E6\nC_RADIUS= 2.8E6\n",
        3396190.0, 3396190.0, 3376200.0, 2 },
      { "A_RADIUS= 'unknown'\nB_RADIUS= 'unknown'\nC_RADIUS= 'unknown'\n",
        3396190.0, 3396190.0, 3376200.0, 3 },
      { "A_RADIUS= 3.0E6\nB_RADIUS= 3.0E6\nC_RADIUS= 1.0E200\n",
        3396190.0, 3396190.0, 3376200.0, 2 },
      { "A_RADIUS= 0.0\nB_RADIUS= 0.0\nC_RADIUS= 0.0\n",
        3396190.0, 3396190.0, 3376200.0, 3 }
   };
   static const char *const names[ 3 ] = { "A_RADIUS", "B_RADIUS", "C_RADIUS" };
   static const char *const others[] = { "CR", "HG", "HP", "XX" };
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 300 ];
   char what[ 200 ];
   int i;
   int j;

   astBegin;
   for( i = 0; i < (int)( sizeof( maps )/sizeof( *maps ) ); i++ ) {
      snprintf( what, sizeof( what ), "MALN, %s", maps[ i ].cards );
      snprintf( cards, sizeof( cards ), "%sWCSNAME = 'Graphic, east'\n",
                maps[ i ].cards );
      fs = planet_map( "MA", cards, &fc );
      check_planet( what, fs, "Mars", "MA", "Graphic", "East" );
      check_radii( what, fs, maps[ i ].a, maps[ i ].b, maps[ i ].c );
      check( what, warnings_about( fc, "_RADIUS" ), maps[ i ].nwarn, 0.0 );
      check( what, warning_count( fc ), maps[ i ].nwarn, 0.0 );
      for( j = 0; j < 3; j++ ) {
         check( what, card_count( fc, names[ j ] ), 0, 0.0 );
      }
      if( !fs ) continue;
      check_written( what, fs, "Graphic, east" );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_maps( what, read_back( fc ), fs, TRIPTOL );
   }

/* There may be no usual values. */
   fs = planet_map( "AS", "A_RADIUS= 4.8E5\nOBJECT  = 'Ceres'\n", &fc );
   check_radii( "Ceres", fs, AST__BAD, AST__BAD, AST__BAD );
   check( "Ceres", warning_count( fc ), 1, 0.0 );
   fc = check_written( "Ceres", fs, "Ceres planetographic, positive east" );
   for( j = 0; j < 3; j++ ) check( "Ceres", card_count( fc, names[ j ] ), 0, 0.0 );
   fs = planet_map( "AS", "A_RADIUS= 4.87E5\nB_RADIUS= 4.86E5\n"
                          "C_RADIUS= 4.46E5\nOBJECT  = 'Ceres'\n", &fc );
   check_radii( "Ceres", fs, 4.87E5, 4.86E5, 4.46E5 );
   check_written( "Ceres", fs, "Ceres planetographic, positive east" );

/* They are written only if all of them are known. */
   if( fs ) {
      astClear( fs, "RadiusC" );
      fc = write_header( "RadiusC", fs );
      for( j = 0; j < 3; j++ ) {
         check( "RadiusC", card_count( fc, names[ j ] ), 0, 0.0 );
      }
      check( "RadiusC", read_back( fc ) != NULL, 1, 0.0 );
   }

/* The keywords mean nothing in any other header. */
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 2; j++ ) {
         snprintf( what, sizeof( what ), "%sLN", others[ i ] );
         fs = read_header( map_cards( others[ i ], "CAR", 40.0, 0.0, 0.2 ),
                           j ? "A_RADIUS= 'big'\nB_RADIUS=\nC_RADIUS= -1.0\n"
                               "OBJECT  = ' '\n" : MARS_RADII, &fc );
         check( what, fs != NULL, 1, 0.0 );
         check( what, warnings_about( fc, "RADIUS" ), 0, 0.0 );
         check( what, warnings_about( fc, "OBJECT" ), 0, 0.0 );
         check( what, card_count( fc, "A_RADIUS" ), 1, 0.0 );
         check( what, card_count( fc, "B_RADIUS" ), 1, 0.0 );
         check( what, card_count( fc, "C_RADIUS" ), 1, 0.0 );
         if( i < 2 ) check_radii( what, fs, 6.957E8, 6.957E8, 6.957E8 );
         check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
         check( what, card_count( fc, "A_RADIUS" ), 1, 0.0 );
         check( what, card_count( fc, "C_RADIUS" ), 1, 0.0 );
      }

/* That is so even if there are warnings about every value that is not of the
   expected type. */
      fc = astFitsChan( NULL, NULL, "Warnings=BadVal" );
      put_cards( fc, map_cards( others[ i ], "CAR", 40.0, 0.0, 0.2 ) );
      put_cards( fc, "A_RADIUS= 'big'\nB_RADIUS= 'big'\nC_RADIUS= 'big'\n" );
      astClear( fc, "Card" );
      check( what, astRead( fc ) != NULL, 1, 0.0 );
      check( what, astWarnings( fc ) == NULL, 1, 0.0 );
   }
   check_error( "radii", 0 );
   astEnd;
}

/* The date, and the keywords that describe an observation of the Sun. */
static void test_planet_observer( void ) {
   static const char *const sun_cards =
      "DSUN_OBS= 1.0E3\nHGLN_OBS= 'N/A'\nHGLT_OBS= 95.0\nCRLN_OBS= 1.0\n"
      "RSUN_REF= 1.0\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   int i;

   astBegin;
   for( i = 0; i < 2; i++ ) {
      fs = planet_map( "MA", i ? DATE_CARD "WCSNAME = 'Graphic, west'\n" :
                                 "EQUINOX = 1950.0\nRADESYS = 'FK4'\n"
                                 "WCSNAME = 'Graphic, west'\n", &fc );
      check( "date", fs && astTest( fs, "Epoch" ), i, 0.0 );
      check( "date", warning_count( fc ), 0, 0.0 );
      if( !fs ) continue;
      if( i ) check( "date", astGetD( fs, "Epoch" ),
                     astGetD( astBodyFrame( EPOCH ), "Epoch" ), 1.0E-10 );
      fc = check_written( "date", fs, "Graphic, west" );
      check( "date", card_count( fc, "MJD-OBS" ), i, 0.0 );
   }

/* These keywords are ignored, and are left as they are. */
   fs = planet_map( "MA", sun_cards, &fc );
   check( "observer", fs != NULL, 1, 0.0 );
   check( "observer", warnings_about( fc, "_OBS" ), 0, 0.0 );
   check( "observer", warnings_about( fc, "RSUN" ), 0, 0.0 );
   if( fs ) {
      check_vector( "observer", fs, NULL, 0.0 );
      check( "observer", astTest( fs, "SunRadius" ), 0, 0.0 );
      astSet( fs, CRAFT ",SunRadius=6.96E8" );
      check( "observer", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( "observer", card_value( fc, "DSUN_OBS" ), 1.0E3, 0.0 );
      check_text( "observer", card_text( fc, "HGLN_OBS" ), "N/A" );
      check( "observer", card_value( fc, "HGLT_OBS" ), 95.0, 0.0 );
      check( "observer", card_value( fc, "RSUN_REF" ), 1.0, 0.0 );
      fc = write_header( "observer", fs );
      check( "observer", card_count( fc, "HGLN_OBS" ), 0, 0.0 );
      check( "observer", card_count( fc, "RSUN_REF" ), 0, 0.0 );
      back = read_back( fc );
      check_maps( "observer", back, fs, TRIPTOL );
   }
   check_error( "observer", 0 );
   astEnd;
}

/* The position of the pixel (210.5,70.5) in maps with 0.2 degree pixels that
   have the longitude 40 degrees at the reference pixel (180.5,90.5), from
   WCSLIB. The latitude there is 0 for the first four and 30 degrees for the
   others. The first pixel axis is longitude in the first two positions, and
   latitude in the others. The image is rotated in the second and the last. */
static const struct {
   const char *proj;
   double pos[ 4 ][ 2 ];
} planet_projections[] = {
   { "CAR",
     { { 46.0000000000, -4.0000000000 }, { 47.2000000000, 0.4000000000 },
       { 36.0000000000, 6.0000000000 }, { 40.4000000000, 7.2000000000 } } },
   { "MER",
     { { 46.0000000000, -3.9967547010 }, { 47.2000000000, 0.3999967508 },
       { 36.0000000000, 5.9890637420 }, { 40.4000000000, 7.1811248283 } } },
   { "SFL",
     { { 46.0146513885, -4.0000000000 }, { 47.2001754632, 0.4000000000 },
       { 35.9779668817, 6.0000000000 }, { 40.4031791883, 7.2000000000 } } },
   { "PCO",
     { { 46.0145446176, -3.9781519324 }, { 47.2001736340, 0.3968664177 },
       { 35.9780388440, 5.9853605528 }, { 40.4031790838, 7.1998236152 } } },
   { "SIN",
     { { 46.6806261561, 25.8211994360 }, { 48.3549437908, 30.1370557311 },
       { 35.0543336686, 35.9241782823 }, { 40.5023058310, 37.2182018793 } } },
   { "ZEA",
     { { 46.6678136139, 25.8298331937 }, { 48.3382880172, 30.1373090906 },
       { 35.0648857134, 35.9125799285 }, { 40.5012147120, 37.2038215407 } } },
   { "ARC",
     { { 46.6635728858, 25.8326902921 }, { 48.3327757629, 30.1373924770 },
       { 35.0683772359, 35.9087412449 }, { 40.5008536972, 37.1990623591 } } },
   { "STG",
     { { 46.6551260018, 25.8383804189 }, { 48.3217969576, 30.1375578720 },
       { 35.0753303049, 35.9010954234 }, { 40.5001347985, 37.1895834761 } } },
   { "TAN",
     { { 46.6300185945, 25.8552875627 }, { 48.2891697183, 30.1380440050 },
       { 35.0959856433, 35.8783710606 }, { 40.4979994259, 37.1614139246 } } },
   { "AZP",
     { { 46.6932243532, 25.8759656629 }, { 48.3289083417, 30.1314008094 },
       { 35.1054971248, 35.7833358857 }, { 40.4962417181, 37.0385009172 } } },
   { "COD",
     { { 46.7520698478, 25.8240769191 }, { 48.4613607038, 30.1354070103 },
       { 35.0079616943, 35.9133005913 }, { 40.5060983107, 37.1991211681 } } },
   { "COE",
     { { 46.7546525511, 25.8843662113 }, { 48.4609820580, 30.1360190926 },
       { 35.0114068502, 35.8323741478 }, { 40.5056697957, 37.1051019337 } } },
   { "COO",
     { { 46.7492898980, 25.7621278095 }, { 48.4615135000, 30.1347306317 },
       { 35.0046214468, 35.9934606348 }, { 40.5065170626, 37.2915448640 } } }
};

/* The values of PV2_1 and PV2_2. */
static void projection_values( const char *proj, double pv[ 2 ] ) {
   pv[ 0 ] = AST__BAD;
   if( !strcmp( proj, "AZP" ) ) {
      pv[ 0 ] = 2.0;
      pv[ 1 ] = 10.0;
   } else if( !strncmp( proj, "CO", 2 ) ) {
      pv[ 0 ] = 30.0;
      pv[ 1 ] = 10.0;
   }
}

/* Every projection that is used for maps of the planets. */
static void test_planet_projections( void ) {
   static const char *const names[ 2 ] = {
      "Mars bodycentric, positive east", "Mars planetographic, positive west"
   };
   static const int axis_swap[ 2 ] = { 2, 1 };
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 1000 ];
   char want[ 20 ];
   char what[ 100 ];
   const char *proj;
   double pos[ 2 ];
   double pv[ 2 ];
   int i;
   int j;
   int k;
   int nc;
   int rotated;
   int swapped;

   astBegin;
   for( i = 0; i < (int)( sizeof( planet_projections )/
                          sizeof( *planet_projections ) ); i++ ) {
      proj = planet_projections[ i ].proj;
      projection_values( proj, pv );
      for( j = 0; j < 8; j++ ) {
         rotated = j%2;
         swapped = ( j/2 )%2;
         k = j/4;
         snprintf( what, sizeof( what ), "MALN-%s %d", proj, j );
         nc = snprintf( cards, sizeof( cards ),
                   "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
                   "CTYPE%d  = 'MALN-%s'\nCTYPE%d  = 'MALT-%s'\n"
                   "CRPIX1  = 180.5\nCRPIX2  = 90.5\nCRVAL%d  = 40.0\n"
                   "CRVAL%d  = %d\nCDELT1  = 0.2\nCDELT2  = 0.2\n%s"
                   "WCSNAME = '%s'\n", 1 + swapped, proj, 2 - swapped, proj,
                   1 + swapped, 2 - swapped, i < 4 ? 0 : 30, rotated ?
                   "PC1_1   = 0.8\nPC1_2   = -0.6\nPC2_1   = 0.6\n"
                   "PC2_2   = 0.8\n" : "", names[ k ] );
         if( pv[ 0 ] != AST__BAD ) {
            snprintf( cards + nc, sizeof( cards ) - nc,
                      "PV%d_1   = %g\nPV%d_2   = %g\n", 2 - swapped, pv[ 0 ],
                      2 - swapped, pv[ 1 ] );
         }
         fs = read_header( cards, MARS_RADII, &fc );
         check_planet( what, fs, "Mars", "MA", k ? "Graphic" : "Centric",
                       k ? "West" : "East" );
         check( what, warning_count( fc ), 0, 0.0 );
         if( !fs ) continue;
         check( what, astGetI( fs, "LonAxis" ), 1 + swapped, 0.0 );
         if( swapped ) astPermAxes( fs, axis_swap );
         pixel_position( fs, 210.5, 70.5, pos );
         check( what, pos[ 0 ], planet_projections[ i ].pos[ j%4 ][ 0 ],
                1.0E-9 );
         check( what, pos[ 1 ], planet_projections[ i ].pos[ j%4 ][ 1 ],
                1.0E-9 );
         if( swapped ) astPermAxes( fs, axis_swap );
         fc = check_written( what, fs, names[ k ] );
         snprintf( want, sizeof( want ), "MALN-%s", proj );
         check_text( what, card_text( fc, swapped ? "CTYPE2" : "CTYPE1" ),
                     want );
      }
   }
   check_error( "projections", 0 );
   astEnd;
}

/* Images whose pixels are not related to the positions by a projection
   alone, and images with other axes. */
static void test_planet_forms( void ) {
   static const char *bend_fwd = "u = x + 50*x*x";
   static const char *bend_inv = "x = 0.01*(sqrt(1 + 200*u) - 1)";
   static const char *const sip =
      "CTYPE1  = 'MALN-TAN-SIP'\nCTYPE2  = 'MALT-TAN-SIP'\n"
      "CRPIX1  = 180.5\nCRPIX2  = 90.5\nCRVAL1  = 139.0\nCRVAL2  = -23.0\n"
      "CD1_1   = 0.03\nCD1_2   = 0.0\nCD2_1   = 0.0\nCD2_2   = 0.03\n"
      "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
      "A_ORDER = 2\nA_0_2   = 2.0E-4\nA_1_1   = 1.0E-4\nB_ORDER = 2\n"
      "B_1_1   = 1.0E-4\n";
   static const char *const cubes[ 2 ] = {
      "NAXIS   = 3\nCTYPE1  = 'JULT-CAR'\nCTYPE2  = 'AWAV'\n"
      "CTYPE3  = 'JULN-CAR'\nCUNIT2  = 'nm'\nCRPIX1  = 10.0\n"
      "CRPIX2  = 20.0\nCRPIX3  = 30.0\nCRVAL1  = 0.0\nCRVAL2  = 630.0\n"
      "CRVAL3  = 139.0\nCDELT1  = 0.5\nCDELT2  = 0.01\nCDELT3  = 0.5\n",
      "NAXIS   = 3\nCTYPE1  = 'JULT-CAR'\nCTYPE2  = 'LAYER'\n"
      "CTYPE3  = 'JULN-CAR'\nCRPIX1  = 10.0\nCRPIX2  = 20.0\n"
      "CRPIX3  = 30.0\nCRVAL1  = 0.0\nCRVAL2  = 630.0\n"
      "CRVAL3  = 139.0\nCDELT1  = 0.5\nCDELT2  = 0.01\nCDELT3  = 0.5\n"
   };
   static const char *const cube_names[] = {
      "", "WCSNAME = 'Planetographic, positive west'\n",
      "WCSNAME = 'Bodycentric, positive west'\n"
   };
   static const double cube_pixel[ 3 ] = { 12.0, 21.0, 34.0 };
   static const int whole[ 2 ] = { 360, 180 };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *map;
   char what[ 200 ];
   double out[ 3 ];
   double pos[ 2 ];
   int i;
   int j;
   int k;

   astBegin;
   bf = planet( "Mars", "LatType=Graphic," EPOCH );
   fc = check_written( "image", image( bf, 1 ),
                       "Mars planetographic, positive west" );
   check_types( "image", fc, "", "MA", "-TAN" );

/* The whole of the body, in a linear map with longitude to the west. */
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, "NAXIS1  = 360\nNAXIS2  = 180\n" );
   fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
   astAddFrame( fs, AST__BASE, flat_map( whole, 180.0, -1, 0.0, 0 ), bf );
   check( "whole", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   back = read_back( fc );
   check_planet( "whole", back, "Mars", "MA", "Graphic", "West" );
   check_image( "whole", back, fs, whole );

/* The "-TAB" algorithm. */
   map = (AstMapping *) astCmpMap( astMathMap( 1, 1, 1, &bend_fwd, 1,
                                               &bend_inv,
                                               "SimpFI=1,SimpIF=1" ),
                                   astUnitMap( 1, " " ), 0, " " );
   map = (AstMapping *) astCmpMap( astZoomMap( 2, 1.0E-4, " " ), map, 1, " " );
   fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
   astAddFrame( fs, AST__BASE, map, bf );
   fc = astFitsChan( NULL, NULL, "TabOK=1" );
   put_cards( fc, "NAXIS1  = 360\nNAXIS2  = 180\n" );
   check( "-TAB", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check_types( "-TAB", fc, "", "MA", "-TAB" );
   check_text( "-TAB", card_text( fc, "WCSNAME" ),
               "Mars planetographic, positive west" );
   check_maps( "-TAB", read_back( fc ), fs, 1.0E-5 );

/* SIP distortion. The position of the pixel is from WCSLIB. */
   fs = read_header( sip, MARS_RADII, &fc );
   check_planet( "-SIP", fs, "Mars", "MA", "Graphic", "West" );
   pixel_position( fs, 210.5, 70.5, pos );
   check( "-SIP", pos[ 0 ], 139.9826613477, 1.0E-9 );
   check( "-SIP", pos[ 1 ], -23.5986862527, 1.0E-9 );

/* A cube. The Frame that describes all the axes does not take its Domain from
   WCSNAME, and any Domain that it has does not replace WCSNAME. */
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 3; j++ ) {
         snprintf( what, sizeof( what ), "cube %d, %s", i, cube_names[ j ] );
         fs = read_header( cubes[ i ], cube_names[ j ], &fc );
         check( what, fs && astGetI( fs, "Naxes" ) == 3, 1, 0.0 );
         check( what, warnings_about( fc, NO_DIRECTION ), j == 0, 0.0 );
         if( !fs ) continue;
         for( k = 0; k < 3; k++ ) {
            if( k == 1 ) astClear( fs, "Title(1)" );
            if( k == 2 ) astSet( fs, "Domain=A west domain" );
            frm = astGetFrame( fs, AST__CURRENT );
            check( what, k == 2 || !astTest( frm, "Domain" ), 1, 0.0 );
            check_text( what, astGetC( frm, "Body(1)" ), "Jupiter" );
            check_text( what, astGetC( frm, "LatType(1)" ),
                        j == 2 ? "Centric" : "Graphic" );
            check_text( what, astGetC( frm, "LonDir(3)" ), "West" );
            astTranN( fs, 1, 3, 1, cube_pixel, 1, 3, 1, out );
            check( what, out[ 0 ]/D2R, 1.0, 1.0E-9 );
            check( what, out[ 2 ]/D2R, 141.0, 1.0E-9 );
            fc = write_header( what, fs );
            check_text( what, card_text( fc, "CTYPE1" ), "JULT-CAR" );
            check_text( what, card_text( fc, "CTYPE3" ), "JULN-CAR" );
            check( what, strstr( card_text( fc, "WCSNAME" ), "west" ) &&
                         !strstr( card_text( fc, "WCSNAME" ), "domain" ), 1,
                   0.0 );
            check( what, card_value( fc, "C_RADIUS" ), 66854000.0, 0.0 );
            back = read_back( fc );
            check( what, back != NULL, 1, 0.0 );
            check( what, warning_count( fc ), 0, 0.0 );
            if( back ) fs = back;
         }
      }
   }
   check_error( "forms", 0 );
   astEnd;
}

/* The largest difference between the positions that two maps give to pixels
   along lines of longitude, in radians. The pixels are those of "want" at each
   latitude, for longitudes on either side of the one given. All are in
   degrees. */
static double map_error( AstFrameSet *got, AstFrameSet *want, double lon ) {
   AstFrame *frm = astGetFrame( want, AST__CURRENT );
   double a[ 3 ];
   double b[ 3 ];
   double d;
   double pix[ 3 ];
   double pos[ 3 ];
   double result = 0.0;
   int i;
   int ilat = astGetI( want, "LatAxis" ) - 1;
   int j;
   int nax = astGetI( want, "Naxes" );
   int ngood = 0;

   for( i = -8; i <= 8; i++ ) {
      for( j = -1; j <= 1; j++ ) {
         pos[ ilat ] = 10.0*i*D2R;
         pos[ 1 - ilat ] = ( lon + 20.0*j )*D2R;
         astTranN( want, 1, 2, 1, pos, 0, nax, 1, pix );
         if( pix[ 0 ] == AST__BAD ) continue;
         astTranN( want, 1, nax, 1, pix, 1, 2, 1, a );
         astTranN( got, 1, nax, 1, pix, 1, 2, 1, b );
         d = astDistance( frm, a, b );
         if( d == AST__BAD ) continue;
         if( d > result ) result = d;
         ngood++;
      }
   }
   check( "map_error", ngood > 20, 1, 0.0 );
   return result;
}

/* Maps that are written after their coordinates have been changed. If the type
   of latitude has changed on a body that is not a sphere, the pixels are only
   linear in the new latitudes in a few maps, such as a gnomonic map centred on
   a pole. Such a map can be described if the header gives its size. Otherwise
   no map is written with another type of latitude. */
static void test_planet_changed( void ) {
   static const char *const names[ 2 ] = {
      "Mars planetographic, positive west", "Mars bodycentric, positive east"
   };
   static const char *const forms[] = {
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\nCRVAL1  = 180.0\nCRVAL2  = 0.0\n"
      "CDELT1  = -0.25\nCDELT2  = 0.25\n",
      "CTYPE1  = 'MALT-CAR'\nCTYPE2  = 'MALN-CAR'\n"
      "CRPIX1  = 360.5\nCRPIX2  = 720.5\nCRVAL1  = 0.0\nCRVAL2  = 180.0\n"
      "CDELT1  = 0.25\nCDELT2  = 0.25\n",
      "CTYPE1  = 'MALN-SIN'\nCTYPE2  = 'MALT-SIN'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\nCRVAL1  = 180.0\nCRVAL2  = 35.0\n"
      "CDELT1  = -0.1\nCDELT2  = 0.1\nPC1_1   = 0.8\nPC1_2   = -0.6\n"
      "PC2_1   = 0.6\nPC2_2   = 0.8\n",
      "CTYPE1  = 'MALN-STG'\nCTYPE2  = 'MALT-STG'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\nCRVAL1  = 180.0\nCRVAL2  = -90.0\n"
      "CDELT1  = -0.1\nCDELT2  = 0.1\n",
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\n"
      "CRPIX1  = 1.0E7\nCRPIX2  = -5.0E6\nCRVAL1  = 180.0\nCRVAL2  = 0.0\n"
      "CDELT1  = -4.2E-6\nCDELT2  = 4.2E-6\n",
   };
   static const char *const sphere =
      "A_RADIUS= 3396190.0\nB_RADIUS= 3396190.0\nC_RADIUS= 3396190.0\n";
   static const char *const size =
      "NAXIS   = 2\nNAXIS1  = 1440\nNAXIS2  = 720\n";
   static const char *const faces =
      "CTYPE1  = 'MALN-TSC'\nCTYPE2  = 'MALT-TSC'\n"
      "CRPIX1  = 360.5\nCRPIX2  = 449.48080323449653\n"
      "CRVAL1  = -150.2833544789184\nCRVAL2  = 57.65911039154568\n"
      "CD1_1   = 0.3533783815354345\nCD1_2   = 0.3537283130644151\n"
      "CD2_1   = -0.3537283130644151\nCD2_2   = 0.3533783815354345\n"
      "WCSNAME = 'Mars planetographic, positive west'\n";
   static const char *const linear[ 2 ] = {
      "CTYPE1  = 'MALN-TAN'\nCTYPE2  = 'MALT-TAN'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\nCRVAL1  = 180.0\nCRVAL2  = 90.0\n"
      "CDELT1  = -0.1\nCDELT2  = 0.1\n"
      "WCSNAME = 'Mars planetographic, positive west'\n",
      "CTYPE1  = 'MALN-SIN'\nCTYPE2  = 'MALT-SIN'\n"
      "CRPIX1  = 1.0\nCRPIX2  = 1.0\nCRVAL1  = 180.0\nCRVAL2  = 0.0\n"
      "CDELT1  = -3.0\nCDELT2  = 3.0\n"
      "WCSNAME = 'Mars planetographic, positive west'\n"
   };
   static const char *const cube =
      "CTYPE1  = 'MALT-CAR'\nCTYPE2  = 'AWAV'\nCTYPE3  = 'MALN-CAR'\n"
      "CUNIT2  = 'nm'\nCRPIX1  = 360.5\nCRPIX2  = 20.0\nCRPIX3  = 720.5\n"
      "CRVAL1  = 0.0\nCRVAL2  = 630.0\nCRVAL3  = 180.0\n"
      "CDELT1  = 0.25\nCDELT2  = 0.01\nCDELT3  = -0.25\n"
      "WCSNAME = 'Mars planetographic, positive west'\n";
   static const struct {
      const char *settings;
      const char *lattype;     /* The final type, or NULL if not changed */
   } changes[] = {
      { " ", NULL }, { "LonDir=East", NULL }, { "LonDir=West", NULL },
      { "LatType=Centric", "Centric" }, { "LatType=Graphic", "Graphic" },
      { "LonDir=East,LatType=Centric", "Centric" },
      { "LatType=Graphic,LonDir=West", "Graphic" },
      { "LatType=Centric,LatType=Graphic", "Graphic" },
      { "LatType=Centric,LonDir=East,LatType=Graphic,LonDir=West", "Graphic" }
   };
   static const double cube_pixel[ 3 ] = { 160.5, 21.0, 300.5 };
   static const int swap[ 2 ] = { 2, 1 };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char cards[ 1000 ];
   char what[ 400 ];
   const char *first;
   const char *last;
   double got[ 3 ];
   double want[ 3 ];
   int i;
   int j;
   int k;
   int written;

   astBegin;
   for( i = 0; i < (int)( sizeof( forms )/sizeof( *forms ) ); i++ ) {
      for( j = 0; j < (int)( sizeof( changes )/sizeof( *changes ) ); j++ ) {

/* The bits of "k" give the type of coordinates in the header, whether the
   body is a sphere, and whether the size of the map is known. If it is, the
   last form is too small for the change of latitude to matter. */
         for( k = 0; k < ( i < 4 ? 8 : 4 ); k++ ) {
            first = ( k & 1 ) ? "Centric" : "Graphic";
            last = changes[ j ].lattype ? changes[ j ].lattype : first;
            written = ( k & 2 ) || !strcmp( first, last );
            snprintf( what, sizeof( what ), "form %d, %s, %s, %d", i,
                      names[ k & 1 ], changes[ j ].settings, k );
            snprintf( cards, sizeof( cards ), "%sWCSNAME = '%s'\n", forms[ i ],
                      names[ k & 1 ] );
            fs = read_header( cards, ( k & 2 ) ? sphere : MARS_RADII, &fc );
            set_all( (AstObject *) fs, changes[ j ].settings );
            fc = astFitsChan( NULL, NULL, " " );
            if( k & 4 ) put_cards( fc, size );
            check( what, write_to( fc, fs, "FITS-WCS" ), written, 0.0 );
            check( what, card_count( fc, "CTYPE1" ), written, 0.0 );
            if( !written ) continue;
            back = read_back( fc );
            check( what, back != NULL, 1, 0.0 );
            if( !back ) continue;
            check_text( what, astGetC( back, "LatType" ), last );
            check( what, map_error( back, fs, 180.0 ), 0.0, 1.0E-9 );
         }
      }
   }

/* A map on the six faces of a cube, with pixel (1,1) on another face than the
   reference point. The latitude is on the first axis of the header that is
   written, and CRPIX is rounded to 1.0E-6 of a pixel. */
   for( i = 0; i < 4; i++ ) {
      snprintf( what, sizeof( what ), "faces %d", i );
      fs = read_header( faces, MARS_RADII, &fc );
      if( i & 1 ) astSet( fs, "LatType=Centric" );
      fc = astFitsChan( NULL, NULL, " " );
      if( i & 2 ) put_cards( fc, size );
      check( what, write_to( fc, fs, "FITS-WCS" ), !( i & 1 ), 0.0 );
      check( what, card_count( fc, "CTYPE1" ), !( i & 1 ), 0.0 );
      if( i & 1 ) continue;
      back = read_back( fc );
      astPermAxes( back, swap );
      check( what, map_error( back, fs, 180.0 ), 0.0, 1.0E-8 );
   }

/* A gnomonic map centred on a pole is linear in both types of latitude. The
   other map has such large pixels that a header would be right to a tenth of
   a pixel. Neither is written unless the sizes of both pixel axes are known.
   The first one is then right. */
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < ( i ? 2 : 3 ); j++ ) {
         snprintf( what, sizeof( what ), "linear %d, %d sizes", i, j );
         fs = read_header( linear[ i ], MARS_RADII, &fc );
         astSet( fs, "LatType=Centric" );
         fc = astFitsChan( NULL, NULL, " " );
         if( j == 1 ) put_cards( fc, "NAXIS   = 2\nNAXIS1  = 1440\n" );
         if( j == 2 ) put_cards( fc, size );
         check( what, write_to( fc, fs, "FITS-WCS" ), j == 2, 0.0 );
         check( what, card_count( fc, "CTYPE1" ), j == 2, 0.0 );
         if( j < 2 ) continue;
         back = read_back( fc );
         check_text( what, astGetC( back, "LatType" ), "Centric" );
         check( what, map_error( back, fs, 180.0 ), 0.0, 1.0E-9 );
      }
   }

/* A cube with a wavelength axis between the two axes on the body. */
   for( i = 0; i < 3; i++ ) {
      snprintf( what, sizeof( what ), "cube %d", i );
      fs = read_header( cube, MARS_RADII, &fc );
      if( i == 1 ) astSet( fs, "LonDir(1)=East" );
      if( i == 2 ) astSet( fs, "LatType(1)=Centric" );
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, fs, "FITS-WCS" ), i < 2, 0.0 );
      if( i == 2 ) continue;
      transform( (AstMapping *) fs, 3, cube_pixel, 3, want );
      transform( (AstMapping *) read_back( fc ), 3, cube_pixel, 3, got );
      for( j = 0; j < 3; j++ ) {
         check( what, remainder( got[ j ] - want[ j ], 2.0*AST__DPI ), 0.0,
                1.0E-9 );
      }
   }

/* A second description, with another type of latitude, is left out. */
   for( i = 0; i < 2; i++ ) {
      snprintf( cards, sizeof( cards ), "%sWCSNAME = '%s'\n", forms[ 0 ],
                names[ 0 ] );
      fs = read_header( cards, MARS_RADII, &fc );
      bf = astCopy( astGetFrame( fs, AST__CURRENT ) );
      astSet( bf, i ? "LatType=Centric" : "LonDir=East" );
      astAddFrame( fs, AST__CURRENT,
                   astConvert( astGetFrame( fs, AST__CURRENT ), bf, " " ), bf );
      astSetI( fs, "Current", 2 );
      fc = astFitsChan( NULL, NULL, " " );
      check( "second", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( "second", card_count( fc, "CTYPE1" ), 1, 0.0 );
      check( "second", card_count( fc, "CTYPE1A" ), i == 0, 0.0 );
      check( "second", card_count( fc, "CDELT1A" ), i == 0, 0.0 );
   }
   check_error( "changed", 0 );
   astEnd;
}

/* The name that is written always gives the type of latitude and the direction
   of longitude. */
static void test_planet_titles( void ) {
#define LONG60 "A map of the surface that was made from very many images of "
   static const struct {
      const char *body;
      const char *code;
      const char *settings;
      const char *title;       /* The Title, if set */
      const char *written;
   } titles[] = {
      { "Mars", NULL, "LatType=Graphic", NULL,
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic,LonDir=East", NULL,
        "Mars planetographic, positive east" },
      { "Mars", NULL, " ", NULL, "Mars bodycentric, positive east" },
      { "Mars", NULL, "LonDir=West", NULL, "Mars bodycentric, positive west" },
      { "Venus", NULL, "LatType=Graphic", NULL,
        "Venus planetographic, positive east" },

/* A Title that says enough. */
      { "Mars", NULL, "LatType=Graphic", "Longitude to the West",
        "Longitude to the West" },
      { "Mars", NULL, " ", "My BodyCentric map, east", "My BodyCentric map, east"
      },

/* It says nothing, or the wrong thing. */
      { "Mars", NULL, "LatType=Graphic", "My map",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", "My map, east",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", "bodycentric, west",
        "Mars planetographic, positive west" },
      { "Mars", NULL, " ", "bodycentric, west",
        "Mars bodycentric, positive east" },
      { "Mars", NULL, " ", "My map, east", "Mars bodycentric, positive east" },
      { "Mars", NULL, " ", "bodycentric", "Mars bodycentric, positive east" },
      { "Mars", NULL, " ", "planetocentric, east",
        "Mars bodycentric, positive east" },

/* The part that says it does not fit on a card, or is cut in two. */
      { "Mars", NULL, "LatType=Graphic", LONG60 "more west",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", LONG60 "west and more",
        LONG60 "west and" },
      { "Mars", NULL, "LatType=Graphic", LONG60 "a western map",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", LONG60 "is east or west",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", "\303\211t\303\251 west",
        "Mars planetographic, positive west" },
      { "Mars", NULL, "LatType=Graphic", "Percival's map, west",
        "Percival's map, west" },

/* The name of the body can get in the way. */
      { "East", "AS", "LatType=Graphic,LonDir=West", NULL,
        "Planetographic, positive west" },
      { "Epicentric", "AS", "LatType=Graphic", NULL,
        "Planetographic, positive east" },
      { "West", "CO", " ", NULL, "Bodycentric, positive east" },
      { "An asteroid that has a name with 42 characters", "AS",
        "LatType=Graphic", NULL, "Planetographic, positive east" },
      { "Halley's comet", "CO", " ", NULL,
        "Halley's comet bodycentric, positive east" }
   };

/* The names of bodies that a header cannot hold. */
   static const char *const bad_names[] = {
      "A name that is too long for a card, as it has more than 68 characters.",
      "Rh\303\251a", "Sun", "Io"
   };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *fs;
   char what[ 200 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( titles )/sizeof( *titles ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s, %s", titles[ i ].body,
                titles[ i ].settings, titles[ i ].title ? titles[ i ].title :
                                                          "(no title)" );
      bf = planet( titles[ i ].body, titles[ i ].settings );
      if( titles[ i ].code ) astSetC( bf, "BodyCode", titles[ i ].code );
      if( titles[ i ].title ) astSetC( bf, "Title", titles[ i ].title );
      fs = image( bf, 1 );
      fc = check_written( what, fs, titles[ i ].written );
      check( what, warning_count( fc ), 0, 0.0 );
   }

   for( i = 0; i < (int)( sizeof( bad_names )/sizeof( *bad_names ) ); i++ ) {
      bf = planet( bad_names[ i ], " " );
      astSetC( bf, "BodyCode", "AS" );
      fc = astFitsChan( NULL, NULL, " " );
      check( bad_names[ i ], write_to( fc, image( bf, 1 ), "FITS-WCS" ), i > 1,
             0.0 );
      check( bad_names[ i ], has_text( fc, "ASLN" ), 0, 0.0 );
   }
   check_error( "titles", 0 );
   astEnd;
}

/* A header can already have the keywords of another map. */
static void test_planet_rewrite( void ) {
   static const char *const start[] = {
      "",
      "A_RADIUS= 71492000.0\nB_RADIUS= 71492000.0\nC_RADIUS= 66854000.0\n"
      "WCSNAME = 'Jupiter planetographic, positive west'\n",
      "A_RADIUS=\nB_RADIUS= 'N/A'\nC_RADIUS= -1.0\nWCSNAME = 'East'\n",
      "OBJECT  = 'Himalia'\nC_RADIUS= 1.0E5\n",
      "OBJECT  = ' '\n",
      "OBJECT  = 'NGC 1234'\nWCSNAME = 'Bodycentric, positive west'\n",
      "OBJECT  =\nA_RADIUS= 1.0E5\n",
      "OBJECT  = 'Mars'\n",
      "OBJECT  = 'CERES  '\n",
      "OBJECT  = 'Vesta'\nA_RADIUS= 1.0\nB_RADIUS= 1.0\nC_RADIUS= 1.0\n"
      "OBJECT  = 'Io'\nA_RADIUS= 2.0\nB_RADIUS= 2.0\nC_RADIUS= 1.0\n"
   };
   static const struct {
      const char *body;
      const char *code;
      const char *settings;
   } maps[] = {
      { "Mars", NULL, "LatType=Graphic" },
      { "Mars", NULL, "LonDir=West,RadiusA=3.0E6" },
      { "Io", NULL, "LatType=Graphic" },
      { "Io", NULL, "RadiusA=1.8E6,RadiusC=1.8E6" },
      { "Ceres", "AS", "LatType=Graphic,LonDir=West" },
      { "Vesta", "AS", " " },
      { "AS", "AS", "LatType=Graphic" }
   };
   static const char *const names[ 3 ] = { "A_RADIUS", "B_RADIUS", "C_RADIUS" };
   static const int whole[ 2 ] = { 360, 180 };
   static const char *bend_fwd[ 2 ] = { "u = x + x*x", "v = y + x*y" };
   static const char *bend_inv[ 2 ] = { "x", "y" };
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 400 ];
   double old[ 3 ];
   int i;
   int j;
   int k;

   astBegin;
   for( i = 0; i < (int)( sizeof( start )/sizeof( *start ) ); i++ ) {
      for( j = 0; j < (int)( sizeof( maps )/sizeof( *maps ) ); j++ ) {
         snprintf( what, sizeof( what ), "%s, %s, over %s", maps[ j ].body,
                   maps[ j ].settings, start[ i ] );
         bf = planet( maps[ j ].body, maps[ j ].settings );
         if( maps[ j ].code ) astSetC( bf, "BodyCode", maps[ j ].code );
         for( k = 0; k < 2; k++ ) {
            fs = image( bf, 1 );
            if( k == 0 ) {
               fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );
               astAddFrame( fs, AST__BASE, flat_map( whole, 180.0, -1, 0.0, 0 ),
                            bf );
            }
            fc = astFitsChan( NULL, NULL, " " );
            put_cards( fc, map_cards( "JU", "CAR", 40.0, 0.0, 0.2 ) );
            put_cards( fc, start[ i ] );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            back = read_back( fc );
            check_maps( what, back, fs, TRIPTOL );

/* The existing map is read first. */
            fc = astFitsChan( NULL, NULL, " " );
            put_cards( fc, map_cards( "JU", "CAR", 40.0, 0.0, 0.2 ) );
            put_cards( fc, start[ i ] );
            read_back( fc );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            check_maps( what, read_back( fc ), fs, TRIPTOL );
         }

/* An OBJECT that says the same is not changed, nor is one that is not
   used. */
         if( i == 8 && !maps[ j ].code ) continue;
         if( i == 8 && !strcmp( maps[ j ].body, "Ceres" ) ) {
            check_text( what, card_text( fc, "OBJECT" ), "CERES" );
         }
         if( i == 5 && !strcmp( maps[ j ].body, "Mars" ) ) {
            check_text( what, card_text( fc, "OBJECT" ), "NGC 1234" );
         }
      }
   }

/* Mars over Jupiter. */
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, map_cards( "JU", "CAR", 40.0, 0.0, 0.2 ) );
   put_cards( fc, start[ 1 ] );
   write_to( fc, image( planet( "Mars", " " ), 1 ), "FITS-WCS" );
   check( "Jupiter", has_text( fc, "71492" ), 0, 0.0 );
   check( "Jupiter", has_text( fc, "66854" ), 0, 0.0 );
   check( "Jupiter", has_text( fc, "Jupiter" ), 0, 0.0 );
   check( "Jupiter", card_value( fc, "A_RADIUS" ), 3396190.0, 0.0 );
   check( "Jupiter", card_value( fc, "C_RADIUS" ), 3376200.0, 0.0 );
   for( k = 0; k < 3; k++ ) check( "Jupiter", card_count( fc, names[ k ] ), 1, 0.0 );

/* If nothing is written, the header is not changed. */
   for( i = 0; i < 2; i++ ) {
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, map_cards( "JU", "CAR", 40.0, 0.0, 0.2 ) );
      put_cards( fc, start[ 1 ] );
      put_cards( fc, "OBJECT  = 'Himalia'\n" );
      for( k = 0; k < 3; k++ ) old[ k ] = card_value( fc, names[ k ] );
      bf = planet( i ? "Io" : "Mars", " " );
      fs = image( bf, 1 );
      astAddFrame( fs, AST__CURRENT,
                   astMathMap( 2, 2, 2, bend_fwd, 2, bend_inv, " " ), bf );
      check( "nothing written", write_to( fc, fs, "FITS-WCS" ), 0, 0.0 );
      for( k = 0; k < 3; k++ ) {
         check( "nothing written", card_value( fc, names[ k ] ), old[ k ],
                0.0 );
      }
      check_text( "nothing written", card_text( fc, "OBJECT" ), "Himalia" );
      check_text( "nothing written", card_text( fc, "WCSNAME" ),
                  "Jupiter planetographic, positive west" );
   }
   check_error( "rewrite", 0 );
   astEnd;
}

/* Add an alternate description on a body. Its attributes are set through a
   pointer to the Frame, so the pixels have the same coordinate values. */
static void add_planet( AstFrameSet *fs, const char *name, const char *code,
                        const char *settings ) {
   AstBodyFrame *bf = planet( name, settings );
   int icurrent = astGetI( fs, "Current" );

   if( code ) astSetC( bf, "BodyCode", code );
   astAddFrame( fs, AST__CURRENT, astUnitMap( 2, " " ), bf );
   astSetI( fs, "Current", icurrent );
}

/* If a keyword has more than one card, the last is the one that is read. So
   none may be left from an earlier map, or it would change the type of latitude
   or the direction of longitude, the radii or the name of the body. */
static void test_planet_repeated( void ) {
   static const char *const twice =
      "WCSNAME = 'Mars planetographic, positive west'\n"
      "WCSNAMEA= 'Mars planetographic, positive west'\n"
      "WCSNAME = 'Mars planetographic, positive west'\n"
      "WCSNAMEA= 'Mars planetographic, positive west'\n"
      "WCSNAME = 'Mars planetographic, positive west'\n";
   static const char *const old =
      "A_RADIUS= 71492000.0\nB_RADIUS= 71492000.0\nC_RADIUS= 66854000.0\n"
      "OBJECT  = 'Himalia'\n";
   static const char *const names[] = {
      "A_RADIUS", "B_RADIUS", "C_RADIUS", "OBJECT", "WCSNAME", "WCSNAMEA"
   };
   static const char *const settings[] = {
      "LatType=Graphic,LonDir=East", "LatType=Graphic,LonDir=West",
      "LatType=Centric,LonDir=East", "LatType=Centric,LonDir=West"
   };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 200 ];
   int i;
   int j;
   int k;
   int order;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 4; j++ ) {

/* The extra cards are before the others, or after them, or some are on each
   side of them and only the first have been read. */
         for( order = 0; order < 3; order++ ) {
            snprintf( what, sizeof( what ), "repeated, %s and %s, %d",
                      settings[ i ], settings[ j ], order );
            fs = image( planet( "Io", settings[ i ] ), 1 );
            set_all( (AstObject *) astGetFrame( fs, AST__CURRENT ),
                     "RadiusA=1.8E6,RadiusC=1.7E6" );
            add_planet( fs, "Io", NULL, settings[ j ] );
            set_all( (AstObject *) astGetFrame( fs, 3 ),
                     "RadiusA=1.8E6,RadiusC=1.7E6" );
            fc = astFitsChan( NULL, NULL, " " );
            for( k = 0; k < 2 && order != 1; k++ ) {
               put_cards( fc, twice );
               put_cards( fc, old );
            }
            put_cards( fc, map_cards( "ST", "CAR", 40.0, 0.0, 0.2 ) );
            if( order == 2 ) {
               read_back( fc );
               astSetI( fc, "Card", astGetI( fc, "Ncard" ) + 1 );
            }
            for( k = 0; k < 2 && order != 0; k++ ) {
               put_cards( fc, twice );
               put_cards( fc, old );
            }
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            for( k = 0; k < (int)( sizeof( names )/sizeof( *names ) ); k++ ) {
               check( names[ k ], card_count( fc, names[ k ] ), 1, 0.0 );
            }
            back = read_back( fc );
            check( what, warning_count( fc ), 0, 0.0 );
            check_maps( what, back, fs, TRIPTOL );
            check( what, select_version( back, "A" ), 1, 0.0 );
            astSetI( fs, "Current", 3 );
            check_maps( what, back, fs, TRIPTOL );
         }
      }
   }

/* The name has no such meaning in any other header. A map that is written as an
   alternate only has an effect on its own cards. */
   for( i = 0; i < 4; i++ ) {
      fs = image( any_frame( ( i%2 ) ? FIXED_ "," CRAFT : ICRS_ ), 1 );
      if( i > 1 ) add_planet( fs, "Mars", NULL, EPOCH );
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, map_cards( "MA", "CAR", 40.0, 0.0, 0.2 ) );
      put_cards( fc, twice );
      check( "other", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( "other", card_count( fc, "WCSNAME" ), 3, 0.0 );
      check( "other", card_count( fc, "WCSNAMEA" ), ( i > 1 ) ? 1 : 2, 0.0 );
   }
   check_error( "repeated", 0 );
   astEnd;
}

/* A header has one set of radii, and one OBJECT, for all its descriptions. */
static void test_planet_alternate( void ) {
#define RADII( a, c ) "RadiusA=" #a ",RadiusC=" #c
   static const struct {
      const char *body1;       /* The primary Frame */
      const char *code1;
      const char *settings1;
      const char *body2;       /* The alternate Frame */
      const char *code2;
      const char *settings2;
      const char *cards;       /* Cards that are already in the header */
      int written;             /* Is the alternate written? */
      const char *name;        /* The WCSNAME of the alternate */
      const char *object;      /* OBJECT in the header */
   } pairs2[] = {
      { "Mars", NULL, " ", "Mars", NULL, "LatType=Graphic", "", 1,
        "Mars planetographic, positive west", NULL },
      { "Mars", NULL, "LatType=Graphic", "Mars", NULL,
        "LatType=Graphic,LonDir=East", "", 1,
        "Mars planetographic, positive east", NULL },
      { "Mars", NULL, "LatType=Graphic", "Mars", NULL, " ", MARS_RADII, 1,
        "Mars bodycentric, positive east", NULL },

/* The radii are those of the primary. */
      { "Mars", NULL, RADII( 3E6, 2.9E6 ), "Mars", NULL,
        "LatType=Graphic", "", 0, NULL, NULL },
      { "Mars", NULL, " ", "Mars", NULL,
        "LatType=Graphic," RADII( 3E6, 2.9E6 ), "", 0, NULL, NULL },
      { "Mars", NULL, RADII( 3E6, 2.9E6 ), "Mars", NULL,
        "LatType=Graphic," RADII( 3E6, 2.9E6 ), "", 1,
        "Mars planetographic, positive west", NULL },
      { "Mars", NULL, " ", "Mars", NULL, "RadiusC=3.3E6", "", 0, NULL, NULL },
      { "Mars", NULL, "RadiusB=3.3E6", "Mars", NULL,
        "RadiusB=3.3E6,RadiusA=3.4E6", "", 0, NULL, NULL },
      { "Mars", NULL, " ", "Mars", NULL, "RadiusB=3.3E6", "", 0, NULL, NULL },
      { "Mars", NULL, " ", "Jupiter", NULL, " ", "", 0, NULL, NULL },
      { "Io", NULL, RADII( 1.8E6, 1.8E6 ), "Io", NULL, "LatType=Graphic", "",
        0, NULL, "Io" },
      { "Io", NULL, " ", "Io", NULL, RADII( 1.8E6, 1.8E6 ), "", 0, NULL, "Io"
      },
      { "Io", NULL, " ", "Io", NULL, "RadiusA=1.8E6", "", 0, NULL, "Io" },

/* A header without radii gives each body its usual ones. */
      { "Io", NULL, " ", "Mars", NULL, " ", "", 1,
        "Mars bodycentric, positive east", "Io" },
      { "Io", NULL, " ", "Mars", NULL, RADII( 3E6, 2.9E6 ), "", 0, NULL, "Io"
      },
      { "Io", NULL, " ", "Mars", NULL, " ", MARS_RADII, 1,
        "Mars bodycentric, positive east", "Io" },

/* There is one OBJECT. */
      { "Io", NULL, " ", "Io", NULL, "LatType=Graphic", "", 1,
        "Io planetographic, positive west", "Io" },
      { "Io", NULL, " ", "Europa", NULL, " ", "", 0, NULL, "Io" },
      { "Io", NULL, " ", "Ceres", "AS", " ", "", 0, NULL, "Io" },
      { "AS", "AS", " ", "Ceres", "AS", " ", "", 0, NULL, NULL },
      { "Ceres", "AS", " ", "AS", "AS", " ", "", 0, NULL, "Ceres" },
      { "Moon", NULL, " ", "Vesta", "AS", RADII( 1737400, 1737400 ), "", 1,
        "Vesta bodycentric, positive east", "Vesta" },
      { "Moon", NULL, " ", "Vesta", "AS", RADII( 1737400, 1737400 ),
        "OBJECT  = 'vesta'\n", 1, "Vesta bodycentric, positive east", "vesta"
      },

/* An alternate does not change an OBJECT that is there already, since that
   may be the target of the observation. */
      { "Moon", NULL, " ", "Vesta", "AS", RADII( 1737400, 1737400 ),
        "OBJECT  = 'M 31'\n", 0, NULL, "M 31" },
      { "Io", NULL, " ", "Io", NULL, "LonDir=West", "OBJECT  = 'M 31'\n", 1,
        "Io bodycentric, positive west", "Io" }
   };
   static const char *const both =
      "CTYPE1# = 'JULN-CAR'\nCTYPE2# = 'JULT-CAR'\nCRPIX1# = 180.5\n"
      "CRPIX2# = 90.5\nCRVAL1# = 40.0\nCRVAL2# = 0.0\nCDELT1# = 0.2\n"
      "CDELT2# = 0.2\n";
   AstBodyFrame *bf;
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char cards[ 1000 ];
   char what[ 400 ];
   int i;
   int j;

   astBegin;
   for( i = 0; i < (int)( sizeof( pairs2 )/sizeof( *pairs2 ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s and %s, %s; %s",
                pairs2[ i ].body1, pairs2[ i ].settings1, pairs2[ i ].body2,
                pairs2[ i ].settings2, pairs2[ i ].cards );
      bf = planet( pairs2[ i ].body1, pairs2[ i ].settings1 );
      if( pairs2[ i ].code1 ) astSetC( bf, "BodyCode", pairs2[ i ].code1 );
      fs = image( bf, 1 );
      add_planet( fs, pairs2[ i ].body2, pairs2[ i ].code2,
                  pairs2[ i ].settings2 );
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, pairs2[ i ].cards );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( what, card_count( fc, "CTYPE1A" ), pairs2[ i ].written, 0.0 );
      check_keyword( what, fc, "WCSNAMEA", pairs2[ i ].name );
      check_keyword( what, fc, "OBJECT", pairs2[ i ].object );
      back = read_back( fc );
      check( what, back && astGetI( back, "Nframe" ) == 2 + pairs2[ i ].written,
             1, 0.0 );
      check( what, warning_count( fc ), 0, 0.0 );
      check_maps( what, back, fs, TRIPTOL );
      if( back && pairs2[ i ].written ) {
         check( what, select_version( back, "A" ), 1, 0.0 );
         astSetI( fs, "Current", 3 );
         check_maps( what, back, fs, TRIPTOL );
      }
   }

/* A map of a body as the alternate of an image of the sky, or of the Sun. */
   for( i = 0; i < 2; i++ ) {
      fs = image( any_frame( i ? FIXED_ "," CRAFT : ICRS_ ), 1 );
      add_planet( fs, "Io", NULL, EPOCH ",LatType=Graphic,RadiusA=1.8E6,"
                                  "RadiusC=1.8E6" );
      add_planet( fs, "Io", NULL, EPOCH ",RadiusA=1.8E6,RadiusC=1.8E6" );
      fc = write_header( "mixed", fs );
      check( "mixed", card_value( fc, "A_RADIUS" ), 1.8E6, 0.0 );
      check( "mixed", card_count( fc, "A_RADIUS" ), 1, 0.0 );
      check( "mixed", card_count( fc, "HGLN_OBS" ), i, 0.0 );
      check_text( "mixed", card_text( fc, "OBJECT" ), "Io" );
      check_text( "mixed", card_text( fc, "WCSNAMEB" ),
                  "Io bodycentric, positive east" );
      back = read_back( fc );
      check( "mixed", back && astGetI( back, "Nframe" ) == 4, 1, 0.0 );
      check( "mixed", select_version( back, "B" ), 1, 0.0 );
      astSetI( fs, "Current", 4 );
      check_maps( "mixed", back, fs, TRIPTOL );
   }

/* Each description without a direction has a warning of its own, but the
   radii that they share have only one. */
   cards[ 0 ] = '\0';
   add_version( cards, sizeof( cards ), both, ' ' );
   add_version( cards, sizeof( cards ), both, 'A' );
   add_version( cards, sizeof( cards ), both, 'B' );
   for( i = 0; i < 2; i++ ) {
      fs = read_header( cards, i ? "WCSNAMEB= 'Bodycentric'\nA_RADIUS= -1.0\n" :
                                   "WCSNAMEB= 'Bodycentric'\n", &fc );
      check( "alternates", fs && astGetI( fs, "Nframe" ) == 4, 1, 0.0 );
      check( "alternates", warnings_about( fc, NO_DIRECTION ), 2, 0.0 );
      check( "alternates", warnings_about( fc, "A_RADIUS" ), i, 0.0 );
      check( "alternates", warning_count( fc ), 2 + i, 0.0 );
      check( "alternates", card_count( fc, "A_RADIUS" ), 0, 0.0 );
      for( j = 0; j < 3 && fs; j++ ) {
         select_version( fs, j == 0 ? " " : j == 1 ? "A" : "B" );
         check_planet( "alternates", fs, "Jupiter", "JU",
                       j == 2 ? "Centric" : "Graphic",
                       j == 2 ? "East" : "West" );
         check_radii( "alternates", fs, 71492000.0, 71492000.0, 66854000.0 );
      }
   }
   check_error( "alternate", 0 );
   astEnd;
}

/* astropy writes one of two names, and always measures longitude eastwards.
   A name is only one of these if it is the same in every letter, though spaces
   may follow it. */
static void test_astropy( void ) {
   static const struct {
      const char *name;        /* Value of WCSNAME */
      const char *lattype;
      const char *londir;
      int set;                 /* Is LonDir set? */
   } names[] = {
      { "Planetographic Body-Fixed", "Graphic", "East", 1 },
      { "Bodycentric Body-Fixed", "Centric", "East", 1 },
      { "Planetographic body-fixed", "Graphic", "West", 0 },
      { "planetographic Body-Fixed", "Graphic", "West", 0 },
      { "PLANETOGRAPHIC BODY-FIXED", "Graphic", "West", 0 },
      { "Bodycentric body-fixed", "Centric", "East", 0 },
      { "bodycentric Body-Fixed", "Centric", "East", 0 },

/* Spaces at the end are part of the value if it is in double quotes. */
      { "\"Planetographic Body-Fixed  \"", "Graphic", "East", 1 },
      { "\"Bodycentric Body-Fixed \"", "Centric", "East", 1 },

      { " Planetographic Body-Fixed", "Graphic", "West", 0 },
      { "\"Planetographic Body-Fixed .\"", "Graphic", "West", 0 },
      { "Planetographic Body-Fixed map", "Graphic", "West", 0 },
      { "Mars Planetographic Body-Fixed", "Graphic", "West", 0 },
      { "Planetographic Body Fixed", "Graphic", "West", 0 },
      { "PlanetographicBody-Fixed", "Graphic", "West", 0 },
      { "Planetographic Body-Fixe", "Graphic", "West", 0 },
      { "Planetographic", "Graphic", "West", 0 },
      { " Bodycentric Body-Fixed", "Centric", "East", 0 },
      { "Bodycentric Body-Fixed map", "Centric", "East", 0 },
      { "Bodycentric Body-Fixe", "Centric", "East", 0 },

/* The words of a name that is not astropy's are followed. */
      { "Planetographic Body-Fixed, positive west", "Graphic", "West", 1 },
      { "Bodycentric Body-Fixed, positive west", "Centric", "West", 1 }
   };

/* A name belongs to the description that has it. */
   static const struct {
      const char *primary;     /* WCSNAME, or NULL */
      const char *alternate;   /* WCSNAMEA, or NULL */
      const char *londir1;
      const char *londir2;
      int warnings;
   } pairs[] = {
      { "Planetographic", "Planetographic Body-Fixed", "West", "East", 1 },
      { "Planetographic Body-Fixed", "Planetographic", "East", "West", 1 },
      { "Planetographic Body-Fixed", NULL, "East", "West", 1 },
      { NULL, "Planetographic Body-Fixed", "West", "East", 1 }
   };
   static const char *const both =
      "CTYPE1# = 'MALN-CAR'\nCTYPE2# = 'MALT-CAR'\nCRPIX1# = 180.5\n"
      "CRPIX2# = 90.5\nCRVAL1# = 40.0\nCRVAL2# = 0.0\nCDELT1# = 0.2\n"
      "CDELT2# = 0.2\n";
   AstBodyFrame *mars;
   AstFitsChan *fc;
   AstFitsChan *out;
   AstFrameSet *fs;
   char cards[ 1000 ];
   char what[ 400 ];
   char written[ 100 ];
   double pos[ 2 ];
   int graphic;
   int i;
   int west;
   int warn;

   astBegin;
   mars = planet( "Mars", " " );
   for( i = 0; i < (int)( sizeof( names )/sizeof( *names ) ); i++ ) {
      snprintf( what, sizeof( what ), "astropy, '%s'", names[ i ].name );
      snprintf( cards, sizeof( cards ), MARS_RADII "WCSNAME = '%s'\n",
                names[ i ].name );
      fs = planet_map( "MA", cards, &fc );
      check_planet( what, fs, "Mars", "MA", names[ i ].lattype,
                    names[ i ].londir );
      if( !fs || !astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ) ) continue;
      graphic = !strcmp( names[ i ].lattype, "Graphic" );
      west = !strcmp( names[ i ].londir, "West" );
      warn = graphic && west && !names[ i ].set;
      check( what, astTest( fs, "LonDir" ), names[ i ].set, 0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), warn, 0.0 );
      check( what, warning_count( fc ), warn, 0.0 );
      pixel_position( fs, 200.5, 90.5, pos );
      check( what, pos[ 0 ], 44.0, 1.0E-9 );
      check( what, pos[ 1 ], 0.0, 1.0E-9 );
      check_convert( what, astGetFrame( fs, AST__CURRENT ), mars, 44.0, 0.0,
                     west ? 316.0 : 44.0, 0.0, 1.0E-12 );

/* What is written states the direction in words, and gives the same map. So
   does what is written over the header that was read. */
      snprintf( written, sizeof( written ), "Mars %s, positive %s",
                graphic ? "planetographic" : "bodycentric",
                west ? "west" : "east" );
      if( holds( names[ i ].name, "positive west" ) ) {
         strcpy( written, names[ i ].name );
      }
      check_written( what, fs, written );
      out = (AstFitsChan *) astCopy( fc );
      check( what, write_to( out, fs, "FITS-WCS" ), 1, 0.0 );
      check_keyword( what, out, "WCSNAME", written );
      out = through_text( out );
      check_maps( what, read_back( out ), fs, TRIPTOL );
      check( what, warning_count( out ), 0, 0.0 );
   }

   for( i = 0; i < (int)( sizeof( pairs )/sizeof( *pairs ) ); i++ ) {
      snprintf( what, sizeof( what ), "astropy, alternate %d", i );
      strcpy( cards, MARS_RADII );
      add_version( cards, sizeof( cards ), both, ' ' );
      add_version( cards, sizeof( cards ), both, 'A' );
      if( pairs[ i ].primary ) {
         snprintf( cards + strlen( cards ), sizeof( cards ) - strlen( cards ),
                   "WCSNAME = '%s'\n", pairs[ i ].primary );
      }
      if( pairs[ i ].alternate ) {
         snprintf( cards + strlen( cards ), sizeof( cards ) - strlen( cards ),
                   "WCSNAMEA= '%s'\n", pairs[ i ].alternate );
      }
      fs = read_header( cards, "", &fc );
      check( what, fs && astGetI( fs, "Nframe" ) == 3, 1, 0.0 );
      check( what, warning_count( fc ), pairs[ i ].warnings, 0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), pairs[ i ].warnings,
             0.0 );
      if( !fs ) continue;
      check_planet( what, fs, "Mars", "MA", "Graphic", pairs[ i ].londir1 );
      check( what, select_version( fs, "A" ), 1, 0.0 );
      check_planet( what, fs, "Mars", "MA", "Graphic", pairs[ i ].londir2 );
   }
   check_error( "astropy", 0 );
   astEnd;
}

/* Headers with odd contents. */
static void test_planet_odd( void ) {
   static const struct {
      const char *ctype1;
      const char *ctype2;
      int error;               /* The error, if it cannot be read */
      const char *class;       /* The class of the current Frame */
   } types[] = {
      { "MALN-CAR", "MALT-CAR", 0, "BodyFrame" },
      { "MALN", "MALT", 0, "BodyFrame" },
      { "MALT-CAR", "MALN-CAR", 0, "BodyFrame" },
      { "MALN-CAR", "LINEAR", AST__BDFTS, NULL },
      { "MALN-CAR", "SELT-CAR", AST__BDFTS, NULL },
      { "maln-car", "malt-car", 0, "Frame" },
      { "XXLN-CAR", "XXLT-CAR", 0, "SkyFrame" }
   };
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 400 ];
   char what[ 100 ];
   double pos[ 2 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( types )/sizeof( *types ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s, %s", types[ i ].ctype1,
                types[ i ].ctype2 );
      snprintf( cards, sizeof( cards ),
                "CTYPE1  = '%s'\nCTYPE2  = '%s'\nCRPIX1  = 1.0\n"
                "CRPIX2  = 1.0\nCRVAL1  = 10.0\nCRVAL2  = 0.0\n"
                "CDELT1  = 1.0\nCDELT2  = 1.0\n", types[ i ].ctype1,
                types[ i ].ctype2 );
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, cards );
      astClear( fc, "Card" );
      fs = astRead( fc );
      check_error( what, types[ i ].error );
      check( what, fs != NULL, types[ i ].error == 0, 0.0 );
      if( fs ) {
         check_text( what, astGetC( astGetFrame( fs, AST__CURRENT ), "Class" ),
                     types[ i ].class );
      }
   }

/* The units may be given. */
   snprintf( cards, sizeof( cards ),
             "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\nCRPIX1  = 1.0\n"
             "CRPIX2  = 1.0\nCRVAL1  = 1.0\nCRVAL2  = 0.0\n"
             "CDELT1  = 0.01\nCDELT2  = 0.01\nCUNIT1  = 'rad'\n"
             "CUNIT2  = 'rad'\n" );
   fs = read_header( cards, "", &fc );
   pixel_position( fs, 3.0, 2.0, pos );
   check( "rad", pos[ 0 ], 1.02/D2R, 1.0E-9 );
   check( "rad", pos[ 1 ], 0.01/D2R, 1.0E-9 );
   check_error( "odd", 0 );
   astEnd;
}

/* The header that GDAL 3.13.4 writes for a map of the whole of Mars, taken as a
   sphere. */
static const char *const gdal_map =
   "NAXIS1  =                  360\n"
   "NAXIS2  =                  180\n"
   "OBJECT  = 'Mars    '\n"
   "A_RADIUS=             3396190.\n"
   "B_RADIUS=             3396190.\n"
   "C_RADIUS=             3396190.\n"
   "CTYPE1  = 'MALN-CAR'\n"
   "CTYPE2  = 'MALT-CAR'\n"
   "CRVAL1  =                   0.\n"
   "CRVAL2  =                   0.\n"
   "CRPIX1  =                180.5\n"
   "CRPIX2  =                 90.5\n"
   "CDELT1  =                   1.\n"
   "CDELT2  =                  -1.\n"
   "PC1_1   =                   1.\n"
   "PC1_2   =                   0.\n"
   "PC2_1   =                  -0.\n"
   "PC2_2   =                  -1.\n";

/* Part of the text of the warning about such a header. */
#define FROM_GDAL "seems to have been written by GDAL"

/* Get this header after some changes. A line that starts with a hyphen removes
   the card for a keyword. Any other line replaces the card for the same
   keyword, or is added at the end if there is none. */
static AstFitsChan *gdal_header( const char *changes ) {
   AstFitsChan *result = astFitsChan( NULL, NULL, " " );
   char card[ 81 ];
   char name[ 9 ];
   const char *end;
   int found;
   int remove;

   put_cards( result, gdal_map );
   for( ; ( end = strchr( changes, '\n' ) ); changes = end + 1 ) {
      remove = ( *changes == '-' );
      if( remove ) changes++;
      snprintf( card, sizeof( card ), "%.*s", (int)( end - changes ),
                changes );
      snprintf( name, sizeof( name ), "%.8s", card );
      name[ strcspn( name, " =" ) ] = '\0';
      astClear( result, "Card" );
      found = astFindFits( result, name, NULL, 0 );
      if( remove ) {
         check( name, found, 1, 0.0 );
         astDelFits( result );
      } else {
         if( !found ) astSetI( result, "Card", astGetI( result, "Ncard" ) + 1 );
         astPutFits( result, card, found );
      }
   }
   check_error( "changes", 0 );
   return result;
}

/* GDAL does not name itself in a header, and does not give the direction of
   longitude, but it writes a combination of keywords that can be
   recognised. */
static void test_gdal( void ) {

/* Headers that GDAL can have written. */
   static const struct {
      const char *changes;
      const char *body;
      const char *code;
      const char *londir;
      int nolondir;            /* Is there a NoLonDir warning as well? */
   } maps[] = {
      { "", "Mars", "MA", "East", 0 },

/* If the body is not a sphere, the map may use the system of the IAU in which
   longitude increases to the west. */
      { "C_RADIUS= 3376200.\n", "Mars", "MA", "West", 1 },
      { "C_RADIUS= 3396189.5\n", "Mars", "MA", "West", 1 },

/* Every body that GDAL can name. */
      { "OBJECT  = 'Moon'\nCTYPE1  = 'SELN-CAR'\nCTYPE2  = 'SELT-CAR'\n",
        "Moon", "SE", "East", 0 },
      { "OBJECT  = 'Moon'\nCTYPE1  = 'SELN-CAR'\nCTYPE2  = 'SELT-CAR'\n"
        "C_RADIUS= 3376200.\n", "Moon", "SE", "East", 0 },
      { "OBJECT  = 'Mercury'\nCTYPE1  = 'MELN-CAR'\nCTYPE2  = 'MELT-CAR'\n",
        "Mercury", "ME", "East", 0 },
      { "OBJECT  = 'Venus'\nCTYPE1  = 'VELN-CAR'\nCTYPE2  = 'VELT-CAR'\n",
        "Venus", "VE", "East", 0 },
      { "OBJECT  = 'Jupiter'\nCTYPE1  = 'JULN-CAR'\nCTYPE2  = 'JULT-CAR'\n",
        "Jupiter", "JU", "East", 0 },
      { "OBJECT  = 'Saturn'\nCTYPE1  = 'SALN-CAR'\nCTYPE2  = 'SALT-CAR'\n",
        "Saturn", "SA", "East", 0 },
      { "OBJECT  = 'Uranus'\nCTYPE1  = 'URLN-CAR'\nCTYPE2  = 'URLT-CAR'\n",
        "Uranus", "UR", "East", 0 },
      { "OBJECT  = 'Neptune'\nCTYPE1  = 'NELN-CAR'\nCTYPE2  = 'NELT-CAR'\n",
        "Neptune", "NE", "East", 0 },
      { "OBJECT  = 'Earth'\nCTYPE1  = 'EALN-CAR'\nCTYPE2  = 'EALT-CAR'\n",
        "Earth", "EA", "East", 0 },

/* Every projection that it writes. */
      { "CTYPE1  = 'MALN-SFL'\nCTYPE2  = 'MALT-SFL'\n", "Mars", "MA", "East",
        0 },
      { "CTYPE1  = 'MALN-MER'\nCTYPE2  = 'MALT-MER'\n", "Mars", "MA", "East",
        0 },
      { "CTYPE1  = 'MALN-SIN'\nCTYPE2  = 'MALT-SIN'\nCDELT1  = 0.5\n"
        "CDELT2  = -0.5\n", "Mars", "MA", "East", 0 },
      { "CTYPE1  = 'MALN-STG'\nCTYPE2  = 'MALT-STG'\nCRVAL2  = 90.\n", "Mars",
        "MA", "East", 0 },

/* Another geotransform, the same numbers in another form, and cards that have
   been added or removed by other software. GDAL copies any cards that it does
   not use from the image that it was given. */
      { "PC1_2   =    0.333333333333333\nPC2_1   =   -0.333333333333333\n",
        "Mars", "MA", "East", 0 },
      { "CDELT1  =                  0.9\nCDELT2  =                 -0.9\n",
        "Mars", "MA", "East", 0 },
      { "PC1_1   = 1\nPC1_2   = 0\nPC2_1   = 0\nPC2_2   = -1\nCDELT2  = -1\n",
        "Mars", "MA", "East", 0 },
      { "-OBJECT\nDATE-OBS= '2020-01-01'\nLONPOLE = 0.0\n", "Mars", "MA",
        "East", 0 },
      { "CROTA2  = 20.\n", "Mars", "MA", "East", 0 },
      { "CROTA1  = '20.'\nCROTA2  = '20.'\n", "Mars", "MA", "East", 0 },
      { "PC001002= 0.3\n", "Mars", "MA", "East", 0 },
      { "CD1_1   = 1.\nCD1_2   = 0.3\nCD2_2   = -1.\n", "Mars", "MA", "East",
        0 },

/* The form of the cards after GDAL has changed a file. */
      { "CRVAL1  = '0.      '\nCRVAL2  = '0.      '\nCRPIX1  = '180.5   '\n"
        "CRPIX2  = '90.5    '\nCDELT1  = '1.      '\nCDELT2  = '-1.     '\n"
        "PC1_1   = '1.      '\nPC1_2   = '0.      '\nPC2_1   = '-0.     '\n"
        "PC2_2   = '-1.     '\nA_RADIUS= '3396190.'\nB_RADIUS= '3396190.'\n"
        "C_RADIUS= '3396190.'\n", "Mars", "MA", "East", 0 },

/* An image with several bands. */
      { "NAXIS3  = 3\n", "Mars", "MA", "East", 0 }
   };

/* The changes that show that a header is not from GDAL. The direction is then
   the one that the IAU recommends, with a warning. */
   static const char *const others[] = {
      "PC2_2   = 1.\nCDELT2  = 1.\n",
      "-A_RADIUS\n",
      "-B_RADIUS\n",
      "-C_RADIUS\n",
      "A_RADIUS=\n",
      "B_RADIUS=\n",
      "C_RADIUS=\n",
      "B_RADIUS= 'unknown'\n",
      "B_RADIUS= 3376200.\n",
      "-PC1_1\n",
      "-PC1_2\n",
      "-PC2_1\n",
      "-PC2_2\n",
      "-CDELT2\n",
      "PC1_2   = 'unknown'\n",
      "PC2_1   = 'unknown'\n",
      "PC1_1   = 1.0000000000001\n",
      "PC1_1   = -1.\n",
      "PC2_2   = -1.0000000000001\n",
      "PC2_2   = 1.\n",
      "CDELT2  = 1.\n",

/* The same numbers, given by other keywords. */
      "-PC1_1\n-PC1_2\n-PC2_1\n-PC2_2\nCD1_1   = 1.\nCD1_2   = 0.\n"
      "CD2_1   = 0.\nCD2_2   = -1.\n",
      "-PC1_1\n-PC1_2\n-PC2_1\n-PC2_2\n-CDELT1\n-CDELT2\nCD1_1   = 1.\n"
      "CD1_2   = 0.\nCD2_1   = 0.\nCD2_2   = 1.\n",
      "-PC1_1\n-PC1_2\n-PC2_1\n-PC2_2\nCROTA2  = 180.\n",
      "-PC1_1\n-PC1_2\n-PC2_1\n-PC2_2\nCROTA2  = 0.\n",
      "-PC1_1\n-PC1_2\n-PC2_1\n-PC2_2\nPC001001= 1.\nPC001002= 0.\n"
      "PC002001= 0.\nPC002002= -1.\n",

/* Axes that GDAL never writes. */
      "CTYPE1  = 'MALT-CAR'\nCTYPE2  = 'MALN-CAR'\n",
      "CTYPE1  = 'MALN-TAN'\nCTYPE2  = 'MALT-TAN'\n",
      "CTYPE1  = 'MALN'\nCTYPE2  = 'MALT'\n",
      "CTYPE3  = 'BAND'\nCRPIX3  = 1.\nCRVAL3  = 1.\nCDELT3  = 1.\n",
      "CTYPE3  = 'BAND'\n",
      "CRPIX3  = 1.\n",

/* Another description. */
      "CTYPE1A = 'XPIX'\nCTYPE2A = 'YPIX'\nCRPIX1A = 1.\nCRPIX2A = 1.\n"
      "CRVAL1A = 1.\nCRVAL2A = 1.\nCDELT1A = 1.\nCDELT2A = 1.\n",
      "CRPIX1B = 1.\nCRPIX2B = 1.\nCRVAL1B = 1.\nCRVAL2B = 1.\n",
      "CTYPE1C = 'XPIX'\n"
   };

/* Cards that GDAL copies from the image that it was given. They show that the
   coordinates are those of another header, which says what the direction is, or
   is read in the usual way. */
   static const struct {
      const char *changes;
      const char *lattype;
      const char *londir;
      int set;                 /* Is LonDir set? */
      int nolondir;            /* Is there a NoLonDir warning as well? */
   } copies[] = {
      { "CUNIT1  = 'deg'\n", "Graphic", "West", 0, 1 },
      { "CUNIT2  = 'deg'\n", "Graphic", "West", 0, 1 },
      { "WCSNAME = 'Planetographic'\n", "Graphic", "West", 0, 1 },
      { "WCSNAME = 'Planetographic body-fixed'\n", "Graphic", "West", 0, 1 },

/* A file from astropy that GDAL has copied. */
      { "WCSNAME = 'Planetographic Body-Fixed'\n", "Graphic", "East", 1, 0 },
      { "WCSNAME = 'Planetographic Body-Fixed'\nC_RADIUS= 3376200.\n"
        "CUNIT1  = 'deg'\nCUNIT2  = 'deg'\n", "Graphic", "East", 1, 0 },
      { "WCSNAME = 'Bodycentric Body-Fixed'\n", "Centric", "East", 1, 0 },
      { "WCSNAME = ' '\n", "Graphic", "West", 0, 1 },
      { "WCSNAME = 'Planetocentric'\n", "Centric", "East", 0, 0 },
      { "WCSNAME = 'Mars bodycentric, positive east'\n", "Centric", "East", 1,
        0 },
      { "WCSNAME = 'Mars planetographic, positive east'\n", "Graphic", "East",
        1, 0 },
      { "WCSNAME = 'Mars planetographic, positive west'\nCUNIT1  = 'deg'\n"
        "CUNIT2  = 'deg'\n", "Graphic", "West", 1, 0 },
      { "WCSNAME = 'Mars planetographic, positive west'\n"
        "C_RADIUS= 3376200.\n", "Graphic", "West", 1, 0 }
   };

/* Ways of writing the FrameSet. */
   static const char *const ways[ 4 ] = {
      "new", "read", "not read", "CD matrix"
   };
   AstBodyFrame *mars;
   AstFitsChan *fc;
   AstFitsChan *out;
   AstFrame *f;
   AstFrameSet *fs;
   char what[ 400 ];
   double pos[ 2 ];
   int i;
   int k;
   int sphere;

   astBegin;
   mars = planet( "Mars", " " );
   for( i = 0; i < (int)( sizeof( maps )/sizeof( *maps ) ); i++ ) {
      snprintf( what, sizeof( what ), "GDAL, %s", maps[ i ].changes );
      sphere = !strstr( maps[ i ].changes, "C_RADIUS= " ) ||
               strstr( maps[ i ].changes, "'3396190.'" );
      fc = gdal_header( maps[ i ].changes );
      astSet( fc, "Warnings=BadGDAL NoLonDir" );
      fs = read_back( fc );
      check_planet( what, fs, maps[ i ].body, maps[ i ].code, "Graphic",
                    maps[ i ].londir );
      if( !fs ) continue;
      check( what, astTest( fs, "LonDir" ), sphere, 0.0 );
      check( what, astTest( fs, "Title" ), 0, 0.0 );
      check( what, warnings_about( fc, FROM_GDAL ), 1, 0.0 );
      check( what, warnings_about( fc, "assumed to increase to the east" ),
             sphere, 0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), maps[ i ].nolondir,
             0.0 );
      check( what, warning_count( fc ), 1 + maps[ i ].nolondir, 0.0 );
      check( what, warnings_about( fc, "OBJECT" ), 0, 0.0 );
      check( what, card_count( fc, "ASTWARN" ) > 0, 1, 0.0 );

/* It gives the same positions when it is written to a new header, over what is
   left of the header that was read, and over all of its cards. If a CD matrix
   is written over the cards, the PCi_j cards from GDAL are still there. */
      for( k = 0; k < 4; k++ ) {
         snprintf( what, sizeof( what ), "GDAL, %s, %s", ways[ k ],
                   maps[ i ].changes );
         out = k == 0 ? astFitsChan( NULL, NULL, " " ) :
               k == 1 ? (AstFitsChan *) astCopy( fc ) :
                        gdal_header( maps[ i ].changes );
         if( k == 0 ) put_cards( out, "NAXIS1  = 360\nNAXIS2  = 180\n" );
         astSet( out, "CDMatrix=%d", k == 3 );
         check( what, write_to( out, fs, "FITS-WCS" ), 1, 0.0 );
         out = through_text( out );
         check_maps( what, read_back( out ), fs, TRIPTOL );
         check( what, warning_count( out ), k == 3, 0.0 );
         check( what, warnings_about( out, FROM_GDAL ), k == 3, 0.0 );
      }
   }

/* The warning is the only effect if one of these cards is there. */
   for( i = 0; i < (int)( sizeof( copies )/sizeof( *copies ) ); i++ ) {
      snprintf( what, sizeof( what ), "GDAL, %s", copies[ i ].changes );
      fc = gdal_header( copies[ i ].changes );
      fs = read_back( fc );
      check_planet( what, fs, "Mars", "MA", copies[ i ].lattype,
                    copies[ i ].londir );
      if( !fs ) continue;
      check( what, astTest( fs, "LonDir" ), copies[ i ].set, 0.0 );
      check( what, warnings_about( fc, FROM_GDAL ), 1, 0.0 );
      check( what, warnings_about( fc, "assumed to increase to the east" ), 0,
             0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), copies[ i ].nolondir,
             0.0 );
      check( what, warning_count( fc ), 1 + copies[ i ].nolondir, 0.0 );
      pixel_position( fs, 211.0, 131.0, pos );
      check( what, pos[ 0 ], 30.5, 1.0E-9 );
      check( what, pos[ 1 ], 40.5, 1.0E-9 );
   }

/* The direction and the positions in the header that has not been changed. */
   fs = read_back( gdal_header( "" ) );
   if( fs ) {
      pixel_position( fs, 211.0, 131.0, pos );
      check( "GDAL", pos[ 0 ], 30.5, 1.0E-9 );
      check( "GDAL", pos[ 1 ], 40.5, 1.0E-9 );
      check_convert( "GDAL", astGetFrame( fs, AST__CURRENT ), mars, pos[ 0 ],
                     pos[ 1 ], 30.5, 40.5, 1.0E-12 );
   }

/* Only the direction of longitude is different if it is not a sphere. */
   fs = read_back( gdal_header( "C_RADIUS= 3376200.\n" ) );
   pixel_position( fs, 211.0, 131.0, pos );
   check( "GDAL", pos[ 0 ], 30.5, 1.0E-9 );
   check( "GDAL", pos[ 1 ], 40.5, 1.0E-9 );
   if( fs ) check_convert( "GDAL", astGetFrame( fs, AST__CURRENT ),
                           planet( "Mars", "LatType=Graphic,LonDir=East" ),
                           30.5, 40.5, -30.5, 40.5, 1.0E-12 );

/* Headers from other software. */
   for( i = 0; i < (int)( sizeof( others )/sizeof( *others ) ); i++ ) {
      snprintf( what, sizeof( what ), "not GDAL, %s", others[ i ] );
      fc = gdal_header( others[ i ] );
      fs = read_back( fc );
      check( what, fs != NULL, 1, 0.0 );
      if( !fs ) continue;
      f = astGetFrame( fs, AST__CURRENT );
      check_text( what, astGetC( f, "LonDir(1)" ), "West" );
      check( what, astTest( f, "LonDir(1)" ), 0, 0.0 );
      check( what, warnings_about( fc, "GDAL" ), 0, 0.0 );
      check( what, warnings_about( fc, NO_DIRECTION ), 1, 0.0 );
   }

/* GDAL only uses the codes of the planets and the Moon. */
   fc = gdal_header( "OBJECT  = 'Io'\nCTYPE1  = 'STLN-CAR'\n"
                     "CTYPE2  = 'STLT-CAR'\n" );
   check_planet( "not GDAL, Io", read_back( fc ), "Io", "ST", "Graphic",
                 "West" );
   check( "not GDAL, Io", warnings_about( fc, "GDAL" ), 0, 0.0 );

/* The primary description is not from GDAL, but an alternate one has the same
   keywords. */
   fc = gdal_header( "WCSNAME = 'Planetographic, positive west'\n"
                     "CTYPE1A = 'MALN-CAR'\nCTYPE2A = 'MALT-CAR'\n"
                     "CRPIX1A = 180.5\nCRPIX2A = 90.5\nCRVAL1A = 0.\n"
                     "CRVAL2A = 0.\nCDELT1A = 1.\nCDELT2A = -1.\n"
                     "PC1_1A  = 1.\nPC1_2A  = 0.\nPC2_1A  = -0.\n"
                     "PC2_2A  = -1.\n" );
   fs = read_back( fc );
   check( "alternate", fs ? select_version( fs, "A" ) : 0, 1, 0.0 );
   if( fs ) check_text( "alternate", astGetC( fs, "LonDir" ), "West" );
   check( "alternate", warnings_about( fc, "GDAL" ), 0, 0.0 );

/* GDAL describes a body that it does not know as the Earth. If OBJECT has been
   corrected, the warning gives both names. The Frame can be corrected through
   a pointer to it, which does not change the positions of the pixels. */
   fc = gdal_header( "OBJECT  = 'Ganymede'\nCTYPE1  = 'EALN-CAR'\n"
                     "CTYPE2  = 'EALT-CAR'\nA_RADIUS= 2631200.\n"
                     "B_RADIUS= 2631200.\nC_RADIUS= 2631200.\n" );
   fs = read_back( fc );
   check_planet( "Ganymede", fs, "Earth", "EA", "Graphic", "East" );
   check( "Ganymede", warning_count( fc ), 1, 0.0 );
   check( "Ganymede", warnings_about( fc, FROM_GDAL ), 1, 0.0 );
   check( "Ganymede", warnings_about( fc, "OBJECT='Ganymede'" ), 1, 0.0 );
   check( "Ganymede", warnings_about( fc, "of Earth" ), 1, 0.0 );
   if( fs ) {
      f = astGetFrame( fs, AST__CURRENT );
      astSet( f, "Body=Ganymede" );
      check_planet( "Ganymede", fs, "Ganymede", "ST", "Graphic", "East" );
      check_radii( "Ganymede", fs, 2631200.0, 2631200.0, 2631200.0 );
      pixel_position( fs, 211.0, 131.0, pos );
      check( "Ganymede", pos[ 0 ], 30.5, 1.0E-9 );
      check( "Ganymede", pos[ 1 ], 40.5, 1.0E-9 );
      out = check_written( "Ganymede", fs,
                           "Ganymede planetographic, positive east" );
      check_keyword( "Ganymede", out, "OBJECT", "Ganymede" );
   }

/* The default direction can depend on the body, so it is given as well. */
   for( i = 0; i < 2; i++ ) {
      fs = read_back( gdal_header( "OBJECT  = 'Earth'\nCTYPE1  = 'EALN-CAR'\n"
                                   "CTYPE2  = 'EALT-CAR'\nA_RADIUS= 745700.\n"
                                   "B_RADIUS= 745700.\nC_RADIUS= 712100.\n" ) );
      check_planet( "Iapetus", fs, "Earth", "EA", "Graphic", "East" );
      if( fs ) {
         astSet( astGetFrame( fs, AST__CURRENT ),
                 i ? "Body=Iapetus, LonDir=East" : "Body=Iapetus" );
      }
      check_planet( "Iapetus", fs, "Iapetus", "ST", "Graphic",
                    i ? "East" : "West" );
   }

/* An OBJECT that says nothing, or that says the same as the code. */
   for( i = 0; i < 4; i++ ) {
      static const char *const objects[ 4 ] = {
         "OBJECT  =\n", "OBJECT  = ' '\n", "OBJECT  = ' mars '\n",
         "OBJECT  = 'MARS'\n"
      };
      fc = gdal_header( objects[ i ] );
      check_planet( objects[ i ], read_back( fc ), "Mars", "MA", "Graphic",
                    "East" );
      check( objects[ i ], warnings_about( fc, FROM_GDAL ), 1, 0.0 );
      check( objects[ i ], warnings_about( fc, "OBJECT" ), 0, 0.0 );
   }

/* The longest OBJECT fits in the message. */
   fc = gdal_header( "OBJECT  = 'An object with a name that is so long that it "
                     "fills all of the card '\n" );
   check_planet( "OBJECT", read_back( fc ), "Mars", "MA", "Graphic", "East" );
   check( "OBJECT", warnings_about( fc, "fills all of the" ), 1, 0.0 );
   check( "OBJECT", warnings_about( fc, "of Mars" ), 1, 0.0 );

/* The condition is reported by default, and can be turned off. That does not
   affect the direction. */
   fc = astFitsChan( NULL, NULL, " " );
   check( "Warnings", holds( astGetC( fc, "Warnings" ), "BadGDAL" ), 1, 0.0 );
   check( "AllWarnings", holds( astGetC( fc, "AllWarnings" ), " badgdal " ), 1,
          0.0 );
   for( i = 0; i < 2; i++ ) {
      fc = gdal_header( "" );
      if( i ) astSet( fc, "Warnings=NoLonDir" );
      check_error( "Warnings", 0 );
      check_planet( "Warnings", read_back( fc ), "Mars", "MA", "Graphic",
                    "East" );
      check( "Warnings", card_count( fc, "ASTWARN" ) > 0, !i, 0.0 );
   }
   check_error( "GDAL", 0 );
   astEnd;
}

/* When a map of a body is written over a header that has PCi_j cards, they must
   go on hiding any other cards that give a rotation. */
static void test_matrix_cards( void ) {
   static const char *const map =
      "NAXIS1  = 360\nNAXIS2  = 180\nA_RADIUS= 3396190.\nB_RADIUS= 3396190.\n"
      "C_RADIUS= 3376200.\n"
      "WCSNAME = 'Mars planetographic, positive west'\n"
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\nCRVAL1  = 0.\n"
      "CRVAL2  = 0.\nCRPIX1  = 180.5\nCRPIX2  = 90.5\nCDELT1  = -1.\n"
      "CDELT2  = 1.\n"
      "WCSNAMEA= 'Mars planetographic, positive east'\n"
      "CTYPE1A = 'MALN-CAR'\nCTYPE2A = 'MALT-CAR'\nCRVAL1A = 0.\n"
      "CRVAL2A = 0.\nCRPIX1A = 180.5\nCRPIX2A = 90.5\nCDELT1A = 1.\n"
      "CDELT2A = 1.\n";

/* The elements of the matrix. */
   static const char *const elements[ 4 ] = {
      "PC1_1", "PC1_2", "PC2_1", "PC2_2"
   };

/* The PCi_j cards of each description. All of them have their default values
   in the FrameSet. */
   static const struct {
      const char *cards;
      const char *cardsa;
      const char *has;         /* Which cards are there afterwards? */
      const char *hasa;
   } matrices[] = {
      { "PC1_1   = 1.\nPC1_2   = 0.\nPC2_1   = 0.\nPC2_2   = 1.\n",
        "PC1_1A  = 1.\nPC1_2A  = 0.\nPC2_1A  = 0.\nPC2_2A  = 1.\n", "1111",
        "1111" },
      { "PC2_1   = 0.\n", "PC2_2A  = 1.\n", "0010", "0001" },
      { "PC1_1   = 1.\n", "", "1000", "0000" },
      { "", "PC1_2A  = 0.\n", "0000", "0100" },
      { "", "", "0000", "0000" }
   };

/* Cards that are ignored if there is a PCi_j card in the same description. */
   static const char *const others[] = {
      "CROTA2  = 20.\n",
      "PC001002= 0.3\n",
      "CD1_1   = -1.\nCD1_2   = 0.3\nCD2_2   = 1.\n"
   };
   static const char *const othera =
      "CD1_1A  = 1.\nCD1_2A  = 0.3\nCD2_2A  = 1.\n";
   AstFitsChan *out;
   AstFrameSet *back;
   AstFrameSet *fs;
   char cards[ 2000 ];
   char name[ 9 ];
   char what[ 200 ];
   int a;
   int hidden;
   int i;
   int j;
   int k;
   int m;

   astBegin;
   for( m = 0; m < 5; m++ ) {
      for( j = -1; j < 3; j++ ) {

/* The header is written over its own cards, or over what is left of them after
   they have been read. Only add cards that are hidden. */
         hidden = ( *matrices[ m ].cards != 0 );
         snprintf( cards, sizeof( cards ), "%s%s%s%s%s", map,
                   matrices[ m ].cards, matrices[ m ].cardsa,
                   j >= 0 && hidden ? others[ j ] : "",
                   j >= 0 && *matrices[ m ].cardsa ? othera : "" );
         for( k = 0; k < 2; k++ ) {
            snprintf( what, sizeof( what ), "matrix %d, others %d, %s", m, j,
                      k ? "read" : "not read" );
            out = astFitsChan( NULL, NULL, " " );
            put_cards( out, cards );
            fs = read_back( k ? out : (AstFitsChan *) astCopy( out ) );
            astSet( out, "CDMatrix=0" );
            check( what, write_to( out, fs, "FITS-WCS" ), 1, 0.0 );
            out = through_text( out );

/* Any PCi_j card that was there has the default value, and there is no
   other. */
            for( i = 0; i < 8; i++ ) {
               a = i/4;
               snprintf( name, sizeof( name ), "%s%s", elements[ i%4 ],
                         a ? "A" : "" );
               check( what, card_count( out, name ),
                      ( a ? matrices[ m ].hasa : matrices[ m ].has )[ i%4 ] ==
                      '1', 0.0 );
               if( card_count( out, name ) == 1 ) {
                  check( what, card_value( out, name ), i%4 == 0 || i%4 == 3,
                         0.0 );
               }
            }

/* The cards that are not used have not changed. */
            if( j == 0 && hidden ) {
               check( what, card_value( out, "CROTA2" ), 20.0, 0.0 );
            }

/* Check both descriptions. */
            back = read_back( out );
            for( i = 0; i < 2; i++ ) {
               check( what, select_version( fs, i ? "A" : " " ), 1, 0.0 );
               check( what, select_version( back, i ? "A" : " " ), 1, 0.0 );
               check_maps( what, back, fs, TRIPTOL );
            }
         }
      }
   }

/* A card whose value was not the default is given the default if that is the
   new value. */
   out = astFitsChan( NULL, NULL, " " );
   put_cards( out, map );
   fs = read_back( (AstFitsChan *) astCopy( out ) );
   put_cards( out, "PC1_1   = 0.8\nPC1_2   = 0.6\nPC2_1   = -0.6\n"
                   "PC2_2   = 0.8\nCROTA2  = 20.\n" );
   check( "matrix", write_to( out, fs, "FITS-WCS" ), 1, 0.0 );
   out = through_text( out );
   check( "matrix", card_value( out, "PC1_1" ), 1.0, 0.0 );
   check( "matrix", card_value( out, "PC1_2" ), 0.0, 0.0 );
   check_maps( "matrix", read_back( out ), fs, TRIPTOL );

/* If a card is repeated, one of them is left. The map has the default matrix, or
   is rotated. */
   for( i = 0; i < 2; i++ ) {
      snprintf( what, sizeof( what ), "repeated, %d", i );
      out = astFitsChan( NULL, NULL, " " );
      put_cards( out, map );
      if( i ) put_cards( out, "PC1_1   = 0.8\nPC1_2   = 0.6\n"
                              "PC2_1   = -0.6\nPC2_2   = 0.8\n" );
      fs = read_back( out );
      out = astFitsChan( NULL, NULL, " " );
      put_cards( out, map );
      for( j = 0; j < 2; j++ ) {
         put_cards( out, "PC1_1   = 1.\nPC1_2   = 0.\nPC2_1   = 0.\n"
                         "PC2_2   = -1.\nPC2_2A  = -1.\n" );
      }
      check( what, write_to( out, fs, "FITS-WCS" ), 1, 0.0 );
      out = through_text( out );
      for( j = 0; j < 4; j++ ) {
         check( what, card_count( out, elements[ j ] ), 1, 0.0 );
      }
      check( what, card_count( out, "PC2_2A" ), 1, 0.0 );
      back = read_back( out );
      for( j = 0; j < 2; j++ ) {
         check( what, select_version( fs, j ? "A" : " " ), 1, 0.0 );
         check( what, select_version( back, j ? "A" : " " ), 1, 0.0 );
         check_maps( what, back, fs, TRIPTOL );
      }
   }
   check_error( "matrix", 0 );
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

/* The graphics attributes that were last set by a Plot, indexed by the GRF__
   constants. */
static double attribs[ 5 ];

static int record_attrib( AstKeyMap *grfcon, int attr, double value,
                          double *old_value, int prim ) {
   (void) grfcon;
   (void) prim;
   if( old_value ) *old_value = attribs[ attr ];
   if( value != AST__BAD ) attribs[ attr ] = value;
   return 1;
}

/* The ends of the straight lines drawn by a Plot, the colour and width of each,
   and whether it is the first position in a series of lines. */
#define MAXLINE 20000
static float lines[ MAXLINE ][ 2 ];
static double colours[ MAXLINE ];
static double widths[ MAXLINE ];
static int starts[ MAXLINE ];
static int nline = 0;

static int record_line( AstKeyMap *grfcon, int n, const float *x,
                        const float *y ) {
   int i;
   (void) grfcon;
   for( i = 0; i < n && nline < MAXLINE; i++, nline++ ) {
      lines[ nline ][ 0 ] = x[ i ];
      lines[ nline ][ 1 ] = y[ i ];
      colours[ nline ] = attribs[ GRF__COLOUR ];
      widths[ nline ] = attribs[ GRF__WIDTH ];
      starts[ nline ] = ( i == 0 );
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

/* The numbers drawn by a Plot, and where they are. */
#define MAXTEXT 200
static struct {
   double value;
   float x;
   float y;
} numbers[ MAXTEXT ];
static int nnumber = 0;

static int record_number( AstKeyMap *grfcon, const char *text, float x,
                          float y, const char *just, float upx, float upy ) {
   (void) grfcon;
   (void) just;
   (void) upx;
   (void) upy;
   if( nnumber < MAXTEXT ) {
      numbers[ nnumber ].value = atof( text );
      numbers[ nnumber ].x = x;
      numbers[ nnumber++ ].y = y;
   }
   return 1;
}

/* A map in which longitude increases to the left is drawn that way. */
static void test_plot_west( void ) {
   static const float gbox[ 4 ] = { 0.0, 0.0, 1.0, 1.0 };
   static const double pbox[ 4 ] = { 0.5, 0.5, 100.5, 100.5 };
   static const char *const labelling[ 2 ] = { "exterior", "interior" };
   AstFrameSet *fs;
   AstPlot *plot;
   char what[ 100 ];
   double step;
   int count[ 2 ];
   int i;
   int j;
   int k;
   int west;

   astBegin;
   for( i = 0; i < 2; i++ ) {
      for( west = 0; west < 2; west++ ) {
         snprintf( what, sizeof( what ), "astGrid, %s, %d", labelling[ i ],
                   west );
         fs = image( planet( "Mars", " " ), 0 );
         if( west ) astSet( fs, "LatType=Graphic" );
         plot = astPlot( fs, gbox, pbox, "Grid=1,Grf=1,NumLab(2)=0,TextLab=0,"
                         "DrawTitle=0,Labelling=%s", labelling[ i ] );
         astGrfSet( plot, "Line", (AstGrfFun) record_line );
         astGrfSet( plot, "Text", (AstGrfFun) record_number );
         nline = 0;
         nnumber = 0;
         astGrid( plot );
         check_error( what, 0 );
         count[ west ] = nnumber;
         check( what, nline > 100 && nline < MAXLINE, 1, 0.0 );
         check( what, nnumber > 2 && nnumber < MAXTEXT, 1, 0.0 );
         for( j = 0; j < nnumber; j++ ) {
            check( what, numbers[ j ].value >= 0.0 &&
                         numbers[ j ].value < 360.0, 1, 0.0 );
            for( k = 0; k < nnumber; k++ ) {
               step = remainder( numbers[ k ].value - numbers[ j ].value,
                                 360.0 );
               if( step > 0.1 ) {
                  check( what, numbers[ k ].x > numbers[ j ].x, !west, 0.0 );
               }
            }
         }
      }
      check( labelling[ i ], count[ 1 ], count[ 0 ], 1.0 );
   }
   astEnd;
}

/* The other classes that hold a Frame, given the one that is read from a
   header. */
static void test_other_classes( void ) {
   static const char *const disc =
      "NAXIS   = 2\nCTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\n"
      "CUNIT1  = 'arcsec'\nCUNIT2  = 'arcsec'\nCRPIX1  = 50.5\n"
      "CRPIX2  = 50.5\nCRVAL1  = 0.0\nCRVAL2  = 0.0\nCDELT1  = 24.0\n"
      "CDELT2  = 24.0\n" DATE_CARD;
   static const float gbox[ 4 ] = { 0.0, 0.0, 1.0, 1.0 };
   static const double pbox[ 4 ] = { 0.5, 0.5, 100.5, 100.5 };
   AstBodyFrame *bf;
   AstChannel *chan;
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstMapping *map;
   AstObject *obj;
   AstPlot *plot;
   AstRegion *far_reg;
   AstRegion *mapped;
   AstRegion *near_reg;
   AstRegion *reg;
   AstRegion *seen;
   AstSkyFrame *hpc;
   char what[ 100 ];
   double centre[ 2 ];
   double out[ 2 ];
   double pos[ 2 ];
   double r;
   double radius;
   double rmax;
   int i;
   int n;

   astBegin;
   fs = read_header( map_cards( "CR", "CAR", 180.0, 0.0, 1.0 ), DATE_CARD,
                     &fc );
   check( "map", fs && astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ), 1,
          0.0 );
   if( !fs || !astIsABodyFrame( astGetFrame( fs, AST__CURRENT ) ) ) {
      astEnd;
      return;
   }
   bf = astGetFrame( fs, AST__CURRENT );

/* A Circle contains its centre, and not a point outside it. */
   centre[ 0 ] = CARR( 0 )*D2R;
   centre[ 1 ] = LAT( 0 )*D2R;
   radius = 5.0*D2R;
   reg = (AstRegion *) astCircle( bf, 1, centre, &radius, NULL, " " );
   astTranN( reg, 1, 2, 1, centre, 1, 2, 1, out );
   check( "Circle", out[ 0 ] != AST__BAD, 1, 0.0 );
   pos[ 0 ] = centre[ 0 ];
   pos[ 1 ] = centre[ 1 ] + 5.1*D2R;
   astTranN( reg, 1, 2, 1, pos, 1, 2, 1, out );
   check( "Circle", out[ 0 ] == AST__BAD, 1, 0.0 );

/* The Channels that can hold it, and those that cannot. */
   for( i = 0; i < 2; i++ ) {
      chan = new_channel( i );
      check( "Channel", astWrite( chan, reg ), 1, 0.0 );
      channel_next = channel_text;
      obj = astRead( chan );
      check( "Channel", obj && astEqual( obj, reg ), 1, 0.0 );
      chan = new_channel( i );
      check( "Channel", astWrite( chan, fs ), 1, 0.0 );
      channel_next = channel_text;
      obj = astRead( chan );
      check( "Channel", obj && astEqual( obj, fs ), 1, 0.0 );
   }
   chan = (AstChannel *) astYamlChan( NULL, put_line, "YamlEncoding=ASDF" );
   n = astWrite( chan, bf );
   if( astStatus == AST__NOYAML ) astClearStatus;
   check( "YamlChan", n, 0, 0.0 );
   chan = (AstChannel *) astStcsChan( NULL, put_line, " " );
   check( "StcsChan", astWrite( chan, reg ), 0, 0.0 );
   check_error( "Channels", 0 );

/* A Circle on the sky, around the point that is seen there, covers a smaller
   part of the Sun. The reverse gives the same part of the sky. */
   hpc = sky_at( "HPC", "UseDefs=1" );
   map = convert( hpc, bf );
   pos[ 0 ] = tx[ 0 ]*D2R;
   pos[ 1 ] = ty[ 0 ]*D2R;
   r = 0.01*D2R;
   seen = (AstRegion *) astCircle( hpc, 1, pos, &r, NULL, " " );
   mapped = astMapRegion( seen, map, bf );
   check( "astMapRegion", mapped != NULL, 1, 0.0 );
   if( mapped ) {
      check_text( "astMapRegion", astGetC( mapped, "System" ), "FIXED" );
      astTranN( mapped, 1, 2, 1, centre, 1, 2, 1, out );
      check( "astMapRegion", out[ 0 ] != AST__BAD, 1, 0.0 );
      pos[ 0 ] = centre[ 0 ] + 4.0*D2R;
      pos[ 1 ] = centre[ 1 ];
      astTranN( mapped, 1, 2, 1, pos, 1, 2, 1, out );
      check( "astMapRegion", out[ 0 ] == AST__BAD, 1, 0.0 );
      check( "astOverlap", astOverlap( mapped, reg ), 2, 0.0 );
      check( "astOverlap", astOverlap( reg, mapped ), 3, 0.0 );
   }
   astInvert( map );
   mapped = astMapRegion( reg, map, hpc );
   check( "astMapRegion", mapped != NULL, 1, 0.0 );
   if( mapped ) {
      pos[ 0 ] = tx[ 0 ]*D2R;
      pos[ 1 ] = ty[ 0 ]*D2R;
      astTranN( mapped, 1, 2, 1, pos, 1, 2, 1, out );
      check( "astMapRegion", out[ 0 ] != AST__BAD, 1, 0.0 );
      pos[ 0 ] = 0.0;
      pos[ 1 ] = 0.0;
      astTranN( mapped, 1, 2, 1, pos, 1, 2, 1, out );
      check( "astMapRegion", out[ 0 ] == AST__BAD, 1, 0.0 );
   }

/* Two Circles on the Sun. */
   pos[ 0 ] = centre[ 0 ];
   pos[ 1 ] = centre[ 1 ] + 8.0*D2R;
   near_reg = (AstRegion *) astCircle( bf, 1, pos, &radius, NULL, " " );
   pos[ 1 ] = centre[ 1 ] + 12.0*D2R;
   far_reg = (AstRegion *) astCircle( bf, 1, pos, &radius, NULL, " " );
   check( "astOverlap", astOverlap( reg, near_reg ), 4, 0.0 );
   check( "astOverlap", astOverlap( reg, far_reg ), 1, 0.0 );
   check_error( "Regions", 0 );

/* A grid of positions on the Sun, drawn over an image. It lies within the
   disc, which has a radius of 964.4 arcseconds as seen from the Earth (from
   sunpy), and reaches its edge. */
   for( i = 0; i < 4; i++ ) {
      snprintf( what, sizeof( what ), "astGrid, %s", cases[ i ].obs );
      fs = read_header( disc, observer_cards[ i ], &fc );
      if( fs ) fs = astFindFrame( fs, astBodyFrame( " " ), " " );
      check( what, fs != NULL, 1, 0.0 );
      if( !fs ) continue;
      check_text( what, astGetC( fs, "System" ), "FIXED" );
      plot = astPlot( fs, gbox, pbox, "Grid=1,Grf=1" );
      set_all( (AstObject *) plot, "Border=0,NumLab=0,TextLab=0,DrawTitle=0,"
                                   "MajTickLen=0,MinTickLen=0" );
      astGrfSet( plot, "Line", (AstGrfFun) record_line );
      nline = 0;
      astGrid( plot );
      check_error( what, 0 );
      check( what, nline > 100 && nline < MAXLINE, 1, 0.0 );
      rmax = 0.0;
      for( n = 0; n < nline; n++ ) {
         r = 2400.0*hypot( lines[ n ][ 0 ] - 0.5, lines[ n ][ 1 ] - 0.5 );
         if( r > rmax ) rmax = r;
      }
      if( i == 0 ) check( what, rmax, 964.4, 15.0 );
      plot = astPlot( fs, gbox, pbox, "Grid=1" );
      astGrid( plot );
      check_error( what, 0 );
   }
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
   static const char *const items[] = {
      "BodyCd", "LatTyp", "LonDir", "RadA", "RadB", "RadC"
   };
   AstBodyFrame *bf;
   char *dump;
   int i;
   int j;

   astBegin;
   bf = body( "STONYHURST", "Body=Sun,AlignSystem=STONYHURST" );
   astSet( bf, "SkyRefIs=Ignored" );
   check_load( bf, "Body = \"Sun\"", "Body = \" sun \"", 0 );
   check_load( bf, "Body = \"Sun\"", "Body = \" \"", AST__BADIN );
   check_load( bf, "System = \"STONYHURST\"", "System = \"ICRS\"",
               AST__ATTIN );
   check_load( bf, "AlSys = \"STONYHURST\"", "AlSys = \"ICRS\"",
               AST__ATTIN );
   check_load( bf, "SRefIs = \"Ignored\"", "SRefIs = \"Origin\"",
               AST__ATTIN );

/* The values that describe the shape and the conventions of a body. */
   bf = planet( "Mars", "BodyCode=AA,LatType=Graphic,LonDir=East,"
                "RadiusA=3400000,RadiusB=3400001,RadiusC=3300000" );
   check_load( bf, "LatTyp = \"Graphic\"", "LatTyp = \" graphic\"", 0 );
   check_load( bf, "LatTyp = \"Graphic\"", "LatTyp = \"Geodetic\"",
               AST__BADIN );
   check_load( bf, "LonDir = \"East\"", "LonDir = \"\"", AST__BADIN );
   check_load( bf, "BodyCd = \"AA\"", "BodyCd = \"aa\"", 0 );
   check_load( bf, "BodyCd = \"AA\"", "BodyCd = \"AAA\"", AST__BADIN );
   check_load( bf, "RadA = 3400000", "RadA = 0", AST__BADIN );
   check_load( bf, "RadB = 3400001", "RadB = -3400001", AST__BADIN );
   check_load( bf, "RadC = 3300000", "RadC = 3.3E300", AST__BADIN );
   check_load( bf, "Body = \"Mars\"", "Body = \"mars\"", 0 );

/* The Sun cannot have radii of its own. */
   check_load( bf, "Body = \"Mars\"", "Body = \"Sun\"", AST__BADIN );

/* A dump only has items for the values that have been set. */
   for( i = 0; i < 2; i++ ) {
      bf = astBodyFrame( i ? "Body=Sun" : " " );
      dump = astToString( bf );
      for( j = 0; j < (int)( sizeof( items )/sizeof( items[ 0 ] ) ); j++ ) {
         check( items[ j ], holds( dump, items[ j ] ), 0, 0.0 );
      }
      check( "Body", holds( dump, "Body = " ), i, 0.0 );
      dump = astFree( dump );
   }
   check_error( "items", 0 );
   astEnd;
}

/* The largest distance, in pixels of a 1024 by 1024 image that fills the
   plotting area, between the lines drawn by a Plot and the edges of a Polygon
   on the Sun. The FrameSet has the pixel coordinates of the image and the
   coordinates in which the corners are given. */
static double outline_error( AstFrameSet *fs, const double corners[ 2 ][ 4 ] ) {
   static double edge[ 4004 ][ 2 ];
   AstFrame *frm = astGetFrame( fs, AST__CURRENT );
   double a[ 2 ];
   double b[ 2 ];
   double best;
   double d;
   double pos[ 2 ];
   double worst = 0.0;
   int i;
   int j;

   for( i = 0; i < 4; i++ ) {
      a[ 0 ] = corners[ 0 ][ i ];
      a[ 1 ] = corners[ 1 ][ i ];
      b[ 0 ] = corners[ 0 ][ ( i + 1 )%4 ];
      b[ 1 ] = corners[ 1 ][ ( i + 1 )%4 ];
      for( j = 0; j <= 1000; j++ ) {
         astOffset( frm, a, b, astDistance( frm, a, b )*j/1000.0, pos );
         astTranN( fs, 1, 2, 1, pos, 0, 2, 1, edge[ 1001*i + j ] );
      }
   }
   for( i = 0; i < nline; i++ ) {
      best = DBL_MAX;
      for( j = 0; j < 4004; j++ ) {
         d = hypot( 0.5 + 1024.0*lines[ i ][ 0 ] - edge[ j ][ 0 ],
                    0.5 + 1024.0*lines[ i ][ 1 ] - edge[ j ][ 1 ] );
         if( d < best ) best = d;
      }
      if( best > worst ) worst = best;
   }
   return worst;
}

/* The distance in pixels from a position to the nearest line drawn by a Plot,
   for a square image that fills the plotting area. */
static double line_distance( double npix, double x, double y ) {
   double dx;
   double dy;
   double length;
   double result = DBL_MAX;
   double t;
   int i;

   x = ( x - 0.5 )/npix;
   y = ( y - 0.5 )/npix;
   for( i = 1; i < nline; i++ ) {
      if( starts[ i ] ) continue;
      dx = lines[ i ][ 0 ] - lines[ i - 1 ][ 0 ];
      dy = lines[ i ][ 1 ] - lines[ i - 1 ][ 1 ];
      length = dx*dx + dy*dy;
      t = 0.0;
      if( length > 0.0 ) t = ( ( x - lines[ i - 1 ][ 0 ] )*dx +
                               ( y - lines[ i - 1 ][ 1 ] )*dy )/length;
      t = fmax( 0.0, fmin( 1.0, t ) );
      result = fmin( result, hypot( lines[ i - 1 ][ 0 ] + t*dx - x,
                                    lines[ i - 1 ][ 1 ] + t*dy - y ) );
   }
   return npix*result;
}

/* Check the lines drawn by a Plot on a globe at the centre of a square image
   that fills the plotting area. The edge of the globe should be drawn, and a
   line at every 30 degrees of longitude and latitude, but no others. The
   FrameSet converts pixel coordinates to longitude and latitude, and the radius
   of the globe is in pixels. The tolerance on a position is smaller than the
   errors that the default value of Tol gives. */
static void check_globe( const char *what, AstFrameSet *fs, double npix,
                         double radius ) {
   double centre = 0.5*( npix + 1.0 );
   double edge = 0.0;
   double extra = 0.0;
   double lat;
   double lon;
   double missing = 0.0;
   double r;
   double rmax = 0.0;
   double tol = npix/2000.0;
   double x;
   double y;
   int i;
   int j;
   int nseen = 0;

   check( what, nline > 100 && nline < MAXLINE, 1, 0.0 );
   for( i = 0; i < 360; i += 5 ) {
      edge = fmax( edge, line_distance( npix, centre + radius*cos( i*D2R ),
                                        centre + radius*sin( i*D2R ) ) );
   }

/* Positions on the lines that should be drawn. Those on the far side have no
   pixel coordinates. */
   for( i = 0; i < 360; i += 10 ) {
      for( j = -80; j <= 80; j += 10 ) {
         if( i % 30 && j % 30 ) continue;
         lon = i*D2R;
         lat = j*D2R;
         astTran2( fs, 1, &lon, &lat, 0, &x, &y );
         if( x == AST__BAD || y == AST__BAD ) continue;
         missing = fmax( missing, line_distance( npix, x, y ) );
         nseen++;
      }
   }

/* The lines that are drawn. Tick marks reach a little way from them, which is
   a larger angle near the edge. */
   for( i = 0; i < nline; i++ ) {
      x = 0.5 + npix*lines[ i ][ 0 ];
      y = 0.5 + npix*lines[ i ][ 1 ];
      r = hypot( x - centre, y - centre );
      rmax = fmax( rmax, r );
      if( r > 0.9*radius ) continue;
      astTran2( fs, 1, &x, &y, 1, &lon, &lat );
      extra = fmax( extra,
                    fmin( fabs( remainder( lon/D2R, 30.0 ) )*cos( lat ),
                          fabs( remainder( lat/D2R, 30.0 ) ) ) );
   }
   check( what, edge, 0.0, tol );
   check( what, rmax, radius, tol );
   check( what, nseen > 100, 1, 0.0 );
   check( what, missing, 0.0, tol );
   check( what, extra, 0.0, 3.0 );
}

/* Check the colour and the width of all lines drawn by a Plot. */
static void check_style( const char *what, double colour, double width ) {
   int i;
   int nbad = 0;

   for( i = 0; i < nline; i++ ) {
      if( colours[ i ] != colour || widths[ i ] != width ) nbad++;
   }
   check( what, nbad, 0, 0.0 );
}

/* The C examples in the section of SUN/210 on solar and planetary coordinate
   systems that use a BodyFrame. The statements between each pair of lines
   below are those of the manual, so change both together. */
static void test_manual( void ) {
   static const char *const image_cards =
      "NAXIS   = 2\nNAXIS1  = 1024\nNAXIS2  = 1024\n"
      "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\nCUNIT1  = 'arcsec'\n"
      "CUNIT2  = 'arcsec'\nCRPIX1  = 512.5\nCRPIX2  = 512.5\n"
      "CRVAL1  = 0.0\nCRVAL2  = 0.0\nCDELT1  = 3.75\nCDELT2  = 3.75\n"
      "DATE-AVG= '2022-10-24T19:47:33'\n";
   static const char *const cube_cards =
      "CTYPE1  = 'HPLT-TAN'\nCTYPE2  = 'AWAV'\nCTYPE3  = 'HPLN-TAN'\n"
      "CUNIT1  = 'arcsec'\nCUNIT2  = 'nm'\nCUNIT3  = 'arcsec'\n"
      "CRPIX1  = 512.5\nCRPIX2  = 20.0\nCRPIX3  = 512.5\n"
      "CRVAL1  = 0.0\nCRVAL2  = 630.0\nCRVAL3  = 0.0\n"
      "CDELT1  = 3.75\nCDELT2  = 0.01\nCDELT3  = 3.75\n"
      "DATE-AVG= '2022-10-24T19:47:33'\n";
   static const char *const solar_map =
      "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
      "CTYPE1  = 'CRLN-CAR'\nCTYPE2  = 'CRLT-CAR'\nCUNIT1  = 'deg'\n"
      "CUNIT2  = 'deg'\nCRPIX1  = 180.5\nCRPIX2  = 90.5\nCRVAL1  = 180.0\n"
      "CRVAL2  = 0.0\nCDELT1  = 1.0\nCDELT2  = 1.0\n";
   static const char *const mars_map =
      "NAXIS   = 2\nNAXIS1  = 1440\nNAXIS2  = 720\n"
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\nCUNIT1  = 'deg'\n"
      "CUNIT2  = 'deg'\nCRPIX1  = 720.5\nCRPIX2  = 360.5\n"
      "CRVAL1  = 180.0\nCRVAL2  = 0.0\nCDELT1  = -0.25\nCDELT2  = 0.25\n"
      "WCSNAME = 'Mars planetographic, positive west'\n"
      "A_RADIUS= 3396190.0\nB_RADIUS= 3396190.0\nC_RADIUS= 3376200.0\n";
   static const char *const centric_map =
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\n"
      "CRPIX1  = 360.5\nCRPIX2  = 180.5\nCRVAL1  = 180.0\nCRVAL2  = 0.0\n"
      "CDELT1  = 0.5\nCDELT2  = 0.5\n"
      "WCSNAME = 'Mars bodycentric, positive east'\n";
   static const char *const moon_map =
      "CTYPE1  = 'SELN-CAR'\nCTYPE2  = 'SELT-CAR'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\nCRVAL1  = 0.0\nCRVAL2  = 0.0\n"
      "CDELT1  = 0.25\nCDELT2  = 0.25\n";
   static const char *const globe_cards[ 8 ] = {
      "NAXIS1  = 480", "NAXIS2  = 480", "CTYPE1  = 'MALN-SIN'",
      "CTYPE2  = 'MALT-SIN'", "CRPIX1  = 240.5", "CRPIX2  = 240.5",
      "CRVAL1  = 135.0", "CRVAL2  = 25.0"
   };
   static const char *const nameless_map =
      "NAXIS   = 2\nNAXIS1  = 1440\nNAXIS2  = 720\n"
      "CTYPE1  = 'MALN-CAR'\nCTYPE2  = 'MALT-CAR'\n"
      "CRPIX1  = 720.5\nCRPIX2  = 360.5\n"
      "CRVAL1  = 180.0\nCRVAL2  = 0.0\nCDELT1  = -0.25\nCDELT2  = 0.25\n";
   static const char *const sine_map =
      "NAXIS   = 2\nCTYPE1  = 'CRLN-CEA'\nCTYPE2  = 'CRLT-CEA'\n"
      "CUNIT1  = 'Degree'\nCUNIT2  = 'Sine Latitude'\nCRPIX1  = 360.4\n"
      "CRPIX2  = 180.5\nCRVAL1  = 795420.0\nCRVAL2  = 0.0\n"
      "CDELT1  = -0.5\nCDELT2  = 0.005556\n";

/* The descriptions of the synoptic maps from GONG. The step in latitude has
   been multiplied by 180/pi. */
   static const char *const rotation_map =
      "NAXIS   = 2\nNAXIS1  = 360\nNAXIS2  = 180\n"
      "CTYPE1  = 'CRLN-CEA'\nCTYPE2  = 'CRLT-CEA'\nCRPIX1  = 180.5\n"
      "CRPIX2  = 90.5\nCRVAL1  = 130\nCRVAL2  = 0.0\nPV2_1   = 1.0\n"
      "CDELT1  = 1.0\nCDELT2  = 0.636619135747809\n";
   static const char *const rotation_alternate =
      "WCSNAMEA= 'Rotations'\nCTYPE1A = 'CRN-CEA'\nCTYPE2A = 'CRLT-CEA'\n"
      "CRPIX1A = 180.5\nCRPIX2A = 90.5\nCRVAL1A = 2275.638889\n"
      "CRVAL2A = 0.0\nPV2_1A  = 1.0\nCDELT1A = -0.00277777777778\n"
      "CDELT2A = 0.0111111\n";
   static const float gbox[ 4 ] = { 0.0, 0.0, 1.0, 1.0 };
   static const double pixel[ 3 ] = { 392.5, 30.0, 592.5 };
   static const double image_pbox[ 4 ] = { 0.5, 0.5, 1024.5, 1024.5 };
   static const double globe_pbox[ 4 ] = { 0.5, 0.5, 480.5, 480.5 };
   AstBodyFrame *bodyframe;
   AstBodyFrame *carr, *ston;
   AstCmpFrame *carrspec;
   AstFitsChan *fc;
   AstFrame *frame;
   AstFrame *used;
   AstFrameSet *carrinfo;
   AstFrameSet *carrinfo1, *carrinfo2, *cvt;
   AstFrameSet *cubeinfo;
   AstFrameSet *mapinfo;
   AstFrameSet *mapinfo1, *mapinfo2;
   AstFrameSet *wcsinfo;
   AstFrameSet *wcsinfo1;
   AstFrameSet *wcsinfo2;
   AstPlot *plot, *skyplot;
   AstPolygon *region;
   AstRegion *outline;
   char keyword[ 7 ];
   const char *text;
   const char *xtext, *ytext;
   const double *pbox;
   double lat, lon, lat1, lon1;
   double x, y, xw, yw;
   double x1, y1, x2, y2;
   double pos[ 3 ];
   int i;

   astBegin;

/* Create a BodyFrame. The manual gives an empty string, but gcc issues a
   warning for that. */
   bodyframe = astBodyFrame( " " );
   check_text( "manual", astGetC( bodyframe, "System" ), "FIXED" );

/* Convert between the two systems. */
   text = "";
/* ---- */
   carr = astBodyFrame( "System=CARRINGTON, Epoch=MJD 59876.825488,"
                        "ObsX=9.2071722E10, ObsY=1.6157120E10, ObsZ=1.423178E9" );
   ston = astCopy( carr );
   astSet( ston, "System=STONYHURST" );
   cvt = astConvert( carr, ston, "" );

/* Read the position, which gives axis values in radians, and transform it. */
   astUnformat( carr, 1, "173.2", &lon );
   astUnformat( carr, 2, "-13.5", &lat );
   astTran2( cvt, 1, &lon, &lat, 1, &lon1, &lat1 );
   text = astFormat( ston, 1, lon1 );
/* ---- */
   check_text( "manual", text, "-10.2705" );
   check( "manual", lon1/D2R,
          173.2 + cases[ 1 ].ston[ 0 ][ 0 ] - cases[ 1 ].carr[ 0 ][ 0 ],
          1.0E-5 );
   check( "manual", lat1/D2R, -13.5, 1.0E-9 );

/* Find the position on the Sun that is seen in a pixel. */
   wcsinfo = read_header( image_cards, observer_cards[ 1 ], &fc );
   xtext = "";
   ytext = "";
/* ---- */
/* Find the conversion from pixels to Carrington coordinates. */
   carrinfo = astFindFrame( wcsinfo, astBodyFrame( "System=CARRINGTON" ), "" );

/* Find the position on the Sun that is seen in a pixel. */
   if( carrinfo != AST__NULL ) {
      x = 592.5;
      y = 392.5;
      astTran2( carrinfo, 1, &x, &y, 1, &xw, &yw );
      xtext = astFormat( carrinfo, 1, xw );
      ytext = astFormat( carrinfo, 2, yw );
   }
/* ---- */
   check_text( "manual", xtext, "173.1841" );
   check_text( "manual", ytext, "-13.4973" );
   if( !carrinfo ) {
      check( "manual", 0, 1, 0.0 );
      astEnd;
      return;
   }
   check( "manual", xw/D2R, cases[ 1 ].carr[ 0 ][ 0 ], 1.0E-4 );
   check( "manual", yw/D2R, cases[ 1 ].carr[ 0 ][ 1 ], 1.0E-4 );

/* Draw axes and a grid over the image. The lines of the grid are saved. The
   angular radius of the disc follows from the radius of the Sun and the distance
   of the observer. */
   pbox = image_pbox;
/* ---- */
/* Label the edges of the image with helioprojective coordinates. */
   skyplot = astPlot( wcsinfo, gbox, pbox, "Title=The Sun on 2022 October 24" );
   astGrid( skyplot );

/* Draw a grid of Carrington longitude and latitude over the image. */
   plot = astPlot( carrinfo, gbox, pbox, "Grid=1, Border=1, Gap=0.5236,"
                   "DrawTitle=0, Tol=0.003, Colour=2" );
/* ---- */
   astSet( plot, "Grf=1" );
   astGrfSet( plot, "Attr", (AstGrfFun) record_attrib );
   astGrfSet( plot, "Line", (AstGrfFun) record_line );
   nline = 0;
/* ---- */
   astGrid( plot );
/* ---- */
   check_error( "manual", 0 );
   check_text( "manual", astGetC( skyplot, "System" ), "HPC" );
   check_text( "manual", astGetC( skyplot, "Title" ),
               "The Sun on 2022 October 24" );
   check_text( "manual", astGetC( plot, "System" ), "FIXED" );
   check( "manual", astTest( wcsinfo, "Title" ), 0, 0.0 );
   check_globe( "manual, Sun", carrinfo, 1024.0,
                tan( asin( 6.957E8/9.3489464E10 ) )/D2R*3600.0/3.75 );
   check_style( "manual, Sun", 2.0, 0.0 );

/* Draw the outline of a region of the surface over the image. Every point of it
   should be on an edge of the region, which is not so if only the corners are
   converted. */
   nline = 0;
   {
/* ---- */
/* The Carrington coordinates of the corners, in radians. */
      const double corners[ 2 ][ 4 ] = {
         { 2.30, 2.30, 2.80, 2.80 }, { 0.40, 0.70, 0.70, 0.40 }
      };

/* Create the region, and convert it to the pixel coordinates of the image. */
      region = astPolygon( astGetFrame( carrinfo, AST__CURRENT ), 4, 4,
                           (const double *) corners, NULL, "SimpVertices=0" );
      outline = astMapRegion( region,
                              astGetMapping( carrinfo, AST__CURRENT, AST__BASE ),
                              astGetFrame( carrinfo, AST__BASE ) );

/* Draw the outline. Frame 2 in the Plot has the pixel coordinates. */
      astAddFrame( plot, 2, astUnitMap( 2, " " ), outline );
      astSet( plot, "Colour(border)=3, Width(border)=2" );
      astBorder( plot );
/* ---- */
      check( "manual", nline > 100, 1, 0.0 );
      check( "manual", outline_error( carrinfo, corners ), 0.0, 0.5 );
      check_style( "manual, outline", 3.0, 2.0 );

      astClear( region, "SimpVertices" );
      outline = astMapRegion( region,
                              astGetMapping( carrinfo, AST__CURRENT, AST__BASE ),
                              astGetFrame( carrinfo, AST__BASE ) );
      plot = astPlot( carrinfo, gbox, pbox, "Grf=1" );
      astGrfSet( plot, "Line", (AstGrfFun) record_line );
      nline = 0;
      astAddFrame( plot, 2, astUnitMap( 2, " " ), outline );
      astBorder( plot );
      check( "manual", outline_error( carrinfo, corners ), 4.5, 0.1 );
   }
   check_error( "manual", 0 );

/* Then change the same calibration to Stonyhurst coordinates. */
/* ---- */
   astSet( carrinfo, "System=STONYHURST" );
/* ---- */
   astTran2( carrinfo, 1, &x, &y, 1, &xw, &yw );
   check_text( "manual", astFormat( carrinfo, 1, xw ), "-10.2864" );
   check( "manual", xw/D2R, cases[ 1 ].ston[ 0 ][ 0 ], 1.0E-4 );

/* Find the same position in a cube. The manual gives empty strings, but gcc
   issues a warning for them. */
   cubeinfo = read_header( cube_cards, observer_cards[ 1 ], &fc );
   check( "manual", astFindFrame( cubeinfo,
                                  astBodyFrame( "System=CARRINGTON" ),
                                  "" ) == NULL, 1, 0.0 );
   pos[ 0 ] = AST__BAD;
   pos[ 1 ] = AST__BAD;
/* ---- */
/* Find the Carrington longitude and latitude of a pixel in the cube. */
   carr = astBodyFrame( "System=CARRINGTON, MaxAxes=3" );
   carrinfo = astFindFrame( cubeinfo, carr, "" );
   if( carrinfo != AST__NULL ) {
      astTranN( carrinfo, 1, 3, 1, pixel, 1, 2, 1, pos );
   }
/* ---- */
   check( "manual", pos[ 0 ]/D2R, cases[ 1 ].carr[ 0 ][ 0 ], 1.0E-4 );
   check( "manual", pos[ 1 ]/D2R, cases[ 1 ].carr[ 0 ][ 1 ], 1.0E-4 );
   pos[ 0 ] = AST__BAD;
   pos[ 1 ] = AST__BAD;
   pos[ 2 ] = AST__BAD;
/* ---- */
/* Find the Carrington longitude and latitude, and the wavelength. */
   carr = astBodyFrame( "System=CARRINGTON" );
   carrspec = astCmpFrame( carr, astSpecFrame( " " ), " " );
   carrinfo = astFindFrame( cubeinfo, carrspec, "" );
   if( carrinfo != AST__NULL ) {
      astTranN( carrinfo, 1, 3, 1, pixel, 1, 3, 1, pos );
   }
/* ---- */
   check( "manual", pos[ 0 ]/D2R, cases[ 1 ].carr[ 0 ][ 0 ], 1.0E-4 );
   check( "manual", pos[ 1 ]/D2R, cases[ 1 ].carr[ 0 ][ 1 ], 1.0E-4 );
   check( "manual", pos[ 2 ], 630.1, 1.0E-9 );
   if( carrinfo ) {
      check_text( "manual", astGetC( carrinfo, "System(3)" ), "AWAV" );
      check_text( "manual", astGetC( carrinfo, "Unit(3)" ), "nm" );
   }

/* The pixels of an image are not evenly spaced in these coordinates. */
   fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   put_cards( fc, "NAXIS1  = 1024\nNAXIS2  = 100\nNAXIS3  = 1024\n" );
   if( carrinfo ) check( "manual", astWrite( fc, carrinfo ), 0, 0.0 );

/* Find where a feature appears in an image that was taken from the Earth. The
   expected offset, in arcseconds, was computed with sunpy. */
   wcsinfo1 = read_header( image_cards, observer_cards[ 1 ], &fc );
   wcsinfo2 = read_header( image_cards, "", &fc );
   x1 = 592.5;
   y1 = 392.5;
   x2 = AST__BAD;
   y2 = AST__BAD;
/* ---- */
/* Find the Carrington coordinates of each image. */
   carr = astBodyFrame( "System=CARRINGTON" );
   carrinfo1 = astFindFrame( wcsinfo1, carr, "" );
   carrinfo2 = astFindFrame( wcsinfo2, carr, "" );
   if( carrinfo1 != AST__NULL && carrinfo2 != AST__NULL ) {

/* Make the pixel coordinates of each image current. */
      astInvert( carrinfo1 );
      astInvert( carrinfo2 );

/* Align the images on the surface of the Sun, and transform a position. */
      cvt = astConvert( carrinfo1, carrinfo2, "BODY" );
      if( cvt != AST__NULL ) astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
   }
/* ---- */
   check( "manual", x2, 512.5 - 168.677/3.75, 0.01 );
   check( "manual", y2, 512.5 - 307.424/3.75, 0.01 );

/* Align the image that was used above with a map of the whole Sun. Then try a
   map of Mars, for which the pixels are matched. */
   for( i = 0; i < 2; i++ ) {
      wcsinfo = read_header( image_cards, observer_cards[ 1 ], &fc );
      mapinfo = read_header( i ? mars_map : solar_map, "", &fc );
      x2 = AST__BAD;
      y2 = AST__BAD;
/* ---- */
/* Make the pixel coordinates of the image and of the map current. */
      astInvert( wcsinfo );
      astInvert( mapinfo );

/* Align the image with the map. */
      cvt = astConvert( wcsinfo, mapinfo, "" );

/* Check that they were aligned on the Sun, and transform a position. */
      used = astGetFrame( mapinfo, AST__BASE );
      if( cvt != AST__NULL && !strcmp( astGetC( used, "Domain" ), "BODY" ) ) {
         astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
      }
/* ---- */
      if( i == 0 ) {
         check( "manual", x2, cases[ 1 ].carr[ 0 ][ 0 ] + 0.5, 1.0E-4 );
         check( "manual", y2, cases[ 1 ].carr[ 0 ][ 1 ] + 90.5, 1.0E-4 );

/* Inverting them again restores both calibrations. */
         astInvert( wcsinfo );
         astInvert( mapinfo );
         check_text( "manual", astGetC( wcsinfo, "System" ), "HPC" );
         check_text( "manual", astGetC( mapinfo, "System" ), "FIXED" );
      } else {
         check( "manual", x2 == AST__BAD, 1, 0.0 );
         check_text( "manual", astGetC( used, "Domain" ), "GRID" );
         check( "manual", cvt != NULL, 1, 0.0 );
         if( cvt ) astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
         check( "manual", x2, x1, 1.0E-9 );
         check( "manual", y2, y1, 1.0E-9 );
      }
   }

/* A map of Mars. The planetocentric latitude was computed from the radii. */
   mapinfo = read_header( mars_map, "", &fc );
   check( "manual", astWarnings( fc ) == NULL, 1, 0.0 );
   check_text( "manual", astGetC( mapinfo, "Body" ), "Mars" );
   check_text( "manual", astGetC( mapinfo, "LatType" ), "Graphic" );
   check_text( "manual", astGetC( mapinfo, "LonDir" ), "West" );
/* ---- */
/* Find the planetographic coordinates of the pixel. */
   x = 905.5;
   y = 436.5;
   astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
   xtext = astFormat( mapinfo, 1, xw );
   ytext = astFormat( mapinfo, 2, yw );
/* ---- */
   check_text( "manual", xtext, "133.7500" );
   check_text( "manual", ytext, "19.0000" );
/* ---- */
/* Change the calibration to planetocentric coordinates, and transform the
   pixel again. */
   astSet( mapinfo, "LatType=Centric, LonDir=East" );
   astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
   xtext = astFormat( mapinfo, 1, xw );
   ytext = astFormat( mapinfo, 2, yw );
/* ---- */
   check_text( "manual", xtext, "-133.7500" );
   check_text( "manual", ytext, "18.7927" );
   check( "manual", yw/D2R, 18.792726319864542, 1.0E-9 );

/* The steps in planetocentric latitude are not equal, so the map cannot be
   written with that type of latitude, whether or not its size is known. */
   fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   check( "manual", astWrite( fc, mapinfo ), 0, 0.0 );
   put_cards( fc, "NAXIS1  = 1440\nNAXIS2  = 720\n" );
   check( "manual", astWrite( fc, mapinfo ), 0, 0.0 );
/* ---- */
   astSet( mapinfo, "LatType=Graphic, LonDir=West" );
/* ---- */
   check( "manual", astWrite( fc, mapinfo ), 1, 0.0 );
   check_text( "manual", card_text( fc, "WCSNAME" ),
               "Mars planetographic, positive west" );
   astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
   check_text( "manual", astFormat( mapinfo, 1, xw ), "133.7500" );
   check_text( "manual", astFormat( mapinfo, 2, yw ), "19.0000" );

/* Draw a grid on a map with another projection. The planet is a globe with a
   radius of one radian on the map, and has a title from the header. */
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, mars_map );
   for( i = 0; i < 8; i++ ) {
      snprintf( keyword, sizeof( keyword ), "%.6s", globe_cards[ i ] );
      astClear( fc, "Card" );
      check( keyword, astFindFits( fc, keyword, NULL, 0 ), 1, 0.0 );
      astPutFits( fc, globe_cards[ i ], 1 );
   }
   astClear( fc, "Card" );
   mapinfo = astRead( fc );
   pbox = globe_pbox;
/* ---- */
   plot = astPlot( mapinfo, gbox, pbox,
                   "Grid=1, Border=1, Gap=0.5236, Tol=0.003" );
/* ---- */
   astSet( plot, "Grf=1" );
   astGrfSet( plot, "Line", (AstGrfFun) record_line );
   nline = 0;
/* ---- */
   astGrid( plot );
/* ---- */
   check_error( "manual", 0 );
   check_text( "manual", astGetC( plot, "LonDir" ), "West" );
   check_text( "manual", astGetC( plot, "Title" ),
               "Mars planetographic, positive west" );
   check_globe( "manual, Mars", mapinfo, 480.0, 1.0/( 0.25*D2R ) );

/* Align two maps of Mars, for which the expected latitude was computed from the
   radii, and then maps of two bodies. The last map is aligned with the list of
   domains that the manual warns about. */
   for( i = 0; i < 3; i++ ) {
      mapinfo1 = read_header( mars_map, "", &fc );
      mapinfo2 = read_header( i == 1 ? moon_map : centric_map, "", &fc );
      x1 = 592.5;
      y1 = 392.5;
      x2 = AST__BAD;
      y2 = AST__BAD;
/* ---- */
/* Make the pixel coordinates of each map current. */
      astInvert( mapinfo1 );
      astInvert( mapinfo2 );

/* Align the maps on the surface of the body, and transform a position. */
      cvt = astConvert( mapinfo1, mapinfo2, "BODY" );
      if( cvt != AST__NULL ) astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
/* ---- */
      if( i == 1 ) {
         check( "manual", cvt == NULL, 1, 0.0 );
      } else {
         check( "manual", x2, 296.5, 1.0E-9 );
         check( "manual", y2,
                180.5 + 2.0*atan( pow( 3376.2/3396.19, 2 )*tan( 8.0*D2R ) )/D2R,
                1.0E-9 );
      }
      if( i == 2 ) {
         cvt = astConvert( mapinfo1, mapinfo2, "SKY,PIXEL,GRID" );
         check( "manual", cvt != NULL, 1, 0.0 );
         if( cvt ) astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
         check( "manual", x2, x1, 1.0E-9 );
         check( "manual", y2, y1, 1.0E-9 );
      }
   }

/* Without a name, the header does not give the direction of longitude. The
   first statements correct it, but the last changes the coordinates to another
   direction. */
   for( i = 0; i < 2; i++ ) {
      mapinfo = read_header( nameless_map, "", &fc );
      check( "manual", warnings_about( fc, "The header does not say whether "
             "longitudes on Mars increase to the east or to the west, which "
             "should be stated by keyword WCSNAME." ), 1, 0.0 );
      check_text( "manual", astGetC( mapinfo, "LonDir" ), "West" );
      if( i == 0 ) {
/* ---- */
         frame = astGetFrame( mapinfo, AST__CURRENT );
         astSet( frame, "LonDir=East" );
/* ---- */
      } else {
         astSet( mapinfo, "LonDir=East" );
      }
      astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
      check_text( "manual", astFormat( mapinfo, 1, xw ),
                  i ? "-133.7500" : "133.7500" );
      check_text( "manual", astGetC( mapinfo, "LonDir" ), "East" );
   }

/* The warning about a map from GDAL, and the correction of a map of a satellite
   that it describes as the Earth. The body cannot be changed in the FrameSet
   itself. */
   for( i = 0; i < 2; i++ ) {
      fc = gdal_header( "OBJECT  = 'Earth'\nCTYPE1  = 'EALN-CAR'\n"
                        "CTYPE2  = 'EALT-CAR'\nA_RADIUS= 2631200.\n"
                        "B_RADIUS= 2631200.\nC_RADIUS= 2631200.\n" );
      mapinfo = read_back( fc );
      check( "manual", warnings_about( fc, "The header seems to have been "
             "written by GDAL. The positions that GDAL writes are often wrong, "
             "for instance if the map is not centred on longitude zero and the "
             "equator, or if the body is not a sphere. Check them against "
             "features with known coordinates." ), 1, 0.0 );
      check_planet( "manual", mapinfo, "Earth", "EA", "Graphic", "East" );
      if( i == 0 ) {
/* ---- */
         frame = astGetFrame( mapinfo, AST__CURRENT );
         astSet( frame, "Body=Ganymede, LonDir=East" );
/* ---- */
         check_planet( "manual", mapinfo, "Ganymede", "ST", "Graphic", "East" );
         check_radii( "manual", mapinfo, 2631200.0, 2631200.0, 2631200.0 );
         pixel_position( mapinfo, 211.0, 131.0, pos );
         check( "manual", pos[ 0 ], 30.5, 1.0E-9 );
         check( "manual", pos[ 1 ], 40.5, 1.0E-9 );
      } else {
         astSet( mapinfo, "Body=Ganymede" );
         check( "manual", !astOK, 1, 0.0 );
         astClearStatus;
         check_text( "manual", astGetC( mapinfo, "Body" ), "Earth" );
      }
   }

/* The warning that the manual quotes for a map whose pixels are steps in the
   sine of the latitude, and the changes that it suggests to the header. */
   mapinfo = read_header( sine_map, "", &fc );
   check( "manual", mapinfo != NULL, 1, 0.0 );
   check( "manual", warnings_about( fc, "CUNIT2='Sine Latitude' is not an "
                                        "angle: degrees assumed" ), 1, 0.0 );
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, sine_map );
   astClear( fc, "Card" );
   check( "manual", astFindFits( fc, "CUNIT2", NULL, 0 ), 1, 0.0 );
   astSetFitsS( fc, "CUNIT2", "deg", NULL, 1 );
   check( "manual", astFindFits( fc, "CDELT1", NULL, 0 ), 1, 0.0 );
   astSetFitsF( fc, "CDELT1", 0.5, NULL, 1 );
   check( "manual", astFindFits( fc, "CDELT2", NULL, 0 ), 1, 0.0 );
   astSetFitsF( fc, "CDELT2", 0.005556/D2R, NULL, 1 );
   astClear( fc, "Card" );
   mapinfo = astRead( fc );
   check( "manual", mapinfo != NULL, 1, 0.0 );
   if( mapinfo ) {
      x = 350.4;
      y = 180.5 + 90.0;
      astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
      check( "manual", xw/D2R, 175.0, 1.0E-9 );
      check( "manual", sin( yw ), 90.0*0.005556, 1.0E-12 );
   }

/* A map with a second description that cannot be read, which can be ignored or
   removed. */
   for( i = 0; i < 3; i++ ) {
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, rotation_map );
      if( i < 2 ) put_cards( fc, rotation_alternate );
      if( i == 1 ) astSet( fc, "IgnoreBadAlt=1" );
      astClear( fc, "Card" );
      mapinfo = astRead( fc );
      check( "manual", mapinfo != NULL, i > 0, 0.0 );
      check( "manual", !astOK, i == 0, 0.0 );
      astClearStatus;
      errors[ 0 ] = '\0';
      if( !mapinfo ) continue;
      check( "manual", astWarnings( fc ) == NULL, 1, 0.0 );
      x = 300.0;
      y = 170.0;
      astTran2( mapinfo, 1, &x, &y, 1, &xw, &yw );
      check( "manual", remainder( xw/D2R - 249.5, 360.0 ), 0.0, 1.0E-9 );
      check( "manual", yw/D2R, 62.0470054, 1.0E-6 );
   }
   check_error( "manual", 0 );
   astEnd;
}

int main( void ) {
   astSetPutErr( save_error );
   test_class();
   test_status();
   test_bodies();
   test_conventions();
   test_radii();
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
   test_bounds();
   test_axnorm();
   test_swapped();
   test_limb();
   test_west();
   test_simpvertices();
   test_other_bodies();
   test_words();
   test_sky();
   test_frameset();
   test_unchanged();
   test_channels();
   test_moc();
   test_fits();
   test_fits_projections();
   test_fits_forms();
   test_fits_text();
   test_fits_odd();
   test_fits_alternate();
   test_fits_title();
   test_fits_equinox();
   test_fits_wide();
   test_fits_both();
   test_fits_changed();
   test_fits_offset();
   test_fits_rewrite();
   test_fits_encodings();
   test_fits_none();
   test_planet_names();
   test_planet_bodies();
   test_planet_radii();
   test_planet_observer();
   test_planet_projections();
   test_planet_forms();
   test_planet_changed();
   test_planet_titles();
   test_planet_rewrite();
   test_planet_repeated();
   test_planet_alternate();
   test_planet_odd();
   test_astropy();
   test_gdal();
   test_matrix_cards();
   test_refpos();
   test_plot();
   test_plot_west();
   test_other_classes();
   test_manual();
   test_load();
   check_error( "end", 0 );

   if( nfail ) {
      printf( "%d check(s) failed\n", nfail );
      return 1;
   }
   printf( "All BodyFrame tests passed\n" );
   return 0;
}
