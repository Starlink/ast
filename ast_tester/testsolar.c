/*
 *  Tests of the solar and planetary coordinate systems.
 */
#include "ast.h"
#include "solar_reference.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D2R ( AST__DPI/180.0 )

/* The number of checks that have failed. */
static int nfail = 0;

static void check( const char *what, double got, double want, double tol ) {
   if( !( fabs( got - want ) <= tol ) ) {
      printf( "%s: got %.17g, expected %.17g\n", what, got, want );
      nfail++;
   }
}

/* Check that an error with the given value has been reported, and clear it. */
static void check_error( const char *what, int code ) {
   int got = astStatus;
   astClearStatus;
   check( what, got, code, 0.0 );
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

/* The attributes that describe the Sun and an observer in space. */
static const struct {
   const char *name;           /* Attribute name */
   const char *key;            /* Name of the item in a dump */
   double def;                 /* Default value */
   double value;               /* A value other than the default */
} attr[] = {
   { "ObsX", "ObsX =", 0.0, -1.234567890123E11 },
   { "ObsY", "ObsY =", 0.0, 7.2E10 },
   { "ObsZ", "ObsZ =", 0.0, 1.02E9 },
   { "SunRadius", "SunRad =", 6.957E8, 6.96E8 }
};

static void test_observer_attribute( int i ) {
   AstFrameSet *fs;
   AstSkyFrame *copy;
   AstSkyFrame *loaded;
   AstSkyFrame *plain;
   AstSkyFrame *sf;
   char *dump;
   char text[ 100 ];
   const char *item;
   const char *name = attr[ i ].name;
   double tol = 1.0E-14*fabs( attr[ i ].value );
   int j;

   astBegin;
   plain = astSkyFrame( " " );
   sf = astSkyFrame( " " );

/* The default. */
   check( name, astGetD( sf, name ), attr[ i ].def, 0.0 );
   check( name, astTest( sf, name ), 0, 0.0 );
   dump = astToString( sf );
   check( name, dump && !strstr( dump, attr[ i ].key ), 1, 0.0 );
   dump = astFree( dump );

/* Setting and getting. A value read as text and set again is unchanged. */
   astSetD( sf, name, attr[ i ].value );
   check( name, astTest( sf, name ), 1, 0.0 );
   check( name, astGetD( sf, name ), attr[ i ].value, tol );
   snprintf( text, sizeof( text ), "%s", astGetC( sf, name ) );
   check( name, strtod( text, NULL ), attr[ i ].value, tol );
   copy = astSkyFrame( " " );
   astSetC( copy, name, text );
   item = astGetC( copy, name );
   check( name, item && !strcmp( item, text ), 1, 0.0 );

/* Alignment does not depend on the observer for celestial systems. */
   check( name, astEqual( sf, plain ), 1, 0.0 );
   check( name, astEqual( sf, copy ), 1, 0.0 );

/* Copying. */
   copy = astCopy( sf );
   check( name, astTest( copy, name ), 1, 0.0 );
   check( name, astGetD( copy, name ), attr[ i ].value, tol );

/* A native dump. */
   dump = astToString( sf );
   item = dump ? strstr( dump, attr[ i ].key ) : NULL;
   check( name, item != NULL, 1, 0.0 );
   if( item ) {
      check( name, strtod( item + strlen( attr[ i ].key ), NULL ),
             attr[ i ].value, tol );
   }
   loaded = astFromString( dump );
   check( name, astTest( loaded, name ), 1, 0.0 );
   check( name, astGetD( loaded, name ), attr[ i ].value, tol );
   dump = astFree( dump );

/* Overlaying on to a Frame that does not have the attribute, and leaving a
   value in place if the template does not have it. The template of
   astConvert is its second argument. The three attributes that give the
   position of the observer are only transferred together. */
   for( j = 0; i < 3 && j < 3; j++ ) {
      astSetD( sf, attr[ j ].name, attr[ j ].value );
   }
   fs = astConvert( plain, sf, "SKY" );
   check( name, astGetD( astGetFrame( fs, AST__CURRENT ), name ),
          attr[ i ].value, tol );
   fs = astFindFrame( sf, plain, " " );
   check( name, astGetD( astGetFrame( fs, AST__CURRENT ), name ),
          attr[ i ].value, tol );
   fs = astFindFrame( plain, sf, " " );
   check( name, astGetD( astGetFrame( fs, AST__CURRENT ), name ),
          attr[ i ].value, tol );

/* Clearing. */
   astClear( sf, name );
   check( name, astTest( sf, name ), 0, 0.0 );
   check( name, astGetD( sf, name ), attr[ i ].def, 0.0 );
   astEnd;
}

/* A value that is not allowed is rejected when it is set, and leaves the
   attribute unset. */
static void test_bad_setting( const char *name, const char *setting ) {
   AstSkyFrame *sf = astSkyFrame( " " );

   astSet( sf, "%s", setting );
   check_error( setting, AST__ATTIN );
   check( setting, astTest( sf, name ), 0, 0.0 );
   sf = astAnnul( sf );
}

/* The same for a value that is not a number, not finite or bad. */
static void test_bad_value( const char *name, double value ) {
   AstSkyFrame *sf = astSkyFrame( " " );

   astSetD( sf, name, value );
   check_error( name, AST__ATTIN );
   check( name, astTest( sf, name ), 0, 0.0 );
   sf = astAnnul( sf );
}

/* A value that is not allowed is rejected when it is loaded. */
static void test_bad_load( int i, const char *value ) {
   AstSkyFrame *loaded;
   AstSkyFrame *sf = astSkyFrame( " " );
   char *dump;
   char *item;
   char *text;
   const char *rest;

   astSetD( sf, attr[ i ].name, attr[ i ].value );
   dump = astToString( sf );
   item = dump ? strstr( dump, attr[ i ].key ) : NULL;
   if( item ) {
      item += strlen( attr[ i ].key );
      rest = strchr( item, '\n' );
      text = astMalloc( strlen( dump ) + strlen( value ) + 2 );
      if( astOK ) {
         sprintf( text, "%.*s %s%s", (int)( item - dump ), dump, value,
                  rest ? rest : "" );
         loaded = astFromString( text );
         check_error( attr[ i ].name, AST__BADIN );
         check( attr[ i ].name, loaded == NULL, 1, 0.0 );
      }
      text = astFree( text );
   } else {
      check( attr[ i ].name, 0, 1, 0.0 );
   }
   dump = astFree( dump );
   sf = astAnnul( sf );
}

static void test_observer_attributes( void ) {
   AstFrameSet *fs;
   AstSkyFrame *part;
   int i;

   for( i = 0; i < 4; i++ ) test_observer_attribute( i );

   test_bad_setting( "SunRadius", "SunRadius=-1" );
   test_bad_setting( "SunRadius", "SunRadius=0" );

   for( i = 0; i < 4; i++ ) {
      test_bad_value( attr[ i ].name, NAN );
      test_bad_value( attr[ i ].name, INFINITY );
      test_bad_value( attr[ i ].name, -INFINITY );
      test_bad_value( attr[ i ].name, AST__BAD );
      test_bad_load( i, "nan" );
      test_bad_load( i, "inf" );
   }
   test_bad_load( 3, "-1.0" );

/* Part of a position does not replace a whole one, or give one to a Frame that
   has none. */
   astBegin;
   part = astSkyFrame( "ObsX=1.0E11,ObsY=1.0E10" );
   check( "part", astTest( part, "ObsX" ), 1, 0.0 );
   check( "part", astTest( part, "ObsZ" ), 0, 0.0 );
   fs = astFindFrame( astSkyFrame( CRAFT ), part, " " );
   check_vector( "part", fs, craft_vec, 0.0 );
   fs = astFindFrame( astSkyFrame( " " ), part, " " );
   check_vector( "part", fs, NULL, 0.0 );
   fs = astFindFrame( part, astSkyFrame( OTHER ), " " );
   check_vector( "part", fs, other_vec, 0.0 );
   astEnd;
}

/* All types of Frame have a position for an observer in space. */
static void test_observer_classes( void ) {
   static const double centre[ 2 ] = { 0.0, 0.0 };
   static const double radius = 0.1;
   static const char *const what[ 7 ] = {
      "Frame", "SpecFrame", "TimeFrame", "SkyFrame", "CmpFrame", "FrameSet",
      "Region"
   };
   AstCmpFrame *cmp;
   AstFrame *frm[ 7 ];
   AstMapping *part[ 2 ];
   AstObject *back;
   char *dump;
   int i;
   int inv[ 2 ];
   int j;
   int series;

   astBegin;
   frm[ 0 ] = astFrame( 2, " " );
   frm[ 1 ] = (AstFrame *) astSpecFrame( " " );
   frm[ 2 ] = (AstFrame *) astTimeFrame( " " );
   frm[ 3 ] = (AstFrame *) astSkyFrame( " " );
   frm[ 4 ] = (AstFrame *) astCmpFrame( astSkyFrame( " " ),
                                        astSpecFrame( " " ), " " );
   frm[ 5 ] = (AstFrame *) astFrameSet( astFrame( 2, " " ), " " );
   frm[ 6 ] = (AstFrame *) astCircle( astSkyFrame( " " ), 1, centre, &radius,
                                      NULL, " " );
   for( i = 0; i < 7; i++ ) {
      check_vector( what[ i ], frm[ i ], NULL, 0.0 );
      astSet( frm[ i ], CRAFT );
      check_vector( what[ i ], frm[ i ], craft_vec, 0.0 );
      dump = astToString( frm[ i ] );
      back = astFromString( dump );
      dump = astFree( dump );
      check_vector( what[ i ], back, craft_vec, 1.0E-4 );
      check_vector( what[ i ], astCopy( frm[ i ] ), craft_vec, 0.0 );
      astClear( back, "ObsY" );
      check( what[ i ], astTest( back, "ObsX" ), 1, 0.0 );
      check( what[ i ], astTest( back, "ObsY" ), 0, 0.0 );
      check( what[ i ], astTest( back, "ObsZ" ), 1, 0.0 );
      astClear( back, "ObsX,ObsZ" );
      check_vector( what[ i ], back, NULL, 0.0 );
      check_error( what[ i ], 0 );
   }

/* A CmpFrame has the position of its component Frames, unless it has another
   that has been set in all of them. */
   for( i = 0; i < 2; i++ ) {
      cmp = astCmpFrame( astSkyFrame( i ? " " : CRAFT ),
                         astSpecFrame( i ? CRAFT : " " ), " " );
      check( "CmpFrame", astGetD( cmp, "ObsX" ), craft_vec[ 0 ], 0.0 );
      check( "CmpFrame", astGetD( cmp, "ObsY" ), craft_vec[ 1 ], 0.0 );
      check( "CmpFrame", astGetD( cmp, "ObsZ" ), craft_vec[ 2 ], 0.0 );
      astSet( cmp, OTHER );
      astDecompose( cmp, part, part + 1, &series, inv, inv + 1 );
      for( j = 0; j < 2; j++ ) check_vector( "CmpFrame", part[ j ], other_vec, 0.0 );
      astClear( cmp, "ObsX,ObsY,ObsZ" );
      for( j = 0; j < 2; j++ ) check_vector( "CmpFrame", part[ j ], NULL, 0.0 );
   }
   check_error( "classes", 0 );
   astEnd;
}

/* The largest difference allowed from a reference position, and between two
   routes to the same position, in arcseconds. */
#define REFTOL 0.01
#define SAMETOL 1.0E-5

/* The text of the errors reported since it was last emptied. */
static char errors[ 2000 ];

static void save_error( int status_value, const char *message ) {
   size_t used = strlen( errors );
   (void) status_value;
   snprintf( errors + used, sizeof( errors ) - used, "%s\n", message );
}

/* Apply attribute settings separated by commas. They are applied one at a
   time because astSet does not split substituted text at commas. */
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

/* Create a helioprojective SkyFrame. */
static AstSkyFrame *helio_at( const char *system, const char *epoch,
                              const char *obs ) {
   AstSkyFrame *result = astSkyFrame( "System=%s", system );
   set_all( (AstObject *) result, epoch );
   set_all( (AstObject *) result, obs );
   return result;
}

/* The same, at the usual Epoch. */
static AstSkyFrame *helio( const char *system, const char *obs ) {
   return helio_at( system, EPOCH, obs );
}

/* Get the Mapping between two Frames, or NULL if there is none. */
static AstMapping *convert( AstFrame *from, AstFrame *to ) {
   AstFrameSet *fs = astConvert( from, to, " " );
   return fs ? astGetMapping( fs, AST__BASE, AST__CURRENT ) : NULL;
}

/* The same, for two SkyFrames. */
static AstMapping *sky_map( AstSkyFrame *from, AstSkyFrame *to ) {
   return convert( (AstFrame *) from, (AstFrame *) to );
}

/* Is a Mapping known to do nothing? */
static int is_unit( AstMapping *map ) {
   return map && !strcmp( astGetC( map, "Class" ), "UnitMap" );
}

/* Join two Mappings in series, and simplify the result. */
static AstMapping *in_series( AstMapping *map1, AstMapping *map2 ) {
   return astSimplify( astCmpMap( map1, map2, 1, " " ) );
}

/* Get the inverse of a Mapping. */
static AstMapping *inverse( AstMapping *map ) {
   AstMapping *result = astCopy( map );
   astInvert( result );
   return result;
}

/* Get the angle in arcseconds between two sky positions in degrees. */
static double separation( const double a[ 2 ], const double b[ 2 ] ) {
   AstSkyFrame *sf = astSkyFrame( " " );
   double arad[ 2 ];
   double brad[ 2 ];
   double result;

   arad[ 0 ] = a[ 0 ]*D2R;
   arad[ 1 ] = a[ 1 ]*D2R;
   brad[ 0 ] = b[ 0 ]*D2R;
   brad[ 1 ] = b[ 1 ]*D2R;
   result = astDistance( sf, arad, brad )*3600.0/D2R;
   sf = astAnnul( sf );
   return result;
}

/* Transform a sky position in degrees. */
static void transform( AstMapping *map, double lon, double lat,
                       double out[ 2 ] ) {
   double in[ 2 ];

   in[ 0 ] = lon*D2R;
   in[ 1 ] = lat*D2R;
   out[ 0 ] = AST__BAD;
   out[ 1 ] = AST__BAD;
   if( map ) astTran2( map, 1, in, in + 1, 1, out, out + 1 );
   if( out[ 0 ] != AST__BAD ) out[ 0 ] /= D2R;
   if( out[ 1 ] != AST__BAD ) out[ 1 ] /= D2R;
}

/* Check a sky position in degrees, with a tolerance in arcseconds. */
static void check_sky( const char *what, const double got[ 2 ], double lon,
                       double lat, double tol ) {
   double want[ 2 ];

   want[ 0 ] = lon;
   want[ 1 ] = lat;
   if( !( separation( got, want ) <= tol ) ) {
      printf( "%s: got (%.9f,%.9f), expected (%.9f,%.9f)\n", what, got[ 0 ],
              got[ 1 ], lon, lat );
      nfail++;
   }
}

/* Transform a sky position in degrees and check the result. */
static void check_tran( const char *what, AstMapping *map, double lonin,
                        double latin, double lonout, double latout,
                        double tol ) {
   double out[ 2 ];
   transform( map, lonin, latin, out );
   check_sky( what, out, lonout, latout, tol );
}

/* Check that two Mappings between sky coordinates are the same. */
static void check_same( const char *what, AstMapping *map1,
                        AstMapping *map2 ) {
   static const double lon[ 4 ] = { 0.1, 123.0, 230.0, 359.0 };
   static const double lat[ 4 ] = { -0.1, 40.0, -65.0, 5.0 };
   double out[ 2 ];
   int i;

   for( i = 0; i < 4; i++ ) {
      transform( map2, lon[ i ], lat[ i ], out );
      check_tran( what, map1, lon[ i ], lat[ i ], out[ 0 ], out[ 1 ],
                  SAMETOL );
   }
}

/* Get the angle in arcseconds by which a Mapping moves a position. */
static double shift( AstMapping *map, double lon, double lat ) {
   double in[ 2 ];
   double out[ 2 ];

   in[ 0 ] = lon;
   in[ 1 ] = lat;
   transform( map, lon, lat, out );
   return separation( in, out );
}

/* Conversion between helioprojective and other sky coordinates. */
static void test_sky( void ) {
   AstMapping *back;
   AstMapping *map;
   AstSkyFrame *hpc;
   AstSkyFrame *hpr;
   AstSkyFrame *icrs;
   const Case *c;
   int i;
   int j;

   astBegin;
   icrs = astSkyFrame( "System=ICRS" );

   for( i = 0; i < 4; i++ ) {
      c = cases + i;
      hpc = helio( "HPC", c->obs );
      map = sky_map( hpc, icrs );
      back = sky_map( icrs, hpc );
      for( j = 0; j < 2; j++ ) {
         check_tran( c->obs, map, tx[ j ], ty[ j ], c->icrs[ j ][ 0 ],
                     c->icrs[ j ][ 1 ], REFTOL );
         check_tran( c->obs, back, c->icrs[ j ][ 0 ], c->icrs[ j ][ 1 ],
                     tx[ j ], ty[ j ], REFTOL );
      }
      check( c->obs, is_unit( map ), 0, 0.0 );
      check( c->obs, is_unit( in_series( map, back ) ), 1, 0.0 );

/* Helioprojective-radial coordinates. */
      hpr = helio( "HPR", c->obs );
      check_tran( c->obs, sky_map( hpc, hpr ), tx[ 0 ], ty[ 0 ], psi, delta,
                  SAMETOL );
      check_tran( c->obs, sky_map( hpr, hpc ), psi, delta, tx[ 0 ], ty[ 0 ],
                  SAMETOL );
      map = sky_map( hpr, icrs );
      back = sky_map( icrs, hpr );
      check_tran( c->obs, map, psi, delta, c->icrs[ 0 ][ 0 ],
                  c->icrs[ 0 ][ 1 ], REFTOL );
      check( c->obs, is_unit( in_series( map, back ) ), 1, 0.0 );
   }

/* The Earth at other dates. */
   for( i = 0; i < 4; i++ ) {
      hpc = helio_at( "HPC", dates[ i ].epoch, "UseDefs=1" );
      check_tran( dates[ i ].epoch, sky_map( hpc, icrs ), tx[ 0 ], ty[ 0 ],
                  dates[ i ].icrs[ 0 ], dates[ i ].icrs[ 1 ], REFTOL );
   }
   astEnd;
}

/* The choice of attributes that give the position of the observer. */
static void test_observer_choice( void ) {
   static const struct {
      const char *obs;                       /* The attributes that are set */
      const char *same;                      /* Others with the same meaning */
      int earth;                             /* Is this the Earth? */
   } choice[] = {

/* A position in space needs all three attributes. */
      { "ObsX=9.2E10", "UseDefs=1", 1 },
      { "ObsX=9.2E10,ObsY=1.6E10", "UseDefs=1", 1 },
      { "ObsY=1.6E10,ObsZ=1.4E9", "UseDefs=1", 1 },
      { "ObsX=9.2E10,ObsZ=1.4E9,ObsLon=-156.2564,ObsLat=20.7067",
        "ObsLon=-156.2564,ObsLat=20.7067", 0 },

/* It is used in preference to the one on the Earth. */
      { CRAFT ",ObsLon=-156.2564,ObsLat=20.7067", CRAFT, 0 },

/* A position on the Earth needs both a longitude and a latitude. */
      { "ObsLon=-156.2564,ObsLat=20.7067",
        "ObsLon=-156.2564,ObsLat=20.7067,ObsAlt=0", 0 },
      { "ObsLon=-156.2564", "UseDefs=1", 1 },
      { "ObsLat=20.7067", "UseDefs=1", 1 }
   };
   AstMapping *map;
   AstSkyFrame *icrs;
   double earth[ 2 ];
   double got[ 2 ];
   double want[ 2 ];
   int i;

   astBegin;
   icrs = astSkyFrame( "System=ICRS" );
   transform( sky_map( helio( "HPC", "UseDefs=1" ), icrs ), 0.0, 0.0, earth );
   for( i = 0; i < (int)( sizeof( choice )/sizeof( *choice ) ); i++ ) {
      map = sky_map( helio( "HPC", choice[ i ].obs ), icrs );
      transform( map, 0.0, 0.0, got );
      map = sky_map( helio( "HPC", choice[ i ].same ), icrs );
      transform( map, 0.0, 0.0, want );
      check_sky( choice[ i ].obs, got, want[ 0 ], want[ 1 ], SAMETOL );
      check( choice[ i ].obs, separation( got, earth ) < 1.0,
             choice[ i ].earth, 0.0 );
   }

/* An observer at the centre of the Sun sees it in no direction. Other systems
   do not use the observer. */
   map = sky_map( helio( "HPC", "ObsX=0,ObsY=0,ObsZ=0" ), icrs );
   check_error( "centre of the Sun", AST__ATTIN );
   map = sky_map( helio( "GALACTIC", "ObsX=0,ObsY=0,ObsZ=0" ), icrs );
   check( "centre of the Sun", map != NULL, 1, 0.0 );
   check_error( "centre of the Sun", 0 );
   astEnd;
}

/* The system in which two Frames are aligned. */
static void test_alignment( void ) {
   static const char *systems[ 2 ] = { "HPC", "HPR" };
   static const struct {
      const char *epoch1;
      const char *epoch2;
      int obs1;
      int obs2;
   } pairs[ 3 ] = {
      { EPOCH, "Epoch=MJD 59880.0", 1, 2 },  /* Both differ */
      { EPOCH, EPOCH, 1, 2 },                /* Only the observers differ */
      { EPOCH, "Epoch=MJD 59880.0", 0, 0 }   /* Only the Epochs differ */
   };
   AstMapping *map1;
   AstMapping *map2;
   AstMapping *map;
   AstMapping *plain;
   AstSkyFrame *a;
   AstSkyFrame *b;
   AstSkyFrame *gal;
   AstSkyFrame *icrs;
   AstSkyFrame *other;
   int i;
   int j;

   astBegin;
   icrs = astSkyFrame( "System=ICRS" );

/* If the position of the observer is given in space, the date does not
   matter. */
   a = helio_at( "HPC", EPOCH, CRAFT );
   b = helio_at( "HPC", "Epoch=MJD 59880.0", CRAFT );
   check_same( "Fixed observer", sky_map( a, icrs ), sky_map( b, icrs ) );

   for( i = 0; i < 3; i++ ) {
      a = helio_at( "HPC", pairs[ i ].epoch1, cases[ pairs[ i ].obs1 ].obs );
      b = helio_at( "HPC", pairs[ i ].epoch2, cases[ pairs[ i ].obs2 ].obs );

/* Two helioprojective Frames are aligned in HPC by default. */
      for( j = 0; j < 4; j++ ) {
         astSetC( a, "System", systems[ j%2 ] );
         astSetC( b, "System", systems[ j/2 ] );
         map = sky_map( a, b );
         if( j == 0 || j == 3 ) {
            check( "HPC alignment", is_unit( map ), 1, 0.0 );
         } else if( j == 2 ) {
            check_tran( "HPC to HPR", map, tx[ 0 ], ty[ 0 ], psi, delta,
                        SAMETOL );
         } else {
            check_tran( "HPR to HPC", map, psi, delta, tx[ 0 ], ty[ 0 ],
                        SAMETOL );
         }
      }

/* Aligning them in ICRS is the same as converting to ICRS and back. */
      for( j = 0; j < 4; j++ ) {
         astSetC( a, "System", systems[ j%2 ] );
         astSetC( b, "System", systems[ j/2 ] );
         astClear( a, "AlignSystem" );
         astClear( b, "AlignSystem" );
         map1 = sky_map( a, icrs );
         map2 = sky_map( icrs, b );
         astSet( a, "AlignSystem=ICRS" );
         astSet( b, "AlignSystem=ICRS" );
         map = sky_map( a, b );
         check( "ICRS alignment", is_unit( map ), 0, 0.0 );
         check_same( "ICRS alignment", map, in_series( map1, map2 ) );

/* The second Frame decides. */
         astClear( a, "AlignSystem" );
         check_same( "ICRS alignment", sky_map( a, b ), map );
         astClear( b, "AlignSystem" );
         map = sky_map( a, b );
         astSet( a, "AlignSystem=ICRS" );
         check_same( "HPC alignment", sky_map( a, b ), map );
      }

/* Other systems can be aligned in HPC. Each Frame then uses its own Epoch
   and observer. */
      astClear( b, "AlignSystem" );
      astSet( a, "System=HPC" );
      astSet( b, "System=HPC" );
      gal = astCopy( a );
      astSet( gal, "System=GALACTIC" );
      map1 = sky_map( gal, a );
      for( j = 0; j < 2; j++ ) {
         other = astCopy( b );
         astSetC( other, "System", j ? "GALACTIC" : "ICRS" );
         map2 = sky_map( b, other );
         plain = sky_map( gal, other );
         astSet( other, "AlignSystem=HPC" );
         map = sky_map( gal, other );
         check_same( "Alignment of other systems", map,
                     in_series( map1, map2 ) );
         check( "Alignment of other systems",
                shift( in_series( inverse( map ), plain ), 10.0, 20.0 ) >
                3600.0, 1, 0.0 );
      }
   }

/* Nothing can be aligned with an unknown system. */
   a = helio( "HPC", cases[ 1 ].obs );
   other = astSkyFrame( "System=Unknown" );
   check( "HPC to Unknown", sky_map( a, other ) == NULL, 1, 0.0 );
   check( "Unknown to HPC", sky_map( other, a ) == NULL, 1, 0.0 );
   astEnd;
}

/* Get the Mapping from a SkyFrame to another system, using its own Epoch and
   observer. */
static AstMapping *to_system( AstSkyFrame *frm, const char *system ) {
   AstSkyFrame *other = astCopy( frm );
   astSetC( other, "System", system );
   return sky_map( frm, other );
}

static AstMapping *to_icrs( AstSkyFrame *frm ) {
   return to_system( frm, "ICRS" );
}

/* Check that astConvert uses the Epoch and the observer of each of two
   SkyFrames, not more than one of which is helioprojective, for that
   SkyFrame alone. */
static void check_convert( const char *set1, const char *set2 ) {
   AstFrameSet *fs;
   AstMapping *want;
   AstSkyFrame *frm1;
   AstSkyFrame *frm2;
   char what[ 400 ];

   astBegin;
   snprintf( what, sizeof( what ), "%s to %s", set1, set2 );
   frm1 = astSkyFrame( " " );
   frm2 = astSkyFrame( " " );
   set_all( (AstObject *) frm1, set1 );
   set_all( (AstObject *) frm2, set2 );

   fs = astConvert( frm1, frm2, " " );
   want = in_series( to_icrs( frm1 ), inverse( to_icrs( frm2 ) ) );
   check_same( what, astGetMapping( fs, AST__BASE, AST__CURRENT ), want );

/* The Frames in the FrameSet are those that were given. */
   check( what, astTest( fs, "AlignSystem" ), 0, 0.0 );
   check( what, astTest( frm1, "AlignSystem" ), 0, 0.0 );
   check( what, astTest( frm2, "AlignSystem" ), 0, 0.0 );
   check( what, astTest( fs, "ObsX" ), astTest( frm2, "ObsX" ), 0.0 );
   check( what, astGetD( fs, "ObsX" ), astGetD( frm2, "ObsX" ), 0.0 );

/* So the Mapping can be extended to another system. */
   astSet( fs, "System=ICRS" );
   check_same( what, astGetMapping( fs, AST__BASE, AST__CURRENT ),
               to_icrs( frm1 ) );
   astEnd;
}

/* Conversion between a helioprojective Frame and another Frame that has a
   different Epoch or observer. */
static void test_convert( void ) {
   static const struct {
      const char *plain;                     /* The other Frame */
      const char *helio;                     /* The helioprojective Frame */
   } pairs[] = {
      { EPOCH, "UseDefs=1" },
      { EPOCH "," CRAFT, EPOCH "," GROUND },
      { EPOCH "," CRAFT, EPOCH "," OTHER },
      { EPOCH "," GROUND, EPOCH },
      { EPOCH "," CRAFT, EPOCH },
      { EPOCH, EPOCH "," CRAFT },
      { EPOCH "," GROUND, EPOCH "," CRAFT },
      { EPOCH "," CRAFT, "Epoch=MJD 59880.0," CRAFT },
      { "UseDefs=1", EPOCH "," CRAFT }
   };
   static const char *systems[ 2 ] = { "System=HPC", "System=HPR" };
   static const char *others[ 3 ] = { "System=ICRS", "System=GALACTIC",
                                      "UseDefs=1" };
   char set1[ 200 ];
   char set2[ 200 ];
   int i;
   int j;
   int k;

   for( i = 0; i < 9; i++ ) {
      for( j = 0; j < 2; j++ ) {
         for( k = 0; k < 3; k++ ) {
            snprintf( set1, sizeof( set1 ), "%s,%s", others[ k ],
                      pairs[ i ].plain );
            snprintf( set2, sizeof( set2 ), "%s,%s", systems[ j ],
                      pairs[ i ].helio );
            check_convert( set1, set2 );
            check_convert( set2, set1 );
         }
      }
   }
}

/* Neither Frame has to be helioprojective for AlignSystem to be. Only the
   value in the second Frame is used, even if that is a default. This includes
   the case in which the second Frame has permuted axes that it does not allow
   to be matched in any other order. */
static void test_align_system( void ) {
   static const char *aligns[ 4 ] = { NULL, "ICRS", "HPC", "HPR" };
   static const int perm[ 2 ] = { 2, 1 };
   AstMapping *map;
   AstMapping *swap;
   AstMapping *want;
   AstSkyFrame *from;
   AstSkyFrame *to;
   char what[ 100 ];
   const char *align;
   int i;
   int j;
   int k;

   astBegin;
   swap = (AstMapping *) astPermMap( 2, perm, 2, perm, NULL, " " );
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 4; j++ ) {
         for( k = 0; k < 2; k++ ) {
            from = helio( "ICRS", CRAFT );
            to = helio_at( "GALACTIC", "Epoch=MJD 59880.0", OTHER );
            if( aligns[ i ] ) astSetC( from, "AlignSystem", aligns[ i ] );
            if( aligns[ j ] ) astSetC( to, "AlignSystem", aligns[ j ] );
            align = aligns[ j ] ? aligns[ j ] : "ICRS";
            snprintf( what, sizeof( what ), "AlignSystem %s and %s%s",
                      aligns[ i ] ? aligns[ i ] : "unset",
                      aligns[ j ] ? aligns[ j ] : "unset",
                      k ? ", permuted" : "" );

            want = in_series( to_system( from, align ),
                              inverse( to_system( to, align ) ) );
            if( k ) {
               astPermAxes( to, perm );
               astSet( to, "Permute=0" );
            }
            map = sky_map( from, to );
            if( k ) map = in_series( map, swap );
            check_same( what, map, want );
            check( what, astTest( from, "AlignSystem" ), i > 0, 0.0 );
            check( what, astTest( to, "AlignSystem" ), j > 0, 0.0 );
         }
      }
   }
   astEnd;
}

/* Attempt to convert between HPC and ICRS, with UseDefs=0 and only the given
   attributes set. This must succeed if "name" is NULL. Otherwise it must
   report an error which says that a value is needed for "name", and which
   includes the other text. */
static void check_missing( const char *attrs, const char *name,
                           const char *text ) {
   AstMapping *map;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   char quoted[ 50 ];
   int i;

   astBegin;
   hpc = helio_at( "HPC", "UseDefs=0", attrs );
   icrs = astSkyFrame( "System=ICRS,UseDefs=0" );
   for( i = 0; i < 2; i++ ) {
      errors[ 0 ] = '\0';
      astSetPutErr( save_error );
      map = i ? sky_map( icrs, hpc ) : sky_map( hpc, icrs );
      astSetPutErr( NULL );
      check( attrs, map == NULL, name != NULL, 0.0 );
      check_error( attrs, name ? AST__NOVAL : 0 );
      if( name ) {
         snprintf( quoted, sizeof( quoted ), "\"%s\"", name );
         check( errors, strstr( errors, quoted ) != NULL, 1, 0.0 );
         check( errors, strstr( errors, text ) != NULL, 1, 0.0 );
      }
   }
   astEnd;
}

static void test_missing( void ) {
   static const char *any = "ObsX, ObsY and ObsZ, or by ObsLon and ObsLat";

   check_missing( cases[ 1 ].obs, "Epoch", "epoch of observation" );
   check_missing( EPOCH, "ObsX", any );
   check_missing( EPOCH ",ObsLon=-156.2564", "ObsX", any );
   check_missing( EPOCH ",ObsX=1.2E11,ObsZ=1.0E9", "ObsX", any );
   check_missing( EPOCH ",ObsLon=-156.2564,ObsLat=20.7067", NULL, NULL );
   check_missing( EPOCH "," CRAFT, NULL, NULL );
}

/* Create a FrameSet that converts pixels of 1 arcsecond into the coordinates
   of a SkyFrame. */
static AstFrameSet *image( AstSkyFrame *frm ) {
   static const double ina[ 2 ] = { 512.5, 512.5 };
   static const double inb[ 2 ] = { 1512.5, 1512.5 };
   static const double outa[ 2 ] = { 0.0, 0.0 };
   static const double outb[ 2 ] = { 1000.0*D2R/3600.0, 1000.0*D2R/3600.0 };
   AstFrameSet *fs = astFrameSet( astFrame( 2, "Domain=PIXEL" ), " " );

   astAddFrame( fs, AST__BASE, astWinMap( 2, ina, inb, outa, outb, " " ),
                frm );
   return fs;
}

/* Check the coordinates that a FrameSet gives to the pixel that "image" put
   at the first or second point. If "system" is not NULL, check them after
   changing the system. */
static void check_image( const char *what, AstFrameSet *fs,
                         const char *system, int point, double lon,
                         double lat, double tol ) {
   double got[ 2 ];
   double x = 512.5 + 3600.0*tx[ point ];
   double y = 512.5 + 3600.0*ty[ point ];

   if( system ) {
      fs = astCopy( fs );
      astSetC( fs, "System", system );
   }
   astTran2( fs, 1, &x, &y, 1, got, got + 1 );
   got[ 0 ] /= D2R;
   got[ 1 ] /= D2R;
   check_sky( what, got, lon, lat, tol );
}

/* Changes made to the current Frame through a FrameSet. */
static void test_frameset( void ) {
   AstFrameSet *fs;
   const Case *c1 = cases + 1;
   const Case *c2 = cases + 2;
   int i;

   astBegin;

/* Changing the system changes the coordinates of a pixel. */
   fs = image( helio( "HPC", c1->obs ) );
   for( i = 0; i < 2; i++ ) {
      check_image( "HPC image", fs, NULL, i, tx[ i ], ty[ i ], SAMETOL );
      check_image( "HPC image as ICRS", fs, "ICRS", i, c1->icrs[ i ][ 0 ],
                   c1->icrs[ i ][ 1 ], REFTOL );
   }
   check_image( "HPC image as HPR", fs, "HPR", 0, psi, delta, SAMETOL );

/* Changing the system and back restores them. */
   astSet( fs, "System=ICRS" );
   check_vector( "System change", fs, craft_vec, 0.0 );
   check_image( "ICRS image as HPC", fs, "HPC", 0, tx[ 0 ], ty[ 0 ],
                SAMETOL );

/* An observer that is set together with the system is used. */
   astSet( fs, "System=HPC," OTHER );
   check_vector( "New system and observer", fs, other_vec, 0.0 );
   check_image( "New system and observer", fs, "ICRS", 0, c1->icrs[ 0 ][ 0 ],
                c1->icrs[ 0 ][ 1 ], REFTOL );

/* Changing only the observer, or only the Epoch, leaves the HPC coordinates
   of a pixel alone, so it changes its position on the sky. */
   fs = image( helio( "HPC", c1->obs ) );
   set_all( (AstObject *) fs, c2->obs );
   check_vector( "New observer", fs, other_vec, 0.0 );
   check_image( "New observer", fs, NULL, 0, tx[ 0 ], ty[ 0 ], SAMETOL );
   check_image( "New observer", fs, "ICRS", 0, c2->icrs[ 0 ][ 0 ],
                c2->icrs[ 0 ][ 1 ], REFTOL );

   fs = image( astSkyFrame( "System=HPC" ) );
   astSet( fs, "%s", dates[ 0 ].epoch );
   check_image( "New Epoch", fs, NULL, 0, tx[ 0 ], ty[ 0 ], SAMETOL );
   check_image( "New Epoch", fs, "ICRS", 0, dates[ 0 ].icrs[ 0 ],
                dates[ 0 ].icrs[ 1 ], REFTOL );

/* If the Frame is aligned in ICRS, they change the HPC coordinates, and
   leave the position on the sky alone. */
   fs = image( helio( "HPC", c1->obs ) );
   astSet( fs, "AlignSystem=ICRS" );
   check_image( "Alignment", fs, NULL, 0, tx[ 0 ], ty[ 0 ], SAMETOL );
   set_all( (AstObject *) fs, c2->obs );
   astSet( fs, "%s", dates[ 0 ].epoch );
   check_image( "New observer, aligned in ICRS", fs, "ICRS", 0,
                c1->icrs[ 0 ][ 0 ], c1->icrs[ 0 ][ 1 ], REFTOL );
   astEnd;
}

/* An HPC Frame held within another Object. */
static void test_nested( void ) {
   static const double x = 0.0833332746*D2R;
   static const double y = -0.1249996695*D2R;
   const Case *c = cases + 1;
   AstCircle *circle;
   AstFrame *spec;
   AstFrame *target;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   double centre[ 2 ];
   double in[ 3 ];
   double out[ 3 ];
   double radius = 100.0*D2R/3600.0;
   double r;
   int i;

   astBegin;
   hpc = helio( "HPC", c->obs );
   icrs = astSkyFrame( "System=ICRS" );
   in[ 0 ] = x;
   in[ 1 ] = y;
   in[ 2 ] = 5000.0;

/* A Region. */
   circle = astCircle( hpc, 1, in, &radius, NULL, " " );
   check_tran( "Circle to ICRS",
               convert( (AstFrame *) circle, (AstFrame *) icrs ), tx[ 0 ],
               ty[ 0 ], c->icrs[ 0 ][ 0 ], c->icrs[ 0 ][ 1 ], REFTOL );
   for( i = 0; i < 2; i++ ) {
      astSetC( circle, "System", i ? "HPC" : "ICRS" );
      astCirclePars( circle, centre, &r, NULL );
      centre[ 0 ] /= D2R;
      centre[ 1 ] /= D2R;
      check( "Circle radius", r, radius, 1.0E-10 );
      if( i == 0 ) {
         check_sky( "ICRS Circle", centre, c->icrs[ 0 ][ 0 ],
                    c->icrs[ 0 ][ 1 ], REFTOL );
      } else {
         check_sky( "HPC Circle", centre, tx[ 0 ], ty[ 0 ], SAMETOL );
      }
      check_vector( "Circle observer", circle, craft_vec, 0.0 );
   }

/* A CmpFrame that holds the SkyFrame, and one that holds a FrameSet whose
   current Frame is the SkyFrame. */
   spec = (AstFrame *) astSpecFrame( "System=WAVE,Unit=Angstrom" );
   target = (AstFrame *) astCmpFrame( icrs, spec, " " );
   for( i = 0; i < 2; i++ ) {
      AstFrame *sky = i ? (AstFrame *) image( hpc ) : (AstFrame *) hpc;
      AstFrame *cmp = (AstFrame *) astCmpFrame( sky, spec, " " );
      out[ 0 ] = AST__BAD;
      out[ 1 ] = AST__BAD;
      out[ 2 ] = AST__BAD;
      astTranN( convert( cmp, target ), 1, 3, 1, in, 1, 3, 1, out );
      out[ 0 ] /= D2R;
      out[ 1 ] /= D2R;
      check_sky( "CmpFrame", out, c->icrs[ 0 ][ 0 ], c->icrs[ 0 ][ 1 ],
                 REFTOL );
      check( "CmpFrame", out[ 2 ], in[ 2 ], 1.0E-9 );
   }
   astEnd;
}

/* Put a SkyFrame inside another Object. The Circle holds almost the whole
   sky, since a Region gives bad values for positions outside itself. */
static AstFrame *hold( AstSkyFrame *frm, int type ) {
   static const double centre[ 2 ] = { 0.1, 0.2 };
   static const double radius = 3.1;
   AstFrame *result;

   if( type == 0 ) {
      result = (AstFrame *) frm;
   } else if( type == 1 ) {
      result = (AstFrame *) image( frm );
   } else {
      result = (AstFrame *) astCircle( frm, 1, centre, &radius, NULL, " " );
   }
   return result;
}

/* As test_convert, for Frames held within other Objects. The first is an
   ICRS Frame with the observer of cases[ 1 ], and the second is an HPC Frame
   with the observer of cases[ 3 ]. */
static void test_nested_convert( void ) {
   const Case *c = cases + 3;
   AstFrame *cmp;
   AstFrame *from;
   AstFrame *spec;
   AstFrame *to;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   double in[ 3 ];
   double out[ 3 ];
   int i;
   int j;
   int k;

   astBegin;
   hpc = helio( "HPC", c->obs );
   icrs = helio( "ICRS", cases[ 1 ].obs );
   spec = (AstFrame *) astSpecFrame( "System=WAVE,Unit=Angstrom" );
   in[ 0 ] = c->icrs[ 0 ][ 0 ]*D2R;
   in[ 1 ] = c->icrs[ 0 ][ 1 ]*D2R;
   in[ 2 ] = 5000.0;

   for( i = 0; i < 3; i++ ) {
      for( j = 0; j < 3; j++ ) {
         from = hold( icrs, i );
         to = hold( hpc, j );

/* Two FrameSets would be aligned in their pixel Frames. */
         if( i != 1 || j != 1 ) {
            check_tran( "Held Frames", convert( from, to ),
                        c->icrs[ 0 ][ 0 ], c->icrs[ 0 ][ 1 ], tx[ 0 ],
                        ty[ 0 ], REFTOL );
         }

/* The second CmpFrame has its components in the same order as the first, and
   then in the opposite order. */
         from = (AstFrame *) astCmpFrame( from, spec, " " );
         for( k = 0; k < 2; k++ ) {
            cmp = (AstFrame *) ( k ? astCmpFrame( spec, to, " " )
                                   : astCmpFrame( to, spec, " " ) );
            out[ 0 ] = AST__BAD;
            out[ 1 ] = AST__BAD;
            out[ 2 ] = AST__BAD;
            astTranN( convert( from, cmp ), 1, 3, 1, in, 1, 3, 1, out );
            check( "Frames held in CmpFrames", out[ k ? 0 : 2 ], in[ 2 ],
                   1.0E-9 );
            out[ k ] /= D2R;
            out[ k + 1 ] /= D2R;
            check_sky( "Frames held in CmpFrames", out + k, tx[ 0 ], ty[ 0 ],
                       REFTOL );
         }
      }
   }
   astEnd;
}

/* Two helioprojective Frames are aligned in HPC, so that an offset from the
   centre of the Sun is kept, if they are held in CmpFrames, whether or not
   the axes are in the same order. */
static void test_nested_alignment( void ) {
   static const char *pairs[ 2 ][ 2 ] = {
      { EPOCH, "Epoch=MJD 59880.0" },        /* Only the Epochs differ */
      { EPOCH "," CRAFT, EPOCH "," OTHER }   /* Only the observers differ */
   };
   AstFrame *cmp1;
   AstFrame *cmp2;
   AstFrame *spec;
   AstFrameSet *fs;
   AstSkyFrame *frm1;
   AstSkyFrame *frm2;
   double in[ 3 ];
   double out[ 3 ];
   int hpr;
   int i;
   int j;
   int sky1;
   int sky2;

   astBegin;
   spec = (AstFrame *) astSpecFrame( "System=WAVE,Unit=Angstrom" );
   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 16; j++ ) {
         hpr = ( j/8 )%2;
         frm1 = astSkyFrame( "System=HPC" );
         frm2 = astSkyFrame( hpr ? "System=HPR" : "System=HPC" );
         set_all( (AstObject *) frm1, pairs[ i ][ 0 ] );
         set_all( (AstObject *) frm2, pairs[ i ][ 1 ] );

/* The indices of the first sky axis in each CmpFrame. */
         sky1 = j%2;
         sky2 = ( j/2 )%2;
         cmp1 = (AstFrame *) ( sky1 ? astCmpFrame( spec, frm1, " " )
                                    : astCmpFrame( frm1, spec, " " ) );
         cmp2 = (AstFrame *) ( sky2 ? astCmpFrame( spec, frm2, " " )
                                    : astCmpFrame( frm2, spec, " " ) );
         fs = ( ( j/4 )%2 ) ? astFindFrame( cmp1, cmp2, " " )
                            : astConvert( cmp1, cmp2, " " );

         in[ sky1 ] = tx[ 0 ]*D2R;
         in[ sky1 + 1 ] = ty[ 0 ]*D2R;
         in[ sky1 ? 0 : 2 ] = 5000.0;
         out[ 0 ] = AST__BAD;
         out[ 1 ] = AST__BAD;
         out[ 2 ] = AST__BAD;
         if( fs ) astTranN( fs, 1, 3, 1, in, 1, 3, 1, out );
         check( "CmpFrame alignment", out[ sky2 ? 0 : 2 ], 5000.0, 1.0E-9 );
         out[ sky2 ] /= D2R;
         out[ sky2 + 1 ] /= D2R;
         check_sky( "CmpFrame alignment", out + sky2, hpr ? psi : tx[ 0 ],
                    hpr ? delta : ty[ 0 ], SAMETOL );
         check( "CmpFrame alignment", astTest( frm2, "AlignSystem" ), 0,
                0.0 );
      }
   }
   astEnd;
}

/* If the "to" Frame does not allow its axes to be permuted, but they are in
   a different order, astConvert uses the "from" Frame as the template. This
   must not change the result, apart from the order of the axes. */
static void test_permuted( void ) {
   static const char *froms[ 4 ] = { "System=ICRS," EPOCH "," CRAFT,
                                     "System=HPC," EPOCH "," CRAFT,
                                     "System=HPR," EPOCH "," CRAFT,
                                     "System=HPC,AlignSystem=ICRS," EPOCH ","
                                     CRAFT };
   static const char *tos[ 4 ] = { "System=HPC," EPOCH "," GROUND,
                                   "System=HPR," EPOCH "," GROUND,
                                   "System=HPC,AlignSystem=ICRS," EPOCH ","
                                   GROUND,
                                   EPOCH "," GROUND };
   static const int perm[ 2 ] = { 2, 1 };
   AstMapping *swap;
   AstMapping *want;
   AstSkyFrame *from;
   AstSkyFrame *to;
   int i;
   int j;

   astBegin;
   swap = (AstMapping *) astPermMap( 2, perm, 2, perm, NULL, " " );
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 4; j++ ) {
         from = astSkyFrame( " " );
         to = astSkyFrame( " " );
         set_all( (AstObject *) from, froms[ i ] );
         set_all( (AstObject *) to, tos[ j ] );
         want = sky_map( from, to );
         astPermAxes( to, perm );
         astSet( to, "Permute=0" );
         check_same( "Permuted axes",
                     in_series( sky_map( from, to ), swap ), want );
      }
   }
   astEnd;
}

/* The observer of the Frame that astFindFrame returns. */
static void test_find( void ) {
   static const char *systems[ 2 ] = { "ICRS", "HPC" };
   const Case *c = cases + 3;
   AstFrameSet *fs;
   AstSkyFrame *template;
   int i;

   astBegin;

/* A helioprojective template that is on the ground, and a target that is not.
   The observer of the template is used. */
   for( i = 0; i < 2; i++ ) {
      fs = astFindFrame( helio( systems[ i ], CRAFT ), helio( "HPC", GROUND ),
                         " " );
      check_vector( "Ground template", fs, NULL, 0.0 );
      check( "Ground template", astTest( fs, "ObsLon" ), 1, 0.0 );
      check( "Ground template", astTest( fs, "AlignSystem" ), 0, 0.0 );
      if( i == 0 ) {
         check_tran( "Ground template",
                     astGetMapping( fs, AST__BASE, AST__CURRENT ),
                     c->icrs[ 0 ][ 0 ], c->icrs[ 0 ][ 1 ], tx[ 0 ], ty[ 0 ],
                     REFTOL );
         astSet( fs, "System=ICRS" );
         check_tran( "Ground template",
                     astGetMapping( fs, AST__BASE, AST__CURRENT ), 10.0, 20.0,
                     10.0, 20.0, SAMETOL );
         check( "Ground template", astTest( fs, "AlignSystem" ), 0, 0.0 );
      }
   }

/* Otherwise an attribute that is not set in the template has the value it has
   in the target. */
   fs = astFindFrame( helio( "HPC", CRAFT ), helio( "HPC", "UseDefs=1" ),
                      " " );
   check_vector( "No observer in template", fs, craft_vec, 0.0 );
   template = astSkyFrame( " " );
   set_all( (AstObject *) template, GROUND );
   fs = astFindFrame( helio( "HPC", CRAFT ), template, " " );
   check_vector( "No system in template", fs, craft_vec, 0.0 );
   fs = astFindFrame( helio( "HPC", CRAFT ), helio( "ICRS", GROUND ), " " );
   check_vector( "ICRS template", fs, craft_vec, 0.0 );
   fs = astFindFrame( helio( "HPC", GROUND ), helio( "HPC", CRAFT ), " " );
   check_vector( "Spacecraft template", fs, craft_vec, 0.0 );
   check( "Spacecraft template", astTest( fs, "ObsLon" ), 1, 0.0 );
   astEnd;
}

/* The reference position of the Frame that astFindFrame returns, if it is set
   in the target but not in the template. It must be the position into which
   the Mapping transforms the one in the target. */
static void test_find_skyref( void ) {
   static const struct {
      const char *target;
      const char *template;
      int helio;                             /* Are both helioprojective? */
   } pairs[] = {

/* The position is kept on the sky. If the template is helioprojective, this
   needs the new observer. */
      { "System=ICRS," EPOCH "," CRAFT, "System=HPC," GROUND, 0 },
      { "System=ICRS," EPOCH "," CRAFT, "System=HPR," GROUND, 0 },
      { "System=ICRS," EPOCH "," CRAFT, "System=HPC," OTHER, 0 },
      { "System=GALACTIC," EPOCH "," GROUND, "System=HPC," CRAFT, 0 },
      { "System=ICRS," EPOCH, "System=HPC," CRAFT, 0 },

/* If the target is helioprojective, it needs the old observer. */
      { "System=HPC," EPOCH "," CRAFT, "System=ICRS," OTHER, 0 },
      { "System=HPR," EPOCH "," CRAFT, "System=GALACTIC," OTHER, 0 },
      { "System=HPC," EPOCH "," CRAFT, "System=ICRS," GROUND, 0 },
      { "System=HPC," EPOCH, "System=ICRS," CRAFT, 0 },

/* If both are, the position is kept relative to the Sun. */
      { "System=HPC," EPOCH "," CRAFT, "System=HPC," GROUND, 1 },
      { "System=HPC," EPOCH "," CRAFT, "System=HPC," OTHER, 1 },
      { "System=HPC," EPOCH "," CRAFT, "System=HPR," GROUND, 1 },
      { "System=HPR," EPOCH "," GROUND, "System=HPC," CRAFT, 1 }
   };
   static const char *attrs[ 2 ][ 2 ] = { { "SkyRef(1)", "SkyRef(2)" },
                                          { "SkyRefP(1)", "SkyRefP(2)" } };
   static const double ref[ 2 ][ 2 ] = { { 206.0, -11.0 }, { 20.0, 60.0 } };
   AstFrameSet *fs;
   AstSkyFrame *result;
   AstSkyFrame *target;
   AstSkyFrame *template;
   char what[ 400 ];
   double got[ 2 ];
   double sky[ 2 ];
   int i;
   int j;

   for( i = 0; i < 13; i++ ) {
      astBegin;
      snprintf( what, sizeof( what ), "SkyRef, %s to %s", pairs[ i ].target,
                pairs[ i ].template );
      target = astSkyFrame( " " );
      template = astSkyFrame( " " );
      set_all( (AstObject *) target, pairs[ i ].target );
      set_all( (AstObject *) template, pairs[ i ].template );
      for( j = 0; j < 2; j++ ) {
         astSetD( target, attrs[ j ][ 0 ], ref[ j ][ 0 ]*D2R );
         astSetD( target, attrs[ j ][ 1 ], ref[ j ][ 1 ]*D2R );
      }

      fs = astFindFrame( target, template, " " );
      result = astGetFrame( fs, AST__CURRENT );
      for( j = 0; j < 2; j++ ) {
         got[ 0 ] = astGetD( result, attrs[ j ][ 0 ] )/D2R;
         got[ 1 ] = astGetD( result, attrs[ j ][ 1 ] )/D2R;
         check_tran( what, astGetMapping( fs, AST__BASE, AST__CURRENT ),
                     ref[ j ][ 0 ], ref[ j ][ 1 ], got[ 0 ], got[ 1 ],
                     SAMETOL );

/* Check positions on the sky without using that Mapping. */
         if( !pairs[ i ].helio ) {
            transform( to_icrs( target ), ref[ j ][ 0 ], ref[ j ][ 1 ], sky );
            check_tran( what, to_icrs( result ), got[ 0 ], got[ 1 ], sky[ 0 ],
                        sky[ 1 ], SAMETOL );
         }
      }
      astEnd;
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

/* Check that a longitude to the east of the centre of the Sun is negative. */
static void check_negative( const char *what, AstFrame *frm ) {
   double east = -600.0*D2R/3600.0;
   double pos[ 2 ];

   check_text( what, astFormat( frm, 1, east ), "-600.00" );
   pos[ 0 ] = east;
   pos[ 1 ] = 0.0;
   astNorm( frm, pos );
   check( what, pos[ 0 ], east, 1.0E-14 );
   pos[ 0 ] = east + 2.0*AST__DPI;
   astNorm( frm, pos );
   check( what, pos[ 0 ], east, 1.0E-14 );
}

/* The longitudes given by a conversion lie either side of the centre of the
   Sun, so that a linear Mapping can turn them into pixels. */
static void test_range( void ) {
   static const char *systems[ 3 ] = { "ICRS", "GALACTIC", "HPR" };
   static const double x[ 2 ] = { 812.5, 212.5 };
   static const double y[ 2 ] = { 512.5, 612.5 };
   AstFrameSet *fs;
   AstMapping *map;
   AstSkyFrame *hpc;
   double a[ 2 ];
   double b[ 2 ];
   double east = -600.0*D2R/3600.0;
   double zero = 0.0;
   int i;
   int j;

   astBegin;
   hpc = helio( "HPC", cases[ 1 ].obs );
   for( i = 0; i < 3; i++ ) {
      fs = image( hpc );
      astSetC( fs, "System", systems[ i ] );
      astTran2( fs, 2, x, y, 1, a, b );
      astTran2( fs, 2, a, b, 0, a, b );
      for( j = 0; j < 2; j++ ) {
         check( systems[ i ], a[ j ], x[ j ], 1.0E-5 );
         check( systems[ i ], b[ j ], y[ j ], 1.0E-5 );
      }

/* No call to astNorm is needed before a longitude is formatted. */
      map = sky_map( hpc, helio( systems[ i ], cases[ 1 ].obs ) );
      astTran2( map, 1, &east, &zero, 1, a, b );
      astTran2( map, 1, a, b, 0, a, b );
      check_text( systems[ i ], astFormat( hpc, 1, a[ 0 ] ), "-600.00" );
   }
   astEnd;
}

/* The default values of the attributes that describe the axes. */
static void test_presentation( void ) {
   AstFrameSet *fs;
   AstSkyFrame *frm;
   AstSkyFrame *gal;
   AstSkyFrame *icrs;
   double value;

   astBegin;
   icrs = astSkyFrame( "System=ICRS" );
   gal = astSkyFrame( "System=GALACTIC" );

   frm = helio( "HPC", "UseDefs=1" );
   check_text( "HPC", astGetC( frm, "System" ), "HPC" );
   check_text( "HPC", astGetC( frm, "Title" ),
               "Helioprojective-Cartesian coordinates; epoch J2022.81266" );
   check_text( "HPC", astGetC( frm, "Label(1)" ), "Helioprojective longitude" );
   check_text( "HPC", astGetC( frm, "Label(2)" ), "Helioprojective latitude" );
   check_text( "HPC", astGetC( frm, "Symbol(1)" ), "Tx" );
   check_text( "HPC", astGetC( frm, "Symbol(2)" ), "Ty" );
   check_text( "HPC", astGetC( frm, "Unit(1)" ), "arcseconds" );
   check_text( "HPC", astGetC( frm, "Unit(2)" ), "arcseconds" );
   check( "HPC Direction(1)", astGetI( frm, "Direction(1)" ), 1, 0.0 );
   check( "HPC Direction(2)", astGetI( frm, "Direction(2)" ), 1, 0.0 );
   check( "HPC NegLon", astGetI( frm, "NegLon" ), 1, 0.0 );

/* Values are in arcseconds, with two decimal places unless Digits is set. */
   value = 163.6*D2R/3600.0;
   check_text( "HPC", astFormat( frm, 1, value ), "163.60" );
   check_text( "HPC", astFormat( frm, 2, value ), "163.60" );
   check( "HPC", astUnformat( frm, 1, "-20.5", &value ), 5, 0.0 );
   check( "HPC", value, -20.5*D2R/3600.0, 1.0E-14 );
   astSet( frm, "Digits=9" );
   check_text( "HPC", astGetC( frm, "Format(1)" ), "s.4" );
   astSet( frm, "Digits=3" );
   check_text( "HPC", astGetC( frm, "Format(1)" ), "s" );
   astClear( frm, "Digits" );

/* Longitudes to the east of the centre of the Sun. */
   check_negative( "HPC", (AstFrame *) frm );
   fs = astConvert( icrs, frm, " " );
   check_negative( "HPC from astConvert", astGetFrame( fs, AST__CURRENT ) );
   fs = astFindFrame( gal, frm, " " );
   check_negative( "HPC from astFindFrame", astGetFrame( fs, AST__CURRENT ) );
   fs = image( icrs );
   astSet( fs, "System=HPC" );
   check_negative( "HPC from astSet", astGetFrame( fs, AST__CURRENT ) );
   astSet( frm, "NegLon=0" );
   check( "HPC NegLon", astGetI( frm, "NegLon" ), 0, 0.0 );

/* The longitude is an angle around the reference point if that is a pole. */
   astClear( frm, "NegLon" );
   astSet( frm, "SkyRefIs=Pole" );
   check( "HPC NegLon, SkyRefIs=Pole", astGetI( frm, "NegLon" ), 0, 0.0 );
   astSet( frm, "SkyRefIs=Origin" );
   check( "HPC NegLon, SkyRefIs=Origin", astGetI( frm, "NegLon" ), 1, 0.0 );

   frm = helio( "HPR", "UseDefs=1" );
   check_text( "HPR", astGetC( frm, "System" ), "HPR" );
   check_text( "HPR", astGetC( frm, "Title" ),
               "Helioprojective-Radial coordinates; epoch J2022.81266" );
   check_text( "HPR", astGetC( frm, "Label(1)" ),
               "Helioprojective-Radial longitude" );
   check_text( "HPR", astGetC( frm, "Label(2)" ),
               "Helioprojective-Radial latitude" );
   check_text( "HPR", astGetC( frm, "Symbol(1)" ), "Psi" );
   check_text( "HPR", astGetC( frm, "Symbol(2)" ), "Delta" );
   check_text( "HPR", astGetC( frm, "Unit(1)" ), "degrees" );
   check_text( "HPR", astGetC( frm, "Unit(2)" ), "degrees" );
   check_text( "HPR", astFormat( frm, 1, psi*D2R ), "213.6901" );
   check_text( "HPR", astFormat( frm, 2, delta*D2R ), "-89.8498" );
   check( "HPR NegLon", astGetI( frm, "NegLon" ), 0, 0.0 );

/* A description of the axes is kept by astFindFrame if the system does not
   change, but does not apply to a different system. */
   frm = helio( "HPC", "Label(1)=Solar X,Symbol(1)=X,Format(1)=s.1" );
   fs = astFindFrame( frm, helio( "HPC", cases[ 1 ].obs ), " " );
   check_text( "HPC to HPC", astGetC( fs, "Label(1)" ), "Solar X" );
   check_vector( "HPC to HPC", fs, craft_vec, 0.0 );
   fs = astFindFrame( frm, gal, " " );
   check_text( "HPC to galactic", astGetC( fs, "Label(1)" ),
               "Galactic longitude" );
   check_text( "HPC to galactic", astGetC( fs, "Symbol(1)" ), "l" );
   check_text( "HPC to galactic", astGetC( fs, "Unit(1)" ), "degrees" );
   fs = astFindFrame( frm, helio( "HPR", "UseDefs=1" ), " " );
   check_text( "HPC to HPR", astGetC( fs, "Symbol(1)" ), "Psi" );
   gal = astSkyFrame( "System=GALACTIC,Direction(1)=0,Format(1)=d.2" );
   fs = astFindFrame( gal, helio( "HPC", "UseDefs=1" ), " " );
   check( "Galactic to HPC", astGetI( fs, "Direction(1)" ), 1, 0.0 );
   check_text( "Galactic to HPC", astGetC( fs, "Unit(1)" ), "arcseconds" );
   astEnd;
}

/* The cards of an image of the Sun with pixels of 1 arcsecond, without a date
   or an observer. */
#define HPC_CARDS \
   "NAXIS   = 2\n" \
   "NAXIS1  = 1024\n" \
   "NAXIS2  = 1024\n" \
   "CTYPE1  = 'HPLN-TAN'\n" \
   "CTYPE2  = 'HPLT-TAN'\n" \
   "CUNIT1  = 'arcsec'\n" \
   "CUNIT2  = 'arcsec'\n" \
   "CRPIX1  = 512.5\n" \
   "CRPIX2  = 512.5\n" \
   "CRVAL1  = 0.0\n" \
   "CRVAL2  = 0.0\n" \
   "CDELT1  = 1.0\n" \
   "CDELT2  = 1.0\n"

/* The same, with the date of the reference positions and the solar radius. */
#define SUN_CARDS \
   HPC_CARDS \
   "DATE-AVG= '2022-10-24T19:47:33'\n" \
   "RSUN_REF= 695700000.0\n"

/* The cards of a spectral image, with the axes in the order used by DKIST. */
#define DKIST_CARDS \
   "NAXIS   = 3\n" \
   "NAXIS1  = 1024\n" \
   "NAXIS2  = 100\n" \
   "NAXIS3  = 1024\n" \
   "CTYPE1  = 'HPLT-TAN'\n" \
   "CTYPE2  = 'AWAV'\n" \
   "CTYPE3  = 'HPLN-TAN'\n" \
   "CUNIT1  = 'arcsec'\n" \
   "CUNIT2  = 'nm'\n" \
   "CUNIT3  = 'arcsec'\n" \
   "CRPIX1  = 512.5\n" \
   "CRPIX2  = 1.0\n" \
   "CRPIX3  = 512.5\n" \
   "CRVAL1  = 0.0\n" \
   "CRVAL2  = 630.0\n" \
   "CRVAL3  = 0.0\n" \
   "CDELT1  = 1.0\n" \
   "CDELT2  = 0.01\n" \
   "CDELT3  = 1.0\n" \
   "DATE-AVG= '2022-10-24T19:47:33'\n"

/* The cards that give the position of a telescope on the ground. */
#define GROUND_CARDS \
   "OBSGEO-X= -5466045.256954942\n" \
   "OBSGEO-Y= -2404388.737412784\n" \
   "OBSGEO-Z= 2242133.887690042\n"

/* The cards that give the position of each observer in "cases". */
static const char *const observer_cards[ 4 ] = {
   "",
   "DSUN_OBS= 9.3489464E10\nHGLN_OBS= -21.8\nHGLT_OBS= 3.5\n",
   "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
   GROUND_CARDS
};

/* The pixel coordinates of the two points. */
static const double pixel_x[ 2 ] = { 812.5, -87.5 };
static const double pixel_y[ 2 ] = { 62.5, 712.5 };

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

/* Read a header given as two strings of cards. */
static AstFrameSet *read_header( const char *cards, const char *more,
                                 AstFitsChan **fc ) {
   *fc = astFitsChan( NULL, NULL, " " );
   put_cards( *fc, cards );
   put_cards( *fc, more );
   astClear( *fc, "Card" );
   return astRead( *fc );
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

/* Check the sky position, in degrees, of the pixel at the first or second
   point. */
static void check_pixel( const char *what, AstFrameSet *fs, int point,
                         double lon, double lat, double tol ) {
   double got[ 2 ] = { AST__BAD, AST__BAD };

   if( fs ) astTran2( fs, 1, pixel_x + point, pixel_y + point, 1, got,
                      got + 1 );
   got[ 0 ] /= D2R;
   got[ 1 ] /= D2R;
   check_sky( what, got, lon, lat, tol );
}

/* The accuracy, in metres, of the reference position of the second spacecraft,
   which a header gives by its Carrington longitude. */
#define LONTOL 3.0E4

/* Read helioprojective headers, for each way of giving the observer. */
static void test_read( void ) {
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstFrameSet *icrs;
   AstSkyFrame *sf;
   double pix[ 2 ];
   double sky[ 2 ];
   double x;
   double y;
   int i;
   int j;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      fs = read_header( SUN_CARDS, observer_cards[ i ], &fc );
      if( !fs ) {
         check( "read", 0, 1, 0.0 );
         continue;
      }
      check_text( "read", astGetC( fs, "System" ), "HPC" );
      check( "read", warnings_about( fc, "_OBS" ), 0, 0.0 );
      check( "read", warnings_about( fc, "RSUN_REF" ), 0, 0.0 );
      check( "read", astGetD( fs, "SunRadius" ), 6.957E8, 0.0 );

      sf = astSkyFrame( "System=ICRS" );
      icrs = astFindFrame( fs, sf, " " );
      for( j = 0; j < 2; j++ ) {
         check_pixel( observer_cards[ i ], fs, j, tx[ j ], ty[ j ], REFTOL );
         check_pixel( observer_cards[ i ], icrs, j, cases[ i ].icrs[ j ][ 0 ],
                      cases[ i ].icrs[ j ][ 1 ], REFTOL );
      }

/* The observer attributes. */
      check_vector( "read", fs, i == 1 ? craft_vec : i == 2 ? other_vec : NULL,
                    i == 2 ? LONTOL : 1.0 );
      check( "read", astTest( fs, "ObsLon" ), i == 3, 0.0 );
   }

/* Longitudes are positive to the west, so a pixel east of the centre of the
   disc has a negative longitude. */
   fs = read_header( SUN_CARDS, "", &fc );
   if( fs ) {
      x = 212.5;
      y = 512.5;
      astTran2( fs, 1, &x, &y, 1, sky, sky + 1 );
      astNorm( astGetFrame( fs, AST__CURRENT ), sky );
      check( "east", sky[ 0 ], -300.0*D2R/3600.0, 1.0E-8 );
      astTran2( fs, 1, sky, sky + 1, 0, pix, pix + 1 );
      check( "east x", pix[ 0 ], x, 1.0E-8 );
      check( "east y", pix[ 1 ], y, 1.0E-8 );
   }
   astEnd;
}

/* Read a solar header with some other cards, and check that the number of
   warnings about the given text is or is not zero. */
static AstFrameSet *read_sun( const char *more, const char *text, int warned ) {
   AstFitsChan *fc;
   AstFrameSet *fs = read_header( SUN_CARDS, more, &fc );

   check( more, fs != NULL, 1, 0.0 );
   check( more, warnings_about( fc, text ) > 0, warned, 0.0 );
   check_error( more, 0 );
   return fs;
}

/* A header with cards that cannot be used, and which give no observer. */
static void check_ignored( const char *more, const char *text, int warned ) {
   AstFrameSet *fs = read_sun( more, text, warned );

   if( fs ) {
      check_vector( more, fs, NULL, 0.0 );
   }
}

/* A solar header with cards that give the direction of the first spacecraft
   but not a usable distance, which is then taken to be 1 au. */
static void check_no_distance( const char *more ) {
   AstFrameSet *fs = read_sun( more, "1 au", 1 );
   double want[ 3 ];
   int i;

   for( i = 0; i < 3; i++ ) {
      want[ i ] = craft_vec[ i ]*( 1.495978707E11/9.3489464E10 );
   }
   check_vector( more, fs, want, 1.0 );
}

/* Get the observer from a header without a date or observer to which some
   cards are added. */
static void read_observer( const char *more, double *vec ) {
   AstFitsChan *fc;
   AstFrameSet *fs = read_header( HPC_CARDS, more, &fc );

   check( more, fs && astTest( fs, "ObsX" ), 1, 0.0 );
   check_error( more, 0 );
   vec[ 0 ] = fs ? astGetD( fs, "ObsX" ) : AST__BAD;
   vec[ 1 ] = fs ? astGetD( fs, "ObsY" ) : AST__BAD;
   vec[ 2 ] = fs ? astGetD( fs, "ObsZ" ) : AST__BAD;
}

/* Check that two such headers have the same observer. */
static void check_observers( const char *what, const char *cards1,
                             const char *cards2 ) {
   double vec1[ 3 ];
   double vec2[ 3 ];
   int i;

   read_observer( cards1, vec1 );
   read_observer( cards2, vec2 );
   for( i = 0; i < 3; i++ ) check( what, vec1[ i ], vec2[ i ], 1.0 );
}

/* The position of an observer given in heliographic coordinates depends on the
   date. */
static void test_read_dates( void ) {
   static const char *const bad_date[ 4 ] = {
      "MJD-OBS = 'nan'\n", "MJD-OBS = 'inf'\n", "MJD-OBS = 1.0E200\n",
      "MJD-OBS = 1.0E300\n"
   };
   static const char *const equinox[ 3 ] = {
      "EQUINOX = 1950.0\n", "RADESYS = 'FK5'\n", "EQUINOX = 1.0E300\n"
   };
   static const char *const radec =
      "CTYPE1  = 'RA---TAN'\nCTYPE2  = 'DEC--TAN'\nCRPIX1  = 512.5\n"
      "CRPIX2  = 512.5\nCRVAL1  = 189.8\nCRVAL2  = -0.9\n"
      "CDELT1  = -0.0003\nCDELT2  = 0.0003\n";
   AstFitsChan *fc;
   AstFrameSet *fs;
   char cards[ 200 ];
   double vec[ 3 ];
   int i;
   int j;

   astBegin;

/* With no date, the default Epoch is used. */
   for( j = 1; j < 3; j++ ) {
      snprintf( cards, sizeof( cards ),
                "%sTIMESYS = 'TDB'\nMJD-AVG = 51544.5\n",
                observer_cards[ j ] );
      check_observers( "no date", observer_cards[ j ], cards );
   }

/* The date can be in another timescale. TAI was 37 seconds ahead of UTC. */
   for( j = 1; j < 3; j++ ) {
      snprintf( cards, sizeof( cards ),
                "%sTIMESYS = 'TAI'\nDATE-AVG= '2022-10-24T19:48:10'\n",
                observer_cards[ j ] );
      read_observer( cards, vec );
      for( i = 0; i < 3; i++ ) {
         check( "TAI", vec[ i ], j == 1 ? craft_vec[ i ] : other_vec[ i ],
                j == 1 ? 1.0 : LONTOL );
      }
   }

/* The equinox says nothing about the date, since these coordinates do not
   have one. */
   for( i = 0; i < 3; i++ ) {
      snprintf( cards, sizeof( cards ), "%s%s", observer_cards[ 2 ],
                equinox[ i ] );
      fs = read_header( HPC_CARDS, cards, &fc );
      check( equinox[ i ], fs && !astTest( fs, "Epoch" ), 1, 0.0 );
      check( equinox[ i ], astWarnings( fc ) == NULL, 1, 0.0 );
      check_observers( equinox[ i ], cards, observer_cards[ 2 ] );
   }

/* For equatorial coordinates with no date, the equinox gives the Epoch, which
   may be unusable. */
   snprintf( cards, sizeof( cards ), "%s%s", observer_cards[ 2 ],
             equinox[ 2 ] );
   fs = read_header( radec, cards, &fc );
   check( "equinox", fs != NULL, 1, 0.0 );
   check_error( "equinox", 0 );
   check( "equinox", warnings_about( fc, "equinox of the header" ) > 0, 1, 0.0 );

/* A date from which no position can be found. */
   for( i = 0; i < 4; i++ ) {
      for( j = 1; j < 3; j++ ) {
         snprintf( cards, sizeof( cards ), "%s%s", observer_cards[ j ],
                   bad_date[ i ] );
         fs = read_header( HPC_CARDS, cards, &fc );
         check( bad_date[ i ], fs != NULL, 1, 0.0 );
         check_error( bad_date[ i ], 0 );
         check( bad_date[ i ], warnings_about( fc, "date" ) > 0, 1, 0.0 );
         if( fs ) check_vector( bad_date[ i ], fs, NULL, 0.0 );
      }
   }
   astEnd;
}

/* Headers in which the distance of the observer is missing or unusable. */
static void test_read_no_distance( void ) {
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstFrameSet *ref;
   AstFrameSet *icrs;
   AstFrameSet *icrsref;
   AstSkyFrame *sf;
   double got[ 2 ];
   double want[ 2 ];
   char cards[ 300 ];
   int j;

   astBegin;
   check_no_distance( "DSUN_OBS= 1.5E8\nHGLN_OBS= -21.8\nHGLT_OBS= 3.5\n" );
   check_no_distance( "HGLN_OBS= -21.8\nHGLT_OBS= 3.5\n" );
   check_no_distance( "DSUN_OBS= 'N/A'\nHGLN_OBS= -21.8\nHGLT_OBS= 3.5\n" );

/* The Stonyhurst position is used if it is complete, even if there is also a
   Carrington one. */
   check_no_distance( "HGLN_OBS= -21.8\nHGLT_OBS= 3.5\nCRLN_OBS= 120.0\n"
                      "CRLT_OBS= 4.9\n" );

/* A Carrington position is not used without a distance. */
   check_ignored( "CRLN_OBS= 120.0\nCRLT_OBS= 4.9\n", "needs DSUN_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E8\nCRLN_OBS= 120.0\nHGLT_OBS= 4.9\n",
                  "needs DSUN_OBS", 1 );
   check_ignored( "HGLN_OBS= -21.8\nCRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
                  "needs DSUN_OBS", 1 );

/* A header from KCor, on Mauna Loa, which gives only a Carrington position. */
   fs = read_header( HPC_CARDS "DATE-OBS= '2018-12-09T18:03:05'\n",
                     "CRLN_OBS= 141.545\nCRLT_OBS= -0.200\n", &fc );
   check( "KCor", fs != NULL, 1, 0.0 );
   check( "KCor", warnings_about( fc, "needs DSUN_OBS" ) > 0, 1, 0.0 );
   ref = read_header( HPC_CARDS "DATE-OBS= '2018-12-09T18:03:05'\n", "", &fc );
   if( fs && ref ) {
      check_vector( "KCor", fs, NULL, 0.0 );
      sf = astSkyFrame( "System=ICRS" );
      icrs = astFindFrame( fs, sf, " " );
      icrsref = astFindFrame( ref, sf, " " );
      for( j = 0; j < 2; j++ ) {
         astTran2( icrsref, 1, pixel_x + j, pixel_y + j, 1, want, want + 1 );
         want[ 0 ] /= D2R;
         want[ 1 ] /= D2R;
         check_pixel( "KCor", icrs, j, want[ 0 ], want[ 1 ], REFTOL );
      }
   }

/* The position of the observatory is then used if the header gives it. */
   snprintf( cards, sizeof( cards ), "%sCRLN_OBS= 141.545\nCRLT_OBS= -0.200\n",
             observer_cards[ 3 ] );
   fs = read_sun( cards, "needs DSUN_OBS", 1 );
   if( fs ) {
      check_vector( "OBSGEO", fs, NULL, 0.0 );
      check( "OBSGEO", astTest( fs, "ObsLon" ), 1, 0.0 );
      sf = astSkyFrame( "System=ICRS" );
      icrs = astFindFrame( fs, sf, " " );
      for( j = 0; j < 2; j++ ) {
         check_pixel( "OBSGEO", icrs, j, cases[ 3 ].icrs[ j ][ 0 ],
                      cases[ 3 ].icrs[ j ][ 1 ], REFTOL );
      }
   }

/* A header from Aditya-L1, with the distance and radius in kilometres. */
   fs = read_header( HPC_CARDS "DATE-OBS= '2024-06-28T18:21:33.178'\n",
                     "DSUN_OBS= 150808081.0144525\n"
                     "HGLN_OBS= 0.034228228097929345\n"
                     "HGLT_OBS= 2.6096464435400217\nRSUN_REF= 695700.0\n",
                     &fc );
   check( "Aditya-L1", fs != NULL, 1, 0.0 );
   ref = read_header( HPC_CARDS "DATE-OBS= '2024-06-28T18:21:33.178'\n",
                      "DSUN_OBS= 150808081014.4525\n"
                      "HGLN_OBS= 0.034228228097929345\n"
                      "HGLT_OBS= 2.6096464435400217\nRSUN_REF= 695700000.0\n",
                      &fc );
   if( fs && ref ) {
      check( "Aditya-L1", hypot( hypot( astGetD( fs, "ObsX" ),
                                        astGetD( fs, "ObsY" ) ),
                                 astGetD( fs, "ObsZ" ) ), 1.495978707E11, 1.0 );
      check( "Aditya-L1", astTest( fs, "SunRadius" ), 0, 0.0 );
      sf = astSkyFrame( "System=ICRS" );
      icrs = astFindFrame( fs, sf, " " );
      icrsref = astFindFrame( ref, sf, " " );
      for( j = 0; j < 2; j++ ) {
         astTran2( icrsref, 1, pixel_x + j, pixel_y + j, 1, want, want + 1 );
         want[ 0 ] /= D2R;
         want[ 1 ] /= D2R;
         check_pixel( "Aditya-L1", icrs, j, want[ 0 ], want[ 1 ], REFTOL );
         astTran2( fs, 1, pixel_x + j, pixel_y + j, 1, got, got + 1 );
         check( "Aditya-L1", got[ 0 ] != AST__BAD, 1, 0.0 );
      }
   }
   astEnd;
}

/* A primary helioprojective description with an alternate description of the
   same pixels in ICRS coordinates. */
static void test_read_alternate( void ) {
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstFrameSet *icrs;
   AstFrame *sf;
   char cards[ 1000 ];
   double angle;
   double dec[ 2 ];
   double ra[ 2 ];
   double centre[ 2 ];
   double north[ 2 ];
   double x[ 2 ] = { 512.5, 512.5 };
   double y[ 2 ] = { 512.5, 612.5 };
   int i;
   int ialt = 0;
   int iprimary = 0;

   astBegin;

/* Find the ICRS position of the centre of the image, and the position angle
   of the pixel Y axis there. */
   fs = read_header( SUN_CARDS, observer_cards[ 1 ], &fc );
   sf = (AstFrame *) astSkyFrame( "System=ICRS" );
   icrs = astFindFrame( fs, sf, " " );
   if( !icrs ) {
      check( "alternate", 0, 1, 0.0 );
      astEnd;
      return;
   }
   astTran2( icrs, 2, x, y, 1, ra, dec );
   centre[ 0 ] = ra[ 0 ];
   centre[ 1 ] = dec[ 0 ];
   north[ 0 ] = ra[ 1 ];
   north[ 1 ] = dec[ 1 ];
   angle = astAxAngle( sf, centre, north, 2 );

/* The pixel X axis points to the west on the Sun. */
   snprintf( cards, sizeof( cards ),
             "%sRADESYSA= 'ICRS'\nCTYPE1A = 'RA---TAN'\n"
             "CTYPE2A = 'DEC--TAN'\nCRPIX1A = 512.5\nCRPIX2A = 512.5\n"
             "CRVAL1A = %.15g\nCRVAL2A = %.15g\n"
             "CD1_1A  = %.15g\nCD1_2A  = %.15g\n"
             "CD2_1A  = %.15g\nCD2_2A  = %.15g\n", observer_cards[ 1 ],
             centre[ 0 ]/D2R, centre[ 1 ]/D2R, -cos( angle )/3600.0,
             sin( angle )/3600.0, sin( angle )/3600.0, cos( angle )/3600.0 );
   fs = read_header( SUN_CARDS, cards, &fc );
   check( "alternate", fs != NULL, 1, 0.0 );
   if( fs ) {
      for( i = 1; i <= astGetI( fs, "Nframe" ); i++ ) {
         const char *ident = astGetC( astGetFrame( fs, i ), "Ident" );
         if( !strcmp( ident, "A" ) ) ialt = i;
         if( !strcmp( ident, " " ) && i > 1 ) iprimary = i;
      }
      check( "alternate", ialt && iprimary, 1, 0.0 );
      check( "alternate",
             astConvert( astGetFrame( fs, iprimary ),
                         astGetFrame( fs, ialt ), "SKY" ) != NULL, 1, 0.0 );
      astSetI( fs, "Current", ialt );
      check_text( "alternate", astGetC( fs, "System" ), "ICRS" );
      check_vector( "alternate", fs, craft_vec, 1.0 );
      astSet( fs, "System=HPC" );
      for( i = 0; i < 2; i++ ) {
         check_pixel( "alternate as HPC", fs, i, tx[ i ], ty[ i ], REFTOL );
      }
   }
   astEnd;
}

/* Headers that do not give an observer in the usual way. */
static void test_read_odd( void ) {
   static const char *const blank[ 6 ] = {
      "DSUN_OBS=\n", "HGLN_OBS=\n", "HGLT_OBS=\n", "CRLN_OBS=\n",
      "CRLT_OBS=\n", "RSUN_REF=\n"
   };
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstFrameSet *icrs;
   double got[ 3 ];
   double pix[ 3 ];
   AstSkyFrame *sf;
   char cards[ 300 ];
   int i;
   int j;

   astBegin;

/* No date and no observer. */
   fs = read_header( HPC_CARDS, "", &fc );
   check( "no date", fs != NULL, 1, 0.0 );
   if( fs ) check_vector( "no date", fs, NULL, 0.0 );

/* Values that the attributes do not allow, or that are not plausible. */
   check_ignored( "DSUN_OBS= 1.5E8\n", "DSUN_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nHGLN_OBS= 0.0\nHGLT_OBS= 9999\n",
                  "HGLT_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nCRLN_OBS= 0.0\nCRLT_OBS= -90.5\n",
                  "CRLT_OBS", 1 );
   fs = read_sun( "RSUN_REF= 695700.0\n", "RSUN_REF", 1 );
   if( fs ) check( "RSUN_REF in km", astTest( fs, "SunRadius" ), 0, 0.0 );
   fs = read_header( HPC_CARDS, "RSUN_REF= 6.96E8\n", &fc );
   if( fs ) check( "RSUN_REF", astGetD( fs, "SunRadius" ), 6.96E8, 0.0 );

/* An observer that is only partly given. */
   check_ignored( "DSUN_OBS= 1.5E11\n", "_OBS", 0 );
   check_ignored( "HGLT_OBS= 3.5\n", "_OBS", 0 );
   check_ignored( "DSUN_OBS= 1.5E11\nHGLN_OBS= -21.8\n", "needs HGLT_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nCRLN_OBS= 120.0\n",
                  "needs CRLT_OBS or HGLT_OBS", 1 );
   check_ignored( "HGLN_OBS= -21.8\n", "needs HGLT_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nHGLN_OBS= -21.8\nCRLT_OBS= 4.9\n",
                  "needs HGLT_OBS", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nHGLN_OBS= 'N/A'\nHGLT_OBS= 3.5\n",
                  "longitude", 1 );
   check_ignored( "DSUN_OBS= 1.5E11\nCRLN_OBS= 'N/A'\nCRLT_OBS= 3.5\n",
                  "longitude", 1 );

/* The observer on the Earth is then used if the header gives one. */
   snprintf( cards, sizeof( cards ),
             "%sDSUN_OBS= 1.5E11\nHGLN_OBS= 'N/A'\nHGLT_OBS= 3.5\n",
             observer_cards[ 3 ] );
   fs = read_sun( cards, "longitude", 1 );
   if( fs ) {
      check_vector( "OBSGEO", fs, NULL, 0.0 );
      check( "OBSGEO", astTest( fs, "ObsLon" ), 1, 0.0 );
      sf = astSkyFrame( "System=ICRS" );
      icrs = astFindFrame( fs, sf, " " );
      for( j = 0; j < 2; j++ ) {
         check_pixel( "OBSGEO", icrs, j, cases[ 3 ].icrs[ j ][ 0 ],
                      cases[ 3 ].icrs[ j ][ 1 ], REFTOL );
      }
   }

/* The Stonyhurst position is used if both are given. */
   fs = read_sun( "DSUN_OBS= 9.3489464E10\nHGLN_OBS= -21.8\nHGLT_OBS= 3.5\n"
                  "CRLN_OBS= 120.0\nCRLT_OBS= 4.9\n", "_OBS", 0 );
   if( fs ) {
      check_vector( "both", fs, craft_vec, 1.0 );
   }

/* A Carrington longitude with a Stonyhurst latitude. */
   fs = read_sun( "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nHGLT_OBS= 4.9\n",
                  "_OBS", 0 );
   if( fs ) {
      check_vector( "SDO", fs, other_vec, LONTOL );
   }

/* A card with no value is treated as absent. */
   for( i = 0; i < 6; i++ ) {
      fs = read_header( HPC_CARDS, blank[ i ], &fc );
      check( blank[ i ], fs != NULL, 1, 0.0 );
      check_error( blank[ i ], 0 );
      check( blank[ i ], warnings_about( fc, "_OBS" ), 0, 0.0 );
      check( blank[ i ], warnings_about( fc, "RSUN_REF" ), 0, 0.0 );
      if( fs ) {
         check_vector( blank[ i ], fs, NULL, 0.0 );
         check( blank[ i ], astTest( fs, "SunRadius" ), 0, 0.0 );
      }
   }

/* The warnings have a name, which is included by default. */
   fc = astFitsChan( NULL, NULL, " " );
   check( "Warnings", strstr( astGetC( fc, "Warnings" ), "BadSunObs" ) != NULL,
          1, 0.0 );
   check( "AllWarnings",
          strstr( astGetC( fc, "AllWarnings" ), "badsunobs" ) != NULL, 1, 0.0 );

/* The axes in the order used by DKIST. */
   fs = read_header( DKIST_CARDS, observer_cards[ 1 ], &fc );
   check( "DKIST", fs != NULL, 1, 0.0 );
   if( fs ) {
      icrs = astCopy( fs );
      astSet( icrs, "System(1)=ICRS" );
      check_error( "DKIST", 0 );
      check_text( "DKIST", astGetC( icrs, "System(3)" ), "ICRS" );
      for( j = 0; j < 2; j++ ) {
         pix[ 0 ] = pixel_y[ j ];
         pix[ 1 ] = 1.0;
         pix[ 2 ] = pixel_x[ j ];
         astTranN( icrs, 1, 3, 1, pix, 1, 3, 1, got );
         pix[ 0 ] = got[ 2 ]/D2R;
         pix[ 1 ] = got[ 0 ]/D2R;
         check_sky( "DKIST", pix, cases[ 1 ].icrs[ j ][ 0 ],
                    cases[ 1 ].icrs[ j ][ 1 ], REFTOL );
      }
   }

/* Helioprojective-radial coordinates. */
   fs = read_header( "NAXIS   = 2\nCTYPE1  = 'HRLN-ARC'\n"
                     "CTYPE2  = 'HRLT-ARC'\nCRPIX1  = 1.0\nCRPIX2  = 1.0\n"
                     "CRVAL1  = 0.0\nCRVAL2  = -90.0\nCDELT1  = 0.01\n"
                     "CDELT2  = 0.01\n", "", &fc );
   check( "HRLN", fs != NULL, 1, 0.0 );
   if( fs ) check_text( "HRLN", astGetC( fs, "System" ), "HPR" );
   astEnd;
}

/* The attributes that define a helioprojective system, with the difference
   allowed between a value and the same value read from a header. Those with no
   such value cannot be read as numbers, and are compared as text. */
static const struct {
   const char *name;
   double tol;
} defining[] = {
   { "Epoch", 1.0E-10 },
   { "ObsX", 0.5 },
   { "ObsY", 0.5 },
   { "ObsZ", 0.5 },
   { "SunRadius", 1.0E-5 },
   { "ObsLon", 0.0 },
   { "ObsLat", 0.0 },
   { "ObsAlt", 1.0E-5 }
};

/* Get the value of NegLon for the longitude axis of a SkyFrame. */
static int neg_lon( AstFrame *frm ) {
   char name[ 20 ];
   snprintf( name, sizeof( name ), "NegLon(%d)", astGetI( frm, "LonAxis" ) );
   return astGetI( frm, name );
}

/* Check that two Frames have the same system, date and observer, given by
   the same attributes. The test of astEqual does not include these. */
static void check_attributes( const char *what, AstFrame *got,
                              AstFrame *want ) {
   const char *name;
   char text[ 200 ];
   int i;

   if( !got || !want ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   snprintf( text, sizeof( text ), "%s", astGetC( want, "System" ) );
   check_text( what, astGetC( got, "System" ), text );
   for( i = 0; i < (int)( sizeof( defining )/sizeof( *defining ) ); i++ ) {
      name = defining[ i ].name;
      snprintf( text, sizeof( text ), "%s: %s", what, name );
      check( text, astTest( got, name ), astTest( want, name ), 0.0 );
      if( defining[ i ].tol > 0.0 ) {
         check( text, astGetD( got, name ), astGetD( want, name ),
                defining[ i ].tol );
      } else {
         snprintf( text, sizeof( text ), "%s", astGetC( want, name ) );
         check_text( what, astGetC( got, name ), text );
      }
   }
   check( what, neg_lon( got ), neg_lon( want ), 0.0 );
}

/* The largest difference allowed, in radians, between a position and the same
   position after a FrameSet has been written and read. */
#define TRIPTOL 1.0E-10

/* Check that two FrameSets give the same ICRS positions to some pixels, with
   a tolerance in radians. The arguments "axes1" and "axes2" are the one-based
   indices of the longitude and latitude axes in the current Frames. */
static void check_icrs( const char *what, AstFrameSet *fs1, const int *axes1,
                        AstFrameSet *fs2, const int *axes2, double tol ) {
   static const double pixels[ 4 ][ 3 ] = {
      { 512.5, 512.5, 1.0 }, { 812.5, 62.5, 2.0 },
      { 87.5, 712.5, 3.0 }, { 100.0, 100.0, 4.0 }
   };
   AstFrameSet *fs[ 2 ];
   AstSkyFrame *sky;
   const int *axes[ 2 ];
   char setting[ 50 ];
   double out[ 3 ];
   double pos[ 2 ][ 2 ];
   int i;
   int j;

   if( !fs1 || !fs2 ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   sky = astSkyFrame( " " );
   axes[ 0 ] = axes1;
   axes[ 1 ] = axes2;
   fs[ 0 ] = astCopy( fs1 );
   fs[ 1 ] = astCopy( fs2 );
   for( i = 0; i < 2; i++ ) {
      snprintf( setting, sizeof( setting ), "System(%d)=ICRS",
                axes[ i ][ 0 ] );
      astSet( fs[ i ], "%s", setting );
   }
   for( j = 0; j < 4; j++ ) {
      for( i = 0; i < 2; i++ ) {
         astTranN( fs[ i ], 1, astGetI( fs[ i ], "Nin" ), 1, pixels[ j ], 1,
                   astGetI( fs[ i ], "Nout" ), 1, out );
         pos[ i ][ 0 ] = out[ axes[ i ][ 0 ] - 1 ];
         pos[ i ][ 1 ] = out[ axes[ i ][ 1 ] - 1 ];
      }
      check( what, pos[ 0 ][ 0 ] != AST__BAD, 1, 0.0 );
      check( what, astDistance( sky, pos[ 0 ], pos[ 1 ] ), 0.0, tol );
   }
}

/* The same, for the Frames of two-dimensional images. Also check the
   attributes of the current Frames. */
static void check_round( const char *what, AstFrameSet *got,
                         AstFrameSet *want, double tol ) {
   int axes[ 2 ][ 2 ];

   if( !got || !want ) {
      check( what, 0, 1, 0.0 );
      return;
   }
   check_attributes( what, astGetFrame( got, AST__CURRENT ),
                     astGetFrame( want, AST__CURRENT ) );
   axes[ 0 ][ 0 ] = astGetI( got, "LonAxis" );
   axes[ 0 ][ 1 ] = 3 - axes[ 0 ][ 0 ];
   axes[ 1 ][ 0 ] = astGetI( want, "LonAxis" );
   axes[ 1 ][ 1 ] = 3 - axes[ 1 ][ 0 ];
   check_icrs( what, got, axes[ 0 ], want, axes[ 1 ], tol );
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

/* Check that a header has one card for a keyword, with the value of an
   attribute, if the attribute is set in the given Frame, and otherwise that
   it has none. If "frm" is NULL there must be none. */
static void check_card( AstFitsChan *fc, const char *name, AstFrame *frm,
                        const char *attrib ) {
   int there = frm && astTest( frm, attrib );
   double want = there ? astGetD( frm, attrib ) : AST__BAD;

   check( name, card_count( fc, name ), there, 0.0 );
   check( name, card_value( fc, name ), want,
          there ? 1.0E-13*fabs( want ) : 0.0 );
}

/* Check that the cards that give the solar observer describe the position in
   the given Frame at the date of the header, or are absent if it has none. If
   "frm" is NULL there must be none. */
static void check_observer_cards( AstFitsChan *fc, AstFrame *frm ) {
   static const char *const names[] = { "HGLN_OBS", "HGLT_OBS", "DSUN_OBS",
                                        "MJD-OBS", "TIMESYS" };
   AstFitsChan *copy;
   char card[ 81 ];
   double want[ 3 ];
   int i;
   int there = frm && astTest( frm, "ObsX" ) && astTest( frm, "ObsY" ) &&
               astTest( frm, "ObsZ" );

   for( i = 0; i < 3; i++ ) {
      check( names[ i ], card_count( fc, names[ i ] ), there, 0.0 );
   }
   check( "CRLN_OBS", card_count( fc, "CRLN_OBS" ), 0, 0.0 );
   check( "CRLT_OBS", card_count( fc, "CRLT_OBS" ), 0, 0.0 );
   if( !there ) return;

/* Use only these cards and the date. */
   copy = astFitsChan( NULL, NULL, " " );
   put_cards( copy, HPC_CARDS );
   astSetI( copy, "Card", astGetI( copy, "Ncard" ) + 1 );
   for( i = 0; i < 5; i++ ) {
      astClear( fc, "Card" );
      if( astFindFits( fc, names[ i ], card, 0 ) ) astPutFits( copy, card, 0 );
   }
   astClear( copy, "Card" );
   want[ 0 ] = astGetD( frm, "ObsX" );
   want[ 1 ] = astGetD( frm, "ObsY" );
   want[ 2 ] = astGetD( frm, "ObsZ" );
   check_vector( "observer cards", astRead( copy ), want, 2.0 );
}

/* Check the units of an axis of one description. "version" is its letter, or
   an empty string. They are always given for a helioprojective axis, and
   never for any other sky axis, for which degrees are assumed. */
static void check_unit( AstFitsChan *fc, int axis, const char *version,
                        int helio ) {
   char name[ 20 ];

   snprintf( name, sizeof( name ), "CUNIT%d%s", axis, version );
   check( name, card_count( fc, name ), helio, 0.0 );
   if( helio ) check_text( name, card_text( fc, name ), "deg" );
}

/* The same for the axes of a description that has only two. */
static void check_units( AstFitsChan *fc, const char *version, int helio ) {
   check_unit( fc, 1, version, helio );
   check_unit( fc, 2, version, helio );
}

/* Write a FrameSet to a FitsChan, after any cards it has. */
static int write_to( AstFitsChan *fc, AstFrameSet *fs, const char *encoding ) {
   int result;

   astSetC( fc, "Encoding", encoding );
   astClear( fc, "Card" );
   result = astWrite( fc, fs );
   check_error( encoding, 0 );
   return result;
}

/* Write a FrameSet as a FITS-WCS header. */
static AstFitsChan *write_header( const char *what, AstFrameSet *fs ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );

   check( what, fs ? write_to( fc, fs, "FITS-WCS" ) : 0, 1, 0.0 );
   return fc;
}

/* Read a header from its start. */
static AstFrameSet *read_back( AstFitsChan *fc ) {
   AstObject *result;

   astClear( fc, "Card" );
   result = astRead( fc );
   check_error( "read back", 0 );
   return (AstFrameSet *) result;
}

/* Write the FrameSets of test_read to new headers. */
static void test_write( void ) {
   static const char *const absent[] = {
      "RADESYS", "EQUINOX", "CTYPE1A", "HGLN_OBA", "DSUN_OBA"
   };
   AstFitsChan *fc;
   AstFrame *frm;
   AstFrameSet *back;
   AstFrameSet *fs;
   int i;
   int j;
   int swap;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      fs = read_header( SUN_CARDS, observer_cards[ i ], &fc );
      if( !fs ) {
         check( "write", 0, 1, 0.0 );
         continue;
      }
      frm = astGetFrame( fs, AST__CURRENT );
      fc = write_header( "write", fs );
      check_text( "CTYPE1", card_text( fc, "CTYPE1" ), "HPLN-TAN" );
      check_text( "CTYPE2", card_text( fc, "CTYPE2" ), "HPLT-TAN" );
      check_observer_cards( fc, frm );
      if( i == 1 ) {
         check( "HGLN_OBS", card_value( fc, "HGLN_OBS" ), -21.8, 1.0E-10 );
         check( "HGLT_OBS", card_value( fc, "HGLT_OBS" ), 3.5, 1.0E-10 );
         check( "DSUN_OBS", card_value( fc, "DSUN_OBS" ), 9.3489464E10, 0.01 );
      }
      check_card( fc, "RSUN_REF", frm, "SunRadius" );
      check( "RSUN_REF", card_count( fc, "RSUN_REF" ), 1, 0.0 );
      check( "MJD-OBS", card_count( fc, "MJD-OBS" ), 1, 0.0 );
      check( "OBSGEO-X", card_count( fc, "OBSGEO-X" ), i == 3, 0.0 );
      for( j = 0; j < (int)( sizeof( absent )/sizeof( *absent ) ); j++ ) {
         check( absent[ j ], card_count( fc, absent[ j ] ), 0, 0.0 );
      }

/* The units are degrees. */
      check( "CDELT1", card_value( fc, "CDELT1" ), 1.0/3600.0, 1.0E-15 );
      check_units( fc, "", 1 );

      back = read_back( fc );
      check_round( cases[ i ].obs, back, fs, TRIPTOL );

/* Helioprojective-radial coordinates. The centre of the Sun is a pole of
   the system, so either axis may be the first. */
      astSet( fs, "System=HPR" );
      fc = write_header( "write HPR", fs );
      swap = card_text( fc, "CTYPE1" ) &&
             !strcmp( card_text( fc, "CTYPE1" ), "HRLT-TAN" );
      check_text( "HRLN", card_text( fc, swap ? "CTYPE2" : "CTYPE1" ),
                  "HRLN-TAN" );
      check_text( "HRLT", card_text( fc, swap ? "CTYPE1" : "CTYPE2" ),
                  "HRLT-TAN" );
      check( "HPR reference", card_value( fc, swap ? "CRVAL1" : "CRVAL2" ),
             -90.0, 1.0E-9 );
      check_observer_cards( fc, frm );
      check_units( fc, "", 1 );
      check( "RADESYS", card_count( fc, "RADESYS" ), 0, 0.0 );
      check( "EQUINOX", card_count( fc, "EQUINOX" ), 0, 0.0 );
      back = read_back( fc );
      check_round( "write HPR", back, fs, TRIPTOL );
   }
   astEnd;
}

/* Create a SkyFrame from attribute settings separated by commas. */
static AstSkyFrame *sky_frame( const char *settings ) {
   AstSkyFrame *result = astSkyFrame( " " );
   set_all( (AstObject *) result, settings );
   return result;
}

/* Add an alternate description, whose coordinates are given by a Mapping
   from those of the current Frame, and leave the current Frame unchanged. */
static void add_alternate( AstFrameSet *fs, AstMapping *map,
                           const char *settings ) {
   int icurrent = astGetI( fs, "Current" );

   astAddFrame( fs, AST__CURRENT, map, sky_frame( settings ) );
   astSetI( fs, "Current", icurrent );
}

/* Get the index of the Frame that was read from the description with a given
   version letter, or zero if there is none. The base Frame is ignored. */
static int find_version( AstFrameSet *fs, const char *version ) {
   int i;

   for( i = 1; i <= astGetI( fs, "Nframe" ); i++ ) {
      if( i != astGetI( fs, "Base" ) &&
          !strcmp( astGetC( astGetFrame( fs, i ), "Ident" ), version ) ) {
         return i;
      }
   }
   return 0;
}

/* Check one description of a header that has been read against the Frame of
   the original FrameSet that it describes. Only a helioprojective Frame
   depends on the observer. */
static void check_version( const char *what, AstFrameSet *got,
                           const char *version, AstFrameSet *want,
                           int iframe, double tol ) {
   int iver = got ? find_version( got, version ) : 0;

   check( what, iver > 0, 1, 0.0 );
   if( iver > 0 ) {
      got = astCopy( got );
      want = astCopy( want );
      astSetI( got, "Current", iver );
      astSetI( want, "Current", iframe );

/* The radius of the Sun does not affect the coordinates. The header holds
   the first one only. */
      astClear( got, "SunRadius" );
      astClear( want, "SunRadius" );
      if( !strncmp( astGetC( want, "System" ), "HP", 2 ) ) {
         check_round( what, got, want, tol );
      } else {
         check_text( what, astGetC( got, "System" ), "ICRS" );
      }
   }
}

#define HPC_ "System=HPC," EPOCH
#define HPR_ "System=HPR," EPOCH
#define ICRS_ "System=ICRS," EPOCH

/* Images with a primary and an alternate description. */
static const struct {
   const char *primary;        /* The attributes of the primary SkyFrame */
   const char *alternate;      /* The attributes of the alternate SkyFrame */
   int written;                /* Is the alternate written? */
   const char *obs;            /* The solar observer that is written */
} pairs[] = {

/* The observer and date are the same. */
   { HPC_ "," CRAFT, HPC_ "," CRAFT, 1, CRAFT },
   { HPC_ "," CRAFT, HPR_ "," CRAFT, 1, CRAFT },
   { HPC_, HPC_, 1, "" },
   { HPC_ "," GROUND, HPC_ "," GROUND, 1, "" },
   { "System=HPC," CRAFT, "System=HPC," CRAFT, 1, CRAFT },
   { "System=ICRS", "System=HPC," CRAFT, 1, CRAFT },
   { "System=HPC,Epoch=2000.0," CRAFT, "System=HPC,Epoch=2000.0," CRAFT, 1,
     CRAFT },

/* This date is the default equinox, 2000 January 1.5 UTC. */
   { "System=HPC,Epoch=MJD 51544.50074287," CRAFT,
     "System=HPC,Epoch=MJD 51544.50074287," CRAFT, 1, CRAFT },

/* The observers are different. */
   { HPC_ "," CRAFT, HPC_ "," OTHER, 0, CRAFT },
   { HPC_ "," CRAFT, HPR_ "," OTHER, 0, CRAFT },
   { HPC_ "," CRAFT, HPC_, 0, CRAFT },
   { HPC_ "," CRAFT, HPC_ "," GROUND, 0, CRAFT },
   { HPC_, HPC_ "," CRAFT, 0, "" },
   { HPC_, HPC_ "," GROUND, 0, "" },
   { HPC_ "," GROUND, HPC_ "," CRAFT, 0, "" },
   { HPC_ "," GROUND, HPC_, 0, "" },

/* The dates are different. */
   { HPC_ "," CRAFT, "System=HPC,Epoch=2022.5," CRAFT, 0, CRAFT },
   { HPC_ "," CRAFT, "System=HPC," CRAFT, 0, CRAFT },
   { "System=HPC," CRAFT, HPC_ "," CRAFT, 0, CRAFT },
   { "System=ICRS", HPC_ "," CRAFT, 0, "" },
   { "System=ICRS," CRAFT, HPC_ "," CRAFT, 0, CRAFT },
   { "System=ICRS,Epoch=2022.5", HPC_ "," CRAFT, 0, "" },

/* The radius of the Sun does not affect a direction. */
   { HPC_ ",SunRadius=6.96E8," CRAFT, HPC_ "," CRAFT, 1, CRAFT },
   { HPC_ "," CRAFT, HPC_ ",SunRadius=6.96E8," CRAFT, 1, CRAFT },

/* Only one of the descriptions is helioprojective. */
   { ICRS_, HPC_ "," CRAFT, 1, CRAFT },
   { ICRS_ "," CRAFT, HPC_ "," CRAFT, 1, CRAFT },
   { ICRS_ "," GROUND, HPC_ "," GROUND, 1, "" },
   { ICRS_, HPC_, 1, "" },
   { ICRS_ "," OTHER, HPC_ "," CRAFT, 0, OTHER },
   { ICRS_ "," OTHER, HPC_, 0, OTHER },
   { ICRS_ "," GROUND, HPC_, 0, "" },
   { ICRS_, HPC_ "," GROUND, 0, "" },
   { HPC_ "," CRAFT, ICRS_ "," OTHER, 1, CRAFT },
   { HPC_, ICRS_ "," CRAFT, 1, "" },
   { HPC_ "," GROUND, ICRS_ "," CRAFT, 1, "" },

/* The observer is written for any system, and needs a complete position. It
   is the same in the header even if that has another date. */
   { ICRS_ "," CRAFT, ICRS_, 1, CRAFT },
   { ICRS_, ICRS_ "," CRAFT, 1, CRAFT },
   { ICRS_, "System=ICRS,Epoch=2015.5," CRAFT, 1, CRAFT },
   { "System=ICRS", ICRS_ "," CRAFT, 1, CRAFT },
   { ICRS_ ",ObsX=1.2E11", ICRS_, 1, "" },
   { ICRS_ ",ObsX=1.2E11,ObsY=1.0E10", ICRS_, 1, "" },
   { ICRS_ ",ObsY=1.2E11,ObsZ=1.0E10", ICRS_, 1, "" }
};

/* Create a FitsChan that can write an image using the "-TAB" algorithm. */
static AstFitsChan *tab_chan( void ) {
   AstFitsChan *result = astFitsChan( NULL, NULL, "TabOK=1" );

   astPutFits( result, "NAXIS1  = 1024", 0 );
   astPutFits( result, "NAXIS2  = 1024", 0 );
   return result;
}

/* The largest difference allowed, in radians, for the "-TAB" algorithm. */
#define TABTOL ( 0.1*D2R/3600.0 )

/* Create a Mapping between two sets of angles that is not linear. */
static AstMapping *bend( void ) {
   static const char *fwd = "u = x + 50*x*x";
   static const char *inv = "x = 0.01*(sqrt(1 + 200*u) - 1)";
   return (AstMapping *) astCmpMap( astMathMap( 1, 1, 1, &fwd, 1, &inv,
                                                "SimpFI=1,SimpIF=1" ),
                                    astUnitMap( 1, " " ), 0, " " );
}

/* Create a Mapping that changes a position by less than 1.0E-10 radians, so
   that the coordinates are linear to within the tolerance used by astWrite,
   but in which it cannot find a projection. */
static AstMapping *no_projection( int poly ) {
   static const char *fwd[ 2 ] = { "u = x", "v = y" };
   static const char *inv[ 2 ] = { "x = u", "y = v" };
   static const double coeffs[ 12 ] = { 1.0, 1.0, 1.0, 0.0,
                                        1.0E-5, 1.0, 2.0, 0.0,
                                        1.0, 2.0, 0.0, 1.0 };
   if( poly ) {
      return (AstMapping *) astPolyMap( 2, 2, 3, coeffs, 0, NULL,
                                        "IterInverse=1,NiterInverse=10,"
                                        "TolInverse=1.0E-12" );
   }
   return (AstMapping *) astMathMap( 2, 2, 2, fwd, 2, inv,
                                     "SimpFI=1,SimpIF=1" );
}

/* A description that has no projection is not written. It must not decide
   which observer and which radius are written, or which of the others are
   left out. */
static void test_write_incomplete( void ) {
   static const char *const first[ 3 ] = { ICRS_, HPC_, HPR_ };
   static const char *const observers[ 4 ] = { CRAFT, OTHER, "", GROUND };
   static const char *const last[ 2 ] = { HPC_, HPR_ };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *unit;
   char set1[ 200 ];
   char set2[ 200 ];
   char set3[ 200 ];
   char what[ 700 ];
   const char *version;
   int cd;
   int i;
   int j;
   int k;
   int poly;

   astBegin;
   unit = (AstMapping *) astUnitMap( 2, " " );
   for( i = 0; i < 3*2*2; i++ ) {
      poly = ( i/3 )%2;
      cd = i/6;
      for( j = 0; j < 4; j++ ) {
         for( k = 0; k < 2; k++ ) {

/* An observer on the ground is written with the primary. */
            snprintf( set1, sizeof( set1 ), "%s%s%s", ICRS_,
                      j == 3 ? "," : "", j == 3 ? observers[ j ] : "" );
            snprintf( set2, sizeof( set2 ), "%s,SunRadius=6.96E8,%s",
                      first[ i%3 ], CRAFT );
            snprintf( set3, sizeof( set3 ), "%s,SunRadius=6.95E8%s%s",
                      last[ k ], observers[ j ][ 0 ] ? "," : "",
                      observers[ j ] );
            snprintf( what, sizeof( what ), "incomplete %d %d, %s, %s, %s",
                      poly, cd, set1, set2, set3 );

            fs = image( sky_frame( set1 ) );
            add_alternate( fs, no_projection( poly ), set2 );
            add_alternate( fs, unit, set3 );
            fc = astFitsChan( NULL, NULL, "CDMatrix=%d", cd );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            check( what, card_count( fc, "CTYPE1A" ) +
                         card_count( fc, "CTYPE1B" ), 1, 0.0 );
            check_observer_cards( fc, j < 2 ?
                                  (AstFrame *) sky_frame( observers[ j ] ) :
                                  NULL );
            check( what, card_value( fc, "RSUN_REF" ), 6.95E8, 0.0 );
            back = read_back( fc );
            version = back && find_version( back, "A" ) ? "A" : "B";
            check_version( what, back, version, fs, 4, TRIPTOL );
         }
      }
   }
   astEnd;
}

/* The absolute coordinates that go with an offset primary description are
   written even if the header gives the primary itself another date or
   observer. Without them, its system would be lost. */
static void test_write_offset( void ) {
   static const struct {
      const char *cards;       /* Cards already in the header */
      const char *settings;    /* The attributes of the SkyFrame */
      const char *read;        /* The same, as they are read */
   } offsets[] = {
      { "", EPOCH ",ObsX=1.2E11", EPOCH },
      { "", EPOCH ",ObsX=1.2E11,ObsZ=1.0E10", EPOCH },
      { "DATE-OBS= '2022-10-24T19:47:33'\n", CRAFT, EPOCH "," CRAFT },
      { GROUND_CARDS, EPOCH, EPOCH }
   };
   static const char *const systems[ 2 ] = { "HPC", "HPR" };
   static const char *const orders[ 2 ] = { "<auto>", "<copy>" };
   static const char *const skyref[ 2 ] = {
      "SkyRefIs=Origin,SkyRef(1)=0.002,SkyRef(2)=-0.001",
      "SkyRefIs=Origin,SkyRef(1)=0.5,SkyRef(2)=-1.569"
   };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char attr[ 2 ][ 20 ];
   char what[ 300 ];
   int i;
   int iax;
   int j;
   int k;

   astBegin;
   for( i = 0; i < 4; i++ ) {
      for( j = 0; j < 2; j++ ) {
         for( k = 0; k < 2; k++ ) {
            snprintf( what, sizeof( what ), "%s offset, %s, %s, %s",
                      systems[ j ], orders[ k ], offsets[ i ].cards,
                      offsets[ i ].settings );
            fs = read_header( HPC_CARDS, "", &fc );
            check( what, fs && !astTest( fs, "Epoch" ), 1, 0.0 );
            set_all( (AstObject *) fs, offsets[ i ].settings );
            astSetC( fs, "System", systems[ j ] );
            astSet( fs, "%s", skyref[ j ] );

/* The longitude is written first if the order of the axes is copied. */
            fc = astFitsChan( NULL, NULL, "FitsAxisOrder=%s", orders[ k ] );
            put_cards( fc, offsets[ i ].cards );
            check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
            if( k == 1 ) check_text( what, card_text( fc, "CTYPE1" ), "OFLN-TAN" );
            check( what, card_count( fc, "CTYPE1A" ), 1, 0.0 );

/* The system and the offsets are read as they were. So are the directions,
   once the original has the date and the observer that were read. */
            back = read_back( fc );
            check( what, back != NULL, 1, 0.0 );
            if( !back ) continue;
            check_text( what, astGetC( back, "SkyRefIs" ), "Origin" );
            for( iax = 0; iax < 2; iax++ ) {
               snprintf( attr[ 0 ], sizeof( attr[ 0 ] ), "SkyRef(%d)",
                         astGetI( back, iax ? "LatAxis" : "LonAxis" ) );
               snprintf( attr[ 1 ], sizeof( attr[ 1 ] ), "SkyRef(%d)",
                         astGetI( fs, iax ? "LatAxis" : "LonAxis" ) );
               check( what, astGetD( back, attr[ 0 ] ),
                      astGetD( fs, attr[ 1 ] ), 1.0E-12 );
            }
            astClear( fs, "ObsX,ObsY,ObsZ" );
            set_all( (AstObject *) fs, offsets[ i ].read );
            check_round( what, back, fs, TRIPTOL );
            check_error( what, 0 );
         }
      }
   }
   astEnd;
}

/* FITS has one set of keywords for the observer, and one date. */
static void test_write_alternate( void ) {
   AstFitsChan *fc;
   AstFrame *obs;
   AstFrameSet *back;
   AstFrameSet *fs;
   AstMapping *unit;
   char what[ 300 ];
   int i;

   astBegin;
   unit = (AstMapping *) astUnitMap( 2, " " );
   for( i = 0; i < (int)( sizeof( pairs )/sizeof( *pairs ) ); i++ ) {
      snprintf( what, sizeof( what ), "%s and %s", pairs[ i ].primary,
                pairs[ i ].alternate );
      fs = image( sky_frame( pairs[ i ].primary ) );
      add_alternate( fs, unit, pairs[ i ].alternate );
      fc = write_header( what, fs );
      check( what, card_count( fc, "CTYPE1" ), 1, 0.0 );
      check( what, card_count( fc, "CTYPE1A" ), pairs[ i ].written, 0.0 );
      check( what, card_count( fc, "MJD-OBS" ),
             strstr( pairs[ i ].primary, "Epoch" ) != NULL, 0.0 );
      obs = (AstFrame *) sky_frame( pairs[ i ].obs );
      check_observer_cards( fc, obs );
      check_units( fc, "", !strncmp( pairs[ i ].primary, "System=HP", 9 ) );
      check_units( fc, "A", pairs[ i ].written &&
                   !strncmp( pairs[ i ].alternate, "System=HP", 9 ) );
      back = read_back( fc );
      check_version( what, back, " ", fs, 2, TRIPTOL );
      if( pairs[ i ].written ) check_version( what, back, "A", fs, 3, TRIPTOL );
   }

/* Units that are in the header already, with or without a value, are
   replaced. */
   fs = image( sky_frame( HPC_ "," CRAFT ) );
   add_alternate( fs, unit, HPR_ "," CRAFT );
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, "CUNIT1  = 'arcsec'\nCUNIT2  =\n"
                  "CUNIT1A = 'arcsec'\nCUNIT2A =\n" );
   check( "CUNIT", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check_units( fc, "", 1 );
   check_units( fc, "A", 1 );
   back = read_back( fc );
   check_version( "CUNIT", back, " ", fs, 2, TRIPTOL );
   check_version( "CUNIT", back, "A", fs, 3, TRIPTOL );

/* The first radius is written. */
   fs = image( sky_frame( HPC_ ",SunRadius=6.96E8," CRAFT ) );
   add_alternate( fs, unit, HPC_ ",SunRadius=6.95E8," CRAFT );
   fc = write_header( "SunRadius", fs );
   check( "SunRadius", card_count( fc, "CTYPE1A" ), 1, 0.0 );
   check( "SunRadius", card_count( fc, "RSUN_REF" ), 1, 0.0 );
   check( "SunRadius", card_value( fc, "RSUN_REF" ), 6.96E8, 0.0 );

/* An alternate that cannot be written, because its Mapping is not linear,
   leaves no keywords behind. The next one then supplies the observer. */
   fs = image( sky_frame( ICRS_ ) );
   add_alternate( fs, bend(), HPC_ ",SunRadius=6.96E8," CRAFT );
   fc = write_header( "not linear", fs );
   check( "not linear", card_count( fc, "CTYPE1A" ), 0, 0.0 );
   check_observer_cards( fc, NULL );
   check( "not linear", card_count( fc, "RSUN_REF" ), 0, 0.0 );
   add_alternate( fs, unit, HPC_ ",SunRadius=6.95E8," OTHER );
   fc = write_header( "not linear", fs );
   check_observer_cards( fc, (AstFrame *) sky_frame( OTHER ) );
   check( "not linear", card_value( fc, "RSUN_REF" ), 6.95E8, 0.0 );
   back = read_back( fc );
   check( "not linear", back != NULL, 1, 0.0 );
   if( back ) {
      check_version( "not linear", back,
                     find_version( back, "A" ) ? "A" : "B", fs, 4,
                     TRIPTOL );
   }

/* Nor does one that is left out because of its date. */
   fs = image( sky_frame( ICRS_ ) );
   add_alternate( fs, unit, "System=HPC,Epoch=2022.5,SunRadius=6.96E8," CRAFT );
   add_alternate( fs, unit, HPC_ ",SunRadius=6.95E8," OTHER );
   fc = write_header( "wrong date", fs );
   check( "wrong date",
          card_count( fc, "CTYPE1A" ) + card_count( fc, "CTYPE1B" ), 1, 0.0 );
   check_observer_cards( fc, (AstFrame *) sky_frame( OTHER ) );
   check( "wrong date", card_value( fc, "RSUN_REF" ), 6.95E8, 0.0 );
   back = read_back( fc );
   check( "wrong date", back != NULL, 1, 0.0 );
   if( back ) {
      check_version( "wrong date", back,
                     find_version( back, "A" ) ? "A" : "B", fs, 4,
                     TRIPTOL );
   }

/* Nor does one that has no CTYPE, because the "-TAB" algorithm is asked for
   but not allowed. */
   fs = image( sky_frame( ICRS_ ) );
   add_alternate( fs, unit, HPC_ ",SunRadius=6.96E8," CRAFT );
   astAddFrame( fs, 1, unit, astFrame( 2, "Domain=PLANE" ) );
   fc = astFitsChan( NULL, NULL, "ForceTab=1" );
   check( "no CTYPE", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
   check( "no CTYPE", card_count( fc, "CTYPE1" ), 1, 0.0 );
   check( "no CTYPE", card_count( fc, "CTYPE1A" ), 0, 0.0 );
   check( "no CTYPE", card_count( fc, "CTYPE1B" ), 0, 0.0 );
   check_observer_cards( fc, NULL );
   check( "no CTYPE", card_count( fc, "RSUN_REF" ), 0, 0.0 );

/* The observer comes from the first description that needs one, and a later
   one that is not helioprojective does not change it. */
   fs = image( sky_frame( ICRS_ ) );
   add_alternate( fs, unit, HPC_ );
   add_alternate( fs, unit, ICRS_ "," CRAFT );
   fc = write_header( "three", fs );
   check( "three", card_count( fc, "CTYPE1A" ), 1, 0.0 );
   check( "three", card_count( fc, "CTYPE1B" ), 1, 0.0 );
   check_observer_cards( fc, NULL );
   back = read_back( fc );
   check_version( "three", back, "A", fs, 3, TRIPTOL );

/* An alternate that is left out adds nothing to the table of coordinates
   used by the "-TAB" algorithm. A position found from the table is good to a
   tenth of a pixel. */
   for( i = 0; i < 2; i++ ) {
      fs = image( sky_frame( HPC_ "," CRAFT ) );
      add_alternate( fs, bend(), i ? HPC_ "," OTHER : HPC_ "," CRAFT );
      fc = tab_chan();
      check( "-TAB", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( "-TAB", card_count( fc, "CTYPE1A" ), i == 0, 0.0 );
      check( "-TAB", astGetTables( fc ) != NULL, i == 0, 0.0 );
      check_units( fc, "", 1 );
      check_units( fc, "A", i == 0 );
      back = read_back( fc );
      check_version( "-TAB", back, " ", fs, 2, TRIPTOL );
      if( i == 0 ) check_version( "-TAB", back, "A", fs, 3, TABTOL );
   }
   astEnd;
}

/* The position of an observer is written for the date of the header, which may
   not be the Epoch of the SkyFrame, so that it is read as it was. */
static void test_write_dates( void ) {
   static const struct {
      const char *cards;       /* Cards already in the header */
      const char *settings;    /* The attributes of the SkyFrame */
   } dated[] = {
      { "", HPC_ "," CRAFT },
      { "", "System=HPC," CRAFT },
      { "", "System=ICRS," CRAFT },
      { "", "System=FK5," CRAFT },
      { "", "System=FK4," CRAFT },
      { "", "System=FK5,Epoch=MJD 51544.50074287," CRAFT },
      { "DATE-OBS= '2022-10-24T19:47:33'\n", "System=HPC," CRAFT },
      { "DATE-OBS= '2022-10-24T19:47:33'\n", "System=ICRS," CRAFT },
      { "DATE-AVG= '2015-06-01T12:00:00'\nTIMESYS = 'TAI'\n",
        "System=HPC," CRAFT },
      { "MJD-BEG = 59876.0\nDATE-OBS= '2015-06-01T12:00:00'\n",
        "System=ICRS," CRAFT },
      { "MJD-AVG =\nMJD-OBS = 59876.0\n", "System=HPC," CRAFT },
      { "DATE-AVG= '2015-06-01T12:00:00'\n", HPC_ "," CRAFT }
   };
   AstFitsChan *fc;
   AstFrameSet *fs;
   char what[ 300 ];
   int i;

   astBegin;
   for( i = 0; i < (int)( sizeof( dated )/sizeof( *dated ) ); i++ ) {
      snprintf( what, sizeof( what ), "dates, %s%s", dated[ i ].cards,
                dated[ i ].settings );
      fs = image( sky_frame( dated[ i ].settings ) );
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, dated[ i ].cards );
      check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_vector( what, read_back( fc ), craft_vec, 0.5 );
      check_error( what, 0 );
   }

/* An observer at the centre of the Sun has no longitude or latitude. */
   fs = image( sky_frame( ICRS_ ",ObsX=0,ObsY=0,ObsZ=0" ) );
   fc = write_header( "centre of the Sun", fs );
   check_observer_cards( fc, NULL );
   check_error( "centre of the Sun", 0 );
   astEnd;
}

/* A header that has been read can be written again with another observer. */
static void test_rewrite( void ) {
   static const char *const start[] = {
      "",
      "DSUN_OBS= 1.5E11\nHGLN_OBS= 10.0\nHGLT_OBS= -4.0\n",
      "HGLN_OBS= 10.0\nHGLT_OBS= -4.0\n",
      "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nCRLT_OBS= 4.9\n",
      "DSUN_OBS= 1.4893E11\nCRLN_OBS= 120.0\nHGLT_OBS= 4.9\n",
      ( "DSUN_OBS= 1.5E11\nHGLN_OBS= 10.0\nHGLT_OBS= -4.0\n"
        "CRLN_OBS= 120.0\nCRLT_OBS= 4.9\n" ),
      ( "OBSGEO-X= 5327448.0\nOBSGEO-Y= -1718665.0\n"
        "OBSGEO-Z= 3051566.0\n" ),
      ( "DSUN_OBS= 1.5E11\nHGLN_OBS= 10.0\nHGLT_OBS= -4.0\n"
        "OBSGEO-X= 5327448.0\nOBSGEO-Y= -1718665.0\n"
        "OBSGEO-Z= 3051566.0\n" ),
      "DSUN_OBS=\nHGLN_OBS=\nHGLT_OBS=\nRSUN_REF=\n",
      "CRLN_OBS=\nCRLT_OBS=\n",
      "DSUN_OBS= 1.5E11\n",
      "DSUN_OBS= 1.5E8\nHGLN_OBS= 10.0\nHGLT_OBS= -4.0\n",
      "DSUN_OBS= 'N/A'\nHGLN_OBS= 'N/A'\nHGLT_OBS= 'N/A'\n"
   };
   static const struct {
      const char *cards;       /* Cards already in the header */
      const char *primary;     /* The attributes of the primary SkyFrame */
      const char *alternate;   /* The attributes of the alternate SkyFrame */
      int written;             /* Is the alternate written? */
   } before[] = {
      { "HGLN_OBS= 10.0\nHGLT_OBS= -4.0\n", ICRS_, HPC_, 1 },
      { "HGLN_OBS= 10.0\nHGLT_OBS= -4.0\n", ICRS_, HPC_ "," CRAFT, 1 },
      { "DSUN_OBS= 1.5E11\n", ICRS_, HPC_ "," CRAFT, 1 },
      { GROUND_CARDS, ICRS_, HPC_, 0 },
      { GROUND_CARDS, ICRS_, HPC_ "," CRAFT "," GROUND, 1 },
      { "OBSGEO-X= 5327448.0\nOBSGEO-Y= -1718665.0\nOBSGEO-Z= 3051566.0\n",
        ICRS_ "," GROUND, HPC_ "," GROUND, 1 },
      { "DATE-OBS= '2022-10-24T19:47:33'\n", ICRS_, HPC_, 1 },
      { "DATE-BEG= '2022-10-24T19:47:33'\n", ICRS_, HPC_, 1 },
      { "DATE-OBS= '2022-10-24T19:47:33'\n", "System=ICRS", "System=HPC", 0 },
      { "MJD-AVG = 59876.0\n", "System=ICRS", "System=HPC", 0 },
      { "MJD-AVG =\n", "System=ICRS", "System=HPC", 1 },
      { "TIMESYS = 'TAI'\n", ICRS_, HPC_ "," CRAFT, 1 }
   };
   static const char *const observers[] = {
      "", CRAFT, OTHER, GROUND, CRAFT "," GROUND
   };
   static const char *const names[ 6 ] = {
      "ObsLon", "ObsLat", "ObsAlt", "ObsX", "ObsY", "ObsZ"
   };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 300 ];
   int crln;
   int i;
   int j;
   int k;

   astBegin;
   for( i = 0; i < (int)( sizeof( start )/sizeof( *start ) ); i++ ) {
      for( j = 0; j < (int)( sizeof( observers )/sizeof( *observers ) );
           j++ ) {
         snprintf( what, sizeof( what ), "%sto %s", start[ i ],
                   observers[ j ] );
         fs = read_header( SUN_CARDS, start[ i ], &fc );
         check( what, fs != NULL, 1, 0.0 );
         if( !fs ) continue;
         crln = card_count( fc, "CRLN_OBS" );

/* A position on the Earth that is not used is left as it is. */
         k = strstr( observers[ j ], "ObsX" ) ? 3 : 0;
         for( ; k < 6; k++ ) astClear( fs, names[ k ] );
         if( observers[ j ][ 0 ] ) set_all( (AstObject *) fs, observers[ j ] );
         check( what, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
         check( what, card_count( fc, "HGLN_OBS" ) < 2, 1, 0.0 );
         check( what, card_count( fc, "DSUN_OBS" ) < 2, 1, 0.0 );
         check_units( fc, "", 1 );

/* AST does not write the Carrington position, but leaves it in place. */
         check( what, card_count( fc, "CRLN_OBS" ), crln, 0.0 );
         back = read_back( fc );
         check_round( what, back, fs, TRIPTOL );
      }
   }

/* The same for an alternate description, when the header has cards that would
   give it another observer or date. Those that give a solar observer are
   changed, and otherwise the alternate is left out. */
   for( i = 0; i < (int)( sizeof( before )/sizeof( *before ) ); i++ ) {
      fs = image( sky_frame( before[ i ].primary ) );
      add_alternate( fs, (AstMapping *) astUnitMap( 2, " " ),
                     before[ i ].alternate );
      fc = astFitsChan( NULL, NULL, " " );
      put_cards( fc, before[ i ].cards );
      check( before[ i ].cards, write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check( before[ i ].cards, card_count( fc, "CTYPE1A" ),
             before[ i ].written, 0.0 );
      back = read_back( fc );
      check( before[ i ].cards, back != NULL, 1, 0.0 );
      if( before[ i ].written ) {
         check_version( before[ i ].cards, back, "A", fs, 3, TRIPTOL );
      }
   }

/* If nothing is written, the header is not changed. */
   for( i = 0; i < 2; i++ ) {
      fs = read_header( SUN_CARDS, observer_cards[ 1 ], &fc );
      if( !fs ) break;
      for( k = 0; k < 6; k++ ) astClear( fs, names[ k ] );
      if( i ) set_all( (AstObject *) fs, OTHER );
      astAddFrame( fs, AST__CURRENT, bend(), sky_frame( HPC_ ) );
      check( "nothing written", write_to( fc, fs, "FITS-WCS" ), 0, 0.0 );
      check( "nothing written", card_value( fc, "HGLN_OBS" ), -21.8, 0.0 );
      check( "nothing written", card_value( fc, "DSUN_OBS" ), 9.3489464E10,
             0.0 );
   }

/* A header that does not hold helioprojective coordinates keeps the observer
   it has, unless the SkyFrame has one. */
   for( i = 0; i < 2; i++ ) {
      fs = image( sky_frame( i ? ICRS_ "," OTHER : ICRS_ ) );
      (void) read_header( SUN_CARDS, observer_cards[ 1 ], &fc );
      check( "ICRS", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_observer_cards( fc, (AstFrame *) sky_frame( i ? OTHER : CRAFT ) );
   }
   astEnd;
}

/* The cards that give the pixel size and the reference point of an image. */
#define PIXEL_CARDS \
   "CRPIX1  = 512.5\nCRPIX2  = 512.5\nCRVAL1  = 0.01\nCRVAL2  = -0.02\n" \
   "CUNIT1  = 'deg'\nCUNIT2  = 'deg'\n"
#define SCALE_CARDS "CDELT1  = 0.001\nCDELT2  = 0.001\n"

/* Other forms of header. */
static const struct {
   const char *cards;
   const char *ctype1;         /* The value written for CTYPE1 */
} forms[] = {
   { "CTYPE1  = 'HPLN-ARC'\nCTYPE2  = 'HPLT-ARC'\n" PIXEL_CARDS SCALE_CARDS,
     "HPLN-ARC" },
   { "CTYPE1  = 'HPLN-CAR'\nCTYPE2  = 'HPLT-CAR'\nCRPIX1  = 512.5\n"
     "CRPIX2  = 512.5\nCRVAL1  = 0.0\nCRVAL2  = 0.0\n" SCALE_CARDS,
     "HPLN-CAR" },
   { "CTYPE1  = 'HPLN-ZPN'\nCTYPE2  = 'HPLT-ZPN'\nPV2_1   = 1.0\n"
     "PV2_3   = 40.0\n" PIXEL_CARDS SCALE_CARDS, "HPLN-ZPN" },
   { "CTYPE1  = 'HPLN-SIN'\nCTYPE2  = 'HPLT-SIN'\n" PIXEL_CARDS SCALE_CARDS,
     "HPLN-SIN" },
   { "CTYPE1  = 'HRLN-ARC'\nCTYPE2  = 'HRLT-ARC'\nCRPIX1  = 512.5\n"
     "CRPIX2  = 512.5\nCRVAL1  = 0.0\nCRVAL2  = -90.0\n" SCALE_CARDS,
     "HRLN-ARC" },
   { "CTYPE1  = 'HRLN-CAR'\nCTYPE2  = 'HRLT-CAR'\nCRPIX1  = 512.5\n"
     "CRPIX2  = -88000.0\nCRVAL1  = 0.0\nCRVAL2  = 0.0\n" SCALE_CARDS,
     "HRLN-CAR" },

/* The latitude axis is first. */
   { "CTYPE1  = 'HPLT-TAN'\nCTYPE2  = 'HPLN-TAN'\n" PIXEL_CARDS SCALE_CARDS,
     "HPLT-TAN" },
   { "CTYPE1  = 'HRLT-ARC'\nCTYPE2  = 'HRLN-ARC'\nCRPIX1  = 512.5\n"
     "CRPIX2  = 512.5\nCRVAL1  = -90.0\nCRVAL2  = 0.0\n" SCALE_CARDS,
     "HRLT-ARC" },

/* A rotated image. */
   { "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\nPC1_1   = 0.8\n"
     "PC1_2   = -0.6\nPC2_1   = 0.6\nPC2_2   = 0.8\n" PIXEL_CARDS SCALE_CARDS,
     "HPLN-TAN" },
   { "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\nCROTA2  = 30.0\n"
     PIXEL_CARDS SCALE_CARDS, "HPLN-TAN" },
   { "CTYPE1  = 'HPLN-TAN'\nCTYPE2  = 'HPLT-TAN'\nCD1_1   = 0.0008\n"
     "CD1_2   = -0.0006\nCD2_1   = 0.0006\nCD2_2   = 0.0008\n" PIXEL_CARDS,
     "HPLN-TAN" }
};

/* Write helioprojective coordinates in each of the forms that AST can read. */
static void test_write_forms( void ) {
   static const int dkist[ 2 ] = { 3, 1 };
   static const char *const dkist_types[ 3 ] = {
      "HPLT-TAN", "AWAV", "HPLN-TAN"
   };
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char name[ 10 ];
   char what[ 100 ];
   int hpr;
   int i;
   int j;

   astBegin;
   for( i = 0; i < (int)( sizeof( forms )/sizeof( *forms ) ); i++ ) {
      for( j = 0; j < 4; j++ ) {
         snprintf( what, sizeof( what ), "%s, %s", forms[ i ].ctype1,
                   cases[ j ].obs );
         fs = read_header( forms[ i ].cards, "MJD-OBS = 59876.82469907407\n",
                           &fc );
         check( what, fs != NULL, 1, 0.0 );
         if( !fs ) continue;
         set_all( (AstObject *) fs, cases[ j ].obs );
         astClear( fs, "UseDefs" );
         fc = write_header( what, fs );
         check_text( what, card_text( fc, "CTYPE1" ), forms[ i ].ctype1 );
         check_observer_cards( fc, astGetFrame( fs, AST__CURRENT ) );
         check_units( fc, "", 1 );
         back = read_back( fc );
         check_round( what, back, fs, TRIPTOL );
      }
   }

/* The "-TAB" algorithm. */
   for( hpr = 0; hpr < 2; hpr++ ) {
      fs = image( sky_frame( HPC_ "," CRAFT ) );
      astAddFrame( fs, AST__CURRENT, bend(),
                   sky_frame( hpr ? HPR_ "," CRAFT : HPC_ "," CRAFT ) );
      astRemoveFrame( fs, 2 );
      fc = tab_chan();
      check( "-TAB", write_to( fc, fs, "FITS-WCS" ), 1, 0.0 );
      check_text( "-TAB", card_text( fc, "CTYPE1" ),
                  hpr ? "HRLN-TAB" : "HPLN-TAB" );
      check_observer_cards( fc, astGetFrame( fs, AST__CURRENT ) );
      check_units( fc, "", 1 );
      back = read_back( fc );
      check_round( "-TAB", back, fs, TABTOL );
   }

/* A spectral axis between the two sky axes. */
   for( j = 0; j < 4; j++ ) {
      fs = read_header( DKIST_CARDS, observer_cards[ j ], &fc );
      fc = write_header( "DKIST", fs );
      for( i = 0; i < 3; i++ ) {
         snprintf( name, sizeof( name ), "CTYPE%d", i + 1 );
         check_text( name, card_text( fc, name ), dkist_types[ i ] );
      }
      check_unit( fc, 1, "", 1 );
      check_text( "CUNIT2", card_text( fc, "CUNIT2" ), "nm" );
      check_unit( fc, 3, "", 1 );
      back = read_back( fc );
      check_icrs( "DKIST", back, dkist, fs, dkist, TRIPTOL );
      if( back && fs ) {
         check_attributes( "DKIST", astPickAxes( back, 2, dkist, NULL ),
                           astPickAxes( fs, 2, dkist, NULL ) );
      }
   }

/* Offsets from a reference position. The primary description holds the
   offsets, and an alternate holds the absolute coordinates. They are read as
   a single SkyFrame. */
   for( j = 0; j < 4; j++ ) {
      fs = read_header( SUN_CARDS, observer_cards[ j ], &fc );
      astSet( fs, "SkyRefIs=Origin,SkyRef(1)=0.002,SkyRef(2)=-0.001" );
      fc = write_header( "offset", fs );
      check_text( "offset", card_text( fc, "CTYPE1" ), "OFLN-TAN" );
      check_text( "offset", card_text( fc, "CTYPE1A" ), "HPLN-TAN" );
      check_observer_cards( fc, astGetFrame( fs, AST__CURRENT ) );
      check_units( fc, "", 1 );
      check_units( fc, "A", 1 );
      back = read_back( fc );
      check_round( "offset", back, fs, TRIPTOL );
      if( back ) check_text( "offset", astGetC( back, "SkyRefIs" ), "Origin" );
   }

/* Offsets in a system that is not helioprojective. */
   fs = read_header( SUN_CARDS, observer_cards[ 1 ], &fc );
   astSet( fs, "System=ICRS" );
   astSet( fs, "SkyRefIs=Origin,SkyRef(1)=3.313,SkyRef(2)=-0.016" );
   fc = write_header( "ICRS offset", fs );
   check_text( "ICRS offset", card_text( fc, "CTYPE1" ), "OFLN-TAN" );
   check_units( fc, "", 0 );
   check_units( fc, "A", 0 );
   astEnd;
}

/* The other FITS encodings cannot describe helioprojective coordinates. */
static void test_write_encodings( void ) {
   static const char *const encodings[ 6 ] = {
      "FITS-IRAF", "FITS-AIPS", "FITS-AIPS++", "FITS-CLASS", "DSS", "FITS-PC"
   };
   static const char *const radec_cards =
      "CTYPE1  = 'RA---TAN'\n"
      "CTYPE2  = 'DEC--TAN'\n"
      "CRPIX1  = 512.5\n"
      "CRPIX2  = 512.5\n"
      "CRVAL1  = 189.8\n"
      "CRVAL2  = -0.9\n"
      "CDELT1  = -0.0003\n"
      "CDELT2  = 0.0003\n"
      "RADESYS = 'FK5'\n"
      "EQUINOX = 2000.0\n"
      "CTYPE1A = 'HPLN-TAN'\n"
      "CTYPE2A = 'HPLT-TAN'\n"
      "CRPIX1A = 512.5\n"
      "CRPIX2A = 512.5\n"
      "CRVAL1A = 0.0\n"
      "CRVAL2A = 0.0\n"
      "CDELT1A = 0.0003\n"
      "CDELT2A = 0.0003\n"
      "DATE-AVG= '2022-10-24T19:47:33'\n";
   AstFitsChan *fc;
   AstFrameSet *back;
   AstFrameSet *fs;
   char what[ 100 ];
   int hpr;
   int i;
   int j;
   int written;

   astBegin;
   for( i = 0; i < 6; i++ ) {
      for( j = 0; j < 4; j++ ) {
         for( hpr = 0; hpr < 2; hpr++ ) {
            snprintf( what, sizeof( what ), "%s, %s, %s", encodings[ i ],
                      hpr ? "HPR" : "HPC", cases[ j ].obs );
            fs = read_header( SUN_CARDS, observer_cards[ j ], &fc );
            if( hpr && fs ) astSet( fs, "System=HPR" );
            fc = astFitsChan( NULL, NULL, " " );
            check( what, write_to( fc, fs, encodings[ i ] ), 0, 0.0 );
            check( what, astGetI( fc, "Ncard" ), 0, 0.0 );
         }
      }

/* They still describe an RA/Dec system, and leave out a helioprojective
   alternate. FITS-CLASS needs a spectral axis as well. */
      snprintf( what, sizeof( what ), "%s, FK5 and HPC", encodings[ i ] );
      fs = read_header( radec_cards, observer_cards[ 1 ], &fc );
      check( what, astGetI( fs, "Nframe" ), 3, 0.0 );
      written = strcmp( encodings[ i ], "FITS-CLASS" ) != 0;
      fc = astFitsChan( NULL, NULL, " " );
      check( what, write_to( fc, fs, encodings[ i ] ), written, 0.0 );
      check( what, card_count( fc, "HGLN_OBS" ), 0, 0.0 );
      if( written ) {
         back = read_back( fc );
         check( what, back != NULL, 1, 0.0 );
         if( back ) {
            check( what, astGetI( back, "Nframe" ), 2, 0.0 );
            check_text( what, astGetC( back, "System" ), "FK5" );
         }
      }
   }
   astEnd;
}

/* The text written by a Channel, and the place the next line is read from. */
static char channel_text[ 20000 ];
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

/* The other types of Channel. */
static void test_channels( void ) {
   static const char *const systems[ 2 ] = { "HPC", "HPR" };
   AstChannel *chan;
   AstCircle *circle;
   AstObject *obj;
   AstSkyFrame *frm;
   AstSkyFrame *icrs;
   const char *observers[ 6 ];
   char what[ 100 ];
   double centre[ 2 ];
   double pos[ 2 ];
   double radius = 100.0*D2R/3600.0;
   double r;
   int i;
   int j;
   int k;
   int n;

   astBegin;
   for( i = 0; i < 4; i++ ) observers[ i ] = cases[ i ].obs;
   observers[ 4 ] = "ObsX=1.2E11,ObsZ=1.0E10";
   observers[ 5 ] = "SunRadius=6.96E8," GROUND;

   for( i = 0; i < 2; i++ ) {
      for( j = 0; j < 6; j++ ) {
         frm = helio( systems[ i ], observers[ j ] );

/* Native, XML and native FITS. */
         for( k = 0; k < 3; k++ ) {
            snprintf( what, sizeof( what ), "Channel %d, %s, %s", k,
                      systems[ i ], observers[ j ] );
            channel_text[ 0 ] = '\0';
            if( k == 0 ) {
               chan = astChannel( get_line, put_line, " " );
            } else if( k == 1 ) {
               chan = (AstChannel *) astXmlChan( get_line, put_line, " " );
            } else {
               chan = (AstChannel *) astFitsChan( NULL, NULL,
                                                  "Encoding=NATIVE" );
            }
            check( what, astWrite( chan, frm ), 1, 0.0 );
            channel_next = channel_text;
            if( k == 2 ) astClear( chan, "Card" );
            obj = astRead( chan );
            check( what, obj && astEqual( obj, frm ), 1, 0.0 );
            check_attributes( what, (AstFrame *) obj, (AstFrame *) frm );
         }

/* The schema of a YamlChan has no helioprojective Frame. */
         chan = (AstChannel *) astYamlChan( NULL, put_line, " " );
         n = astWrite( chan, frm );
         if( astStatus == AST__NOYAML ) {
            astClearStatus;
         } else {
            check( "YamlChan", n, 0, 0.0 );
            check_error( "YamlChan", 0 );
         }

/* STC-S has no helioprojective system, so a Region is written in ICRS, with
   the number of digits given by its Digits attribute. */
         pos[ 0 ] = tx[ 0 ]*D2R;
         pos[ 1 ] = ty[ 0 ]*D2R;
         circle = astCircle( frm, 1, pos, &radius, NULL, "Digits=14" );
         channel_text[ 0 ] = '\0';
         chan = (AstChannel *) astStcsChan( get_line, put_line, " " );
         check( "StcsChan", astWrite( chan, circle ), 1, 0.0 );
         check( channel_text, strstr( channel_text, "Circle ICRS" ) != NULL, 1,
                0.0 );
         channel_next = channel_text;
         obj = astRead( chan );
         check( "StcsChan", obj && astIsACircle( obj ), 1, 0.0 );
         check_error( "StcsChan", 0 );
         if( obj ) {
            astCirclePars( obj, centre, &r, NULL );
            check( "StcsChan", r, radius, 1.0E-10 );
            icrs = astSkyFrame( "System=ICRS" );
            astTran2( sky_map( frm, icrs ), 1, pos, pos + 1, 1, pos, pos + 1 );
            check( "StcsChan", astDistance( icrs, centre, pos ), 0.0, 1.0E-9 );
         }
      }
   }
   astEnd;
}

/* The C examples in the section of SUN/210 on solar and planetary coordinate
   systems. The statements between each pair of lines below are those of the
   manual, so change both together. */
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
   static const double cube_pixel[ 3 ] = { 392.5, 30.0, 592.5 };
   AstFitsChan *fc;
   AstFrameSet *copy;
   AstFrameSet *cvt;
   AstFrameSet *wcsinfo;
   AstFrameSet *wcsinfo1;
   AstFrameSet *wcsinfo2;
   AstSkyFrame *hpc;
   AstSkyFrame *icrs;
   const char *xtext;
   const char *ytext;
   double cube_got[ 3 ];
   double got[ 2 ];
   double x, y, xw, yw;
   double x1, y1, x2, y2;
   int i;

   astBegin;

/* Convert the coordinates of an image. */
   wcsinfo = read_header( image_cards, observer_cards[ 1 ], &fc );

/* ---- */
/* Find the helioprojective coordinates of the pixel. */
   x = 592.5;
   y = 392.5;
   astTran2( wcsinfo, 1, &x, &y, 1, &xw, &yw );
   xtext = astFormat( wcsinfo, 1, xw );
   ytext = astFormat( wcsinfo, 2, yw );
/* ---- */
   check_text( "manual", xtext, "300.00" );
   check_text( "manual", ytext, "-450.00" );

/* ---- */
/* Change the calibration to ICRS, and transform the pixel again. */
   astSet( wcsinfo, "System=ICRS" );
   astTran2( wcsinfo, 1, &x, &y, 1, &xw, &yw );
   xtext = astFormat( wcsinfo, 1, xw );
   ytext = astFormat( wcsinfo, 2, yw );
/* ---- */
   check_text( "manual", xtext, "12:39:17.6" );
   check_text( "manual", ytext, "-0:56:53" );
   got[ 0 ] = xw/D2R;
   got[ 1 ] = yw/D2R;
   check_sky( "manual", got, cases[ 1 ].icrs[ 0 ][ 0 ],
              cases[ 1 ].icrs[ 0 ][ 1 ], REFTOL );

/* Align two images, by offset from the Sun and then by direction. The second
   was taken from the Earth and has pixels of twice the size. */
   for( i = 0; i < 2; i++ ) {
      wcsinfo1 = read_header( image_cards, observer_cards[ 1 ], &fc );
      wcsinfo2 = read_header( image_cards, observer_cards[ 0 ], &fc );
      astRemapFrame( wcsinfo2, AST__BASE, astZoomMap( 2, 0.5, " " ) );
      copy = astCopy( wcsinfo2 );
      astSet( copy, "System=ICRS" );
      x1 = 592.5;
      y1 = 392.5;
      x2 = AST__BAD;
      y2 = AST__BAD;

      if( i == 1 ) {
/* ---- */
         astSet( wcsinfo1, "AlignSystem=ICRS" );
         astSet( wcsinfo2, "AlignSystem=ICRS" );
/* ---- */
      }

/* ---- */
/* Make the pixel coordinates of each image current. */
      astInvert( wcsinfo1 );
      astInvert( wcsinfo2 );

/* Align the images on the sky, and transform a position. */
      cvt = astConvert( wcsinfo1, wcsinfo2, "SKY" );
      if( cvt != AST__NULL ) astTran2( cvt, 1, &x1, &y1, 1, &x2, &y2 );
/* ---- */

      if( i == 0 ) {
         check( "manual", x2, 0.5*x1, 1.0E-5 );
         check( "manual", y2, 0.5*y1, 1.0E-5 );
      } else {
         astTran2( copy, 1, &x2, &y2, 1, got, got + 1 );
         got[ 0 ] /= D2R;
         got[ 1 ] /= D2R;
         check_sky( "manual", got, cases[ 1 ].icrs[ 0 ][ 0 ],
                    cases[ 1 ].icrs[ 0 ][ 1 ], REFTOL );
      }
   }

/* Align two cubes, which the manual says are in another domain. */
   for( i = 0; i < 2; i++ ) {
      wcsinfo1 = read_header( cube_cards, observer_cards[ 1 ], &fc );
      wcsinfo2 = read_header( cube_cards, observer_cards[ 0 ], &fc );
      check_text( "manual", astGetC( wcsinfo1, "Domain" ), "SKY-SPECTRUM" );
      astRemapFrame( wcsinfo2, AST__BASE, astZoomMap( 3, 0.5, " " ) );
      astInvert( wcsinfo1 );
      astInvert( wcsinfo2 );
      cvt = astConvert( wcsinfo1, wcsinfo2, i ? "SKY-SPECTRUM" : "SKY" );
      check( "manual", cvt != NULL, i, 0.0 );
      if( cvt ) {
         astTranN( cvt, 1, 3, 1, cube_pixel, 1, 3, 1, cube_got );
         check( "manual", cube_got[ 0 ], 0.5*cube_pixel[ 0 ], 1.0E-5 );
         check( "manual", cube_got[ 1 ], 0.5*cube_pixel[ 1 ], 1.0E-5 );
         check( "manual", cube_got[ 2 ], 0.5*cube_pixel[ 2 ], 1.0E-5 );
      }
   }

/* Set the observer of an image whose header does not give one, in the header
   and then in the FrameSet. */
   fc = astFitsChan( NULL, NULL, " " );
   put_cards( fc, image_cards );
   astClear( fc, "Card" );
/* ---- */
   astSetFitsF( fc, "HGLN_OBS", -21.8, "", 1 );
   astSetFitsF( fc, "HGLT_OBS", 3.5, "", 1 );
   astSetFitsF( fc, "DSUN_OBS", 9.3489464E10, "", 1 );
   astClear( fc, "Card" );
   wcsinfo = astRead( fc );
/* ---- */
   check_vector( "manual", wcsinfo, craft_vec, 1.0 );

   wcsinfo = read_header( image_cards, "", &fc );
   check_vector( "manual", wcsinfo, NULL, 0.0 );
/* ---- */
   astSet( wcsinfo, "ObsX=9.2071722E10, ObsY=1.6157120E10, ObsZ=1.423178E9" );
   astSet( wcsinfo, "System=ICRS" );
/* ---- */
   for( i = 0; i < 2; i++ ) {
      x = 512.5 + ( pixel_x[ i ] - 512.5 )/3.75;
      y = 512.5 + ( pixel_y[ i ] - 512.5 )/3.75;
      astTran2( wcsinfo, 1, &x, &y, 1, got, got + 1 );
      got[ 0 ] /= D2R;
      got[ 1 ] /= D2R;
      check_sky( "manual", got, cases[ 1 ].icrs[ i ][ 0 ],
                 cases[ 1 ].icrs[ i ][ 1 ], REFTOL );
   }

/* Convert between two SkyFrames. */
/* ---- */
   hpc = astSkyFrame( "System=HPC, Epoch=MJD 59876.825488,"
                      "ObsX=9.2071722E10, ObsY=1.6157120E10, ObsZ=1.423178E9" );
   icrs = astSkyFrame( "System=ICRS" );
   cvt = astConvert( hpc, icrs, "" );
/* ---- */
   for( i = 0; i < 2; i++ ) {
      check_tran( "manual", (AstMapping *) cvt, tx[ i ], ty[ i ],
                  cases[ 1 ].icrs[ i ][ 0 ], cases[ 1 ].icrs[ i ][ 1 ], REFTOL );
   }
   astEnd;
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );
   astBegin;

   test_observer_attributes();
   test_observer_classes();
   test_sky();
   test_observer_choice();
   test_alignment();
   test_convert();
   test_align_system();
   test_missing();
   test_frameset();
   test_nested();
   test_nested_convert();
   test_nested_alignment();
   test_permuted();
   test_find();
   test_find_skyref();
   test_range();
   test_presentation();
   test_read();
   test_read_alternate();
   test_read_odd();
   test_read_no_distance();
   test_read_dates();
   test_write();
   test_write_alternate();
   test_write_incomplete();
   test_write_offset();
   test_write_dates();
   test_rewrite();
   test_write_forms();
   test_write_encodings();
   test_channels();
   test_manual();

   astEnd;
   if( !astOK ) {
      printf( "AST error status %d\n", astStatus );
      nfail++;
   }
   printf( "%d check(s) failed\n", nfail );
   return nfail ? 1 : 0;
}
