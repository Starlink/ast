/*
 *  Tests of the solar and planetary coordinate systems.
 */
#include "ast.h"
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

/* The attributes that give the position of a solar observer. */
static const struct {
   const char *name;           /* Attribute name */
   const char *key;            /* Name of the item in a dump */
   double def;                 /* Default value */
   double value;               /* A value other than the default */
   double scale;               /* Factor from the value to the dumped value */
} attr[] = {
   { "SunObsLon", "SOLon =", 0.0, -123.4, D2R },
   { "SunObsLat", "SOLat =", 0.0, 7.2, D2R },
   { "SunObsDist", "SODist =", 1.495978707E11, 1.02E11, 1.0 },
   { "SunRadius", "SunRad =", 6.957E8, 6.96E8, 1.0 }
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

/* A native dump, which holds angles in radians. */
   dump = astToString( sf );
   item = dump ? strstr( dump, attr[ i ].key ) : NULL;
   check( name, item != NULL, 1, 0.0 );
   if( item ) {
      check( name, strtod( item + strlen( attr[ i ].key ), NULL ),
             attr[ i ].value*attr[ i ].scale, tol*attr[ i ].scale );
   }
   loaded = astFromString( dump );
   check( name, astTest( loaded, name ), 1, 0.0 );
   check( name, astGetD( loaded, name ), attr[ i ].value, tol );
   dump = astFree( dump );

/* Overlaying on to a Frame that does not have the attribute, and leaving a
   value in place if the template does not have it. The template of
   astConvert is its second argument. */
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
   AstSkyFrame *sf;
   int i;

   for( i = 0; i < 4; i++ ) test_observer_attribute( i );

/* The ends of the latitude range are allowed. */
   sf = astSkyFrame( "SunObsLat=90" );
   check( "SunObsLat=90", astGetD( sf, "SunObsLat" ), 90.0, 1.0E-12 );
   astSet( sf, "SunObsLat=-90" );
   check( "SunObsLat=-90", astGetD( sf, "SunObsLat" ), -90.0, 1.0E-12 );
   sf = astAnnul( sf );

   test_bad_setting( "SunObsLat", "SunObsLat=95" );
   test_bad_setting( "SunObsLat", "SunObsLat=-95" );
   test_bad_setting( "SunObsDist", "SunObsDist=0" );
   test_bad_setting( "SunRadius", "SunRadius=-1" );

   for( i = 0; i < 4; i++ ) {
      test_bad_value( attr[ i ].name, NAN );
      test_bad_value( attr[ i ].name, INFINITY );
      test_bad_value( attr[ i ].name, -INFINITY );
      test_bad_value( attr[ i ].name, AST__BAD );
   }

   test_bad_load( 1, "2.0" );
   test_bad_load( 2, "0.0" );
   test_bad_load( 3, "-1.0" );
}

/* The Epoch of the reference positions below, unless another is given. */
#define EPOCH "Epoch=MJD 59876.825488222414"

/* The image positions of two points as seen by any observer, in degrees. */
static const double tx[ 2 ] = { 0.0833332746, -0.1666661966 };
static const double ty[ 2 ] = { -0.1249996695, 0.0555553031 };

/* The first point in helioprojective-radial coordinates, in degrees. */
static const double psi = 213.69006753;
static const double delta = -89.84976904;

/* An observer, and the positions of the two points for that observer, in
   degrees. */
typedef struct Case {
   const char *obs;                          /* SkyFrame attributes */
   double icrs[ 2 ][ 2 ];
   double carr[ 2 ][ 2 ];                    /* Carrington, on the Sun */
   double ston[ 2 ][ 2 ];                    /* Stonyhurst, on the Sun */
} Case;

/* The attributes of a spacecraft, and of a telescope on the ground. */
#define CRAFT "SunObsLon=-21.8,SunObsLat=3.5,SunObsDist=9.3489464E10"
#define GROUND "ObsLon=-156.2564,ObsLat=20.7067,ObsAlt=3067"

/* The attributes of another spacecraft. */
#define OTHER "SunObsLon=-63.500847,SunObsLat=4.9,SunObsDist=1.4893E11"

static const Case cases[ 4 ] = {
   { "UseDefs=1",                            /* The centre of the Earth */
     { { 208.801517, -11.920924 }, { 209.111585, -11.865779 } },
     { { 203.159480, -22.914452 }, { 143.377752, 15.843722 } },
     { { 19.658705, -22.914452 }, { -40.123022, 15.843722 } } },
   { CRAFT,
     { { 189.823416, -0.948012 }, { 190.127320, -0.895423 } },
     { { 173.184102, -13.497293 }, { 138.400962, 10.653923 } },
     { { -10.286385, -13.497293 }, { -45.069526, 10.653923 } } },
   { OTHER,
     { { 150.623027, 14.002464 }, { 150.925796, 14.096449 } },
     { { 139.708944, -23.123011 }, { 79.866183, 15.705492 } },
     { { -43.791903, -23.123011 }, { -103.634664, 15.705492 } } },
   { GROUND,
     { { 208.802877, -11.922159 }, { 209.112946, -11.867013 } },
     { { 203.160411, -22.913047 }, { 143.380859, 15.843866 } },
     { { 19.659639, -22.913047 }, { -40.119913, 15.843866 } } }
};

/* The first point as seen from the Earth at other dates. */
static const struct {
   const char *epoch;
   double icrs[ 2 ];
   double carr[ 2 ];
} dates[] = {
   { "Epoch=MJD 50265.000719723", { 100.245659, 22.971468 },
     { 350.068965, -25.649062 } },
   { "Epoch=MJD 55484.000766000", { 199.632220, -8.414713 },
     { 223.004139, -22.247124 } },
   { "Epoch=MJD 64337.000800742", { 290.555177, -22.206899 },
     { 17.104866, -31.082049 } },
   { "Epoch=MJD 69897.000800760", { 9.875074, 4.109698 },
     { 75.005827, -33.950369 } }
};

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

/* An attribute that is not set takes its default if another is set. */
      { "SunObsLon=-21.8",
        "SunObsLon=-21.8,SunObsLat=0,SunObsDist=1.495978707E11", 0 },
      { "SunObsLat=3.5",
        "SunObsLon=0,SunObsLat=3.5,SunObsDist=1.495978707E11", 0 },
      { "SunObsDist=1.2E11", "SunObsLon=0,SunObsLat=0,SunObsDist=1.2E11", 0 },

/* The solar position is used in preference to the one on the Earth. */
      { "SunObsLon=-21.8,ObsLon=-156.2564,ObsLat=20.7067",
        "SunObsLon=-21.8", 0 },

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
   for( i = 0; i < 7; i++ ) {
      map = sky_map( helio( "HPC", choice[ i ].obs ), icrs );
      transform( map, 0.0, 0.0, got );
      map = sky_map( helio( "HPC", choice[ i ].same ), icrs );
      transform( map, 0.0, 0.0, want );
      check_sky( choice[ i ].obs, got, want[ 0 ], want[ 1 ], SAMETOL );
      check( choice[ i ].obs, separation( got, earth ) < 1.0,
             choice[ i ].earth, 0.0 );
   }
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
      { EPOCH, "Epoch=MJD 59880.0", 1, 1 }   /* Only the Epochs differ */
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
   check( what, astTest( fs, "SunObsLon" ), astTest( frm2, "SunObsLon" ),
          0.0 );
   check( what, astGetD( fs, "SunObsLon" ), astGetD( frm2, "SunObsLon" ),
          0.0 );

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
      { EPOCH "," CRAFT, EPOCH ",SunObsLon=-63" },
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
            to = helio_at( "GALACTIC", "Epoch=MJD 59880.0", "SunObsLat=5" );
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
   static const char *any = "SunObsLon, SunObsLat and SunObsDist, or by "
                            "ObsLon and ObsLat";

   check_missing( cases[ 1 ].obs, "Epoch", "epoch of observation" );
   check_missing( EPOCH, "SunObsLon", any );
   check_missing( EPOCH ",ObsLon=-156.2564", "SunObsLon", any );
   check_missing( EPOCH ",ObsLon=-156.2564,ObsLat=20.7067", NULL, NULL );
   check_missing( EPOCH ",SunObsDist=1.2E11", NULL, NULL );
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
   check( "SunObsLon", astGetD( fs, "SunObsLon" ), -21.8, 1.0E-12 );
   check_image( "ICRS image as HPC", fs, "HPC", 0, tx[ 0 ], ty[ 0 ],
                SAMETOL );

/* An observer that is set together with the system is used. */
   astSet( fs, "System=HPC,SunObsLon=-63.500847,SunObsLat=4.9,"
               "SunObsDist=1.4893E11" );
   check( "SunObsLon", astGetD( fs, "SunObsLon" ), -63.500847, 1.0E-12 );
   check_image( "New system and observer", fs, "ICRS", 0, c1->icrs[ 0 ][ 0 ],
                c1->icrs[ 0 ][ 1 ], REFTOL );

/* Changing only the observer, or only the Epoch, leaves the HPC coordinates
   of a pixel alone, so it changes its position on the sky. */
   fs = image( helio( "HPC", c1->obs ) );
   set_all( (AstObject *) fs, c2->obs );
   check( "SunObsLon", astGetD( fs, "SunObsLon" ), -63.500847, 1.0E-12 );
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
      check( "Circle observer", astGetD( circle, "SunObsLon" ), -21.8,
             1.0E-12 );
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
      check( "Ground template", astTest( fs, "SunObsLon" ), 0, 0.0 );
      check( "Ground template", astTest( fs, "SunObsLat" ), 0, 0.0 );
      check( "Ground template", astTest( fs, "SunObsDist" ), 0, 0.0 );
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
   check( "No observer in template", astGetD( fs, "SunObsLon" ), -21.8,
          1.0E-12 );
   template = astSkyFrame( " " );
   set_all( (AstObject *) template, GROUND );
   fs = astFindFrame( helio( "HPC", CRAFT ), template, " " );
   check( "No system in template", astGetD( fs, "SunObsLon" ), -21.8,
          1.0E-12 );
   fs = astFindFrame( helio( "HPC", CRAFT ), helio( "ICRS", GROUND ), " " );
   check( "ICRS template", astGetD( fs, "SunObsLon" ), -21.8, 1.0E-12 );
   fs = astFindFrame( helio( "HPC", GROUND ), helio( "HPC", CRAFT ), " " );
   check( "Spacecraft template", astGetD( fs, "SunObsLon" ), -21.8, 1.0E-12 );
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
   check( "HPC to HPC", astGetD( fs, "SunObsLon" ), -21.8, 1.0E-12 );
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

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );
   astBegin;

   test_observer_attributes();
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

   astEnd;
   if( !astOK ) {
      printf( "AST error status %d\n", astStatus );
      nfail++;
   }
   printf( "%d check(s) failed\n", nfail );
   return nfail ? 1 : 0;
}
