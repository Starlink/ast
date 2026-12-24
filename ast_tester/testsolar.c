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

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );
   astBegin;

   test_observer_attributes();

   astEnd;
   if( !astOK ) {
      printf( "AST error status %d\n", astStatus );
      nfail++;
   }
   printf( "%d check(s) failed\n", nfail );
   return nfail ? 1 : 0;
}
