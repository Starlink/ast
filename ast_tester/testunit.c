/*
*  Name:
*     testunit.c
*
*  Purpose:
*     Check the dimensional analysis done by astUnitAnalyser.
*
*  Description:
*     astUnitAnalyser returns one power for each of the ten basic units
*     (kilogramme, metre, second, radian, Kelvin, count, adu, photon,
*     magnitude and pixel).  The test passes an array of exactly ten
*     elements followed by a canary, so that a write of an eleventh power
*     or a failure to fill the tenth is caught.
*
*     The protected interface is used, as in testresimp.c.
*/

#define astCLASS testunit

#include <stdio.h>

#include "ast_err.h"
#include "error.h"
#include "object.h"
#include "unit.h"

void astBegin_( void );
void astEnd_( int * );

static int nfail = 0;

static void expect( int ok, const char *what ) {
   if( !ok ) {
      printf( "FAIL: %s\n", what );
      nfail++;
   }
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;
   struct {
      double powers[ 10 ];
      double canary;
   } buf;
   double scale;
   int i;

   astBegin_();

   buf.canary = 123456.5;
   for( i = 0; i < 10; i++ ) buf.powers[ i ] = -99.0;

   scale = astUnitAnalyser( "m/s**2", buf.powers );
   expect( astOK, "m/s**2 analysed without error" );
   expect( buf.powers[ 0 ] == 0.0 && buf.powers[ 1 ] == 1.0 &&
           buf.powers[ 2 ] == -2.0 && scale == 1.0, "m/s**2 powers" );
   for( i = 3; i < 10; i++ ) {
      expect( buf.powers[ i ] == 0.0, "m/s**2 has no other powers" );
   }

   scale = astUnitAnalyser( "pixel", buf.powers );
   expect( astOK, "pixel analysed without error" );
   expect( buf.powers[ 9 ] == 1.0, "pixel is the tenth power" );
   for( i = 0; i < 9; i++ ) {
      expect( buf.powers[ i ] == 0.0, "pixel has no other powers" );
   }
   expect( scale == 1.0, "pixel scale" );

   expect( buf.canary == 123456.5, "nothing written past ten powers" );

   astEnd_( status );

   if( nfail == 0 ) {
      printf( "All unit tests passed\n" );
      return 0;
   }
   printf( "%d unit test(s) failed\n", nfail );
   return 1;
}
