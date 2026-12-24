/* Shared by the drivers: the prototype's constructor and a FITS header reader. */
#include <stdio.h>
#include <string.h>
#include "ast.h"

AstSkyFrame *astBodyFrameId_( const char *, ... );
#define astBodyFrame astINVOKE(F,astBodyFrameId_)

static AstFrameSet *read_header( const char *file ) {
   char line[ 400 ];
   FILE *fp = fopen( file, "r" );
   AstFitsChan *fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   if( !fp ) return NULL;
   while( fgets( line, sizeof line, fp ) ) {
      line[ strcspn( line, "\r\n" ) ] = 0;
      if( strlen( line ) > 80 ) line[ 80 ] = 0;
      astPutFits( fc, line, 0 );
   }
   fclose( fp );
   astClear( fc, "Card" );
   return astRead( fc );
}
