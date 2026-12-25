/* Shared by the drivers: a FITS header reader and writer. */
#include <stdio.h>
#include <string.h>
#include "ast.h"

/* Put the cards of a text file into a new FitsChan. */
static AstFitsChan *open_header( const char *file, const char *options ) {
   char line[ 400 ];
   FILE *fp = fopen( file, "r" );
   AstFitsChan *fc = astFitsChan( NULL, NULL, "%s", options );
   if( !fp ) return NULL;
   while( fgets( line, sizeof line, fp ) ) {
      line[ strcspn( line, "\r\n" ) ] = 0;
      if( strlen( line ) > 80 ) line[ 80 ] = 0;
      astPutFits( fc, line, 0 );
   }
   fclose( fp );
   astClear( fc, "Card" );
   return fc;
}

/* Read a header with the default settings. */
static inline AstFrameSet *read_header( const char *file ) {
   AstFitsChan *fc = open_header( file, " " );
   return fc ? astRead( fc ) : NULL;
}

/* Write a FrameSet as FITS-WCS keywords into a FitsChan, and all the cards of that FitsChan to a text file. */
static inline int write_header( AstFitsChan *fc, AstFrameSet *fs, const char *file ) {
   char card[ 81 ];
   FILE *fp = fopen( file, "w" );
   int n;
   if( !fp ) return 0;
   astSet( fc, "Encoding=FITS-WCS" );
   astClear( fc, "Card" );
   n = astWrite( fc, fs );
   astClear( fc, "Card" );
   while( astFindFits( fc, "%f", card, 1 ) ) fprintf( fp, "%s\n", card );
   fclose( fp );
   return n;
}
