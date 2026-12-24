/* Draw a Carrington grid over a solar image. argv: header, image size (pixels), output SVG file. */
#include <stdlib.h>
#include "common.h"
#include "grf_log.h"

int main( int c, char **v ) {
   AstFrameSet *fs, *cv;
   AstPlot *pl;
   FILE *svg;
   float g[ 4 ] = { 0.1f, 0.1f, 0.9f, 0.9f };
   double b[ 4 ] = { 0.5, 0.5, 0, 0 };

   if( c != 4 || !( fs = read_header( v[ 1 ] ) ) ) return 1;
   b[ 2 ] = b[ 3 ] = atof( v[ 2 ] ) + 0.5;
   cv = astFindFrame( fs, astBodyFrame( " " ), " " );
   if( !astOK || !cv || !( svg = fopen( v[ 3 ], "w" ) ) ) return 1;
   astGrfLogInit( NULL );
   astGrfLogSetSvg( svg, 720, 720 );
   pl = astPlot( cv, g, b, "Grid=1,Gap(1)=0.349066,Gap(2)=0.349066,Labelling=exterior,Title=Carrington grid" );
   astGrid( pl );
   printf( "grid %s\n", astOK ? "drawn" : "failed" );
   astGrfLogClose();
   fclose( svg );
   return astOK ? 0 : 1;
}
