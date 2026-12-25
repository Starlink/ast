/*
*  Name:
*     gen_manual_figures
*  Purpose:
*     Draw the grids of solar and planetary coordinates in SUN/210 and SUN/211.
*  Description:
*     Writes two files into the directory named on the command line:
*
*     - solargrid.pdf: a grid of positions on the Sun, drawn over the area
*       covered by an image of it.
*     - marsgrid.pdf: a grid drawn on a map that shows Mars as a globe.
*
*     Each figure shows what is drawn by the statements that are printed
*     beside it in the section of sun_master.tex on solar and planetary
*     coordinate systems.  The statements between each pair of lines below
*     are those of the manual, and the headers are the ones that it prints,
*     so change both together and draw the figures again.  (The manual gives
*     an empty string to astUnitMap, but gcc issues a warning for that.)
*
*     The figures are committed under sun210_figures and sun211_figures,
*     which hold identical copies; this program exists so that they can be
*     regenerated.
*  Usage:
*     gen_manual_figures DIR
*  Notes:
*     - This is a native C program with no Fortran original.
*     - It is built if PLplot is found, and needs its "pdfcairo" driver.
*     - That driver puts the date into each file, and PLplot has no way to
*       leave it out.  Remove it with qpdf, so that the committed files do
*       not change each time that they are drawn with the same fonts and
*       the same versions of the graphics libraries.  These commands make all
*       four files from those in DIR:
*
*          for f in solargrid.pdf marsgrid.pdf; do
*             qpdf --remove-info --deterministic-id --force-version=1.5 \
*                  DIR/$f sun210_figures/$f
*             cp sun210_figures/$f sun211_figures/$f
*          done
*
*       Version 1.5 of PDF is the latest that pdflatex includes without a
*       warning.
*/
#include "ast.h"
#include "grf.h"
#include "plplotutil.h"
#include <plplot.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Colours, as indices into the PLplot colour table. They differ in lightness,
   so that they can be told apart when printed in grey. */
#define BLACK 1
#define ORANGE 2
#define BLUE 3

/* The height of the text in millimetres, and the width of the lines in points.
   The pages have the size at which the manual prints them. */
#define TEXT_HEIGHT 2.3
#define LINE_WIDTH 0.5

/* The header of the image, from the subsection on solar images. */
static const char *const image_cards[] = {
   "NAXIS   = 2",
   "NAXIS1  = 1024",
   "NAXIS2  = 1024",
   "CTYPE1  = 'HPLN-TAN'",
   "CTYPE2  = 'HPLT-TAN'",
   "CUNIT1  = 'arcsec'",
   "CUNIT2  = 'arcsec'",
   "CRPIX1  = 512.5",
   "CRPIX2  = 512.5",
   "CRVAL1  = 0.0",
   "CRVAL2  = 0.0",
   "CDELT1  = 3.75",
   "CDELT2  = 3.75",
   "DATE-AVG= '2022-10-24T19:47:33'",
   "DSUN_OBS= 9.3489464E10",
   "HGLN_OBS= -21.8",
   "HGLT_OBS= 3.5",
   NULL
};

/* The header of the map of Mars, from the subsection on maps of the Moon and
   planets, with the lines that change the projection. */
static const char *const mars_cards[] = {
   "NAXIS   = 2",
   "NAXIS1  = 480",
   "NAXIS2  = 480",
   "CTYPE1  = 'MALN-SIN'",
   "CTYPE2  = 'MALT-SIN'",
   "CUNIT1  = 'deg'",
   "CUNIT2  = 'deg'",
   "CRPIX1  = 240.5",
   "CRPIX2  = 240.5",
   "CRVAL1  = 135.0",
   "CRVAL2  = 25.0",
   "CDELT1  = -0.25",
   "CDELT2  = 0.25",
   "WCSNAME = 'Mars planetographic, positive west'",
   "A_RADIUS= 3396190.0",
   "B_RADIUS= 3396190.0",
   "C_RADIUS= 3376200.0",
   NULL
};

/* Read a header. */
static AstFrameSet *read_header( const char *const *cards ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   int i;

   for( i = 0; cards[ i ]; i++ ) astPutFits( fc, cards[ i ], 0 );
   astClear( fc, "Card" );
   return astRead( fc );
}

/* Start a file that holds one page, whose size is given in points. The
   graphics coordinates are points from the bottom left corner. Returns zero,
   with a message, if this cannot be done. */
static int open_page( const char *file, int width, int height ) {
   FILE *stream;
   char device[ 80 ];

/* Check the driver first, so that an existing file is kept if it cannot be
   replaced. */
   astPlSetupDevice( file );
   c_plgdev( device );
   if( strcmp( device, "pdfcairo" ) ) {
      fprintf( stderr, "gen_manual_figures: PLplot has no pdfcairo driver\n" );
      return 0;
   }

/* PLplot asks for another name if it cannot open the file. */
   stream = fopen( file, "wb" );
   if( !stream || fclose( stream ) ) {
      perror( file );
      return 0;
   }

   c_plspage( 72.0, 72.0, width, height, 0, 0 );
   c_plscol0( 0, 255, 255, 255 );
   c_plscol0( BLACK, 0, 0, 0 );
   c_plscol0( ORANGE, 196, 82, 16 );
   c_plscol0( BLUE, 20, 40, 160 );
   c_plinit();
   c_pladv( 0 );
   c_plvpor( 0.0, 1.0, 0.0, 1.0 );
   c_plwind( 0.0, width, 0.0, height );
   c_plschr( TEXT_HEIGHT, 1.0 );
   c_plwidth( LINE_WIDTH );

/* An attribute that is not set in a Plot has the value that was used last, so
   set the colour as a Plot would do. */
   astGAttr( GRF__COLOUR, BLACK, NULL, GRF__LINE );
   return 1;
}

/* Finish the file. Returns zero, with a message, if it is not complete. */
static int close_page( const char *file ) {
   static const char mark[] = "%%EOF\n";
   FILE *stream;
   char end[ sizeof( mark ) ] = "";
   long size = (long) sizeof( mark ) - 1;
   int ok;

   c_plend();
   stream = fopen( file, "rb" );
   ok = stream && !fseek( stream, -size, SEEK_END ) &&
        fread( end, (size_t) size, 1, stream ) == 1 && !strcmp( end, mark );
   if( stream ) fclose( stream );
   if( !ok ) fprintf( stderr, "gen_manual_figures: %s is not complete\n", file );
   return ok;
}

/* Draw the figure in the subsection on positions on the Sun. */
static int draw_sun( const char *file ) {
   static const float gbox[] = { 42.0, 24.0, 293.0, 275.0 };
   static const double pbox[] = { 0.5, 0.5, 1024.5, 1024.5 };
   AstFrameSet *carrinfo;
   AstFrameSet *wcsinfo;
   AstPlot *plot, *skyplot;
   AstPolygon *region;
   AstRegion *outline;

   if( !open_page( file, 295, 300 ) ) return 0;
   wcsinfo = read_header( image_cards );

/* ---- */
/* Find the conversion from pixels to Carrington coordinates. */
   carrinfo = astFindFrame( wcsinfo, astBodyFrame( "System=CARRINGTON" ), "" );
/* ---- */

/* ---- */
/* Label the edges of the image with helioprojective coordinates. */
   skyplot = astPlot( wcsinfo, gbox, pbox, "Title=The Sun on 2022 October 24" );
   astGrid( skyplot );

/* Draw a grid of Carrington longitude and latitude over the image. */
   plot = astPlot( carrinfo, gbox, pbox, "Grid=1, Border=1, Gap=0.5236,"
                   "DrawTitle=0, Tol=0.003, Colour=2" );
   astGrid( plot );
/* ---- */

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
   return close_page( file );
}

/* Draw the figure in the subsection on maps of the Moon and planets. */
static int draw_mars( const char *file ) {
   static const float gbox[] = { 3.0, -3.0, 253.0, 247.0 };
   static const double pbox[] = { 0.5, 0.5, 480.5, 480.5 };
   AstFrameSet *mapinfo;
   AstPlot *plot;

   if( !open_page( file, 255, 264 ) ) return 0;
   mapinfo = read_header( mars_cards );

/* ---- */
   plot = astPlot( mapinfo, gbox, pbox,
                   "Grid=1, Border=1, Gap=0.5236, Tol=0.003" );
   astGrid( plot );
/* ---- */
   return close_page( file );
}

int main( int argc, char **argv ) {
   static int (*const draw[])( const char * ) = { draw_sun, draw_mars };
   static const char *const names[] = { "solargrid.pdf", "marsgrid.pdf" };
   char file[ FILENAME_MAX ];
   int i;
   int length;
   int status_value = 0;
   int *status = &status_value;

   if( argc != 2 ) {
      fprintf( stderr, "Usage: gen_manual_figures DIR\n" );
      return EXIT_FAILURE;
   }

   astWatch( status );
   for( i = 0; i < 2; i++ ) {
      length = snprintf( file, sizeof( file ), "%s/%s", argv[ 1 ], names[ i ] );
      if( length < 0 || length >= (int) sizeof( file ) ) {
         fprintf( stderr, "gen_manual_figures: the name of DIR is too long\n" );
         return EXIT_FAILURE;
      }
      astBegin;
      if( !draw[ i ]( file ) || !astOK ) return EXIT_FAILURE;
      astEnd;
   }
   return EXIT_SUCCESS;
}
