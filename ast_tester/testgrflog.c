/*
*  Name:
*     testgrflog.c
*
*  Purpose:
*     Unit test of the SVG picture drawn by the logging grf module
*     (grf_log.c), independent of the Plot class.
*
*  Description:
*     Calls the grf functions directly with an SVG file set and checks
*     the elements they write.  The Rust port compares its own SVG with
*     this module's byte for byte, so the expected strings here pin the
*     module's output exactly.
*
*     The log is not set: these tests read the SVG only.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ast.h"
#include "grf.h"
#include "grf_log.h"

static int status = 0;
static int nfail = 0;

static FILE *svgfp = NULL;
static long svgpos = 0;

static void fail( const char *what, const char *detail ) {
   nfail++;
   printf( "FAIL: %s: %s\n", what, detail );
}

/* Return the next unread line of the SVG, without its newline, or ""
   when nothing has been written since the last read. */
static const char *next_svg( void ) {
   static char buf[1024];
   buf[0] = '\0';
   fflush( svgfp );
   fseek( svgfp, svgpos, SEEK_SET );
   if( fgets( buf, sizeof(buf), svgfp ) ) {
      size_t len = strlen( buf );
      if( len > 0 && buf[len-1] == '\n' ) buf[len-1] = '\0';
   }
   svgpos = ftell( svgfp );
   fseek( svgfp, 0, SEEK_END );
   return buf;
}

static void expect_int( const char *what, int got, int expected ) {
   if( got != expected ) {
      char detail[200];
      snprintf( detail, sizeof(detail), "expected %d, got %d", expected, got );
      fail( what, detail );
   }
}

/* Check that "line" does ("want" non-zero) or does not contain "needle". */
static void expect_contains( const char *what, const char *line,
                             const char *needle, int want ) {
   int has = ( strstr( line, needle ) != NULL );
   if( has != want ) {
      char detail[2200];
      snprintf( detail, sizeof(detail), "\n   %s: %s\n   line:     %s",
                want ? "expected" : "unwanted", needle, line );
      fail( what, detail );
   }
}

/* The content of a <text> element is escaped for XML, as the Rust
   SvgGrf escapes it. */
static void test_svg_text_escaped( void ) {
   expect_int( "GText returns 1",
               astGText( "a<b & \"c\">d", 0.5f, 0.5f, "CC", 0.0f, 1.0f ), 1 );
   expect_contains( "escaped text content", next_svg(),
                    ">a&lt;b &amp; &quot;c&quot;&gt;d</text>", 1 );
}

/* Text is turned clockwise by atan2(upx, upy) degrees, since SVG's rotate
   is clockwise on a page whose y axis points down, in whole degrees. */
static void test_svg_text_rotation( void ) {
   astGText( "ab", 0.5f, 0.5f, "CC", 0.0f, 1.0f );
   expect_contains( "upright text is not rotated", next_svg(),
                    "transform", 0 );

   astGText( "ab", 0.5f, 0.5f, "CC", -1.0f, 0.0f );
   expect_contains( "up (-1,0) reads upwards", next_svg(),
                    " transform=\"rotate(-90,", 1 );

   astGText( "ab", 0.5f, 0.5f, "CC", 1.0f, 0.0f );
   expect_contains( "up (1,0) reads downwards", next_svg(),
                    "rotate(90,", 1 );

   astGText( "ab", 0.5f, 0.5f, "CC", 0.5f, 0.866f );
   expect_contains( "up 30 degrees clockwise", next_svg(),
                    "rotate(30,", 1 );

   astGText( "ab", 0.5f, 0.5f, "CC", -0.0349f, 0.9994f );
   expect_contains( "2 degrees anticlockwise, in whole degrees", next_svg(),
                    "rotate(-2,", 1 );
}

int main( void ) {
   astWatch( &status );

   svgfp = tmpfile();
   if( !svgfp ) {
      printf( "cannot create a temporary SVG file\n" );
      return 1;
   }

   astGrfLogInit( NULL );
   astGrfLogSetSvg( svgfp, 720, 540 );

   /* Skip the XML declaration, the <svg> element and the background. */
   next_svg();
   next_svg();
   next_svg();

   test_svg_text_escaped();
   test_svg_text_rotation();

   astGrfLogClose();
   expect_contains( "svg closed", next_svg(), "</svg>", 1 );
   fclose( svgfp );

   if( nfail == 0 ) {
      printf( "All grf_log SVG tests passed\n" );
      return 0;
   }
   printf( "%d grf_log SVG test(s) failed\n", nfail );
   return 1;
}
