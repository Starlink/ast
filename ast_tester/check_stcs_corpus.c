/*
 * check_stcs_corpus: check one document of the STC-S corpus in
 * fixtures/stcs against its expectation files.
 *
 * Usage:
 *   check_stcs_corpus <fixtures-dir> <name>
 *
 * <fixtures-dir> is the fixture root, holding stcs/corpus.txt, and <name>
 * names the row of corpus.txt and the document stcs/<name>.stcs.  The
 * layout of the corpus and the meaning of each expectation file are given
 * in fixtures/stcs/README.md; the same files are the expectations of the
 * StcsChan of the Rust port of AST, so the two libraries are held to the
 * same text.
 *
 * The document is read through an StcsChan at ReportLevel 3 with
 * StcsArea, StcsCoords and StcsProps all set.  When <name>.error exists,
 * the read must fail with the status whose name is the file's first line,
 * and the first message astPutErr receives after the context message that
 * names the calling routine must be its second line.
 * Otherwise:
 *   - the Native dump of the object read (a default Channel) must be
 *     <name>.native, the dump of the KeyMap read with StcsProps alone set
 *     must be <name>.props.native, and the warnings of the first read, one
 *     per line, must be <name>.warnings;
 *   - the object written through an StcsChan at Indent 0 and StcsLength
 *     70, at Indent 1 and StcsLength 20 and, for a row that says "indent",
 *     at Indent 1 and StcsLength 70 must be <name>.out, <name>.out-20 and
 *     <name>.out-indent, each line as the sink receives it, trailing spaces
 *     included, followed by a newline.  StcsLength is ignored at Indent 0,
 *     so the short-line variant is written with Indent set.  Each write
 *     must write one object;
 *   - <name>.out, read back with the three attributes set and written again
 *     at Indent 0 and StcsLength 70, must be the same text.
 * The documents in WRITES_NOTHING_EXCLUDED and READ_BACK_EXCLUDED are
 * checked for what they do instead, so that each fails when it starts to
 * behave like the others.
 *
 * The expectation files were captured on Linux x86_64, where the texts
 * must be identical.  On any other platform a line may also match by the
 * rule of compare_dumps.c (every token byte-equal, or both doubles within
 * MAX_ULPS), which is included here so that the rule has one definition.
 * The warnings and the error message are compared exactly everywhere.
 *
 * Exit status: 0 when every expectation of the document is met, 1 when one
 * is not, 2 for a usage error or a missing file.
 */
#define COMPARE_DUMPS_NO_MAIN
#include "compare_dumps.c"

#include "ast.h"

#include <stdarg.h>

/* The texts are compared byte for byte on the platform the expectation
   files were captured on, and by the rule of compare_dumps.c elsewhere. */
#if defined( __linux__ ) && defined( __x86_64__ )
#define CAPTURE_PLATFORM 1
#else
#define CAPTURE_PLATFORM 0
#endif

/* The C names of the error codes an .error file may name.  A new code is
   added here and nowhere else. */
static const struct {
   const char *name;
   int code;
} ERROR_CODES[] = {
   { "AST__ATTIN", AST__ATTIN },
   { "AST__BADIN", AST__BADIN },
   { "AST__BGWRD", AST__BGWRD },
   { "AST__INTER", AST__INTER },
   { "AST__MPKER", AST__MPKER },
};
#define NERROR_CODES ( (int) ( sizeof( ERROR_CODES ) / sizeof( ERROR_CODES[ 0 ] ) ) )

/* The documents that read but write nothing, each with the reason.  Their
   .out files are empty, and they are not read back. */
static const struct {
   const char *name;
   const char *why;
} WRITES_NOTHING_EXCLUDED[] = {
   { "timeinterval-allsky",
     "AllSky after a time sub-phrase reads as an Interval whose sky axes are "
     "unbounded, which cannot be written as a PositionInterval, so nothing "
     "is written" },
};
#define NWRITES_NOTHING ( (int) ( sizeof( WRITES_NOTHING_EXCLUDED ) / sizeof( WRITES_NOTHING_EXCLUDED[ 0 ] ) ) )

/* The documents whose .out text the reader rejects, each with the reason.
   Their .out text must still fail to read with AST__BADIN. */
static const struct {
   const char *name;
   const char *why;
} READ_BACK_EXCLUDED[] = {
   { "position",
     "a Position sub-phrase is written with its position twice, once for "
     "the shape and once as the Position property, and the reader rejects "
     "the second" },
};
#define NREAD_BACK ( (int) ( sizeof( READ_BACK_EXCLUDED ) / sizeof( READ_BACK_EXCLUDED[ 0 ] ) ) )

/* One way of writing a document: the extension of its expectation file and
   the Indent and StcsLength it is written with. */
typedef struct {
   const char *ext;
   int indent;
   int length;
} Variant;

static const Variant WRITE_VARIANTS[] = {
   { "out", 0, 70 },
   { "out-20", 1, 20 },
};
#define NWRITE_VARIANTS ( (int) ( sizeof( WRITE_VARIANTS ) / sizeof( WRITE_VARIANTS[ 0 ] ) ) )

/* The variant written for a row that says "indent". */
static const Variant INDENT_VARIANT = { "out-indent", 1, 70 };

/* A growing, null-terminated text. */
typedef struct {
   char *text;
   size_t len;
   size_t cap;
} Text;

/* The document and the number of failed checks, for reports. */
static const char *docname = "";
static int nfail = 0;

/* The Text the sink appends to. */
static Text *sink_text = NULL;

/* The remainder of the text the source delivers lines from. */
static char *source_pos = NULL;
static char *source_end = NULL;

/* The first error message astPutErr received while capturing, and the
   number of messages received. */
static char first_error[ 4096 ];
static int have_error = 0;
static int nmessages = 0;

/* Record a failed check. */
static void fail( const char *fmt, ... ) {
   va_list ap;
   printf( "%s: ", docname );
   va_start( ap, fmt );
   vprintf( fmt, ap );
   va_end( ap );
   printf( "\n" );
   nfail++;
}

static void text_init( Text *t ) {
   t->cap = 256;
   t->len = 0;
   t->text = malloc( t->cap );
   if( !t->text ) {
      fprintf( stderr, "out of memory\n" );
      exit( 2 );
   }
   t->text[ 0 ] = '\0';
}

static void text_free( Text *t ) {
   free( t->text );
   t->text = NULL;
   t->len = t->cap = 0;
}

static void text_append( Text *t, const char *s ) {
   size_t n = strlen( s );
   if( t->len + n + 1 > t->cap ) {
      while( t->len + n + 1 > t->cap ) t->cap *= 2;
      t->text = realloc( t->text, t->cap );
      if( !t->text ) {
         fprintf( stderr, "out of memory\n" );
         exit( 2 );
      }
   }
   memcpy( t->text + t->len, s, n + 1 );
   t->len += n;
}

/* Append each line the channel writes, followed by a newline, to the Text
   in sink_text, exactly as the line is delivered. */
static void sink( const char *line ) {
   if( !sink_text ) return;
   text_append( sink_text, line );
   text_append( sink_text, "\n" );
}

/* Deliver the next line of the source text, without its newline (or the
   carriage return before one).  A newline ending the text does not start
   another line. */
static const char *source( void ) {
   char *line;
   char *nl;
   size_t n;

   if( !source_pos || source_pos >= source_end ) return NULL;
   line = source_pos;
   nl = memchr( line, '\n', (size_t) ( source_end - line ) );
   if( nl ) {
      *nl = '\0';
      source_pos = nl + 1;
   } else {
      source_pos = source_end;
   }
   n = strlen( line );
   if( n && line[ n - 1 ] == '\r' ) line[ n - 1 ] = '\0';
   return line;
}

/* The first report of an error made within a call to a public function is
   preceded by a context message, "AST: Error in routine ... at line ... in
   file ...", naming the caller's routine, line and file (astError_ in
   src/error.c).  That message says where this program called the library,
   not what the library reported, so it is passed over: the message an
   .error file records is the first one after it. */
static void capture_err( int status_value, const char *message ) {
   (void) status_value;
   nmessages++;
   if( nmessages == 1 && !strncmp( message, "AST: Error", 10 ) ) return;
   if( !have_error ) {
      snprintf( first_error, sizeof first_error, "%s", message );
      have_error = 1;
   }
}

/* The path of a file of the corpus. */
static void corpus_path( char *buf, size_t size, const char *dir,
                         const char *name, const char *ext ) {
   if( (size_t) snprintf( buf, size, "%s/stcs/%s%s%s", dir, name,
                          ext ? "." : "", ext ? ext : "" ) >= size ) {
      fprintf( stderr, "path too long: %s/stcs/%s\n", dir, name );
      exit( 2 );
   }
}

static int file_exists( const char *path ) {
   FILE *fp = fopen( path, "r" );
   if( !fp ) return 0;
   fclose( fp );
   return 1;
}

/* Read the whole of a file into "t", which is initialised here. */
static void read_file( const char *path, Text *t ) {
   char buf[ 4096 ];
   size_t n;
   FILE *fp = fopen( path, "rb" );
   if( !fp ) {
      fprintf( stderr, "%s: cannot open %s\n", docname, path );
      exit( 2 );
   }
   text_init( t );
   while( ( n = fread( buf, 1, sizeof buf - 1, fp ) ) > 0 ) {
      buf[ n ] = '\0';
      if( strlen( buf ) != n ) {
         fprintf( stderr, "%s: %s holds a null character\n", docname, path );
         exit( 2 );
      }
      text_append( t, buf );
   }
   fclose( fp );
}

/* Does "got" match the expected text "want"?  Identical texts match
   everywhere; away from the capture platform, so do texts with the same
   number of lines whose lines match by the rule of compare_dumps.c. */
static int texts_match( const char *got, const char *want ) {
   static const int capture_platform = CAPTURE_PLATFORM;
   char *g;
   char *w;
   char *gl;
   char *wl;
   int ok = 1;

   if( !strcmp( got, want ) ) return 1;
   if( capture_platform ) return 0;

   g = malloc( strlen( got ) + 1 );
   w = malloc( strlen( want ) + 1 );
   if( !g || !w ) {
      fprintf( stderr, "out of memory\n" );
      exit( 2 );
   }
   strcpy( g, got );
   strcpy( w, want );
   gl = g;
   wl = w;
   while( ok && *gl && *wl ) {
      char *gn = strchr( gl, '\n' );
      char *wn = strchr( wl, '\n' );
      if( gn ) *gn = '\0';
      if( wn ) *wn = '\0';
      ok = lines_match( gl, wl );
      gl = gn ? gn + 1 : gl + strlen( gl );
      wl = wn ? wn + 1 : wl + strlen( wl );
   }
   if( ok ) ok = !*gl && !*wl;
   free( g );
   free( w );
   return ok;
}

/* Compare "got" with the file of extension "ext", reporting both texts on
   a difference. */
static void check_text( const char *got, const char *dir, const char *ext,
                        int exact ) {
   char path[ 4096 ];
   Text want;
   int ok;

   corpus_path( path, sizeof path, dir, docname, ext );
   read_file( path, &want );
   ok = exact ? !strcmp( got, want.text ) : texts_match( got, want.text );
   if( !ok ) {
      fail( "the text differs from %s.%s\n--- got\n%s--- expected\n%s",
            docname, ext, got, want.text );
   }
   text_free( &want );
}

/* Read "doc" through an StcsChan at ReportLevel 3 with the given StcsArea,
   StcsCoords and StcsProps.  The warnings, one per line, are appended to
   "warnings" when it is not NULL. */
static AstObject *read_stcs( const char *doc, int area, int coords,
                             int props, Text *warnings ) {
   AstStcsChan *ch;
   AstObject *obj;
   AstKeyMap *km;
   char *copy;
   size_t n = strlen( doc );

   copy = malloc( n + 1 );
   if( !copy ) {
      fprintf( stderr, "out of memory\n" );
      exit( 2 );
   }
   memcpy( copy, doc, n + 1 );
   source_pos = copy;
   source_end = copy + n;

   ch = astStcsChan( source, NULL,
                     "ReportLevel=3,StcsArea=%d,StcsCoords=%d,StcsProps=%d",
                     area, coords, props );
   obj = astRead( ch );
   if( warnings && astOK ) {
      km = astWarnings( ch );
      if( km ) {
         int i;
         for( i = 1; i <= astMapSize( km ) && astOK; i++ ) {
            char key[ 32 ];
            const char *msg;
            snprintf( key, sizeof key, "Warning_%d", i );
            if( astMapGet0C( km, key, &msg ) ) {
               text_append( warnings, msg );
               text_append( warnings, "\n" );
            } else {
               fail( "the warnings have no %s", key );
            }
         }
         km = astAnnul( km );
      }
   }
   ch = astAnnul( ch );
   source_pos = source_end = NULL;
   free( copy );
   return obj;
}

/* Read "doc", which must fail, capturing the first message astPutErr
   receives.  Returns the status the read left, which is then cleared. */
static int read_failing( const char *doc ) {
   AstObject *obj;
   int code;

   first_error[ 0 ] = '\0';
   have_error = 0;
   nmessages = 0;
   astSetPutErr( capture_err );
   obj = read_stcs( doc, 1, 1, 1, NULL );
   astSetPutErr( NULL );
   code = astStatus;
   astClearStatus;
   if( obj ) obj = astAnnul( obj );
   return code;
}

/* Append the Native dump of "obj", written by a default Channel, to "t". */
static void dump( AstObject *obj, Text *t ) {
   AstChannel *ch = astChannel( NULL, sink, " " );
   sink_text = t;
   astWrite( ch, obj );
   sink_text = NULL;
   ch = astAnnul( ch );
}

/* Write "obj" through an StcsChan at ReportLevel 3 with the given Indent
   and StcsLength, appending the text to "t".  Returns the number of
   objects written. */
static int write_stcs( AstObject *obj, int indent, int length, Text *t ) {
   AstStcsChan *ch;
   int n;

   ch = astStcsChan( NULL, sink, "ReportLevel=3,Indent=%d,StcsLength=%d",
                     indent, length );
   sink_text = t;
   n = astWrite( ch, obj );
   sink_text = NULL;
   ch = astAnnul( ch );
   return n;
}

/* Report and clear an error left by the step "what". */
static int failed( const char *what ) {
   if( astOK ) return 0;
   fail( "%s failed with status %d", what, astStatus );
   astClearStatus;
   return 1;
}

/* The .error check: the read fails with the code and message the file
   names. */
static void check_error( const char *dir, const char *doc ) {
   char path[ 4096 ];
   Text want;
   char *msg;
   char *end;
   int code;
   int i;

   corpus_path( path, sizeof path, dir, docname, "error" );
   read_file( path, &want );
   msg = strchr( want.text, '\n' );
   end = msg ? strchr( msg + 1, '\n' ) : NULL;
   if( !msg || !end || end[ 1 ] ) {
      fprintf( stderr, "%s: %s is not two lines\n", docname, path );
      exit( 2 );
   }
   *msg++ = '\0';
   *end = '\0';

   for( i = 0; i < NERROR_CODES; i++ ) {
      if( !strcmp( ERROR_CODES[ i ].name, want.text ) ) break;
   }
   if( i == NERROR_CODES ) {
      fprintf( stderr, "%s: %s names %s, which is not in ERROR_CODES\n",
               docname, path, want.text );
      exit( 2 );
   }

   code = read_failing( doc );
   if( code == 0 ) {
      fail( "the read succeeded, but %s.error expects %s", docname,
            want.text );
   } else if( code != ERROR_CODES[ i ].code ) {
      fail( "the read failed with status %d, not %s (%d)", code, want.text,
            ERROR_CODES[ i ].code );
   } else if( strcmp( first_error, msg ) ) {
      fail( "the first error message differs from %s.error\n--- got\n%s\n"
            "--- expected\n%s", docname, first_error, msg );
   }
   text_free( &want );
}

/* The reading checks.  Returns the object read with all three attributes
   set, or NULL if there is none. */
static AstObject *check_reading( const char *dir, const char *doc ) {
   AstObject *obj;
   AstObject *props;
   Text warnings;
   Text t;

   text_init( &warnings );
   obj = read_stcs( doc, 1, 1, 1, &warnings );
   if( failed( "reading the document" ) || !obj ) {
      if( !nfail ) fail( "no object was read" );
      text_free( &warnings );
      return NULL;
   }

   text_init( &t );
   dump( obj, &t );
   if( !failed( "dumping the object read" ) ) {
      check_text( t.text, dir, "native", 0 );
   }
   text_free( &t );

   props = read_stcs( doc, 0, 0, 1, NULL );
   if( !failed( "reading the properties alone" ) ) {
      if( !props || !astIsAKeyMap( props ) ) {
         fail( "reading the properties alone gave %s, not a KeyMap",
               props ? astGetC( props, "Class" ) : "no object" );
      } else {
         text_init( &t );
         dump( props, &t );
         if( !failed( "dumping the properties" ) ) {
            check_text( t.text, dir, "props.native", 0 );
         }
         text_free( &t );
      }
   }
   if( props ) props = astAnnul( props );

   check_text( warnings.text, dir, "warnings", 1 );
   text_free( &warnings );
   return obj;
}

static int writes_nothing( const char *name ) {
   int i;
   for( i = 0; i < NWRITES_NOTHING; i++ ) {
      if( !strcmp( WRITES_NOTHING_EXCLUDED[ i ].name, name ) ) return 1;
   }
   return 0;
}

static const char *read_back_excluded( const char *name ) {
   int i;
   for( i = 0; i < NREAD_BACK; i++ ) {
      if( !strcmp( READ_BACK_EXCLUDED[ i ].name, name ) ) {
         return READ_BACK_EXCLUDED[ i ].why;
      }
   }
   return NULL;
}

/* Write "obj" in "variant" and compare the text with its file. */
static void check_variant( AstObject *obj, const char *dir,
                           const Variant *variant ) {
   Text t;
   int want = writes_nothing( docname ) ? 0 : 1;
   int n;

   text_init( &t );
   n = write_stcs( obj, variant->indent, variant->length, &t );
   if( !failed( "writing" ) ) {
      if( n != want ) {
         fail( "writing %s wrote %d objects, not %d%s", variant->ext, n,
               want, want ? "" : "; remove it from WRITES_NOTHING_EXCLUDED" );
      }
      check_text( t.text, dir, variant->ext, 0 );
   }
   text_free( &t );
}

/* The writing checks, and the read-back of the .out text. */
static void check_writing( AstObject *obj, const char *dir, int indent ) {
   char path[ 4096 ];
   const char *why;
   AstObject *again;
   Text out;
   Text t;
   int i;
   int n;

   for( i = 0; i < NWRITE_VARIANTS; i++ ) {
      check_variant( obj, dir, &WRITE_VARIANTS[ i ] );
   }
   corpus_path( path, sizeof path, dir, docname, INDENT_VARIANT.ext );
   if( indent ) {
      check_variant( obj, dir, &INDENT_VARIANT );
   } else if( file_exists( path ) ) {
      fail( "%s.%s exists but the corpus.txt row does not say indent",
            docname, INDENT_VARIANT.ext );
   }

   if( writes_nothing( docname ) ) return;

   corpus_path( path, sizeof path, dir, docname, "out" );
   read_file( path, &out );
   why = read_back_excluded( docname );
   if( why ) {
      n = read_failing( out.text );
      if( n == 0 ) {
         fail( "%s.out now reads; remove it from READ_BACK_EXCLUDED (%s)",
               docname, why );
      } else if( n != AST__BADIN ) {
         fail( "%s.out fails to read with status %d, not AST__BADIN: %s",
               docname, n, first_error );
      }
   } else {
      again = read_stcs( out.text, 1, 1, 1, NULL );
      if( !failed( "reading back the .out text" ) ) {
         if( !again ) {
            fail( "%s.out read back gives no object", docname );
         } else {
            text_init( &t );
            n = write_stcs( again, 0, 70, &t );
            if( !failed( "writing the .out text read back" ) ) {
               if( n != 1 ) {
                  fail( "%s.out read back writes %d objects", docname, n );
               }
               if( !texts_match( t.text, out.text ) ) {
                  fail( "%s.out read back is written as other text\n"
                        "--- got\n%s--- expected\n%s", docname, t.text,
                        out.text );
               }
            }
            text_free( &t );
            again = astAnnul( again );
         }
      }
   }
   text_free( &out );
}

/* Find the row of corpus.txt for "name" and return whether it says
   "indent".  Every document named in an exclusion list must have a row. */
static int corpus_row( const char *dir, const char *name ) {
   char path[ 4096 ];
   char line[ 4096 ];
   int found = 0;
   int indent = 0;
   int nwn = 0;
   int nrb = 0;
   int i;
   FILE *fp;

   if( (size_t) snprintf( path, sizeof path, "%s/stcs/corpus.txt", dir )
       >= sizeof path ) {
      fprintf( stderr, "path too long: %s/stcs/corpus.txt\n", dir );
      exit( 2 );
   }
   fp = fopen( path, "r" );
   if( !fp ) {
      fprintf( stderr, "%s: cannot open %s\n", name, path );
      exit( 2 );
   }
   while( fgets( line, sizeof line, fp ) ) {
      char *save = NULL;
      char *word;
      char *hash = strchr( line, '#' );
      if( hash ) *hash = '\0';
      word = strtok_r( line, " \t\r\n", &save );
      if( !word ) continue;
      for( i = 0; i < NWRITES_NOTHING; i++ ) {
         if( !strcmp( WRITES_NOTHING_EXCLUDED[ i ].name, word ) ) nwn++;
      }
      for( i = 0; i < NREAD_BACK; i++ ) {
         if( !strcmp( READ_BACK_EXCLUDED[ i ].name, word ) ) nrb++;
      }
      if( strcmp( word, name ) ) continue;
      if( found ) {
         fprintf( stderr, "%s: corpus.txt names it twice\n", name );
         exit( 2 );
      }
      found = 1;
      while( ( word = strtok_r( NULL, " \t\r\n", &save ) ) ) {
         if( !strcmp( word, "indent" ) ) indent = 1;
      }
   }
   fclose( fp );
   if( !found ) {
      fprintf( stderr, "%s: no row in %s\n", name, path );
      exit( 2 );
   }
   if( nwn != NWRITES_NOTHING || nrb != NREAD_BACK ) {
      fprintf( stderr, "%s: a document in WRITES_NOTHING_EXCLUDED or "
               "READ_BACK_EXCLUDED has no row in %s\n", name, path );
      exit( 2 );
   }
   return indent;
}

int main( int argc, char *argv[] ) {
   char path[ 4096 ];
   const char *dir;
   AstObject *obj;
   Text doc;
   int indent;
   int status = 0;

   if( argc != 3 ) {
      fprintf( stderr, "usage: check_stcs_corpus <fixtures-dir> <name>\n" );
      return 2;
   }
   dir = argv[ 1 ];
   docname = argv[ 2 ];
   indent = corpus_row( dir, docname );

   corpus_path( path, sizeof path, dir, docname, "stcs" );
   read_file( path, &doc );

   astWatch( &status );
   astBegin;

   corpus_path( path, sizeof path, dir, docname, "error" );
   if( file_exists( path ) ) {
      check_error( dir, doc.text );
   } else {
      obj = check_reading( dir, doc.text );
      if( obj ) {
         check_writing( obj, dir, indent );
         obj = astAnnul( obj );
      }
   }

   astEnd;
   text_free( &doc );

   if( nfail ) {
      printf( "%s: %d check%s failed\n", docname, nfail,
              nfail == 1 ? "" : "s" );
      return 1;
   }
   printf( "%s: every expectation is met\n", docname );
   return 0;
}
