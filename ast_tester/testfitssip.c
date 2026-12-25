/*
*  Name:
*     testfitssip

*  Purpose:
*     Check that a FITS header with a SIP distortion gives the right
*     positions, whichever A and B coefficients it has.

*  Description:
*     The SIP convention describes a distortion as a correction. If (u,v)
*     is the offset of a pixel from the reference pixel, the distorted
*     offset is
*
*        U = u + sum( A_p_q * u^p * v^q )
*        V = v + sum( B_p_q * u^p * v^q )
*
*     and the header may also describe the opposite direction:
*
*        u = U + sum( AP_p_q * U^p * V^q )
*        v = V + sum( BP_p_q * U^p * V^q )
*
*     A coefficient that is not in the header is zero. The first term of each
*     expression is not a coefficient, so it does not depend on what is in
*     the header. This program reads headers with various sets of
*     coefficients and compares the positions with those that it finds
*     itself, from these expressions and the definition of the TAN
*     projection. The cases are:
*
*       - Every combination of A_2_0, A_0_2, B_2_0 and B_0_2, in the primary
*         axis description and in an alternate one. Each header must also
*         give the original pixel position when the sky position is
*         transformed back, and must do the same after it has been written
*         by astWrite and read again.
*       - Cross terms, and terms that are linear in the other axis.
*       - Every combination of AP_2_0, AP_0_2, BP_2_0 and BP_0_2, used as
*         supplied (the SipReplace attribute is zero).
*       - Headers in which only one direction has coefficients. The other
*         direction must be undefined if the coefficients are used as
*         supplied. If AP and BP are the only ones and SipReplace has its
*         default value, there must be a forward transformation that agrees
*         with them.
*
*     It also checks the A_ORDER, B_ORDER, AP_ORDER and BP_ORDER keywords
*     that astWrite puts in a header. The convention gives each a value of at
*     least 2, even if there are no coefficients of that order, and other
*     software may need both keywords of a pair even if one of the two axes
*     has no coefficients at all.

*  Notes:
*     - This is a native C test with no Fortran original.
*     - Public C API only.
*/

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#include "ast.h"

/* The number of pixels on each axis, the reference pixel, the pixel size in
   degrees, and the celestial coordinates of the reference point in degrees.
   The reference pixel is not at the centre of the image, and is different on
   the two axes. */
#define NPIX 100
#define CRPIX1 40.5
#define CRPIX2 55.0
#define CDELT1 -0.01
#define CDELT2 0.01
#define CRVAL1 10.0
#define CRVAL2 20.0

/* The number of positions checked on each axis of the image. */
#define NPOS 5

/* The largest acceptable errors, in pixels. The first is for a position that
   is given exactly by the header. The second is for one that involves a
   transformation which AST finds itself, by fitting a polynomial or by
   iteration.
   This includes every position in a header written by astWrite, since the
   reference pixel is found from the inverse. */
#define TOL 1.0E-8
#define FITTOL 1.0E-3

/* The indices of the four sets of coefficients. */
#define A 0
#define B 1
#define AP 2
#define BP 3

/* The most coefficients in any header used here. */
#define MXCOEFF 8

#define DD2R 0.017453292519943295769

/* A coefficient of a SIP polynomial. */
typedef struct Coeff {
   int set;           /* A, B, AP or BP */
   int p;             /* The power of u (or U) */
   int q;             /* The power of v (or V) */
   double value;
} Coeff;

/* A list of coefficients. */
typedef struct Sip {
   int ncoeff;
   Coeff coeff[ MXCOEFF ];
} Sip;

static const char *const setname[] = { "A", "B", "AP", "BP" };

/* No coefficients. */
static const Sip nosip = { 0, { { 0, 0, 0, 0.0 } } };

static int failures = 0;

static void fail( const char *test, const char *fmt, ... )
   __attribute__((format(printf, 2, 3)));
static void put( AstFitsChan *fc, const char *fmt, ... )
   __attribute__((format(printf, 2, 3)));

/* Report a failed test. */
static void fail( const char *test, const char *fmt, ... ) {
   va_list args;
   fprintf( stderr, "testfitssip: %s: ", test );
   va_start( args, fmt );
   vfprintf( stderr, fmt, args );
   va_end( args );
   fputc( '\n', stderr );
   failures++;
}

/* Append a card to a FitsChan. */
static void put( AstFitsChan *fc, const char *fmt, ... ) {
   char card[ 81 ];
   va_list args;
   va_start( args, fmt );
   vsnprintf( card, sizeof( card ), fmt, args );
   va_end( args );
   astPutFits( fc, card, 0 );
}

/* Append a coefficient to a list. */
static void add( Sip *sip, int set, int p, int q, double value ) {
   Coeff *c = sip->coeff + sip->ncoeff++;
   c->set = set;
   c->p = p;
   c->q = q;
   c->value = value;
}

/* Append the quadratic coefficients selected by the bits of "mask" to a
   list. "first" is A for the forward polynomials and AP for the inverse
   ones. Every coefficient is different, so none can be mistaken for
   another. */
static void add_mask( Sip *sip, int first, int mask ) {
   if( mask & 1 ) add( sip, first, 2, 0, 1.0E-4 );
   if( mask & 2 ) add( sip, first, 0, 2, -0.7E-4 );
   if( mask & 4 ) add( sip, first + 1, 2, 0, 0.5E-4 );
   if( mask & 8 ) add( sip, first + 1, 0, 2, -1.3E-4 );
}

/* Write the names of the coefficients in a list into a string. */
static void describe( const Sip *sip, char *text, size_t len ) {
   size_t nc = 0;
   int i;
   snprintf( text, len, "no coefficients" );
   for( i = 0; i < sip->ncoeff && nc < len; i++ ) {
      nc += snprintf( text + nc, len - nc, "%s%s_%d_%d", i ? " " : "",
                      setname[ sip->coeff[ i ].set ], sip->coeff[ i ].p,
                      sip->coeff[ i ].q );
   }
}

/* Append the cards of one axis description. "s" is the letter of an
   alternate description, or an empty string for the primary one. */
static void put_axes( AstFitsChan *fc, const char *s, const Sip *sip ) {
   char name[ 16 ];
   int i;
   int order;
   int set;

   put( fc, "CTYPE1%-2s= 'RA---TAN-SIP'", s );
   put( fc, "CTYPE2%-2s= 'DEC--TAN-SIP'", s );
   put( fc, "CRPIX1%-2s= %.1f", s, CRPIX1 );
   put( fc, "CRPIX2%-2s= %.1f", s, CRPIX2 );
   put( fc, "CDELT1%-2s= %.2f", s, CDELT1 );
   put( fc, "CDELT2%-2s= %.2f", s, CDELT2 );
   put( fc, "CRVAL1%-2s= %.1f", s, CRVAL1 );
   put( fc, "CRVAL2%-2s= %.1f", s, CRVAL2 );
   snprintf( name, sizeof( name ), "RADESYS%s", s );
   put( fc, "%-8s= 'ICRS'", name );

   for( set = A; set <= BP; set++ ) {
      order = 0;
      for( i = 0; i < sip->ncoeff; i++ ) {
         const Coeff *c = sip->coeff + i;
         if( c->set == set ) {
            snprintf( name, sizeof( name ), "%s_%d_%d%s", setname[ set ], c->p,
                      c->q, s );
            put( fc, "%-8s= %.17g", name, c->value );
            if( c->p + c->q > order ) order = c->p + c->q;
         }
      }
      if( order ) {
         snprintf( name, sizeof( name ), "%s_ORDER%s", setname[ set ], s );
         put( fc, "%-8s= %d", name, order );
      }
   }
}

/* A FitsChan that holds a header with the given coefficients. If "alt" is
   not NULL, the header also has an alternate axis description "A" with those
   coefficients. */
static AstFitsChan *header( const Sip *sip, const Sip *alt ) {
   AstFitsChan *fc = astFitsChan( NULL, NULL, " " );
   put( fc, "NAXIS   = 2" );
   put( fc, "NAXIS1  = %d", NPIX );
   put( fc, "NAXIS2  = %d", NPIX );
   put_axes( fc, "", sip );
   if( alt ) put_axes( fc, "A", alt );
   astClear( fc, "Card" );
   return fc;
}

/* The value of the polynomial for one of the four sets of coefficients. */
static double poly( const Sip *sip, int set, double x, double y ) {
   double sum = 0.0;
   int i;
   for( i = 0; i < sip->ncoeff; i++ ) {
      const Coeff *c = sip->coeff + i;
      if( c->set == set ) sum += c->value*pow( x, c->p )*pow( y, c->q );
   }
   return sum;
}

/* The celestial coordinates, in radians, at a distorted offset from the
   reference pixel. These are the equations that define a gnomonic
   projection. */
static void sky( double udist, double vdist, double *lon, double *lat ) {
   double xi = CDELT1*udist*DD2R;
   double eta = CDELT2*vdist*DD2R;
   double lat0 = CRVAL2*DD2R;
   double den = cos( lat0 ) - eta*sin( lat0 );
   *lon = CRVAL1*DD2R + atan2( xi, den );
   *lat = atan2( sin( lat0 ) + eta*cos( lat0 ), sqrt( xi*xi + den*den ) );
}

/* The distance in pixels between two positions on the sky that are close to
   each other. A bad position is a long way from anywhere. */
static double skydist( double lon1, double lat1, double lon2, double lat2 ) {
   if( lon1 == AST__BAD || lat1 == AST__BAD ) return HUGE_VAL;
   return hypot( remainder( lon1 - lon2, 360.0*DD2R )*cos( lat2 ),
                 lat1 - lat2 )/( CDELT2*DD2R );
}

/* Check that a Mapping from pixel to celestial coordinates applies the A and
   B polynomials of a header. If "invtol" is not zero, the Mapping must also
   recover the pixel positions, to within that many pixels. */
static void check_forward( const char *test, AstMapping *map, const Sip *sip,
                           double tol, double invtol ) {
   double dist;
   double lat;
   double lon;
   double maxdist = 0.0;
   double maxinv = 0.0;
   double u;
   double v;
   double x[ NPOS*NPOS ];
   double xi[ NPOS*NPOS ];
   double xo[ NPOS*NPOS ];
   double y[ NPOS*NPOS ];
   double yi[ NPOS*NPOS ];
   double yo[ NPOS*NPOS ];
   int i;

   for( i = 0; i < NPOS*NPOS; i++ ) {
      x[ i ] = 1.0 + ( i % NPOS )*( NPIX - 1.0 )/( NPOS - 1.0 );
      y[ i ] = 1.0 + ( i / NPOS )*( NPIX - 1.0 )/( NPOS - 1.0 );
   }
   astTran2( map, NPOS*NPOS, x, y, 1, xo, yo );
   if( astOK && invtol > 0.0 ) {
      astTran2( map, NPOS*NPOS, xo, yo, 0, xi, yi );
   }
   if( !astOK ) return;

   for( i = 0; i < NPOS*NPOS; i++ ) {
      u = x[ i ] - CRPIX1;
      v = y[ i ] - CRPIX2;
      sky( u + poly( sip, A, u, v ), v + poly( sip, B, u, v ), &lon, &lat );
      dist = skydist( xo[ i ], yo[ i ], lon, lat );
      if( dist > maxdist ) maxdist = dist;
      if( invtol > 0.0 ) {
         dist = ( xi[ i ] == AST__BAD || yi[ i ] == AST__BAD ) ? HUGE_VAL :
                hypot( xi[ i ] - x[ i ], yi[ i ] - y[ i ] );
         if( dist > maxinv ) maxinv = dist;
      }
   }
   if( maxdist > tol ) {
      fail( test, "sky positions are wrong by up to %g pixels", maxdist );
   }
   if( maxinv > invtol ) {
      fail( test, "pixel positions are not recovered: they are wrong by up to "
            "%g pixels", maxinv );
   }
}

/* Check that the inverse of a Mapping from pixel to celestial coordinates
   applies the AP and BP polynomials of a header. If "fwdtol" is not zero, the
   forward transformation must also give the original sky positions for the
   pixel positions that the polynomials give, to within that many pixels. */
static void check_inverse( const char *test, AstMapping *map, const Sip *sip,
                           double fwdtol ) {
   double dist;
   double lat[ NPOS*NPOS ];
   double lon[ NPOS*NPOS ];
   double maxdist = 0.0;
   double maxfwd = 0.0;
   double udist[ NPOS*NPOS ];
   double vdist[ NPOS*NPOS ];
   double x[ NPOS*NPOS ];
   double xo[ NPOS*NPOS ];
   double y[ NPOS*NPOS ];
   double yo[ NPOS*NPOS ];
   int i;

   for( i = 0; i < NPOS*NPOS; i++ ) {
      udist[ i ] = ( ( i % NPOS )/( NPOS - 1.0 ) - 0.4 )*NPIX;
      vdist[ i ] = ( ( i / NPOS )/( NPOS - 1.0 ) - 0.55 )*NPIX;
      sky( udist[ i ], vdist[ i ], lon + i, lat + i );
      x[ i ] = CRPIX1 + udist[ i ] + poly( sip, AP, udist[ i ], vdist[ i ] );
      y[ i ] = CRPIX2 + vdist[ i ] + poly( sip, BP, udist[ i ], vdist[ i ] );
   }

   astTran2( map, NPOS*NPOS, lon, lat, 0, xo, yo );
   if( !astOK ) return;
   for( i = 0; i < NPOS*NPOS; i++ ) {
      dist = ( xo[ i ] == AST__BAD || yo[ i ] == AST__BAD ) ? HUGE_VAL :
             hypot( xo[ i ] - x[ i ], yo[ i ] - y[ i ] );
      if( dist > maxdist ) maxdist = dist;
   }
   if( maxdist > TOL ) {
      fail( test, "pixel positions are wrong by up to %g pixels", maxdist );
   }

   if( fwdtol > 0.0 ) {
      astTran2( map, NPOS*NPOS, x, y, 1, xo, yo );
      if( !astOK ) return;
      for( i = 0; i < NPOS*NPOS; i++ ) {
         dist = skydist( xo[ i ], yo[ i ], lon[ i ], lat[ i ] );
         if( dist > maxfwd ) maxfwd = dist;
      }
      if( maxfwd > fwdtol ) {
         fail( test, "sky positions are not recovered: they are wrong by up "
               "to %g pixels", maxfwd );
      }
   }
}

/* Read a FrameSet from a header. Returns NULL and reports a failure if there
   is none. */
static AstFrameSet *read_header( const char *test, AstFitsChan *fc ) {
   AstFrameSet *fs = astRead( fc );
   if( !astOK ) {
      fail( test, "error %d was reported when the header was read", astStatus );
      astClearStatus;
      fs = NULL;
   } else if( !fs ) {
      fail( test, "the header was not read" );
   }
   return fs;
}

/* Clear an error that is reported by anything other than astRead. */
static void check_status( const char *test ) {
   if( !astOK ) {
      fail( test, "error %d was reported", astStatus );
      astClearStatus;
   }
}

/* The Mapping from pixel coordinates to the Frame that has a given Ident. */
static AstMapping *ident_mapping( AstFrameSet *fs, const char *ident ) {
   AstMapping *result = NULL;
   int i;
   for( i = 1; i <= astGetI( fs, "Nframe" ) && !result; i++ ) {
      if( !strcmp( astGetC( astGetFrame( fs, i ), "Ident" ), ident ) ) {
         result = astGetMapping( fs, AST__BASE, i );
      }
   }
   return result;
}

/* The number of coefficients that a list has for one of the four sets. */
static int count( const Sip *sip, int set ) {
   int i;
   int n = 0;
   for( i = 0; i < sip->ncoeff; i++ ) n += ( sip->coeff[ i ].set == set );
   return n;
}

/* Check the keywords that give the orders of the polynomials in a header that
   was written by astWrite. If the header has coefficients for either axis in
   some direction, both orders must be there. Each must be that of the highest
   order coefficient for the axis, or 2 if that is larger. If the header has no
   such coefficients, neither may be there. The keywords have no alternate
   form, so they must allow for the coefficients of every axis description.
   "sip" and "alt" hold the A and B coefficients that the primary description
   and alternate description "A" should have. */
static void check_orders( const char *test, AstFitsChan *fc, const Sip *sip,
                          const Sip *alt ) {
   char card[ 81 ];
   char name[ 9 ];
   int found[ 4 ];
   int ialt;
   int maxpow[ 4 ];
   int ncoeff[ 4 ][ 2 ];
   int order[ 4 ];
   int p;
   int q;
   int set;

   for( set = A; set <= BP; set++ ) {
      maxpow[ set ] = 2;
      for( ialt = 0; ialt < 2; ialt++ ) {
         ncoeff[ set ][ ialt ] = 0;
         for( p = 0; p <= 9; p++ ) {
            for( q = 0; q <= 9; q++ ) {
               snprintf( name, sizeof( name ), "%s_%d_%d%s", setname[ set ], p,
                         q, ialt ? "A" : "" );
               astClear( fc, "Card" );
               if( astFindFits( fc, name, card, 0 ) ) {
                  ncoeff[ set ][ ialt ]++;
                  if( p + q > maxpow[ set ] ) maxpow[ set ] = p + q;
               }
            }
         }
      }
      snprintf( name, sizeof( name ), "%s_ORDER", setname[ set ] );
      astClear( fc, "Card" );
      found[ set ] = astGetFitsI( fc, name, order + set );
   }
   if( !astOK ) return;

   for( set = A; set <= BP; set++ ) {
      int first = set - set%2;
      if( ncoeff[ first ][ 0 ] + ncoeff[ first ][ 1 ] +
          ncoeff[ first + 1 ][ 0 ] + ncoeff[ first + 1 ][ 1 ] == 0 ) {
         if( found[ set ] ) {
            fail( test, "%s_ORDER is in a header with no such coefficients",
                  setname[ set ] );
         }
      } else if( !found[ set ] ) {
         fail( test, "there is no %s_ORDER", setname[ set ] );
      } else if( order[ set ] != maxpow[ set ] ) {
         fail( test, "%s_ORDER is %d, not %d", setname[ set ], order[ set ],
               maxpow[ set ] );
      }
   }

   for( set = A; set <= B; set++ ) {
      if( ncoeff[ set ][ 0 ] != count( sip, set ) ||
          ncoeff[ set ][ 1 ] != count( alt, set ) ) {
         fail( test, "there are %d and %d %s coefficients in the primary and "
               "alternate descriptions, not %d and %d", ncoeff[ set ][ 0 ],
               ncoeff[ set ][ 1 ], setname[ set ], count( sip, set ),
               count( alt, set ) );
      }
   }
}

/* Every combination of the quadratic terms that depend on one axis, in the
   primary description. The alternate description has the terms that the
   primary one does not. */
static void test_forward( void ) {
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstMapping *map;
   Sip alt;
   Sip sip;
   char test[ 100 ];
   char text[ 60 ];
   int mask;

   for( mask = 0; mask < 16; mask++ ) {
      astBegin;
      sip.ncoeff = alt.ncoeff = 0;
      add_mask( &sip, A, mask );
      add_mask( &alt, A, 15 - mask );

      describe( &sip, text, sizeof( text ) );
      snprintf( test, sizeof( test ), "%s", text );
      fs = read_header( test, header( &sip, &alt ) );
      if( fs ) {
         check_forward( test, (AstMapping *) fs, &sip, TOL, FITTOL );
         check_status( test );

         describe( &alt, text, sizeof( text ) );
         snprintf( test, sizeof( test ), "%s in an alternate description",
                   text );
         map = ident_mapping( fs, "A" );
         if( map ) {
            check_forward( test, map, &alt, TOL, FITTOL );
         } else {
            fail( test, "there is no Frame for it" );
         }
         check_status( test );
      }

/* Write the primary description to another header, and read it back. */
      describe( &sip, text, sizeof( text ) );
      snprintf( test, sizeof( test ), "%s, written by astWrite", text );
      fs = read_header( test, header( &sip, NULL ) );
      if( fs ) {
         fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,SipOK=1" );
         put( fc, "NAXIS1  = %d", NPIX );
         put( fc, "NAXIS2  = %d", NPIX );
         if( astWrite( fc, fs ) != 1 ) {
            fail( test, "the header was not written" );
         } else {
            check_orders( test, fc, &sip, &nosip );
            astClear( fc, "Card" );
            fs = read_header( test, fc );
            if( fs ) check_forward( test, (AstMapping *) fs, &sip, FITTOL,
                                    FITTOL );
         }
         check_status( test );
      }
      astEnd;
   }
}

/* Terms that involve the other axis, or both. */
static void test_cross( void ) {
   static const Sip sips[] = {
      { 1, { { A, 1, 1, 1.0E-4 } } },
      { 1, { { B, 1, 1, 1.0E-4 } } },
      { 2, { { A, 1, 1, 1.0E-4 }, { B, 1, 1, -0.7E-4 } } },
      { 1, { { A, 0, 1, 1.0E-2 } } },
      { 1, { { B, 1, 0, 1.0E-2 } } },
      { 2, { { A, 0, 1, 1.0E-2 }, { B, 1, 0, -0.7E-2 } } },
      { 2, { { A, 1, 0, 1.0E-2 }, { B, 0, 1, -0.7E-2 } } }
   };
   AstFrameSet *fs;
   char test[ 60 ];
   size_t i;

   for( i = 0; i < sizeof( sips )/sizeof( *sips ); i++ ) {
      astBegin;
      describe( sips + i, test, sizeof( test ) );
      fs = read_header( test, header( sips + i, NULL ) );
      if( fs ) check_forward( test, (AstMapping *) fs, sips + i, TOL, FITTOL );
      check_status( test );
      astEnd;
   }
}

/* The polynomials for the inverse direction, used as they are supplied. */
static void test_inverse( void ) {
   AstFitsChan *fc;
   AstFrameSet *fs;
   Sip sip;
   char test[ 100 ];
   char text[ 60 ];
   int fwd;
   int mask;

/* With and without polynomials for the forward direction. */
   for( fwd = 0; fwd < 2; fwd++ ) {
      for( mask = 1; mask < 16; mask++ ) {
         astBegin;
         sip.ncoeff = 0;
         if( fwd ) {
            add( &sip, A, 1, 1, 1.0E-4 );
            add( &sip, B, 1, 1, -0.7E-4 );
         }
         add_mask( &sip, AP, mask );
         describe( &sip, test, sizeof( test ) );
         fc = header( &sip, NULL );
         astSet( fc, "SipReplace=0" );
         fs = read_header( test, fc );
         if( fs ) {
            check_inverse( test, (AstMapping *) fs, &sip, 0.0 );
            if( fwd ) {
               check_forward( test, (AstMapping *) fs, &sip, TOL, 0.0 );
            } else if( astGetI( fs, "TranForward" ) ) {
               fail( test, "the forward transformation is defined, but the "
                     "header has no coefficients for it" );
            }
         }
         check_status( test );
         astEnd;
      }
   }

/* By default, a header that has polynomials only for the inverse direction is
   given a forward transformation that is fitted to them. The last two cases
   have a cross term for one axis and nothing for the other. */
   for( mask = 1; mask < 18; mask++ ) {
      astBegin;
      sip.ncoeff = 0;
      if( mask < 16 ) {
         add_mask( &sip, AP, mask );
      } else {
         add( &sip, mask == 16 ? AP : BP, 1, 1, 1.0E-4 );
      }
      describe( &sip, text, sizeof( text ) );
      snprintf( test, sizeof( test ), "%s with a fitted forward transformation",
                text );
      fs = read_header( test, header( &sip, NULL ) );
      if( fs ) check_inverse( test, (AstMapping *) fs, &sip, FITTOL );
      check_status( test );
      astEnd;
   }

/* The inverse of a header that has none is found by iteration. */
   for( mask = 1; mask < 16; mask++ ) {
      astBegin;
      sip.ncoeff = 0;
      add_mask( &sip, A, mask );
      describe( &sip, text, sizeof( text ) );
      snprintf( test, sizeof( test ), "%s and no inverse", text );
      fc = header( &sip, NULL );
      astSet( fc, "SipReplace=0" );
      fs = read_header( test, fc );
      if( fs ) check_forward( test, (AstMapping *) fs, &sip, TOL, FITTOL );
      check_status( test );
      astEnd;
   }
}

/* The keywords that give the orders of the polynomials, in other headers
   written by astWrite. */
static void test_orders( void ) {

/* The coefficients in the primary description and in alternate description
   "A", and the orders in an old header that is written over (zero if there is
   none). If "linear" is set, the coefficients only change the reference pixel
   and the matrix, so they are not in the new header. */
   static const struct {
      Sip sip;
      Sip alt;
      int old;
      int linear;
   } cases[] = {
      { { 2, { { A, 1, 0, 1.0E-2 }, { B, 0, 2, 1.0E-4 } } }, { 0 }, 0, 0 },
      { { 2, { { A, 0, 2, 1.0E-4 }, { B, 0, 1, 1.0E-2 } } }, { 0 }, 0, 0 },
      { { 2, { { A, 1, 0, 1.0E-2 }, { B, 0, 1, -0.7E-2 } } }, { 0 }, 0, 1 },
      { { 2, { { A, 0, 0, 1.0E-4 }, { B, 0, 2, 1.0E-4 } } }, { 0 }, 0, 0 },
      { { 1, { { A, 0, 0, 1.0E-4 } } }, { 0 }, 0, 1 },
      { { 1, { { A, 3, 0, 1.0E-6 } } }, { 0 }, 0, 0 },
      { { 2, { { A, 3, 0, 1.0E-6 }, { B, 0, 2, 1.0E-4 } } }, { 0 }, 0, 0 },
      { { 1, { { A, 2, 0, 1.0E-4 } } }, { 0 }, 5, 0 },
      { { 0 }, { 1, { { A, 2, 0, 1.0E-4 } } }, 0, 0 },
      { { 2, { { A, 3, 0, 1.0E-6 }, { B, 0, 3, 1.0E-6 } } },
        { 1, { { A, 2, 0, 1.0E-4 } } }, 0, 0 },
      { { 2, { { A, 2, 0, 1.0E-4 }, { B, 0, 3, 1.0E-6 } } },
        { 2, { { A, 3, 0, 1.0E-6 }, { B, 0, 2, 1.0E-4 } } }, 0, 0 }
   };
   AstFitsChan *fc;
   AstFrameSet *fs;
   AstMapping *map;
   char test[ 200 ];
   char text1[ 60 ];
   char text2[ 60 ];
   size_t i;

   for( i = 0; i < sizeof( cases )/sizeof( *cases ); i++ ) {
      const Sip *sip = &cases[ i ].sip;
      const Sip *alt = &cases[ i ].alt;
      astBegin;
      describe( sip, text1, sizeof( text1 ) );
      describe( alt, text2, sizeof( text2 ) );
      snprintf( test, sizeof( test ), "%s, written by astWrite%s%s%s", text1,
                cases[ i ].old ? " over an old header" : "",
                alt->ncoeff ? ", with an alternate description that has " : "",
                alt->ncoeff ? text2 : "" );

      fs = read_header( test, header( sip, alt->ncoeff ? alt : NULL ) );
      fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,SipOK=1" );
      put( fc, "NAXIS1  = %d", NPIX );
      put( fc, "NAXIS2  = %d", NPIX );
      if( cases[ i ].old ) {
         put( fc, "A_ORDER = %d", cases[ i ].old );
         put( fc, "B_ORDER = %d", cases[ i ].old );
      }

      if( fs && astWrite( fc, fs ) != 1 ) {
         fail( test, "the header was not written" );
      } else if( fs ) {
         check_orders( test, fc, cases[ i ].linear ? &nosip : sip, alt );
         astClear( fc, "Card" );
         fs = read_header( test, fc );
         if( fs ) check_forward( test, (AstMapping *) fs, sip, FITTOL, FITTOL );
         if( fs && alt->ncoeff ) {
            map = ident_mapping( fs, "A" );
            if( map ) {
               check_forward( test, map, alt, FITTOL, FITTOL );
            } else {
               fail( test, "there is no Frame for the alternate description" );
            }
         }
      }
      check_status( test );
      astEnd;
   }
}

int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );
   astBegin;

   test_forward();
   test_cross();
   test_inverse();
   test_orders();

   astEnd;
   check_status( "testfitssip" );

   if( failures ) {
      printf( "testfitssip: %d check(s) failed\n", failures );
   } else {
      printf( " All SIP tests passed\n" );
   }
   return failures ? 1 : 0;
}
