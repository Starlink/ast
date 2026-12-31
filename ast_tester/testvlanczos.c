/*
*  Name:
*     testvlanczos

*  Purpose:
*     Check the arithmetic of Lanczos interpolation in src/vlanczos.c.

*  Description:
*     The weights are compared with those that come from the definition of
*     the kernel. The interpolated values and variances are compared bit for
*     bit with a plain evaluation that rounds where vlanczos.c should, for
*     input with and without bad values, and for positions in all parts of
*     the input, at its edges and outside it. Blocks of many sizes are used,
*     and each point must have the same bits in all of them, and in every
*     build that the processor can run. The exception is a build without a
*     fused multiply-add on a processor that has one: its values may differ
*     in the last digits, so it is compared with an evaluation that does not
*     use one either.

*  Notes:
*     - This is a native C test with no Fortran original.
*     - Much of vlanczos.c is private, so this program includes that file
*     rather than linking with it. It must be compiled with the same options
*     as the library's own copy.
*     - If the compiler does not promise to follow the arithmetic exactly
*     (see VMATH_LIBM_ONLY in vmath_build.h), values need only agree to a
*     small tolerance.
*/

#include "vlanczos.c"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define NX 37                     /* Input pixels on the first axis */
#define NY 29                     /* Input pixels on the second axis */
#define NPOINT 1500               /* Positions for each case */
#define MARK -12345.678           /* Marks an element not to be written */
#define BADVAL -1000.0            /* The bad value */
#define PI 3.14159265358979323846

static int nfail = 0;

/* Report a failure, but only the first few of what may be many. */
static void fail( const char *test, const char *what, int point, double got,
                  double want ) {
   if( nfail++ < 20 ) {
      fprintf( stderr, "testvlanczos: %s: %s, point %d: %.17g, expected "
               "%.17g\n", test, what, point, got, want );
   }
}

/* Two values with the same bits, or both NaN. */
static int same( double a, double b ) {
#if VMATH_LIBM_ONLY
   return a == b || !( a - a == 0.0 ) || !( b - b == 0.0 ) ||
          fabs( a - b ) <= 1.0E-9*( 1.0 + fabs( a ) );
#else
   uint64_t ia, ib;
   memcpy( &ia, &a, sizeof( ia ) );
   memcpy( &ib, &b, sizeof( ib ) );
   return ia == ib || ( a != a && b != b );
#endif
}

/* A deterministic sequence of values in [0,1) (SplitMix64). */
static uint64_t seed = 1;
static double uniform( void ) {
   uint64_t z = ( seed += UINT64_C( 0x9e3779b97f4a7c15 ) );
   z = ( z ^ ( z >> 30 ) )*UINT64_C( 0xbf58476d1ce4e5b9 );
   z = ( z ^ ( z >> 27 ) )*UINT64_C( 0x94d049bb133111eb );
   z ^= z >> 31;
   return (double)( z >> 11 )/9007199254740992.0;
}

/* Weights. */
/* -------- */

/* The kernel at "k - f", from its definition. This is written as "j - h",
   where "j" is an integer and the magnitude of "h" is no more than a half.
   Both sines are found from the distance to the nearest of their zeros,
   which is not rounded if it is small, so that the kernel is accurate near
   all of its zeros. */
static double kernel_value( int order, int k, double f ) {
   int j = ( f > 0.5 ) ? k - 1 : k;
   double h = ( f > 0.5 ) ? f - 1.0 : f;
   double x = j - h;
   double s, sa;
   if( x == 0.0 ) return 1.0;
   if( j == order ? h <= 0.0 : j == -order ? h >= 0.0 : 0 ) return 0.0;
   s = sin( PI*h )*( ( j % 2 ) ? 1.0 : -1.0 );
   if( 2*j > order ) {
      sa = sin( PI*( ( order - j ) + h )/order );
   } else if( 2*j < -order ) {
      sa = -sin( PI*( ( order + j ) - h )/order );
   } else {
      sa = sin( PI*x/order );
   }
   return ( s/( PI*x ) )*( order*sa/( PI*x ) );
}

static void test_weights( void ) {
   static double w[ MAXTAP ][ BLOCK ], v[ MAXTAP ][ BLOCK ];
   const double special[] = { 0.0, 1.0E-300, 1.0E-20, 1.0E-9, 9.0E-8, 1.0E-5, 0.25,
                              0.5, 0.75, 1.0 - 1.0E-5, 1.0 - 1.0E-9,
                              1.0 - DBL_EPSILON/2, 1.0 };
   const int nspecial = (int)( sizeof( special )/sizeof( *special ) );
   double f[ BLOCK ], g[ BLOCK ];
   char test[ 60 ];
   int order, neighb, pass, p, t;

   for( order = AST__VLANCZOS_MINORDER; order <= AST__VLANCZOS_MAXORDER;
        order++ ) {
      for( neighb = 1; neighb <= order; neighb++ ) {
         snprintf( test, sizeof( test ), "weights, order %d, %d neighbours",
                   order, neighb );
         for( pass = 0; pass < 10; pass++ ) {
            for( p = 0; p < BLOCK; p++ ) {
               f[ p ] = ( pass == 0 && p < nspecial ) ? special[ p ] :
                                                        uniform();
            }
            Weights( order, neighb, BLOCK, f, w, VMATH_HAS_FMA );
            for( t = 0; t < 2*neighb; t++ ) for( p = 0; p < BLOCK; p++ ) {
               double want = kernel_value( order, t - neighb + 1, f[ p ] );

/* An error of a few units in the last place, relative to the weight. */
               if( !( fabs( w[ t ][ p ] - want ) <=
                      3.0E-15*fabs( want ) + 1.0E-300 ) ) {
                  fail( test, "weight", p, w[ t ][ p ], want );
               }

/* No other pixel is used at the centre of a pixel. */
               if( f[ p ] == 0.0 || f[ p ] == 1.0 ) {
                  want = ( t == neighb - 1 + ( f[ p ] == 1.0 ) );
                  if( w[ t ][ p ] != want ) {
                     fail( test, "weight at a pixel centre", p, w[ t ][ p ],
                           want );
                  }
               }
            }

/* The kernel is symmetric. */
            for( p = 0; p < BLOCK; p++ ) {
               f[ p ] = floor( 1024.0*f[ p ] )/1024.0 + 1.0/4096.0;
               g[ p ] = 1.0 - f[ p ];
            }
            Weights( order, neighb, BLOCK, f, w, VMATH_HAS_FMA );
            Weights( order, neighb, BLOCK, g, v, VMATH_HAS_FMA );
            for( t = 0; t < 2*neighb; t++ ) for( p = 0; p < BLOCK; p++ ) {
               if( !same( w[ t ][ p ], v[ 2*neighb - 1 - t ][ p ] ) ) {
                  fail( test, "symmetry", p, w[ t ][ p ],
                        v[ 2*neighb - 1 - t ][ p ] );
               }
            }
         }
      }
   }
}

/* Interpolation. */
/* -------------- */

/* The input, of both types. */
static double ind[ NX*NY ], vard[ NX*NY ];
static float inf[ NX*NY ], varf[ NX*NY ];

/* A product added to a sum, rounded once or twice. */
static double plain_ma( double a, double b, double c, int fused ) {
   volatile double product;
   if( fused ) return fma( a, b, c );
   product = a*b;
   return product + c;
}

/* Interpolate at one point, as the description of astVlanczosSample<X>
   says. */
static int plain( const AstVlanczos *info, int isfloat, double x, double y,
                  int usevar, int fused, double *val, double *var ) {
   static double wx[ MAXTAP ][ BLOCK ], wy[ MAXTAP ][ BLOCK ];
   const int two = ( info->ndim == 2 );
   int nb = info->neighb;
   int badvar = 0;
   int ix, iy;
   double sum = 0.0, wtsum = 0.0, varsum = 0.0, f;

   if( !( x >= info->lbnd[ 0 ] - 0.5 &&
          x < info->lbnd[ 0 ] + info->dim[ 0 ] - 0.5 ) ) return 1;
   if( two && !( y >= info->lbnd[ 1 ] - 0.5 &&
                 y < info->lbnd[ 1 ] + info->dim[ 1 ] - 0.5 ) ) return 1;

   if( info->usebad ) {
      int i = (int)( floor( x ) - info->lbnd[ 0 ] );
      if( x - floor( x ) >= 0.5 ) i++;
      if( two ) {
         i += NX*(int)( floor( y ) - info->lbnd[ 1 ] );
         if( y - floor( y ) >= 0.5 ) i += NX;
      }
      if( ind[ i ] == BADVAL ) return 1;
   }

   f = x - floor( x );
   Weights( info->order, nb, 1, &f, wx, fused );
   if( two ) {
      f = y - floor( y );
      Weights( info->order, nb, 1, &f, wy, fused );
   }
   for( ix = 0; ix < 2*nb; ix++ ) {
      int px = (int)( floor( x ) - info->lbnd[ 0 ] ) - nb + 1 + ix;
      double col = 0.0, wcol = 0.0, vcol = 0.0;
      if( px < 0 || px >= info->dim[ 0 ] ) continue;
      for( iy = 0; iy < ( two ? 2*nb : 1 ); iy++ ) {
         int py = two ? (int)( floor( y ) - info->lbnd[ 1 ] ) - nb + 1 + iy : 0;
         double wt = two ? wy[ iy ][ 0 ] : 1.0;
         double data, variance;
         if( two && ( py < 0 || py >= info->dim[ 1 ] ) ) continue;
         data = isfloat ? inf[ py*NX + px ] : ind[ py*NX + px ];
         variance = isfloat ? varf[ py*NX + px ] : vard[ py*NX + px ];
         if( info->usebad && data == BADVAL ) continue;
         col = plain_ma( wt, data, col, fused );
         wcol += wt;
         if( usevar ) {
            if( variance < 0.0 || ( info->usebad && variance == BADVAL ) ) {
               badvar = 1;
            }
            vcol = plain_ma( wt*wt, variance, vcol, fused );
         }
      }
      sum = plain_ma( wx[ ix ][ 0 ], col, sum, fused );
      wtsum = plain_ma( wx[ ix ][ 0 ], wcol, wtsum, fused );
      varsum = plain_ma( wx[ ix ][ 0 ]*wx[ ix ][ 0 ], vcol, varsum, fused );
   }
   if( wtsum == 0.0 ) return 1;
   *val = sum/wtsum;
   if( !usevar ) return 0;
   if( badvar || wtsum*wtsum == 0.0 ) return 2;
   *var = varsum/( wtsum*wtsum );
   return 0;
}

/* The builds of the library's own functions, and whether this processor can
   run them. */
typedef void SampleFunD( const AstVlanczos *, int, const double *, const double *,
                      const double *, const double *, double, double *,
                      double *, int * );
typedef void SampleFunF( const AstVlanczos *, int, const double *, const double *,
                      const float *, const float *, float, double *, double *,
                      int * );
typedef struct Build {
   const char *name;
   int (*have)( void );
   SampleFunD *sampled;
   SampleFunF *samplef;
   int fused;
} Build;

static int always( void ) { return 1; }

static const Build builds[] = {
   { "any processor", always, SampleBaseD, SampleBaseF, VMATH_HAS_FMA },
#if VMATH_USE_AVX2
   { "AVX2", HaveAvx2, SampleAvx2D, SampleAvx2F, 1 },
#endif
#if VMATH_USE_AVX512
   { "AVX-512", HaveAvx512, SampleAvx512D, SampleAvx512F, 1 },
#endif
};
#define NBUILD ( (int)( sizeof( builds )/sizeof( builds[ 0 ] ) ) )

/* The numbers of points in a block. */
static const int sizes[] = { 1, 7, 8, 33, BLOCK };
#define NSIZE ( (int)( sizeof( sizes )/sizeof( sizes[ 0 ] ) ) )

static void test_case( int order, int neighb, int ndim, int usebad,
                       int usevar, const double *x, const double *y ) {
   static double want_val[ 2 ][ NPOINT ], want_var[ 2 ][ NPOINT ];
   static int want_state[ 2 ][ NPOINT ];
   AstVlanczos info;
   char test[ 100 ];
   int ib, is, isfloat, fused, i, p;
   int npublic = 0;

   info.order = order;
   info.neighb = neighb;
   info.ndim = ndim;
   info.dim[ 0 ] = ( ndim == 1 ) ? NX*NY : NX;
   info.dim[ 1 ] = ( ndim == 1 ) ? 1 : NY;
   info.lbnd[ 0 ] = -5.0;
   info.lbnd[ 1 ] = 3.0;
   info.usebad = usebad;

   for( isfloat = 0; isfloat < 2; isfloat++ ) {
      for( fused = 0; fused < 2; fused++ ) {
         for( p = 0; p < NPOINT; p++ ) {
            want_val[ fused ][ p ] = 0.0;
            want_var[ fused ][ p ] = 0.0;
            want_state[ fused ][ p ] = plain( &info, isfloat, x[ p ],
                                              y[ p ], usevar, fused,
                                              want_val[ fused ] + p,
                                              want_var[ fused ] + p );
         }
      }

/* The last pass uses the function that chooses a build. */
      for( ib = 0; ib <= NBUILD; ib++ ) {
         const Build *b = builds + ib;
         if( ib == NBUILD ) {
            for( i = 0; i < NBUILD; i++ ) if( builds[ i ].have() ) npublic = i;
            b = builds + npublic;
         } else if( !b->have() ) {
            continue;
         }
         fused = b->fused;
         snprintf( test, sizeof( test ), "%s%s, %s, order %d, %d neighbours, "
                   "%d-d%s%s", ib == NBUILD ? "library, " : "", b->name,
                   isfloat ? "float" : "double", order, neighb, ndim,
                   usebad ? ", bad values" : "", usevar ? ", variances" : "" );
         for( is = 0; is < NSIZE; is++ ) {
            for( p = 0; p < NPOINT; p += sizes[ is ] ) {
               double val[ BLOCK + 1 ], var[ BLOCK + 1 ];
               int state[ BLOCK + 1 ];
               int n = ( NPOINT - p < sizes[ is ] ) ? NPOINT - p :
                                                      sizes[ is ];
               for( i = 0; i <= BLOCK; i++ ) val[ i ] = var[ i ] = MARK;
               state[ n ] = -99;
               if( isfloat ) {
                  ( ib == NBUILD ? astVlanczosSampleF : b->samplef )( &info,
                     n, x + p, ndim == 2 ? y + p : NULL, inf,
                     usevar ? varf : NULL, (float) BADVAL, val,
                     usevar ? var : NULL, state );
               } else {
                  ( ib == NBUILD ? astVlanczosSampleD : b->sampled )( &info,
                     n, x + p, ndim == 2 ? y + p : NULL, ind,
                     usevar ? vard : NULL, BADVAL, val, usevar ? var : NULL,
                     state );
               }
               for( i = 0; i < n; i++ ) {
                  int st = want_state[ fused ][ p + i ];
                  if( state[ i ] != st ) {
                     fail( test, "state", p + i, state[ i ], st );
                  } else if( st != 1 && !same( val[ i ],
                                         want_val[ fused ][ p + i ] ) ) {
                     fail( test, "value", p + i, val[ i ],
                           want_val[ fused ][ p + i ] );
                  } else if( usevar && st == 0 &&
                             !same( var[ i ], want_var[ fused ][ p + i ] ) ) {
                     fail( test, "variance", p + i, var[ i ],
                           want_var[ fused ][ p + i ] );
                  }
               }
               if( val[ n ] != MARK || var[ n ] != MARK ||
                   state[ n ] != -99 ) {
                  fail( test, "element after the last", n, val[ n ], MARK );
               }
            }
         }
      }
   }
}

static void test_sample( void ) {
   static double x[ 2 ][ NPOINT ], y[ NPOINT ];
   const double edge[] = { -0.5, -0.49999, -0.1, 0.0, 0.5, 1.0, -0.50001,
                           -3.0 };
   const int nedge = (int)( sizeof( edge )/sizeof( *edge ) );
   int order, neighb, ndim, usebad, usevar, i;

/* Some data values and variances are bad, and some variances are
   negative. */
   for( i = 0; i < NX*NY; i++ ) {
      ind[ i ] = floor( 65536.0*uniform() )/64.0;
      vard[ i ] = floor( 4096.0*uniform() )/64.0;
      if( uniform() < 0.03 ) ind[ i ] = BADVAL;
      if( uniform() < 0.01 ) vard[ i ] = BADVAL;
      if( uniform() < 0.01 ) vard[ i ] = -1.0;
      inf[ i ] = (float) ind[ i ];
      varf[ i ] = (float) vard[ i ];
   }

/* Positions near each edge of the input, and then random ones, some of which
   are outside it. A few are undefined. */
   for( i = 0; i < NPOINT; i++ ) {
      double *px[ 2 ];
      int axis;
      px[ 0 ] = x[ 1 ] + i;
      px[ 1 ] = y + i;
      for( axis = 0; axis < 2; axis++ ) {
         double lbnd = axis ? 3.0 : -5.0;
         int dim = axis ? NY : NX;
         int k = ( axis ? i/( 2*nedge ) : i ) % ( 2*nedge );
         if( i < 4*nedge*nedge ) {
            *px[ axis ] = ( k < nedge ) ? lbnd + edge[ k ] :
                                    lbnd + dim - 1 - edge[ k - nedge ];
         } else {
            *px[ axis ] = lbnd - 1.0 + ( dim + 1.0 )*uniform();
            if( i % 97 == 0 ) *px[ axis ] = -DBL_MAX;
            if( i % 101 == 0 ) *px[ axis ] = floor( *px[ axis ] );
            if( i % 3 == axis ) *px[ axis ] = floor( *px[ axis ] ) + 0.5;
         }
      }
      x[ 0 ][ i ] = ( i < 4*nedge ) ? ( ( i < 2*nedge ) ?
                     x[ 1 ][ i ] : -5.0 + NX*NY - 1 - edge[ i % nedge ] ) :
                     -6.0 + ( NX*NY + 1 )*uniform();
   }

/* A position whose distance above the pixel below it rounds to one, and one
   that is not a number. */
   x[ 0 ][ NPOINT - 2 ] = x[ 1 ][ NPOINT - 2 ] = -1.0E-20;
#if !VMATH_LIBM_ONLY
   x[ 0 ][ NPOINT - 1 ] = x[ 1 ][ NPOINT - 1 ] = sqrt( -1.0 );
#endif

   for( order = AST__VLANCZOS_MINORDER; order <= AST__VLANCZOS_MAXORDER;
        order++ ) {
      for( neighb = 1; neighb <= order; neighb++ ) {
         if( order > 5 && neighb < order - 1 ) continue;
         for( ndim = 1; ndim <= 2; ndim++ ) {
            for( usebad = 0; usebad < 2; usebad++ ) {
               for( usevar = 0; usevar < 2; usevar++ ) {
                  test_case( order, neighb, ndim, usebad, usevar,
                             x[ ndim - 1 ], y );
               }
            }
         }
      }
   }
}

int main( void ) {
   int i;
   test_weights();
   test_sample();
   for( i = 0; i < NBUILD; i++ ) {
      printf( " testvlanczos: %s%s\n", builds[ i ].name,
              !builds[ i ].have() ? ": not on this processor" : "" );
   }
   if( nfail ) {
      printf( " testvlanczos: %d failures\n", nfail );
      return 1;
   }
   printf( " All testvlanczos tests passed\n" );
   return 0;
}
