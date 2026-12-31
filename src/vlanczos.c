/*
*+
*  Name:
*     vlanczos.c

*  Purpose:
*     The arithmetic of Lanczos interpolation for blocks of points.

*  Description:
*     astResample<X> uses these functions to interpolate in a grid of one or
*     two dimensions with the kernel sinc(pi*x)*sinc(pi*x/a), where "a" is
*     the order.
*
*     Most of the time would go into the sines if each weight were found
*     separately. Here all of the weights of a point on one axis come from the
*     sine and cosine of two angles, which depend only on the distance to
*     the nearest pixel, so each stage of the calculation is a loop over the
*     points of the block.
*
*     The input values are then added up along the second axis, for each
*     pixel on the first, and the results are added up along the first. The
*     innermost loop is over adjacent input pixels. The sums are done in
*     double precision for both types of input. The pixels that contribute to
*     a point are searched for bad values before they are used, so that only
*     points that have some near them need the slower sums that leave them
*     out.
*
*     The order of the operations is fixed, so that a point has the same
*     result wherever it is in a block, whether or not there may be bad
*     values, and whether or not it is near an edge. Where the MA macro is
*     used, the product and the sum are rounded once, by a fused
*     multiply-add, on all processors that have one, and these give the same
*     results. On others each is rounded, and results may differ in the last
*     digits. The argument "use_fma" of the functions below says which to do,
*     and should be a constant.

*  Notes:
*     - This file must be compiled with the options in AST_VMATH_FLAGS (see
*     CMakeLists.txt) or VMATH_CFLAGS (see configure.ac).
*     - It uses no other part of AST, so that a test program can include it.

*  Copyright:
*     Copyright (C) 2026 Association of Universities for Research in
*     Astronomy (AURA)

*  Licence:
*     This program is free software: you can redistribute it and/or
*     modify it under the terms of the GNU Lesser General Public
*     License as published by the Free Software Foundation, either
*     version 3 of the License, or (at your option) any later
*     version.
*
*     This program is distributed in the hope that it will be useful,
*     but WITHOUT ANY WARRANTY; without even the implied warranty of
*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*     GNU Lesser General Public License for more details.
*
*     You should have received a copy of the GNU Lesser General
*     License along with this program.  If not, see
*     <http://www.gnu.org/licenses/>.

*  Authors:
*     TIMJ: Tim Jenness (NOIRLab)

*  History:
*     29-DEC-2026 (TIMJ):
*        Original version.
*-
*/

#if HAVE_CONFIG_H
#include <config.h>
#endif

#include "vlanczos.h"
#include "vmath_build.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>

/* Macros. */
/* ======= */

/* A short name. */
#define BLOCK AST__VLANCZOS_BLOCK

/* The largest number of pixels that contribute to a point on one axis. */
#define MAXTAP ( 2*AST__VLANCZOS_MAXORDER )

/* The states of a point. */
#define GOOD 0                    /* It has a value, and a variance if wanted */
#define NOVALUE 1                 /* It has neither */
#define NOVARIANCE 2              /* It has only a value */
#define EDGE 3                    /* Not yet known: it is near an edge */

/* Type definitions. */
/* ================= */

/* What is known about each point of a block before the input values are used.
   For each axis, the position is "frac" above the centre of the pixel with
   zero-based index "below", and "w" has the weights of the 2*neighb pixels
   that follow "below - neighb". "wtsum" is the sum of the products of the
   weights on the two axes. "inside" is zero for points outside the input. */
typedef struct Points {
   double w[ 2 ][ MAXTAP ][ BLOCK ];
   double frac[ 2 ][ BLOCK ];
   double below[ 2 ][ BLOCK ];
   double wtsum[ BLOCK ];
   double inside[ BLOCK ];
} Points;

/* Functions. */
/* ========== */

static double SinPiRatio( int num, int den ) {
/*
*  Name:
*     SinPiRatio

*  Purpose:
*     Return sin( pi*num/den ) for -den <= num <= den.

*  Description:
*     This does not use the platform's libm, whose results may differ from
*     those of another. It is exact for zero and for multiples of pi/2.
*/
   const double pi = 3.14159265358979311600e+00;
   const int n = ( num < 0 ) ? -num : num;
   const int m = ( 2*n > den ) ? den - n : n;
   double result;
   if( 4*m <= den ) {
      result = KernelSin( pi*m/den, 0.0, 0 );
   } else {
      result = KernelCos( pi*( den - 2*m )/( 2*den ), 0.0, 0 );
   }
   return ( num < 0 ) ? -result : result;
}

static VMATH_INLINE void Weights( int order, int neighb, int n,
                                  const double *restrict frac,
                                  double (*restrict w)[ BLOCK ],
                                  int use_fma ) {
/*
*  Name:
*     Weights

*  Purpose:
*     Find the weights of the pixels near each point, on one axis.

*  Description:
*     A pixel at an offset of k pixels from the one below the point is at
*     x = k - frac. Let h be the distance of the point above the nearest pixel,
*     which is zero or one pixels above the one below it, and j the offset of
*     the other pixel from that. Then x = j - h, and with S = sin(pi*h),
*
*        sin(pi*x) = -(-1)^j*S
*        sin(pi*x/a) = sin(pi*j/a)*cos(pi*h/a) - cos(pi*j/a)*sin(pi*h/a)
*
*     The magnitude of h is no more than a half, so its sines and cosines
*     need no reduction of their arguments. The first sine is found from half
*     the angle to keep that within pi/4. There is no cancellation near the
*     zeros of either sine, so the relative error of a weight is small
*     however small it is.

*  Parameters:
*     order
*        The order of the kernel.
*     neighb
*        The number of pixels on each side of a point.
*     n
*        The number of points.
*     frac
*        The distance of each point above the pixel below it, from zero to
*        one.
*     w
*        Returned with element [t][p] holding the weight at point "p" of the
*        pixel with k = t - neighb + 1.
*     use_fma
*        Use fused multiply-adds?
*/
   const double pi = 3.14159265358979311600e+00;

/* Offsets below which the kernel is one, to the precision of a double. */
   const double tiny = 1.0e-9;

   double up[ BLOCK ];
   double h[ BLOCK ];
   double s1[ BLOCK ];
   double sa[ BLOCK ];
   double ca[ BLOCK ];
   int p;
   int t;

   for( p = 0; p < n; p++ ) {
      const double u = frac[ p ] > 0.5 ? 1.0 : 0.0;
      const double d = frac[ p ] - u;
      const double z = 0.5*pi*d;
      up[ p ] = u;
      h[ p ] = d;
      s1[ p ] = 2.0*KernelSin( z, 0.0, use_fma )*KernelCos( z, 0.0, use_fma );
   }
   for( p = 0; p < n; p++ ) {
      const double z = ( pi/order )*h[ p ];
      sa[ p ] = KernelSin( z, 0.0, use_fma );
      ca[ p ] = KernelCos( z, 0.0, use_fma );
   }

   for( t = 0; t < 2*neighb; t++ ) {
      const int k = t - neighb + 1;

/* The constants for a point whose nearest pixel is the one below it (0), and
   for one whose nearest pixel is the one above it (1). */
      const double sj0 = SinPiRatio( k, order );
      const double sj1 = SinPiRatio( k - 1, order );
      const double cj0 = SinPiRatio( order - 2*( k < 0 ? -k : k ), 2*order );
      const double cj1 = SinPiRatio( order - 2*( k < 1 ? 1 - k : k - 1 ),
                                     2*order );
      const double f = ( ( k % 2 ) ? 1.0 : -1.0 )*order/( pi*pi );
      double *restrict wt = w[ t ];
      for( p = 0; p < n; p++ ) {
         const int above = up[ p ] != 0.0;
         const double x = ( k - up[ p ] ) - h[ p ];
         const double sj = above ? sj1 : sj0;
         const double cj = above ? cj1 : cj0;
         const double fj = above ? -f : f;
         const double num = ( fj*s1[ p ] )*MA( sj, ca[ p ], -( cj*sa[ p ] ) );
         const int one = fabs( x ) < tiny;
         const double den = one ? 1.0 : x*x;
         const double q = num/den;
         wt[ p ] = one ? 1.0 : q;
      }
   }
}

static VMATH_INLINE void Locate( const AstVlanczos *info, int axis, int n,
                                 const double *restrict x,
                                 Points *restrict pts ) {
/*
*  Name:
*     Locate

*  Purpose:
*     Find the pixel below each point on one axis, and the distance to it.

*  Description:
*     "pts->inside" is set to zero for points that are outside the input on
*     this axis, or whose position is AST__BAD or not a number. They are
*     given a position inside it so that later stages need no special
*     treatment of them.
*/
   const double first = info->lbnd[ axis ];
   const double lo = first - 0.5;
   const double hi = ( first + (double) ( info->dim[ axis ] - 1 ) ) + 0.5;
   double *restrict frac = pts->frac[ axis ];
   double *restrict below = pts->below[ axis ];
   int p;
   for( p = 0; p < n; p++ ) {
      const int in = ( x[ p ] >= lo ) & ( x[ p ] < hi );
      const double v = in ? x[ p ] : first;
      const double fl = floor( v );
      frac[ p ] = v - fl;
      below[ p ] = fl - first;
      pts->inside[ p ] = in ? pts->inside[ p ] : 0.0;
   }
}

static VMATH_INLINE void Prepare( const AstVlanczos *info, int n,
                                  const double *x, const double *y,
                                  Points *restrict pts, int use_fma ) {
/*
*  Name:
*     Prepare

*  Purpose:
*     Find everything about each point that does not depend on the input
*     values.
*/
   const int ntap = 2*info->neighb;
   double wy[ BLOCK ];
   int p;
   int t;

   for( p = 0; p < n; p++ ) pts->inside[ p ] = 1.0;
   Locate( info, 0, n, x, pts );
   Weights( info->order, info->neighb, n, pts->frac[ 0 ], pts->w[ 0 ],
            use_fma );

   if( info->ndim == 2 ) {
      Locate( info, 1, n, y, pts );
      Weights( info->order, info->neighb, n, pts->frac[ 1 ], pts->w[ 1 ],
               use_fma );
      for( p = 0; p < n; p++ ) wy[ p ] = 0.0;
      for( t = 0; t < ntap; t++ ) {
         for( p = 0; p < n; p++ ) wy[ p ] += pts->w[ 1 ][ t ][ p ];
      }
   } else {
      for( p = 0; p < n; p++ ) wy[ p ] = 1.0;
   }

   for( p = 0; p < n; p++ ) pts->wtsum[ p ] = 0.0;
   for( t = 0; t < ntap; t++ ) {
      for( p = 0; p < n; p++ ) {
         pts->wtsum[ p ] = MA( pts->w[ 0 ][ t ][ p ], wy[ p ],
                               pts->wtsum[ p ] );
      }
   }
}

/* Define a macro that makes the functions for one type of input. "Itype" is
   an integer type of the same size, so that a loop that counts input values is
   vectorised without a change of size. */
#define MAKE_FUNCTIONS(X,Xtype,Itype) \
static VMATH_INLINE int AnyBad##X( const Xtype *restrict in, int64_t stride, \
                                   int nx, int ny, int usebad, Xtype badval, \
                                   int negative ) { \
/* \
*  Name: \
*     AnyBad<X> \
\
*  Purpose: \
*     Are any of the pixels that contribute to a point bad? \
\
*  Description: \
*     A pixel is bad if "usebad" is non-zero and it has the value "badval", \
*     or if "negative" is non-zero and it is negative. \
*/ \
   Itype nbad = 0; \
   int ix; \
   int iy; \
   for( iy = 0; iy < ny; iy++ ) { \
      const Xtype *restrict row = in + iy*stride; \
      for( ix = 0; ix < nx; ix++ ) { \
         nbad += ( usebad & ( row[ ix ] == badval ) ) | \
                 ( negative & ( row[ ix ] < 0 ) ); \
      } \
   } \
   return nbad != 0; \
} \
\
static VMATH_INLINE void Sums##X( const Xtype *restrict in, \
                                  const Xtype *restrict in_var, \
                                  int64_t stride, int nx, int ny, \
                                  const double *restrict wx, \
                                  const double *restrict wy, int anybad, \
                                  int usevar, Xtype badval, int known, \
                                  double wtsum, double *val, double *var, \
                                  int *state, int use_fma ) { \
/* \
*  Name: \
*     Sums<X> \
\
*  Purpose: \
*     Interpolate at one point. \
\
*  Parameters: \
*     in \
*        The first input pixel that contributes. \
*     in_var \
*        Its variance. Only used if "usevar" is non-zero. \
*     stride \
*        The distance between pixels that are adjacent on the second axis. \
*     nx, ny \
*        The numbers of pixels that contribute on each axis. \
*     wx, wy \
*        The weight of the first pixel on each axis. The others follow at \
*        intervals of BLOCK. \
*     anybad \
*        May any of these pixels, or their variances, be bad? If not, they are \
*        not tested. \
*     usevar \
*        Is a variance wanted? \
*     badval \
*        The bad value. \
*     known \
*        Is the sum of the weights known? This can only be so if "anybad" is \
*        zero. \
*     wtsum \
*        The sum of the weights, if it is known. \
*     val, var, state \
*        Returned holding the results. See astVlanczosSample<X>. \
*     use_fma \
*        Use fused multiply-adds? \
*/ \
   double col[ MAXTAP ]; \
   double wcol[ MAXTAP ]; \
   double vcol[ MAXTAP ]; \
   double nbad[ MAXTAP ]; \
   double sum = 0.0; \
   double varsum = 0.0; \
   double nbadvar = 0.0; \
   int ix; \
   int iy; \
\
/* Add up along the second axis for each pixel on the first. */ \
   for( ix = 0; ix < nx; ix++ ) col[ ix ] = 0.0; \
   if( !known ) for( ix = 0; ix < nx; ix++ ) wcol[ ix ] = 0.0; \
\
/* These are only used with variances, but compilers do not always see that. */ \
   for( ix = 0; ix < nx; ix++ ) vcol[ ix ] = 0.0; \
   if( anybad ) for( ix = 0; ix < nx; ix++ ) nbad[ ix ] = 0.0; \
   for( iy = 0; iy < ny; iy++ ) { \
      const Xtype *restrict row = in + iy*stride; \
      const double wt = wy[ iy*BLOCK ]; \
      const double wtsq = wt*wt; \
      if( !anybad ) { \
         for( ix = 0; ix < nx; ix++ ) { \
            col[ ix ] = MA( wt, (double) row[ ix ], col[ ix ] ); \
         } \
         if( !known ) for( ix = 0; ix < nx; ix++ ) wcol[ ix ] += wt; \
         if( usevar ) { \
            const Xtype *restrict vrow = in_var + iy*stride; \
            for( ix = 0; ix < nx; ix++ ) { \
               vcol[ ix ] = MA( wtsq, (double) vrow[ ix ], vcol[ ix ] ); \
            } \
         } \
      } else { \
         for( ix = 0; ix < nx; ix++ ) { \
            const double v = row[ ix ]; \
            const double s = MA( wt, v, col[ ix ] ); \
            const double w = wcol[ ix ] + wt; \
            col[ ix ] = v != (double) badval ? s : col[ ix ]; \
            wcol[ ix ] = v != (double) badval ? w : wcol[ ix ]; \
         } \
\
/* The variance of a bad value is not used, even to see if it is bad. */ \
         if( usevar ) { \
            const Xtype *restrict vrow = in_var + iy*stride; \
            for( ix = 0; ix < nx; ix++ ) { \
               const double v = vrow[ ix ]; \
               const double s = MA( wtsq, v, vcol[ ix ] ); \
               const int good = (double) row[ ix ] != (double) badval; \
               const int bad = ( v < 0.0 ) | ( v == (double) badval ); \
               vcol[ ix ] = good ? s : vcol[ ix ]; \
               nbad[ ix ] += ( good & bad ) ? 1.0 : 0.0; \
            } \
         } \
      } \
   } \
\
/* Add up the results along the first axis. */ \
   for( ix = 0; ix < nx; ix++ ) sum = MA( wx[ ix*BLOCK ], col[ ix ], sum ); \
   if( !known ) { \
      wtsum = 0.0; \
      for( ix = 0; ix < nx; ix++ ) { \
         wtsum = MA( wx[ ix*BLOCK ], wcol[ ix ], wtsum ); \
      } \
   } \
   if( usevar ) { \
      for( ix = 0; ix < nx; ix++ ) { \
         const double wt = wx[ ix*BLOCK ]; \
         varsum = MA( wt*wt, vcol[ ix ], varsum ); \
      } \
   } \
   if( anybad ) for( ix = 0; ix < nx; ix++ ) nbadvar += nbad[ ix ]; \
\
/* Find the value and the variance. */ \
   if( wtsum == 0.0 ) { \
      *state = NOVALUE; \
   } else { \
      const double wtsum_sq = wtsum*wtsum; \
      *val = sum/wtsum; \
      if( !usevar ) { \
         *state = GOOD; \
      } else if( nbadvar != 0.0 || wtsum_sq == 0.0 ) { \
         *state = NOVARIANCE; \
      } else { \
         *var = varsum/wtsum_sq; \
         *state = GOOD; \
      } \
   } \
} \
\
static VMATH_INLINE void Point##X( const Xtype *in, const Xtype *in_var, \
                                   int64_t stride, int nx, int ny, \
                                   const double *wx, const double *wy, \
                                   int usebad, Xtype badval, int known, \
                                   double wtsum, double *val, double *var, \
                                   int *state, int use_fma ) { \
/* \
*  Name: \
*     Point<X> \
\
*  Purpose: \
*     Interpolate at one point, choosing the sums to use. \
\
*  Description: \
*     The arguments are those of Sums<X>, but "in_var" is NULL if a variance \
*     is not wanted, "usebad" says whether there may be bad values anywhere in \
*     the input, and "known" whether the sum of the weights is known if there \
*     are none. \
* \
*     Most points have no bad value near them, even if there are some in the \
*     input. It takes less time to test for that first than to test each \
*     pixel in the sums. The results are the same. \
*/ \
   const int anybad = usebad && \
                      AnyBad##X( in, stride, nx, ny, 1, badval, 0 ); \
\
/* If all of the values are good then all of the variances are needed, so \
   there is no result for the variance if any of them is bad. */ \
   const int novar = in_var && !anybad && \
                     AnyBad##X( in_var, stride, nx, ny, usebad, badval, 1 ); \
\
/* Compile each kind of sum by itself. */ \
   if( anybad ) { \
      Sums##X( in, in_var, stride, nx, ny, wx, wy, 1, in_var != NULL, badval, \
               0, 0.0, val, var, state, use_fma ); \
   } else if( !in_var || novar ) { \
      Sums##X( in, NULL, stride, nx, ny, wx, wy, 0, 0, badval, known, wtsum, \
               val, var, state, use_fma ); \
   } else { \
      Sums##X( in, in_var, stride, nx, ny, wx, wy, 0, 1, badval, known, wtsum, \
               val, var, state, use_fma ); \
   } \
   if( novar && *state == GOOD ) *state = NOVARIANCE; \
} \
\
static VMATH_INLINE void Inner##X( const AstVlanczos *info, int neighb, \
                                   int ndim, int n, \
                                   const Points *restrict pts, \
                                   const Xtype *in, const Xtype *in_var, \
                                   Xtype badval, double *val, double *var, \
                                   int *state, int use_fma ) { \
/* \
*  Name: \
*     Inner<X> \
\
*  Purpose: \
*     Interpolate at the points of a block that use only pixels inside the \
*     input. \
\
*  Description: \
*     The state of each other point is set to NOVALUE if there is none, or to \
*     EDGE if it is to be found by Edge<X>. \
* \
*     "neighb" and "ndim" are given as arguments, so that a call with \
*     constants is compiled for those values alone. \
*/ \
   static const double one = 1.0; \
   const int ntap = 2*neighb; \
   const int64_t nx = info->dim[ 0 ]; \
   const int64_t ny = info->dim[ 1 ]; \
   int p; \
   for( p = 0; p < n; p++ ) { \
      const int64_t ix = (int64_t) pts->below[ 0 ][ p ]; \
      const int64_t iy = ( ndim == 2 ) ? (int64_t) pts->below[ 1 ][ p ] : 0; \
      const int64_t x0 = ix - neighb + 1; \
      const int64_t y0 = ( ndim == 2 ) ? iy - neighb + 1 : 0; \
      const int64_t off = x0 + nx*y0; \
\
      state[ p ] = NOVALUE; \
      if( pts->inside[ p ] == 0.0 ) continue; \
\
/* There is no value if the nearest pixel is bad. */ \
      if( info->usebad ) { \
         const int64_t jx = ix + ( pts->frac[ 0 ][ p ] >= 0.5 ); \
         const int64_t jy = ( ndim == 2 ) ? \
                            iy + ( pts->frac[ 1 ][ p ] >= 0.5 ) : 0; \
         if( in[ jx + nx*jy ] == badval ) continue; \
      } \
\
      state[ p ] = EDGE; \
      if( x0 < 0 || x0 + ntap > nx ) continue; \
      if( ndim == 2 && ( y0 < 0 || y0 + ntap > ny ) ) continue; \
      Point##X( in + off, in_var ? in_var + off : NULL, nx, ntap, \
                ndim == 2 ? ntap : 1, pts->w[ 0 ][ 0 ] + p, \
                ndim == 2 ? pts->w[ 1 ][ 0 ] + p : &one, info->usebad, \
                badval, 1, pts->wtsum[ p ], val + p, var ? var + p : NULL, \
                state + p, use_fma ); \
   } \
} \
\
static VMATH_INLINE void Edge##X( const AstVlanczos *info, int n, \
                                  const Points *restrict pts, \
                                  const Xtype *in, const Xtype *in_var, \
                                  Xtype badval, double *val, double *var, \
                                  int *state, int use_fma ) { \
/* \
*  Name: \
*     Edge<X> \
\
*  Purpose: \
*     Interpolate at the points of a block whose state is EDGE, leaving out \
*     the pixels that are beyond an edge of the input. \
*/ \
   static const double one = 1.0; \
   const int two = ( info->ndim == 2 ); \
   const int ntap = 2*info->neighb; \
   const int64_t nx = info->dim[ 0 ]; \
   const int64_t ny = info->dim[ 1 ]; \
   int p; \
   for( p = 0; p < n; p++ ) { \
      if( state[ p ] == EDGE ) { \
         const int64_t x0 = (int64_t) pts->below[ 0 ][ p ] - ntap/2 + 1; \
         const int64_t y0 = two ? (int64_t) pts->below[ 1 ][ p ] - ntap/2 + 1 : \
                                  0; \
         const int tx0 = ( x0 < 0 ) ? (int) -x0 : 0; \
         const int tx1 = ( x0 + ntap > nx ) ? (int) ( nx - x0 ) : ntap; \
         const int ty0 = ( y0 < 0 ) ? (int) -y0 : 0; \
         const int ty1 = !two ? 1 : \
                         ( y0 + ntap > ny ) ? (int) ( ny - y0 ) : ntap; \
         const int64_t off = x0 + tx0 + nx*( y0 + ty0 ); \
         Point##X( in + off, in_var ? in_var + off : NULL, nx, tx1 - tx0, \
                   ty1 - ty0, pts->w[ 0 ][ tx0 ] + p, \
                   two ? pts->w[ 1 ][ ty0 ] + p : &one, info->usebad, badval, \
                   0, 0.0, val + p, var ? var + p : NULL, state + p, use_fma ); \
      } \
   } \
} \
static VMATH_INLINE void Sample##X( const AstVlanczos *info, int n, \
                                    const double *x, const double *y, \
                                    const Xtype *in, const Xtype *in_var, \
                                    Xtype badval, double *val, double *var, \
                                    int *state, int use_fma ) { \
/* \
*  Name: \
*     Sample<X> \
 \
*  Purpose: \
*     Do as astVlanczosSample<X> does. \
*/ \
   const int nb = ( info->ndim == 2 ) ? info->neighb : 0; \
   Points pts; \
   int nedge = 0; \
   int p; \
\
   Prepare( info, n, x, y, &pts, use_fma ); \
\
/* Compile the usual numbers of neighbours by themselves, so that the length of \
   the innermost loop is known. */ \
   if( nb == 2 ) { \
      Inner##X( info, 2, 2, n, &pts, in, in_var, badval, val, var, state, \
                use_fma ); \
   } else if( nb == 3 ) { \
      Inner##X( info, 3, 2, n, &pts, in, in_var, badval, val, var, state, \
                use_fma ); \
   } else if( nb == 4 ) { \
      Inner##X( info, 4, 2, n, &pts, in, in_var, badval, val, var, state, \
                use_fma ); \
   } else if( nb == 5 ) { \
      Inner##X( info, 5, 2, n, &pts, in, in_var, badval, val, var, state, \
                use_fma ); \
   } else { \
      Inner##X( info, info->neighb, info->ndim, n, &pts, in, in_var, badval, \
                val, var, state, use_fma ); \
   } \
\
   for( p = 0; p < n; p++ ) nedge += ( state[ p ] == EDGE ); \
   if( nedge ) { \
      Edge##X( info, n, &pts, in, in_var, badval, val, var, state, use_fma ); \
   } \
}

MAKE_FUNCTIONS(D,double,int64_t)
MAKE_FUNCTIONS(F,float,int32_t)

/* Define a macro that makes the build for any processor, the builds for
   particular x86-64 processors, and the function that chooses between them. */
#define ARGUMENTS(Xtype) \
   const AstVlanczos *info, int n, const double *x, const double *y, \
   const Xtype *in, const Xtype *in_var, Xtype badval, double *val, \
   double *var, int *state

#if VMATH_USE_AVX2
#define AVX2_BUILD(X,Xtype) \
static VMATH_AVX2 void SampleAvx2##X( ARGUMENTS(Xtype) ) { \
   Sample##X( info, n, x, y, in, in_var, badval, val, var, state, 1 ); \
}
#define TRY_AVX2(X) \
   if( HaveAvx2() ) { \
      SampleAvx2##X( info, n, x, y, in, in_var, badval, val, var, state ); \
      return; \
   }
#else
#define AVX2_BUILD(X,Xtype)
#define TRY_AVX2(X)
#endif

#if VMATH_USE_AVX512
#define AVX512_BUILD(X,Xtype) \
static VMATH_AVX512 void SampleAvx512##X( ARGUMENTS(Xtype) ) { \
   Sample##X( info, n, x, y, in, in_var, badval, val, var, state, 1 ); \
}
#define TRY_AVX512(X) \
   if( HaveAvx512() ) { \
      SampleAvx512##X( info, n, x, y, in, in_var, badval, val, var, state ); \
      return; \
   }
#else
#define AVX512_BUILD(X,Xtype)
#define TRY_AVX512(X)
#endif

#define MAKE_SAMPLE(X,Xtype) \
static void SampleBase##X( ARGUMENTS(Xtype) ) { \
   Sample##X( info, n, x, y, in, in_var, badval, val, var, state, \
              VMATH_HAS_FMA ); \
} \
AVX2_BUILD(X,Xtype) \
AVX512_BUILD(X,Xtype) \
void astVlanczosSample##X( ARGUMENTS(Xtype) ) { \
   TRY_AVX512(X) \
   TRY_AVX2(X) \
   SampleBase##X( info, n, x, y, in, in_var, badval, val, var, state ); \
}

/*
*  Name:
*     astVlanczosSample<X>

*  Purpose:
*     Interpolate in a grid at each point of a block.

*  Description:
*     There is a function for each type of input: <X> is D for double and F
*     for float.
*
*     The value at a point is the weighted mean of the input pixels that are
*     within "neighb" pixels of it on each axis. If the input may have bad
*     values, these are left out, and there is no value if the nearest pixel
*     is bad. The variance is the sum of the products of the input variances
*     and the squares of their weights, divided by the square of the sum of the
*     weights. There is none if a pixel that contributes has a negative or bad
*     variance.

*  Parameters:
*     info
*        The kernel and the shape of the input.
*     n
*        The number of points, from one to AST__VLANCZOS_BLOCK.
*     x
*        The position of each point on the first axis.
*     y
*        The position of each point on the second axis. Not used if the input
*        has one.
*     in
*        The input values, with the first axis varying fastest.
*     in_var
*        The input variances, or NULL if variances are not wanted.
*     badval
*        The bad value. Only used if "info->usebad" is non-zero.
*     val
*        Returned holding the value at each point. It is not changed if
*        there is none.
*     var
*        Returned holding the variance. It is not changed if there is none.
*        Not used if "in_var" is NULL.
*     state
*        Returned holding zero for a point with everything that was asked for,
*        one for a point with no value, because it is outside the input, for
*        instance, and two for a point with a value but no variance.
*/
MAKE_SAMPLE(D,double)
MAKE_SAMPLE(F,float)
