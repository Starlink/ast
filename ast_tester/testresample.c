/*
 *  Test the astResample functions and astQuadApprox.
 *
 *  These functions had zero test coverage. The tests exercise
 *  astResampleD, astResampleF, astResampleI across multiple
 *  interpolation schemes (NEAREST, LINEAR, SINC, SINCSINC, SINCCOS,
 *  SINCGAUSS, GAUSS, SOMB, SOMBCOS, BLOCKAVE, LANCZOS), plus bad-pixel
 *  handling, variance propagation, the AST__NOBAD flag, and
 *  astQuadApprox.
 *
 *  Validation strategy:
 *  - Identity mapping (UnitMap): output == input for all schemes.
 *  - Integer shift + NEAREST: exact shifted copy.
 *  - Half-pixel shift + LINEAR on linear data: exact (bilinear interp
 *    reproduces linear functions exactly).
 *  - Constant input + any kernel: weighted average of constant == constant.
 *  - Single non-zero pixel + LANCZOS: the definition of the kernel.
 *  - QuadApprox: recover known polynomial coefficients.
 *
 *  Inspired by testhuge.c (which tests astResample8F on huge arrays);
 *  this uses the same ShiftMap / linear-gradient approach at small scale.
 */
#include "ast.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int nfail = 0;

static void fail( const char *msg ) {
   nfail++;
   printf( "FAIL: %s\n", msg );
}

static const char *interp_name( int interp ) {
   switch( interp ) {
      case AST__NEAREST:  return "NEAREST";
      case AST__LINEAR:   return "LINEAR";
      case AST__SINC:     return "SINC";
      case AST__SINCSINC: return "SINCSINC";
      case AST__SINCCOS:  return "SINCCOS";
      case AST__SINCGAUSS:return "SINCGAUSS";
      case AST__GAUSS:    return "GAUSS";
      case AST__SOMB:     return "SOMB";
      case AST__SOMBCOS:  return "SOMBCOS";
      case AST__LANCZOS:  return "LANCZOS";
      case AST__BLOCKAVE: return "BLOCKAVE";
      default:            return "UNKNOWN";
   }
}

/* ------------------------------------------------------------------ */
/* Test 1: UnitMap identity, interpolation schemes, double            */
/*         Only interpolatory kernels give exact results for          */
/*         non-constant data; GAUSS/SOMB/BLOCKAVE smooth.             */
/* ------------------------------------------------------------------ */
static void test1( int *status ) {
   int interps[] = { AST__NEAREST, AST__LINEAR, AST__SINC, AST__SINCSINC,
                     AST__SINCCOS, AST__SINCGAUSS, AST__SOMBCOS,
                     AST__LANCZOS };
   int ninterps = (int)( sizeof(interps) / sizeof(interps[0]) );
   double in[30], out[30];
   double params[2];
   int lbnd_in[1] = {1}, ubnd_in[1] = {30};
   int lbnd_out[1] = {1}, ubnd_out[1] = {30};
   int lbnd[1] = {1}, ubnd[1] = {30};
   AstMapping *map;
   int i, j;
   int margin = 3;

   if( *status != 0 ) return;

   for( i = 0; i < 30; i++ ) in[i] = (double)( i + 1 );

   map = (AstMapping *) astUnitMap( 1, " " );

   for( j = 0; j < ninterps; j++ ) {
      memset( out, 0, sizeof(out) );
      params[0] = 2.0;
      params[1] = 2.0;

      (void) astResampleD( map, 1, lbnd_in, ubnd_in, in, NULL,
                           interps[j], NULL, params, 0, 0.0, 100,
                           AST__BAD, 1, lbnd_out, ubnd_out,
                           lbnd, ubnd, out, NULL );
      if( !astOK ) {
         char buf[128];
         snprintf( buf, sizeof(buf),
                   "Test 1: AST error with %s",
                   interp_name( interps[j] ) );
         fail( buf );
         astClearStatus;
         continue;
      }
      for( i = margin; i < 30 - margin; i++ ) {
         double diff = fabs( out[i] - in[i] );
         if( diff > 1.0e-10 ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 1: UnitMap mismatch at pixel %d with %s: "
                      "got %g, expected %g",
                      i, interp_name( interps[j] ), out[i], in[i] );
            fail( buf );
            break;
         }
      }
   }

   /* GAUSS, SOMB, and BLOCKAVE smooth, so test them with constant data */
   {
      int smooth_interps[] = { AST__GAUSS, AST__SOMB, AST__BLOCKAVE };
      int nsmooth = 3;
      for( j = 0; j < nsmooth; j++ ) {
         for( i = 0; i < 30; i++ ) in[i] = 42.0;
         memset( out, 0, sizeof(out) );
         params[0] = 2.0;
         params[1] = 2.0;

         (void) astResampleD( map, 1, lbnd_in, ubnd_in, in, NULL,
                              smooth_interps[j], NULL, params, 0,
                              0.0, 100, AST__BAD, 1, lbnd_out,
                              ubnd_out, lbnd, ubnd, out, NULL );
         if( !astOK ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 1s: AST error with %s",
                      interp_name( smooth_interps[j] ) );
            fail( buf );
            astClearStatus;
            continue;
         }
         for( i = margin; i < 30 - margin; i++ ) {
            if( fabs( out[i] - 42.0 ) > 1.0e-10 ) {
               char buf[128];
               snprintf( buf, sizeof(buf),
                         "Test 1s: constant mismatch at pixel %d with %s: "
                         "got %g", i,
                         interp_name( smooth_interps[j] ), out[i] );
               fail( buf );
               break;
            }
         }
      }
   }

   if( !astOK ) { astClearStatus; *status = 1; }
}

/* ------------------------------------------------------------------ */
/* Test 2: ShiftMap(1,1) integer shift, NEAREST, 2D double            */
/*         The inverse transformation maps output(x,y)->input(x-1,y-1)*/
/* ------------------------------------------------------------------ */
static void test2( int *status ) {
   int nx = 20, ny = 20;
   double in[20*20], out[19*19];
   double shifts[2] = { 1.0, 1.0 };
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[2] = {1, 1}, ubnd_in[2] = {20, 20};
   int lbnd_out[2] = {2, 2}, ubnd_out[2] = {20, 20};
   int lbnd[2] = {2, 2}, ubnd[2] = {20, 20};
   AstMapping *map;
   int ix, iy;
   int out_nx = 19;

   if( *status != 0 ) return;

   for( iy = 0; iy < ny; iy++ ) {
      for( ix = 0; ix < nx; ix++ ) {
         in[iy * nx + ix] = (double)( (ix + 1) + (iy + 1) );
      }
   }

   memset( out, 0, sizeof(out) );

   /* astResample uses the inverse of the mapping to go from output to
      input coords. ShiftMap(1,1) forward: x'=x+1, inverse: x'=x-1.
      So output pixel (ox,oy) samples input at (ox-1, oy-1). */
   map = (AstMapping *) astShiftMap( 2, shifts, " " );

   (void) astResampleD( map, 2, lbnd_in, ubnd_in, in, NULL,
                        AST__NEAREST, NULL, params, 0, 0.0, 100,
                        AST__BAD, 2, lbnd_out, ubnd_out,
                        lbnd, ubnd, out, NULL );
   if( !astOK ) {
      fail( "Test 2: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }

   for( iy = 0; iy < out_nx; iy++ ) {
      for( ix = 0; ix < out_nx; ix++ ) {
         /* Output pixel at grid (ix+2, iy+2) samples input at
            (ix+1, iy+1). in(x,y) = x + y, so expected = (ix+1)+(iy+1). */
         double expected = (double)( (ix + 1) + (iy + 1) );
         if( out[iy * out_nx + ix] != expected ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 2: ShiftMap NEAREST mismatch at (%d,%d): "
                      "got %g, expected %g", ix + 2, iy + 2,
                      out[iy * out_nx + ix], expected );
            fail( buf );
            return;
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 3: ShiftMap(0.5,0.5) half-pixel, LINEAR, 2D double            */
/*         Linear data => bilinear interp is exact.                    */
/*         Inverse maps output(x,y)->input(x-0.5, y-0.5).            */
/* ------------------------------------------------------------------ */
static void test3( int *status ) {
   int nx = 20, ny = 20;
   double in[20*20], out[18*18];
   double shifts[2] = { 0.5, 0.5 };
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[2] = {1, 1}, ubnd_in[2] = {20, 20};
   int lbnd_out[2] = {2, 2}, ubnd_out[2] = {19, 19};
   int lbnd[2] = {2, 2}, ubnd[2] = {19, 19};
   AstMapping *map;
   int ix, iy;
   int out_nx = 18;

   if( *status != 0 ) return;

   for( iy = 0; iy < ny; iy++ ) {
      for( ix = 0; ix < nx; ix++ ) {
         in[iy * nx + ix] = (double)( (ix + 1) + (iy + 1) );
      }
   }

   memset( out, 0, sizeof(out) );
   map = (AstMapping *) astShiftMap( 2, shifts, " " );

   (void) astResampleD( map, 2, lbnd_in, ubnd_in, in, NULL,
                        AST__LINEAR, NULL, params, 0, 0.0, 100,
                        AST__BAD, 2, lbnd_out, ubnd_out,
                        lbnd, ubnd, out, NULL );
   if( !astOK ) {
      fail( "Test 3: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }

   /* Inverse of ShiftMap(0.5,0.5) subtracts 0.5 from each coord.
      Output pixel at grid (ox,oy) samples input at (ox-0.5, oy-0.5).
      For linear data in(x,y) = x + y, bilinear interpolation at
      (ox-0.5, oy-0.5) = (ox-0.5) + (oy-0.5) = ox + oy - 1. */
   for( iy = 0; iy < out_nx; iy++ ) {
      for( ix = 0; ix < out_nx; ix++ ) {
         int ox = ix + 2;
         int oy = iy + 2;
         double expected = (double)( ox + oy - 1 );
         double got = out[iy * out_nx + ix];
         if( fabs( got - expected ) > 1.0e-10 ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 3: LINEAR mismatch at (%d,%d): "
                      "got %g, expected %g", ox, oy, got, expected );
            fail( buf );
            return;
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 4: Constant input + kernel methods, 2D double                  */
/*         Weighted average of constant == constant.                   */
/* ------------------------------------------------------------------ */
static void test4( int *status ) {
   int interps[] = { AST__SINC, AST__SINCSINC, AST__SINCCOS,
                     AST__SINCGAUSS, AST__GAUSS, AST__SOMB,
                     AST__SOMBCOS, AST__BLOCKAVE, AST__LANCZOS };
   int ninterps = (int)( sizeof(interps) / sizeof(interps[0]) );
   int nx = 20, ny = 20;
   double in[20*20], out[16*16];
   double shifts[2] = { 0.5, 0.5 };
   double params[2];
   int lbnd_in[2] = {1, 1}, ubnd_in[2] = {20, 20};
   int lbnd_out[2] = {3, 3}, ubnd_out[2] = {18, 18};
   int lbnd[2] = {3, 3}, ubnd[2] = {18, 18};
   AstMapping *map;
   int ix, iy, j;
   int out_nx = 16;
   double tol = 1.0e-8;

   if( *status != 0 ) return;

   for( iy = 0; iy < ny; iy++ ) {
      for( ix = 0; ix < nx; ix++ ) {
         in[iy * nx + ix] = 42.0;
      }
   }

   map = (AstMapping *) astShiftMap( 2, shifts, " " );

   for( j = 0; j < ninterps; j++ ) {
      memset( out, 0, sizeof(out) );
      params[0] = 2.0;
      params[1] = 2.0;

      (void) astResampleD( map, 2, lbnd_in, ubnd_in, in, NULL,
                           interps[j], NULL, params, 0, 0.0, 100,
                           AST__BAD, 2, lbnd_out, ubnd_out,
                           lbnd, ubnd, out, NULL );
      if( !astOK ) {
         char buf[128];
         snprintf( buf, sizeof(buf),
                   "Test 4: AST error with %s",
                   interp_name( interps[j] ) );
         fail( buf );
         astClearStatus;
         continue;
      }
      for( iy = 0; iy < out_nx; iy++ ) {
         for( ix = 0; ix < out_nx; ix++ ) {
            if( fabs( out[iy * out_nx + ix] - 42.0 ) > tol ) {
               char buf[128];
               snprintf( buf, sizeof(buf),
                         "Test 4: constant mismatch with %s at pixel %d",
                         interp_name( interps[j] ),
                         iy * out_nx + ix );
               fail( buf );
               goto next4;
            }
         }
      }
      next4: ;
   }
   if( !astOK ) { astClearStatus; *status = 1; }
}

/* ------------------------------------------------------------------ */
/* Test 5: Integer type (astResampleI), UnitMap + NEAREST shift        */
/* ------------------------------------------------------------------ */
static void test5( int *status ) {
   int in_data[20], out_data[20];
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[1] = {1}, ubnd_in[1] = {20};
   int lbnd_out[1] = {1}, ubnd_out[1] = {20};
   int lbnd[1] = {1}, ubnd[1] = {20};
   AstMapping *map;
   int i;

   if( *status != 0 ) return;

   for( i = 0; i < 20; i++ ) in_data[i] = (i + 1) * 100;

   /* UnitMap identity */
   map = (AstMapping *) astUnitMap( 1, " " );
   memset( out_data, 0, sizeof(out_data) );

   (void) astResampleI( map, 1, lbnd_in, ubnd_in, in_data, NULL,
                        AST__NEAREST, NULL, params, 0, 0.0, 100,
                        INT_MIN, 1, lbnd_out, ubnd_out,
                        lbnd, ubnd, out_data, NULL );
   if( !astOK ) {
      fail( "Test 5a: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }
   for( i = 0; i < 20; i++ ) {
      if( out_data[i] != in_data[i] ) {
         fail( "Test 5a: UnitMap int NEAREST mismatch" );
         break;
      }
   }

   /* Also test LINEAR with UnitMap on ints */
   memset( out_data, 0, sizeof(out_data) );
   (void) astResampleI( map, 1, lbnd_in, ubnd_in, in_data, NULL,
                        AST__LINEAR, NULL, params, 0, 0.0, 100,
                        INT_MIN, 1, lbnd_out, ubnd_out,
                        lbnd, ubnd, out_data, NULL );
   if( !astOK ) {
      fail( "Test 5b: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }
   for( i = 0; i < 20; i++ ) {
      if( out_data[i] != in_data[i] ) {
         fail( "Test 5b: UnitMap int LINEAR mismatch" );
         break;
      }
   }

   /* NEAREST with integer shift: inverse subtracts 1, so output
      pixel p samples input at p-1. Start output at grid 2. */
   {
      double shift1[1] = { 1.0 };
      int out2[19];
      int lb2[1] = {2}, ub2[1] = {20};
      AstMapping *smap = (AstMapping *) astShiftMap( 1, shift1, " " );
      memset( out2, 0, sizeof(out2) );

      (void) astResampleI( smap, 1, lbnd_in, ubnd_in, in_data, NULL,
                           AST__NEAREST, NULL, params, 0, 0.0, 100,
                           INT_MIN, 1, lb2, ub2,
                           lb2, ub2, out2, NULL );
      if( !astOK ) {
         fail( "Test 5c: AST error" );
         astClearStatus;
         *status = 1;
         return;
      }
      for( i = 0; i < 19; i++ ) {
         /* Output pixel at grid i+2 samples input at i+1 (1-based).
            in_data[i+1-1] = in_data[i] = (i+1)*100. */
         int expected = (i + 1) * 100;
         if( out2[i] != expected ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 5c: int shift mismatch at %d: got %d, "
                      "expected %d", i, out2[i], expected );
            fail( buf );
            break;
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 6: Float type (astResampleF), UnitMap identity                  */
/* ------------------------------------------------------------------ */
static void test6( int *status ) {
   float in_data[20], out_data[20];
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[1] = {1}, ubnd_in[1] = {20};
   int lbnd_out[1] = {1}, ubnd_out[1] = {20};
   int lbnd[1] = {1}, ubnd[1] = {20};
   AstMapping *map;
   int interps[] = { AST__NEAREST, AST__LINEAR };
   int ninterps = 2;
   int i, j;

   if( *status != 0 ) return;

   for( i = 0; i < 20; i++ ) in_data[i] = (float)( i + 1 );

   map = (AstMapping *) astUnitMap( 1, " " );

   for( j = 0; j < ninterps; j++ ) {
      memset( out_data, 0, sizeof(out_data) );

      (void) astResampleF( map, 1, lbnd_in, ubnd_in, in_data, NULL,
                           interps[j], NULL, params, 0, 0.0, 100,
                           -FLT_MAX, 1, lbnd_out, ubnd_out,
                           lbnd, ubnd, out_data, NULL );
      if( !astOK ) {
         char buf[128];
         snprintf( buf, sizeof(buf),
                   "Test 6: AST error with %s",
                   interp_name( interps[j] ) );
         fail( buf );
         astClearStatus;
         continue;
      }
      for( i = 0; i < 20; i++ ) {
         if( out_data[i] != in_data[i] ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 6: float UnitMap mismatch with %s at pixel %d",
                      interp_name( interps[j] ), i );
            fail( buf );
            break;
         }
      }
   }
   if( !astOK ) { astClearStatus; *status = 1; }
}

/* ------------------------------------------------------------------ */
/* Test 7: Bad pixel handling                                          */
/* ------------------------------------------------------------------ */
static void test7( int *status ) {
   double in[20], out[20];
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[1] = {1}, ubnd_in[1] = {20};
   int lbnd_out[1] = {1}, ubnd_out[1] = {20};
   int lbnd[1] = {1}, ubnd[1] = {20};
   AstMapping *map;
   int i, nbad;

   if( *status != 0 ) return;

   for( i = 0; i < 20; i++ ) in[i] = (double)( i + 1 );
   in[9] = AST__BAD;

   map = (AstMapping *) astUnitMap( 1, " " );

   /* NEAREST with USEBAD: bad pixel should propagate exactly */
   memset( out, 0, sizeof(out) );
   nbad = astResampleD( map, 1, lbnd_in, ubnd_in, in, NULL,
                        AST__NEAREST, NULL, params, AST__USEBAD,
                        0.0, 100, AST__BAD, 1, lbnd_out, ubnd_out,
                        lbnd, ubnd, out, NULL );
   if( !astOK ) {
      fail( "Test 7a: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }
   if( nbad != 1 ) {
      char buf[64];
      snprintf( buf, sizeof(buf), "Test 7a: expected nbad=1, got %d", nbad );
      fail( buf );
   }
   if( out[9] != AST__BAD ) {
      fail( "Test 7a: bad pixel not propagated" );
   }
   for( i = 0; i < 20; i++ ) {
      if( i == 9 ) continue;
      if( out[i] != in[i] ) {
         fail( "Test 7a: good pixel corrupted" );
         break;
      }
   }

   /* LINEAR with USEBAD: bad pixel at index 9 (grid position 10)
      affects interpolation at its own position. */
   {
      double shifts1[1] = { 0.5 };
      int lb2[1] = {2}, ub2[1] = {19};
      double out2[18];
      AstMapping *smap = (AstMapping *) astShiftMap( 1, shifts1, " " );

      for( i = 0; i < 20; i++ ) in[i] = (double)( i + 1 );
      in[9] = AST__BAD;

      memset( out2, 0, sizeof(out2) );
      nbad = astResampleD( smap, 1, lbnd_in, ubnd_in, in, NULL,
                           AST__LINEAR, NULL, params, AST__USEBAD,
                           0.0, 100, AST__BAD, 1, lb2, ub2,
                           lb2, ub2, out2, NULL );
      if( !astOK ) {
         fail( "Test 7b: AST error" );
         astClearStatus;
         *status = 1;
         return;
      }
      if( nbad < 1 ) {
         fail( "Test 7b: expected nbad >= 1" );
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 8: Variance propagation                                        */
/* ------------------------------------------------------------------ */
static void test8( int *status ) {
   double in[20], in_var[20], out[20], out_var[20];
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[1] = {1}, ubnd_in[1] = {20};
   int lbnd_out[1] = {1}, ubnd_out[1] = {20};
   int lbnd[1] = {1}, ubnd[1] = {20};
   AstMapping *map;
   int i;

   if( *status != 0 ) return;

   for( i = 0; i < 20; i++ ) {
      in[i] = (double)( i + 1 );
      in_var[i] = (double)( i + 1 ) * 0.1;
   }

   map = (AstMapping *) astUnitMap( 1, " " );
   memset( out, 0, sizeof(out) );
   memset( out_var, 0, sizeof(out_var) );

   (void) astResampleD( map, 1, lbnd_in, ubnd_in, in, in_var,
                        AST__NEAREST, NULL, params,
                        AST__USEVAR, 0.0, 100,
                        AST__BAD, 1, lbnd_out, ubnd_out,
                        lbnd, ubnd, out, out_var );
   if( !astOK ) {
      fail( "Test 8: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }

   for( i = 0; i < 20; i++ ) {
      if( out[i] != in[i] ) {
         fail( "Test 8: data mismatch" );
         break;
      }
      if( out_var[i] != in_var[i] ) {
         char buf[128];
         snprintf( buf, sizeof(buf),
                   "Test 8: variance mismatch at %d: got %g, expected %g",
                   i, out_var[i], in_var[i] );
         fail( buf );
         break;
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 9: AST__NOBAD flag                                             */
/* ------------------------------------------------------------------ */
static void test9( int *status ) {
   double in[20], out[20];
   double params[2] = { 0.0, 0.0 };
   int lbnd_in[1] = {1}, ubnd_in[1] = {20};
   int lbnd_out[1] = {1}, ubnd_out[1] = {20};
   int lbnd[1] = {1}, ubnd[1] = {20};
   AstMapping *map;
   int i, nbad;
   double sentinel = -999.0;

   if( *status != 0 ) return;

   for( i = 0; i < 20; i++ ) in[i] = (double)( i + 1 );
   in[9] = AST__BAD;

   for( i = 0; i < 20; i++ ) out[i] = sentinel;

   map = (AstMapping *) astUnitMap( 1, " " );

   nbad = astResampleD( map, 1, lbnd_in, ubnd_in, in, NULL,
                        AST__NEAREST, NULL, params,
                        AST__USEBAD | AST__NOBAD,
                        0.0, 100, AST__BAD, 1, lbnd_out, ubnd_out,
                        lbnd, ubnd, out, NULL );
   if( !astOK ) {
      fail( "Test 9: AST error" );
      astClearStatus;
      *status = 1;
      return;
   }

   if( nbad != 1 ) {
      char buf[64];
      snprintf( buf, sizeof(buf), "Test 9: expected nbad=1, got %d", nbad );
      fail( buf );
   }

   if( out[9] != sentinel ) {
      char buf[128];
      snprintf( buf, sizeof(buf),
                "Test 9: bad pixel not preserved: got %g, expected %g",
                out[9], sentinel );
      fail( buf );
   }

   for( i = 0; i < 20; i++ ) {
      if( i == 9 ) continue;
      if( out[i] != in[i] ) {
         fail( "Test 9: good pixel corrupted" );
         break;
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 10: astQuadApprox                                              */
/* ------------------------------------------------------------------ */
static void test10( int *status ) {
   /* out = 2 + 3*x + 4*y + 5*x*y + 6*x*x + 7*y*y
      PolyMap coefficients: ncoeff_f=6 for 2-in, 1-out.
      Each row: coeff, out_index, power_x, power_y */
   double coeffs[] = {
      2.0, 1, 0, 0,
      3.0, 1, 1, 0,
      4.0, 1, 0, 1,
      5.0, 1, 1, 1,
      6.0, 1, 2, 0,
      7.0, 1, 0, 2
   };
   AstPolyMap *pm;
   double lbnd[2] = { -1.0, -1.0 };
   double ubnd[2] = {  1.0,  1.0 };
   double fit[6], rms;
   int ok;

   if( *status != 0 ) return;

   pm = astPolyMap( 2, 1, 6, coeffs, 0, NULL, " " );
   if( !astOK ) {
      fail( "Test 10: failed to create PolyMap" );
      astClearStatus;
      *status = 1;
      return;
   }

   ok = astQuadApprox( (AstMapping *)pm, lbnd, ubnd, 50, 50, fit, &rms );
   if( !astOK ) {
      fail( "Test 10: AST error from astQuadApprox" );
      astClearStatus;
      *status = 1;
      return;
   }

   if( !ok ) {
      fail( "Test 10: astQuadApprox returned 0 (failed)" );
      return;
   }

   /* fit should contain: a0, a1*x, a2*y, a3*x*y, a4*x*x, a5*y*y
      = 2, 3, 4, 5, 6, 7 */
   {
      double expected[] = { 2.0, 3.0, 4.0, 5.0, 6.0, 7.0 };
      double tol = 1.0e-6;
      int i;
      for( i = 0; i < 6; i++ ) {
         if( fabs( fit[i] - expected[i] ) > tol ) {
            char buf[128];
            snprintf( buf, sizeof(buf),
                      "Test 10: coeff[%d] = %g, expected %g",
                      i, fit[i], expected[i] );
            fail( buf );
         }
      }
   }

   if( rms > 1.0e-6 ) {
      char buf[128];
      snprintf( buf, sizeof(buf),
                "Test 10: rms = %g, expected near zero", rms );
      fail( buf );
   }
}

/* ------------------------------------------------------------------ */
/* Main                                                                */
/* ------------------------------------------------------------------ */
/* ------------------------------------------------------------------ */
/* Test 11: AST__LANCZOS against the definition of the kernel, using   */
/*          the response to a single non-zero pixel, for astResample   */
/*          and astRebin                                               */
/* ------------------------------------------------------------------ */
static double lanczos( double x, double a ) {
   double p = 3.14159265358979323846*x;
   if( fabs( x ) >= a ) return 0.0;
   return ( x == 0.0 ) ? 1.0 : a*sin( p )*sin( p/a )/( p*p );
}

static void test11( int *status ) {
   const double shifts[] = { 0.5, 0.25, -0.3, 0.0 };
   const double orders[] = { 1.0, 2.0, 2.5, 3.0, 4.0, 5.0 };
   double in[ 41 ], out[ 41 ];
   int lbnd[ 1 ] = { 1 }, ubnd[ 1 ] = { 41 };
   size_t i, j;
   int k, rebin;

   if( *status != 0 ) return;

   memset( in, 0, sizeof( in ) );
   in[ 20 ] = 1.0;

   for( rebin = 0; rebin < 2; rebin++ ) {
      for( i = 0; i < sizeof( shifts )/sizeof( shifts[ 0 ] ); i++ ) {
         AstMapping *map = (AstMapping *) astShiftMap( 1, shifts + i, " " );
         for( j = 0; j < sizeof( orders )/sizeof( orders[ 0 ] ); j++ ) {
            double a = orders[ j ];
            double params[ 2 ] = { 0.0, a };
            double sum = 0.0;

            memset( out, 0, sizeof( out ) );
            if( rebin ) {
               astRebinD( map, 0.0, 1, lbnd, ubnd, in, NULL, AST__LANCZOS,
                          params, 0, 0.0, 100, AST__BAD, 1, lbnd, ubnd,
                          lbnd, ubnd, out, NULL );
            } else {
               (void) astResampleD( map, 1, lbnd, ubnd, in, NULL,
                                    AST__LANCZOS, NULL, params, 0, 0.0, 100,
                                    AST__BAD, 1, lbnd, ubnd, lbnd, ubnd,
                                    out, NULL );
            }
            if( !astOK ) {
               fail( "Test 11: AST error with LANCZOS" );
               astClearStatus;
               return;
            }

/* The kernel is normalised to a sum of one over the pixels it covers.
   Stay clear of the ends, where the input has no pixels to cover. */
            for( k = -6; k <= 6; k++ ) sum += lanczos( k - shifts[ i ], a );
            for( k = 10; k < 31; k++ ) {
               double expect = lanczos( k - 20 - shifts[ i ], a )/sum;
               if( !( fabs( out[ k ] - expect ) <= 1.0E-12 ) ) {
                  char buf[ 128 ];
                  snprintf( buf, sizeof( buf ), "Test 11: %s order %g shift "
                            "%g pixel %d: got %.15g, expected %.15g",
                            rebin ? "astRebinD" : "astResampleD", a,
                            shifts[ i ], k, out[ k ], expect );
                  fail( buf );
                  return;
               }
            }
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 12: Flux conservation with a linear Mapping and output regions */
/*          of any size                                               */
/* ------------------------------------------------------------------ */
static void test12( int *status ) {
   double in[ 40*40 ], out[ 20*20 ];
   const int lbnd[ 2 ] = { 1, 1 };
   const int ubnd_in[ 2 ] = { 40, 40 };
   AstMapping *map;
   int i, n;

   if( *status != 0 ) return;

   for( i = 0; i < 40*40; i++ ) in[ i ] = 1.0;

/* Each output pixel covers four input pixels, all of them within the
   input array. */
   map = (AstMapping *) astZoomMap( 2, 0.5, " " );
   for( n = 1; n <= 20; n++ ) {
      int ubnd[ 2 ];
      ubnd[ 0 ] = n;
      ubnd[ 1 ] = n;
      (void) astResampleD( map, 2, lbnd, ubnd_in, in, NULL, AST__NEAREST,
                           NULL, NULL, AST__CONSERVEFLUX, 0.1, 100,
                           AST__BAD, 2, lbnd, ubnd, lbnd, ubnd, out, NULL );
      if( !astOK ) {
         char buf[ 128 ];
         snprintf( buf, sizeof( buf ), "Test 12: AST error for an output "
                   "region of %d by %d pixels", n, n );
         fail( buf );
         astClearStatus;
         continue;
      }
      for( i = 0; i < n*n; i++ ) {
         if( !( fabs( out[ i ] - 4.0 ) <= 1.0E-10 ) ) {
            char buf[ 128 ];
            snprintf( buf, sizeof( buf ), "Test 12: %d by %d pixels: pixel "
                      "%d is %.15g, not 4", n, n, i, out[ i ] );
            fail( buf );
            break;
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Test 13: Small irregularities are found if "maxpix" is small, with  */
/*          and without flux conservation                             */
/* ------------------------------------------------------------------ */
#define T13_N 1024
static void test13( int *status ) {
   double lut[ T13_N ], in[ T13_N ], out[ T13_N ], weights[ T13_N ];
   const int lbnd[ 1 ] = { 1 };
   const int ubnd[ 1 ] = { T13_N };
   AstMapping *map;
   int64_t nused;
   int conserve, i, rebin;

   if( *status != 0 ) return;

/* The Mapping is linear, except that it is wrong by 5 pixels around pixel
   600. The linear approximation to the whole range does not notice. */
   for( i = 0; i < T13_N; i++ ) {
      lut[ i ] = i + 1.0 + ( ( i >= 595 && i < 605 ) ? 5.0 : 0.0 );
      in[ i ] = 1.0;
   }
   map = (AstMapping *) astLutMap( T13_N, lut, 1.0, 1.0, " " );

   for( rebin = 0; rebin < 2; rebin++ ) {
/* astResample uses the inverse transformation and astRebinSeq the forward one,
   but only the forward transformation of the LutMap is defined. */
      astInvert( map );
      for( conserve = 0; conserve < 2; conserve++ ) {
         int flags = conserve ? AST__CONSERVEFLUX : 0;
         int ok;
         if( rebin ) {
            astRebinSeqD( map, 0.0, 1, lbnd, ubnd, in, NULL, AST__NEAREST,
                          NULL, flags | AST__REBININIT | AST__REBINEND, 0.1,
                          16, AST__BAD, 1, lbnd, ubnd, lbnd, ubnd, out, NULL,
                          weights, &nused );
         } else {
            for( i = 0; i < T13_N; i++ ) in[ i ] = i + 1.0;
            (void) astResampleD( map, 1, lbnd, ubnd, in, NULL, AST__NEAREST,
                                 NULL, NULL, flags, 0.1, 16, AST__BAD, 1,
                                 lbnd, ubnd, lbnd, ubnd, out, NULL );
            for( i = 0; i < T13_N; i++ ) in[ i ] = 1.0;
         }

/* No input pixel is binned at output pixel 598 if the irregularity is
   found. */
         if( rebin ) {
            ok = ( astOK && out[ 597 ] != 1.0 );
         } else {
            ok = ( astOK && out[ 599 ] == 605.0 );
         }
         if( !ok ) {
            char buf[ 128 ];
            snprintf( buf, sizeof( buf ), "Test 13: %s, %s flux conservation:"
                      " the irregularity was not found",
                      rebin ? "astRebinSeqD" : "astResampleD",
                      conserve ? "with" : "without" );
            fail( buf );
         }
         if( !astOK ) astClearStatus;
      }
   }
}

/* ------------------------------------------------------------------ */
/* Tests 14 to 16: Flux conservation where there is no linear          */
/*                 approximation to the Mapping                       */
/* ------------------------------------------------------------------ */
#define T14_N 50
#define T14_M 70
#define T14_DISTORTION 1.0E-5

/* The area on the undistorted grid of a pixel at (x,y), for a PcdMap with
   distortion coefficient T14_DISTORTION. */
static double pcd_area( const double centre[], double x, double y ) {
   double r2 = pow( x - centre[ 0 ], 2.0 ) + pow( y - centre[ 1 ], 2.0 );
   return ( 1.0 + T14_DISTORTION*r2 )*( 1.0 + 3.0*T14_DISTORTION*r2 );
}

static void check_close( const char *what, double got, double expect,
                         double tol, int pixel ) {
   if( !( fabs( got - expect ) <= tol*fabs( expect ) ) ) {
      char buf[ 200 ];
      snprintf( buf, sizeof( buf ), "%s: pixel %d is %.10g, not %.10g", what,
                pixel, got, expect );
      fail( buf );
   }
}

/* A radial distortion, with two and three axes, and with variances. Each
   value of the input is one, so each output value is a pixel area. */
static void test14( int *status ) {
   static double in[ T14_M*T14_M*4 ], var[ T14_M*T14_M*4 ];
   static double out[ T14_N*T14_N*4 ], out_var[ T14_N*T14_N*4 ];
   const double centre[ 2 ] = { 20.3, 27.8 };
   const double tols[] = { 0.0, 1.0E-9 };
   const int lbnd_in[ 3 ] = { -9, -9, 1 }, ubnd_in[ 3 ] = { 60, 60, 4 };
   const int lbnd[ 3 ] = { 1, 1, 1 }, ubnd[ 3 ] = { T14_N, T14_N, 4 };
   AstMapping *pcd, *map;
   int i, ndim, nfail0;
   size_t j;

   if( *status != 0 ) return;

   for( i = 0; i < T14_M*T14_M*4; i++ ) {
      in[ i ] = 1.0;
      var[ i ] = 1.0;
   }

/* The inverse transformation is the one that applies the distortion. */
   pcd = (AstMapping *) astPcdMap( T14_DISTORTION, centre, "Invert=1" );
   for( ndim = 2; ndim < 4; ndim++ ) {
      double scale = ( ndim == 2 ) ? 1.0 : 0.5;
      if( ndim == 2 ) {
         map = astClone( pcd );
      } else {
         map = (AstMapping *) astCmpMap( pcd, astZoomMap( 1, 2.0, " " ), 0,
                                         " " );
      }
      for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
         (void) astResampleD( map, ndim, lbnd_in, ubnd_in, in, var,
                              AST__NEAREST, NULL, NULL,
                              AST__CONSERVEFLUX | AST__USEVAR, tols[ j ], 100,
                              AST__BAD, ndim, lbnd, ubnd, lbnd, ubnd, out,
                              out_var );
         if( !astOK ) {
            fail( "Test 14: AST error" );
            astClearStatus;
            continue;
         }
         nfail0 = nfail;
         for( i = 0; i < T14_N*T14_N*( ndim == 2 ? 1 : 4 ); i++ ) {
            double area = scale*pcd_area( centre, i % T14_N + 1,
                                          ( i/T14_N ) % T14_N + 1 );
            if( nfail > nfail0 ) break;
            check_close( "Test 14: value", out[ i ], area, 2.0E-5, i );
            check_close( "Test 14: variance", out_var[ i ], area*area, 4.0E-5,
                         i );
         }
      }
   }
}

/* astRebinSeq with the same distortion. The output is the mean of the
   scaled values of the input pixels that fall in each output pixel. The
   third axis of the input, if any, does not affect the output positions. */
static void test15( int *status ) {
   static double in[ T14_M*T14_M*4 ], out[ T14_N*T14_N ];
   static double weights[ T14_N*T14_N ], sum[ T14_N*T14_N ];
   static int count[ T14_N*T14_N ];
   const double centre[ 2 ] = { 20.3, 27.8 };
   const double tols[] = { 0.0, 1.0E-9 };
   const int lbnd_in[ 3 ] = { -9, -9, 1 }, ubnd_in[ 3 ] = { 60, 60, 4 };
   const int lbnd[ 2 ] = { 1, 1 }, ubnd[ 2 ] = { T14_N, T14_N };
   const int inperm[ 3 ] = { 1, 2, 0 }, outperm[ 2 ] = { 1, 2 };
   AstMapping *pcd, *map;
   int i, ix, iy, ndim, nfail0;
   int64_t nused;
   size_t j;

   if( *status != 0 ) return;

   pcd = (AstMapping *) astPcdMap( T14_DISTORTION, centre, "Invert=1" );
   for( i = 0; i < T14_M*T14_M*4; i++ ) in[ i ] = 1.0;
   for( i = 0; i < T14_N*T14_N; i++ ) {
      sum[ i ] = 0.0;
      count[ i ] = 0;
   }
   for( i = 0; i < T14_M*T14_M; i++ ) {
      double x = i % T14_M - 9, y = i/T14_M - 9, xo, yo;
      astTran2( pcd, 1, &x, &y, 1, &xo, &yo );
      ix = (int) floor( xo + 0.5 ) - 1;
      iy = (int) floor( yo + 0.5 ) - 1;
      if( ix >= 0 && ix < T14_N && iy >= 0 && iy < T14_N ) {
         sum[ iy*T14_N + ix ] += pcd_area( centre, xo, yo );
         count[ iy*T14_N + ix ]++;
      }
   }

   for( ndim = 2; ndim < 4; ndim++ ) {
      if( ndim == 2 ) {
         map = astClone( pcd );
      } else {
         map = (AstMapping *) astCmpMap( astPermMap( 3, inperm, 2, outperm,
                                                     NULL, " " ), pcd, 1,
                                         " " );
      }
      for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
         nused = 0;
         astRebinSeqD( map, 0.0, ndim, lbnd_in, ubnd_in, in, NULL,
                       AST__NEAREST, NULL,
                       AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                       tols[ j ], 100, AST__BAD, 2, lbnd, ubnd, lbnd_in,
                       ubnd_in, out, NULL, weights, &nused );
         if( !astOK ) {
            fail( "Test 15: AST error" );
            astClearStatus;
            continue;
         }
         nfail0 = nfail;
         for( i = 0; i < T14_N*T14_N && nfail == nfail0; i++ ) {
            if( count[ i ] ) {
               check_close( "Test 15: value", out[ i ], sum[ i ]/count[ i ],
                            2.0E-5, i );
            } else if( out[ i ] != AST__BAD ) {
               check_close( "Test 15: unused", out[ i ], AST__BAD, 0.0, i );
            }
         }
      }
   }
}

/* A Mapping with a jump and with undefined positions on the first axis. Its
   gradient is one everywhere else. Ten entries of the look-up table are
   undefined, and so is the position of the last entry before them. The
   second axis is magnified by two, so each pixel has an area of two. */
static void test16( int *status ) {
   static double big[ 400*8 ], small[ 200*3 ], weights[ 400*8 ];
   double lut[ 200 ];
   const double tols[] = { 0.0, 0.1 };
   const int lbnd[ 2 ] = { 1, 1 }, usmall[ 2 ] = { 200, 3 };
   const int ubig[ 2 ] = { 400, 8 };
   const int lundef[ 2 ] = { 41, 1 }, uundef[ 2 ] = { 49, 3 };
   AstMapping *map;
   int i, nbad, nfail0;
   int64_t nused;
   size_t j;

   if( *status != 0 ) return;

   for( i = 0; i < 200; i++ ) {
      lut[ i ] = i + 1.0 + ( ( i < 100 ) ? 0.0 : 150.0 );
      if( i >= 40 && i < 50 ) lut[ i ] = AST__BAD;
   }
   map = (AstMapping *) astCmpMap( astLutMap( 200, lut, 1.0, 1.0, " " ),
                                   astZoomMap( 1, 2.0, " " ), 0, " " );

   for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
      for( i = 0; i < 400*8; i++ ) big[ i ] = 1.0;
      astInvert( map );
      nbad = astResampleD( map, 2, lbnd, ubig, big, NULL, AST__NEAREST,
                           NULL, NULL, AST__CONSERVEFLUX, tols[ j ], 500,
                           AST__BAD, 2, lbnd, usmall, lbnd, usmall, small,
                           NULL );
      astInvert( map );
      if( !astOK ) {
         fail( "Test 16: AST error in astResampleD" );
         astClearStatus;
         continue;
      }
      if( nbad != 3*11 ) fail( "Test 16: wrong number of bad pixels" );
      nfail0 = nfail;
      for( i = 0; i < 200*3 && nfail == nfail0; i++ ) {
         if( i % 200 >= 39 && i % 200 < 50 ) {
            if( small[ i ] != AST__BAD ) {
               fail( "Test 16: value given for an undefined position" );
            }
         } else {
            check_close( "Test 16: astResampleD", small[ i ], 2.0, 1.0E-9,
                         i );
         }
      }

      for( i = 0; i < 200*3; i++ ) small[ i ] = 1.0;
      nused = 0;
      astRebinSeqD( map, 0.0, 2, lbnd, usmall, small, NULL, AST__NEAREST,
                    NULL, AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                    tols[ j ], 500, AST__BAD, 2, lbnd, ubig, lbnd, usmall,
                    big, NULL, weights, &nused );
      if( !astOK ) {
         fail( "Test 16: AST error in astRebinSeqD" );
         astClearStatus;
         continue;
      }
      if( nused != 3*( 200 - 11 ) ) {
         fail( "Test 16: wrong number of input pixels used" );
      }
      nfail0 = nfail;
      for( i = 0; i < 400*8 && nfail == nfail0; i++ ) {
         if( big[ i ] != AST__BAD ) {
            check_close( "Test 16: astRebinSeqD", big[ i ], 0.5, 1.0E-9, i );
         }
      }

/* In a sequence, it is not an error if the position of every pixel of one
   of the inputs is undefined. */
      nused = 0;
      astRebinSeqD( map, 0.0, 2, lbnd, usmall, small, NULL, AST__NEAREST,
                    NULL, AST__CONSERVEFLUX | AST__REBININIT, tols[ j ], 500,
                    AST__BAD, 2, lbnd, ubig, lundef, uundef, big, NULL,
                    weights, &nused );
      if( !astOK || nused != 0 ) {
         fail( "Test 16: input without any defined positions" );
         astClearStatus;
      }
   }
}

/* Mappings for which the input pixels have no area on the output grid.
   astRebinSeq reports an error, whether the Mapping is linear or not. */
static void test17( int *status ) {
   static double in[ 1000 ], out[ 100 ], weights[ 100 ];
   const double sum[ 6 ] = { 1.0, 0.0, 0.5, 0.0, 1.0, 0.5 };
   const double singular[ 4 ] = { 1.0, 0.0, 1.0, 0.0 };
   const double centre[ 2 ] = { 5.0, 5.0 };
   const int lbnd[ 3 ] = { 1, 1, 1 }, ubnd[ 3 ] = { 10, 10, 10 };
   int i;

   if( *status != 0 ) return;

   for( i = 0; i < 1000; i++ ) in[ i ] = 1.0;
   for( i = 0; i < 4; i++ ) {
      int ndim = ( i < 2 ) ? 3 : 2;
      int64_t nused = 0;
      char buf[ 100 ];
      AstMapping *map = (AstMapping *) astMatrixMap( ndim, 2, 0,
                                       ( i < 2 ) ? sum : singular, " " );
      if( i % 2 ) {
         map = (AstMapping *) astCmpMap( map,
                    astPcdMap( T14_DISTORTION, centre, " " ), 1, " " );
      }
      astRebinSeqD( map, 0.0, ndim, lbnd, ubnd, in, NULL, AST__NEAREST, NULL,
                    AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                    1.0E-9, 100, AST__BAD, 2, lbnd, ubnd, lbnd, ubnd, out,
                    NULL, weights, &nused );
      if( astStatus != AST__CNFLX ) {
         snprintf( buf, sizeof( buf ), "Test 17: no error for Mapping %d", i );
         fail( buf );
      }
      astClearStatus;
   }
}

/* ------------------------------------------------------------------ */
/* Tests 18 and 19: AST__LANCZOS where there are bad values, negative  */
/*                  variances, and output pixels that are near the     */
/*                  edges of the input or outside it                   */
/* ------------------------------------------------------------------ */
#define NXL 60                    /* Input pixels on the first axis */
#define NYL 50                    /* Input pixels on the second axis */
#define NXO 72                    /* Output pixels on the first axis */
#define NYO 62                    /* Output pixels on the second axis */
#define LANCZOS_BAD -1000.0       /* The bad value */
#define LANCZOS_MARK -7.0         /* Marks an output pixel not written to */

/* The input values and variances, which have the same values in both types. */
static double lz_in[ NXL*NYL ], lz_var[ NXL*NYL ];
static float lz_inf[ NXL*NYL ], lz_varf[ NXL*NYL ];

static void lanczos_input( void ) {
   unsigned s = 4321;
   int i;
   for( i = 0; i < NXL*NYL; i++ ) {
      s = s*1664525u + 1013904223u;
      lz_in[ i ] = ( s >> 14 )/1024.0;
      lz_var[ i ] = 1.0 + ( s >> 20 )/256.0;
      if( ( s >> 9 ) % 37 == 0 ) lz_in[ i ] = LANCZOS_BAD;
      if( ( s >> 7 ) % 211 == 0 ) lz_var[ i ] = LANCZOS_BAD;
      if( ( s >> 5 ) % 199 == 0 ) lz_var[ i ] = -1.0;
      lz_inf[ i ] = (float) lz_in[ i ];
      lz_varf[ i ] = (float) lz_var[ i ];
   }
}

/* The Lanczos kernel, for use with AST__UKERN1. */
static void lanczos_kernel( double offset, const double params[], int flags,
                            double *value ) {
   (void) flags;
   *value = lanczos( offset, params[ 1 ] );
}

/* Report the first output pixel at which two arrays differ by more than
   "tol". */
static int lanczos_same( const char *what, double order, int neighb,
                         int ndim, int flags, const double *got,
                         const double *expect, double tol ) {
   int i;
   for( i = 0; i < NXO*NYO; i++ ) {
      if( !( fabs( got[ i ] - expect[ i ] ) <= tol ) ) {
         char buf[ 200 ];
         snprintf( buf, sizeof( buf ), "%s: order %g, %d neighbours, %d-d, "
                   "flags %d, pixel %d: got %.17g, expected %.17g", what,
                   order, neighb, ndim, flags, i, got[ i ], expect[ i ] );
         fail( buf );
         return 0;
      }
   }
   return 1;
}

static void test18( int *status ) {
   const struct { double order; int neighb; } cases[] = {
      { 2, 0 }, { 3, 0 }, { 3, 2 }, { 4, 0 }, { 5, 0 }, { 10, 0 },
      { 2.5, 0 }, { 11, 0 } };
   const int allflags[] = { 0, AST__USEBAD, AST__USEBAD | AST__NOBAD,
                            AST__USEVAR, AST__USEVAR | AST__USEBAD,
                            AST__USEVAR | AST__USEBAD | AST__NOBAD };
   static double out[ 4 ][ NXO*NYO ], var[ 4 ][ NXO*NYO ];
   static float outf[ NXO*NYO ], varf[ NXO*NYO ];
   const double centre[ 2 ] = { 20.0, 30.0 };
   size_t ic, iflag;
   int ndim;

   if( *status != 0 ) return;
   lanczos_input();

   for( ndim = 1; ndim <= 2; ndim++ ) {
      const double zoom = 1.003;
      const int lin[ 2 ] = { 1, 1 };
      const int uin[ 2 ] = { ndim == 1 ? NXL*NYL : NXL, NYL };
      const int lout[ 2 ] = { -5, -5 };
      const int uout[ 2 ] = { ndim == 1 ? NXO*NYO - 6 : NXO - 6, NYO - 6 };
      AstMapping *map = ( ndim == 1 ) ?
                        (AstMapping *) astZoomMap( 1, zoom, " " ) :
                        (AstMapping *) astPcdMap( 2.0E-5, centre, " " );
      for( ic = 0; ic < sizeof( cases )/sizeof( cases[ 0 ] ); ic++ ) {
         const double order = cases[ ic ].order;
         const double params[ 2 ] = { cases[ ic ].neighb, order };
         const double uparams[ 2 ] = { cases[ ic ].neighb ?
                                       cases[ ic ].neighb : ceil( order ),
                                       order };
         for( iflag = 0; iflag < sizeof( allflags )/sizeof( int ); iflag++ ) {
            const int flags = allflags[ iflag ];
            const int usevar = ( flags & AST__USEVAR ) != 0;
            int nbad[ 4 ] = { 0, 0, 0, 0 };
            int i, k;
            for( i = 0; i < NXO*NYO; i++ ) {
               for( k = 0; k < 4; k++ ) {
                  out[ k ][ i ] = var[ k ][ i ] = LANCZOS_MARK;
               }
               outf[ i ] = varf[ i ] = (float) LANCZOS_MARK;
            }

/* The scheme itself, and the same kernel supplied by the user. */
            nbad[ 0 ] = astResampleD( map, ndim, lin, uin, lz_in,
                               usevar ? lz_var : NULL, AST__LANCZOS, NULL,
                               params, flags, 0.0, 100, LANCZOS_BAD, ndim,
                               lout, uout, lout, uout, out[ 0 ],
                               usevar ? var[ 0 ] : NULL );
            nbad[ 1 ] = astResampleD( map, ndim, lin, uin, lz_in,
                               usevar ? lz_var : NULL, AST__UKERN1,
                               (void (*)( void )) lanczos_kernel, uparams,
                               flags, 0.0, 100, LANCZOS_BAD, ndim, lout,
                               uout, lout, uout, out[ 1 ],
                               usevar ? var[ 1 ] : NULL );

/* Single precision. */
            nbad[ 2 ] = astResampleF( map, ndim, lin, uin, lz_inf,
                               usevar ? lz_varf : NULL, AST__LANCZOS, NULL,
                               params, flags, 0.0, 100, (float) LANCZOS_BAD,
                               ndim, lout, uout, lout, uout, outf,
                               usevar ? varf : NULL );

/* A few output pixels at a time. */
            for( k = 0; k < ( ndim == 1 ? 40 : NYO ); k++ ) {
               int lo[ 2 ] = { lout[ 0 ], lout[ 1 ] + k };
               int hi[ 2 ] = { uout[ 0 ], lout[ 1 ] + k };
               if( ndim == 1 ) {
                  lo[ 0 ] = lout[ 0 ] + k*( NXO*NYO/40 + 1 );
                  hi[ 0 ] = lo[ 0 ] + NXO*NYO/40;
                  if( hi[ 0 ] > uout[ 0 ] ) hi[ 0 ] = uout[ 0 ];
                  if( lo[ 0 ] > hi[ 0 ] ) break;
               }
               nbad[ 3 ] += astResampleD( map, ndim, lin, uin, lz_in,
                               usevar ? lz_var : NULL, AST__LANCZOS, NULL,
                               params, flags, 0.0, 100, LANCZOS_BAD, ndim,
                               lout, uout, lo, hi, out[ 3 ],
                               usevar ? var[ 3 ] : NULL );
            }
            if( !astOK ) {
               fail( "Test 18: AST error with LANCZOS" );
               astClearStatus;
               return;
            }
            for( k = 1; k < 4; k++ ) {
               if( nbad[ k ] != nbad[ 0 ] || nbad[ 0 ] == 0 ) {
                  char buf[ 128 ];
                  snprintf( buf, sizeof( buf ), "Test 18: order %g, %d-d, "
                            "flags %d: %d bad pixels, expected %d", order,
                            ndim, flags, nbad[ 0 ], nbad[ k ] );
                  fail( buf );
                  return;
               }
            }
            if( !lanczos_same( "Test 18: user's kernel", order,
                               cases[ ic ].neighb, ndim, flags, out[ 0 ],
                               out[ 1 ], 1.0E-9 ) ||
                !lanczos_same( "Test 18: variance, user's kernel", order,
                               cases[ ic ].neighb, ndim, flags, var[ 0 ],
                               var[ 1 ], 1.0E-9 ) ||
                !lanczos_same( "Test 18: in parts", order,
                               cases[ ic ].neighb, ndim, flags, out[ 0 ],
                               out[ 3 ], 0.0 ) ||
                !lanczos_same( "Test 18: variance, in parts", order,
                               cases[ ic ].neighb, ndim, flags, var[ 0 ],
                               var[ 3 ], 0.0 ) ) return;

/* The sums are done in double precision for the orders that have their own
   functions. */
            if( order > 10.0 || order != floor( order ) ) continue;
            for( i = 0; i < NXO*NYO; i++ ) {
               out[ 0 ][ i ] = (float) out[ 0 ][ i ];
               var[ 0 ][ i ] = (float) var[ 0 ][ i ];
               out[ 2 ][ i ] = outf[ i ];
               var[ 2 ][ i ] = varf[ i ];
            }
            if( !lanczos_same( "Test 18: single precision", order,
                               cases[ ic ].neighb, ndim, flags, out[ 2 ],
                               out[ 0 ], 0.0 ) ||
                !lanczos_same( "Test 18: variance, single precision", order,
                               cases[ ic ].neighb, ndim, flags, var[ 2 ],
                               var[ 0 ], 0.0 ) ) return;
         }
      }
   }
}

/* An output pixel at the centre of an input pixel has its value. */
static void test19( int *status ) {
   static double out[ NXL*NYL ];
   const double shift[ 2 ] = { 2.0, -3.0 };
   const int lbnd[ 2 ] = { 1, 1 }, ubnd[ 2 ] = { NXL, NYL };
   AstMapping *map;
   int order, ix, iy;

   if( *status != 0 ) return;
   lanczos_input();
   map = (AstMapping *) astShiftMap( 2, shift, " " );
   for( order = 2; order <= 10; order++ ) {
      const double params[ 2 ] = { 0.0, order };
      (void) astResampleD( map, 2, lbnd, ubnd, lz_in, NULL, AST__LANCZOS, NULL,
                           params, AST__USEBAD, 0.0, 100, LANCZOS_BAD, 2,
                           lbnd, ubnd, lbnd, ubnd, out, NULL );
      if( !astOK ) {
         fail( "Test 19: AST error with LANCZOS" );
         astClearStatus;
         return;
      }
      for( iy = 0; iy < NYL; iy++ ) {
         for( ix = 0; ix < NXL; ix++ ) {
            const int jx = ix - 2, jy = iy + 3;
            const double expect = ( jx < 0 || jy >= NYL ) ? LANCZOS_BAD :
                                  lz_in[ jy*NXL + jx ];
            if( out[ iy*NXL + ix ] != expect ) {
               char buf[ 128 ];
               snprintf( buf, sizeof( buf ), "Test 19: order %d, pixel "
                         "(%d,%d): got %.17g, expected %.17g", order, ix, iy,
                         out[ iy*NXL + ix ], expect );
               fail( buf );
               return;
            }
         }
      }
   }
}

/* ------------------------------------------------------------------ */
/* Tests 20 to 22: Flux conservation for pixels without a size, and     */
/*                 with a tolerance of zero                           */
/* ------------------------------------------------------------------ */
#define T20_N 400
#define T20_M 7

/* The gradient of the second half of the look-up table made by t20_map. */
#define T20_GRADIENT 1.5

/* A Mapping of T20_N by T20_M pixels, or of T20_N pixels if "ndim" is one.
   The first axis has a LutMap with a gradient of one up to pixel 100, of zero
   up to pixel 200, of one up to pixel 300, and of T20_GRADIENT beyond that.
   If "constant" is set, the coordinate on the second axis is always 5.
   Otherwise it is magnified by two. */
static AstMapping *t20_map( int ndim, int constant ) {
   const int perm[ 1 ] = { -1 };
   const double five[ 1 ] = { 5.0 };
   double lut[ T20_N ];
   AstMapping *map, *axis2;
   int i;
   lut[ 0 ] = 1.0;
   for( i = 1; i < T20_N; i++ ) {
      lut[ i ] = lut[ i - 1 ] + ( ( i < 100 ) ? 1.0 : ( i < 200 ) ? 0.0 :
                                  ( i < 300 ) ? 1.0 : T20_GRADIENT );
   }
   map = (AstMapping *) astLutMap( T20_N, lut, 1.0, 1.0, " " );
   if( ndim == 2 ) {
      if( constant ) {
         axis2 = (AstMapping *) astPermMap( 1, perm, 1, perm, five, " " );
      } else {
         axis2 = (AstMapping *) astZoomMap( 1, 2.0, " " );
      }
      map = (AstMapping *) astCmpMap( map, axis2, 0, " " );
   }
   return map;
}

/* Pixels that have no size because the Mapping gives several of them the same
   position, and a coordinate that is the same for the whole grid, which is
   ignored. */
static void test20( int *status ) {
   static double big[ T20_N*2*T20_M ], small[ T20_N*T20_M ];
   static double weights[ T20_N*2*T20_M ];
   const double tols[] = { 0.0, 0.1 };
   const int lbnd[ 2 ] = { 1, 1 }, usmall[ 2 ] = { T20_N, T20_M };
   const int ubig[ 2 ] = { T20_N, 2*T20_M };
   char buf[ 100 ];
   int i, icase, nfail0, nsize;
   int64_t nused;
   size_t j;

   if( *status != 0 ) return;

   for( icase = 0; icase < 3; icase++ ) {
      int ndim = ( icase == 0 ) ? 1 : 2;
      int npix = ( icase == 0 ) ? T20_N : T20_N*T20_M;
      double scale = ( icase == 1 ) ? 2.0 : 1.0;
      AstMapping *map = t20_map( ndim, icase == 2 );
      for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
         for( i = 0; i < T20_N*2*T20_M; i++ ) big[ i ] = 1.0;
         astInvert( map );
         (void) astResampleD( map, ndim, lbnd, ubig, big, NULL, AST__NEAREST,
                              NULL, NULL, AST__CONSERVEFLUX, tols[ j ], 500,
                              AST__BAD, ndim, lbnd, usmall, lbnd, usmall,
                              small, NULL );
         astInvert( map );
         snprintf( buf, sizeof( buf ), "Test 20: case %d, tol %g", icase,
                   tols[ j ] );
         if( !astOK ) {
            fail( buf );
            astClearStatus;
            continue;
         }

/* Do not look at the pixels at which the gradient changes. */
         nfail0 = nfail;
         nsize = 0;
         for( i = 0; i < npix && nfail == nfail0; i++ ) {
            int x = i % T20_N + 1;
            double area = ( x < 100 ) ? 1.0 : ( x < 200 ) ? 0.0 :
                          ( x < 300 ) ? 1.0 : T20_GRADIENT;
            if( area != 0.0 || x == 100 ) nsize++;
            if( x % 100 == 0 || small[ i ] == AST__BAD ) continue;
            if( area == 0.0 && small[ i ] != 0.0 ) {
               fail( buf );
               printf( "  pixel %d without a size is %g\n", x, small[ i ] );
            } else {
               check_close( buf, small[ i ], scale*area, 1.0E-9, i );
            }
         }

/* The input pixels without a size are not used. */
         for( i = 0; i < npix; i++ ) small[ i ] = 1.0;
         nused = 0;
         astRebinSeqD( map, 0.0, ndim, lbnd, usmall, small, NULL,
                       AST__NEAREST, NULL,
                       AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                       tols[ j ], 500, AST__BAD, ndim, lbnd, ubig, lbnd,
                       usmall, big, NULL, weights, &nused );
         if( !astOK ) {
            fail( buf );
            astClearStatus;
         } else if( nused > nsize || nused < nsize - 4*( npix/T20_N ) - 
                                             ( icase ? T20_M : 1 )*50 ) {
            fail( buf );
            printf( "  %d input pixels are used and %d have a size\n",
                    (int) nused, nsize );
         }
      }
   }
}

/* Mappings for which no pixel has a size. */
static void test21( int *status ) {
   static double in[ 45*140 ], out[ 45*140 ], weights[ 45*140 ];
   const double tols[] = { 0.0, 0.1 };
   const double sum[ 4 ] = { 1.0, 1.0, 0.0, 0.0 };
   const double same[ 4 ] = { 1.0, 1.0, 1.0, 1.0 };
   const double shift[ 2 ] = { 0.0, 5.0 };
   const double five[ 2 ] = { 5.0, 5.0 };
   const int perm[ 2 ] = { -1, -1 };
   const int lbnd[ 2 ] = { 1, 1 }, ubnd[ 2 ] = { 45, 140 };
   double lut[ 140 ];
   AstMapping *map;
   char buf[ 100 ];
   int i, nbad, size;
   int64_t nused;
   size_t j;

   if( *status != 0 ) return;

/* The two axes of an output pixel are on one line in the input array, so the
   size of the pixel is undefined. This is so for few and for many pixels. */
   for( i = 0; i < 45*140; i++ ) in[ i ] = 1.0;
   map = (AstMapping *) astCmpMap( astMatrixMap( 2, 2, 0, sum, " " ),
                                   astShiftMap( 2, shift, " " ), 1,
                                   "Invert=1" );
   for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
      for( size = 5; size <= 30; size += 25 ) {
         const int upper[ 2 ] = { size, size };
         for( i = 0; i < 45*140; i++ ) out[ i ] = 0.0;
         nbad = astResampleD( map, 2, lbnd, ubnd, in, NULL, AST__NEAREST,
                              NULL, NULL, AST__CONSERVEFLUX, tols[ j ], 500,
                              AST__BAD, 2, lbnd, upper, lbnd, upper, out,
                              NULL );
         snprintf( buf, sizeof( buf ), "Test 21: %d pixels, tol %g",
                   size*size, tols[ j ] );
         if( !astOK || nbad != size*size ) fail( buf );
         for( i = 0; i < size*size; i++ ) {
            if( out[ i ] != AST__BAD ) {
               fail( buf );
               printf( "  pixel %d is %g\n", i, out[ i ] );
               break;
            }
         }
         astClearStatus;
      }
   }

/* All input pixels have the same position in the output array. */
   for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
      map = (AstMapping *) astPermMap( 2, perm, 2, perm, five, " " );
      nused = 0;
      astRebinSeqD( map, 0.0, 2, lbnd, ubnd, in, NULL, AST__NEAREST, NULL,
                    AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                    tols[ j ], 500, AST__BAD, 2, lbnd, ubnd, lbnd, ubnd, out,
                    NULL, weights, &nused );
      if( astStatus != AST__CNFLX ) {
         fail( "Test 21: no error for a constant Mapping" );
      }
      astClearStatus;
   }

/* A non-linear Mapping for which the input pixels have no size, or have no
   position. There are more undefined positions than are transformed at once. */
   for( i = 0; i < 140; i++ ) {
      lut[ i ] = ( i < 50 ) ? 1.0 + i*i/50.0 : AST__BAD;
   }
   map = (AstMapping *) astCmpMap( astUnitMap( 1, " " ),
                              astLutMap( 140, lut, 1.0, 1.0, " " ), 0, " " );
   map = (AstMapping *) astCmpMap( map, astMatrixMap( 2, 2, 0, same, " " ),
                                   1, " " );
   for( j = 0; j < sizeof( tols )/sizeof( *tols ); j++ ) {
      nused = 0;
      astRebinSeqD( map, 0.0, 2, lbnd, ubnd, in, NULL, AST__NEAREST, NULL,
                    AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND,
                    tols[ j ], 500, AST__BAD, 2, lbnd, ubnd, lbnd, ubnd, out,
                    NULL, weights, &nused );
      if( astStatus != AST__CNFLX ) {
         snprintf( buf, sizeof( buf ), "Test 21: no error where some pixels "
                   "have no position, tol %g", tols[ j ] );
         fail( buf );
      }
      astClearStatus;
   }
}

/* A tolerance of zero means that there is no linear approximation, also if
   flux is to be conserved. The Mapping is that of test 13. The approximation
   to the whole range does not notice the irregularity. */
static void test22( int *status ) {
   double lut[ T13_N ], in[ T13_N ], out[ T13_N ], weights[ T13_N ];
   const int lbnd[ 1 ] = { 1 };
   const int ubnd[ 1 ] = { T13_N };
   AstMapping *map;
   int64_t nused = 0;
   int i;

   if( *status != 0 ) return;

   for( i = 0; i < T13_N; i++ ) {
      lut[ i ] = i + 1.0 + ( ( i >= 595 && i < 605 ) ? 5.0 : 0.0 );
      in[ i ] = i + 1.0;
   }
   map = (AstMapping *) astLutMap( T13_N, lut, 1.0, 1.0, " " );
   astInvert( map );
   (void) astResampleD( map, 1, lbnd, ubnd, in, NULL, AST__NEAREST, NULL, NULL,
                        AST__CONSERVEFLUX, 0.0, 2000, AST__BAD, 1, lbnd, ubnd,
                        lbnd, ubnd, out, NULL );
   if( !astOK || out[ 599 ] != 605.0 ) {
      fail( "Test 22: astResampleD: the irregularity was not found" );
   }
   astClearStatus;
   astInvert( map );
   for( i = 0; i < T13_N; i++ ) in[ i ] = 1.0;
   astRebinSeqD( map, 0.0, 1, lbnd, ubnd, in, NULL, AST__NEAREST, NULL,
                 AST__CONSERVEFLUX | AST__REBININIT | AST__REBINEND, 0.0,
                 2000, AST__BAD, 1, lbnd, ubnd, lbnd, ubnd, out, NULL,
                 weights, &nused );
   if( !astOK || out[ 597 ] == 1.0 ) {
      fail( "Test 22: astRebinSeqD: the irregularity was not found" );
   }
   astClearStatus;
}


int main( void ) {
   int status_value = 0;
   int *status = &status_value;

   astWatch( status );
   astBegin;

   test1( status );
   test2( status );
   test3( status );
   test4( status );
   test5( status );
   test6( status );
   test7( status );
   test8( status );
   test9( status );
   test10( status );
   test11( status );
   test12( status );
   test13( status );
   test14( status );
   test15( status );
   test16( status );
   test17( status );
   test18( status );
   test19( status );
   test20( status );
   test21( status );
   test22( status );

   astEnd;

   if( nfail > 0 ) {
      printf( "testresample: %d failure(s)\n", nfail );
      return 1;
   }
   if( *status != 0 ) {
      printf( "testresample: error status %d\n", *status );
      return 1;
   }
   return 0;
}
