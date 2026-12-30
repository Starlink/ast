#if !defined( VLANCZOS_INCLUDED )   /* Include this file only once */
#define VLANCZOS_INCLUDED
/*
*+
*  Name:
*     vlanczos.h

*  Purpose:
*     Interface to the arithmetic of Lanczos interpolation in vlanczos.c.

*  Description:
*     These functions are for use within the AST library only. They
*     interpolate in a grid of one or two dimensions, at each point of a
*     block, with the kernel sinc(pi*x)*sinc(pi*x/a). The result for a point
*     does not depend on the others in the block, or on the processor or
*     the compiler if the processor has a fused multiply-add.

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

#include <stdint.h>

/* Constants. */
/* ========== */
/* The lowest and highest orders of the kernel. */
#define AST__VLANCZOS_MINORDER 2
#define AST__VLANCZOS_MAXORDER 10

/* The largest number of points in a block. */
#define AST__VLANCZOS_BLOCK 64

/* Type definitions. */
/* ================= */
/* What does not depend on the point. "order" is the order of the kernel, "a"
   above, and "neighb" is the number of pixels used on each side of a point,
   from one to "order". "ndim" is the number of dimensions of the input, one
   or two, "dim" has the number of pixels on each axis, and "lbnd" has the
   coordinate of the centre of the first. If "usebad" is non-zero, there may
   be bad values in the input. */
typedef struct AstVlanczos {
   int order;
   int neighb;
   int ndim;
   int usebad;
   int64_t dim[ 2 ];
   double lbnd[ 2 ];
} AstVlanczos;

/* Function prototypes. */
/* ==================== */
void astVlanczosSampleD( const AstVlanczos *, int, const double *,
                         const double *, const double *, const double *,
                         double, double *, double *, int * );
void astVlanczosSampleF( const AstVlanczos *, int, const double *,
                         const double *, const float *, const float *, float,
                         double *, double *, int * );

#endif
