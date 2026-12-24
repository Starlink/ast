#if !defined( BODYPOS_INCLUDED )  /* Include this file only once */
#define BODYPOS_INCLUDED
/*
*+
*  Name:
*     bodypos.h

*  Purpose:
*     Define the interface to the BodyPos module.

*  Description:
*     This module defines functions which describe the orientation of the
*     Sun, and the positions of observers relative to the Sun.
*
*     Note that this module is not a class implementation, although it
*     resembles one.

*  Functions Defined:
*     Public:
*        None.
*
*     Protected:
*        astBodyAxes
*           Get the matrix that rotates ICRS axes to axes fixed in a body.
*        astSunMeridian
*           Get the Carrington longitude of the meridian facing the Earth.
*        astSunOrient
*           Get the direction of the solar pole and the rotation of the Sun.
*        astSunToEarth
*           Get the vector from the Sun to the centre of the Earth.
*        astSunToGround
*           Get the vector from the Sun to an observer on the Earth.
*        astSunToObs
*           Get the vector from the Sun to a given Stonyhurst position.

*  Macros Defined:
*     Public:
*        None.
*
*     Protected:
*        AST__SUNRAD
*           The nominal radius of the Sun, in metres.

*  Copyright:
*     Copyright (C) 2026 Association of Universities for Research in
*     Astronomy (AURA).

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
*     TIMJ: Tim Jenness

*  History:
*     24-DEC-2026 (TIMJ):
*        Original version.
*-
*/

/* Macros. */
/* ======= */
#if defined(astCLASS)            /* Protected */

/* The nominal solar radius defined by IAU 2015 Resolution B3, in metres.
   This is the solar radius that the library uses. The public AST__SOLRAD in
   slamap.h is an older value that nothing in the library uses. */
#define AST__SUNRAD 6.957E8

#endif

/* Function prototypes. */
/* ==================== */
#if defined(astCLASS)            /* Protected */
double astSunMeridian_( double, double, int * );
void astBodyAxes_( double, double, double, double[ 9 ], int * );
void astSunOrient_( double, double *, double *, double *, int * );
void astSunToEarth_( double, double[ 3 ], int * );
void astSunToGround_( double, double, double, double, double[ 3 ], int * );
void astSunToObs_( double, double, double, double, double[ 3 ], int * );
#endif

/* Function interfaces. */
/* ==================== */
/* These wrap up the functions defined by this module. */

#if defined(astCLASS)            /* Protected */
#define astBodyAxes(ra,dec,w,mat) astBodyAxes_(ra,dec,w,mat,STATUS_PTR)
#define astSunMeridian(mjd,dist) astSunMeridian_(mjd,dist,STATUS_PTR)
#define astSunOrient(mjd,ra,dec,w) astSunOrient_(mjd,ra,dec,w,STATUS_PTR)
#define astSunToEarth(mjd,vec) astSunToEarth_(mjd,vec,STATUS_PTR)
#define astSunToGround(mjd,lon,lat,alt,vec) astSunToGround_(mjd,lon,lat,alt,vec,STATUS_PTR)
#define astSunToObs(mjd,lon,lat,dist,vec) astSunToObs_(mjd,lon,lat,dist,vec,STATUS_PTR)
#endif
#endif
