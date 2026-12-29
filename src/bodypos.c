/*
*  Name:
*     bodypos.c

*  Purpose:
*     Describe the bodies of the solar system, and the observers of the Sun.

*  Description:
*     This file implements the BodyPos module, which describes the
*     orientation of the Sun, the positions of observers relative to the Sun,
*     and the shapes of the bodies of the solar system. All functions have
*     protected access.
*
*     The following conventions are used by all functions:
*
*     - All angles are in radians and all distances are in metres.
*     - All times are Modified Julian Dates in the TDB timescale.
*     - Cartesian vectors have ICRS axes. The X axis points towards RA=0,
*     Dec=0, the Y axis towards RA=90 degrees, Dec=0, and the Z axis towards
*     Dec=90 degrees.
*     - Positions of observers are vectors from the centre of the Sun to the
*     observer.
*     - Positions are geometric positions at the given time. They include no
*     correction for light travel time or aberration.
*
*     Longitudes on the Sun are measured on one of two systems. Both have the
*     same poles and increase in the direction in which the Sun rotates, which
*     is towards the west limb as seen from the Earth.
*
*     - Carrington longitudes are measured from a meridian that rotates with
*     the Sun at a fixed rate. The IAU 2015 rotation elements define it.
*     - Stonyhurst longitudes are measured from the meridian that faces the
*     Earth. This does not depend on the rotation of the Sun.
*
*     The functions keep no state, so they may be called from any thread.

*  Methods:
*     astBodyAxes: Get the matrix that rotates ICRS axes to axes fixed in a
*     body.
*     astBodyByCode: Find a body from its FITS code.
*     astBodyByName: Find a body from its name.
*     astSunFromObs: Get the Stonyhurst position of an observer from the vector
*     from the Sun.
*     astSunMeridian: Get the Carrington longitude of the meridian facing the
*     Earth.
*     astSunOrient: Get the direction of the solar pole and the rotation of
*     the Sun.
*     astSunToEarth: Get the vector from the Sun to the centre of the Earth.
*     astSunToGround: Get the vector from the Sun to an observer on the
*     Earth.
*     astSunToObs: Get the vector from the Sun to a given Stonyhurst position.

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
*     24-DEC-2026 (TIMJ):
*        Added astBodyByName and astBodyByCode.
*     28-DEC-2026 (TIMJ):
*        Added astSunFromObs.
*/

/* Module Macros. */
/* ============== */
/* Define the astCLASS macro (even although this is not a class
   implementation) to obtain access to the protected error handling and
   timescale functions. */
#define astCLASS

/* Include files. */
/* ============== */
/* Interface definitions. */
/* ---------------------- */
#include "error.h"               /* Error reporting facilities */
#include "memory.h"              /* Memory and string facilities */
#include "pointset.h"            /* Definition of AST__BAD */
#include "timemap.h"             /* Leap seconds */
#include "pal.h"                 /* SLALIB interface */
#include "erfa.h"                /* ERFA functions */
#include "erfam.h"               /* ERFA constants */
#include "bodypos.h"             /* Interface definition for this module */

/* C header files. */
/* --------------- */
#include <ctype.h>
#include <math.h>
#include <string.h>

/* Module Variables. */
/* ================= */

/* The FITS code that is shared by the moons of all the planets except the
   Earth. */
#define MOON_CODE "ST"

/* Entries in the table below. The radii of a planet are in km. */
#define PLANET(name,code,a,c,west) { name, code, 1.0E3*(a), 1.0E3*(c), west }
#define MOON(name,west) { name, MOON_CODE, AST__BAD, AST__BAD, west }

/* The shapes and the longitude conventions of the bodies. The radii are those
   that are recommended by the IAU Working Group on Cartographic Coordinates
   and Rotational Elements in its report for 2015 (Archinal et al. 2018,
   Celestial Mechanics and Dynamical Astronomy 130, 22), tables 4 and 5. For
   Mercury they are those of the sphere that the report recommends for maps.

   Planetographic longitudes increase in the direction opposite to that of the
   rotation of the body, with three exceptions in the same report: the Sun, the
   Earth and the Moon. So they increase westwards for a body whose rotation is
   direct, and eastwards for one whose rotation is retrograde. The rule is not
   used for dwarf planets, which include Charon here. */
static const AstBodyInfo bodies[] = {
   { "Sun", "CR", AST__SUNRAD, AST__SUNRAD, 0 },
   PLANET( "Mercury", "ME", 2439.4, 2439.4, 1 ),
   PLANET( "Venus", "VE", 6051.8, 6051.8, 0 ),
   PLANET( "Earth", "EA", 6378.1366, 6356.7519, 0 ),
   PLANET( "Moon", "SE", 1737.4, 1737.4, 0 ),
   PLANET( "Mars", "MA", 3396.19, 3376.20, 1 ),
   PLANET( "Jupiter", "JU", 71492.0, 66854.0, 1 ),
   PLANET( "Saturn", "SA", 60268.0, 54364.0, 1 ),
   PLANET( "Uranus", "UR", 25559.0, 24973.0, 0 ),
   PLANET( "Neptune", "NE", 24764.0, 24341.0, 1 ),

/* Mars. */
   MOON( "Phobos", 1 ), MOON( "Deimos", 1 ),

/* Jupiter. */
   MOON( "Metis", 1 ), MOON( "Adrastea", 1 ), MOON( "Amalthea", 1 ),
   MOON( "Thebe", 1 ), MOON( "Io", 1 ), MOON( "Europa", 1 ),
   MOON( "Ganymede", 1 ), MOON( "Callisto", 1 ),

/* Saturn. */
   MOON( "Pan", 1 ), MOON( "Atlas", 1 ), MOON( "Prometheus", 1 ),
   MOON( "Pandora", 1 ), MOON( "Epimetheus", 1 ), MOON( "Janus", 1 ),
   MOON( "Mimas", 1 ), MOON( "Enceladus", 1 ), MOON( "Tethys", 1 ),
   MOON( "Telesto", 1 ), MOON( "Calypso", 1 ), MOON( "Dione", 1 ),
   MOON( "Helene", 1 ), MOON( "Rhea", 1 ), MOON( "Titan", 1 ),
   MOON( "Iapetus", 1 ), MOON( "Phoebe", 1 ),

/* Uranus. */
   MOON( "Cordelia", 0 ), MOON( "Ophelia", 0 ), MOON( "Bianca", 0 ),
   MOON( "Cressida", 0 ), MOON( "Desdemona", 0 ), MOON( "Juliet", 0 ),
   MOON( "Portia", 0 ), MOON( "Rosalind", 0 ), MOON( "Belinda", 0 ),
   MOON( "Puck", 0 ), MOON( "Miranda", 0 ), MOON( "Ariel", 0 ),
   MOON( "Umbriel", 0 ), MOON( "Titania", 0 ), MOON( "Oberon", 0 ),

/* Neptune. */
   MOON( "Naiad", 1 ), MOON( "Thalassa", 1 ), MOON( "Despina", 1 ),
   MOON( "Galatea", 1 ), MOON( "Larissa", 1 ), MOON( "Proteus", 1 ),
   MOON( "Triton", 0 ),

/* Pluto. */
   MOON( "Charon", 0 )
};
#define NBODY ( (int)( sizeof( bodies )/sizeof( bodies[ 0 ] ) ) )

/* Prototypes for Private Functions. */
/* ================================= */
static double AxesLon( const double[ 9 ], const double[ 3 ], int * );

/* Function implementations. */
/* ========================= */
static double AxesLon( const double mat[ 9 ], const double vec[ 3 ],
                       int *status ) {
/*
*  Name:
*     AxesLon

*  Purpose:
*     Get the longitude of a vector within a rotated set of axes.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodypos.h"
*     double AxesLon( const double mat[ 9 ], const double vec[ 3 ],
*                     int *status )

*  Description:
*     This function rotates a vector from ICRS axes to the axes described by
*     a matrix, and returns its longitude there.

*  Parameters:
*     mat
*        The matrix that rotates ICRS axes to the required axes, stored by
*        rows, as returned by astBodyAxes.
*     vec
*        The vector, on ICRS axes. It can have any length except zero.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The longitude, in radians, in the range -PI to PI. It is measured from
*     the X axis of the rotated axes towards their Y axis.

*  Notes:
*     -  A value of AST__BAD will be returned if this function is invoked
*     with the global error status set.
*/

/* Local Variables: */
   double x;                     /* Component along the rotated X axis */
   double y;                     /* Component along the rotated Y axis */

/* Check the global error status. */
   if ( !astOK ) return AST__BAD;

/* The first two rows of the matrix are the rotated X and Y axes. */
   x = mat[ 0 ]*vec[ 0 ] + mat[ 1 ]*vec[ 1 ] + mat[ 2 ]*vec[ 2 ];
   y = mat[ 3 ]*vec[ 0 ] + mat[ 4 ]*vec[ 1 ] + mat[ 5 ]*vec[ 2 ];
   return atan2( y, x );
}

void astBodyAxes_( double ra, double dec, double w, double mat[ 9 ],
                   int *status ) {
/*
*+
*  Name:
*     astBodyAxes

*  Purpose:
*     Get the matrix that rotates ICRS axes to axes fixed in a body.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astBodyAxes( double ra, double dec, double w, double mat[ 9 ] )

*  Description:
*     This function returns the matrix that rotates a vector from ICRS axes
*     to axes fixed in the Sun or a planet, given the orientation of the
*     body in the form used by the IAU Working Group on Cartographic
*     Coordinates and Rotational Elements.
*
*     The Z axis of the body points to its north pole, the X axis to the
*     point at which its prime meridian crosses its equator, and the Y axis
*     completes a right-handed set. So the longitude of a vector on the new
*     axes increases eastwards on the body.

*  Parameters:
*     ra
*        The ICRS right ascension of the north pole of the body, in radians.
*     dec
*        The ICRS declination of the north pole of the body, in radians.
*     w
*        The angle, in radians, from the ascending node of the equator of the
*        body on the ICRS equator to the prime meridian. It is measured
*        eastwards along the equator of the body. The node is at a right
*        ascension of "ra" plus 90 degrees.
*     mat
*        Array in which to return the elements of the matrix, by rows. The
*        rows are unit vectors along the X, Y and Z axes of the body, given
*        on ICRS axes. The matrix is orthogonal, so its transpose rotates
*        the axes of the body to ICRS axes.

*  Notes:
*     -  AST__BAD will be returned for all elements of the matrix if any
*     of the angles is AST__BAD, or if this function is invoked with the
*     global error status set.
*-
*/

/* Local Variables: */
   double cosw;                  /* Cosine of "w" */
   double east[ 3 ];             /* Point on equator 90 degrees from node */
   double node[ 3 ];             /* Ascending node of the equator */
   double pole[ 3 ];             /* North pole */
   double sinw;                  /* Sine of "w" */
   int i;                        /* Loop count */

/* Initialise. */
   for ( i = 0; i < 9; i++ ) mat[ i ] = AST__BAD;

/* Check the global error status, and the supplied values. */
   if ( !astOK || ra == AST__BAD || dec == AST__BAD || w == AST__BAD ) return;

/* Get unit vectors towards the north pole, the ascending node, and the
   point on the equator of the body that is 90 degrees east of the node. */
   palDcs2c( ra, dec, pole );
   palDcs2c( ra + 0.5*ERFA_DPI, 0.0, node );
   palDvxv( pole, node, east );

/* Rotate the last two about the pole to put the first on the prime
   meridian. */
   cosw = cos( w );
   sinw = sin( w );
   for ( i = 0; i < 3; i++ ) {
      mat[ i ] = cosw*node[ i ] + sinw*east[ i ];
      mat[ i + 3 ] = cosw*east[ i ] - sinw*node[ i ];
      mat[ i + 6 ] = pole[ i ];
   }
}

const AstBodyInfo *astBodyByCode_( const char *code, int *status ) {
/*
*+
*  Name:
*     astBodyByCode

*  Purpose:
*     Find a body from its FITS code.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     const AstBodyInfo *astBodyByCode( const char *code )

*  Description:
*     This function finds the body that has a given two letter code. These
*     are the codes that FITS headers use in the names of axes. The code "ST"
*     is shared by many moons, so it matches none of them.

*  Parameters:
*     code
*        The code. Case, and any surrounding white space, are ignored.

*  Returned Value:
*     Pointer to a static structure that describes the body, or NULL (without
*     error) if there is none with this code.

*  Notes:
*     -  The Sun has a different code for each of its systems. This function
*     finds it from the code for Carrington coordinates only.
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set.
*-
*/

/* Local Variables: */
   int i;                        /* Index of body */

/* Check the global error status. */
   if ( !astOK || !code ) return NULL;

/* astChrMatch ignores trailing white space, but not leading white space. */
   while( isspace( (unsigned char) *code ) ) code++;

   for( i = 0; i < NBODY; i++ ) {
      if( strcmp( bodies[ i ].code, MOON_CODE ) &&
          astChrMatch( bodies[ i ].code, code ) ) return bodies + i;
   }
   return NULL;
}

const AstBodyInfo *astBodyByName_( const char *name, int *status ) {
/*
*+
*  Name:
*     astBodyByName

*  Purpose:
*     Find a body from its name.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     const AstBodyInfo *astBodyByName( const char *name )

*  Description:
*     This function finds the body that has a given English name. The bodies
*     are the Sun, the planets, and those of their moons for which the IAU has
*     defined longitudes.

*  Parameters:
*     name
*        The name. Case, and any surrounding white space, are ignored.

*  Returned Value:
*     Pointer to a static structure that describes the body, or NULL (without
*     error) if there is none with this name.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set.
*-
*/

/* Local Variables: */
   int i;                        /* Index of body */

/* Check the global error status. */
   if ( !astOK || !name ) return NULL;

/* astChrMatch ignores trailing white space, but not leading white space. */
   while( isspace( (unsigned char) *name ) ) name++;

   for( i = 0; i < NBODY; i++ ) {
      if( astChrMatch( bodies[ i ].name, name ) ) return bodies + i;
   }
   return NULL;
}

void astSunFromObs_( double mjd, const double vec[ 3 ], double *lon,
                     double *lat, double *dist, int *status ) {
/*
*+
*  Name:
*     astSunFromObs

*  Purpose:
*     Get the Stonyhurst position of an observer from the vector from the Sun.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astSunFromObs( double mjd, const double vec[ 3 ], double *lon,
*                         double *lat, double *dist )

*  Description:
*     This function returns the position of an observer at a given time in
*     Stonyhurst heliographic coordinates, given the vector from the centre of
*     the Sun to the observer on ICRS axes. It is the inverse of astSunToObs.

*  Parameters:
*     mjd
*        The time, as a TDB Modified Julian Date.
*     vec
*        The vector, in metres.
*     lon
*        Pointer to a double in which to return the Stonyhurst longitude of
*        the observer, in radians, in the range -PI to PI.
*     lat
*        Pointer to a double in which to return the heliographic latitude of
*        the observer, in radians.
*     dist
*        Pointer to a double in which to return the distance from the centre
*        of the Sun to the observer, in metres.

*  Notes:
*     -  AST__BAD will be returned for all three values if any of the
*     arguments is AST__BAD, or if this function is invoked with the global
*     error status set.
*-
*/

/* Local Variables: */
   double dec;                   /* Declination of the solar pole */
   double earth[ 3 ];            /* Vector from the Sun to the Earth */
   double mat[ 9 ];              /* ICRS to solar axes matrix */
   double ra;                    /* Right ascension of the solar pole */
   double w;                     /* Rotation angle of the Sun */
   double z;                     /* Component along the solar pole */

/* Initialise. */
   *lon = AST__BAD;
   *lat = AST__BAD;
   *dist = AST__BAD;

/* Check the global error status, and the supplied values. */
   if ( !astOK || mjd == AST__BAD || vec[ 0 ] == AST__BAD ||
        vec[ 1 ] == AST__BAD || vec[ 2 ] == AST__BAD ) return;

/* Get axes with Z along the solar pole. As in astSunToObs, the X axis can be
   at any longitude. */
   astSunOrient( mjd, &ra, &dec, &w );
   astBodyAxes( ra, dec, 0.0, mat );
   astSunToEarth( mjd, earth );

/* The longitude is the angle around the pole from the Earth to the
   observer. */
   *lon = palDrange( AxesLon( mat, vec, status ) -
                     AxesLon( mat, earth, status ) );
   *dist = sqrt( vec[ 0 ]*vec[ 0 ] + vec[ 1 ]*vec[ 1 ] + vec[ 2 ]*vec[ 2 ] );
   z = mat[ 6 ]*vec[ 0 ] + mat[ 7 ]*vec[ 1 ] + mat[ 8 ]*vec[ 2 ];
   *lat = atan2( z, hypot( mat[ 0 ]*vec[ 0 ] + mat[ 1 ]*vec[ 1 ] + mat[ 2 ]*vec[ 2 ],
                           mat[ 3 ]*vec[ 0 ] + mat[ 4 ]*vec[ 1 ] + mat[ 5 ]*vec[ 2 ] ) );
}

double astSunMeridian_( double mjd, double dist, int *status ) {
/*
*+
*  Name:
*     astSunMeridian

*  Purpose:
*     Get the Carrington longitude of the meridian facing the Earth.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     double astSunMeridian( double mjd, double dist )

*  Description:
*     This function returns the Carrington longitude of the meridian of the
*     Sun that faces the centre of the Earth, as recorded by an observer who
*     receives light from the surface of the Sun at the given time. It is the
*     difference between the Carrington and the Stonyhurst longitude of any
*     point that the observer sees.
*
*     The Sun rotates while the light travels to the observer, so the
*     rotation is evaluated at the time when the light left the surface. The
*     direction to the Earth is evaluated at the given time.

*  Parameters:
*     mjd
*        The time at which the light reaches the observer, as a TDB Modified
*        Julian Date.
*     dist
*        The distance from the centre of the Sun to the observer, in metres.
*        The observer need not be at the Earth.

*  Returned Value:
*     The Carrington longitude, in radians, in the range 0 to 2*PI.

*  Notes:
*     -  The light is taken to travel from the point of the Sun nearest to the
*     observer, at a distance of AST__SUNRAD from the centre of the Sun. Light
*     from the limb takes up to 2.3 seconds longer, in which the Sun rotates
*     by 1.4 arcseconds of longitude. This is less than 0.01 arcseconds as
*     seen from the Earth.
*     -  A value of AST__BAD will be returned if either argument is AST__BAD,
*     or if this function is invoked with the global error status set.
*-
*/

/* Local Variables: */
   double dec;                   /* Declination of the solar pole */
   double delay;                 /* Light travel time (days) */
   double earth[ 3 ];            /* Vector from the Sun to the Earth */
   double mat[ 9 ];              /* ICRS to Carrington matrix */
   double ra;                    /* Right ascension of the solar pole */
   double w;                     /* Rotation angle of the Sun */

/* Check the global error status, and the supplied values. */
   if ( !astOK || mjd == AST__BAD || dist == AST__BAD ) return AST__BAD;

/* Get axes fixed in the Sun at the time when the light left its surface. */
   delay = ( dist - AST__SUNRAD )/ERFA_CMPS/ERFA_DAYSEC;
   astSunOrient( mjd - delay, &ra, &dec, &w );
   astBodyAxes( ra, dec, w, mat );

/* Return the longitude of the Earth within these axes. */
   astSunToEarth( mjd, earth );
   return palDranrm( AxesLon( mat, earth, status ) );
}

void astSunOrient_( double mjd, double *ra, double *dec, double *w,
                    int *status ) {
/*
*+
*  Name:
*     astSunOrient

*  Purpose:
*     Get the direction of the solar pole and the rotation of the Sun.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astSunOrient( double mjd, double *ra, double *dec, double *w )

*  Description:
*     This function returns the orientation of the Sun at a given time, as
*     defined by the IAU Working Group on Cartographic Coordinates and
*     Rotational Elements in its 2015 report (Archinal et al. 2018, Celestial
*     Mechanics and Dynamical Astronomy 130, 22). The returned values can be
*     passed to astBodyAxes, and longitudes on the resulting axes are
*     Carrington longitudes.

*  Parameters:
*     mjd
*        The time at the Sun, as a TDB Modified Julian Date. For light seen
*        by a distant observer, this is the time at which the light left the
*        Sun.
*     ra
*        Address at which to return the ICRS right ascension of the north
*        pole of the Sun, in radians. It is the same at all times.
*     dec
*        Address at which to return the ICRS declination of the north pole of
*        the Sun, in radians. It is the same at all times.
*     w
*        Address at which to return the angle from the ascending node of the
*        solar equator on the ICRS equator to the Carrington prime meridian,
*        in radians, in the range 0 to 2*PI. It increases with time.

*  Notes:
*     -  AST__BAD will be returned for all three values if "mjd" is AST__BAD,
*     or if this function is invoked with the global error status set.
*-
*/

/* Initialise. */
   *ra = AST__BAD;
   *dec = AST__BAD;
   *w = AST__BAD;

/* Check the global error status, and the supplied time. */
   if ( !astOK || mjd == AST__BAD ) return;

/* The published values are in degrees, with time measured in days of TDB
   from J2000.0. SolarPole in slamap.c holds the same IAU 2015 pole, in
   ecliptic coordinates. */
   *ra = 286.13*ERFA_DD2R;
   *dec = 63.87*ERFA_DD2R;
   *w = palDranrm( ( 84.176 + 14.1844*( mjd - ERFA_DJM00 ) )*ERFA_DD2R );
}

void astSunToEarth_( double mjd, double vec[ 3 ], int *status ) {
/*
*+
*  Name:
*     astSunToEarth

*  Purpose:
*     Get the vector from the Sun to the centre of the Earth.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astSunToEarth( double mjd, double vec[ 3 ] )

*  Description:
*     This function returns the vector from the centre of the Sun to the
*     centre of the Earth at a given time, on ICRS axes.

*  Parameters:
*     mjd
*        The time, as a TDB Modified Julian Date.
*     vec
*        Array in which to return the vector, in metres.

*  Notes:
*     -  The position comes from the ERFA function eraEpv00, which evaluates a
*     simplified form of the VSOP2000 planetary theory. Between 1900 and 2100
*     it is within 11.2 km of the JPL DE405 ephemeris, which is 0.015
*     arcseconds as seen from the Sun. The error is about twice as large in
*     1800 and 2200.
*     -  AST__BAD will be returned for all elements of the vector if "mjd" is
*     AST__BAD, or if this function is invoked with the global error status
*     set.
*-
*/

/* Local Variables: */
   double pvb[ 2 ][ 3 ];         /* Barycentric position and velocity */
   double pvh[ 2 ][ 3 ];         /* Heliocentric position and velocity */
   int i;                        /* Loop count */

/* Initialise. */
   for ( i = 0; i < 3; i++ ) vec[ i ] = AST__BAD;

/* Check the global error status, and the supplied time. */
   if ( !astOK || mjd == AST__BAD ) return;

/* Get the heliocentric position in astronomical units, and convert it to
   metres. The returned status only warns of a date outside the range 1900
   to 2100, so it is ignored. */
   (void) eraEpv00( ERFA_DJM0, mjd, pvh, pvb );
   for ( i = 0; i < 3; i++ ) vec[ i ] = pvh[ 0 ][ i ]*ERFA_DAU;
}

void astSunToGround_( double mjd, double lon, double lat, double alt,
                      double vec[ 3 ], int *status ) {
/*
*+
*  Name:
*     astSunToGround

*  Purpose:
*     Get the vector from the Sun to an observer on the Earth.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astSunToGround( double mjd, double lon, double lat, double alt,
*                          double vec[ 3 ] )

*  Description:
*     This function returns the vector from the centre of the Sun to an
*     observer at a fixed position on the Earth at a given time, on ICRS
*     axes. It is the sum of the vector returned by astSunToEarth and the
*     vector from the centre of the Earth to the observer.

*  Parameters:
*     mjd
*        The time, as a TDB Modified Julian Date.
*     lon
*        The geodetic longitude of the observer, in radians, positive to the
*        east.
*     lat
*        The geodetic latitude of the observer, in radians.
*     alt
*        The height of the observer above the reference ellipsoid, in metres.
*     vec
*        Array in which to return the vector, in metres.

*  Notes:
*     -  The reference ellipsoid is WGS84. FitsChan uses the same ellipsoid to
*     find the longitude, latitude and height of an observer from the
*     OBSGEO-X/Y/Z keywords. The ObsLat and ObsAlt attributes of a Frame are
*     documented as relative to the IAU 1976 ellipsoid, a difference of about
*     3 metres.
*     -  The orientation of the Earth comes from the ERFA function eraC2t06a,
*     which uses the IAU 2006/2000A precession and nutation models.
*     -  UT1 is taken to be equal to UTC. From 1972 until the last leap second
*     known to astDat they differ by up to 0.9 seconds, in which the rotation
*     of the Earth moves the observer by up to 420 metres. At other dates the
*     difference may be several seconds, each of which is worth up to 465
*     metres.
*     -  Polar motion is taken to be zero, which moves the observer by up to
*     20 metres.
*     -  TDB is used in place of TT. They differ by less than 2 milliseconds,
*     in which the observer moves by less than a metre.
*     -  Seen from the Sun, 700 metres on the Earth is 0.001 arcseconds. So
*     between about 1850 and 2045 these approximations matter less than the
*     error in the position of the Earth (see astSunToEarth). Outside 1960
*     to the last leap second known to astDat, UTC is extrapolated, and the
*     estimated error in UT1 grows to the order of a minute by 1800 and by
*     the second half of this century. This is up to 30 km, or a few
*     hundredths of an arcsecond seen from the Sun.
*     -  AST__BAD will be returned for all elements of the vector if any of
*     the arguments is AST__BAD, or if this function is invoked with the
*     global error status set.
*-
*/

/* Local Variables: */
   double c2t[ 3 ][ 3 ];         /* Celestial to terrestrial matrix */
   double earth[ 3 ];            /* Vector from the Sun to the Earth */
   double geo[ 3 ];              /* Geocentric position, terrestrial axes */
   double obs[ 3 ];              /* Geocentric position, ICRS axes */
   double tai;                   /* Supplied time as a TAI MJD */
   double utc;                   /* Supplied time as a UTC MJD */
   int i;                        /* Loop count */

/* Initialise. */
   for ( i = 0; i < 3; i++ ) vec[ i ] = AST__BAD;

/* Check the global error status, and the supplied values. */
   if ( !astOK || mjd == AST__BAD || lon == AST__BAD || lat == AST__BAD ||
        alt == AST__BAD ) return;

/* Get the position of the observer relative to the centre of the Earth, on
   axes that rotate with the Earth. This cannot fail with the WGS84
   ellipsoid. A latitude that is not a number is not rejected, but passes
   through to the result. */
   if ( eraGd2gc( ERFA_WGS84, lon, lat, alt, geo ) ) return;

/* Get the time as TAI, and then as UTC. */
   tai = mjd - ERFA_TTMTAI/ERFA_DAYSEC;
   utc = tai + astDat( tai, 0 )/ERFA_DAYSEC;

/* Rotate the position of the observer on to ICRS axes, using the transpose
   of the celestial to terrestrial matrix. */
   eraC2t06a( ERFA_DJM0, mjd, ERFA_DJM0, utc, 0.0, 0.0, c2t );
   palDimxv( c2t, geo, obs );

/* Add on the position of the Earth. */
   astSunToEarth( mjd, earth );
   for ( i = 0; i < 3; i++ ) vec[ i ] = earth[ i ] + obs[ i ];
}

void astSunToObs_( double mjd, double lon, double lat, double dist,
                   double vec[ 3 ], int *status ) {
/*
*+
*  Name:
*     astSunToObs

*  Purpose:
*     Get the vector from the Sun to a given Stonyhurst position.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodypos.h"
*     void astSunToObs( double mjd, double lon, double lat, double dist,
*                       double vec[ 3 ] )

*  Description:
*     This function returns the vector from the centre of the Sun to an
*     observer at a given time, on ICRS axes, given the position of the
*     observer in Stonyhurst heliographic coordinates. The observer can be
*     anywhere, such as on a spacecraft far from the Earth.
*
*     The meridian of zero longitude faces the centre of the Earth, as given
*     by astSunToEarth, at the same time.

*  Parameters:
*     mjd
*        The time, as a TDB Modified Julian Date.
*     lon
*        The Stonyhurst longitude of the observer, in radians. It is positive
*        on the side of the Sun-Earth line towards the west limb of the Sun
*        as seen from the Earth.
*     lat
*        The heliographic latitude of the observer, in radians.
*     dist
*        The distance from the centre of the Sun to the observer, in metres.
*     vec
*        Array in which to return the vector, in metres.

*  Notes:
*     -  The only approximation is in the direction to the Earth, which defines
*     the zero of longitude (see astSunToEarth).
*     -  AST__BAD will be returned for all elements of the vector if any of
*     the arguments is AST__BAD, or if this function is invoked with the
*     global error status set.
*-
*/

/* Local Variables: */
   double body[ 3 ];             /* Unit vector to observer, solar axes */
   double dec;                   /* Declination of the solar pole */
   double earth[ 3 ];            /* Vector from the Sun to the Earth */
   double earthlon;              /* Longitude of Earth on the solar axes */
   double mat[ 9 ];              /* ICRS to solar axes matrix */
   double ra;                    /* Right ascension of the solar pole */
   double w;                     /* Rotation angle of the Sun */
   int i;                        /* Loop count */

/* Initialise. */
   for ( i = 0; i < 3; i++ ) vec[ i ] = AST__BAD;

/* Check the global error status, and the supplied values. */
   if ( !astOK || mjd == AST__BAD || lon == AST__BAD || lat == AST__BAD ||
        dist == AST__BAD ) return;

/* Get axes with Z along the solar pole. Stonyhurst longitude does not depend
   on the rotation of the Sun, so the X axis can be at any longitude. Leave
   it at the ascending node of the solar equator. */
   astSunOrient( mjd, &ra, &dec, &w );
   astBodyAxes( ra, dec, 0.0, mat );

/* Find the longitude of the Earth on these axes, and so get the direction
   of the observer. */
   astSunToEarth( mjd, earth );
   earthlon = AxesLon( mat, earth, status );
   palDcs2c( earthlon + lon, lat, body );

/* Rotate it on to ICRS axes, using the transpose of the matrix, and scale it
   by the distance. */
   for ( i = 0; i < 3; i++ ) {
      vec[ i ] = dist*( mat[ i ]*body[ 0 ] + mat[ i + 3 ]*body[ 1 ] +
                        mat[ i + 6 ]*body[ 2 ] );
   }
}
