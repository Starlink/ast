/*
*class++
*  Name:
*     BodyFrame

*  Purpose:
*     Description of positions on the surface of the Sun.

*  Constructor Function:
c     astBodyFrame
f     AST_BODYFRAME

*  Description:
*     A BodyFrame is a specialised form of SkyFrame which describes
*     positions on the surface of a body in the solar system, rather than
*     directions on the sky. The only body that is currently supported is
*     the Sun.
*
*     A position is given by a longitude and a latitude, in radians, much as
*     a place on the Earth is. The first axis is the longitude, unless the
*     axes have been permuted. Latitude is zero on the equator of the body
*     and is positive to the north. Longitude increases in the direction in
*     which the surface is carried by the rotation of the Sun. When the Sun is
*     seen from the Earth with its north pole at the top, this is from left to
*     right.
*
*     The System attribute selects the meridian from which longitudes are
*     measured:
*
*     - "FIXED", or "CARRINGTON": The meridian rotates with the Sun, so that
*     a feature on the surface, such as a sunspot, keeps nearly the same
*     longitude from day to day. These are known as Carrington longitudes,
*     and are used for maps of the whole Sun. They are normally given in the
*     range zero to 360 degrees.
*
*     - "STONYHURST": The meridian is the one that faces the Earth, so that
*     longitude gives the position of a feature on the side of the Sun that
*     can be seen from the Earth. The longitude of a feature increases by
*     about 13.2 degrees a day. These are known as Stonyhurst longitudes.
*     They are normally given in the range -180 to 180 degrees.
*
*     The two systems have the same latitudes. Conversion between them needs
*     the date of the observation, in the TDB timescale, which is given by
*     the Epoch attribute. This is the date on which the light from the Sun
*     reached the observer. The light left the Sun earlier, by a time that
*     depends on the distance of the observer, so conversion also uses the
*     position of the observer. This is given by the same attributes as for a
*     SkyFrame (see attribute SunObsDist), and is the centre of the Earth by
*     default.
*
*     If the System is changed, any values that have been set for the Title,
*     and for the Label and Symbol of each axis, are cleared, since they may
*     not describe the new system. So the System should be set before these
*     attributes. For instance, "System=STONYHURST,Title=My map" sets both
*     attributes, but "Title=My map,System=STONYHURST" sets only the System.
*
*     All the facilities of a SkyFrame that depend only on the geometry of a
*     sphere can be used with a BodyFrame. For instance, the distance between
*     two positions is measured along a great circle, as an angle at the
*     centre of the body, and Regions can be defined within a BodyFrame. The
*     inside of a Polygon is found from the order of its vertices in the same
*     way as in a SkyFrame, so the vertices should go clockwise around it when
*     the body is seen from the outside. Offset coordinates (see attribute
*     SkyRefIs) are not supported.
*
*     A BodyFrame and a SkyFrame describe different things, even though the
*     BodyFrame class inherits from the SkyFrame class. The Mapping between
c     them, which is found by astConvert or astFindFrame,
f     them, which is found by AST_CONVERT or AST_FINDFRAME,
*     gives the position of the feature that is seen in a given direction,
*     or the direction in which a given feature is seen. It is available for a
*     SkyFrame with any System except "Unknown". It gives the value AST__BAD
*     for a direction that is not towards the disc of the Sun, and for a
*     position on the far side, which the observer cannot see.
*
*     This Mapping depends on the date of the observation, on the position of
*     the observer and on the radius of the Sun (see attribute SunRadius). The
*     values set in the SkyFrame are the ones that decide which point on the
*     Sun is seen in a given direction. The date and the position of the
*     observer that are set in the BodyFrame have a different purpose. They
*     decide the date for which the Stonyhurst longitude of that point is
*     wanted, so they have no effect on Carrington longitudes, unless the
*     AlignSystem attribute of the BodyFrame has been set to "STONYHURST". Any
*     of the three that is set in only one of the two Frames is used for both
*     purposes.
*
c     The Frames in a FrameSet returned by astConvert are copies of those
f     The Frames in a FrameSet returned by AST_CONVERT are copies of those
*     supplied, so a BodyFrame that has no date or observer of its own still
*     has none, even though the Mapping used those of the SkyFrame. If it is
*     then added to another FrameSet, any later change to its System uses the
*     default date and observer, and so gives the wrong longitude. To avoid
*     this, set the date and the observer in the BodyFrame first, or use it as
c     the template for astFindFrame and add the Frame which that finds instead.
f     the template for AST_FINDFRAME and add the Frame which that finds instead.
*     The Frame found has the values that were used.

*  Inheritance:
*     The BodyFrame class inherits from the SkyFrame class.

*  Attributes:
*     In addition to those attributes common to all SkyFrames, every
*     BodyFrame also has the following attributes:
*
*     - Body: The body whose surface is described.

*  Functions:
c     The BodyFrame class does not define any new functions beyond those
f     The BodyFrame class does not define any new routines beyond those
*     which are applicable to all SkyFrames.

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
*        Match, SubFrame: convert between directions on the sky, described by
*        a SkyFrame, and positions on the surface of a body. Added
*        astBodyVersusSky.
*     24-DEC-2026 (TIMJ):
*        SetAttrib, ClearAttrib: a new System clears the Title, Label and
*        Symbol attributes, which may have been read from a FITS header.
*class--

*  Implementation Notes:
*     Every conversion between two BodyFrames goes through the "FIXED"
*     system. The ToFixed function returns the Mapping from the coordinates
*     of a BodyFrame to that system, and a conversion is one of these Mappings
*     followed by the inverse of another. A new system needs only a new case
*     in that function.
*
*     Every conversion between a SkyFrame and a BodyFrame goes through
*     astrometric ICRS directions and then the "FIXED" system. The FromSky
*     function returns the Mapping between these two. It and the Meridian and
*     ObsDistance functions are the only ones that use the ephemeris of a
*     particular body.
*/

/* Module Macros. */
/* ============== */
/* Set the name of the class we are implementing. This indicates to
   the header files that define class interfaces that they should make
   "protected" symbols available. */
#define astCLASS BodyFrame

/* Define the first and last acceptable System values. */
#define FIRST_SYSTEM AST__BODYFIX
#define LAST_SYSTEM AST__STONYHURST

/* Does a Frame describe directions on the sky, rather than positions on the
   surface of a body? */
#define ISSKY(frame) ( astIsASkyFrame( frame ) && !astIsABodyFrame( frame ) )

/* Is the observer of the Sun given by the attributes for an observer anywhere
   in the solar system, or by those for an observer on the Earth? The first of
   these takes precedence, as in astSunObserver. */
#define SUNOBS(frame) ( astTestSunObsLon( frame ) || \
                        astTestSunObsLat( frame ) || \
                        astTestSunObsDist( frame ) )
#define EARTHOBS(frame) ( !SUNOBS( frame ) && astTestObsLon( frame ) && \
                          astTestObsLat( frame ) )

/* Has a position been given for the observer in either of these ways? */
#define HASOBS(frame) ( SUNOBS( frame ) || EARTHOBS( frame ) )

/* Two observations are at the same time if their Epochs differ by less than
   EPOCH_TOL, in days, and if their distances from the Sun differ by less than
   DIST_TOL, in metres, which light covers in about the same time. The Sun
   turns by about 2.0E-10 radians in this time. The Epoch is written to a
   Channel as a year, so it can change by about 1.0E-10 days when it is read
   back. */
#define EPOCH_TOL 1.0E-9
#define DIST_TOL 2.6E4

/* Include files. */
/* ============== */
/* Interface definitions. */
/* ---------------------- */

#include "globals.h"             /* Thread-safe global data access */
#include "error.h"               /* Error reporting facilities */
#include "memory.h"              /* Memory management facilities */
#include "object.h"              /* Base Object class */
#include "channel.h"             /* I/O channels */
#include "bodypos.h"             /* Orientation of the Sun */
#include "cmpmap.h"              /* Compound Mappings */
#include "permmap.h"             /* Coordinate permutation Mappings */
#include "shiftmap.h"            /* Change of origin Mappings */
#include "slamap.h"              /* Celestial coordinate Mappings */
#include "unitmap.h"             /* Unit Mappings */
#include "skyframe.h"            /* Celestial coord systems (parent class) */
#include "region.h"              /* Regions within Frames */
#include "bodyframe.h"           /* Interface definition for this class */
#include "pal.h"                 /* PAL library */
#include "erfam.h"               /* ERFA constants */

/* Error code definitions. */
/* ----------------------- */
#include "ast_err.h"             /* AST error codes */

/* C header files. */
/* --------------- */
#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

/* Module Variables. */
/* ================= */

/* The names of the supported bodies. The Body component of a BodyFrame is a
   pointer to one of these. */
static const char *const bodies[] = { "Sun" };
#define NBODY ( (int)( sizeof( bodies )/sizeof( bodies[ 0 ] ) ) )

/* Address of this static variable is used as a unique identifier for
   member of this class. */
static int class_check;

/* Pointers to parent class methods which are extended by this class. */
static AstObject *(* parent_cast)( AstObject *, AstObject *, int * );
static AstSystemType (* parent_getalignsystem)( AstFrame *, int * );
static AstSystemType (* parent_getsystem)( AstFrame *, int * );
static const char *(* parent_getattrib)( AstObject *, const char *, int * );
static const char *(* parent_getdomain)( AstFrame *, int * );
static const char *(* parent_getlabel)( AstFrame *, int, int * );
static const char *(* parent_getsymbol)( AstFrame *, int, int * );
static const char *(* parent_gettitle)( AstFrame *, int * );
static int (* parent_getdirection)( AstFrame *, int, int * );
static int (* parent_getneglon)( AstSkyFrame *, int * );
static int (* parent_subframe)( AstFrame *, AstFrame *, int, const int *, const int *, AstMapping **, AstFrame **, int * );
static int (* parent_testattrib)( AstObject *, const char *, int * );
static void (* parent_clearattrib)( AstObject *, const char *, int * );
static void (* parent_overlay)( AstFrame *, const int *, AstFrame *, int * );
static void (* parent_setattrib)( AstObject *, const char *, int * );
static void (* parent_setskyrefis)( AstSkyFrame *, int, int * );

/* Define macros for accessing each item of thread specific global data. */
#ifdef THREAD_SAFE

/* Create the function that initialises global data for this module. */
astMAKE_INITGLOBALS(BodyFrame) {
   globals->Class_Init = 0;
   globals->GetTitle_Buff[ 0 ] = 0;
}

/* Define macros for accessing each item of thread specific global data. */
#define class_init astGLOBAL(BodyFrame,Class_Init)
#define class_vtab astGLOBAL(BodyFrame,Class_Vtab)
#define gettitle_buff astGLOBAL(BodyFrame,GetTitle_Buff)

/* If thread safety is not needed, declare and initialise globals at static
   variables. */
#else

/* Default Title string buffer */
static char gettitle_buff[ AST__BODYFRAME_GETTITLE_BUFF_LEN + 1 ];

/* Define the class virtual function table and its initialisation flag
   as static variables. */
static AstBodyFrameVtab class_vtab;   /* Virtual function table */
static int class_init = 0;       /* Virtual function table initialised? */

#endif

/* External Interface Function Prototypes. */
/* ======================================= */
/* The following functions have public prototypes only (i.e. no
   protected prototypes), so we must provide local prototypes for use
   within this module. */
AstBodyFrame *astBodyFrameId_( const char *, ... );

/* Prototypes for Private Member Functions. */
/* ======================================== */
static AstMapping *FromSky( AstBodyFrame *, int * );
static AstMapping *MakeMapping( AstBodyFrame *, AstBodyFrame *, AstSystemType, int * );
static AstMapping *SkyToBody( AstSkyFrame *, AstBodyFrame *, int * );
static AstMapping *ToFixed( AstBodyFrame *, int * );
static AstMapping *ToSystem( AstBodyFrame *, AstSystemType, int * );
static AstObject *Cast( AstObject *, AstObject *, int * );
static AstSystemType GetAlignSystem( AstFrame *, int * );
static AstSystemType GetSystem( AstFrame *, int * );
static AstSystemType MatchSystem( AstBodyFrame *, AstFrame *, AstBodyFrame *, int * );
static AstSystemType SystemCode( AstFrame *, const char *, int * );
static AstSystemType ValidateSystem( AstFrame *, AstSystemType, const char *, int * );
static const char *FindBody( const char *, int * );
static const char *GetAttrib( AstObject *, const char *, int * );
static const char *GetDomain( AstFrame *, int * );
static const char *GetLabel( AstFrame *, int, int * );
static const char *GetSymbol( AstFrame *, int, int * );
static const char *GetTitle( AstFrame *, int * );
static const char *SystemString( AstFrame *, AstSystemType, int * );
static double Meridian( AstBodyFrame *, int * );
static double ObsDistance( AstBodyFrame *, int * );
static int CrossMatch( AstFrame *, AstFrame *, const int *, const int *, AstMapping **, AstFrame **, int * );
static int GetDirection( AstFrame *, int, int * );
static int GetNegLon( AstSkyFrame *, int * );
static int Match( AstFrame *, AstFrame *, int, int **, int **, AstMapping **, AstFrame **, int * );
static int SubFrame( AstFrame *, AstFrame *, int, const int *, const int *, AstMapping **, AstFrame **, int * );
static int TestAttrib( AstObject *, const char *, int * );
static void ClearAttrib( AstObject *, const char *, int * );
static void ClearText( AstFrame *, int * );
static void Dump( AstObject *, AstChannel *, int * );
static void Overlay( AstFrame *, const int *, AstFrame *, int * );
static void SetAttrib( AstObject *, const char *, int * );
static void SetSkyRefIs( AstSkyFrame *, int, int * );
static void TakeObservation( AstSkyFrame *, AstSkyFrame *, int * );
static void VerifyAttrs( AstBodyFrame *, int, int * );

static const char *GetBody( AstBodyFrame *, int * );
static int TestBody( AstBodyFrame *, int * );
static void ClearBody( AstBodyFrame *, int * );
static void SetBody( AstBodyFrame *, const char *, int * );

/* Member functions. */
/* ================= */
int astBodyVersusSky_( AstFrame *frame1, AstFrame *frame2, int *status ) {
/*
*+
*  Name:
*     astBodyVersusSky

*  Purpose:
*     See if matching two Frames would match a body with the sky.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodyframe.h"
*     int astBodyVersusSky( AstFrame *frame1, AstFrame *frame2 )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     A direction on the sky can be converted to a position on the surface of
*     a body, so the axes of a SkyFrame can be matched with those of a
*     BodyFrame. But the two describe different things, so this should only be
*     done if there is nothing better to match with either of them. This
*     function counts the axes of each kind in each of two Frames, to see if
*     there is.

*  Parameters:
*     frame1
*        Pointer to the first Frame, which may be compound.
*     frame2
*        Pointer to the second Frame, which may be compound.

*  Returned Value:
*     AST__NOPAIR if either Frame has no axes of either kind.
*     AST__NOBODY if both Frames have axes that belong to a SkyFrame, but
*     neither has any that belong to a BodyFrame.
*     AST__UNLIKE if one Frame has more axes that belong to a BodyFrame than
*     the other, but fewer that belong to any other sort of SkyFrame. Not all
*     of them can then be matched with axes of their own kind.
*     AST__LIKE otherwise.

*  Notes:
*     -  A value of AST__NOPAIR will be returned if this function is invoked
*     with the global error status set, or if it should fail for any reason.
*-
*/

/* Local Variables: */
   AstFrame *frame;              /* Frame being inspected */
   AstFrame *primary;            /* Primary Frame underlying an axis */
   AstFrame *region_frame;       /* Frame encapsulated by a Region */
   int axis;                     /* Index of axis */
   int i;                        /* Index of Frame */
   int naxes;                    /* Number of axes in the Frame */
   int nbody[ 2 ];               /* Number of axes on a body in each Frame */
   int nsky[ 2 ];                /* Number of axes on the sky in each Frame */
   int primary_axis;             /* Index of axis in the primary Frame */

/* Check the global error status. */
   if ( !astOK ) return AST__NOPAIR;

/* Count the axes of each kind in each Frame. */
   for( i = 0; i < 2; i++ ) {
      frame = i ? frame2 : frame1;
      nbody[ i ] = 0;
      nsky[ i ] = 0;
      naxes = astGetNaxes( frame );
      for( axis = 0; axis < naxes && astOK; axis++ ) {
         astPrimaryFrame( frame, axis, &primary, &primary_axis );

/* A Region is a primary Frame. Look at the Frame that it encapsulates. */
         while( astOK && astIsARegion( primary ) ) {
            region_frame = astGetRegionFrame( primary );
            (void) astAnnul( primary );
            astPrimaryFrame( region_frame, primary_axis, &primary,
                             &primary_axis );
            region_frame = astAnnul( region_frame );
         }

         if( astIsABodyFrame( primary ) ) {
            nbody[ i ]++;
         } else if( astIsASkyFrame( primary ) ) {
            nsky[ i ]++;
         }
         primary = astAnnul( primary );
      }
   }

/* Compare the two. */
   if( !astOK || nbody[ 0 ] + nsky[ 0 ] == 0 || nbody[ 1 ] + nsky[ 1 ] == 0 ) {
      return AST__NOPAIR;
   } else if( nbody[ 0 ] == 0 && nbody[ 1 ] == 0 ) {
      return AST__NOBODY;
   } else if( ( nbody[ 0 ] > nbody[ 1 ] && nsky[ 0 ] < nsky[ 1 ] ) ||
              ( nbody[ 0 ] < nbody[ 1 ] && nsky[ 0 ] > nsky[ 1 ] ) ) {
      return AST__UNLIKE;
   }
   return AST__LIKE;
}

static AstObject *Cast( AstObject *this, AstObject *obj, int *status ) {
/*
*  Name:
*     Cast

*  Purpose:
*     Cast an Object into an instance of a sub-class.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstObject *Cast( AstObject *this, AstObject *obj, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astCast
*     method inherited from the Object class).

*  Description:
*     This function returns a deep copy of an ancestral component of the
*     supplied object. The required class of the ancestral component is
*     specified by another object. A BodyFrame cannot be cast into a
*     SkyFrame, because the SkyFrame would describe directions on the sky.

*  Parameters:
*     this
*        Pointer to the Object to be cast.
*     obj
*        Pointer to an Object that defines the class of the returned Object.
*        The returned Object will be of the same class as "obj".
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     A pointer to the new Object. NULL if "obj" is a SkyFrame, if "this" is
*     not a sub-class of "obj", or if an error occurs.
*/

/* Check inherited status */
   if( !astOK || ISSKY( obj ) ) return NULL;

/* Use the parent method for any other class. */
   return (*parent_cast)( this, obj, status );
}

static void ClearAttrib( AstObject *this_object, const char *attrib, int *status ) {
/*
*  Name:
*     ClearAttrib

*  Purpose:
*     Clear an attribute value for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void ClearAttrib( AstObject *this, const char *attrib, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astClearAttrib protected
*     method inherited from the SkyFrame class).

*  Description:
*     This function clears the value of a specified attribute for a
*     BodyFrame, so that the default value will subsequently be used.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     attrib
*        Pointer to a null-terminated string specifying the attribute
*        name.  This should be in lower case with no surrounding white
*        space.
*     status
*        Pointer to the inherited status variable.
*/

/* Local Variables: */
   AstBodyFrame *this;           /* Pointer to the BodyFrame structure */
   AstSystemType system;         /* The original System */

/* Check the global error status. */
   if ( !astOK ) return;

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_object;

/* Check the attribute name and clear the appropriate attribute. */

/* Body. */
/* ----- */
   if ( !strcmp( attrib, "body" ) ) {
      astClearBody( this );

/* If the attribute is not recognised, pass it on to the parent method
   for further interpretation. */
   } else {
      system = astGetSystem( this );
      (*parent_clearattrib)( this_object, attrib, status );
      if( astGetSystem( this ) != system ) ClearText( (AstFrame *) this, status );
   }
}

static void ClearText( AstFrame *this, int *status ) {
/*
*  Name:
*     ClearText

*  Purpose:
*     Clear the text that describes a BodyFrame and its axes.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void ClearText( AstFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function clears the Title of a BodyFrame, and the Label and Symbol
*     of both axes. It should be used when the System changes, since any
*     values that have been set may not describe the new coordinates. The
*     defaults do.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.
*/

/* Local Variables: */
   int axis;                     /* Loop count */

   astClearTitle( this );
   for( axis = 0; axis < 2; axis++ ) {
      astClearLabel( this, axis );
      astClearSymbol( this, axis );
   }
}

static int CrossMatch( AstFrame *target, AstFrame *template,
                       const int *target_axes, const int *template_axes,
                       AstMapping **map, AstFrame **result, int *status ) {
/*
*  Name:
*     CrossMatch

*  Purpose:
*     Match a position on a body with a direction on the sky.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int CrossMatch( AstFrame *target, AstFrame *template,
*                     const int *target_axes, const int *template_axes,
*                     AstMapping **map, AstFrame **result, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function does the work of astSubFrame for the case where one of the
*     target and the template describes positions on a body and the other
*     describes directions on the sky. The result is a new Frame of the same
*     class as the template.
*
*     The result has the attributes that are set in the template. If the
*     template has no value for the Epoch, the observer or the radius of the
*     body, the result takes the value that is set in the target. No other
*     attribute of the target means the same thing in the result, so none is
*     transferred. That includes the Domain, since it says what the target
*     describes.

*  Parameters:
*     target
*        Pointer to the target Frame. This may be compound.
*     template
*        Pointer to the template Frame. This must be a BodyFrame if the
*        selected target axes belong to a SkyFrame, and a SkyFrame if they
*        belong to a BodyFrame.
*     target_axes
*        Pointer to an array holding the indices of the two target axes that
*        correspond to the axes of the result. They must be the two axes of a
*        single primary Frame.
*     template_axes
*        Pointer to an array holding the indices of the two template axes that
*        correspond to the axes of the result.
*     map
*        Address of a location to receive a pointer to the returned Mapping,
*        from the axes of the target to those of the result.
*     result
*        Address of a location to receive a pointer to the result Frame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     A non-zero value is returned if coordinate conversion is possible.
*     Otherwise zero is returned, and *map and *result are returned as NULL
*     (but this will not in itself result in an error condition).

*  Notes:
*     -  A value of zero will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstBodyFrame *body;           /* Whichever Frame describes the body */
   AstFrame *picked;             /* The selected axes of the target */
   AstMapping *map1;             /* Mapping from target to selected axes */
   AstMapping *map2;             /* Mapping from selected axes to result */
   AstSkyFrame *sky;             /* Whichever Frame describes the sky */
   const int perm[ 2 ] = { 1, 0 }; /* Axis permutation */
   int fromsky;                  /* Is the target on the sky? */
   int match;                    /* Coordinate conversion is possible? */

/* Initialise the returned values. */
   *map = NULL;
   *result = NULL;
   match = 0;

/* Check the global error status. */
   if ( !astOK ) return match;

/* Extract the selected axes from the target. This gives a copy of the
   SkyFrame or BodyFrame to which they belong. */
   map1 = NULL;
   map2 = NULL;
   picked = NULL;
   if( astSubFrame( target, NULL, 2, target_axes, NULL, &map1, &picked ) ) {
      fromsky = ISSKY( picked );

/* Create the result, with its longitude axis in the same place, and give it
   the attributes of the template. This does not include UseDefs. */
      *result = fromsky ? (AstFrame *) astBodyFrame( "", status ) :
                          (AstFrame *) astSkyFrame( "", status );
      if( astGetLonAxis( (AstSkyFrame *) picked ) == 1 ) {
         astPermAxes( *result, perm );
      }
      astOverlay( template, template_axes, *result );
      if( !astGetUseDefs( template ) ) astSetUseDefs( *result, 0 );

/* Let each Frame provide any description of the observation that the other
   does not have. */
      sky = (AstSkyFrame *) ( fromsky ? picked : *result );
      body = (AstBodyFrame *) ( fromsky ? *result : picked );
      TakeObservation( sky, (AstSkyFrame *) body, status );
      TakeObservation( (AstSkyFrame *) body, sky, status );

/* If neither has an Epoch, both should use the same default. That of a
   SkyFrame depends on its System. */
      if( !astTestEpoch( body ) && astGetEpoch( body ) != astGetEpoch( sky ) &&
          astGetUseDefs( body ) ) astSetEpoch( body, astGetEpoch( sky ) );

/* Get the Mapping between them. */
      map2 = SkyToBody( sky, body, status );
      if( map2 && !fromsky ) astInvert( map2 );

/* Join it to the Mapping that selects the axes of the target. */
      if( astOK && map2 ) {
         *map = (AstMapping *) astCmpMap( map1, map2, 1, "", status );
         match = 1;

/* If this is the first of the two matches made by astConvert, the result will
   be matched with a Frame that is the same except that it may have no value
   for the Epoch or the observer. These would have default values, but the
   values used here should also be used for that Frame. No such value is needed
   if the two are aligned in the system that they share. */
         if( astGetFrameFlags( template ) & ( AST__TOFLAG | AST__FROMFLAG ) ) {
            astSetAlignSystem( *result, astGetSystem( *result ) );
         }
      }
   }

/* Free resources. */
   if( map1 ) map1 = astAnnul( map1 );
   if( map2 ) map2 = astAnnul( map2 );
   if( picked ) picked = astAnnul( picked );

/* If an error occurred or no match was found, annul the returned objects and
   reset the returned result. */
   if ( !astOK || !match ) {
      if( *map ) *map = astAnnul( *map );
      if( *result ) *result = astAnnul( *result );
      match = 0;
   }

/* Return the result. */
   return match;
}

static const char *FindBody( const char *name, int *status ) {
/*
*  Name:
*     FindBody

*  Purpose:
*     Find a body in the list of supported bodies.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *FindBody( const char *name, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns a pointer to the static string that holds the name
*     of a body, spelled in the usual way.

*  Parameters:
*     name
*        The name to find. Case, and any surrounding white space, are ignored.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the name, or NULL (without error) if the body is not
*     supported.
*/

/* Local Variables: */
   int i;                        /* Index of body */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* astChrMatch ignores trailing white space, but not leading white space. */
   while( isspace( (unsigned char) *name ) ) name++;

   for( i = 0; i < NBODY; i++ ) {
      if( astChrMatch( bodies[ i ], name ) ) return bodies[ i ];
   }
   return NULL;
}

static AstMapping *FromSky( AstBodyFrame *this, int *status ) {
/*
*  Name:
*     FromSky

*  Purpose:
*     Get the Mapping from directions on the sky to positions on a body.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstMapping *FromSky( AstBodyFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the Mapping from astrometric ICRS directions to
*     coordinates in the "FIXED" system, for the observer, the Epoch and the
*     radius of the body that are described by a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame. Its System is not used.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the Mapping. Its inputs are (RA,Dec) and its outputs are
*     (longitude,latitude), in radians, whatever the order of the axes of the
*     BodyFrame.

*  Notes:
*     -  The position of the observer is the one that defines helioprojective
*     coordinates in a SkyFrame, and the rotation of the Sun is the one that
*     defines Stonyhurst longitudes. So the centre of the disc in the first of
*     these is always the point of the second that is below the observer.
*     -  The HSURF conversion needs the vector from the Sun, where it was when
*     the light left it, to the observer. The vector used is that between the
*     positions of the Sun and the observer at the Epoch, as for
*     helioprojective coordinates. The Sun moves by no more than about 0.01
*     arcseconds, as seen by the observer, while the light is travelling.
*     -  Longitudes run from 180 degrees below that of the point which is below
*     the observer to 180 degrees above it, so that they change smoothly over
*     the whole of the side that can be seen. They may be outside the normal
*     range.
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstMapping *result;           /* Returned Mapping */
   AstShiftMap *shiftmap;        /* Shift of longitude */
   AstSlaMap *slamap;            /* ICRS to longitude from "centre" */
   double args[ 8 ];             /* Arguments for the HSURF conversion */
   double centre;                /* Longitude of the centre of the disc */
   double delay;                 /* Light travel time (days) */
   double lon;                   /* Longitude in the range -PI to PI */
   double mat[ 9 ];              /* ICRS to FIXED rotation matrix */
   double meridian;              /* Longitude facing the Earth */
   double *obs;                  /* Vector from the body to the observer */
   double shift[ 2 ];            /* Shifts for longitude and latitude */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Check that all the values needed can be used. */
   VerifyAttrs( this, 1, status );

/* Get the position of the observer, and the orientation of the body at the
   time when the light left its surface. The delay is that allowed for by
   astSunMeridian. */
   obs = args + 3;
   astSunObserver( this, obs );
   delay = ( ObsDistance( this, status ) - AST__SUNRAD )/ERFA_CMPS/ERFA_DAYSEC;
   astSunOrient( astGetEpoch( this ) - delay, args, args + 1, args + 2 );
   astBodyAxes( args[ 0 ], args[ 1 ], args[ 2 ], mat );
   meridian = Meridian( this, status );
   if( !astOK ) return NULL;

/* Find the longitude of the point below the observer. Take the value nearest
   to that of the meridian facing the Earth, so that Stonyhurst longitudes are
   in their normal range there. */
   lon = atan2( mat[ 3 ]*obs[ 0 ] + mat[ 4 ]*obs[ 1 ] + mat[ 5 ]*obs[ 2 ],
                mat[ 0 ]*obs[ 0 ] + mat[ 1 ]*obs[ 1 ] + mat[ 2 ]*obs[ 2 ] );
   centre = meridian + palDrange( lon - meridian );

/* The conversion to the surface returns longitudes in the range -PI to PI.
   Measure them from the point below the observer, so that the jump is on the
   far side, and then add the longitude of that point. */
   args[ 2 ] += centre;
   args[ 6 ] = astGetSunRadius( this );
   args[ 7 ] = args[ 6 ];
   slamap = astSlaMap( 0, "", status );
   astSlaAdd( slamap, "HSURF", 8, args );
   shift[ 0 ] = centre;
   shift[ 1 ] = 0.0;
   shiftmap = astShiftMap( 2, shift, "", status );
   result = (AstMapping *) astCmpMap( slamap, shiftmap, 1, "", status );

/* Free resources. */
   slamap = astAnnul( slamap );
   shiftmap = astAnnul( shiftmap );

/* If an error occurred, annul the returned Mapping. */
   if( !astOK && result ) result = astAnnul( result );

/* Return the result. */
   return result;
}

static AstSystemType GetAlignSystem( AstFrame *this, int *status ) {
/*
*  Name:
*     GetAlignSystem

*  Purpose:
*     Obtain the AlignSystem attribute for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstSystemType GetAlignSystem( AstFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetAlignSystem protected
*     method inherited from the SkyFrame class).

*  Description:
*     This function returns the AlignSystem attribute for a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The AlignSystem value.

*  Notes:
*     - AST__BADSYSTEM is returned if this function is invoked with the global
*     error status set or if it should fail for any reason.
*/

/* Local Variables: */
   AstSystemType result;         /* Value to return */

/* Check the global error status. */
   if ( !astOK ) return AST__BADSYSTEM;

/* If a value has been set, invoke the parent method to obtain it. Otherwise,
   provide a suitable default. */
   if ( astTestAlignSystem( this ) ) {
      result = (*parent_getalignsystem)( this, status );
   } else {
      result = AST__BODYFIX;
   }

/* Return the result. */
   return astOK ? result : AST__BADSYSTEM;
}

static const char *GetAttrib( AstObject *this_object, const char *attrib, int *status ) {
/*
*  Name:
*     GetAttrib

*  Purpose:
*     Get the value of a specified attribute for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *GetAttrib( AstObject *this, const char *attrib, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astGetAttrib
*     method inherited from the SkyFrame class).

*  Description:
*     This function returns a pointer to the value of a specified
*     attribute for a BodyFrame, formatted as a character string.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     attrib
*        Pointer to a null-terminated string containing the name of
*        the attribute whose value is required. This name should be in
*        lower case, with all white space removed.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     - Pointer to a null-terminated string containing the attribute
*     value.

*  Notes:
*     - The returned string pointer may point at memory allocated
*     within the BodyFrame, or at static memory. The contents of the
*     string may be over-written or the pointer may become invalid
*     following a further invocation of the same function or any
*     modification of the BodyFrame. A copy of the string should
*     therefore be made if necessary.
*     - A NULL pointer will be returned if this function is invoked
*     with the global error status set, or if it should fail for any
*     reason.
*/

/* Local Variables: */
   AstBodyFrame *this;           /* Pointer to the BodyFrame structure */
   const char *result;           /* Pointer value to return */

/* Initialise. */
   result = NULL;

/* Check the global error status. */
   if ( !astOK ) return result;

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_object;

/* Compare "attrib" with each recognised attribute name in turn. */

/* Body. */
/* ----- */
   if ( !strcmp( attrib, "body" ) ) {
      result = astGetBody( this );

/* If the attribute name was not recognised, pass it on to the parent
   method for further interpretation. */
   } else {
      result = (*parent_getattrib)( this_object, attrib, status );
   }

/* Return the result. */
   return result;
}

static int GetDirection( AstFrame *this, int axis, int *status ) {
/*
*  Name:
*     GetDirection

*  Purpose:
*     Obtain the value of the Direction attribute for a BodyFrame axis.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int GetDirection( AstFrame *this, int axis, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetDirection method
*     inherited from the SkyFrame class).

*  Description:
*     This function returns the value of the Direction attribute for a
*     specified axis of a BodyFrame. By default, neither axis is reversed. A
*     sphere is seen from the outside, so with north at the top longitudes
*     increase from left to right. On the sky, which is seen from the inside,
*     they increase from right to left.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     axis
*        Axis index (zero-based) identifying the axis for which information is
*        required.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Zero or one, depending on the setting of the Direction attribute.

*  Notes:
*     -  A value of zero will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   int result;                   /* Result to be returned */

/* Check the global error status. */
   if ( !astOK ) return 0;

/* Validate the axis index. */
   (void) astValidateAxis( this, axis, 1, "astGetDirection" );

/* If a value has been set, invoke the parent method to obtain it. */
   if ( astTestDirection( this, axis ) ) {
      result = (*parent_getdirection)( this, axis, status );
   } else {
      result = 1;
   }

/* Return the result. */
   return astOK ? result : 0;
}

static const char *GetDomain( AstFrame *this, int *status ) {
/*
*  Name:
*     GetDomain

*  Purpose:
*     Obtain a pointer to the Domain attribute string for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *GetDomain( AstFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetDomain protected
*     method inherited from the SkyFrame class).

*  Description:
*    This function returns a pointer to the Domain attribute string
*    for a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     A pointer to a constant null-terminated string containing the
*     Domain value.

*  Notes:
*     - A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* If a value has been set, invoke the parent method to obtain it. Otherwise,
   provide a pointer to a suitable default string. */
   return astTestDomain( this ) ? (*parent_getdomain)( this, status ) : "BODY";
}

static const char *GetLabel( AstFrame *this, int axis, int *status ) {
/*
*  Name:
*     GetLabel

*  Purpose:
*     Access the Label string for a BodyFrame axis.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *GetLabel( AstFrame *this, int axis, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetLabel method inherited
*     from the SkyFrame class).

*  Description:
*     This function returns a pointer to the Label string for a specified axis
*     of a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     axis
*        Axis index (zero-based) identifying the axis for which information is
*        required.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to a constant null-terminated character string containing the
*     requested information.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   const char *result;           /* Pointer to label string */
   int axis_p;                   /* Permuted axis index */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Validate and permute the axis index. */
   axis_p = astValidateAxis( this, axis, 1, "astGetLabel" );

/* If a value has been set, invoke the parent method to obtain a pointer to
   it. */
   if ( astTestLabel( this, axis ) ) {
      result = (*parent_getlabel)( this, axis, status );

/* Otherwise, supply a default that depends on the system. */
   } else if( axis_p == 1 ) {
      result = "Heliographic latitude";

   } else if( astGetSystem( this ) == AST__STONYHURST ) {
      result = "Stonyhurst longitude";

   } else {
      result = "Carrington longitude";
   }

/* Return the result. */
   return astOK ? result : NULL;
}

static int GetNegLon( AstSkyFrame *this, int *status ) {
/*
*  Name:
*     GetNegLon

*  Purpose:
*     Obtain the value of the NegLon attribute for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int GetNegLon( AstSkyFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetNegLon method inherited
*     from the SkyFrame class).

*  Description:
*     This function returns the value of the NegLon attribute for a BodyFrame.
*     The default is one for longitudes that are measured on either side of
*     the meridian facing the Earth, and zero otherwise.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The NegLon value.

*  Notes:
*     -  A value of zero will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Check the global error status. */
   if ( !astOK ) return 0;

/* If a value has been set, invoke the parent method to obtain it. Otherwise,
   use the default for the system. */
   return astTestNegLon( this ) ? (*parent_getneglon)( this, status ) :
                                  ( astGetSystem( this ) == AST__STONYHURST );
}

static const char *GetSymbol( AstFrame *this, int axis, int *status ) {
/*
*  Name:
*     GetSymbol

*  Purpose:
*     Obtain a pointer to the Symbol string for a BodyFrame axis.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *GetSymbol( AstFrame *this, int axis, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetSymbol method inherited
*     from the SkyFrame class).

*  Description:
*     This function returns a pointer to the Symbol string for a specified axis
*     of a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     axis
*        Axis index (zero-based) identifying the axis for which information is
*        required.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to a constant null-terminated character string containing the
*     requested information.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   const char *result;           /* Pointer to symbol string */
   int axis_p;                   /* Permuted axis index */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Validate and permute the axis index. */
   axis_p = astValidateAxis( this, axis, 1, "astGetSymbol" );

/* If a value has been set, invoke the parent method to obtain a pointer to
   it. Otherwise, supply a default. */
   if ( astTestSymbol( this, axis ) ) {
      result = (*parent_getsymbol)( this, axis, status );
   } else {
      result = ( axis_p == 0 ) ? "Lon" : "Lat";
   }

/* Return the result. */
   return astOK ? result : NULL;
}

static AstSystemType GetSystem( AstFrame *this, int *status ) {
/*
*  Name:
*     GetSystem

*  Purpose:
*     Obtain the System attribute for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstSystemType GetSystem( AstFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetSystem protected
*     method inherited from the SkyFrame class).

*  Description:
*     This function returns the System attribute for a BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The System value.

*  Notes:
*     - AST__BADSYSTEM is returned if this function is invoked with the global
*     error status set or if it should fail for any reason.
*/

/* Local Variables: */
   AstSystemType result;         /* Value to return */

/* Check the global error status. */
   if ( !astOK ) return AST__BADSYSTEM;

/* If a value has been set, invoke the parent method to obtain it. Otherwise,
   provide a suitable default. */
   if ( astTestSystem( this ) ) {
      result = (*parent_getsystem)( this, status );
   } else {
      result = AST__BODYFIX;
   }

/* Return the result. */
   return astOK ? result : AST__BADSYSTEM;
}

static const char *GetTitle( AstFrame *this_frame, int *status ) {
/*
*  Name:
*     GetTitle

*  Purpose:
*     Obtain a pointer to the Title string for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *GetTitle( AstFrame *this_frame, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astGetTitle method inherited
*     from the SkyFrame class).

*  Description:
*     This function returns a pointer to the Title string for a BodyFrame.
*     The default gives the system, the Epoch if the system depends on it, and
*     any value of the Projection attribute.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to a null-terminated character string containing the requested
*     information.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   astDECLARE_GLOBALS            /* Declare the thread specific global data */
   AstBodyFrame *this;           /* Pointer to BodyFrame structure */
   const char *epoch;            /* Text of the Epoch */
   const char *projection;       /* Pointer to projection description */
   const char *result;           /* Pointer to result string */
   int ston;                     /* Are longitudes relative to the Earth? */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Get a pointer to the structure holding thread-specific global data. */
   astGET_GLOBALS(this_frame);

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_frame;

/* If a value has been set, invoke the parent method to obtain a pointer to
   it. */
   if ( astTestTitle( this ) ) {
      result = (*parent_gettitle)( this_frame, status );

/* Otherwise, generate a default. */
   } else {
      ston = ( astGetSystem( this ) == AST__STONYHURST );
      projection = astGetProjection( this );
      epoch = "";
      if( ston && ( astTestEpoch( this ) || astGetUseDefs( this ) ) ) {
         epoch = astFmtDecimalYr( palEpj( astGetEpoch( this ) ), 9 );
      }

      if( astOK ) {
         snprintf( gettitle_buff, sizeof( gettitle_buff ),
                   "%s heliographic coordinates%s%s%s%s%s",
                   ston ? "Stonyhurst" : "Carrington",
                   epoch[ 0 ] ? "; epoch J" : "", epoch,
                   projection[ 0 ] ? "; " : "", projection,
                   projection[ 0 ] ? " projection" : "" );
      }
      result = gettitle_buff;
   }

/* Return the result. */
   return astOK ? result : NULL;
}

void astInitBodyFrameVtab_( AstBodyFrameVtab *vtab, const char *name, int *status ) {
/*
*+
*  Name:
*     astInitBodyFrameVtab

*  Purpose:
*     Initialise a virtual function table for a BodyFrame.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodyframe.h"
*     void astInitBodyFrameVtab( AstBodyFrameVtab *vtab, const char *name )

*  Class Membership:
*     BodyFrame vtab initialiser.

*  Description:
*     This function initialises the component of a virtual function
*     table which is used by the BodyFrame class.

*  Parameters:
*     vtab
*        Pointer to the virtual function table. The components used by
*        all ancestral classes will be initialised if they have not already
*        been initialised.
*     name
*        Pointer to a constant null-terminated character string which contains
*        the name of the class to which the virtual function table belongs (it
*        is this pointer value that will subsequently be returned by the Object
*        astClass function).
*-
*/

/* Local Variables: */
   astDECLARE_GLOBALS            /* Pointer to thread-specific global data */
   AstFrameVtab *frame;          /* Pointer to Frame component of Vtab */
   AstObjectVtab *object;        /* Pointer to Object component of Vtab */
   AstSkyFrameVtab *skyframe;    /* Pointer to SkyFrame component of Vtab */

/* Check the local error status. */
   if ( !astOK ) return;

/* Get a pointer to the thread specific global data structure. */
   astGET_GLOBALS(NULL);

/* Initialize the component of the virtual function table used by the
   parent class. */
   astInitSkyFrameVtab( (AstSkyFrameVtab *) vtab, name );

/* Store a unique "magic" value in the virtual function table. This
   will be used (by astIsABodyFrame) to determine if an object belongs
   to this class.  We can conveniently use the address of the (static)
   class_check variable to generate this unique value. */
   vtab->id.check = &class_check;
   vtab->id.parent = &(((AstSkyFrameVtab *) vtab)->id);

/* Initialise member function pointers. */
/* ------------------------------------ */
/* Store pointers to the member functions (implemented here) that provide
   virtual methods for this class. */
   vtab->ClearBody = ClearBody;
   vtab->TestBody = TestBody;
   vtab->GetBody = GetBody;
   vtab->SetBody = SetBody;

/* Save the inherited pointers to methods that will be extended, and
   replace them with pointers to the new member functions. */
   object = (AstObjectVtab *) vtab;
   frame = (AstFrameVtab *) vtab;
   skyframe = (AstSkyFrameVtab *) vtab;

   parent_cast = object->Cast;
   object->Cast = Cast;

   parent_clearattrib = object->ClearAttrib;
   object->ClearAttrib = ClearAttrib;

   parent_getattrib = object->GetAttrib;
   object->GetAttrib = GetAttrib;

   parent_setattrib = object->SetAttrib;
   object->SetAttrib = SetAttrib;

   parent_testattrib = object->TestAttrib;
   object->TestAttrib = TestAttrib;

   parent_getalignsystem = frame->GetAlignSystem;
   frame->GetAlignSystem = GetAlignSystem;

   parent_getdirection = frame->GetDirection;
   frame->GetDirection = GetDirection;

   parent_getdomain = frame->GetDomain;
   frame->GetDomain = GetDomain;

   parent_getlabel = frame->GetLabel;
   frame->GetLabel = GetLabel;

   parent_getsymbol = frame->GetSymbol;
   frame->GetSymbol = GetSymbol;

   parent_getsystem = frame->GetSystem;
   frame->GetSystem = GetSystem;

   parent_gettitle = frame->GetTitle;
   frame->GetTitle = GetTitle;

   parent_overlay = frame->Overlay;
   frame->Overlay = Overlay;

   parent_subframe = frame->SubFrame;
   frame->SubFrame = SubFrame;

   parent_getneglon = skyframe->GetNegLon;
   skyframe->GetNegLon = GetNegLon;

   parent_setskyrefis = skyframe->SetSkyRefIs;
   skyframe->SetSkyRefIs = SetSkyRefIs;

/* Store replacement pointers for methods which will be over-ridden by
   new member functions implemented here. */
   frame->Match = Match;
   frame->SystemCode = SystemCode;
   frame->SystemString = SystemString;
   frame->ValidateSystem = ValidateSystem;

/* Declare the class dump function. */
   astSetDump( vtab, Dump, "BodyFrame",
               "Description of positions on the surface of a body" );

/* If we have just initialised the vtab for the current class, indicate
   that the vtab is now initialised, and store a pointer to the class
   identifier in the base "object" level of the vtab. */
   if( vtab == &class_vtab ) {
      class_init = 1;
      astSetVtabClassIdentifier( vtab, &(vtab->id) );
   }
}

static AstMapping *MakeMapping( AstBodyFrame *target, AstBodyFrame *result,
                                AstSystemType align_sys, int *status ) {
/*
*  Name:
*     MakeMapping

*  Purpose:
*     Generate the Mapping between two BodyFrames.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstMapping *MakeMapping( AstBodyFrame *target, AstBodyFrame *result,
*                              AstSystemType align_sys, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the Mapping that converts the coordinates of one
*     BodyFrame into those of another.

*  Parameters:
*     target
*        Pointer to the BodyFrame that describes the input coordinates.
*     result
*        Pointer to the BodyFrame that describes the output coordinates.
*     align_sys
*        The system in which positions in the two BodyFrames that have the
*        same coordinates are taken to be the same.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the Mapping. Its inputs and outputs are (longitude,latitude)
*     pairs in radians, whatever the order of the axes of the BodyFrames.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstMapping *map1;             /* Mapping from target to align_sys */
   AstMapping *map2;             /* Mapping from align_sys to result */
   AstMapping *map3;             /* Total Mapping */
   AstMapping *ret;              /* Returned Mapping */
   AstSystemType system1;        /* System of target */
   AstSystemType system2;        /* System of result */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* If the two BodyFrames describe the same coordinates there is nothing to do,
   and so no need for a value to have been set for any attribute. */
   system1 = astGetSystem( target );
   system2 = astGetSystem( result );
   if( system1 == system2 && ( system1 == align_sys ||
       ( fabs( astGetEpoch( target ) - astGetEpoch( result ) ) < EPOCH_TOL &&
         fabs( ObsDistance( target, status ) -
               ObsDistance( result, status ) ) < DIST_TOL ) ) ) {
      ret = (AstMapping *) astUnitMap( 2, "", status );

/* Otherwise, go through the alignment system, using the Epoch and observer of
   each BodyFrame for its own half of the conversion. */
   } else {
      map1 = ToSystem( target, align_sys, status );
      map2 = ToSystem( result, align_sys, status );
      ret = NULL;
      if( astOK ) {
         astInvert( map2 );
         map3 = (AstMapping *) astCmpMap( map1, map2, 1, "", status );
         ret = astSimplify( map3 );
         map3 = astAnnul( map3 );
      }
      if( map1 ) map1 = astAnnul( map1 );
      if( map2 ) map2 = astAnnul( map2 );
   }

/* If an error occurred, annul the returned Mapping. */
   if( !astOK && ret ) ret = astAnnul( ret );

/* Return the result. */
   return ret;
}

static int Match( AstFrame *template, AstFrame *target, int matchsub,
                  int **template_axes, int **target_axes, AstMapping **map,
                  AstFrame **result, int *status ) {
/*
*  Name:
*     Match

*  Purpose:
*     Determine if conversion is possible between two coordinate systems.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int Match( AstFrame *template, AstFrame *target, int matchsub,
*                int **template_axes, int **target_axes,
*                AstMapping **map, AstFrame **result, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astMatch method
*     inherited from the SkyFrame class).

*  Description:
*     This function matches a "template" BodyFrame to a "target" Frame and
*     determines whether it is possible to convert coordinates between them.
*     If it is, a mapping that performs the transformation is returned along
*     with a new Frame that describes the coordinate system that results when
*     this mapping is applied to the "target" coordinate system. In addition,
*     information is returned to allow the axes in this "result" Frame to be
*     associated with the corresponding axes in the "target" and "template"
*     Frames from which they are derived.

*  Parameters:
*     template
*        Pointer to the template BodyFrame. This describes the coordinate
*        system (or set of possible coordinate systems) into which we wish to
*        convert our coordinates.
*     target
*        Pointer to the target Frame. This describes the coordinate system in
*        which we already have coordinates.
*     matchsub
*        If zero then a match only occurs if the template is of the same
*        class as the target, or of a more specialised class. If non-zero
*        then a match can occur even if this is not the case.
*     template_axes
*        Address of a location where a pointer to int will be returned if the
*        requested coordinate conversion is possible. This pointer will point
*        at a dynamically allocated array of integers with one element for each
*        axis of the "result" Frame (see below). It must be freed by the caller
*        (using astFree) when no longer required.
*
*        For each axis in the result Frame, the corresponding element of this
*        array will return the index of the template axis from which it is
*        derived.
*     target_axes
*        Address of a location where a pointer to int will be returned if the
*        requested coordinate conversion is possible. This pointer will point
*        at a dynamically allocated array of integers with one element for each
*        axis of the "result" Frame (see below). It must be freed by the caller
*        (using astFree) when no longer required.
*
*        For each axis in the result Frame, the corresponding element of this
*        array will return the index of the target axis from which it is
*        derived.
*     map
*        Address of a location where a pointer to a new Mapping will be
*        returned if the requested coordinate conversion is possible. If
*        returned, the forward transformation of this Mapping may be used to
*        convert coordinates between the "target" Frame and the "result"
*        Frame (see below) and the inverse transformation will convert in the
*        opposite direction.
*     result
*        Address of a location where a pointer to a new Frame will be returned
*        if the requested coordinate conversion is possible. If returned, this
*        Frame describes the coordinate system that results from applying the
*        returned Mapping (above) to the "target" coordinate system. In
*        general, this Frame will combine attributes from (and will therefore
*        be more specific than) both the target and the template Frames.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     A non-zero value is returned if the requested coordinate conversion is
*     possible. Otherwise zero is returned (this will not in itself result in
*     an error condition).

*  Notes:
*     -  A value of zero will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.

*  Implementation Notes:
*     This implementation addresses the matching of a BodyFrame class object
*     to any other class of Frame. A BodyFrame will match any class of BodyFrame
*     (i.e. possibly from a derived class). If the target contains none, a
*     BodyFrame will match a SkyFrame from which directions on the sky can be
*     converted to positions on the body. It will not match any other class of
*     Frame.
*/

/* Local Variables: */
   AstFrame *frame0;             /* Primary Frame underlying the first axis */
   AstFrame *frame1;             /* Primary Frame underlying another axis */
   char *domain;                 /* Copy of the template Domain */
   int axis0;                    /* Target axis for the first result axis */
   int axis1;                    /* Target axis for the second */
   int fromsky;                  /* Do the target axes describe the sky? */
   int iaxis;                    /* Loop counter for target axes */
   int iaxis0;                   /* Index of the first axis in its Frame */
   int iaxis1;                   /* Index of the second axis in its Frame */
   int match;                    /* Coordinate conversion possible? */
   int preserve;                 /* Preserve the order of the target axes? */
   int sky;                      /* Search for axes that describe the sky? */
   int swap;                     /* Swap the axes of the target? */
   int target_naxes;             /* Number of target axes */

/* Initialise the returned values. */
   *template_axes = NULL;
   *target_axes = NULL;
   *map = NULL;
   *result = NULL;
   fromsky = 0;
   match = 0;

/* Check the global error status. */
   if ( !astOK ) return match;

/* The target must have an acceptable number of axes. */
   target_naxes = astGetNaxes( target );
   match = ( target_naxes >= astGetMinAxes( template ) &&
             target_naxes <= astGetMaxAxes( template ) );

/* If the template has its Domain attribute set, the target must have the same
   Domain (although it need not be set). Compare it with a copy, since both
   values may be returned in the same buffer. */
   if ( match && astTestDomain( template ) ) {
      domain = astStore( NULL, astGetDomain( template ),
                         strlen( astGetDomain( template ) ) + 1 );
      if( astOK ) match = !strcmp( domain, astGetDomain( target ) );
      domain = astFree( domain );
   }

/* Find the first axis of the target that belongs to a BodyFrame, and then the
   other axis of the same BodyFrame. If there is none, do the same for a
   SkyFrame. */
   axis0 = -1;
   axis1 = -1;
   iaxis0 = 0;
   for( sky = 0; match && astOK && sky < 2 && axis1 < 0; sky++ ) {
      frame0 = NULL;
      for( iaxis = 0; astOK && iaxis < target_naxes && axis1 < 0; iaxis++ ) {
         astPrimaryFrame( target, iaxis, &frame1, &iaxis1 );
         if( !frame0 && ( sky ? ISSKY( frame1 ) :
                                astIsABodyFrame( frame1 ) ) ) {
            frame0 = astClone( frame1 );
            axis0 = iaxis;
            iaxis0 = iaxis1;
            fromsky = sky;
         } else if( frame1 == frame0 ) {
            axis1 = iaxis;
         }
         frame1 = astAnnul( frame1 );
      }
      if( frame0 ) frame0 = astAnnul( frame0 );
   }
   if( axis1 < 0 ) match = 0;

/* Decide if the axes of the target need to be swapped to give those of the
   template. Either may have had its axes permuted. The template's Permute
   attribute must allow any swap. */
   if ( astOK && match ) {
      swap = ( ( astValidateAxis( template, 0, 1, "astMatch" ) != 0 ) !=
               ( iaxis0 != 0 ) );
      match = ( !swap || astGetPermute( template ) );

/* Set up the axis association arrays. If the order of the target axes is to
   be preserved, any swap applies to the template axes. Otherwise it applies
   to the target axes. */
      *template_axes = astMalloc( 2*sizeof( int ) );
      *target_axes = astMalloc( 2*sizeof( int ) );
      if( astOK && match ) {
         preserve = astGetPreserveAxes( template );
         (*template_axes)[ 0 ] = ( preserve && swap ) ? 1 : 0;
         (*template_axes)[ 1 ] = ( preserve && swap ) ? 0 : 1;
         (*target_axes)[ 0 ] = ( !preserve && swap ) ? axis1 : axis0;
         (*target_axes)[ 1 ] = ( !preserve && swap ) ? axis0 : axis1;

/* Use the target's "astSubFrame" method to create a new Frame (the
   result Frame) with copies of the target axes in the required
   order. This process also overlays the template attributes on to the
   target Frame and returns a Mapping between the target and result
   Frames which effects the required coordinate conversion. The method of a
   SkyFrame cannot do this for a BodyFrame. */
         match = fromsky ? CrossMatch( target, template, *target_axes,
                                       *template_axes, map, result, status ) :
                           astSubFrame( target, template, 2, *target_axes,
                                        *template_axes, map, result );
      }
   }

/* If an error occurred, or conversion to the result Frame's coordinate
   system was not possible, then free all memory, annul the returned
   objects, and reset the returned value. */
   if ( !astOK || !match ) {
      *template_axes = astFree( *template_axes );
      *target_axes = astFree( *target_axes );
      if( *map ) *map = astAnnul( *map );
      if( *result ) *result = astAnnul( *result );
      match = 0;
   }

/* Return the result. */
   return match;
}

static AstSystemType MatchSystem( AstBodyFrame *target, AstFrame *template,
                                  AstBodyFrame *result, int *status ) {
/*
*  Name:
*     MatchSystem

*  Purpose:
*     Get the system in which to align a target BodyFrame with a template.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstSystemType MatchSystem( AstBodyFrame *target, AstFrame *template,
*                                AstBodyFrame *result, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the system in which to align a target BodyFrame
*     with the result of matching it to a template. This is the value of the
*     AlignSystem attribute of the template, or of the target if the template
*     is not a BodyFrame.
*
*     The system must be the same throughout a conversion made by astConvert,
*     and is the AlignSystem of its "to" Frame. astConvert makes two matches.
*     The first matches one of the Frames it was given to a copy of the other.
*     The second matches the other to the result of the first. So the system
*     is chosen in the first match, and is stored in the AlignSystem attribute
*     of the result, which is the template for the second match.

*  Parameters:
*     target
*        Pointer to the target BodyFrame.
*     template
*        Pointer to the template Frame. This may be NULL.
*     result
*        Pointer to the result BodyFrame. This should be a copy of the target
*        on to which the attributes of the template have been overlaid. A
*        value is set for its AlignSystem attribute if this is the first
*        match made by astConvert.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The system in which to align the BodyFrames.

*  Notes:
*     -  A value of AST__BADSYSTEM will be returned if this function is invoked
*     with the global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstSystemType align_sys;      /* Returned system */
   int flags;                    /* Flags describing use of the template */

/* Check the global error status. */
   if ( !astOK ) return AST__BADSYSTEM;

/* Without a BodyFrame as template, there is only one choice. */
   if( !template || !astIsABodyFrame( template ) ) {
      align_sys = astGetAlignSystem( target );

/* Otherwise, see if the template was supplied to astConvert, and if it was
   the "from" Frame, in which case the target is the "to" Frame. */
   } else {
      flags = astGetFrameFlags( template );
      if( flags & AST__FROMFLAG ) {
         align_sys = astGetAlignSystem( target );
      } else {
         align_sys = astGetAlignSystem( template );
      }

/* Ensure the second match made by astConvert uses the same system. */
      if( flags & ( AST__TOFLAG | AST__FROMFLAG ) ) {
         astSetAlignSystem( result, align_sys );
      }
   }

/* Return the result. */
   return astOK ? align_sys : AST__BADSYSTEM;
}

static double Meridian( AstBodyFrame *this, int *status ) {
/*
*  Name:
*     Meridian

*  Purpose:
*     Get the longitude of the meridian that faces the Earth.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     double Meridian( AstBodyFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the longitude, in the "FIXED" system, of the
*     meridian that faces the Earth at the Epoch of a BodyFrame, as recorded
*     by its observer.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The longitude in radians, in the range zero to 2.PI.

*  Notes:
*     -  A value of AST__BAD will be returned if this function is invoked with
*     the global error status set, or if it should fail for any reason.
*/

/* Check the global error status. */
   if ( !astOK ) return AST__BAD;

   return astSunMeridian( astGetEpoch( this ), ObsDistance( this, status ) );
}

static double ObsDistance( AstBodyFrame *this, int *status ) {
/*
*  Name:
*     ObsDistance

*  Purpose:
*     Get the distance from the Sun to the observer.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     double ObsDistance( AstBodyFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the distance from the centre of the Sun to the
*     observer described by a BodyFrame, at the Epoch of the BodyFrame.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The distance in metres.

*  Notes:
*     -  A value of AST__BAD will be returned if this function is invoked with
*     the global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   double vec[ 3 ];              /* Vector from the Sun to the observer */

/* Check the global error status. */
   if ( !astOK ) return AST__BAD;

   astSunObserver( this, vec );
   return astOK ? sqrt( vec[ 0 ]*vec[ 0 ] + vec[ 1 ]*vec[ 1 ] +
                        vec[ 2 ]*vec[ 2 ] ) : AST__BAD;
}

static void Overlay( AstFrame *template, const int *template_axes,
                     AstFrame *result, int *status ) {
/*
*  Name:
*     Overlay

*  Purpose:
*     Overlay the attributes of a template BodyFrame on to another Frame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void Overlay( AstFrame *template, const int *template_axes,
*                   AstFrame *result, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astOverlay method
*     inherited from the SkyFrame class).

*  Description:
*     This function overlays attributes of a BodyFrame (the "template") on to
*     another Frame, so as to over-ride selected attributes of that second
*     Frame. Normally only those attributes which have been specifically set
*     in the template will be transferred. This implements a form of
*     defaulting, in which a Frame acquires attributes from the template, but
*     retains its original attributes (as the default) if new values have not
*     previously been explicitly set in the template.
*
*     Note that if the result Frame is a BodyFrame and a change of system
*     occurs as a result of overlaying its System attribute, then some of its
*     original attribute values may no longer be appropriate (e.g. the Title,
*     or attributes describing its axes). In this case, these will be cleared
*     before overlaying the new values.

*  Parameters:
*     template
*        Pointer to the template BodyFrame, for which values should have been
*        explicitly set for any attribute which is to be transferred.
*     template_axes
*        Pointer to an array of int, with one element for each axis of the
*        "result" Frame (see below). For each axis in the result frame, the
*        corresponding element of this array should contain the (zero-based)
*        index of the template axis to which it corresponds. This array is used
*        to establish from which template axis any axis-dependent attributes
*        should be obtained.
*
*        If any axis in the result Frame is not associated with a template
*        axis, the corresponding element of this array should be set to -1.
*
*        If a NULL pointer is supplied, the template and result axis
*        indicies are assumed to be identical.
*     result
*        Pointer to the Frame which is to receive the new attribute values.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     void
*/

/* Local Variables: */
   AstSkyFrame *temp;            /* Copy of the template */
   int axis;                     /* Loop counter for result axes */

/* Check the global error status. */
   if ( !astOK ) return;

/* If the result is not a BodyFrame, the systems used by this class mean
   nothing to it. So transfer the other attributes from a copy of the template
   that has no value for them. A reference position is not transferred either,
   and is cleared first so that it is not converted to another system. */
   if( !astIsABodyFrame( result ) ) {
      temp = astCopy( template );
      for( axis = 0; axis < 2; axis++ ) {
         astClearSkyRef( temp, axis );
         astClearSkyRefP( temp, axis );
      }
      astClearSystem( temp );
      astClearAlignSystem( temp );
      (*parent_overlay)( (AstFrame *) temp, template_axes, result, status );
      temp = astAnnul( temp );
      return;
   }

/* If the system will change, the text that describes the result and its axes
   is no longer appropriate, so clear it. Note, the system value will only be
   changed in the result if it has been set in the template. */
   if( astTestSystem( template ) &&
       astGetSystem( template ) != astGetSystem( result ) ) {
      ClearText( result, status );
   }

/* If the template needs an observer, and has one on the Earth, that observer
   replaces any other. This would be ignored if the result still had a value
   for an attribute that takes precedence over it. */
   if( astGetSystem( template ) == AST__STONYHURST && EARTHOBS( template ) ) {
      astClearSunObsDist( result );
      astClearSunObsLat( result );
      astClearSunObsLon( result );
   }

/* Invoke the parent class astOverlay method to transfer attributes inherited
   from the parent class. */
   (*parent_overlay)( template, template_axes, result, status );

/* Transfer the attributes of this class. */
   if( astTestBody( template ) ) astSetBody( result, astGetBody( template ) );
}

static void SetAttrib( AstObject *this_object, const char *setting, int *status ) {
/*
*  Name:
*     SetAttrib

*  Purpose:
*     Set an attribute value for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void SetAttrib( AstObject *this, const char *setting, int *status )

*  Class Membership:
*     BodyFrame member function (extends the astSetAttrib method inherited from
*     the SkyFrame class).

*  Description:
*     This function assigns an attribute value for a BodyFrame, the attribute
*     and its value being specified by means of a string of the form:
*
*        "attribute= value "
*
*     Here, "attribute" specifies the attribute name and should be in lower
*     case with no white space present. The value to the right of the "="
*     should be a suitable textual representation of the value to be assigned
*     and this will be interpreted according to the attribute's data type.
*     White space surrounding the value is only significant for string
*     attributes.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     setting
*        Pointer to a null terminated string specifying the new attribute
*        value.
*     status
*        Pointer to the inherited status variable.
*/

/* Local Variables: */
   AstBodyFrame *this;           /* Pointer to the BodyFrame structure */
   AstSystemType system;         /* The original System */
   int body;                     /* Offset of Body value string */
   int len;                      /* Length of setting string */
   int nc;                       /* Number of characters read by astSscanf */

/* Check the global error status. */
   if ( !astOK ) return;

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_object;

/* Obtain the length of the setting string. */
   len = (int) strlen( setting );

/* Test for each recognised attribute in turn, using "astSscanf" to parse
   the setting string and extract the attribute value (or an offset to it in
   the case of string values). In each case, use the value set in "nc" to
   check that the entire string was matched. Once a value has been obtained,
   use the appropriate method to set it. */

/* Body. */
/* ----- */
   if ( nc = 0, ( 0 == astSscanf( setting, "body=%n%*[^\n]%n", &body, &nc ) )
                && ( nc >= len ) ) {
      astSetBody( this, setting + body );

/* If the attribute is not recognised, pass it on to the parent method for
   further interpretation. */
   } else {
      system = astGetSystem( this );
      (*parent_setattrib)( this_object, setting, status );
      if( astGetSystem( this ) != system ) ClearText( (AstFrame *) this, status );
   }
}

static void SetSkyRefIs( AstSkyFrame *this, int value, int *status ) {
/*
*  Name:
*     SetSkyRefIs

*  Purpose:
*     Set a value for the SkyRefIs attribute of a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void SetSkyRefIs( AstSkyFrame *this, int value, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astSetSkyRefIs
*     method inherited from the SkyFrame class).

*  Description:
*     This function sets the SkyRefIs attribute, which selects offset
*     coordinates. These are not supported by a BodyFrame, so an error is
*     reported if they are selected.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     value
*        The new value.
*     status
*        Pointer to the inherited status variable.
*/

/* Check the global error status. */
   if ( !astOK ) return;

   if( value == AST__IGNORED_REF ) {
      (*parent_setskyrefis)( this, value, status );
   } else {
      astError( AST__ATTIN, "astSetSkyRefIs(%s): Offset coordinates are not "
                "supported by a %s, so the only allowed value of the SkyRefIs "
                "attribute is \"Ignored\".", status, astGetClass( this ),
                astGetClass( this ) );
   }
}

static AstMapping *SkyToBody( AstSkyFrame *sky, AstBodyFrame *body,
                              int *status ) {
/*
*  Name:
*     SkyToBody

*  Purpose:
*     Generate the Mapping from a SkyFrame to a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstMapping *SkyToBody( AstSkyFrame *sky, AstBodyFrame *body,
*                            int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the Mapping that converts the coordinates of a
*     SkyFrame into those of a BodyFrame. The direction is converted to a
*     position in the "FIXED" system for the observer, Epoch and radius of
*     the SkyFrame. That position is then converted to the system of the
*     BodyFrame as if it came from another BodyFrame.

*  Parameters:
*     sky
*        Pointer to the SkyFrame that describes the input coordinates. It
*        should have a value for each of the Epoch, the observer and the
*        radius that is set in either Frame (see TakeObservation).
*     body
*        Pointer to the BodyFrame that describes the output coordinates.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the Mapping. Its inputs and outputs are in the order of the
*     axes of the two Frames. NULL is returned, without error, if directions
*     in the SkyFrame cannot be converted to ICRS.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstBodyFrame *seen;           /* Fixed coordinates seen by the observer */
   AstFrame *frame;              /* ICRS Frame with values from "sky" */
   AstMapping *map1;             /* Mapping to ICRS */
   AstMapping *map2;             /* Mapping from ICRS to fixed coordinates */
   AstMapping *map3;             /* Mapping from fixed coordinates to "body" */
   AstMapping *result;           /* Returned Mapping */
   AstMapping *tmpmap;           /* Temporary Mapping pointer */
   AstPermMap *permmap;          /* Mapping that swaps two axes */
   AstSkyFrame *icrs;            /* Template for ICRS */
   const int icrs_axes[ 2 ] = { 0, 1 }; /* Axes of the ICRS template */
   const int perm[ 2 ] = { 1, 0 }; /* Axis permutation */
   int axes[ 2 ];                /* Longitude and latitude axes of "sky" */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Nothing is known about directions in an unknown system. */
   if( astGetSystem( sky ) == AST__UNKNOWN ) return NULL;

/* Initialise. */
   map1 = NULL;
   map3 = NULL;
   result = NULL;

/* Describe fixed coordinates on the same body, for the observation described
   by the SkyFrame. If the SkyFrame has no Epoch, use its default value, which
   depends on its System. */
   seen = astBodyFrame( "", status );
   if( astTestBody( body ) ) astSetBody( seen, astGetBody( body ) );
   TakeObservation( (AstSkyFrame *) seen, sky, status );
   if( astGetUseDefs( seen ) ) astSetEpoch( seen, astGetEpoch( sky ) );
   map2 = FromSky( seen, status );

/* Get the Mapping from the SkyFrame to ICRS (RA,Dec), as absolute coordinates
   even if the SkyFrame describes offsets. */
   icrs = astSkyFrame( "System=ICRS,AlignSystem=ICRS,SkyRefIs=Ignored",
                       status );
   axes[ 0 ] = astGetLonAxis( sky );
   axes[ 1 ] = 1 - axes[ 0 ];
   frame = NULL;
   if( astSubFrame( sky, icrs, 2, axes, icrs_axes, &map1, &frame ) ) {

/* Allow for a different system, or a different date, in the BodyFrame. */
      map3 = MakeMapping( seen, body, astGetAlignSystem( body ), status );

/* Join the three together. */
      if( astOK ) {
         tmpmap = (AstMapping *) astCmpMap( map1, map2, 1, "", status );
         result = (AstMapping *) astCmpMap( tmpmap, map3, 1, "", status );
         tmpmap = astAnnul( tmpmap );

/* The result is a (longitude,latitude) pair. Swap them if the axes of the
   BodyFrame are in the other order. */
         if( astGetLonAxis( body ) == 1 ) {
            permmap = astPermMap( 2, perm, 2, perm, NULL, "", status );
            tmpmap = (AstMapping *) astCmpMap( result, permmap, 1, "",
                                               status );
            (void) astAnnul( result );
            result = tmpmap;
            permmap = astAnnul( permmap );
         }
      }
   }

/* Free resources. */
   if( frame ) frame = astAnnul( frame );
   if( map1 ) map1 = astAnnul( map1 );
   if( map2 ) map2 = astAnnul( map2 );
   if( map3 ) map3 = astAnnul( map3 );
   icrs = astAnnul( icrs );
   seen = astAnnul( seen );

/* If an error occurred, annul the returned Mapping. */
   if( !astOK && result ) result = astAnnul( result );

/* Return the result. */
   return result;
}

static int SubFrame( AstFrame *target_frame, AstFrame *template,
                     int result_naxes, const int *target_axes,
                     const int *template_axes, AstMapping **map,
                     AstFrame **result, int *status ) {
/*
*  Name:
*     SubFrame

*  Purpose:
*     Select axes from a BodyFrame and convert to the new coordinate system.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int SubFrame( AstFrame *target, AstFrame *template,
*                   int result_naxes, const int *target_axes,
*                   const int *template_axes, AstMapping **map,
*                   AstFrame **result, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the protected astSubFrame method
*     inherited from the SkyFrame class).

*  Description:
*     This function selects a requested sub-set (or super-set) of the axes from
*     a BodyFrame and creates a new Frame with copies of the selected axes
*     assembled in the requested order. It then optionally overlays the
*     attributes of a "template" Frame on to the result. It returns both the
*     resulting Frame and a Mapping that describes how to convert between the
*     coordinate systems described by the target and result Frames. If
*     necessary, this Mapping takes account of any differences in the Frames'
*     attributes due to the influence of the template.

*  Parameters:
*     target
*        Pointer to the target BodyFrame, from which axes are to be selected.
*     template
*        Pointer to the template Frame, from which new attributes for the
*        result Frame are to be obtained. Optionally, this may be NULL, in
*        which case no overlaying of template attributes will be performed.
*     result_naxes
*        Number of axes to be selected from the target Frame. This number may
*        be greater than or less than the number of axes in this Frame (or
*        equal).
*     target_axes
*        Pointer to an array of int with result_naxes elements, giving a list
*        of the (zero-based) axis indices of the axes to be selected from the
*        target BodyFrame. The order in which these are given determines the
*        order in which the axes appear in the result Frame. If any of the
*        values in this array is set to -1, the corresponding result axis will
*        not be derived from the target Frame, but will be assigned default
*        attributes instead.
*     template_axes
*        Pointer to an array of int with result_naxes elements. This should
*        contain a list of the template axes (given as zero-based axis indices)
*        with which the axes of the result Frame are to be associated. This
*        array determines which axes are used when overlaying axis-dependent
*        attributes of the template on to the result. If any element of this
*        array is set to -1, the corresponding result axis will not receive any
*        template attributes.
*
*        If the template argument is given as NULL, this array is not used and
*        a NULL pointer may also be supplied here.
*     map
*        Address of a location to receive a pointer to the returned Mapping.
*        The forward transformation of this Mapping will describe how to
*        convert coordinates from the coordinate system described by the target
*        BodyFrame to that described by the result Frame. The inverse
*        transformation will convert in the opposite direction.
*     result
*        Address of a location to receive a pointer to the result Frame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     A non-zero value is returned if coordinate conversion is possible
*     between the target and the result Frame. Otherwise zero is returned and
*     *map and *result are returned as NULL (but this will not in itself
*     result in an error condition).

*  Notes:
*     -  A value of zero will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.

*  Implementation Notes:
*     -  The result is a BodyFrame only if both axes of the target BodyFrame,
*     and no others, are selected. For any other selection, the result is a
*     basic Frame, as for a SkyFrame.
*     -  If the template describes directions on the sky, the result is a
*     SkyFrame. Both axes of the target must then be selected.
*/

/* Local Variables: */
   AstBodyFrame *target;         /* Pointer to target BodyFrame structure */
   AstMapping *tmpmap;           /* Temporary Mapping pointer */
   AstPermMap *permmap;          /* Pointer to PermMap */
   AstSystemType align_sys;      /* System in which to align the BodyFrames */
   int both;                     /* Are just the two axes selected? */
   int match;                    /* Coordinate conversion is possible? */
   int perm[ 2 ];                /* Permutation array for axis swap */
   int result_swap;              /* Swap result BodyFrame coordinates? */
   int target_swap;              /* Swap target BodyFrame coordinates? */

/* Initialise the returned values. */
   *map = NULL;
   *result = NULL;
   match = 0;

/* Check the global error status. */
   if ( !astOK ) return match;

/* Obtain a pointer to the target BodyFrame structure. */
   target = (AstBodyFrame *) target_frame;

/* See if both target axes, and no others, are selected. */
   both = ( result_naxes == 2 &&
            ( ( target_axes[ 0 ] == 0 && target_axes[ 1 ] == 1 ) ||
              ( target_axes[ 0 ] == 1 && target_axes[ 1 ] == 0 ) ) );

/* A position on a body can be converted to a direction on the sky, but one of
   its coordinates cannot be. */
   if( template && ISSKY( template ) ) {
      return both ? CrossMatch( target_frame, template, target_axes,
                                template_axes, map, result, status ) : 0;
   }

/* If both target axes are not selected, or if others are, the parent method
   returns a basic Frame which retains the default attributes of the axes. */
   if ( !both ) {
      return (*parent_subframe)( target_frame, template, result_naxes,
                                 target_axes, template_axes, map, result,
                                 status );
   }

/* Form the result from a copy of the target and then permute its axes
   into the order required. */
   *result = astCopy( target );
   astPermAxes( *result, target_axes );

/* If required, overlay the template attributes on to the result BodyFrame. */
   if ( template ) astOverlay( template, template_axes, *result );

/* Get the system in which to align the two BodyFrames, and the Mapping between
   them. */
   align_sys = MatchSystem( target, template, (AstBodyFrame *) *result,
                            status );
   *map = MakeMapping( target, (AstBodyFrame *) *result, align_sys, status );
   match = ( *map != NULL );

/* The Mapping expects coordinate values to be supplied in
   (longitude,latitude) pairs. Test whether we need to swap the order of the
   target BodyFrame coordinates to conform with this. */
   if ( astOK && match ) {
      target_swap = ( astValidateAxis( target, 0, 1, "astSubFrame" ) != 0 );

/* Coordinates will also be delivered in (longitude,latitude) pairs, so check
   to see whether the result BodyFrame coordinate order should be swapped. */
      result_swap = ( target_swap != ( target_axes[ 0 ] != 0 ) );

/* If either set of coordinates needs swapping, create a PermMap that
   will swap a pair of coordinates. */
      permmap = NULL;
      if ( target_swap || result_swap ) {
         perm[ 0 ] = 1;
         perm[ 1 ] = 0;
         permmap = astPermMap( 2, perm, 2, perm, NULL, "", status );
      }

/* If necessary, prefix this PermMap to the main Mapping. */
      if ( target_swap ) {
         tmpmap = (AstMapping *) astCmpMap( permmap, *map, 1, "", status );
         *map = astAnnul( *map );
         *map = tmpmap;
      }

/* Also, if necessary, append it to the main Mapping. */
      if ( result_swap ) {
         tmpmap = (AstMapping *) astCmpMap( *map, permmap, 1, "", status );
         *map = astAnnul( *map );
         *map = tmpmap;
      }

/* Annul the pointer to the PermMap (if created). */
      if ( permmap ) permmap = astAnnul( permmap );
   }

/* Ensure the returned Frame does not have active units. */
   astSetActiveUnit( *result, 0 );

/* If an error occurred or no match was found, annul the returned
   objects and reset the returned result. */
   if ( !astOK || !match ) {
      if( *map ) *map = astAnnul( *map );
      if( *result ) *result = astAnnul( *result );
      match = 0;
   }

/* Return the result. */
   return match;
}

static AstSystemType SystemCode( AstFrame *this, const char *system, int *status ) {
/*
*  Name:
*     SystemCode

*  Purpose:
*     Convert a string into a coordinate system type code.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstSystemType SystemCode( AstFrame *this, const char *system, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astSystemCode method
*     inherited from the SkyFrame class).

*  Description:
*     This function converts a string used for the external description of a
*     coordinate system into a BodyFrame coordinate system type code (System
*     attribute value). It is the inverse of the astSystemString function.

*  Parameters:
*     this
*        The Frame.
*     system
*        Pointer to a constant null-terminated string containing the
*        external description of the coordinate system.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The System type code.

*  Notes:
*     - A value of AST__BADSYSTEM is returned if the coordinate system
*     description was not recognised. This does not produce an error.
*     - A value of AST__BADSYSTEM is also returned if this function
*     is invoked with the global error status set or if it should fail
*     for any reason.
*/

/* Local Variables: */
   AstSystemType result;         /* Result value to return */

/* Initialise. */
   result = AST__BADSYSTEM;

/* Check the global error status. */
   if ( !astOK ) return result;

/* Match the "system" string against each possibility and assign the
   result. */
   if ( astChrMatch( "FIXED", system ) ||
        astChrMatch( "CARRINGTON", system ) ) {
      result = AST__BODYFIX;

   } else if ( astChrMatch( "STONYHURST", system ) ) {
      result = AST__STONYHURST;
   }

/* Return the result. */
   return result;
}

static const char *SystemString( AstFrame *this, AstSystemType system, int *status ) {
/*
*  Name:
*     SystemString

*  Purpose:
*     Convert a coordinate system type code into a string.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     const char *SystemString( AstFrame *this, AstSystemType system, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astSystemString method
*     inherited from the SkyFrame class).

*  Description:
*     This function converts a BodyFrame coordinate system type code
*     (System attribute value) into a string suitable for use as an
*     external representation of the coordinate system type.

*  Parameters:
*     this
*        The Frame.
*     system
*        The coordinate system type code.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to a constant null-terminated string containing the
*     textual equivalent of the type code supplied.

*  Notes:
*     - A NULL pointer value is returned if the coordinate system
*     code was not recognised. This does not produce an error.
*     - A NULL pointer value is also returned if this function is
*     invoked with the global error status set or if it should fail
*     for any reason.
*/

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* Match the "system" value against each possibility and return a
   string pointer. */
   if( system == AST__BODYFIX ) return "FIXED";
   if( system == AST__STONYHURST ) return "STONYHURST";
   return NULL;
}

static void TakeObservation( AstSkyFrame *this, AstSkyFrame *other,
                             int *status ) {
/*
*  Name:
*     TakeObservation

*  Purpose:
*     Complete the description of an observation, using another Frame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void TakeObservation( AstSkyFrame *this, AstSkyFrame *other,
*                           int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     A direction on the sky and a position on a body are related by the date
*     of an observation, the position of the observer and the radius of the
*     body. This function sets each of these in a Frame that has no value for
*     it, if another Frame has one.
*
*     The position of the observer is given by several attributes. They are
*     all taken from the other Frame, or none of them are. Dtai and Dut1 are
*     corrections for a given date, so they are only taken with the Epoch.
*
*     UseDefs is set to zero if it is zero in the other Frame, so that neither
*     Frame gets a default value that it does not allow.

*  Parameters:
*     this
*        Pointer to the Frame to be changed. This may be a BodyFrame or any
*        other SkyFrame.
*     other
*        Pointer to the Frame from which values are taken. This may be a
*        BodyFrame or any other SkyFrame.
*     status
*        Pointer to the inherited status variable.
*/

/* Check the global error status. */
   if ( !astOK ) return;

/* Define a macro that transfers the value of an attribute if it is set in the
   other Frame. */
#define TAKE(attr) \
   if( astTest##attr( other ) ) astSet##attr( this, astGet##attr( other ) );

/* The date. */
   if( !astTestEpoch( this ) && astTestEpoch( other ) ) {
      TAKE(Epoch)
      if( !astTestDtai( this ) ) TAKE(Dtai)
      if( !astTestDut1( this ) ) TAKE(Dut1)
   }

/* The observer. If this Frame has none, any value that it has for one of the
   attributes is part of an incomplete position on the Earth. An observer in
   space does not replace it, since it is ignored. */
   if( !HASOBS( this ) && HASOBS( other ) ) {
      if( SUNOBS( other ) ) {
         TAKE(SunObsLon)
         TAKE(SunObsLat)
         TAKE(SunObsDist)
      } else {
         astClearObsAlt( this );
         TAKE(ObsLon)
         TAKE(ObsLat)
         TAKE(ObsAlt)
      }
   }

/* The radius. */
   if( !astTestSunRadius( this ) ) TAKE(SunRadius)

/* Are default values allowed? */
   if( !astGetUseDefs( other ) ) astSetUseDefs( this, 0 );

/* Undefine macros local to this function. */
#undef TAKE
}

static int TestAttrib( AstObject *this_object, const char *attrib, int *status ) {
/*
*  Name:
*     TestAttrib

*  Purpose:
*     Test if a specified attribute value is set for a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     int TestAttrib( AstObject *this, const char *attrib, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astTestAttrib protected
*     method inherited from the SkyFrame class).

*  Description:
*     This function returns a boolean result (0 or 1) to indicate whether
*     a value has been set for one of a BodyFrame's attributes.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     attrib
*        Pointer to a null-terminated string specifying the attribute
*        name.  This should be in lower case with no surrounding white
*        space.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     One if a value has been set, otherwise zero.

*  Notes:
*     - A value of zero will be returned if this function is invoked
*     with the global status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstBodyFrame *this;           /* Pointer to the BodyFrame structure */
   int result;                   /* Result value to return */

/* Initialise. */
   result = 0;

/* Check the global error status. */
   if ( !astOK ) return result;

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_object;

/* Check the attribute name and test the appropriate attribute. */

/* Body. */
/* ----- */
   if ( !strcmp( attrib, "body" ) ) {
      result = astTestBody( this );

/* If the attribute is not recognised, pass it on to the parent method
   for further interpretation. */
   } else {
      result = (*parent_testattrib)( this_object, attrib, status );
   }

/* Return the result, */
   return result;
}

static AstMapping *ToFixed( AstBodyFrame *this, int *status ) {
/*
*  Name:
*     ToFixed

*  Purpose:
*     Get the Mapping from a BodyFrame to coordinates fixed in the body.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstMapping *ToFixed( AstBodyFrame *this, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the Mapping from the coordinates described by a
*     BodyFrame to the "FIXED" system of its body. The latter has
*     planetocentric latitudes (the angle at the centre of the body between
*     the position and the equator), and longitudes that increase
*     anti-clockwise when seen from above the north pole.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the Mapping. Its inputs and outputs are (longitude,latitude)
*     pairs in radians, whatever the order of the axes of the BodyFrame.
*     Longitudes are not normalised.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstMapping *result;           /* Returned Mapping */
   AstSystemType system;         /* Code identifying type of coordinates */
   double shift[ 2 ];            /* Difference in longitude and latitude */

/* Initialise. */
   result = NULL;

/* Check the global error status. */
   if ( !astOK ) return result;

   system = astGetSystem( this );
   if( system == AST__BODYFIX ) {
      result = (AstMapping *) astUnitMap( 2, "", status );

/* Stonyhurst longitudes are measured from the meridian that faces the Earth.
   A plain shift, rather than a Mapping that also normalises the result, can be
   merged with, or cancelled by, another one. */
   } else if( system == AST__STONYHURST ) {
      VerifyAttrs( this, 0, status );
      shift[ 0 ] = Meridian( this, status );
      shift[ 1 ] = 0.0;
      result = (AstMapping *) astShiftMap( 2, shift, "", status );

/* Report an error if the coordinate system was not recognised. */
   } else if( astOK ) {
      astError( AST__SCSIN, "astSubFrame(%s): Corrupt %s contains invalid "
                "coordinate system identification code (%d).", status,
                astGetClass( this ), astGetClass( this ), (int) system );
   }

/* If an error occurred, annul the returned Mapping. */
   if( !astOK && result ) result = astAnnul( result );

/* Return the result. */
   return result;
}

static AstMapping *ToSystem( AstBodyFrame *this, AstSystemType system,
                             int *status ) {
/*
*  Name:
*     ToSystem

*  Purpose:
*     Get the Mapping from a BodyFrame to another system on the same body.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstMapping *ToSystem( AstBodyFrame *this, AstSystemType system,
*                           int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     This function returns the Mapping from the coordinates described by a
*     BodyFrame to those that it would describe if its System attribute were
*     changed and all its other attributes were left as they are.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     system
*        The other system.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     Pointer to the Mapping. Its inputs and outputs are (longitude,latitude)
*     pairs in radians, whatever the order of the axes of the BodyFrame.

*  Notes:
*     -  A NULL pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*/

/* Local Variables: */
   AstBodyFrame *other;          /* BodyFrame that uses the other system */
   AstMapping *map1;             /* Mapping to the FIXED system */
   AstMapping *map2;             /* Mapping from the FIXED system */
   AstMapping *result;           /* Returned Mapping */
   int axis;                     /* Axis index */

/* Check the global error status. */
   if ( !astOK ) return NULL;

/* If the system is the same, no attribute value is needed. */
   if( astGetSystem( this ) == system ) {
      return (AstMapping *) astUnitMap( 2, "", status );
   }

/* Take a copy that uses the other system. Clear any reference position, to
   avoid the need to convert it. */
   other = astCopy( this );
   for( axis = 0; axis < 2; axis++ ) {
      astClearSkyRef( other, axis );
      astClearSkyRefP( other, axis );
   }
   astSetSystem( other, system );

/* Go through the fixed system. */
   map1 = ToFixed( this, status );
   map2 = ToFixed( other, status );
   result = NULL;
   if( astOK ) {
      astInvert( map2 );
      result = (AstMapping *) astCmpMap( map1, map2, 1, "", status );
   }

/* Free resources. */
   if( map1 ) map1 = astAnnul( map1 );
   if( map2 ) map2 = astAnnul( map2 );
   if( other ) other = astAnnul( other );

/* Return the result. */
   return result;
}

static AstSystemType ValidateSystem( AstFrame *this, AstSystemType system,
                                     const char *method, int *status ) {
/*
*  Name:
*     ValidateSystem

*  Purpose:
*     Validate a value for a BodyFrame's System attribute.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstSystemType ValidateSystem( AstFrame *this, AstSystemType system,
*                                   const char *method, int *status )

*  Class Membership:
*     BodyFrame member function (over-rides the astValidateSystem method
*     inherited from the SkyFrame class).

*  Description:
*     This function checks the validity of the supplied system value.
*     If the value is valid, it is returned unchanged. Otherwise, an
*     error is reported and a value of AST__BADSYSTEM is returned.

*  Parameters:
*     this
*        Pointer to the Frame.
*     system
*        The system value to be checked.
*     method
*        Pointer to a constant null-terminated character string
*        containing the name of the method that invoked this function
*        to validate a system. This method name is used solely
*        for constructing error messages.
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The validated system value.

*  Notes:
*     - A value of AST__BADSYSTEM will be returned if this function is invoked
*     with the global error status set, or if it should fail for any
*     reason.
*/

/* Check the global error status. */
   if ( !astOK ) return AST__BADSYSTEM;

/* If the value is out of bounds, report an error. */
   if ( system < FIRST_SYSTEM || system > LAST_SYSTEM ) {
      astError( AST__AXIIN, "%s(%s): Bad value (%d) given for the System "
                "or AlignSystem attribute of a %s.", status, method,
                astGetClass( this ), (int) system, astGetClass( this ) );
      system = AST__BADSYSTEM;
   }

/* Return the result. */
   return system;
}

static void VerifyAttrs( AstBodyFrame *this, int sky, int *status ) {
/*
*  Name:
*     VerifyAttrs

*  Purpose:
*     Verify that usable attribute values are available.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     void VerifyAttrs( AstBodyFrame *this, int sky, int *status )

*  Class Membership:
*     BodyFrame member function.

*  Description:
*     If the UseDefs attribute of a BodyFrame is zero (indicating that
*     default values should not be used for attributes), this function reports
*     an error if no value has been set for an attribute that is needed.
*
*     The Epoch and the distance of the observer from the Sun define Stonyhurst
*     longitudes. The direction of the observer has no effect on them, but is
*     needed as well to convert to or from directions on the sky. The observer
*     is given by SunObsLon, SunObsLat and SunObsDist, or by ObsLon and ObsLat
*     if the observer is on the Earth.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     sky
*        If non-zero, the values are needed for a conversion between positions
*        on the body and directions on the sky. Otherwise, they are needed for
*        a conversion between two systems on the body.
*     status
*        Pointer to the inherited status variable.
*/

/* Local Variables: */
   const char *text;             /* Description of the missing attribute */

/* Check the global error status. */
   if ( !astOK ) return;

/* If defaults may be used, all attributes have usable values. */
   if( astGetUseDefs( this ) ) return;

   text = NULL;
   if( !astTestEpoch( this ) ) {
      text = "\"Epoch\" attribute (epoch of observation)";
   } else if( SUNOBS( this ) ) {
      if( sky && !astTestSunObsLon( this ) ) {
         text = "\"SunObsLon\" attribute (Stonyhurst longitude of the "
                "observer)";
      } else if( sky && !astTestSunObsLat( this ) ) {
         text = "\"SunObsLat\" attribute (heliographic latitude of the "
                "observer)";
      } else if( !astTestSunObsDist( this ) ) {
         text = "\"SunObsDist\" attribute (distance from the Sun to the "
                "observer)";
      }
   } else if( !EARTHOBS( this ) ) {
      text = sky ?
             "\"SunObsLon\", \"SunObsLat\" and \"SunObsDist\" attributes "
             "(position of the observer), or for the \"ObsLon\" and "
             "\"ObsLat\" attributes," :
             "\"SunObsDist\" attribute (distance from the Sun to the "
             "observer), or for the \"ObsLon\" and \"ObsLat\" attributes,";
   }

   if( text && astOK ) {
      if( sky ) {
         astError( AST__NOVAL, "astMatch(%s): Cannot convert between "
                   "directions on the sky and positions on the surface of the "
                   "%s.", status, astGetClass( this ), astGetBody( this ) );
      } else {
         astError( AST__NOVAL, "astSubFrame(%s): Cannot convert between "
                   "Stonyhurst and Carrington heliographic coordinates.",
                   status, astGetClass( this ) );
      }
      astError( AST__NOVAL, "No value has been set for the %s in the "
                "supplied %s.", status, text,
                sky ? "Frames" : astGetClass( this ) );
   }
}

/* Functions which access class attributes. */
/* ---------------------------------------- */
/* Implement member functions to access the attributes associated with this
   class using the macros defined for this purpose in the "object.h" file. */

/*
*att++
*  Name:
*     Body

*  Purpose:
*     The body whose surface is described by a BodyFrame.

*  Type:
*     Public attribute.

*  Synopsis:
*     String.

*  Description:
*     This attribute gives the name of the body in the solar system to whose
*     surface the coordinates described by a BodyFrame refer. The only value
*     that is currently supported is "Sun", which is also the default. An
*     error is reported if any other value is set. Case is ignored when a
*     value is set.

*  Applicability:
*     BodyFrame
*        All BodyFrames have this attribute.
*att--
*/
/* The Body value is NULL if it is not set. */
astMAKE_CLEAR(BodyFrame,Body,body,NULL)
astMAKE_GET(BodyFrame,Body,const char *,NULL,( this->body ? this->body :
                                                            bodies[ 0 ] ))
astMAKE_TEST(BodyFrame,Body,( this->body != NULL ))

static void SetBody( AstBodyFrame *this, const char *value, int *status ) {
/*
*+
*  Name:
*     astSetBody

*  Purpose:
*     Set the Body attribute for a BodyFrame.

*  Type:
*     Protected virtual function.

*  Synopsis:
*     #include "bodyframe.h"
*     void astSetBody( AstBodyFrame *this, const char *value )

*  Class Membership:
*     BodyFrame method.

*  Description:
*     This function sets a new value for the Body attribute. If the body is
*     not supported, an error is reported and the attribute is left unchanged.

*  Parameters:
*     this
*        Pointer to the BodyFrame.
*     value
*        The name of the body.
*-
*/

/* Local Variables: */
   const char *body;             /* Name in the list of supported bodies */

/* Check the global error status. */
   if ( !astOK ) return;

   body = FindBody( value, status );
   if( body ) {
      this->body = body;
   } else {
      astError( AST__ATTIN, "astSetBody(%s): The body \"%s\" is not "
                "supported by the %s class.", status, astGetClass( this ),
                value, astGetClass( this ) );
   }
}
void astSetBody_( AstBodyFrame *this, const char *value, int *status ) {
   if ( !astOK ) return;
   (**astMEMBER(this,BodyFrame,SetBody))( this, value, status );
}

/* Copy constructor. */
/* ----------------- */
/* None needed. The Body component points to a static string. */

/* Destructor. */
/* ----------- */
/* None needed */

/* Dump function. */
/* -------------- */
static void Dump( AstObject *this_object, AstChannel *channel, int *status ) {
/*
*  Name:
*     Dump

*  Purpose:
*     Dump function for BodyFrame objects.

*  Type:
*     Private function.

*  Synopsis:
*     void Dump( AstObject *this, AstChannel *channel, int *status )

*  Description:
*     This function implements the Dump function which writes out data
*     for the BodyFrame class to an output Channel.

*  Parameters:
*     this
*        Pointer to the BodyFrame whose data are being written.
*     channel
*        Pointer to the Channel to which the data are being written.
*     status
*        Pointer to the inherited status variable.
*/

/* Local Variables: */
   AstBodyFrame *this;           /* Pointer to the BodyFrame structure */
   const char *sval;             /* Attribute value */
   int set;                      /* Is attribute set? */

/* Check the global error status. */
   if ( !astOK ) return;

/* Obtain a pointer to the BodyFrame structure. */
   this = (AstBodyFrame *) this_object;

/* In the case of attributes, we first use the appropriate (private)
   Test...  member function to see if they are set. If so, we then use
   the (private) Get... function to obtain the value to be written
   out.

   For attributes which are not set, we use the astGet... method to
   obtain the value instead. This will supply a default value
   (possibly provided by a derived class which over-rides this method)
   which is more useful to a human reader as it corresponds to the
   actual default attribute value.  Since "set" will be zero, these
   values are for information only and will not be read back. */

/* Body. */
/* ----- */
   set = TestBody( this, status );
   sval = set ? GetBody( this, status ) : astGetBody( this );
   astWriteString( channel, "Body", set, 1, sval,
                   "Body whose surface is described" );
}

/* Standard class functions. */
/* ========================= */
/* Implement the astIsABodyFrame and astCheckBodyFrame functions using the
   macros defined for this purpose in the "object.h" header file. */
astMAKE_ISA(BodyFrame,SkyFrame)
astMAKE_CHECK(BodyFrame)

AstBodyFrame *astBodyFrame_( const char *options, int *status, ...) {
/*
*++
*  Name:
c     astBodyFrame
f     AST_BODYFRAME

*  Purpose:
*     Create a BodyFrame.

*  Type:
*     Public function.

*  Synopsis:
c     #include "bodyframe.h"
c     AstBodyFrame *astBodyFrame( const char *options, ... )
f     RESULT = AST_BODYFRAME( OPTIONS, STATUS )

*  Class Membership:
*     BodyFrame constructor.

*  Description:
*     This function creates a new BodyFrame and optionally initialises its
*     attributes.
*
*     A BodyFrame is a specialised form of SkyFrame which describes
*     positions on the surface of a body in the solar system, rather than
*     directions on the sky. The only body that is currently supported is
*     the Sun. The System attribute selects between Carrington longitudes,
*     which are measured from a meridian that rotates with the Sun, and
*     Stonyhurst longitudes, which are measured from the meridian that faces
*     the Earth.

*  Parameters:
c     options
f     OPTIONS = CHARACTER * ( * ) (Given)
c        Pointer to a null-terminated string containing an optional
c        comma-separated list of attribute assignments to be used for
c        initialising the new BodyFrame. The syntax used is identical to
c        that for the astSet function and may include "printf" format
c        specifiers identified by "%" symbols in the normal way.
c        If no initialisation is required, a zero-length string may be
c        supplied.
f        A character string containing an optional comma-separated
f        list of attribute assignments to be used for initialising the
f        new BodyFrame. The syntax used is identical to that for the
f        AST_SET routine. If no initialisation is required, a blank
f        value may be supplied.
c     ...
c        If the "options" string contains "%" format specifiers, then
c        an optional list of additional arguments may follow it in
c        order to supply values to be substituted for these
c        specifiers. The rules for supplying these are identical to
c        those for the astSet function (and for the C "printf"
c        function).
f     STATUS = INTEGER (Given and Returned)
f        The global status.

*  Returned Value:
c     astBodyFrame()
f     AST_BODYFRAME = INTEGER
*        A pointer to the new BodyFrame.

*  Examples:
c     frame = astBodyFrame( "" );
c        Creates a BodyFrame that describes Carrington longitude and
c        latitude on the surface of the Sun.
c     frame = astBodyFrame( "System=STONYHURST,Epoch=2022-OCT-24 19:47:33" );
c        Creates a BodyFrame that describes positions relative to the
c        meridian that faced the Earth at the given time.
f     FRAME = AST_BODYFRAME( ' ', STATUS )
f        Creates a BodyFrame that describes Carrington longitude and
f        latitude on the surface of the Sun.
f     FRAME = AST_BODYFRAME( 'System=STONYHURST,Epoch=2022-OCT-24 19:47:33',
f    :                       STATUS )
f        Creates a BodyFrame that describes positions relative to the
f        meridian that faced the Earth at the given time.

*  Notes:
*     - A null Object pointer (AST__NULL) will be returned if this
c     function is invoked with the AST error status set, or if it
f     function is invoked with STATUS set to an error value, or if it
*     should fail for any reason.
*--
*/

/* Local Variables: */
   astDECLARE_GLOBALS            /* Pointer to thread-specific global data */
   AstBodyFrame *new;            /* Pointer to new BodyFrame */
   va_list args;                 /* Variable argument list */

/* Get a pointer to the thread specific global data structure. */
   astGET_GLOBALS(NULL);

/* Check the global status. */
   if ( !astOK ) return NULL;

/* Initialise the BodyFrame, allocating memory and initialising the
   virtual function table as well if necessary. */
   new = astInitBodyFrame( NULL, sizeof( AstBodyFrame ), !class_init,
                           &class_vtab, "BodyFrame" );

/* If successful, note that the virtual function table has been
   initialised. */
   if ( astOK ) {
      class_init = 1;

/* Obtain the variable argument list and pass it along with the options string
   to the astVSet method to initialise the new BodyFrame's attributes. */
      va_start( args, status );
      astVSet( new, options, NULL, args );
      va_end( args );

/* If an error occurred, clean up by deleting the new object. */
      if ( !astOK ) new = astDelete( new );
   }

/* Return a pointer to the new BodyFrame. */
   return new;
}

AstBodyFrame *astBodyFrameId_( const char *options, ... ) {
/*
*  Name:
*     astBodyFrameId_

*  Purpose:
*     Create a BodyFrame.

*  Type:
*     Private function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstBodyFrame *astBodyFrameId_( const char *options, ... )

*  Class Membership:
*     BodyFrame constructor.

*  Description:
*     This function implements the external (public) interface to the
*     astBodyFrame constructor function. It returns an ID value (instead
*     of a true C pointer) to external users, and must be provided
*     because astBodyFrame_ has a variable argument list which cannot be
*     encapsulated in a macro (where this conversion would otherwise
*     occur).
*
*     The variable argument list also prevents this function from
*     invoking astBodyFrame_ directly, so it must be a re-implementation
*     of it in all respects, except for the final conversion of the
*     result to an ID value.

*  Parameters:
*     As for astBodyFrame_.

*  Returned Value:
*     The ID value associated with the new BodyFrame.
*/

/* Local Variables: */
   astDECLARE_GLOBALS            /* Pointer to thread-specific global data */
   AstBodyFrame *new;            /* Pointer to new BodyFrame */
   va_list args;                 /* Variable argument list */
   int *status;                  /* Pointer to inherited status value */

/* Get a pointer to the inherited status value. */
   status = astGetStatusPtr;

/* Get a pointer to the thread specific global data structure. */
   astGET_GLOBALS(NULL);

/* Check the global status. */
   if ( !astOK ) return NULL;

/* Initialise the BodyFrame, allocating memory and initialising the
   virtual function table as well if necessary. */
   new = astInitBodyFrame( NULL, sizeof( AstBodyFrame ), !class_init,
                           &class_vtab, "BodyFrame" );

/* If successful, note that the virtual function table has been
   initialised. */
   if ( astOK ) {
      class_init = 1;

/* Obtain the variable argument list and pass it along with the options string
   to the astVSet method to initialise the new BodyFrame's attributes. */
      va_start( args, options );
      astVSet( new, options, NULL, args );
      va_end( args );

/* If an error occurred, clean up by deleting the new object. */
      if ( !astOK ) new = astDelete( new );
   }

/* Return an ID value for the new BodyFrame. */
   return astMakeId( new );
}

AstBodyFrame *astInitBodyFrame_( void *mem, size_t size, int init,
                                 AstBodyFrameVtab *vtab, const char *name,
                                 int *status ) {
/*
*+
*  Name:
*     astInitBodyFrame

*  Purpose:
*     Initialise a BodyFrame.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstBodyFrame *astInitBodyFrame( void *mem, size_t size, int init,
*                                     AstBodyFrameVtab *vtab, const char *name )

*  Class Membership:
*     BodyFrame initialiser.

*  Description:
*     This function is provided for use by class implementations to initialise
*     a new BodyFrame object. It allocates memory (if necessary) to accommodate
*     the BodyFrame plus any additional data associated with the derived class.
*     It then initialises a BodyFrame structure at the start of this memory. If
*     the "init" flag is set, it also initialises the contents of a virtual
*     function table for a BodyFrame at the start of the memory passed via the
*     "vtab" parameter.

*  Parameters:
*     mem
*        A pointer to the memory in which the BodyFrame is to be initialised.
*        This must be of sufficient size to accommodate the BodyFrame data
*        (sizeof(BodyFrame)) plus any data used by the derived class. If a value
*        of NULL is given, this function will allocate the memory itself using
*        the "size" parameter to determine its size.
*     size
*        The amount of memory used by the BodyFrame (plus derived class data).
*        This will be used to allocate memory if a value of NULL is given for
*        the "mem" parameter. This value is also stored in the BodyFrame
*        structure, so a valid value must be supplied even if not required for
*        allocating memory.
*     init
*        A logical flag indicating if the BodyFrame's virtual function table is
*        to be initialised. If this value is non-zero, the virtual function
*        table will be initialised by this function.
*     vtab
*        Pointer to the start of the virtual function table to be associated
*        with the new BodyFrame.
*     name
*        Pointer to a constant null-terminated character string which contains
*        the name of the class to which the new object belongs (it is this
*        pointer value that will subsequently be returned by the astGetClass
*        method).

*  Returned Value:
*     A pointer to the new BodyFrame.

*  Notes:
*     -  A null pointer will be returned if this function is invoked with the
*     global error status set, or if it should fail for any reason.
*-
*/

/* Local Variables: */
   AstBodyFrame *new;            /* Pointer to new BodyFrame */

/* Check the global status. */
   if ( !astOK ) return NULL;

/* If necessary, initialise the virtual function table. */
   if ( init ) astInitBodyFrameVtab( vtab, name );

/* Initialise a SkyFrame structure (the parent class) as the first component
   within the BodyFrame structure, allocating memory if necessary. */
   new = (AstBodyFrame *) astInitSkyFrame( mem, size, 0,
                                           (AstSkyFrameVtab *) vtab, name );
   if ( astOK ) {

/* Initialise the BodyFrame data. */
/* ------------------------------ */
      new->body = NULL;

/* If an error occurred, clean up by deleting the new BodyFrame. */
      if ( !astOK ) new = astDelete( new );
   }

/* Return a pointer to the new BodyFrame. */
   return new;
}

AstBodyFrame *astLoadBodyFrame_( void *mem, size_t size,
                                 AstBodyFrameVtab *vtab, const char *name,
                                 AstChannel *channel, int *status ) {
/*
*+
*  Name:
*     astLoadBodyFrame

*  Purpose:
*     Load a BodyFrame.

*  Type:
*     Protected function.

*  Synopsis:
*     #include "bodyframe.h"
*     AstBodyFrame *astLoadBodyFrame( void *mem, size_t size,
*                                     AstBodyFrameVtab *vtab, const char *name,
*                                     AstChannel *channel )

*  Class Membership:
*     BodyFrame loader.

*  Description:
*     This function is provided to load a new BodyFrame using data read
*     from a Channel. It first loads the data used by the parent class
*     (which allocates memory if necessary) and then initialises a
*     BodyFrame structure in this memory, using data read from the input
*     Channel.

*  Parameters:
*     mem
*        A pointer to the memory into which the BodyFrame is to be
*        loaded.  This must be of sufficient size to accommodate the
*        BodyFrame data (sizeof(BodyFrame)) plus any data used by derived
*        classes. If a value of NULL is given, this function will
*        allocate the memory itself using the "size" parameter to
*        determine its size.
*     size
*        The amount of memory used by the BodyFrame (plus derived class
*        data).  This will be used to allocate memory if a value of
*        NULL is given for the "mem" parameter. This value is also
*        stored in the BodyFrame structure, so a valid value must be
*        supplied even if not required for allocating memory.
*
*        If the "vtab" parameter is NULL, the "size" value is ignored
*        and sizeof(AstBodyFrame) is used instead.
*     vtab
*        Pointer to the start of the virtual function table to be
*        associated with the new BodyFrame. If this is NULL, a pointer
*        to the (static) virtual function table for the BodyFrame class
*        is used instead.
*     name
*        Pointer to a constant null-terminated character string which
*        contains the name of the class to which the new object
*        belongs (it is this pointer value that will subsequently be
*        returned by the astGetClass method).
*
*        If the "vtab" parameter is NULL, the "name" value is ignored
*        and a pointer to the string "BodyFrame" is used instead.

*  Returned Value:
*     A pointer to the new BodyFrame.

*  Notes:
*     - A null pointer will be returned if this function is invoked
*     with the global error status set, or if it should fail for any
*     reason.
*-
*/

/* Local Variables: */
   astDECLARE_GLOBALS            /* Pointer to thread-specific global data */
   AstBodyFrame *new;            /* Pointer to the new BodyFrame */
   char *text;                   /* Pointer to string value */

/* Get a pointer to the thread specific global data structure. */
   astGET_GLOBALS(channel);

/* Initialise. */
   new = NULL;

/* Check the global error status. */
   if ( !astOK ) return new;

/* If a NULL virtual function table has been supplied, then this is
   the first loader to be invoked for this BodyFrame. In this case the
   BodyFrame belongs to this class, so supply appropriate values to be
   passed to the parent class loader (and its parent, etc.). */
   if ( !vtab ) {
      size = sizeof( AstBodyFrame );
      vtab = &class_vtab;
      name = "BodyFrame";

/* If required, initialise the virtual function table for this class. */
      if ( !class_init ) {
         astInitBodyFrameVtab( vtab, name );
         class_init = 1;
      }
   }

/* Invoke the parent class loader to load data for all the ancestral
   classes of the current one, returning a pointer to the resulting
   partly-built BodyFrame. */
   new = astLoadSkyFrame( mem, size, (AstSkyFrameVtab *) vtab, name,
                          channel );
   if ( astOK ) {

/* Read input data. */
/* ================ */
/* Request the input Channel to read all the input data appropriate to
   this class into the internal "values list". */
      astReadClassData( channel, "BodyFrame" );

/* Now read each individual data item from this list and use it to
   initialise the appropriate instance variable(s) for this class. */

/* Body. */
/* ----- */
      new->body = NULL;
      text = astReadString( channel, "body", NULL );
      if( text ) {
         new->body = FindBody( text, status );
         if( !new->body && astOK ) {
            astError( AST__ATTIN, "astRead(%s): Unsupported body \"%s\" found "
                      "while reading a %s.", status, astGetClass( channel ),
                      text, name );
         }
         text = astFree( text );
      }

/* The parent loader accepts offset coordinates, which this class does not
   support. */
      if( astTestSkyRefIs( new ) &&
          astGetSkyRefIs( new ) != AST__IGNORED_REF && astOK ) {
         astError( AST__ATTIN, "astRead(%s): Unsupported offset coordinates "
                   "found while reading a %s.", status, astGetClass( channel ),
                   name );
      }

/* If an error occurred, clean up by deleting the new BodyFrame. */
      if ( !astOK ) new = astDelete( new );
   }

/* Return the new BodyFrame pointer. */
   return new;
}
