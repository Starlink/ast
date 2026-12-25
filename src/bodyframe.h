#if !defined( BODYFRAME_INCLUDED ) /* Include this file only once */
#define BODYFRAME_INCLUDED
/*
*+
*  Name:
*     bodyframe.h

*  Type:
*     C include file.

*  Purpose:
*     Define the interface to the BodyFrame class.

*  Invocation:
*     #include "bodyframe.h"

*  Description:
*     This include file defines the interface to the BodyFrame class and
*     provides the type definitions, function prototypes and macros,
*     etc.  needed to use this class.

*  Inheritance:
*     The BodyFrame class inherits from the SkyFrame class.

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
*        Added attributes BodyCode, LatType, LonDir, RadiusA, RadiusB and
*        RadiusC, and method astBodyHasSky. The Body can have any name.
*-
*/

/* Include files. */
/* ============== */
/* Interface definitions. */
/* ---------------------- */
#include "object.h"              /* Base Object class */
#include "skyframe.h"            /* Celestial coord systems (parent class) */

/* Macros */
/* ====== */

/* Define a dummy __attribute__ macro for use on non-GNU compilers. */
#ifndef __GNUC__
#  define  __attribute__(x)  /*NOTHING*/
#endif

#if defined(astCLASS)            /* Protected */

/* Values used to represent different System attribute values. They differ
   from all the values used by the SkyFrame class, so that the systems of the
   two classes cannot be confused. */
#define AST__BODYFIX     101
#define AST__STONYHURST  102

/* Values of the LatType attribute. */
#define AST__CENTRIC     0       /* Planetocentric latitudes */
#define AST__GRAPHIC     1       /* Planetographic latitudes */

/* Values of the LonDir attribute. */
#define AST__EASTLON     0       /* Longitudes increase to the east */
#define AST__WESTLON     1       /* Longitudes increase to the west */

/* Values returned by astBodyVersusSky. */
#define AST__NOPAIR      0       /* A Frame is on neither the sky nor a body */
#define AST__NOBODY      1       /* Both Frames are on the sky only */
#define AST__LIKE        2       /* Like can be matched with like */
#define AST__UNLIKE      3       /* A body would be matched with the sky */

/* Define constants used to size global arrays in this module. */
#define AST__BODYFRAME_GETATTRIB_BUFF_LEN 50
#define AST__BODYFRAME_GETLABEL_BUFF_LEN 200
#define AST__BODYFRAME_GETTITLE_BUFF_LEN 200

#endif

/* Type Definitions. */
/* ================= */
/* BodyFrame structure. */
/* -------------------- */
/* This structure contains all information that is unique to each object in
   the class (e.g. its instance variables). */
typedef struct AstBodyFrame {

/* Attributes inherited from the parent class. */
   AstSkyFrame skyframe;         /* Parent class structure */

/* Attributes specific to objects in this class. */
   char *body;                   /* Name of the body */
   char *bodycode;               /* Two letter code for the body */
   double radiusa;               /* First equatorial radius (m) */
   double radiusb;               /* Second equatorial radius (m) */
   double radiusc;               /* Polar radius (m) */
   int lattype;                  /* Type of latitude */
   int londir;                   /* Direction in which longitude increases */
} AstBodyFrame;

/* Virtual function table. */
/* ----------------------- */
/* This table contains all information that is the same for all
   objects in the class (e.g. pointers to its virtual functions). */
#if defined(astCLASS)            /* Protected */
typedef struct AstBodyFrameVtab {

/* Properties (e.g. methods) inherited from the parent class. */
   AstSkyFrameVtab skyframe_vtab; /* Parent class virtual function table */

/* A Unique identifier to determine class membership. */
   AstClassIdentifier id;

/* Properties (e.g. methods) specific to this class. */
   const char *(* GetBody)( AstBodyFrame *, int * );
   int (* TestBody)( AstBodyFrame *, int * );
   void (* ClearBody)( AstBodyFrame *, int * );
   void (* SetBody)( AstBodyFrame *, const char *, int * );

   const char *(* GetBodyCode)( AstBodyFrame *, int * );
   int (* TestBodyCode)( AstBodyFrame *, int * );
   void (* ClearBodyCode)( AstBodyFrame *, int * );
   void (* SetBodyCode)( AstBodyFrame *, const char *, int * );

   int (* GetLatType)( AstBodyFrame *, int * );
   int (* TestLatType)( AstBodyFrame *, int * );
   void (* ClearLatType)( AstBodyFrame *, int * );
   void (* SetLatType)( AstBodyFrame *, int, int * );

   int (* GetLonDir)( AstBodyFrame *, int * );
   int (* TestLonDir)( AstBodyFrame *, int * );
   void (* ClearLonDir)( AstBodyFrame *, int * );
   void (* SetLonDir)( AstBodyFrame *, int, int * );

   double (* GetRadiusA)( AstBodyFrame *, int * );
   int (* TestRadiusA)( AstBodyFrame *, int * );
   void (* ClearRadiusA)( AstBodyFrame *, int * );
   void (* SetRadiusA)( AstBodyFrame *, double, int * );

   double (* GetRadiusB)( AstBodyFrame *, int * );
   int (* TestRadiusB)( AstBodyFrame *, int * );
   void (* ClearRadiusB)( AstBodyFrame *, int * );
   void (* SetRadiusB)( AstBodyFrame *, double, int * );

   double (* GetRadiusC)( AstBodyFrame *, int * );
   int (* TestRadiusC)( AstBodyFrame *, int * );
   void (* ClearRadiusC)( AstBodyFrame *, int * );
   void (* SetRadiusC)( AstBodyFrame *, double, int * );
} AstBodyFrameVtab;

#if defined(THREAD_SAFE)

/* Define a structure holding all data items that are global within this
   class. */
typedef struct AstBodyFrameGlobals {
   AstBodyFrameVtab Class_Vtab;
   int Class_Init;
   char GetAttrib_Buff[ AST__BODYFRAME_GETATTRIB_BUFF_LEN + 1 ];
   char GetLabel_Buff[ AST__BODYFRAME_GETLABEL_BUFF_LEN + 1 ];
   char GetTitle_Buff[ AST__BODYFRAME_GETTITLE_BUFF_LEN + 1 ];
} AstBodyFrameGlobals;

#endif

#endif

/* Function prototypes. */
/* ==================== */
/* Prototypes for standard class functions. */
/* ---------------------------------------- */
astPROTO_CHECK(BodyFrame)        /* Check class membership */
astPROTO_ISA(BodyFrame)          /* Test class membership */

/* Constructor. */
#if defined(astCLASS)            /* Protected. */
AstBodyFrame *astBodyFrame_( const char *, int *, ...);
#else
AstBodyFrame *astBodyFrameId_( const char *, ... )__attribute__((format(printf,1,2)));
#endif

#if defined(astCLASS)            /* Protected */

/* Initialiser. */
AstBodyFrame *astInitBodyFrame_( void *, size_t, int, AstBodyFrameVtab *,
                                 const char *, int * );

/* Vtab initialiser. */
void astInitBodyFrameVtab_( AstBodyFrameVtab *, const char *, int * );

/* Loader. */
AstBodyFrame *astLoadBodyFrame_( void *, size_t, AstBodyFrameVtab *,
                                 const char *, AstChannel *, int * );

/* Thread-safe initialiser for all global data used by this module. */
#if defined(THREAD_SAFE)
void astInitBodyFrameGlobals_( AstBodyFrameGlobals * );
#endif

#endif

/* Prototypes for member functions. */
/* -------------------------------- */
# if defined(astCLASS)           /* Protected */
const char *astGetBody_( AstBodyFrame *, int * );
int astTestBody_( AstBodyFrame *, int * );
void astClearBody_( AstBodyFrame *, int * );
void astSetBody_( AstBodyFrame *, const char *, int * );
const char *astGetBodyCode_( AstBodyFrame *, int * );
int astTestBodyCode_( AstBodyFrame *, int * );
void astClearBodyCode_( AstBodyFrame *, int * );
void astSetBodyCode_( AstBodyFrame *, const char *, int * );
int astGetLatType_( AstBodyFrame *, int * );
int astTestLatType_( AstBodyFrame *, int * );
void astClearLatType_( AstBodyFrame *, int * );
void astSetLatType_( AstBodyFrame *, int, int * );
int astGetLonDir_( AstBodyFrame *, int * );
int astTestLonDir_( AstBodyFrame *, int * );
void astClearLonDir_( AstBodyFrame *, int * );
void astSetLonDir_( AstBodyFrame *, int, int * );
double astGetRadiusA_( AstBodyFrame *, int * );
int astTestRadiusA_( AstBodyFrame *, int * );
void astClearRadiusA_( AstBodyFrame *, int * );
void astSetRadiusA_( AstBodyFrame *, double, int * );
double astGetRadiusB_( AstBodyFrame *, int * );
int astTestRadiusB_( AstBodyFrame *, int * );
void astClearRadiusB_( AstBodyFrame *, int * );
void astSetRadiusB_( AstBodyFrame *, double, int * );
double astGetRadiusC_( AstBodyFrame *, int * );
int astTestRadiusC_( AstBodyFrame *, int * );
void astClearRadiusC_( AstBodyFrame *, int * );
void astSetRadiusC_( AstBodyFrame *, double, int * );
int astBodyHasSky_( AstBodyFrame *, int * );
int astBodyVersusSky_( AstFrame *, AstFrame *, int * );
#endif

/* Function interfaces. */
/* ==================== */
/* These macros are wrap-ups for the functions defined by this class
   to make them easier to invoke (e.g. to avoid type mis-matches when
   passing pointers to objects from derived classes). */

/* Interfaces to standard class functions. */
/* --------------------------------------- */
/* Some of these functions provide validation, so we cannot use them
   to validate their own arguments. We must use a cast when passing
   object pointers (so that they can accept objects from derived
   classes). */

/* Check class membership. */
#define astCheckBodyFrame(this) astINVOKE_CHECK(BodyFrame,this,0)
#define astVerifyBodyFrame(this) astINVOKE_CHECK(BodyFrame,this,1)

/* Test class membership. */
#define astIsABodyFrame(this) astINVOKE_ISA(BodyFrame,this)

/* Constructor. */
#if defined(astCLASS)            /* Protected. */
#define astBodyFrame astINVOKE(F,astBodyFrame_)
#else
#define astBodyFrame astINVOKE(F,astBodyFrameId_)
#endif

#if defined(astCLASS)            /* Protected */

/* Initialiser. */
#define \
astInitBodyFrame(mem,size,init,vtab,name) \
astINVOKE(O,astInitBodyFrame_(mem,size,init,vtab,name,STATUS_PTR))

/* Vtab Initialiser. */
#define astInitBodyFrameVtab(vtab,name) astINVOKE(V,astInitBodyFrameVtab_(vtab,name,STATUS_PTR))

/* Loader. */
#define astLoadBodyFrame(mem,size,vtab,name,channel) \
astINVOKE(O,astLoadBodyFrame_(mem,size,vtab,name,astCheckChannel(channel),STATUS_PTR))
#endif

/* Interfaces to member functions. */
/* ------------------------------- */
/* Here we make use of astCheckBodyFrame to validate BodyFrame pointers
   before use.  This provides a contextual error report if a pointer
   to the wrong sort of Object is supplied. */

#if defined(astCLASS)            /* Protected */

#define astGetBody(this) \
astINVOKE(V,astGetBody_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestBody(this) \
astINVOKE(V,astTestBody_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearBody(this) \
astINVOKE(V,astClearBody_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetBody(this,value) \
astINVOKE(V,astSetBody_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetBodyCode(this) \
astINVOKE(V,astGetBodyCode_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestBodyCode(this) \
astINVOKE(V,astTestBodyCode_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearBodyCode(this) \
astINVOKE(V,astClearBodyCode_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetBodyCode(this,value) \
astINVOKE(V,astSetBodyCode_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetLatType(this) \
astINVOKE(V,astGetLatType_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestLatType(this) \
astINVOKE(V,astTestLatType_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearLatType(this) \
astINVOKE(V,astClearLatType_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetLatType(this,value) \
astINVOKE(V,astSetLatType_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetLonDir(this) \
astINVOKE(V,astGetLonDir_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestLonDir(this) \
astINVOKE(V,astTestLonDir_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearLonDir(this) \
astINVOKE(V,astClearLonDir_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetLonDir(this,value) \
astINVOKE(V,astSetLonDir_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetRadiusA(this) \
astINVOKE(V,astGetRadiusA_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestRadiusA(this) \
astINVOKE(V,astTestRadiusA_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearRadiusA(this) \
astINVOKE(V,astClearRadiusA_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetRadiusA(this,value) \
astINVOKE(V,astSetRadiusA_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetRadiusB(this) \
astINVOKE(V,astGetRadiusB_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestRadiusB(this) \
astINVOKE(V,astTestRadiusB_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearRadiusB(this) \
astINVOKE(V,astClearRadiusB_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetRadiusB(this,value) \
astINVOKE(V,astSetRadiusB_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astGetRadiusC(this) \
astINVOKE(V,astGetRadiusC_(astCheckBodyFrame(this),STATUS_PTR))
#define astTestRadiusC(this) \
astINVOKE(V,astTestRadiusC_(astCheckBodyFrame(this),STATUS_PTR))
#define astClearRadiusC(this) \
astINVOKE(V,astClearRadiusC_(astCheckBodyFrame(this),STATUS_PTR))
#define astSetRadiusC(this,value) \
astINVOKE(V,astSetRadiusC_(astCheckBodyFrame(this),value,STATUS_PTR))
#define astBodyHasSky(this) \
astINVOKE(V,astBodyHasSky_(astCheckBodyFrame(this),STATUS_PTR))
#define astBodyVersusSky(frame1,frame2) \
astINVOKE(V,astBodyVersusSky_(astCheckFrame(frame1),astCheckFrame(frame2),STATUS_PTR))

#endif
#endif
