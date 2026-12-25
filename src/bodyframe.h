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

/* Values returned by astBodyVersusSky. */
#define AST__NOPAIR      0       /* A Frame is on neither the sky nor a body */
#define AST__NOBODY      1       /* Both Frames are on the sky only */
#define AST__LIKE        2       /* Like can be matched with like */
#define AST__UNLIKE      3       /* A body would be matched with the sky */

/* Define constants used to size global arrays in this module. */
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
   const char *body;             /* Name of the body (a static string) */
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
} AstBodyFrameVtab;

#if defined(THREAD_SAFE)

/* Define a structure holding all data items that are global within this
   class. */
typedef struct AstBodyFrameGlobals {
   AstBodyFrameVtab Class_Vtab;
   int Class_Init;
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
#define astBodyVersusSky(frame1,frame2) \
astINVOKE(V,astBodyVersusSky_(astCheckFrame(frame1),astCheckFrame(frame2),STATUS_PTR))

#endif
#endif
