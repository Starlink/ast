/*
 *  Reference positions for the tests of solar coordinates: the directions of
 *  two points on the Sun as seen by several observers, and the same points in
 *  heliographic coordinates. They were computed with sunpy.
 */
#ifndef SOLAR_REFERENCE_H
#define SOLAR_REFERENCE_H

/* The Epoch of the reference positions below, unless another is given. */
#define EPOCH "Epoch=MJD 59876.825488222414"

/* The image positions of two points as seen by any observer, in degrees. */
static const double tx[ 2 ] = { 0.0833332746, -0.1666661966 };
static const double ty[ 2 ] = { -0.1249996695, 0.0555553031 };

/* The first point in helioprojective-radial coordinates, in degrees. */
static const double psi = 213.69006753;
static const double delta = -89.84976904;

/* An observer, and the positions of the two points for that observer, in
   degrees. */
typedef struct Case {
   const char *obs;                          /* SkyFrame attributes */
   double icrs[ 2 ][ 2 ];
   double carr[ 2 ][ 2 ];                    /* Carrington, on the Sun */
   double ston[ 2 ][ 2 ];                    /* Stonyhurst, on the Sun */
} Case;

/* The attributes of a spacecraft at a Stonyhurst longitude of -21.8 degrees
   and a latitude of 3.5 degrees, 9.3489464E10 metres from the Sun, and the
   same position as numbers. */
#define CRAFT "ObsX=92071721542.6893,ObsY=16157120282.0765,ObsZ=1423177909.9210"
static const double craft_vec[ 3 ] = { 92071721542.6893, 16157120282.0765,
                                       1423177909.9210 };

/* The attributes of a telescope on the ground. */
#define GROUND "ObsLon=-156.2564,ObsLat=20.7067,ObsAlt=3067"

/* The same for another spacecraft, at a longitude of -63.500847 degrees and a
   latitude of 4.9 degrees, 1.4893E11 metres from the Sun. */
#define OTHER "ObsX=126021916200.0255,ObsY=-70591082760.2259," \
              "ObsZ=-36270105762.3587"
static const double other_vec[ 3 ] = { 126021916200.0255, -70591082760.2259,
                                       -36270105762.3587 };

static const Case cases[ 4 ] = {
   { "UseDefs=1",                            /* The centre of the Earth */
     { { 208.801517, -11.920924 }, { 209.111585, -11.865779 } },
     { { 203.159480, -22.914452 }, { 143.377752, 15.843722 } },
     { { 19.658705, -22.914452 }, { -40.123022, 15.843722 } } },
   { CRAFT,
     { { 189.823416, -0.948012 }, { 190.127320, -0.895423 } },
     { { 173.184102, -13.497293 }, { 138.400962, 10.653923 } },
     { { -10.286385, -13.497293 }, { -45.069526, 10.653923 } } },
   { OTHER,
     { { 150.623027, 14.002464 }, { 150.925796, 14.096449 } },
     { { 139.708944, -23.123011 }, { 79.866183, 15.705492 } },
     { { -43.791903, -23.123011 }, { -103.634664, 15.705492 } } },
   { GROUND,
     { { 208.802877, -11.922159 }, { 209.112946, -11.867013 } },
     { { 203.160411, -22.913047 }, { 143.380859, 15.843866 } },
     { { 19.659639, -22.913047 }, { -40.119913, 15.843866 } } }
};

/* The first point as seen from the Earth at other dates. */
static const struct {
   const char *epoch;
   double icrs[ 2 ];
   double carr[ 2 ];
} dates[] = {
   { "Epoch=MJD 50265.000719723", { 100.245659, 22.971468 },
     { 350.068965, -25.649062 } },
   { "Epoch=MJD 55484.000766000", { 199.632220, -8.414713 },
     { 223.004139, -22.247124 } },
   { "Epoch=MJD 64337.000800742", { 290.555177, -22.206899 },
     { 17.104866, -31.082049 } },
   { "Epoch=MJD 69897.000800760", { 9.875074, 4.109698 },
     { 75.005827, -33.950369 } }
};

#endif
