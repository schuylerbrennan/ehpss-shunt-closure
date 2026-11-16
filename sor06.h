/***************************************************************************/
/*                                                                         */
/*  Program: sor06.h                                                       */
/*  Version: 2.0                                                           */
/*  By: Mette Olufsen, Math-Tech                                           */
/*  Date: 14. Jan. 1997                                                    */
/*                                                                         */
/*  This header file defines the global parameters                         */
/*                                                                         */
/***************************************************************************/

#ifndef _SOR06_H
#define _SOR06_H

#include <cmath>
#include "tools.h"

int    nbrves;               // Number of vessels in the tree.
int    size_conn;
const char *CO_filename = "Qin.dat";
int    max_D = 4; // For passing bifurcation pointer
const int WALL_MODEL = 2; // Define which wall model to use (2 linear B).



double 
       conv   = 1333.220,             // Conversion from mmHg to SI-units.
       rho    = 1.057,                // Density of blood [g/cm^3].
       mu     = 0.032,                // Viscosity of blood [g/cm/s].
       mu_pl  = mu,                   // Viscosity of blood [g/cm/s].
       nu     = mu/rho,
       Lr     = 1,                  // Characteristic length of the
                                      // vessels in the tree [cm].
       Lr2    = sq(Lr),               // The squared radius [cm2].
       Lr3    = cu(Lr),               // The radius to the third power [cm^3].
       g      = 981.0,                // The gravitational force [cm/s^2].
       q      = 10*Lr2,             // The characteristic flow [cm^3/s].
       Fr2    = sq(q)/g/pow(Lr,5),    // The squared Froudes number.
       Re     = q*rho/mu/Lr,          // Reynolds number.
       PeriodND = q/Lr3,
       bound_thickness_nondim = sqrt(nu/(2*M_PI))/Lr,
       p0ND   = 0*rho/g/Lr*conv,   // Ensures a certain diastolic pressure. Moves the starting point of the pressure
       
       *fjac[24],   // Work space used by bound_bif.
       xr, f, df;   // Work space used by bound_right.

extern double Tper;          // Dimensional period [s]
extern double Period;        // Non-dimensional period
extern double bound_thick;   // Boundary layer thickness (calculated from Tper)
extern double p0;            // Reference pressure
extern double k;             // Timestep
extern double Deltat;    

#endif
