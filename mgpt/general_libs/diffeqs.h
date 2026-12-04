
#ifndef _diffeqs_h
#define _diffeqs_h

#include "stdinc.h"
#include "../mgpt.h"

void rk4(double y[], double dydx[], int n, double x, double h, double yout[],
               void (*derivs)(double, double [], double [], struct mgpt *), struct mgpt *pmgpt);


// B: MAR:: 2022-oct-10 --
// Change void -> int
int odeint(double ystart[], int nvar, double x1, double x2, double eps, double h1,
            double hmin, int *nok, int *nbad, int maxnsteps,
            void (*derivsin)(double, double [], double [], struct mgpt *),
            int (*rkqsin)(double [], double [], int, double *, double, double, double [],
                           double *, double *,
                           void (*)(double, double [], double [], struct mgpt *),
                           struct mgpt *),
            struct mgpt *pmgpt);

int bsstep(double y[], double dydx[], int nv, double *xx, double htry, double eps,
            double yscal[], double *hdid, double *hnext,
            void (*derivs)(double, double [], double [], struct mgpt *),
            struct mgpt *pmgpt);

// B: MAR:: 2022-oct-10 --
// Change void -> int
int rkqs_mgpt(double y[], double dydx[], int n, double *x, double htry, double eps,
          double yscal[], double *hdid, double *hnext,
          void (*derivs)(double, double [], double [], struct mgpt *),
               struct mgpt *pmgpt);

// STATIC problem: gcc version 11
/*
double dxsav,*xp,**yp;
int kmax,kount; // kmax -> kmax_nr
int nrhs;
*/

#endif // ! _diffeqs_h


