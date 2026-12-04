
#include "mgpt.h"

#ifndef __mgpt_structures_fkPT__
#define __mgpt_structures_fkPT__

typedef struct {
    real k;
    real P0;
    real P2;
    real P4;
} global_rsdmultipoles_fkPT, *global_rsdmultipoles_fkPT_ptr;

#define k_rsdmultipoles(x)    (((global_rsdmultipoles_fkPT_ptr) (x))->k)
#define P0_rsdmultipoles(x)    (((global_rsdmultipoles_fkPT_ptr) (x))->P0)
#define P2_rsdmultipoles(x)    (((global_rsdmultipoles_fkPT_ptr) (x))->P2)
#define P4_rsdmultipoles(x)    (((global_rsdmultipoles_fkPT_ptr) (x))->P4)

typedef struct {
    real *kT;
    real *P0T;
    real *P2T;
    real *P4T;
    
    real *P0T2;
    real *P2T2;
    real *P4T2;
} global_rsdmultipoles_fkPT_array, *global_rsdmultipoles_fkPT_array_ptr;

typedef struct {
int eta;
real k;
//
real P22dd;
real P22du;
real P22uu;
// A
real I1udd1A;
real I2uud1A;
real I2uud2A;
real I3uuu2A;
real I3uuu3A;
//  B plus C
real I2uudd1BpC;
real I2uudd2BpC;
real I3uuud2BpC;
real I3uuud3BpC;
real I4uuuu2BpC;
real I4uuuu3BpC;
real I4uuuu4BpC;
//  Bias
real Pb1b2;
real Pb1bs2;
real Pb22;
real Pb2s2;
real Ps22;
real Pb2theta;
real Pbs2theta;
//
real P13dd;
real P13du;
real P13uu;
real sigma32PSL;
} global_kFs, *global_kFs_ptr;

#define kFs(x)    (((global_kFs_ptr) (x))->k)
#define P22dd(x)    (((global_kFs_ptr) (x))->P22dd)
#define P22du(x)    (((global_kFs_ptr) (x))->P22du)
#define P22uu(x)    (((global_kFs_ptr) (x))->P22uu)
// A
#define I1udd1A(x)    (((global_kFs_ptr) (x))->I1udd1A)
#define I2uud1A(x)    (((global_kFs_ptr) (x))->I2uud1A)
#define I2uud2A(x)    (((global_kFs_ptr) (x))->I2uud2A)
#define I3uuu2A(x)    (((global_kFs_ptr) (x))->I3uuu2A)
#define I3uuu3A(x)    (((global_kFs_ptr) (x))->I3uuu3A)
//  B plus C
#define I2uudd1BpC(x)    (((global_kFs_ptr) (x))->I2uudd1BpC)
#define I2uudd2BpC(x)    (((global_kFs_ptr) (x))->I2uudd2BpC)
#define I3uuud2BpC(x)    (((global_kFs_ptr) (x))->I3uuud2BpC)
#define I3uuud3BpC(x)    (((global_kFs_ptr) (x))->I3uuud3BpC)
#define I4uuuu2BpC(x)    (((global_kFs_ptr) (x))->I4uuuu2BpC)
#define I4uuuu3BpC(x)    (((global_kFs_ptr) (x))->I4uuuu3BpC)
#define I4uuuu4BpC(x)    (((global_kFs_ptr) (x))->I4uuuu4BpC)
//  Bias
#define Pb1b2(x)    (((global_kFs_ptr) (x))->Pb1b2)
#define Pb1bs2(x)    (((global_kFs_ptr) (x))->Pb1bs2)
#define Pb22(x)    (((global_kFs_ptr) (x))->Pb22)
#define Pb2s2(x)    (((global_kFs_ptr) (x))->Pb2s2)
#define Ps22(x)    (((global_kFs_ptr) (x))->Ps22)
#define Pb2theta(x)    (((global_kFs_ptr) (x))->Pb2theta)
#define Pbs2theta(x)    (((global_kFs_ptr) (x))->Pbs2theta)
//
#define P13dd(x)    (((global_kFs_ptr) (x))->P13dd)
#define P13du(x)    (((global_kFs_ptr) (x))->P13du)
#define P13uu(x)    (((global_kFs_ptr) (x))->P13uu)
#define sigma32PSL(x)    (((global_kFs_ptr) (x))->sigma32PSL)

typedef struct {
int eta;
real *kT;
//
real *P22ddT;
real *P22duT;
real *P22uuT;
// A
real *I1udd1AT;
real *I2uud1AT;
real *I2uud2AT;
real *I3uuu2AT;
real *I3uuu3AT;
//  B plus C
real *I2uudd1BpCT;
real *I2uudd2BpCT;
real *I3uuud2BpCT;
real *I3uuud3BpCT;
real *I4uuuu2BpCT;
real *I4uuuu3BpCT;
real *I4uuuu4BpCT;
//  Bias
real *Pb1b2T;
real *Pb1bs2T;
real *Pb22T;
real *Pb2s2T;
real *Ps22T;
real *Pb2thetaT;
real *Pbs2thetaT;
//
real *P13ddT;
real *P13duT;
real *P13uuT;
real *sigma32PSLT;
real *pklT;
real *fkT;
} global_kFArrays, *global_kFArrays_ptr;




#endif // __mgpt_structures_fkPT__
