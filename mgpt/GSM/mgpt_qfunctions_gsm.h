


#include <math.h>
//#include "globaldefs_gsm.h"
//#include "protodefs_gsm.h"

#ifndef _qfunctions_h
#define _qfunctions_h

local  real Interpolation_nr_gsm(real k, double kPS[], double pPS[], int nPS, double pPS2[]);

local real PSLF(real k, struct mgpt *pmgpt);
local real Q1F(real k, struct mgpt *pmgpt);
local real Q2F(real k, struct mgpt *pmgpt);
local real Q3F(real k, struct mgpt *pmgpt);
local real Q5F(real k, struct mgpt *pmgpt);
local real Q8F(real k, struct mgpt *pmgpt);
local real Qs2F(real k, struct mgpt *pmgpt);
local real R1F(real k, struct mgpt *pmgpt);
local real R2F(real k, struct mgpt *pmgpt);

local void InputQsRsTable(void);

global_qfunctions_GSM qfunctions_gsm(real qi, struct mgpt *pmgpt);
global_corrfunctions_GSM correlation_functions(real qi);

local void postprocess_string_to_int(string, int *);

// Qs and Rs table structure
typedef struct _pointQsRsTable_GSM {
    real k;               //1
    real Q1;            //2
    real Q2;            //3
    real Q3;            //4
    real Q5;            //5
    real Q8;            //6
    real Qs2;          //7
    real R1;            //8
    real R2;            //9
    real Dpk;          //10
    real PSMGL;     //11
} pointQsRsTable_GSM, *pointQsRsTableptr_GSM;

local int nQsRsTable;
local pointQsRsTableptr_GSM QsRstab;

#define kQsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->k)
#define Q1QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Q1)
#define Q2QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Q2)
#define Q3QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Q3)
#define Q5QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Q5)
#define Q8QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Q8)
#define Qs2QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Qs2)
#define R1QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->R1)
#define R2QsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->R2)
#define DpkQsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->Dpk)
#define PSMGLQsRsgsm(x)    (((pointQsRsTableptr_GSM) (x))->PSMGL)

local pointQsRsTableptr PQsRstab;

local real *kTab;
local real *Q1T;
local real *Q1T2;
local real *Q2T;
local real *Q2T2;
local real *Q3T;
local real *Q3T2;
local real *Q5T;
local real *Q5T2;
local real *Q8T;
local real *Q8T2;
local real *Qs2T;
local real *Qs2T2;
local real *R1T;
local real *R1T2;
local real *R2T;
local real *R2T2;
local real *PSLMGT;
local real *PSLMGT2;


#endif // !_qfunctions_h
