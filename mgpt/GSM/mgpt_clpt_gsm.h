
#include "mgpt.h"
//#include "globaldefs_gsm.h"
//#include "protodefs_gsm.h"

#ifndef _mgpt_clpt_gsm_h
#define _mgpt_clpt_gsm_h


// CHECAR LAS ESTRUCTURAS CONTRA LAS DEFINIDAS EN mgpt.h

//~ #define KK  5
//~ #define EPSQ 1.0e-6

local  real Interpolation_nr_clpt(real k, double kPS[], double pPS[], int nPS, double pPS2[]);

local real sigma2L_function_int_clpt(real y, struct mgpt *pmgpt);
local real sigma2L_function_clpt(struct mgpt *pmgpt);

// BEGIN :: CLPT correlation auxiliary functions and structures
local real XLF(real q, struct mgpt *pmgpt);
local real YLF(real q, struct mgpt *pmgpt);
local real XloopF(real q, struct mgpt *pmgpt);
local real YloopF(real q, struct mgpt *pmgpt);
local real preVF(real q, struct mgpt *pmgpt);
local real TF(real q, struct mgpt *pmgpt);
local real X10F(real q, struct mgpt *pmgpt);
local real Y10F(real q, struct mgpt *pmgpt);
local real ULF(real q, struct mgpt *pmgpt);
local real UloopF(real q, struct mgpt *pmgpt);
local real U11F(real q, struct mgpt *pmgpt);
local real U20F(real q, struct mgpt *pmgpt);
local real dotVaF(real q, struct mgpt *pmgpt);
local real ddotVaF(real q, struct mgpt *pmgpt);
local real dotVbF(real q, struct mgpt *pmgpt);
local real V10F(real q, struct mgpt *pmgpt);
local real iBessel0F(real q, struct mgpt *pmgpt);
local real iBessel2F(real q, struct mgpt *pmgpt);
local real iBessel4F(real q, struct mgpt *pmgpt);
local real nabla2xiF(real q, struct mgpt *pmgpt);

//~ DERIVED
local real UF(real q, struct mgpt *pmgpt);
local real fXF(real q, struct mgpt *pmgpt);
local real hYF(real q, struct mgpt *pmgpt);



local real MZAF(real y, real qminusmur, real fx, real hy);



//~ // qfunctions table structure
//~ typedef struct _pointqfunctionsTable {
    //~ real q;         //1
    //~ real XL;        //2
    //~ real YL;        //3
    //~ real Xloop;     //4
    //~ real Yloop;     //5
    //~ real preV;         //6
    //~ real T;         //7
    //~ real X10;       //8
    //~ real Y10;       //9
    //~ real UL;        //10
    //~ real Uloop;     //11
    //~ real U11;       //12
    //~ real U20;       //13
    //~ real dotVa;       //14
    //~ real ddotVa;     //15
    //~ real dotVb;  //16
    //~ real V10;  //17
    //~ real iBessel0;  //18
    //~ real iBessel2;  //19
    //~ real iBessel4;  //20
    //~ real nabla2xi;  // 21   
//~ } pointqfunctionsTable, *pointqfunctionsTableptr;

//~ local int nqfunctionsTable;
//~ local pointqfunctionsTableptr qfunctionsstab;

//~ #define qqfuncs(x)      (((pointqfunctionsTableptr) (x))->q)
//~ #define XLqfuncs(x)     (((pointqfunctionsTableptr) (x))->XL)
//~ #define YLqfuncs(x)     (((pointqfunctionsTableptr) (x))->YL)
//~ #define Xloopqfuncs(x)     (((pointqfunctionsTableptr) (x))->Xloop)
//~ #define Yloopqfuncs(x)     (((pointqfunctionsTableptr) (x))->Yloop)
//~ #define preVqfuncs(x)     (((pointqfunctionsTableptr) (x))->preV)
//~ #define Tqfuncs(x)     (((pointqfunctionsTableptr) (x))->T)
//~ #define X10qfuncs(x)     (((pointqfunctionsTableptr) (x))->X10)
//~ #define Y10qfuncs(x)    (((pointqfunctionsTableptr) (x))->Y10)
//~ #define ULqfuncs(x)    (((pointqfunctionsTableptr) (x))->UL)
//~ #define Uloopqfuncs(x)    (((pointqfunctionsTableptr) (x))->Uloop)
//~ #define U11qfuncs(x)     (((pointqfunctionsTableptr) (x))->U11)
//~ #define U20qfuncs(x)     (((pointqfunctionsTableptr) (x))->U20)
//~ #define dotVaqfuncs(x)     (((pointqfunctionsTableptr) (x))->dotVa)
//~ #define ddotVaqfuncs(x)     (((pointqfunctionsTableptr) (x))->ddotVa)
//~ #define dotVbqfuncs(x)     (((pointqfunctionsTableptr) (x))->dotVb)
//~ #define V10qfuncs(x)     (((pointqfunctionsTableptr) (x))->V10)
//~ #define iBessel0qfuncs(x)     (((pointqfunctionsTableptr) (x))->iBessel0)
//~ #define iBessel2qfuncs(x)     (((pointqfunctionsTableptr) (x))->iBessel2)
//~ #define iBessel4qfuncs(x)     (((pointqfunctionsTableptr) (x))->iBessel4)
//~ #define nabla2xiqfuncs(x)     (((pointqfunctionsTableptr) (x))->nabla2xi)



//~ local pointqfunctionsTableptr Pqfunctab;

//~ global_zacorrfunctions zacorrelation_functions(real ri, real *muGL, real *wGL, int Nmu);
global_zacorrfunctions zacorrelation_functions_gsm(real ri, real sigmav, struct mgpt *pmgpt);

global_clptcorrfunctions_GSM clptcorrelation_functions_gsm(real ri, real sigmav, struct mgpt *pmgpt);

local void InputqfunctionsTable(void);



#endif // !_mgpt_clpt_gsm_h
