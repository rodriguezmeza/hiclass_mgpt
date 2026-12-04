
#ifndef __mgpt_structures__
#define __mgpt_structures__


#define IPName(param,paramtext)    \
{strcpy(tag[nt],paramtext);    \
addr[nt]=&(param);    \
id[nt++]=INT;}

#define RPName(param,paramtext)    \
{strcpy(tag[nt],paramtext);    \
addr[nt]=&param;    \
id[nt++]=DOUBLE;}

#define BPName(param,paramtext)    \
{strcpy(tag[nt],paramtext);    \
addr[nt]=&param;    \
id[nt++]=BOOLEAN;}

#define SPName(param,paramtext,n)    \
{strcpy(tag[nt],paramtext);    \
param=(string) malloc(n);    \
addr[nt]=param;    \
id[nt++]=STRING;}
//

//
#define NEQS3Order    10
#define NEQS2Order    8
#define NEQS1Order      2
//

// BEGIN ESTRUCTURES DEFINITIONS


// EMT:: From include/output.h
// * Maximum number of values of redshift at which the spectra will be
// * written in output files
#define _Z_PK_NUM_MAX_ 100


#if !defined(NDIM)
#define NDIM 3
#endif

typedef real vector[NDIM];

// GL structure
typedef struct {
    int npts;
    real x1;
    real x2;
    real *xgl;
    real *wgl;
} global_GL, *global_GL_ptr;

#define nGL(x)    (((global_GL_ptr) (x))->npts)
#define x1GL(x)    (((global_GL_ptr) (x))->x1)
#define x2GL(x)    (((global_GL_ptr) (x))->x2)
#define xGL(x)    (((global_GL_ptr) (x))->xgl)
#define wGL(x)    (((global_GL_ptr) (x))->wgl)

//
// QRs structure
typedef struct {
    int eta;
    real k;
    real Q1;
    real Q2;
    real Q3;
    real Q8;
    real Q9;
    real Q13;
    real QI;
    real Q5;
    real Q7;
    real Q11;
    real Q12;
    real RI;
    real R1p2;
    real R1;
    real R2;
} global_QRs, *global_QRs_ptr;

#define etaQRs(x)    (((global_QRs_ptr) (x))->eta)
#define kQRs(x)    (((global_QRs_ptr) (x))->k)
#define Q1(x)    (((global_QRs_ptr) (x))->Q1)
#define Q2(x)    (((global_QRs_ptr) (x))->Q2)
#define Q3(x)    (((global_QRs_ptr) (x))->Q3)
#define Q8(x)    (((global_QRs_ptr) (x))->Q8)
#define Q9(x)    (((global_QRs_ptr) (x))->Q9)
#define Q13(x)    (((global_QRs_ptr) (x))->Q13)
#define QI(x)    (((global_QRs_ptr) (x))->QI)
#define Q5(x)    (((global_QRs_ptr) (x))->Q5)
#define Q7(x)    (((global_QRs_ptr) (x))->Q7)
#define Q11(x)    (((global_QRs_ptr) (x))->Q11)
#define Q12(x)    (((global_QRs_ptr) (x))->Q12)
#define RI(x)    (((global_QRs_ptr) (x))->RI)
#define R1p2(x)    (((global_QRs_ptr) (x))->R1p2)
#define R1(x)    (((global_QRs_ptr) (x))->R1)
#define R2(x)    (((global_QRs_ptr) (x))->R2)
//

//
// ==============================
// BEGIN :: kfunctions structures
// From mgpt_postprocess

// Qs and Rs table structure
typedef struct _pointQsRsTable {
    real k;             //1
    real Q1;            //2
    real Q2;            //3
    real Q3;            //4
    real Q5;            //5
    real Q7;            //6
    real Q8;            //7
    real Q9;            //8
    real Q11;           //9
    real Q12;           //10
    real Q13;           //11
    real QI;            //12
    real R1;            //13
    real R2;            //14
    real R1plus2;       //15
    real RI;            //16
    real Dpk;           //17
    real PSMGL;         //18
    real Dppk;           //19
} pointQsRsTable, *pointQsRsTableptr;

#define kQsRs(x)    (((pointQsRsTableptr) (x))->k)
#define Q1QsRs(x)    (((pointQsRsTableptr) (x))->Q1)
#define Q2QsRs(x)    (((pointQsRsTableptr) (x))->Q2)
#define Q3QsRs(x)    (((pointQsRsTableptr) (x))->Q3)
#define Q5QsRs(x)    (((pointQsRsTableptr) (x))->Q5)
#define Q7QsRs(x)    (((pointQsRsTableptr) (x))->Q7)
#define Q8QsRs(x)    (((pointQsRsTableptr) (x))->Q8)
#define Q9QsRs(x)    (((pointQsRsTableptr) (x))->Q9)
#define Q11QsRs(x)    (((pointQsRsTableptr) (x))->Q11)
#define Q12QsRs(x)    (((pointQsRsTableptr) (x))->Q12)
#define Q13QsRs(x)    (((pointQsRsTableptr) (x))->Q13)
#define QIQsRs(x)    (((pointQsRsTableptr) (x))->QI)
#define R1QsRs(x)    (((pointQsRsTableptr) (x))->R1)
#define R2QsRs(x)    (((pointQsRsTableptr) (x))->R2)
#define R1plus2QsRs(x)    (((pointQsRsTableptr) (x))->R1plus2)
#define RIQsRs(x)    (((pointQsRsTableptr) (x))->RI)
#define DpkQsRs(x)    (((pointQsRsTableptr) (x))->Dpk)
#define PSMGLQsRs(x)    (((pointQsRsTableptr) (x))->PSMGL)
#define DppkQsRs(x)    (((pointQsRsTableptr) (x))->Dppk)

// END :: kfunctions structures
// ==============================
//

//
// ==============================
// BEGIN :: qfunctions structures
// From mgpt_postprocess

// qfunctions table structure
typedef struct _pointqfunctionsTable {
    real q;         //1
    real XL;        //2
    real YL;        //3
    real Xloop;     //4
    real Yloop;     //5
    real V;         //6
    real T;         //7
    real X10;       //8
    real Y10;       //9
    real UL;        //10
    real Uloop;     //11
    real U11;       //12
    real U20;       //13
    real xiL;       //14
    real Lapxi;     //15
    real nabla4xi;  //16
} pointqfunctionsTable, *pointqfunctionsTableptr;

// 16 Macros::
#define qqfuncs(x)      (((pointqfunctionsTableptr) (x))->q)
#define XLqfuncs(x)     (((pointqfunctionsTableptr) (x))->XL)
#define YLqfuncs(x)     (((pointqfunctionsTableptr) (x))->YL)
#define Xloopqfuncs(x)     (((pointqfunctionsTableptr) (x))->Xloop)
#define Yloopqfuncs(x)     (((pointqfunctionsTableptr) (x))->Yloop)
#define Vqfuncs(x)     (((pointqfunctionsTableptr) (x))->V)
#define Tqfuncs(x)     (((pointqfunctionsTableptr) (x))->T)
#define X10qfuncs(x)     (((pointqfunctionsTableptr) (x))->X10)
#define Y10qfuncs(x)    (((pointqfunctionsTableptr) (x))->Y10)
#define ULqfuncs(x)    (((pointqfunctionsTableptr) (x))->UL)
#define Uloopqfuncs(x)    (((pointqfunctionsTableptr) (x))->Uloop)
#define U11qfuncs(x)     (((pointqfunctionsTableptr) (x))->U11)
#define U20qfuncs(x)     (((pointqfunctionsTableptr) (x))->U20)
#define xiLqfuncs(x)     (((pointqfunctionsTableptr) (x))->xiL)
#define Lapxiqfuncs(x)    (((pointqfunctionsTableptr) (x))->Lapxi)
#define nabla4xiqfuncs(x)     (((pointqfunctionsTableptr) (x))->nabla4xi)

// END :: qfunctions structures
// ==============================
//

typedef struct _pointPSTable {
    real k;
    real ps;
    real fk;
} pointPSTable, *pointPSTableptr;

#define kPos(x)    (((pointPSTableptr) (x))->k)
#define PS(x)    (((pointPSTableptr) (x))->ps)
#define fkTT(x)    (((pointPSTableptr) (x))->fk)

//
typedef struct {
    real eta;
    real y1;
    real y2;
    real y3;
    real y4;
    real y5;
    real y6;
    real y7;
    real y8;
} global_D2v2, *global_D2v2_ptr;

#define etaD2(x)    (((global_D2v2_ptr) (x))->eta)
#define Dpk1D2(x)    (((global_D2v2_ptr) (x))->y1)
#define Dpk2D2(x)    (((global_D2v2_ptr) (x))->y3)
#define DA2D2(x)    (((global_D2v2_ptr) (x))->y5)
#define DA2primeD2(x)    (((global_D2v2_ptr) (x))->y6)   //Modificacion-LCDMfk
#define DB2primeD2(x) (((global_D2v2_ptr) (x))->y8)
#define DB2D2(x)    (((global_D2v2_ptr) (x))->y7)
//

//
typedef struct {
    real eta;
    real y1;
    real y2;
    real y3;
    real y4;
    real y5;
    real y6;
    real y7;
    real y8;
    real y9;
    real y10;
} global_D3v2, *global_D3v2_ptr;

//
#define etaD3(x)    (((global_D3v2_ptr) (x))->eta)
#define DpkD3(x)    (((global_D3v2_ptr) (x))->y1)
#define DppD3(x)    (((global_D3v2_ptr) (x))->y3)
#define D2fD3(x)    (((global_D3v2_ptr) (x))->y5)
#define D2fprimeD3(x) (((global_D3v2_ptr) (x))->y6)
#define D2mfprimeD3(x) (((global_D3v2_ptr) (x))->y8)
#define D2mfD3(x)    (((global_D3v2_ptr) (x))->y7)
#define D3symmD3(x)    (((global_D3v2_ptr) (x))->y9)
#define D3symmprimeD3(x)    (((global_D3v2_ptr) (x))->y10) //Modificacion-LCDMfk
//

// qfunctions structure
typedef struct {
    real q;
    real U10L;
    real U10loop;
    real U11;
    real U20;
    real XL;
    real Xloop;
    real X10;
    real YL;
    real Yloop;
    real Y10;
    real VT;
    real TT;
} global_qfunctions, *global_qfunctions_ptr;

#define qqfun(x)    (((global_qfunctions_ptr) (x))->q)
#define U10Lqfun(x)    (((global_qfunctions_ptr) (x))->U10L)
#define U10loopqfun(x)    (((global_qfunctions_ptr) (x))->U10loop)
#define U11qfun(x)    (((global_qfunctions_ptr) (x))->U11)
#define U20qfun(x)    (((global_qfunctions_ptr) (x))->U20)
#define XLqfun(x)    (((global_qfunctions_ptr) (x))->XL)
#define Xloopqfun(x)    (((global_qfunctions_ptr) (x))->Xloop)
#define X10qfun(x)    (((global_qfunctions_ptr) (x))->X10)
#define YLqfun(x)    (((global_qfunctions_ptr) (x))->YL)
#define Yloopqfun(x)    (((global_qfunctions_ptr) (x))->Yloop)
#define Y10qfun(x)    (((global_qfunctions_ptr) (x))->Y10)
#define VTqfun(x)    (((global_qfunctions_ptr) (x))->VT)
#define TTqfun(x)    (((global_qfunctions_ptr) (x))->TT)
//

//
// correlation functions structure
typedef struct {
    real q;
    real xi;
    real Lapxi;
    real nabla4xi;
} global_corrfunctions, *global_corrfunctions_ptr;

#define qcorrfun(x)    (((global_corrfunctions_ptr) (x))->q)
#define xicorrfun(x)    (((global_corrfunctions_ptr) (x))->xi)
#define Lapxicorrfun(x)    (((global_corrfunctions_ptr) (x))->Lapxi)
#define nabla4xicorrfun(x)    (((global_corrfunctions_ptr) (x))->nabla4xi)
//


// BEGIN :: CLPT correlation auxiliary functions and structures
typedef struct {
    real r;
    real xi;
} global_zacorrfunctions, *global_zacorrfunctions_ptr;

#define rzacorrfun(x)    (((global_zacorrfunctions_ptr) (x))->r)
#define xizacorrfun(x)    (((global_zacorrfunctions_ptr) (x))->xi)

typedef struct {
    real r;
    real xiA;
    real xiW;
    real xi10L;
    real xi10loop;
    real xi20L;
    real xi20loop;
    real xi01;
    real xi02;
    real xi11;
    real Lapxi;
    real nabla4xi;
} global_clptcorrfunctions, *global_clptcorrfunctions_ptr;

#define rclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->r)
#define xiAclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xiA)
#define xiWclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xiW)
#define xi10Lclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi10L)
#define xi10loopclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi10loop)
#define xi20Lclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi20L)
#define xi20loopclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi20loop)
#define xi01clptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi01)
#define xi02clptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi02)
#define xi11clptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->xi11)
#define Lapxiclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->Lapxi)
#define nabla4xiclptcorrfun(x)    (((global_clptcorrfunctions_ptr) (x))->nabla4xi)


// CLPT augmented ::
typedef struct {
    real r;
    real xiLF;
    real xi;

    real xiA;
    real xiW;
    real xi10L;
    real xi10loop;
    real xi20L;
    real xi20loop;
    real xi01;
    real xi02;
    real xi11;
    real Lapxi;
    real nabla4xi;
    real xixiAxiW;
} clptcorrfuncTab, *clptcorrfuncTab_ptr;

#define rclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->r)
#define xiLFclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xiLF)
#define xiclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi)

#define xiAclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xiA)
#define xiWclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xiW)
#define xi10Lclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi10L)
#define xi10loopclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi10loop)
#define xi20Lclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi20L)
#define xi20loopclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi20loop)
#define xi01clptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi01)
#define xi02clptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi02)
#define xi11clptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xi11)
#define Lapxiclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->Lapxi)
#define nabla4xiclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->nabla4xi)
#define xixiAxiWclptcorrtab(x)    (((clptcorrfuncTab_ptr) (x))->xixiAxiW)

// END :: CLPT correlation auxiliary functions and structures


// BEGIN :: SPTPS functions and structures
typedef struct {
    real k;
    real PSLT;
    real P22;
    real P13;
    real a10;
    real a01;
    real a20;
    real a11;
    real a02;
    real Ploop;
} sptpsfuncTab, *sptpsfuncTab_ptr;

#define ksptpstab(x)    (((sptpsfuncTab_ptr) (x))->k)
#define PSLTsptps(x)    (((sptpsfuncTab_ptr) (x))->PSLT)
#define P22sptps(x)    (((sptpsfuncTab_ptr) (x))->P22)
#define P13sptps(x)    (((sptpsfuncTab_ptr) (x))->P13)
#define a10sptps(x)    (((sptpsfuncTab_ptr) (x))->a10)
#define a01sptps(x)    (((sptpsfuncTab_ptr) (x))->a01)
#define a20sptps(x)    (((sptpsfuncTab_ptr) (x))->a20)
#define a11sptps(x)    (((sptpsfuncTab_ptr) (x))->a11)
#define a02sptps(x)    (((sptpsfuncTab_ptr) (x))->a02)
#define Ploopsptps(x)    (((sptpsfuncTab_ptr) (x))->Ploop)

// END :: SPTPS functions and structures


// ==============================
// BEGIN GSM STRUCTURES DEFINITIONS::

// QRs GSM structure
typedef struct {
    int eta;
    real k;
    real Q1;
    real Q2;
    real Q3;
    real Q8;
    real Q5;
    real Qs2;
// real RI;
    real R1;
    real R2;
} global_QRs_GSM, *global_QRs_GSM_ptr;

#define etaQRs_GSM(x)    (((global_QRs_GSM_ptr) (x))->eta)
#define kQRs_GSM(x)    (((global_QRs_GSM_ptr) (x))->k)
#define Q1_GSM(x)    (((global_QRs_GSM_ptr) (x))->Q1)
#define Q2_GSM(x)    (((global_QRs_GSM_ptr) (x))->Q2)
#define Q3_GSM(x)    (((global_QRs_GSM_ptr) (x))->Q3)
#define Q8_GSM(x)    (((global_QRs_GSM_ptr) (x))->Q8)
#define Q5_GSM(x)    (((global_QRs_GSM_ptr) (x))->Q5)
#define Qs2_GSM(x)    (((global_QRs_GSM_ptr) (x))->Qs2)
// #define RI_GSM(x)    (((global_QRs_GSM_ptr) (x))->RI)
#define R1_GSM(x)    (((global_QRs_GSM_ptr) (x))->R1)
#define R2_GSM(x)    (((global_QRs_GSM_ptr) (x))->R2)
//

//
// GSM::
typedef struct {
    int eta;
    real *kT;
    real *Q1T;
    real *Q2T;
    real *Q3T;
    real *Q8T;
    real *Q5T;
    real *Qs2T;
    //~ real *RIT;
    real *R1T;
    real *R2T;
    real *pklT;
} global_kArrays, *global_kArrays_ptr;


typedef struct {
real *qTab;
real *XLT;
real *YLT;
real *XloopT;
real *YloopT;
real *preVT;
real *TT;
real *X10T;
real *Y10T;
real *ULT;
real *UloopT;
real *U11T;
real *U20T;
real *dotVaT;
real *ddotVaT;
real *dotVbT;
real *V10T;
real *iBessel0T;
real *iBessel2T;
real *iBessel4T;
real *nabla2xiT;
} global_qArrays, *global_qArrays_ptr;


typedef struct {
    real *rTab;
    real *xi_00T;
    real *xi_10T;
    real *xi_20T;
    real *xi_01T;
    real *xi_02T;
    real *xi_11T;
    real *xi_eftT;
    real *xi_001T;
    real *xi_002T;
    real *xi_101T;
    real *xi_011T;
    real *xi_AT;
    real *xi_WT;
    real *v_00T;
    real *v_10T;
    real *v_20T;
    real *v_01T;
    real *v_11T;
    real *v_001T;
    real *v_101T;
    real *v_eftT;
    real *spar_00T;
    real *spar_10T;
    real *spar_20T;
    real *spar_01T;
    real *spar_001T;
    real *sperp_00T;
    real *sperp_10T;
    real *sperp_20T;
    real *sperp_01T;
    real *sperp_001T;
    real *xi_zaT;
    real *xi_LT;
} global_rArrays, *global_rArrays_ptr;

// GSM:: qfunctions structure
typedef struct {
    real q;
    real UL;
    real Uloop;
    real U11;
    real U20;
    real XL;
    real Xloop;
    real YL;
    real Yloop;
    real X10;
    real Y10;
    real preV;
    real T;
    real dotVa;
    real ddotVa;
    real dotVb;
    real V10;
    real iBessel0;
    real iBessel2;
    real iBessel4;
    real nabla2xi;
} global_qfunctions_GSM, *global_qfunctions_ptr_GSM;

#define qqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->q)
#define ULqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->UL)
#define Uloopqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->Uloop)
#define U11qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->U11)
#define U20qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->U20)
#define XLqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->XL)
#define Xloopqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->Xloop)
#define YLqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->YL)
#define Yloopqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->Yloop)
#define X10qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->X10)
#define Y10qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->Y10)
#define preVqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->preV)
#define Tqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->T)
#define dotVaqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->dotVa)
#define ddotVaqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->ddotVa)
#define dotVbqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->dotVb)
#define V10qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->V10)
#define iBessel0qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->iBessel0)
#define iBessel2qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->iBessel2)
#define iBessel4qfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->iBessel4)
#define nabla2xiqfungsm(x)    (((global_qfunctions_ptr_GSM) (x))->nabla2xi)
//

// GSM:: Correlation functions structure
typedef struct {
    real q;
    real xi;
    real Lapxi;
} global_corrfunctions_GSM, *global_corrfunctions_ptr_GSM;

#define qcorrfungsm(x)    (((global_corrfunctions_ptr_GSM) (x))->q)
#define xicorrfungsm(x)    (((global_corrfunctions_ptr_GSM) (x))->xi)
#define Lapxicorrfungsm(x)    (((global_corrfunctions_ptr_GSM) (x))->Lapxi)
//

// GSM:: CLP DEFINITIONS:
typedef struct {
    real r;
    real xiA;
    real xiW;
    real xi10;
    real xi20;
    real xi01;
    real xi02;
    real xi11;
    real nabla2xi;
    real xi001;
    real xi002;
    real xi101;
    real xi011;
    //
    real v12_00;
    real v12_10;
    real v12_20;
    real v12_01;
    real v12_11;
    real v12_001;
    real v12_101;
    real v12_eft;
    //
    real s12perp_00;
    real s12perp_10;
    real s12perp_20;
    real s12perp_01;
    real s12perp_001;
    real s12par_00;
    real s12par_10;
    real s12par_20;
    real s12par_01;
    real s12par_001;
} global_clptcorrfunctions_GSM, *global_clptcorrfunctions_ptr_GSM;

#define rclptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->r)
#define xiAclptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xiA)
#define xiWclptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xiW)
#define xi10clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi10)
#define xi20clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi20)
#define xi01clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi01)
#define xi02clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi02)
#define xi11clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi11)
#define nabla2xiclptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->nabla2xi)
#define xi001clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi001)
#define xi002clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi002)
#define xi101clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi101)
#define xi011clptcorrfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->xi011)

#define r_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->r)
#define v12_00_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_00)
#define v12_10_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_10)
#define v12_20_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_20)
#define v12_01_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_01)
#define v12_11_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_11)
#define v12_001_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_001)
#define v12_101_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_101)
#define v12_eft_vfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->v12_eft)

#define s12perp_00_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12perp_00)
#define s12perp_10_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12perp_10)
#define s12perp_20_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12perp_20)
#define s12perp_01_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12perp_01)
#define s12perp_001_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12perp_001)
#define s12par_00_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12par_00)
#define s12par_10_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12par_10)
#define s12par_20_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12par_20)
#define s12par_01_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12par_01)
#define s12par_001_sfungsm(x)    (((global_clptcorrfunctions_ptr_GSM) (x))->s12par_001)
//

// GSM::
typedef struct {
    real s;
    real xi_0;
    real xi_2;
    real xi_4;
} global_rsdmultipoles, *global_rsdmultipoles_ptr;

#define s_rsdmultipoles(x)    (((global_rsdmultipoles_ptr) (x))->s)
#define xi_0_rsdmultipoles(x)    (((global_rsdmultipoles_ptr) (x))->xi_0)
#define xi_2_rsdmultipoles(x)    (((global_rsdmultipoles_ptr) (x))->xi_2)
#define xi_4_rsdmultipoles(x)    (((global_rsdmultipoles_ptr) (x))->xi_4)
//
// END GSM STRUCTURES DEFINITIONS::

// END ESTRUCTURES DEFINITIONS
// ==============================


#endif // __mgpt_structures__
