/*==============================================================================
 MODULE: mglpt_postprocess.c			[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"

#define KK  5
#define EPSQ 1.0e-6

// BEGIN :: CLPT correlation auxiliary functions and structures
local real XLF(real q, struct mgpt *pmgpt);
local real YLF(real q, struct mgpt *pmgpt);
local real XloopF(real q, struct mgpt *pmgpt);
local real YloopF(real q, struct mgpt *pmgpt);
local real VF(real q, struct mgpt *pmgpt);
local real TF(real q, struct mgpt *pmgpt);
local real X10F(real q, struct mgpt *pmgpt);
local real Y10F(real q, struct mgpt *pmgpt);
local real ULF(real q, struct mgpt *pmgpt);
local real UloopF(real q, struct mgpt *pmgpt);
local real U11F(real q, struct mgpt *pmgpt);
local real U20F(real q, struct mgpt *pmgpt);
local real xiLF(real q, struct mgpt *pmgpt);
local real LapxiF(real q, struct mgpt *pmgpt);
local real nabla4xiF(real q, struct mgpt *pmgpt);

local real UF(real q, struct mgpt *pmgpt);

local real fXF(real q, struct mgpt *pmgpt);
local real hYF(real q, struct mgpt *pmgpt);
local real BDetF(real ff, real hh);
local real MZAF(real q, real r, real mu, struct mgpt *pmgpt);
local real preMZAF(real q, real r, real mu, real fx, real hy, struct mgpt *pmgpt);

local real AijGijF(real q, real r, real mu, real ft, real ht, real Xloopt, real Yloopt);
local real WijkGammaijkF(real q, real r, real mu, real ft, real ht, real Vt, real Tt);
local real qigiF(real q, real r, real mu, real ft, real ht);
local real qiqjGijF(real q, real r, real mu, real ft, real ht);

local real MUF(real q, real r, real mu, struct mgpt *pmgpt);
local real MA10F(real q, real r, real mu, struct mgpt *pmgpt);
local real MxiRF(real q, real r, real mu, struct mgpt *pmgpt);
local real MLapxiRF(real q, real r, real mu, struct mgpt *pmgpt);
local real Mnabla4xiRF(real q, real r, real mu, struct mgpt *pmgpt);
local real MUUF(real q, real r, real mu, struct mgpt *pmgpt);
local real MU11F(real q, real r, real mu, struct mgpt *pmgpt);
local real MU20F(real q, real r, real mu, struct mgpt *pmgpt);
local real MxiR2F(real q, real r, real mu, struct mgpt *pmgpt);
local real MUxiRF(real q, real r, real mu, struct mgpt *pmgpt);

local real MAF(real q, real r, real mu, struct mgpt *pmgpt);
local real MWF(real q, real r, real mu, struct mgpt *pmgpt);

local real M10F(real q, real r, real mu, struct mgpt *pmgpt);
local real M10LF(real q, real r, real mu, struct mgpt *pmgpt);
local real M10loopF(real q, real r, real mu, struct mgpt *pmgpt);
local real M01F(real q, real r, real mu, struct mgpt *pmgpt);
local real M20F(real q, real r, real mu, struct mgpt *pmgpt);
local real M20LF(real q, real r, real mu, struct mgpt *pmgpt);
local real M20loopF(real q, real r, real mu, struct mgpt *pmgpt);
local real M02F(real q, real r, real mu, struct mgpt *pmgpt);
local real M11F(real q, real r, real mu, struct mgpt *pmgpt);

global_zacorrfunctions zacorrelation_functions(real ri, struct mgpt *pmgpt);
global_clptcorrfunctions clptcorrelation_functions(real ri, struct mgpt *pmgpt);
// END :: CLPT correlation auxiliary functions and structures


// BEGIN:: kfunctions internal function definitios
local real DpkF(real k, struct mgpt *pmgpt);
local real DppkF(real k, struct mgpt *pmgpt);
local real PSLF(real k, struct mgpt *pmgpt);
local real Q1F(real k, struct mgpt *pmgpt);
local real Q2F(real k, struct mgpt *pmgpt);
local real Q3F(real k, struct mgpt *pmgpt);
local real Q5F(real k, struct mgpt *pmgpt);
local real Q7F(real k, struct mgpt *pmgpt);
local real Q8F(real k, struct mgpt *pmgpt);
local real Q9F(real k, struct mgpt *pmgpt);
local real Q11F(real k, struct mgpt *pmgpt);
local real Q12F(real k, struct mgpt *pmgpt);
local real Q13F(real k, struct mgpt *pmgpt);
local real QIF(real k, struct mgpt *pmgpt);
local real R1F(real k, struct mgpt *pmgpt);
local real R2F(real k, struct mgpt *pmgpt);
local real R1plus2F(real k, struct mgpt *pmgpt);
local real RIF(real k, struct mgpt *pmgpt);
// END:: kfunctions internal function definitios

local real tildeV(real k, struct mgpt *pmgpt);
local real tildeT(real k, struct mgpt *pmgpt);
local real xL(real k, real q, struct mgpt *pmgpt);
local real xloop(real k, real q, struct mgpt *pmgpt);
local real yL(real k, real q, struct mgpt *pmgpt);
local real yloop(real k, real q, struct mgpt *pmgpt);
local real x10(real k, real q, struct mgpt *pmgpt);
local real y10(real k, real q, struct mgpt *pmgpt);

global_qfunctions qfunctions(real qi, struct mgpt *pmgpt);
global_corrfunctions correlation_functions(real qi, struct mgpt *pmgpt);

local void postprocess_string_to_int(string, int *);

#define BIASTERMS                   3

int PostProcessing(struct mgpt *pmgpt)
{
    int process_int;

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Starting postprocessing...\n");
    }
    
    postprocess_string_to_int(pmgpt->options, &process_int);
    switch (process_int){
        case BIASTERMS: biasterms_processing(pmgpt); break;
        default: error("\nUnknown postprocessing type %s\n\n",pmgpt->options);
    }

    return _SUCCESS_;
}

local void postprocess_string_to_int(string process_str,int *process_int)
{
    *process_int = -1;
    if (strcmp(process_str,"biasterms") == 0)     *process_int=BIASTERMS;
}

#undef BIASTERMS

#define FMTCORRELATIONFUNCTIONSDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e \
%e\n"

int CLPT_correlation_processing(struct mgpt *pmgpt)
{
    stream outstr;
    pointqfunctionsTableptr p;
    real aTime;
    real dr, ri;
    int i;
//    real aTime;
    aTime = second();

    global_zacorrfunctions zacorrfun;
    global_clptcorrfunctions clptcorrfun;

    clptcorrfuncTab_ptr pc;
    
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> CLPT correlation processing...\n");
    }
    
    if (pmgpt->nqfunctionsTable<=1) {
        error("\nNumber of q's in qfunctions table must be greater than 1...\n\n",pmgpt->nqfunctionsTable);
    }
    
    i=1;
    for (p=pmgpt->Pqfunctab; p<pmgpt->Pqfunctab+pmgpt->nqfunctionsTable; p++) {
        pmgpt->qTab[i] = qqfuncs(p);
        pmgpt->XLT[i] = XLqfuncs(p);
        pmgpt->YLT[i] = YLqfuncs(p);
        pmgpt->XloopT[i] = Xloopqfuncs(p);
        pmgpt->YloopT[i] = Yloopqfuncs(p);
        pmgpt->VT[i] = Vqfuncs(p);
        pmgpt->TT[i] = Tqfuncs(p);
        pmgpt->X10T[i] = X10qfuncs(p);
        pmgpt->Y10T[i] = Y10qfuncs(p);
        pmgpt->ULT[i] = ULqfuncs(p);
        pmgpt->UloopT[i] = Uloopqfuncs(p);
        pmgpt->U11T[i] = U11qfuncs(p);
        pmgpt->U20T[i] = U20qfuncs(p);
        pmgpt->xiLT[i] = xiLqfuncs(p);
        pmgpt->LapxiT[i] = Lapxiqfuncs(p);
        pmgpt->nabla4xiT[i] = nabla4xiqfuncs(p);
        i++;
    }

    spline(pmgpt->qTab,pmgpt->XLT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->XLT2);
    spline(pmgpt->qTab,pmgpt->YLT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->YLT2);
    spline(pmgpt->qTab,pmgpt->XloopT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->XloopT2);
    spline(pmgpt->qTab,pmgpt->YloopT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->YloopT2);
    spline(pmgpt->qTab,pmgpt->VT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->VT2);
    spline(pmgpt->qTab,pmgpt->TT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->TT2);
    spline(pmgpt->qTab,pmgpt->X10T,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->X10T2);
    spline(pmgpt->qTab,pmgpt->Y10T,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->Y10T2);
    spline(pmgpt->qTab,pmgpt->ULT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->ULT2);
    spline(pmgpt->qTab,pmgpt->UloopT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->UloopT2);
    spline(pmgpt->qTab,pmgpt->U11T,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->U11T2);
    spline(pmgpt->qTab,pmgpt->U20T,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->U20T2);
    spline(pmgpt->qTab,pmgpt->xiLT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->xiLT2);
    spline(pmgpt->qTab,pmgpt->LapxiT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->LapxiT2);
    spline(pmgpt->qTab,pmgpt->nabla4xiT,pmgpt->nqfunctionsTable,1.0e30,1.0e30,pmgpt->nabla4xiT2);
    
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Testing Nr values from rmin to rmax to compute CLPT: %d %g %g\n",
                pmgpt->Nr, pmgpt->rmin, pmgpt->rmax);
    }
    if (pmgpt->Nr==1) {
        dr = 0.;
    } else
        dr = (pmgpt->rmax - pmgpt->rmin)/((real)(pmgpt->Nr - 1));
    
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Writing CLPT correlation functions to file %s...",
                pmgpt->fpfnameclptfunctions);

        outstr = stropen(pmgpt->fpfnameclptfunctions,"w!");

        fprintf(outstr,"%1s%5s%13s%12s%10s%11s%12s%12s%10s%12s%10s%11s%11s%11s%12s%11s",
            "#","r","<xiL>","<xiZA>","<xiA>",
            "<xiW>","<xi10L>","<xi10loop>","<xi20L>",
            "<xi20loop>","<xi01>","<xi02>","<xi11>",
            "<Lapxi>","<nabla4xi>",
            "<xiCLPT>\n");

        fprintf(outstr,
            "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%12s%11s%11s%11s%11s%11s",
            "#","<1>","<2>","<3>","<4>",
            "<5>","<6>","<7>","<8>",
            "<9>","<10>","<11>","<12>",
            "<13>","<14>",
            "<15>\n");
    }

    pc = pmgpt->clptcorrTab;
    for (i=1; i<=pmgpt->Nr; i++) {
        aTime = second();
        ri = pmgpt->rmin + dr*((real)(i - 1));
        zacorrfun = zacorrelation_functions(ri,pmgpt);
        clptcorrfun = clptcorrelation_functions(ri,pmgpt);

        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(outstr,FMTCORRELATIONFUNCTIONSDAT,
                zacorrfun.r,
                xiLF(ri,pmgpt),
                zacorrfun.xi,
                clptcorrfun.xiA,
                clptcorrfun.xiW,
                clptcorrfun.xi10L,
                clptcorrfun.xi10loop,
                clptcorrfun.xi20L,
                clptcorrfun.xi20loop,
                clptcorrfun.xi01,
                clptcorrfun.xi02,
                clptcorrfun.xi11,
                clptcorrfun.Lapxi,
                clptcorrfun.nabla4xi,
                zacorrfun.xi+clptcorrfun.xiA+clptcorrfun.xiW
                );
        }
        
        rclptcorrtab(pc) = zacorrfun.r;
        xiLFclptcorrtab(pc) = xiLF(ri,pmgpt);
        xiclptcorrtab(pc) = zacorrfun.xi;
        
        xiAclptcorrtab(pc) = clptcorrfun.xiA;
        xiWclptcorrtab(pc) = clptcorrfun.xiW;
        xi10Lclptcorrtab(pc) = clptcorrfun.xi10L;
        xi10loopclptcorrtab(pc) = clptcorrfun.xi10loop;
        xi20Lclptcorrtab(pc) = clptcorrfun.xi20L;
        xi20loopclptcorrtab(pc) = clptcorrfun.xi20loop;
        xi01clptcorrtab(pc) = clptcorrfun.xi01;
        xi02clptcorrtab(pc) = clptcorrfun.xi02;
        xi11clptcorrtab(pc) = clptcorrfun.xi11;
        Lapxiclptcorrtab(pc) = clptcorrfun.Lapxi;
        nabla4xiclptcorrtab(pc) = clptcorrfun.nabla4xi;
        xixiAxiWclptcorrtab(pc) = zacorrfun.xi+clptcorrfun.xiA+clptcorrfun.xiW;

        ++pc;
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        fclose(outstr);

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" finished writing.\n");

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf("\nCLPT_correlation_processing CPU time %g...\n\n",second()-aTime);

    return _SUCCESS_;
}
#undef FMTCORRELATIONFUNCTIONSDAT

#define FMTQFUNCTIONSDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e %e \
%e\n"

int qfunctions_processing(struct mgpt *pmgpt)
{
    stream outstr;
    pointQsRsTableptr p;
    pointqfunctionsTableptr q;
    real aTime;
    real qval;
    real qi;
    real dq;
    real qmin, qmax;
    int i, Nq;
//    real aTime;
    aTime = second();

    global_qfunctions qfun;
    global_corrfunctions corrfun;
    
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> qfunctions processing...");
        printf(" nQsRs = %d\n",pmgpt->nQsRsTable);
    }
//
    qmin = 0.0001;
    qmax = 300.0;
    Nq = 1200;          // same as pmgpt->nqfunctionsTable ::
                        // put as a parameter in startrun etc. also qmin and qmax
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Testing Nq values from qmin to qmax of the power spectrum: %d %g %g\n",
                Nq, qmin, qmax);
    }
    if (Nq==1) {
        dq = 0.;
    } else
        dq = (rlog10(qmax) - rlog10(qmin))/((real)(Nq - 1));
//
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Writing q functions to file %s...",pmgpt->fpfnameqfunctions);

        outstr = stropen(pmgpt->fpfnameqfunctions,"w!");

        fprintf(outstr,"%1s%5s%12s%11s%13s%11s%9s%11s%12s%11s%11s%13s%8s%11s%11s%13s%13s",
            "#","q","<XL>","<YL>","<Xloop>",
            "<Yloop>","<VT>","<TT>","<X10>",
            "<Y10>","<U10L>","<U10loop>","<U11>",
            "<U20>","<xi>","<Lapxi>",
            "<nabla4xi>\n");

        fprintf(outstr,
            "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%12s",
            "#","<1>","<2>","<3>","<4>",
            "<5>","<6>","<7>","<8>",
            "<9>","<10>","<11>","<12>",
            "<13>","<14>","<15>",
            "<16>\n");
    }

    q = pmgpt->Pqfunctab;
    for (i=1; i<=Nq; i++) {
        aTime = second();
        qval = rlog10(qmin) + dq*((real)(i - 1));
        qi = rpow(10.0,qval);
        fflush(stdout);
        qfun = qfunctions(qi,pmgpt);
        corrfun = correlation_functions(qi, pmgpt);

        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(outstr,FMTQFUNCTIONSDAT,
                qfun.q,
                qfun.XL,
                qfun.YL,
                qfun.Xloop,
                qfun.Yloop,
                qfun.VT,
                qfun.TT,
                qfun.X10,
                qfun.Y10,
                qfun.U10L,
                qfun.U10loop,
                qfun.U11,
                qfun.U20,
                corrfun.xi,
                corrfun.Lapxi,
                corrfun.nabla4xi
                );
        }
        
        qqfuncs(q) = qfun.q;
        XLqfuncs(q) = qfun.XL;
        YLqfuncs(q) = qfun.YL;
        Xloopqfuncs(q) = qfun.Xloop;
        Yloopqfuncs(q) = qfun.Yloop;
        Vqfuncs(q) = qfun.VT;
        Tqfuncs(q) = qfun.TT;
        X10qfuncs(q) = qfun.X10;
        Y10qfuncs(q) = qfun.Y10;
        ULqfuncs(q) = qfun.U10L;
        Uloopqfuncs(q) = qfun.U10loop;
        U11qfuncs(q) = qfun.U11;
        U20qfuncs(q) = qfun.U20;
        xiLqfuncs(q) = corrfun.xi;
        Lapxiqfuncs(q) = corrfun.Lapxi;
        nabla4xiqfuncs(q) = corrfun.nabla4xi;
        q++;
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
    fclose(outstr);
        printf(" finished writing (q values %d).\n", q-pmgpt->Pqfunctab);
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf("\nqfunctions_processing CPU time %g...\n\n",second()-aTime);

    return _SUCCESS_;
}
#undef FMTQFUNCTIONSDAT

#define FMTBIASTERMDAT    \
"%e %e %e %e %e %e %e %e %e %e\n"

int biasterms_processing(struct mgpt *pmgpt)
{
    stream outstr;
    pointQsRsTableptr p;
    sptpsfuncTab_ptr ps;
    real sigma2L;
    real P22, P13;
    real a10, a01, a20, a11, a02;
    real k, PSLT;
    real Ploop;
    real a02Off;
    int i;
    real aTime;
    aTime = second();

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nBias terms processing...\n");

    sigma2L = sigma2L_function(pmgpt);
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> sigma2L = %g\n",sigma2L);
    }
    
// a02 offset
    a02Off = (1./2.)*Q13QsRs(pmgpt->PQsRstab + 2);

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Writing bias terms and the power spectrum to file %s...",pmgpt->fpfnameSPTPowerSpectrum);
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        outstr = stropen(pmgpt->fpfnameSPTPowerSpectrum,"w!");

        fprintf(outstr,"%1s%5s%13s%11s%11s%11s%11s%11s%11s%11s%13s",
            "#","k","<PSLT>","<P22>","<P13>",
            "<a10>","<a01>","<a20>","<a11>","<a02>",
            "<Ploop>\n");

        fprintf(outstr,
            "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%12s",
            "#","<1>","<2>","<3>","<4>","<5>","<6>","<7>","<8>","<9>","<10>\n");
    }

    ps=pmgpt->sptpsTab;
    for (p=pmgpt->PQsRstab; p<pmgpt->PQsRstab+pmgpt->nQsRsTable; p++) {

        k = kQsRs(p);
        PSLT = PSMGLQsRs(p);
        P22 = (9./98.)*Q1QsRs(p) + (3./7.)*Q2QsRs(p) + (1./2.)*Q3QsRs(p);
        
        P13 = (10./21.)*R1QsRs(p) + (6./7.)*R2QsRs(p) - sigma2L*k*k*PSLT;
        
        a10 = (10./21.)*R1QsRs(p) + (6./7.)*R1plus2QsRs(p) + (6./7.)*R2QsRs(p)
                + (6./7.)*Q5QsRs(p) + 2.*Q7QsRs(p) + 2.*(1. - sigma2L*k*k)*PSLT;
        a01 = Q9QsRs(p) + (3./7.)*Q8QsRs(p);
        a20 = Q11QsRs(p) + (1. - sigma2L*k*k)*PSLT
              + Q9QsRs(p) + (6./7.)*R1plus2QsRs(p);
        a11 = 2.*Q12QsRs(p);
        a02 = (1./2.)*Q13QsRs(p) - a02Off;
        Ploop = PSLT + P22 + P13;
        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(outstr,FMTBIASTERMDAT,
                k, PSLT, P22, P13, a10, a01, a20, a11, a02, Ploop
                );
        }

        ksptpstab(ps) = k;
        PSLTsptps(ps) = PSLT;
        P22sptps(ps) = P22;
        P13sptps(ps) = P13;
        a10sptps(ps) = a10;
        a01sptps(ps) = a01;
        a20sptps(ps) = a20;
        a11sptps(ps) = a11;
        a02sptps(ps) = a02;
        Ploopsptps(ps) = Ploop;
        ps++;
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        fclose(outstr);
        printf(" finished writing.\n");
    }
//
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf("\nbiasterms_processing CPU time %g...\n\n",second()-aTime);

    return _SUCCESS_;
}
#undef FMTBIASTERMDAT


// BEGIN :: CLPT correlation auxiliary functions

local real XLF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->XLT, pmgpt->nqfunctionsTable, pmgpt->XLT2);
    return (func);
}

local real YLF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->YLT, pmgpt->nqfunctionsTable, pmgpt->YLT2);
    return (func);
}

local real XloopF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->XloopT, pmgpt->nqfunctionsTable, pmgpt->XloopT2);
    return (func);
}

local real YloopF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->YloopT, pmgpt->nqfunctionsTable, pmgpt->YloopT2);
    return (func);
}

local real VF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->VT, pmgpt->nqfunctionsTable, pmgpt->VT2);
    return (func);
}

local real TF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->TT, pmgpt->nqfunctionsTable, pmgpt->TT2);
    return (func);
}

local real X10F(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->X10T, pmgpt->nqfunctionsTable, pmgpt->X10T2);
    return (func);
}

local real Y10F(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->Y10T, pmgpt->nqfunctionsTable, pmgpt->Y10T2);
    return (func);
}

local real ULF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->ULT, pmgpt->nqfunctionsTable, pmgpt->ULT2);
    return (func);
}

local real UloopF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->UloopT, pmgpt->nqfunctionsTable, pmgpt->UloopT2);
    return (func);
}

local real U11F(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->U11T, pmgpt->nqfunctionsTable, pmgpt->U11T2);
    return (func);
}

local real U20F(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->U20T, pmgpt->nqfunctionsTable, pmgpt->U20T2);
    return (func);
}

local real xiLF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->xiLT, pmgpt->nqfunctionsTable, pmgpt->xiLT2);
    return (func);
}

local real LapxiF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->LapxiT, pmgpt->nqfunctionsTable, pmgpt->LapxiT2);
    return (func);
}

local real nabla4xiF(real q, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(q, pmgpt->qTab, pmgpt->nabla4xiT, pmgpt->nqfunctionsTable, pmgpt->nabla4xiT2);
    return (func);
}

// DERIVED FUNCTIONS:

local real UF(real q, struct mgpt *pmgpt)
{
    real func;
    func = ULF(q,pmgpt) + UloopF(q,pmgpt);
    return (func);
}

local real fXF(real q, struct mgpt *pmgpt)
{
    real func;
    func = 1.0/XLF(q, pmgpt);
    return (func);
}

local real hYF(real q, struct mgpt *pmgpt)
{
    real func;
    func = -YLF(q,pmgpt)/(XLF(q,pmgpt)*XLF(q,pmgpt)+ XLF(q,pmgpt)*YLF(q,pmgpt));
    return (func);
}

local real BDetF(real ff, real hh)
{
    real func;
    func = ff*rsqrt(ff+hh);
    return (func);
}

local real MZAF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = preMZAF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt), pmgpt);
    return (func);
}

local real preMZAF(real q, real r, real mu, real fx, real hy, struct mgpt *pmgpt)
{
    real func;
    func = rsqr(q)*INVSQRTDTWOPI*BDetF(fx,hy)
    * rexp(
           -0.5*(
                 hy* rsqr(q - mu*r) + fx*(rsqr(q) - 2.0*mu*q*r + rsqr(r))
                 )
           );
    return (func);
}

local real AijGijF(real q, real r, real mu, real ft, real ht, real Xloopt, real Yloopt)
{
    real func;
    func = -(rsqr(ft)*(rsqr(q) - 2.0*mu*q*r + rsqr(r)) + ht*(-1.0 + ht*rsqr(q - mu*r))
             + ft*(-3.0 + 2.0*ht*rsqr(q - mu*r)))*Xloopt
    - (ft + ht)*(-1.0 + (ft + ht)*rsqr(q - mu*r) )*Yloopt;
    return (func);
}

local real WijkGammaijkF(real q, real r, real mu, real ft, real ht, real Vt, real Tt)
{
    real func;
    func = (ft + ht)*(-q + mu*r)
    *((ft + ht)*(-3.0 + (ft + ht)*rsqr(q - mu*r))*Tt
      + 3.0*(rsqr(ft)*(rsqr(q) - 2.0*mu*q*r + rsqr(r)) + ht*(-3.0 + ht*rsqr(q - mu*r))
             + ft*(-5.0 + 2.0*ht*rsqr(q - mu*r)))*Vt);
    return (func);
}

local real qigiF(real q, real r, real mu, real ft, real ht)
{
    real func;
    func = (ft + ht)*(q - mu*r);
    return (func);
}

local real qiqjGijF(real q, real r, real mu, real ft, real ht)
{
    real func;
    func = -(ft + ht) *(-1.0 + (ft + ht) *rsqr(q - mu*r));
    return (func);
}

local real MUF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -2.0*MZAF(q, r, mu, pmgpt) * UF(q,pmgpt) * qigiF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt));
    return (func);
}

local real MA10F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -MZAF(q, r, mu, pmgpt) *AijGijF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt), X10F(q,pmgpt), Y10F(q,pmgpt));
    return (func);
}

local real MxiRF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MZAF(q, r, mu, pmgpt) *xiLF(q,pmgpt);
    return (func);
}

local real MLapxiRF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MZAF(q, r, mu, pmgpt) *LapxiF(q,pmgpt);
    return (func);
}

local real Mnabla4xiRF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MZAF(q, r, mu, pmgpt) *nabla4xiF(q,pmgpt);
    return (func);
}

local real MUUF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -MZAF(q, r, mu, pmgpt) *ULF(q,pmgpt) *ULF(q,pmgpt) *qiqjGijF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt));
    return (func);
}

local real MU11F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -MZAF(q, r, mu, pmgpt) *U11F(q,pmgpt) *qigiF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt));
    return (func);
}

local real MU20F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -MZAF(q, r, mu, pmgpt) *U20F(q,pmgpt) *qigiF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt));
    return (func);
}

local real MxiR2F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = 0.5 *MZAF(q, r, mu, pmgpt) *xiLF(q,pmgpt) *xiLF(q,pmgpt);
    return (func);
}

local real MUxiRF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -2.0 *MZAF(q, r, mu, pmgpt) *ULF(q,pmgpt) *qigiF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt)) *xiLF(q,pmgpt);
    return (func);
}

local real MAF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = -0.5*MZAF(q, r, mu, pmgpt)
    *AijGijF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt), XloopF(q,pmgpt), YloopF(q,pmgpt));
    return (func);
}

local real MWF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = +(1./6.)*MZAF(q, r, mu, pmgpt)
    *WijkGammaijkF(q, r, mu, fXF(q,pmgpt), hYF(q,pmgpt), VF(q,pmgpt), TF(q,pmgpt));
    return (func);
}


local real M10F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MUF(q, r, mu, pmgpt) + MA10F(q, r, mu, pmgpt);
    return (func);
}

local real M10LF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MUF(q, r, mu, pmgpt);
    return (func);
}

local real M10loopF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MA10F(q, r, mu, pmgpt);
    return (func);
}

local real M01F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MUUF(q, r, mu, pmgpt) + MU20F(q, r, mu, pmgpt);
    return (func);
}

local real M20F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MxiRF(q, r, mu, pmgpt) + MUUF(q, r, mu, pmgpt) + MU11F(q, r, mu, pmgpt);
    return (func);
}

local real M20LF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MxiRF(q, r, mu, pmgpt);
    return (func);
}

local real M20loopF(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MUUF(q, r, mu, pmgpt) + MU11F(q, r, mu, pmgpt);
    return (func);
}

local real M02F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MxiR2F(q, r, mu, pmgpt);
    return (func);
}

local real M11F(real q, real r, real mu, struct mgpt *pmgpt)
{
    real func;
    func = MUxiRF(q, r, mu, pmgpt);
    return (func);
}

// correlation functions

global_zacorrfunctions zacorrelation_functions(real ri, struct mgpt *pmgpt)
{
    int i, j;
//
    real *muGL, *wGL;
    int Nx;
    real qmin, qmax, dq, q;
    int Nq;
    real xip, xiaA, xiaB;
    real mu, w;
    real mza;
//
    global_zacorrfunctions_ptr zacorrfuncp;
    
    zacorrfuncp = (global_zacorrfunctions_ptr) allocate(1 * sizeof(global_zacorrfunctions));
    
    qmin = 1;
    qmax = 250.0;
    Nq = 250;
    if (Nq==1)
        dq = 0.;
    else
        dq = (qmax - qmin)/((real)(Nq - 1));
    
    Nx=128;
    muGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(-1.0,1.0,muGL,wGL,Nx);
    
    xip = 0.0;
    xiaA = 0.0;
    xiaB = 0.0;
    //
    for (i=1; i<Nq; i++) {
        q = qmin + dq*((real)(i - 1));
        for (j=1; j<=Nx; j++) {
            mu = muGL[j];
            w = wGL[j];
            mza = MZAF(q,ri,mu,pmgpt);
            xiaB += wGL[j]*mza;
        }
//
        xip += dq*(xiaA + xiaB)/2.0;
        xiaA = xiaB;
        xiaB = 0.0;
//
    }
    xip -= 1.0;
//
    rzacorrfun(zacorrfuncp)    = ri;
    xizacorrfun(zacorrfuncp)      = xip;
    
    free_dvector(wGL,1,Nx);
    free_dvector(muGL,1,Nx);
    
    return *zacorrfuncp;
}


global_clptcorrfunctions clptcorrelation_functions(real ri, struct mgpt *pmgpt)
{
    int i, j;
//
    real *muGL, *wGL;
    int Nx;
    real qmin, qmax, dq, q;
    int Nq;
    real xiAp, xiAA, xiAB;
    real xiWp, xiWA, xiWB;
    real xi10Lp, xi10LA, xi10LB;
    real xi10loopp, xi10loopA, xi10loopB;
    real xi20Lp, xi20LA, xi20LB;
    real xi20loopp, xi20loopA, xi20loopB;
    real xi01p, xi01A, xi01B;
    real xi02p, xi02A, xi02B;
    real xi11p, xi11A, xi11B;
    real Lapxip, LapxiA, LapxiB;
    real nabla4xip, nabla4xiA, nabla4xiB;
    real mu, w;
    real mA, mW, m10L, m10loop, m20L, m20loop, m01, m02, m11, mLapxi, mnabla4xi;
    
    global_clptcorrfunctions_ptr clptcorrfunp;
    
    clptcorrfunp = (global_clptcorrfunctions_ptr) allocate(1 * sizeof(global_clptcorrfunctions));
    
    qmin = 3;
    qmax = 240.0;
    Nq = 240;
    if (Nq==1)
        dq = 0.;
    else
        dq = (qmax - qmin)/((real)(Nq - 1));
    
    Nx=64;
    muGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(-1.0,1.0,muGL,wGL,Nx);
    
    xiAp = 0.0; xiAA = 0.0; xiAB = 0.0;
    xiWp = 0.0; xiWA = 0.0; xiWB = 0.0;
    xi10Lp = 0.0; xi10LA = 0.0; xi10LB = 0.0;
    xi10loopp = 0.0; xi10loopA = 0.0; xi10loopB = 0.0;
    xi20Lp = 0.0; xi20LA = 0.0; xi20LB = 0.0;
    xi20loopp = 0.0; xi20loopA = 0.0; xi20loopB = 0.0;
    xi01p = 0.0; xi01A = 0.0; xi01B = 0.0;
    xi02p = 0.0; xi02A = 0.0; xi02B = 0.0;
    xi11p = 0.0; xi11A = 0.0; xi11B = 0.0;
    Lapxip = 0.0; LapxiA = 0.0; LapxiB = 0.0;
    nabla4xip = 0.0; nabla4xiA = 0.0; nabla4xiB = 0.0;
//
    for (i=1; i<Nq; i++) {
        q = qmin + dq*((real)(i - 1));
        for (j=1; j<=Nx; j++) {
            mu = muGL[j];
            w = wGL[j];
            mA = MAF(q,ri,mu,pmgpt);
            mW = MWF(q,ri,mu,pmgpt);
            m10L = M10LF(q,ri,mu,pmgpt);
            m10loop = M10loopF(q,ri,mu,pmgpt);
            m20L = M20LF(q,ri,mu,pmgpt);
            m20loop = M20loopF(q,ri,mu,pmgpt);
            m01 = M01F(q,ri,mu,pmgpt);
            m02 = M02F(q,ri,mu,pmgpt);
            m11 = M11F(q,ri,mu,pmgpt);
            mLapxi = MLapxiRF(q,ri,mu,pmgpt);
            mnabla4xi = Mnabla4xiRF(q,ri,mu,pmgpt);
            xiAB += wGL[j]*mA;
            xiWB += wGL[j]*mW;
            xi10LB += wGL[j]*m10L;
            xi10loopB += wGL[j]*m10loop;
            xi20LB += wGL[j]*m20L;
            xi20loopB += wGL[j]*m20loop;
            xi01B += wGL[j]*m01;
            xi02B += wGL[j]*m02;
            xi11B += wGL[j]*m11;
            LapxiB += wGL[j]*mLapxi;
            nabla4xiB += wGL[j]*mnabla4xi;
        }
//
        xiAp += dq*(xiAA + xiAB)/2.0; xiAA = xiAB; xiAB = 0.0;
        xiWp += dq*(xiWA + xiWB)/2.0; xiWA = xiWB; xiWB = 0.0;
        xi10Lp += dq*(xi10LA + xi10LB)/2.0; xi10LA = xi10LB; xi10LB = 0.0;
        xi10loopp += dq*(xi10loopA + xi10loopB)/2.0; xi10loopA = xi10loopB; xi10loopB = 0.0;
        xi20Lp += dq*(xi20LA + xi20LB)/2.0; xi20LA = xi20LB; xi20LB = 0.0;
        xi20loopp += dq*(xi20loopA + xi20loopB)/2.0; xi20loopA = xi20loopB; xi20loopB = 0.0;
        xi01p += dq*(xi01A + xi01B)/2.0; xi01A = xi01B; xi01B = 0.0;
        xi02p += dq*(xi02A + xi02B)/2.0; xi02A = xi02B; xi02B = 0.0;
        xi11p += dq*(xi11A + xi11B)/2.0; xi11A = xi11B; xi11B = 0.0;
        Lapxip += dq*(LapxiA + LapxiB)/2.0; LapxiA = LapxiB; LapxiB = 0.0;
        nabla4xip += dq*(nabla4xiA + nabla4xiB)/2.0; nabla4xiA = nabla4xiB; nabla4xiB = 0.0;
//
    }
    
    rclptcorrfun(clptcorrfunp) = ri;
    xiAclptcorrfun(clptcorrfunp) = xiAp;
    xiWclptcorrfun(clptcorrfunp) = xiWp;
    xi10Lclptcorrfun(clptcorrfunp) = xi10Lp;
    xi10loopclptcorrfun(clptcorrfunp) = xi10loopp;
    xi20Lclptcorrfun(clptcorrfunp) = xi20Lp;
    xi20loopclptcorrfun(clptcorrfunp) = xi20loopp;
    xi01clptcorrfun(clptcorrfunp) = xi01p;
    xi02clptcorrfun(clptcorrfunp) = xi02p;
    xi11clptcorrfun(clptcorrfunp) = xi11p;
    Lapxiclptcorrfun(clptcorrfunp) = Lapxip;
    nabla4xiclptcorrfun(clptcorrfunp) = nabla4xip;
    
    free_dvector(wGL,1,Nx);
    free_dvector(muGL,1,Nx);
    
    return *clptcorrfunp;
}

// END :: CLPT correlation auxiliary functions


//
// AUXILIARY FUNCTIONS FOR q FUNCTIONS COMPUTATION
//

local real tildeV(real k, struct mgpt *pmgpt)
{
    real func;
    
    func= -(3./35.)*( QIF(k,pmgpt) - 3.*Q2F(k,pmgpt) + 2.*RIF(k,pmgpt) - 6.*R2F(k,pmgpt) );
    
    return (func);
}

local real tildeT(real k, struct mgpt *pmgpt)
{
    real func;
    
    func= -(9./14.)*(QIF(k,pmgpt) + 2.*Q2F(k,pmgpt) + 2.*RIF(k,pmgpt) + 4.*R2F(k,pmgpt) );
    
    return (func);
}

local real xL(real k, real q, struct mgpt *pmgpt)
{
    real func;
    
    func= PSLF(k,pmgpt)*(1./3. - rj1Bessel(k*q)/(k*q) );
    
    return (func);
}

local real xloop(real k, real q, struct mgpt *pmgpt)
{
    real func;
    
    func= ( (9./98.)*Q1F(k,pmgpt) + (10./21.)*R1F(k,pmgpt) )*(1./3. - rj1Bessel(k*q)/(k*q) );
    
    return (func);
}

local real yL(real k, real q, struct mgpt *pmgpt)
{
    real func;
    
    func= PSLF(k,pmgpt)*rj2Bessel(k*q);
    
    return (func);
}

local real yloop(real k, real q, struct mgpt *pmgpt)
{
    real func;
    
    func= ( (9./98.)*Q1F(k,pmgpt) + (10./21.)*R1F(k,pmgpt) )*rj2Bessel(k*q);
    
    return (func);
}

local real x10(real k, real q, struct mgpt *pmgpt)
{
    real func;

    func= (1./14.)*(
                    2.*RIF(k,pmgpt) - 2.*R2F(k,pmgpt) + 3.*RIF(k,pmgpt)*rj0Bessel(k*q)
                    -3.*( RIF(k,pmgpt) + 2.*R2F(k,pmgpt) + 2.*R1plus2F(k,pmgpt) + 2.*Q5F(k,pmgpt) )
                    *rj1Bessel(k*q)/(k*q)
                    );
    
    return (func);
}

local real y10(real k, real q, struct mgpt *pmgpt)
{
    real func;
    
    func= (-3./14.)*(
                     RIF(k,pmgpt) + 2.*R2F(k,pmgpt) + 2.*R1plus2F(k,pmgpt) + 2.*Q5F(k,pmgpt)
                     )
    *(rj0Bessel(k*q) - 3.*rj1Bessel(k*q)/(k*q));
    
    return (func);
}

// BEGIN:: kfunctions internal function definitios
local real DpkF(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->DpkT, pmgpt->nQsRsTable, pmgpt->DpkT2);
    return (func);
}

local real DppkF(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->DppkT, pmgpt->nQsRsTable, pmgpt->DppkT2);
    return (func);
}

local real PSLF(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->PSLMGT, pmgpt->nQsRsTable, pmgpt->PSLMGT2);
    return (func);
}

local real Q1F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q1T, pmgpt->nQsRsTable, pmgpt->Q1T2);
    return (func);
}

local real Q2F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q2T, pmgpt->nQsRsTable, pmgpt->Q2T2);
    return (func);
}

local real Q3F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q3T, pmgpt->nQsRsTable, pmgpt->Q3T2);
    return (func);
}

local real Q5F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q5T, pmgpt->nQsRsTable, pmgpt->Q5T2);
    return (func);
}

local real Q7F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q7T, pmgpt->nQsRsTable, pmgpt->Q7T2);
    return (func);
}

local real Q8F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q8T, pmgpt->nQsRsTable, pmgpt->Q8T2);
    return (func);
}

local real Q9F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q9T, pmgpt->nQsRsTable, pmgpt->Q9T2);
    return (func);
}

local real Q11F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q11T, pmgpt->nQsRsTable, pmgpt->Q11T2);
    return (func);
}

local real Q12F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q12T, pmgpt->nQsRsTable, pmgpt->Q12T2);
    return (func);
}

local real Q13F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->Q13T, pmgpt->nQsRsTable, pmgpt->Q13T2);
    return (func);
}

local real QIF(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->QIT, pmgpt->nQsRsTable, pmgpt->QIT2);
    return (func);
}

local real R1F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->R1T, pmgpt->nQsRsTable, pmgpt->R1T2);
    return (func);
}

local real R2F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->R2T, pmgpt->nQsRsTable, pmgpt->R2T2);
    return (func);
}

local real R1plus2F(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->R1plus2T, pmgpt->nQsRsTable, pmgpt->R1plus2T2);
    return (func);
}

local real RIF(real k, struct mgpt *pmgpt)
{
    real func;
    func = Interpolation_nr_local(k, pmgpt->kTab, pmgpt->RIT, pmgpt->nQsRsTable, pmgpt->RIT2);
    return (func);
}
// END:: kfunctions internal function definitios

//local  real Interpolation_nr_local(real k, double kPS[], double pPS[], int nPS, double pPS2[])
real Interpolation_nr_local(real k, double kPS[], double pPS[], int nPS, double pPS2[])
{
    real psftmp;
    
//    if ( k < kPS[1] || k > kPS[nPS] )
//        fprintf(stdout,"\n\nInterpolation_nr_local: warning! :: k is out of range... %g %g %g\n",k, kPS[1], kPS[nPS]);

    splint(kPS,pPS,pPS2,nPS,k,&psftmp);

    return (psftmp);
}


// q functions
global_qfunctions qfunctions(real qi, struct mgpt *pmgpt)
{
    global_qfunctions_ptr qfunp;
    int i, Nk;
    real dk, kvali, kvalim1, ki, kim1;
    real kk;
    real deltak;
//
    real U10Lp, U10LA, U10LB;
    real U10loopp, U10loopA, U10loopB;
    real U11p, U11A, U11B;
    real U20p, U20A, U20B;
//
    real XLp, XLA, XLB;
    real Xloopp, XloopA, XloopB;
    real X10p, X10A, X10B;
    real YLp, YLA, YLB;
    real Yloopp, YloopA, YloopB;
    real Y10p, Y10A, Y10B;
//
    real Vp, preVp, preVA, preVB;
    real Tp, TA, TB;
    
    qfunp = (global_qfunctions_ptr) allocate(1 * sizeof(global_qfunctions));
    
    Nk = 1200;
    if (Nk==1)
        dk = 0.;
    else
        dk = (rlog10(pmgpt->kmax) - rlog10(pmgpt->kmin))/((real)(Nk - 1));

    U10Lp = 0.;
    U10LA = -pmgpt->kmin*PSLF(pmgpt->kmin,pmgpt)*rj1Bessel(pmgpt->kmin*qi);

    U10loopp = 0.;
    U10loopA = -pmgpt->kmin*( (5./21.)*R1F(pmgpt->kmin,pmgpt) )*rj1Bessel(pmgpt->kmin*qi);
    U11p = 0.;
    U11A = -pmgpt->kmin*( (6./7.)*R1plus2F(pmgpt->kmin,pmgpt) )*rj1Bessel(pmgpt->kmin*qi);
    U20p = 0.;
    U20A = -pmgpt->kmin*( (3./7.)*Q8F(pmgpt->kmin,pmgpt) )*rj1Bessel(pmgpt->kmin*qi);
//
    XLp = 0.;
    XLA = xL(pmgpt->kmin, qi, pmgpt);
    Xloopp = 0.;
    XloopA = xloop(pmgpt->kmin, qi, pmgpt);
    X10p = 0.;
    X10A = x10(pmgpt->kmin, qi, pmgpt);
    YLp = 0.;
    YLA = yL(pmgpt->kmin, qi, pmgpt);
    Yloopp = 0.;
    YloopA = yloop(pmgpt->kmin, qi, pmgpt);
    Y10p = 0.;
    Y10A = y10(pmgpt->kmin, qi,pmgpt);
//
    preVp = 0.;
    preVA = tildeV(pmgpt->kmin,pmgpt)*rj1Bessel(pmgpt->kmin*qi)/pmgpt->kmin;
    Tp = 0.;
    TA = tildeT(pmgpt->kmin,pmgpt)*rj3Bessel(pmgpt->kmin*qi)/pmgpt->kmin;
//
    for (i=2; i<=Nk; i++) {
        kvali = rlog10(pmgpt->kmin) + dk*((real)(i - 1));
        kvalim1 = rlog10(pmgpt->kmin) + dk*((real)(i - 2));
        ki = rpow(10.0,kvali);
        kim1 = rpow(10.0,kvalim1);
        deltak = (ki - kim1);
        kk = rpow(10.0,kvali);
//
        U10LB = -kk*PSLF(kk,pmgpt)*rj1Bessel(kk*qi);
        U10Lp = U10Lp + (U10LA + U10LB)*deltak/2.0;
        U10LA = U10LB;
//
        U10loopB = -kk*( (5./21.)*R1F(kk,pmgpt) )*rj1Bessel(kk*qi);
        U10loopp = U10loopp + (U10loopA + U10loopB)*deltak/2.0;
        U10loopA = U10loopB;
//
        U11B = -kk*( (6./7.) *R1plus2F(kk,pmgpt) )*rj1Bessel(kk*qi);
        U11p = U11p + (U11A + U11B)*deltak/2.0;
        U11A = U11B;
//
        U20B = -kk*( (3./7.)*Q8F(kk,pmgpt) )*rj1Bessel(kk*qi);
        U20p = U20p + (U20A + U20B)*deltak/2.0;
        U20A = U20B;
//
//
        XLB = xL(kk, qi, pmgpt);
        XLp = XLp + (XLA + XLB)*deltak/2.0;
        XLA = XLB;
//
        XloopB = xloop(kk, qi, pmgpt);
        Xloopp = Xloopp + (XloopA + XloopB)*deltak/2.0;
        XloopA = XloopB;
//
        X10B = x10(kk, qi, pmgpt);
        X10p = X10p + (X10A + X10B)*deltak/2.0;
        X10A = X10B;
//
        YLB = yL(kk, qi, pmgpt);
        YLp = YLp + (YLA + YLB)*deltak/2.0;
        YLA = YLB;
//
        YloopB = yloop(kk, qi, pmgpt);
        Yloopp = Yloopp + (YloopA + YloopB)*deltak/2.0;
        YloopA = YloopB;
//
        Y10B = y10(kk, qi, pmgpt);
        Y10p = Y10p + (Y10A + Y10B)*deltak/2.0;
        Y10A = Y10B;
//
        preVB = tildeV(kk,pmgpt)*rj1Bessel(kk*qi)/kk;
        preVp = preVp + (preVA + preVB)*deltak/2.0;
        preVA = preVB;
//
        TB = tildeT(kk,pmgpt)*rj3Bessel(kk*qi)/kk;
        Tp = Tp + (TA + TB)*deltak/2.0;
        TA = TB;
//
    }
//
    U10Lp /= TWOPI2;
    U10loopp /= TWOPI2;
    U11p /= TWOPI2;
    U20p /= TWOPI2;
    //
    XLp /= PI2;
    Xloopp /= PI2;
    X10p /= PI2;
    YLp /= PI2;
    Yloopp /= PI2;
    Y10p /= PI2;
//
    Vp = preVp/PI2 - (1./5.)*Tp/PI2;
    Tp = Tp/PI2;
    if (qi<0.05) {
        Vp = 0.;
        Tp = 0.;
    }
//
    qqfun(qfunp) = qi;
    U10Lqfun(qfunp) = U10Lp;
    U10loopqfun(qfunp) = U10loopp;
    U11qfun(qfunp) = U11p;
    U20qfun(qfunp) = U20p;
    XLqfun(qfunp) = XLp;
    Xloopqfun(qfunp) = Xloopp;
    X10qfun(qfunp) = X10p;
    YLqfun(qfunp) = YLp;
    Yloopqfun(qfunp) = Yloopp;
    Y10qfun(qfunp) = Y10p;
    VTqfun(qfunp) = Vp;
    TTqfun(qfunp) = Tp;
    
    return *qfunp;
}

// correlation functions
global_corrfunctions correlation_functions(real qi, struct mgpt *pmgpt)
{
    global_corrfunctions_ptr corrfunp;
    int i, Nk;
    real kmin, kmax, dk, kvali, kvalim1, ki, kim1;
    real kk;
    real deltak;
    
    real xip, xiA, xiB;
    real Lapxip, LapxiA, LapxiB;
    real nabla4xip, nabla4xiA, nabla4xiB;
//
    corrfunp = (global_corrfunctions_ptr) allocate(1 * sizeof(global_corrfunctions));
    
    kmin = 0.0001;
    kmax = 20.0;
    Nk = 12000;
    if (Nk==1)
        dk = 0.;
    else
        dk = (rlog10(kmax) - rlog10(kmin))/((real)(Nk - 1));
    
    xip = 0.;
    xiA = rsqr(kmin)*PSLF(kmin,pmgpt)*rj0Bessel(kmin*qi);
    Lapxip = 0.;
    LapxiA = rpow(kmin,4.0)*PSLF(kmin,pmgpt)*rj0Bessel(kmin*qi)*rexp(-rsqr(kmin));
    nabla4xip = 0.;
    nabla4xiA = rpow(kmin,6.0)*PSLF(kmin,pmgpt)*rj0Bessel(kmin*qi)*rexp(-rsqr(2.0*kmin));
//
    for (i=2; i<=Nk; i++) {
        kvali = rlog10(kmin) + dk*((real)(i - 1));
        kvalim1 = rlog10(kmin) + dk*((real)(i - 2));
        ki = rpow(10.0,kvali);
        kim1 = rpow(10.0,kvalim1);
        deltak = (ki - kim1);
        kk = rpow(10.0,kvali);
//
        xiB = rsqr(kk)*PSLF(kk,pmgpt)*rj0Bessel(kk*qi);
        xip = xip + (xiA + xiB)*deltak/2.0;
        xiA = xiB;
//
        LapxiB = rsqr(kk)*xiB*rexp(-rsqr(kk));
        Lapxip = Lapxip + (LapxiA + LapxiB)*deltak/2.0;
        LapxiA = LapxiB;
//
        nabla4xiB = rpow(kk,4.0)*xiB*rexp(-rsqr(2*kk));
        nabla4xip = nabla4xip + (nabla4xiA + nabla4xiB)*deltak/2.0;
        nabla4xiA = nabla4xiB;
    }
//
    xip /= TWOPI2;
    Lapxip /= -TWOPI2;
    nabla4xip /= TWOPI2;
//
    qcorrfun(corrfunp) = qi;
    xicorrfun(corrfunp) = xip;
    Lapxicorrfun(corrfunp) = Lapxip;
    nabla4xicorrfun(corrfunp) = nabla4xip;
    
    return *corrfunp;
}

// sigma2L :: integration over the extended MG power spectrum (not using PSMG in QsRs table)
real sigma2L_function_int(real y, struct mgpt *pmgpt)
{
    real p;
    real PSL;

    p = rpow(10.0,y);
    PSL = psInterpolation_nr(p, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

    return p*PSL;
}

real sigma2L_function(struct mgpt *pmgpt)
{
    real result;
    real kmin, kmax;
    real ymin, ymax;

    kmin = pmgpt->kPS[1];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    ymin = rlog10(kmin);
    ymax = rlog10(kmax);

    result= (1.0/SIXPI2)*rlog(10.0)
    *qromo(sigma2L_function_int,ymin,ymax,midpnt,EPSQ,KK,pmgpt);

    return result;

}

#undef EPSQ
#undef KK


int set_interpolation_QsRsTable(struct mgpt *pmgpt) {
    int i;
    pointQsRsTableptr p;

    i=1;
    for (p=pmgpt->PQsRstab; p<pmgpt->PQsRstab+pmgpt->nQsRsTable; p++) {
        pmgpt->kTab[i] = kQsRs(p);
        pmgpt->Q1T[i] = Q1QsRs(p);
        pmgpt->Q2T[i] = Q2QsRs(p);
        pmgpt->Q3T[i] = Q3QsRs(p);
        pmgpt->Q5T[i] = Q5QsRs(p);
        pmgpt->Q7T[i] = Q7QsRs(p);
        pmgpt->Q8T[i] = Q8QsRs(p);
        pmgpt->Q9T[i] = Q9QsRs(p);
        pmgpt->Q11T[i] = Q11QsRs(p);
        pmgpt->Q12T[i] = Q12QsRs(p);
        pmgpt->Q13T[i] = Q13QsRs(p);
        pmgpt->QIT[i] = QIQsRs(p);
        pmgpt->R1T[i] = R1QsRs(p);
        pmgpt->R2T[i] = R2QsRs(p);
        pmgpt->R1plus2T[i] = R1plus2QsRs(p);
        pmgpt->RIT[i] = RIQsRs(p);
        pmgpt->PSLMGT[i] = PSMGLQsRs(p);
        pmgpt->DpkT[i] = DpkQsRs(p);
        pmgpt->DppkT[i] = DppkQsRs(p);
        i++;
    }

    spline(pmgpt->kTab,pmgpt->Q1T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q1T2);
    spline(pmgpt->kTab,pmgpt->Q2T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q2T2);
    spline(pmgpt->kTab,pmgpt->Q3T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q3T2);
    spline(pmgpt->kTab,pmgpt->Q5T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q5T2);
    spline(pmgpt->kTab,pmgpt->Q7T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q7T2);
    spline(pmgpt->kTab,pmgpt->Q8T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q8T2);
    spline(pmgpt->kTab,pmgpt->Q9T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q9T2);
    spline(pmgpt->kTab,pmgpt->Q11T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q11T2);
    spline(pmgpt->kTab,pmgpt->Q12T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q12T2);
    spline(pmgpt->kTab,pmgpt->Q13T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->Q13T2);
    spline(pmgpt->kTab,pmgpt->QIT,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->QIT2);
    spline(pmgpt->kTab,pmgpt->R1T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->R1T2);
    spline(pmgpt->kTab,pmgpt->R2T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->R2T2);
    spline(pmgpt->kTab,pmgpt->R1plus2T,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->R1plus2T2);
    spline(pmgpt->kTab,pmgpt->RIT,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->RIT2);
    spline(pmgpt->kTab,pmgpt->PSLMGT,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->PSLMGT2);
    spline(pmgpt->kTab,pmgpt->DpkT,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->DpkT2);
    spline(pmgpt->kTab,pmgpt->DppkT,pmgpt->nQsRsTable,1.0e30,1.0e30,pmgpt->DppkT2);

return _SUCCESS_;
}


// ===================================================
// BEGIN BLOCK OF PXD FUNCTIONS

int funcQsRs(double k, struct mgpt *pmgpt)
{
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real Dpk, Dppk, PSLMG;

    Q1 = Q1F(k,pmgpt);
    Q2 = Q2F(k,pmgpt);
    Q3 = Q3F(k,pmgpt);
    Q5 = Q5F(k,pmgpt);
    Q7 = Q7F(k,pmgpt);
    Q8 = Q8F(k,pmgpt);
    Q9 = Q9F(k,pmgpt);
    Q11 = Q11F(k,pmgpt);
    Q12 = Q12F(k,pmgpt);
    Q13 = Q13F(k,pmgpt);
    QI = QIF(k,pmgpt);
    RI = RIF(k,pmgpt);
    R1p2 = R1plus2F(k,pmgpt);
    R1 = RIF(k,pmgpt);
    R2 = R2F(k,pmgpt);

    Dpk = DpkF(k,pmgpt);
    Dppk = DppkF(k,pmgpt);
    PSLMG = PSLF(k,pmgpt);

    pmgpt->kfunctionsRow[0] = k;
    pmgpt->kfunctionsRow[1] = Q1;
    pmgpt->kfunctionsRow[2] = Q2;
    pmgpt->kfunctionsRow[3] = Q3;
    pmgpt->kfunctionsRow[4] = Q5;
    pmgpt->kfunctionsRow[5] = Q7;
    pmgpt->kfunctionsRow[6] = Q8;
    pmgpt->kfunctionsRow[7] = Q9;
    pmgpt->kfunctionsRow[8] = Q11;
    pmgpt->kfunctionsRow[9] = Q12;
    pmgpt->kfunctionsRow[10] = Q13;
    pmgpt->kfunctionsRow[11] = QI;
    pmgpt->kfunctionsRow[12] = R1;
    pmgpt->kfunctionsRow[13] = R2;
    pmgpt->kfunctionsRow[14] = R1p2;
    pmgpt->kfunctionsRow[15] = RI;
    pmgpt->kfunctionsRow[16] = Dpk;
    pmgpt->kfunctionsRow[17] = PSLMG;
    pmgpt->kfunctionsRow[18] = Dppk;

    return _SUCCESS_;
}

int biasterms_processing_row(double k, struct mgpt *pmgpt)
{
    stream outstr;
    pointQsRsTableptr p;
    real sigma2L;
    real P22, P13;
    real a10, a01, a20, a11, a02;
    real PSLT;
    real Ploop;
    real a02Off;
    int i;
//
    sigma2L = sigma2L_function(pmgpt);

// a02 offset
    a02Off = (1./2.)*Q13QsRs(pmgpt->PQsRstab + 2);

    PSLT = PSLF(k,pmgpt);
    P22 = (9./98.)*Q1F(k,pmgpt) + (3./7.)*Q2F(k,pmgpt) + (1./2.)*Q3F(k,pmgpt);
    P13 = (10./21.)*R1F(k,pmgpt) + (6./7.)*R2F(k,pmgpt) - sigma2L*k*k*PSLT;
    a10 = (10./21.)*R1F(k,pmgpt) + (6./7.)*R1plus2F(k,pmgpt) + (6./7.)*R2F(k,pmgpt)
            + (6./7.)*Q5F(k,pmgpt) + 2.*Q7F(k,pmgpt) + 2.*(1. - sigma2L*k*k)*PSLT;
    a01 = Q9F(k,pmgpt) + (3./7.)*Q8F(k,pmgpt);
    a20 = Q11F(k,pmgpt) + (1. - sigma2L*k*k)*PSLT
            + Q9F(k,pmgpt) + (6./7.)*R1plus2F(k,pmgpt);
    a11 = 2.*Q12F(k,pmgpt);
    a02 = (1./2.)*Q13F(k,pmgpt) - a02Off;
    Ploop = PSLT + P22 + P13;

    pmgpt->sptpsfunctionsRow[0] = k;
    pmgpt->sptpsfunctionsRow[1] = PSLT;
    pmgpt->sptpsfunctionsRow[2] = P22;
    pmgpt->sptpsfunctionsRow[3] = P13;
    pmgpt->sptpsfunctionsRow[4] = a10;
    pmgpt->sptpsfunctionsRow[5] = a01;
    pmgpt->sptpsfunctionsRow[6] = a20;
    pmgpt->sptpsfunctionsRow[7] = a11;
    pmgpt->sptpsfunctionsRow[8] = a02;
    pmgpt->sptpsfunctionsRow[9] = Ploop;

    return _SUCCESS_;
}

int funcqFunctions(double q, struct mgpt *pmgpt)
{
    pmgpt->qfunctionsRow[0] = q;
    pmgpt->qfunctionsRow[1] = XLF(q,pmgpt);
    pmgpt->qfunctionsRow[2] = YLF(q,pmgpt);
    pmgpt->qfunctionsRow[3] = XloopF(q,pmgpt);
    pmgpt->qfunctionsRow[4] = YloopF(q,pmgpt);
    pmgpt->qfunctionsRow[5] = VF(q,pmgpt);
    pmgpt->qfunctionsRow[6] = TF(q,pmgpt);
    pmgpt->qfunctionsRow[7] = X10F(q,pmgpt);
    pmgpt->qfunctionsRow[8] = Y10F(q,pmgpt);
    pmgpt->qfunctionsRow[9] = ULF(q,pmgpt);
    pmgpt->qfunctionsRow[10] = UloopF(q,pmgpt);
    pmgpt->qfunctionsRow[11] = U11F(q,pmgpt);
    pmgpt->qfunctionsRow[12] = U20F(q,pmgpt);
    pmgpt->qfunctionsRow[13] = xiLF(q,pmgpt);
    pmgpt->qfunctionsRow[14] = LapxiF(q,pmgpt);
    pmgpt->qfunctionsRow[15] = nabla4xiF(q,pmgpt);

    return _SUCCESS_;
}

// END BLOCK OF PXD FUNCTIONS
// ===================================================

