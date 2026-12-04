/*==============================================================================
 MODULE: mgpt_quad_oth.h		[class_mgpt]
 ==============================================================================*/

#ifndef _mgpt_quads_oth_h
#define _mgpt_quads_oth_h

// mgpt_quads sector::
real GaussLegendreQ1_func(real y, struct mgpt *pmgpt);
real GaussLegendreQ2_func(real y, struct mgpt *pmgpt);
real Q1_function(real eta, real ki, struct mgpt *pmgpt);
real Q1_function_AA(real eta, real ki, struct mgpt *pmgpt);
real Q2_function(real eta, real ki, struct mgpt *pmgpt);
real Q2_function_AA(real eta, real ki, struct mgpt *pmgpt);

real GaussLegendreQ3_func(real y, struct mgpt *pmgpt);
real Q3_function(real eta, real ki, struct mgpt *pmgpt);
real Q3_function_AA(real eta, real ki, struct mgpt *pmgpt);

real KQ5_function(real ki, real rr, real xv, struct mgpt *pmgpt);
real GaussLegendreQ5_func(real y, struct mgpt *pmgpt);
real Q5_function(real eta, real ki, struct mgpt *pmgpt);
real Q5_function_AA(real eta, real ki, struct mgpt *pmgpt);
real KQ8_function(real ki, real rr, real xv, struct mgpt *pmgpt);
real GaussLegendreQ8_func(real y, struct mgpt *pmgpt);
real Q8_function(real eta, real ki, struct mgpt *pmgpt);
real Q8_function_AA(real eta, real ki, struct mgpt *pmgpt);

real Q7_function(real eta, real ki, struct mgpt *pmgpt);
real Q9_function(real eta, real ki, struct mgpt *pmgpt);
real Q11_function(real eta, real ki, struct mgpt *pmgpt);
real Q12_function(real eta, real ki, struct mgpt *pmgpt);
real Q13_function(real eta, real ki, struct mgpt *pmgpt);

real GaussLegendreQ7_func(real y, struct mgpt *pmgpt);
real GaussLegendreQ9_func(real y, struct mgpt *pmgpt);
real GaussLegendreQ11_func(real y, struct mgpt *pmgpt);
real GaussLegendreQ12_func(real y, struct mgpt *pmgpt);
real GaussLegendreQ13_func(real y, struct mgpt *pmgpt);

real Q7_function_AA(real eta, real ki, struct mgpt *pmgpt);
real Q9_function_AA(real eta, real ki, struct mgpt *pmgpt);
real Q11_function_AA(real eta, real ki, struct mgpt *pmgpt);
real Q12_function_AA(real eta, real ki, struct mgpt *pmgpt);
real Q13_function_AA(real eta, real ki, struct mgpt *pmgpt);

real KQI_function(real ki, real rr, real xv, struct mgpt *pmgpt);
real GaussLegendreQI_func(real y, struct mgpt *pmgpt);
real QI_function(real eta, real ki, struct mgpt *pmgpt);
real QI_function_AA(real eta, real ki, struct mgpt *pmgpt);
real GaussLegendreR2_func(real y, struct mgpt *pmgpt);
real R2_function(real eta, real ki, struct mgpt *pmgpt);
real KRI_function(real ki, real rr, real xv, struct mgpt *pmgpt);
real GaussLegendreRI_func(real y, struct mgpt *pmgpt);
real RI_function(real eta, real ki, struct mgpt *pmgpt);
real RI_function_AA(real eta, real ki, struct mgpt *pmgpt);
real KR1p2_function(real ki, real rr, real xv, struct mgpt *pmgpt);
real GaussLegendreR1p2_func(real y, struct mgpt *pmgpt);
real R1p2_function(real eta, real ki, struct mgpt *pmgpt);
real R1p2_function_AA(real eta, real ki, struct mgpt *pmgpt);
real funcR1int(real y, struct mgpt *pmgpt);
real R1_function(real eta, real ki, struct mgpt *pmgpt);
real R1_function_AA(real eta, real ki, struct mgpt *pmgpt);
real R2_function_AA(real eta, real ki, struct mgpt *pmgpt);
//

local real KQ9_function(real k, real r, real x);
local real KQ13_function(real k, real r, real x);

local real KQ7_function(real k, real r, real x);
local real KQ11_function(real k, real r, real x);
local real KQ12_function(real k, real r, real x);

local real GaussLegendreR1_func(real y);

// BEGIN Q1

real GaussLegendreQ1_func(real y, struct mgpt *pmgpt)
{
    global_D2v2_ptr ptmp;
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q1p, Q1aA, Q1aB, KQ1;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    real KA, KB;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q1aB = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        mumax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(mumin,mumax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        k2 = ki * rsqrt(1.0 + rsqr(rr) - 2.0*rr*xv);
        if (pmgpt->model_int_flag==LCDM) {
            KQ1 = rsqr(
//                       KA_LCDM + KB_LCDM*(-1.0+(1.0-rsqr(xv))/abskmq)
                       pmgpt->KA_LCDM + pmgpt->KB_LCDM*(-1.0+(1.0-rsqr(xv))/abskmq)
                       );
        } else {
            ptmp = DsSecondOrder_func(ki, ki*rr, k2, pmgpt);
            KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KQ1 = rsqr(
                   KA + KB*(-1.0+(1.0-rsqr(xv))/abskmq)
                   );
        }
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q1aB += w*KQ1*psl;
    }

    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);

    return 2.0*rpow(pmgpt->p,3.0)*PSLB*Q1aB;
}

real Q1_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;

    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=(rlog(10.0)/FOURPI2)
    *QROMBERG(GaussLegendreQ1_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);

    return result;
}

// END Q1


// BEGIN Q2

real GaussLegendreQ2_func(real y, struct mgpt *pmgpt)
{
    global_D2v2_ptr ptmp;
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q2p, Q2aA, Q2aB, KQ2;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    real KA, KB;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q2aB = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        mumax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(mumin,mumax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        k2 = ki * rsqrt(1.0 + rsqr(rr) - 2.0*rr*xv);
        if (pmgpt->model_int_flag==LCDM) {
            KQ2 = (rr*xv*(1.0-rr*xv)/abskmq)
            *(
              pmgpt->KA_LCDM - pmgpt->KB_LCDM*((rsqr(xv)+rsqr(rr)-2.0*rr*xv)/abskmq)
              );
        } else {
            ptmp = DsSecondOrder_func(ki, ki*rr, k2, pmgpt);
            KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KQ2 = (rr*xv*(1.0-rr*xv)/abskmq)
                *(
                  KA - KB*((rsqr(xv)+rsqr(rr)-2.0*rr*xv)/abskmq)
                  );
        }
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q2aB += w*KQ2*psl;
    }

    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return 2.0*rpow(ki,2.0)*pmgpt->p*PSLB*Q2aB;
}

real Q2_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=(rlog(10.0)/FOURPI2)
    *QROMBERG(GaussLegendreQ2_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);

    return result;
}

// END Q2


// BEGIN Q3

real GaussLegendreQ3_func(real y, struct mgpt *pmgpt)
{
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q3p, Q3aA, Q3aB, KQ3;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q3aB = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        mumax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(mumin,mumax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        k2 = ki * rsqrt(1.0 + rsqr(rr) - 2.0*rr*xv);
        KQ3 = rsqr(xv)*rsqr(1.0-rr*xv)/rsqr(abskmq);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q3aB += w*KQ3*psl;
    }
    
    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return 2.0*rpow(ki,2.0)*pmgpt->p*PSLB*Q3aB;
}

real Q3_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=(rlog(10.0)/FOURPI2)
    *QROMBERG(GaussLegendreQ3_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q3


// BEGIN Q8

real KQ8_function(real ki, real rr, real xv, struct mgpt *pmgpt)
{
    real k2, KA, KB, KQ8;
    global_D2v2_ptr ptmp;

    k2 = ki * rsqrt(abskmq);
    if (pmgpt->model_int_flag==LCDM) {
        KQ8 = rsqr(rr)*(
                        pmgpt->KA_LCDM - pmgpt->KB_LCDM*rsqr(-rr+xv)/abskmq
                        );
    } else {
        ptmp = DsSecondOrder_func(ki, ki*rr, k2, pmgpt);
        KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KQ8 = rsqr(rr)*(
                    KA - KB*rsqr(-rr+xv)/abskmq
                    );
    }
    return KQ8;
}

real GaussLegendreQ8_func(real y, struct mgpt *pmgpt)
{
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q8, KQ8;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr;
    real xmin, xmax;
    real xv, w, psl;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q8 = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    xmin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    xmax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        xmax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(xmin,xmax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        KQ8 = KQ8_function(ki, rr, xv, pmgpt);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q8 += w*KQ8*psl;
    }
    
    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return pmgpt->p*PSLB*Q8;
}

real Q8_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=2.0*rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ8_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q8


// BEGIN Q9

local real KQ9_function(real ki, real rr, real xv)
{
    real KQ9;
    
    KQ9 = rr*xv*(1-rr*xv)/abskmq;
    return KQ9;
}

real GaussLegendreQ9_func(real y, struct mgpt *pmgpt)
{
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q9, KQ9;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr;
    real xmin, xmax;
    real xv, w, psl;
    int Nx;

    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q9 = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    xmin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    xmax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        xmax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(xmin,xmax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        KQ9 = KQ9_function(ki, rr, xv);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q9 += w*KQ9*psl;
    }
    
    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return pmgpt->p*PSLB*Q9;
}

real Q9_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=2.0*rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ9_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q9

// BEGIN Q13

local real KQ13_function(real ki, real rr, real xv)
{
    real KQ13;
    
    KQ13 = rsqr(rr);
    return KQ13;
}

real GaussLegendreQ13_func(real y, struct mgpt *pmgpt)
{
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real Q13, KQ13;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr;
    real xmin, xmax;
    real xv, w, psl;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q13 = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    xmin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    xmax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        xmax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(xmin,xmax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        KQ13 = KQ13_function(ki, rr, xv);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q13 += w*KQ13*psl;
    }
    
    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return pmgpt->p*PSLB*Q13;
}

real Q13_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=2.0*rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ13_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q13

// BEGIN QI

real KQI_function(real ki, real rr, real xv, struct mgpt *pmgpt)
{
    real k2, KA, KB, KQI;
    global_D2v2_ptr ptmp;
    
    k2 = ki * rsqrt(abskmq);
    if (pmgpt->model_int_flag==LCDM) {
        KQI = rsqr(rr) * (1.0 - rsqr(xv))/(1.0 + rsqr(rr) - 2.0*rr*xv)
            * (
               pmgpt->KA_LCDM - pmgpt->KB_LCDM*(rsqr(xv) + rsqr(rr) - 2.0*rr*xv)/
                (1.0 + rsqr(rr) - 2.0*rr*xv)
               );
    } else {
        ptmp = DsSecondOrder_func(ki, ki*rr, k2, pmgpt);
        KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KQI = rsqr(rr) * (1.0 - rsqr(xv))/(1.0 + rsqr(rr) - 2.0*rr*xv)
            * (
                KA - KB*(rsqr(xv) + rsqr(rr) - 2.0*rr*xv)/
                (1.0 + rsqr(rr) - 2.0*rr*xv)
            );
    }
    return KQI;
}

real GaussLegendreQI_func(real y, struct mgpt *pmgpt)
{
    int j;
    real *xGL, *wGL;
    real kmin, kmax, ki;
    real QI, KQI;
    real PSLA, PSLB;
    real rmin, rmax;
    real kk, rr;
    real xmin, xmax;
    real xv, w, psl;
    int Nx;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    QI = 0.0;
    kmin = pmgpt->kPS[2];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    rmax = kmax/ki;
    rmin = kmin/ki;
    
    xmin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
    xmax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
    if (rr>=0.5)
        xmax = 0.5/rr;
    Nx=10;
    xGL=dvector(1,Nx);
    wGL=dvector(1,Nx);
    gauleg(xmin,xmax,xGL,wGL,Nx);
    for (j=1; j<=Nx; j++) {
        xv = xGL[j];
        w = wGL[j];
        KQI = KQI_function(ki, rr, xv, pmgpt);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        QI += w*KQI*psl;
    }
    
    free_dvector(wGL,1,Nx);
    free_dvector(xGL,1,Nx);
    
    return pmgpt->p*PSLB*QI;
}

real QI_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=2.0*rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQI_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END QI


// BEGIN Q5

real KQ5_function(real ki, real rr, real xv, struct mgpt *pmgpt)
{
    real k2, KA, KB, KQ5;
    global_D2v2_ptr ptmp;
    
    k2 = ki * rsqrt(abskmq);
    if (pmgpt->model_int_flag==LCDM) {
        KQ5 = rr*xv*(
                     pmgpt->KA_LCDM - pmgpt->KB_LCDM*rsqr(-rr+xv)/abskmq
                     );
    } else {
        ptmp = DsSecondOrder_func(ki, ki*rr, k2, pmgpt);
        KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KQ5 = rr*xv*(
                    KA - KB*rsqr(-rr+xv)/abskmq
                    );
    }
    return KQ5;
}

real GaussLegendreQ5_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real Q5, KQ5;
    real PSLB;
    real kk, rr;
    real xv, w, psl;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q5 = 0.0;
    
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KQ5 = KQ5_function(ki, rr, xv, pmgpt);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q5 += w*KQ5*psl;
    }

    return pmgpt->p*PSLB*Q5;
}

real Q5_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);

    result=rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ5_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q5

// BEGIN Q7

local real KQ7_function(real ki, real rr, real xv)
{
    real KQ7;
    
    KQ7 = rsqr(xv)*(1-rr*xv)/abskmq;
    return KQ7;
}

real GaussLegendreQ7_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real Q7, KQ7;
    real PSLB;
    real kk, rr;
    real xv, w, psl;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q7 = 0.0;
    
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KQ7 = KQ7_function(ki, rr, xv);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q7 += w*KQ7*psl;
    }
    
    return pmgpt->p*PSLB*Q7;
}

real Q7_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ7_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q7

// BEGIN Q11

local real KQ11_function(real ki, real rr, real xv)
{
    real KQ11;
    
    KQ11 = rsqr(xv);
    return KQ11;
}

real GaussLegendreQ11_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real Q11, KQ11;
    real PSLB;
    real kk, rr;
    real xv, w, psl;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q11 = 0.0;
    
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KQ11 = KQ11_function(ki, rr, xv);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q11 += w*KQ11*psl;
    }
    
    return pmgpt->p*PSLB*Q11;
}

real Q11_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ11_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q11

// BEGIN Q12

local real KQ12_function(real ki, real rr, real xv)
{
    real KQ12;
    
    KQ12 = rr*xv;
    return KQ12;
}

real GaussLegendreQ12_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real Q12, KQ12;
    real PSLB;
    real kk, rr;
    real xv, w, psl;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSLB = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    Q12 = 0.0;
    
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KQ12 = KQ12_function(ki, rr, xv);
        psl = psInterpolation_nr(ki*rsqrt(abskmq), pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        Q12 += w*KQ12*psl;
    }
    
    return pmgpt->p*PSLB*Q12;
}

real Q12_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=rlog(10.0)*(rsqr(ki)/FOURPI2)
    *QROMBERG(GaussLegendreQ12_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
    
    return result;
}

// END Q12


// BEGIN R1

real funcR1int(real y, struct mgpt *pmgpt)
{
    real ftmp,fac;
    global_D3v2_ptr ptmp;
    
    pmgpt->p = rpow(10.0,y);
    fac = rpow(pmgpt->p,3.0)*psInterpolation_nr(pmgpt->p, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

    if (pmgpt->model_int_flag==LCDM) {
        ftmp = pmgpt->KR1_LCDM;
    } else {
        ptmp = DsThirdOrder_func(pmgpt->x, pmgpt->k, pmgpt->p, pmgpt);
        ftmp = (21.0/10.0)*D3symmD3(ptmp)/( DpkD3(ptmp)*DppD3(ptmp)*DppD3(ptmp) );
    }

    return fac*ftmp;
}

real R1_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result, fac, s;
    real pmin, pmax, ymin, ymax;
    int j;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);

    fac=(rlog(10.0)/FOURPI2)*psInterpolation_nr(pmgpt->k, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    
    s=0;
    for (j=1;j<=nGL(pmgpt->pGL)/2;j++) {
        pmgpt->x = xGL(pmgpt->pGL)[j];
        result =
        QROMBERG(funcR1int,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);
        s += 2.0*wGL(pmgpt->pGL)[j]*result;
    }

    return fac*s;
}

// END R1


// BEGIN R2

real GaussLegendreR2_func(real y, struct mgpt *pmgpt)
{
    real ss, fac;
    real R2aB, rr, xv, w, k2, KA, KB, KR2;
    global_D2v2_ptr ptmp;
    int j;
    
    pmgpt->p = rpow(10.0,y);
    rr = pmgpt->p/pmgpt->k;
    fac = pmgpt->p*psInterpolation_nr(pmgpt->p, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

    R2aB = 0.0;
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        k2 = pmgpt->k * rsqrt(1.0 + rsqr(rr) - 2.0*rr*xv);
        if (pmgpt->model_int_flag==LCDM) {
            KR2 = (rr*xv*(1.0-rr*xv)/abskmq)
                *(
                  pmgpt->KA_LCDM - pmgpt->KB_LCDM*rsqr(xv)
                  );
        } else {
            ptmp = DsSecondOrder_func(k2, pmgpt->k, pmgpt->p, pmgpt);
            KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KR2 = (rr*xv*(1.0-rr*xv)/abskmq)
                *(
                  KA - KB*rsqr(xv)
                  );
        }
        R2aB += w*KR2;
    }

    return fac*R2aB;
}

real R2_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);

    result=rlog(10.0)*(rsqr(pmgpt->k)/FOURPI2)*psInterpolation_nr(pmgpt->k, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt)
        *QROMBERG(GaussLegendreR2_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);

    return result;
}

// END R2

// BEGIN RI

real KRI_function(real ki, real rr, real xv, struct mgpt *pmgpt)
{
    real k2, KA, KB, KRI;
    global_D2v2_ptr ptmp;
    
    k2 = ki * rsqrt(abskmq);
    if (pmgpt->model_int_flag==LCDM) {
        KRI = (rsqr(rr)*(1.0-rsqr(xv))/abskmq)
            *(
              pmgpt->KA_LCDM - pmgpt->KB_LCDM*rsqr(xv)
              );
    } else {
        ptmp = DsSecondOrder_func(k2,ki,ki*rr,pmgpt);
        KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KRI = (rsqr(rr)*(1.0-rsqr(xv))/abskmq)
                *(
                    KA - KB*rsqr(xv)
                  );
    }
    return KRI;
}

real GaussLegendreRI_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real RI, KRI;
    real PSL;
    real kk, rr;
    real xv, w;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSL = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    RI = 0.0;

    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KRI = KRI_function(ki, rr, xv, pmgpt);
        RI += w*KRI;
    }
    
    return pmgpt->p*RI*PSL;
}

real RI_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    real PSL;
    
    pmgpt->xstop = eta;
    pmgpt->k = ki;
    PSL = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    
    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);
    
    result=rlog(10.0)*(rsqr(ki)/FOURPI2)*PSL
        *QROMBERG(GaussLegendreRI_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);

    return result;
}

// END RI


// BEGIN R1p2

real KR1p2_function(real ki, real rr, real xv, struct mgpt *pmgpt)
{
    real k2, KA, KB, KR1p2;
    global_D2v2_ptr ptmp;
    
    k2 = ki * rsqrt(abskmq);
    if (pmgpt->model_int_flag==LCDM) {
        KR1p2 = (rsqr(rr)*(1.0-rr*xv)/abskmq)
                *(
                  pmgpt->KA_LCDM - pmgpt->KB_LCDM*rsqr(xv)
                  );
    } else {
        ptmp = DsSecondOrder_func(k2,ki,ki*rr,pmgpt);
        KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
        KR1p2 = (rsqr(rr)*(1.0-rr*xv)/abskmq)
                *(
                  KA - KB*rsqr(xv)
                 );
    }
    return KR1p2;
}

real GaussLegendreR1p2_func(real y, struct mgpt *pmgpt)
{
    int j;
    real ki;
    real R1p2, KR1p2;
    real PSL;
    real kk, rr;
    real xv, w;
    
    pmgpt->p = rpow(10.0,y);
    
    kk = pmgpt->p;
    ki = pmgpt->k;
    rr = kk/ki;
    PSL = psInterpolation_nr(ki*rr, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R1p2 = 0.0;
    
    for (j=1; j<=nGL(pmgpt->pGL); j++) {
        xv = xGL(pmgpt->pGL)[j];
        w = wGL(pmgpt->pGL)[j];
        KR1p2 = KR1p2_function(ki, rr, xv, pmgpt);
        R1p2 += w*KR1p2;
    }
    
    return pmgpt->p*R1p2*PSL;
}

real R1p2_function(real eta, real ki, struct mgpt *pmgpt)
{
    real result;
    real pmin, pmax, ymin, ymax;
    real PSL;

    pmgpt->xstop = eta;
    pmgpt->k = ki;
    PSL = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

    pmin = pmgpt->kPS[11];
    pmax = pmgpt->kPS[pmgpt->nPSLT-9];
    ymin = rlog10(pmin);
    ymax = rlog10(pmax);

    result=rlog(10.0)*(rsqr(ki)/FOURPI2)*PSL
        *QROMBERG(GaussLegendreR1p2_func,ymin,ymax,midpnt,pmgpt->epsquad,KK,pmgpt);

    return result;
}

// END R1p2





global_QRs QsRs_functions_romo(real eta, real ki, struct mgpt *pmgpt)
{
    real Q1p, Q2p, Q3p, Q8p, Q9p, Q13p, QIp;
    real Q5p, Q7p, Q11p, Q12p;
    real R1p, R2p;
    real RI, R1p2;
    global_QRs_ptr QRstmp;

    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));

    Q1p = Q1_function(eta, ki, pmgpt);
    Q2p = Q2_function(eta, ki, pmgpt);
    Q3p = Q3_function(eta, ki, pmgpt);
    Q8p = Q8_function(eta, ki, pmgpt);
    Q9p = Q9_function(eta, ki, pmgpt);
    Q13p = Q13_function(eta, ki, pmgpt);
    QIp = QI_function(eta, ki, pmgpt);
    Q5p = Q5_function(eta, ki, pmgpt);
    Q7p = Q7_function(eta, ki, pmgpt);
    Q11p = Q11_function(eta, ki, pmgpt);
    Q12p = Q12_function(eta, ki, pmgpt);
    RI = RI_function(eta, ki, pmgpt);
    R1p2 = R1p2_function(eta, ki, pmgpt);

    R1p = R1_function(eta, ki, pmgpt);
    R2p = R2_function(eta, ki, pmgpt);
    
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)      = Q13p;
    QI(QRstmp)      = QIp;
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)      = Q11p;
    Q12(QRstmp)      = Q12p;
    RI(QRstmp)      = RI;
    R1p2(QRstmp)      = R1p2;
    R1(QRstmp)      = R1p;
    R2(QRstmp)      = R2p;

    return *QRstmp;
}


global_QRs QsRs_functions_romo_LCDM(real eta, real ki, struct mgpt *pmgpt)
{
    real Q1p, Q2p, Q3p, Q8p, Q9p, Q13p, QIp;
    real Q5p, Q7p, Q11p, Q12p;
    real R1p, R2p;
    real RI, R1p2;
    global_QRs_ptr QRstmp;
    
    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));
    
    Q1p = Q1_function(eta, ki, pmgpt);
    Q2p = Q2_function(eta, ki, pmgpt);
    Q3p = Q3_function(eta, ki, pmgpt);
    Q8p = Q8_function(eta, ki, pmgpt);
    Q9p = Q9_function(eta, ki, pmgpt);
    Q13p = Q13_function(eta, ki, pmgpt);
    QIp = QI_function(eta, ki, pmgpt);
    Q5p = Q5_function(eta, ki, pmgpt);
    Q7p = Q7_function(eta, ki, pmgpt);
    Q11p = Q11_function(eta, ki, pmgpt);
    Q12p = Q12_function(eta, ki, pmgpt);
    RI = RI_function(eta, ki, pmgpt);
    R1p2 = R1p2_function(eta, ki, pmgpt);
    
    R1p = RI;
    R2p = R2_function(eta, ki, pmgpt);
    
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)      = Q13p;
    QI(QRstmp)      = QIp;
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)      = Q11p;
    Q12(QRstmp)      = Q12p;
    RI(QRstmp)      = RI;
    R1p2(QRstmp)      = R1p2;
    R1(QRstmp)      = R1p;
    R2(QRstmp)      = R2p;
    
    return *QRstmp;
}

/*
// Not working ...
global_QRs QsRs_functions_romo_EDSKERNELS(real eta, real ki, struct mgpt *pmgpt)
{
    real Q1p, Q2p, Q3p, Q8p, Q9p, Q13p, QIp;
    real Q5p, Q7p, Q11p, Q12p;
    real R1p, R2p;
    real RI, R1p2;
    global_QRs_ptr QRstmp;
    
    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));
    
    Q1p = Q1_function(eta, ki, pmgpt);
    Q2p = Q2_function(eta, ki, pmgpt);
    Q3p = Q3_function(eta, ki, pmgpt);
    Q8p = Q8_function(eta, ki, pmgpt);
    Q9p = Q9_function(eta, ki, pmgpt);
    Q13p = Q13_function(eta, ki, pmgpt);
    QIp = QI_function(eta, ki, pmgpt);
    Q5p = Q5_function(eta, ki, pmgpt);
    Q7p = Q7_function(eta, ki, pmgpt);
    Q11p = Q11_function(eta, ki, pmgpt);
    Q12p = Q12_function(eta, ki, pmgpt);
    RI = RI_function(eta, ki, pmgpt);
    R1p2 = R1p2_function(eta, ki, pmgpt);
    
    R1p = RI;
    R2p = R2_function(eta, ki, pmgpt);
    
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)      = Q13p;
    QI(QRstmp)      = QIp;
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)      = Q11p;
    Q12(QRstmp)      = Q12p;
    RI(QRstmp)      = RI;
    R1p2(QRstmp)      = R1p2;
    R1(QRstmp)      = R1p;
    R2(QRstmp)      = R2p;
    
    return *QRstmp;
}
*/


#endif // !_mgpt_quads_oth_h
