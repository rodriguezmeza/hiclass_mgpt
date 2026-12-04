/*==============================================================================
 MODULE: mglpt_diffeqs.c			[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"
// 2023-02-08 :: Commented the numrec header. It is in gsl nrutil :: NOT DONE
//#include "nrutil_nransi.h"

local int integration(double ystart[], int nvar, double x1, double x2, double eps, double h1,
                        double hmin, int *nok, int *nbad, int maxnsteps,
                        void (*derivsin)(double, double [], double [], struct mgpt *),
                       struct mgpt *pmgpt);

local void derivsFirstOrder(double x,double y[],double dydx[], struct mgpt *pmgpt);
local void derivsFirstOrder_LCDM(double x,double y[],double dydx[], struct mgpt *pmgpt);
local void derivsFirstOrder_EDSKERNELS(double x,double y[],double dydx[], struct mgpt *pmgpt);
local void derivsSecondOrder(double x,double y[],double dydx[], struct mgpt *pmgpt);
local void derivsThirdOrder(double eta,double y[],double dydx[], struct mgpt *pmgpt);

local void derivsFirstOrder(double x,double y[],double dydx[], struct mgpt *pmgpt)
{
    pmgpt->nrhs++;

    dydx[1] = y[2];
    dydx[2]=f1mgpt(x, pmgpt)*mu(x,pmgpt->kf,pmgpt)*y[1]-f2mgpt(x,pmgpt)*y[2];
}

local void derivsFirstOrder_LCDM(double x,double y[],double dydx[], struct mgpt *pmgpt)
{
    pmgpt->nrhs++;
    
    dydx[1] = y[2];
    dydx[2]=f1mgpt(x, pmgpt)*y[1]-f2mgpt(x,pmgpt)*y[2];
}

local void derivsFirstOrder_EDSKERNELS(double x,double y[],double dydx[], struct mgpt *pmgpt)
{
    pmgpt->nrhs++;
    
    dydx[1] = y[2];
    dydx[2]=f1mgpt(x, pmgpt)*y[1]-f2mgpt(x,pmgpt)*y[2];
}

local void derivsSecondOrder(double x,double y[],double dydx[], struct mgpt *pmgpt)
{
    pmgpt->nrhs++;
    
    dydx[1] = y[2];
    dydx[2]=f1mgpt(x, pmgpt)*mu(x,pmgpt->k1,pmgpt)*y[1]-f2mgpt(x,pmgpt)*y[2];
//
    dydx[3] = y[4];
    dydx[4]=f1mgpt(x, pmgpt)*mu(x,pmgpt->k2,pmgpt)*y[3]-f2mgpt(x,pmgpt)*y[4];
//
    dydx[5] = y[6];
    dydx[6]=f1mgpt(x, pmgpt)*mu(x,pmgpt->kf,pmgpt)*y[5]-f2mgpt(x,pmgpt)*y[6]
    + sourceA(x,pmgpt->kf,pmgpt->k1,pmgpt->k2,pmgpt)*y[1]*y[3];
//
    dydx[7] = y[8];
    dydx[8]=f1mgpt(x, pmgpt)*mu(x,pmgpt->kf,pmgpt)*y[7]-f2mgpt(x,pmgpt)*y[8]
    + sourceb(x,pmgpt->kf,pmgpt->k1,pmgpt->k2,pmgpt)*y[1]*y[3];
}

local void derivsThirdOrder(double eta,double y[],double dydx[], struct mgpt *pmgpt)
{
    pmgpt->nrhs++;
    real Dpk, Dpp, D2f, D2mf, kplusp, kpluspm;

    kplusp = kpp(pmgpt->x,pmgpt->k,pmgpt->p);
    kpluspm = kpp(-pmgpt->x,pmgpt->k,pmgpt->p);
    Dpk  = y[1];
    Dpp  = y[3];
    D2f  = y[5];
    D2mf = y[7];

    dydx[1] = y[2];
    dydx[2] = f1mgpt(eta, pmgpt)*mu(eta,pmgpt->k,pmgpt)*y[1]-f2mgpt(eta,pmgpt)*y[2];
//
    dydx[3] = y[4];
    dydx[4] = f1mgpt(eta, pmgpt)*mu(eta,pmgpt->p,pmgpt)*y[3]-f2mgpt(eta,pmgpt)*y[4];
//
    dydx[5] = y[6];
    dydx[6] = f1mgpt(eta, pmgpt)*mu(eta,kplusp,pmgpt)*y[5]-f2mgpt(eta,pmgpt)*y[6] //;
    + SD2(eta,pmgpt->x,pmgpt->k,pmgpt->p,pmgpt)*y[1]*y[3];
//
    dydx[7] = y[8];
    dydx[8] = f1mgpt(eta, pmgpt)*mu(eta,kpluspm,pmgpt)*y[7]-f2mgpt(eta,pmgpt)*y[8] //;
    + SD2(eta,-pmgpt->x,pmgpt->k,pmgpt->p,pmgpt)*y[1]*y[3];
//
    dydx[9] = y[10];
    dydx[10] = f1mgpt(eta, pmgpt)*mu(eta,pmgpt->k,pmgpt)*y[9]-f2mgpt(eta,pmgpt)*y[10]
    + S3I( eta,pmgpt->x,pmgpt->k,pmgpt->p,Dpk,Dpp,D2f,D2mf,pmgpt)
    + S3II(eta,pmgpt->x,pmgpt->k,pmgpt->p,Dpk,Dpp,D2f,D2mf,pmgpt)
    + S3FL(eta,pmgpt->x,pmgpt->k,pmgpt->p,Dpk,Dpp,D2f,D2mf,pmgpt)
    + S3dI(eta,pmgpt->x,pmgpt->k,pmgpt->p,Dpk,Dpp,D2f,D2mf,pmgpt);
}

real DpFunction(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;

    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);

    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);

    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                 &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder,pmgpt);

    Dptmp = pmgpt->yp[1][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);

    return (Dptmp);
}

real f_growth(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp, Dpptmp;

    pmgpt->kf = k;

// B: MAR:: 2023-feb-11 --
// BEGIN:: Neutrinos model:
// Additional parameters:
    real eta;
    real Neff;
    real omrv;
    real aeq;
    real pcb;
    real rf;
    real yFreeStreaming;
    real c;
    real DpEdS;
    real Nnu;
    real theta2p72;
    real pf;
    real h2;

    h2 = rsqr(pmgpt->h);

    if (pmgpt->fnu > 0){
        eta = pmgpt->xstop;                      // Log of scale factor
        Neff = 3.046;                               // Effective number of neutrinos
        omrv = 2.469*rpow(10.0, (-5.0))/(
                h2*(1.0 + (7.0/8.0)*rpow((4.0/11.0), (4.0/3.0))*Neff)
                                );                      // rad: including neutrinos
        aeq = omrv/pmgpt->OmegaM0;                  // matter-radiation equality
        pcb = 5.0/4.0 - rsqrt(1.0 + 24.0*(1.0 - pmgpt->fnu))/4.0; //neutrino supression
        c = 0.7;
        Nnu = 3.0;                                  // Number of neutrinos
        theta2p72 = rsqr(1.00);                     // T_{CMB} = 2.7*(theta272)
        pf = (k * theta2p72)/(pmgpt->OmegaM0 * h2);
        DpEdS = rexp(eta)/aeq;                      // growth function: EdS cosmology
        yFreeStreaming = 17.2*pmgpt->fnu*(1.0 + 0.488*rpow(pmgpt->fnu, -7.0/6.0))
                        *rsqr(pf*Nnu/pmgpt->fnu);
        rf = DpEdS/(1.0 + yFreeStreaming);
        pmgpt->fNu = 1.0 - pcb/(1.0 + rpow(rf,c)); // f(k)/f0
    } else
        pmgpt->fNu = 1.0;
//    fprintf(stdout,"fNu = %g\n",pmgpt->fNu);
// END:: Neutrinos model:

    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);

    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);

    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                 &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder,pmgpt);

    Dptmp = pmgpt->yp[1][pmgpt->kount];
    Dpptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);

    return (Dpptmp/Dptmp);
}

/*
// B: MAR:: 2023-feb-11 --
// BEGIN:: Neutrinos model:
real f_growth_neutrinos(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp, Dpptmp;

    pmgpt->kf = k;

// Additional parameters:
    real eta;
    real Neff;
    real omrv;
    real aeq;
    real pcb;
    real rf;
    real yFreeStreaming;
    real c;
    real DpEdS;
    real Nnu;
    real theta2p72;
    real pf;
    real h2;

    h2 = rsqr(pmgpt->h);

    if (pmgpt->fnu > 0){
        eta = pmgpt->xstop;                      // Log of scale factor
        Neff = 3.046;                               // Effective number of neutrinos
        omrv = 2.469*rpow(10.0, (-5.0))/(
                h2*(1.0 + (7.0/8.0)*rpow((4.0/11.0), (4.0/3.0))*Neff)
                                );                      // rad: including neutrinos
        aeq = omrv/pmgpt->OmegaM0;                  // matter-radiation equality
        pcb = 5.0/4.0 - rsqrt(1.0 + 24.0*(1.0 - pmgpt->fnu))/4.0; //neutrino supression
        c = 0.7;
        Nnu = 3.0;                                  // Number of neutrinos
        theta2p72 = rsqr(1.00);                     // T_{CMB} = 2.7*(theta272)
        pf = (k * theta2p72)/(pmgpt->OmegaM0 * h2);
        DpEdS = rexp(eta)/aeq;                      // growth function: EdS cosmology
        yFreeStreaming = 17.2*pmgpt->fnu*(1.0 + 0.488*rpow(pmgpt->fnu, -7.0/6.0))
                        *rsqr(pf*Nnu/pmgpt->fnu);
        rf = DpEdS/(1.0 + yFreeStreaming);
        pmgpt->fNu = 1.0 - pcb/(1.0 + rpow(rf,c)); // f(k)/f0
    } else
        pmgpt->fNu = 1.0;

    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);

    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);

    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                 &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder,pmgpt);

    Dptmp = pmgpt->yp[1][pmgpt->kount];
    Dpptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);

// Falta regresar fNu como un arreglo, igual fk/f0 (Dpptmp/Dptmp)
    return (Dpptmp/Dptmp);
}
// E: MAR:: 2023-feb-11 --
*/

real DppFunction(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;

    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);

    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);

    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                 &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder,pmgpt);

    Dptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);

    return (Dptmp);
}

real DpFunction_LCDM(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;
    
    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder_LCDM,pmgpt);
    
    Dptmp = pmgpt->yp[1][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);
    
    return (Dptmp);
}

real f_growth_LCDM(struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp, Dpptmp;
    
    pmgpt->kf = 0.0001;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder_LCDM,pmgpt);
    
    Dptmp = pmgpt->yp[1][pmgpt->kount];
    Dpptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);
    
    
    return (Dpptmp/Dptmp);
}

real DppFunction_LCDM(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;
    
    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder_LCDM,pmgpt);
    
    Dptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);
    
    return (Dptmp);
}

real DpFunction_EDSKERNELS(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;
    
    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder_EDSKERNELS,pmgpt);
    
    Dptmp = pmgpt->yp[1][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);
    
    return (Dptmp);
}

real DppFunction_EDSKERNELS(real k, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    real Dptmp;
    
    pmgpt->kf = k;
    
    ystart=dvector(1,NEQS1Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS1Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
//
    integration(ystart,NEQS1Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsFirstOrder_EDSKERNELS,pmgpt);
    
    Dptmp = pmgpt->yp[2][pmgpt->kount];
    
    free_dmatrix(pmgpt->yp,1,NEQS1Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS1Order);
    
    return (Dptmp);
}

global_D2v2_ptr DsSecondOrder_func(real kf, real k1, real k2, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    global_D2v2_ptr ptmp;
//
    pmgpt->kf = kf;
    pmgpt->k1 = k1;
    pmgpt->k2 = k2;
//
    ystart=dvector(1,NEQS2Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS2Order,1,200);
    
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    ystart[3]=rexp(pmgpt->xnow);
    ystart[4]=rexp(pmgpt->xnow);
    ystart[5]=3.0*rexp(2.0*pmgpt->xnow)/7.0;
    ystart[6]=6.0*rexp(2.0*pmgpt->xnow)/7.0;
    ystart[7]=3.0*rexp(2.0*pmgpt->xnow)/7.0;
    ystart[8]=6.0*rexp(2.0*pmgpt->xnow)/7.0;
    
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;

    integration(ystart,NEQS2Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsSecondOrder,pmgpt);
    
    ptmp = (global_D2v2_ptr) allocate(1 * sizeof(global_D2v2));

    etaD2(ptmp) = pmgpt->xp[pmgpt->kount];
    Dpk1D2(ptmp) = pmgpt->yp[1][pmgpt->kount];
    Dpk2D2(ptmp) = pmgpt->yp[3][pmgpt->kount];
    DA2D2(ptmp) = pmgpt->yp[5][pmgpt->kount];
    DA2primeD2(ptmp) = pmgpt->yp[6][pmgpt->kount];  //Modificacion-LCDMfk
    DB2D2(ptmp) = pmgpt->yp[7][pmgpt->kount];
    DB2primeD2(ptmp) = pmgpt->yp[8][pmgpt->kount];
//
    free_dmatrix(pmgpt->yp,1,NEQS2Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS2Order);
    
    return ptmp;
}

global_D3v2_ptr DsThirdOrder_func(real x, real k, real p, struct mgpt *pmgpt)
{
    int nbad,nok;
    double *ystart;
    global_D3v2_ptr ptmp;

    pmgpt->x = x;
    pmgpt->k = k;
    pmgpt->p = p;
//
    ystart=dvector(1,NEQS3Order);
    pmgpt->xp=dvector(1,200);
    pmgpt->yp=dmatrix(1,NEQS3Order,1,200);
//
    ystart[1]=rexp(pmgpt->xnow);
    ystart[2]=rexp(pmgpt->xnow);
    ystart[3]=rexp(pmgpt->xnow);
    ystart[4]=rexp(pmgpt->xnow);
//
    ystart[5]=(3.0/7.0)*rexp(2.0*pmgpt->xnow)*(1.0-rsqr(x));
    ystart[6]=(6.0/7.0)*rexp(2.0*pmgpt->xnow)*(1.0-rsqr(x));
    ystart[7]=(3.0/7.0)*rexp(2.0*pmgpt->xnow)*(1.0-rsqr(x));
    ystart[8]=(6.0/7.0)*rexp(2.0*pmgpt->xnow)*(1.0-rsqr(x));
//
    ystart[9]=(5.0/(7.0*9.0))*rexp(3.0*pmgpt->xnow)*rsqr(1.0-rsqr(x))
        *(
            1.0/(1.0 + rsqr(p/k) + 2.0 * (p/k) * x)
          + 1.0/(1.0 + rsqr(p/k) - 2.0 * (p/k) * x)
        );
//
    ystart[10]=(15.0/(7.0*9.0))*rexp(3.0*pmgpt->xnow)*rsqr(1.0-rsqr(x))
        *(
            1.0/(1.0 + rsqr(p/k) + 2.0 * (p/k) * x)
          + 1.0/(1.0 + rsqr(p/k) - 2.0 * (p/k) * x)
          );
//
    pmgpt->nrhs=0;
    pmgpt->kmax_nr=100;
    pmgpt->dxsav=(pmgpt->xstop-pmgpt->xnow)/20.0;
    integration(ystart,NEQS3Order,pmgpt->xnow,pmgpt->xstop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
                &nok,&nbad,pmgpt->maxnsteps,derivsThirdOrder,pmgpt);

    ptmp = (global_D3v2_ptr) allocate(1 * sizeof(global_D3v2));
//
    etaD3(ptmp) = pmgpt->xp[pmgpt->kount];
    DpkD3(ptmp) = pmgpt->yp[1][pmgpt->kount];
    DppD3(ptmp) = pmgpt->yp[3][pmgpt->kount];
    D2fD3(ptmp) = pmgpt->yp[5][pmgpt->kount];
    D2mfD3(ptmp) = pmgpt->yp[7][pmgpt->kount];
    D2fprimeD3(ptmp) = pmgpt->yp[6][pmgpt->kount];
    D2mfprimeD3(ptmp) = pmgpt->yp[8][pmgpt->kount];
    D3symmD3(ptmp) = pmgpt->yp[9][pmgpt->kount];
    D3symmprimeD3(ptmp) = pmgpt->yp[10][pmgpt->kount];  //Modificacion-LCDMfk
//
    free_dmatrix(pmgpt->yp,1,NEQS3Order,1,200);
    free_dvector(pmgpt->xp,1,200);
    free_dvector(ystart,1,NEQS3Order);
    
    return ptmp;
}

#define BSSTEP          0
#define NULLMETHOD      1
#define RKQS            2

// B: MAR:: 2022-oct-10 --
// Change void -> int
local int integration_interval(double ystart[], int nvar, double x1, double x2, double eps, double h1,
                       double hmin, int *nok, int *nbad, int maxnsteps,
                       void (*derivsin)(double, double [], double [], struct mgpt *),
                       struct mgpt *pmgpt)
{
    switch (pmgpt->method_int) {
        case BSSTEP:
            pmgpt->integration_status = odeint(ystart,nvar,x1,x2,eps,h1,hmin,
                   nok,nbad,maxnsteps,derivsin,bsstep,pmgpt);
            break;
//
        case RKQS:
            // B: MAR:: 2022-oct-10 --
            // Change void -> int
            pmgpt->integration_status = odeint(ystart,nvar,x1,x2,eps,h1,hmin,
                   nok,nbad,maxnsteps,derivsin,rkqs_mgpt,pmgpt);
            break;
//
        case NULLMETHOD:
            // B: MAR:: 2022-oct-10 --
            // Change void -> int
            pmgpt->integration_status = odeint(ystart,nvar,x1,x2,eps,h1,hmin,
                   nok,nbad,maxnsteps,derivsin,bsstep,pmgpt);
            break;
//
        default:
            // B: MAR:: 2022-oct-10 --
            // Change void -> int
            pmgpt->integration_status = odeint(ystart,nvar,x1,x2,eps,h1,hmin,
                   nok,nbad,maxnsteps,derivsin,bsstep,pmgpt);
            break;
    }
    if (pmgpt->integration_status == _FAILURE_) {
        pmgpt->kount = 1;
        pmgpt->xp[1] = NAN;
        for (int i=1; i<=nvar; ++i) pmgpt->yp[i][1] = NAN;
    }
    return pmgpt->integration_status;
}

local int integration(double ystart[], int nvar, double x1, double x2,
                      double eps, double h1, double hmin, int *nok, int *nbad,
                      int maxnsteps, void (*rhs)(double,double [],double [],struct mgpt *),
                      struct mgpt *pmgpt)
{
    const double transition = pmgpt->symmetron.eta_ssb;
    if ((pmgpt->model_int_flag == SYMMETRON || pmgpt->model_int_flag == SYMMETRONFULL) &&
        pmgpt->symmetron.strength != 0. && rhs == derivsFirstOrder &&
        x1 < transition && transition < x2) {
        if (integration_interval(ystart,nvar,x1,transition,eps,h1,hmin,nok,nbad,
                                 maxnsteps,rhs,pmgpt) == _FAILURE_) return _FAILURE_;
        x1 = transition;
    }
    return integration_interval(ystart,nvar,x1,x2,eps,h1,hmin,nok,nbad,maxnsteps,rhs,pmgpt);
}

int integration_method_string_to_int(string method_str,int *method_int, struct mgpt *pmgpt)
{
    *method_int=-1;
    if (strcmp(method_str,"bsstep") == 0) {
        *method_int = BSSTEP;
        strcpy(pmgpt->integration_method_comment, "bsstep integration method");
    }
//
    if (strcmp(method_str,"rkqs") == 0) {
        *method_int = RKQS;
        strcpy(pmgpt->integration_method_comment, "rkqs integration method");
    }
//
    if (strnull(method_str)) {
        *method_int = NULLMETHOD;
        strcpy(pmgpt->integration_method_comment,
               "null integration method ... running deafult (bsstep)");
        fprintf(stdout,"\n\tintegration: default integration method (bsstep)...\n");
    }
//
    if (*method_int == -1) {
        *method_int = BSSTEP;
        strcpy(pmgpt->integration_method_comment,
               "Unknown integration method ... running deafult (bsstep)");
        fprintf(stdout,"\n\tintegration: Unknown method... %s ",pmgpt->integration_method);
        fprintf(stdout,
                "\n\trunning default integration method (bsstep)...\n");
    }

    return _SUCCESS_;
}

#undef BSSTEP
#undef RKQS
#undef NULLMETHOD






