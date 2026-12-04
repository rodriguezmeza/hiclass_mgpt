/*==============================================================================
	MODULE: models.c			[class_mgpt]
==============================================================================*/

#include "mgpt.h"

// ===========================================================================
// MODELS SECTION 1
// ==========================================
// Begin: HS Model global HEADERS -> local
local void set_Model_HS(struct mgpt *pmgpt);
local real OmM_HS(real eta, struct mgpt *pmgpt);
local  real H_HS(real eta, struct mgpt *pmgpt);
local  real f1_HS(real eta, struct mgpt *pmgpt);
local  real f2_HS(real eta, struct mgpt *pmgpt);
local  real A0_HS(real eta, struct mgpt *pmgpt);
local real mu_HS(real eta, real k, struct mgpt *pmgpt);
local real sourceA_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real sourceb_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real SD2_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S3I_HS(real eta, real x, real k, real p, real Dpk, real Dpp,
                real D2f, real D2mf, struct mgpt *pmgpt);
local real S3II_HS(real eta, real x, real k, real p, real Dpk, real Dpp,
                 real D2f, real D2mf, struct mgpt *pmgpt);
local real S3FL_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
local real S3dI_HS(real eta, real x, real k, real p, real Dpk, real Dpp,
                 real D2f, real D2mf, struct mgpt *pmgpt);
// End: HS Model global HEADERS
// ==========================================


// ===========================================================================
// MODELS SECTION 4
// ===========================================================================

// ===========================================================================
// Begin: Hu-Sawicky Model
// ===========================================================================

// Begin :: mglpt_fns
local real OmM_HS(real eta, struct mgpt *pmgpt)
{
    real OmMtmp;
    
    OmMtmp=1.0/(1.0 + ( (pmgpt->ol)/pmgpt->om)*rexp(3.0*eta) );
    return (OmMtmp);
}

local  real H_HS(real eta, struct mgpt *pmgpt)
{
    real Htmp;
    
    Htmp=rsqrt(pmgpt->om*rexp(-3.0*eta)+(pmgpt->ol));
    return (Htmp);
}

local  real f1_HS(real eta, struct mgpt *pmgpt)
{
    real f1tmp;
    
    f1tmp=3.0/(2.0*(1.0
                    + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                    )
               );
    return (f1tmp);
}

local  real f2_HS(real eta, struct mgpt *pmgpt)
{
    real f2tmp;
    
    f2tmp=2.0 - 3.0/(2.0*(1.0
                          + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                          )
                     );
    return (f2tmp);
}

local real A0_HS(real eta, struct mgpt *pmgpt)
{
    real A0tmp;
    
    A0tmp = 1.5*OmM_HS(eta,pmgpt)*rsqr(H_HS(eta,pmgpt))/rsqr(invH0);
    
    return (A0tmp);
}
// End :: mglpt_fns

// Begin: Hu-Sawicky Model local HEADERS
local real mass_HS(real eta, struct mgpt *pmgpt);
local real JFL_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real KFL_HS(real eta, real k, real k1, real k2, struct mgpt *pmgpt);
local real KFL2_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real PiF_HS(real eta, real k, struct mgpt *pmgpt);
local real M1_HS(real eta, struct mgpt *pmgpt);
local real M2_HS(real eta, struct mgpt *pmgpt);
local real M3_HS(real eta, struct mgpt *pmgpt);
local real S2a_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2b_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2FL_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2dI_HS(real eta, real x, real k, real p, struct mgpt *pmgpt);

local real sourcea_HS(real eta, real kf, struct mgpt *pmgpt);
local real sourceFL_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real sourcedI_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);

local real S3IIplus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real S3IIminus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real S3FLplus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real S3FLminus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real D2phiplus_HS(real eta, real x, real k, real p,
                     real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real D2phiminus_HS(real eta, real x, real k, real p,
                      real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real K3dI_HS(real eta, real x, real k,  real p,
                 real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
// End: Hu-Sawicky Model local HEADERS

local void set_Model_HS(struct mgpt *pmgpt)
{
    strcpy(pmgpt->model_comment, "HS Model");
//
// Parameters set and default values:
//    nHS=1.0;
//    fR0=1.0e-5;
//    beta2=1.0/6.0;
//    omegaBD = 0.0;
//    screening = 1.0;
    pmgpt->beta2 = 1.0/6.0;
    pmgpt->omegaBD = 0.0;
//    pmgpt->nHS = 1;
}

local real mass_HS(real eta, struct mgpt *pmgpt)
{
    real masstmp;
    
// B: MAR:: 2023-mar-01 --
//    masstmp = (1.0/invH0)*rsqrt(1.0/(2.0*rabs(pmgpt->fR0)))
    masstmp = (1.0/invH0)*rsqrt(1.0/(2.0*pmgpt->fR0))
                * rpow(pmgpt->om*rexp(-3.0*eta) + 4.0*(pmgpt->ol),(2.0+pmgpt->nHS)/2.0)
                / rpow(pmgpt->om+4.0*(pmgpt->ol),(1.0+pmgpt->nHS)/2.0);

    return (masstmp);
}

local real mu_HS(real eta, real k, struct mgpt *pmgpt)
{
    real mutmp;
    mutmp = 1.0 + (2.0*pmgpt->beta2*k*k)/(k*k + rexp(2.0*eta)*rsqr(mass_HS(eta,pmgpt)));

    return (mutmp);
}

local real PiF_HS(real eta, real k, struct mgpt *pmgpt)
{
    real PiFtmp;
    
    PiFtmp = k*k/rexp(2.0*eta) + rsqr(mass_HS(eta,pmgpt));
    
    return (PiFtmp);
}


// ---------------------------------------------------------------------------
// BEGIN :: SECOND ORDER (six second order differential equations)
//

local real M2_HS(real eta, struct mgpt *pmgpt)
{
    real M2tmp;

    M2tmp = pmgpt->screening;
    M2tmp *= (9.0/(4.0*rsqr(invH0)))*rsqr(1.0/pmgpt->fR0)
    * rpow(pmgpt->om*rexp(-3.0*eta)+4.0*(pmgpt->ol),5.0)
    / rpow(pmgpt->om+4*(pmgpt->ol),4.0);
    
    return (M2tmp);
}


local real KFL_HS(real eta, real k, real k1, real k2, struct mgpt *pmgpt)
{
    real KFLtmp;

    KFLtmp = 0.5*(rsqr(sqr(k)-sqr(k1)-sqr(k2))/(sqr(k1)*sqr(k2)))*(mu_HS(eta,k1,pmgpt)+mu_HS(eta,k2,pmgpt)-2.0)
        + 0.5*((sqr(k)-sqr(k1)-sqr(k2))/sqr(k1))*(mu_HS(eta,k1,pmgpt)-1.0)
        + 0.5*((sqr(k)-sqr(k1)-sqr(k2))/sqr(k2))*(mu_HS(eta,k2,pmgpt)-1.0);

    return (KFLtmp);
}

local real sourceA_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;

    Stmp = sourcea_HS(eta, kf, pmgpt)
            + sourceFL_HS(eta, kf, k1, k2, pmgpt)
            - sourcedI_HS(eta, kf, k1, k2, pmgpt);

    return Stmp;
}

local real sourcea_HS(real eta, real kf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*mu_HS(eta, kf, pmgpt);

    return Stmp;
}

local real sourceb_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*( mu_HS(eta, k1, pmgpt) + mu_HS(eta, k2, pmgpt) - mu_HS(eta, kf, pmgpt));

    return Stmp;
}

local real sourceFL_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*(rsqr(mass_HS(eta,pmgpt))/PiF_HS(eta,kf,pmgpt))*KFL_HS(eta, kf, k1, k2, pmgpt);

    return Stmp;
}

local real sourcedI_HS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = (1.0/6.0)*rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/(rexp(eta)*invH0))
            * rsqr(kf)*M2_HS(eta,pmgpt)/ ( PiF_HS(eta,kf,pmgpt)*PiF_HS(eta,k1,pmgpt)*PiF_HS(eta,k2,pmgpt) );
    
    return Stmp;
}

//
// END :: SECOND ORDER (six second order differential equations)
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// BEGIN :: THIRD ORDER (Dsymmetric, five second order differential equations)
//

local real M1_HS(real eta, struct mgpt *pmgpt)
{
    real M1tmp;
    
    M1tmp = 3.0*rsqr(mass_HS(eta,pmgpt));
    
    return (M1tmp);
}

local real M3_HS(real eta, struct mgpt *pmgpt)
{
    real M3tmp;

    M3tmp = pmgpt->screening;
    M3tmp *= (45.0/(8.0*rsqr(invH0)))*rpow(1.0/pmgpt->fR0,3.0)
    * rpow(pmgpt->om*rexp(-3.0*eta)+4.0*(pmgpt->ol),7.0)
    / rpow(pmgpt->om+4*(pmgpt->ol),6.0);
    
    return (M3tmp);
}

local real KFL2_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real KFLtmp;
    
    KFLtmp = 2.0*rsqr(x)*( mu_HS(eta,k,pmgpt) + mu_HS(eta,p,pmgpt)-2.0 )
            + (p*x/k)*(mu_HS(eta,k,pmgpt) - 1.0)
            + (k*x/p)*(mu_HS(eta,p,pmgpt) - 1.0);

    return (KFLtmp);
}

local real JFL_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real JFLtmp;
    
    JFLtmp = (9.0/(2.0*A0(eta,pmgpt)))
            * KFL2_HS(eta, x, k, p, pmgpt) * PiF_HS(eta, k,pmgpt) * PiF_HS(eta, p, pmgpt);

    return (JFLtmp);
}

local real D2phiplus_HS(real eta, real x, real k, real p,
                     real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real D2tmp;
    
    D2tmp = (
             (1.0 + rsqr(x))
             -( 2.0*A0(eta,pmgpt)/3.0 )
             * (
                ( M2_HS(eta,pmgpt) + JFL_HS(eta,x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD) )
                / (3.0*PiF_HS(eta,k,pmgpt)*PiF_HS(eta,p,pmgpt))
                )
             ) * Dpk*Dpp + D2f;
    
    return (D2tmp);
}

local real D2phiminus_HS(real eta, real x, real k, real p,
                     real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real D2tmp;
    
    D2tmp = (
             (1.0 + rsqr(x))
             -( 2.0*A0(eta,pmgpt)/3.0 )
             * (
                ( M2_HS(eta,pmgpt) + JFL_HS(eta,-x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD) )
                / (3.0*PiF_HS(eta,k,pmgpt)*PiF_HS(eta,p,pmgpt))
                )
             ) * Dpk*Dpp + D2mf;

    return (D2tmp);
}

local real K3dI_HS(real eta, real x, real k,  real p,
                 real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real K3tmp, kplusp, kpluspm;
    real t1, t2, t3, t4, t5, t6;

    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);

    t1 = 2.0*rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/invH0)
            *(M2_HS(eta,pmgpt)/(PiF_HS(eta,k,pmgpt)*PiF_HS(eta,0,pmgpt)));

    t2 = (1.0/3.0)*(rpow(OmM_HS(eta,pmgpt),3.0)*rpow(H_HS(eta,pmgpt),4.0)/rpow(invH0,4) )
        *(
            M3_HS(eta,pmgpt) - M2_HS(eta,pmgpt)*(M2_HS(eta,pmgpt) + JFL_HS(eta,-1.0,p,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
                        /(PiF_HS(eta,0,pmgpt))
          ) / ( rsqr(PiF_HS(eta,p,pmgpt)) * PiF_HS(eta,k,pmgpt) );

    t3 = rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/invH0)
        *(M2_HS(eta,pmgpt)/(PiF_HS(eta,p,pmgpt)*PiF_HS(eta,kplusp,pmgpt)))
        *(
            1.0 + rsqr(x) + (D2f)/(Dpk*Dpp)
          );
    
    t4 = (1.0/3.0)*(rpow(OmM_HS(eta,pmgpt),3.0)*rpow(H_HS(eta,pmgpt),4.0)/rpow(invH0,4) )
        *(
            M3_HS(eta,pmgpt) - M2_HS(eta,pmgpt)*(M2_HS(eta,pmgpt) + JFL_HS(eta,x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
                        /(PiF_HS(eta,kplusp,pmgpt))
          ) / ( rsqr(PiF_HS(eta,p,pmgpt)) * PiF_HS(eta,k,pmgpt) );
    
    t5 = rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/invH0)
        *(M2_HS(eta,pmgpt)/(PiF_HS(eta,p,pmgpt)*PiF_HS(eta,kpluspm,pmgpt)))
        *(
            1.0 + rsqr(x) + (D2mf)/(Dpk*Dpp)
          );
    
    t6 = (1.0/3.0)*(rpow(OmM_HS(eta,pmgpt),3.0)*rpow(H_HS(eta,pmgpt),4.0)/rpow(invH0,4) )
        *(
          M3_HS(eta,pmgpt) - M2_HS(eta,pmgpt)*(M2_HS(eta,pmgpt) + JFL_HS(eta,-x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
                /(PiF_HS(eta,kpluspm,pmgpt))
          ) / ( rsqr(PiF_HS(eta,p,pmgpt)) * PiF_HS(eta,k,pmgpt) );

    K3tmp = t1 + t2 + t3 + t4 + t5 + t6;

    return (K3tmp);
}

local real S2a_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;

    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*mu_HS(eta,kplusp,pmgpt);

    return Dtmp;
}

local real S2b_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*(mu_HS(eta,k,pmgpt)+mu_HS(eta,p,pmgpt)-mu_HS(eta,kplusp,pmgpt));
    
    return Dtmp;
}

local real S2FL_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*(
                    M1_HS(eta,pmgpt)/(3.0*PiF_HS(eta,kplusp,pmgpt))
                    *KFL2_HS(eta,x,k,p,pmgpt)
                    );
    return Dtmp;
}

local real S2dI_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = (1.0/6.0)*
            rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/(rexp(eta)*invH0))
        * ( (rsqr(kplusp)*M2_HS(eta,pmgpt)) / (PiF_HS(eta,kplusp,pmgpt)*PiF_HS(eta,k,pmgpt)*PiF_HS(eta,p,pmgpt)));

    return Dtmp;
}

local real SD2_HS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp;

    Dtmp = S2a_HS(eta, x, k, p, pmgpt) -  S2b_HS(eta, x, k, p, pmgpt)*rsqr(x)
        + S2FL_HS(eta, x, k, p, pmgpt) - S2dI_HS(eta, x, k, p, pmgpt);

    return Dtmp;
}

local real S3I_HS(real eta, real x, real k, real p, real Dpk, real Dpp,
                real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kplusp, kpluspm;

    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);
    Stmp = (
            f1mgpt(eta,pmgpt)*(mu_HS(eta,p,pmgpt)+mu_HS(eta,kplusp,pmgpt)-mu_HS(eta,k,pmgpt))*D2f*Dpp
                + SD2_HS(eta,x,k,p,pmgpt)*Dpk*Dpp*Dpp
            )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) + 2.0*(p/k)*x)
        + (
           f1mgpt(eta,pmgpt)*(mu_HS(eta,p,pmgpt)+mu_HS(eta,kpluspm,pmgpt)-mu_HS(eta,k,pmgpt))*D2mf*Dpp
            + SD2_HS(eta,-x,k,p,pmgpt)*Dpk*Dpp*Dpp
           )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) - 2.0*(p/k)*x);

    return (Stmp);
}

local real S3IIplus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real Stmp, kplusp;
    
    kplusp = kpp(x,k,p);
    
    Stmp =
    -f1mgpt(eta,pmgpt)*(mu_HS(eta,p,pmgpt)+mu_HS(eta,kplusp,pmgpt)-2.0*mu_HS(eta,k,pmgpt))
    * Dpp*( D2f + Dpk*Dpp*rsqr(x) )
    
    -f1mgpt(eta,pmgpt)*(mu_HS(eta,kplusp,pmgpt)-mu_HS(eta,k,pmgpt))*Dpk*Dpp*Dpp
    
    -(
      (M1_HS(eta,pmgpt)/(3.0*PiF_HS(eta,kplusp,pmgpt))) * f1mgpt(eta,pmgpt)*KFL2_HS(eta,x,k,p,pmgpt)
      -rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/invH0)
      * (M2_HS(eta,pmgpt)*kplusp*kplusp*rexp(-2.0*eta))
      / (6.0*PiF_HS(eta,kplusp,pmgpt)*PiF_HS(eta,k,pmgpt)*PiF_HS(eta,p,pmgpt))
      )*Dpk*Dpp*Dpp;
    
    return (Stmp);
}

local real S3IIminus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kpluspm;

    kpluspm = kpp(-x,k,p);

    Stmp =
    -f1mgpt(eta,pmgpt)*(mu_HS(eta,p,pmgpt)+mu_HS(eta,kpluspm,pmgpt)-2.0*mu_HS(eta,k,pmgpt))
    * Dpp*( D2mf + Dpk*Dpp*rsqr(x) )
    
    -f1mgpt(eta,pmgpt)*(mu_HS(eta,kpluspm,pmgpt)-mu_HS(eta,k,pmgpt))*Dpk*Dpp*Dpp
    
    -(
      (M1_HS(eta,pmgpt)/(3.0*PiF_HS(eta,kpluspm,pmgpt))) * f1mgpt(eta,pmgpt)*KFL2_HS(eta,-x,k,p,pmgpt)
      -rsqr(OmM_HS(eta,pmgpt)*H_HS(eta,pmgpt)/invH0)
      * (M2_HS(eta,pmgpt)*kpluspm*kpluspm*rexp(-2.0*eta))
      / (6.0*PiF_HS(eta,kpluspm,pmgpt)*PiF_HS(eta,k,pmgpt)*PiF_HS(eta,p,pmgpt))
      )*Dpk*Dpp*Dpp;
    
    return (Stmp);
}

local real S3II_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp =  S3IIplus_HS(eta, x, k, p, Dpk, Dpp, D2f, pmgpt)
         + S3IIminus_HS(eta, x, k, p, Dpk, Dpp, D2mf, pmgpt);

    return (Stmp);
}

local real S3FLplus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real Stmp, kplusp;
    
    kplusp = kpp(x,k,p);
    
    Stmp = f1mgpt(eta,pmgpt)*(M1_HS(eta,pmgpt)/(3.0*PiF_HS(eta,k,pmgpt)))
    *(
        (2.0*rsqr(p+k*x)/rsqr(kplusp) - 1.0 - (k*x)/p )
        *( mu_HS(eta,p,pmgpt)-1.0 )* D2f * Dpp
      
        + ( (rsqr(p) + 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kplusp) )
        *( mu_HS(eta,kplusp,pmgpt) - 1.0) * D2phiplus_HS(eta,x,k,p,Dpk,Dpp,D2f,pmgpt) * Dpp
      
      + 3.0*rsqr(x)*( mu_HS(eta,k,pmgpt) + mu_HS(eta,p,pmgpt) - 2.0 ) * Dpk * Dpp * Dpp
    );
    
    return (Stmp);
}

local real S3FLminus_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kpluspm;
    
    kpluspm = kpp(-x,k,p);
    
    Stmp = f1mgpt(eta,pmgpt)*(M1_HS(eta,pmgpt)/(3.0*PiF_HS(eta,k,pmgpt)))
    *(
      (2.0*rsqr(p-k*x)/rsqr(kpluspm) - 1.0 + (k*x)/p )
      *( mu_HS(eta,p,pmgpt)-1.0 )* D2mf * Dpp
      
      + ( (rsqr(p) - 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kpluspm) )
      *( mu_HS(eta,kpluspm,pmgpt) - 1.0) * D2phiminus_HS(eta,x,k,p,Dpk,Dpp,D2mf,pmgpt) * Dpp
      
      + 3.0*rsqr(x)*( mu_HS(eta,k,pmgpt) + mu_HS(eta,p,pmgpt) - 2.0 ) * Dpk * Dpp * Dpp
      );
    
    return (Stmp);
}

local real S3FL_HS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;

    Stmp = S3FLplus_HS(eta, x, k, p, Dpk, Dpp, D2f, pmgpt)
        + S3FLminus_HS(eta, x, k, p, Dpk, Dpp, D2mf, pmgpt);

    return (Stmp);
}

local real S3dI_HS(real eta, real x, real k, real p, real Dpk, real Dpp,
                 real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = -(rsqr(k)/rexp(2.0*eta))
        *(1.0/(6.0*PiF_HS(eta,k,pmgpt)))
        *K3dI_HS(eta,x,k,p,Dpk,Dpp,D2f,D2mf,pmgpt)*Dpk*Dpp*Dpp;

    return (Stmp);
}

//
// END :: THIRD ORDER (Dsymmetric, five second order differential equations)
// ---------------------------------------------------------------------------

// ===========================================================================
// End: Hu-Sawicky Model
// ===========================================================================
