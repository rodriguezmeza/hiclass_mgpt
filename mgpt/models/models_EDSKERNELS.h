/*==============================================================================
	MODULE: models_EDSKERNELS.h			[mgpt]
==============================================================================*/

//#include "mgpt.h"

// STATIC problem: gcc version 11
//#define global
//#include "globaldefs.h"
//#include "protodefs.h"

// TEMPLATE FOR THE USER
//#include "models_user.h"

// ===========================================================================
// MODELS SECTION 1
// ==========================================
// Begin: EDSKERNELS Model global HEADERS -> local
int set_Model_EDSKERNELS(struct mgpt *pmgpt);
local real OmM_EDSKERNELS(real eta, struct mgpt *pmgpt);
local  real H_EDSKERNELS(real eta, struct mgpt *pmgpt);
local  real f1_EDSKERNELS(real eta, struct mgpt *pmgpt);
local  real f2_EDSKERNELS(real eta, struct mgpt *pmgpt);
local  real A0_EDSKERNELS(real eta, struct mgpt *pmgpt);
local real mu_EDSKERNELS(real eta, real k);
local real sourceA_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real sourceb_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real SD2_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S3I_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp,
                  real D2f, real D2mf, struct mgpt *pmgpt);
local real S3II_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt);
local real S3FL_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
local real S3dI_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt);
// End: EDSKERNELS Model global HEADERS
// ==========================================


// ===========================================================================
// MODELS SECTION 4
// ===========================================================================

// ===========================================================================
// Begin: EDSKERNELS Model
// ===========================================================================

// Begin :: mglpt_fns
local real OmM_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real OmMtmp;
    
    OmMtmp=1.0/(1.0 + ( (pmgpt->ol)/pmgpt->om)*rexp(3.0*eta) );
    return (OmMtmp);
}

local  real H_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real Htmp;
    
    Htmp=rsqrt(pmgpt->om*rexp(-3.0*eta)+(pmgpt->ol));
    return (Htmp);
}


local  real f1_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real f1tmp;
    
    f1tmp=3.0/(2.0*(1.0
                    + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                    )
               );
    return (f1tmp);
}

local  real f2_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real f2tmp;
    
    f2tmp=2.0 - 3.0/(2.0*(1.0
                          + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                          )
                     );
    return (f2tmp);
}

local real A0_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real A0tmp;
    
    A0tmp = 1.5*OmM_EDSKERNELS(eta,pmgpt)*rsqr(H_EDSKERNELS(eta,pmgpt))/rsqr(invH0);
    
    return (A0tmp);
}
// End :: mglpt_fns

// Begin: EDSKERNELS Model local HEADERS
local real mass_EDSKERNELS(real eta, struct mgpt *pmgpt);
local real JFL_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real KFL_EDSKERNELS(real eta, real k, real k1, real k2);
local real KFL2_EDSKERNELS(real eta, real x, real k, real p);
local real PiF_EDSKERNELS(real eta, real k, struct mgpt *pmgpt);
local real M1_EDSKERNELS(real eta, struct mgpt *pmgpt);
local real M2_EDSKERNELS(real eta, struct mgpt *pmgpt);
local real M3_EDSKERNELS(real eta, struct mgpt *pmgpt);
local real S2a_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2b_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2FL_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2dI_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt);

local real sourcea_EDSKERNELS(real eta, real kf, struct mgpt *pmgpt);
local real sourceFL_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real sourcedI_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);

local real S3IIplus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real S3IIminus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real S3FLplus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real S3FLminus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real D2phiplus_EDSKERNELS(real eta, real x, real k, real p,
                        real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real D2phiminus_EDSKERNELS(real eta, real x, real k, real p,
                         real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real K3dI_EDSKERNELS(real eta, real x, real k,  real p,
                   real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
// End: EDSKERNELS Model local HEADERS

int set_Model_EDSKERNELS(struct mgpt *pmgpt)
{
    strcpy(pmgpt->model_comment, "EDSKERNELS Model");
    //
    // Parameters set and default values:
    //    nHS=1.0;
    //    fR0=1.0e-5;
    //    beta2=1.0/6.0;
    //    omegaBD = 0.0;
    //    screening = 1.0;
//    pmgpt->beta2 = 0.0;
//    cmd.omegaBD = 0.0;

    return _SUCCESS_;
}

local real mass_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real masstmp;
    
    masstmp = (1.0/invH0)*rsqrt(1.0/(2.0*pmgpt->fR0))
    * rpow(pmgpt->om*rexp(-3.0*eta) + 4.0*(pmgpt->ol),(2.0+pmgpt->nHS)/2.0)
    / rpow(pmgpt->om+4.0*(pmgpt->ol),(1.0+pmgpt->nHS)/2.0);
    
    return (masstmp);
}

local real mu_EDSKERNELS(real eta, real k)
{
    real mutmp;
    mutmp = 1.0;
    return (mutmp);
}

local real PiF_EDSKERNELS(real eta, real k, struct mgpt *pmgpt)
{
    real PiFtmp;
    
    PiFtmp = k*k/rexp(2.0*eta) + rsqr(mass_EDSKERNELS(eta, pmgpt));
    
    return (PiFtmp);
}


// ---------------------------------------------------------------------------
// BEGIN :: SECOND ORDER (six second order differential equations)
//

local real M2_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real M2tmp;
    
    M2tmp = (9.0/(4.0*rsqr(invH0)))*rsqr(1.0/pmgpt->fR0)
    * rpow(pmgpt->om*rexp(-3.0*eta)+4.0*(pmgpt->ol),5.0)
    / rpow(pmgpt->om+4*(pmgpt->ol),4.0);
    
    return (M2tmp);
}


local real KFL_EDSKERNELS(real eta, real k, real k1, real k2)
{
    real KFLtmp;
    
    KFLtmp = 0.5*(rsqr(sqr(k)-sqr(k1)-sqr(k2))/(sqr(k1)*sqr(k2)))*(mu_EDSKERNELS(eta,k1)+mu_EDSKERNELS(eta,k2)-2.0)
    + 0.5*((sqr(k)-sqr(k1)-sqr(k2))/sqr(k1))*(mu_EDSKERNELS(eta,k1)-1.0)
    + 0.5*((sqr(k)-sqr(k1)-sqr(k2))/sqr(k2))*(mu_EDSKERNELS(eta,k2)-1.0);
    
    return (KFLtmp);
}

local real sourceA_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = sourcea_EDSKERNELS(eta, kf, pmgpt)
            + sourceFL_EDSKERNELS(eta, kf, k1, k2, pmgpt)
            - sourcedI_EDSKERNELS(eta, kf, k1, k2, pmgpt);

    return Stmp;
}

local real sourcea_EDSKERNELS(real eta, real kf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*mu_EDSKERNELS(eta, kf);
    
    return Stmp;
}

local real sourceb_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*( mu_EDSKERNELS(eta, k1) + mu_EDSKERNELS(eta, k2) - mu_EDSKERNELS(eta, kf));
    
    return Stmp;
}

local real sourceFL_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = f1mgpt(eta,pmgpt)*(rsqr(mass_EDSKERNELS(eta, pmgpt))/PiF_EDSKERNELS(eta,kf,pmgpt))*KFL_EDSKERNELS(eta, kf, k1, k2);
    
    return Stmp;
}

local real sourcedI_EDSKERNELS(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = (1.0/6.0)*rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/(rexp(eta)*invH0))
    * rsqr(kf)*M2_EDSKERNELS(eta,pmgpt)/ ( PiF_EDSKERNELS(eta,kf,pmgpt)*PiF_EDSKERNELS(eta,k1,pmgpt)*PiF_EDSKERNELS(eta,k2,pmgpt) );
    
    return Stmp;
}

//
// END :: SECOND ORDER (six second order differential equations)
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// BEGIN :: THIRD ORDER (Dsymmetric, five second order differential equations)
//

local real M1_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real M1tmp;
    
    M1tmp = 3.0*rsqr(mass_EDSKERNELS(eta, pmgpt));
    
    return (M1tmp);
}

local real M3_EDSKERNELS(real eta, struct mgpt *pmgpt)
{
    real M3tmp;
    
    M3tmp = (45.0/(8.0*rsqr(invH0)))*rpow(1.0/pmgpt->fR0,3.0)
    * rpow(pmgpt->om*rexp(-3.0*eta)+4.0*(pmgpt->ol),7.0)
    / rpow(pmgpt->om+4*(pmgpt->ol),6.0);
    
    return (M3tmp);
}

local real KFL2_EDSKERNELS(real eta, real x, real k, real p)
{
    real KFLtmp;
    
    KFLtmp = 2.0*rsqr(x)*( mu_EDSKERNELS(eta,k) + mu_EDSKERNELS(eta,p)-2.0 )
    + (p*x/k)*(mu_EDSKERNELS(eta,k) - 1.0)
    + (k*x/p)*(mu_EDSKERNELS(eta,p) - 1.0);
    
    return (KFLtmp);
}

local real JFL_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real JFLtmp;
    
    JFLtmp = (9.0/(2.0*A0(eta,pmgpt)))
    * KFL2_EDSKERNELS(eta, x, k, p) * PiF_EDSKERNELS(eta, k, pmgpt) * PiF_EDSKERNELS(eta, p, pmgpt);
    
    return (JFLtmp);
}

local real D2phiplus_EDSKERNELS(real eta, real x, real k, real p,
                        real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real D2tmp;
    
    D2tmp = (
             (1.0 + rsqr(x))
             -( 2.0*A0(eta,pmgpt)/3.0 )
             * (
                ( M2_EDSKERNELS(eta,pmgpt) + JFL_EDSKERNELS(eta,x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD) )
                / (3.0*PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,p,pmgpt))
                )
             ) * Dpk*Dpp + D2f;
    
    return (D2tmp);
}

local real D2phiminus_EDSKERNELS(real eta, real x, real k, real p,
                         real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real D2tmp;
    
    D2tmp = (
             (1.0 + rsqr(x))
             -( 2.0*A0(eta,pmgpt)/3.0 )
             * (
                ( M2_EDSKERNELS(eta,pmgpt) + JFL_EDSKERNELS(eta,-x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD) )
                / (3.0*PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,p,pmgpt))
                )
             ) * Dpk*Dpp + D2mf;
    
    return (D2tmp);
}

local real K3dI_EDSKERNELS(real eta, real x, real k,  real p,
                   real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real K3tmp, kplusp, kpluspm;
    real t1, t2, t3, t4, t5, t6;
    
    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);
    
    t1 = 2.0*rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/invH0)
    *(M2_EDSKERNELS(eta,pmgpt)/(PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,0,pmgpt)));
    
    t2 = (1.0/3.0)*(rpow(OmM_EDSKERNELS(eta,pmgpt),3.0)*rpow(H_EDSKERNELS(eta,pmgpt),4.0)/rpow(invH0,4) )
    *(
      M3_EDSKERNELS(eta,pmgpt) - M2_EDSKERNELS(eta,pmgpt)*(M2_EDSKERNELS(eta,pmgpt) + JFL_EDSKERNELS(eta,-1.0,p,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
      /(PiF_EDSKERNELS(eta,0,pmgpt))
      ) / ( rsqr(PiF_EDSKERNELS(eta,p,pmgpt)) * PiF_EDSKERNELS(eta,k,pmgpt) );
    
    t3 = rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/invH0)
    *(M2_EDSKERNELS(eta,pmgpt)/(PiF_EDSKERNELS(eta,p,pmgpt)*PiF_EDSKERNELS(eta,kplusp,pmgpt)))
    *(
      1.0 + rsqr(x) + (D2f)/(Dpk*Dpp)
      );
    
    t4 = (1.0/3.0)*(rpow(OmM_EDSKERNELS(eta,pmgpt),3.0)*rpow(H_EDSKERNELS(eta,pmgpt),4.0)/rpow(invH0,4) )
    *(
      M3_EDSKERNELS(eta,pmgpt) - M2_EDSKERNELS(eta,pmgpt)*(M2_EDSKERNELS(eta,pmgpt) + JFL_EDSKERNELS(eta,x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
      /(PiF_EDSKERNELS(eta,kplusp,pmgpt))
      ) / ( rsqr(PiF_EDSKERNELS(eta,p,pmgpt)) * PiF_EDSKERNELS(eta,k,pmgpt) );
    
    t5 = rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/invH0)
    *(M2_EDSKERNELS(eta,pmgpt)/(PiF_EDSKERNELS(eta,p,pmgpt)*PiF_EDSKERNELS(eta,kpluspm,pmgpt)))
    *(
      1.0 + rsqr(x) + (D2mf)/(Dpk*Dpp)
      );
    
    t6 = (1.0/3.0)*(rpow(OmM_EDSKERNELS(eta,pmgpt),3.0)*rpow(H_EDSKERNELS(eta,pmgpt),4.0)/rpow(invH0,4) )
    *(
      M3_EDSKERNELS(eta,pmgpt) - M2_EDSKERNELS(eta,pmgpt)*(M2_EDSKERNELS(eta,pmgpt) + JFL_EDSKERNELS(eta,-x,k,p,pmgpt)*(3.0+2.0*pmgpt->omegaBD))
      /(PiF_EDSKERNELS(eta,kpluspm,pmgpt))
      ) / ( rsqr(PiF_EDSKERNELS(eta,p,pmgpt)) * PiF_EDSKERNELS(eta,k,pmgpt) );
    
    K3tmp = t1 + t2 + t3 + t4 + t5 + t6;
    
    return (K3tmp);
}

local real S2a_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*mu_EDSKERNELS(eta,kplusp);
    
    return Dtmp;
}

local real S2b_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,k)+mu_EDSKERNELS(eta,p)-mu_EDSKERNELS(eta,kplusp));
    
    return Dtmp;
}

local real S2FL_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*(
                    M1_EDSKERNELS(eta,pmgpt)/(3.0*PiF_EDSKERNELS(eta,kplusp,pmgpt))
                    *KFL2_EDSKERNELS(eta,x,k,p)
                    );
    return Dtmp;
}

local real S2dI_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = (1.0/6.0)*
    rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/(rexp(eta)*invH0))
    * ( (rsqr(kplusp)*M2_EDSKERNELS(eta,pmgpt)) / (PiF_EDSKERNELS(eta,kplusp,pmgpt)*PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,p,pmgpt)));
    
    return Dtmp;
}

local real SD2_EDSKERNELS(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp;
    
    Dtmp = S2a_EDSKERNELS(eta, x, k, p, pmgpt) -  S2b_EDSKERNELS(eta, x, k, p, pmgpt)*rsqr(x)
    + S2FL_EDSKERNELS(eta, x, k, p, pmgpt) - S2dI_EDSKERNELS(eta, x, k, p, pmgpt);
    
    return Dtmp;
}

local real S3I_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp,
                  real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kplusp, kpluspm;
    
    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);
    Stmp = (
            f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,p)+mu_EDSKERNELS(eta,kplusp)-mu_EDSKERNELS(eta,k))*D2f*Dpp
            + SD2_EDSKERNELS(eta,x,k,p,pmgpt)*Dpk*Dpp*Dpp
            )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) + 2.0*(p/k)*x)
    + (
       f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,p)+mu_EDSKERNELS(eta,kpluspm)-mu_EDSKERNELS(eta,k))*D2mf*Dpp
       + SD2_EDSKERNELS(eta,-x,k,p,pmgpt)*Dpk*Dpp*Dpp
       )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) - 2.0*(p/k)*x);
    
    return (Stmp);
}

local real S3IIplus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real Stmp, kplusp;
    
    kplusp = kpp(x,k,p);
    
    Stmp =
    -f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,p)+mu_EDSKERNELS(eta,kplusp)-2.0*mu_EDSKERNELS(eta,k))
    * Dpp*( D2f + Dpk*Dpp*rsqr(x) )
    
    -f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,kplusp)-mu_EDSKERNELS(eta,k))*Dpk*Dpp*Dpp
    
    -(
      (M1_EDSKERNELS(eta,pmgpt)/(3.0*PiF_EDSKERNELS(eta,kplusp,pmgpt))) * f1mgpt(eta,pmgpt)*KFL2_EDSKERNELS(eta,x,k,p)
      -rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/invH0)
      * (M2_EDSKERNELS(eta,pmgpt)*kplusp*kplusp*rexp(-2.0*eta))
      / (6.0*PiF_EDSKERNELS(eta,kplusp,pmgpt)*PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,p,pmgpt))
      )*Dpk*Dpp*Dpp;
    
    return (Stmp);
}

local real S3IIminus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kpluspm;
    
    kpluspm = kpp(-x,k,p);
    
    Stmp =
    -f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,p)+mu_EDSKERNELS(eta,kpluspm)-2.0*mu_EDSKERNELS(eta,k))
    * Dpp*( D2mf + Dpk*Dpp*rsqr(x) )
    
    -f1mgpt(eta,pmgpt)*(mu_EDSKERNELS(eta,kpluspm)-mu_EDSKERNELS(eta,k))*Dpk*Dpp*Dpp
    
    -(
      (M1_EDSKERNELS(eta,pmgpt)/(3.0*PiF_EDSKERNELS(eta,kpluspm,pmgpt))) * f1mgpt(eta,pmgpt)*KFL2_EDSKERNELS(eta,-x,k,p)
      -rsqr(OmM_EDSKERNELS(eta,pmgpt)*H_EDSKERNELS(eta,pmgpt)/invH0)
      * (M2_EDSKERNELS(eta,pmgpt)*kpluspm*kpluspm*rexp(-2.0*eta))
      / (6.0*PiF_EDSKERNELS(eta,kpluspm,pmgpt)*PiF_EDSKERNELS(eta,k,pmgpt)*PiF_EDSKERNELS(eta,p,pmgpt))
      )*Dpk*Dpp*Dpp;
    
    return (Stmp);
}

local real S3II_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp =  S3IIplus_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, pmgpt)
    + S3IIminus_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2mf, pmgpt);
    
    return (Stmp);
}

local real S3FLplus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{
    real Stmp, kplusp;
    
    kplusp = kpp(x,k,p);
    
    Stmp = f1mgpt(eta,pmgpt)*(M1_EDSKERNELS(eta,pmgpt)/(3.0*PiF_EDSKERNELS(eta,k,pmgpt)))
    *(
      (2.0*rsqr(p+k*x)/rsqr(kplusp) - 1.0 - (k*x)/p )
      *( mu_EDSKERNELS(eta,p)-1.0 )* D2f * Dpp
      
      + ( (rsqr(p) + 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kplusp) )
      *( mu_EDSKERNELS(eta,kplusp) - 1.0) * D2phiplus_EDSKERNELS(eta,x,k,p,Dpk,Dpp,D2f,pmgpt) * Dpp
      
      + 3.0*rsqr(x)*( mu_EDSKERNELS(eta,k) + mu_EDSKERNELS(eta,p) - 2.0 ) * Dpk * Dpp * Dpp
      );
    
    return (Stmp);
}

local real S3FLminus_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kpluspm;
    
    kpluspm = kpp(-x,k,p);
    
    Stmp = f1mgpt(eta,pmgpt)*(M1_EDSKERNELS(eta,pmgpt)/(3.0*PiF_EDSKERNELS(eta,k,pmgpt)))
    *(
      (2.0*rsqr(p-k*x)/rsqr(kpluspm) - 1.0 + (k*x)/p )
      *( mu_EDSKERNELS(eta,p)-1.0 )* D2mf * Dpp
      
      + ( (rsqr(p) - 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kpluspm) )
      *( mu_EDSKERNELS(eta,kpluspm) - 1.0) * D2phiminus_EDSKERNELS(eta,x,k,p,Dpk,Dpp,D2mf,pmgpt) * Dpp
      
      + 3.0*rsqr(x)*( mu_EDSKERNELS(eta,k) + mu_EDSKERNELS(eta,p) - 2.0 ) * Dpk * Dpp * Dpp
      );
    
    return (Stmp);
}

local real S3FL_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = S3FLplus_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, pmgpt)
    + S3FLminus_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2mf, pmgpt);
    
    return (Stmp);
}

local real S3dI_EDSKERNELS(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = -(rsqr(k)/rexp(2.0*eta))
    *(1.0/(6.0*PiF_EDSKERNELS(eta,k,pmgpt)))
    *K3dI_EDSKERNELS(eta,x,k,p,Dpk,Dpp,D2f,D2mf,pmgpt)*Dpk*Dpp*Dpp;
    
    return (Stmp);
}

//
// END :: THIRD ORDER (Dsymmetric, five second order differential equations)
// ---------------------------------------------------------------------------

// ===========================================================================
// End: EDSKERNELS Model
// ===========================================================================


