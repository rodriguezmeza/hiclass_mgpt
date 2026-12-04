/*==============================================================================
	MODULE: models.c			[class_mgpt]
==============================================================================*/

#include "mgpt.h"

// ===========================================================================
// MODELS SECTION 1
// ==========================================
// Begin: DGP Model global HEADERS -> local
int set_Model_DGP(struct mgpt *pmgpt);
local real OmM_DGP(real eta, struct mgpt *pmgpt);
local  real H_DGP(real eta, struct mgpt *pmgpt);
local  real f1_DGP(real eta, struct mgpt *pmgpt);
local  real f2_DGP(real eta, struct mgpt *pmgpt);
local  real A0_DGP(real eta, struct mgpt *pmgpt);
local real mu_DGP(real eta, real k, struct mgpt *pmgpt);
local real sourceA_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real sourceb_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);
local real SD2_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S3I_DGP(real eta, real x, real k, real p, real Dpk, real Dpp,
                  real D2f, real D2mf, struct mgpt *pmgpt);
local real S3II_DGP(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt);
local real S3FL_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf);
local real S3dI_DGP(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt);
// End: DGP Model global HEADERS
// ==========================================


// ===========================================================================
// MODELS SECTION 4
// ===========================================================================

// ===========================================================================
// Begin: DGP Model
// ===========================================================================

// Begin :: mglpt_fns
local real OmM_DGP(real eta, struct mgpt *pmgpt)
{
    real OmMtmp;
    
    OmMtmp=1.0/(1.0 + ( (pmgpt->ol)/pmgpt->om)*rexp(3.0*eta) );
    return (OmMtmp);
}

local  real H_DGP(real eta, struct mgpt *pmgpt)
{
    real Htmp;
    
    Htmp=rsqrt(pmgpt->om*rexp(-3.0*eta)+(pmgpt->ol));
    return (Htmp);
}


local  real f1_DGP(real eta, struct mgpt *pmgpt)
{
    real f1tmp;
    
    f1tmp=3.0/(2.0*(1.0
                    + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                    )
               );
    return (f1tmp);
}

local  real f2_DGP(real eta, struct mgpt *pmgpt)
{
    real f2tmp;
    
    f2tmp=2.0 - 3.0/(2.0*(1.0
                          + ((pmgpt->ol)/pmgpt->om)*rexp(3.0*eta)
                          )
                     );
    return (f2tmp);
}

local real A0_DGP(real eta, struct mgpt *pmgpt)
{
    real A0tmp;
    
    A0tmp = 1.5*OmM_DGP(eta,pmgpt)*rsqr(H_DGP(eta,pmgpt))/rsqr(invH0);
    
    return (A0tmp);
}
// End :: mglpt_fns

// Begin: DGP Model local HEADERS
local real mass_DGP(real eta);
local real beta2_DGP(real eta, struct mgpt *pmgpt);
local real JFL_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real KFL_DGP(real eta, real k, real k1, real k2, struct mgpt *pmgpt);
local real KFL2_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real PiF_DGP(real eta, real k, struct mgpt *pmgpt);
local real M1_DGP(real eta);
local real M2_DGP(real eta, real k, real k1, real k2, struct mgpt *pmgpt);
local real M3_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2a_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2b_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);
local real S2FL_DGP(real eta, real x, real k, real p);
local real S2dI_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt);

local real sourcea_DGP(real eta, real kf, struct mgpt *pmgpt);
local real sourceFL_DGP(real eta, real kf, real k1, real k2);
local real sourcedI_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt);

local real S3IIplus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt);
local real S3IIminus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt);
local real S3FLplus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f);
local real S3FLminus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf);
local real D2phiplus_DGP(real eta, real x, real k, real p,
                         real Dpk, real Dpp, real D2f);
local real D2phiminus_DGP(real eta, real x, real k, real p,
                          real Dpk, real Dpp, real D2mf);
local real K3dI_DGP(real eta, real x, real k,  real p,
                    real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt);
// End: DGP Model local HEADERS

int set_Model_DGP(struct mgpt *pmgpt)
{
    strcpy(pmgpt->model_comment, "DGP Model");
    //
    // Parameters set and default values:
    //    nDGP=1.0;

    return _SUCCESS_;
}

local real mass_DGP(real eta)  // =0 in DGP
{
    real masstmp;
    
    masstmp = 0;
    
    return (masstmp);
}

// This is function \beta^2 in paper2
// Related to 3+2\omega_{BD} = 1/(2\beta^2) in paper1
local real beta2_DGP(real eta, struct mgpt *pmgpt)
{
    real beta2tmp;
    
    //~ beta2tmp = 1.0/6.0; //This is for f(R)
    
    real  betadgp;
    // betadgp is \beta_{DGP} commonly named in the DGP literature simply as \beta
    // but it is not the same \beta as in other MG papers as paper2. 
    betadgp = 1.0 - 2.0 * pmgpt->eps_DGP * pmgpt->rc_DGP * H_DGP(eta,pmgpt) *
    (1.0 - 1.0/(2.0*(1.0 + pmgpt->ol/pmgpt->om * rexp(3.0*eta) ) ) );

    
    beta2tmp = 1.0 / (6.0*betadgp);
    
    return (beta2tmp);
}


local real mu_DGP(real eta, real k, struct mgpt *pmgpt)
{
    //~ real mutmp;
    //~ mutmp = 1.0 + (2.0*pmgpt->beta2*k*k)/(k*k + rexp(2.0*eta)*rsqr(mass_DGP(eta)));
    
    //~ return (mutmp);
    
    real mutmp;
    
    
    mutmp = 1.0 + 2.0 * beta2_DGP(eta,pmgpt);
    
    return (mutmp);
}

local real PiF_DGP(real eta, real k, struct mgpt *pmgpt)
{
    real PiFtmp;
    
    PiFtmp =  k*k * rexp(-2.0*eta) /6.0 / beta2_DGP(eta,pmgpt) ;
    
    return (PiFtmp);
}


// ---------------------------------------------------------------------------
// BEGIN :: SECOND ORDER (six second order differential equations)
//

local real M2_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real M2tmp;
    
    M2tmp  = pmgpt->screening;
    M2tmp *= 2.0 * rsqr( pmgpt->rc_DGP * invH0 / pmgpt->h ) * rexp( -4.0 * eta)
    * ( rsqr(k1)*rsqr(k2)
       - 0.25 * rsqr( -rsqr(k1) - rsqr(k2) + rsqr(kf) ) )  ;
    
    
    return (M2tmp);
}


local real KFL_DGP(real eta, real k, real k1, real k2, struct mgpt *pmgpt)
{
    real KFLtmp;
    
    KFLtmp =  rsqr(sqr(k)-sqr(k1)-sqr(k2)) / (sqr(k1)*sqr(k2)) * (mu_DGP(eta,k1,pmgpt) - 1.0)
        + 0.5 * (sqr(k)-sqr(k1)-sqr(k2)) / sqr(k1) * (mu_DGP(eta,k1,pmgpt)-1.0)
        + 0.5 * (sqr(k)-sqr(k1)-sqr(k2)) / sqr(k2) * (mu_DGP(eta,k2,pmgpt)-1.0);
    
    return (KFLtmp);
}

local real sourceA_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = sourcea_DGP(eta, kf, pmgpt)
    //~ + sourceFL_DGP(eta, kf, k1, k2)
    - sourcedI_DGP(eta, kf, k1, k2, pmgpt);
    
    return Stmp;
}

local real sourcea_DGP(real eta, real kf, struct mgpt *pmgpt)
{
    real Stmp;
    real anyk;
    
    anyk=1.0;
    
    Stmp = f1mgpt(eta,pmgpt)*mu_DGP(eta, anyk, pmgpt);
    
    return Stmp;
}

local real sourceb_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    real anyk;
    
    anyk=1.0;
    
    Stmp = f1mgpt(eta,pmgpt)*mu_DGP(eta, anyk, pmgpt);
    
    return Stmp;
}

local real sourceFL_DGP(real eta, real kf, real k1, real k2) //This is zero in DGP
{
    real Stmp;
    
    Stmp = 0;
    
    return Stmp;
}

local real sourcedI_DGP(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = (1.0/6.0)*rsqr( OmM_DGP(eta,pmgpt)*H_DGP(eta,pmgpt) / (rexp(eta)*invH0) )
    * rsqr(kf)*M2_DGP(eta, kf, k1, k2, pmgpt)/ ( PiF_DGP(eta,kf,pmgpt)*PiF_DGP(eta,k1,pmgpt)*PiF_DGP(eta,k2,pmgpt) );
    
    return Stmp;
}

//
// END :: SECOND ORDER (six second order differential equations)
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// BEGIN :: THIRD ORDER (Dsymmetric, five second order differential equations)
//

local real M1_DGP(real eta) //This is zero in DGP
{
    real M1tmp;
    
    M1tmp = 0;
    
    return (M1tmp);
}

local real M3_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real M3tmp;
    
    M3tmp = pmgpt->screening;
    M3tmp *= rsqr( pmgpt->rc_DGP * invH0 / pmgpt->h ) * rexp(-6.0*eta)
    / beta2_DGP(eta,pmgpt) / A0_DGP(eta,pmgpt);
    M3tmp *= (k*k * p*p*p*p * (1.0 - x*x) - k*k*k * p*p*p * x * (1.0 - x*x) ); //the last term contributes zero to R1
    
    return (M3tmp);
}


local real KFL2_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real KFLtmp;
    
    KFLtmp = 4.0*rsqr(x)*( mu_DGP(eta,k,pmgpt) - 1.0 )
    + (p*x/k)*(mu_DGP(eta,k,pmgpt) - 1.0)
    + (k*x/p)*(mu_DGP(eta,p,pmgpt) - 1.0);
    
    return (KFLtmp);
}

local real JFL_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real JFLtmp;
    
    JFLtmp = 9.0 / ( 2.0 * A0_DGP(eta,pmgpt) )
    * KFL2_DGP(eta, x, k, p, pmgpt) * PiF_DGP(eta, k, pmgpt) * PiF_DGP(eta, p, pmgpt);
    
    return (JFLtmp);
}


// Do not contribute in DGP
local real D2phiplus_DGP(real eta, real x, real k, real p,
                         real Dpk, real Dpp, real D2f)
{
    real D2tmp;
    D2tmp = 0;
    //~ real omBD;
    //~ real kplusp;
    
    //~ kplusp=kpp(x,k,p);
    
    //~ omBD = 1.0/(4.0 * beta2_DGP(eta)) - 1.5;
    
    //~ D2tmp = (
    //~ (1.0 + rsqr(x))
    //~ -( 2.0*A0_DGP(eta)/3.0 )
    //~ * (
    //~ ( M2_DGP(eta,kplusp,k,p) + JFL_DGP(eta,x,k,p)*(3.0+2.0*omBD) )
    //~ / (3.0*PiF_DGP(eta,k)*PiF_DGP(eta,p))
    //~ )
    //~ ) * Dpk*Dpp + D2f;
    
    return (D2tmp);
}

// Do not contribute in DGP
local real D2phiminus_DGP(real eta, real x, real k, real p,
                          real Dpk, real Dpp, real D2mf)
{
    real D2tmp;
    D2tmp=0;
       
    //~ real omBD;
    //~ real kpluspm;
    
    //~ kpluspm=kpp(-x,k,p);
        
    //~ omBD = 1.0/(4.0 * beta2_DGP(eta)) - 1.5;
    
    
    //~ D2tmp = (
    //~ (1.0 + rsqr(x))
    //~ -( 2.0*A0_DGP(eta)/3.0 )
    //~ * (
    //~ ( M2_DGP(eta,kpluspm,k,p) + JFL_DGP(eta,-x,k,p)*(3.0+2.0*omBD) )
    //~ / (3.0*PiF_DGP(eta,k)*PiF_DGP(eta,p))
    //~ )
    //~ ) * Dpk*Dpp + D2mf;
    
    return (D2tmp);
}

local real K3dI_DGP(real eta, real x, real k,  real p,
                    real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{

    
    
    real K3tmp, kplusp, kpluspm;
    real t1, t2, t3, t4, t5, t6;
    real zero;
    real omBD;
    
    real func1, func2;
    
    omBD = 1.0/ ( 4.0 * beta2_DGP(eta,pmgpt) ) - 1.5;
    
    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);
    zero=0.000000001;
    
    func1=rsqr(OmM_DGP(eta,pmgpt)*H_DGP(eta,pmgpt)/invH0);
    func2=rpow(OmM_DGP(eta,pmgpt),3.0)*rpow(H_DGP(eta,pmgpt),4.0)/rpow(invH0,4);
    
    t1 = 2.0*func1
    *(M2_DGP(eta,k,k,0.,pmgpt)/(PiF_DGP(eta,k,pmgpt)*PiF_DGP(eta,zero,pmgpt)));
    
    t2 = (1.0/3.0)*func2
    *(
      M3_DGP(eta,x,k,p,pmgpt) - M2_DGP(eta,k,k,0,pmgpt)*(M2_DGP(eta,0,p,p,pmgpt)+ JFL_DGP(eta,-1.0,p,p,pmgpt)*(3.0+2.0*omBD) )
      / PiF_DGP(eta,zero,pmgpt)
      ) / ( rsqr(PiF_DGP(eta,p,pmgpt)) * PiF_DGP(eta,k,pmgpt) ) ;
    
    t3 = func1
    *( M2_DGP(eta,k,p,kplusp,pmgpt)/( PiF_DGP(eta,p,pmgpt)*PiF_DGP(eta,kplusp,pmgpt) ) )
    *(
      1.0 + rsqr(x) + D2f / (Dpk*Dpp)
      );
    
    t4 = (1.0/3.0)*func2
    *(
      M3_DGP(eta,x,k,p,pmgpt) - M2_DGP(eta,k,p,kplusp,pmgpt)*(M2_DGP(eta,kplusp,k,p,pmgpt)+ JFL_DGP(eta,x,k,p,pmgpt)*(3.0+2.0*omBD))
      / PiF_DGP(eta,kplusp,pmgpt)
      ) / ( rsqr(PiF_DGP(eta,p,pmgpt)) * PiF_DGP(eta,k,pmgpt) );
    
    t5 = func1
    *( M2_DGP(eta,k,p,kpluspm,pmgpt) / ( PiF_DGP(eta,p,pmgpt)*PiF_DGP(eta,kpluspm,pmgpt) ) )
    *(
      1.0 + rsqr(x) + D2f /(Dpk*Dpp)   // BORRAR:  Check D2f
      );
    
    t6 = (1.0/3.0)*func2
    *(
      M3_DGP(eta,x,k,p,pmgpt) -  M2_DGP(eta,k,p,kpluspm,pmgpt) * ( M2_DGP(eta,kpluspm,k,p,pmgpt)+ JFL_DGP(eta,-x,k,p,pmgpt)*(3.0+2.0*omBD) )
      / PiF_DGP(eta,kpluspm,pmgpt)
      ) / ( rsqr(PiF_DGP(eta,p,pmgpt)) * PiF_DGP(eta,k,pmgpt) );
    
    K3tmp = t1 + t2 + t3 + t4 + t5 + t6;
    
    
    
    
    return (K3tmp);
}

local real S2a_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp;
    
    //~ kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*mu_DGP(eta,1,pmgpt);
    
    return Dtmp;
}

local real S2b_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = f1mgpt(eta,pmgpt)*mu_DGP(eta,1,pmgpt);
    
    return Dtmp;
}

local real S2FL_DGP(real eta, real x, real k, real p)
{
    real Dtmp, kplusp;
    
    
    Dtmp = 0;
    
    return Dtmp;
}

local real S2dI_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp, kplusp;
    
    kplusp = kpp(x,k,p);
    Dtmp = (1.0/6.0)*
    rsqr(OmM_DGP(eta,pmgpt)*H_DGP(eta,pmgpt)/(rexp(eta)*invH0))
    * ( (rsqr(kplusp)*M2_DGP(eta,kplusp,k,p,pmgpt)) / (PiF_DGP(eta,kplusp,pmgpt)*PiF_DGP(eta,k,pmgpt)*PiF_DGP(eta,p,pmgpt)));
    
    return Dtmp;
}

local real SD2_DGP(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real Dtmp;
    
    Dtmp = S2a_DGP(eta, x, k, p, pmgpt) -  S2b_DGP(eta, x, k, p, pmgpt)*rsqr(x)
    + S2FL_DGP(eta, x, k, p) - S2dI_DGP(eta, x, k, p, pmgpt);
    
    return Dtmp;
}

local real S3I_DGP(real eta, real x, real k, real p, real Dpk, real Dpp,
                   real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp, kplusp, kpluspm;
    
    kplusp = kpp(x,k,p);
    kpluspm = kpp(-x,k,p);
    Stmp = (
            f1mgpt(eta,pmgpt)*(mu_DGP(eta,p,pmgpt)+mu_DGP(eta,kplusp,pmgpt)-mu_DGP(eta,k,pmgpt))*D2f*Dpp
            + SD2_DGP(eta,x,k,p,pmgpt)*Dpk*Dpp*Dpp
            )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) + 2.0*(p/k)*x)
    + (
       f1mgpt(eta,pmgpt)*(mu_DGP(eta,p,pmgpt)+mu_DGP(eta,kpluspm,pmgpt)-mu_DGP(eta,k,pmgpt))*D2mf*Dpp
       + SD2_DGP(eta,-x,k,p,pmgpt)*Dpk*Dpp*Dpp
       )*(1.0 - rsqr(x))/(1.0 + rsqr(p/k) - 2.0*(p/k)*x);
    
    return (Stmp);
}



local real S3IIplus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, struct mgpt *pmgpt)
{

    real Stmp, kplusp;

    
    kplusp = kpp(x,k,p);
    
    
    //~ Stmp =
    //~ -f1_DGP(eta)*(mu_DGP(eta,p)+mu_DGP(eta,kplusp)-2.0*mu_DGP(eta,k))
    //~ * Dpp*( D2f + Dpk*Dpp*rsqr(x) )
    
    //~ -f1_DGP(eta)*(mu_DGP(eta,kplusp)-mu_DGP(eta,k))*Dpk*Dpp*Dpp
    
    //~ -(
      //~ (M1_DGP(eta)/(3.0*PiF_DGP(eta,kplusp))) * f1_DGP(eta)*KFL2_DGP(eta,x,k,p)
      //~ -rsqr(OmM_DGP(eta)*H_DGP(eta)/invH0)
      //~ * (M2_DGP(eta,kplusp,k,p)*kplusp*kplusp*rexp(-2.0*eta))
      //~ / (6.0*PiF_DGP(eta,kplusp)*PiF_DGP(eta,k)*PiF_DGP(eta,p))
      //~ )*Dpk*Dpp*Dpp;
      
      Stmp = 
      -(
      0.0 - rsqr(OmM_DGP(eta,pmgpt)*H_DGP(eta,pmgpt)/invH0)
      * ( M2_DGP(eta,kplusp,k,p,pmgpt) * kplusp * kplusp * rexp(-2.0*eta) )
      / ( 6.0 * PiF_DGP(eta,kplusp,pmgpt) * PiF_DGP(eta,k,pmgpt) * PiF_DGP(eta,p,pmgpt) )
      ) *Dpk*Dpp*Dpp;
      
    return (Stmp);
}


local real S3IIminus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf, struct mgpt *pmgpt)
{

    real Stmp, kpluspm;
    
    kpluspm = kpp(-x,k,p);
    
    //~ Stmp =
    //~ -f1_DGP(eta)*(mu_DGP(eta,p)+mu_DGP(eta,kpluspm)-2.0*mu_DGP(eta,k))
    //~ * Dpp*( D2mf + Dpk*Dpp*rsqr(x) )
    
    //~ -f1_DGP(eta)*(mu_DGP(eta,kpluspm)-mu_DGP(eta,k))*Dpk*Dpp*Dpp
    
    //~ -(
      //~ (M1_DGP(eta)/(3.0*PiF_DGP(eta,kpluspm))) * f1_DGP(eta)*KFL2_DGP(eta,-x,k,p)
      //~ -rsqr(OmM_DGP(eta)*H_DGP(eta)/invH0)
      //~ * (M2_DGP(eta,kpluspm,k,p)*kpluspm*kpluspm*rexp(-2.0*eta))
      //~ / (6.0*PiF_DGP(eta,kpluspm)*PiF_DGP(eta,k)*PiF_DGP(eta,p))
      //~ )*Dpk*Dpp*Dpp;
      
      Stmp=
      -(
      0.0 -rsqr(OmM_DGP(eta,pmgpt)*H_DGP(eta,pmgpt)/invH0)
      * ( M2_DGP(eta,kpluspm,k,p,pmgpt) * kpluspm * kpluspm * rexp(-2.0*eta) )
      / ( 6.0 * PiF_DGP(eta,kpluspm,pmgpt) * PiF_DGP(eta,k,pmgpt) * PiF_DGP(eta,p,pmgpt) )
      ) *Dpk*Dpp*Dpp;
      
    
    return (Stmp);
}


local real S3II_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp =  S3IIplus_DGP(eta, x, k, p, Dpk, Dpp, D2f, pmgpt)
    + S3IIminus_DGP(eta, x, k, p, Dpk, Dpp, D2mf, pmgpt);
    //~ Stmp =  0;
    
    return (Stmp);
}


//The next is zero for DGP
local real S3FLplus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f)
{
    real Stmp, kplusp;
    Stmp=0;
    
    //~ kplusp = kpp(x,k,p);
    
    //~ Stmp = f1(eta)*(M1_DGP(eta)/(3.0*PiF_DGP(eta,k)))
    //~ *(
      //~ (2.0*rsqr(p+k*x)/rsqr(kplusp) - 1.0 - (k*x)/p )
      //~ *( mu_DGP(eta,p)-1.0 )* D2f * Dpp
      
      //~ + ( (rsqr(p) + 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kplusp) )
      //~ *( mu_DGP(eta,kplusp) - 1.0) * D2phiplus_DGP(eta,x,k,p,Dpk,Dpp,D2f) * Dpp
      
      //~ + 3.0*rsqr(x)*( mu_DGP(eta,k) + mu_DGP(eta,p) - 2.0 ) * Dpk * Dpp * Dpp
      //~ );
    
    return (Stmp);
}


//The next is zero for DGP
local real S3FLminus_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2mf)
{
    real Stmp, kpluspm;
    Stmp=0;
    
    //~ kpluspm = kpp(-x,k,p);
    
    //~ Stmp = f1(eta)*(M1_DGP(eta)/(3.0*PiF_DGP(eta,k)))
    //~ *(
      //~ (2.0*rsqr(p-k*x)/rsqr(kpluspm) - 1.0 + (k*x)/p )
      //~ *( mu_DGP(eta,p)-1.0 )* D2mf * Dpp
      
      //~ + ( (rsqr(p) - 3.0*k*p*x + 2.0*k*k * x*x)/rsqr(kpluspm) )
      //~ *( mu_DGP(eta,kpluspm) - 1.0) * D2phiminus_DGP(eta,x,k,p,Dpk,Dpp,D2mf) * Dpp
      
      //~ + 3.0*rsqr(x)*( mu_DGP(eta,k) + mu_DGP(eta,p) - 2.0 ) * Dpk * Dpp * Dpp
      //~ );
    
    return (Stmp);
}


//The next is zero for DGP
local real S3FL_DGP(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf)
{
    real Stmp;
    
    //uncomment for general models
    //~ Stmp = S3FLplus_DGP(eta, x, k, p, Dpk, Dpp, D2f)
    //~ + S3FLminus_DGP(eta, x, k, p, Dpk, Dpp, D2mf);
    Stmp =0;
    
    return (Stmp);
}

local real S3dI_DGP(real eta, real x, real k, real p, real Dpk, real Dpp,
                    real D2f, real D2mf, struct mgpt *pmgpt)
{
    real Stmp;
    
    Stmp = - rsqr(k) * rexp(-2.0*eta) / (6.0 * PiF_DGP(eta,k,pmgpt))
    * K3dI_DGP(eta,x,k,p,Dpk,Dpp,D2f,D2mf,pmgpt) * Dpk * Dpp * Dpp;
    
    
    return (Stmp);
}

//
// END :: THIRD ORDER (Dsymmetric, five second order differential equations)
// ---------------------------------------------------------------------------

// ===========================================================================
// End: DGP Model
// ===========================================================================

