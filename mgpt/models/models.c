/*==============================================================================
	MODULE: models.c			[class_mgpt]
==============================================================================*/

#include "mgpt.h"

// TEMPLATE FOR THE USER (would be removed in the near future.)
#include "models_user.h" // Deprecated

// ===========================================================================
// MODELS SECTION 1
// ==========================================

#include "models_LCDM.h"
#include "models_HS.h"
#include "models_DGP.h"
#include "models_Symmetron.h"
//#include "models_neutrinos.h"
#include "models_EDSKERNELS.h"        // Deprecated

// ===========================================================================
// MODELS SECTION 2
// ===========================================================================

local void kernels_string_to_int(string, int *);
local void model_string_to_int(string, int *);


int set_model(struct mgpt *pmgpt)
{
    int model_int;

    kernels_string_to_int(pmgpt->useKernels, &pmgpt->kernels_int_flag);
    model_string_to_int(pmgpt->mgmodel, &model_int);
    pmgpt->model_int_flag = model_int;
    switch (model_int){
        case HS: set_Model_HS(pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL: set_Model_Symmetron(pmgpt); break;
        case DGP: set_Model_DGP(pmgpt); break;
        case USERMODEL: set_Model_USER(pmgpt); break; // In models_user.h
        case LCDM: set_Model_LCDM(pmgpt); break;
        default: class_stop(pmgpt->error_message, "Unknown model type %s", pmgpt->mgmodel);
    }
    return _SUCCESS_;
}

local void model_string_to_int(string model_str,int *model_int)
{
    *model_int = -1;
    if (strcasecmp(model_str,"Symmetron") == 0) *model_int=SYMMETRON;
    if (strcasecmp(model_str,"SymmetronFull") == 0) *model_int=SYMMETRONFULL;
    if (strcmp(model_str,"HS") == 0)                *model_int=HS;
    if (strcmp(model_str,"hs") == 0)                *model_int=HS;
    if (strcmp(model_str,"DGP") == 0)               *model_int=DGP;
    if (strcmp(model_str,"dgp") == 0)               *model_int=DGP;
    if (strcmp(model_str,"USER") == 0)              *model_int=USERMODEL;
    if (strcmp(model_str,"user") == 0)              *model_int=USERMODEL;
    if (strcmp(model_str,"LCDM") == 0)              *model_int=LCDM;
    if (strcmp(model_str,"lcdm") == 0)              *model_int=LCDM;
}

local void kernels_string_to_int(string kernels_str,int *kernels_int)
{
    *kernels_int = -1;
    if (strcmp(kernels_str,"LCDMKERNELS") == 0)         *kernels_int=LCDMKERNELS;
    if (strcmp(kernels_str,"lcdmkernels") == 0)         *kernels_int=LCDMKERNELS;
    if (strcmp(kernels_str,"EDSKERNELS") == 0)          *kernels_int=EDSKERNELS;
    if (strcmp(kernels_str,"edskernels") == 0)          *kernels_int=EDSKERNELS;
}

global real kpp(real x, real k, real p)
{
    real kpptmp;
    
    kpptmp = rsqrt(rsqr(k) + rsqr(p) + 2.0*k*p*x);
    
    return kpptmp;
}


// ===========================================================================
// MODELS SECTION 3
// ===========================================================================

// ===========================================================================
// BEGIN :: SWITCHING MODELS ROUTINES
// ===========================================================================

global real OmM(real eta, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=OmM_HS(eta, pmgpt); break;
        case DGP: tmp=OmM_DGP(eta,pmgpt); break;
        case USERMODEL: tmp=OmM_USER(eta, pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=OmM_LCDM(eta, pmgpt); break;
        case EDSKERNELS: tmp=OmM_EDSKERNELS(eta, pmgpt); break;
        case GSM: tmp=OmM_EDSKERNELS(eta, pmgpt); break;
    }
    return tmp;
}

global real H(real eta, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=H_HS(eta, pmgpt); break;
        case DGP: tmp=H_DGP(eta,pmgpt); break;
        case USERMODEL: tmp=H_USER(eta,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=H_LCDM(eta, pmgpt); break;
        case EDSKERNELS: tmp=H_EDSKERNELS(eta, pmgpt); break;
        case GSM: tmp=H_EDSKERNELS(eta, pmgpt); break;
    }
    return tmp;
}

global real f1mgpt(real eta, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=f1_HS(eta, pmgpt); break;
        case DGP: tmp=f1_DGP(eta,pmgpt); break;
        case USERMODEL: tmp=f1_USER(eta,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=f1_LCDM(eta, pmgpt); break;
        case EDSKERNELS: tmp=f1_EDSKERNELS(eta, pmgpt); break;
        case GSM: tmp=f1_EDSKERNELS(eta, pmgpt); break;
    }
    return tmp;
}

global real f2mgpt(real eta, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=f2_HS(eta,pmgpt); break;
        case DGP: tmp=f2_DGP(eta,pmgpt); break;
        case USERMODEL: tmp=f2_USER(eta,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=f2_LCDM(eta, pmgpt); break;
        case EDSKERNELS: tmp=f2_EDSKERNELS(eta, pmgpt); break;
        case GSM: tmp=f2_EDSKERNELS(eta, pmgpt); break;
    }
    return tmp;
}

global real A0(real eta, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=A0_HS(eta,pmgpt); break;
        case DGP: tmp=A0_DGP(eta,pmgpt); break;
        case USERMODEL: tmp=A0_USER(eta,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=A0_LCDM(eta, pmgpt); break;
        case EDSKERNELS: tmp=A0_EDSKERNELS(eta, pmgpt); break;
        case GSM: tmp=A0_EDSKERNELS(eta, pmgpt); break;
    }
    return tmp;
}

global real mu(real eta, real k, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=mu_HS(eta, k, pmgpt); break;
        case DGP: tmp=mu_DGP(eta, k, pmgpt); break;
        case USERMODEL: tmp=mu_USER(eta, k, pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL: tmp=mgpt_symmetron_mu(eta,k,pmgpt); break;
        case LCDM: tmp=mu_LCDM(eta, k); break;
        case EDSKERNELS: tmp=mu_EDSKERNELS(eta, k); break;
        case GSM: tmp=mu_EDSKERNELS(eta, k); break;
    }
    return tmp;
}

global real sourceA(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=sourceA_HS(eta, kf, k1, k2, pmgpt); break;
        case DGP: tmp=sourceA_DGP(eta, kf, k1, k2, pmgpt); break;
        case USERMODEL: tmp=sourceA_USER(eta, kf, k1, k2, pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=sourceA_LCDM(eta, kf, k1, k2, pmgpt); break;
        case EDSKERNELS: tmp=sourceA_EDSKERNELS(eta, kf, k1, k2, pmgpt); break;
        case GSM: tmp=sourceA_EDSKERNELS(eta, kf, k1, k2, pmgpt); break;
    }
    return tmp;
}

global real sourceb(real eta, real kf, real k1, real k2, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=sourceb_HS(eta, kf, k1, k2, pmgpt); break;
        case DGP: tmp=sourceb_DGP(eta, kf, k1, k2, pmgpt); break;
        case USERMODEL: tmp=sourceb_USER(eta, kf, k1, k2, pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=sourceb_LCDM(eta, kf, k1, k2, pmgpt); break;
        case EDSKERNELS: tmp=sourceb_EDSKERNELS(eta, kf, k1, k2, pmgpt); break;
        case GSM: tmp=sourceb_EDSKERNELS(eta, kf, k1, k2, pmgpt); break;
    }
    return tmp;
}

global real SD2(real eta, real x, real k, real p, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=SD2_HS(eta, x, k, p, pmgpt); break;
        case DGP: tmp=SD2_DGP(eta, x, k, p, pmgpt); break;
        case USERMODEL: tmp=SD2_USER(eta, x, k, p, pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=SD2_LCDM(eta, x, k, p, pmgpt); break;
        case EDSKERNELS: tmp=SD2_EDSKERNELS(eta, x, k, p, pmgpt); break;
        case GSM: tmp=SD2_EDSKERNELS(eta, x, k, p, pmgpt); break;
    }
    return tmp;
}

global real S3I(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=S3I_HS(eta, x, k, p, Dpk, Dpp, D2f, D2mf,pmgpt); break;
        case DGP: tmp=S3I_DGP(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case USERMODEL: tmp=S3I_USER(eta, x, k, p, Dpk, Dpp, D2f, D2mf,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=S3I_LCDM(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case EDSKERNELS: tmp=S3I_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case GSM: tmp=S3I_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
    }
    return tmp;
}

global real S3II(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=S3II_HS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case DGP: tmp=S3II_DGP(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case USERMODEL: tmp=S3II_USER(eta, x, k, p, Dpk, Dpp, D2f, D2mf,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=S3II_LCDM(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case EDSKERNELS: tmp=S3II_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case GSM: tmp=S3II_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
    }
    return tmp;
}

global real S3FL(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=S3FL_HS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case DGP: tmp=S3FL_DGP(eta, x, k, p, Dpk, Dpp, D2f, D2mf); break;
        case USERMODEL: tmp=S3FL_USER(eta, x, k, p, Dpk, Dpp, D2f, D2mf); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=S3FL_LCDM(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case EDSKERNELS: tmp=S3FL_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case GSM: tmp=S3FL_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
    }
    return tmp;
}

global real S3dI(real eta, real x, real k, real p, real Dpk, real Dpp, real D2f, real D2mf, struct mgpt *pmgpt)
{
    real tmp;
    switch (pmgpt->model_int_flag){
        case HS: tmp=S3dI_HS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case DGP: tmp=S3dI_DGP(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case USERMODEL: tmp=S3dI_USER(eta, x, k, p, Dpk, Dpp, D2f, D2mf,pmgpt); break;
        case SYMMETRON:
        case SYMMETRONFULL:
        case LCDM: tmp=S3dI_LCDM(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case EDSKERNELS: tmp=S3dI_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
        case GSM: tmp=S3dI_EDSKERNELS(eta, x, k, p, Dpk, Dpp, D2f, D2mf, pmgpt); break;
    }
    return tmp;
}

// ===========================================================================
// END :: SWITCHING MODELS ROUTINES
// ===========================================================================


// ===========================================================================
// MODELS SECTION 4
// ===========================================================================
//
// Below would be the models -> now are inserted as file.h at the begining...
//
