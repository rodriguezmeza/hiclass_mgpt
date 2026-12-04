/*==============================================================================
 MODULE: mgpt_class_input_defaults.h		[class_mgpt]
 ==============================================================================*/

//#include "mgpt.h"

#ifndef _mgpt_class_input_defaults_h
#define _mgpt_class_input_defaults_h

//#include "mgpt.h"
#include "background.h"

    pmgpt->clpt = pmgpt->gsm = _FALSE_;
    pmgpt->clpt_b1 = pmgpt->clpt_b2 = pmgpt->clpt_bs2 = pmgpt->clpt_b01 = 0.;
    pmgpt->clpt_kmin = 1.e-4;
    pmgpt->clpt_kmax = 20.;
    pmgpt->clpt_pmax = 30.;
    pmgpt->clpt_Nk = 160;
    pmgpt->clpt_table_count = 0;
    memset(pmgpt->clpt_tables, 0, sizeof(pmgpt->clpt_tables));
    pmgpt->clpt_workspace = NULL;
    pmgpt->nonlinear_mgpt_verbose = 0;
    pmgpt->nonlinear_mgpt_log_verbose = 0;
//
// B: MAR:: 2022-oct-10 --
    pmgpt->zout = 0.;
    pmgpt->has_zout = _FALSE_;
    pmgpt->has_external_pk = _FALSE_;
//    pmgpt->zout = 0.0;
//
    pmgpt->has_mgpt_type = _FALSE_;         // MGPT
    pmgpt->has_gsm_type = _FALSE_;          // GSM
    pmgpt->has_klogspaced = _FALSE_;
    pmgpt->has_mgpt_biasterms = _FALSE_;
    pmgpt->has_mgpt_clpt = _FALSE_;
    pmgpt->has_mgpt_gsm = _FALSE_;
    pmgpt->has_mgpt_gsm_clpt = _FALSE_;
    pmgpt->has_mgpt_gsm_rsd = _FALSE_;
    /* Input parsing enables MGPT for mPk unless explicitly disabled. */
    pmgpt->has_mgpt = _FALSE_;
    pmgpt->has_fkPT_type = _TRUE_;         // fkPT
    pmgpt->has_mgpt_fkPT_rsd = _TRUE_;

// B: MAR:: 2022-oct-10 --
    pmgpt->Coevolution = _TRUE_;
//
// B: MAR:: 2023-feb-11 --
// NOT WORKING THIS CONTROL VARIABLE. USE NO AS ITS VALUE.
    pmgpt->only_mgpt = _FALSE_;     // EQUAL TO NO
    pmgpt->nuEffect = _FALSE_;
//

    strcpy(pmgpt->fnamePS,"");
    pmgpt->kmin =                              0.001;
    pmgpt->kmax =                              0.5;
    pmgpt->Nk   =                              120;

// B: MAR:: 2023-mar-01 --
    pmgpt->has_logfR0 = _TRUE_;
    pmgpt->has_karray = _FALSE_;
    pmgpt->karrayTable = NULL;
//
// Modified gravity model parameters:
// AA:: julio
    pmgpt->useKernels        =                "LCDMKERNELS";
//    pmgpt->useKernels        =                "EDSKERNELS";
    pmgpt->symmetron_beta0 = 1.;
    pmgpt->symmetron_m0 = 1.;
    pmgpt->symmetron_a_ssb = 0.5;
    memset(&pmgpt->symmetron, 0, sizeof(pmgpt->symmetron));
    pmgpt->kernel_context = NULL;
    pmgpt->ode_scale_floor = NULL;
    pmgpt->mgmodel        =                   "LCDM";
    pmgpt->suffixModel    =                    "";
    pmgpt->model_paramfile =                    "";
    pmgpt->logfR0 = -10.0;
    pmgpt->fR0 = rpow(10.0,pmgpt->logfR0);
    pmgpt->screening      =                    1.0;
    pmgpt->nHS      =                    1.0;
//
// DGP model parameters (use with mgModel=DGP):
    pmgpt->eps_DGP =                           -1;
    pmgpt->rc_DGP  =                           1;
//
// Background cosmology:
    pmgpt->olstr =                          "1-Om";
// Parameters exclusive of MGPT :: updated from values comming from CLASS
    pmgpt->om = 0.281;
    pmgpt->ol = 1.0 - 0.281;
    pmgpt->h = 0.697;

// fkPT::
// Added to control PS scaling (sqr(Dp/Dp0))
pmgpt->rescalePS = 1;
//
pmgpt->b1 = 1.7;
pmgpt->b2 = 0.2;
// B: MAR:: 2022-oct-10 --
//pmgpt->bs2 = 0.2;
//pmgpt->b3nl = 0.1;
//
pmgpt->alpha0 = -50;
pmgpt->alpha2 = -40;
pmgpt->alpha4 = -30;
pmgpt->ctilde = -0.0;
pmgpt->PshotP = 3983.61;
pmgpt->alpha0shot = 1.5;
pmgpt->alpha2shot = 2.2;
//
// B: MAR:: 2022-oct-10 --
// Default vaules are for coevolution
pmgpt->bs2 = -(4.0/7.0)*(pmgpt->b1 - 1.0);
pmgpt->b3nl = (32.0/315.0)*(pmgpt->b1 - 1.0);
//

// GSM::
pmgpt->bs = 0.0;
pmgpt->sFoG = -2.0;
pmgpt->gsm_width = 100.;    //Width of Gaussian in GSM integration
pmgpt->gsm_sizeyT = 160;    //Number of points in 1-d GSM integration
pmgpt->gsm_NGL = 16;        //Number of GL points in angular integration for rsd multipoles
pmgpt->c1eft = 0.0;
pmgpt->c2eft = 0.0;
pmgpt->s2eft = 0.0;         // Central variance counterterm, fkPT2 convention.
//

// CLPT correlation functions table:
pmgpt->rmin = 1.;
pmgpt->rmax = 210.;
pmgpt->Nr = 210;
//

pmgpt->eps_DGP = -1.0;
pmgpt->rc_DGP = 1.0;

pmgpt->NqperLogDecade = 100;
pmgpt->Nk_qFunctionsQuad = 1200;

pmgpt->smin = 1;
pmgpt->smax = 130;
pmgpt->Ns = 100;

// GSM::
pmgpt->qmin = 0.001;
pmgpt->qmax = pmgpt->rmax + 50.;
pmgpt->Nq = (int)floor(log10(pmgpt->qmax/pmgpt->qmin)*(real)pmgpt->NqperLogDecade);

//
// Differential equations evolution parameters:
    pmgpt->x                  =                 -4;
    pmgpt->dxmin              =                  0;
    pmgpt->eps                =                  0.0001;
    pmgpt->dxstr              =                  "2/5";
    pmgpt->xstop              =                  0;
    pmgpt->maxnsteps          =                  10000;
    pmgpt->integration_method =                  "rkqs";
//
// Quadrature parameters:
    pmgpt->quadratureMethod =                   "trapezoid3";
    pmgpt->nquadSteps       =                  300;
    pmgpt->ngausslegpoints  =                  16;
    pmgpt->epsquad          =                  1e-06;
//
// Post processing:
    pmgpt->postprocessing =                    0; //false
    pmgpt->options        =                    "";
//

// END:: Section of parameters given by class parameter file


#endif // !_mgpt_class_input_defaults_h
