/*==============================================================================
 MODULE: mgpt_class_input.h		[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"

#ifndef _mgpt_class_input_h
#define _mgpt_class_input_h

int input_read_parameters_nonlinear_mgpt(struct file_content * pfc,
                                    struct precision * ppr,
                                    struct background * pba,
                                    struct thermodynamics * pth,
                                    struct perturbations * ppt,
//                                    struct fourier * pfo,
                                         struct fourier * psp,
                                    struct mgpt *pmgpt,
                                    int input_verbose,
                                    ErrorMsg errmsg){
// Define local variables
  int flag,flag1,flag2,flag3;
  double param1,param2,param3;
    int param, int1;
  char string1[_ARGUMENT_LENGTH_MAX_] = "";

    class_call(parser_read_int(pfc,"nonlinear_mgpt_verbose",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
      pmgpt->nonlinear_mgpt_verbose = param;
    class_call(parser_read_int(pfc,"nonlinear_mgpt_log_verbose",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
      pmgpt->nonlinear_mgpt_log_verbose = param;

    if (pmgpt->nonlinear_mgpt_verbose > 0)
    printf(" -> Reading nonlinear mgpt parameters...\n");
//    printf("\n\n Reading nonlinear mgpt parameters...\n");

    /* Preserve the legacy mPk -> fkPT default while permitting pure CLASS. */
    pmgpt->has_mgpt = ppt->has_pk_matter;
    class_call(parser_read_string(pfc,"non_linear_mgpt", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (strcasecmp(string1, "mgpt") == 0 || strcasecmp(string1, "yes") == 0)
            pmgpt->has_mgpt = _TRUE_;
        else if (strcasecmp(string1, "none") == 0 || strcasecmp(string1, "no") == 0)
            pmgpt->has_mgpt = _FALSE_;
        else
            class_stop(errmsg, "non_linear_mgpt must be mgpt or none.");
    }
    class_call(parser_read_string(pfc,"has_only_mgpt", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        class_test(strcasecmp(string1, "no") != 0, errmsg,
                   "has_only_mgpt=yes is unsupported; use the CLASS linear-spectrum pipeline.");
    }
    class_call(parser_read_string(pfc,"non_linear_mgpt_type", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        pmgpt->has_mgpt_type = _FALSE_;
        pmgpt->has_gsm_type = _FALSE_;
        pmgpt->has_fkPT_type = _FALSE_;
        if (strcasecmp(string1, "mgpt") == 0) pmgpt->has_mgpt_type = _TRUE_;
        else if (strcasecmp(string1, "gsm") == 0) pmgpt->has_gsm_type = _TRUE_;
        else if (strcasecmp(string1, "fkpt") == 0) pmgpt->has_fkPT_type = _TRUE_;
        else class_stop(errmsg, "Unknown non_linear_mgpt_type '%s'.", string1);
    }

// B: MAR:: 2023-mar-01 --
    class_call(parser_read_string(pfc,"has_logfR0",&string1,&flag1,errmsg),
               errmsg,
               errmsg);
    if (flag1 == _TRUE_) {
        if ((strstr(string1,"YES") != NULL) || (strstr(string1,"yes") != NULL))
            pmgpt->has_logfR0 = _TRUE_;
        else
            if ((strstr(string1,"NO") != NULL) || (strstr(string1,"no") != NULL))
                pmgpt->has_logfR0 = _FALSE_;
    }

// B: MAR:: 2023-mar-01 --
    if (pmgpt->has_logfR0 == _TRUE_) {
    class_call(parser_read_double(pfc,"logfR0",&param1,&flag1,errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"fR0",&param2,&flag2,errmsg), errmsg, errmsg);
    class_test((flag1 == _TRUE_) && (flag2 == _TRUE_), errmsg,
               "You can only enter one of 'fR0' or 'logfR0'.");
    if (flag1 == _TRUE_) {
                pmgpt->logfR0 = param1;
                pmgpt->fR0 = pow(10.,param1);
    } else if (flag2 == _TRUE_){
        pmgpt->fR0 = param2;
        pmgpt->logfR0 = log10(pmgpt->fR0);
    }
    } else {
        class_call(parser_read_double(pfc,"logfR0",&param1,&flag1,errmsg), errmsg, errmsg);
        class_call(parser_read_double(pfc,"fR0",&param2,&flag2,errmsg), errmsg, errmsg);
        class_test((flag1 == _TRUE_) && (flag2 == _TRUE_), errmsg,
                   "You can only enter one of 'fR0' or 'logfR0'.");
        if (flag1 == _TRUE_) {
            class_test((flag1 == _TRUE_), errmsg,
                       "You set logfR0 to false.");
        } else if (flag2 == _TRUE_){
            pmgpt->fR0 = param2;
//            pmgpt->logfR0 = log10(pmgpt->fR0);
        }

    }

// Check consistency with z_pk of CLASS
    class_call(parser_read_double(pfc,"zout",&param1,&flag1,errmsg), errmsg, errmsg);
    if (flag1 == _TRUE_){
      class_test(!isfinite(param1) || param1 < 0., errmsg,
                 "zout must be a finite, non-negative redshift.");
      pmgpt->zout = param1;
      pmgpt->has_zout = _TRUE_;
      /* The linear spectrum must cover an explicitly selected MGPT epoch. */
      ppt->z_max_pk = MAX(ppt->z_max_pk, param1);
    }

    class_call(parser_read_double(pfc,"kmin",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
      pmgpt->kmin = param1;

    class_call(parser_read_double(pfc,"kmax",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
      pmgpt->kmax = param1;

    class_call(parser_read_int(pfc,"Nk",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
      pmgpt->Nk = param;

// B: MAR:: 2023-mar-01 --
// Read (optional) karray (useful to fit data):
    class_call(parser_read_list_of_doubles(pfc,
                                "karray",
                                &pmgpt->Nk,
                                &(pmgpt->karrayTable),
                                &flag2,
                                errmsg), errmsg, errmsg);
    if (flag2 == _TRUE_)
        pmgpt->has_karray = _TRUE_;
//    printf("\n\nNk = %d %d\n\n", pmgpt->Nk, pmgpt->has_karray);
//

    class_call(parser_read_string(pfc,"mgModel", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (strcasecmp(string1, "LCDM") == 0) pmgpt->mgmodel = "LCDM";
        else if (strcasecmp(string1, "HS") == 0) pmgpt->mgmodel = "HS";
        else if (strcasecmp(string1, "DGP") == 0) pmgpt->mgmodel = "DGP";
        else if (strcasecmp(string1, "Symmetron") == 0) pmgpt->mgmodel = "Symmetron";
        else if (strcasecmp(string1, "SymmetronFull") == 0) pmgpt->mgmodel = "SymmetronFull";
        else if (strcasecmp(string1, "USER") == 0) pmgpt->mgmodel = "USER";
        else class_stop(errmsg, "Unsupported MGPT model '%s'; available models: LCDM, HS, DGP, USER, Symmetron, SymmetronFull.", string1);
    }
    /* Same physical parameters and units as fkPT2 modelOptions. */
    class_read_double("beta0", pmgpt->symmetron_beta0);
    class_read_double("m0", pmgpt->symmetron_m0);
    class_read_double("a_ssb", pmgpt->symmetron_a_ssb);
    class_read_double("tauini", pmgpt->x);
    class_read_double("epsSolver", pmgpt->eps);
    class_read_int("maxnsteps", pmgpt->maxnsteps);
    class_read_int("nquadSteps", pmgpt->nquadSteps);
    class_read_int("ngausslegpoints", pmgpt->ngausslegpoints);
    class_call(parser_read_string(pfc,"integration_method", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (strcmp(string1,"rkqs") == 0) pmgpt->integration_method = "rkqs";
        else if (strcmp(string1,"bsstep") == 0) pmgpt->integration_method = "bsstep";
        else class_stop(errmsg, "integration_method must be rkqs or bsstep.");
    }
    class_call(parser_read_string(pfc,"use_kernels", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (strcasecmp(string1, "LCDM") == 0) pmgpt->useKernels = "LCDMKERNELS";
        else if (strcasecmp(string1, "EDS") == 0) pmgpt->useKernels = "EDSKERNELS";
        else class_stop(errmsg, "use_kernels must be LCDM or EDS.");
    }

// NECESITA TRABAJARSE MAS::
    class_call(parser_read_string(pfc,"suffixModel",&string1,&flag1,errmsg),
               errmsg,
               errmsg);
    if (flag1 == _TRUE_){
        if ((strstr(string1,"LCDM") != NULL) || (strstr(string1,"lcdm") != NULL)) {
            pmgpt->suffixModel = "LCDM";
        }
        if ((strstr(string1,"HS") != NULL) || (strstr(string1,"hs") != NULL)) {
            pmgpt->suffixModel = "HS";
        }
        if ((strstr(string1,"GSM") != NULL) || (strstr(string1,"gsm") != NULL)) {
            pmgpt->suffixModel = "GSM";
        }
        if ((strstr(string1,"FKPT") != NULL) || (strstr(string1,"fkPT") != NULL)) {
            pmgpt->suffixModel = "fkPT";
        }
    }

    class_call(parser_read_string(pfc,"fnamePS",&string1,&flag1,errmsg), errmsg, errmsg);
    if (flag1 == _TRUE_) {
        class_test(strlen(string1)>=sizeof(pmgpt->fnamePS),errmsg,"fnamePS file name is too long. Please give a reduced name, or increase _FILENAMESIZE_ in common.h");
        strcpy(pmgpt->fnamePS,string1);
    } else {
        strcpy(pmgpt->fnamePS,"");
    }
//
// Added to control PS scaling in StartRun
    class_call(parser_read_int(pfc,"rescalePS",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->rescalePS = param;

    class_call(parser_read_double(pfc,"screening",&param1,&flag1,errmsg), errmsg, errmsg);
    if (flag1 == _TRUE_){
      pmgpt->screening = param1;
    }

    class_call(parser_read_double(pfc,"nHS",&param1,&flag1,errmsg), errmsg, errmsg);
    if (flag1 == _TRUE_){
      pmgpt->nHS = param1;
    }

    class_call(parser_read_string(pfc,"has_mgpt_postprocessing",&string1,&flag1,errmsg), errmsg, errmsg);
    if (flag1 == _TRUE_){
        if ((strstr(string1,"CLPT") != NULL) || (strstr(string1,"clpt") != NULL))
            pmgpt->has_mgpt_clpt = _TRUE_;
        
        if ((strstr(string1,"BIASTERMS") != NULL) || (strstr(string1,"biasterms") != NULL))
            pmgpt->has_mgpt_biasterms = _TRUE_;

        if ((strstr(string1,"GSM") != NULL) || (strstr(string1,"gsm") != NULL)) {
            pmgpt->has_mgpt_gsm_clpt = _TRUE_;
            pmgpt->has_mgpt_gsm_rsd = _TRUE_;
        }

        if ((strstr(string1,"FKPT") != NULL) || (strstr(string1,"fkpt") != NULL)
            || (strstr(string1,"fkPT") != NULL))
            pmgpt->has_mgpt_fkPT_rsd = _TRUE_;
    }

    class_call(parser_read_string(pfc,"has_k_logspaced",&string1,&flag1,errmsg),
               errmsg,
               errmsg);
    if (flag1 == _TRUE_)
        if ((strstr(string1,"YES") != NULL) || (strstr(string1,"yes") != NULL))
            pmgpt->has_klogspaced = _TRUE_;

// B: MAR:: 2022-oct-10 --
    class_call(parser_read_string(pfc,"Coevolution",&string1,&flag1,errmsg),
               errmsg,
               errmsg);
    if (flag1 == _TRUE_) {
        if ((strstr(string1,"YES") != NULL) || (strstr(string1,"yes") != NULL))
            pmgpt->Coevolution = _TRUE_;
        else
            if ((strstr(string1,"NO") != NULL) || (strstr(string1,"no") != NULL))
                pmgpt->Coevolution = _FALSE_;
    }
//

// BEGIN:: fkPT:: (and GSM)
    class_call(parser_read_double(pfc,"b1",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->b1 = param1;

    class_call(parser_read_double(pfc,"b2",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->b2 = param1;

    class_call(parser_read_double(pfc,"bs2",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->bs2 = param1;

    class_call(parser_read_double(pfc,"b3nl",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->b3nl = param1;

    class_call(parser_read_double(pfc,"alpha0",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->alpha0 = param1;

    class_call(parser_read_double(pfc,"alpha2",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->alpha2 = param1;

    class_call(parser_read_double(pfc,"alpha4",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->alpha4 = param1;

    class_call(parser_read_double(pfc,"ctilde",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->ctilde = param1;

    class_call(parser_read_double(pfc,"pshotp",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->PshotP = param1;

    class_call(parser_read_double(pfc,"alpha0shot",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->alpha0shot = param1;

    class_call(parser_read_double(pfc,"alpha2shot",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->alpha2shot = param1;

    class_call(parser_read_double(pfc,"c1eft",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->c1eft = param1;

    class_call(parser_read_double(pfc,"c2eft",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->c2eft = param1;

    class_call(parser_read_double(pfc,"s2eft",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->s2eft = param1;

    class_call(parser_read_double(pfc,"smin",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->smin = param1;
    class_call(parser_read_double(pfc,"smax",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->smax = param1;
    class_call(parser_read_int(pfc,"Ns",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->Ns = param;

    class_call(parser_read_double(pfc,"rmin",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->rmin = param1;
    class_call(parser_read_double(pfc,"rmax",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->rmax = param1;
    class_call(parser_read_int(pfc,"Nr",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->Nr = param;

    class_call(parser_read_double(pfc,"qmin",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->qmin = param1;
    class_call(parser_read_double(pfc,"qmax",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->qmax = param1;
    class_call(parser_read_int(pfc,"Nq",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->Nq = param;

    class_call(parser_read_int(pfc,"NqperLogDecade",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->NqperLogDecade = param;

    class_call(parser_read_int(pfc,"Nk_qFunctionsQuad",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->Nk_qFunctionsQuad = param;

    class_call(parser_read_double(pfc,"gsm_width",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->gsm_width = param1;

    class_call(parser_read_int(pfc,"gsm_sizeyT",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->gsm_sizeyT = param;

    class_call(parser_read_int(pfc,"gsm_NGL",&param,&flag,errmsg),errmsg,errmsg);
    if (flag == _TRUE_)
        pmgpt->gsm_NGL = param;
    class_call(parser_read_double(pfc,"bs",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->bs = param1;

    class_call(parser_read_double(pfc,"sFoG",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->sFoG = param1;
// END::
    class_call(parser_read_double(pfc,"epsDGP",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->eps_DGP = param1;

    class_call(parser_read_double(pfc,"rcDGP",&param1,&flag1,errmsg),errmsg,errmsg);
    if (flag1 == _TRUE_)
        pmgpt->rc_DGP = param1;

//    printf("\n\n Reading nonlinear mgpt parameters... zout = %g\n", pmgpt->zout);

    /* fkPT2 configuration-space addons can run alongside fkPT. */
    class_call(parser_read_string(pfc,"clpt", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (!strcasecmp(string1,"true") || !strcasecmp(string1,"yes") || !strcmp(string1,"1"))
            pmgpt->clpt = _TRUE_;
        else if (!strcasecmp(string1,"false") || !strcasecmp(string1,"no") || !strcmp(string1,"0"))
            pmgpt->clpt = _FALSE_;
        else class_stop(errmsg, "clpt must be true/false or yes/no.");
    }
    class_call(parser_read_string(pfc,"gsm", &string1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        if (!strcasecmp(string1,"true") || !strcasecmp(string1,"yes") || !strcmp(string1,"1"))
            pmgpt->gsm = _TRUE_;
        else if (!strcasecmp(string1,"false") || !strcasecmp(string1,"no") || !strcmp(string1,"0"))
            pmgpt->gsm = _FALSE_;
        else class_stop(errmsg, "gsm must be true/false or yes/no.");
    }
    class_call(parser_read_double(pfc,"clpt_b1", &pmgpt->clpt_b1, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_b2", &pmgpt->clpt_b2, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_bs2", &pmgpt->clpt_bs2, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_b01", &pmgpt->clpt_b01, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_kmin", &pmgpt->clpt_kmin, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_kmax", &pmgpt->clpt_kmax, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"clpt_pmax", &pmgpt->clpt_pmax, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_int(pfc,"clpt_Nk", &pmgpt->clpt_Nk, &flag1, errmsg), errmsg, errmsg);
    class_call(parser_read_double(pfc,"sigma2eft", &param1, &flag1, errmsg), errmsg, errmsg);
    if (flag1) {
        double alias;
        class_call(parser_read_double(pfc,"s2eft", &alias, &flag2, errmsg), errmsg, errmsg);
        class_test(flag2, errmsg, "Specify only one of s2eft and sigma2eft.");
        pmgpt->s2eft = param1;
    }
    /* Selecting the GSM mode is sufficient; legacy postprocessing flags
       remain accepted. The MGPT real-space postprocessor is unchanged. */
    if (pmgpt->has_gsm_type) pmgpt->gsm = _TRUE_;
    if (pmgpt->gsm) pmgpt->clpt = _TRUE_;
    if (pmgpt->has_mgpt && pmgpt->clpt)
        class_call(mgpt_clpt_validate(pmgpt), pmgpt->error_message, errmsg);

    if (pmgpt->has_mgpt && (strcmp(pmgpt->mgmodel,"Symmetron") == 0 ||
                            strcmp(pmgpt->mgmodel,"SymmetronFull") == 0)) {
        class_test(!isfinite(pmgpt->symmetron_beta0) ||
                   !isfinite(2*pmgpt->symmetron_beta0*pmgpt->symmetron_beta0), errmsg,
                   "Symmetron beta0 must be finite with representable 2*beta0^2.");
        class_test(!isfinite(pmgpt->symmetron_m0) || pmgpt->symmetron_m0 <= 0., errmsg,
                   "Symmetron m0 must be positive and finite (h/Mpc).");
        class_test(!isfinite(pmgpt->symmetron_a_ssb) || pmgpt->symmetron_a_ssb <= 0. ||
                   pmgpt->symmetron_a_ssb > 1., errmsg, "Symmetron requires 0 < a_ssb <= 1.");
        class_test(!isfinite(pmgpt->x) || (pmgpt->symmetron_beta0 != 0. &&
                   pmgpt->x >= log(pmgpt->symmetron_a_ssb)), errmsg,
                   "Symmetron requires tauini < log(a_ssb) for growing-mode initial conditions.");
        class_test(pmgpt->has_mgpt_type || pmgpt->has_mgpt_clpt, errmsg,
                   "Symmetron models support fkPT power spectra and clpt/gsm addons; "
                   "the legacy MGPT postprocessor is unsupported.");
        if (strcmp(pmgpt->mgmodel,"SymmetronFull") == 0) {
            class_test(!isfinite(pmgpt->symmetron_m0*pmgpt->symmetron_m0) ||
                       pmgpt->symmetron_m0*pmgpt->symmetron_m0 == 0. ||
                       !isfinite(1/pow(pmgpt->symmetron_a_ssb*pmgpt->symmetron_m0,2)), errmsg,
                       "SymmetronFull requires representable m0^2 and 1/(a_ssb*m0)^2.");
            class_test(!isfinite(pmgpt->screening) || pmgpt->screening < 0. ||
                       pmgpt->screening > 1., errmsg, "SymmetronFull requires 0 <= screening <= 1.");
        }
    }
    if (pmgpt->has_mgpt) {
        class_test(!isfinite(pmgpt->eps) || pmgpt->eps <= 0. || pmgpt->eps > 1.e-4 ||
                   pmgpt->maxnsteps < 1 || pmgpt->nquadSteps < 2, errmsg,
                   "MGPT requires 0 < epsSolver <= 1e-4, maxnsteps>=1, nquadSteps>=2.");
        class_test(!ppt->has_pk_matter && strnull(pmgpt->fnamePS), errmsg,
                   "MGPT requires output=mPk when no external fnamePS is supplied.");
        class_test(pmgpt->Nk < 1 || !isfinite(pmgpt->kmin) || !isfinite(pmgpt->kmax) ||
                   pmgpt->kmin <= 0. || pmgpt->kmax < pmgpt->kmin ||
                   (pmgpt->Nk > 1 && pmgpt->kmax == pmgpt->kmin), errmsg,
                   "MGPT requires Nk>=1 and positive, increasing k limits.");
        class_test(pmgpt->has_mgpt_type && pmgpt->Nk < 2, errmsg,
                   "MGPT k-function interpolation requires Nk>=2.");
        if (pmgpt->has_karray) {
            for (int i=0; i<pmgpt->Nk; ++i) {
                class_test(!isfinite(pmgpt->karrayTable[i]) || pmgpt->karrayTable[i] <= 0. ||
                           (i && pmgpt->karrayTable[i] <= pmgpt->karrayTable[i-1]), errmsg,
                           "karray must contain positive, strictly increasing wavenumbers.");
            }
            pmgpt->kmin = pmgpt->karrayTable[0];
            pmgpt->kmax = pmgpt->karrayTable[pmgpt->Nk-1];
        }
        class_test(pmgpt->rescalePS != 0 && pmgpt->rescalePS != 1, errmsg,
                   "rescalePS must be 0 (external input at zout) or 1 (external input at z=0).");
    }

    return _SUCCESS_;
}

#endif // !_mgpt_class_input_h
