/*==============================================================================
 MODULE: startrun.c				[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"
#include "fft.h"

int saving_counter1=0;

local void startrun_cmdline(void);
local void ReadParametersCmdline(void);
int startrun_alloc(struct mgpt *pmgpt);

int startrun_parameterfile(struct precision *ppr,
                           struct background *pba,
                           struct thermodynamics *pth,
                           struct perturbations *ppt,
                           struct primordial *ppm,
                           struct mgpt *pmgpt,
                           struct fourier * psp,
                           struct output * pop
                           );

int startrun_Common(struct precision * ppr,
                    struct background *pba,
                    struct thermodynamics *pth,
                    struct perturbations *ppt,
                    struct primordial *ppm,
                    struct mgpt *pmgpt,
                    struct fourier * psp,
                    struct output * pop
                    );

int CheckParameters(struct mgpt *pmgpt);
int PrintParameterFile(char *fname, struct mgpt *pmgpt);
int GaussLegendrePoints(struct mgpt *pmgpt);

int InputPSTable(struct precision * ppr,
                 struct background *pba,
                 struct thermodynamics *pth,
                 struct perturbations *ppt,
                 struct primordial *ppm,
                 struct mgpt *pmgpt,
                 struct fourier * psp,
                 struct output * pop
                 );

int PSLTable(struct mgpt *pmgpt);

int PSLTableNW(struct mgpt *pmgpt);

int StartRun(
             struct precision *ppr,
             struct background *pba,
             struct thermodynamics *pth,
             struct perturbations *ppt,
             struct primordial *ppm,
             struct mgpt *pmgpt,
             struct fourier * psp,
             struct output * pop
             ){
    real aTime;
    aTime = second();

    pmgpt->paramfile = "parameters.in";
    class_call(startrun_parameterfile(ppr,pba,pth,ppt,ppm,pmgpt,psp,pop),pmgpt->error_message, pmgpt->error_message);

    class_call(StartOutput(pmgpt),pmgpt->error_message, pmgpt->error_message);
    class_call(startrun_alloc(pmgpt),pmgpt->error_message, pmgpt->error_message);

// Debug::
// Echo mechanism::
//    printf(" -> mgModel (fR0): %s %g\n",pmgpt->mgmodel, pmgpt->fR0);
//    printf(" -> has_mgpt: %d\n",pmgpt->has_mgpt);
//    printf(" -> has_fkpt: %d\n",pmgpt->has_fkPT_type);
//    fprintf(stdout," -> has_mgpt_fkpt_rsd: %d\n",pmgpt->has_mgpt_fkPT_rsd);
//    printf(" -> Omega0_cdm, A_s, H0: %g %g %g\n",pba->Omega0_cdm, ppm->A_s, pba->h);
//    printf(" -> Omega_m, Omega_Lambda, h: %g %g %g\n",pmgpt->om, pmgpt->ol, pmgpt->h);
//    printf(" -> b1, b2, alpha0, alpha2, alpha4...: %g %g %g %g %g %g %g %g\n",
//           pmgpt->b1, pmgpt->b2, pmgpt->alpha0, pmgpt->alpha2, pmgpt->alpha4,
//           pmgpt->alpha0shot, pmgpt->alpha2shot, pmgpt->PshotP);
//    printf(" -> Omega0_ur: %g\n",pba->Omega0_ur);
//    fflush(stdout);

    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        fprintf(pmgpt->outlog,"\nStartRun elapsed time: %g sec.\n\n",second()-aTime);
        fflush(pmgpt->outlog);
    }

    return _SUCCESS_;
}

int startrun_parameterfile(struct precision *ppr,
                           struct background *pba,
                           struct thermodynamics *pth,
                           struct perturbations *ppt,
                           struct primordial *ppm,
                           struct mgpt *pmgpt,
                           struct fourier * psp,
                           struct output * pop
                           )
{
// pmgpt->om should be the total content of matter
    pmgpt->om = pba->Omega0_cdm + pba->Omega0_b;
    pmgpt->ol = pba->Omega0_lambda;
    pmgpt->h = pba->h;
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> Om, OL, h:: %g %g %g\n", pmgpt->om,pmgpt->ol,pmgpt->h);

// BEGIN:: Neutrinos model:
    real h2;
    h2 = rsqr(pmgpt->h);
    pmgpt->omega_b = pba->Omega0_b*rsqr(pba->h);
    pmgpt->omega_cdm = pba->Omega0_cdm*rsqr(pba->h);
//    pmgpt->omega_ncdm = pba->Omega0_ncdm*rsqr(pba->h); // We must use this value coming from CLASS
    int n;
    pmgpt->omega_ncdm = 0.0;
    for(n=0; n<pba->N_ncdm; n++){
        pmgpt->omega_ncdm += pba->Omega0_ncdm[n];
    }
    pmgpt->omega_ncdm *= rsqr(pba->h);
    pmgpt->OmegaM0 = (pmgpt->omega_b + pmgpt->omega_cdm + pmgpt->omega_ncdm)/h2;
    pmgpt->fnu = (pmgpt->omega_ncdm/h2)/pmgpt->OmegaM0;
    pmgpt->Massnu = pmgpt->omega_ncdm*93.14;
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> omega_b, omega_cdm, omega_ncdm:: %g %g %g\n",
               pmgpt->omega_b, pmgpt->omega_cdm, pmgpt->omega_ncdm);
        printf(" -> OmegaM0, fnu, Massnu:: %g %g %g\n",
               pmgpt->OmegaM0, pmgpt->fnu, pmgpt->Massnu);
    }
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Checking flatness:: Om - OmegaM0, OL - (1-OmegaM0):: %g %g\n",
               pmgpt->om-pmgpt->OmegaM0, pmgpt->ol -(1.0 - pmgpt->OmegaM0));
    }
// END:: Neutrinos model:

// B: MAR:: 2023-mar-01 --
// What is matter is the absolute value:
    pmgpt->fR0 = rabs(pmgpt->fR0);

//    fprintf(stdout,"\nAqui voy (0)\n\n");
//    fflush(stdout);

    class_call(startrun_Common(ppr,pba,pth,ppt,ppm,pmgpt,psp,pop),pmgpt->error_message,pmgpt->error_message);

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        class_call(PrintParameterFile(pmgpt->paramfile, pmgpt),pmgpt->error_message,pmgpt->error_message);

// B: MAR:: 2023-feb-11 --
// Check if it is called perturbation module::
    if (ppt->has_perturbations == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> perturbation module has been activated\n");
    }

    return _SUCCESS_;
}

int startrun_Common(struct precision * ppr,
                    struct background *pba,
                    struct thermodynamics *pth,
                    struct perturbations *ppt,
                    struct primordial *ppm,
                    struct mgpt *pmgpt,
                    struct fourier * psp,
                    struct output * pop
                    ){
	real dx1, dx2 = 1.;
    char *ep;

    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        class_call(setFilesDirs_log(pop,pmgpt),pmgpt->error_message,pmgpt->error_message);
        strcpy(pmgpt->mode,"w");
        if(!(pmgpt->outlog=fopen(pmgpt->logfilePath, pmgpt->mode))) {
//            error("\nstart_Common: error opening file '%s' \n",pmgpt->logfilePath);
            printf("\nstart_Common: error opening file '%s' \n",pmgpt->logfilePath);
            return _FAILURE_;
        }
    }

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        printf(" -> Values of bs2 and b3nl from class input: %g %g\n",
               pmgpt->bs2, pmgpt->b3nl);
// B: MAR:: 2022-oct-10 --
//    pmgpt->bs2 = -(4.0/7.0)*(pmgpt->b1 - 1.0);
//    pmgpt->b3nl = (32.0/315.0)*(pmgpt->b1 - 1.0);
//
    if (pmgpt->Coevolution) {
        pmgpt->bs2 = -(4.0/7.0)*(pmgpt->b1 - 1.0);
        pmgpt->b3nl = (32.0/315.0)*(pmgpt->b1 - 1.0);
    }
    
    if (pmgpt->has_zout == _FALSE_)
        pmgpt->zout = pop->z_pk[0];
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        printf(" -> MGPT redshift and first CLASS output redshift: %g %g\n",
               pmgpt->zout, pop->z_pk[0]);
// E: MAR
//    fprintf(stdout,"\nAqui voy (0.1)\n\n");
//    fflush(stdout);


    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        printf(" -> Values of bs2 and b3nl after using relations with b1: %g %g\n",
               pmgpt->bs2, pmgpt->b3nl);

//    fprintf(stdout,"\nAqui voy (0.2)\n\n");
//    fflush(stdout);
//
// Background cosmology:
    pmgpt->dx = (sscanf(pmgpt->dxstr, "%lf/%lf", &dx1, &dx2) == 2 ?
				dx1/dx2 : atof(pmgpt->dxstr));
    if ( dx2 == 0. ) {
//        error("\n\nstartrun_Common: dx : dx2 must be finite\n");
        printf("\n\nstartrun_Common: dx : dx2 must be finite\n");
        return _FAILURE_;
    }

//    fprintf(stdout,"\nAqui voy (1)\n\n");
//    fflush(stdout);

    class_call(CheckParameters(pmgpt),pmgpt->error_message,pmgpt->error_message);
    class_call(GaussLegendrePoints(pmgpt),pmgpt->error_message,pmgpt->error_message);
    class_call(quadraturemethod_string_to_int(pmgpt->quadratureMethod, &pmgpt->quadmethod_int, pmgpt),pmgpt->error_message,pmgpt->error_message);
    class_call(integration_method_string_to_int(pmgpt->integration_method, &pmgpt->method_int, pmgpt),pmgpt->error_message,pmgpt->error_message);
    pmgpt->xnow = pmgpt->x;
    pmgpt->xout = pmgpt->xnow;
    pmgpt->xoutinfo = pmgpt->xnow;

    pmgpt->xstop = rlog(1.0/(1.0+pmgpt->zout));
    if (strcmp(pmgpt->mgmodel,"Symmetron") == 0 || strcmp(pmgpt->mgmodel,"SymmetronFull") == 0)
        class_test(pmgpt->xnow >= pmgpt->xstop, pmgpt->error_message,
                   "Symmetron requires tauini < ln(1/(1+zout)).");

//    fprintf(stdout,"\nAqui voy (11)\n\n");
//    fflush(stdout);

    class_call(set_model(pmgpt),pmgpt->error_message,pmgpt->error_message);
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        class_call(setFilesDirs(pop,pmgpt),pmgpt->error_message,pmgpt->error_message);
    }

    if (!strnull(pmgpt->fnamePS))
        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            fprintf(pmgpt->outlog,"PS file name: %s\n",pmgpt->fnamePS);
            fflush(pmgpt->outlog);
        }

    class_call(InputPSTable(ppr,pba,pth,ppt,ppm,pmgpt,psp,pop),pmgpt->error_message,pmgpt->error_message);

    class_call(PSLTable(pmgpt),pmgpt->error_message,pmgpt->error_message);
    class_call(PSLTableNW(pmgpt),pmgpt->error_message,pmgpt->error_message);

    if (pmgpt->nquadSteps > pmgpt->nPSLT) {
//        error("CheckParameters: nquadSteps > nPSLT\n");
        printf("startrun_Common: nquadSteps > nPSLT\n");
        return _FAILURE_;
    }

// INACTIVO POR EL MOMENTO :: ACTIVAR EN EL FUTURO
/*
#define usrmodel_parameter_null    "usrmodel_parameters_null"
    
    if ( (strcmp(pmgpt->mgmodel,"USER") == 0) || (strcmp(pmgpt->mgmodel,"user") == 0))
        if (!strnull(pmgpt->model_paramfile)) {
            fprintf(stdout,"\n\nUser model :: using parameter file: %s\n",pmgpt->model_paramfile);
            ReadMGModelParameterFile(pmgpt->model_paramfile);
            PrintMGModelParameterFile(pmgpt->model_paramfile,pmgpt);
        } else
            PrintMGModelParameterFile(usrmodel_parameter_null,pmgpt);
#undef usrmodel_parameter_null
*/

    return _SUCCESS_;
}

int CheckParameters(struct mgpt *pmgpt)
{
// B: MAR:: 2022-oct-10 --
// Modified gravity model parameters:
    if (pmgpt->has_logfR0 == _TRUE_) {
    if (pmgpt->logfR0 < -20.0) {
        printf("CheckParameters: out of limits value for logfR0 (=%g)\n",pmgpt->logfR0);
        return _FAILURE_;
    }
    if (pmgpt->logfR0 > -1.0) {
        printf("CheckParameters: out of limits value for logfR0 (=%g)\n",pmgpt->logfR0);
        return _FAILURE_;
    }
    } else {
// B: MAR:: 2023-mar-01 --
//        if (pmgpt->fR0 == 0.0) {
        if (rabs(pmgpt->fR0) < 1.0e-20) {
            printf("CheckParameters: not valid value for fR0 (=%g)\n",pmgpt->fR0);
            return _FAILURE_;
        }
    }
//
    if (pmgpt->nHS < 0.0) {
        printf("CheckParameters: out of limits value for nHS (=%g)\n",pmgpt->nHS);
        return _FAILURE_;
    }
//    if (pmgpt->nHS > 10.0) {
//        printf("CheckParameters: out of limits value for nHS (=%g)\n",pmgpt->nHS);
//        return _FAILURE_;
//    }
// END::
//
    if (pmgpt->kmin < 0.0) {
//        error("CheckParameters: absurd value for kmin\n");
        printf("CheckParameters: absurd value for kmin (=%g)\n",pmgpt->kmin);
        return _FAILURE_;
    }
    if (pmgpt->kmax < 0.0) {
//        error("CheckParameters: absurd value for kmax\n");
        printf("CheckParameters: absurd value for kmax (=%g)\n",pmgpt->kmax);
        return _FAILURE_;
    }
    if (pmgpt->kmin > pmgpt->kmax) {
//        error("CheckParameters: kmin can not be greater than kmax\n");
        printf("CheckParameters: kmin (=%g) can not be greater than kmax (=%g)\n",pmgpt->kmin, pmgpt->kmax);
        return _FAILURE_;
    }
    if (pmgpt->Nk < 0) {
//        error("CheckParameters: absurd value for Nk\n");
        printf("CheckParameters: absurd value for Nk (=%d)\n",pmgpt->Nk);
        return _FAILURE_;
    }
//
// CLPT correlation functions table:
    if (pmgpt->rmin < 0.0) {
//        error("CheckParameters: absurd value for rmin\n");
        printf("CheckParameters: absurd value for rmin\n",pmgpt->rmin);
        return _FAILURE_;
    }
    if (pmgpt->rmax < 0.0) {
//        error("CheckParameters: absurd value for rmax\n");
        printf("CheckParameters: absurd value for rmax (=%g)\n",pmgpt->rmax);
        return _FAILURE_;
    }
    if (pmgpt->rmin > pmgpt->rmax) {
//        error("CheckParameters: rmin can not be greater than rmax\n");
        printf("CheckParameters: rmin (=%g) can not be greater than rmax (=%g)\n",pmgpt->rmin, pmgpt->rmax);
        return _FAILURE_;
    }
    if (pmgpt->Nr < 0) {
//        error("CheckParameters: absurd value for Nr\n");
        printf("CheckParameters: absurd value for Nr (=%d)\n",pmgpt->Nr);
        return _FAILURE_;
    }
// Background cosmology:
// Debug:: _FAILURE_
    if (pmgpt->om > 1.0 || pmgpt->om < 0.0) {
//        error("CheckParameters: absurd value for om = %g\n", pmgpt->om);
        printf("CheckParameters: absurd value for om = %g\n", pmgpt->om);
        return _FAILURE_;
    }
    if ( pmgpt->ol < 0. ) {
//        error("\n\nCheckParameters: OL (=%g) : must be positive\n",pmgpt->ol);
        printf("\n\nCheckParameters: OL (=%g) : must be positive\n",pmgpt->ol);
        return _FAILURE_;
    }
//
    if (pmgpt->h < 0.0) {
//        error("CheckParameters: absurd value for h\n");
        printf("CheckParameters: absurd value for h (=%g)\n", pmgpt->h);
        return _FAILURE_;
    }

// Differential equations evolution parameters:
    if (pmgpt->dx == 0) {
//        error("CheckParameters: absurd value for deta\n");
        printf("CheckParameters: absurd value for deta (=%g)\n",pmgpt->dx);
        return _FAILURE_;
    }
//
    if(pmgpt->x == rlog(1.0/(1.0+pmgpt->zout)) ) {
//        error("\n\nstartrun_Common: etaini and etaout=exp(-zout)-1 must be different\n");
        printf("CheckParameters: etaini (=%g) and etaout=exp(-zout)-1  (=%g) must be different\n",
               pmgpt->x, rlog(1.0/(1.0+pmgpt->zout)) );
        return _FAILURE_;
    }

    if (pmgpt->eps > 1.0e-4 || pmgpt->eps <= 0) {
//        error("CheckParameters: inapropriate or absurd value for epsSolver\n");
        printf("CheckParameters: inapropriate or absurd value for epsSolver (=%g)\n",pmgpt->eps);
        return _FAILURE_;
    }
    if (pmgpt->maxnsteps < 1) {
//        error("CheckParameters: absurd value for maxnsteps\n");
        printf("CheckParameters: absurd value for maxnsteps (=%d)\n",pmgpt->maxnsteps);
        return _FAILURE_;
    }

// Quadrature parameters:
    if (pmgpt->nquadSteps <= 1) {
//        error("CheckParameters: absurd value for nquadSteps\n");
        printf("CheckParameters: absurd value for nquadSteps (=%d)\n",pmgpt->nquadSteps);
        return _FAILURE_;
    }
    if (pmgpt->ngausslegpoints <= 1) {
//        error("CheckParameters: absurd value for ngausslegpoints\n");
        printf("CheckParameters: absurd value for ngausslegpoints (=%d)\n",pmgpt->ngausslegpoints);
        return _FAILURE_;
    }
    if (pmgpt->epsquad >= 1.0e-1 || pmgpt->epsquad <= 0) {
//        error("CheckParameters: absurd value for epsquad\n");
        printf("CheckParameters: absurd value for epsquad (=%g)\n",pmgpt->epsquad);
        return _FAILURE_;
    }

    return _SUCCESS_;
}

#define FMTT	"%-35s%s\n"
#define FMTI	"%-35s%d\n"
#define FMTR	"%-35s%g\n"

int PrintParameterFile(char *fname, struct mgpt *pmgpt)
{
    FILE *fdout;
    char buf[200];
    
    sprintf(buf,"%s/%s%s%s",pmgpt->tmpDir,fname,pmgpt->suffixModel,"-usedvalues");
    if(!(fdout=fopen(buf,"w"))) {
        fprintf(stdout,"error opening file '%s' \n",buf);
        exit(0);
    } else {
        fprintf(fdout,"%s\n",
		"%-------------------------------------------------------------------");
        fprintf(fdout,"%s %s\n","% Parameter input file for:",pmgpt->headline0);
        fprintf(fdout,"%s\n","%");
        fprintf(fdout,"%s %s: %s\n%s\t    %s\n","%",pmgpt->headline1,pmgpt->headline2,"%",
            pmgpt->headline3);
        fprintf(fdout,"%s\n%s\n",
		"%-------------------------------------------------------------------",
		"%");
// Power spectrum table:
        fprintf(fdout,FMTT,"fnamePS",pmgpt->fnamePS);
        fprintf(fdout,FMTR,"kmin",pmgpt->kmin);
        fprintf(fdout,FMTR,"kmax",pmgpt->kmax);
        fprintf(fdout,FMTI,"Nk",pmgpt->Nk);
//
// CLPT correlation functions table:
        fprintf(fdout,FMTR,"rmin",pmgpt->rmin);
        fprintf(fdout,FMTR,"rmax",pmgpt->rmax);
        fprintf(fdout,FMTI,"Nr",pmgpt->Nr);
// Modified gravity model parameters:
        fprintf(fdout,FMTT,"mgModel",pmgpt->mgmodel);
        fprintf(fdout,FMTT,"suffixModel",pmgpt->suffixModel);
        fprintf(fdout,FMTT,"modelParamfile",pmgpt->model_paramfile);
        fprintf(fdout,FMTR,"fR0",pmgpt->fR0);
// B: MAR:: 2022-oct-10 --
// B: MAR:: 2023-mar-01 --
        if (pmgpt->has_logfR0 == _TRUE_) {
        fprintf(fdout,FMTR,"logfR0",pmgpt->logfR0);
        }
//
        fprintf(fdout,FMTR,"nHS",pmgpt->nHS);
        fprintf(fdout,FMTT,"useKernels",pmgpt->useKernels);
        fprintf(fdout,FMTI,"useKernels_flag",pmgpt->kernels_int_flag);
//
        fprintf(fdout,FMTR,"screening",pmgpt->screening);
        if (pmgpt->model_int_flag == SYMMETRON || pmgpt->model_int_flag == SYMMETRONFULL) {
            fprintf(fdout,FMTR,"beta0",pmgpt->symmetron_beta0);
            fprintf(fdout,FMTR,"m0",pmgpt->symmetron_m0);
            fprintf(fdout,FMTR,"a_ssb",pmgpt->symmetron_a_ssb);
        }
// DGP:
        fprintf(fdout,FMTR,"epsDGP",pmgpt->eps_DGP);
        fprintf(fdout,FMTR,"rcDGP",pmgpt->rc_DGP);
//
// Background cosmology:
        fprintf(fdout,FMTR,"Om",pmgpt->om);
        fprintf(fdout,FMTT,"OL",pmgpt->olstr);
        fprintf(fdout,FMTR,"ol",pmgpt->ol);
        fprintf(fdout,FMTR,"h",pmgpt->h);
//
// Differential equations evolution parameters:
        fprintf(fdout,FMTR,"etaini",pmgpt->x);
        fprintf(fdout,FMTR,"detamin",pmgpt->dxmin);
        fprintf(fdout,FMTR,"epsSolver",pmgpt->eps);
        fprintf(fdout,FMTT,"deta",pmgpt->dxstr);
//
        fprintf(fdout,FMTR,"zout",pmgpt->zout);
        fprintf(fdout,FMTI,"maxnsteps",pmgpt->maxnsteps);
        fprintf(fdout,FMTT,"solverMethod",pmgpt->integration_method);
//
// Quadrature parameters:
        fprintf(fdout,FMTT,"quadratureMethod",pmgpt->quadratureMethod);
        fprintf(fdout,FMTI,"nquadSteps",pmgpt->nquadSteps);
        fprintf(fdout,FMTI,"ngausslegpoints",pmgpt->ngausslegpoints);
        fprintf(fdout,FMTR,"epsquad",pmgpt->epsquad);
// Post processing parameters:
        fprintf(fdout,FMTT,"postprocessing",pmgpt->postprocessing ? "true" : "false");
        fprintf(fdout,FMTT,"options",pmgpt->options);
// fkPT::
        fprintf(fdout,FMTR,"b1",pmgpt->b1);
        fprintf(fdout,FMTR,"b2",pmgpt->b2);
        fprintf(fdout,FMTR,"bs",pmgpt->bs);
        fprintf(fdout,FMTR,"bs2",pmgpt->bs2);
// AA:: julio
        fprintf(fdout,FMTR,"b3nl",pmgpt->b3nl);
//        fprintf(fdout,FMTR,"brnl",pmgpt->bs2);
//
        fprintf(fdout,FMTR,"alpha0",pmgpt->alpha0);
        fprintf(fdout,FMTR,"alpha2",pmgpt->alpha2);
        fprintf(fdout,FMTR,"alpha4",pmgpt->alpha4);
        fprintf(fdout,FMTR,"ctilde",pmgpt->ctilde);
        fprintf(fdout,FMTR,"pshotp",pmgpt->PshotP);
        fprintf(fdout,FMTR,"alpha0shot",pmgpt->alpha0shot);
        fprintf(fdout,FMTR,"alpha2shot",pmgpt->alpha2shot);
        fprintf(fdout,FMTR,"sFoG",pmgpt->sFoG);
        fprintf(fdout,FMTR,"c1eft",pmgpt->c1eft);
        fprintf(fdout,FMTR,"c2eft",pmgpt->c2eft);
        fprintf(fdout,FMTR,"s2eft",pmgpt->s2eft);
        fprintf(fdout,FMTR,"sigma2eft",pmgpt->s2eft);

        fprintf(fdout,FMTR,"smin",pmgpt->smin);
        fprintf(fdout,FMTR,"smax",pmgpt->smax);
        fprintf(fdout,FMTI,"Ns",pmgpt->Ns);

        fprintf(fdout,FMTR,"qmin",pmgpt->qmin);
        fprintf(fdout,FMTR,"qmax",pmgpt->qmax);
        fprintf(fdout,FMTI,"Nq",pmgpt->Nq);

        fprintf(fdout,FMTI,"NqperLogDecade",pmgpt->NqperLogDecade);
        fprintf(fdout,FMTI,"Nk_qFunctionsQuad",pmgpt->Nk_qFunctionsQuad);
                
        fprintf(fdout,FMTR,"gsm_width",pmgpt->gsm_width);
        fprintf(fdout,FMTI,"gsm_sizeyT",pmgpt->gsm_sizeyT);
        fprintf(fdout,FMTI,"gsm_NGL",pmgpt->gsm_NGL);
//
        fprintf(fdout,"\n\n");
    }
    fclose(fdout);

    return _SUCCESS_;
}

#undef FMTT
#undef FMTI
#undef FMTR

int output_pk_mgpt(
                   struct background * pba,
                   struct perturbations * ppt,
                   struct fourier * psp,
                   double z,
                   double *pk_l
              );


#define NPT 10
#define SPREAD 1.0
int InputPSTable(struct precision * ppr,
                 struct background *pba,
                 struct thermodynamics *pth,
                 struct perturbations *ppt,
                 struct primordial *ppm,
                 struct mgpt *pmgpt,
                 struct fourier * psp,
                 struct output * pop
                 )
{
    stream outstr;
    pointPSTableptr p, plog, pn;
    pointPSTableptr PSLCDMtabtmp;
    int nPSTabletmp;
    int i;
    real dk, kval, PSval, kmin, kmax;
    int mwt;
    double al,bl,chi2,q,siga,sigb,*x,*y,*sig;
    double au, bu;
    real *kPStmp;
    real *pPStmp;
    real *pPS2tmp;
    char namebuf[2*MGPT_PATH_SIZE];
    real kminext, kmaxext, dktmp, kmn, kmx;
    int Nkext=800, NkL=50, NkU=50;
    real kminT=1.0e-5, kmaxT=400.0;

    
    char fnamePSPath[100];
    string fnamePS;
    if (strchr(pmgpt->fnamePS, '/') != NULL)
        snprintf(pmgpt->fnamePSPath, sizeof(pmgpt->fnamePSPath), "%s", pmgpt->fnamePS);
    else
        snprintf(pmgpt->fnamePSPath, sizeof(pmgpt->fnamePSPath), "Input/%s", pmgpt->fnamePS);
    pmgpt->has_external_pk = !strnull(pmgpt->fnamePS);
    if (pmgpt->has_external_pk) {

        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Reading power spectrum from file %s...\n",pmgpt->fnamePSPath);
        inout_InputData(pmgpt->fnamePSPath, 1, 2, &pmgpt->nPSTable, pmgpt);
        if (pmgpt->nPSTable < 1) {
            printf("\n\nInputPSTable: nPSTable = %d is absurd\n\n", pmgpt->nPSTable);
            return _FAILURE_;
        }
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> nPSTable : %d\n", pmgpt->nPSTable);
        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            printf(" -> PSTable : %g %g\n", pmgpt->inout_xval[0], pmgpt->inout_yval[0]);
            printf(" -> PSTable : %g %g\n", pmgpt->inout_xval[pmgpt->nPSTable-1], pmgpt->inout_yval[pmgpt->nPSTable-1]);
        }

        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
            fprintf(pmgpt->outlog,"\n\nCopying power spectrum from ps read from file...\n");

        nPSTabletmp = pmgpt->nPSTable;
        if (nPSTabletmp < 1) {
            printf("\n\nInputPSTable: nPSTable = %d is absurd\n\n", nPSTabletmp);
            return _FAILURE_;
        }

        PSLCDMtabtmp = (pointPSTableptr) allocate(nPSTabletmp * sizeof(pointPSTable));

        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
            fprintf(pmgpt->outlog,"nPSTable : %d\n", nPSTabletmp);

        i = 0;
        for (p=PSLCDMtabtmp; p<PSLCDMtabtmp+nPSTabletmp; p++) {
            kPos(p) = pmgpt->inout_xval[i];
            PS(p) = pmgpt->inout_yval[i];
            ++i;
        }
        free(pmgpt->inout_xval);
        free(pmgpt->inout_yval);
        pmgpt->inout_xval = pmgpt->inout_yval = NULL;

    } else {

// BEGIN BLOCK OF LINES THAT INPUT PS FROM CLASS
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> NOT Reading power spectrum from file %s... class computing PS...\n",pmgpt->fnamePSPath);

        strcpy(pmgpt->fnamePS,"nofnamePS");

        double *pk_l;
// pmgpt->k_size -> pfo->k_size
//        class_alloc(pmgpt->kv,pfo->k_size*sizeof(double),pmgpt->error_message);
//        class_alloc(pk_l,pfo->k_size*sizeof(double),pmgpt->error_message);
// MGPT::
// From spectra.c:
        /** - allocate and fill table of k values at which \f$ P(k,\tau)\f$ is stored */
/*
        psp->k_size = ppt->k_size[ppt->index_md_scalars];
        class_alloc(psp->ln_k,sizeof(double)*psp->k_size,psp->error_message);

        for (index_k=0; index_k<psp->k_size; index_k++) {
          class_test(ppt->k[ppt->index_md_scalars][index_k] <= 0.,
                     psp->error_message,
                     "stop to avoid segmentation fault");
          psp->ln_k[index_k]=log(ppt->k[ppt->index_md_scalars][index_k]);
        } */
//
// BEGIN: Let us fix the value: (NOT WORKING!!!)
        class_alloc(pk_l,psp->k_size*sizeof(double),pmgpt->error_message);
//
//        fprintf(stdout,"\nAqui voy (0)\n\n");
//        fflush(stdout);

        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> psp->lnk_size = %d\n",psp->k_size);
//        int ln_k_size = 600;
//        class_alloc(pk_l,ln_k_size*sizeof(double),pmgpt->error_message);
// END: Let us fix the value: (NOT WORKING!!!)

//        class_call(output_pk_mgpt(pba,ppt,pfo,pop,pk_linear,pk_l), pop->error_message, pop->error_message);
// MGPT::
        class_call(output_pk_mgpt(pba,ppt,psp,pmgpt->zout,pk_l), psp->error_message, pmgpt->error_message);

//        fprintf(stdout,"\nAqui voy (1)\n\n");
//        fflush(stdout);

//        class_call(output_pk_mgpt(pba,ppt,psp,pk_l),
//                   pba->error_message, pba->error_message);
//        pmgpt->kv[i] = exp(pfo->ln_k[index_k])/pba->h;
//
        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nCopying power spectrum from ps generated by CLASS ...\n");
// pmgpt->k_size -> pfo->k_size
//        nPSTabletmp = pfo->k_size;
// MGPT::
// Debug:: when it is not computing any mgpt module (pure hiclass) psp->k_size is absurd
//          try it running hiclass_mgpt explanatory.ini
//          the default value of pgmpt->has_mgpt is TRUE
        nPSTabletmp = psp->k_size;
        if (nPSTabletmp < 1) {
            printf("\n\nInputPSTable: nPSTable = %d is absurd\n\n", nPSTabletmp);
            return _FAILURE_;
        }

        PSLCDMtabtmp = (pointPSTableptr) allocate(nPSTabletmp * sizeof(pointPSTable));

        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
            fprintf(pmgpt->outlog,"nPSTable : %d\n", nPSTabletmp);

        i = 0;
        for (p=PSLCDMtabtmp; p<PSLCDMtabtmp+nPSTabletmp; p++) {
//            kPos(p) = pmgpt->kv[i]/pba->h;
// MGPT::
//            kPos(p) = exp(pfo->ln_k[i])/pba->h;
            kPos(p) = exp(psp->ln_k[i])/pba->h;
            PS(p) = pk_l[i]*pow(pba->h,3);
            ++i;
        }

        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            sprintf(namebuf,"%s/%s%s_%s",pmgpt->tmpDir,pmgpt->fnamePS,pmgpt->suffixModel,"_in-CLASS.dat");
            outstr = stropen(namebuf,"w!");
            for (p=PSLCDMtabtmp; p<PSLCDMtabtmp+nPSTabletmp; p++) {
                fprintf(outstr,"%g %g\n",
                    kPos(p),PS(p));
            }
            fclose(outstr);
        }

//    fprintf(stdout,"\nAqui voy (1)\n\n");
//    fflush(stdout);

        free(pk_l);

// END BLOCK OF LINES THAT INPUT PS FROM CLASS
    }
//
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nCreating log power spectrum...\n");

    pmgpt->PSLCDMLogtab = (pointPSTableptr) allocate(nPSTabletmp * sizeof(pointPSTable));
    plog = pmgpt->PSLCDMLogtab;
    pmgpt->nPSLogT=0;
    for (p=PSLCDMtabtmp; p<PSLCDMtabtmp+nPSTabletmp; p++) {
        kPos(plog) = rlog10(kPos(p));
        PS(plog) = rlog10(PS(p));
        plog++;
        pmgpt->nPSLogT++;
    }

    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        fprintf(pmgpt->outlog,"\nTotal numbers in Log PS: %d %d\n",pmgpt->nPSLogT,plog-pmgpt->PSLCDMLogtab);
        fprintf(pmgpt->outlog,"Total numbers in Normal PS: %d %d\n\n",nPSTabletmp,p-PSLCDMtabtmp);

        fprintf(pmgpt->outlog,"\n\nLinear fit (a + b x) to log-log power spectrum at minset and maxset...\n");
        fprintf(pmgpt->outlog,"\n\nLinear fit to log-log power spectrum at minset and maxset...\n");
    }

//    fprintf(stdout,"\nAqui voy (9)\n\n");
//    fflush(stdout);

    x=dvector(1,NPT);
    y=dvector(1,NPT);
    sig=dvector(1,NPT);
    
//    fprintf(stdout,"\nAqui voy (10)\n\n");
//    fflush(stdout);

// Lower part of the PS
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nAt lower part of the spectrum...\n");

    plog = pmgpt->PSLCDMLogtab;
    for (i=1;i<=NPT;i++) {
        x[i]=kPos(plog);
        y[i]=PS(plog);
        sig[i]=SPREAD;
        plog++;
    }
    for (mwt=0;mwt<=1;mwt++) {
        fit(x,y,NPT,sig,mwt,&al,&bl,&siga,&sigb,&chi2,&q);
        if (mwt == 0) {
            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(pmgpt->outlog,"\nIgnoring standard deviations\n");
        } else {
            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(pmgpt->outlog,"\nIncluding standard deviations\n");
        }
        
        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            fprintf(pmgpt->outlog,"%12s %9.6f %18s %9.6f \n",
               "a  =  ",al,"uncertainty:",siga);
            fprintf(pmgpt->outlog,"%12s %9.6f %18s %9.6f \n",
               "b  =  ",bl,"uncertainty:",sigb);
            fprintf(pmgpt->outlog,"%19s %14.6f \n","chi-squared: ",chi2);
            fprintf(pmgpt->outlog,"%23s %10.6f \n","goodness-of-fit: ",q);
        }
    }

// Upper part of the PS
    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        fprintf(pmgpt->outlog,"\nAt upper part of the spectrum...\n");
    }

    plog = pmgpt->PSLCDMLogtab+pmgpt->nPSLogT-1;
    for (i=1;i<=NPT;i++) {
        x[i]=kPos(plog);
        y[i]=PS(plog);
        sig[i]=SPREAD;
        plog--;
    }
    for (mwt=0;mwt<=1;mwt++) {
        fit(x,y,NPT,sig,mwt,&au,&bu,&siga,&sigb,&chi2,&q);
        if (mwt == 0) {
            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(pmgpt->outlog,"\nIgnoring standard deviations\n");
        } else {
            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(pmgpt->outlog,"\nIncluding standard deviations\n");
        }

        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            fprintf(pmgpt->outlog,"%12s %9.6f %18s %9.6f \n",
               "a  =  ",au,"uncertainty:",siga);
            fprintf(pmgpt->outlog,"%12s %9.6f %18s %9.6f \n",
               "b  =  ",bu,"uncertainty:",sigb);
            fprintf(pmgpt->outlog,"%19s %14.6f \n","chi-squared: ",chi2);
            fprintf(pmgpt->outlog,"%23s %10.6f \n","goodness-of-fit: ",q);
        }
    }

// Extending power spectrum
    kPStmp = dvector(1,pmgpt->nPSLogT);
    pPStmp = dvector(1,pmgpt->nPSLogT);
    pmgpt->pPS2 = dvector(1,pmgpt->nPSLogT);
    pn = pmgpt->PSLCDMLogtab;
    i=1;
    for (pn = pmgpt->PSLCDMLogtab; pn<pmgpt->PSLCDMLogtab+pmgpt->nPSLogT; pn++) {
        kPStmp[i] = kPos(pn);
        pPStmp[i] = PS(pn);
        i++;
    }
//
    spline(kPStmp,pPStmp,pmgpt->nPSLogT,1.0e30,1.0e30,pmgpt->pPS2);

    kmin = kPos(PSLCDMtabtmp);
    kmax = kPos(PSLCDMtabtmp+nPSTabletmp-1);
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nkmin, kmax of the given power spectrum (with %d values): %g %g",kmin, kmax, nPSTabletmp);
    dktmp = (rlog10(kmax) - rlog10(kmin))/((real)(nPSTabletmp - 1));
    kminext = rpow(10.0, rlog10(kmin)-((real)NkL)*dktmp);
    kmaxext = rpow(10.0, rlog10(kmax)+((real)NkU)*dktmp);
//
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nNkL, NkU: %d %d\n",NkL, NkU);
    NkL = rlog10(kmin/kminT)/dktmp;
    NkU = rlog10(kmaxT/kmax)/dktmp;
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nNkL, NkU targets: %d %d\n",NkL,NkU);
    kminext = rpow(10.0, rlog10(kmin)-((real)NkL)*dktmp);
    kmaxext = rpow(10.0, rlog10(kmax)+((real)NkU)*dktmp);
//
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nkmin, kmax of the extended power spectrum (first try): %g %g",
            kminext, kmaxext);

    kmn = MIN(kminext,pmgpt->kmin);
    kmx = MAX(kmaxext,pmgpt->kmax);
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nkmin, kmax of the extended power spectrum (second try): %g %g\n",
            kmn, kmx);

    pmgpt->nPSTable = Nkext;
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\nCreating new PSTable with %d values\n",pmgpt->nPSTable);
    pmgpt->PSLCDMtab = (pointPSTableptr) allocate(pmgpt->nPSTable * sizeof(pointPSTable));
    dk = (rlog10(kmx) - rlog10(kmn))/((real)(pmgpt->nPSTable - 1));
    p = pmgpt->PSLCDMtab;
    
    for (i=1; i<=pmgpt->nPSTable; i++) {
        kval = rlog10(kmn) + dk*((real)(i - 1));
        if (rpow(10.0,kval) >= kmin && rpow(10.0,kval) <= kmax)
            PSval = psInterpolation_nr(kval, kPStmp, pPStmp, pmgpt->nPSLogT, pmgpt);
        else
            if (rpow(10.0,kval) < kmin)
                PSval = al + bl*kval;
            else
                if (rpow(10.0,kval) > kmax)
                    PSval = au + bu*kval;
                else {
//                    error("\n\nError: InputPSTable :: kmin, kmax, kval: %g %g %g", kmin, kmax, kval);
                    printf("\n\nError: InputPSTable :: kmin, kmax, kval: %g %g %g", kmin, kmax, kval);
                    return _FAILURE_;
                }
//
        kPos(p) = rpow(10.0,kval);
        PS(p) = rpow(10.0,PSval);
        p++;
    }

    if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
        sprintf(namebuf,"%s/%s%s_%s",pmgpt->tmpDir,pmgpt->fnamePS,pmgpt->suffixModel,"ext.dat");
        outstr = stropen(namebuf,"w!");
        for (p=pmgpt->PSLCDMtab; p<pmgpt->PSLCDMtab+pmgpt->nPSTable; p++) {
            fprintf(outstr,"%g %g\n",
                kPos(p),PS(p));
        }
        fclose(outstr);
    }
//
//    fprintf(stdout,"\nAqui voy (12)\n\n");
//    fflush(stdout);

    free_dvector(pmgpt->pPS2,1,pmgpt->nPSLogT);
    free_dvector(pPStmp,1,pmgpt->nPSLogT);
    free_dvector(kPStmp,1,pmgpt->nPSLogT);

//    fprintf(stdout,"\nAqui voy (13)\n\n");
//    fflush(stdout);

    free_dvector(sig,1,NPT);
    free_dvector(y,1,NPT);
    free_dvector(x,1,NPT);
    free(PSLCDMtabtmp);

    return _SUCCESS_;
}
#undef NPT
#undef SPREAD


int PSLTable(struct mgpt *pmgpt)
{
    char namebuf[2*MGPT_PATH_SIZE];
    stream outstr;
    double Dpk, Dppk, f0;
    pointPSTableptr p, pn;
    int i;
    double xstoptmp, Dp0, Dpzout, input_growth;

    /* CLASS supplies GR P(k,zout). External GR files use z=0 when
       rescalePS=1, or zout when rescalePS=0. Normalize both cases as
       P_MG(k,zout) = [D_MG(k,zout)/D_GR(z_input)]^2 P_GR(k,z_input).
       In particular, never apply redshift growth twice to CLASS input. */
    xstoptmp = pmgpt->xstop;
    pmgpt->xstop = 0.;
    Dp0 = DpFunction_LCDM(0., pmgpt);
    pmgpt->xstop = xstoptmp;
    input_growth = (pmgpt->has_external_pk && pmgpt->rescalePS)
                 ? Dp0 : DpFunction_LCDM(0., pmgpt);
    Dpzout = DpFunction(0., pmgpt);
    class_test(!isfinite(input_growth) || input_growth <= 0. ||
               !isfinite(Dp0) || Dp0 <= 0. || !isfinite(Dpzout),
               pmgpt->error_message, "Invalid linear growth normalization.");
    pmgpt->Dplus = Dpzout/Dp0;

    pmgpt->kminDp = kPos(pmgpt->PSLCDMtab);
    pmgpt->Dpkmin = DpFunction(pmgpt->kminDp,pmgpt);
    pmgpt->Dppkmin = DppFunction(pmgpt->kminDp,pmgpt);
    f0 = pmgpt->Dppkmin/pmgpt->Dpkmin;
    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\n\n Dpkmin = %g\n",pmgpt->Dpkmin);

// Deallocate this array if it is not necessary anymore:
    pmgpt->PSLT = (pointPSTableptr) allocate(pmgpt->nPSTable * sizeof(pointPSTable));
    pmgpt->nPSLT = 0;
    pn = pmgpt->PSLT;
    for (p = pmgpt->PSLCDMtab; p<pmgpt->PSLCDMtab+pmgpt->nPSTable; p++) {
        kPos(pn) = kPos(p);
        Dpk = DpFunction(kPos(p),pmgpt);
        Dppk = DppFunction(kPos(p),pmgpt);
        class_test(!isfinite(Dpk) || pmgpt->integration_status == _FAILURE_,
                   pmgpt->error_message, "Power-spectrum growth integration failed.");
        PS(pn) = rsqr(Dpk/input_growth)*PS(p);
        pn++;
        pmgpt->nPSLT++;
    }

// All these vector need to be free at the end of the computation
    pmgpt->kPS = dvector(1,pmgpt->nPSLT);
    pmgpt->pPS = dvector(1,pmgpt->nPSLT);
    pmgpt->pPS2 = dvector(1,pmgpt->nPSLT);
    pmgpt->fkT = dvector(1,pmgpt->nPSLT);       // fk is fk/f0
    pmgpt->fkT2 = dvector(1,pmgpt->nPSLT);
// BEGIN:: Neutrinos model:
//    fprintf(stdout,"\nAqui voy (1)");
//    fflush(stdout);
    pmgpt->fNuT = dvector(1,pmgpt->nPSLT);       // fk is fk/f0
    pmgpt->fNuT2 = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSf = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSf2 = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSff = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSff2 = dvector(1,pmgpt->nPSLT);
//
    pmgpt->DplusT=dvector(1,pmgpt->nPSLT);
    pmgpt->DplusT2 = dvector(1,pmgpt->nPSLT);   // Not used (remove)
    pn = pmgpt->PSLT;
    i=1;
    for (pn = pmgpt->PSLT; pn<pmgpt->PSLT+pmgpt->nPSLT; pn++) {
        pmgpt->kPS[i] = kPos(pn);
        pmgpt->pPS[i] = PS(pn);
        pmgpt->fkT[i] = f_growth(kPos(pn), pmgpt);
// BEGIN:: Neutrinos model:
        pmgpt->fNuT[i] = pmgpt->fNu;
        pmgpt->pPSf[i] = PS(pn)*pmgpt->fNu;
        pmgpt->pPSff[i] = PS(pn)*rsqr(pmgpt->fNu);
//
        pmgpt->DplusT[i] = DpFunction(kPos(pn), pmgpt);
        i++;
    }
//
    spline(pmgpt->kPS,pmgpt->pPS,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPS2);
    spline(pmgpt->kPS,pmgpt->fkT,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->fkT2);
// BEGIN:: Neutrinos model:
    spline(pmgpt->kPS,pmgpt->fNuT,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->fNuT2);
    spline(pmgpt->kPS,pmgpt->pPSf,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPSf2);
    spline(pmgpt->kPS,pmgpt->pPSff,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPSff2);
//

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"PSL",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=pmgpt->nPSLT; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->pPS[i]);
        fclose(outstr);
    
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"fk",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=pmgpt->nPSLT; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->fkT[i]);
        fclose(outstr);
// BEGIN:: Neutrinos model:
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"fNu",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=pmgpt->nPSLT; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->fNuT[i]);
        fclose(outstr);
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"PSLf",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=pmgpt->nPSLT; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->pPSf[i]);
        fclose(outstr);
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"PSLff",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=pmgpt->nPSLT; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->pPSff[i]);
        fclose(outstr);
//
    }

/*
// Activate these lines once we know how to take into account pPSff part of the spectrum
// Will not be necessary, because, pPSf and pPSff are needed to compute:
// sigma2v and sigma2w. pPS are needed by sigma2psi
// BEGIN:: Neutrinos model:
    if (pmgpt->nuEffect) {
        for (i=1; i<=pmgpt->nPSLT; i++)
            pmgpt->pPS[i] = pmgpt->pPSf[i];
    }
    spline(pmgpt->kPS,pmgpt->pPS,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPS2);
//
*/

    return _SUCCESS_;
}

// BEGIN fkPT::
int PSLTableNW(struct mgpt *pmgpt)
{
    char namebuf[2*MGPT_PATH_SIZE];
    stream outstr;
    double ksmin;
    double ksmax;
    double dk;
    int Nks;
    int cutmin;
    int cutmax;
    int i;
    double *kPSNW;
    double *pPSNW;
    double *pPSNW2;
    
    double *kPSNWtmp;
    double *pPSNWtmp;
    double *pPSNWtmp2;

    double *logkpkT;
    double *logkpkTeven;
    double *logkpkTodd;

    double *mlogkpkTevencutted;
    double *logkpkTevencutted;
    double *logkpkTevencutted2;

    double *mlogkpkToddcutted;
    double *logkpkToddcutted;
    double *logkpkToddcutted2;
    
    double *preT;

    double *logkpkTsave;
    double *logkpkTsave2;
    double *logkpkTOut;
    double *logkpkTIm;
    double *logkpkTImOut;
    double PSL;
    int FSTtype;
    int FSTsizestep;
//
    int j;
    int Nksevencutted;
    int Nksoddcutted;

    double outkmin, outkmax, doutk;
    int outsize;
    double kval;
    double ki;
    double kPSNW8;
    double PNWval;
    double PNW;
    double PSLkval;
    double DeltaAppf;
    double fac1;
    real aTime;
    aTime = second();

    outkmin = 0.00001;
    outkmax = 10;
    outsize = pmgpt->nPSLT; //800;
// CLASS units are without h
    ksmin = 7.0e-5 / pmgpt->h;
    ksmax = 7.0 / pmgpt->h;
    Nks = 65536;            // 2^16
    cutmin = 120;
    cutmax = 240;

    if (Nks==1)
        dk = 0.;
    else
        dk = (ksmax - ksmin)/((double)(Nks - 1));

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> PSLTableNW: dk value: %g\n",dk);

    logkpkT = dvector(1,Nks);

    logkpkTsave = dvector(1,Nks);
    logkpkTsave2 = dvector(1,Nks);
    logkpkTeven = dvector(1,Nks/2);
    logkpkTodd = dvector(1,Nks/2);
    
    Nksevencutted = Nks/2 - (cutmax-cutmin)-4;
    Nksoddcutted = Nks/2 - (cutmax-cutmin)-1;

    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> PSTableNW : numbers discarded %d %d\n", Nksevencutted, Nksoddcutted);

    mlogkpkTevencutted = dvector(1,Nksevencutted);
    logkpkTevencutted = dvector(1,Nksevencutted);
    logkpkTevencutted2 = dvector(1,Nksevencutted);

    mlogkpkToddcutted = dvector(1,Nksoddcutted);
    logkpkToddcutted = dvector(1,Nksoddcutted);
    logkpkToddcutted2 = dvector(1,Nksoddcutted);
    
    preT = dvector(1,Nks);

    kPSNWtmp = dvector(1,Nks);
    pPSNWtmp = dvector(1,Nks);
    pPSNWtmp2 = dvector(1,Nks);

    kPSNW = dvector(1,outsize);
    pPSNW = dvector(1,outsize);
    pPSNW2 = dvector(1,outsize);
        

    for (i=1; i<=Nks; i++) {
        kval = ksmin + (double)(i-1)*dk;
        PSL = Interpolation_local(kval, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt->pPS2);
        logkpkT[i] = rlog10(kval * PSL);
        logkpkTsave[i] = logkpkT[i];
    }

    dsinft(logkpkT, Nks);
        for (j=1; j<=Nks/2; j++) {
            logkpkTeven[j] = logkpkT[2*j];
            logkpkTodd[j] = logkpkT[2*j-1];
        }

    i=1;
    for (j=2; j<=cutmin-2; j++) {
        mlogkpkTevencutted[i] = (double)j;
        logkpkTevencutted[i] = logkpkTeven[j];
        ++i;
    }
    for (j=cutmax+2; j<=Nks/2; j++) {
        mlogkpkTevencutted[i] = (double)j;
        logkpkTevencutted[i] = logkpkTeven[j];
        ++i;
    }
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> PSTableNW : even cutted %d\n", i-1);

// El primero es cero:
    i=1;
    for (j=1; j<=cutmin-1; j++) {
        mlogkpkToddcutted[j] = (double)j;
        logkpkToddcutted[j] = logkpkTodd[j];
        ++i;
    }
    for (j=cutmax+1; j<=Nks/2; j++) {
        mlogkpkToddcutted[i] = (double)j;
        logkpkToddcutted[i] = logkpkTodd[j];
        ++i;
    }
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> PSTableNW : odd cutted %d\n", i-1);

    spline(mlogkpkTevencutted,logkpkTevencutted,Nksevencutted,1.0e30,1.0e30,logkpkTevencutted2);
    spline(mlogkpkToddcutted,logkpkToddcutted,Nksoddcutted,1.0e30,1.0e30,logkpkToddcutted2);

    double yy, dyy;
    unsigned long jj;

    for (i=1; i<=Nks/2; i++) {
        if(cutmin < i && i < cutmax) {
            locate(mlogkpkTevencutted, Nksevencutted, (double)(i+1), &jj);
            polint(&mlogkpkTevencutted[jj-2],&logkpkTevencutted[jj-2],5,(double)(i+1),&yy,&dyy);
            preT[2*i] = yy;
            locate(mlogkpkToddcutted, Nksoddcutted, (double)(i), &jj);
            polint(&mlogkpkToddcutted[jj-2],&logkpkToddcutted[jj-2],5,(double)(i),&yy,&dyy);
            preT[2*i-1] = yy;
        } else{
            preT[2*i] = logkpkT[2*i];
            preT[2*i-1] = logkpkT[2*i-1];
        }
    }

    dsinft(preT, Nks);

    fac1 = (2.0/(double) Nks);
    for (i=1; i<=Nks; i++) {
        preT[i] *= fac1;
    }

    for (i=1; i<=Nks; i++) {
        kPSNWtmp[i] = ksmin + (double)(i-1)*dk;
        pPSNWtmp[i] = rpow(10.0,preT[i])/kPSNWtmp[i];
    }
    spline(kPSNWtmp,pPSNWtmp,Nks,1.0e30,1.0e30,pPSNWtmp2);

    doutk = (rlog10(outkmax) - rlog10(outkmin))/((double)(outsize - 1));

    kPSNW8 = kPSNWtmp[8];

    pmgpt->pPS_nw = dvector(1,pmgpt->nPSLT);
    pmgpt->pPS2_nw = dvector(1,pmgpt->nPSLT);
// BEGIN:: Neutrinos model:
    pmgpt->pPSf_nw = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSf2_nw = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSff_nw = dvector(1,pmgpt->nPSLT);
    pmgpt->pPSff2_nw = dvector(1,pmgpt->nPSLT);
//

    for (i=1; i<=outsize; i++) {
        ki= pmgpt->kPS[i];
        if (ki <= 0.001) {
            PSL       = Interpolation_local(kPSNW8, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt->pPS2);
            PNWval    = Interpolation_local(kPSNW8, kPSNWtmp, pPSNWtmp, Nks, pPSNWtmp2);
            PSLkval   = Interpolation_local(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt->pPS2);
            DeltaAppf = (pmgpt->kPS[i]*(PSL - PNWval) / PNWval) /kPSNW8;
            pmgpt->pPS_nw[i] = PSLkval/(DeltaAppf + 1);
        } else if (ki > 0.001 & ki< ksmax)
                pmgpt->pPS_nw[i] = Interpolation_local(ki, kPSNWtmp, pPSNWtmp, Nks, pPSNWtmp2);
            else
                pmgpt->pPS_nw[i] =
                    Interpolation_local(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt->pPS2);
    }
    
    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        sprintf(namebuf,"%s/%s%s%s",pmgpt->clptDir,"PSLNW",pmgpt->suffixModel,".dat");
        outstr = stropen(namebuf,"w!");
        for (i=1; i<=outsize; i++)
            fprintf(outstr,"%e %e\n", pmgpt->kPS[i],pmgpt->pPS_nw[i]);
        fclose(outstr);
    }

// BEGIN:: Neutrinos model:
    for (i=1; i<=outsize; i++) {
        pmgpt->pPSf_nw[i] = pmgpt->pPS_nw[i]*pmgpt->fNuT[i];
        pmgpt->pPSff_nw[i] = pmgpt->pPS_nw[i]*rsqr(pmgpt->fNuT[i]);
    }
    spline(pmgpt->kPS,pmgpt->pPSf_nw,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPSf2_nw);
    spline(pmgpt->kPS,pmgpt->pPSff_nw,pmgpt->nPSLT,1.0e30,1.0e30,pmgpt->pPSff2_nw);
//
// THERE MUST BE LINES LIKE THESE TWO ABOVE BUT FOR pPS_nw, and these vector must be freed in mgpt.c!!!
//

    free_dvector(pPSNW2,1,outsize);
    free_dvector(pPSNW ,1,outsize);
    free_dvector(kPSNW ,1,outsize);

    free_dvector(pPSNWtmp2,1,Nks);
    free_dvector(pPSNWtmp,1,Nks);
    free_dvector(kPSNWtmp,1,Nks);

    free_dvector(preT,1,Nks);

    free_dvector(logkpkToddcutted2,1,Nksoddcutted);
    free_dvector(logkpkToddcutted,1,Nksoddcutted);
    free_dvector(mlogkpkToddcutted,1,Nksoddcutted);

    free_dvector(logkpkTevencutted2,1,Nksevencutted);
    free_dvector(logkpkTevencutted,1,Nksevencutted);
    free_dvector(mlogkpkTevencutted,1,Nksevencutted);

    free_dvector(logkpkTodd,1,Nks/2);
    free_dvector(logkpkTeven,1,Nks/2);
    free_dvector(logkpkTsave2,1,Nks);
    free_dvector(logkpkTsave,1,Nks);

    free_dvector(logkpkT,1,Nks);

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog," -> PSLTableNW CPU time %g...\n",second()-aTime);

    return _SUCCESS_;
}
// END fkPT::

real Interpolation_local(real k, double kPS[], double pPS[], int nPS, double pPS2[])
{
    real psftmp;
    
//    if ( k < kPS[1] || k > kPS[nPS] )
//        fprintf(stdout,
//    "\n\nInterpolation_nr_local: warning! :: k is out of range... %g %g %g\n",k, kPS[1], kPS[nPS]);

    splint(kPS,pPS,pPS2,nPS,k,&psftmp);

    return (psftmp);
}

int GaussLegendrePoints(struct mgpt *pmgpt)
{
    double dx,ss,xval;
    real x1=-1.0, x2=1.0;
    
    int i;
    double xx=0.0;
    
    pmgpt->pGL = (global_GL_ptr) allocate(sizeof(global_GL));

    nGL(pmgpt->pGL) = pmgpt->ngausslegpoints;
    xGL(pmgpt->pGL)=dvector(1,pmgpt->ngausslegpoints);
    wGL(pmgpt->pGL)=dvector(1,pmgpt->ngausslegpoints);
    x1GL(pmgpt->pGL) = -1.0;
    x2GL(pmgpt->pGL) = 1.0;

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nComputation of GLs...\n");
    gauleg(x1GL(pmgpt->pGL),x2GL(pmgpt->pGL),xGL(pmgpt->pGL),wGL(pmgpt->pGL),nGL(pmgpt->pGL));

    if (pmgpt->nonlinear_mgpt_log_verbose > 0)
        fprintf(pmgpt->outlog,"\nEnd of Gauss-Legendre computing (StartRun)\n");

    return _SUCCESS_;
}

real psInterpolation_nr(real k, double kPS[], double pPS[], int nPS, struct mgpt *pmgpt)
{
    real psftmp;

    splint(kPS,pPS,pmgpt->pPS2,nPS,k,&psftmp);
    
    return (psftmp);
}


// BLOCK OF MEMORY ALLOCATION
int startrun_alloc(struct mgpt *pmgpt)
{
// BEGIN BLOCK OF PXD FUNCTIONS
    pmgpt->kfunctionsRowN = 19;
    class_alloc(pmgpt->kfunctionsRow,pmgpt->kfunctionsRowN*sizeof(double),pmgpt->error_message);
    pmgpt->rsdfunctionsRowN = 4;
    class_alloc(pmgpt->rsdfunctionsRow,pmgpt->rsdfunctionsRowN*sizeof(double),pmgpt->error_message);
// END BLOCK OF PXD FUNCTIONS

    pmgpt->nQsRsTable = pmgpt->Nk;
    pmgpt->PQsRstab = (pointQsRsTableptr) allocate(pmgpt->nQsRsTable * sizeof(pointQsRsTable));
//
    pmgpt->kTab = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q1T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q1T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q2T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q2T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q3T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q3T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q5T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q5T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q7T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q7T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q8T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q8T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q9T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q9T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q11T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q11T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q12T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q12T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q13T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->Q13T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->QIT = dvector(1,pmgpt->nQsRsTable);
    pmgpt->QIT2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R1T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R1T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R2T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R2T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R1plus2T = dvector(1,pmgpt->nQsRsTable);
    pmgpt->R1plus2T2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->RIT = dvector(1,pmgpt->nQsRsTable);
    pmgpt->RIT2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->PSLMGT = dvector(1,pmgpt->nQsRsTable);
    pmgpt->PSLMGT2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->DpkT = dvector(1,pmgpt->nQsRsTable);
    pmgpt->DpkT2 = dvector(1,pmgpt->nQsRsTable);
    pmgpt->DppkT = dvector(1,pmgpt->nQsRsTable);
    pmgpt->DppkT2 = dvector(1,pmgpt->nQsRsTable);
//

    pmgpt->nqfunctionsTable = 1200;     // Should be moved to mgpt_class_input.h
                                        // or set to parameter accodordingly
    pmgpt->Pqfunctab = (pointqfunctionsTableptr) allocate(pmgpt->nqfunctionsTable * sizeof(pointqfunctionsTable));

    pmgpt->nclptTab = pmgpt->Nr;
    pmgpt->clptcorrTab = (clptcorrfuncTab_ptr) allocate(pmgpt->nclptTab * sizeof(clptcorrfuncTab));

    pmgpt->nsptpsTab = pmgpt->nQsRsTable;
    pmgpt->sptpsTab = (sptpsfuncTab_ptr) allocate(pmgpt->nsptpsTab * sizeof(sptpsfuncTab));

// BEGIN BLOCK OF PXD FUNCTIONS
    pmgpt->sptpsfunctionsRowN = 10;
    class_alloc(pmgpt->sptpsfunctionsRow,pmgpt->sptpsfunctionsRowN*sizeof(double),pmgpt->error_message);

// Alloc qFunctions:
    pmgpt->qfunctionsRowN = 16;
    class_alloc(pmgpt->qfunctionsRow,pmgpt->qfunctionsRowN*sizeof(double),pmgpt->error_message);
// END BLOCK OF PXD FUNCTIONS

    pmgpt->qTab = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->XLT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->XLT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->YLT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->YLT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->XloopT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->XloopT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->YloopT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->YloopT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->VT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->VT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->TT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->TT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->X10T = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->X10T2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->Y10T = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->Y10T2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->ULT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->ULT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->UloopT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->UloopT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->U11T = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->U11T2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->U20T = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->U20T2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->xiLT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->xiLT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->LapxiT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->LapxiT2 = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->nabla4xiT = dvector(1,pmgpt->nqfunctionsTable);
    pmgpt->nabla4xiT2 = dvector(1,pmgpt->nqfunctionsTable);

// GSM:: BEGIN
    if (pmgpt->has_gsm_type == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Allocating GSM memory arrays...\n");
    pmgpt->kArrays.kT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Q1T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Q2T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Q3T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Q5T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Q8T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.Qs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.R1T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.R2T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArrays.pklT  = malloc( pmgpt->Nk * sizeof(real));

    pmgpt->kArraysd.kT  = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Q1T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Q2T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Q3T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Q5T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Q8T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.Qs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.R1T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.R2T   = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kArraysd.pklT  = malloc( pmgpt->Nk * sizeof(real));

    pmgpt->qArrays.qTab = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.XLT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.YLT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.XloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.YloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.preVT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.TT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.X10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.Y10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.ULT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.UloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.U11T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.U20T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.dotVaT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.ddotVaT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.dotVbT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.V10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.iBessel0T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.iBessel2T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.iBessel4T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArrays.nabla2xiT = malloc( pmgpt->Nq * sizeof(real));

    pmgpt->qArraysd.qTab = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.XLT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.YLT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.XloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.YloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.preVT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.TT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.X10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.Y10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.ULT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.UloopT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.U11T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.U20T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.dotVaT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.ddotVaT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.dotVbT = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.V10T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.iBessel0T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.iBessel2T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.iBessel4T = malloc( pmgpt->Nq * sizeof(real));
    pmgpt->qArraysd.nabla2xiT = malloc( pmgpt->Nq * sizeof(real));
    
    pmgpt->rArrays.rTab= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_02T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_11T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_eftT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_002T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_101T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_011T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_LT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_zaT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_AT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.xi_WT= malloc(pmgpt->Nr * sizeof(real) );

    pmgpt->rArrays.v_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_11T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_101T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.v_eftT= malloc(pmgpt->Nr * sizeof(real) );

    pmgpt->rArrays.spar_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.spar_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.spar_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.spar_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.spar_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.sperp_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.sperp_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.sperp_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.sperp_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArrays.sperp_001T= malloc(pmgpt->Nr * sizeof(real) );
        
    pmgpt->rArraysd.rTab= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_02T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_11T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_eftT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_002T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_101T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_011T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_LT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_zaT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_AT= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.xi_WT= malloc(pmgpt->Nr * sizeof(real) );

    pmgpt->rArraysd.v_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_11T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_101T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.v_eftT= malloc(pmgpt->Nr * sizeof(real) );

    pmgpt->rArraysd.spar_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.spar_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.spar_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.spar_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.spar_001T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.sperp_00T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.sperp_10T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.sperp_20T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.sperp_01T= malloc(pmgpt->Nr * sizeof(real) );
    pmgpt->rArraysd.sperp_001T= malloc(pmgpt->Nr * sizeof(real) );
    }
// GSM:: END
//

// fkPT:: BEGIN
    if (pmgpt->has_fkPT_type == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Allocating fkPT memory arrays...\n");
    pmgpt->kFArrays.kT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.P22ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.P22duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.P22uuT = malloc( pmgpt->Nk * sizeof(real));
// A
    pmgpt->kFArrays.I1udd1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I2uud1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I2uud2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I3uuu2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I3uuu3AT = malloc( pmgpt->Nk * sizeof(real));
//  B plus C
    pmgpt->kFArrays.I2uudd1BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I2uudd2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I3uuud2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I3uuud3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I4uuuu2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I4uuuu3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.I4uuuu4BpCT = malloc( pmgpt->Nk * sizeof(real));
//  Bias
    pmgpt->kFArrays.Pb1b2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Pb1bs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Pb22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Pb2s2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Ps22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Pb2thetaT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.Pbs2thetaT = malloc( pmgpt->Nk * sizeof(real));
//
    pmgpt->kFArrays.P13ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.P13duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.P13uuT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.sigma32PSLT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.pklT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays.fkT = malloc( pmgpt->Nk * sizeof(real));

// DD::
    pmgpt->kFArraysd.kT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.P22ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.P22duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.P22uuT = malloc( pmgpt->Nk * sizeof(real));
// A
    pmgpt->kFArraysd.I1udd1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I2uud1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I2uud2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I3uuu2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I3uuu3AT = malloc( pmgpt->Nk * sizeof(real));
//  B plus C
    pmgpt->kFArraysd.I2uudd1BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I2uudd2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I3uuud2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I3uuud3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I4uuuu2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I4uuuu3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.I4uuuu4BpCT = malloc( pmgpt->Nk * sizeof(real));
//  Bias
    pmgpt->kFArraysd.Pb1b2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Pb1bs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Pb22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Pb2s2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Ps22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Pb2thetaT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.Pbs2thetaT = malloc( pmgpt->Nk * sizeof(real));
//
    pmgpt->kFArraysd.P13ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.P13duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.P13uuT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.sigma32PSLT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.pklT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd.fkT = malloc( pmgpt->Nk * sizeof(real));

// NW::
    pmgpt->kFArrays_nw.kT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.P22ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.P22duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.P22uuT = malloc( pmgpt->Nk * sizeof(real));
// A
    pmgpt->kFArrays_nw.I1udd1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I2uud1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I2uud2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I3uuu2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I3uuu3AT = malloc( pmgpt->Nk * sizeof(real));
//  B plus C
    pmgpt->kFArrays_nw.I2uudd1BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I2uudd2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I3uuud2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I3uuud3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I4uuuu2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I4uuuu3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.I4uuuu4BpCT = malloc( pmgpt->Nk * sizeof(real));
//  Bias
    pmgpt->kFArrays_nw.Pb1b2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Pb1bs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Pb22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Pb2s2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Ps22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Pb2thetaT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.Pbs2thetaT = malloc( pmgpt->Nk * sizeof(real));
//
    pmgpt->kFArrays_nw.P13ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.P13duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.P13uuT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.sigma32PSLT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.pklT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArrays_nw.fkT = malloc( pmgpt->Nk * sizeof(real));

// DD::
    pmgpt->kFArraysd_nw.kT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.P22ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.P22duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.P22uuT = malloc( pmgpt->Nk * sizeof(real));
// A
    pmgpt->kFArraysd_nw.I1udd1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I2uud1AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I2uud2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I3uuu2AT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I3uuu3AT = malloc( pmgpt->Nk * sizeof(real));
//  B plus C
    pmgpt->kFArraysd_nw.I2uudd1BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I2uudd2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I3uuud2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I3uuud3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I4uuuu2BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I4uuuu3BpCT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.I4uuuu4BpCT = malloc( pmgpt->Nk * sizeof(real));
//  Bias
    pmgpt->kFArraysd_nw.Pb1b2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Pb1bs2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Pb22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Pb2s2T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Ps22T = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Pb2thetaT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.Pbs2thetaT = malloc( pmgpt->Nk * sizeof(real));
//
    pmgpt->kFArraysd_nw.P13ddT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.P13duT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.P13uuT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.sigma32PSLT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.pklT = malloc( pmgpt->Nk * sizeof(real));
    pmgpt->kFArraysd_nw.fkT = malloc( pmgpt->Nk * sizeof(real));

// rsd
    pmgpt->rsd_kfPT.kT = malloc( pmgpt->Nk * sizeof(real));
        pmgpt->rsd_kfPT.P0T = malloc( pmgpt->Nk * sizeof(real));
        pmgpt->rsd_kfPT.P2T = malloc( pmgpt->Nk * sizeof(real));
        pmgpt->rsd_kfPT.P4T = malloc( pmgpt->Nk * sizeof(real));

        pmgpt->rsd_kfPT.P0T2 = malloc( pmgpt->Nk * sizeof(real));
        pmgpt->rsd_kfPT.P2T2 = malloc( pmgpt->Nk * sizeof(real));
        pmgpt->rsd_kfPT.P4T2 = malloc( pmgpt->Nk * sizeof(real));
    }
// fkPT:: END

    return _SUCCESS_;
}


/* Extract one spectrum at the MGPT epoch. CLASS owns the independent
   list of output redshifts; it must not overwrite this buffer in a loop. */
int output_pk_mgpt(struct background *pba,
                   struct perturbations *ppt,
                   struct fourier *psp,
                   double z,
                   double *pk_l)
{
    /* The Fourier module owns the total-matter spectrum in physical units.
       MGPT converts k and P to h units once, when constructing its input table. */
    class_test(!isfinite(z) || z < 0. || z > ppt->z_max_pk,
               psp->error_message, "MGPT redshift z=%g is outside [0, %g].",
               z, ppt->z_max_pk);
    return fourier_pk_at_z(pba, psp, linear, pk_linear, z,
                           psp->index_pk_m, pk_l, NULL);
}
