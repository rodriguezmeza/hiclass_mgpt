/*==============================================================================
 MODULE: mgpt.c				[class_mgpt]
 Main module called by class
 Mario A. Rodriguez-Meza (marioalberto.rodriguez@inin.gob.mx)
 in colaboration with Alejandro Aviles
==============================================================================*/
// MGPT::
//#include <complex.h>
//
#include <stdio.h>
#include "mgpt.h"

#include "mgpt_kfunctions_gsm.h"
#include "mgpt_kfunctions_fkPT.h"
// B: MAR:: 2023-sep-23 --
#include "mgpt_kfunctions_fkPT_omp.h"
//E

#define EPSQFAC    1.0

int loopQsRs(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt);
int loopQsRs_LCDM(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt);
int loopQsRs_EDSKERNELS(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt);
int loopQsRs_MG(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt);
int loopQsRs_USER(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt);

int funcQsRs_LCDM(double k, struct mgpt *pmgpt);
int funcQsRs_EDSKERNELS(double k, struct mgpt *pmgpt);
int funcQsRs_MG(double k, struct mgpt *pmgpt);
int funcQsRs_USER(double k, struct mgpt *pmgpt);

int mgpt_init(struct precision *ppr,
              struct background *pba,
              struct thermodynamics *pth,
              struct perturbations *ppt,
              struct primordial *ppm,
              struct mgpt *pmgpt,
              struct fourier * psp,
              struct output * pop
              ) {

    if (pmgpt->has_mgpt == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf("Computing nonlinear mgpt\n");
        pmgpt->integration_status = _SUCCESS_;
        pmgpt->error_message[0] = '\0';
        pmgpt->cpuinit = second();
        class_test(pba->has_smg || pba->has_fld || pba->has_scf || pba->Omega0_k != 0.,
                   pmgpt->error_message,
                   "MGPT kernels require the implemented flat matter+Lambda background; "
                   "use non_linear_mgpt=none for other hi_class backgrounds.");
        class_test(!ppt->has_pk_matter && strnull(pmgpt->fnamePS), pmgpt->error_message,
                   "MGPT requires a linear matter power spectrum (output=mPk).");

        class_call(StartRun(ppr,pba,pth,ppt,ppm,pmgpt,psp,pop), pmgpt->error_message, pmgpt->error_message);

        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(stdout," -> Model: %d %s\n", pmgpt->model_int_flag, pmgpt->mgmodel);
            fprintf(stdout," -> fR0: %g\n", pmgpt->fR0);
            fprintf(stdout," -> has_clpt, has_sptps: %d %d\n", pmgpt->has_mgpt_clpt, pmgpt->has_mgpt_biasterms);
        }

        if (pmgpt->model_int_flag == SYMMETRONFULL)
            class_call(mgpt_symmetron_prepare(pmgpt), pmgpt->error_message, pmgpt->error_message);

        if (MainLoop(pmgpt) == _FAILURE_) {
            /* StartRun has completed every host allocation. In particular,
               failed GSM pair densities must not leak a run in Python. */
            EndRun(pmgpt);
            mgpt_free(pmgpt);
            pmgpt->karrayTable = NULL;
            pmgpt->has_mgpt = _FALSE_;
            return _FAILURE_;
        }
        class_call(EndRun(pmgpt), pmgpt->error_message, pmgpt->error_message);
    } else
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf("Nonlinear mgpt skipped.\n");
    
    return _SUCCESS_;
}

int MainLoop(struct mgpt *pmgpt)
{
    if (pmgpt->has_gsm_type)
        return mgpt_clpt_compute(pmgpt);

    class_call(computingQRs(pmgpt), pmgpt->error_message, pmgpt->error_message);

// FFTLOG test::
#include "./fftlog/mgpt_fftlog.h"
#if USING_FFTLOG
    class_call(test_fftlog(pmgpt), pmgpt->error_message, pmgpt->error_message);
#endif
//

    if (pmgpt->has_mgpt_type == _TRUE_) {
        if (pmgpt->has_mgpt_biasterms == _TRUE_)
            class_call(biasterms_processing(pmgpt), pmgpt->error_message, pmgpt->error_message);
        if (pmgpt->has_mgpt_clpt == _TRUE_) {
            class_call(qfunctions_processing(pmgpt), pmgpt->error_message, pmgpt->error_message);
            class_call(CLPT_correlation_processing(pmgpt), pmgpt->error_message, pmgpt->error_message);
        }
    }

    if (pmgpt->has_fkPT_type == _TRUE_) {
        if (pmgpt->has_mgpt_fkPT_rsd == _TRUE_) {
            class_call(compute_rsdmultipoles(pmgpt), pmgpt->error_message, pmgpt->error_message);
        }
    }

    if (pmgpt->clpt)
        class_call(mgpt_clpt_compute(pmgpt), pmgpt->error_message, pmgpt->error_message);
    return _SUCCESS_;
}

//
// UNIFICAR kernels names
//
#define FMTQRDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e %e %e %e %e %e\n"

#define KMIN    0.00001
#define KMINGSM    1.0e-20
#define FR0LCDM    1.0e-50
int computingQRs(struct mgpt *pmgpt)
{
    stream outstrQsRs = NULL;
    real dk;
    real bTime;
    global_D2v2_ptr ptmp;
    global_D3v2_ptr ptmpR1;
    real fR0save;

    bTime = second();
    const int selected_model = pmgpt->model_int_flag;
    if (selected_model == SYMMETRON || selected_model == SYMMETRONFULL)
        pmgpt->model_int_flag = LCDM; /* common large-scale coefficients */

// B: MAR:: 2022-oct-10 --
    if (pmgpt->has_mgpt_type == _TRUE_) {
        switch (pmgpt->kernels_int_flag){
            case EDSKERNELS:
                pmgpt->KA_EDSKERNELS = 1.0;
                pmgpt->KB_EDSKERNELS = pmgpt->KA_EDSKERNELS;
                pmgpt->KR1_EDSKERNELS = 1.0;
                if (pmgpt->nonlinear_mgpt_verbose > 0)
                    printf(" -> KA_EDSKERNELS, KB_EDSKERNELS: %g %g %g\n",
                           pmgpt->KA_EDSKERNELS, pmgpt->KB_EDSKERNELS, pmgpt->KR1_EDSKERNELS);
                break;
            case LCDMKERNELS:
                ptmp = DsSecondOrder_func(KMIN, KMIN, KMIN, pmgpt);
                pmgpt->KA_LCDM = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
                pmgpt->KB_LCDM = pmgpt->KA_LCDM;
                fR0save=pmgpt->fR0;
                pmgpt->fR0 = FR0LCDM;
                ptmpR1 = DsThirdOrder_func(KMIN, KMIN, KMIN, pmgpt);
                pmgpt->KR1_LCDM = (21.0/5.0)*D3symmD3(ptmpR1)
                                /( DpkD3(ptmpR1)*DppD3(ptmpR1)*DppD3(ptmpR1) );
    //
                if (pmgpt->nonlinear_mgpt_verbose > 0)
                    printf(" -> KA_LCDM, KB_LCDM: %g %g %g\n",pmgpt->KA_LCDM, pmgpt->KB_LCDM, pmgpt->KR1_LCDM);
                pmgpt->fR0 = fR0save;
                free(ptmpR1);
                free(ptmp);
                break;
        }
    }

    if (pmgpt->has_gsm_type == _TRUE_) {
        ptmp = DsSecondOrder_func(KMINGSM, KMINGSM, KMINGSM, pmgpt);
        pmgpt->KA_LCDM = DA2D2(ptmp) / ( (3.0/7.0) * Dpk1D2(ptmp) * Dpk2D2(ptmp) );
        pmgpt->KB_LCDM = pmgpt->KA_LCDM;
//
        ptmpR1 = DsThirdOrder_func(0.0000001, KMINGSM, KMINGSM, pmgpt);
        pmgpt->KR1_LCDM = (21.0/5.0)*D3symmD3(ptmpR1)
        /( DpkD3(ptmpR1)*DppD3(ptmpR1)*DppD3(ptmpR1) );
        free(ptmpR1);
        free(ptmp);
    }

// fkPT::
// Rename KA_LCDM -> KA_KERNEL, etc
    if (pmgpt->has_fkPT_type == _TRUE_) {
        switch (pmgpt->kernels_int_flag){
            case EDSKERNELS:
                pmgpt->KA_LCDM = 1.0;
                pmgpt->KB_LCDM = pmgpt->KA_LCDM;
                pmgpt->KR1_LCDM = 1.0;

// AA:: julio
                pmgpt->f0 = f_growth_LCDM(pmgpt);
                sigma_constants(pmgpt);
//
                if (pmgpt->nonlinear_mgpt_verbose > 0) {
                    printf(" -> sigma quadratures from kmin = %g to kmax = %g\n",
                           pmgpt->kPS[1],pmgpt->kPS[pmgpt->nPSLT]);
                    printf(" -> A_LCDM=%g,  KR1_LCDM = %g,  f0 = %g\n",
                           pmgpt->KA_LCDM, pmgpt->KR1_LCDM, pmgpt->f0);
                    printf(" -> s2psi = %g,   s2v = %g,   Sigma2 = %g,   deltaSigma2 = %g\n",
                           pmgpt->sigma2L, pmgpt->sigma2v, pmgpt->Sigma2, pmgpt->deltaSigma2);
                    printf(" -> k-functions:");
                    printf(" Nk=%d values from kmin=%g to kmax=%g\n",
                           pmgpt->Nk, pmgpt->kmin, pmgpt->kmax);
                }
                break;
            case LCDMKERNELS:
                pmgpt->f0 = f_growth_LCDM(pmgpt);

                ptmp = DsSecondOrder_func(KMINGSM, KMINGSM, KMINGSM, pmgpt);
                pmgpt->KA_LCDM = DA2D2(ptmp) / ( (3.0/7.0) * Dpk1D2(ptmp) * Dpk2D2(ptmp) );
                pmgpt->KAp_LCDM = DA2primeD2(ptmp)
                            / ( (3.0/7.0) * Dpk1D2(ptmp) * Dpk2D2(ptmp) ) -
                           2.0 * DA2D2(ptmp)
                            / ( (3.0/7.0) * Dpk1D2(ptmp) * Dpk2D2(ptmp) )* pmgpt->f0; //Modificacion-LCDMfk
                pmgpt->KB_LCDM = pmgpt->KA_LCDM;
//
                ptmpR1 = DsThirdOrder_func(0.0000001, KMINGSM, KMINGSM, pmgpt);
                pmgpt->KR1_LCDM = (21.0/5.0)*D3symmD3(ptmpR1)
                    /( DpkD3(ptmpR1)*DppD3(ptmpR1)*DppD3(ptmpR1) );
                pmgpt->KR1p_LCDM = (21.0/5.0)*D3symmprimeD3(ptmpR1)
                    /( DpkD3(ptmpR1)*DppD3(ptmpR1)*DppD3(ptmpR1) )/(3.*pmgpt->f0);   //Modificacion-LCDMfk

//                if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
//                        printf("\n\n DpkD3, DppD3 = %g %g\n\n",DpkD3(ptmpR1), DppD3(ptmpR1));
//                }

//                pmgpt->f0 = f_growth_LCDM(pmgpt);
                free(ptmpR1);
                free(ptmp);
                class_call(sigma_constants(pmgpt), pmgpt->error_message, pmgpt->error_message);
                if (pmgpt->nonlinear_mgpt_verbose > 0) {
                    printf(" -> sigma quadratures from kmin = %g to kmax = %g\n",
                           pmgpt->kPS[1],pmgpt->kPS[pmgpt->nPSLT]);
                    printf(" -> A_LCDM=%g, Ap_LCDM=%g, KR1_LCDM = %g, KR1p_LCDM = %g,  f0 = %g\n",
                           pmgpt->KA_LCDM, pmgpt->KAp_LCDM, pmgpt->KR1_LCDM, pmgpt->KR1p_LCDM, pmgpt->f0);
                    printf(" -> s2psi = %g,   s2v = %g,   Sigma2 = %g,   deltaSigma2 = %g\n",
                           pmgpt->sigma2L, pmgpt->sigma2v, pmgpt->Sigma2, pmgpt->deltaSigma2);
                    printf(" -> k-functions:");
                    printf(" Nk=%d values from kmin=%g to kmax=%g\n",
                           pmgpt->Nk, pmgpt->kmin, pmgpt->kmax);
                }
                break;
        }
    }
//

    pmgpt->model_int_flag = selected_model;
    class_test(pmgpt->integration_status == _FAILURE_, pmgpt->error_message,
               "Kernel growth integration failed.");

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        outstrQsRs = stropen(pmgpt->fpfnamekfun,"w!");
        fprintf(outstrQsRs,"%1s%5s%12s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%13s%13s",
            "#","1:k","2:Q1","3:Q2","4:Q3",
            "5:Q5","6:Q7","7:Q8","8:Q9",
            "9:Q11","10:Q12","11:Q13","12:QI",
            "13:R1","14:R2","15:R1p2","16:RI","17:Dpk","18:PSLMG","19:fk/f0\n");
    }

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> Testing Nk values from kmin to kmax of the power spectrum: %d %g %g\n",
                pmgpt->Nk, pmgpt->kmin, pmgpt->kmax);
    }

    if (pmgpt->has_klogspaced == _TRUE_){
        if (pmgpt->Nk==1)
            dk = 0.;
        else
            dk = (rlog10(pmgpt->kmax/pmgpt->kmin))/((real)(pmgpt->Nk - 1));
    } else {
        if (pmgpt->Nk==1)
            dk = 0.;
        else
            dk = (pmgpt->kmax - pmgpt->kmin)/((real)(pmgpt->Nk - 1));
    }
//
    class_call(loopQsRs(outstrQsRs, 1, pmgpt->Nk, dk, pmgpt), pmgpt->error_message, pmgpt->error_message);
    class_test(pmgpt->integration_status == _FAILURE_, pmgpt->error_message,
               "SymmetronFull loop-kernel integration failed.");
//
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        fclose(outstrQsRs);

    if (pmgpt->has_mgpt_type)
        class_call(set_interpolation_QsRsTable(pmgpt), pmgpt->error_message, pmgpt->error_message);
//
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> Total time to compute all k functions: %g sec.\n",second()-bTime);

    return _SUCCESS_;
}
#undef KMIN
#undef KMINGSM
#undef FR0LCDM

int loopQsRs(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt)
{
    global_QRs qrs;
    pointQsRsTableptr p;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real aTime;
    real kval;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

// B: MAR:: 2022-oct-10 --
//    if (pmgpt->nonlinear_mgpt_verbose > 0)
//        printf(" -> Computing model (%d)\n",pmgpt->model_int_flag);
    if (pmgpt->has_mgpt_type == _TRUE_) {
    switch (pmgpt->model_int_flag){
        case EDSKERNELS:                // REMOVE THIS CASE IN THE FUTURE
            if (pmgpt->nonlinear_mgpt_verbose > 0)
                printf(" -> Computing EDSKERNELS model (%d)\n",pmgpt->model_int_flag);
            loopQsRs_EDSKERNELS(outstr, imin, imax, dk, pmgpt);
            break;
        case LCDM:
            if (pmgpt->nonlinear_mgpt_verbose > 0)
                printf(" -> Computing LCDM model (%d)\n",pmgpt->model_int_flag);
            loopQsRs_LCDM(outstr, imin, imax, dk, pmgpt);
            break;
        case HS:
            loopQsRs_MG(outstr, imin, imax, dk, pmgpt);
            break;
        case DGP:
            loopQsRs_MG(outstr, imin, imax, dk, pmgpt);
            break;
        case USERMODEL:
            loopQsRs_USER(outstr, imin, imax, dk, pmgpt);
            break;
    }
    }

    if (pmgpt->has_gsm_type == _TRUE_) {
        loopQsRs_GSM(outstr, imin, imax, dk, pmgpt);
    }

// B: MAR:: 2022-oct-10 --
    if (pmgpt->has_fkPT_type == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Computing model (%d) with fkPT with kernels (%d)\n",
                   pmgpt->model_int_flag, pmgpt->kernels_int_flag);
        loopQsRs_fkPT(outstr, imin, imax, dk, pmgpt);
    }

    return _SUCCESS_;
}

int loopQsRs_LCDM(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt)
{
    global_QRs qrs;
    pointQsRsTableptr p;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real aTime;
    real kval;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

        p=pmgpt->PQsRstab+imin-1;
    for (i=imin; i<=imax; i++) {
        aTime = second();
        kval = rlog10(pmgpt->kmin) + dk*((real)(i - 1));
        ki = rpow(10.0,kval);
        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            fprintf(stdout,"i: %d :: ki: %e :: ",i,ki);
            fflush(stdout);
        }
        qrs = QsRs_functions_driver_LCDM(pmgpt->xstop, ki, pmgpt);

        Q1 = qrs.Q1;
        Q2 = qrs.Q2;
        Q3 = qrs.Q3;
        Q8 = qrs.Q8;
        Q9 = qrs.Q9;
        Q13 = qrs.Q13;
        QI = qrs.QI;
        Q5 = qrs.Q5;
        Q7 = qrs.Q7;
        Q11 = qrs.Q11;
        Q12 = qrs.Q12;
        RI = qrs.RI;
        R1p2 = qrs.R1p2;
        R1 = qrs.RI;
        R2 = qrs.R2;
        
        Dpk = DpFunction_LCDM(ki,pmgpt);
        Dppk = DppFunction_LCDM(ki,pmgpt);
        PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

        kQsRs(p) = ki;
        Q1QsRs(p) = Q1;
        Q2QsRs(p) = Q2;
        Q3QsRs(p) = Q3;
        Q5QsRs(p) = Q5;
        Q7QsRs(p) = Q7;
        Q8QsRs(p) = Q8;
        Q9QsRs(p) = Q9;
        Q11QsRs(p) = Q11;
        Q12QsRs(p) = Q12;
        Q13QsRs(p) = Q13;
        QIQsRs(p) = QI;
        R1QsRs(p) = R1;
        R2QsRs(p) = R2;
        R1plus2QsRs(p) = R1p2;
        RIQsRs(p) = RI;
        DpkQsRs(p) = Dpk;
        PSMGLQsRs(p) = PSLMG;
        DppkQsRs(p) = Dppk;

        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
            fprintf(stdout,"time = %f\n", (second()-aTime));

        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(outstr,FMTQRDAT,
                ki, Q1, Q2, Q3,
                Q5, Q7, Q8, Q9,
                Q11, Q12, Q13, QI,
                R1, R2, R1p2, RI,
                Dpk, PSLMG, Dppk
                );

            fflush(outstr);
            fflush(stdout);
        }
        p++;
    }

    return _SUCCESS_;
}

int loopQsRs_EDSKERNELS(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt)
{
    global_QRs qrs;
    pointQsRsTableptr p;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real aTime;
    real kval;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

        p=pmgpt->PQsRstab+imin-1;
    for (i=imin; i<=imax; i++) {
        aTime = second();
        kval = rlog10(pmgpt->kmin) + dk*((real)(i - 1));
        ki = rpow(10.0,kval);
        if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
            fprintf(stdout,"i: %d :: ki: %e :: ",i,ki);
            fflush(stdout);
        }
        qrs = QsRs_functions_driver_EDSKERNELS(pmgpt->xstop, ki, pmgpt);

        Q1 = qrs.Q1;
        Q2 = qrs.Q2;
        Q3 = qrs.Q3;
        Q8 = qrs.Q8;
        Q9 = qrs.Q9;
        Q13 = qrs.Q13;
        QI = qrs.QI;
        Q5 = qrs.Q5;
        Q7 = qrs.Q7;
        Q11 = qrs.Q11;
        Q12 = qrs.Q12;
        RI = qrs.RI;
        R1p2 = qrs.R1p2;
        R1 = qrs.RI;
        R2 = qrs.R2;
        
        Dpk = DpFunction_EDSKERNELS(ki,pmgpt);
        Dppk = DppFunction_EDSKERNELS(ki,pmgpt);
        PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

        kQsRs(p) = ki;
        Q1QsRs(p) = Q1;
        Q2QsRs(p) = Q2;
        Q3QsRs(p) = Q3;
        Q5QsRs(p) = Q5;
        Q7QsRs(p) = Q7;
        Q8QsRs(p) = Q8;
        Q9QsRs(p) = Q9;
        Q11QsRs(p) = Q11;
        Q12QsRs(p) = Q12;
        Q13QsRs(p) = Q13;
        QIQsRs(p) = QI;
        R1QsRs(p) = R1;
        R2QsRs(p) = R2;
        R1plus2QsRs(p) = R1p2;
        RIQsRs(p) = RI;
        DpkQsRs(p) = Dpk;
        PSMGLQsRs(p) = PSLMG;
        DppkQsRs(p) = Dppk;

        if (pmgpt->nonlinear_mgpt_log_verbose > 0)
            fprintf(stdout,"time = %f\n", (second()-aTime));

        if (pmgpt->nonlinear_mgpt_verbose > 0) {
            fprintf(outstr,FMTQRDAT,
                ki, Q1, Q2, Q3,
                Q5, Q7, Q8, Q9,
                Q11, Q12, Q13, QI,
                R1, R2, R1p2, RI,
                Dpk, PSLMG, Dppk
                );

            fflush(outstr);
            fflush(stdout);
        }
        p++;
    }

    return _SUCCESS_;
}

int loopQsRs_MG(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt)
{
    global_QRs qrs;
    pointQsRsTableptr p;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real aTime;
    real kval;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

        p=pmgpt->PQsRstab+imin-1;
        for (i=imin; i<=imax; i++) {
            aTime = second();
            kval = rlog10(pmgpt->kmin) + dk*((real)(i - 1));
            ki = rpow(10.0,kval);
            if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
                fprintf(stdout,"i: %d :: ki: %e :: ",i,ki);
                fflush(stdout);
            }
            qrs = QsRs_functions_driver(pmgpt->xstop, ki, pmgpt);
            
            Q1 = qrs.Q1;
            Q2 = qrs.Q2;
            Q3 = qrs.Q3;
            Q8 = qrs.Q8;
            Q9 = qrs.Q9;
            Q13 = qrs.Q13;
            QI = qrs.QI;
            Q5 = qrs.Q5;
            Q7 = qrs.Q7;
            Q11 = qrs.Q11;
            Q12 = qrs.Q12;
            RI = qrs.RI;
            R1p2 = qrs.R1p2;
            R1 = qrs.R1;
            R2 = qrs.R2;

            Dpk = DpFunction(ki,pmgpt);
            Dppk = DppFunction(ki,pmgpt);
            PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

            kQsRs(p) = ki;
            Q1QsRs(p) = Q1;
            Q2QsRs(p) = Q2;
            Q3QsRs(p) = Q3;
            Q5QsRs(p) = Q5;
            Q7QsRs(p) = Q7;
            Q8QsRs(p) = Q8;
            Q9QsRs(p) = Q9;
            Q11QsRs(p) = Q11;
            Q12QsRs(p) = Q12;
            Q13QsRs(p) = Q13;
            QIQsRs(p) = QI;
            R1QsRs(p) = R1;
            R2QsRs(p) = R2;
            R1plus2QsRs(p) = R1p2;
            RIQsRs(p) = RI;
            DpkQsRs(p) = Dpk;
            PSMGLQsRs(p) = PSLMG;
            DppkQsRs(p) = Dppk;

            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(stdout,"time = %f\n", (second()-aTime));

            if (pmgpt->nonlinear_mgpt_verbose > 0) {
                fprintf(outstr,FMTQRDAT,
                    ki, Q1, Q2, Q3,
                    Q5, Q7, Q8, Q9,
                    Q11, Q12, Q13, QI,
                    R1, R2, R1p2, RI,
                    Dpk, PSLMG, Dppk
                    );
            
                fflush(outstr);
                fflush(stdout);
            }
            p++;
        }

    return _SUCCESS_;
}

int loopQsRs_USER(stream outstr, int imin, int imax, real dk, struct mgpt *pmgpt)
{
    global_QRs qrs;
    pointQsRsTableptr p;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real aTime;
    real kval;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

        p=pmgpt->PQsRstab+imin-1;
        for (i=imin; i<=imax; i++) {
            aTime = second();
            kval = rlog10(pmgpt->kmin) + dk*((real)(i - 1));
            ki = rpow(10.0,kval);
            if (pmgpt->nonlinear_mgpt_log_verbose > 0) {
                fprintf(stdout,"i: %d :: ki: %e :: ",i,ki);
                fflush(stdout);
            }
            qrs = QsRs_functions_driver(pmgpt->xstop, ki, pmgpt);
            
            Q1 = qrs.Q1;
            Q2 = qrs.Q2;
            Q3 = qrs.Q3;
            Q8 = qrs.Q8;
            Q9 = qrs.Q9;
            Q13 = qrs.Q13;
            QI = qrs.QI;
            Q5 = qrs.Q5;
            Q7 = qrs.Q7;
            Q11 = qrs.Q11;
            Q12 = qrs.Q12;
            RI = qrs.RI;
            R1p2 = qrs.R1p2;
            R1 = qrs.R1;
            R2 = qrs.R2;

            Dpk = DpFunction(ki,pmgpt);
            Dppk = DppFunction(ki,pmgpt);
            PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

            kQsRs(p) = ki;
            Q1QsRs(p) = Q1;
            Q2QsRs(p) = Q2;
            Q3QsRs(p) = Q3;
            Q5QsRs(p) = Q5;
            Q7QsRs(p) = Q7;
            Q8QsRs(p) = Q8;
            Q9QsRs(p) = Q9;
            Q11QsRs(p) = Q11;
            Q12QsRs(p) = Q12;
            Q13QsRs(p) = Q13;
            QIQsRs(p) = QI;
            R1QsRs(p) = R1;
            R2QsRs(p) = R2;
            R1plus2QsRs(p) = R1p2;
            RIQsRs(p) = RI;
            DpkQsRs(p) = Dpk;
            PSMGLQsRs(p) = PSLMG;
            DppkQsRs(p) = Dppk;

            if (pmgpt->nonlinear_mgpt_log_verbose > 0)
                fprintf(stdout,"time = %f\n", (second()-aTime));

            if (pmgpt->nonlinear_mgpt_verbose > 0) {
                fprintf(outstr,FMTQRDAT,
                    ki, Q1, Q2, Q3,
                    Q5, Q7, Q8, Q9,
                    Q11, Q12, Q13, QI,
                    R1, R2, R1p2, RI,
                    Dpk, PSLMG, Dppk
                    );
            
                fflush(outstr);
                fflush(stdout);
            }
            p++;
        }

    return _SUCCESS_;
}

#undef EPSQFAC
#undef FMTQRDAT


// BEGIN BLOCK OF PXD FUNCTIONS
int funcQsRs_Q1(double * out_Q1, double k, struct mgpt *pmgpt)
{
    global_QRs qrs;
    real Q1, Q2, Q3, Q8, Q9, Q13, QI;
    real Q5, Q7, Q11, Q12;
    real RI, R1p2;
    real R1, R2;
    real ki;
    real Dpk, Dppk, PSLMG;
    int i;

    if (pmgpt->model_int_flag==LCDM) {
        ki = k;
        qrs = QsRs_functions_driver_LCDM(pmgpt->xstop, ki, pmgpt);

        Q1 = qrs.Q1;
        Q2 = qrs.Q2;
        Q3 = qrs.Q3;
        Q8 = qrs.Q8;
        Q9 = qrs.Q9;
        Q13 = qrs.Q13;
        QI = qrs.QI;
        Q5 = qrs.Q5;
        Q7 = qrs.Q7;
        Q11 = qrs.Q11;
        Q12 = qrs.Q12;
        RI = qrs.RI;
        R1p2 = qrs.R1p2;
        R1 = qrs.RI;
        R2 = qrs.R2;

        Dpk = DpFunction(ki,pmgpt);
        Dppk = DppFunction(ki,pmgpt);
        PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        
        *out_Q1 = Q1;
    } else {
        ki = k;
            qrs = QsRs_functions_driver(pmgpt->xstop, ki, pmgpt);
            
            Q1 = qrs.Q1;
            Q2 = qrs.Q2;
            Q3 = qrs.Q3;
            Q8 = qrs.Q8;
            Q9 = qrs.Q9;
            Q13 = qrs.Q13;
            QI = qrs.QI;
            Q5 = qrs.Q5;
            Q7 = qrs.Q7;
            Q11 = qrs.Q11;
            Q12 = qrs.Q12;
            RI = qrs.RI;
            R1p2 = qrs.R1p2;
            R1 = qrs.R1;
            R2 = qrs.R2;

            Dpk = DpFunction(ki,pmgpt);
            Dppk = DppFunction(ki,pmgpt);
            PSLMG = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            *out_Q1 = Q1;
    }

    return _SUCCESS_;
}

static int check_linear_k(double k, struct mgpt *pmgpt)
{
    class_test(!pmgpt->has_mgpt || pmgpt->nPSLT < 2 || pmgpt->kPS == NULL,
               pmgpt->error_message, "The MGPT linear power spectrum has not been computed.");
    class_test(!isfinite(k) || k < pmgpt->kPS[1] || k > pmgpt->kPS[pmgpt->nPSLT],
               pmgpt->error_message, "k=%g h/Mpc is outside the MGPT linear spectrum range.", k);
    return _SUCCESS_;
}

int funcPSL(double * out_PSL, double k, struct mgpt *pmgpt)
{
    class_call(check_linear_k(k, pmgpt), pmgpt->error_message, pmgpt->error_message);

    *out_PSL = psInterpolation_nr(k, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);

    return _SUCCESS_;
}

int funcPSLNW(double * out_PSLNW, double k, struct mgpt *pmgpt)
{
    class_call(check_linear_k(k, pmgpt), pmgpt->error_message, pmgpt->error_message);

    *out_PSLNW = Interpolation_local(k, pmgpt->kPS, pmgpt->pPS_nw, pmgpt->nPSLT, pmgpt->pPS2_nw);

    return _SUCCESS_;
}
// END BLOCK OF PXD FUNCTIONS

// BEGIN BLOCK OF FREEING MEMORY
int mgpt_free(struct mgpt *pmgpt) {
    mgpt_clpt_free(pmgpt);
    if (!pmgpt->has_mgpt) {
        free(pmgpt->karrayTable);
        pmgpt->karrayTable = NULL;
        return _SUCCESS_;
    }
// Free memory in reverse order

// fkPT:: BEGIN
    if (pmgpt->has_fkPT_type == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Freeing fkPT memory arrays...\n");
        free(pmgpt->rsd_kfPT.P4T2);
        free(pmgpt->rsd_kfPT.P2T2);
        free(pmgpt->rsd_kfPT.P0T2);

    free(pmgpt->rsd_kfPT.P4T);
    free(pmgpt->rsd_kfPT.P2T);
    free(pmgpt->rsd_kfPT.P0T);
    free(pmgpt->rsd_kfPT.kT);
// rsd
// NW::
    free(pmgpt->kFArraysd_nw.fkT);
    free(pmgpt->kFArraysd_nw.pklT);
    free(pmgpt->kFArraysd_nw.sigma32PSLT);
    free(pmgpt->kFArraysd_nw.P13uuT);
    free(pmgpt->kFArraysd_nw.P13duT);
    free(pmgpt->kFArraysd_nw.P13ddT);
//
    free(pmgpt->kFArraysd_nw.Pbs2thetaT);
    free(pmgpt->kFArraysd_nw.Pb2thetaT);
    free(pmgpt->kFArraysd_nw.Ps22T);
    free(pmgpt->kFArraysd_nw.Pb2s2T);
    free(pmgpt->kFArraysd_nw.Pb22T);
    free(pmgpt->kFArraysd_nw.Pb1bs2T);
    free(pmgpt->kFArraysd_nw.Pb1b2T);
// Bias
    free(pmgpt->kFArraysd_nw.I4uuuu4BpCT);
    free(pmgpt->kFArraysd_nw.I4uuuu3BpCT);
    free(pmgpt->kFArraysd_nw.I4uuuu2BpCT);
    free(pmgpt->kFArraysd_nw.I3uuud3BpCT);
    free(pmgpt->kFArraysd_nw.I3uuud2BpCT);
    free(pmgpt->kFArraysd_nw.I2uudd2BpCT);
    free(pmgpt->kFArraysd_nw.I2uudd1BpCT);
// B plus C
    free(pmgpt->kFArraysd_nw.I3uuu3AT);
    free(pmgpt->kFArraysd_nw.I3uuu2AT);
    free(pmgpt->kFArraysd_nw.I2uud2AT);
    free(pmgpt->kFArraysd_nw.I2uud1AT);
    free(pmgpt->kFArraysd_nw.I1udd1AT);
// A
    free(pmgpt->kFArraysd_nw.P22uuT);
    free(pmgpt->kFArraysd_nw.P22duT);
    free(pmgpt->kFArraysd_nw.P22ddT);
    free(pmgpt->kFArraysd_nw.kT);
// DD
    free(pmgpt->kFArrays_nw.fkT);
    free(pmgpt->kFArrays_nw.pklT);
    free(pmgpt->kFArrays_nw.sigma32PSLT);
    free(pmgpt->kFArrays_nw.P13uuT);
    free(pmgpt->kFArrays_nw.P13duT);
    free(pmgpt->kFArrays_nw.P13ddT);
//
    free(pmgpt->kFArrays_nw.Pbs2thetaT);
    free(pmgpt->kFArrays_nw.Pb2thetaT);
    free(pmgpt->kFArrays_nw.Ps22T);
    free(pmgpt->kFArrays_nw.Pb2s2T);
    free(pmgpt->kFArrays_nw.Pb22T);
    free(pmgpt->kFArrays_nw.Pb1bs2T);
    free(pmgpt->kFArrays_nw.Pb1b2T);
// Bias
    free(pmgpt->kFArrays_nw.I4uuuu4BpCT);
    free(pmgpt->kFArrays_nw.I4uuuu3BpCT);
    free(pmgpt->kFArrays_nw.I4uuuu2BpCT);
    free(pmgpt->kFArrays_nw.I3uuud3BpCT);
    free(pmgpt->kFArrays_nw.I3uuud2BpCT);
    free(pmgpt->kFArrays_nw.I2uudd2BpCT);
    free(pmgpt->kFArrays_nw.I2uudd1BpCT);
// B plus C
    free(pmgpt->kFArrays_nw.I3uuu3AT);
    free(pmgpt->kFArrays_nw.I3uuu2AT);
    free(pmgpt->kFArrays_nw.I2uud2AT);
    free(pmgpt->kFArrays_nw.I2uud1AT);
    free(pmgpt->kFArrays_nw.I1udd1AT);
// A
    free(pmgpt->kFArrays_nw.P22uuT);
    free(pmgpt->kFArrays_nw.P22duT);
    free(pmgpt->kFArrays_nw.P22ddT);
    free(pmgpt->kFArrays_nw.kT);

// NORMAL
    free(pmgpt->kFArraysd.fkT);
    free(pmgpt->kFArraysd.pklT);
    free(pmgpt->kFArraysd.sigma32PSLT);
    free(pmgpt->kFArraysd.P13uuT);
    free(pmgpt->kFArraysd.P13duT);
    free(pmgpt->kFArraysd.P13ddT);
//
    free(pmgpt->kFArraysd.Pbs2thetaT);
    free(pmgpt->kFArraysd.Pb2thetaT);
    free(pmgpt->kFArraysd.Ps22T);
    free(pmgpt->kFArraysd.Pb2s2T);
    free(pmgpt->kFArraysd.Pb22T);
    free(pmgpt->kFArraysd.Pb1bs2T);
    free(pmgpt->kFArraysd.Pb1b2T);
// Bias
    free(pmgpt->kFArraysd.I4uuuu4BpCT);
    free(pmgpt->kFArraysd.I4uuuu3BpCT);
    free(pmgpt->kFArraysd.I4uuuu2BpCT);
    free(pmgpt->kFArraysd.I3uuud3BpCT);
    free(pmgpt->kFArraysd.I3uuud2BpCT);
    free(pmgpt->kFArraysd.I2uudd2BpCT);
    free(pmgpt->kFArraysd.I2uudd1BpCT);
// B plus C
    free(pmgpt->kFArraysd.I3uuu3AT);
    free(pmgpt->kFArraysd.I3uuu2AT);
    free(pmgpt->kFArraysd.I2uud2AT);
    free(pmgpt->kFArraysd.I2uud1AT);
    free(pmgpt->kFArraysd.I1udd1AT);
// A
    free(pmgpt->kFArraysd.P22uuT);
    free(pmgpt->kFArraysd.P22duT);
    free(pmgpt->kFArraysd.P22ddT);
    free(pmgpt->kFArraysd.kT);
// DD::
    free(pmgpt->kFArrays.fkT);
    free(pmgpt->kFArrays.pklT);
    free(pmgpt->kFArrays.sigma32PSLT);
    free(pmgpt->kFArrays.P13uuT);
    free(pmgpt->kFArrays.P13duT);
    free(pmgpt->kFArrays.P13ddT);
//
    free(pmgpt->kFArrays.Pbs2thetaT);
    free(pmgpt->kFArrays.Pb2thetaT);
    free(pmgpt->kFArrays.Ps22T);
    free(pmgpt->kFArrays.Pb2s2T);
    free(pmgpt->kFArrays.Pb22T);
    free(pmgpt->kFArrays.Pb1bs2T);
    free(pmgpt->kFArrays.Pb1b2T);
// Bias
    free(pmgpt->kFArrays.I4uuuu4BpCT);
    free(pmgpt->kFArrays.I4uuuu3BpCT);
    free(pmgpt->kFArrays.I4uuuu2BpCT);
    free(pmgpt->kFArrays.I3uuud3BpCT);
    free(pmgpt->kFArrays.I3uuud2BpCT);
    free(pmgpt->kFArrays.I2uudd2BpCT);
    free(pmgpt->kFArrays.I2uudd1BpCT);
// B plus C
    free(pmgpt->kFArrays.I3uuu3AT);
    free(pmgpt->kFArrays.I3uuu2AT);
    free(pmgpt->kFArrays.I2uud2AT);
    free(pmgpt->kFArrays.I2uud1AT);
    free(pmgpt->kFArrays.I1udd1AT);

// A
    free(pmgpt->kFArrays.P22uuT);
    free(pmgpt->kFArrays.P22duT);
    free(pmgpt->kFArrays.P22ddT);
    free(pmgpt->kFArrays.kT);

    }
// fkPT:: END


// GSM:: BEGIN
    if (pmgpt->has_gsm_type == _TRUE_) {
        if (pmgpt->nonlinear_mgpt_verbose > 0)
            printf(" -> Freeing GSM memory arrays...\n");
    free(pmgpt->rArraysd.sperp_001T);
    free(pmgpt->rArraysd.sperp_01T);
    free(pmgpt->rArraysd.sperp_20T);
    free(pmgpt->rArraysd.sperp_10T);
    free(pmgpt->rArraysd.sperp_00T);
    free(pmgpt->rArraysd.spar_001T);
    free(pmgpt->rArraysd.spar_01T);
    free(pmgpt->rArraysd.spar_20T);
    free(pmgpt->rArraysd.spar_10T);
    free(pmgpt->rArraysd.spar_00T);

    free(pmgpt->rArraysd.v_eftT);
    free(pmgpt->rArraysd.v_101T);
    free(pmgpt->rArraysd.v_001T);
    free(pmgpt->rArraysd.v_11T);
    free(pmgpt->rArraysd.v_01T);
    free(pmgpt->rArraysd.v_20T);
    free(pmgpt->rArraysd.v_10T);
    free(pmgpt->rArraysd.v_00T);

    free(pmgpt->rArraysd.xi_WT);
    free(pmgpt->rArraysd.xi_AT);
    free(pmgpt->rArraysd.xi_zaT);
    free(pmgpt->rArraysd.xi_LT);
    free(pmgpt->rArraysd.xi_011T);
    free(pmgpt->rArraysd.xi_101T);
    free(pmgpt->rArraysd.xi_002T);
    free(pmgpt->rArraysd.xi_001T);
    free(pmgpt->rArraysd.xi_eftT);
    free(pmgpt->rArraysd.xi_11T);
    free(pmgpt->rArraysd.xi_02T);
    free(pmgpt->rArraysd.xi_01T);
    free(pmgpt->rArraysd.xi_20T);
    free(pmgpt->rArraysd.xi_10T);
    free(pmgpt->rArraysd.xi_00T);
    free(pmgpt->rArraysd.rTab);

    free(pmgpt->rArrays.sperp_001T);
    free(pmgpt->rArrays.sperp_01T);
    free(pmgpt->rArrays.sperp_20T);
    free(pmgpt->rArrays.sperp_10T);
    free(pmgpt->rArrays.sperp_00T);
    free(pmgpt->rArrays.spar_001T);
    free(pmgpt->rArrays.spar_01T);
    free(pmgpt->rArrays.spar_20T);
    free(pmgpt->rArrays.spar_10T);
    free(pmgpt->rArrays.spar_00T);

    free(pmgpt->rArrays.v_eftT);
    free(pmgpt->rArrays.v_101T);
    free(pmgpt->rArrays.v_001T);
    free(pmgpt->rArrays.v_11T);
    free(pmgpt->rArrays.v_01T);
    free(pmgpt->rArrays.v_20T);
    free(pmgpt->rArrays.v_10T);
    free(pmgpt->rArrays.v_00T);

    free(pmgpt->rArrays.xi_WT);
    free(pmgpt->rArrays.xi_AT);
    free(pmgpt->rArrays.xi_zaT);
    free(pmgpt->rArrays.xi_LT);
    free(pmgpt->rArrays.xi_011T);
    free(pmgpt->rArrays.xi_101T);
    free(pmgpt->rArrays.xi_002T);
    free(pmgpt->rArrays.xi_001T);
    free(pmgpt->rArrays.xi_eftT);
    free(pmgpt->rArrays.xi_11T);
    free(pmgpt->rArrays.xi_02T);
    free(pmgpt->rArrays.xi_01T);
    free(pmgpt->rArrays.xi_20T);
    free(pmgpt->rArrays.xi_10T);
    free(pmgpt->rArrays.xi_00T);
    free(pmgpt->rArrays.rTab);

    free(pmgpt->qArraysd.nabla2xiT);
    free(pmgpt->qArraysd.iBessel4T);
    free(pmgpt->qArraysd.iBessel2T);
    free(pmgpt->qArraysd.iBessel0T);
    free(pmgpt->qArraysd.V10T);
    free(pmgpt->qArraysd.dotVbT);
    free(pmgpt->qArraysd.ddotVaT);
    free(pmgpt->qArraysd.dotVaT);
    free(pmgpt->qArraysd.U20T);
    free(pmgpt->qArraysd.U11T);
    free(pmgpt->qArraysd.UloopT);
    free(pmgpt->qArraysd.ULT);
    free(pmgpt->qArraysd.Y10T);
    free(pmgpt->qArraysd.X10T);
    free(pmgpt->qArraysd.TT);
    free(pmgpt->qArraysd.preVT);
    free(pmgpt->qArraysd.YloopT);
    free(pmgpt->qArraysd.XloopT);
    free(pmgpt->qArraysd.YLT);
    free(pmgpt->qArraysd.XLT);
    free(pmgpt->qArraysd.qTab);

    free(pmgpt->qArrays.nabla2xiT);
    free(pmgpt->qArrays.iBessel4T);
    free(pmgpt->qArrays.iBessel2T);
    free(pmgpt->qArrays.iBessel0T);
    free(pmgpt->qArrays.V10T);
    free(pmgpt->qArrays.dotVbT);
    free(pmgpt->qArrays.ddotVaT);
    free(pmgpt->qArrays.dotVaT);
    free(pmgpt->qArrays.U20T);
    free(pmgpt->qArrays.U11T);
    free(pmgpt->qArrays.UloopT);
    free(pmgpt->qArrays.ULT);
    free(pmgpt->qArrays.Y10T);
    free(pmgpt->qArrays.X10T);
    free(pmgpt->qArrays.TT);
    free(pmgpt->qArrays.preVT);
    free(pmgpt->qArrays.YloopT);
    free(pmgpt->qArrays.XloopT);
    free(pmgpt->qArrays.YLT);
    free(pmgpt->qArrays.XLT);
    free(pmgpt->qArrays.qTab);

    free(pmgpt->kArraysd.pklT);
    free(pmgpt->kArraysd.R2T);
    free(pmgpt->kArraysd.R1T);
    free(pmgpt->kArraysd.Qs2T);
    free(pmgpt->kArraysd.Q8T);
    free(pmgpt->kArraysd.Q5T);
    free(pmgpt->kArraysd.Q3T);
    free(pmgpt->kArraysd.Q2T);
    free(pmgpt->kArraysd.Q1T);
    free(pmgpt->kArraysd.kT);

    free(pmgpt->kArrays.pklT);
    free(pmgpt->kArrays.R2T);
    free(pmgpt->kArrays.R1T);
    free(pmgpt->kArrays.Qs2T);
    free(pmgpt->kArrays.Q8T);
    free(pmgpt->kArrays.Q5T);
    free(pmgpt->kArrays.Q3T);
    free(pmgpt->kArrays.Q2T);
    free(pmgpt->kArrays.Q1T);
    free(pmgpt->kArrays.kT);
    }
// GSM:: END
//

// Free qFunctions:
    free_dvector(pmgpt->nabla4xiT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->nabla4xiT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->LapxiT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->LapxiT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->xiLT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->xiLT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->U20T2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->U20T,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->U11T2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->U11T,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->UloopT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->UloopT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->ULT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->ULT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->Y10T2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->Y10T,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->X10T2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->X10T,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->TT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->TT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->VT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->VT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->YloopT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->YloopT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->XloopT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->XloopT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->YLT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->YLT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->XLT2,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->XLT,1,pmgpt->nqfunctionsTable);
    free_dvector(pmgpt->qTab,1,pmgpt->nqfunctionsTable);
//
// BEGIN BLOCK OF PXD FUNCTIONS
    free(pmgpt->qfunctionsRow);
//
    free(pmgpt->sptpsfunctionsRow);
// END BLOCK OF PXD FUNCTIONS
    free(pmgpt->sptpsTab);
    free(pmgpt->clptcorrTab);
    free(pmgpt->Pqfunctab);
//
    free_dvector(pmgpt->DppkT2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->DppkT,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->DpkT2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->DpkT,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->PSLMGT2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->PSLMGT,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R1plus2T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R1plus2T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R2T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R2T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R1T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->R1T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q13T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q13T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q12T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q12T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q11T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q11T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q9T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q9T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q8T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q8T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q7T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q7T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q5T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q5T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q3T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q3T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q2T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q2T,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q1T2,1,pmgpt->nQsRsTable);
    free_dvector(pmgpt->Q1T,1,pmgpt->nQsRsTable);

    free_dvector(pmgpt->kTab,1,pmgpt->nQsRsTable);
//
    free(pmgpt->PQsRstab);
// BEGIN BLOCK OF PXD FUNCTIONS
    free(pmgpt->rsdfunctionsRow);
    free(pmgpt->kfunctionsRow);
// END BLOCK OF PXD FUNCTIONS

// THESE BLOCK WERE RESERVED IN STARTRUN: PSLTABLES:: CHECK THE ORDER
// THEY WERE RESERVED IN startrun_parameterfile -> startrun_Common
// they were allocated first


// BEGIN:: Neutrinos model:
    free_dvector(pmgpt->pPSff2_nw,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSff_nw,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSf2_nw,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSf_nw,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPS2_nw,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPS_nw,1,pmgpt->nPSLT);
// END:: Neutrinos model:

// CHECK THESE THREE LINES, WERE ALREADY FREED
//    free_dvector(pmgpt->pPSNW2,1,pmgpt->nPSLTNW);
//    free_dvector(pmgpt->pPSNW,1,pmgpt->nPSLTNW);
//    free_dvector(pmgpt->kPSNW,1,pmgpt->nPSLTNW);

    free_dvector(pmgpt->DplusT2,1,pmgpt->nPSLT);
    free_dvector(pmgpt->DplusT,1,pmgpt->nPSLT);

//    free_dvector(pmgpt->pfk2,1,pmgpt->nPSLT);
//    free_dvector(pmgpt->pfk,1,pmgpt->nPSLT);
// BEGIN:: Neutrinos model:
    free_dvector(pmgpt->pPSff2,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSff,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSf2,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPSf,1,pmgpt->nPSLT);
    free_dvector(pmgpt->fNuT2,1,pmgpt->nPSLT);
    free_dvector(pmgpt->fNuT,1,pmgpt->nPSLT);
    free_dvector(pmgpt->fkT2,1,pmgpt->nPSLT); // Was not freed
    free_dvector(pmgpt->fkT,1,pmgpt->nPSLT);  // Was not freed
//
    free_dvector(pmgpt->pPS2,1,pmgpt->nPSLT);
    free_dvector(pmgpt->pPS,1,pmgpt->nPSLT);
    free_dvector(pmgpt->kPS,1,pmgpt->nPSLT);
    free(pmgpt->PSLT);
    free(pmgpt->PSLCDMtab);
    free(pmgpt->PSLCDMLogtab);
    free_dvector(wGL(pmgpt->pGL),1,nGL(pmgpt->pGL));
    free_dvector(xGL(pmgpt->pGL),1,nGL(pmgpt->pGL));
    free(pmgpt->pGL);

//
// B: MAR:: 2023-mar-01 --
    if(pmgpt->karrayTable!=NULL)
      free(pmgpt->karrayTable);
//
    return _SUCCESS_;
}

// END BLOCK OF FREEING MEMORY
