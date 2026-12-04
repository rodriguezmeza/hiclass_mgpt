
//#include "output.h"

#ifndef __MGPT__
#define __MGPT__

#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>

#include "general_libs/stdinc.h"

#if !defined(__cplusplus) && !defined(global)
#  define global extern
#endif

#include <string.h>
#include <strings.h>
#include <sys/types.h>
#include <sys/stat.h>

#include "background.h"
#include "primordial.h"
#include "perturbations.h"
#include "thermodynamics.h"
//#include "output.h"

// USEFUL CONSTANT USED IN model modules
#define MGPT_PATH_SIZE (_FILENAMESIZE_ + 128)

#define invH0     2997.92458   //This is H_0^{-1} in Mpc/h units
#define FOURPI2   39.4784176043574    //but see 0903.5321
#define PI2     9.8696044010893586188
#define TWOPI2     19.739208802178716
#define SIXPI2  59.21762640653615
#define INVSQRTDTWOPI 0.39894228040143267794
//


#include "mgpt_structures.h"
#include "mgpt_structures_fkPT.h"
#include "symmetron.h"


// Structure containing everything about mgpt that other
// modules need to know, in particular tabled values.

struct mgpt_clpt_table {
    const char *name;
    int rows, columns;
    double *data;
    const char *const *column_names;
};

struct mgpt
{
    short clpt, gsm;
    double clpt_b1, clpt_b2, clpt_bs2, clpt_b01;
    double clpt_kmin, clpt_kmax, clpt_pmax;
    int clpt_Nk;
    int clpt_table_count;
    struct mgpt_clpt_table clpt_tables[4];
    void *clpt_workspace;
    short has_mgpt;
    short has_mgpt_type;        // MGPT
    short has_gsm_type;         // GSM
    short has_fkPT_type;        // fkPT
    short has_klogspaced;
    short has_mgpt_biasterms;
    short has_mgpt_clpt;
//
// B: MAR:: 2023-mar-01 --
    short has_logfR0;
//
    double logfR0;
    short nonlinear_mgpt_verbose;
    short nonlinear_mgpt_log_verbose;
    double zout;
    short has_zout;
    short has_external_pk;
    int integration_status;

    double KA_LCDM;
    double KAp_LCDM;            //Modificacion-LCDMfk
    double KB_LCDM;
    double KR1_LCDM;
    double KR1p_LCDM;

    double KA_EDSKERNELS;
    double KB_EDSKERNELS;
    double KR1_EDSKERNELS;

    int nPSTable;
    pointPSTableptr PSLCDMtab;
    int nPSLogT;
    pointPSTableptr PSLCDMLogtab;

// Check if these are necessary
    pointPSTableptr PSEDSKERNELStab;
    pointPSTableptr PSEDSKERNELSLogtab;

    int nPSLT;
    pointPSTableptr PSLT;
    int nPSLTLog;
    pointPSTableptr PSLTLog;

// Added to control PS scaling
    int rescalePS;
//
    real *kPS;
    real *pPS;
    real *pPS2;
// B: MAR:: 2023-feb-11 --
//    real *pfk;      // Move to fkT
//    real *pfk2;     // Move to fkT2
//
// B: MAR:: 2023-feb-11 --
//    int nPSLTNW;
//    real *kPSNW;
//    real *pPSNW;    // Move to pPS_nw
//    real *pPSNW2;   // Move to pPS2_nw
//

    double kminDp;
    double Dpkmin;
    double Dppkmin;

    int model_int_flag;
    
    global_GL_ptr pGL;

    int kfunctionsRowN;
    double *kfunctionsRow;
    int sptpsfunctionsRowN;
    double *sptpsfunctionsRow;
    int qfunctionsRowN;
    double *qfunctionsRow;

//
// ==============================
// BEGIN :: kfunctions structures
// From mgpt_postprocess
    double *kTab;
    double *Q1T;
    double *Q1T2;
    double *Q2T;
    double *Q2T2;
    double *Q3T;
    double *Q3T2;
    double *Q5T;
    double *Q5T2;
    double *Q7T;
    double *Q7T2;
    double *Q8T;
    double *Q8T2;
    double *Q9T;
    double *Q9T2;
    double *Q11T;
    double *Q11T2;
    double *Q12T;
    double *Q12T2;
    double *Q13T;
    double *Q13T2;
    double *QIT;
    double *QIT2;
    double *R1T;
    double *R1T2;
    double *R2T;
    double *R2T2;
    double *R1plus2T;
    double *R1plus2T2;
    double *RIT;
    double *RIT2;
    double *PSLMGT;
    double *PSLMGT2;
    double *DpkT;
    double *DpkT2;
    double *DppkT;
    double *DppkT2;

    int nQsRsTable;
    pointQsRsTableptr QsRstab;
    pointQsRsTableptr PQsRstab;

    // END :: kfunctions structures
// ==============================
//

//
// ==============================
// BEGIN :: qfunctions structures
// From mgpt_postprocess

    int nqfunctionsTable;
    pointqfunctionsTableptr qfunctionsstab; // ¿Demas?
    pointqfunctionsTableptr Pqfunctab;

    real *qTab;
    real *XLT;
    real *XLT2;
    real *YLT;
    real *YLT2;
    real *XloopT;
    real *XloopT2;
    real *YloopT;
    real *YloopT2;
    real *VT;
    real *VT2;
    real *TT;
    real *TT2;
    real *X10T;
    real *X10T2;
    real *Y10T;
    real *Y10T2;
    real *ULT;
    real *ULT2;
    real *UloopT;
    real *UloopT2;
    real *U11T;
    real *U11T2;
    real *U20T;
    real *U20T2;
    real *xiLT;
    real *xiLT2;
    real *LapxiT;
    real *LapxiT2;
    real *nabla4xiT;
    real *nabla4xiT2;

// BEGIN GSM::
    short has_mgpt_gsm;
    short has_mgpt_gsm_clpt;
    short has_mgpt_gsm_rsd;

    double f;
// Also fkPT
// B: MAR:: 2023-mar-01 --
    short has_karray;
    double * karrayTable;
//
    double f0;
    double Dplus;
    double sigma8;
    double particles_meanPath;
//
    global_kArrays kArrays;
    global_kArrays kArraysd;
    global_qArrays qArrays;
    global_qArrays qArraysd;
    global_rArrays rArrays;
    global_rArrays rArraysd;

// ALSO fkPT (golists)
    int Nq;
    double qmin;
    double qmax;
    double smin;
    double smax;
    int Ns;
//
// ALSO fkPT (golists)  (cmd) -> Input.c
// Bias parameters
    double b1;
    double b2;
    double bs;
    double bs2;
    double c1eft;
    double c2eft;
    double s2eft;           // Is the same as sFoG
    double sFoG;
    int Nk_qFunctionsQuad;
    double gsm_width;
    int gsm_sizeyT;
    int gsm_NGL;
    int NqperLogDecade;
// END GSM::

// BEGIN fkPT:: (cmd) -> Input.c
    int rsdfunctionsRowN;
    double *rsdfunctionsRow;

    short has_mgpt_fkPT_rsd;
    real b3nl;
    real alpha0;
    real alpha2;
    real alpha4;
    real ctilde;
    real PshotP;
    real alpha0shot;
    real alpha2shot;
// global_data:: (gd)

// B: MAR:: 2022-oct-10 --
    short Coevolution;
//
// B: MAR:: 2023-feb-11 --
    short only_mgpt;
// Neutrinos model:
    short nuEffect;
//
    real sigma2L;
    real sigma2v;
    
    real Sigma2;
    real deltaSigma2;

//
    global_kFArrays kFArrays;
    global_kFArrays kFArraysd;

    global_kFArrays kFArrays_nw;
    global_kFArrays kFArraysd_nw;
    
    real *pPS_nw;
    real *pPS2_nw;

    real *fkT;
    real *fkT2;
    real *DplusT;
    real *DplusT2;
// BEGIN:: Neutrinos model:
    real *fNuT;
    real *fNuT2;
    real *pPSf;
    real *pPSf2;
    real *pPSff;
    real *pPSff2;
    real *pPSf_nw;
    real *pPSf2_nw;
    real *pPSff_nw;
    real *pPSff2_nw;
//

    global_rsdmultipoles_fkPT_array rsd_kfPT;

// END fkPT::

// END :: qfunctions structures
// ==============================
//

//
// ==============================
// BEGIN :: CLPT correlation structures
// From mgpt_postprocess

    int nclptTab;
//    global_zacorrfunctions_ptr zacorrTab;
    clptcorrfuncTab_ptr clptcorrTab;

// END :: CLPT correlation structures
// ==============================
//

//
// ==============================
// BEGIN :: SPT Power Spectrum structures
    int nsptpsTab;
    sptpsfuncTab_ptr sptpsTab;
// END :: SPT Power Spectrum structures
// ==============================
//

//------
// Look for this parameters to associate to pmgpt-> (belongs to inout files
    real *inout_xval;
    real *inout_yval;
    real *inout_zval;
    real *inout_wval;

    double dxsav,*xp,**yp;
    int kmax_nr,kount;
    int nrhs;

    long idum;                // seed for random generators
//------

// EMT :: BEGIN :: Viene de globaldefs.h :: cmdline_data, *cmdline_data_ptr;
    // Differential equations evolution parameters:
        real x;
        string dxstr;
        real xstop;
        int maxnsteps;
        string integration_method;
        real dxmin;
        real eps;

// Power spectrum table
//        string fnamePS;
        char fnamePS[_FILENAMESIZE_-32]; /**< root for all file names */
// ALSO GSM and fkPT (golists)
        real kmin;
        real kmax;
        int Nk;
//
// CLPT correlation functions table:
// ALSO GSM and fkPT (golists)
        real rmin;
        real rmax;
        int Nr;
    // Post processing parameters:
        bool postprocessing;
        string options;
    //
        string paramfile;

// Modified gravity model parameters:
    string useKernels;
    int kernels_int_flag;
    string mgmodel;
    string suffixModel;
    string model_paramfile;
//    int nHS;
    real nHS;
    real fR0;
    real omegaBD;
    real screening;
    /* Symmetron: m0 in h/Mpc; canonical quartic potential and Abar=1. */
    double symmetron_beta0, symmetron_m0, symmetron_a_ssb;
    struct mgpt_symmetron_state symmetron;
    const void *kernel_context;
    double *ode_scale_floor;
    // DGP:
    real eps_DGP;
    real rc_DGP;
    //
    // Background cosmology:
    real om;
    string olstr;
    real h;
    //
    // Quadrature parameters:
        string quadratureMethod;
        int nquadSteps;
        int ngausslegpoints;
        real epsquad;
    //
// EMT :: END :: Viene de globaldefs.h :: cmdline_data, *cmdline_data_ptr;

// BEGIN:: Neutrinos model parameters:
    real OmegaM0;
    real fnu;
    real Massnu;
    real fNu;
    real omega_b;
    real omega_cdm;
    real omega_ncdm;
// END:: Neutrinos model parameters:

    
// EMT :: BEGIN :: Viene de globaldefs.h :: global_data, *global_data_ptr;
    real cpuinit;
    real dx;
    int method_int;
    int quadmethod_int;

// Modified gravity model parameters:
    real beta2;
//
    char integration_method_comment[100];
    char quadraturemethod_comment[100];

    string headline0;
    string headline1;
    string headline2;
    string headline3;

    char model_comment[100];

    FILE *outlog;
    
    real ol;

    real xnow;
    real xout;
    real xoutinfo;
//    real xstop; // Defined above in cmdline_data struct.

    char mode[2];

//
    char fnamePSPath[MGPT_PATH_SIZE];
    char logfilePath[MGPT_PATH_SIZE];
    char clptDir[MGPT_PATH_SIZE];
    char tmpDir[MGPT_PATH_SIZE];
    char fpfnamekfun[MGPT_PATH_SIZE];
    char fpfnamekfun_nw[MGPT_PATH_SIZE];
    char fpfnameSPTPowerSpectrum[MGPT_PATH_SIZE];
    char fpfnameqfunctions[MGPT_PATH_SIZE];
    char fpfnameclptfunctions[MGPT_PATH_SIZE];

// fkPT::
    char fpfnamersd[MGPT_PATH_SIZE];
    char fpfnamev12[MGPT_PATH_SIZE];
    char fpfnamesigma12_parallel[MGPT_PATH_SIZE];
    char fpfnamesigma12_perp[MGPT_PATH_SIZE];
    char fpfnameParams[MGPT_PATH_SIZE];
//
    real kf;
    real k1;
    real k2;

//    real x; // Defined above in cmdline_data struct.
    real k; // Defined above in cmdline_data struct.
    real p;
// EMT :: END :: Viene de globaldefs.h :: global_data, *global_data_ptr;


// EMT:: BEGIN :: Vienen de nonlinear_pt.h :: Modificar
    int z_pk_num;
    double z_pk[_Z_PK_NUM_MAX_];
    double * kv;                    // k[index_k] = list of k values
    int ln_k_size;                  // k_size = total number of k values
    double * ln_k;                  // k[index_k] = list of k values
    int k_size;                     // k_size = total number of k values
    int tau_size;                   // tau_size = number of values
    double * tau;                   // tau[index_tau] = list of time values
    double * ln_tau;                // ln_tau is absolutely different from psp->ln_tau!!
                                    // It is a simple log of tau with size 609
    double * dd_sources_tp_delta_m;
    double * dd_sources_tp_delta_cb;
    double * sources_tp_delta_m;
    double * sources_tp_delta_cb;
    short fast_output;
    short cb;

    int index_md_scalars;
    int ic_size;
    int tp_size;

    int k_size_cmb;
// k_size_cmb[index_md] number of k values used
// for CMB calculations, requiring a fine sampling in k-space

    int k_size_cl;
// k_size_cl[index_md] number of k values used
// for non-CMB \f$ C_l \f$ calculations, requiring a coarse
// sampling in k-space.
    double k_min;       // minimum value (over all modes)
    double k_max;       // maximum value (over all modes)
//
// EMT:: END :: Vienen de nonlinear_pt.h :: Modificar

    ErrorMsg error_message;     // zone for writing error messages

};

#ifndef __cplusplus
/* Internal C numerical helpers are not part of the C++/Python interface. */
#include "general_libs/numrec.h"
#include "general_libs/diffeqs.h"
#include "general_libs/quads.h"
#include "general_libs/mathfns.h"
#include "general_libs/mathutil.h"
#include "general_libs/inout.h"

#include "models.h"
#endif

// Boilerplate for C++
#ifdef __cplusplus
extern "C" {
#endif

#include "output.h"
#include "fourier.h"

int mgpt_init(struct precision *ppr,
              struct background *pba,
              struct thermodynamics *pth,
              struct perturbations *ppt,
              struct primordial *ppm,
              struct mgpt *pmgpt,
//              struct output *pop
//              struct fourier * pfo,
//
              struct fourier * psp,
              struct output * pop
//
              );

int mgpt_free(struct mgpt *pmgpt);
int mgpt_clpt_compute(struct mgpt *);
int mgpt_clpt_validate(struct mgpt *);
void mgpt_clpt_free(struct mgpt *);
int mgpt_clpt_output(struct mgpt *, struct output *);

/*
int StartRun(struct precision *ppr,
             struct background *pba,
             struct thermodynamics *pth,
             struct perturbations *ppt,
             struct primordial *ppm,
             struct mgpt *pmgpt,
             struct output *pop);
*/
int StartRun(
             struct precision *ppr,
             struct background *pba,
             struct thermodynamics *pth,
             struct perturbations *ppt,
             struct primordial *ppm,
             struct mgpt *pmgpt,
//             struct output *pop
//             struct fourier * pfo,
//
             struct fourier * psp,
             struct output * pop
//
             );


int set_model(struct mgpt *pmgpt);

real DpFunction(real k, struct mgpt *pmgpt);
real f_growth(real k, struct mgpt *pmgpt);
real f_growth_LCDM(struct mgpt *pmgpt);
real DppFunction(real k, struct mgpt *pmgpt);
real DpFunction_LCDM(real k, struct mgpt *pmgpt);
real DppFunction_LCDM(real k, struct mgpt *pmgpt);
real DpFunction_EDSKERNELS(real k, struct mgpt *pmgpt);
real DppFunction_EDSKERNELS(real k, struct mgpt *pmgpt);
global_D2v2_ptr DsSecondOrder_func(real kf, real k1, real k2, struct mgpt *pmgpt);
global_D3v2_ptr DsThirdOrder_func(real x, real k, real p, struct mgpt *pmgpt);
real f_growth_LCDM(struct mgpt *pmgpt);
// B: MAR:: 2023-feb-11 --
// Neutrinos model:
//real f_growth_neutrinos(real k, struct mgpt *pmgpt);
//

int quadraturemethod_string_to_int(string method_str,int *method_int, struct mgpt *pmgpt);
int integration_method_string_to_int(string method_str,int *method_int, struct mgpt *pmgpt);

int StartOutput(struct mgpt *pmgpt);

int inout_InputData(string filename, int col1, int col2, int *npts, struct mgpt *pmgpt);
int inout_InputData_1c(string filename, int col2, int *npts, struct mgpt *pmgpt);
int inout_InputData_3c(string filename, int col1, int col2, int col3,
                       int *npts, struct mgpt *pmgpt);
int inout_InputData_4c(string filename, int col1, int col2, int col3, int col4,
                        int *npts, struct mgpt *pmgpt);

double xrandom(double xl, double xh, struct mgpt *pmgpt);
double grandom(double mean, double sdev, struct mgpt *pmgpt);
void pickshell(real vec[], int ndim, real rad, struct mgpt *pmgpt);
void pickball(real vec[], int ndim, real rad, struct mgpt *pmgpt);
void pickbox(real vec[], int ndim, real size, struct mgpt *pmgpt);
void VRand(vector p, struct mgpt *pmgpt);

real psInterpolation_nr(real k, double kPS[], double pPS[], int nPS, struct mgpt *pmgpt);
real Interpolation_local(real k, double kPS[], double pPS[], int nPS, double pPS2[]);

int input_read_parameters_nonlinear_mgpt(struct file_content * pfc,
                                         struct precision * ppr,
                                         struct background * pba,
                                         struct thermodynamics * pth,
                                         struct perturbations * ppt,
//                                         struct fourier * pfo,
//
                                         struct fourier * psp,
//
                                         struct mgpt *pmgpt,
                                         int input_verbose,
                                         ErrorMsg errmsg);

int MainLoop(struct mgpt *pmgpt);
int PostProcessing(struct mgpt *pmgpt);
int computingQRs(struct mgpt *pmgpt);
int biasterms_processing(struct mgpt *pmgpt);
int qfunctions_processing(struct mgpt *pmgpt);
int CLPT_correlation_processing(struct mgpt *pmgpt);

int EndRun(struct mgpt *pmgpt);

// MGTP::
int setFilesDirs_log(struct output *pop, struct mgpt *pmgpt);
int setFilesDirs(struct output *pop, struct mgpt *pmgpt);

// mgpt_quads sector::
global_QRs QsRs_functions_driver(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_driver_LCDM(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_driver_EDSKERNELS(real eta, real ki, struct mgpt *pmgpt);
//

// mgpt_postprocess sector::
real sigma2L_function_int(real y, struct mgpt *pmgpt);
real sigma2L_function(struct mgpt *pmgpt);
//

// BEGIN BLOCK OF PXD FUNCTIONS
int funcQsRs_Q1(double * out_Q1, double k, struct mgpt *pmgpt);
int funcPSL(double * out_PSL, double k, struct mgpt *pmgpt);
int funcPSLNW(double * out_PSLNW, double k, struct mgpt *pmgpt);
int funcQsRs(double k, struct mgpt *pmgpt);
int funcqFunctions(double q, struct mgpt *pmgpt);
int biasterms_processing_row(double k, struct mgpt *pmgpt);
int funcQsRs(double k, struct mgpt *pmgpt);
int funcRSDMultipoles(double k, struct mgpt *pmgpt);
// END BLOCK OF PXD FUNCTIONS

int set_interpolation_QsRsTable(struct mgpt *pmgpt);

// GSM::
int compute_qfunctions_gsm(struct mgpt *pmgpt);
int compute_clpt_gsm(struct mgpt *pmgpt);
int compute_rsd_gsm(struct mgpt *pmgpt);
//int output_mgpt(struct mgpt * pmgpt, struct output * pop);
//

// fkPT::
real Interpolation_nr_local(real k, double kPS[], double pPS[], int nPS, double pPS2[]);
int sigma_constants(struct mgpt *pmgpt);
int compute_rsdmultipoles(struct mgpt *pmgpt);
//int output_mgpt_fkPT(struct mgpt * pmgpt, struct output * pop);
//

// FFTLOG::
// fttlog::
int test_fftlog(struct mgpt *pmgpt); // Deberá ser borrado o cambiado
                                    // de nombre una vez finalizado el test...
int funcPloop_aproximation01(double k, struct mgpt *pmgpt);
//

#ifdef __cplusplus
}
#endif

#endif // __MGPT__
