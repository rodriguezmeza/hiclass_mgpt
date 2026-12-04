/*==============================================================================
 NAME: rsd.c				[code for redshift space correlation function - GSM]
 Alejandro Aviles (avilescervantes@gmail.com)
 ================================================================================ 
*/

// CHECAR LAS ESTRUCTURAS CONTRA LAS DEFINIDAS EN mgpt.h
#include "mgpt_structures_fkPT.h"
#include "arrays.h"
#include <float.h>

//#include "rsd.h"

// BEGIN rsd.h
//#include "globaldefs.h"
//#include "protodefs.h"

//local  real Interpolation_nr_local(real k, double kPS[], double pPS[], int nPS, double pPS2[]);

global_rsdmultipoles_fkPT pk_rsd_multipoles(int ii, real b1, real b2,
    real bs2, real b3nl, real alpha0, real alpha2, real alpha4,
    real ctilde, real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt);

local real pk_IR(int ii, real mu, real b1, real b2, real bs2, real b3nl,
            real alpha0, real alpha2, real alpha4, real ctilde,
            real PshotP, real alpha0shot, real alpha2shot);

local real pk_loop(int ii,real mu, real b1, real b2,
    real bs2, real b3nl, real alpha0, real alpha2, real alpha4,
    real ctilde, real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt);
    
local real pk_loop_nw(int ii,real mu, real b1, real b2,
    real bs2, real b3nl, real alpha0, real alpha2, real alpha4,
    real ctilde, real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt);
    
local real A_TNS(real f0, real mu, real I1udd1A, real I2uud1A,
    real I2uud2A, real I3uuu2A, real I3uuu3A);
    
local real D_function(real f0, real mu, real I2uudd1D, real I2uudd2D,
            real I3uuud2D, real I3uuud3D, real I4uuuu2D,
            real I4uuuu3D, real I4uuuu4D);
            
            
local real pk_EFT_IR(int i, real mu, real b1, real b2, real bs2, real b3nl,
            real alpha0, real alpha2, real alpha4, real ctilde,
            real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt);
            
local real pk_ME(int i, real mu, real b1, real b2, real bs2, real b3nl, struct mgpt *pmgpt);
// END rsd.h

int compute_rsdmultipoles(struct mgpt *pmgpt)
{
    stream outstr;
    real aTime;
    int counter, i;
    real k;
// B: MAR:: 2023-mar-01 --
//    real kmin, kmax;
//    int Nk;
	real b1, b2, bs2, b3nl, alpha0, alpha2, alpha4, ctilde;
	real PshotP, alpha0shot, alpha2shot;
		

	b1= pmgpt->b1;
	b2= pmgpt->b2;
	bs2= pmgpt->bs2;
	b3nl= pmgpt->b3nl;
	alpha0= pmgpt->alpha0;
	alpha2= pmgpt->alpha2;
	alpha4= pmgpt->alpha4;
	ctilde= pmgpt->ctilde;
	PshotP= pmgpt->PshotP;
    alpha0shot = pmgpt->alpha0shot;
    alpha2shot = pmgpt->alpha2shot;
 
	
// B: MAR:: 2023-mar-01 --
//	kmin = pmgpt->kmin;
//	kmax = pmgpt->kmax;
//	Nk = pmgpt->Nk;

	
	//~ /* TESTS */
	//~ real pkEFTIR, pkloop, pkloop_nw, pkl, mu, kk,pkkaiser,fk, pkME;
	//~ int ii=40;	
	//~ kk       = kFArrays.kT[ii]; 
	//~ mu=0.5	;
	//~ pkl     = kFArrays.pklT[ii];
	//~ fk	    = kFArrays.fkT[ii];	
	//~ pkEFTIR = pk_EFT_IR(ii, mu, b1, b2, bs2, b3nl, 
			//~ alpha0, alpha2, alpha4, ctilde, 
			//~ PshotP, alpha0shot, alpha2shot);
	//~ pkloop = pk_loop(ii, mu, b1, b2, bs2, b3nl, 
			//~ alpha0, alpha2, alpha4, ctilde, 
			//~ PshotP, alpha0shot, alpha2shot);
	//~ pkloop_nw = pk_loop_nw(ii, mu, b1, b2, bs2, b3nl, 
			//~ alpha0, alpha2, alpha4, ctilde, 
			//~ PshotP, alpha0shot, alpha2shot);
	//~ pkkaiser = rpow(b1 + fk * mu*mu,2) * pkl;
	//~ pkME = pk_ME(ii, mu, b1, b2, bs2, b3nl);
	//~ fprintf(stdout, "\n\nk=%g, mu=%g, pkl=%g, pkKaiser=%g, pk_ME =%g, pkloop=%g, pkIR=%g\n"
	//~ ,kk,mu, pkl,pkkaiser,pkME, pkloop,pkEFTIR)	;	
	//~ /* END TESTS */

    if (pmgpt->nonlinear_mgpt_verbose > 0){
        printf(" -> Report from compute_rsdmultipoles (%d):\n",pmgpt->has_mgpt_fkPT_rsd);
        printf(" -> etaout = %g\n",pmgpt->xstop);
        printf(" -> z = %g\n",pmgpt->zout);
        printf(" -> Dplus = %g\n",pmgpt->Dplus);
        printf(" -> f0 = %g\n",pmgpt->f0);
        printf(" -> 2*sigma_psi = %g  Mpc/h (Lagrangian particles mean displacement)\n",
                pmgpt->particles_meanPath);
    }

    global_rsdmultipoles_fkPT pk_ells;

    if (pmgpt->nonlinear_mgpt_verbose > 0) {
        printf(" -> rsd: ");
        printf("computing... ");
    }
	aTime = second();	

    class_test(pmgpt->Nk < 1, pmgpt->error_message,
               "At least one multipole wavenumber is required.");
    for (i=0; i<pmgpt->Nk; i++) {
        class_test(!isfinite(pmgpt->kFArrays.kT[i]) ||
                   pmgpt->kFArrays.kT[i] <= 0. ||
                   (i > 0 && pmgpt->kFArrays.kT[i] <= pmgpt->kFArrays.kT[i-1]),
                   pmgpt->error_message,
                   "Multipole wavenumbers must be positive and strictly increasing.");
	
		pk_ells = pk_rsd_multipoles(i, b1, b2, bs2, b3nl, 
			alpha0, alpha2, alpha4, ctilde, PshotP, alpha0shot, alpha2shot, pmgpt);
	
        pmgpt->rsd_kfPT.kT[i] = pk_ells.k;
        pmgpt->rsd_kfPT.P0T[i] = pk_ells.P0;
        pmgpt->rsd_kfPT.P2T[i] = pk_ells.P2;
        pmgpt->rsd_kfPT.P4T[i] = pk_ells.P4;
	}

    /* These tables use indices 0..Nk-1, unlike the NR spline routines. */
    if (pmgpt->Nk >= 2) {
        class_call(array_spline_table_lines(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
                   pmgpt->rsd_kfPT.P0T, 1, pmgpt->rsd_kfPT.P0T2,
                   _SPLINE_NATURAL_, pmgpt->error_message),
                   pmgpt->error_message, pmgpt->error_message);
        class_call(array_spline_table_lines(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
                   pmgpt->rsd_kfPT.P2T, 1, pmgpt->rsd_kfPT.P2T2,
                   _SPLINE_NATURAL_, pmgpt->error_message),
                   pmgpt->error_message, pmgpt->error_message);
        class_call(array_spline_table_lines(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
                   pmgpt->rsd_kfPT.P4T, 1, pmgpt->rsd_kfPT.P4T2,
                   _SPLINE_NATURAL_, pmgpt->error_message),
                   pmgpt->error_message, pmgpt->error_message);
    }
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf("...time = %g seconds \n",second()-aTime);
 
    return _SUCCESS_;

}   


global_rsdmultipoles_fkPT pk_rsd_multipoles(int i, real b1, real b2,
			real bs2, real b3nl, 
			real alpha0, real alpha2, real alpha4, real ctilde, 
			real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt)
{
	
    real k, pk_IR; 
    real P0=0.0, P2=0.0, P4=0.0;		
	
    global_rsdmultipoles_fkPT result;
    global_rsdmultipoles_fkPT_ptr rsdfunp = &result;
	
	int NGL, integer;
    real *muGL,*wGL, mu, mu2, w, legP2, legP4;


// B: MAR:: 2023-sep-23 --
//	NGL=6;
    NGL=16;
//E

	muGL=dvector(1,NGL);
	wGL=dvector(1,NGL);
	gauleg(-1.0,1.0,muGL,wGL,NGL);
		

	for(int muii=1; muii<=NGL; muii++)
	{	
			
		mu = muGL[muii];
		w = wGL[muii];
		mu2 = mu*mu;
		
		legP2 = 0.5 * (3.0 * mu2-1.0);
		legP4 = (35.0*mu2*mu2 - 30.0* mu2 +3.0 )/8.0;
			
		pk_IR = pk_EFT_IR(i, mu, b1, b2, bs2, b3nl, 
			alpha0, alpha2, alpha4, ctilde, 
			PshotP, alpha0shot, alpha2shot, pmgpt);
		
		P0 += w*pk_IR* 0.5;
		P2 += w*pk_IR* 5./2.* legP2;
// Debug:: AA se equivocó
//        P4 += w*pk_IR* 7./2.* legP4;
        P4 += w*pk_IR* 9./2.* legP4;

	}; 
					
	k_rsdmultipoles( rsdfunp) = pmgpt->kFArrays.kT[i];
	P0_rsdmultipoles(rsdfunp) = P0;
	P2_rsdmultipoles(rsdfunp) = P2;
	P4_rsdmultipoles(rsdfunp) = P4;
     
    free_dvector(wGL, 1, NGL);
    free_dvector(muGL, 1, NGL);
    return result;
}



	
local real pk_loop(int i, real mu, real b1, real b2, real bs2, real b3nl, 
			real alpha0, real alpha2, real alpha4, real ctilde, 
			real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt)
{
	real k, pkl, P22dd, P22du, P22uu, P13dd, P13du, P13uu, fk;
	real I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A;
	real I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,I4uuuu2D,I4uuuu3D,I4uuuu4D;
	real Pb1b2, Pb1bs2, Pb22, Pb2s2, Pbs22, Pb2theta, Pbs2theta, sigma32pkl; 
	real ATNS, D, PddXloop, PduXloop, PuuXloop; 
	real f0, mu2, sigma2v;
	real pPMEloop, Pctilde, PKaiser, Peft, Pshot, pkloop;
	
	f0 =pmgpt->f0;
	mu2 = mu*mu;
	sigma2v = pmgpt->sigma2v;
		
		k     = pmgpt->kFArrays.kT[i];
		pkl   = pmgpt->kFArrays.pklT[i];
		fk    = pmgpt->kFArrays.fkT[i];
		P22dd = pmgpt->kFArrays.P22ddT[i];
		P22du = pmgpt->kFArrays.P22duT[i];
		P22uu = pmgpt->kFArrays.P22uuT[i];
		P13dd = pmgpt->kFArrays.P13ddT[i];
		P13du = pmgpt->kFArrays.P13duT[i];
		P13uu = pmgpt->kFArrays.P13uuT[i];
		// A 
		I1udd1A  = pmgpt->kFArrays.I1udd1AT[i];
		I2uud1A  = pmgpt->kFArrays.I2uud1AT[i];
		I2uud2A  = pmgpt->kFArrays.I2uud2AT[i];
		I3uuu2A  = pmgpt->kFArrays.I3uuu2AT[i];
		I3uuu3A  = pmgpt->kFArrays.I3uuu3AT[i];
		//  D   
		I2uudd1D = pmgpt->kFArrays.I2uudd1BpCT[i];
		I2uudd2D = pmgpt->kFArrays.I2uudd2BpCT[i];
		I3uuud2D = pmgpt->kFArrays.I3uuud2BpCT[i];
		I3uuud3D = pmgpt->kFArrays.I3uuud3BpCT[i];
		I4uuuu2D = pmgpt->kFArrays.I4uuuu2BpCT[i];
		I4uuuu3D = pmgpt->kFArrays.I4uuuu3BpCT[i];
		I4uuuu4D = pmgpt->kFArrays.I4uuuu4BpCT[i];
		//  Bias
		Pb1b2      = pmgpt->kFArrays.Pb1b2T[i];
		Pb1bs2     = pmgpt->kFArrays.Pb1bs2T[i];
		Pb22       = pmgpt->kFArrays.Pb22T[i];
		Pb2s2      = pmgpt->kFArrays.Pb2s2T[i];
		Pbs22       = pmgpt->kFArrays.Ps22T[i];
		Pb2theta   = pmgpt->kFArrays.Pb2thetaT[i];
		Pbs2theta  = pmgpt->kFArrays.Pbs2thetaT[i];
		sigma32pkl = pmgpt->kFArrays.sigma32PSLT[i];
	
	
	PddXloop = b1*b1 * (P22dd+P13dd) + 2.*b1*b2*Pb1b2 + 2*b1*bs2 * Pb1bs2 
			+ b2*b2 * Pb22 + bs2 * bs2 * Pbs22 + 2.0*b2*bs2 * Pb2s2 
			+ 2.0*b1*b3nl * sigma32pkl;

	PduXloop = b1 * (P22du+P13du) + b2 * Pb2theta + bs2 * Pbs2theta 
			+ b3nl * fk/f0 * sigma32pkl;
	PuuXloop = P22uu+P13uu;
	
	ATNS = rpow(b1,3) * A_TNS(f0/b1, mu, I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A);
	
	D = rpow(b1,4) * D_function(f0/b1, mu, I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,
						I4uuuu2D,I4uuuu3D,I4uuuu4D);

// B: MAR:: 2023-sep-23 --
// Added these three lines
    real GTNS;
    //~ GTNS = rpow(k*mu*f0,2) * sigma2v * (b1*b1  + 2*b1*mu2 * fk
            //~ +  mu2*mu2*fk*fk)* pkl;
    GTNS = 0;
//E

// B: MAR:: 2023-sep-23 --
// Corrected this line
//    pPMEloop = PddXloop + 2.0 * mu2 * f0 * PduXloop
//        + mu2*mu2 * f0*f0 * PuuXloop + ATNS + D;
    pPMEloop = PddXloop + 2.0 * mu2 * f0 * PduXloop
        + mu2*mu2 * f0*f0 * PuuXloop + ATNS + D - GTNS;
//E

	PKaiser = rpow(b1 + mu2 * fk,2 ) * pkl ;
	Pctilde = ctilde * rpow(mu*k*f0,4) *sigma2v*sigma2v * PKaiser;

// B: MAR:: 2023-sep-23 --
// Corrected these lines
//    Peft =(alpha0 + alpha2*mu2 + alpha4*mu2*mu2 ) *k*k*pkl + Pctilde;
//    Pshot= PshotP*(alpha0shot + alpha2shot*k*k*mu2);
    real Legendre2, Legendre4;
    Legendre2=0.5*(-1.0 + 3.0*mu2);
    Legendre4=(3.0 - 30.0*mu2+35.0*mu2*mu2)/8.0;
    Peft =(alpha0 + alpha2*Legendre2 + alpha4*Legendre4)*k*k*pkl/(0.2*0.2)
            + Pctilde;
    Pshot= PshotP*(alpha0shot + alpha2shot*k*k*mu2/(0.2*0.2) );
//E

	pkloop= pPMEloop+Peft+Pshot;
	
	//~ fprintf(stdout,"running %g", pkloop);
	
	return pkloop;					
							
};			




	
local real pk_loop_nw(int i, real mu, real b1, real b2, real bs2, real b3nl, 
			real alpha0, real alpha2, real alpha4, real ctilde, 
			real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt)
{
	real k, pkl_nw, P22dd, P22du, P22uu, P13dd, P13du, P13uu, fk;
	real I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A;
	real I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,I4uuuu2D,I4uuuu3D,I4uuuu4D;
	real Pb1b2, Pb1bs2, Pb22, Pb2s2, Pbs22, Pb2theta, Pbs2theta, sigma32pkl; 
	real ATNS, D, PddXloop, PduXloop, PuuXloop; 
	real f0, mu2, sigma2v;
	real pPMEloop, Pctilde, PKaiser, Peft, Pshot, pkloop_nw;
	
	f0 =pmgpt->f0;
	mu2 = mu*mu;
	sigma2v = pmgpt->sigma2v;
		
		k        = pmgpt->kFArrays_nw.kT[i];
		pkl_nw   = pmgpt->kFArrays_nw.pklT[i];
		fk    = pmgpt->kFArrays_nw.fkT[i];
		P22dd = pmgpt->kFArrays_nw.P22ddT[i];
		P22du = pmgpt->kFArrays_nw.P22duT[i];
		P22uu = pmgpt->kFArrays_nw.P22uuT[i];
		P13dd = pmgpt->kFArrays_nw.P13ddT[i];
		P13du = pmgpt->kFArrays_nw.P13duT[i];
		P13uu = pmgpt->kFArrays_nw.P13uuT[i];
		// A 
		I1udd1A  = pmgpt->kFArrays_nw.I1udd1AT[i];
		I2uud1A  = pmgpt->kFArrays_nw.I2uud1AT[i];
		I2uud2A  = pmgpt->kFArrays_nw.I2uud2AT[i];
		I3uuu2A  = pmgpt->kFArrays_nw.I3uuu2AT[i];
		I3uuu3A  = pmgpt->kFArrays_nw.I3uuu3AT[i];
		//  D   
		I2uudd1D = pmgpt->kFArrays_nw.I2uudd1BpCT[i];
		I2uudd2D = pmgpt->kFArrays_nw.I2uudd2BpCT[i];
		I3uuud2D = pmgpt->kFArrays_nw.I3uuud2BpCT[i];
		I3uuud3D = pmgpt->kFArrays_nw.I3uuud3BpCT[i];
		I4uuuu2D = pmgpt->kFArrays_nw.I4uuuu2BpCT[i];
		I4uuuu3D = pmgpt->kFArrays_nw.I4uuuu3BpCT[i];
		I4uuuu4D = pmgpt->kFArrays_nw.I4uuuu4BpCT[i];
		//  Bias
		Pb1b2      = pmgpt->kFArrays_nw.Pb1b2T[i];
		Pb1bs2     = pmgpt->kFArrays_nw.Pb1bs2T[i];
		Pb22       = pmgpt->kFArrays_nw.Pb22T[i];
		Pb2s2      = pmgpt->kFArrays_nw.Pb2s2T[i];
		Pbs22      = pmgpt->kFArrays_nw.Ps22T[i];
		Pb2theta   = pmgpt->kFArrays_nw.Pb2thetaT[i];
		Pbs2theta  = pmgpt->kFArrays_nw.Pbs2thetaT[i];
		sigma32pkl = pmgpt->kFArrays_nw.sigma32PSLT[i];
	
	
	PddXloop = b1*b1 * (P22dd+P13dd) + 2.*b1*b2*Pb1b2 + 2*b1*bs2 * Pb1bs2 
			+ b2*b2 * Pb22 + bs2 * bs2 * Pbs22 + 2.0*b2*bs2 * Pb2s2 
			+ 2.0*b1*b3nl * sigma32pkl;

	PduXloop = b1 * (P22du+P13du) + b2 * Pb2theta + bs2 * Pbs2theta 
			+ b3nl * fk/f0 * sigma32pkl;
	PuuXloop = P22uu+P13uu;
	
	ATNS = rpow(b1,3) * A_TNS(f0/b1, mu, I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A);
	
	D = rpow(b1,4) * D_function(f0/b1, mu, I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,
						I4uuuu2D,I4uuuu3D,I4uuuu4D);

// B: MAR:: 2023-sep-23 --
    // Added these three lines
        real GTNS;
    //~ GTNS = rpow(k*mu*f0,2) * sigma2v * (b1*b1  + 2*b1*mu2 * fk
            //~ +  mu2*mu2*fk*fk)* pkl_nw;          SAME RESULT
    GTNS = 0;
// and correct this one
//	pPMEloop = PddXloop + 2.0 * mu2 * f0 * PduXloop
//		+ mu2*mu2 * f0*f0 * PuuXloop + ATNS + D;
    pPMEloop = PddXloop + 2.0 * mu2 * f0 * PduXloop
        + mu2*mu2 * f0*f0 * PuuXloop + ATNS + D - GTNS;
//E

	PKaiser = rpow(b1 + mu2 * fk,2 ) * pkl_nw ;
	Pctilde = ctilde * rpow(mu*k*f0,4) *sigma2v*sigma2v * PKaiser;

// B: MAR:: 2023-sep-23 --
//	Peft =(alpha0 + alpha2*mu2 + alpha4*mu2*mu2 ) *k*k*pkl_nw + Pctilde;
//    Pshot= PshotP*(alpha0shot + alpha2shot*k*k*mu2);
    real Legendre2, Legendre4;
    Legendre2=0.5*(-1.0 + 3.0*mu2);
    Legendre4=(3.0 - 30.0*mu2+35.0*mu2*mu2)/8.0;
    Peft =(alpha0 + alpha2*Legendre2 + alpha4*Legendre4 ) *k*k*pkl_nw/(0.2*0.2)
    + Pctilde;
    
    Pshot= PshotP*(alpha0shot + alpha2shot*k*k*mu2/(0.2*0.2) );
//E

	pkloop_nw= pPMEloop+Peft+Pshot;
	
	//~ fprintf(stdout,"running %g", pkloop);
	
	return pkloop_nw;					
							
};			






local real pk_EFT_IR(int i, real mu, real b1, real b2, real bs2, real b3nl, 
			real alpha0, real alpha2, real alpha4, real ctilde, 
			real PshotP, real alpha0shot, real alpha2shot, struct mgpt *pmgpt)
{
    real mu2, f0, k, fk;
    real Sigma2Total, ExpDamp;
    real pk_IR, pkloop_nw, pkloop, pkl, pkl_nw;
    real pkKaiser;


	k       = pmgpt->kFArrays.kT[i];
	pkl     = pmgpt->kFArrays.pklT[i];
	pkl_nw	= pmgpt->kFArrays_nw.pklT[i];
	fk	    = pmgpt->kFArrays.fkT[i];
	f0      = pmgpt->f0;

	mu2=mu*mu;
	
	Sigma2Total = (1 + f0 * mu2* (2. + f0)) * pmgpt->Sigma2
		+ f0*f0 * mu2 * (mu2 - 1.0) * pmgpt->deltaSigma2;
	//~ Sigma2Total=0.0;
	ExpDamp = rexp(-k*k * Sigma2Total);
		
	pkloop = pk_loop(i, mu, b1, b2, bs2, b3nl, 
			alpha0, alpha2, alpha4, ctilde, 
			PshotP, alpha0shot, alpha2shot, pmgpt);
    
	pkloop_nw = pk_loop_nw(i, mu, b1, b2, bs2, b3nl, 
			alpha0, alpha2, alpha4, ctilde, 
			PshotP, alpha0shot, alpha2shot, pmgpt);
    
    //~ pkloop=0.0;
    
	pk_IR = rpow(b1 + fk * mu2,2) * 
			( pkl_nw + ExpDamp * (pkl - pkl_nw) * (1 + k*k*Sigma2Total) ) 
			+ ExpDamp * pkloop + (1. - ExpDamp ) * pkloop_nw;

// B: MAR:: 2023-sep-23 --
// Was uncommented. Now is commented. Not needed... Only to print below
//	pkKaiser = rpow(b1 + fk * mu2,2) * pkl;
//E

	//~ fprintf(stdout, "\n\nk=%g,  pkl=%g, pkKaiser=%g, pkloop=%g, pkIR=%g, inside\n",k,pkl,pkKaiser,pkloop, pk_IR);		
	return pk_IR;			
}




local real A_TNS(real f0, real mu, real I1udd1A, real I2uud1A, 
		real I2uud2A, real I3uuu2A, real I3uuu3A)
{
	real result;
	real mu2, mu4, mu6, f02, f03;
	mu2=mu*mu;
	mu4=mu2*mu2;
	mu6=mu4*mu2;
	f02=f0*f0;
	f03=f02*f0;
	
    result = f0  *  I1udd1A*mu2 
           + f02 * (I2uud1A*mu2 + I2uud2A*mu4)  
		   + f03 * (I3uuu2A*mu4 + I3uuu3A*mu6);
			
	return result;
}


local real D_function(real f0, real mu, real I2uudd1D,real I2uudd2D,
	real I3uuud2D,real I3uuud3D,real I4uuuu2D,real I4uuuu3D,real I4uuuu4D)
{
	real result;
	real mu2, mu4, mu6, mu8, f02,f03,f04;
	mu2=mu*mu;
	mu4=mu2*mu2;
	mu6=mu4*mu2;
	mu8=mu6*mu2;
	f02=f0*f0;
	f03=f02*f0;
	f04=f03*f0;
	
    result = f02*(I2uudd1D*mu2 + I2uudd2D*mu4) + 
		f03*(I3uuud2D*mu4 + I3uuud3D*mu6) + 
		f04*(I4uuuu2D*mu4 + I4uuuu3D*mu6 + I4uuuu4D*mu8);
			
	return result;
}







// NOt used, but is good to have it here
local real pk_ME(int i, real mu, real b1, real b2, real bs2, real b3nl, struct mgpt *pmgpt)
{
	real k, pkl, P22dd, P22du, P22uu, P13dd, P13du, P13uu, fk;
	real I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A;
	real I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,I4uuuu2D,I4uuuu3D,I4uuuu4D;
	real Pb1b2, Pb1bs2, Pb22, Pb2s2, Pbs22, Pb2theta, Pbs2theta, sigma32pkl; 
	real ATNS, D, PddXloop, PduXloop, PuuXloop; 
	real f0, mu2, sigma2v;
	real pPMEloop;
	
	f0 =pmgpt->f0;
	mu2 = mu*mu;
	sigma2v = pmgpt->sigma2v;
		
		k     = pmgpt->kFArrays.kT[i];
		pkl   = pmgpt->kFArrays.pklT[i];
		fk    = pmgpt->kFArrays.fkT[i];
		P22dd = pmgpt->kFArrays.P22ddT[i];
		P22du = pmgpt->kFArrays.P22duT[i];
		P22uu = pmgpt->kFArrays.P22uuT[i];
		P13dd = pmgpt->kFArrays.P13ddT[i];
		P13du = pmgpt->kFArrays.P13duT[i];
		P13uu = pmgpt->kFArrays.P13uuT[i];
		// A 
		I1udd1A  = pmgpt->kFArrays.I1udd1AT[i];
		I2uud1A  = pmgpt->kFArrays.I2uud1AT[i];
		I2uud2A  = pmgpt->kFArrays.I2uud2AT[i];
		I3uuu2A  = pmgpt->kFArrays.I3uuu2AT[i];
		I3uuu3A  = pmgpt->kFArrays.I3uuu3AT[i];
		//  D   
		I2uudd1D = pmgpt->kFArrays.I2uudd1BpCT[i];
		I2uudd2D = pmgpt->kFArrays.I2uudd2BpCT[i];
		I3uuud2D = pmgpt->kFArrays.I3uuud2BpCT[i];
		I3uuud3D = pmgpt->kFArrays.I3uuud3BpCT[i];
		I4uuuu2D = pmgpt->kFArrays.I4uuuu2BpCT[i];
		I4uuuu3D = pmgpt->kFArrays.I4uuuu3BpCT[i];
		I4uuuu4D = pmgpt->kFArrays.I4uuuu4BpCT[i];
		//  Bias
		Pb1b2      = pmgpt->kFArrays.Pb1b2T[i];
		Pb1bs2     = pmgpt->kFArrays.Pb1bs2T[i];
		Pb22       = pmgpt->kFArrays.Pb22T[i];
		Pb2s2      = pmgpt->kFArrays.Pb2s2T[i];
		Pbs22       = pmgpt->kFArrays.Ps22T[i];
		Pb2theta   = pmgpt->kFArrays.Pb2thetaT[i];
		Pbs2theta  = pmgpt->kFArrays.Pbs2thetaT[i];
		sigma32pkl = pmgpt->kFArrays.sigma32PSLT[i];
	
	
	PddXloop = b1*b1 * (P22dd+P13dd) + 2.*b1*b2*Pb1b2 + 2*b1*bs2 * Pb1bs2 
			+ b2*b2 * Pb22 + bs2 * bs2 * Pbs22 + 2.0*b2*bs2 * Pb2s2 
			+ 2.0*b1*b3nl * sigma32pkl;

	PduXloop = b1 * (P22du+P13du) + b2 * Pb2theta + bs2 * Pbs2theta 
			+ b3nl * fk/f0 * sigma32pkl;
	PuuXloop = P22uu+P13uu;
	
	ATNS = rpow(b1,3) * A_TNS(f0/b1, mu, I1udd1A, I2uud1A, I2uud2A, I3uuu2A, I3uuu3A);
	
	D = rpow(b1,4) * D_function(f0/b1, mu, I2uudd1D,I2uudd2D,I3uuud2D,I3uuud3D,
						I4uuuu2D,I4uuuu3D,I4uuuu4D);
						
						
	pPMEloop = PddXloop + 2.0 * mu2 * f0 * PduXloop 
		+ mu2*mu2 * f0*f0 * PuuXloop + ATNS + D;
		
	fprintf(stdout, "\n\nk=%g, mu=%g, PddXloop=%g, PduXloop=%g, PuuXloop =%g, ATNS=%g, D=%g\n"
	,k,mu, PddXloop,PduXloop,PuuXloop, ATNS,D)	;			

	return pPMEloop;
};

// BEGIN BLOCK OF PXD FUNCTIONS
int funcRSDMultipoles(double k, struct mgpt *pmgpt)
{
    int last_index = 0;
    double lower, upper, tolerance, query;

    class_test(pmgpt->has_mgpt == _FALSE_ || pmgpt->has_fkPT_type == _FALSE_ ||
               pmgpt->has_mgpt_fkPT_rsd == _FALSE_ || pmgpt->Nk < 1,
               pmgpt->error_message, "fkPT multipoles have not been computed.");
    lower = pmgpt->rsd_kfPT.kT[0];
    upper = pmgpt->rsd_kfPT.kT[pmgpt->Nk-1];
    tolerance = 16. * DBL_EPSILON * fmax(fabs(lower), fabs(upper));
    class_test(!isfinite(k) || k < lower-tolerance || k > upper+tolerance,
               pmgpt->error_message,
               "k=%g h/Mpc is outside the multipole range [%g, %g].", k, lower, upper);
    query = fmin(upper, fmax(lower, k));
    pmgpt->rsdfunctionsRow[0] = k;
    if (pmgpt->Nk == 1) {
        pmgpt->rsdfunctionsRow[1] = pmgpt->rsd_kfPT.P0T[0];
        pmgpt->rsdfunctionsRow[2] = pmgpt->rsd_kfPT.P2T[0];
        pmgpt->rsdfunctionsRow[3] = pmgpt->rsd_kfPT.P4T[0];
        return _SUCCESS_;
    }
    class_call(array_interpolate_spline(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
               pmgpt->rsd_kfPT.P0T, pmgpt->rsd_kfPT.P0T2, 1, query,
               &last_index, &pmgpt->rsdfunctionsRow[1], 1, pmgpt->error_message),
               pmgpt->error_message, pmgpt->error_message);
    class_call(array_interpolate_spline(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
               pmgpt->rsd_kfPT.P2T, pmgpt->rsd_kfPT.P2T2, 1, query,
               &last_index, &pmgpt->rsdfunctionsRow[2], 1, pmgpt->error_message),
               pmgpt->error_message, pmgpt->error_message);
    class_call(array_interpolate_spline(pmgpt->rsd_kfPT.kT, pmgpt->Nk,
               pmgpt->rsd_kfPT.P4T, pmgpt->rsd_kfPT.P4T2, 1, query,
               &last_index, &pmgpt->rsdfunctionsRow[3], 1, pmgpt->error_message),
               pmgpt->error_message, pmgpt->error_message);
    return _SUCCESS_;
}

// END BLOCK OF PXD FUNCTIONS
