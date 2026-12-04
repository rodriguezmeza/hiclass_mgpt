/*==============================================================================
 MODULE: mglpt_quads.c				[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"

#include "models.h"

global_QRs QsRs_functions_trapezoid(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_trapezoid_LCDM(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_trapezoid3(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_romo(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_romo_LCDM(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_trapezoid3_LCDM(real eta, real ki, struct mgpt *pmgpt);
global_QRs QsRs_functions_trapezoid3_EDSKERNELS(real eta, real ki, struct mgpt *pmgpt);
int quadrature_LCDM(real ki, struct mgpt *pmgpt);
int quadrature_EDSKERNELS(real ki, struct mgpt *pmgpt);
int quadrature(real ki, struct mgpt *pmgpt);

#define QROMBERG     qromo
#define KK  5

#define abskmq      (1.0+rsqr(rr)-2.0*rr*xv)
#define abskmqm     (1.0+rsqr(rr)+2.0*rr*xv)  //Modificacion

#include "mgpt_quads_oth.h"


// BEGIN Qs and Rs

global_QRs QsRs_functions_trapezoid3(real eta, real ki, struct mgpt *pmgpt)
{
    int i, j;
    real KR1, fac;
    global_D2v2_ptr ptmp;
    global_D3v2_ptr ptmpR1;
    real Dpkmin, Dpk;
    //
    real *xxGL, *wwGL;
    real kmin, kmax;
    
    real Q1p, Q2p, Q3p;
    real Q1aA, Q2aA, Q3aA;
    real Q1aB, Q2aB, Q3aB;
    
    real PSLA, PSLB;
    real rmin, rmax;
    real rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    real psl1;
    real KA, KB, KQ1, KQ2, KQ3;
    real KAB;
    real KABm; //Modificacion
    int Nx;
    //
    real ypi, dk;
    //
    real Q8p, Q8aA, Q8aB, KQ8;
    real Q9p, Q9aA, Q9aB, KQ9;
    real Q13p, Q13aA, Q13aB, KQ13;
    
    real QIp, QIaA, QIaB, KQI;
    
    real Q5p, Q5aA, Q5aB, KQ5;
    real Q7p, Q7aA, Q7aB, KQ7;
    real Q11p, Q11aA, Q11aB, KQ11;
    real Q12p, Q12aA, Q12aB, KQ12;
    
    real R2p, R2aA, R2aB, KR2;
    real RIp, RIaA, RIaB, KRI;
    real R1p2p, R1p2aA, R1p2aB, KR1p2;
    
    real R1aA, R1aB, R1p;
    
    
    real *kk, *dkk;
    //
    pointPSTableptr p;
    //
    global_QRs_ptr QRstmp;
    
    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));
    
    kmin = pmgpt->kPS[1];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    if (pmgpt->nquadSteps==1) {
        dk = 0.;
    } else {
        dk = (rlog10(kmax) - rlog10(kmin))/((real)(pmgpt->nquadSteps - 1));
    }
    
    kk=dvector(1,pmgpt->nquadSteps);
    dkk=dvector(1,pmgpt->nquadSteps);
    kk[1] = rpow(10.0,rlog10(kmin));
    for (i=2; i<pmgpt->nquadSteps; i++) {
        ypi = rlog10(kmin) + dk*((real)(i - 1));
        kk[i] = rpow(10.0,ypi);
        dkk[i] = (kk[i]-kk[i-1]);
    }
    
//
// LOOP FOR Q1, Q2, Q3, Q8, Q9, Q13 and QI and
// LOOP FOR Q5
    Q1p = 0.0; Q2p = 0.0; Q3p = 0.0;
    Q1aA = 0.0; Q2aA = 0.0; Q3aA = 0.0;
    Q1aB = 0.0; Q2aB = 0.0; Q3aB = 0.0;
    
    Q8p = 0.0; Q8aA = 0.0; Q8aB = 0.0;
    Q9p = 0.0; Q9aA = 0.0; Q9aB = 0.0;
    Q13p = 0.0; Q13aA = 0.0; Q13aB = 0.0;
    QIp = 0.0; QIaA = 0.0; QIaB = 0.0;
       
    //Modificacion
    Q5p = 0.0; Q5aA = 0.0; Q5aB = 0.0;
    //
    
    //
    PSLA = 0.0;
    rmax = pmgpt->kPS[pmgpt->nPSLT]/ki;
    rmin = pmgpt->kPS[1]/ki;
    Nx=10;
    xxGL=dvector(1,Nx);
    wwGL=dvector(1,Nx);
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
        mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
        if (rr>=0.5)
            mumax = 0.5/rr;
        gauleg(mumin,mumax,xxGL,wwGL,Nx);
        for (j=1; j<=Nx; j++) {
            xv = xxGL[j];
            w = wwGL[j];
            k2 = ki * rsqrt(abskmq);
            ptmp = DsSecondOrder_func(ki, kk[i], k2, pmgpt);
            KA = DA2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KB = DB2D2(ptmp)/( (3.0/7.0)*Dpk1D2(ptmp)*Dpk2D2(ptmp) );
            KQ1 = rsqr(rr)*rsqr(KA + KB*(-1.0+(1.0-rsqr(xv))/abskmq));
            KQ2 = (rr*xv*(1.0-rr*xv)/abskmq)
            *(KA - KB*((rsqr(xv)+rsqr(rr)-2.0*rr*xv)/abskmq));
            KQ3 = rsqr(xv)*rsqr(1.0-rr*xv)/rsqr(abskmq);
            KQI = (rsqr(rr)*(1.0 - rsqr(xv))/abskmq)
            *(KA - KB*( (rsqr(xv) + rsqr(rr) - 2.0*rr*xv)/abskmq));
            KQ8 = rsqr(rr)*(KA - KB*rsqr(-rr+xv)/abskmq);
            KQ9 = rr*xv*(1-rr*xv)/abskmq;
            KQ13 = rsqr(rr);

            KQ5 = (KA - KB*rsqr(-rr+xv)/abskmq)*0.5*(rr*xv + rr*rr*(1.-rr*xv)/abskmq );
//
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q1aB += w*KQ1*psl;
            Q2aB += w*KQ2*psl;
            Q3aB += w*KQ3*psl;
            Q8aB += w*KQ8*psl;
            Q9aB += w*KQ9*psl;
            Q13aB += w*KQ13*psl;
            QIaB += w*KQI*psl;

            Q5aB += w*KQ5*psl;
//
        }
        Q1p += dkk[i]*(Q1aA*PSLA + Q1aB*PSLB)/2.0;
        Q2p += dkk[i]*(Q2aA*PSLA + Q2aB*PSLB)/2.0;
        Q3p += dkk[i]*(Q3aA*PSLA + Q3aB*PSLB)/2.0;
        Q8p += dkk[i]*(Q8aA*PSLA + Q8aB*PSLB)/2.0;
        Q9p += dkk[i]*(Q9aA*PSLA + Q9aB*PSLB)/2.0;
        Q13p += dkk[i]*(Q13aA*PSLA + Q13aB*PSLB)/2.0;
        QIp += dkk[i]*(QIaA*PSLA + QIaB*PSLB)/2.0;
        Q1aA = Q1aB;
        Q2aA = Q2aB;
        Q3aA = Q3aB;
        Q8aA = Q8aB;
        Q9aA = Q9aB;
        Q13aA = Q13aB;
        QIaA = QIaB;
        Q1aB = 0.0;
        Q2aB = 0.0;
        Q3aB = 0.0;
        Q8aB = 0.0;
        Q9aB = 0.0;
        Q13aB = 0.0;
        QIaB = 0.0;

        Q5p     += dkk[i]*(Q5aA*PSLA + Q5aB*PSLB)/2.0;
        Q5aA = Q5aB; 
        Q5aB = 0.0; 
//
        PSLA = PSLB;
    }
    Q1p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q2p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q3p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q8p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q9p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q13p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    QIp *= 2.0*(rpow(ki,3)/FOURPI2)/ki;

    Q5p     *= 2.0*(rpow(ki,3.0)/FOURPI2)/ki;
//

    free_dvector(wwGL,1,Nx);
    free_dvector(xxGL,1,Nx);
//
// LOOP FOR Q7, Q11 and Q12 and
    Q7p = 0.0; Q7aA = 0.0; Q7aB = 0.0;
    Q11p = 0.0; Q11aA = 0.0; Q11aB = 0.0;
    Q12p = 0.0; Q12aA = 0.0; Q12aB = 0.0;
    PSLA = 0.0;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        for (j=1; j<=nGL(pmgpt->pGL); j++) {
            xv = xGL(pmgpt->pGL)[j];
            w = wGL(pmgpt->pGL)[j];
            k2 = ki * rsqrt(abskmq);
            KQ7 = rsqr(xv)*(1-rr*xv)/abskmq;
            KQ11 = rsqr(xv);
            KQ12 = rr*xv;
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q7aB += w*KQ7*psl;
            Q11aB += w*KQ11*psl;
            Q12aB += w*KQ12*psl;
        }
        Q7p     += dkk[i]*(Q7aA*PSLA + Q7aB*PSLB)/(2.0*ki);
        Q11p    += dkk[i]*(Q11aA*PSLA + Q11aB*PSLB)/(2.0*ki);
        Q12p    += dkk[i]*(Q12aA*PSLA + Q12aB*PSLB)/(2.0*ki);
        Q7aA = Q7aB; Q11aA = Q11aB; Q12aA = Q12aB;
        PSLA = PSLB;
        Q7aB = 0.0; Q11aB = 0.0; Q12aB = 0.0;
    }
    Q7p     *= (rpow(ki,3.0)/FOURPI2);
    Q11p    *= (rpow(ki,3.0)/FOURPI2);
    Q12p    *= (rpow(ki,3.0)/FOURPI2);
//
// LOOP FOR R1
// and FOR R2, RI and R1p2
    R1p = 0.0; R1aA = 0.0; R1aB = 0.0;
    R2p = 0.0; R2aA = 0.0; R2aB = 0.0;
    RIp = 0.0; RIaA = 0.0; RIaB = 0.0;
    R1p2p = 0.0; R1p2aA = 0.0; R1p2aB = 0.0;
//
    Nx=10;
    xxGL=dvector(1,Nx);
    wwGL=dvector(1,Nx);
    gauleg(-1.,1.,xxGL,wwGL,Nx);
//
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
//
        for (j=1; j<=Nx/2; j++) {
            xv = xxGL[j];
            w = wwGL[j];
//
            ptmpR1 = DsThirdOrder_func(-xv, ki, kk[i], pmgpt);
            KR1 = rsqr(rr)*(21.0/10.0)*D3symmD3(ptmpR1)
                /( DpkD3(ptmpR1)*DppD3(ptmpR1)*DppD3(ptmpR1) );

            KAB=  D2fD3(ptmpR1)/( (3.0/7.0)*DpkD3(ptmpR1)*DppD3(ptmpR1));
            KABm  = D2mfD3(ptmpR1)/( (3.0/7.0)*DpkD3(ptmpR1)*DppD3(ptmpR1));
            KR2   = ( rr*xv*(1.0-rr*xv)/abskmq )*KAB + ( -rr*xv*(1.0+rr*xv)/abskmqm )*KABm;
            KRI   = ( rsqr(rr)*(1.0-rsqr(xv))/abskmq )*KAB + ( rsqr(rr)*(1.0-rsqr(xv))/abskmqm )*KABm;
            KR1p2 = ( rsqr(rr)*(1.0-rr*xv)/abskmq )*KAB + ( rsqr(rr)*(1.0+rr*xv)/abskmqm )*KABm;
//
            psl = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            R1aB += w*KR1*psl;
            R2aB += w*KR2*psl;
            R1p2aB += w*KR1p2*psl;
            RIaB += w*KRI*psl;
        }
        R1p += 2.0*dkk[i]*( R1aA + R1aB )/(2.0*ki);
        R1aA = R1aB;
        R1aB = 0.0;
        R2p     += dkk[i]*(R2aA + R2aB)/(2.0*ki);
        RIp     += dkk[i]*(RIaA + RIaB)/(2.0*ki);
        R1p2p   += dkk[i]*(R1p2aA + R1p2aB)/(2.0*ki);
        R2aA = R2aB; RIaA = RIaB; R1p2aA = R1p2aB;
        R2aB = 0.0; RIaB = 0.0; R1p2aB = 0.0;   
    }
    psl1 = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R1p *= (rpow(ki,3.0)/FOURPI2)*psl1;
    R2p *= (rpow(ki,3.0)/FOURPI2)*psl1;
    RIp *= (rpow(ki,3.0)/FOURPI2)*psl1;
    R1p2p *= (rpow(ki,3.0)/FOURPI2)*psl1;
//
    free_dvector(wwGL,1,Nx);
    free_dvector(xxGL,1,Nx);
//
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)     = Q13p;
    QI(QRstmp)      = QIp;
    
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)     = Q11p;
    Q12(QRstmp)     = Q12p;
    
    R2(QRstmp)      = R2p;
    RI(QRstmp)      = RIp;
    R1p2(QRstmp)    = R1p2p;
    R1(QRstmp)      = R1p;
    
    free_dvector(dkk,1,pmgpt->nquadSteps);
    free_dvector(kk,1,pmgpt->nquadSteps);
    
    return *QRstmp;
}

global_QRs QsRs_functions_trapezoid3_LCDM(real eta, real ki, struct mgpt *pmgpt)
{
    int i, j;
    real KR1, fac;
    global_D2v2_ptr ptmp;
    real Dpkmin, Dpk;
//
    real *xxGL, *wwGL;
    real kmin, kmax;
    
    real Q1p, Q2p, Q3p;
    real Q1aA, Q2aA, Q3aA;
    real Q1aB, Q2aB, Q3aB;
    
    real PSLA, PSLB;
    real rmin, rmax;
    real rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    real psl1;
    real KA, KB, KQ1, KQ2, KQ3;
    real KAB;
    int Nx;
//
    real ypi, dk;
//
    real Q8p, Q8aA, Q8aB, KQ8;
    real Q9p, Q9aA, Q9aB, KQ9;
    real Q13p, Q13aA, Q13aB, KQ13;
    
    real QIp, QIaA, QIaB, KQI;
    
    real Q5p, Q5aA, Q5aB, KQ5;
    real Q7p, Q7aA, Q7aB, KQ7;
    real Q11p, Q11aA, Q11aB, KQ11;
    real Q12p, Q12aA, Q12aB, KQ12;
    
    real R2p, R2aA, R2aB, KR2;
    real RIp, RIaA, RIaB, KRI;
    real R1p2p, R1p2aA, R1p2aB, KR1p2;
    
    real R1aA, R1aB, R1p;
    
    real *kk, *dkk;
    //
    pointPSTableptr p;
    //
    global_QRs_ptr QRstmp;
    
    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));
    
    kmin = pmgpt->kPS[1];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    if (pmgpt->nquadSteps==1) {
        dk = 0.;
    } else {
        dk = (rlog10(kmax) - rlog10(kmin))/((real)(pmgpt->nquadSteps - 1));
    }
    
    kk=dvector(1,pmgpt->nquadSteps);
    dkk=dvector(1,pmgpt->nquadSteps);
    kk[1] = rpow(10.0,rlog10(kmin));
    for (i=2; i<pmgpt->nquadSteps; i++) {
        ypi = rlog10(kmin) + dk*((real)(i - 1));
        kk[i] = rpow(10.0,ypi);
        dkk[i] = (kk[i]-kk[i-1]);
    }
//
// LOOP FOR Q1, Q2, Q3, Q8, Q9, Q13 and QI
    Q1p = 0.0; Q2p = 0.0; Q3p = 0.0;
    Q1aA = 0.0; Q2aA = 0.0; Q3aA = 0.0;
    Q1aB = 0.0; Q2aB = 0.0; Q3aB = 0.0;
    
    Q8p = 0.0; Q8aA = 0.0; Q8aB = 0.0;
    Q9p = 0.0; Q9aA = 0.0; Q9aB = 0.0;
    Q13p = 0.0; Q13aA = 0.0; Q13aB = 0.0;
    QIp = 0.0; QIaA = 0.0; QIaB = 0.0;
//
    PSLA = 0.0;
    rmax = kmax/ki;
    rmin = kmin/ki;
    Nx=10;
    xxGL=dvector(1,Nx);
    wwGL=dvector(1,Nx);
    double Gamma2;
    double Gamma3;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
        mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
        if (rr>=0.5)
            mumax = 0.5/rr;
        gauleg(mumin,mumax,xxGL,wwGL,Nx);
//
        for (j=1; j<=Nx; j++) {
            xv = xxGL[j];
            w = wwGL[j];
            k2 = ki * rsqrt(abskmq);
            KA = pmgpt->KA_LCDM;
            KB = KA;
            Gamma2 = KA*(1.0-xv*xv) /  abskmq;
            Gamma3 = (KA - KB*((rsqr(xv)+rsqr(rr)-2.0*rr*xv)/abskmq));
            KQ1 = rsqr(rr)*Gamma2*Gamma2;
            KQ2 = (rr*xv*(1.0-rr*xv)/abskmq) * Gamma3;
            KQ3 = rsqr(xv)*rsqr(1.0-rr*xv)/rsqr(abskmq);
            KQI = (rsqr(rr)*(1.0 - rsqr(xv))/abskmq) * Gamma3;
            KQ8 = rsqr(rr)*Gamma2;
            KQ9 = rr*xv*(1-rr*xv)/abskmq;
            KQ13 = rsqr(rr);
            //
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q1aB += w*KQ1*psl;
            Q2aB += w*KQ2*psl;
            Q3aB += w*KQ3*psl;
            Q8aB += w*KQ8*psl;
            Q9aB += w*KQ9*psl;
            Q13aB += w*KQ13*psl;
            QIaB += w*KQI*psl;
        }
        Q1p += dkk[i]*(Q1aA*PSLA + Q1aB*PSLB)/2.0;
        Q2p += dkk[i]*(Q2aA*PSLA + Q2aB*PSLB)/2.0;
        Q3p += dkk[i]*(Q3aA*PSLA + Q3aB*PSLB)/2.0;
        Q8p += dkk[i]*(Q8aA*PSLA + Q8aB*PSLB)/2.0;
        Q9p += dkk[i]*(Q9aA*PSLA + Q9aB*PSLB)/2.0;
        Q13p += dkk[i]*(Q13aA*PSLA + Q13aB*PSLB)/2.0;
        QIp += dkk[i]*(QIaA*PSLA + QIaB*PSLB)/2.0;
        Q1aA = Q1aB;
        Q2aA = Q2aB;
        Q3aA = Q3aB;
        Q8aA = Q8aB;
        Q9aA = Q9aB;
        Q13aA = Q13aB;
        QIaA = QIaB;
        Q1aB = 0.0;
        Q2aB = 0.0;
        Q3aB = 0.0;
        Q8aB = 0.0;
        Q9aB = 0.0;
        Q13aB = 0.0;
        QIaB = 0.0;
        PSLA = PSLB;
    }
    Q1p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q2p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q3p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q8p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q9p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q13p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    QIp *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    free_dvector(wwGL,1,Nx);
    free_dvector(xxGL,1,Nx);
//
// LOOP FOR Q5, Q7, Q11 and Q12 and
    Q5p = 0.0; Q5aA = 0.0; Q5aB = 0.0;
    Q7p = 0.0; Q7aA = 0.0; Q7aB = 0.0;
    Q11p = 0.0; Q11aA = 0.0; Q11aB = 0.0;
    Q12p = 0.0; Q12aA = 0.0; Q12aB = 0.0;
    PSLA = 0.0;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        for (j=1; j<=nGL(pmgpt->pGL); j++) {
            xv = xGL(pmgpt->pGL)[j];
            w = wGL(pmgpt->pGL)[j];
            k2 = ki * rsqrt(abskmq);
            KA = pmgpt->KA_LCDM;
            KB = KA;
            KQ5 = rr*xv*(KA - KB*rsqr(-rr+xv)/abskmq);
            KQ7 = rsqr(xv)*(1-rr*xv)/abskmq;
            KQ11 = rsqr(xv);
            KQ12 = rr*xv;
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q5aB += w*KQ5*psl;
            Q7aB += w*KQ7*psl;
            Q11aB += w*KQ11*psl;
            Q12aB += w*KQ12*psl;
        }
        Q5p     += dkk[i]*(Q5aA*PSLA + Q5aB*PSLB)/(2.0*ki);
        Q7p     += dkk[i]*(Q7aA*PSLA + Q7aB*PSLB)/(2.0*ki);
        Q11p    += dkk[i]*(Q11aA*PSLA + Q11aB*PSLB)/(2.0*ki);
        Q12p    += dkk[i]*(Q12aA*PSLA + Q12aB*PSLB)/(2.0*ki);
        Q5aA = Q5aB; Q7aA = Q7aB; Q11aA = Q11aB; Q12aA = Q12aB;
        PSLA = PSLB;
        Q5aB = 0.0; Q7aB = 0.0; Q11aB = 0.0; Q12aB = 0.0;
    }
    Q5p     *= (rpow(ki,3.0)/FOURPI2);
    Q7p     *= (rpow(ki,3.0)/FOURPI2);
    Q11p    *= (rpow(ki,3.0)/FOURPI2);
    Q12p    *= (rpow(ki,3.0)/FOURPI2);
//
// LOOP FOR R2, RI and R1p2
    R2p = 0.0; R2aA = 0.0; R2aB = 0.0;
    RIp = 0.0; RIaA = 0.0; RIaB = 0.0;
    R1p2p = 0.0; R1p2aA = 0.0; R1p2aB = 0.0;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        for (j=1; j<=nGL(pmgpt->pGL); j++) {
            xv = xGL(pmgpt->pGL)[j];
            w = wGL(pmgpt->pGL)[j];
            k2 = ki * rsqrt(abskmq);
            KA = pmgpt->KA_LCDM;
            KB = KA;
            KAB = KA - KB*rsqr(xv);
            KR2 = ( rr*xv*(1.0-rr*xv)/abskmq )*KAB;
            KRI = ( rsqr(rr)*(1.0-rsqr(xv))/abskmq )*KAB;
            KR1p2 = ( rsqr(rr)*(1.0-rr*xv)/abskmq )*KAB;
            psl = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            R2aB += w*KR2*psl;
            R1p2aB += w*KR1p2*psl;
            RIaB += w*KRI*psl;
        }
        R2p     += dkk[i]*(R2aA + R2aB)/(2.0*ki);
        RIp     += dkk[i]*(RIaA + RIaB)/(2.0*ki);
        R1p2p   += dkk[i]*(R1p2aA + R1p2aB)/(2.0*ki);
        R2aA = R2aB; RIaA = RIaB; R1p2aA = R1p2aB;
        R2aB = 0.0; RIaB = 0.0; R1p2aB = 0.0;
    }
    fac = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R2p *= (rpow(ki,3.0)/FOURPI2)*fac;
    RIp *= (rpow(ki,3.0)/FOURPI2)*fac;
    R1p2p *= (rpow(ki,3.0)/FOURPI2)*fac;
//
// LOOP FOR R1
    R1p = 0.0; R1aA = 0.0; R1aB = 0.0;
// Addition to local GL quad...
    Nx=10;
    xxGL=dvector(1,Nx);
    wwGL=dvector(1,Nx);
    gauleg(-1.,1.,xxGL,wwGL,Nx);
//
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
//
        for (j=1; j<=Nx/2; j++) {
            xv = xxGL[j];
            w = wwGL[j];
            KR1 = rsqr(rr)*pmgpt->KR1_LCDM;
            psl = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            R1aB += w*KR1*psl;
        }
        R1p += 2.0*dkk[i]*( R1aA + R1aB )/(2.0*ki);
        R1aA = R1aB;
        R1aB = 0.0;
    }
    psl1 = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R1p *= (rpow(ki,3.0)/FOURPI2)*psl1;
//
    free_dvector(wwGL,1,Nx);
    free_dvector(xxGL,1,Nx);
//
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)     = Q13p;
    QI(QRstmp)      = QIp;
    
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)     = Q11p;
    Q12(QRstmp)     = Q12p;
    
    R2(QRstmp)      = R2p;
    RI(QRstmp)      = RIp;
    R1p2(QRstmp)    = R1p2p;
    R1(QRstmp)      = R1p;
    
    free_dvector(dkk,1,pmgpt->nquadSteps);
    free_dvector(kk,1,pmgpt->nquadSteps);
    
    return *QRstmp;
}

global_QRs QsRs_functions_trapezoid3_EDSKERNELS(real eta, real ki, struct mgpt *pmgpt)
{
    int i, j;
    real KR1, fac;
    global_D2v2_ptr ptmp;
    real Dpkmin, Dpk;
//
    real *xxGL, *wwGL;
    real kmin, kmax;
    
    real Q1p, Q2p, Q3p;
    real Q1aA, Q2aA, Q3aA;
    real Q1aB, Q2aB, Q3aB;
    
    real PSLA, PSLB;
    real rmin, rmax;
    real rr, deltar;
    real mumin, mumax;
    real xv, w, k2, psl;
    real psl1;
    real KA, KB, KQ1, KQ2, KQ3;
    real KAB;
    int Nx;
//
    real ypi, dk;
//
    real Q8p, Q8aA, Q8aB, KQ8;
    real Q9p, Q9aA, Q9aB, KQ9;
    real Q13p, Q13aA, Q13aB, KQ13;
    
    real QIp, QIaA, QIaB, KQI;
    
    real Q5p, Q5aA, Q5aB, KQ5;
    real Q7p, Q7aA, Q7aB, KQ7;
    real Q11p, Q11aA, Q11aB, KQ11;
    real Q12p, Q12aA, Q12aB, KQ12;
    
    real R2p, R2aA, R2aB, KR2;
    real RIp, RIaA, RIaB, KRI;
    real R1p2p, R1p2aA, R1p2aB, KR1p2;
    
    real R1aA, R1aB, R1p;
    
    real *kk, *dkk;
    //
    pointPSTableptr p;
    //
    global_QRs_ptr QRstmp;
    
    QRstmp = (global_QRs_ptr) allocate(1 * sizeof(global_QRs));
    
    kmin = pmgpt->kPS[1];
    kmax = pmgpt->kPS[pmgpt->nPSLT];
    if (pmgpt->nquadSteps==1) {
        dk = 0.;
    } else {
        dk = (rlog10(kmax) - rlog10(kmin))/((real)(pmgpt->nquadSteps - 1));
    }
    
    kk=dvector(1,pmgpt->nquadSteps);
    dkk=dvector(1,pmgpt->nquadSteps);
    kk[1] = rpow(10.0,rlog10(kmin));
    for (i=2; i<pmgpt->nquadSteps; i++) {
        ypi = rlog10(kmin) + dk*((real)(i - 1));
        kk[i] = rpow(10.0,ypi);
        dkk[i] = (kk[i]-kk[i-1]);
    }
//
// LOOP FOR Q1, Q2, Q3, Q8, Q9, Q13 and QI
    Q1p = 0.0; Q2p = 0.0; Q3p = 0.0;
    Q1aA = 0.0; Q2aA = 0.0; Q3aA = 0.0;
    Q1aB = 0.0; Q2aB = 0.0; Q3aB = 0.0;
    
    Q8p = 0.0; Q8aA = 0.0; Q8aB = 0.0;
    Q9p = 0.0; Q9aA = 0.0; Q9aB = 0.0;
    Q13p = 0.0; Q13aA = 0.0; Q13aB = 0.0;
    QIp = 0.0; QIaA = 0.0; QIaB = 0.0;
//
    PSLA = 0.0;
    rmax = kmax/ki;
    rmin = kmin/ki;
    Nx=10;
    xxGL=dvector(1,Nx);
    wwGL=dvector(1,Nx);
    double Gamma2;
    double Gamma3;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        mumin = MYMAX(-1.0, (1.0 + rsqr(rr) - rsqr(rmax))/(2.0*rr));
        mumax = MYMIN( 1.0, (1.0 + rsqr(rr) - rsqr(rmin))/(2.0*rr));
        if (rr>=0.5)
            mumax = 0.5/rr;
        gauleg(mumin,mumax,xxGL,wwGL,Nx);
//
        for (j=1; j<=Nx; j++) {
            xv = xxGL[j];
            w = wwGL[j];
            k2 = ki * rsqrt(abskmq);
            KA = pmgpt->KA_EDSKERNELS;
            KB = KA;
            Gamma2 = KA*(1.0-xv*xv) /  abskmq;
            KQ1 = rsqr(rr)*Gamma2*Gamma2;
            KQ2 = (rr*xv*(1.0-rr*xv)/abskmq) * Gamma2;     // Gamma3
            KQ3 = rsqr(xv)*rsqr(1.0-rr*xv)/rsqr(abskmq);
            KQI = (rsqr(rr)*(1.0 - rsqr(xv))/abskmq) * Gamma2;   // Gamma3
            KQ8 = rsqr(rr)*Gamma2;
            KQ9 = rr*xv*(1-rr*xv)/abskmq;
            KQ13 = rsqr(rr);
//
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q1aB += w*KQ1*psl;
            Q2aB += w*KQ2*psl;
            Q3aB += w*KQ3*psl;
            Q8aB += w*KQ8*psl;
            Q9aB += w*KQ9*psl;
            Q13aB += w*KQ13*psl;
            QIaB += w*KQI*psl;
        }
        Q1p += dkk[i]*(Q1aA*PSLA + Q1aB*PSLB)/2.0;
        Q2p += dkk[i]*(Q2aA*PSLA + Q2aB*PSLB)/2.0;
        Q3p += dkk[i]*(Q3aA*PSLA + Q3aB*PSLB)/2.0;
        Q8p += dkk[i]*(Q8aA*PSLA + Q8aB*PSLB)/2.0;
        Q9p += dkk[i]*(Q9aA*PSLA + Q9aB*PSLB)/2.0;
        Q13p += dkk[i]*(Q13aA*PSLA + Q13aB*PSLB)/2.0;
        QIp += dkk[i]*(QIaA*PSLA + QIaB*PSLB)/2.0;
        Q1aA = Q1aB;
        Q2aA = Q2aB;
        Q3aA = Q3aB;
        Q8aA = Q8aB;
        Q9aA = Q9aB;
        Q13aA = Q13aB;
        QIaA = QIaB;
        Q1aB = 0.0;
        Q2aB = 0.0;
        Q3aB = 0.0;
        Q8aB = 0.0;
        Q9aB = 0.0;
        Q13aB = 0.0;
        QIaB = 0.0;
        PSLA = PSLB;
    }
    Q1p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q2p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q3p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q8p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q9p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    Q13p *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    QIp *= 2.0*(rpow(ki,3)/FOURPI2)/ki;
    free_dvector(wwGL,1,Nx);
    free_dvector(xxGL,1,Nx);
//
// LOOP FOR Q5, Q7, Q11 and Q12 and
    Q5p = 0.0; Q5aA = 0.0; Q5aB = 0.0;
    Q7p = 0.0; Q7aA = 0.0; Q7aB = 0.0;
    Q11p = 0.0; Q11aA = 0.0; Q11aB = 0.0;
    Q12p = 0.0; Q12aA = 0.0; Q12aB = 0.0;
// LOOP FOR R2, RI and R1p2
    R2p = 0.0; R2aA = 0.0; R2aB = 0.0;
    RIp = 0.0; RIaA = 0.0; RIaB = 0.0;
    R1p2p = 0.0; R1p2aA = 0.0; R1p2aB = 0.0;
    PSLA = 0.0;
// LOOP FOR R1
    R1p = 0.0; R1aA = 0.0; R1aB = 0.0;
    for (i=2; i<pmgpt->nquadSteps; i++) {
        rr = kk[i]/ki;
        PSLB = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
        for (j=1; j<=nGL(pmgpt->pGL); j++) {
            xv = xGL(pmgpt->pGL)[j];
            w = wGL(pmgpt->pGL)[j];
            k2 = ki * rsqrt(abskmq);
            KA = pmgpt->KA_EDSKERNELS;
            KB = KA;
            KQ5 = rr*xv*(KA - KB*rsqr(-rr+xv)/abskmq);
            KQ7 = rsqr(xv)*(1-rr*xv)/abskmq;
            KQ11 = rsqr(xv);
            KQ12 = rr*xv;
            psl = psInterpolation_nr(k2, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            Q5aB += w*KQ5*psl;
            Q7aB += w*KQ7*psl;
            Q11aB += w*KQ11*psl;
            Q12aB += w*KQ12*psl;
// R2, RI and R1p2
            KAB = KA - KB*rsqr(xv);
            KR2 = ( rr*xv*(1.0-rr*xv)/abskmq )*KAB;
            KRI = ( rsqr(rr)*(1.0-rsqr(xv))/abskmq )*KAB;
            KR1p2 = ( rsqr(rr)*(1.0-rr*xv)/abskmq )*KAB;
            psl = psInterpolation_nr(kk[i], pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
            R2aB += w*KR2*psl;
            R1p2aB += w*KR1p2*psl;
            RIaB += w*KRI*psl;
// LOOP FOR R1
            KR1 = rsqr(rr)*pmgpt->KR1_EDSKERNELS;
            R1aB += w*KR1*psl;
//
        }
        Q5p     += dkk[i]*(Q5aA*PSLA + Q5aB*PSLB)/(2.0*ki);
        Q7p     += dkk[i]*(Q7aA*PSLA + Q7aB*PSLB)/(2.0*ki);
        Q11p    += dkk[i]*(Q11aA*PSLA + Q11aB*PSLB)/(2.0*ki);
        Q12p    += dkk[i]*(Q12aA*PSLA + Q12aB*PSLB)/(2.0*ki);
        Q5aA = Q5aB; Q7aA = Q7aB; Q11aA = Q11aB; Q12aA = Q12aB;
        PSLA = PSLB;
        Q5aB = 0.0; Q7aB = 0.0; Q11aB = 0.0; Q12aB = 0.0;
// R2, RI and R1p2
        R2p     += dkk[i]*(R2aA + R2aB)/(2.0*ki);
        RIp     += dkk[i]*(RIaA + RIaB)/(2.0*ki);
        R1p2p   += dkk[i]*(R1p2aA + R1p2aB)/(2.0*ki);
        R2aA = R2aB; RIaA = RIaB; R1p2aA = R1p2aB;
        R2aB = 0.0; RIaB = 0.0; R1p2aB = 0.0;
// LOOP FOR R1
        R1p += 2.0*dkk[i]*( R1aA + R1aB )/(2.0*ki);
        R1aA = R1aB;
        R1aB = 0.0;
//
    }
    Q5p     *= (rpow(ki,3.0)/FOURPI2);
    Q7p     *= (rpow(ki,3.0)/FOURPI2);
    Q11p    *= (rpow(ki,3.0)/FOURPI2);
    Q12p    *= (rpow(ki,3.0)/FOURPI2);
// R2, RI and R1p2
    fac = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R2p *= (rpow(ki,3.0)/FOURPI2)*fac;
    RIp *= (rpow(ki,3.0)/FOURPI2)*fac;
    R1p2p *= (rpow(ki,3.0)/FOURPI2)*fac;
// LOOP FOR R1
    psl1 = psInterpolation_nr(ki, pmgpt->kPS, pmgpt->pPS, pmgpt->nPSLT, pmgpt);
    R1p *= (rpow(ki,3.0)/FOURPI2)*psl1;
//
    etaQRs(QRstmp) = eta;
    kQRs(QRstmp)    = ki;
    
    Q1(QRstmp)      = Q1p;
    Q2(QRstmp)      = Q2p;
    Q3(QRstmp)      = Q3p;
    Q8(QRstmp)      = Q8p;
    Q9(QRstmp)      = Q9p;
    Q13(QRstmp)     = Q13p;
    QI(QRstmp)      = QIp;
    
    Q5(QRstmp)      = Q5p;
    Q7(QRstmp)      = Q7p;
    Q11(QRstmp)     = Q11p;
    Q12(QRstmp)     = Q12p;
    
    R2(QRstmp)      = R2p;
    RI(QRstmp)      = RIp;
    R1p2(QRstmp)    = R1p2p;
    R1(QRstmp)      = R1p;
    
    free_dvector(dkk,1,pmgpt->nquadSteps);
    free_dvector(kk,1,pmgpt->nquadSteps);
    
    return *QRstmp;
}

// END Qs and Rs


global_QRs qrs;

global_QRs QsRs_functions_driver(real eta, real ki, struct mgpt *pmgpt)
{
    quadrature(ki, pmgpt);
    return qrs;
}

global_QRs QsRs_functions_driver_LCDM(real eta, real ki, struct mgpt *pmgpt)
{
    quadrature_LCDM(ki, pmgpt);
    return qrs;
}

global_QRs QsRs_functions_driver_EDSKERNELS(real eta, real ki, struct mgpt *pmgpt)
{
    quadrature_EDSKERNELS(ki, pmgpt);
    return qrs;
}

#define ROMO 1
#define NULLMETHOD 0
#define TRAPEZOID3 5

int quadrature(real ki, struct mgpt *pmgpt)
{
    switch (pmgpt->quadmethod_int) {
        case ROMO:
            qrs = QsRs_functions_romo(pmgpt->xstop, ki, pmgpt);
            break;
//
        case TRAPEZOID3:
            qrs = QsRs_functions_trapezoid3(pmgpt->xstop, ki, pmgpt);
            break;
//
        case NULLMETHOD:
            qrs = QsRs_functions_trapezoid3(pmgpt->xstop, ki, pmgpt);
            break;
//
        default:
            qrs = QsRs_functions_trapezoid3(pmgpt->xstop, ki, pmgpt);
            break;
    }

    return _SUCCESS_;
}

int quadrature_LCDM(real ki, struct mgpt *pmgpt)
{
    switch (pmgpt->quadmethod_int) {
        case ROMO:
            qrs = QsRs_functions_romo_LCDM(pmgpt->xstop, ki, pmgpt);
            break;
//
        case TRAPEZOID3:
            qrs = QsRs_functions_trapezoid3_LCDM(pmgpt->xstop, ki, pmgpt);
            break;
//
        case NULLMETHOD:
            qrs = QsRs_functions_trapezoid3_LCDM(pmgpt->xstop, ki, pmgpt);
            break;
//
        default:
            qrs = QsRs_functions_trapezoid3_LCDM(pmgpt->xstop, ki, pmgpt);
            break;
    }

    return _SUCCESS_;
}

int quadrature_EDSKERNELS(real ki, struct mgpt *pmgpt)
{
    switch (pmgpt->quadmethod_int) {
        case TRAPEZOID3:
            qrs = QsRs_functions_trapezoid3_EDSKERNELS(pmgpt->xstop, ki, pmgpt);
            break;
//
        case NULLMETHOD:
            qrs = QsRs_functions_trapezoid3_EDSKERNELS(pmgpt->xstop, ki, pmgpt);
            break;
//
        default:
            qrs = QsRs_functions_trapezoid3_LCDM(pmgpt->xstop, ki, pmgpt);
            break;
    }

    return _SUCCESS_;
}

int quadraturemethod_string_to_int(string method_str,int *method_int, struct mgpt *pmgpt)
{
    *method_int=-1;
    if (strcmp(method_str,"romberg") == 0) {
        *method_int = ROMO;
        strcpy(pmgpt->quadraturemethod_comment, "romberg open quadrature method");
    }
//
    if (strcmp(method_str,"trapezoid3") == 0) {
        *method_int = TRAPEZOID3;
        strcpy(pmgpt->quadraturemethod_comment, "trapezoid3 quadrature method");
    }
//
    if (strnull(method_str)) {
        *method_int = TRAPEZOID3;
//        strcpy(pmgpt->quadraturemethod_comment, "trapezoid3 quadrature method");
        *method_int = NULLMETHOD;
        strcpy(pmgpt->quadraturemethod_comment,
               "given null quadrature method ... running deafult (trapezoid3)");
        fprintf(stdout,"\n\tintegration: default integration method (trapezoid3)...\n");
    }
//
    if (*method_int == -1) {
        *method_int = TRAPEZOID3;
        strcpy(pmgpt->quadraturemethod_comment,
               "Unknown quadrature method ... running deafult (trapezoid3)");
        fprintf(stdout,"\n\tquadrature: Unknown method... %s ",pmgpt->quadratureMethod);
        fprintf(stdout,
                "\n\trunning default quadrature method (trapezoid3)...\n");
    }

    return _SUCCESS_;
}

#undef ROMO
#undef TRAPEZOID3
#undef NULLMETHOD

#undef abskmq
#undef KK
#undef QROMBERG

// ==============================================================================

