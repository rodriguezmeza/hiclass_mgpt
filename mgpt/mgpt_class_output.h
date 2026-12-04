/*==============================================================================
 MODULE: mgpt_class_output.h		[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"

#include "mgpt_class_output_fkPT.h"

#ifndef _mgpt_class_output_h
#define _mgpt_class_output_h

int output_mgpt(struct mgpt * pmgpt, struct output * pop);
int output_mgpt_NGSM(struct mgpt * pmgpt, struct output * pop);
int output_mgpt_GSM(struct mgpt * pmgpt, struct output * pop);

void print_kfunctions(struct mgpt * pmgpt, struct output * pop);
void print_rfunctions(struct mgpt * pmgpt, struct output * pop);

int output_mgpt(struct mgpt * pmgpt, struct output * pop) {

//    if (pmgpt->model_int_flag != GSM)
//        output_mgpt_NGSM(pmgpt, pop);
//    else
//        /* GSM tables are written below through the shared addon output. */

/*
    switch (pmgpt->model_int_flag){
        case EDSKERNELS:
            output_mgpt_NGSM(pmgpt, pop);
            break;
        case LCDM:
            output_mgpt_NGSM(pmgpt, pop);
            break;
        case HS:
            output_mgpt_NGSM(pmgpt, pop);
            break;
        case DGP:
            output_mgpt_NGSM(pmgpt, pop);
            break;
        case USERMODEL:
            output_mgpt_NGSM(pmgpt, pop);
            break;
    }
*/

    if (pmgpt->has_mgpt_type == _TRUE_) {
        output_mgpt_NGSM(pmgpt, pop);
    }

    if (pmgpt->has_fkPT_type == _TRUE_) {
//    case FKPT:
        output_mgpt_fkPT(pmgpt, pop);
//        break;
    }

    class_call(mgpt_clpt_output(pmgpt, pop), pop->error_message, pop->error_message);
    return _SUCCESS_;

}

// BEGIN NGSM
#define FMTQRDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e %e %e %e %e %e\n"

int output_mgpt_NGSM(
              struct mgpt * pmgpt,
              struct output * pop
              ) {
    stream outstrQsRs;
    stream outstr;
    double ki, dk;
    int i;

//    printf(" -> Output mgpt dummy...\n");

    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0

//    if (pop->z_pk_num == 1)
//      redshift_suffix[0]='\0';
//    else
      sprintf(redshift_suffix,"z%g_",pmgpt->zout);

    sprintf(type_suffix,"kfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");

    outstrQsRs = stropen(file_name,"w!");
    fprintf(outstrQsRs,"%1s%5s%12s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%13s%13s",
            "#","1:k","2:Q1","3:Q2","4:Q3",
            "5:Q5","6:Q7","7:Q8","8:Q9",
            "9:Q11","10:Q12","11:Q13","12:QI",
            "13:R1","14:R2","15:R1p2","16:RI","17:Dpk","18:PSLMG","19:fk/f0\n");

//    fprintf(outstrQsRs,
//        "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%12s",
//        "#","<1>","<2>","<3>","<4>","<5>","<6>","<7>","<8>","<9>",
//        "<10>","<11>","<12>","<13>","<14>","<15>","<16>","<17>","<18>\n");

    printf(" -> Output mgpt kfunctions to file: %s...\n",file_name);

    dk = (pmgpt->kmax - pmgpt->kmin)/((double)(pmgpt->Nk - 1));

    for (i=0; i<=pmgpt->Nk; i++) {
        ki = pmgpt->kmin + dk * ((double)(i));
        funcQsRs(ki, pmgpt);
        fprintf(outstrQsRs,FMTQRDAT,
                pmgpt->kfunctionsRow[0],
                pmgpt->kfunctionsRow[1],
                pmgpt->kfunctionsRow[2],
                pmgpt->kfunctionsRow[3],
                pmgpt->kfunctionsRow[4],
                pmgpt->kfunctionsRow[5],
                pmgpt->kfunctionsRow[6],
                pmgpt->kfunctionsRow[7],
                pmgpt->kfunctionsRow[8],
                pmgpt->kfunctionsRow[9],
                pmgpt->kfunctionsRow[10],
                pmgpt->kfunctionsRow[11],
                pmgpt->kfunctionsRow[12],
                pmgpt->kfunctionsRow[13],
                pmgpt->kfunctionsRow[14],
                pmgpt->kfunctionsRow[15],
                pmgpt->kfunctionsRow[16],
                pmgpt->kfunctionsRow[17],
                pmgpt->kfunctionsRow[18]
                );
        }

    fclose(outstrQsRs);
    

// BEGIN :: Now writing qfunctions::
    if (pmgpt->has_mgpt_clpt == _TRUE_) {
#define FMTQFUNCTIONSDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e %e \
%e\n"

    pointqfunctionsTableptr q;

    sprintf(type_suffix,"qfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
    printf(" -> Writing mgpt q functions to file %s...",file_name);
    outstr = stropen(file_name,"w!");

    fprintf(outstr,"%1s%5s%12s%11s%13s%11s%9s%11s%12s%11s%11s%13s%8s%11s%11s%13s%13s",
        "#","q","<XL>","<YL>","<Xloop>",
        "<Yloop>","<VT>","<TT>","<X10>",
        "<Y10>","<U10L>","<U10loop>","<U11>",
        "<U20>","<xi>","<Lapxi>",
        "<nabla4xi>\n");

    fprintf(outstr,
        "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%11s%12s",
        "#","<1>","<2>","<3>","<4>",
        "<5>","<6>","<7>","<8>",
        "<9>","<10>","<11>","<12>",
        "<13>","<14>","<15>",
        "<16>\n");


for (q=pmgpt->Pqfunctab; q<pmgpt->Pqfunctab+pmgpt->nqfunctionsTable; q++) {
    fprintf(outstr,FMTQFUNCTIONSDAT,
    qqfuncs(q),
    XLqfuncs(q),
    YLqfuncs(q),
    Xloopqfuncs(q),
    Yloopqfuncs(q),
    Vqfuncs(q),
    Tqfuncs(q),
    X10qfuncs(q),
    Y10qfuncs(q),
    ULqfuncs(q),
    Uloopqfuncs(q),
    U11qfuncs(q),
    U20qfuncs(q),
    xiLqfuncs(q),
    Lapxiqfuncs(q),
    nabla4xiqfuncs(q)
            );
    }

    printf(" %d values.\n",q-pmgpt->Pqfunctab);

    fclose(outstr);

#undef FMTQFUNCTIONSDAT
// END :: Now writing qfunctions::

// BEGIN :: Now writing clpt functions::
#define FMTCORRELATIONFUNCTIONSDAT    \
"%e %e %e %e %e %e %e %e \
%e %e %e %e %e %e \
%e\n"

    clptcorrfuncTab_ptr pc;

    sprintf(type_suffix,"clptfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
    printf(" -> Writing mgpt clpt functions to file %s...",file_name);
    outstr = stropen(file_name,"w!");

    fprintf(outstr,"%1s%5s%13s%12s%10s%11s%12s%12s%10s%12s%10s%11s%11s%11s%12s%11s",
        "#","r","<xiL>","<xiZA>","<xiA>",
        "<xiW>","<xi10L>","<xi10loop>","<xi20L>",
        "<xi20loop>","<xi01>","<xi02>","<xi11>",
        "<Lapxi>","<nabla4xi>",
        "<xiCLPT>\n");

    fprintf(outstr,
        "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%12s%11s%11s%11s%11s%11s",
        "#","<1>","<2>","<3>","<4>",
        "<5>","<6>","<7>","<8>",
        "<9>","<10>","<11>","<12>",
        "<13>","<14>",
        "<15>\n");

    for (pc=pmgpt->clptcorrTab; pc<pmgpt->clptcorrTab+pmgpt->nclptTab; pc++) {
        fprintf(outstr,FMTCORRELATIONFUNCTIONSDAT,
        rclptcorrtab(pc),
        xiLFclptcorrtab(pc),
        xiclptcorrtab(pc),
        xiAclptcorrtab(pc),
        xiWclptcorrtab(pc),
        xi10Lclptcorrtab(pc),
        xi10loopclptcorrtab(pc),
        xi20Lclptcorrtab(pc),
        xi20loopclptcorrtab(pc),
        xi01clptcorrtab(pc),
        xi02clptcorrtab(pc),
        xi11clptcorrtab(pc),
        Lapxiclptcorrtab(pc),
        nabla4xiclptcorrtab(pc),
        xixiAxiWclptcorrtab(pc)
                );
    }

    printf(" %d values.\n",pc-pmgpt->clptcorrTab);

    fclose(outstr);

#undef FMTCORRELATIONFUNCTIONSDAT
    }
// END :: Now writing clpt functions::

// BEGIN :: Now writing SPTPowerSpectrum functions::
    if (pmgpt->has_mgpt_biasterms == _TRUE_) {
#define FMTBIASTERMDAT    \
"%e %e %e %e %e %e %e %e %e %e\n"

    sptpsfuncTab_ptr ps;

    sprintf(type_suffix,"sptpsfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
    printf(" -> Writing mgpt sptps functions to file %s...",file_name);
    outstr = stropen(file_name,"w!");

    fprintf(outstr,"%1s%5s%13s%11s%11s%11s%11s%11s%11s%11s%13s",
        "#","k","<PSLT>","<P22>","<P13>",
        "<a10>","<a01>","<a20>","<a11>","<a02>",
        "<Ploop>\n");

    fprintf(outstr,
        "%1s%6s%11s%11s%11s%11s%11s%11s%11s%11s%12s",
        "#","<1>","<2>","<3>","<4>","<5>","<6>","<7>","<8>","<9>","<10>\n");

    for (ps=pmgpt->sptpsTab; ps<pmgpt->sptpsTab+pmgpt->nsptpsTab; ps++) {
        fprintf(outstr,FMTBIASTERMDAT,
                ksptpstab(ps),
                PSLTsptps(ps),
                P22sptps(ps),
                P13sptps(ps),
                a10sptps(ps),
                a01sptps(ps),
                a20sptps(ps),
                a11sptps(ps),
                a02sptps(ps),
                Ploopsptps(ps)
                );
    }

    printf(" %d values.\n",ps-pmgpt->sptpsTab);

    fclose(outstr);
#undef FMTBIASTERMDAT
    }
// END :: Now writing SPTPowerSpectrum functions::

    return _SUCCESS_;

}
#undef FMTQRDAT
// END NGSM

#define FMTQFUNCTIONSDAT    \
"%e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e\n"

int output_mgpt_GSM(
              struct mgpt * pmgpt,
              struct output * pop
              ) {
    stream outstrQsRs;
    stream outstr;
    double ki, dk;
    int i;
//    stream outstr;

/*
        fprintf(stdout,"\nz = %g\n",pmgpt->xstop);
        fprintf(stdout,"Dplus = %g\n",pmgpt->Dplus);
        fprintf(stdout,"f = %g\n",pmgpt->f);
        fprintf(stdout,"2*sigma_psi = %g  Mpc/h (Lagrangian particles mean displacement)\n",
                pmgpt->particles_meanPath);
*/
                                        
    print_kfunctions(pmgpt,pop);
    //~ print_kfunctions(gd.fpfnamekfun2);

    if (pmgpt->has_mgpt_gsm_clpt == _TRUE_)
        print_rfunctions(pmgpt,pop);

//
// * ***********************
// * Print qfunctions
// * **********************
//

// You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0

    if (pmgpt->has_mgpt_gsm_clpt == _TRUE_) {
//
    sprintf(redshift_suffix,"z%g_",pmgpt->zout);
    sprintf(type_suffix,"qfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
//

//   outstr = stropen(gd.fpfnameqfunctions,"w!");
       //~ fprintf(stdout,"\nstropen %s\n",gd.fpfnameqfunctions2);

    fprintf(outstr,"# InputPklFile=%s, redshift z=%g\n",
            pmgpt->fnamePS, pmgpt->xstop);
    fprintf(outstr,"# Precision: q-functions: NqperLogDecade=%d, Nk_qFunctionsQuad=%d\n",
            pmgpt->NqperLogDecade,pmgpt->Nk_qFunctionsQuad);
    fprintf(outstr,"%1s%5s%12s%11s%13s%11s%9s%11s%12s%11s%11s%13s%8s%11s%11s%13s%13s%12s%20s%12s%12s%12s",
            "#","1.q","2.XL","3.YL","4.Xloop",
            "5.Yloop","6.preV","7.T","8.X10",
            "9.Y10","10.UL","11.Uloop","12.U11",
            "13.U20","14.dotVa","15.ddotVa","16.dotVb","17.V10","18.xiL(xiell0)","19.xiell2",
            "20.xiell4","22.Lapxi\n");

        for (int i=0; i<pmgpt->Nq; i++) {
            fprintf(outstr,FMTQFUNCTIONSDAT,
               pmgpt->qArrays.qTab[i],
               pmgpt->qArrays.XLT[i],
               pmgpt->qArrays.YLT[i],
               pmgpt->qArrays.XloopT[i],
               pmgpt->qArrays.YloopT[i],
               pmgpt->qArrays.preVT[i],
               pmgpt->qArrays.TT[i],
               pmgpt->qArrays.X10T[i],
               pmgpt->qArrays.Y10T[i],
               pmgpt->qArrays.ULT[i],
               pmgpt->qArrays.UloopT[i],
               pmgpt->qArrays.U11T[i],
               pmgpt->qArrays.U20T[i],
               pmgpt->qArrays.dotVaT[i],
               pmgpt->qArrays.ddotVaT[i],
               pmgpt->qArrays.dotVbT[i],
               pmgpt->qArrays.V10T[i],
               pmgpt->qArrays.iBessel0T[i],
               pmgpt->qArrays.iBessel2T[i],
               pmgpt->qArrays.iBessel4T[i],
               pmgpt->qArrays.nabla2xiT[i]
               );
        }

        fclose(outstr);
    }

// BEGIN Printing clpt functions
#define CLPT_OUT_FMT    \
"%e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e %e %e\n"

//    FileName file_name;
//    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
//    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0

    if (pmgpt->has_mgpt_gsm_clpt == _TRUE_) {
        sprintf(type_suffix,"clpt");
        sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
        outstr = stropen(file_name,"w!");
//        outstr = stropen(gd.fpfnameclptfunctions,"w!");

       fprintf(outstr,"# InputPklFile=%s, redshift z=%g, OmegaM=%g, h=%g, Linear growth rate  f=%g\n",
                    pmgpt->fnamePS, pmgpt->xstop, pmgpt->om, pmgpt->h, pmgpt->f);
                   
        fprintf(outstr,"# Precision: q-functions: NqperLogDecade=%d, Nk_qFunctionsQuad=%d\n",
                pmgpt->NqperLogDecade,pmgpt->Nk_qFunctionsQuad);


        fprintf(outstr,"%3s%12s%16s%16s%16s%18s%18s%18s%28s%20s%20s%20s%20s%20s%16s%16s%16s \
        %19s%19s%19s%19s%19s%19s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s",
                "#","1.r[Mpc/h]","2.xiCLPT[1]","3.xi_10[b1]","4.xi_20[b1^2]","5.xi_01[b2] ",
                "6.xi_02[b2^2]","7.xi_11[b1*b2]","8.xi_eft[alpha1eft]",
                "9.xi_001[bs]","10.xi_002[bs^2] ","11.xi_101[b1*bs]","12.xi_011[b2*bs]",
                "13.xi_L(linearCF)  ","14.xi_ZA","15.xi_A", "16.xi_W","17.v12_00[1]","18.v12_10[b1]",
                "19.v12_20[b1^2]","20.v12_01[b2]","21.v12_11[b1*b2]","22.v12_001[bs]","23.v12_101[b1*bs]","24.v12_eft[alpha2eft]",
                "25.s12par_00[1]","26.s12par_10[b1]","27.s12par_20[b1^2]","28.s12par_01[b2]","29.s12par_001[bs]",
                "30.s12perp_00[1]","31.s12perp_10[b1]","32.s12perp_20[b1^2]","33.s12perp_01[b2]","34.s12perp_001[bs]\n");

        for (i=1; i<=pmgpt->Nr; i++) {
            fprintf(outstr,CLPT_OUT_FMT,
                    pmgpt->rArrays.rTab[i-1],
                //xi
                    pmgpt->rArrays.xi_00T[i-1],   // \xi_matter CLPT [1]
                    pmgpt->rArrays.xi_10T[i-1],  // [b1]
                    pmgpt->rArrays.xi_20T[i-1],  // [b1^2]
                    pmgpt->rArrays.xi_01T[i-1],  // [b2]
                    pmgpt->rArrays.xi_02T[i-1], // [b2^2]
                    pmgpt->rArrays.xi_11T[i-1],  // [b1*b2]
                    pmgpt->rArrays.xi_eftT[i-1],  // [alpha1eft]~[2(1+b1) bnabla]
                    pmgpt->rArrays.xi_001T[i-1],    // [bs]
                    pmgpt->rArrays.xi_002T[i-1],   // [bs^2]
                    pmgpt->rArrays.xi_101T[i-1],     // [b1*bs]
                    pmgpt->rArrays.xi_011T[i-1],     // [b2 * bs]
                //
                    pmgpt->rArrays.xi_LT[i-1],  // This is \xi_L
                    pmgpt->rArrays.xi_zaT[i-1],   // Zeldovich approximation
                    pmgpt->rArrays.xi_AT[i-1],
                    pmgpt->rArrays.xi_WT[i-1],
                //v12
                    pmgpt->rArrays.v_00T[i-1],  // [1]
                    pmgpt->rArrays.v_10T[i-1],   // [b1]
                    pmgpt->rArrays.v_20T[i-1],   // [b1^2]
                    pmgpt->rArrays.v_01T[i-1],  // [b2]
                    pmgpt->rArrays.v_11T[i-1],    // [b1*b2]
                    pmgpt->rArrays.v_001T[i-1],    // [bs]
                    pmgpt->rArrays.v_101T[i-1],     // [b1*bs]
                    pmgpt->rArrays.v_eftT[i-1],  // [alpha2eft]
                //s12 parallel
                    pmgpt->rArrays.spar_00T[i-1],   // [1]
                    pmgpt->rArrays.spar_10T[i-1],  // [b1]
                    pmgpt->rArrays.spar_20T[i-1],   // [b1^2]
                    pmgpt->rArrays.spar_01T[i-1],   // [b1*b2]
                    pmgpt->rArrays.spar_001T[i-1],     // [bs]
                //s12 perpendicular
                    pmgpt->rArrays.sperp_00T[i-1],   // [1]
                    pmgpt->rArrays.sperp_10T[i-1],    // [b1]
                    pmgpt->rArrays.sperp_20T[i-1],   // [b1^2]
                    pmgpt->rArrays.sperp_01T[i-1],   // [b1*b2]
                    pmgpt->rArrays.sperp_001T[i-1]     // [bs]
                );
        }
        fclose(outstr);
    }

#undef CLPT_OUT_FMT
// END Printing clp functions
        
// BEGIN Printing rsd functions
/*
    if (pmgpt->has_mgpt_gsm_rsd == _TRUE_) {
        sprintf(type_suffix,"rsd_multipoles");
        sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
        outstr = stropen(file_name,"w!");
//        outstr = stropen(gd.fpfnamersd,"w!");

       fprintf(outstr,"# InputPklFile=%s, redshift z=%g, OmegaM=%g, h = %g, f=%g, b1=%g, b2=%g, bs=%g, c1eft=%g, c2eft=%g, s2FoG=%g\n",
                    cmd.fnamePS, cmd.xstop, cmd.om, cmd.h, gd.f, cmd.b1, cmd.b2, cmd.bs, cmd.c1eft, cmd.c2eft,cmd.s2eft);
                   
        fprintf(outstr,"# Precision: q-functions: NqperLogDecade=%d, Nk_qFunctionsQuad=%d. gsm: gsm_width=%g, gsm_sizeyT=%d, gsm_NGL=%d\n",
                    cmd.NqperLogDecade, cmd.Nk_qFunctionsQuad, cmd.gsm_width, cmd.gsm_sizeyT, cmd.gsm_NGL);

        fprintf(outstr,"%1s%12s%16s%16s%16s",
                "#","1.s[Mpc/h]","2.monopole","3.quadrupole","4.hexadecapole\n");

    }
*/
// END Printing rsd functions
        
    return _SUCCESS_;

}
#undef FMTQFUNCTIONSDAT

#define FMTKOUT    \
"%e %e %e %e %e %e %e %e \
%e %e\n"

void print_kfunctions(
                      struct mgpt * pmgpt,
                      struct output * pop
){

    stream outstr;
    int i;

//
// You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0
    sprintf(redshift_suffix,"z%g_",pmgpt->zout);
    sprintf(type_suffix,"kfunctions");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
//

//    outstr = stropen(pmgpt->fpfnamekfun,"w!");

    fprintf(outstr,"# InputPklFile=%s, redshift z=%g\n",
            pmgpt->fnamePS, pmgpt->xstop);
    fprintf(outstr,"# Precision: k-functions: nquadStetps=%d\n",
            pmgpt->nquadSteps);
    fprintf(outstr,"%1s%8s%13s%13s%13s%13s%13s%14s%13s%13s%17s",
            "#","1.k","2.Q1","3.Q2","4.Q3",
            "5.Q5","6.Q8","7.Qs2",
            "8.R1","9.R2","10.pklinear\n");


   for (int i=0; i<pmgpt->Nk; i++) {
        fprintf(outstr,FMTKOUT ,
                pmgpt->kArrays.kT[i],
                pmgpt->kArrays.Q1T[i],
                pmgpt->kArrays.Q2T[i],
                pmgpt->kArrays.Q3T[i],
                pmgpt->kArrays.Q5T[i],
                pmgpt->kArrays.Q8T[i],
                pmgpt->kArrays.Qs2T[i],
                pmgpt->kArrays.R1T[i],
                pmgpt->kArrays.R2T[i],
                pmgpt->kArrays.pklT[i]
        );
    };
    fclose(outstr);
    
};

#define CLPT_OUT_FMT    \
"%e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e \
 %e %e %e %e %e %e %e %e %e %e\n"
 
 
void print_rfunctions(
                      struct mgpt * pmgpt,
                      struct output * pop
){
    
   stream outstr;
    int i;

//
// You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0
    sprintf(redshift_suffix,"z%g_",pmgpt->zout);
    sprintf(type_suffix,"clpt");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
//

//   outstr = stropen(pmgpt->fpfnameclptfunctions,"w!");

   fprintf(outstr,"# InputPklFile=%s, redshift z=%g, OmegaM=%g, h=%g, Linear growth rate  f=%g\n",
           pmgpt->fnamePS, pmgpt->xstop, pmgpt->om, pmgpt->h, pmgpt->f);
               
    fprintf(outstr,"# Precision: q-functions: NqperLogDecade=%d, Nk_qFunctionsQuad=%d\n",
            pmgpt->NqperLogDecade,pmgpt->Nk_qFunctionsQuad);


    fprintf(outstr,"%3s%12s%16s%16s%16s%18s%18s%18s%28s%20s%20s%20s%20s%20s%16s%16s%16s \
    %19s%19s%19s%19s%19s%19s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s%24s",
            "#","1.r[Mpc/h]","2.xiCLPT[1]","3.xi_10[b1]","4.xi_20[b1^2]","5.xi_01[b2] ",
            "6.xi_02[b2^2]","7.xi_11[b1*b2]","8.xi_eft[alpha1eft]",
            "9.xi_001[bs]","10.xi_002[bs^2] ","11.xi_101[b1*bs]","12.xi_011[b2*bs]",
            "13.xi_L(linearCF)  ","14.xi_ZA","15.xi_A", "16.xi_W","17.v12_00[1]","18.v12_10[b1]",
            "19.v12_20[b1^2]","20.v12_01[b2]","21.v12_11[b1*b2]","22.v12_001[bs]","23.v12_101[b1*bs]","24.v12_eft[alpha2eft]",
            "25.s12par_00[1]","26.s12par_10[b1]","27.s12par_20[b1^2]","28.s12par_01[b2]","29.s12par_001[bs]",
            "30.s12perp_00[1]","31.s12perp_10[b1]","32.s12perp_20[b1^2]","33.s12perp_01[b2]","34.s12perp_001[bs]\n");
            
   for (int i=0; i<pmgpt->Nr; i++) {
        fprintf(outstr,CLPT_OUT_FMT ,
                pmgpt->rArrays.rTab[i],
                pmgpt->rArrays.xi_00T[i],
                pmgpt->rArrays.xi_10T[i],
                pmgpt->rArrays.xi_20T[i],
                pmgpt->rArrays.xi_01T[i],
                pmgpt->rArrays.xi_02T[i],
                pmgpt->rArrays.xi_11T[i],
                pmgpt->rArrays.xi_eftT[i],
                pmgpt->rArrays.xi_001T[i],
                pmgpt->rArrays.xi_002T[i],
                pmgpt->rArrays.xi_101T[i],
                pmgpt->rArrays.xi_011T[i],
                pmgpt->rArrays.xi_LT[i],
                pmgpt->rArrays.xi_zaT[i],
                pmgpt->rArrays.xi_AT[i],
                pmgpt->rArrays.xi_WT[i],
                pmgpt->rArrays.v_00T[i],
                pmgpt->rArrays.v_10T[i],
                pmgpt->rArrays.v_20T[i],
                pmgpt->rArrays.v_01T[i],
                pmgpt->rArrays.v_11T[i],
                pmgpt->rArrays.v_001T[i],
                pmgpt->rArrays.v_101T[i],
                pmgpt->rArrays.v_eftT[i],
                pmgpt->rArrays.spar_00T[i],
                pmgpt->rArrays.spar_10T[i],
                pmgpt->rArrays.spar_20T[i],
                pmgpt->rArrays.spar_01T[i],
                pmgpt->rArrays.spar_001T[i],
                pmgpt->rArrays.sperp_00T[i],
                pmgpt->rArrays.sperp_10T[i],
                pmgpt->rArrays.sperp_20T[i],
                pmgpt->rArrays.sperp_01T[i],
                pmgpt->rArrays.sperp_001T[i]
            );
    };
        fclose(outstr);
};



#endif // !_mgpt_class_output_h
