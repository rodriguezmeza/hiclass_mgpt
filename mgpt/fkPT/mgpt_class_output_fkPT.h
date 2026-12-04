/*==============================================================================
 MODULE: mgpt_class_output.h		[class_mgpt]
 ==============================================================================*/

#include "mgpt.h"

#ifndef _mgpt_class_output_fkPT_h
#define _mgpt_class_output_fkPT_h


int output_mgpt_fkPT(struct mgpt * pmgpt, struct output * pop);
int print_linear_fkPT(struct mgpt * pmgpt, struct output * pop);
int print_kfunctions_fkPT(struct mgpt * pmgpt, struct output * pop);
int print_kfunctions_nw_fkPT(struct mgpt * pmgpt, struct output * pop);
int output_mgpt_rsd_multipoles(struct mgpt * pmgpt, struct output * pop);


int output_mgpt_fkPT(struct mgpt * pmgpt, struct output * pop) {
    if (pmgpt->nonlinear_mgpt_verbose > 0)
        printf(" -> Printing nonlinear mgpt_fkPT_type\n");
//    fprintf(stdout,"\n\nAqui voy [1]\n");
//    fflush(stdout);
    print_linear_fkPT(pmgpt,pop);
//    fprintf(stdout,"\n\nAqui voy [2]\n");
//    fflush(stdout);
    print_kfunctions_fkPT(pmgpt,pop);
//    fprintf(stdout,"\n\nAqui voy [3]\n");
//    fflush(stdout);
    print_kfunctions_nw_fkPT(pmgpt,pop);
//    fprintf(stdout,"\n\nAqui voy [4]\n");
//    fflush(stdout);
    if (pmgpt->has_mgpt_fkPT_rsd == _TRUE_)
        output_mgpt_rsd_multipoles(pmgpt,pop);
//    fprintf(stdout,"\n\nAqui voy [5]\n");
//    fflush(stdout);

    return _SUCCESS_;
}

int output_mgpt_rsd_multipoles(struct mgpt * pmgpt, struct output * pop) {
    stream outstrQsRs;
    stream outstr;
    double ki, dk;
    int i;

    // You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
        FileName file_name;
        char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
        char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0
        sprintf(redshift_suffix,"z%g_",pmgpt->zout);
        sprintf(type_suffix,"rsd_multipoles");
        sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
        outstr = stropen(file_name,"w!");
    //

    fprintf(outstr,"# InputPklFile=%s, redshift z=%g, OmegaM=%g, h = %g, f0=%g, \
    b1=%g, b2=%g, bs2=%g, b3nl=%g, alpha0=%g, alpha2=%g, alpha4=%g, c~=%g, \
    PshotP=%g, alpha0shot=%g, alpha4shot=%g\n",
            pmgpt->fnamePS, pmgpt->zout, pmgpt->om, pmgpt->h, pmgpt->f0,
            pmgpt->b1, pmgpt->b2, pmgpt->bs2, pmgpt->b3nl,
            pmgpt->alpha0, pmgpt->alpha2, pmgpt->alpha4,
            pmgpt->ctilde, pmgpt->PshotP, pmgpt->alpha0shot, pmgpt->alpha2shot );

    fprintf(outstr,"%1s%12s%16s%16s%16s",
            "#","1.k[h/Mpc]","2.monopole","3.quadrupole","4.hexadecapole\n");

//
    real kin;
    real func0;
    real func2;
    real func4;
//
    
    for(i=0; i<pmgpt->Nk; i++) {
//
        kin = pmgpt->rsd_kfPT.kT[i];

        /* Serialize computed zero-based grid nodes directly. */
        func0 = pmgpt->rsd_kfPT.P0T[i];
        func2 = pmgpt->rsd_kfPT.P2T[i];
        func4 = pmgpt->rsd_kfPT.P4T[i];
// E: MAR:: 2023-mar-01 --
//

        fprintf(outstr,"%e %e %e %e\n",
//                pk_ells.k,  // [Mpc/h]
//                pk_ells.P0,  // [monopole]
//                pk_ells.P2,  // [quadrupole]
//                pk_ells.P4  // [hexadecapole]
//
//                pmgpt->rsd_kfPT.kT[i],
//                pmgpt->rsd_kfPT.P0T[i],
//                pmgpt->rsd_kfPT.P2T[i],
//                pmgpt->rsd_kfPT.P4T[i]
//
                kin, func0, func2, func4
//
                );
    }

    return _SUCCESS_;

}

int print_linear_fkPT(struct mgpt * pmgpt, struct output * pop){

    stream outstr;
    int i;

// You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0
    sprintf(redshift_suffix,"z%g_",pmgpt->zout);
    sprintf(type_suffix,"linear");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
//
    fprintf(outstr,"# InputPklFile=%s\n", pmgpt->fnamePS);
    fprintf(outstr,"# z=%g, OmegaM=%g, h=%g\n",
            pmgpt->zout, pmgpt->om, pmgpt->h);
    fprintf(outstr,"%1s%11s%17s%20s%22s%22s",
            "#"," 1.k[h/Mpc]","2.pkl","3.f(k)","4.D+(k)","5.pkl_nw\n");
   
    for (int i=1; i<=pmgpt->nPSLT; i++) {
        fprintf(outstr,"%-19.9e %-19.9e %-19.9e %-19.9e %-19.9e\n",
                pmgpt->kPS[i],
                pmgpt->pPS[i],
//                pmgpt->pfk[i],
                pmgpt->fkT[i],
                pmgpt->DplusT[i],
                pmgpt->pPS_nw[i]);
    }

    fclose(outstr);
    
    return _SUCCESS_;

};

#define FMTKOUT    \
"%e %e %e %e %e %e %e \
%e %e %e %e %e %e %e \
%e %e %e %e %e %e %e \
%e %e %e %e %e %e %e \
%e %e\n"

int print_kfunctions_fkPT(struct mgpt * pmgpt, struct output * pop){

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
            pmgpt->fnamePS, pmgpt->zout);
    fprintf(outstr,"# Precision: k-functions: nquadStetps=%d\n",
            pmgpt->nquadSteps);
    fprintf(outstr,"%1s%8s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s \
        %15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s",
            "#","1.k","2.P22dd","3.P22du","4.Pdduu",
            "5.P13dd","6.P13du","7.P13uu",
            "8.I1udd1A", "9.I2uud1A", "10.I2uud2A", "11.I3uuu2A", "12.I3uuu3A",
            "13.I2uudd1D", "14.I2uudd2D", "15.I3uuud2D", "16.I3uuud3D",
            "17.I4uuuu2", "18.I4uuuu3D", "19.I4uuuu4D",
            "20.Pb1b2", "21.Pb1bs2", "22.Pb22", "23.Pb2s2",
            "24.Ps22", "25.Pb2theta", "26.Pbs2theta",
            "27.sigma32pkl","28.pklinear", "29.fk", "30.f0\n");


    for (int i=0; i<pmgpt->Nk; i++) {
         fprintf(outstr,FMTKOUT ,
                 pmgpt->kFArrays.kT[i],
                 pmgpt->kFArrays.P22ddT[i],
                 pmgpt->kFArrays.P22duT[i],
                 pmgpt->kFArrays.P22uuT[i],
                 pmgpt->kFArrays.P13ddT[i],
                 pmgpt->kFArrays.P13duT[i],
                 pmgpt->kFArrays.P13uuT[i],
                 pmgpt->kFArrays.I1udd1AT[i],
                 pmgpt->kFArrays.I2uud1AT[i],
                 pmgpt->kFArrays.I2uud2AT[i],
                 pmgpt->kFArrays.I3uuu2AT[i],
                 pmgpt->kFArrays.I3uuu3AT[i],
                 pmgpt->kFArrays.I2uudd1BpCT[i],
                 pmgpt->kFArrays.I2uudd2BpCT[i],
                 pmgpt->kFArrays.I3uuud2BpCT[i],
                 pmgpt->kFArrays.I3uuud3BpCT[i],
                 pmgpt->kFArrays.I4uuuu2BpCT[i],
                 pmgpt->kFArrays.I4uuuu3BpCT[i],
                 pmgpt->kFArrays.I4uuuu4BpCT[i],
                 pmgpt->kFArrays.Pb1b2T[i],
                 pmgpt->kFArrays.Pb1bs2T[i],
                 pmgpt->kFArrays.Pb22T[i],
                 pmgpt->kFArrays.Pb2s2T[i],
                 pmgpt->kFArrays.Ps22T[i],
                 pmgpt->kFArrays.Pb2thetaT[i],
                 pmgpt->kFArrays.Pbs2thetaT[i],
                 pmgpt->kFArrays.sigma32PSLT[i],
                 pmgpt->kFArrays.pklT[i],
                 pmgpt->kFArrays.fkT[i],
                 pmgpt->f0
         );
     };

    fclose(outstr);
    
    return _SUCCESS_;

};

int print_kfunctions_nw_fkPT(struct mgpt * pmgpt, struct output * pop){

    stream outstr;
    int i;

//
// You can add cmd.suffixModel:: Define input variable: suffixModel in mgpt.h
    FileName file_name;
    char redshift_suffix[100]; // 7 is enough to write "z%d_" as long as there are at most 10'000 bins
    char type_suffix[100];     // 6 is enough to write "pk_cb_nl" plus closing character \0
    sprintf(redshift_suffix,"z%g_",pmgpt->zout);
    sprintf(type_suffix,"kfunctions_nw");
    sprintf(file_name,"%s%s%s%s",pop->root,redshift_suffix,type_suffix,".dat");
    outstr = stropen(file_name,"w!");
//

//    outstr = stropen(pmgpt->fpfnamekfun,"w!");

    fprintf(outstr,"# InputPklFile=%s, redshift z=%g\n",
            pmgpt->fnamePS, pmgpt->zout);
    fprintf(outstr,"# Precision: k-functions: nquadStetps=%d\n",
            pmgpt->nquadSteps);
    fprintf(outstr,"%1s%8s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s \
        %15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s%15s",
            "#","1.k","2.P22dd","3.P22du","4.Pdduu",
            "5.P13dd","6.P13du","7.P13uu",
            "8.I1udd1A", "9.I2uud1A", "10.I2uud2A", "11.I3uuu2A", "12.I3uuu3A",
            "13.I2uudd1D", "14.I2uudd2D", "15.I3uuud2D", "16.I3uuud3D",
            "17.I4uuuu2", "18.I4uuuu3D", "19.I4uuuu4D",
            "20.Pb1b2", "21.Pb1bs2", "22.Pb22", "23.Pb2s2",
            "24.Ps22", "25.Pb2theta", "26.Pbs2theta",
            "27.sigma32pkl","28.pklinear", "29.fk", "30.f0\n");


    for (int i=0; i<pmgpt->Nk; i++) {
         fprintf(outstr,FMTKOUT ,
                 pmgpt->kFArrays_nw.kT[i],
                 pmgpt->kFArrays_nw.P22ddT[i],
                 pmgpt->kFArrays_nw.P22duT[i],
                 pmgpt->kFArrays_nw.P22uuT[i],
                 pmgpt->kFArrays_nw.P13ddT[i],
                 pmgpt->kFArrays_nw.P13duT[i],
                 pmgpt->kFArrays_nw.P13uuT[i],
                 pmgpt->kFArrays_nw.I1udd1AT[i],
                 pmgpt->kFArrays_nw.I2uud1AT[i],
                 pmgpt->kFArrays_nw.I2uud2AT[i],
                 pmgpt->kFArrays_nw.I3uuu2AT[i],
                 pmgpt->kFArrays_nw.I3uuu3AT[i],
                 pmgpt->kFArrays_nw.I2uudd1BpCT[i],
                 pmgpt->kFArrays_nw.I2uudd2BpCT[i],
                 pmgpt->kFArrays_nw.I3uuud2BpCT[i],
                 pmgpt->kFArrays_nw.I3uuud3BpCT[i],
                 pmgpt->kFArrays_nw.I4uuuu2BpCT[i],
                 pmgpt->kFArrays_nw.I4uuuu3BpCT[i],
                 pmgpt->kFArrays_nw.I4uuuu4BpCT[i],
                 pmgpt->kFArrays_nw.Pb1b2T[i],
                 pmgpt->kFArrays_nw.Pb1bs2T[i],
                 pmgpt->kFArrays_nw.Pb22T[i],
                 pmgpt->kFArrays_nw.Pb2s2T[i],
                 pmgpt->kFArrays_nw.Ps22T[i],
                 pmgpt->kFArrays_nw.Pb2thetaT[i],
                 pmgpt->kFArrays_nw.Pbs2thetaT[i],
                 pmgpt->kFArrays_nw.sigma32PSLT[i],
                 pmgpt->kFArrays_nw.pklT[i],
                 pmgpt->kFArrays_nw.fkT[i],
                 pmgpt->f0
         );
     };

    fclose(outstr);
    
    return _SUCCESS_;

};

#undef FMTKOUT



#endif // !_mgpt_class_output_fkPT_h
