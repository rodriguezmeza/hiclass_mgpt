/* Exercise the real input, growth, and interpolation code. Run via test-mgpt. */
#include "class.h"
#include "arrays.h"

#define CHECK(condition, message) do { \
    if (!(condition)) { fprintf(stderr, "%s\n", message); return 1; } \
} while (0)
#define RUN(call, message) CHECK((call) == _SUCCESS_, message)

static int interpolation(void) {
    const double grid[] = {0.01, 0.03, 0.08, 0.2};
    for (int n=1; n<=4; ++n) {
        struct mgpt mg = {0};
        double k[4], p0[4], p2[4], p4[4], dd0[4], dd2[4], dd4[4], row[4];
        mg.has_mgpt = mg.has_fkPT_type = mg.has_mgpt_fkPT_rsd = _TRUE_;
        mg.Nk = n;
        mg.rsd_kfPT.kT = k; mg.rsd_kfPT.P0T = p0;
        mg.rsd_kfPT.P2T = p2; mg.rsd_kfPT.P4T = p4;
        mg.rsd_kfPT.P0T2 = dd0; mg.rsd_kfPT.P2T2 = dd2; mg.rsd_kfPT.P4T2 = dd4;
        mg.rsdfunctionsRow = row;
        for (int i=0; i<n; ++i) {
            k[i] = grid[i]; p0[i] = 2.+3.*k[i];
            p2[i] = -4.+2.*k[i]; p4[i] = 7.-5.*k[i];
        }
        if (n > 1) {
            RUN(array_spline_table_lines(k,n,p0,1,dd0,_SPLINE_NATURAL_,mg.error_message),mg.error_message);
            RUN(array_spline_table_lines(k,n,p2,1,dd2,_SPLINE_NATURAL_,mg.error_message),mg.error_message);
            RUN(array_spline_table_lines(k,n,p4,1,dd4,_SPLINE_NATURAL_,mg.error_message),mg.error_message);
        }
        /* Irregular-grid endpoints, interior knots and midpoints have known values. */
        for (int i=0; i<2*n-1; ++i) {
            double x = (i%2) ? (k[i/2]+k[i/2+1])/2. : k[i/2];
            RUN(funcRSDMultipoles(x,&mg),mg.error_message);
            CHECK(fabs(row[1]-(2.+3.*x)) < 1.e-12, "Incorrect monopole interpolation");
            CHECK(fabs(row[2]-(-4.+2.*x)) < 1.e-12, "Incorrect quadrupole interpolation");
            CHECK(fabs(row[3]-(7.-5.*x)) < 1.e-12, "Incorrect hexadecapole interpolation");
        }
        CHECK(funcRSDMultipoles(k[0]/2.,&mg) == _FAILURE_, "Accepted k below grid");
        CHECK(funcRSDMultipoles(k[n-1]*2.,&mg) == _FAILURE_, "Accepted k above grid");
        CHECK(funcRSDMultipoles(NAN,&mg) == _FAILURE_, "Accepted NaN k");
        mg.has_mgpt = _FALSE_;
        CHECK(funcRSDMultipoles(k[0],&mg) == _FAILURE_, "Accepted disabled MGPT");
    }
    puts("MGPT_TEST {\"interpolation\":true}");
    return 0;
}

/* Equation diagnostics without a Boltzmann run or a loop quadrature. */
static int symmetron_probe(struct mgpt *mg, double redshift) {
    const double configs[][3] = {{0.1,0.2,0.3},{0.1,0.1,-1.},
                                 {0.003,4.,0.7},{0.3,0.08,-0.6}};
    mg->om=0.3; mg->ol=0.7; mg->xnow=mg->x;
    mg->xstop=-log1p(redshift); mg->dx=0.1;
    RUN(integration_method_string_to_int(mg->integration_method,&mg->method_int,mg),mg->error_message);
    RUN(set_model(mg),mg->error_message);
    mg->f0=f_growth_LCDM(mg);
    RUN(mgpt_symmetron_prepare(mg),mg->error_message);
    double D=DpFunction(0.1,mg), f=f_growth(0.1,mg);
    CHECK(isfinite(D) && isfinite(f),mg->error_message);
    printf("MGPT_TEST {\"D\":%.17g,\"f\":%.17g,\"f0\":%.17g,\"kernels\":[",D,f,mg->f0);
    for (int i=0;i<4;++i) {
        double k=configs[i][0],p=configs[i][1],x=configs[i][2];
        struct mgpt_kernels2 a=mgpt_symmetron_kernels2(k,p,x,mg);
        struct mgpt_kernels2 b=mgpt_symmetron_kernels2(p,k,x,mg);
        struct mgpt_kernels3 c=mgpt_symmetron_kernels3(k,p,x,mg);
        CHECK(mg->integration_status != _FAILURE_,mg->error_message);
        printf("%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]",
               i ? "," : "",a.F2,a.G2,c.F3,c.G3,c.F2minus,c.G2minus,b.F2,b.G2);
    }
    printf("],\"mu\":[");
    double transition=log(mg->symmetron_a_ssb);
    const double times[]={transition-0.1,transition,nextafter(transition,INFINITY),0.};
    for (int i=0;i<4;++i)
        printf("%s[%.17g,%.17g,%.17g]",i ? "," : "",
               mu(times[i],0.,mg),mu(times[i],0.1,mg),mu(times[i],10.,mg));
    printf("],\"vertices\":[");
    const double k2[]={0.01,0.04,0.04}, pair2[]={0.,0.05,0.05};
    for (int i=0;i<4;++i)
        printf("%s[%.17g,%.17g]",i ? "," : "",
               mgpt_symmetron_gamma2(times[i],0.01,0.04,0.05,mg),
               mgpt_symmetron_gamma3(times[i],k2,pair2,0.01,mg));
    printf("]}\n");
    free(mg->karrayTable);
    return 0;
}

static int symmetron_lpt_probe(struct mgpt *mg, double redshift) {
    const double configs[][3]={{.1,.2,.3},{.1,.1,-1},{.003,4,.7},{.3,.08,-.6}};
    mg->om=.3; mg->ol=.7; mg->xnow=mg->x; mg->xstop=-log1p(redshift); mg->dx=.1;
    RUN(integration_method_string_to_int(mg->integration_method,&mg->method_int,mg),mg->error_message);
    RUN(set_model(mg),mg->error_message);
    mg->f0=f_growth_LCDM(mg);
    RUN(mgpt_symmetron_prepare(mg),mg->error_message);
    printf("MGPT_TEST {\"f0\":%.17g,\"displacements\":[",mg->f0);
    for (int i=0;i<4;++i) {
        const double k=configs[i][0],p=configs[i][1],x=configs[i][2];
        const double out=hypot(k+p*x,p*sqrt((1-x)*(1+x)));
        struct mgpt_lpt3 d=mgpt_symmetron_displacement3(k,p,x,mg);
        struct mgpt_lpt2 a=mgpt_symmetron_displacement2(out,k,p,x,(1-x)*(1+x),mg);
        CHECK(mg->integration_status != _FAILURE_,mg->error_message);
        const double fk=f_growth(k,mg),fp=f_growth(p,mg);
        printf("%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]",
               i ? "," : "",d.plus.density,d.plus.velocity,d.minus.density,d.minus.velocity,
               d.density,d.velocity,fk,fp,a.density,a.velocity);
    }
    printf("]}\n");
    free(mg->karrayTable);
    return 0;
}

int main(int argc, char **argv) {
    struct precision pr = {0}; struct background ba = {0};
    struct thermodynamics th = {0}; struct perturbations pt = {0}; struct mgpt mg = {0};
    struct transfer tr = {0}; struct primordial pm = {0};
    struct harmonic hr = {0}; struct fourier fo = {0};
    struct distortions sd = {0}; struct lensing le = {0}; struct output op = {0}; ErrorMsg err;
    char *args[2];
    if (argc == 2 && strcmp(argv[1],"interpolation") == 0) return interpolation();
    CHECK(argc == 3, "Usage: test_mgpt_regression input|run|growth parameters.ini");
    args[0] = argv[0]; args[1] = argv[2];
    RUN(input_init(2,args,&pr,&ba,&th,&pt,&tr,&pm,&hr,&fo,&le,&sd,&op,&mg,err),err);
    if (strcmp(argv[1],"symmetron") == 0)
        return symmetron_probe(&mg, mg.has_zout ? mg.zout : op.z_pk[0]);
    if (strcmp(argv[1],"symmetron_lpt") == 0)
        return symmetron_lpt_probe(&mg, mg.has_zout ? mg.zout : op.z_pk[0]);
    if (strcmp(argv[1],"input") == 0) {
        printf("MGPT_TEST {\"enabled\":%d,\"mgpt\":%d,\"gsm\":%d,\"fkpt\":%d}\n",
               mg.has_mgpt,mg.has_mgpt_type,mg.has_gsm_type,mg.has_fkPT_type);
        free(mg.karrayTable);
        return 0;
    }
    RUN(background_init(&pr,&ba),ba.error_message);
    RUN(thermodynamics_init(&pr,&ba,&th),th.error_message);
    RUN(perturbations_init(&pr,&ba,&th,&pt),pt.error_message);
    RUN(primordial_init(&pr,&pt,&pm),pm.error_message);
    RUN(fourier_init(&pr,&ba,&th,&pt,&pm,&fo),fo.error_message);
    RUN(transfer_init(&pr,&ba,&th,&pt,&fo,&tr),tr.error_message);
    RUN(harmonic_init(&pr,&ba,&pt,&pm,&fo,&tr,&hr),hr.error_message);
    if (strcmp(argv[1],"solverfail") == 0) mg.maxnsteps = 1;
    RUN(mgpt_init(&pr,&ba,&th,&pt,&pm,&mg,&fo,&op),mg.error_message);
    if (mg.has_mgpt && mg.has_fkPT_type) {
        double error = 0.;
        for (int i=0; i<mg.Nk; ++i) {
            RUN(funcRSDMultipoles(mg.rsd_kfPT.kT[i],&mg),mg.error_message);
            double expected[] = {mg.rsd_kfPT.P0T[i],mg.rsd_kfPT.P2T[i],mg.rsd_kfPT.P4T[i]};
            for (int j=0; j<3; ++j) {
                CHECK(isfinite(mg.rsdfunctionsRow[j+1]),"Non-finite multipole");
                error = fmax(error,fabs(mg.rsdfunctionsRow[j+1]-expected[j])/fmax(1.,fabs(expected[j])));
            }
        }
        CHECK(error < 1.e-12,"Interpolated multipoles do not reproduce computed grid nodes");
        /* Verify the repaired neutrino expression independently at a finite k. */
        if (strcmp(argv[1],"growth") == 0) {
            double k=0.1, h2=mg.h*mg.h, nu=mg.fnu;
            double omrv=2.469e-5/(h2*(1.+(7./8.)*pow(4./11.,4./3.)*3.046));
            double pcb=(5.-sqrt(1.+24.*(1.-nu)))/4.;
            double pf=k/(mg.OmegaM0*h2);
            double yfs=17.2*nu*(1.+0.488*pow(nu,-7./6.))*pow(pf*3./nu,2.);
            double rf=exp(mg.xstop)/(omrv/mg.OmegaM0)/(1.+yfs);
            double expected=1.-pcb/(1.+pow(rf,0.7));
            CHECK(isfinite(f_growth(k,&mg)),"Non-finite neutrino growth");
            CHECK(fabs(mg.fNu-expected) < 1.e-12,"Incorrect neutrino free-streaming correction");
        }
        printf("MGPT_TEST {\"node_error\":%.17g,\"zout\":%.17g}\n",error,mg.zout);
    }
    RUN(mgpt_free(&mg),mg.error_message);
    RUN(harmonic_free(&hr),hr.error_message);
    RUN(transfer_free(&tr),tr.error_message);
    RUN(fourier_free(&fo),fo.error_message);
    RUN(primordial_free(&pm),pm.error_message);
    RUN(perturbations_free(&pt),pt.error_message);
    RUN(thermodynamics_free(&th),th.error_message);
    RUN(background_free(&ba),ba.error_message);
    return 0;
}
