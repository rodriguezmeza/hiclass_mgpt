#ifndef MGPT_SYMMETRON_H
#define MGPT_SYMMETRON_H
struct mgpt;
struct mgpt_symmetron_state {
    double eta_ssb, strength, seed_eta, seed[19];
};
struct mgpt_kernels2 { double F2, G2; };
struct mgpt_kernels3 { double F3, G3, F2minus, G2minus; };
/* CLPT conventions: (7/3) D2/(Dk Dp), with half its raw time
 * derivative; (21/10) D3/(Dk Dp^2), with one third its derivative. */
struct mgpt_lpt2 { double density, velocity; };
struct mgpt_lpt3 { struct mgpt_lpt2 plus, minus; double density, velocity; };
struct mgpt_lpt2 mgpt_symmetron_displacement2(double out, double k, double p,
                                            double cosine, double sine2, struct mgpt *);
struct mgpt_lpt3 mgpt_symmetron_displacement3(double k, double p, double cosine, struct mgpt *);
double mgpt_symmetron_mu(double eta, double k, struct mgpt *);
int mgpt_symmetron_prepare(struct mgpt *);
struct mgpt_kernels2 mgpt_symmetron_kernels2(double k, double p, double x, struct mgpt *);
struct mgpt_kernels3 mgpt_symmetron_kernels3(double k, double p, double x, struct mgpt *);
double mgpt_symmetron_gamma2(double eta, double k12, double k22, double out2, struct mgpt *);
double mgpt_symmetron_gamma3(double eta, const double k2[3], const double pair2[3], double out2, struct mgpt *);
#endif
