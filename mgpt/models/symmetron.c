/* Symmetron Eulerian kernels, ported from fkPT2's model_SymmetronFull,
 * and longitudinal displacement kernels for CLPT and GSM.
 * Morales-Navarrete & Cervantes-Cota, arXiv:2506.09304v3, Secs. 2.2, 4.2.
 * Canonical quartic potential, quadratic conformal coupling, tracking
 * minimum, Abar=1, flat LCDM expansion. Eulerian KG recursion contains
 * the interactions represented by M2/M3 and frame lagging in LPT.
 * G_n is normalized by f0, as required by the native fkPT velocity loops.
 */
#include "mgpt.h"
#include "diffeqs.h"
#include <float.h>

struct geometry {
    double k, p, pair[2], a[2], ar[2], b[2], outer[2][3];
    int third;
};

static int sym_integrate(struct mgpt *pmgpt, double y[], int n,
                         double start, double stop,
                         void (*rhs)(double, double [], double [], struct mgpt *),
                         const void *context, double *floor)
{
    if (start == stop) return _SUCCESS_;
    struct mgpt run = *pmgpt;
    int good, bad;
    run.kernel_context = context;
    run.ode_scale_floor = floor;
    run.kmax_nr = 0;
    int status = odeint(y,n,start,stop,pmgpt->eps,pmgpt->dx,pmgpt->dxmin,
        &good,&bad,pmgpt->maxnsteps,rhs,
        pmgpt->method_int == 0 ? bsstep : rkqs_mgpt,&run);
    if (status == _FAILURE_) {
        pmgpt->integration_status = _FAILURE_;
        snprintf(pmgpt->error_message, _ERRORMSGSIZE_, "SymmetronFull integration: %s", run.error_message);
    }
    return status;
}

double mgpt_symmetron_mu(double eta, double k, struct mgpt *pmgpt)
{
    
    const struct mgpt_symmetron_state *state = &pmgpt->symmetron;
    if (state->strength == 0 || eta <= state->eta_ssb || k == 0)
        return 1;
    const double s = -expm1(3*(state->eta_ssb-eta));
    const double ratio = exp(eta)*pmgpt->symmetron_m0*sqrt(s)/fabs(k);
    return 1 + state->strength*s/(1+ratio*ratio);
}

struct scalar_time { double s, t, inv_am2, prefactor, screening; };
static struct scalar_time scalar_time(struct mgpt *pmgpt,
                                      double eta)
{
    const struct mgpt_symmetron_state *state = &pmgpt->symmetron;
    struct scalar_time time = {0};
    if (eta <= state->eta_ssb || state->strength == 0 || pmgpt->screening == 0)
        return time;
    time.s = -expm1(3*(state->eta_ssb-eta));
    time.t = exp(3*(state->eta_ssb-eta));
    time.inv_am2 = 1/pow(exp(eta)*pmgpt->symmetron_m0, 2);
    const double E2 = pmgpt->om*exp(-3*eta) + 1-pmgpt->om;
    const double assb = pmgpt->symmetron_a_ssb;
    /* C * Q/H^2 = prefactor * Q/m0^2; C=phi0^2/M^2. */
    time.prefactor = 3*pmgpt->om*state->strength/(assb*assb*assb*E2);
    time.screening = pmgpt->screening;
    return time;
}

/* W2 = s U2/sqrt(s). This combination remains finite for the internal
 * (p,-p) scalar mode as s -> 0+. Never discard that zero-mode response. */
static double w2(const struct scalar_time *t, double r1, double r2, double pair2)
{
    const double ratio = pair2 == 0 ? 1 : t->s/(pair2*t->inv_am2+t->s);
    return t->screening*ratio*(t->t*(r1+r2)/4 - 1.5*t->s*r1*r2);
}
static double gamma2(const struct scalar_time *t, double k12, double k22, double out2)
{
    if (t->s == 0 || out2 == 0) return 0;
    const double r1 = 0.5*t->t/(k12*t->inv_am2+t->s);
    const double r2 = 0.5*t->t/(k22*t->inv_am2+t->s);
    return -t->prefactor*(out2*t->inv_am2)*w2(t, r1, r2, out2);
}
static double gamma3(const struct scalar_time *t, const double k2[3],
                      const double pair2[3], double out2)
{
    if (t->s == 0 || out2 == 0) return 0;
    double r[3], avgw = 0, avgrw = 0;
    for (int i=0; i<3; ++i)
        r[i] = 0.5*t->t/(k2[i]*t->inv_am2+t->s);
    for (int i=0; i<3; ++i) {
        const double w = w2(t, r[(i+1)%3], r[(i+2)%3], pair2[i]);
        avgw += w/3;
        avgrw += r[i]*w/3;
    }
    /* Cubic potential plus two successive quadratic KG interactions.
     * screening multiplies each KG interaction; Born terms scale as S^2. */
    const double phi3 = -t->screening*(0.5*t->t*avgw - 3*t->s*avgrw
                         - 0.5*t->s*t->s*r[0]*r[1]*r[2])
                         /(out2*t->inv_am2+t->s);
    return -t->prefactor*(out2*t->inv_am2)*phi3;
}
double mgpt_symmetron_gamma2(double eta, double k12, double k22, double out2, struct mgpt *pmgpt)
{
    const struct scalar_time t = scalar_time(pmgpt, eta);
    return gamma2(&t, k12, k22, out2);
}
double mgpt_symmetron_gamma3(double eta, const double k2[3], const double pair2[3], double out2, struct mgpt *pmgpt)
{
    const struct scalar_time t = scalar_time(pmgpt, eta);
    return gamma3(&t, k2, pair2, out2);
}

static void gr_rhs(double eta, double y[], double dy[], struct mgpt *pmgpt)
{
    
    const double B = 1.5*pmgpt->om/(pmgpt->om+(1-pmgpt->om)*exp(3*eta)), F = 2-B;
    for (int i=1; i<19; i+=2) {
        dy[i] = y[i+1];
        dy[i+1] = B*y[i]-F*y[i+1];
    }
    dy[3] += y[1]*y[2];
    dy[6] += y[2]*y[2];
    dy[7] += y[2]*y[3];
    dy[9] += y[2]*y[5];
    dy[11] += y[1]*y[4];
    dy[13] += y[1]*y[6];
    dy[16] += 2*y[2]*y[4];
    dy[18] += 2*y[2]*y[6];
}

int mgpt_symmetron_prepare(struct mgpt *pmgpt)
{
    struct mgpt_symmetron_state *s = &pmgpt->symmetron;
    const double a = exp(pmgpt->xnow), a2 = a*a, a3 = a2*a;
    double *y = s->seed;
    y[1]=y[2]=a;
    y[3]=5*a2/7; y[4]=3*a2/7; y[5]=2*a2/7; y[6]=4*a2/7;
    const double c[] = {5./18, 5./42, 1./9, 1./21, 1./6, 1./14,
                        2./9, 2./21, 2./21, 2./7, 8./63, 8./21};
    for (int i=0; i<12; ++i) y[7+i]=c[i]*a3;
    s->seed_eta = s->strength == 0 ? pmgpt->xstop : fmin(s->eta_ssb, pmgpt->xstop);
    return sym_integrate(pmgpt, y, 18, pmgpt->xnow, s->seed_eta, gr_rhs, NULL, NULL);
}

static struct geometry geometry(double k, double p, double x, int third)
{
    struct geometry g = {.k=k, .p=p, .third=third};
    const double transverse = p*sqrt(fmax(0, 1-x*x));
    for (int j=0; j<(third ? 2 : 1); ++j) {
        const double dot = (j==0 ? x : -x)*k*p;
        g.pair[j] = hypot(k+(j==0 ? x : -x)*p, transverse);
        g.a[j] = 1+dot/(k*k);
        g.ar[j] = 1+dot/(p*p);
        g.b[j] = g.pair[j]*g.pair[j]*dot/(2*k*k*p*p);
        if (third && g.pair[j] != 0) {
            const double odot = -p*p-dot;
            g.outer[j][0] = 1+odot/(p*p);
            g.outer[j][1] = 1+odot/(g.pair[j]*g.pair[j]);
            g.outer[j][2] = k*k*odot/(2*p*p*g.pair[j]*g.pair[j]);
        }
    }
    return g;
}

static void seed_kernel(const struct mgpt_symmetron_state *s, const struct geometry *g,
                         double y[])
{
    const double *z = s->seed;
    y[1]=y[3]=z[1]; y[2]=y[4]=z[2];
    for (int j=0; j<(g->third ? 2 : 1); ++j) {
        const double alpha = (g->a[j]+g->ar[j])/2;
        y[5+2*j] = alpha*z[3]+g->b[j]*z[5];
        y[6+2*j] = alpha*z[4]+g->b[j]*z[6];
    }
    if (g->third) {
        y[9]=y[10]=0;
        for (int j=0; j<2; ++j) {
            const double alpha = (g->a[j]+g->ar[j])/2;
            const double weights[] = {g->outer[j][0]*alpha, g->outer[j][0]*g->b[j],
                g->outer[j][1]*alpha, g->outer[j][1]*g->b[j],
                g->outer[j][2]*alpha, g->outer[j][2]*g->b[j]};
            for (int i=0; i<6; ++i) {
                y[9] += weights[i]*z[7+2*i]/3;
                y[10] += weights[i]*z[8+2*i]/3;
            }
        }
    }
}

static void kernel_rhs(double eta, double y[], double dy[], struct mgpt *pmgpt)
{
    const struct geometry *g = pmgpt->kernel_context;
    /* Only called on the broken-symmetry interval. Use its right-hand
     * endpoint value: the collapsed cubic source has a finite jump. */
    const struct mgpt_symmetron_state *state = &pmgpt->symmetron;
    if (eta == state->eta_ssb) eta = nextafter(eta, INFINITY);
    if (pmgpt->ode_scale_floor != NULL) {
        /* Squeezed/collapsed kernels can cross zero while their sources are
         * differences of finite terms. A relative-only error target below
         * roundoff then drives the step below one ulp in eta. Bound that
         * absolute target by roundoff in the natural growing-mode scales;
         * ordinary nonzero kernels retain the requested relative tolerance.
         * The floor is local to this solve, including OpenMP evaluations. */
        const double roundoff = 64*DBL_EPSILON/pmgpt->eps;
        const double second = roundoff*fabs(y[1]*y[3]);
        for (int j=0; j<(g->third ? 2 : 1); ++j) {
            const double angular = 1+fabs((g->a[j]+g->ar[j])/2)+fabs(g->b[j]);
            pmgpt->ode_scale_floor[5+2*j] = pmgpt->ode_scale_floor[6+2*j] = second*angular;
        }
        if (g->third) {
            const double ratio = g->k/g->p;
            pmgpt->ode_scale_floor[9] = pmgpt->ode_scale_floor[10] =
                roundoff*fabs(y[1]*y[3]*y[3])*fmax(1,ratio*ratio);
        }
    }
    const double B = 1.5*pmgpt->om/(pmgpt->om+(1-pmgpt->om)*exp(3*eta)), F = 2-B;
    const struct scalar_time t = scalar_time(pmgpt, eta);
    dy[1]=y[2]; dy[2]=B*mgpt_symmetron_mu(eta,g->k,pmgpt)*y[1]-F*y[2];
    dy[3]=y[4]; dy[4]=B*mgpt_symmetron_mu(eta,g->p,pmgpt)*y[3]-F*y[4];
    for (int j=0; j<(g->third ? 2 : 1); ++j) {
        const int n=5+2*j;
        dy[n]=y[n+1]+(g->a[j]*y[2]*y[3]+g->ar[j]*y[4]*y[1])/2;
        dy[n+1]=B*mgpt_symmetron_mu(eta,g->pair[j],pmgpt)*y[n]-F*y[n+1]
            +g->b[j]*y[2]*y[4]
            +gamma2(&t,g->k*g->k,g->p*g->p,g->pair[j]*g->pair[j])*y[1]*y[3];
    }
    if (g->third) {
        dy[9]=y[10];
        dy[10]=B*mgpt_symmetron_mu(eta,g->k,pmgpt)*y[9]-F*y[10];
        for (int j=0; j<2; ++j) {
            const int n=5+2*j;
            dy[9]+=(g->outer[j][0]*y[4]*y[n]+g->outer[j][1]*y[n+1]*y[3])/3;
            dy[10]+=2*(g->outer[j][2]*y[4]*y[n+1]
                 +gamma2(&t,g->p*g->p,g->pair[j]*g->pair[j],g->k*g->k)*y[3]*y[n])/3;
        }
        const double modes[] = {g->k*g->k,g->p*g->p,g->p*g->p};
        const double pairs[] = {0,g->pair[1]*g->pair[1],g->pair[0]*g->pair[0]};
        dy[10]+=gamma3(&t,modes,pairs,g->k*g->k)*y[1]*y[3]*y[3];
    }
}

static void integrate_kernel(struct mgpt *pmgpt,
                               const struct geometry *g, double y[])
{
    const struct mgpt_symmetron_state *s = &pmgpt->symmetron;
    seed_kernel(s,g,y);
    double scale_floor[11] = {0};
    if (sym_integrate(pmgpt, y, g->third ? 10 : 6, s->seed_eta,
                      pmgpt->xstop, kernel_rhs, g, scale_floor) == _FAILURE_)
        for (int i=1; i<=(g->third ? 10 : 6); ++i) y[i]=NAN;
}
struct mgpt_kernels2 mgpt_symmetron_kernels2(double k, double p, double x, struct mgpt *pmgpt)
{
    const struct geometry g = geometry(k,p,x,0);
    double y[7];
    integrate_kernel(pmgpt,&g,y);
    return (struct mgpt_kernels2){y[5]/(y[1]*y[3]),y[6]/(pmgpt->f0*y[1]*y[3])};
}
struct mgpt_kernels3 mgpt_symmetron_kernels3(double k, double p, double x, struct mgpt *pmgpt)
{
    const struct geometry g = geometry(k,p,x,1);
    double y[11];
    integrate_kernel(pmgpt,&g,y);
    const double norm=y[1]*y[3]*y[3];
    return (struct mgpt_kernels3){y[9]/norm,y[10]/(pmgpt->f0*norm),
                    y[7]/(y[1]*y[3]),y[8]/(pmgpt->f0*y[1]*y[3])};
}

/* Longitudinal displacement equations obtained by differentiating the
 * density map, Aviles et al. 1809.07713 Eqs. (2.33)-(2.34). We evolve
 * the displacement residuals themselves: subtracting the bulk-flow pieces
 * from numerically integrated F2/F3 loses precision in squeezed triangles.
 * The scalar vertices are the same Eulerian KG vertices used above; the
 * coordinate transformation therefore includes their frame-lagging terms.
 */
struct lpt_geometry {
    double k, p, x, sine2, pair[2], y[2], shape;
    int third;
};

/* Difference of Yukawa responses without subtracting two numbers near 1. */
static double mu_difference(double eta, double a2, double b2, struct mgpt *p)
{
    if (eta <= p->symmetron.eta_ssb || p->symmetron.strength == 0) return 0;
    const double s = -expm1(3*(p->symmetron.eta_ssb-eta));
    const double mass2 = pow(exp(eta)*p->symmetron_m0, 2)*s;
    return p->symmetron.strength*s*(mass2/(b2+mass2))*((a2-b2)/(a2+mass2));
}

static void lpt_rhs(double eta, double y[], double dy[], struct mgpt *p)
{
    const struct lpt_geometry *g = p->kernel_context;
    if (eta == p->symmetron.eta_ssb) eta = nextafter(eta, INFINITY);
    const double B = 1.5*p->om/(p->om+(1-p->om)*exp(3*eta)), drag = 2-B;
    const double k2 = g->k*g->k, p2 = g->p*g->p, x2 = g->x*g->x;
    const double mk = mgpt_symmetron_mu(eta,g->k,p), mp = mgpt_symmetron_mu(eta,g->p,p);
    const struct scalar_time time = scalar_time(p,eta);
    dy[1]=y[2]; dy[2]=B*mk*y[1]-drag*y[2];
    dy[3]=y[4]; dy[4]=B*mp*y[3]-drag*y[4];
    double inner[2], pair_mu[2];
    for (int j=0; j<(g->third ? 2 : 1); ++j) {
        const double sign = j == 0 ? 1 : -1;
        const double pair2 = g->pair[j]*g->pair[j];
        const double cosine = sign*g->x;
        pair_mu[j] = mgpt_symmetron_mu(eta,g->pair[j],p);
        inner[j] = gamma2(&time,k2,p2,pair2);
        const double source = B*(pair_mu[j]*g->sine2 +
            mu_difference(eta,pair2,k2,p)*cosine*(cosine+g->k/g->p) +
            mu_difference(eta,pair2,p2,p)*cosine*(cosine+g->p/g->k)) + 2*inner[j];
        const int n=5+2*j;
        dy[n]=y[n+1];
        dy[n+1]=B*pair_mu[j]*y[n]-drag*y[n+1]+source*y[1]*y[3];
    }
    if (g->third) {
        const double q=g->k/g->p, q2=q*q, t=q*g->x;
        const double product=g->y[0]*g->y[1];
        /* The f(k)-f(p) term vanishes for scale-independent growth. */
        const double cv = product > 0 ?
            4*q2*x2*(1+q2)*g->sine2/product : 0;
        double gravitational = g->shape*mp;
        if (q <= 1)
            gravitational += (0.5*cv-2*t*t)*mu_difference(eta,k2,p2,p);
        else if (product > 0) {
            const double gk=2*(q2*q2+q2*(1+x2-4*x2*x2)+x2)/product;
            gravitational += gk*mu_difference(eta,k2,p2,p);
        }
        double source = cv*y[4]*(y[2]*y[3]-y[1]*y[4]);
        for (int j=0; j<2; ++j) {
            const double sign=j == 0 ? 1 : -1;
            const double pair2=g->pair[j]*g->pair[j];
            const double c=g->y[j] > 0 ? (q2+sign*t)/g->y[j] : 0;
            const double h=sign*t*c;
            const double outer=gamma2(&time,p2,pair2,k2);
            const double coefficient = B*(
                (g->y[j] > 0 ? q2*g->sine2/g->y[j] : 0) +
                (g->y[j] > 0 ? -sign*t*(1+sign*t)/g->y[j]*(mp-1) : 0) +
                c*(pair_mu[j]-1) + h*mu_difference(eta,pair2,k2,p)) + 2*outer;
            source += coefficient*y[5+2*j]*y[3];
            const double a=1+sign*g->x/q, ar=1+sign*t;
            const double gp=g->y[j] > 0 ?
                pow((q+sign*g->x)*(1+sign*t),2)/g->y[j] : 0;
            gravitational += gp*mu_difference(eta,pair2,q <= 1 ? p2 : k2,p);
            source += (2*outer*a*ar+2*c*(1+sign*t)*inner[j])*y[1]*y[3]*y[3];
        }
        const double modes[]={k2,p2,p2}, pairs[]={0,g->pair[1]*g->pair[1],g->pair[0]*g->pair[0]};
        source += (B*gravitational+6*gamma3(&time,modes,pairs,k2))*y[1]*y[3]*y[3];
        dy[9]=y[10]; dy[10]=B*mk*y[9]-drag*y[10]+source;
    }
    if (p->ode_scale_floor != NULL) {
        const double floor=64*DBL_EPSILON/p->eps*fabs(y[1]*y[3]);
        for (int i=5; i<=(g->third ? 8 : 6); ++i) p->ode_scale_floor[i]=floor;
        if (g->third)
            p->ode_scale_floor[9]=p->ode_scale_floor[10]=floor*fabs(y[3])*fmax(1,k2/p2);
    }
}

static void integrate_displacements(const struct lpt_geometry *g, double y[], struct mgpt *p)
{
    const struct mgpt_symmetron_state *s=&p->symmetron;
    const double *z=s->seed;
    y[1]=y[3]=z[1]; y[2]=y[4]=z[2];
    for (int j=0; j<(g->third ? 2 : 1); ++j) {
        y[5+2*j]=g->sine2*(2*z[3]-z[1]*z[1]);
        y[6+2*j]=g->sine2*2*z[4];
    }
    if (g->third) {
        y[9]=g->shape*(2*z[11]-z[15]);
        y[10]=g->shape*(2*(z[12]+z[1]*z[4])-z[16]);
    }
    double floor[11]={0};
    if (sym_integrate(p,y,g->third ? 10 : 6,s->seed_eta,p->xstop,lpt_rhs,g,floor) == _FAILURE_)
        for (int i=1; i<=(g->third ? 10 : 6); ++i) y[i]=NAN;
}

struct mgpt_lpt2 mgpt_symmetron_displacement2(double out, double k, double p,
                                            double cosine, double sine2, struct mgpt *run)
{
    const struct lpt_geometry g={.k=k,.p=p,.x=cosine,.sine2=sine2,.pair={out,0}};
    double y[7];
    integrate_displacements(&g,y,run);
    const double norm=y[1]*y[3];
    return (struct mgpt_lpt2){(7./3)*y[5]/norm,(7./6)*y[6]/norm};
}

struct mgpt_lpt3 mgpt_symmetron_displacement3(double k, double p, double x, struct mgpt *run)
{
    struct lpt_geometry g={.k=k,.p=p,.x=x,.sine2=fmax(0,(1-x)*(1+x)),.third=1};
    const double q=k/p;
    for (int j=0; j<2; ++j) {
        const double sign=j == 0 ? 1 : -1;
        g.y[j]=pow(q+sign*x,2)+g.sine2;
        g.pair[j]=p*sqrt(g.y[j]);
        if (g.y[j] > 0) g.shape += q*q*g.sine2*g.sine2/g.y[j];
    }
    double y[11];
    integrate_displacements(&g,y,run);
    const double norm=y[1]*y[3];
    return (struct mgpt_lpt3){
        {(7./3)*y[5]/norm,(7./6)*y[6]/norm},
        {(7./3)*y[7]/norm,(7./6)*y[8]/norm},
        (21./10)*y[9]/(norm*y[3]),(7./10)*y[10]/(norm*y[3])};
}

