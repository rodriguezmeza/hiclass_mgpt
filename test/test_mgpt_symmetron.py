"""Symmetron equations and end-to-end CLI regressions (standard library only)."""
import json
import math
from pathlib import Path
import unittest

import test_mgpt_regression as regression
from test_mgpt_regression import table


def reference_growth(beta0=1., m0=1., a_ssb=.5, zout=.5):
    """Independent fixed-step RK4 solution of the linear growth equation."""
    def rhs(t, y):
        a = math.exp(t)
        s = max(0., 1-(a_ssb/a)**3)
        mu = 1+2*beta0**2*s*.01/(.01+a*a*m0*m0*s)
        B = 1.5*.3/(.3+.7*a**3)
        return [y[1], B*mu*y[0]-(2-B)*y[1]]
    y = [math.exp(-4)]*2
    end = -math.log1p(zout)
    bounds = sorted({-4., end, *([math.log(a_ssb)] if -4 < math.log(a_ssb) < end else [])})
    for start, stop in zip(bounds, bounds[1:]):
        n = math.ceil((stop-start)/.001)
        h = (stop-start)/n
        for i in range(n):
            t = start+i*h
            u = rhs(t,y)
            v = rhs(t+h/2,[a+h*b/2 for a,b in zip(y,u)])
            w = rhs(t+h/2,[a+h*b/2 for a,b in zip(y,v)])
            z = rhs(t+h,[a+h*b for a,b in zip(y,w)])
            y = [a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,u,v,w,z)]
    return y[0], y[1]/y[0]


class SymmetronRegression(unittest.TestCase):
    setUp = regression.MGPTRegression.setUp
    run_model = regression.MGPTRegression.run_model
    probe_json = regression.MGPTRegression.probe_json
    psl = regression.MGPTRegression.psl

    def probe(self, **parameters):
        return self.probe_json("symmetron", dict(mgModel="SymmetronFull", epsSolver=1e-10, **parameters))

    def test_full_kernels_match_independent_subset_spt_reference(self):
        fixture = json.loads((Path(__file__).parent/"fixtures/symmetron_kernels.json").read_text())
        for case in fixture["cases"]:
            for method in ["rkqs", "bsstep"]:
                with self.subTest(parameters=case["parameters"], method=method):
                    result = self.probe(**case["parameters"], integration_method=method)
                    for actual, expected in zip(result["kernels"],case["kernels"]):
                        for a,b in zip(actual[:6], expected):
                            self.assertTrue(math.isfinite(a))
                            self.assertAlmostEqual(a,b,delta=3e-10+5e-7*abs(b))
                        for a,b in zip(actual[:2],actual[6:]):
                            self.assertAlmostEqual(a,b,delta=1e-9+1e-9*abs(b))
                    self.assertEqual(result["kernels"][1][:2],[0.,0.])
                    for a,b in zip(result["vertices"][-1],case["vertices_at_a1"]):
                        self.assertAlmostEqual(a,b,delta=1e-13+1e-11*abs(b))

    def test_growth_matches_independent_rk4_across_transition(self):
        for pars in [{},dict(beta0=0),dict(m0=.2,beta0=.6,a_ssb=.4),dict(zout=1.5)]:
            with self.subTest(parameters=pars):
                actual=self.probe(**pars)
                D,f=reference_growth(**pars)
                self.assertAlmostEqual(actual["D"],D,delta=2e-8)
                self.assertAlmostEqual(actual["f"],f,delta=2e-8)

    def test_linear_law_and_scalar_boundary_limits(self):
        actual=self.probe()
        self.assertEqual(actual["mu"][:2],[[1.,1.,1.]]*2)
        self.assertEqual(actual["vertices"][:2],[[0.,0.]]*2)
        for row in actual["mu"]:
            self.assertEqual(row[0],1.)
        for k, mu in zip([0.,.1,10.],actual["mu"][-1]):
            self.assertAlmostEqual(mu,1+2*.875*k*k/(k*k+.875))
        # The collapsed cubic vertex has a finite right-hand jump. Its
        # zero-momentum intermediate scalar response must survive.
        self.assertGreater(actual["vertices"][2][1],1.)
        for beta in [0.,-1.]:
            other=self.probe(beta0=beta)
            if beta == 0:
                self.assertEqual(other["mu"],[[1.,1.,1.]]*4)
                self.assertEqual(other["vertices"],[[0.,0.]]*4)
            else:
                self.assertEqual(other["kernels"],actual["kernels"])
        self.assertEqual(self.probe(screening=0)["vertices"],[[0.,0.]]*4)

    def test_invalid_physical_parameters_and_legacy_postprocessor(self):
        cases=[(dict(beta0="nan"),"beta0"),(dict(beta0=1e200),"beta0"),
               (dict(m0=0),"m0"),(dict(m0=-1),"m0"),(dict(m0="inf"),"m0"),
               (dict(a_ssb=0),"a_ssb"),(dict(a_ssb=1.1),"a_ssb"),
               (dict(a_ssb=.01),"tauini"),(dict(tauini=-.5),"tauini"),
               (dict(non_linear_mgpt_type="MGPT"),"legacy MGPT"),
               (dict(has_mgpt_postprocessing="CLPT"),"legacy MGPT"),
               (dict(screening=-.1),"screening"),(dict(screening=1.1),"screening"),
               (dict(m0=1e200),"representable"),(dict(m0=1e-200),"representable")]
        for overrides, message in cases:
            with self.subTest(parameters=overrides):
                _,out=self.run_model(dict(mgModel="SymmetronFull",**overrides),command="input",success=False)
                self.assertIn(message,out)

    def test_displacements_reconstruct_independent_eulerian_reference(self):
        fixture=json.loads((Path(__file__).parent/'fixtures/symmetron_kernels.json').read_text())
        for case in fixture['cases']:
            for method in ['rkqs','bsstep']:
                pars=dict(mgModel='SymmetronFull',epsSolver=1e-9,
                          integration_method=method,**case['parameters'])
                result=self.probe_json('symmetron_lpt',pars)
                for config,raw,reference in zip(fixture['configs'],result['displacements'],case['kernels']):
                    k,p,x=config
                    dp,vp,dm,vm,d3,v3,fk,fp,qd,qv=raw
                    q=k/p
                    plus=1+q*q+2*q*x; minus=1+q*q-2*q*x
                    cp=(q*q+q*x)/plus if plus else 0.
                    cm=(q*q-q*x)/minus if minus else 0.
                    a,ar=1+x/q,1+q*x
                    am,arm=1-x/q,1-q*x
                    splus,sminus=3*dp/7,3*dm/7
                    sp,smp=6*vp/7,6*vm/7
                    f2=(splus+a*ar)/2
                    f2m=(sminus+am*arm)/2
                    g2=(sp+(a*ar-a)*fk+(a*ar-ar)*fp)/(2*result['f0'])
                    g2m=(smp+(am*arm-am)*fk+(am*arm-arm)*fp)/(2*result['f0'])
                    f3=(10*d3/21-q*x*cp*splus+q*x*cm*sminus-q*q*x*x)/6
                    rprime=(q*x*(cp*(sp+fp*splus)-cm*(smp+fp*sminus))+
                            q*q*x*x*(fk+2*fp))
                    continuity=(-q*x*fp*f2+cp*result['f0']*g2+
                                 q*x*fp*f2m+cm*result['f0']*g2m)/3
                    g3=((10*v3/7-rprime)/6-continuity)/result['f0']
                    for observed,expected in zip([f2,g2,f3,g3,f2m,g2m],reference):
                        self.assertTrue(math.isclose(observed,expected,rel_tol=2e-6,abs_tol=2e-9),
                                        (case['parameters'],config,method,observed,expected))
                    self.assertAlmostEqual(dp,qd,delta=2e-9+2e-7*abs(dp))
                    self.assertAlmostEqual(vp,qv,delta=2e-9+2e-7*abs(vp))

    def output(self, model, **pars):
        prefix,_=self.run_model(dict(mgModel=model,Nk=3,nquadSteps=32,**pars))
        return (self.psl(prefix),table(str(prefix)+"z0.5_kfunctions.dat"),
                table(str(prefix)+"z0.5_rsd_multipoles.dat"))

    def test_complete_runs_and_gr_limits(self):
        gr=self.output("LCDM")
        for model in ["Symmetron","SymmetronFull"]:
            with self.subTest(model=model):
                limit=self.output(model,beta0=0)
                # Exact Eulerian GR kernels and legacy large-scale kernels
                # have different discretization/cancellation errors in raw
                # loop integrals. Compare linear power and final multipoles;
                # the exact kernels are independently checked above.
                for actual,expected in [(limit[0],gr[0]),(limit[2],gr[2])]:
                    for row,ref in zip(actual,expected):
                        for a,b in zip(row,ref):
                            self.assertTrue(math.isfinite(a))
                            self.assertAlmostEqual(a,b,delta=.003*max(1.,abs(b)))
                self.assertTrue(all(math.isfinite(v) for row in limit[1] for v in row))
        fast=self.output("Symmetron",m0=.2)
        full=self.output("SymmetronFull",m0=.2)
        no_screen=self.output("SymmetronFull",m0=.2,screening=0)
        self.assertEqual(fast[0],full[0])
        self.assertEqual(full[0],no_screen[0])
        for dataset in full[1:]+no_screen[1:]:
            self.assertTrue(all(math.isfinite(v) for row in dataset for v in row))
        # Both exact higher-order vertices and screening affect the loop
        # output while leaving the common linear growth unchanged.
        for other in [fast,no_screen]:
            self.assertGreater(max(abs(a[1]-b[1]) for a,b in zip(full[1],other[1])),.01)


if __name__ == "__main__":
    unittest.main(verbosity=2)
