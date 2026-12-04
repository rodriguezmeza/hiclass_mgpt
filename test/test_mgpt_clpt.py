"""CLPT/GSM numerical and CLI regressions, including independent fkPT2 values.

The reference used fkPT2 revision 09968adb06c31ad3509ca07d356d4df4826bc3f3
on the prepared host spectrum (is_PS_input_LCDM=0), rebuilt with the LCDM
third-order geometry normalization corrected from 0.25 to 0.5. HS/DGP
reference kernels are unchanged. This aligns the DGP
normalization: this host applies absolute MG/GR growth, while fkPT2's default
input rescaling divides by the model's own large-scale growth. The 4e-4
relative tolerance allows the small background radiation difference between
CLASS and fkPT2's exactly matter+Lambda background. See mgpt/clpt/README.md.
"""
import json
import math
from pathlib import Path
import unittest

import test_mgpt_regression as regression

ROOT, table = regression.ROOT, regression.table

REFERENCE = json.loads((ROOT / 'test/fixtures/clpt_gsm_fkpt2.json').read_text())
SETTINGS = dict(REFERENCE['settings'], non_linear_mgpt_type='GSM',
                clpt_bs2=.7, c1eft=4., c2eft=2.5, s2eft=3.)


def write_spectrum(path):
    rows = []
    for i in range(1200):
        k = math.exp(math.log(1.e-5) + i / 1199 * math.log(400 / 1.e-5))
        rows.append('%.16e %.16e\n' % (k, 3.e6*k/(1+(k/.04)**2)**2))
    path.write_text(''.join(rows))


class CLPTRegression(unittest.TestCase):
    setUp = regression.MGPTRegression.setUp
    run_model = regression.MGPTRegression.run_model

    def run_clpt(self, **overrides):
        settings = dict(SETTINGS)
        settings.update(overrides)
        prefix, _ = self.run_model(settings)
        return prefix

    def test_fkpt2_lcdm_hs_dgp_correlations_and_velocities(self):
        spectrum = self.directory / 'smooth.dat'
        write_spectrum(spectrum)
        for model, expected in REFERENCE['cases'].items():
            with self.subTest(model=model):
                prefix = self.run_clpt(mgModel=model, fR0=1.e-5, fnamePS=spectrum,
                                       rescalePS=0, h=.67, omega_b=.022,
                                       omega_cdm=.3*.67**2-.022)
                for name, suffix in [('gsm','gsm'), ('clpt','clpt'), ('velocity','clpt_velocity')]:
                    actual = table(str(prefix) + 'z0.5_' + suffix + '.dat')
                    for reference in expected[name]:
                        row = min(actual, key=lambda r: abs(r[0]-reference[0]))
                        self.assertAlmostEqual(row[0], reference[0], delta=1.e-10)
                        for a, b in zip(row[1:], reference[1:]):
                            self.assertTrue(math.isfinite(a))
                            self.assertTrue(math.isclose(a, b, rel_tol=4.e-4,
                                                       abs_tol=1.e-6 if name=='clpt' else 1.e-8),
                                            (model, name, row[0], a, b))

    def test_density_bias_sum_and_single_point_grids(self):
        prefix = self.run_clpt(non_linear_mgpt_type='fkPT', gsm='false', clpt='yes',
                               clpt_bs2=0., Nr=1, rmin=80., rmax=80.)
        rows = table(str(prefix)+'z0.5_clpt.dat')
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row[0],80.)
        b1,b2,b01 = SETTINGS['clpt_b1'],SETTINGS['clpt_b2'],SETTINGS['clpt_b01']
        matter = math.fsum(row[2:5])+SETTINGS['c1eft']*row[12]
        tracer = (matter + b1*(row[5]+row[6]) + b1*b1*(row[7]+row[8]) +
                  b2*row[9] + b2*b2*row[10] + b1*b2*row[11] +
                  2*(1+b1)*b01*row[12] + b01*b01*row[13])
        self.assertAlmostEqual(row[14],matter,delta=1.e-14)
        self.assertAlmostEqual(row[15],tracer,delta=1.e-14)
        self.assertFalse(Path(str(prefix)+'z0.5_gsm.dat').exists())
        prefix = self.run_clpt(Ns=1,smin=80.,smax=80.)
        self.assertEqual(table(str(prefix)+'z0.5_gsm.dat')[0][0],80.)

    def test_invalid_ranges_and_nonfinite_settings_are_rejected(self):
        cases = [({'clpt_Nk':1},'clpt_Nk'), ({'Nr':0},'Nr'),
                 ({'clpt_kmin':0},'clpt_kmin'), ({'clpt_kmax':1000},'spectrum'),
                 ({'clpt_pmax':1e-8},'cutoff'), ({'clpt_b1':'nan'},'invalid number'),
                 ({'ngausslegpoints':1},'ngausslegpoints'),
                 ({'gsm_width':'inf'},'invalid number'), ({'Ns':0},'Ns'),
                 ({'gsm_NGL':2},'gsm_NGL'), ({'gsm_sizeyT':3},'gsm_sizeyT'),
                 ({'smin':0},'smin'), ({'gsm':'typo'},'true/false'),
                 ({'s2eft':-1e6},'positive'),
                 ({'sigma2eft':2},'only one')]
        for override, message in cases:
            with self.subTest(override=override):
                settings = dict(SETTINGS, **override)
                _, output = self.run_model(settings,success=False)
                self.assertIn(message, output)

    def test_disable_switch_and_selected_epoch(self):
        prefix = self.run_clpt(non_linear_mgpt='none')
        self.assertFalse(Path(str(prefix)+'z0.5_gsm.dat').exists())
        prefix = self.run_clpt(z_pk='0,0.5',zout=.5)
        self.assertTrue(Path(str(prefix)+'z0.5_gsm.dat').exists())
        self.assertIn('z=0.5',Path(str(prefix)+'z0.5_gsm.dat').read_text())

    def addon(self, prefix, name):
        return table(str(prefix)+'z0.5_'+name+'.dat')

    def test_symmetron_gr_limits(self):
        gr=self.run_clpt()
        for model in ['Symmetron','SymmetronFull']:
            for limits in [dict(beta0=0),dict(a_ssb=.9)]:
                with self.subTest(model=model,limits=limits):
                    prefix=self.run_clpt(mgModel=model,m0=.2,**limits)
                    for name in ['clpt','gsm','clpt_velocity']:
                        for actual,reference in zip(self.addon(prefix,name),self.addon(gr,name)):
                            for a,b in zip(actual,reference):
                                self.assertTrue(math.isclose(a,b,rel_tol=3e-4,abs_tol=1e-6),
                                                (model,limits,name,a,b))

    def test_symmetron_nonlinear_screening_and_finite_moments(self):
        runs={name:self.run_clpt(mgModel=model,m0=.2,**params)
              for name,model,params in [('fast','Symmetron',{}),
                                        ('full','SymmetronFull',{}),
                                        ('unscreened','SymmetronFull',dict(screening=0))]}
        for prefix in runs.values():
            for name in ['qfunctions','clpt','clpt_velocity','gsm']:
                self.assertTrue(all(math.isfinite(v) for row in self.addon(prefix,name) for v in row))
            for r,xi,mean,parallel,perpendicular in self.addon(prefix,'clpt_velocity'):
                self.assertGreater(1+xi,0)
                self.assertGreater(parallel,0)
                self.assertGreater(perpendicular,0)
        self.assertEqual(table(str(runs['full'])+'Output_mgpt/PSL.dat'),
                         table(str(runs['unscreened'])+'Output_mgpt/PSL.dat'))
        for name in ['fast','unscreened']:
            difference=max(abs(a-b) for row,ref in zip(self.addon(runs['full'],'gsm'),
                                                       self.addon(runs[name],'gsm'))
                           for a,b in zip(row[1:],ref[1:]))
            self.assertGreater(difference,1e-5)

    def test_full_symmetron_weak_coupling_is_continuous(self):
        zero=self.run_clpt(mgModel='SymmetronFull',m0=.2,beta0=0)
        weak=self.run_clpt(mgModel='SymmetronFull',m0=.2,beta0=1e-5)
        for actual,reference in zip(self.addon(weak,'gsm'),self.addon(zero,'gsm')):
            for a,b in zip(actual,reference):
                self.assertTrue(math.isclose(a,b,rel_tol=2e-4,abs_tol=2e-7))


if __name__ == '__main__':
    unittest.main(verbosity=2)
