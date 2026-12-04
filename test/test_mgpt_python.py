"""Python API regressions. Build classy first and include python/ in PYTHONPATH."""
import math
import unittest

from classy import Class, CosmoSevereError, CosmoComputationError


class PythonMGPTRegression(unittest.TestCase):
    def cosmology(self, **overrides):
        cosmology = Class()
        pars = dict(output="mPk", z_pk=0.5, Nk=12, kmin=0.005, kmax=0.2,
                    k_per_decade_for_pk=80, k_per_decade_for_bao=120)
        pars.update(overrides)
        cosmology.set(pars)
        self.addCleanup(cosmology.struct_cleanup)
        return cosmology

    def test_power_returns_linear_spectrum_in_physical_units(self):
        c = self.cosmology()
        # Accessor must initialize MGPT itself, and return P rather than Q1.
        for k in [0.005, 0.02, 0.05]:
            self.assertAlmostEqual(c.pk_mgpt(k,0.5)/c.pk(k,0.5),1.,delta=0.001)
            self.assertEqual(c.pk_mgpt(k,0.5),c.psl_mgpt(k,0.5))
            self.assertTrue(math.isfinite(c.pslnw_mgpt(k,0.5)))

    def test_wrong_epoch_and_out_of_range_queries_raise(self):
        c = self.cosmology()
        with self.assertRaises(CosmoSevereError): c.pk_mgpt(0.02,0.)
        for k in [-1.,0.,math.nan,1000.]:
            with self.subTest(k=k), self.assertRaises(CosmoSevereError): c.pk_mgpt(k,0.5)
        for k in [0.001,0.3,math.nan]:
            with self.subTest(k=k), self.assertRaises(CosmoSevereError): c.mgpt_fkpt_rsd_functions(k)

    def test_explicit_epoch_and_disable_switch(self):
        c = self.cosmology(z_pk="0,0.5",zout=0.5)
        self.assertAlmostEqual(c.pk_mgpt(0.02,0.5)/c.pk(0.02,0.5),1.,delta=0.001)
        disabled = self.cosmology(non_linear_mgpt="none")
        with self.assertRaises(CosmoSevereError): disabled.pk_mgpt(0.02,0.5)
        with self.assertRaises(CosmoSevereError): disabled.mgpt_fkpt_rsd_functions(0.02)
        self.assertGreater(disabled.pk(0.02,0.5),0.)

    def test_multipole_units_and_repeat_cleanup(self):
        c = self.cosmology()
        # fkPT keeps the native h units used by existing MontePython likelihoods.
        for k in [0.005,0.02,0.2]:
            row = c.mgpt_fkpt_rsd_functions(k)
            self.assertEqual(row.shape,(4,))
            self.assertEqual(row[0],k)
            self.assertTrue(all(math.isfinite(v) for v in row))
        c.struct_cleanup()
        c.struct_cleanup()
        self.assertGreater(c.pk_mgpt(0.02,0.5),0.)

    def test_invalid_input_raises_with_initialized_error_buffer(self):
        c = self.cosmology(zout=-1.)
        with self.assertRaisesRegex(CosmoSevereError,"zout"):
            c.compute(["mgpt"])

    def test_both_symmetron_models_and_reinitialization(self):
        spectra = []
        for model in ["Symmetron", "SymmetronFull"]:
            c = self.cosmology(mgModel=model, beta0=1., m0=.2, a_ssb=.5,
                               Nk=3, nquadSteps=32)
            power = c.pk_mgpt(.02,.5)
            self.assertTrue(math.isfinite(power) and power > c.pk(.02,.5))
            row = c.mgpt_fkpt_rsd_functions(.1)
            self.assertTrue(all(math.isfinite(v) for v in row))
            spectra.append(power)
            c.struct_cleanup()
            self.assertAlmostEqual(c.pk_mgpt(.02,.5),power,delta=1e-8*power)
        self.assertEqual(*spectra)

    def test_q1_has_a_separate_accessor_in_mgpt_mode(self):
        c = self.cosmology(non_linear_mgpt_type="MGPT")
        q1 = c.q1_mgpt(0.02,0.5)
        self.assertTrue(math.isfinite(q1))
        self.assertGreater(q1,0.)
        self.assertNotAlmostEqual(q1,c.pk_mgpt(0.02,0.5))

    def clpt_cosmology(self, **overrides):
        pars = dict(Nk=3, nquadSteps=28, ngausslegpoints=8, clpt_Nk=24, clpt_kmax=8.,
                    NqperLogDecade=60, Nk_qFunctionsQuad=150,
                    rmin=45.,rmax=115.,Nr=3,smin=45.,smax=115.,Ns=3,
                    gsm_width=35.,clpt_b1=.65,clpt_b2=-.35,clpt_bs2=.7,
                    c1eft=4.,c2eft=2.5)
        pars.update(overrides)
        return self.cosmology(**pars)

    def test_configuration_space_tables_and_owned_copies(self):
        c = self.clpt_cosmology(gsm=True, sigma2eft=3.)
        self.assertEqual(c.gsm.shape,(3,4))
        self.assertEqual(c.clpt.shape,(3,16))
        self.assertEqual(c.qfunctions.shape[1],16)
        self.assertEqual(c.clpt_velocity.shape[1],5)
        self.assertEqual(c.mgpt_column_names('gsm'),('s','xi0','xi2','xi4'))
        self.assertEqual(c.mgpt_column_names('clpt')[-2:],('xi_matter','xi_tracer'))
        for name in ['clpt','qfunctions','clpt_velocity','gsm']:
            self.assertTrue(all(math.isfinite(v) for row in c.mgpt_table(name) for v in row))
        saved = c.gsm
        changed = c.gsm
        changed[0,1] = 123.
        self.assertEqual(c.gsm[0,1],saved[0,1])
        c.struct_cleanup()
        c.struct_cleanup()
        self.assertTrue((saved == c.gsm).all())
        alias = self.clpt_cosmology(non_linear_mgpt_type='GSM',s2eft=3.)
        self.assertTrue((saved == alias.gsm).all())

    def test_optional_configuration_space_tables(self):
        c = self.clpt_cosmology(clpt=True)
        self.assertIsNone(c.gsm)
        self.assertIsNone(c.clpt_velocity)
        self.assertEqual(c.clpt.shape,(3,16))
        self.assertIsNone(c.mgpt_column_names('gsm'))
        disabled = self.cosmology()
        self.assertIsNone(disabled.clpt)
        self.assertIsNone(disabled.qfunctions)
        with self.assertRaises(CosmoSevereError): c.mgpt_table('unknown')

    def test_gsm_runtime_error_allows_recomputation(self):
        c = self.clpt_cosmology(non_linear_mgpt_type='GSM',s2eft=-1.e6)
        with self.assertRaisesRegex(CosmoComputationError,'positive'):
            c.compute(['mgpt'])
        c.struct_cleanup()
        c.set(s2eft=3.)
        self.assertEqual(c.gsm.shape,(3,4))

    def test_both_symmetron_configuration_space_models(self):
        for model in ['Symmetron','SymmetronFull']:
            c=self.clpt_cosmology(gsm=True,mgModel=model,m0=.2,s2eft=3.)
            self.assertEqual(c.gsm.shape,(3,4))
            self.assertEqual(c.clpt.shape,(3,16))
            self.assertTrue(all(math.isfinite(v) for row in c.clpt_velocity for v in row))
            # Addons and Fourier multipoles are available together.
            self.assertTrue(all(math.isfinite(v) for v in c.mgpt_fkpt_rsd_functions(.1)))
            real=self.clpt_cosmology(clpt=True,mgModel=model,m0=.2)
            self.assertEqual(real.clpt.shape,(3,16))
            self.assertIsNone(real.gsm)


if __name__ == "__main__":
    unittest.main(verbosity=2)
