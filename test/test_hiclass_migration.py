"""hi_class 3.4 integration checks against the unmodified supplied release.

The fixture comes from an independent native CLI build, not from this wrapper.
Run with PYTHONPATH=python python3 test/test_hiclass_migration.py.
"""
import json
from pathlib import Path
import unittest

import numpy as np
import classy
from classy import Class, HiClass, CosmoSevereError

REFERENCE = json.loads((Path(__file__).parent / 'fixtures/hi_class_3_4_reference.json').read_text())


class HiClassMigration(unittest.TestCase):
    def test_version_and_import_compatibility(self):
        self.assertEqual(classy.__version__, '3.4.0.1')
        self.assertIs(Class, HiClass)

    def test_native_release_matter_and_cmb_reference(self):
        for name, case in REFERENCE['cases'].items():
            with self.subTest(model=name):
                model = Class()
                model.set({**case['parameters'], 'non_linear_mgpt': 'none'})
                try:
                    model.compute()
                    for z, rows in case['pk'].items():
                        actual = [model.pk_lin(k*model.h(), float(z))*model.h()**3
                                  for k, _ in rows]
                        np.testing.assert_allclose(actual, np.array(rows)[:, 1], rtol=2e-9)
                    cls = model.raw_cl(300)
                    # Native CLI writes l(l+1) C_l/(2pi), dimensionless.
                    for row in case['cl']:
                        ell = int(row[0])
                        actual = [cls[key][ell]*ell*(ell+1)/(2*np.pi)
                                  for key in ('tt','ee','te','bb','pp','tp')]
                        np.testing.assert_allclose(actual, row[1:7], rtol=2e-9, atol=1e-30)
                finally:
                    model.struct_cleanup()

    def test_shooting_with_mgpt_epoch_and_custom_grid(self):
        model = Class()
        parameters = {'output':'mPk', '100*theta_s':1.041, 'z_pk':0,
                      'zout':.7, 'P_k_max_h/Mpc':1, 'mgModel':'LCDM',
                      'karray':'0.01,0.04,0.1', 'nquadSteps':32}
        model.set(parameters)
        try:
            model.compute(['spectra'])  # Legacy level maps to the harmonic stage.
            self.assertEqual(model.pars, parameters)
            self.assertTrue(np.isfinite(model.pk_mgpt(.04*model.h(),.7)))
            for k in (.01,.04,.1):
                self.assertTrue(np.isfinite(model.mgpt_fkpt_rsd_functions(k)).all())
            with self.assertRaises(CosmoSevereError):
                model.pk_mgpt(.04*model.h(),0)
        finally:
            model.struct_cleanup()

    def test_long_custom_wavenumber_list(self):
        model = Class()
        grid = np.geomspace(.01,.1,80)
        values = ','.join('%.16e' % k for k in grid)
        self.assertGreater(len(values),1024)
        model.set({'output':'mPk','z_pk':.5,'karray':values,'nquadSteps':32})
        try:
            model.compute(['mgpt'])
            for k in grid[::19]:
                self.assertTrue(np.isfinite(model.mgpt_fkpt_rsd_functions(k)).all())
        finally:
            model.struct_cleanup()

    def test_path_fields_keep_their_own_bounds(self):
        for key, size in [('base_path',2000), ('sBBN file',256), ('root',2000), ('fnamePS',224)]:
            with self.subTest(parameter=key):
                model = Class()
                try:
                    model.set({key:'x'*size})
                    with self.assertRaisesRegex(CosmoSevereError,'too long'):
                        model.compute(['input'])
                finally:
                    model.struct_cleanup()

    def test_parameter_buffers_reject_oversized_values(self):
        model = Class()
        try:
            model.set({'output': 'x'*16384})
            with self.assertRaisesRegex(CosmoSevereError, 'too long'):
                model.compute(['input'])
            model.empty()
            model.set({'non_linear_mgpt':'none'})
            model.compute(['background'])
            self.assertTrue(np.isfinite(model.Hubble(0)))
        finally:
            model.struct_cleanup()


if __name__ == '__main__':
    unittest.main(verbosity=2)
