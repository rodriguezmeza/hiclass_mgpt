"""MGPT numerical regressions. Build and run with make test-mgpt PYTHON=python3.

Set MGPT_CLASS and MGPT_PROBE to test another build (including an ASan build).
The suite uses only Python's standard library and writes all data to a temp dir.
"""
import bisect
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("MGPT_CLASS", ROOT / "class")).resolve()
PROBE = Path(os.environ.get("MGPT_PROBE", ROOT / "test_mgpt_regression")).resolve()


def table(path):
    return [list(map(float, line.split())) for line in Path(path).read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]


def log_interpolate(rows, x):
    i = min(max(bisect.bisect_right([r[0] for r in rows], x), 1), len(rows)-1)
    x0, y0 = rows[i-1][:2]
    x1, y1 = rows[i][:2]
    t = math.log(x/x0) / math.log(x1/x0)
    return math.exp(math.log(y0) + t*math.log(y1/y0))


class MGPTRegression(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="mgpt-regression-")
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)
        self.counter = 0

    def run_model(self, overrides=None, command=None, success=True):
        self.counter += 1
        prefix = self.directory / ("run%d_" % self.counter)
        pars = {"output": "mPk", "P_k_max_h/Mpc": 2., "z_pk": 0.5,
                "overwrite_root": "yes", "k_per_decade_for_pk": 80, "k_per_decade_for_bao": 120,
                "Nk": 12, "kmin": 0.005, "kmax": 0.2,
                "nonlinear_mgpt_verbose": 1, "root": str(prefix).rstrip("_")}
        pars.update(overrides or {})
        ini = self.directory / ("run%d.ini" % self.counter)
        ini.write_text("".join("%s = %s\n" % (k, v) for k, v in pars.items()))
        args = [str(CLASS), str(ini)] if command is None else [str(PROBE), command, str(ini)]
        env = dict(os.environ, OMP_NUM_THREADS="1")
        result = subprocess.run(args, cwd=self.directory, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        if success:
            self.assertEqual(result.returncode, 0, result.stdout)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout)
        return prefix, result.stdout

    def probe_json(self, command, overrides=None):
        _, output = self.run_model(overrides, command=command)
        line = next(line for line in output.splitlines() if line.startswith("MGPT_TEST "))
        return json.loads(line[len("MGPT_TEST "):])

    def assert_same_spectrum(self, actual, reference, tolerance=0.005):
        checked = 0
        for k, power, *_ in actual:
            if 0.002 < k < 0.08:
                self.assertTrue(math.isfinite(power) and power > 0.)
                self.assertAlmostEqual(power/log_interpolate(reference, k), 1., delta=tolerance)
                checked += 1
        self.assertGreater(checked, 10)

    def psl(self, prefix):
        return table(str(prefix) + "Output_mgpt/PSL.dat")

    def test_interpolation_known_linear_functions_and_bounds(self):
        result = subprocess.run([str(PROBE), "interpolation"], text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_actual_multipoles_reproduce_all_nodes_on_small_and_irregular_grids(self):
        for params in [{"Nk": 1}, {"Nk": 2}, {"Nk": 12},
                       {"karray": "0.005,0.014,0.06,0.13,0.2"},
                       {"has_k_logspaced": "yes"}]:
            with self.subTest(params=params):
                result = self.probe_json("run", params)
                self.assertLess(result["node_error"], 1.e-12)

    def test_long_custom_grid_is_read_without_truncation(self):
        values = ','.join('%.16e' % (0.005*40**(i/79)) for i in range(80))
        self.assertGreater(len(values),1024)
        result = self.probe_json('run', {'karray':values,'nquadSteps':32})
        self.assertLess(result['node_error'],1e-12)
        _, output = self.run_model({'karray': '0.1,'*5000}, command='input', success=False)
        self.assertIn('too long', output)

    def test_class_spectrum_is_not_rescaled_twice(self):
        for z in [0., 0.5, 1.]:
            spectra = []
            for rescale in [0, 1]:
                with self.subTest(z=z, rescale=rescale):
                    prefix, _ = self.run_model({"z_pk": z, "rescalePS": rescale})
                    spectra.append(self.psl(prefix))
                    self.assert_same_spectrum(spectra[-1], table(str(prefix)+"pk.dat"))
            for a, b in zip(*spectra):
                self.assertAlmostEqual(a[1]/b[1], 1., delta=1.e-8)

    def test_multiple_redshifts_use_first_epoch_by_default(self):
        for first, last in [(0., 0.5), (0.5, 0.), (1., 0.5)]:
            with self.subTest(first=first):
                prefix, _ = self.run_model({"z_pk": "%g,%g" % (first, last)})
                self.assert_same_spectrum(self.psl(prefix), table(str(prefix)+"z1_pk.dat"))

    def test_explicit_zout_is_honored_and_extends_linear_coverage(self):
        for z in [0., 1.]:
            with self.subTest(z=z):
                selected, _ = self.run_model({"z_pk": "0.5,0.25", "zout": z})
                reference, _ = self.run_model({"z_pk": z})
                self.assert_same_spectrum(self.psl(selected), table(str(reference)+"pk.dat"))
                self.assertTrue(Path(str(selected)+"z%g_rsd_multipoles.dat" % z).exists())
                metadata = Path(str(selected)+"z%g_linear.dat" % z).read_text()
                self.assertIn("# z=%g," % z, metadata)

    def test_external_spectrum_input_epochs(self):
        for input_z, rescale in [(0., 1), (0.5, 0)]:
            with self.subTest(input_z=input_z):
                source, _ = self.run_model({"z_pk": input_z})
                input_file = self.directory / ("external_%s.dat" % input_z)
                input_file.write_text("".join("%.12g %.12g\n" % tuple(row[:2])
                                             for row in table(str(source)+"pk.dat")))
                external, _ = self.run_model({"fnamePS": input_file, "rescalePS": rescale})
                reference, _ = self.run_model()
                self.assert_same_spectrum(self.psl(external), self.psl(reference), tolerance=0.01)

    def test_exclusive_modes_and_disable_switch(self):
        for mode, expected in [("MGPT", [1,0,0]), ("GSM", [0,1,0]), ("fkPT", [0,0,1])]:
            parsed = self.probe_json("input", {"non_linear_mgpt_type": mode})
            self.assertEqual([parsed[x] for x in ["mgpt","gsm","fkpt"]], expected)
        parsed = self.probe_json("input", {"non_linear_mgpt": "none"})
        self.assertFalse(parsed["enabled"])
        prefix, _ = self.run_model({"non_linear_mgpt": "none"})
        self.assertTrue(Path(str(prefix)+"pk.dat").exists())
        self.assertFalse(Path(str(prefix)+"z0.5_rsd_multipoles.dat").exists())
        # CMB/background-only inputs must not access an absent matter spectrum.
        self.assertFalse(self.probe_json("input", {"output": "tCl"})["enabled"])

    def test_invalid_inputs_are_rejected(self):
        for params, message in [({"zout": -0.1}, "zout"), ({"Nk": 0}, "Nk"),
                                ({"karray": "0.1,0.05"}, "karray"),
                                ({"karray": "0.05,0.05"}, "karray"),
                                ({"kmin": 0}, "positive"),
                                ({"root": "x"*2000}, "too long"),
                                ({"base_path": "x"*2000}, "too long"),
                                ({"fnamePS": "x"*224}, "too long"),
                                ({"non_linear_mgpt_type": "typo"}, "Unknown"),
                                ({"mgModel": "UnknownModel"}, "Unsupported"),
                                ({"rescalePS": 2}, "rescalePS"),
                                ({"has_only_mgpt": "yes"}, "unsupported")]:
            with self.subTest(params=params):
                _, output = self.run_model(params, command="input", success=False)
                self.assertIn(message, output)

    def test_neutrino_correction_is_finite_and_matches_prescription(self):
        self.probe_json("growth", {"N_ncdm": 1, "m_ncdm": 0.06})

    def test_growth_integration_failure_is_reported(self):
        _, output = self.run_model(command="solverfail", success=False)
        self.assertIn("growth normalization", output)

    def test_unsupported_background_requires_disabling_mgpt(self):
        _, output = self.run_model({"Omega_k": 0.01}, success=False)
        self.assertIn("MGPT kernels require", output)
        self.run_model({"Omega_k": 0.01, "non_linear_mgpt": "none"})

    def test_hu_sawicki_recovers_gr_for_small_field(self):
        gr, _ = self.run_model()
        hs, _ = self.run_model({"mgModel": "HS", "logfR0": -20})
        self.assert_same_spectrum(self.psl(hs), self.psl(gr), tolerance=0.0001)


if __name__ == "__main__":
    unittest.main(verbosity=2)
