# CLPT/GSM with hi_class 3.4.0.1

CLPT and Gaussian streaming use the fkPT2 implementation from revision
`09968adb06c31ad3509ca07d356d4df4826bc3f3`, adapted from `addons/clpt` and
`addons/gsm`. The MIT license is retained in [LICENSE.fkpt2](LICENSE.fkpt2).
The quadratures, table columns, Lagrangian biases, tidal contractions and
EFT conventions follow that implementation. Symmetron displacement kernels
and a corrected LCDM third-order normalization extend it as described below.

The adapter calls this project's displacement growth solver, owns temporary
memory per run, and returns errors through the CLASS interface. No external
fkPT2 installation is needed. Configuration-space calculations run serially
because the host displacement solver mutates its run state; existing fkPT
OpenMP support is unaffected.

Enable `clpt = true` for real-space correlations, or `gsm = true` for both
CLPT and Gaussian-streaming multipoles. The default fkPT power-spectrum
output remains available in the same run. Selecting
`non_linear_mgpt_type = GSM` computes these configuration-space tables
without the fkPT power-spectrum loops; the old GSM postprocessing flag is
no longer required. The older MGPT real-space postprocessor remains
available separately through its original settings.

```python
from classy import Class

c = Class()
c.set({"output": "mPk", "z_pk": 0.5, "gsm": True,
       "rmin": 45, "rmax": 115, "Nr": 71,
       "smin": 45, "smax": 115, "Ns": 71,
       "clpt_b1": 0.65, "clpt_b2": -0.35, "clpt_bs2": -0.2,
       "c1eft": 4.0, "c2eft": 2.5, "s2eft": 3.0})
s, xi0, xi2, xi4 = c.gsm.T
r, xi, v12, sigma_parallel2, sigma_perp2 = c.clpt_velocity.T
xi_tracer = c.clpt[:, c.mgpt_column_names("clpt").index("xi_tracer")]
q_basis = c.qfunctions
c.struct_cleanup()
```

The arrays are independent copies, valid after cleanup. Omitted addons
return `None`. `mgpt_table(name)` and `mgpt_column_names(name)` accept
`clpt`, `qfunctions`, `clpt_velocity`, and `gsm`. The native tables are in
`mgpt.clpt_tables`, with their dimensions and column names. The CLI writes
`<root>z<zout>_<table>.dat`, with names and units in each header.

| Setting | Meaning and default |
| --- | --- |
| `clpt_b1`, `clpt_b2`, `clpt_bs2`, `clpt_b01` | Lagrangian density, quadratic density, tidal and curvature biases; all zero. Separate from Fourier `b1`, `b2`, `bs2`. |
| `rmin`, `rmax`, `Nr` | Linear real-space separation grid; `Nr=1` evaluates `rmin`. |
| `smin`, `smax`, `Ns` | Linear redshift-space separation grid; `Ns=1` evaluates `smin`. |
| `clpt_kmin`, `clpt_kmax`, `clpt_Nk` | Fourier limits 1e-4 to 20 h/Mpc; 160 logarithmic loop samples. |
| `clpt_pmax` | Internal loop momentum cutoff, 30 h/Mpc, capped by the prepared spectrum. |
| `nquadSteps`, `ngausslegpoints` | Loop radial and angular quadrature resolution. |
| `NqperLogDecade`, `Nk_qFunctionsQuad` | q-grid density (100), minimum Fourier integration panels (1200). |
| `gsm_width`, `gsm_sizeyT`, `gsm_NGL` | LOS half-window (100 Mpc/h), LOS quadrature size (160, rounded up to a multiple of four), angular nodes (16). |
| `c1eft`, `c2eft`, `s2eft` | Density, velocity and central variance counterterms, in (Mpc/h)^2; all zero by default. `sigma2eft` aliases `s2eft`; supply only one. |

Separations and mean infall velocity `v12 = v_pec/(a H)` are in Mpc/h.
Both central variances are in (Mpc/h)^2; the transverse variance describes
one component. Correlations are dimensionless. The velocity grid covers
the streaming window at spacing no larger than 0.5 Mpc/h. Nonpositive pair
densities or variances produce an error with the offending radius.

The addons use the prepared linear MG spectrum at `zout`, which defaults
to the first `z_pk`. Supported models are LCDM, Hu–Sawicki (`mgModel=HS`),
DGP, Symmetron, and SymmetronFull. The flat matter+Lambda background
requirement of MGPT also applies here.

For either Symmetron model, add `clpt=true` or `gsm=true` to an existing
input. Select `non_linear_mgpt_type=GSM` for configuration-space output
without the fkPT power-spectrum loops. Both modes expose the same four
Python tables and accept the same bias and EFT parameters.

| Symmetron setting | Meaning |
| --- | --- |
| `beta0` | Present scalar coupling; default 1. Both signs give the same force. |
| `m0` | Asymptotic scalar mass parameter in h/Mpc; default 1. |
| `a_ssb` | Symmetry-breaking scale factor; default 0.5. Requires `tauini < log(a_ssb)` for nonzero coupling. |
| `screening` | Nonlinear scalar interaction multiplier for SymmetronFull, from 0 through 1; default 1. Linear growth is unchanged. |

`Symmetron` uses the fast approximation: large-scale LCDM displacement
coefficients with the scale-dependent Symmetron linear spectrum and growth
rates. Nonlinear velocity legs differentiate these approximate
displacements using the growth rates of their individual input modes.
This extends the large-scale kernel approximation used by its fkPT branch.

`SymmetronFull` integrates the nonlinear second- and third-order
longitudinal displacements and their time derivatives. It uses the same
canonical quartic potential, quadratic conformal coupling, tracking
minimum and `Abar=1` assumptions as the existing Eulerian solver. Quadratic,
cubic and successive quadratic scalar interactions enter through the
shared Klein–Gordon vertices, including the collapsed zero-mode response.
The integration splits at symmetry breaking.

The implementation transforms the Eulerian density relations in
[Aviles et al. (2018), Eqs. 2.33–2.34](https://arxiv.org/abs/1809.07713)
into ODEs for the displacement residuals. This includes the coordinate
transformation (frame-lagging) contributions and avoids subtracting large
bulk-flow terms after solving squeezed Eulerian kernels. Their time
derivatives supply the GSM velocity kernels. The force model follows
[Morales-Navarrete and Cervantes-Cota, Sec. 4.2](https://arxiv.org/abs/2506.09304).

The LCDM third-order angular factor is corrected from `KR1/4` to `KR1/2`:
`KR1` is normalized at equal momenta and zero angle cosine, where the sum
of the two angular denominators is one. This restores the full third-order
displacement loop and its GR limit. The correction affects LCDM and fast
Symmetron CLPT/GSM; it does not change the fkPT power-spectrum solver or
the direct Hu–Sawicki/DGP displacement kernels.

See [the fast example](../../gravity_models/symmetron_clpt_gsm.ini) and
[the full example](../../gravity_models/symmetron_full_clpt_gsm.ini).
The full calculation solves momentum-dependent ODEs at each loop sample
and takes longer; `clpt_Nk`, `nquadSteps`, `ngausslegpoints` and `epsSolver`
control its resolution.

External `fnamePS` inputs retain the host's GR-input convention:
`rescalePS=0` means GR power at `zout`; `rescalePS=1` means GR power at z=0.
The host applies absolute MG/GR growth, including scale-independent DGP
growth. For direct comparison with fkPT2, pass the host's prepared spectrum
to fkPT2 with `is_PS_input_LCDM=0`.

Build and validate with `make class`, `make test-clpt PYTHON=python`,
and `make test-mgpt-asan PYTHON=python`. Select matching C/C++ compilers
when needed (for example `CC=clang CXX=clang++` on macOS). The migrated
build uses C++11 and pthreads by default. `test-gsm` is an alias for the same numerical suite.
`test/test_mgpt_python.py` checks table access, the variance alias, copy
ownership and recomputation after cleanup. Numerical fixtures were
calculated with a fresh fkPT2 build for a smooth analytic spectrum,
LCDM/F5/DGP, nonzero tidal bias and all three EFT terms. That reference
build applies the same LCDM angular normalization correction. GSM
multipoles agree within 4e-4 relative tolerance; small residuals include the
CLASS background's radiation contribution.

SymmetronFull displacements and velocity derivatives reconstruct the
independent subset-SPT reference fixture for F2, G2, F3 and G3 with both
RKQS and Bulirsch–Stoer integration. These checks include squeezed and
collapsed momenta, scalar screening and the unbroken phase. End-to-end
tests cover the zero-coupling and pre-transition GR limits, weak-coupling
continuity, the nonlinear screening response, positive velocity variances,
and both models through Python. The small full/legacy GR differences
retain the native solver's finite-start transients. Native tests also
check the density bias sum, single-point grids, selected epoch, disable
switch and error cases. The legacy `non_linear_mgpt_type=MGPT`
postprocessor remains unsupported for the Symmetron models.

See the [main README](../../README.md) and
[current manual](../../doc/manual/USER_GUIDE.md) for installation,
redshift handling, runtime tables and native hi_class model separation.
