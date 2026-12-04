# hiclass_mgpt user and developer manual

**hi_class 3.4.0.1 / CLASS 3.4.0 with MGPT, fkPT, Symmetron, and CLPT/GSM.**

This package combines the hi_class linear cosmology solver with modified-gravity
perturbation theory and configuration-space observables. Python imports remain
`from classy import Class`; `HiClass` is an alias. The engine was migrated from
CLASS 2.7.2 using `hi_class_public_2026-12-04.tar.gz`.
[UPSTREAM_VERSION.json](../../UPSTREAM_VERSION.json) records the archive checksum.

This is a modified distribution. Credit for hi_class belongs to Miguel
Zumalacarregui, Emilio Bellini, Ignacy Sawicki and their collaborators; credit
for CLASS belongs to Julien Lesgourgues, Thomas Tram and the CLASS contributors.
Please cite the [fkPT paper](https://doi.org/10.1088/1475-7516/2024/03/049), both
hi_class papers ([2017](https://arxiv.org/abs/1605.06102),
[2020](https://arxiv.org/abs/1909.01828)), and
[CLASS II](https://arxiv.org/abs/1104.2933), together with references relevant to
specific models. [BibTeX entries](../../references/hiclass_mgpt.bib) are included.

## Reading this manual

- [User and developer manual](../../doc/manual/USER_GUIDE.md)
- [PDF manual](../../doc/manual/CLASS_MANUAL.pdf) and [HTML manual](../../doc/manual/html/index.html)
- [Python installation and import guide](../../python/README)
- [CLPT/GSM parameters and conventions](../../mgpt/clpt/README.md)
- [Documentation build instructions](../../doc/README)

## Install

Requirements: Python 3.9 or newer, GNU Make, a C compiler and a C++11 compiler.
The build uses setuptools, wheel, Cython and NumPy; runtime dependencies are
NumPy and SciPy. OpenBLAS and an external fkPT2 installation are not required.

```sh
git clone https://github.com/rodriguezmeza/hiclass_mgpt.git
cd hiclass_mgpt
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install --editable .
```

On macOS, select Apple Clang explicitly if needed:

```sh
CC=clang CXX=clang++ python -m pip install --editable .
```

The default parallel backend uses pthreads. `OMP_NUM_THREADS=1` also limits the
native C++ worker pool. Optional OpenMP regions require matching compilers and
flags, for example `CC=gcc-15 CXX=g++-15 CLASS_OMP_FLAGS=-fopenmp` on the pip
command. Compiler names depend on the local installation.

For an offline build, first install setuptools >=64, wheel, Cython >=3,
NumPy >=1.23 and SciPy >=1.8, then add `--no-build-isolation --no-deps` to pip.
Wheels carry the BBN, HyRec and other runtime tables in `_classy_data` and run
outside the checkout. The `classy` distribution name is shared with other CLASS
builds; use a dedicated environment for this package.

## Verify the local import

```sh
python -c 'import classy; print(classy.__version__); print(classy.__file__)'
make check-classy PYTHON=python
```

The version is `3.4.0.1`. An editable import should resolve inside this checkout's
`python/` directory. After editing C, Cython or headers, run
`make rebuild-classy PYTHON=python`, then **restart Python or the notebook kernel**.
Compiled extensions do not reload into an existing session.

An ignored `Makefile.local` may hold workstation settings such as `CC`, `CXX`,
`PYTHON`, and `CLASS_PIP_FLAGS`. It is excluded from source distributions.
Command-line Make assignments override those settings.

## Compute linear power and fkPT multipoles

```python
import numpy as np
from classy import Class

cosmo = Class()
cosmo.set({
    "h": 0.67, "omega_b": 0.02237, "omega_cdm": 0.12,
    "A_s": 2.1e-9, "n_s": 0.965,
    "output": "mPk", "P_k_max_h/Mpc": 2.0,
    "z_pk": 0.5, "zout": 0.5,
    "non_linear_mgpt": "mgpt", "non_linear_mgpt_type": "fkPT",
    "mgModel": "HS", "logfR0": -5.0,
    "kmin": 0.005, "kmax": 0.2, "Nk": 40,
})
try:
    cosmo.compute(["mgpt"])
    h = cosmo.h()
    k_h = np.geomspace(0.005, 0.2, 40)  # h/Mpc
    p_linear_h = np.array([
        cosmo.pk_mgpt(h*k, 0.5)*h**3 for k in k_h
    ])  # (Mpc/h)^3
    multipoles_h = np.array([
        cosmo.mgpt_fkpt_rsd_functions(k) for k in k_h
    ])  # columns: k, P0, P2, P4; native h units
finally:
    cosmo.struct_cleanup()
```

Use `mgModel="LCDM"` for the GR baseline. Hu-Sawicki F5 and F6 correspond to
`mgModel="HS"` with `logfR0=-5` and `-6`, respectively; the default `nHS` is 1.
Specify either `fR0` (its magnitude) or `logfR0`, never both. Hold primordial
amplitude, background parameters and tracer settings fixed when forming ratios.

`pk_mgpt(k,z)` is the **linear** modified-gravity matter spectrum, with k in
1/Mpc and P in Mpc^3. `mgpt_fkpt_rsd_functions(k)` returns tracer multipoles with
k in h/Mpc and P in (Mpc/h)^3. These depend on bias and EFT parameters and differ
from linear matter power. Use `pk_lin` for the underlying hi_class linear
spectrum; `pk` follows the native nonlinear setting.

## Redshift and normalization

MGPT computes one epoch per instance. Set `zout` explicitly; otherwise the first
entry of `z_pk` is used. A query at another redshift raises an exception. Compute
a fresh model, or change `zout` and recompute, for each epoch. hi_class can still
store its native linear spectra at several redshifts in the same run.

The hi_class input spectrum is taken at `zout` and receives one MG/GR growth
conversion at that epoch. `rescalePS` does not apply another growth factor to
this internally generated spectrum. For external **GR** power in `fnamePS`,
`rescalePS=1` means input normalized at z=0; `rescalePS=0` means input already at
`zout`. External files use k in h/Mpc and P in (Mpc/h)^3.

## Gravity models and configuration-space observables

MGPT supports LCDM, Hu-Sawicki, DGP, USER, Symmetron and SymmetronFull selections
within its implemented flat matter-plus-Lambda background. Native hi_class
Horndeski backgrounds use `gravity_model` and require
`non_linear_mgpt="none"`. The native model presets set this switch explicitly.
`mgModel` and `gravity_model` select independent calculations.

Symmetron settings are `beta0`, `m0` in h/Mpc, and `a_ssb`; defaults are 1, 1 and
0.5. `Symmetron` uses a fast kernel approximation. `SymmetronFull` evolves the
nonlinear kernels; `screening=0` removes its nonlinear scalar interactions while
retaining modified linear growth. Both support the separate CLPT/GSM addons.

Set `clpt=true` for real-space correlations or `gsm=true` for CLPT plus Gaussian
streaming. `non_linear_mgpt_type=GSM` selects configuration-space calculations
without the fkPT Fourier loops. Python exposes independent copies through
`cosmo.clpt`, `cosmo.qfunctions`, `cosmo.clpt_velocity`, `cosmo.gsm`, and
`mgpt_column_names(name)`. See the [CLPT/GSM guide](../../mgpt/clpt/README.md) for
Lagrangian biases, EFT conventions and integration settings.

## Notebooks

Install `jupyterlab`, `ipykernel`, and `matplotlib` in the same environment as
`classy`, then start `python -m jupyterlab` from the checkout. Select that
environment's kernel and verify the printed extension path.

| Notebook | Comparison |
| --- | --- |
| [Linear power and fkPT](../../notebooks/local_classy_linear_fkpt_z0p5.ipynb) | LCDM, F5 and F6 at z=0, 0.5 and 1; spectra and ratios. |
| [Symmetron power spectra](../../notebooks/symmetron_lcdm_comparison_z0p5.ipynb) | LCDM, Symmetron and SymmetronFull at z=0.5. |
| [CLPT/GSM comparison](../../notebooks/clpt_gsm_lcdm_symmetron_comparison_z0p5.ipynb) | Correlations, velocities and streaming multipoles at z=0, 0.5 and 1, with convergence checks. |

Embedded outputs were regenerated with the migrated extension. Numerical
settings in examples are examples, not a convergence guarantee for every model.
The full Symmetron calculation and refined CLPT/GSM profiles take longer.

## Command-line and C++ builds

```sh
make -j4 class
mkdir -p output
./class gravity_models/symmetron.ini
./class gravity_models/lcdm_clpt_gsm.ini
make libclass.a
make -C cpp CXX=g++
```

Choose the C++ compiler to match the native library. `make class` builds the
CLI; `make all` additionally builds the static library and installs editable
`classy`. Native input options are documented in `explanatory.ini` and
`hi_class.ini`. The CLI numbers roots by default. `overwrite_root=yes` uses
the supplied root followed by an underscore; omit a trailing underscore in that
case to avoid a doubled separator.

## Migration and validation

The 3.4 engine splits matter spectra/nonlinear prescriptions into `fourier` and
angular spectra into `harmonic`, adds `distortions`, and moves native scalar
gravity into `gravity_smg/`. Recombination and data tables live in `external/`.
Legacy Python computation levels `spectra` and `nonlinear` remain aliases for
`harmonic` and `fourier`. Native verbosity options are `harmonic_verbose` and
`fourier_verbose`.

The previous interpolation overflow, repeated power normalization, and redshift
selection errors are covered by regressions. Long numeric lists are supported
up to 16383 UTF-8 bytes per value; paths and labels retain their smaller native
bounds. New engine and BBN/recombination defaults can change results relative
to version 2.7.2.

```sh
make test-mgpt test-clpt PYTHON=python
make test-classy test-hiclass-migration PYTHON=python
OMP_NUM_THREADS=1 python -m pytest -q --import-mode=importlib \
    --confcutdir=test test/test_weyl_output.py
make test-mgpt-asan PYTHON=python
make test-classy-packaging PYTHON=python CLASS_PIP_FLAGS=--no-build-isolation
```

Install `pytest` to run the Weyl suite. The validation record for the migration
is **53 passing tests**, plus AddressSanitizer and source/wheel/editable checks.
Reference fixtures compare matter and CMB spectra against an independent build
of the supplied release for LCDM and native `propto_omega`; other tests cover
MGPT normalization, epochs, interpolation, Symmetron and CLPT/GSM. AddressSanitizer
checks invalid memory access with leak detection disabled for platform
compatibility. Keep IEEE NaN/Inf behavior; do not enable `-ffast-math`.

## Attribution and support

For integration issues, use this repository's
[issue tracker](https://github.com/rodriguezmeza/hiclass_mgpt/issues).
The original projects are [hi_class](https://github.com/miguelzuma/hi_class_public)
and [CLASS](https://github.com/lesgourg/class_public). CLPT/GSM code adapted from
fkPT2 retains its [MIT notice](../../mgpt/clpt/LICENSE.fkpt2); third-party components
retain their own notices. Downloaded research papers and unused local dependency
copies are not part of the source publication; use the cited public links.

## Architecture and interfaces

### Module order

The command-line driver in `main/class.c` initializes input, background,
thermodynamics, perturbations, primordial spectra, Fourier spectra, transfer,
harmonic spectra, lensing, distortions, MGPT, and output, then frees allocations.
The wrapper inserts MGPT immediately after Fourier when the requested level
requires it. Both orderings provide the native linear spectrum before MGPT and
leave native angular spectra under the hi_class modules' control.

| Component | Responsibility |
| --- | --- |
| `include/`, `source/`, `tools/` | Native module structures, equations and numerical utilities. Several `.c` files compile as C++11. |
| `gravity_smg/` | Native hi_class gravity models and background/perturbation equations. |
| `external/` | HyRec2020, RecfastCLASS, heating, BBN, Halofit, HMcode and distortions data. |
| `mgpt/` | Growth, MGPT/fkPT loops, Symmetron kernels and CLPT/GSM integration. |
| `python/classy.pyx`, `python/cclassy.pxd` | Python extension and C declarations; both must match the current engine. |
| `setup.py`, `pyproject.toml`, `MANIFEST.in` | Native build hook, Python dependencies, source manifest and runtime-table packaging. |
| `test/fixtures/` | Independent reference spectra, Symmetron kernels and fkPT2 configuration-space values. |

The old structures `thermo`, `perturbs`, `transfers`, `spectra`, and `nonlinear`
were replaced by `thermodynamics`, `perturbations`, `transfer`, `harmonic`, and
`fourier`, with matter power moved out of the old spectra module. Native API
clients must use the current headers rather than link against an old `libclass.a`.
The package's input entry points carry an additional `struct mgpt *` argument;
consult `include/input.h`, `main/class.c`, and the C++ example for exact signatures.

### Computation levels and object lifetime

The Python dependency sequence is:

```text
input -> background -> thermodynamics -> perturbations -> primordial
      -> fourier -> mgpt -> transfer -> harmonic -> lensing -> distortions
```

`compute(["fourier"])` requests native matter spectra without running the later
MGPT stage. `compute(["mgpt"])` includes its prerequisites.
`compute(["spectra"])` maps to the harmonic stage and includes MGPT if enabled.
Calling `compute()` requests the complete sequence. Standard accessors can
initialize the module they need. MGPT accessors require MGPT to be enabled.

A `Class` object owns its native allocations. Use `try/finally` with
`struct_cleanup()` in scripts and parameter loops. `set()` changes the parameter
dictionary; a subsequent computation rebuilds the necessary state. `empty()`
clears parameters. CLPT/GSM arrays returned by the wrapper are copies, so they
remain valid after cleanup. A table disabled by its input switches returns
`None`, not an allocated zero array.

## Parameter and unit reference

### Epoch, grids and normalization

| Parameter | Contract |
| --- | --- |
| `output` | Include `mPk` for the internal linear matter input. |
| `non_linear_mgpt` | `mgpt` enables the extension; `none` selects native hi_class. An unspecified switch follows the legacy `mPk` default. |
| `non_linear_mgpt_type` | One of `fkPT`, `MGPT`, `GSM`. Addons and legacy postprocessing have separate switches. |
| `z_pk` | Native hi_class output redshifts. The first is the default MGPT epoch. |
| `zout` | One finite nonnegative MGPT redshift. An explicit value extends native linear coverage if needed. |
| `P_k_max_h/Mpc` | Maximum native linear wavenumber in h/Mpc; set adequate coverage for your application. |
| `kmin`, `kmax`, `Nk` | fkPT output grid. Defaults: 0.001, 0.5 h/Mpc, and 120 points. |
| `karray` | Optional finite, positive, strictly increasing custom output wavenumbers in h/Mpc. Sets the number of points. |
| `has_k_logspaced` | Set `yes` to request logarithmic rather than the default linear output grid. |
| `fnamePS`, `rescalePS` | External GR input spectrum and its input epoch convention. |

Multipole interpolation accepts both computed endpoints and rejects values
outside the grid or nonfinite queries. A one-point table supports its single
node; a two-point table interpolates linearly. The repaired implementation uses
zero-based arrays throughout the spline handoff.

Let `D_MG(k,z)` and `D_GR(z)` use the growing-mode normalization implemented by
the host growth solver. The conversion applied to a GR input is:

```text
P_MG(k,zout) = [D_MG(k,zout) / D_GR(z_input)]^2 * P_GR(k,z_input)
```

For internal hi_class power, `z_input=zout`. For an external file,
`z_input=0` when `rescalePS=1`, and `z_input=zout` when `rescalePS=0`.
Supplying an already MG-enhanced spectrum as if it were the external GR input
would apply the growth conversion again. A filename without a slash follows the
legacy `Input/` lookup; a path containing a slash is used directly.

| Quantity or accessor | Wavenumber/separation | Returned power or moment |
| --- | --- | --- |
| `pk_lin(k,z)`, `pk_mgpt(k,z)`, `psl_mgpt(k,z)` | k in 1/Mpc | P in Mpc^3; MGPT accessors return linear MG matter power. |
| `pslnw_mgpt(k,z)` | k in 1/Mpc | Linear no-wiggle power in Mpc^3. |
| `mgpt_fkpt_rsd_functions(k)` | k in h/Mpc | `[k,P0,P2,P4]`, powers in (Mpc/h)^3. |
| External `fnamePS` columns | k in h/Mpc | GR input P in (Mpc/h)^3. |
| `clpt`: `r`, `xi_tracer` | r in Mpc/h | Tracer correlation is dimensionless. |
| `clpt_velocity`: `v12` | r in Mpc/h | Mean pairwise displacement velocity `v_pec/(a H)` in Mpc/h. |
| `clpt_velocity`: `sigma_parallel2`, `sigma_perp2` | r in Mpc/h | Central variances in (Mpc/h)^2; transverse means one component. |
| `gsm`: `s,xi0,xi2,xi4` | s in Mpc/h | Dimensionless redshift-space correlation multipoles. |

Convert physical power to h units using `k_physical=h*k_h` and
`P_h=h**3*P_physical`. Do not apply this conversion again to the fkPT accessor.
Use `mgpt_column_names()` instead of hard-coded column numbers for table bases.
The q-function basis contains different dimensions; retain its documented
column definitions rather than assigning a single power-spectrum unit.

### Model and tracer choices

`mgModel=HS` selects Hu-Sawicki growth and kernels in MGPT. `fR0` denotes the
field magnitude; its logarithmic alternative is `logfR0`. The default
`has_logfR0=yes` accepts either representation separately, with `nHS=1`.
Selecting a native hi_class `gravity_model` does not select this MGPT branch.

`mgModel=DGP` uses the DGP branch with `epsDGP` and `rcDGP`; the latter is the
host model's dimensionless crossover parameter. The source default is
`epsDGP=-1`, `rcDGP=1`. USER is a source-level extension point, not a generally
specified gravity theory. Document and validate any USER kernels you implement.

For the Fourier tracer model, `b1`, `b2`, `bs2`, `b3nl`, `alpha0`, `alpha2`,
`alpha4`, `ctilde`, and shot-noise parameters control its basis. The default
`Coevolution=yes` derives the nonlocal biases from `b1`; disable it explicitly
when providing independent nonlocal coefficients. Compare models using the same
bias and EFT settings unless their variation is part of the analysis.

Configuration-space `clpt_b1`, `clpt_b2`, `clpt_bs2`, and `clpt_b01` are
Lagrangian biases and are separate from Fourier `b1` and `b2`. For example,
`clpt_b1=0.65` corresponds to the linear Eulerian density bias `1+clpt_b1=1.65`
in the usual mapping. It does not set Fourier `b1` automatically.

### Symmetron and CLPT/GSM

The Symmetron implementation assumes a canonical quartic potential, quadratic
conformal coupling, a field tracking its minimum, `Abar=1`, and flat LCDM
expansion. In the implemented mass convention,
`m(a)=m0*sqrt(1-(a_ssb/a)^3)` after symmetry breaking. Thus `m0` is the
asymptotic mass parameter, rather than the finite-a mass evaluated today.
Both signs of `beta0` give the same force. `beta0=0` recovers the GR limit.

Use `0<a_ssb<=1` and an initial `tauini=ln(a)` before symmetry breaking for
nonzero coupling. The default is `tauini=-4`; integrations split at the
transition. `SymmetronFull` evolves full second- and third-order Eulerian kernels
for Fourier calculations and the corresponding nonlinear longitudinal
displacements for CLPT/GSM. `screening` changes nonlinear scalar vertices, not
the linear force. Legacy MGPT postprocessing is unavailable for these models;
the separate `clpt`/`gsm` addons are supported.

`gsm=true` also enables CLPT. The properties `clpt`, `qfunctions`,
`clpt_velocity`, and `gsm` are shared across the supported LCDM, HS, DGP,
Symmetron and SymmetronFull selections. `sigma2eft` aliases `s2eft`; specify only
one. Density, velocity and central-variance counterterms are separate and have
(Mpc/h)^2 units. Nonpositive pair densities or variances raise an error naming
the radius; inspect your tracer/EFT settings, grid and physical regime.

The CLPT/GSM adapter derives from fkPT2 revision
`09968adb06c31ad3509ca07d356d4df4826bc3f3`. Its license and reference conventions
are retained in `mgpt/clpt/`. Configuration-space kernels run serially because
the host displacement solver mutates run state. Refine the numerical settings
and compare curves before using them in parameter inference.

## Additional executable examples

### Native hi_class without MGPT

```python
from classy import Class

native = Class()
native.set({"output": "mPk", "z_pk": "0,0.5,1",
            "P_k_max_h/Mpc": 2, "non_linear_mgpt": "none"})
try:
    native.compute(["fourier"])
    values = [native.pk_lin(0.1, z) for z in (0, 0.5, 1)]
    print(values)  # Mpc^3 at k=0.1/Mpc
finally:
    native.struct_cleanup()
```

### Redshift evolution with matched cosmology

```python
from classy import Class

common = {"h": 0.67, "omega_b": 0.02237, "omega_cdm": 0.12,
          "A_s": 2.1e-9, "n_s": 0.965,
          "output": "mPk", "P_k_max_h/Mpc": 2,
          "non_linear_mgpt": "mgpt", "non_linear_mgpt_type": "fkPT",
          "kmin": 0.005, "kmax": 0.2, "Nk": 20}
models = {"LCDM": {"mgModel": "LCDM"},
          "F5": {"mgModel": "HS", "logfR0": -5},
          "F6": {"mgModel": "HS", "logfR0": -6}}
power = {}
for z in (0.0, 0.5, 1.0):
    for label, model in models.items():
        c = Class()
        try:
            c.set({**common, **model, "z_pk": z, "zout": z})
            c.compute(["mgpt"])
            power[z, label] = c.pk_mgpt(0.1*c.h(), z)*c.h()**3
        finally:
            c.struct_cleanup()
    print(z, power[z, "F5"]/power[z, "LCDM"],
          power[z, "F6"]/power[z, "LCDM"])
```

For multipoles, divide each model by LCDM at the same redshift and wavenumber.
Mask denominators near zero, particularly for quadrupoles and hexadecapoles;
a pole in a ratio at a zero crossing is not evidence for a physical divergence.
The supplied notebooks implement this treatment and separate linear matter
power from biased tracer multipoles.

### Configuration-space tables

```python
from classy import Class

c = Class()
c.set({"output": "mPk", "z_pk": 0.5, "zout": 0.5,
       "mgModel": "LCDM", "non_linear_mgpt_type": "GSM", "gsm": True,
       "rmin": 45, "rmax": 115, "Nr": 71,
       "smin": 45, "smax": 115, "Ns": 71,
       "clpt_b1": 0.65, "clpt_b2": -0.35, "clpt_bs2": -0.2,
       "c1eft": 4.0, "c2eft": 2.5, "s2eft": 3.0})
try:
    names = c.mgpt_column_names("clpt")
    tracer_xi = c.clpt[:, names.index("xi_tracer")]
    r, xi, v12, parallel, perpendicular = c.clpt_velocity.T
    s, xi0, xi2, xi4 = c.gsm.T
finally:
    c.struct_cleanup()
# Returned arrays remain usable here.
```

## Accuracy, diagnostics and troubleshooting

The integrations expose `nquadSteps`, `ngausslegpoints`, `epsSolver`,
`maxnsteps`, `clpt_Nk`, `clpt_kmin`, `clpt_kmax`, `clpt_pmax`,
`NqperLogDecade`, `Nk_qFunctionsQuad`, `gsm_width`, `gsm_sizeyT`, and `gsm_NGL`.
`Nk` mainly controls Fourier output sampling; increasing it alone does not
establish loop-integral convergence. For SymmetronFull, also tighten the ODE
tolerance and check the transition and squeezed configurations. Configuration
space depends on Fourier integration limits and oscillatory transforms as well
as output separation spacing.

The neutrino correction in MGPT remains an approximate prescription. Arithmetic
and finiteness regression tests do not establish simulation-level accuracy for
massive-neutrino cosmologies. Native hi_class backgrounds beyond flat
matter-plus-Lambda require the native-only switch described above.

| Symptom | Check or action |
| --- | --- |
| Another CLASS version imports | Print `sys.executable` and `classy.__file__`; activate the intended environment, reinstall editable, and restart the process. |
| Notebook cannot import `classy` | Install/register `ipykernel` in the environment containing this extension, and select that kernel. A path change cannot reload an already imported extension. |
| Missing C++ symbols or unsupported OpenMP flag | Use matching C/C++ compilers and rebuild; the default pthread backend works without `-fopenmp`. |
| MGPT reports a different tabulated epoch | Set `zout` to the requested redshift and recompute. |
| Power differs by factors of h | Apply the unit table; fkPT already uses native h units. |
| Unexpected power amplitude | Check fixed `A_s`, input GR/MG content, external `rescalePS`, epoch, and shared cosmology before changing normalization. |
| Missing BBN/HyRec tables | Reinstall the package so `_classy_data` is populated. `base_path` follows native hi_class path-prefix conventions; consult `explanatory.ini` before overriding it. |
| An input parameter was not read | Check current native spellings and model relevance; inspect the exception and CLI unused-parameter output. |
| Scalar-gravity background rejected by MGPT | Use `non_linear_mgpt=none` for the native hi_class calculation. |
| NaN, integration failure, or nonpositive GSM moments | Read the failing module/radius; inspect physical parameters, initial epoch and numerical convergence. The error must not be hidden by fast-math compilation. |

Run validation from the repository root with the intended interpreter. Test
fixtures are versioned inputs, not values recomputed by the implementation under
test. The 53-test migration record comprises 13 native MGPT, 6 Symmetron,
7 CLPT/GSM, 11 Python MGPT, 6 migration and 10 Weyl-output cases. Packaging tests
build a source archive, build/install a wheel from it, delete the build source,
and verify runtime tables and both Python suites from another working directory.
The sanitizer target stages its own native build and leaves the normal build
products intact. These checks cover the documented integration, not every
possible cosmological parameter combination.

## Maintaining and redistributing this package

`README.md` is the canonical quickstart. `doc/input/manual_extensions.md`
contains the additional manual chapters. `doc/build_manual.py` generates
`README.rst`, this Markdown guide, HTML and PDF. Follow `doc/README` to rebuild
and check the outputs. Optional Doxygen API output uses the current headers and
is separate from the user manual; old 2.7 generated pages are not current API
documentation.

Keep the upstream notices, the supplied-archive checksum, and
`references/hiclass_mgpt.bib` with the source. The public source selection includes
build inputs, runtime data, gravity presets, tests, the three comparison notebooks,
and these manuals. It excludes compiled binaries, workstation configuration,
credentials, downloaded papers, original/backup files, and unused dependency
copies. Rebuild the extension locally for the target Python and platform.

Report integration issues in the hiclass_mgpt tracker. Cite hi_class and CLASS
for their respective solvers, fkPT for the perturbation-theory pipeline, and
model-specific literature as appropriate. Additional Symmetron and LPT references
are linked from `mgpt/clpt/README.md`.
