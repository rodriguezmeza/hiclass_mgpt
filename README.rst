hiclass_mgpt
============

**hi_class 3.4.0.1 / CLASS 3.4.0 with MGPT, fkPT, Symmetron, and CLPT/GSM.**

This package combines the hi_class linear cosmology solver with modified-gravity
perturbation theory and configuration-space observables. Python imports remain
``from classy import Class``; ``HiClass`` is an alias. The engine was migrated from
CLASS 2.7.2 using ``hi_class_public_2026-12-04.tar.gz``.
`UPSTREAM_VERSION.json <UPSTREAM_VERSION.json>`__ records the archive checksum.

This is a modified distribution. Credit for hi_class belongs to Miguel Zumalacarregui,
Emilio Bellini, Ignacy Sawicki and their collaborators; credit for CLASS belongs to
Julien Lesgourgues, Thomas Tram and the CLASS contributors. Please cite the `fkPT
paper <https://doi.org/10.1088/1475-7516/2024/03/049>`__, both hi_class papers
(`2017 <https://arxiv.org/abs/1605.06102>`__,
`2020 <https://arxiv.org/abs/1909.01828>`__), and `CLASS
II <https://arxiv.org/abs/1104.2933>`__, together with references relevant to specific
models. `BibTeX entries <references/hiclass_mgpt.bib>`__ are included.

Documentation
-------------

-  `User and developer manual <doc/manual/USER_GUIDE.md>`__
-  `PDF manual <doc/manual/CLASS_MANUAL.pdf>`__ and `HTML
   manual <doc/manual/html/index.html>`__
-  `Python installation and import guide <python/README>`__
-  `CLPT/GSM parameters and conventions <mgpt/clpt/README.md>`__
-  `Documentation build instructions <doc/README>`__

Install
-------

Requirements: Python 3.9 or newer, GNU Make, a C compiler and a C++11 compiler. The
build uses setuptools, wheel, Cython and NumPy; runtime dependencies are NumPy and
SciPy. OpenBLAS and an external fkPT2 installation are not required.

.. code:: sh

   git clone https://github.com/rodriguezmeza/hiclass_mgpt.git
   cd hiclass_mgpt
   python3 -m venv .venv
   source .venv/bin/activate
   python -m pip install --upgrade pip
   python -m pip install --editable .

On macOS, select Apple Clang explicitly if needed:

.. code:: sh

   CC=clang CXX=clang++ python -m pip install --editable .

The default parallel backend uses pthreads. ``OMP_NUM_THREADS=1`` also limits the native
C++ worker pool. Optional OpenMP regions require matching compilers and flags, for
example ``CC=gcc-15 CXX=g++-15 CLASS_OMP_FLAGS=-fopenmp`` on the pip command. Compiler
names depend on the local installation.

For an offline build, first install setuptools >=64, wheel, Cython >=3, NumPy >=1.23 and
SciPy >=1.8, then add ``--no-build-isolation --no-deps`` to pip. Wheels carry the BBN,
HyRec and other runtime tables in ``_classy_data`` and run outside the checkout. The
``classy`` distribution name is shared with other CLASS builds; use a dedicated
environment for this package.

Verify the local import
-----------------------

.. code:: sh

   python -c 'import classy; print(classy.__version__); print(classy.__file__)'
   make check-classy PYTHON=python

The version is ``3.4.0.1``. An editable import should resolve inside this checkout's
``python/`` directory. After editing C, Cython or headers, run
``make rebuild-classy PYTHON=python``, then **restart Python or the notebook kernel**.
Compiled extensions do not reload into an existing session.

An ignored ``Makefile.local`` may hold workstation settings such as ``CC``, ``CXX``,
``PYTHON``, and ``CLASS_PIP_FLAGS``. It is excluded from source distributions.
Command-line Make assignments override those settings.

Compute linear power and fkPT multipoles
----------------------------------------

.. code:: python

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

Use ``mgModel="LCDM"`` for the GR baseline. Hu-Sawicki F5 and F6 correspond to
``mgModel="HS"`` with ``logfR0=-5`` and ``-6``, respectively; the default ``nHS`` is 1.
Specify either ``fR0`` (its magnitude) or ``logfR0``, never both. Hold primordial
amplitude, background parameters and tracer settings fixed when forming ratios.

``pk_mgpt(k,z)`` is the **linear** modified-gravity matter spectrum, with k in 1/Mpc and
P in Mpc^3. ``mgpt_fkpt_rsd_functions(k)`` returns tracer multipoles with k in h/Mpc and
P in (Mpc/h)^3. These depend on bias and EFT parameters and differ from linear matter
power. Use ``pk_lin`` for the underlying hi_class linear spectrum; ``pk`` follows the
native nonlinear setting.

Redshift and normalization
--------------------------

MGPT computes one epoch per instance. Set ``zout`` explicitly; otherwise the first entry
of ``z_pk`` is used. A query at another redshift raises an exception. Compute a fresh
model, or change ``zout`` and recompute, for each epoch. hi_class can still store its
native linear spectra at several redshifts in the same run.

The hi_class input spectrum is taken at ``zout`` and receives one MG/GR growth
conversion at that epoch. ``rescalePS`` does not apply another growth factor to this
internally generated spectrum. For external **GR** power in ``fnamePS``, ``rescalePS=1``
means input normalized at z=0; ``rescalePS=0`` means input already at ``zout``. External
files use k in h/Mpc and P in (Mpc/h)^3.

Gravity models and configuration-space observables
--------------------------------------------------

MGPT supports LCDM, Hu-Sawicki, DGP, USER, Symmetron and SymmetronFull selections within
its implemented flat matter-plus-Lambda background. Native hi_class Horndeski
backgrounds use ``gravity_model`` and require ``non_linear_mgpt="none"``. The native
model presets set this switch explicitly. ``mgModel`` and ``gravity_model`` select
independent calculations.

Symmetron settings are ``beta0``, ``m0`` in h/Mpc, and ``a_ssb``; defaults are 1, 1 and
0.5. ``Symmetron`` uses a fast kernel approximation. ``SymmetronFull`` evolves the
nonlinear kernels; ``screening=0`` removes its nonlinear scalar interactions while
retaining modified linear growth. Both support the separate CLPT/GSM addons.

Set ``clpt=true`` for real-space correlations or ``gsm=true`` for CLPT plus Gaussian
streaming. ``non_linear_mgpt_type=GSM`` selects configuration-space calculations without
the fkPT Fourier loops. Python exposes independent copies through ``cosmo.clpt``,
``cosmo.qfunctions``, ``cosmo.clpt_velocity``, ``cosmo.gsm``, and
``mgpt_column_names(name)``. See the `CLPT/GSM guide <mgpt/clpt/README.md>`__ for
Lagrangian biases, EFT conventions and integration settings.

Notebooks
---------

Install ``jupyterlab``, ``ipykernel``, and ``matplotlib`` in the same environment as
``classy``, then start ``python -m jupyterlab`` from the checkout. Select that
environment's kernel and verify the printed extension path.

+------------------------------------------+------------------------------------------+
| Notebook                                 | Comparison                               |
+==========================================+==========================================+
| `Linear power and                        | LCDM, F5 and F6 at z=0, 0.5 and 1;       |
| fkPT <notebooks                          | spectra and ratios.                      |
| /local_classy_linear_fkpt_z0p5.ipynb>`__ |                                          |
+------------------------------------------+------------------------------------------+
| `Symmetron power                         | LCDM, Symmetron and SymmetronFull at     |
| spectra <notebooks/                      | z=0.5.                                   |
| symmetron_lcdm_comparison_z0p5.ipynb>`__ |                                          |
+------------------------------------------+------------------------------------------+
| `CLPT/GSM                                | Correlations, velocities and streaming   |
| comparison <notebooks/clpt_gsm_          | multipoles at z=0, 0.5 and 1, with       |
| lcdm_symmetron_comparison_z0p5.ipynb>`__ | convergence checks.                      |
+------------------------------------------+------------------------------------------+

Embedded outputs were regenerated with the migrated extension. Numerical settings in
examples are examples, not a convergence guarantee for every model. The full Symmetron
calculation and refined CLPT/GSM profiles take longer.

Command-line and C++ builds
---------------------------

.. code:: sh

   make -j4 class
   mkdir -p output
   ./class gravity_models/symmetron.ini
   ./class gravity_models/lcdm_clpt_gsm.ini
   make libclass.a
   make -C cpp CXX=g++

Choose the C++ compiler to match the native library. ``make class`` builds the CLI;
``make all`` additionally builds the static library and installs editable ``classy``.
Native input options are documented in ``explanatory.ini`` and ``hi_class.ini``. The CLI
numbers roots by default. ``overwrite_root=yes`` uses the supplied root followed by an
underscore; omit a trailing underscore in that case to avoid a doubled separator.

Migration and validation
------------------------

The 3.4 engine splits matter spectra/nonlinear prescriptions into ``fourier`` and
angular spectra into ``harmonic``, adds ``distortions``, and moves native scalar gravity
into ``gravity_smg/``. Recombination and data tables live in ``external/``. Legacy
Python computation levels ``spectra`` and ``nonlinear`` remain aliases for ``harmonic``
and ``fourier``. Native verbosity options are ``harmonic_verbose`` and
``fourier_verbose``.

The previous interpolation overflow, repeated power normalization, and redshift
selection errors are covered by regressions. Long numeric lists are supported up to
16383 UTF-8 bytes per value; paths and labels retain their smaller native bounds. New
engine and BBN/recombination defaults can change results relative to version 2.7.2.

.. code:: sh

   make test-mgpt test-clpt PYTHON=python
   make test-classy test-hiclass-migration PYTHON=python
   OMP_NUM_THREADS=1 python -m pytest -q --import-mode=importlib \
       --confcutdir=test test/test_weyl_output.py
   make test-mgpt-asan PYTHON=python
   make test-classy-packaging PYTHON=python CLASS_PIP_FLAGS=--no-build-isolation

Install ``pytest`` to run the Weyl suite. The validation record for the migration is
**53 passing tests**, plus AddressSanitizer and source/wheel/editable checks. Reference
fixtures compare matter and CMB spectra against an independent build of the supplied
release for LCDM and native ``propto_omega``; other tests cover MGPT normalization,
epochs, interpolation, Symmetron and CLPT/GSM. AddressSanitizer checks invalid memory
access with leak detection disabled for platform compatibility. Keep IEEE NaN/Inf
behavior; do not enable ``-ffast-math``.

Attribution and support
-----------------------

For integration issues, use this repository's `issue
tracker <https://github.com/rodriguezmeza/hiclass_mgpt/issues>`__. The original projects
are `hi_class <https://github.com/miguelzuma/hi_class_public>`__ and
`CLASS <https://github.com/lesgourg/class_public>`__. CLPT/GSM code adapted from fkPT2
retains its `MIT notice <mgpt/clpt/LICENSE.fkpt2>`__; third-party components retain
their own notices. Downloaded research papers and unused local dependency copies are not
part of the source publication; use the cited public links.
