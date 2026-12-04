# Current architecture and interfaces

The current [manual](../manual/USER_GUIDE.md#architecture-and-interfaces)
describes thermodynamics, perturbations, fourier, transfer, harmonic,
lensing and distortions, plus the MGPT stage. Native scalar-gravity code
is in gravity_smg/; external code/data are in external/. The Python
wrapper retains the classy import and legacy spectra/nonlinear level aliases.

Use the current include/ headers, main/class.c and cpp/ClassEngine.cc for
native integration. The package input API includes the MGPT state. The
2.7-era spectra/nonlinear structures and manually listed link objects
are no longer the implementation interface.
