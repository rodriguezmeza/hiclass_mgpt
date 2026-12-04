"""Setuptools backend: build classy against the native Makefile, as in fkPT2."""

import os
from pathlib import Path
import shlex
import subprocess
import sys
import sysconfig

from Cython.Build import cythonize
import numpy as np
from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext


ROOT = Path(__file__).resolve().parent
RUNTIME_FILES = (
    'external/HyRec2020/Alpha_inf.dat',
    'external/HyRec2020/R_inf.dat',
    'external/HyRec2020/fit_swift.dat',
    'external/HyRec2020/input.dat',
    'external/HyRec2020/output_xe.dat',
    'external/HyRec2020/two_photon_tables.dat',
    'external/HyRec2020/two_photon_tables_hires.dat',
    'external/bbn/sBBN.dat',
    'external/bbn/sBBN_2017.dat',
    'external/bbn/sBBN_2017_marcucci.dat',
    'external/bbn/sBBN_2025.dat',
    'external/bbn/sBBN_2025_primat.dat',
    'external/distortions/FIRAS_branching_ratios.dat',
    'external/distortions/FIRAS_distortions_shapes.dat',
    'external/distortions/FIRAS_nu_delta_I.dat',
    'external/distortions/Greens_data.dat',
    'external/distortions/PIXIE_branching_ratios.dat',
    'external/distortions/PIXIE_distortions_shapes.dat',
    'external/distortions/detectors_list.dat',
    'external/external_Pk/Pk_example.dat',
    'external/external_Pk/Pk_example_w_tensors.dat',
    'external/heating/Galli_et_al_2013.dat',
    'external/heating/example_chix_file.dat',
    'external/heating/example_chiz_file.dat',
    'external/heating/example_f_eff_file.dat',
)

# Use the same compiler for the native library and the extension linker.
os.environ.setdefault("CC", "gcc")
os.environ.setdefault("CXX", os.environ["CC"].replace("gcc", "g++").replace("clang", "clang++"))
if sys.platform == "darwin":
    deployment_target = sysconfig.get_config_var("MACOSX_DEPLOYMENT_TARGET")
    if deployment_target:
        os.environ.setdefault("MACOSX_DEPLOYMENT_TARGET", deployment_target)


class BuildNativeExtension(build_ext):
    def build_extensions(self):
        workdir = Path(self.build_temp).resolve() / "class-native"
        library = workdir / "libclass.a"
        command = [
            *shlex.split(os.environ.get("MAKE", "make")),
            "-s", "--no-print-directory",
            *shlex.split(os.environ.get("CLASS_MAKE_ARGS", "")),
        ]
        if "CLASS_OMP_FLAGS" in os.environ:
            command.append("OMPFLAG=" + os.environ["CLASS_OMP_FLAGS"])
        command.extend([
            "CC=" + os.environ["CC"], "CXX=" + os.environ["CXX"],
            f"WRKDIR={workdir}", f"CLASS_LIBRARY={library}", "python-build-env",
        ])
        result = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE,
                                text=True, close_fds=False)
        if result.returncode:
            print(result.stdout, file=sys.stderr)
            result.check_returncode()
        marker = "CLASS_LINK_FLAGS="
        link_flags = next((line[len(marker):] for line in result.stdout.splitlines()
                           if line.startswith(marker)), None)
        if link_flags is None:
            raise RuntimeError("Native Makefile did not report CLASS_LINK_FLAGS")
        for extension in self.extensions:
            extension.extra_objects = [str(library)]
            extension.extra_link_args = shlex.split(link_flags)
            extension.depends = [*extension.depends, str(library)]
        # Relink against the newly selected native configuration, even when a
        # previous editable build left an extension in the source directory.
        self.force = True
        super().build_extensions()

    def run(self):
        super().run()
        package_dir = (ROOT / "python" if self.inplace else Path(self.build_lib)) / "_classy_data"
        self.runtime_outputs = []
        for relative in RUNTIME_FILES:
            target = package_dir / relative
            self.mkpath(str(target.parent))
            self.copy_file(str(ROOT / relative), str(target))
            self.runtime_outputs.append(str(target))

    def get_outputs(self):
        return super().get_outputs() + getattr(self, "runtime_outputs", [])


# hi_class builds its version macro by concatenating the CLASS version/revision.
defines = dict(line.split(maxsplit=2)[1:] for line in
               (ROOT / "include/common.h").read_text().splitlines()
               if line.startswith(("#define _VERSION_ ", "#define _HI_CLASS_REVISION_ ")))
version = defines["_VERSION_"].strip('"').lstrip("v") + "." + defines["_HI_CLASS_REVISION_"].strip('"')
includes = [np.get_include()] + [str(ROOT / path) for path in (
    "include", "gravity_smg/include", "external/HyRec2020", "external/RecfastCLASS",
    "external/heating", "external/Halofit", "external/HMcode", "mgpt", "mgpt/models", "mgpt/fkPT", "mgpt/GSM",
    "mgpt/general_libs", "mgpt/gsl/gamma",
)]

setup(
    version=version,
    ext_modules=cythonize(
        [Extension("classy", ["python/classy.pyx"], include_dirs=includes,
                   libraries=["m"], depends=["python/cclassy.pxd"],
                   extra_compile_args=["-std=c++11"], language="c++")],
        build_dir="build/cython",
        compiler_directives={"language_level": 3},
    ),
    cmdclass={"build_ext": BuildNativeExtension},
)
