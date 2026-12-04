"""Build an sdist, then verify wheel and editable installs outside the checkout."""

import argparse
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import tarfile
import tempfile


ROOT = Path(__file__).resolve().parents[1]
SMOKE = r'''
from pathlib import Path
import math
import sys
import classy
from classy import Class, CosmoComputationError
from _classy_data import default_parameters

assert Path(classy.__file__).is_file()
assert all(Path(path).exists() for path in default_parameters().values())
for recombination in ("RECFAST", "HYREC"):
    cosmology = Class()
    parameters = dict(output="mPk", z_pk=.5, non_linear_mgpt="none",
                      recombination=recombination)
    cosmology.set(parameters)
    try:
        cosmology.compute(["spectra"])
        assert math.isfinite(cosmology.pk(.02, .5))
        assert cosmology.pars == parameters
    finally:
        cosmology.struct_cleanup()

# Explicit table paths must still take precedence over bundled defaults.
cosmology = Class()
cosmology.set({"sBBN file": "/missing-classy-bbn-table.dat"})
try:
    cosmology.compute(["thermodynamics"])
except CosmoComputationError as error:
    assert "missing-classy-bbn-table" in str(error), str(error)
else:
    raise AssertionError("Explicit BBN path was ignored")
finally:
    cosmology.struct_cleanup()
print("Imported:", classy.__file__)
print("Bundled BBN/HyRec tables and explicit path override passed")
'''


def run(command, cwd, env):
    result = subprocess.run([str(part) for part in command], cwd=cwd, env=env,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Command failed ({result.returncode}): {command}\n{result.stdout}")
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-build-isolation", action="store_true",
                        help="reuse installed build dependencies for offline checks")
    args = parser.parse_args()
    env = os.environ.copy()
    for key in ("PYTHONPATH", "MAKEFLAGS", "MAKEOVERRIDES", "MFLAGS"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = "1"
    flags = ["--no-build-isolation"] if args.no_build_isolation else []
    with tempfile.TemporaryDirectory(prefix="classy-packaging-") as directory:
        scratch = Path(directory).resolve()
        dist = scratch / "dist"
        dist.mkdir()
        print("Building source distribution", flush=True)
        run([sys.executable, "-c", "from setuptools.build_meta import build_sdist; "
             "import sys; build_sdist(sys.argv[1])", dist], ROOT, env)
        archive = next(dist.glob("*.tar.gz"))
        source = scratch / "source"
        with tarfile.open(archive) as bundle:
            assert not any(name.endswith((".so", ".o", ".a", ".pyc"))
                           for name in bundle.getnames())
            bundle.extractall(source, **({"filter": "data"}
                              if hasattr(tarfile, "data_filter") else {}))
        source_dir = next(source.iterdir())
        print("Building wheel from unpacked source distribution", flush=True)
        run([sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-cache-dir",
             *flags, "--wheel-dir", dist, source_dir], scratch, env)
        shutil.rmtree(source)
        venv = scratch / "venv"
        run([sys.executable, "-m", "venv", "--system-site-packages", venv], scratch, env)
        python = venv / "bin/python"
        wheel = next(dist.glob("*.whl"))
        run([python, "-m", "pip", "install", "--no-deps", "--ignore-installed", wheel], scratch, env)
        print("Checking installed wheel after deleting its build source", flush=True)
        run([python, "-c", "import classy,sys; "
             "assert classy.__file__.startswith(sys.prefix), classy.__file__"], scratch, env)
        print(run([python, "-c", SMOKE], scratch, env), end="", flush=True)
        print(run([python, ROOT / "test/test_mgpt_python.py"], scratch, env), end="", flush=True)

        with tarfile.open(archive) as bundle:
            bundle.extractall(source, **({"filter": "data"}
                              if hasattr(tarfile, "data_filter") else {}))
        print(run([python, ROOT / "test/test_hiclass_migration.py"], scratch, env), end="", flush=True)

        print("Checking editable installation", flush=True)
        run([*shlex.split(env.get("MAKE", "make")), "classy", f"PYTHON={python}",
             "CC=" + env.get("CC", "gcc"),
             "OMPFLAG=" + env.get("CLASS_OMP_FLAGS", "-fopenmp"),
             "CLASS_PIP_FLAGS=" + " ".join(["--no-deps", "--no-cache-dir", *flags])],
            source_dir, env)
        run([python, "-c", "import classy; "
             f"assert classy.__file__.startswith({str(source_dir)!r}), classy.__file__"], scratch, env)
        print(run([python, "-c", SMOKE], scratch, env), end="", flush=True)


if __name__ == "__main__":
    main()
