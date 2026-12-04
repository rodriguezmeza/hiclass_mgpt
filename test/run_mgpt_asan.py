"""Build and test with AddressSanitizer without replacing the normal build."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix="mgpt-asan-") as temporary:
    stage = Path(temporary)
    shutil.copy2(root / "Makefile", stage / "Makefile")
    for name in ["source", "tools", "main", "test", "mgpt", "include", "external", "gravity_smg"]:
        (stage / name).symlink_to(root / name, target_is_directory=True)
    compiler = os.environ.get("MGPT_SANITIZER_CC", "clang")
    command = ["make", "-j4", "class", "test_mgpt_regression", "CC="+compiler, "CXX="+os.environ.get("MGPT_SANITIZER_CXX", "clang++"),
               "OMPFLAG=", "OPTFLAG=-O1 -fsanitize=address -fno-omit-frame-pointer",
               "LDFLAG=-g -fsanitize=address"]
    with (stage / "build.log").open("w+") as log:
        result = subprocess.run(command, cwd=stage, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            log.seek(0)
            print(log.read(), file=sys.stderr)
            sys.exit(result.returncode)
    env = dict(os.environ, MGPT_CLASS=str(stage / "class"),
               MGPT_PROBE=str(stage / "test_mgpt_regression"), OMP_NUM_THREADS="1")
    # This target checks invalid reads/writes. LeakSanitizer support differs by OS.
    env.setdefault("ASAN_OPTIONS", "detect_leaks=0")
    for suite in ["test_mgpt_regression.py", "test_mgpt_symmetron.py", "test_mgpt_clpt.py"]:
        result = subprocess.run([sys.executable, str(root / "test" / suite)], env=env)
        if result.returncode:
            sys.exit(result.returncode)
