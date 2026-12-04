"""Compatibility entry point; install with `python -m pip install ..` here."""

import os
from pathlib import Path
import runpy

root = Path(__file__).resolve().parent.parent
os.chdir(root)
runpy.run_path(str(root / "setup.py"), run_name="__main__")
