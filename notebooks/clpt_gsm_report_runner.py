"""Launch PDF generation without importing PDF libraries into the solver kernel."""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def select_report_python(python: str | Path | None = None) -> str:
    """Use an explicit interpreter, the notebook kernel, or the installed Codex runtime."""
    candidates = [str(python)] if python is not None else [
        sys.executable,
        str(Path.home() / ".cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3"),
    ]
    for candidate in dict.fromkeys(candidates):
        if not Path(candidate).is_file() and shutil.which(candidate) is None:
            continue
        probe = subprocess.run([candidate, "-c", "import reportlab, pypdf"],
                               capture_output=True, text=True, check=False)
        if probe.returncode == 0:
            return candidate
    raise RuntimeError(
        "PDF report generation needs reportlab and pypdf. Install "
        "notebooks/requirements-report.txt in the notebook environment, or set "
        "REPORT_PYTHON to a Python interpreter with those packages."
    )


def generate_report(input_dir: Path, output: Path, *, python: str | Path | None = None) -> Path:
    """Create the report from newly exported files, replacing the PDF only on success."""
    input_dir, output = Path(input_dir).resolve(), Path(output).resolve()
    report_python = select_report_python(python)
    builder = Path(__file__).with_name("build_clpt_gsm_report.py")
    scratch_root = builder.parent.parent / "tmp/pdfs"
    scratch_root.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="clpt_gsm_report_", dir=scratch_root) as temporary:
        temporary = Path(temporary)
        built = temporary / output.name
        command = [report_python, str(builder), "--input-dir", str(input_dir),
                   "--output", str(built), "--intermediate-dir", str(temporary / "layout")]
        # The solver kernel already supplies matplotlib's portable DejaVu font directory.
        spec = importlib.util.find_spec("matplotlib")
        if spec and spec.origin:
            fonts = Path(spec.origin).parent / "mpl-data/fonts/ttf"
            if (fonts / "DejaVuSans.ttf").is_file():
                command += ["--font-dir", str(fonts)]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        if completed.returncode:
            raise RuntimeError("Combined PDF report generation failed:\n" +
                               (completed.stderr or completed.stdout).strip())
        if not built.is_file() or not built.read_bytes().startswith(b"%PDF-"):
            raise RuntimeError("The report builder did not produce a PDF.")
        # Stage the replacement on the destination filesystem, including for external export folders.
        with tempfile.NamedTemporaryFile(prefix=".clpt_gsm_report_", suffix=".pdf",
                                         dir=output.parent, delete=False) as handle:
            staged = Path(handle.name)
        try:
            shutil.copyfile(built, staged)
            os.replace(staged, output)
        finally:
            staged.unlink(missing_ok=True)
    return output
