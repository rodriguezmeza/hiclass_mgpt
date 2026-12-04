"""Resolution comparisons shared by the notebook display and PDF export."""

from __future__ import annotations

import numpy as np


QUANTITIES = (("clpt", "xi_matter"), ("clpt", "xi_tracer"),
              ("gsm", "xi0"), ("gsm", "xi2"), ("gsm", "xi4"))
MODELS = ("LCDM", "Symmetron", "SymmetronFull")


def _align(data, table, column):
    """Use the union of native nodes on their overlap; never extrapolate."""
    samples = []
    for run in data:
        columns = run["columns"][table]
        array = np.asarray(run["tables"][table])
        grid = array[:, columns.index("s" if table == "gsm" else "r")]
        values = array[:, columns.index(column)]
        if (not len(grid) or not np.isfinite(grid).all() or not np.isfinite(values).all()
                or np.any(np.diff(grid) <= 0)):
            raise ValueError(f"Invalid native grid or values for {table}/{column}.")
        samples.append((grid, values))
    lower = max(grid[0] for grid, _ in samples)
    upper = min(grid[-1] for grid, _ in samples)
    if lower > upper:
        raise ValueError(f"No overlapping separation range for {table}/{column}.")
    nodes = np.unique(np.concatenate(([lower, upper], *[
        grid[(grid >= lower) & (grid <= upper)] for grid, _ in samples])))
    return nodes, [np.interp(nodes, grid, values) for grid, values in samples]


def _record(z, model, table, column, nodes, difference, reference):
    numerator = float(np.max(np.abs(difference)))
    denominator = float(np.max(np.abs(reference)))
    return dict(z=float(z), model=model, table=table, column=column,
                peak_normalized_change_percent=100*numerator/denominator if denominator else None,
                max_absolute_change=numerator, fine_reference_peak=denominator,
                separation_min_Mpc_h=float(nodes[0]), separation_max_Mpc_h=float(nodes[-1]))


def build_convergence_summary(coarse_results, fine_results, coarse_profile="standard"):
    """Compare each curve and each gravity-minus-LCDM difference with the fine run."""
    result = dict(available=False, coarse_profile=coarse_profile, fine_profile="fine",
                  curve_comparisons=[], gravity_difference_comparisons=[],
                  curve_definition="100*max(abs(coarse-fine))/max(abs(fine))",
                  gravity_difference_definition=(
                      "100*max(abs((model_coarse-LCDM_coarse)-(model_fine-LCDM_fine)))"
                      "/max(abs(LCDM_fine))"),
                  grid_rule="Native-node union on the common overlap; linear interpolation without extrapolation.")
    if coarse_profile == "fine":
        result["reason"] = "A distinct coarser profile was not supplied; the plotted profile is already fine."
        return result
    if fine_results is None:
        result["reason"] = "Fine results were not computed; enable RUN_CONVERGENCE and rerun."
        return result
    if not coarse_results:
        raise ValueError("No computed epochs are available for a convergence comparison.")
    for z, runs in coarse_results.items():
        if z not in fine_results or any(model not in runs or model not in fine_results[z] for model in MODELS):
            raise ValueError(f"Standard and fine runs must cover every model at z={z:g}; rerun the resolution check.")
        fine_runs = fine_results[z]
        for model in MODELS:
            for table, column in QUANTITIES:
                nodes, (coarse, fine) = _align([runs[model], fine_runs[model]], table, column)
                result["curve_comparisons"].append(_record(
                    z, model, table, column, nodes, coarse-fine, fine))
        for model in MODELS[1:]:
            for table, column in QUANTITIES:
                nodes, (coarse, lcdm_coarse, fine, lcdm_fine) = _align(
                    [runs[model], runs["LCDM"], fine_runs[model], fine_runs["LCDM"]], table, column)
                result["gravity_difference_comparisons"].append(_record(
                    z, model, table, column, nodes, (coarse-lcdm_coarse)-(fine-lcdm_fine), lcdm_fine))
    result["available"] = True
    return result
