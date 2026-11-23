"""Parallelize template fits over the MELDz redshift grid."""

import time
import numpy as np
from scipy.signal import find_peaks
from joblib import Parallel, delayed, parallel_config
from .template_core import TemplateFitter
from .template_library import TemplateLibrary

WIDTHS = [1.2, 1.6, 2.0, 2.4, 2.8]


def redshift_grid():
    """Return the exact primary MELDz points, 0.001 through 3.999."""
    return np.round(np.arange(1, 4000) * 0.001, 12)


def split_grid(grid, jobs):
    """Partition points into ordered chunks without repeating evaluations."""
    return [
        part for part in np.array_split(grid, min(len(grid), 4 * jobs)) if len(part)
    ]


def refinement_grid(grid, profile):
    """Refine the ten best separated minima using the fixed 0.0001 spacing."""
    minima = list(find_peaks(-np.asarray(profile), distance=10)[0]) + [0, len(grid) - 1]
    minima = sorted(set(minima), key=lambda i: profile[i])[:10]
    return np.array(
        sorted(
            {
                round(float(z), 4)
                for i in minima
                for z in np.arange(
                    max(0.001, grid[i] - 0.004),
                    min(3.999, grid[i] + 0.004) + 0.00005,
                    0.0001,
                )
            }
        )
    )


def fit_chunk(data, grid):
    """Fit one chunk serially within a single-threaded process."""
    fitter = TemplateFitter(data, TemplateLibrary(), oversample=8)
    rows, best = [], None
    for z in grid:
        current, local = fitter.at_z(float(z), WIDTHS)
        rows.extend(current)
        if best is None or local["chi_square"] < best["chi_square"]:
            best = local
    return rows, best, fitter.n_evaluations, fitter.n_fallbacks


def merge_chunks(results):
    """Combine ordered chunk outputs with deterministic minimum selection."""
    rows = [row for chunk, _, _, _ in results for row in chunk]
    best = min((best for _, best, _, _ in results), key=lambda r: r["chi_square"])
    return rows, best, sum(r[2] for r in results), sum(r[3] for r in results)


def fit_spectrum(data, jobs=8):
    """Search and refine with a reused worker pool, recording both timing scopes."""
    started = time.perf_counter()
    grid = redshift_grid()
    with parallel_config(backend="loky", inner_max_num_threads=1):
        with Parallel(n_jobs=jobs) as pool:
            results = pool(
                delayed(fit_chunk)(data, part) for part in split_grid(grid, jobs)
            )
            rows, grid_best, evaluations, fallbacks = merge_chunks(results)
            grid_seconds = time.perf_counter() - started
            profile = np.array(
                [
                    min(row["chi_square"] for row in rows[i : i + len(WIDTHS)])
                    for i in range(0, len(rows), len(WIDTHS))
                ]
            )
            fine_grid = refinement_grid(grid, profile)
            fine_results = pool(
                delayed(fit_chunk)(data, part) for part in split_grid(fine_grid, jobs)
            )
            fine_rows, fine_best, n_fine, f_fine = merge_chunks(fine_results)
    best = min([grid_best, fine_best], key=lambda r: r["chi_square"])
    return dict(
        best=best,
        grid_best=grid_best,
        grid_rows=rows,
        refined_rows=fine_rows,
        grid_seconds=grid_seconds,
        fit_seconds=time.perf_counter() - started,
        n_evaluations=evaluations + n_fine,
        nnls_fallbacks=fallbacks + f_fine,
    )
