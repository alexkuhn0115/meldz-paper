"""Numerical integration and matched fitting runtimes under finalized defaults."""

from pathlib import Path
import platform
import os
import resource
import time
import numpy as np
import pandas as pd
from scipy.special import roots_legendre, logsumexp
import meldz
from .common import write_json
from .primary import load_fit, setup_model
from .integration.target import MeldzTarget


def integration(data, primary, output, method, config, seed=101, options=None):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    options = {} if options is None else options
    fit = load_fit(primary)
    target = MeldzTarget.from_data(
        data, fit["sigma2"], config["mvn_cdf"], max_calls=4000000, max_seconds=7200.0
    )
    if method == "grid":
        from .integration.grid import run_grid as runner

        settings = {"dz": 0.001, "n_delta": 5, **options}
    elif method == "fine_grid":
        from .integration.grid import run_grid as runner

        settings = {"dz": 0.0005, "n_delta": 20, **options}
    elif method == "gauss":
        from .integration.gauss import run_gauss as runner

        settings = {"n_panels": 500, "n_z": 4, "n_delta": 8, **options}
    elif method == "dynesty":
        from .integration.dynesty_adapter import run_dynesty as runner

        settings = options
    elif method == "dynesty_dynamic":
        from .integration.dynesty_dynamic_adapter import run_dynamic as runner

        settings = options
    elif method == "particles":
        from .integration.particles_adapter import run_particles as runner

        settings = options
    else:
        raise ValueError(
            "Unknown integration method; Pigeons uses helpers/integration/pigeons.jl"
        )
    result, native = runner(target, seed=seed, run_id="final-model", options=settings)
    from .integration.results import write_run_result

    write_run_result(result, output, native)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    write_json(
        output / "resources.json",
        {
            "process_id": os.getpid(),
            "peak_memory_bytes": int(
                peak if platform.system() == "Darwin" else peak * 1024
            ),
            "variance": fit["sigma2"],
            "target": "MZ with background and intensities marginalized",
            "configuration": config,
            "seed": seed,
        },
    )


from .variance import variance_integration


def integration_fresh_process(
    data, primary, output, method, config, seed=101, options=None
):
    """Each ru_maxrss measurement belongs to this run, not a previous method."""
    from multiprocessing import get_context

    process = get_context("spawn").Process(
        target=integration, args=(data, primary, output, method, config, seed, options)
    )
    process.start()
    process.join()
    if process.exitcode != 0:
        raise RuntimeError(
            f"Integration failed: {method}, seed {seed}, output {output}"
        )
