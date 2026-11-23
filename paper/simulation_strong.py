"""Stronger individual departures and a separated structural-plus-t3 stress test."""

from copy import deepcopy
import numpy as np
from .simulation_noise import generate_case as original_case, MASTER_SEED, FILTERS

STAGES = ("baseline", "stray", "step", "edge", "trough", "t3", "combined")
STRUCTURAL = ("stray", "step", "edge", "trough")
AMPLITUDE_MULTIPLIER = 4.0


def valid_combined_placement(metadata, bank):
    """Check artifact geometry without consulting fluxes, lines, or fitted results."""
    if len({metadata[key]["filter"] for key in STRUCTURAL}) != 3:
        return False
    if metadata["step"]["filter"] == metadata["edge"]["filter"]:
        return False
    positive, negative = metadata["stray"], metadata["trough"]
    if positive["filter"] == negative["filter"]:
        separation = 3 * (positive["width_um"] + negative["width_um"])
        if abs(positive["center_um"] - negative["center_um"]) <= separation:
            return False
    for name in ("stray", "trough"):
        feature, step, edge = metadata[name], metadata["step"], metadata["edge"]
        if feature["filter"] == step["filter"]:
            if abs(feature["center_um"] - step["center_um"]) <= 3 * feature["width_um"]:
                return False
        if feature["filter"] == edge["filter"]:
            affected = bank["wavelength"][edge["affected_cells"]]
            if np.min(abs(affected - feature["center_um"])) <= 3 * feature["width_um"]:
                return False
    return True


def scaled_metadata(metadata):
    """Record the stronger amplitudes while preserving original locations and widths."""
    output = deepcopy(metadata)
    for component in output.values():
        for key in ("height", "peak_snr"):
            if key in component:
                component[key] *= AMPLITUDE_MULTIPLIER
    return output


def generate_case(bank, truth, index, seed=MASTER_SEED):
    """Keep baseline/t3 exact; strengthen one mechanism or combine separated artifacts."""
    original, metadata = original_case(bank, truth, index, seed)
    background, _ = original_case(bank, "MB", index, seed)
    base = original["baseline"]["mean"]
    output = {stage: original[stage] for stage in ("baseline", "t3")}
    for stage in STRUCTURAL:
        delta = AMPLITUDE_MULTIPLIER * (
            background[stage]["mean"] - background["baseline"]["mean"]
        )
        mean = base + delta
        noise = original["baseline"]["noise"]
        output[stage] = dict(mean=mean, noise=noise, flux=mean + noise)
    result_metadata = scaled_metadata(metadata)
    for attempt in range(10000):
        proposal_index = 1000000 + 10000 * int(index) + attempt
        proposal, components = original_case(bank, "MB", proposal_index, seed)
        if valid_combined_placement(components, bank):
            break
    else:
        raise RuntimeError("Could not draw separated artifacts for case " + str(index))
    delta = np.sum(
        [
            AMPLITUDE_MULTIPLIER
            * (proposal[stage]["mean"] - proposal["baseline"]["mean"])
            for stage in STRUCTURAL
        ],
        axis=0,
    )
    mean = base + delta
    noise = original["t3"]["noise"]
    output["combined"] = dict(mean=mean, noise=noise, flux=mean + noise)
    result_metadata["combined"] = dict(
        components=scaled_metadata(components),
        proposal_index=proposal_index,
        placement_attempts=attempt + 1,
        noise="variance-matched t3",
        placement_rule="All filters represented; break and edge in different filters; localized artifact centers/support separated by three widths; no avoidance of real lines",
    )
    return output, result_metadata
