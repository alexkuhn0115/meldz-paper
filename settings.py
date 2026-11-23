"""Shared paths and primary analysis choices. Edit these before running scripts."""

from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
# Supply these separately; observed spectra and external catalogs are not shared here.
RAW_SPECTRA = Path(os.environ.get("PASSAGE_SPECTRA", INPUTS / "spectra"))
COSMOS_CATALOG = INPUTS / "cosmos_unique.fits"
COSMOS_SURVEYS = INPUTS / "cosmos_surveys.txt"
RESULTS = Path(os.environ.get("MELDZ_RESULTS", ROOT / "results"))
PREPARED = RESULTS / "prepared"
PRIMARY = RESULTS / "primary"
COMPETITORS = RESULTS / "competitors"
SIMULATED = RESULTS / "simulated"
SIMULATION_FITS = RESULTS / "simulation-fits"
SENSITIVITY = RESULTS / "sensitivity"
REWEIGHTED = RESULTS / "reweighted"
PPC = RESULTS / "ppc"
CONDITIONAL_PPC = RESULTS / "conditional-ppc"
BENCHMARKS = RESULTS / "benchmarks"
VARIANCE = RESULTS / "variance"
TIMING = RESULTS / "timing"
REPORT = RESULTS / "report"
WORKERS = 8

# One numerical-library thread in each worker, set before importing NumPy/SciPy.
for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"

ANALYSIS = {
    "redshift_step": 0.001,
    "feature_step": 0.000375,
    "workers": 8,
    "model_priors": {"MB": 0.7, "MF": 0.1, "MD": 0.1, "MZ": 0.1},
    "detection_threshold": 0.9973,
    "hpd_levels": [0.9, 0.95, 0.9973002039367398],
    "agreement_fraction": 0.01,
    "mvn_cdf": {"maxpts": 25000, "abseps": 0.001, "releps": 0.0},
    "ppc": {
        "draws": 5000,
        "recovery_draws": 20000,
        "minimum_effective_draws": 1000,
        "seed": 20261122,
    },
    "simulation": {"replicates": 10, "seed": 2026111001, "variance_multiplier": 3.0},
    "examples": ["00004", "01107", "01675", "02169", "02263", "02896"],
}
