"""Small shared result contract for integration comparisons."""

from dataclasses import dataclass, field, asdict
import json
from pathlib import Path
import numpy as np
import pandas as pd


@dataclass
class RunResult:
    run_id: str
    method: str
    spectrum: str
    seed: int
    status: str = "complete"
    error: str = ""
    package_version: str = ""
    configuration: dict = field(default_factory=dict)
    log_evidence: float = np.nan
    log_evidence_error: float = np.nan
    zeta_mean: float = np.nan
    delta_mean: float = np.nan
    runtime_seconds: float = 0.0
    n_likelihood_calls: int = 0
    likelihood_seconds: float = 0.0
    n_posterior_samples: int = 0
    diagnostics: dict = field(default_factory=dict)

    def to_row(self):
        row = asdict(self)
        for key in ["configuration", "diagnostics"]:
            row[key] = json.dumps(row[key], sort_keys=True)
        return row


def write_run_result(result, output_dir, native_payload):
    output_dir = Path(output_dir)
    pd.DataFrame([result.to_row()]).to_csv(output_dir / "summary.csv", index=False)
    arrays = {k: np.asarray(v) for k, v in native_payload.items()}
    if any(v.dtype == object for v in arrays.values()):
        raise ValueError("object array in native output")
    np.savez_compressed(output_dir / "native.npz", **arrays)
