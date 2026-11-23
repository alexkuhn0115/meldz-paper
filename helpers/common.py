"""Small file contracts shared by the linear analysis commands."""

from pathlib import Path
import hashlib
import importlib.metadata
import json
import platform
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def configuration():
    from copy import deepcopy
    from settings import ANALYSIS

    return deepcopy(ANALYSIS)


def cohort():
    return pd.read_csv(ROOT / "data/cohort.csv", dtype={"object_id": str})


def environment():
    import meldz

    versions = {}
    for name in ("numpy", "scipy", "pandas", "astropy", "meldz"):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "source checkout"
    versions["meldz"] = getattr(meldz, "__version__", versions["meldz"])
    expected = read_json(ROOT / "data/package_version.json")
    return {
        "python": platform.python_version(),
        "packages": versions,
        "meldz_revision": expected["commit"],
    }


def identity(data, config):
    payload = data.to_csv(index=False, float_format="%.17g") + json.dumps(
        config, sort_keys=True
    )
    return hashlib.sha256(payload.encode()).hexdigest()


def compatible(hpd, redshift, tolerance=0.01):
    return bool(
        np.any(
            (hpd.lower <= redshift + tolerance * (1 + redshift))
            & (hpd.upper >= redshift - tolerance * (1 + redshift))
        )
    )


def contains(hpd, redshift):
    return bool(np.any((hpd.lower <= redshift) & (hpd.upper >= redshift)))


def complete(folder, fingerprint=None):
    folder = Path(folder)
    marker = folder / "summary.json"
    if not marker.exists():
        return False
    record = read_json(marker)
    if fingerprint is not None and record["input_configuration_sha256"] != fingerprint:
        raise ValueError(
            f"Different inputs or configuration in {folder}; use a new output directory"
        )
    for name, digest in record["files"].items():
        if not (folder / name).is_file() or sha(folder / name) != digest:
            raise ValueError(f"Incomplete or changed result: {folder/name}")
    return True


def verify_package():
    """Require the pinned implementation, without depending on a Git checkout."""
    import meldz

    expected = read_json(ROOT / "data/package_version.json")
    root = Path(meldz.__file__).resolve().parent
    actual = {name: sha(root / name) for name in expected["source_sha256"]}
    if (
        actual != expected["source_sha256"]
        or getattr(meldz, "__version__", None) != expected["version"]
    ):
        raise RuntimeError(
            "Install the MELDz revision recorded in data/package_version.json before running the paper"
        )
    return actual


def select_ids(ids, requested=None):
    """Keep the declared order and fail on mistyped object IDs."""
    ids = list(ids)
    if requested is None:
        return ids
    missing = set(requested) - set(ids)
    if missing:
        raise ValueError(f"IDs outside this analysis: {sorted(missing)}")
    return [oid for oid in ids if oid in requested]


def read_spectrum(folder, object_id):
    return pd.read_csv(
        Path(folder) / (object_id + ".csv"),
        dtype={"object_id": str},
        float_precision="round_trip",
    )
