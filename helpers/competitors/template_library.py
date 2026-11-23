"""Load exact exported Grizli arrays without requiring the 2D pipeline."""

from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np

HERE = Path(__file__).resolve().parent


class TemplateLibrary:
    """Reconstruct the packaged twelve continua and four line complexes."""

    def __init__(self):
        meta = json.loads((HERE / "assets/library.json").read_text())
        self.names = meta["names"]
        self.cont_norm = meta["continuum_normalizations"]
        self.continua = {}
        self.lines = {}
        with np.load(HERE / "assets/library.npz", allow_pickle=False) as arrays:
            for i, name in enumerate(meta["continuum_names"]):
                self.continua[name] = SimpleNamespace(
                    wave=arrays[f"wave_{i}"], flux=arrays[f"flux_{i}"]
                )
            for i, name in enumerate(meta["line_names"]):
                self.lines[name] = dict(
                    wave=arrays[f"line_wave_{i}"], ratio=arrays[f"line_ratio_{i}"]
                )
