"""Restricted line-inventory variant of the saved CWT-LS fits; run on MSI."""

import argparse
import ast
from contextlib import contextmanager
import hashlib
import inspect
import json
import os
from pathlib import Path
import platform
import time
import types

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[key] = "1"
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
KEEP = (
    "o2_3727",
    "o2_3730",
    "hg_4342",
    "hb_4863",
    "o3_4959",
    "o3_5007",
    "ha_6565",
    "n2_6550",
    "n2_6585",
    "s2_6716",
    "s2_6731",
    "s3_9069",
    "s3_9532",
    "pb_12822",
    "pa_18756",
)
EXCLUDE = (
    "la_1216",
    "n5_1238",
    "c4_1548",
    "h2_1640",
    "o3_1660",
    "s3_1883",
    "c3_1907",
    "m2_2796",
    "o3_4363",
    "h2_4686",
    "o1_6300",
    "he10830",
    "pg_10941",
    "ne3_3869",
    "hd_4102",
    "ne3_3968_he_3970",
    "he1_5875",
)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def restrict_masks(tree):
    class Masks(ast.NodeTransformer):
        def visit_Expr(self, node):
            call = node.value
            if (
                isinstance(call, ast.Call)
                and isinstance(call.func, ast.Name)
                and call.func.id == "mask_emission_lines"
            ):
                retained = [
                    x
                    for x in call.args
                    if isinstance(x, ast.Name) and x.id in {k + "_obs" for k in KEEP}
                ]
                if not retained:
                    return None
                call.args = [retained[0], retained[-1]]
            return self.generic_visit(node)

    return ast.fix_missing_locations(Masks().visit(tree))


def excluded_indices(module):
    names = (
        [k + "_idx" for k in EXCLUDE]
        + [k + "_broad_idx" for k in EXCLUDE]
        + ["la_wing_amp_idx"]
    )
    return sorted({int(getattr(module, k)) for k in names if hasattr(module, k)})


def freeze_excluded(module, values, info):
    for index in excluded_indices(module):
        values[index] = 0.0
        info[index].update(value=0.0, fixed=1, tied="")
    if hasattr(module, "la_wing_sig_idx"):
        info[module.la_wing_sig_idx]["fixed"] = 1


@contextmanager
def matched_inventory(adapter):
    module = adapter._released_fitting
    original_fit = module.fit_obj
    original_mpfit = module.mpfit
    # Only the preliminary line masks change in this function. The likelihood,
    # continuum, line profiles, bounds, and optimizer code remain released code.
    tree = restrict_masks(ast.parse(inspect.getsource(original_fit)))
    namespace = dict(vars(module))
    exec(
        compile(
            tree, str(Path(module.__file__).resolve()) + " [matched inventory]", "exec"
        ),
        namespace,
    )
    generated = namespace["fit_obj"]
    # Keep the original module globals so the adapter's MPFIT audit hook works.
    variant = types.FunctionType(
        generated.__code__, vars(module), "fit_obj", generated.__defaults__
    )

    def restricted_mpfit(*args, **kwargs):
        positional = list(args)
        values = np.asarray(positional[1], float).copy()
        freeze_excluded(module, values, kwargs["parinfo"])
        positional[1] = values
        return original_mpfit(*positional, **kwargs)

    module.fit_obj = variant
    module.mpfit = restricted_mpfit
    try:
        yield
    finally:
        module.fit_obj = original_fit
        module.mpfit = original_mpfit
