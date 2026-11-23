"""Refit the alternatives below, then reweight model/redshift priors and cutoffs."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse

VARIANTS = {
    "double_scales": {"weak_scale": 0.05, "strong_scale": 0.1},
    "quadruple_scales": {"weak_scale": 0.1, "strong_scale": 0.2},
    "half_locations": {"weak_location": 0.025, "strong_location": 0.05},
    "double_locations": {"weak_location": 0.1, "strong_location": 0.2},
    "all_strong": {"weak_location": 0.1, "weak_scale": 0.05},
    "all_weak": {"strong_location": 0.05, "strong_scale": 0.025},
    "no_balmer": {"no_balmer": True},
    "intercept_mean_5": {"a0": 5.0},
    "intercept_scale_100": {"b0": 100.0},
    "intercept_mean5_scale100": {"a0": 5.0, "b0": 100.0},
    "background_scale_10": {"b1": 10.0},
    "background_scale_100": {"b1": 100.0},
    "global_background": {"global_background": 16},
    "regional_without_edges": {"boundary_knot_cells": None},
    "f115w_extra_knots": {"extra_interior_knots_by_filter": {"F115W": 2}},
    "all_extra_knots": {
        "extra_interior_knots_by_filter": {"F115W": 2, "F150W": 2, "F200W": 2}
    },
    "smooth_width": {"smooth_line_width_fractional_change": 0.1},
    "cell_averaged": {"cell_averaged": True},
    "z_grid_fine": {"redshift_step": 0.0005},
    "z_grid_coarse": {"redshift_step": 0.002},
    "feature_grid_fine": {"feature_step": 0.0001875},
    "feature_grid_coarse": {"feature_step": 0.00075},
    "regional_equal": {
        "background_bases_by_filter": {"F115W": 4, "F150W": 4, "F200W": 4},
        "boundary_knot_cells": None,
    },
    "regional_more": {
        "background_bases_by_filter": {"F115W": 6, "F150W": 8, "F200W": 10},
        "boundary_knot_cells": None,
    },
    "global_background_8": {"global_background": 8},
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--objects", nargs="+")
    parser.add_argument("--variants", nargs="+", choices=list(VARIANTS))
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    from helpers.common import (
        cohort,
        select_ids,
        read_spectrum,
        read_json,
        configuration,
    )
    from helpers.primary import fit_one
    from helpers.sensitivity import reweight

    config = configuration()
    ids = select_ids(cohort().object_id, args.objects)
    for name in args.variants or VARIANTS:
        changes = VARIANTS[name]
        # Background/profile changes re-estimate variance; prior/grid changes keep
        # the primary variance so that only the declared assumption is changed.
        changes_likelihood = any(
            key in changes
            for key in [
                "global_background",
                "background_bases_by_filter",
                "boundary_knot_cells",
                "extra_interior_knots_by_filter",
                "smooth_line_width_fractional_change",
                "cell_averaged",
            ]
        )
        for oid in ids:
            data = read_spectrum(settings.PREPARED, oid)
            variance = (
                None
                if changes_likelihood
                else read_json(settings.PRIMARY / oid / "summary.json")["sigma2"]
            )
            fit_one(
                data,
                settings.SENSITIVITY / name / oid,
                config,
                changes,
                sigma2=variance,
                workers=args.workers,
            )
            print(name, oid, "complete", flush=True)

    # These changes need no new likelihood evaluations. See the short reweight
    # helper for the explicit model weights, redshift priors and reporting cutoffs.
    for oid in ids:
        reweight(settings.PRIMARY / oid, settings.REWEIGHTED / oid)


if __name__ == "__main__":
    main()
