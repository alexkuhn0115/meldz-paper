"""Plots accompanying simulation, sensitivity, and reporting summaries."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .common import read_json
from .figures import save, split_curve, plot_fit
from .primary import load_fit


def paired_plots(pairs, output):
    families = {
        "intensity": [
            "double_scales",
            "quadruple_scales",
            "half_locations",
            "double_locations",
            "all_strong",
            "all_weak",
            "no_balmer",
        ],
        "background": [
            "global_background",
            "global_background_8",
            "regional_without_edges",
            "regional_equal",
            "regional_more",
            "f115w_extra_knots",
            "all_extra_knots",
        ],
        "profile": ["smooth_width", "cell_averaged"],
    }
    for family, names in families.items():
        selected = pairs[pairs.variant.isin(names)]
        names = [n for n in names if (selected.variant == n).any()]
        if not names:
            continue
        fig, axes = plt.subplots(
            1, len(names), figsize=(max(5, 2 * len(names)), 2.7), squeeze=False
        )
        ratios = []
        for ax, name in zip(axes.flat, names):
            q = selected[
                (selected.variant == name)
                & selected.detected_primary
                & selected.detected_alternative
            ]
            ax.scatter(q.z_map_primary, q.z_map_alternative, s=5, c="black")
            ax.plot([0, 4], [0, 4], c=".6", lw=0.5)
            ax.set(
                xlabel="Primary MAP",
                ylabel="Alternative MAP",
                title=name.replace("_", " "),
            )
            ratios.append((q.hpd_width_alternative / q.hpd_width_primary).to_numpy())
        fig.tight_layout()
        save(fig, output, "sensitivity_" + family + "_maps")
        fig, ax = plt.subplots(figsize=(max(5, len(names)), 3))
        ax.boxplot(
            ratios, tick_labels=[n.replace("_", " ") for n in names], showfliers=False
        )
        ax.axhline(1, c=".6", ls="--")
        ax.tick_params(axis="x", rotation=35)
        ax.set_ylabel("Paired HPD-width ratio")
        fig.tight_layout()
        save(fig, output, "sensitivity_" + family + "_width_ratios")


def additional_figures(args, frame, output):
    output = Path(output)
    pairs = output / "sensitivity_pairs.csv"
    if pairs.exists():
        paired_plots(pd.read_csv(pairs), output)
    redshift = output / "redshift_prior_sensitivity.csv"
    if redshift.exists():
        q = pd.read_csv(redshift)
        q = q[q.detected & q.primary_detected]
        fig, axes = plt.subplots(1, 3, figsize=(8, 2.8))
        ratios = []
        names = ["uniform", "concentrated", "high_redshift"]
        for ax, name in zip(axes, names):
            g = q[q.setting == name]
            ax.scatter(g.primary_map, g.z_map, s=5, c="black")
            ax.plot([0, 4], [0, 4], c=".6", lw=0.5)
            ax.set_title(name)
            ax.set(xlabel="Primary MAP", ylabel="Alternative MAP")
            ratios.append((g.hpd_width / g.primary_width).to_numpy())
        fig.tight_layout()
        save(fig, output, "sensitivity_redshift_prior_maps")
        fig, ax = plt.subplots(figsize=(6, 3))
        ax.boxplot(ratios, tick_labels=names, showfliers=False)
        ax.axhline(1, c=".6", ls="--")
        ax.set_ylabel("Paired HPD-width ratio")
        fig.tight_layout()
        save(fig, output, "sensitivity_redshift_prior_width_ratios")
    cutoffs = output / "cutoff_sensitivity.csv"
    if cutoffs.exists():
        g = pd.read_csv(cutoffs)
        fig, axes = plt.subplots(1, 2, figsize=(7, 3))
        for expert, q in g.groupby("expert_selected"):
            axes[0].plot(
                q.cutoff,
                q.n_detected,
                marker="o",
                label="Expert" if expert else "Non-expert",
            )
            if expert:
                axes[1].plot(q.cutoff, q.n_agree / q.n_detected, marker="o", c="black")
        axes[0].legend()
        axes[0].set(xlabel="Detection cutoff", ylabel="Detections")
        axes[1].set(xlabel="Detection cutoff", ylabel="MAP agreement with PASSAGE")
        fig.tight_layout()
        save(fig, output, "threshold_agreement")
    simulation = output / "simulation_cases.csv"
    if simulation.exists():
        cases = pd.read_csv(simulation, dtype={"case_id": str})
        g = cases[(cases.scenario == "baseline") & (cases.truth == "MZ")]
        fig, axes = plt.subplots(1, 3, figsize=(9, 3))
        for ax, method in zip(axes, ["meldz", "cwt", "template"]):
            q = g[(g.method == method) & g.detected]
            ax.scatter(q.true_redshift, q.z_map, s=3, c="black")
            ax.plot([0, 4], [0, 4], c=".6", lw=0.5)
            ax.set(title=method, xlabel="True redshift", ylabel="Estimated redshift")
        fig.tight_layout()
        save(fig, output, "simulation_scatter_baseline")
        registry = pd.read_csv(
            args.simulation_cases, dtype={"case_id": str, "source_id": str}
        )
        source = (
            "02406"
            if registry.source_id.eq("02406").any()
            else registry.source_id.iloc[0]
        )
        rows = (
            registry[(registry.source_id == source) & (registry.truth == "MZ")]
            .groupby("scenario")
            .head(1)
        )
        fig, axes = plt.subplots(
            len(rows),
            1,
            figsize=(8, max(3, len(rows) * 1.2)),
            sharex=True,
            squeeze=False,
        )
        for ax, row in zip(axes.flat, rows.itertuples()):
            data = pd.read_csv(
                Path(args.simulation_cases).parent / (row.case_id + ".csv")
            )
            split_curve(ax, data, data.flux, color=".4", lw=0.7)
            ax.set_ylabel(row.scenario, rotation=0, labelpad=55)
        axes[-1, 0].set_xlabel("Observed wavelength (micrometers)")
        fig.tight_layout()
        save(fig, output, "simulation_generating_pairs_02406")
        controls = cases[
            (cases.truth == "MB")
            & (cases.method == "meldz")
            & cases.detected
            & cases.scenario.str.contains("step")
        ]
        if len(controls):
            row = controls.iloc[0]
            data = pd.read_csv(
                Path(args.simulation_cases).parent / (row.case_id + ".csv"),
                dtype={"object_id": str},
            )
            fit = load_fit(Path(args.simulation_fits) / "meldz" / row.case_id)
            fig, ax = plt.subplots(figsize=(8, 3))
            plot_fit(ax, data, fit, fit["z_map"])
            fig.tight_layout()
            save(fig, output, "simulation_break_false_report")
    if args.competitors:
        fig, axes = plt.subplots(1, 3, figsize=(9, 3), sharex=True, sharey=True)
        g = frame[frame.expert_selected]
        for ax, method in zip(axes, ["meldz", "cwt", "template"]):
            x = []
            y = []
            for row in g.itertuples():
                if method == "meldz":
                    z, selected = row.z_map, row.detected
                else:
                    record = read_json(
                        Path(args.competitors) / method / row.object_id / "summary.json"
                    )
                    z, selected = (
                        record["z_map"],
                        method == "template" or record["detected"],
                    )
                if selected:
                    x.append(row.z_reference)
                    y.append(z)
            ax.scatter(x, y, s=6, c="black")
            ax.plot([0, 4], [0, 4], c=".6", lw=0.5)
            ax.set(title=method, xlabel="PASSAGE redshift", xlim=(0, 4), ylim=(0, 4))
        axes[0].set_ylabel("Estimated redshift")
        fig.tight_layout()
        save(fig, output, "redshift_comparison_strong_support")
    if args.ppc:
        fig, axes = plt.subplots(1, 2, figsize=(9, 3))
        available = True
        for ax, oid in zip(axes, ["01168", "02585"]):
            path = Path(args.ppc) / oid / "predictive.npz"
            if not path.exists():
                available = False
                break
            data = pd.read_csv(Path(args.prepared) / (oid + ".csv"))
            ax.errorbar(
                data.wavelength,
                data.flux,
                yerr=2 * data.err,
                fmt=".",
                ms=2,
                lw=0.4,
                c=".5",
            )
            with np.load(path) as a:
                split_curve(ax, data, a["median"], color="black")
                for _, g in data.groupby("filter", sort=False):
                    ax.fill_between(
                        g.wavelength,
                        a["lower"][g.index],
                        a["upper"][g.index],
                        color=".85",
                    )
            ax.set(
                title=oid,
                xlabel="Observed wavelength (micrometers)",
                ylabel="Extracted flux",
            )
        if available:
            fig.tight_layout()
            save(fig, output, "free_feature_safeguards")
        else:
            plt.close(fig)
