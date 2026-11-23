"""Figures from clean results; plotting never edits the manuscript."""

from pathlib import Path
from dataclasses import replace
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import norm, probplot
import meldz
from meldz import model
from .common import cohort, read_json
from .primary import load_fit, setup_model

plt.rcParams.update({"font.family": "serif", "font.size": 9, "pdf.fonttype": 42})


def save(fig, output, name):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / (name + ".pdf"), bbox_inches="tight")
    fig.savefig(output / (name + ".png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def split_curve(ax, data, values, **style):
    for _, g in data.groupby("filter", sort=False):
        ax.plot(g.wavelength, np.asarray(values)[g.index], **style)


def conditional_mean(data, hp, sigma2, z):
    y = data.flux.to_numpy()
    null = model.compute_null_model(y, hp, sigma2=sigma2, cov_case=1)
    background = model.compute_background_posterior(hp, null)
    mean = background["alpha_hat"] + null["X_perp"] @ background["beta_hat"]
    widths = np.array([1.2, 1.6, 2.0, 2.4, 2.8])
    width = model.estimate_delta_at_zeta(
        y,
        hp,
        z,
        widths,
        null_model=null,
        sigma2=sigma2,
        delta_prior_weights=np.full(5, 0.2),
    )
    context = model.make_alt_context(y, hp, null, sigma2)
    for delta, weight in zip(widths, width["delta_weights"]):
        alt = model.compute_alt_loge_point(
            y,
            hp,
            zeta=z,
            delta=delta,
            null_model=null,
            sigma2=sigma2,
            alt_context=context,
        )
        if np.asarray(alt["mean_post"]).size:
            eta = model.truncated_eta_mean_from_alt_result(alt)[0]
            mean = mean + weight * (alt["W"] @ eta)
    return mean


def plot_fit(ax, data, fit, z=None):
    setup, hp = setup_model(data, fit["configuration"]["settings"])
    ax.errorbar(
        data.wavelength,
        data.flux,
        yerr=2 * data.err,
        fmt=".",
        ms=1.7,
        lw=0.4,
        color=".6",
    )
    if z is not None:
        split_curve(
            ax,
            data,
            conditional_mean(data, hp, fit["sigma2"], z),
            color="black",
            lw=0.9,
        )
        active = (
            model.get_active(hp.lambdas, np.array([z]), hp)["active_star"]
            .ravel()
            .astype(bool)
        )
        for wave in hp.lab[active] * (1 + z):
            ax.axvline(wave, c=".4", ls="--", lw=0.5)
    ax.set_xlabel("Observed wavelength (micrometers)")
    ax.set_ylabel("Extracted flux")


def intro_figure(data, output):
    fig, axes = plt.subplots(
        3, 1, figsize=(7, 4.4), sharex=True, gridspec_kw={"height_ratios": [1.5, 1, 1]}
    )
    axes[0].errorbar(
        data.wavelength, data.flux, yerr=2 * data.err, fmt=".", ms=2, lw=0.4, color=".4"
    )
    hp = meldz.build_jwst_setup(data).hyperparams
    for ax in axes:
        for wave in [1.437, 1.884]:
            ax.axvline(wave, c=".6", ls="--", lw=0.6, zorder=0)
    for ax, z in zip(axes[1:], [1.870, 2.861]):
        for wave, name in zip(hp.lab * (1 + z), hp.lines):
            if data.wavelength.min() < wave < data.wavelength.max():
                ax.axvline(wave, ymin=0.1, ymax=0.6, c="black", lw=0.7)
                ax.text(
                    wave,
                    0.65,
                    name,
                    rotation=90,
                    ha="center",
                    va="bottom",
                    fontsize=7,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
                )
        ax.set_ylim(0, 1.8)
        ax.set_yticks([])
        ax.set_ylabel(f"z = {z:.3f}", fontweight="bold", rotation=0, labelpad=35)
        for left, right in [(1.283, 1.330), (1.671, 1.751)]:
            ax.axvspan(left, right, color=".92", zorder=-1)
    axes[-1].set_xlabel("Observed wavelength (micrometers)")
    fig.tight_layout()
    save(fig, output, "02896_spectrum_line_identifications")


def primary_figures(frame, primary, prepared, output, ppc=None, competitors=None):
    primary, prepared, output = Path(primary), Path(prepared), Path(output)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3), sharex=True, sharey=True)
    for ax, expert in zip(axes, [True, False]):
        g = frame[frame.expert_selected.eq(expert) & frame.detected]
        ax.hist(g.z_map, bins=np.arange(0, 4.001, 0.1), color="black")
        z_grid = np.linspace(0, 4, 4001)
        for rest, color in [(0.656461, ".92"), (0.500824, ".83")]:
            wave = rest * (1 + z_grid)
            visible = np.zeros(len(wave), bool)
            for low, high in meldz.PASSAGE_PAR028_FILTER_INTERVALS_UM.values():
                visible |= (wave > low) & (wave < high)
            boundaries = np.flatnonzero(np.diff(np.r_[False, ~visible, False]))
            for lo, hi in boundaries.reshape(-1, 2):
                ax.axvspan(
                    z_grid[lo], z_grid[min(hi, len(z_grid) - 1)], color=color, zorder=-1
                )
        ax.set_title("Expert-selected" if expert else "Non-expert-selected")
        ax.set_xlabel("MAP redshift")
    axes[0].set_ylabel("Number of spectra")
    fig.tight_layout()
    save(fig, output, "redshift_MAP_coverage_histograms")
    g = frame[frame.expert_selected & frame.detected]
    fig, axes = plt.subplots(1, 2, figsize=(8, 3))
    axes[0].scatter(g.z_reference, g.z_map, c=g.pMZ, s=12, vmin=0, vmax=1)
    axes[0].plot([0, 4], [0, 4], c=".6", lw=0.8)
    axes[0].set(xlabel="PASSAGE redshift", ylabel="MAP redshift")
    axes[1].scatter(
        g.z_reference, abs(g.z_map - g.z_reference) / (1 + g.z_reference), s=12
    )
    axes[1].axhline(0.01, c=".5", ls="--")
    axes[1].set(xlabel="PASSAGE redshift", ylabel="Scaled redshift difference")
    fig.tight_layout()
    save(fig, output, "redshift_comparison")
    for expert, name in [(True, "expert"), (False, "nonexpert")]:
        selected = frame[frame.detected & frame.expert_selected.eq(expert)].sort_values(
            "z_map"
        )
        fig, ax = plt.subplots(figsize=(7, max(3, len(selected) * 0.06)))
        for i, row in enumerate(selected.itertuples()):
            for lo, hi in json.loads(row.hpd_intervals):
                ax.plot([lo, hi], [i, i], c="black", lw=1)
        ax.set(
            xlabel="Redshift",
            ylabel="Detected spectrum",
            yticks=np.arange(0, len(selected), 10),
        )
        ax.set_yticks(np.arange(len(selected)), minor=True)
        ax.grid(which="minor", axis="y", color=".93", lw=0.3)
        ax.grid(axis="y", color=".9", lw=0.5)
        fig.tight_layout()
        save(fig, output, "HPD_all_detections_" + name)
    if (prepared / "02896.csv").exists():
        intro_figure(
            pd.read_csv(prepared / "02896.csv", dtype={"object_id": str}), output
        )
    if (primary / "01675/summary.json").exists():
        data = pd.read_csv(prepared / "01675.csv", dtype={"object_id": str})
        fit = load_fit(primary / "01675")
        posterior = fit["zeta_posterior"]
        fig, axes = plt.subplots(1, 2, figsize=(9, 3), sharey=True)
        for ax, (lo, hi) in zip(axes, [(0.8, 0.9), (1.4, 1.45)]):
            part = posterior[posterior.zeta.between(lo, hi)]
            z = float(part.loc[part.post_weight.idxmax(), "zeta"])
            plot_fit(ax, data, fit, z)
            ax.set_title(f"z = {z:.3f}")
        fig.tight_layout()
        save(fig, output, "01675_mode_comparison")
    if ppc:
        residual_figure(frame, prepared, ppc, output)
    for row in frame.loc[
        frame.detected & frame.expert_selected & ~frame.map_agreement
    ].itertuples():
        data = pd.read_csv(
            prepared / (row.object_id + ".csv"), dtype={"object_id": str}
        )
        fit = load_fit(primary / row.object_id)
        posterior = fit["zeta_posterior"]
        components = []
        for lo, hi in json.loads(row.hpd_intervals):
            part = posterior[posterior.zeta.between(lo, hi)]
            if len(part):
                components.append(
                    (
                        float(part.post_weight.sum()),
                        float(part.loc[part.post_weight.idxmax(), "zeta"]),
                    )
                )
        components.sort(reverse=True)
        nrows = len(components) + (2 if competitors else 0)
        fig, axes = plt.subplots(
            nrows, 1, figsize=(8, max(3, 2.3 * nrows)), squeeze=False
        )
        for ax, (mass, z) in zip(axes.flat, components):
            plot_fit(ax, data, fit, z)
            ax.set_title(f"z = {z:.4f}; HPD-component probability {100*mass:.1f}%")
        if competitors:
            for ax, method in zip(axes.flat[len(components) :], ["cwt", "template"]):
                folder = Path(competitors) / method / row.object_id
                plot_automated_fit(ax, data, folder, method)

        fig.tight_layout()
        save(fig, output, "disagreement_ppc_" + row.object_id)


def prior_profiles(data, output, n=1000, seed=2026111601):
    hp = meldz.build_jwst_setup(data).hyperparams
    rng = np.random.default_rng(seed)
    fig, axes = plt.subplots(2, 2, figsize=(9, 5), sharex=True)
    arrays = {"wavelength": data.wavelength.to_numpy()}
    for j, z in enumerate([0.8, 1.5, 2.3, 3.2]):
        for label, current in [
            ("primary", hp),
            ("no_balmer", replace(hp, minimum_ratio_constraints=())),
        ]:
            active = model.get_active(hp.lambdas, np.array([z]), current)
            idx = np.flatnonzero(active["active"].ravel())
            D, d = model.get_constraints(idx + 1, current)
            accepted = []
            attempts = 0
            while sum(len(a) for a in accepted) < n:
                proposed = rng.normal(
                    current.a2_vec[idx],
                    current.b2_vec[idx],
                    size=(max(n, 1000), len(idx)),
                )
                accepted.append(proposed[np.all(proposed @ D.T >= d, axis=1)])
                attempts += len(proposed)
                if attempts > 2000000:
                    raise RuntimeError("Prior rejection sampling needs a larger budget")
            eta = np.concatenate(accepted)[:n]
            widths = rng.uniform(1, 3, n)
            curves = np.array(
                [
                    model.compute_phi_matrix(z, width, current) @ value
                    for width, value in zip(widths, eta)
                ]
            )
            arrays[f"z{j}_{label}"] = curves
            if label == "primary":
                for curve in curves[:30]:
                    split_curve(
                        axes.flat[j], data, curve, color=".7", lw=0.4, alpha=0.5
                    )
            split_curve(
                axes.flat[j],
                data,
                np.median(curves, axis=0),
                color="black" if label == "primary" else "tab:orange",
                ls="-" if label == "primary" else "--",
            )
        axes.flat[j].set_title(f"z = {z}")
    Path(output).mkdir(parents=True, exist_ok=True)
    np.savez_compressed(Path(output) / "prior_profiles.npz", **arrays)
    fig.tight_layout()
    save(fig, output, "prior_balmer_profiles")


def atlas(prepared, primary, ppc, output, objects=None):
    prepared, primary, ppc, output = map(Path, (prepared, primary, ppc, output))
    from .reports import primary_table

    frame, _ = primary_table(primary, allow_partial=objects is not None)
    selected = frame[frame.detected | frame.expert_selected]
    if objects is not None:
        selected = selected[selected.object_id.isin(objects)]
    output.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(output) as pdf:
        for row in selected.itertuples():
            data = pd.read_csv(
                prepared / (row.object_id + ".csv"), dtype={"object_id": str}
            )
            fit = load_fit(primary / row.object_id)
            fig, axes = plt.subplots(3, 1, figsize=(9, 9))
            plot_fit(axes[0], data, fit, row.z_map)
            path = ppc / row.object_id / "predictive.npz"
            if not path.exists():
                raise ValueError(f"Missing predictive check {path}")
            with np.load(path) as arrays:
                axes[1].errorbar(
                    data.wavelength,
                    data.flux,
                    yerr=2 * data.err,
                    fmt=".",
                    ms=2,
                    lw=0.4,
                    c=".5",
                )
                split_curve(axes[1], data, arrays["mean"], color="black")
                for _, g in data.groupby("filter", sort=False):
                    axes[1].fill_between(
                        g.wavelength,
                        arrays["lower"][g.index],
                        arrays["upper"][g.index],
                        color=".85",
                    )
            posterior = fit["zeta_posterior"]
            axes[2].plot(posterior.zeta, posterior.post_weight, c="black")
            for lo, hi in json.loads(row.hpd_intervals):
                axes[2].axvspan(lo, hi, color=".85")
            axes[2].set(xlabel="Redshift", ylabel="Conditional probability")
            fig.suptitle(
                f"Spectrum {row.object_id}: p(MZ) = {row.pMZ:.5g}; modal model {row.selected_model}"
            )
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


def residual_figure(frame, prepared, ppc, output):
    """Wavelength summaries and within-spectrum Q-Q curves, without rescaling."""
    fig, axes = plt.subplots(2, 2, figsize=(9, 6))
    q = (np.arange(200) + 0.5) / 200
    theory = norm.ppf(q)
    for column, expert in enumerate([True, False]):
        cells = []
        quantiles = []
        for oid in frame.loc[
            frame.detected & frame.expert_selected.eq(expert), "object_id"
        ]:
            path = Path(ppc) / oid / "predictive.npz"
            if not path.exists():
                raise ValueError(f"Missing residuals {path}")
            data = pd.read_csv(Path(prepared) / (oid + ".csv"))
            with np.load(path) as arrays:
                residual = arrays["standardized_residual"]
            cells.append(
                pd.DataFrame(
                    {
                        "wavelength": data.wavelength,
                        "filter": data["filter"],
                        "residual": residual,
                    }
                )
            )
            quantiles.append(np.quantile(residual, q))
        if not cells:
            continue
        values = pd.concat(cells)
        groups = values.groupby(["filter", "wavelength"]).residual
        summary = groups.quantile([0.025, 0.5, 0.975]).unstack().reset_index()
        for _, g in summary.groupby("filter", sort=False):
            axes[0, column].plot(g.wavelength, g[0.5], c="black", lw=0.8)
            axes[0, column].fill_between(g.wavelength, g[0.025], g[0.975], color=".85")
        for curve in quantiles:
            axes[1, column].plot(theory, curve, c=".7", lw=0.4, alpha=0.4)
        axes[1, column].plot(theory, np.median(quantiles, axis=0), c="black", lw=1.2)
        axes[1, column].plot(theory, theory, c=".4", ls="--", lw=0.7)
        axes[0, column].set(
            title="Expert-selected" if expert else "Non-expert-selected",
            xlabel="Observed wavelength",
            ylabel="Standardized residual",
        )
        axes[1, column].set(
            xlabel="Standard normal quantile",
            ylabel="Within-spectrum residual quantile",
        )
    fig.tight_layout()
    save(fig, output, "residual_assessment")


def catalog_pdf(frame, output):
    """Printable companion catalog with one row per reported spectrum."""
    frame = frame[frame.detected].sort_values("object_id")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(output) as pdf:
        for start in range(0, len(frame), 30):
            part = frame.iloc[start : start + 30]
            rows = []
            for row in part.itertuples():
                flag = str(int(row.flag)) if np.isfinite(row.flag) else "---"
                intervals = "; ".join(
                    f"[{a:.4f}, {b:.4f}]" for a, b in json.loads(row.hpd_intervals)
                )
                rows.append(
                    [
                        row.object_id,
                        flag,
                        f"{row.z_map:.3f}",
                        f"{row.pMZ:.6f}",
                        intervals,
                    ]
                )
            fig, ax = plt.subplots(figsize=(8.5, 11))
            ax.axis("off")
            table = ax.table(
                cellText=rows,
                colLabels=["Spectrum", "Flag", "MAP z", "p(MZ)", "99.73% HPD set"],
                colWidths=[0.11, 0.07, 0.11, 0.14, 0.57],
                cellLoc="left",
                loc="upper center",
            )
            table.auto_set_font_size(False)
            table.set_fontsize(7)
            table.scale(1, 1.5)
            ax.set_title("Reported redshifts and model probabilities", pad=16)
            fig.text(
                0.5,
                0.04,
                f"{start+1}–{start+len(part)} of {len(frame)} spectra",
                ha="center",
                fontsize=8,
            )
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


def plot_automated_fit(ax, data, folder, method):
    """A competitor can legitimately decline to return an emission-line fit."""
    folder = Path(folder)
    record = read_json(folder / "summary.json")
    ax.errorbar(
        data.wavelength, data.flux, yerr=2 * data.err, fmt=".", ms=2, lw=0.4, c=".5"
    )
    if method == "cwt" and not record["detected"]:
        ax.set_title("No CWT-LS detection")
    else:
        curve = pd.read_csv(folder / "model.csv")
        split_curve(ax, data, curve.model, color="black")
        _, hp = setup_model(data)
        for wave in hp.lab * (1 + record["z_map"]):
            if data.wavelength.min() < wave < data.wavelength.max():
                ax.axvline(wave, c=".5", ls="--", lw=0.5)
        ax.set_title(f"{method}: z = {record['z_map']:.4f}")
    ax.set(xlabel="Observed wavelength (micrometers)", ylabel="Extracted flux")
