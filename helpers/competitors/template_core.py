"""Template design matrices and NNLS solver; only library loading is portable."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls, lsq_linear
from .template_library import TemplateLibrary


class TemplateFitter:
    """Fit nonnegative template mixtures plus independent signed filter offsets."""

    def __init__(self, data, library, oversample=4):
        self.data = data
        self.library = library
        self.oversample = oversample
        self.wave = data.wavelength.to_numpy(float)
        self.y = data.flux.to_numpy(float)
        self.err = data.err.to_numpy(float)
        self.weight = 1 / self.err
        labels = data["filter"].to_numpy()
        self.filter_names = list(dict.fromkeys(labels))
        self.w = float(
            np.median(
                np.concatenate(
                    [np.diff(self.wave[labels == f]) for f in self.filter_names]
                )
            )
        )
        self.B = np.column_stack([labels == f for f in self.filter_names]).astype(float)
        bw = self.B * self.weight[:, None]
        self.Q = bw / np.linalg.norm(bw, axis=0)
        self.yw = self.y * self.weight
        self.yp = self.yw - self.Q @ (self.Q.T @ self.yw)
        self.regions = []
        for f in self.filter_names:
            ix = np.where(labels == f)[0]
            observed = self.wave[ix]
            step = self.w / oversample
            grid = np.arange(
                observed.min() - 6 * 3 * self.w,
                observed.max() + 6 * 3 * self.w + step,
                step,
            )
            self.regions.append((ix, grid, step))
        self.n_evaluations = 0
        self.n_fallbacks = 0

    def continuum_at_z(self, z):
        """Redshift the twelve continua onto padded, oversampled observed grids."""
        output = []
        for ix, grid, step in self.regions:
            spectra = np.column_stack(
                [
                    np.interp(grid * 1.0e4 / (1 + z), v.wave, v.flux)
                    / self.library.cont_norm[k]
                    / (1 + z)
                    for k, v in self.library.continua.items()
                ]
            )
            output.append(spectra)
        return output

    def design(self, z, delta, continuum=None):
        """Convolve continua and analytically sample the same Gaussian line complexes."""
        if continuum is None:
            continuum = self.continuum_at_z(z)
        ncont = len(self.library.continua)
        A = np.zeros((len(self.wave), len(self.library.names)))
        for spectra, (ix, grid, step) in zip(continuum, self.regions):
            smooth = gaussian_filter1d(
                spectra,
                sigma=delta * self.w / step,
                axis=0,
                mode="nearest",
                truncate=6.0,
            )
            for j in range(ncont):
                A[ix, j] = np.interp(self.wave[ix], grid, smooth[:, j])
        for j, (name, group) in enumerate(self.library.lines.items(), start=ncont):
            centers = group["wave"] * (1 + z)
            ratios = group["ratio"] / group["ratio"].sum()
            # Released line templates have intrinsic velocity FWHM400 km/s.
            sigma = np.sqrt(
                (delta * self.w) ** 2 + (centers * 400.0 / (2.35 * 299792.458)) ** 2
            )
            standardized = (self.wave[:, None] - centers[None, :]) / sigma[None, :]
            profile = np.exp(-0.5 * standardized**2) / (
                np.sqrt(2 * np.pi) * sigma[None, :]
            )
            A[:, j] = profile @ ratios
        return A

    def solve(self, A):
        """Eliminate signed filter offsets, then solve the weighted NNLS problem."""
        aw = A * self.weight[:, None]
        projected = aw - self.Q @ (self.Q.T @ aw)
        scale = np.linalg.norm(projected, axis=0)
        active = scale > max(scale.max() * 1.0e-12, 1.0e-20)
        normalized = projected[:, active] / scale[active]
        try:
            x, _ = nnls(normalized, self.yp, maxiter=500)
        except RuntimeError:
            self.n_fallbacks += 1
            result = lsq_linear(
                normalized,
                self.yp,
                bounds=(0, np.inf),
                method="bvls",
                tol=1.0e-10,
                max_iter=500,
            )
            if not result.success:
                raise RuntimeError("NNLS and BVLS failed")
            x = result.x
        coeff = np.zeros(A.shape[1])
        coeff[active] = x / scale[active]
        residual = self.yw - aw @ coeff
        background = self.Q @ (self.Q.T @ residual) / self.weight
        model = A @ coeff + background
        chi2 = float(np.sum(((self.y - model) / self.err) ** 2))
        self.n_evaluations += 1
        return dict(
            chi_square=chi2,
            coefficients=coeff,
            background=background,
            model=model,
            continuum=A[:, :12] @ coeff[:12],
            lines=A[:, 12:] @ coeff[12:],
            n_active_coefficients=int((x > 1.0e-8).sum()),
        )

    def at_z(self, z, widths):
        """Profile over a prespecified common observed-width grid at one redshift."""
        continuum = self.continuum_at_z(z)
        rows = []
        best = None
        for delta in widths:
            fit = self.solve(self.design(z, delta, continuum))
            row = dict(z=float(z), delta=float(delta), chi_square=fit["chi_square"])
            rows.append(row)
            if best is None or row["chi_square"] < best["chi_square"]:
                best = dict(row, **{k: v for k, v in fit.items() if k != "chi_square"})
        return rows, best
