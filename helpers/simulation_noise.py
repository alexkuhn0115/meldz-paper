"""Separate paired departures from the externally fitted template means."""

import numpy as np

STAGES = ("baseline", "stray", "step", "edge", "trough", "t3")
FILTERS = ("F115W", "F150W", "F200W")
MASTER_SEED = 2026111001


def paired_noise(err, index, seed=MASTER_SEED):
    """Generate paired Gaussian and variance-matched t3 noise."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(index), 201]))
    gaussian = rng.normal(size=len(err)) * err
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(index), 202]))
    student = rng.standard_t(3, len(err)) * err / np.sqrt(3.0)
    return {stage: (student if stage == "t3" else gaussian) for stage in STAGES}


def unlinked_feature(bank, rng, target_peak_snr, sign=1):
    """Add one interior Gaussian with peak signal/effective error fixed at four."""
    wave, err, labels = bank["wavelength"], bank["err"], bank["filter"]
    filt = str(rng.choice(FILTERS))
    idx = np.flatnonzero(labels == filt)
    w = wave[idx]
    sigma = float(bank["delta"]) * float(np.median(np.diff(w)))
    low, high = w.min() + 3 * sigma, w.max() - 3 * sigma
    if low >= high:
        raise ValueError("Filter too short for an interior feature")
    center = float(rng.uniform(low, high))
    profile = np.exp(-0.5 * ((wave - center) / sigma) ** 2) * (labels == filt)
    profile *= float(target_peak_snr) / np.max(profile / err) * sign
    return profile, dict(
        filter=filt,
        center_um=center,
        width_um=sigma,
        sign=int(sign),
        peak_snr=float(target_peak_snr),
    )


def generate_case(bank, truth, index, seed=MASTER_SEED):
    """Apply each departure separately, retaining baseline noise except for t3."""
    if truth not in ("MZ", "MB"):
        raise ValueError("Only linked and background baselines")
    wave, err, labels = bank["wavelength"], bank["err"], bank["filter"]
    base = bank["mean"].copy() if truth == "MZ" else bank["continuum"].copy()
    means = {stage: base.copy() for stage in STAGES}
    metadata = {}
    for stage, stream, sign in [("stray", 302, 1), ("trough", 306, -1)]:
        rng = np.random.default_rng(np.random.SeedSequence([seed, int(index), stream]))
        feature, metadata[stage] = unlinked_feature(bank, rng, 4.0, sign)
        means[stage] += feature
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(index), 303]))
    filt = str(rng.choice(FILTERS))
    idx = np.flatnonzero(labels == filt)
    w = wave[idx]
    center = float(rng.uniform(w.min() + 0.3 * np.ptp(w), w.min() + 0.7 * np.ptp(w)))
    height = float(rng.choice([-1, 1]) * 3 * np.median(err[idx]))
    means["step"][idx[w >= center]] += height
    metadata["step"] = dict(filter=filt, center_um=center, height=height)
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(index), 305]))
    filt = str(rng.choice(FILTERS))
    side = str(rng.choice(["left", "right"]))
    sign = int(rng.choice([-1, 1]))
    idx = np.flatnonzero(labels == filt)
    affected = idx[:5] if side == "left" else idx[-5:][::-1]
    height = float(sign * 4 * np.median(err[idx]))
    means["edge"][affected] += height * np.exp(-np.arange(5) / 2.0)
    metadata["edge"] = dict(
        filter=filt,
        side=side,
        height=height,
        affected_cells=affected.tolist(),
        decay="exp(-j/2), j=0,...,4",
    )
    noise = paired_noise(err, index, seed)
    return {
        stage: dict(
            mean=means[stage], noise=noise[stage], flux=means[stage] + noise[stage]
        )
        for stage in STAGES
    }, metadata
