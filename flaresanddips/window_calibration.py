## Calibrate the window search with simulated steady sources
from functools import lru_cache
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.stats import poisson


def estimate_rate(counts, exposure):
    """Fit the baseline rate, excluding unusually high bins in five passes."""
    exposure = np.asarray(exposure, dtype=float)
    counts = np.where(exposure > 0, counts, 0.0)
    total_exposure = exposure.sum()

    if total_exposure == 0:
        return np.zeros(counts.shape[:-1])

    rate = counts.sum(axis=-1) / total_exposure

    for _ in range(5):
        expected = rate[..., None] * exposure

        keep = (exposure > 0) & (counts <= expected + 3 * np.sqrt(expected) + 1)

        kept_counts = np.where(keep, counts, 0).sum(axis=-1)
        kept_exposure = (keep * exposure).sum(axis=-1)

        rate_copy = np.array(rate, copy=True)
        new_rate = np.divide(kept_counts, kept_exposure, out=rate_copy, where=kept_exposure > 0)

        valid = np.isfinite(new_rate) & (new_rate > 0)
        rate = np.where(valid, new_rate, rate)

    return rate


def minimum_window_p(counts, exposure, sizes):
    """Search every simulated curve across all sizes and both directions."""
    counts = np.atleast_2d(counts)
    exposure = np.asarray(exposure, dtype=float)

    rates = estimate_rate(counts, exposure)
    expected_bins = rates[:, None] * exposure
    best = np.ones(len(counts))

    for size in sizes:
        if size > counts.shape[1]:
            continue

        usable = sliding_window_view(exposure > 0, size).all(axis=-1)
        if not usable.any():
            continue

        observed = sliding_window_view(counts, size, axis=-1).sum(axis=-1)
        expected = sliding_window_view(expected_bins, size, axis=-1).sum(axis=-1)
        observed = observed[:, usable]
        expected = expected[:, usable]

        dip = poisson.cdf(observed, expected)
        flare = poisson.sf(observed - 1, expected)
        probabilities = np.where(expected > 0, np.minimum(dip, flare), 1.0)
        best = np.minimum(best, probabilities.min(axis=-1))

    return best


@lru_cache(maxsize=64)
def simulate_minimum_p(total, exposure, sizes, simulations, seed):
    """Distribute a fixed photon total according to usable exposure."""
    exposure = np.asarray(exposure, dtype=float)
    good = exposure > 0
    if total == 0 or not good.any():
        return np.ones(simulations)

    probabilities = exposure[good] / exposure[good].sum()
    rng = np.random.default_rng(seed)
    results = []

    # Process small batches to limit memory use.
    for start in range(0, simulations, 128):
        batch_size = min(128, simulations - start)
        fake = np.zeros((batch_size, len(exposure)))
        fake[:, good] = rng.multinomial(total, probabilities, size=batch_size)
        results.append(minimum_window_p(fake, exposure, sizes))

    return np.concatenate(results)


def simulated_probabilities(counts, exposure, windows, sizes=(1, 2, 5, 10), simulations=4999, seed=12345):
    """Compare the observed windows with complete simulated searches."""
    if not windows:
        return []
    if simulations < 1:
        raise ValueError("Use at least one simulation.")

    counts = np.asarray(counts, dtype=float)
    exposure = np.asarray(exposure, dtype=float)
    if counts.ndim != 1 or exposure.shape != counts.shape:
        raise ValueError("Counts and exposure must be matching one-dimensional arrays.")
    if not np.isfinite(exposure).all() or (exposure < 0).any():
        raise ValueError("Exposure must be finite and non-negative.")

    good_counts = counts[exposure > 0]
    finite = np.isfinite(good_counts).all()
    negative = (good_counts < 0).any()
    whole_counts = (good_counts == np.round(good_counts)).all()

    if not finite or negative or not whole_counts:
        raise ValueError("The simulations require non-negative integer photon counts.")

    sizes = tuple(sizes)
    if not sizes:
        raise ValueError("Window sizes must be positive integers.")

    checked_sizes = []
    for size in sizes:
        if size < 1 or int(size) != size:
            raise ValueError("Window sizes must be positive integers.")
        checked_sizes.append(int(size))
    sizes = tuple(checked_sizes)

    total = int(round(good_counts.sum()))

    null_p = simulate_minimum_p(total, tuple(exposure), sizes, simulations, seed)

    results = []
    for kind, start, end, p_local, p_windows in windows:
        limit = p_local * (1 + 1e-12)
        as_extreme = np.count_nonzero(null_p <= limit)

        # Include ties and use +1 so the estimated probability is never zero.
        probability = (as_extreme + 1) / (simulations + 1)
        results.append(probability)

    return results


