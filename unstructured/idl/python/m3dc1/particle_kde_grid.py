from __future__ import annotations

import numpy as np
from scipy.linalg import solve_triangular
from scipy.ndimage import gaussian_filter, map_coordinates


def particle_kde_grid(kernel, positions: np.ndarray, pitch_bounds=None):
    """Approximate a fitted 2D Gaussian KDE on a fine whitened grid.

    Use eight grid intervals per kernel standard deviation, linear marker
    deposition and interpolation, and a six-sigma Gaussian cutoff. Return
    None if the required grid exceeds four million cells, so callers can
    fall back to direct evaluation without excessive grid memory use.
    """
    spacing = 0.125
    chol = kernel.cho_cov
    origin = np.mean(kernel.dataset, axis=1, keepdims=True)
    samples = solve_triangular(chol, kernel.dataset - origin, lower=True)
    queries = [positions]
    if pitch_bounds is not None:
        for boundary in pitch_bounds:
            reflected = positions.copy()
            reflected[1] = 2.0 * boundary - positions[1]
            queries.append(reflected)
    queries = [solve_triangular(chol, q - origin, lower=True) for q in queries]
    # Only markers within six kernel widths of the query rectangle contribute.
    qmin = np.min([q.min(axis=1) for q in queries], axis=0)
    qmax = np.max([q.max(axis=1) for q in queries], axis=0)
    lower = np.maximum(samples.min(axis=1) - 6.0, qmin - 6.0) - spacing
    upper = np.minimum(samples.max(axis=1) + 6.0, qmax + 6.0) + spacing
    if np.any(upper <= lower):
        return np.zeros(positions.shape[1])
    shape_float = np.ceil((upper - lower) / spacing) + 1
    if np.prod(shape_float) > 4_000_000:
        return None
    shape = shape_float.astype(int)
    indices = (samples - lower[:, None]) / spacing
    keep = np.all((indices >= 0) & (indices < (shape - 1)[:, None]), axis=0)
    indices = indices[:, keep]
    base = np.floor(indices).astype(np.int64)
    fraction = indices - base
    weights = kernel.weights[keep]
    histogram = np.zeros(tuple(shape))
    for i in (0, 1):
        for j in (0, 1):
            mass = weights * (fraction[0] if i else 1 - fraction[0])
            mass = mass * (fraction[1] if j else 1 - fraction[1])
            flat = (base[0] + i) * shape[1] + base[1] + j
            histogram += np.bincount(
                flat, weights=mass, minlength=int(np.prod(shape)),
            ).reshape(tuple(shape))
    smooth = gaussian_filter(
        histogram, sigma=1 / spacing, mode="constant", truncate=6.0,
    )
    density = np.zeros(positions.shape[1])
    for query in queries:
        density += map_coordinates(
            smooth, (query - lower[:, None]) / spacing,
            order=1, mode="constant", cval=0.0, prefilter=False,
        )
    return density / (spacing**2 * np.prod(np.diag(chol)))
