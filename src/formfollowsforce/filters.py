"""Mesh-independent density and sensitivity filters.

The kernel is the linear hat used by Sigmund (1997) and Andreassen et al.
(2011): weight = max(0, rmin − distance), with distance in element widths.
Boundary normalization uses only the weights that fall inside the grid, so a
uniform field is unchanged.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage


def hat_kernel(rmin: float, ndim: int) -> np.ndarray:
    if rmin <= 0:
        raise ValueError("rmin must be positive")
    radius = int(np.ceil(rmin))
    axis = np.arange(-radius, radius + 1, dtype=float)
    grids = np.meshgrid(*([axis] * ndim), indexing="ij")
    dist = np.sqrt(sum(g * g for g in grids))
    kernel = np.maximum(0.0, rmin - dist)
    if kernel.sum() <= 0:
        raise ValueError("filter kernel is empty; increase rmin")
    return kernel


def _weights(shape: tuple[int, ...], kernel: np.ndarray) -> np.ndarray:
    ones = np.ones(shape, dtype=float)
    return ndimage.convolve(ones, kernel, mode="constant", cval=0.0)


class DensityFilter:
    """Linear density filter x ↦ Hx / Hs, plus the chain rule on sensitivities."""

    def __init__(self, shape: tuple[int, ...], rmin: float):
        self.kernel = hat_kernel(rmin, len(shape))
        self.hs = _weights(shape, self.kernel)
        self.rmin = float(rmin)

    def apply(self, x: np.ndarray) -> np.ndarray:
        num = ndimage.convolve(x, self.kernel, mode="constant", cval=0.0)
        return num / self.hs

    def chain(self, dc_phys: np.ndarray) -> np.ndarray:
        """Map ∂ψ/∂x_phys to ∂ψ/∂x for a symmetric kernel."""
        return ndimage.convolve(dc_phys / self.hs, self.kernel, mode="constant", cval=0.0)


def sensitivity_filter(x: np.ndarray, dc: np.ndarray, density_filter: DensityFilter, gamma: float = 1e-3) -> np.ndarray:
    """Sigmund sensitivity filter, equation (7) of Andreassen et al. (2011)."""
    weighted = ndimage.convolve(x * dc, density_filter.kernel, mode="constant", cval=0.0)
    return weighted / density_filter.hs / np.maximum(gamma, x)


def tanh_projection(x_tilde: np.ndarray, beta: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    """Threshold projection of Wang, Lazarov, and Sigmund (2011).

    ``eta`` is the threshold. Larger ``eta`` keeps less material (eroded).
    Returns the projected density and ∂x̄/∂x̃.
    """
    if not 0.0 < eta < 1.0:
        raise ValueError("eta must lie strictly between 0 and 1")
    if beta < 0:
        raise ValueError("beta must be non-negative")
    t_eta = np.tanh(beta * eta)
    t_one = np.tanh(beta * (1.0 - eta))
    den = t_eta + t_one
    t = np.tanh(beta * (x_tilde - eta))
    x_bar = (t_eta + t) / den
    dx = beta * (1.0 - t * t) / den
    return x_bar, dx


def heaviside_projection(x_tilde: np.ndarray, beta: float) -> tuple[np.ndarray, np.ndarray]:
    """Smooth Heaviside used by Andreassen et al. (2011), section 5.4.

    Returns the projected density and ∂x_bar/∂x_tilde.
    """
    if beta < 0:
        raise ValueError("beta must be non-negative")
    e = np.exp(-beta)
    x_bar = 1.0 - np.exp(-beta * x_tilde) + x_tilde * e
    dx = beta * np.exp(-beta * x_tilde) + e
    return x_bar, dx
