"""Design-variable updates for a single volume constraint.

OC is the optimality-criteria scheme in Andreassen et al. (2011), equation (3),
with η = 1/2 and a relative bisection tolerance of 1e-3, matching the
published 88-line educational code's stopping rule for the multiplier.

MMA builds Svanberg's separable convex approximation of the compliance
(Svanberg 1987) and enforces the volume constraint exactly by a 1-D dual
bisection. It is an independent implementation of the published idea, not a
port of Svanberg's reference FORTRAN.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def _box(xnew: np.ndarray, x: np.ndarray, move: float, xmin: float, xmax: float) -> np.ndarray:
    lower = np.maximum(xmin, x - move)
    upper = np.minimum(xmax, x + move)
    return np.minimum(upper, np.maximum(lower, xnew))


def optimality_criteria(
    x: np.ndarray,
    dc: np.ndarray,
    dv: np.ndarray,
    target_volume: float,
    *,
    move: float = 0.2,
    xmin: float = 0.0,
    xmax: float = 1.0,
    damping: float = 0.5,
    tol: float = 1e-3,
    physical=None,
) -> np.ndarray:
    """OC update.

    ``physical(x_candidate) -> x_phys`` is used when the volume constraint is
    written on filtered densities. When it is omitted, volume is ``sum(x)``.
    ``target_volume`` is the required sum of the densities that enter the
    constraint (not a fraction).
    """
    dv_safe = np.maximum(dv, 1e-12)
    # Compliance sensitivities are ≤ 0. Positive noise would make the sqrt NaN.
    merit = np.maximum(-dc, 0.0) / dv_safe
    l1, l2 = 0.0, 1e9
    xnew = x.copy()
    while (l2 - l1) / (l1 + l2 + 1e-30) > tol:
        lmid = 0.5 * (l1 + l2)
        scale = np.sqrt(merit / lmid) if damping == 0.5 else (merit / lmid) ** damping
        xnew = _box(x * scale, x, move, xmin, xmax)
        volume = float(np.sum(xnew if physical is None else physical(xnew)))
        if volume > target_volume:
            l1 = lmid
        else:
            l2 = lmid
    return xnew


@dataclass
class MMAState:
    xold1: np.ndarray | None = None
    xold2: np.ndarray | None = None
    low: np.ndarray | None = None
    upp: np.ndarray | None = None
    iteration: int = 0


def mma_update(
    x: np.ndarray,
    dc: np.ndarray,
    dv: np.ndarray,
    target_volume: float,
    state: MMAState,
    *,
    move: float = 0.2,
    xmin: float = 0.0,
    xmax: float = 1.0,
    asyinit: float = 0.5,
    asyincr: float = 1.2,
    asydecr: float = 0.7,
    physical=None,
) -> tuple[np.ndarray, MMAState]:
    """One MMA step on a separable compliance approximation.

    The volume constraint uses the exact (linear, or filtered-linear) sum,
    recovered by bisection on the multiplier. Asymptotes follow Svanberg's
    oscillation rule: tighten when the variable changes sign of slope, relax
    when the step keeps its direction.
    """
    span = xmax - xmin
    if state.low is None or state.iteration < 2 or state.xold1 is None:
        low = x - asyinit * span
        upp = x + asyinit * span
    else:
        assert state.xold2 is not None and state.low is not None and state.upp is not None
        sign = (x - state.xold1) * (state.xold1 - state.xold2)
        factor = np.where(sign < 0.0, asydecr, asyincr)
        low = x - factor * (state.xold1 - state.low)
        upp = x + factor * (state.upp - state.xold1)
    low = np.minimum(x - 0.01 * span, np.maximum(x - 10.0 * span, low))
    upp = np.maximum(x + 0.01 * span, np.minimum(x + 10.0 * span, upp))
    alpha = np.maximum(xmin, np.maximum(low + 0.1 * (x - low), x - move * span))
    beta = np.minimum(xmax, np.minimum(upp - 0.1 * (upp - x), x + move * span))
    alpha = np.minimum(alpha, x)
    beta = np.maximum(beta, x)

    pos = np.maximum(dc, 0.0)
    neg = np.maximum(-dc, 0.0)
    # Both asymptotes stay active while the gradient of the model matches dc.
    p = (upp - x) ** 2 * (1.001 * pos + 0.001 * neg) + 1e-6 * (upp - x)
    q = (x - low) ** 2 * (0.001 * pos + 1.001 * neg) + 1e-6 * (x - low)
    dv_safe = np.maximum(dv, 1e-12)

    def recover(lmid: float) -> np.ndarray:
        # Stationarity: p/(u-x)^2 - q/(x-l)^2 + λ dv = 0.
        # Newton, projected onto the move limits.
        xc = np.clip(x, alpha + 1e-12, beta - 1e-12)
        for _ in range(12):
            a = np.maximum(upp - xc, 1e-12)
            b = np.maximum(xc - low, 1e-12)
            h = p / (a * a) - q / (b * b) + lmid * dv_safe
            hp = 2.0 * p / (a**3) + 2.0 * q / (b**3)
            xc = np.clip(xc - h / np.maximum(hp, 1e-18), alpha, beta)
        return xc

    l1, l2 = 0.0, 1e9
    xnew = x.copy()
    for _ in range(60):
        if (l2 - l1) / (l1 + l2 + 1e-30) <= 1e-4:
            break
        lmid = 0.5 * (l1 + l2)
        xnew = recover(lmid)
        volume = float(np.sum(xnew if physical is None else physical(xnew)))
        if volume > target_volume:
            l1 = lmid
        else:
            l2 = lmid
    new_state = MMAState(xold1=x.copy(), xold2=None if state.xold1 is None else state.xold1.copy(), low=low, upp=upp, iteration=state.iteration + 1)
    return xnew, new_state
