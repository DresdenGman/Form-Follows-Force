"""Thin-plate bending (Kirchhoff) for the folded steel panels of the steel chair.

Two solvers, used against each other:

``navier_patch``
    The classical double-series solution for a simply supported rectangular plate
    under a uniform pressure on a centred-anywhere rectangular patch (Timoshenko &
    Woinowsky-Krieger, *Theory of Plates and Shells*, 2nd ed., section 30).

``plate_fd``
    A finite-difference solution of D * lap(lap(w)) = q on a rectangle with all four
    edges either simply supported or clamped, plus optional *line supports* (rows of
    nodes held at w = 0, for a rib under the plate). The 13-point biharmonic stencil
    is assembled from 1-D operators; a ghost node outside an edge mirrors the node
    inside it, with the sign flipped for a simply supported edge (w = 0, w'' = 0) and
    kept for a clamped one (w = 0, w' = 0). Real flanges lie in between, so a check
    should take the worse of the two. A line
    support may be one-sided (``contact=True``): a rib under a plate can push it up
    but cannot hold it down, so nodes whose reaction would pull the plate down are
    released and the system is solved again until the contact set is stable.

Small deflections, linear elastic, no membrane action: for a plate that deflects
more than about its own thickness this overestimates the bending stress, which is
the conservative side for a strength check. Units: mm, N, MPa.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

E_STEEL = 210000.0
NU_STEEL = 0.3


def flexural_rigidity(t, E=E_STEEL, nu=NU_STEEL):
    return E * t**3 / (12 * (1 - nu**2))


def navier_patch(a, b, t, force, xc, yc, u, v, x, y, E=E_STEEL, nu=NU_STEEL, terms=301):
    """Deflection and bending moments at (x, y) of a simply supported a x b plate
    (0 <= x <= a, 0 <= y <= b) under ``force`` spread uniformly over a u x v patch
    centred at (xc, yc). Returns w (mm), mx, my (N mm / mm) and the largest
    principal surface stress from mx, my and mxy (MPa)."""
    D = flexural_rigidity(t, E, nu)
    q = force / (u * v)
    m = np.arange(1, terms + 1)[:, None].astype(float)
    n = np.arange(1, terms + 1)[None, :].astype(float)
    am, bn = m * np.pi / a, n * np.pi / b
    qmn = (16 * q / (np.pi**2 * m * n) * np.sin(am * xc) * np.sin(bn * yc)
           * np.sin(am * u / 2) * np.sin(bn * v / 2))
    wmn = qmn / (D * (am**2 + bn**2) ** 2)
    s = np.sin(am * x) * np.sin(bn * y)
    c = np.cos(am * x) * np.cos(bn * y)
    w = float((wmn * s).sum())
    mx = float((D * wmn * (am**2 + nu * bn**2) * s).sum())
    my = float((D * wmn * (bn**2 + nu * am**2) * s).sum())
    mxy = float((-D * (1 - nu) * wmn * am * bn * c).sum())
    return {"w": w, "mx": mx, "my": my, "mxy": mxy, "stress": _principal_surface(mx, my, mxy, t)}


def _principal_surface(mx, my, mxy, t):
    sx, sy, txy = 6 * mx / t**2, 6 * my / t**2, 6 * mxy / t**2
    r = np.hypot((sx - sy) / 2, txy)
    return np.maximum(np.abs((sx + sy) / 2 + r), np.abs((sx + sy) / 2 - r))


def von_mises(sx, sy, txy):
    return np.sqrt(sx**2 - sx * sy + sy**2 + 3 * txy**2)


def patch_load(a, b, nx, ny, force, shape, centre, size, sub=6):
    """Nodal forces (ny + 1, nx + 1) for ``force`` spread uniformly over a patch, by
    the fraction of each node's tributary cell covered (``sub`` x ``sub`` samples).
    shape: "rect" (size = (u, v)) or "disc" (size = diameter)."""
    hx, hy = a / nx, b / ny
    xs = np.arange(nx + 1) * hx
    ys = np.arange(ny + 1) * hy
    o = (np.arange(sub) + 0.5) / sub - 0.5
    X = xs[None, :, None, None] + o[None, None, None, :] * hx
    Y = ys[:, None, None, None] + o[None, None, :, None] * hy
    if shape == "rect":
        inside = (np.abs(X - centre[0]) <= size[0] / 2) & (np.abs(Y - centre[1]) <= size[1] / 2)
        area = size[0] * size[1]
    elif shape == "disc":
        inside = (X - centre[0]) ** 2 + (Y - centre[1]) ** 2 <= (size / 2) ** 2
        area = np.pi * size**2 / 4
    else:
        raise ValueError(shape)
    inside = inside & (X >= 0) & (X <= a) & (Y >= 0) & (Y <= b)
    frac = inside.mean(axis=(2, 3))
    covered = frac.sum() * hx * hy
    if covered <= 0:
        raise ValueError("patch does not touch the plate")
    # Uniform pressure force / area; scaled so the applied total is exactly `force` even
    # where the sampled area differs slightly from the nominal one.
    return frac * hx * hy * (force / area) * (area / covered)


def plate_fd(a, b, t, nx, ny, load, line_rows=(), contact=True, rocker=None, edges="simple", E=E_STEEL, nu=NU_STEEL,
             max_iter=200):
    """Rectangular a x b plate (x along a, nx intervals; y along b, ny intervals), its four
    edges ``edges`` = "simple" (simply supported) or "clamped",
    under nodal forces ``load`` (shape (ny + 1, nx + 1), positive in +w, i.e. downward
    for a seat). ``line_rows``: grid rows j (0 < j < ny) held at w = 0 along the
    full length (a rib under the plate, from edge to edge). With ``contact`` a row
    node is released wherever its support would have to pull the plate (rib reaction
    in the +w direction).

    ``rocker``: {row: lever_mm} for every row in ``line_rows``. The rows then belong to
    one rigid rib that may roll about an axis parallel to them (a rib held by one bolt at
    each end, no friction): a node of row j sits at w = lever_j * theta, and theta is
    found from the rib's moment balance, sum(reaction * lever) = 0. Without it every
    row is fixed at w = 0.

    Returns w, mx, my, mxy on the full grid, the surface stresses, the reactions on
    the line supports (N per node, positive = pushing against +w, i.e. carrying load)
    and the total reaction on the four edges."""
    hx, hy = a / nx, b / ny
    D = flexural_rigidity(t, E, nu)
    mi, mj = nx - 1, ny - 1  # interior nodes
    ex = np.ones(mi)
    ey = np.ones(mj)
    mirror = {"simple": -1.0, "clamped": 1.0}[edges]  # ghost node = mirror * the node inside the edge
    Lx = sparse.diags([ex[:-1], -2 * ex, ex[:-1]], [-1, 0, 1]) / hx**2
    Ly = sparse.diags([ey[:-1], -2 * ey, ey[:-1]], [-1, 0, 1]) / hy**2

    def fourth(n, h):
        e = np.ones(n)
        m = sparse.diags([e[:-2], -4 * e[:-1], 6 * e, -4 * e[:-1], e[:-2]], [-2, -1, 0, 1, 2]).tolil()
        m[0, 0] += mirror
        m[n - 1, n - 1] += mirror
        return m.tocsr() / h**4

    K = D * (sparse.kron(sparse.identity(mj), fourth(mi, hx)) + 2 * sparse.kron(Ly, Lx)
             + sparse.kron(fourth(mj, hy), sparse.identity(mi)))
    K = K.tocsr()  # stiffness per node force: K w = f, with f = nodal force / (hx hy)
    f = (np.asarray(load, float)[1:-1, 1:-1] / (hx * hy)).ravel()
    idx = lambda i, j: j * mi + i  # noqa: E731  (i: 0..mi-1 interior x, j: 0..mj-1 interior y)
    support = np.zeros(mi * mj, bool)
    for jr in line_rows:
        if not 0 < jr < ny:
            raise ValueError("line support row must be interior")
        support[[idx(i, jr - 1) for i in range(mi)]] = True
    lever = np.zeros(mi * mj)
    if rocker is not None:
        if set(rocker) != set(line_rows):
            raise ValueError("rocker must give a lever for every line row")
        for jr, e in rocker.items():
            lever[[idx(i, jr - 1) for i in range(mi)]] = e
    active = support.copy()
    theta = 0.0
    tol = 1e-9 * max(1.0, np.abs(load).sum())
    from scipy.sparse.linalg import splu

    for _ in range(max_iter):
        free = ~active
        lu = splu(K[free][:, free].tocsc())
        u0 = lu.solve(f[free])
        w0 = np.zeros(mi * mj)
        w0[free] = u0
        r0 = -(K @ w0 - f) * hx * hy  # reaction the supports supply against +w (carries load)
        theta = 0.0
        if rocker is not None and active.any():
            g = np.where(active, lever, 0.0)
            w1 = g.copy()
            w1[free] = lu.solve(-(K[free][:, active] @ g[active]))
            r1 = -(K @ w1) * hx * hy
            m0, m1 = float((r0 * lever)[active].sum()), float((r1 * lever)[active].sum())
            theta = -m0 / m1 if m1 != 0.0 else 0.0
            w = w0 + theta * w1
            reaction = r0 + theta * r1
        else:
            w, reaction = w0, r0
        if not contact:
            break
        release = active & (reaction < -tol)  # the support would have to pull the plate
        restore = support & ~active & (w > lever * theta + 1e-12)  # the plate has passed through the rib
        if not release.any() and not restore.any():
            break
        if release.any():  # release the worst first; a rocking rib redistributes after each change
            active = active & ~release if rocker is None else active & ~(reaction <= reaction[release].min() * 0.5)
        active |= restore
    else:
        raise RuntimeError("contact iteration did not converge")
    W = np.zeros((ny + 1, nx + 1))
    W[1:-1, 1:-1] = w.reshape(mj, mi)
    # Second derivatives, with the same mirrored ghosts as the stiffness.
    Wp = np.pad(W, 1)
    Wp[:, 0], Wp[:, -1] = mirror * Wp[:, 2], mirror * Wp[:, -3]
    Wp[0, :], Wp[-1, :] = mirror * Wp[2, :], mirror * Wp[-3, :]
    wxx = (Wp[1:-1, 2:] - 2 * Wp[1:-1, 1:-1] + Wp[1:-1, :-2]) / hx**2
    wyy = (Wp[2:, 1:-1] - 2 * Wp[1:-1, 1:-1] + Wp[:-2, 1:-1]) / hy**2
    wxy = (Wp[2:, 2:] - Wp[2:, :-2] - Wp[:-2, 2:] + Wp[:-2, :-2]) / (4 * hx * hy)
    mx = -D * (wxx + nu * wyy)
    my = -D * (wyy + nu * wxx)
    mxy = -D * (1 - nu) * wxy
    reactions = {}
    for jr in line_rows:
        reactions[jr] = np.array([reaction[idx(i, jr - 1)] if active[idx(i, jr - 1)] else 0.0 for i in range(mi)])
    line_total = float(sum(v.sum() for v in reactions.values()))
    total = float(np.asarray(load).sum())
    # Bottom surface (the side away from the load) in tension under sagging moments.
    s = 6.0 / t**2
    return {
        "w": W, "mx": mx, "my": my, "mxy": mxy,
        "stress_x": s * mx, "stress_y": s * my, "stress_xy": s * mxy,
        "von_mises": von_mises(s * mx, s * my, s * mxy),
        "line_reactions": reactions, "line_total_n": line_total, "edge_total_n": total - line_total,
        "contact_nodes": {jr: int(active[[idx(i, jr - 1) for i in range(mi)]].sum()) for jr in line_rows},
        "rib_roll_rad": theta, "D": D, "hx": hx, "hy": hy,
    }
