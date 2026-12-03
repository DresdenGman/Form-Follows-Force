"""Boundary conditions for the benchmark and the three design studies.

Array layout
------------
2-D densities are shaped ``(nely, nelx)`` with ``y`` up and ``x`` to the right.
Node ``(ix, iy)`` has index ``ix * (nely + 1) + iy`` and dofs ``(ux, uy)``.

3-D densities are shaped ``(nelx, nely, nelz)`` with ``z`` up.
Node index is ``ix*(nely+1)*(nelz+1) + iy*(nelz+1) + iz``, dofs ``(ux, uy, uz)``.

``volfrac`` elsewhere is the fraction of *designable* cells. Masks returned
here are boolean arrays on the element grid.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from formfollowsforce.fem2d import ndof as ndof2
from formfollowsforce.fem3d import ndof as ndof3


def _fraction_bounds(n: int, a: float, b: float) -> tuple[int, int]:
    i0 = int(np.clip(round(a * n), 0, n - 1))
    i1 = int(np.clip(round(b * n), i0 + 1, n))
    return i0, i1


@dataclass
class LinearProblem:
    forces: np.ndarray
    fixed: np.ndarray
    passive_solid: np.ndarray | None = None
    passive_void: np.ndarray | None = None
    nelx: int = 0
    nely: int = 0
    nelz: int | None = None
    name: str = ""
    load_names: tuple[str, ...] = ()


def _empty_forces(n: int, nload: int) -> np.ndarray:
    if nload == 1:
        return np.zeros(n)
    return np.zeros((n, nload))


def mbb_beam(nelx: int = 60, nely: int = 20) -> LinearProblem:
    """Half MBB beam: symmetry plane on the left, roller at the bottom right.

    The downward unit load is applied at the top of the symmetry plane. This is
    the setting of Andreassen et al. (2011), Figure 1 and Figure 3.
    """
    n = ndof2(nelx, nely)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    for iy in range(nely + 1):
        fixed[2 * iy] = True  # ux on x = 0
    corner = nelx * (nely + 1)  # bottom-right node, iy = 0
    fixed[2 * corner + 1] = True
    forces[2 * nely + 1] = -1.0  # uy of the top-left node
    return LinearProblem(forces, fixed, nelx=nelx, nely=nely, name="mbb", load_names=("midspan",))


def cantilever(nelx: int = 60, nely: int = 30, load: float = -1.0) -> LinearProblem:
    """Short cantilever, fully fixed at the left wall, tip load at mid-height."""
    n = ndof2(nelx, nely)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    for iy in range(nely + 1):
        fixed[2 * iy] = True
        fixed[2 * iy + 1] = True
    tip = nelx * (nely + 1) + nely // 2
    forces[2 * tip + 1] = load
    return LinearProblem(forces, fixed, nelx=nelx, nely=nely, name="cantilever", load_names=("tip",))


def _nodes_2d(nelx: int, nely: int, ix0: int, ix1: int, iy0: int, iy1: int) -> list[int]:
    ids = []
    for ix in range(ix0, ix1 + 1):
        for iy in range(iy0, iy1 + 1):
            ids.append(ix * (nely + 1) + iy)
    return ids


def chair_profile(nelx: int = 64, nely: int = 84) -> LinearProblem:
    """Side elevation of a chair.

    x = 0 is the back, x = nelx is the front, y is up. A seating void and an
    under-seat void are passive. Two floor patches are fixed. Load case 1 is a
    person sitting; load case 2 is the same person leaning on the backrest.
    """
    solid = np.zeros((nely, nelx), dtype=bool)
    void = np.zeros((nely, nelx), dtype=bool)
    # Contact shoes, one element thick, so the support patch cannot disappear.
    bx0, bx1 = _fraction_bounds(nelx, 0.04, 0.16)
    fx0, fx1 = _fraction_bounds(nelx, 0.78, 0.92)
    solid[0:2, bx0:bx1] = True
    solid[0:2, fx0:fx1] = True
    # Room for the sitter, above the seat and in front of the back post.
    void[_fraction_bounds(nely, 0.46, 0.96)[0] : _fraction_bounds(nely, 0.46, 0.96)[1],
         _fraction_bounds(nelx, 0.22, 0.98)[0] : _fraction_bounds(nelx, 0.22, 0.98)[1]] = True
    # Open space between the legs.
    void[_fraction_bounds(nely, 0.04, 0.34)[0] : _fraction_bounds(nely, 0.04, 0.34)[1],
         _fraction_bounds(nelx, 0.20, 0.74)[0] : _fraction_bounds(nelx, 0.20, 0.74)[1]] = True
    # Load pads stay solid, so a binary threshold cannot leave a force sitting on void.
    sy0, sy1 = _fraction_bounds(nely, 0.36, 0.43)
    sx0, sx1 = _fraction_bounds(nelx, 0.18, 0.90)
    solid[sy0:sy1, sx0:sx1] = True
    px0, px1 = _fraction_bounds(nelx, 0.10, 0.16)
    py0, py1 = _fraction_bounds(nely, 0.43, 0.94)
    solid[py0:py1, px0:px1] = True
    void[solid] = False

    n = ndof2(nelx, nely)
    fixed = np.zeros(n, dtype=bool)
    for nid in _nodes_2d(nelx, nely, bx0, bx1 - 1, 0, 0):
        fixed[2 * nid] = True
        fixed[2 * nid + 1] = True
    for nid in _nodes_2d(nelx, nely, fx0, fx1 - 1, 0, 0):
        fixed[2 * nid] = True
        fixed[2 * nid + 1] = True

    return _chair_profile_forces(nelx, nely, solid, void, fixed, sy1, sx0, sx1, px1, py0, py1)


def _chair_profile_forces(nelx, nely, solid, void, fixed, seat_y, sx0, sx1, back_x, by0, by1) -> LinearProblem:
    n = ndof2(nelx, nely)
    forces = np.zeros((n, 2))
    seat_nodes = _nodes_2d(nelx, nely, sx0, sx1 - 1, seat_y, seat_y)
    share = -1.0 / len(seat_nodes)
    for nid in seat_nodes:
        forces[2 * nid + 1, 0] += share
        forces[2 * nid + 1, 1] += share
    back_nodes = _nodes_2d(nelx, nely, back_x, back_x, by0, by1 - 1)
    share_b = -0.45 / len(back_nodes)  # push toward the back (−x)
    for nid in back_nodes:
        forces[2 * nid, 1] += share_b
    return LinearProblem(
        forces, fixed, solid, void, nelx=nelx, nely=nely,
        name="chair_profile",
        load_names=("sit", "sit_and_lean"),
    )


def _nodes_3d(nelx, nely, nelz, ix0, ix1, iy0, iy1, iz0, iz1) -> list[int]:
    ny, nz = nely + 1, nelz + 1
    ids = []
    for ix in range(ix0, ix1 + 1):
        for iy in range(iy0, iy1 + 1):
            for iz in range(iz0, iz1 + 1):
                ids.append(ix * ny * nz + iy * nz + iz)
    return ids


def chair_bone(nelx: int = 36, nely: int = 24, nelz: int = 48, *, backrest_pad: bool = False) -> LinearProblem:
    """Full chair domain. x is depth (0 = back), y width, z up.

    The only forced solid, besides four one-element shoes, is a single-element
    seating surface. The backrest is designable. A robust projection, not a
    thick pad, is what keeps the load path from disappearing at threshold.

    ``backrest_pad=True`` (round 4) adds a one-element-thick passive panel
    under the lean load, the backrest counterpart of the seating surface, so
    every loaded node of the lean case sits on material. Rounds 1-3 ran
    without it.
    """
    solid = np.zeros((nelx, nely, nelz), dtype=bool)
    void = np.zeros((nelx, nely, nelz), dtype=bool)
    for x0, x1 in (_fraction_bounds(nelx, 0.04, 0.16), _fraction_bounds(nelx, 0.80, 0.94)):
        for y0, y1 in (_fraction_bounds(nely, 0.06, 0.22), _fraction_bounds(nely, 0.78, 0.94)):
            solid[x0:x1, y0:y1, 0:1] = True
    seat_k = int(round(0.50 * nelz))
    seat_k = min(max(seat_k, 1), nelz - 2)
    sx0, sx1 = _fraction_bounds(nelx, 0.10, 0.92)
    sy0, sy1 = _fraction_bounds(nely, 0.10, 0.90)
    solid[sx0:sx1, sy0:sy1, seat_k : seat_k + 1] = True
    # Sitter, above the seat and in front of a narrow back post.
    void[
        slice(*_fraction_bounds(nelx, 0.16, 0.96)),
        slice(*_fraction_bounds(nely, 0.08, 0.92)),
        slice(seat_k + 1, nelz),
    ] = True
    # Open the space under the seat so the legs cannot fuse into a plinth.
    void[
        slice(*_fraction_bounds(nelx, 0.22, 0.74)),
        slice(*_fraction_bounds(nely, 0.28, 0.72)),
        slice(1, seat_k),
    ] = True
    void[solid] = False

    n = ndof3(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    for x0, x1 in (_fraction_bounds(nelx, 0.04, 0.20), _fraction_bounds(nelx, 0.76, 0.94)):
        for y0, y1 in (_fraction_bounds(nely, 0.04, 0.28), _fraction_bounds(nely, 0.72, 0.96)):
            for nid in _nodes_3d(nelx, nely, nelz, x0, x1 - 1, y0, y1 - 1, 0, 0):
                fixed[3 * nid : 3 * nid + 3] = True

    forces = np.zeros((n, 2))
    seat = _nodes_3d(nelx, nely, nelz, sx0, sx1 - 1, sy0, sy1 - 1, seat_k + 1, seat_k + 1)
    share = -1.0 / len(seat)
    for nid in seat:
        forces[3 * nid + 2, 0] += share
        forces[3 * nid + 2, 1] += share
    # Lean on the designable back post, just behind the sitter void.
    back_i = _fraction_bounds(nelx, 0.10, 0.16)[0]
    bz0, bz1 = seat_k + 2, _fraction_bounds(nelz, 0.62, 0.94)[1]
    by0, by1 = _fraction_bounds(nely, 0.28, 0.72)
    back = _nodes_3d(nelx, nely, nelz, back_i, back_i, by0, by1 - 1, bz0, max(bz0, bz1 - 1))
    if backrest_pad:
        # Elements on the sitter's side of the loaded node plane, covering every loaded node.
        solid[back_i : back_i + 1, by0 : by1 - 1, bz0 : max(bz0, bz1 - 1)] = True
        void[solid] = False
    share_b = -0.35 / max(len(back), 1)
    for nid in back:
        forces[3 * nid + 0, 1] += share_b
    return LinearProblem(
        forces, fixed, solid, void, nelx=nelx, nely=nely, nelz=nelz,
        name="chair_bone", load_names=("sit", "sit_and_lean"),
    )


def lamp_stand(nelx: int = 14, nely: int = 14, nelz: int = 30) -> LinearProblem:
    """Tapered column. Base fixed. Load case 1 is shade weight; case 2 adds a bump."""
    void = np.zeros((nelx, nely, nelz), dtype=bool)
    solid = np.zeros_like(void)
    for ix in range(nelx):
        for iy in range(nely):
            for iz in range(nelz):
                dx = (ix + 0.5) / nelx - 0.5
                dy = (iy + 0.5) / nely - 0.5
                zf = (iz + 0.5) / nelz
                radius = 0.46 - 0.20 * zf
                if dx * dx + dy * dy > radius * radius:
                    void[ix, iy, iz] = True
    solid[:, :, 0:2] = True
    solid[void] = False
    # Mounting puck at the top, inside the taper.
    cx0, cx1 = _fraction_bounds(nelx, 0.35, 0.65)
    cy0, cy1 = _fraction_bounds(nely, 0.35, 0.65)
    solid[cx0:cx1, cy0:cy1, nelz - 2 : nelz] = True
    void[solid] = False

    n = ndof3(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    for nid in _nodes_3d(nelx, nely, nelz, 0, nelx, 0, nely, 0, 0):
        # Only fix nodes that belong to a non-void element touching the floor.
        # Fixing the whole square base, including the void corners, over-constrains
        # nothing mechanical (those nodes only touch void) but is harmless.
        fixed[3 * nid : 3 * nid + 3] = True
    # Restrict fixation to the disk of the base by unfixing nodes far from center.
    ny, nz = nely + 1, nelz + 1
    for ix in range(nelx + 1):
        for iy in range(nely + 1):
            dx = ix / nelx - 0.5
            dy = iy / nely - 0.5
            if dx * dx + dy * dy > 0.46**2:
                nid = ix * ny * nz + iy * nz + 0
                fixed[3 * nid : 3 * nid + 3] = False

    forces = np.zeros((n, 2))
    top = _nodes_3d(nelx, nely, nelz, cx0, cx1 - 1, cy0, cy1 - 1, nelz, nelz)
    share = -1.0 / len(top)
    for nid in top:
        forces[3 * nid + 2, 0] += share
        forces[3 * nid + 2, 1] += share
        forces[3 * nid + 0, 1] += 0.30 / len(top)
    return LinearProblem(
        forces, fixed, solid, void, nelx=nelx, nely=nely, nelz=nelz,
        name="lamp_stand", load_names=("weight", "weight_and_bump"),
    )


def bridge(nelx: int = 80, nely: int = 16, nelz: int = 24) -> LinearProblem:
    """Pedestrian-bridge scale model.

    One passive element layer is the deck. Bearings are two elements tall at
    each abutment. Three load cases, each of total vertical force 1: a uniform
    crowd, a crowd on one half of the span, and a patch at midspan. The left
    abutment is fixed. The right abutment is a roller (vertical and transverse
    displacement fixed, spanwise displacement free).
    """
    solid = np.zeros((nelx, nely, nelz), dtype=bool)
    solid[:, :, nelz - 1] = True
    bearing = max(2, nelx // 40)
    solid[:bearing, :, :2] = True
    solid[-bearing:, :, :2] = True
    n = ndof3(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    ny, nz = nely + 1, nelz + 1
    for iy in range(nely + 1):
        for ix in range(0, bearing):
            nid = ix * ny * nz + iy * nz + 0
            fixed[3 * nid : 3 * nid + 3] = True
        for ix in range(nelx - bearing + 1, nelx + 1):
            nid = ix * ny * nz + iy * nz + 0
            fixed[3 * nid + 1] = True  # transverse
            fixed[3 * nid + 2] = True  # vertical
    forces = np.zeros((n, 3))
    deck = _nodes_3d(nelx, nely, nelz, 0, nelx, 0, nely, nelz, nelz)
    share = -1.0 / len(deck)
    for nid in deck:
        forces[3 * nid + 2, 0] += share
    half = _nodes_3d(nelx, nely, nelz, 0, nelx // 2, 0, nely, nelz, nelz)
    share_h = -1.0 / len(half)
    for nid in half:
        forces[3 * nid + 2, 1] += share_h
    mx0, mx1 = nelx // 2 - 1, nelx // 2 + 1
    my0, my1 = nely // 2 - 1, nely // 2 + 1
    mid = _nodes_3d(nelx, nely, nelz, mx0, mx1, my0, my1, nelz, nelz)
    share_m = -1.0 / len(mid)
    for nid in mid:
        forces[3 * nid + 2, 2] += share_m
    return LinearProblem(
        forces, fixed, solid, None, nelx=nelx, nely=nely, nelz=nelz,
        name="bridge",
        load_names=("uniform_deck", "half_span", "midspan_patch"),
    )


def match_solid_count(field: np.ndarray, target: int, protected: np.ndarray | None = None) -> tuple[np.ndarray, int]:
    """Return a 0/1 field whose solid count equals ``target`` when that is possible.

    Protected cells stay solid. Extra material is removed from unprotected cells
    farthest from the domain center. If the protected set already exceeds the
    target, the field is unchanged and the returned delta is nonzero.
    """
    out = (np.asarray(field) >= 0.5).astype(float)
    keep = np.zeros(out.shape, dtype=bool) if protected is None else np.asarray(protected, dtype=bool)
    out[keep] = 1.0
    current = int(out.sum())
    if current == target:
        return out, 0
    if current < target:
        return out, target - current
    # Peel only buried voxels (at least four solid face-neighbors). Thin members
    # stay connected. If the overshoot cannot be peeled, the delta is reported
    # and the field is left connected. One voxel per step, the buried one
    # farthest from the domain center (first in C order on a tie).
    min_neighbors = 3 if out.ndim == 2 else 4
    shape = out.shape
    center = (np.array(shape, dtype=float) - 1.0) / 2.0
    grids = np.meshgrid(*[np.arange(n, dtype=float) for n in shape], indexing="ij")
    dist = np.sqrt(sum((g - c) ** 2 for g, c in zip(grids, center)))

    def neighbor_count(solid: np.ndarray) -> np.ndarray:
        padded = np.pad(solid.astype(np.int8), 1)
        count = np.zeros(shape, dtype=np.int8)
        core = tuple(slice(1, -1) for _ in shape)
        for axis in range(out.ndim):
            for step in (1, -1):
                count += np.roll(padded, step, axis=axis)[core]
        return count

    guard = 0
    while current > target and guard < current:
        guard += 1
        solid = out > 0.5
        buried = solid & ~keep & (neighbor_count(solid) >= min_neighbors)
        if not buried.any():
            break
        flat = np.where(buried.ravel(), dist.ravel(), -np.inf)
        kill = int(np.argmax(flat))
        out.ravel()[kill] = 0.0
        current -= 1
    return out, current - target


def grow_to_solid_count(
    field: np.ndarray,
    target: int,
    allowed: np.ndarray,
    protected: np.ndarray | None = None,
) -> tuple[np.ndarray, int, int]:
    """Thicken a 0/1 layout by whole face-neighbor layers inside ``allowed``, then trim to ``target``.

    Every member of the layout grows by the same layer, so a conventional
    frame stays a conventional frame, only thicker. The overshoot of the last
    layer is removed with :func:`match_solid_count`. Returns the field, the
    remaining delta (0 when matched), and the number of layers added.
    """
    from scipy import ndimage

    out = (np.asarray(field) >= 0.5)
    allowed = np.asarray(allowed, dtype=bool)
    struct = ndimage.generate_binary_structure(out.ndim, 1)
    layers = 0
    while int(out.sum()) < target:
        grown = ndimage.binary_dilation(out, structure=struct) & allowed
        grown |= out
        if int(grown.sum()) == int(out.sum()):
            break
        out = grown
        layers += 1
    matched, delta = match_solid_count(out.astype(float), target, protected)
    return matched, delta, layers


def conventional_chair_profile(nelx: int, nely: int, target_solid: int, reference: LinearProblem) -> np.ndarray:
    """A rectangular side frame with about ``target_solid`` solid elements.

    Back leg, front leg, seat rail, back post. Thickness grows until the solid
    count reaches the target, so the comparison is at matched mass.
    """
    field = np.zeros((nely, nelx), dtype=float)
    bx0, bx1 = _fraction_bounds(nelx, 0.04, 0.16)
    fx0, fx1 = _fraction_bounds(nelx, 0.78, 0.92)
    seat0, seat1 = _fraction_bounds(nely, 0.38, 0.45)
    for thickness in range(1, max(nelx, nely)):
        field[:] = 0.0
        field[:, bx0 : min(nelx, bx0 + thickness)] = 1.0
        field[:, max(0, fx1 - thickness) : fx1] = 1.0
        field[seat0:seat1, bx0:fx1] = 1.0
        field[seat1:, bx0 : min(nelx, bx0 + thickness)] = 1.0
        if reference.passive_void is not None:
            field[reference.passive_void] = 0.0
        if reference.passive_solid is not None:
            field[reference.passive_solid] = 1.0
        if int(field.sum()) >= target_solid:
            break
    return field


def warren_truss(nelx: int, nely: int, nelz: int, deck: np.ndarray, target_solid: int) -> tuple[np.ndarray, dict]:
    """Two Warren side trusses under ``deck``, trimmed to ``target_solid`` cells.

    The deck is protected. Diagonals alternate in each bay. Thickness grows
    until the solid count reaches the target; ``match_solid_count`` then
    removes or reports the remaining difference.
    """
    best = None
    best_count = -1
    bays = 8
    for thickness in range(1, max(2, nely // 2)):
        field = np.zeros((nelx, nely, nelz), dtype=float)
        field[deck] = 1.0
        y_slices = (slice(0, thickness), slice(nely - thickness, nely))
        for ys in y_slices:
            field[:, ys, 0:thickness] = 1.0  # bottom chord
            for b in range(bays):
                x0 = int(round(b * (nelx - 1) / bays))
                x1 = int(round((b + 1) * (nelx - 1) / bays))
                span = max(1, x1 - x0)
                for step in range(span + 1):
                    x = min(nelx - 1, x0 + step)
                    frac = step / span
                    if b % 2 == 0:
                        z = int(round((1.0 - frac) * (nelz - 1)))
                    else:
                        z = int(round(frac * (nelz - 1)))
                    z0 = max(0, z - thickness + 1)
                    field[x : x + 1, ys, z0 : z + 1] = 1.0
        field[deck] = 1.0
        count = int(field.sum())
        best, best_count = field, count
        if count >= target_solid:
            break
    matched, delta = match_solid_count(best, target_solid, protected=deck)
    info = {
        "requested_solid_elements": int(target_solid),
        "baseline_solid_elements": int(matched.sum()),
        "delta_elements": int(delta),
        "matched": int(delta) == 0,
        "untrimmed_solid_elements": int(best_count),
    }
    return matched, info


def conventional_bridge(nelx: int, nely: int, nelz: int, target_designable: int, deck: np.ndarray) -> np.ndarray:
    """Pratt-like truss under the same deck, with matched designable volume."""
    field = np.zeros((nelx, nely, nelz), dtype=float)
    field[deck] = 1.0
    designable = ~deck
    for thickness in range(1, nely):
        trial = field.copy()
        y_edge = max(1, thickness)
        z_beam = max(2, thickness + 1)
        trial[:, :y_edge, :z_beam] = 1.0
        trial[:, nely - y_edge :, :z_beam] = 1.0
        # Posts and a stair-step diagonal in each bay.
        bays = 6
        for b in range(bays + 1):
            ix = int(round(b * (nelx - 1) / bays))
            x0 = max(0, ix - max(0, thickness // 2))
            x1 = min(nelx, x0 + max(1, thickness))
            trial[x0:x1, :, : nelz - 2] = 1.0
        for b in range(bays):
            x_start = int(round(b * (nelx - 1) / bays))
            x_end = int(round((b + 1) * (nelx - 1) / bays))
            for step in range(max(1, x_end - x_start)):
                x = x_start + step
                z = int(round(step / max(1, x_end - x_start) * (nelz - 3)))
                if b % 2:
                    z = (nelz - 3) - z
                trial[x : x + 1, :, max(0, z - thickness + 1) : z + 1] = 1.0
        trial[deck] = 1.0
        if int(trial[designable].sum()) >= target_designable:
            field = trial
            break
        field = trial
    field[deck] = 1.0
    return field


def conventional_chair_3d(nelx: int, nely: int, nelz: int, target_designable: int, reference: LinearProblem) -> np.ndarray:
    """Four rectangular legs, a seat slab, and a back slab, at matched designable volume."""
    field = np.zeros((nelx, nely, nelz), dtype=float)
    void = reference.passive_void
    solid = reference.passive_solid
    sx0, sx1 = _fraction_bounds(nelx, 0.16, 0.88)
    sz0, sz1 = _fraction_bounds(nelz, 0.46, 0.54)
    bx0, bx1 = _fraction_bounds(nelx, 0.06, 0.20)
    bz0 = sz1
    for thickness in range(1, max(3, nely // 3)):
        field[:] = 0.0
        field[sx0:sx1, thickness:-thickness or None, sz0:sz1] = 1.0
        field[bx0:bx1, thickness:-thickness or None, bz0:] = 1.0
        for x0, x1 in (_fraction_bounds(nelx, 0.06, 0.20), _fraction_bounds(nelx, 0.76, 0.92)):
            for y0, y1 in (_fraction_bounds(nely, 0.06, 0.28), _fraction_bounds(nely, 0.72, 0.94)):
                field[x0:x1, y0 : y0 + thickness, 0:sz1] = 1.0
                field[x0:x1, y1 - thickness : y1, 0:sz1] = 1.0
        if void is not None:
            field[void] = 0.0
        if solid is not None:
            field[solid] = 1.0
        designable = np.ones_like(field, dtype=bool)
        if void is not None:
            designable &= ~void
        if solid is not None:
            designable &= ~solid
        if int(field[designable].sum()) >= target_designable:
            break
    return field


def conventional_lamp(nelx: int, nely: int, nelz: int, target_designable: int, reference: LinearProblem) -> np.ndarray:
    """A straight tapered column, solid, with thickness chosen to match volume."""
    field = np.zeros((nelx, nely, nelz), dtype=float)
    void = reference.passive_void
    solid = reference.passive_solid
    for radius in np.linspace(0.08, 0.46, 18):
        field[:] = 0.0
        for ix in range(nelx):
            for iy in range(nely):
                dx = (ix + 0.5) / nelx - 0.5
                dy = (iy + 0.5) / nely - 0.5
                if dx * dx + dy * dy <= radius * radius:
                    field[ix, iy, :] = 1.0
        if void is not None:
            field[void] = 0.0
        if solid is not None:
            field[solid] = 1.0
        designable = np.ones_like(field, dtype=bool)
        if void is not None:
            designable &= ~void
        if solid is not None:
            designable &= ~solid
        if int(field[designable].sum()) >= target_designable:
            break
    return field
