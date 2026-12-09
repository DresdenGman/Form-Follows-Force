"""A full-size chair side plate that can be laser-cut from steel sheet.

Round 5. The scale-model chairs are organic voxel shapes: good for showing where
material wants to go, expensive to make. This module turns the same idea into a
part a sheet-metal shop can cut:

1. ``side_plate_problem``: the chair's side plate at full size, in millimeters,
   as a 2-D plane-stress problem. Loads come from EN 12520 (domestic seating)
   magnitudes; where they are applied is an assumption stated in the problem.
2. ``optimize`` (topopt) gives the organic optimum on that plate.
3. ``extract_members``: skeleton of the binary field -> straight bars with a
   width each (Douglas-Peucker on the skeleton paths, width from the distance
   transform).
4. ``rasterize_members``: straight bars plus angular gusset pads at the joints,
   inner corners closed with a fillet radius, rasterized back to the grid so the
   same FE code can check it. Widths scale continuously so the material is
   matched exactly, with no voxel trimming.
5. ``analyze_plate``: physical displacement and stress for steel of thickness t.
6. ``member_buckling``: Euler buckling of each bar out of the plate's plane.
7. ``outline_polygons`` / ``write_dxf``: closed polylines for the cutter.

Everything here is a linear-elastic simulation. It is a design check, not the
EN 12520 test and not a certification.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import ndimage

from . import fem2d
from .problems import LinearProblem

# Nominal material values, stated as such.
STEEL_E_MPA = 210_000.0  # EN 1993-1-1 design value for structural steel
STEEL_NU = 0.3
S235_YIELD_MPA = 235.0  # EN 10025-2, nominal, t <= 16 mm
STEEL_DENSITY_KG_M3 = 7850.0  # EN 1991-1-1 nominal

# EN 12520 domestic seating static loads (seat 1300 N with back 450 N; seat front
# edge 1300 N; 10 cycles each), as recorded in two public test reports: TUV SUD
# 70.404.25.11641.01 (2025, EN 12520:2024) and SGS SDHL1603002667FT (2016,
# BS EN 12520:2015, quoting EN 1728). Not a purchased copy of the standard; see
# docs/FABRICATION.md.
EN12520_SEAT_N = 1300.0
EN12520_BACK_N = 450.0
EN12520_FRONT_EDGE_N = 1300.0


@dataclass
class ChairGeometry:
    """Full-size side elevation, millimeters. x = 0 at the back, y = 0 on the floor."""

    depth: float = 500.0
    height: float = 820.0
    seat_height: float = 450.0  # top of the seat rail
    seat_rail: float = 25.0  # depth of the rail the seat panel is bolted to
    seat_front: float = 490.0
    back_recline_deg: float = 8.0
    back_post_width: float = 25.0  # forced solid strip the back panel bolts to
    back_post_band: float = 70.0  # designable depth behind the post front, so the post can thicken
    back_post_base_x: float = 95.0  # front face of the post at seat level
    foot_back: tuple[float, float] = (20.0, 85.0)
    foot_front: tuple[float, float] = (415.0, 480.0)
    # Height of a forced-solid heel along the floor from x = 0 to the front of the rear foot pad
    # (foot_back[1]). It carries the rear foot to the back edge of the plate, so the chair tips
    # about x = 0 instead of x = 20, and it joins whatever leg stands on that pad. It is not a
    # support: the plate model still fixes only the foot pads. 0 = no heel.
    heel: float = 0.0
    # Radius of a forced-solid fillet in the inside corner where the back post's front face meets
    # the top of the seat rail (round 5e). The panels hang between the plates, so nothing sits in
    # that corner of the plate itself. 0 = the sharp corner of rounds 5-5d.
    post_fillet: float = 0.0
    sitter_clearance: float = 30.0  # kept empty in front of the back post, above the seat
    # Load placement: assumptions, not the EN 1728 loading templates.
    seat_pad_center: float = 270.0  # mm from the back
    seat_pad_width: float = 200.0
    back_load_height: float = 300.0  # above the seat
    back_pad_height: float = 100.0
    front_edge_strip: float = 80.0
    plates: int = 2  # side plates sharing the load

    def post_front_x(self, y: float) -> float:
        """Front face of the reclined back post at height y (mm)."""
        return self.back_post_base_x - (y - self.seat_height) * np.tan(np.radians(self.back_recline_deg))


@dataclass
class PlateProblem:
    problem: LinearProblem
    geometry: ChairGeometry
    h: float  # element size, mm
    load_names: tuple[str, ...]
    load_totals_n: list[dict] = field(default_factory=list)


def _centers(nelx: int, nely: int, h: float):
    ys, xs = np.mgrid[0:nely, 0:nelx]
    return (xs + 0.5) * h, (ys + 0.5) * h


def side_plate_problem(h: float = 5.0, g: ChairGeometry | None = None) -> PlateProblem:
    """The side plate as a 2-D problem with forces in newtons per plate.

    Load case 1, seat + back: EN 12520 seat force (1300 N) on a seat pad and the
    back force (450 N, rearward) on the back post, together. Load case 2, front
    edge: 1300 N on the front 80 mm of the seat. Each plate takes 1/plates.
    """
    g = g or ChairGeometry()
    nelx, nely = int(round(g.depth / h)), int(round(g.height / h))
    cx, cy = _centers(nelx, nely, h)
    solid = np.zeros((nely, nelx), dtype=bool)
    void = np.zeros((nely, nelx), dtype=bool)

    rail = (cy > g.seat_height - g.seat_rail) & (cy <= g.seat_height) & (cx >= g.post_front_x(g.seat_height) - g.back_post_width) & (cx <= g.seat_front)
    post_front = g.post_front_x(cy)
    post = (cy > g.seat_height - g.seat_rail) & (cx <= post_front) & (cx > post_front - g.back_post_width)
    feet = (cy <= h) & (((cx >= g.foot_back[0]) & (cx <= g.foot_back[1])) | ((cx >= g.foot_front[0]) & (cx <= g.foot_front[1])))
    heel = (cy <= g.heel) & (cx <= g.foot_back[1])
    solid |= rail | post | feet | heel
    if g.post_fillet > 0:
        r, x0 = g.post_fillet, g.post_front_x(g.seat_height)
        fil = ((cy > g.seat_height) & (cy <= g.seat_height + r) & (cx > post_front - 1e-9) & (cx <= x0 + r)
               & ((cx - (x0 + r)) ** 2 + (cy - (g.seat_height + r)) ** 2 >= r * r))
        solid |= fil
    sitter = (cy > g.seat_height) & (cx > post_front + g.sitter_clearance * 0.0)
    behind = (cy > g.seat_height) & (cx <= post_front - g.back_post_band)
    void |= (sitter | behind) & ~solid
    # Nothing past the seat front, so the plate does not grow a nose.
    void |= (cx > g.seat_front) & ~solid

    n = fem2d.ndof(nelx, nely)
    fixed = np.zeros(n, dtype=bool)
    for x0, x1 in (g.foot_back, g.foot_front):
        for ix in range(nelx + 1):
            if x0 <= ix * h <= x1:
                nid = fem2d.node_index(ix, 0, nely)
                fixed[2 * nid] = fixed[2 * nid + 1] = True

    forces = np.zeros((n, 2))
    share = 1.0 / g.plates
    top = int(round(g.seat_height / h))

    def spread(case, nodes, comp, total):
        for nid in nodes:
            forces[2 * nid + comp, case] += total / len(nodes)

    pad = [fem2d.node_index(ix, top, nely) for ix in range(nelx + 1)
           if abs(ix * h - g.seat_pad_center) <= g.seat_pad_width / 2]
    spread(0, pad, 1, -EN12520_SEAT_N * share)
    yb0 = g.seat_height + g.back_load_height - g.back_pad_height / 2
    yb1 = yb0 + g.back_pad_height
    back = []
    for iy in range(nely + 1):
        y = iy * h
        if yb0 <= y <= yb1:
            ix = int(round(g.post_front_x(y) / h))
            back.append(fem2d.node_index(ix, iy, nely))
    spread(0, back, 0, -EN12520_BACK_N * share)  # rearward is -x
    edge = [fem2d.node_index(ix, top, nely) for ix in range(nelx + 1)
            if g.seat_front - g.front_edge_strip <= ix * h <= g.seat_front]
    spread(1, edge, 1, -EN12520_FRONT_EDGE_N * share)

    problem = LinearProblem(forces, fixed, solid, void, nelx=nelx, nely=nely, name="chair_side_plate",
                            load_names=("seat_and_back", "front_edge"))
    totals = [
        {"seat_n_per_plate": EN12520_SEAT_N * share, "back_n_per_plate": EN12520_BACK_N * share},
        {"front_edge_n_per_plate": EN12520_FRONT_EDGE_N * share},
    ]
    return PlateProblem(problem, g, h, problem.load_names, totals)


# --------------------------------------------------------------------------- analysis


def element_stresses(U: np.ndarray, field01: np.ndarray, h: float, t: float, nu: float = STEEL_NU) -> np.ndarray:
    """Physical (sx, sy, txy) in MPa per element and load case, shape (ncase, nely, nelx, 3).

    U is the displacement for unit modulus and unit thickness under forces in N.
    Physical displacement is U / (E t); physical stress is (B U_unit) D / (t h).
    """
    nely, nelx = field01.shape
    edof = fem2d.element_dof_map(nelx, nely).reshape(-1, 8)
    B, D0 = fem2d.center_strain_operator(nu, young=1.0)
    U2 = U[:, None] if U.ndim == 1 else U
    out = []
    for k in range(U2.shape[1]):
        strain = U2[edof, k] @ B.T
        stress = (strain * field01.ravel()[:, None]) @ D0.T / (t * h)
        out.append(stress.reshape(nely, nelx, 3))
    return np.asarray(out)


def von_mises_from(stress: np.ndarray) -> np.ndarray:
    sx, sy, txy = stress[..., 0], stress[..., 1], stress[..., 2]
    return np.sqrt(np.maximum(sx * sx - sx * sy + sy * sy + 3 * txy * txy, 0.0))


def analyze_plate(field01: np.ndarray, pp: PlateProblem, t: float, emin: float = 1e-9, exclude_mm: float = 10.0) -> dict:
    """Steel plate of thickness t mm. Linear elastic, plane stress.

    ``exclude_mm`` is a fixed band (in mm, not elements, so it does not shrink
    when the mesh is refined) around the seat line, the post face and the feet,
    where the node-spread loads and point supports make the peak stress a
    modeling artifact. The stress away from them is what the yield factor uses.
    """
    nely, nelx = field01.shape
    moduli = emin + field01 * (1 - emin)
    ke0 = fem2d.element_stiffness(1.0, STEEL_NU)
    edof = fem2d.element_dof_map(nelx, nely)
    K = fem2d.assemble(moduli, ke0, edof)
    U = fem2d.solve(K, pp.problem.forces, pp.problem.fixed)
    U_mm = U / (STEEL_E_MPA * t)
    stress = element_stresses(U, field01, pp.h, t)
    vm = von_mises_from(stress)
    solid = field01 > 0.5
    # The highest stresses sit under the node-spread loads and at re-entrant
    # pixel corners. Report the max and a robust percentile, and away-from-load max.
    cx, cy = _centers(nelx, nely, pp.h)
    g = pp.geometry
    near_load = (np.abs(cy - g.seat_height) < exclude_mm) | ((np.abs(cx - g.post_front_x(cy)) < exclude_mm) & (cy > g.seat_height))
    near_support = cy < exclude_mm
    away = solid & ~near_load & ~near_support
    cases = []
    for k, name in enumerate(pp.load_names):
        f = pp.problem.forces[:, k]
        disp = U_mm[:, k].reshape(-1, 2)
        loaded = np.flatnonzero(np.abs(f.reshape(-1, 2)).sum(1) > 0)
        cases.append({
            "load_case": name,
            "compliance_n_mm": float(f @ U_mm[:, k]),
            "max_displacement_mm": float(np.sqrt((disp**2).sum(1)).max()),
            "mean_loaded_displacement_mm": float(np.sqrt((disp[loaded] ** 2).sum(1)).mean()),
            "max_von_mises_mpa": float(vm[k][solid].max()),
            "p99_von_mises_mpa": float(np.percentile(vm[k][solid], 99)),
            "max_von_mises_away_from_loads_mpa": float(vm[k][away].max()) if away.any() else None,
        })
    worst = max(c["max_von_mises_away_from_loads_mpa"] or 0.0 for c in cases)
    return {
        "thickness_mm": t,
        "area_mm2": float(solid.sum() * pp.h * pp.h),
        "mass_kg_per_plate": float(solid.sum() * pp.h * pp.h * t * 1e-9 * STEEL_DENSITY_KG_M3),
        "cases": cases,
        "yield_mpa": S235_YIELD_MPA,
        "yield_factor_away_from_loads": S235_YIELD_MPA / worst if worst > 0 else None,
        "stress": stress,
        "von_mises": vm,
        "U_mm": U_mm,
    }


# --------------------------------------------------------------------------- straight members


@dataclass
class Member:
    a: tuple[float, float]  # (x, y) mm
    b: tuple[float, float]
    width: float  # mm
    # Skeleton path this bar came from, and that path's length from junction (or
    # free end) to junction. Douglas-Peucker kinks inside a path are not joints:
    # nothing braces the plate there out of its plane, so the buckling length is
    # the whole path. -1 / 0.0 for a bar that is its own path.
    path: int = -1
    path_length: float = 0.0

    @property
    def length(self) -> float:
        return float(np.hypot(self.b[0] - self.a[0], self.b[1] - self.a[1]))


def _douglas_peucker(points: np.ndarray, tol: float) -> np.ndarray:
    if len(points) < 3:
        return points
    a, b = points[0], points[-1]
    ab = b - a
    norm = np.hypot(*ab)
    if norm == 0:
        d = np.hypot(*(points - a).T)
    else:
        rel = points - a
        d = np.abs(ab[0] * rel[:, 1] - ab[1] * rel[:, 0]) / norm
    i = int(np.argmax(d))
    if d[i] > tol:
        left = _douglas_peucker(points[: i + 1], tol)
        right = _douglas_peucker(points[i:], tol)
        return np.vstack([left[:-1], right])
    return np.vstack([a, b])


def _skeleton_paths(skel: np.ndarray) -> list[list[tuple[int, int]]]:
    """Pixel paths between junctions/endpoints of an 8-connected skeleton."""
    pts = set(map(tuple, np.argwhere(skel)))
    offs = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]

    def nbrs(p):
        return [(p[0] + dy, p[1] + dx) for dy, dx in offs if (p[0] + dy, p[1] + dx) in pts]

    degree = {p: len(nbrs(p)) for p in pts}
    nodes = {p for p, d in degree.items() if d != 2}
    seen_edges = set()
    paths = []
    for start in nodes:
        for first in nbrs(start):
            key = (start, first)
            if key in seen_edges:
                continue
            path = [start, first]
            prev, cur = start, first
            while cur not in nodes:
                nxt = [q for q in nbrs(cur) if q != prev and q not in path[-3:]]
                if not nxt:
                    break
                prev, cur = cur, nxt[0]
                path.append(cur)
            seen_edges.add((path[0], path[1]))
            seen_edges.add((path[-1], path[-2]))
            paths.append(path)
    # Pure loops with no junction.
    covered = {p for path in paths for p in path}
    rest = pts - covered
    while rest:
        start = rest.pop()
        path, prev, cur = [start], None, start
        while True:
            nxt = [q for q in nbrs(cur) if q != prev and q in rest]
            if not nxt:
                break
            prev, cur = cur, nxt[0]
            rest.discard(cur)
            path.append(cur)
        path.append(start)
        paths.append(path)
    return paths


def extract_members(field01: np.ndarray, h: float, tol_mm: float = 12.0, min_length_mm: float = 10.0) -> list[Member]:
    """Straight bars along the skeleton of a binary plate field."""
    from skimage.morphology import skeletonize

    solid = field01 > 0.5
    skel = skeletonize(solid)
    dist = ndimage.distance_transform_edt(solid) * h
    members = []
    for pid, path in enumerate(_skeleton_paths(skel)):
        if len(path) < 2:
            continue
        yx = np.asarray(path, dtype=float)
        xy = np.column_stack([(yx[:, 1] + 0.5) * h, (yx[:, 0] + 0.5) * h])
        widths = 2 * dist[yx[:, 0].astype(int), yx[:, 1].astype(int)]
        keep = _douglas_peucker(xy, tol_mm)
        # Width of each straight piece: median of the skeleton widths it replaces.
        idx = [int(np.argmin(np.hypot(*(xy - k).T))) for k in keep]
        path_length = float(np.hypot(*np.diff(keep, axis=0).T).sum())  # short pieces dropped below still count
        for (i0, i1), (p, q) in zip(zip(idx[:-1], idx[1:]), zip(keep[:-1], keep[1:])):
            lo, hi = sorted((i0, i1))
            w = float(np.median(widths[lo : hi + 1]))
            m = Member((float(p[0]), float(p[1])), (float(q[0]), float(q[1])), w, pid, path_length)
            if m.length >= min_length_mm:
                members.append(m)
    return members


def _bar_mask(m: Member, cx, cy, scale: float, extra: float = 0.0) -> np.ndarray:
    ax, ay = m.a
    dx, dy = m.b[0] - ax, m.b[1] - ay
    L = max(m.length, 1e-9)
    ux, uy = dx / L, dy / L
    s = (cx - ax) * ux + (cy - ay) * uy
    n = -(cx - ax) * uy + (cy - ay) * ux
    half = 0.5 * m.width * scale + extra
    return (s >= -half) & (s <= L + half) & (np.abs(n) <= half)


def rasterize_members(members: list[Member], shape: tuple[int, int], h: float, scale: float = 1.0,
                      fillet_mm: float = 8.0, keep: np.ndarray | None = None, forbid: np.ndarray | None = None) -> np.ndarray:
    """Bars (extended by half a width at each end, so joints are angular gussets)
    plus ``keep``, minus ``forbid``, then a morphological closing of radius
    ``fillet_mm`` that rounds every inner corner (a laser cuts sharp corners, but
    a sharp re-entrant corner in steel is a crack starter)."""
    nely, nelx = shape
    cx, cy = _centers(nelx, nely, h)
    out = np.zeros(shape, dtype=bool)
    for m in members:
        out |= _bar_mask(m, cx, cy, scale)
    if keep is not None:
        out |= keep
    if forbid is not None:
        out &= ~forbid
    # The closing comes after the void is cut, so it rounds the inner corners the
    # void leaves too (a fillet may reach up to fillet_mm into the void there).
    r = int(round(fillet_mm / h))
    if r > 0:
        yy, xx = np.mgrid[-r : r + 1, -r : r + 1]
        disk = (xx * xx + yy * yy) <= r * r
        out = ndimage.binary_closing(np.pad(out, r), structure=disk)[r:-r, r:-r]
    if keep is not None:
        out |= keep
    out = ndimage.binary_fill_holes(out) & ~_big_holes(out, h)
    return out.astype(float)


def _big_holes(field: np.ndarray, h: float, min_area_mm2: float = 900.0) -> np.ndarray:
    """Holes of at least about 30 x 30 mm. Smaller ones get filled: not worth a pierce and a cut."""
    holes = ndimage.binary_fill_holes(field) & ~field
    lab, n = ndimage.label(holes)
    small = np.zeros_like(field, dtype=bool)
    for i in range(1, n + 1):
        region = lab == i
        if region.sum() * h * h < min_area_mm2:
            small |= region
    return holes & ~small


def match_area(members: list[Member], target_elements: int, shape, h: float, **kw) -> tuple[np.ndarray, float]:
    """Bisection on one common width scale; returns the closest solid count found.

    Widths change continuously but pixels do not, so the count can miss the
    target by part of a pixel row. Nothing is trimmed to close that gap (trimming
    perforates thin plates, see docs/DESIGN.md section 7d); the residual is the
    caller's to report.
    """
    lo, hi = 0.05, 4.0
    best = None
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        f = rasterize_members(members, shape, h, mid, **kw)
        n = int(f.sum())
        if best is None or abs(n - target_elements) < abs(best[2] - target_elements):
            best = (f, mid, n)
        if n == target_elements:
            break
        if n < target_elements:
            lo = mid
        else:
            hi = mid
    return best[0], best[1]


def match_area_per_member(members: list[Member], target_elements: int, shape, h: float, scale: float,
                          tol: float = 0.01, **kw) -> tuple[np.ndarray, list[Member]]:
    """Second pass after :func:`match_area` when a common scale cannot get close.

    Axis-aligned bars all gain a pixel row at the same scale, so the count jumps
    in large steps. Starting from the largest common scale that stays at or under
    the target, widen one member at a time (in the order given) by bisection,
    until the count is within ``tol`` of the target. Returns the field and the
    members with their final (unscaled) widths; render them with ``scale``.
    """
    lo, hi = 0.05, scale * 2
    for _ in range(50):  # largest common scale with count <= target
        mid = 0.5 * (lo + hi)
        if int(rasterize_members(members, shape, h, mid, **kw).sum()) <= target_elements:
            lo = mid
        else:
            hi = mid
    ms = [Member(m.a, m.b, m.width * lo / scale, m.path, m.path_length) for m in members]
    field = rasterize_members(ms, shape, h, scale, **kw)
    for k in range(len(ms)):
        if abs(int(field.sum()) - target_elements) <= tol * target_elements:
            break
        base = ms[k].width
        a, b = 1.0, 3.0
        best = (field, base)
        for _ in range(40):
            mid = 0.5 * (a + b)
            trial = ms[:k] + [Member(ms[k].a, ms[k].b, base * mid, ms[k].path, ms[k].path_length)] + ms[k + 1 :]
            f = rasterize_members(trial, shape, h, scale, **kw)
            n = int(f.sum())
            if abs(n - target_elements) < abs(int(best[0].sum()) - target_elements):
                best = (f, base * mid)
            if n <= target_elements:
                a = mid
            else:
                b = mid
        field = best[0]
        ms[k] = Member(ms[k].a, ms[k].b, best[1], ms[k].path, ms[k].path_length)
    return field, ms


def ec3_buckling_resistance(area_mm2: float, n_cr: float, fy: float = S235_YIELD_MPA, alpha: float = 0.49) -> float:
    """Flexural buckling resistance chi * A * fy of EN 1993-1-1 6.3.1.2, without a
    partial factor: lambda_bar = sqrt(A fy / N_cr), Phi = 0.5 (1 + alpha
    (lambda_bar - 0.2) + lambda_bar^2), chi = 1 / (Phi + sqrt(Phi^2 -
    lambda_bar^2)) <= 1. alpha = 0.49 is buckling curve c, the curve for solid
    sections. Unlike Euler's load it allows for an imperfect bar."""
    lam = np.sqrt(area_mm2 * fy / n_cr)
    phi = 0.5 * (1 + alpha * (lam - 0.2) + lam * lam)
    chi = min(1.0, 1.0 / (phi + np.sqrt(max(phi * phi - lam * lam, 0.0))))
    return float(chi * area_mm2 * fy)


def member_buckling(members: list[Member], stress: np.ndarray, field01: np.ndarray, h: float, t: float,
                    scale: float = 1.0, k_factor: float = 1.0) -> list[dict]:
    """Out-of-plane Euler check per bar: P_cr = pi^2 E (w t^3 / 12) / (K L)^2.

    The axial force is the mean axial stress over the bar's middle half times
    w t. Tension bars report no buckling.

    K = 1 is a **braced (no-sway)** assumption: both ends of the bar held against
    moving out of the plate's plane. That holds where a bar ends at a panel or a
    junction that the panels hold in place. It is *not* conservative for the legs
    below the seat, which nothing braces sideways: see :func:`sway_check`.

    Each row also has a ``chain`` check. Bars cut from one skeleton path (split
    only at Douglas-Peucker kinks, which brace nothing) are checked as one column
    of the path's full length, the narrowest bar's width, and the largest
    compression in the chain. ``governing`` is the lower of the two factors.
    """
    nely, nelx = field01.shape
    cx, cy = _centers(nelx, nely, h)
    rows = []
    for i, m in enumerate(members):
        L = m.length
        ux, uy = (m.b[0] - m.a[0]) / max(L, 1e-9), (m.b[1] - m.a[1]) / max(L, 1e-9)
        s = (cx - m.a[0]) * ux + (cy - m.a[1]) * uy
        n = -(cx - m.a[0]) * uy + (cy - m.a[1]) * ux
        w = m.width * scale
        mid = (s > 0.25 * L) & (s < 0.75 * L) & (np.abs(n) <= w / 2) & (field01 > 0.5)
        row = {"member": i, "length_mm": L, "width_mm": w, "path": m.path, "axial_n_by_case": []}
        worst = None
        for k in range(stress.shape[0]):
            if not mid.any():
                row["axial_n_by_case"].append(None)
                continue
            sx, sy, txy = stress[k][..., 0][mid], stress[k][..., 1][mid], stress[k][..., 2][mid]
            axial = float(np.mean(sx * ux * ux + sy * uy * uy + 2 * txy * ux * uy))
            N = axial * w * t  # N, negative in compression
            row["axial_n_by_case"].append(N)
            if N < 0:
                pcr = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12.0) / (k_factor * L) ** 2
                factor = pcr / -N
                if worst is None or factor < worst["factor"]:
                    worst = {"factor": float(factor), "axial_n": N, "p_cr_n": float(pcr), "load_case": k,
                             "slenderness": float(k_factor * L / (t / np.sqrt(12.0))),
                             "ec3_curve_c_factor": float(ec3_buckling_resistance(w * t, pcr) / -N)}
        row["compression"] = worst
        rows.append(row)

    # Chains: one buckling length per skeleton path.
    paths: dict[int, list[int]] = {}
    for i, m in enumerate(members):
        paths.setdefault(m.path if m.path >= 0 else -1 - i, []).append(i)
    for idx in paths.values():
        ms = [members[i] for i in idx]
        L = max(ms[0].path_length, sum(m.length for m in ms))
        w = min(m.width for m in ms) * scale
        pcr = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12.0) / (k_factor * L) ** 2
        chain = None
        for k in range(stress.shape[0]):
            Ns = [rows[i]["axial_n_by_case"][k] for i in idx if rows[i]["axial_n_by_case"][k] is not None]
            if Ns and min(Ns) < 0:
                f = pcr / -min(Ns)
                if chain is None or f < chain["factor"]:
                    chain = {"factor": float(f), "axial_n": float(min(Ns)), "p_cr_n": float(pcr), "load_case": k}
        info = {"members": idx, "length_mm": float(L), "width_mm": float(w), "compression": chain}
        for i in idx:
            rows[i]["chain"] = info
            fs = [c["factor"] for c in (rows[i]["compression"], chain) if c]
            rows[i]["governing_factor"] = min(fs) if fs else None
    return rows


def _leg_path(members: list[Member], idx: list[int]) -> tuple[list[int], float]:
    """Shortest chain of the bars ``idx`` from the top of the longest one to the
    lowest endpoint level (within 15 mm). Returns (member indices, length)."""
    import heapq

    shaft = max(idx, key=lambda i: members[i].length)
    top = max((members[shaft].a, members[shaft].b), key=lambda q: q[1])
    key = lambda q: (round(float(q[0]), 6), round(float(q[1]), 6))  # noqa: E731
    adj: dict[tuple, list[tuple]] = {}
    for i in idx:
        a, b = key(members[i].a), key(members[i].b)
        adj.setdefault(a, []).append((b, i))
        adj.setdefault(b, []).append((a, i))
    y_floor = min(q[1] for q in adj) + 15.0
    start = key(top)
    dist, prev = {start: 0.0}, {}
    heap = [(0.0, start)]
    while heap:
        d, u = heapq.heappop(heap)
        if d > dist.get(u, np.inf):
            continue
        if u[1] <= y_floor:
            path, v = [], u
            while v != start:
                v, i = prev[v]
                path.append(i)
            return path[::-1], float(d)
        for v, i in adj.get(u, []):
            nd = d + members[i].length
            if nd < dist.get(v, np.inf):
                dist[v], prev[v] = nd, (u, i)
                heapq.heappush(heap, (nd, v))
    return [shaft], float(top[1] - (y_floor - 15.0))


def sway_check(members: list[Member], rows: list[dict], scale: float, t: float, g: ChairGeometry | None = None) -> dict | None:
    """Storey sway check of the legs out of the plate's plane.

    Nothing braces the legs sideways below the seat, so the chair can sway as a
    frame. The feet are taken as pinned on the floor, and the leg tops as held
    against rotation (but not in place) by the seat panel. Each leg is then a
    column with K = 2. The frame buckles in sway when the summed leg compression
    reaches the summed P_cr(K = 2), so the factor is sum P_cr / sum |N| per load
    case, and the lowest one is returned. Full rotational fixity at the top is
    optimistic for a 2 mm flange, so this factor is an upper bound.

    A leg is the near-vertical bars (|dy| >= |dx|) lying wholly below the seat
    rail, grouped by side (rear half and front half of the plate). Its column is
    one load path: the shortest chain of those bars from the top of the shaft
    (the longest bar) down to the floor. A foot that splits into two branches
    therefore counts once, not twice. The column length is that path's length
    and its width the narrowest bar on it. Its axial force is the shaft's: short
    pieces at the foot sit inside the fixed support and carry support artifacts.
    If no bar chain reaches the floor, the straight distance from the shaft top
    to the floor is used.
    """
    g = g or ChairGeometry()
    y_top = g.seat_height - g.seat_rail / 2 + 2.5
    groups: dict[str, list[int]] = {"rear": [], "front": []}
    for i, m in enumerate(members):
        dx, dy = abs(m.b[0] - m.a[0]), abs(m.b[1] - m.a[1])
        if max(m.a[1], m.b[1]) <= y_top and dy >= dx:
            side = "rear" if 0.5 * (m.a[0] + m.b[0]) < g.depth / 2 else "front"
            groups[side].append(i)
    legs = {k: v for k, v in groups.items() if v}
    if not legs:
        return None
    ncase = len(rows[0]["axial_n_by_case"])
    out = None
    for k in range(ncase):
        pcr_sum, n_sum, detail = 0.0, 0.0, {}
        for side, idx in legs.items():
            path, L = _leg_path(members, idx)
            w = min(members[i].width for i in path) * scale
            pcr = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12.0) / (2.0 * L) ** 2
            shaft = max(idx, key=lambda i: members[i].length)
            N = rows[shaft]["axial_n_by_case"][k]
            n = -N if N is not None and N < 0 else 0.0
            pcr_sum += pcr
            n_sum += n
            detail[side] = {"members": idx, "path": path, "shaft": shaft, "length_mm": float(L), "width_mm": float(w), "p_cr_k2_n": float(pcr),
                            "compression_n": float(n)}
        if n_sum > 0:
            f = pcr_sum / n_sum
            if out is None or f < out["factor"]:
                out = {"factor": float(f), "load_case": k, "legs": detail}
    return out


# --------------------------------------------------------------------------- conventional plate


def conventional_members(g: ChairGeometry) -> list[Member]:
    """A side plate as a conventional chair frame: two legs, a seat rail, a back
    post, and a stretcher, all straight bars of one width."""
    yb = g.seat_height - g.seat_rail / 2
    bx = 0.5 * (g.foot_back[0] + g.foot_back[1])
    fx = 0.5 * (g.foot_front[0] + g.foot_front[1])
    post_mid = lambda y: g.post_front_x(y) - g.back_post_width / 2  # noqa: E731
    return [
        Member((bx, 0.0), (bx, yb), 30.0),
        Member((fx, 0.0), (fx, yb), 30.0),
        Member((bx, 150.0), (fx, 150.0), 30.0),
        Member((post_mid(g.seat_height), g.seat_height), (post_mid(g.height - 15), g.height - 15), 30.0),
    ]


# --------------------------------------------------------------------------- outline and DXF


def outline_polygons(field01: np.ndarray, h: float, tol_mm: float = 1.0, smooth_mm: float = 0.0) -> list[np.ndarray]:
    """Closed outlines (outer and holes) in mm, simplified to straight segments.

    ``smooth_mm`` > 0 blurs the binary raster with a Gaussian of that width
    before the 0.5 contour is taken. A pixel staircase along a slanted edge then
    becomes the straight line it approximates (the blur keeps the 0.5 level set
    of a straight edge in place), so Douglas-Peucker can keep a bar edge as one
    segment instead of a wavy chain. Corners round by about ``smooth_mm``.
    """
    from skimage import measure

    padded = np.pad(np.asarray(field01, dtype=float), 4)
    if smooth_mm > 0:
        padded = ndimage.gaussian_filter(padded, smooth_mm / h)
    out = []
    for c in measure.find_contours(padded, 0.5):
        xy = np.column_stack([(c[:, 1] - 4 + 0.5) * h, (c[:, 0] - 4 + 0.5) * h])
        poly = _douglas_peucker(xy, tol_mm)
        if len(poly) >= 4:
            out.append(poly)
    return out


def polygon_area(p: np.ndarray) -> float:
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def write_dxf(path: Path, polygons: list[np.ndarray], layer: str = "CUT",
              lines_open: list[np.ndarray] | None = None, open_layer: str = "BEND") -> None:
    """Minimal ASCII DXF (R12 entities), millimeters: one closed POLYLINE per
    outline on ``layer``; ``lines_open`` (for example bend lines, which are not
    cut) as open POLYLINEs on ``open_layer``."""
    lines = ["0", "SECTION", "2", "HEADER", "9", "$INSUNITS", "70", "4", "0", "ENDSEC",
             "0", "SECTION", "2", "ENTITIES"]
    for poly in polygons:
        pts = poly[:-1] if np.allclose(poly[0], poly[-1]) else poly
        lines += ["0", "POLYLINE", "8", layer, "66", "1", "70", "1"]
        for x, y in pts:
            lines += ["0", "VERTEX", "8", layer, "10", f"{x:.3f}", "20", f"{y:.3f}", "30", "0.0"]
        lines += ["0", "SEQEND", "8", layer]
    for pts in lines_open or []:
        lines += ["0", "POLYLINE", "8", open_layer, "66", "1", "70", "0"]
        for x, y in pts:
            lines += ["0", "VERTEX", "8", open_layer, "10", f"{x:.3f}", "20", f"{y:.3f}", "30", "0.0"]
        lines += ["0", "SEQEND", "8", open_layer]
    lines += ["0", "ENDSEC", "0", "EOF"]
    path.write_text("\n".join(lines) + "\n")


def cut_metrics(polygons: list[np.ndarray]) -> dict:
    perimeter = 0.0
    for p in polygons:
        q = p if np.allclose(p[0], p[-1]) else np.vstack([p, p[:1]])
        perimeter += float(np.hypot(*np.diff(q, axis=0).T).sum())
    return {"cut_length_mm": perimeter, "pierces": len(polygons), "vertices": int(sum(len(p) for p in polygons))}
