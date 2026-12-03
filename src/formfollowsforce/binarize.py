"""Turn a gray density into a binary design whose load path still exists.

A threshold is rejected when a loaded node does not touch solid, or when solid
face-neighbors do not connect that load to a support. Among the thresholds
that pass, the lowest compliance is kept. If that binary compliance is still
far above the intermediate field, a one-voxel face dilation enforces a minimum
thickness of three elements across a former one-element neck, and the dilated
field is what gets re-solved.
"""

from __future__ import annotations

from collections import deque

import numpy as np
from scipy import ndimage

from formfollowsforce.fem3d import element_dof_map
from formfollowsforce.topopt import reanalyze


_FACE = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=int)


def load_path_report(solid: np.ndarray, forces: np.ndarray, fixed: np.ndarray) -> dict:
    """Face-connected solid must join every load case to a support."""
    mask = np.asarray(solid) >= 0.5
    if mask.ndim != 3:
        raise ValueError("load-path check is for a 3-D element grid")
    nelx, nely, nelz = mask.shape
    nodes = element_dof_map(nelx, nely, nelz)[..., 0::3] // 3
    flat_nodes = nodes.reshape(-1, 8)
    solid_ids = np.flatnonzero(mask.ravel())
    node_elems: dict[int, list[int]] = {}
    for eid in solid_ids:
        for nid in flat_nodes[eid]:
            node_elems.setdefault(int(nid), []).append(int(eid))
    stride_y = nely * nelz
    neighbors: dict[int, list[int]] = {int(e): [] for e in solid_ids}
    solid_set = set(int(e) for e in solid_ids)
    for eid in solid_ids:
        eid = int(eid)
        ix, rem = divmod(eid, stride_y)
        iy, iz = divmod(rem, nelz)
        cands = []
        if ix > 0:
            cands.append(eid - stride_y)
        if ix + 1 < nelx:
            cands.append(eid + stride_y)
        if iy > 0:
            cands.append(eid - nelz)
        if iy + 1 < nely:
            cands.append(eid + nelz)
        if iz > 0:
            cands.append(eid - 1)
        if iz + 1 < nelz:
            cands.append(eid + 1)
        neighbors[eid] = [c for c in cands if c in solid_set]

    columns = forces if forces.ndim == 2 else forces[:, None]
    cases = []
    ok = True
    for col in range(columns.shape[1]):
        loaded_nodes = np.unique(np.flatnonzero(np.abs(columns[:, col]) > 0) // 3)
        support_nodes = np.unique(np.flatnonzero(fixed) // 3)
        start: list[int] = []
        uncovered = 0
        for nid in loaded_nodes:
            touched = node_elems.get(int(nid), [])
            if not touched:
                uncovered += 1
            else:
                start.extend(touched)
        goal = set()
        for nid in support_nodes:
            goal.update(node_elems.get(int(nid), []))
        seen = set(start)
        queue = deque(start)
        reached = False
        while queue:
            eid = queue.popleft()
            if eid in goal:
                reached = True
                break
            for nxt in neighbors.get(eid, []):
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        case_ok = uncovered == 0 and reached and len(start) > 0
        ok = ok and case_ok
        cases.append(
            {
                "load_case": int(col),
                "ok": case_ok,
                "loaded_nodes_off_solid": int(uncovered),
                "reached_support": bool(reached),
            }
        )
    return {"ok": bool(ok), "cases": cases, "solid_elements": int(mask.sum())}


def dilate_face(solid: np.ndarray) -> np.ndarray:
    """One face-neighbor dilation. A one-element neck becomes three elements across."""
    struct = np.zeros((3, 3, 3), dtype=bool)
    struct[1, 1, 1] = True
    for step in _FACE:
        struct[tuple(step + 1)] = True
    return ndimage.binary_dilation(np.asarray(solid) >= 0.5, structure=struct)


def select_binary(
    xphys: np.ndarray,
    forces: np.ndarray,
    fixed: np.ndarray,
    intermediate_compliance: float,
    *,
    thresholds: tuple[float, ...] = (0.3, 0.4, 0.5, 0.6, 0.7),
    hinge_ratio: float = 3.0,
    precond: str = "jacobi",
) -> dict:
    """Pick a printable 0/1 field and re-solve it.

    Thresholds that break the load path are rejected. If every surviving
    threshold is a hinge (compliance more than ``hinge_ratio`` times the
    intermediate field), the best of them is face-dilated and re-solved.
    The returned field is the one that was re-solved.
    """
    rows = []
    best = None
    for threshold in thresholds:
        field = np.where(np.asarray(xphys) >= threshold, 1.0, 0.0)
        path = load_path_report(field, forces, fixed)
        row = {"threshold": float(threshold), "load_path": path["ok"], "solid_elements": path["solid_elements"]}
        if not path["ok"]:
            row["rejected"] = "load path"
            rows.append(row)
            continue
        solved = reanalyze(field, forces, fixed, threshold=None, penal=1.0, rtol=1e-5, precond=precond)
        row["compliance"] = solved["compliance"]
        row["rejected"] = None
        rows.append(row)
        if best is None or solved["compliance"] < best["compliance"]:
            best = {"threshold": float(threshold), "field": field, "compliance": solved["compliance"], "dilated": False}
    if best is None:
        return {"ok": False, "trials": rows, "reason": "no threshold kept a load path"}
    ratio = best["compliance"] / max(intermediate_compliance, 1e-30)
    field = best["field"]
    dilated = False
    if ratio > hinge_ratio:
        thick = dilate_face(field).astype(float)
        path = load_path_report(thick, forces, fixed)
        solved = reanalyze(thick, forces, fixed, threshold=None, penal=1.0, rtol=1e-5, precond=precond)
        rows.append(
            {
                "threshold": best["threshold"],
                "load_path": path["ok"],
                "solid_elements": int(thick.sum()),
                "compliance": solved["compliance"],
                "rejected": None if path["ok"] else "load path after dilation",
                "dilation": "one face neighbor",
            }
        )
        if path["ok"]:
            field = thick
            best["compliance"] = solved["compliance"]
            dilated = True
            ratio = best["compliance"] / max(intermediate_compliance, 1e-30)
    return {
        "ok": True,
        "field": field,
        "threshold": best["threshold"],
        "compliance": float(best["compliance"]),
        "intermediate_compliance": float(intermediate_compliance),
        "binary_over_intermediate": float(ratio),
        "dilated": dilated,
        "trials": rows,
    }
