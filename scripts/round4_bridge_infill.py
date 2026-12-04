"""Round 4, backlog item 4: equal-mass infill of the bridge members.

Reads results/bridge.npz (the 80×16×24 SIMP field from ``fff portfolio``) and
cuts it at the reported threshold (0.3, see results/summary.json
``designs.bridge.analysis.binary.threshold``; 5588 solid voxels).

Four variants, every one with exactly the same number of solid fine voxels:

* solid        the reported binary bridge, each voxel split into r³
* gyroid       uniform gyroid sheet in the member envelope
* gyroid_graded  gyroid sheet whose thickness follows the solid design's stress
* grid_graded  cubic strut grid whose strut radius follows the same stress

The deck layer and the two bearings stay solid in every variant (they carry
the walking surface and the supports). The member envelope is the members
dilated by one coarse voxel across faces, inside the design domain. The
lattices are drawn on a grid r times finer than the design grid, and the
bridge is solved at that pitch under the three load cases of
``problems.bridge``. A homogenized coarse model (periodic C* per element) of
the uniform gyroid is solved too, to check that shortcut against the resolved
lattice.

Linear-elastic simulation, E = 1, ν = 0.3, total force 1 per load case,
one coarse voxel = one length unit (= 3 mm on the 240 mm scale model).
Nothing here was printed or load-tested.

Usage: python scripts/round4_bridge_infill.py [--r 3] [--period 12]
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

from formfollowsforce import fem3d
from formfollowsforce.bridge_infill import (
    LOAD_NAMES,
    element_stiffness_from_C,
    fine_bridge,
    gyroid_infill,
    grid_infill,
    match_mass,
    solve_solid,
    upsample,
    von_mises_per_case,
)
from formfollowsforce.problems import bridge
from formfollowsforce.surfaces.anisotropy import effective_stiffness

ROOT = Path(__file__).resolve().parents[1]
RESULTS, MODELS = ROOT / "results", ROOT / "models"
FIGURES = ROOT / "docs" / "surfaces" / "figures"
THRESHOLD = 0.3  # the reported binary cut, results/summary.json
SPAN_MM = 240.0
NELX, NELY, NELZ = 80, 16, 24
PITCH_MM = SPAN_MM / NELX
# Gibson–Ashby exponents from docs/surfaces/lamp_and_modulus.md (compression coupons).
N_GYROID, N_GRID = 2.152, 1.937


def stress_signal(B: np.ndarray, members: np.ndarray, envelope: np.ndarray) -> tuple[np.ndarray, dict]:
    """Max over the three load cases of element von Mises in the solid design.

    Envelope voxels outside the members take the value of the nearest member
    voxel. Normalized by the median over member voxels.
    """
    fb = fine_bridge(NELX, NELY, NELZ, 1)
    sol = solve_solid(B, fb.forces, fb.fixed, h=1.0, return_displacement=True)
    vm = von_mises_per_case(sol["displacement"], sol["element_dofs"], 1.0)
    field = np.zeros(B.shape)
    field.ravel()[sol["element_index"]] = vm.max(axis=1)
    _, idx = ndimage.distance_transform_edt(~members, return_indices=True)
    filled = field[tuple(idx)]
    med = float(np.median(field[members]))
    sig = np.where(envelope, filled / med, 0.0)
    return sig, {
        "member_median_von_mises": med,
        "member_p05_over_median": float(np.percentile(field[members], 5) / med),
        "member_p95_over_median": float(np.percentile(field[members], 95) / med),
        "coarse_compliance_sum": sol["compliance_sum"],
    }


def grading(sig: np.ndarray, gamma: float, r: int, lo: float, hi: float) -> np.ndarray:
    """Coarse stress ratio -> fine multiplier ``clip(sig**gamma, lo, hi)``, trilinear."""
    g = np.clip(np.maximum(sig, 1e-6) ** gamma, lo, hi)
    return ndimage.zoom(g, r, order=1, mode="nearest", grid_mode=True)


def homogenized(B, passive, envelope, C_star, fb1) -> dict:
    """Coarse 80×16×24 model: deck/bearings solid, envelope = periodic C*, rest void (1e-9)."""
    edof = fem3d.element_dof_map(NELX, NELY, NELZ)
    lattice = envelope & ~passive
    ke_iso = fem3d.element_stiffness(1.0, 0.3)
    iso = np.where(passive, 1.0, np.where(lattice, 0.0, 1e-9))
    K = fem3d.assemble(iso, ke_iso, edof) + fem3d.assemble(lattice.astype(float), element_stiffness_from_C(C_star), edof)
    U = fem3d.solve(K.tocsc(), fb1.forces, fb1.fixed, rtol=1e-8, precond="amg", shape=B.shape)
    per = [float(fb1.forces[:, k] @ U[:, k]) for k in range(3)]
    return {"compliance_per_case": per, "compliance_sum": float(sum(per)), "lattice_elements": int(lattice.sum())}


def section_figure(path: Path, variants: dict, r: int, y_index: int) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(variants)
    xs = [int(0.25 * NELX * r), int(0.5 * NELX * r) - 1]
    fig, axes = plt.subplots(len(names), 3, figsize=(9.5, 2.35 * len(names)), gridspec_kw={"width_ratios": [5, 1, 1]})
    ext_long = [0, SPAN_MM, 0, NELZ * PITCH_MM]
    ext_x = [0, NELY * PITCH_MM, 0, NELZ * PITCH_MM]
    for row, name in enumerate(names):
        solid, label = variants[name]
        axes[row, 0].imshow(solid[:, y_index, :].T, origin="lower", cmap="Greys", extent=ext_long, interpolation="nearest")
        axes[row, 0].set_title(f"{label}: long section y = {(y_index + 0.5) * PITCH_MM / r:.1f} mm", fontsize=9)
        for col, x in enumerate(xs, start=1):
            axes[row, col].imshow(solid[x, :, :].T, origin="lower", cmap="Greys", extent=ext_x, interpolation="nearest")
            axes[row, col].set_title(f"x = {(x + 0.5) * PITCH_MM / r:.0f} mm", fontsize=9)
        for ax in axes[row]:
            if row == len(names) - 1:
                ax.set_xlabel("mm", fontsize=8)
            ax.tick_params(labelsize=7)
    fig.suptitle(
        f"Bridge member infill at equal solid volume, voxel sections at {PITCH_MM / r:.2f} mm pitch\n"
        "matplotlib preview of the simulated voxel fields, not a render; black = solid; C = summed compliance",
        fontsize=10,
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def compliance_figure(path: Path, rows: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(rows)
    width = 0.8 / len(names)
    fig, ax = plt.subplots(figsize=(8, 3.6))
    for i, name in enumerate(names):
        vals = rows[name]["compliance_per_case"]
        ax.bar(np.arange(3) + (i - (len(names) - 1) / 2) * width, vals, width, label=rows[name]["label"])
    ax.set_xticks(range(3), [s.replace("_", " ") for s in LOAD_NAMES])
    ax.set_ylabel("compliance (E = 1, total force 1)")
    ax.set_title("Compliance per load case at equal solid volume (lower is stiffer); simulation")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def setup():
    x = np.load(RESULTS / "bridge.npz")["xphys"]
    B = x >= THRESHOLD
    passive = bridge(NELX, NELY, NELZ).passive_solid
    members = B & ~passive
    envelope = (ndimage.binary_dilation(members) & ~passive) | members
    sig, sig_info = stress_signal(B, members, envelope)
    return B, passive, members, envelope, sig, sig_info


LABELS = {
    "solid": "solid members",
    "gyroid": "uniform gyroid",
    "gyroid_graded": "stress-graded gyroid",
    "grid_graded": "stress-graded grid",
}


def run_config(r: int, period: float, B, passive, envelope, sig) -> tuple[dict, dict]:
    """Build the four equal-mass variants at refinement ``r`` and solve them."""
    fb = fine_bridge(NELX, NELY, NELZ, r)
    anchor = upsample(passive, r)
    env_f = upsample(envelope, r)
    solid_f = upsample(B, r)
    target = int(solid_f.sum())
    shape = solid_f.shape
    print(f"r={r} period={period} fine shape={shape} target solids={target}", flush=True)
    g_gyr = grading(sig, 2.0 / (N_GYROID + 1.0), r, 0.3, 3.0)
    g_grid = grading(sig, 2.0 / (N_GRID + 1.0), r, 0.3, 3.0)
    builders = {
        "gyroid": (lambda s: gyroid_infill(shape, period, s), 0.0, period),
        "gyroid_graded": (lambda s: gyroid_infill(shape, period, s * g_gyr), 0.0, 2 * period),
        "grid_graded": (lambda s: grid_infill(shape, period, s * np.sqrt(g_grid)), 0.0, period),
    }
    fields = {"solid": solid_f}
    match = {"solid": {"solid_count": target, "scale": None, "dropped_islands": 0,
                       "excess_after_bisection": 0, "trimmed_voxels": 0}}
    for name, (fn, lo, hi) in builders.items():
        t0 = time.time()
        fields[name], match[name] = match_mass(fn, env_f, anchor, target, lo, hi)
        print(f"  {name}: matched {match[name]} in {time.time() - t0:.0f}s", flush=True)
    rows = {}
    for name, solid in fields.items():
        t0 = time.time()
        res = solve_solid(solid, fb.forces, fb.fixed, h=1.0 / r)
        res["seconds"] = round(time.time() - t0, 1)
        res["label"] = LABELS[name]
        res["solid_voxels"] = int(solid.sum())
        res["solid_volume_coarse_units"] = float(solid.sum() / r**3)
        res["solid_volume_mm3_scale_model"] = float(solid.sum() * (PITCH_MM / r) ** 3)
        res["infill_voxels"] = int((solid & ~anchor).sum())
        res["infill_fraction_of_envelope"] = float((solid & env_f & ~anchor).sum() / (env_f & ~anchor).sum())
        res["match"] = match[name]
        rows[name] = res
        print(f"  {name}: {res['compliance_per_case']} sum={res['compliance_sum']:.4f} ({res['seconds']}s)", flush=True)
    base = rows["solid"]
    for res in rows.values():
        res["compliance_sum_over_solid"] = res["compliance_sum"] / base["compliance_sum"]
        res["per_case_over_solid"] = [a / b for a, b in zip(res["compliance_per_case"], base["compliance_per_case"])]
    return rows, fields


def cstar_resolution(rho: float, sizes=(8, 12, 16, 24)) -> list[dict]:
    """Periodic C* of one gyroid cell at volume fraction ``rho`` against voxels per period."""
    from formfollowsforce.surfaces.homogenize import match_parameter

    out = []
    for n in sizes:
        _, cell, frac = match_parameter(lambda th, n=n: gyroid_infill((n,) * 3, n, th * n), rho, 0.01, 0.6, steps=30)
        hom = effective_stiffness(cell)
        c11, c12 = hom["C11"], hom["C12"]
        e100 = (c11 - c12) * (c11 + 2 * c12) / (c11 + c12)
        out.append({
            "voxels_per_period": n, "volume_fraction": frac,
            "C11": c11, "C12": c12, "C44": hom["C44"], "zener": hom["zener"],
            "E100": e100, "E100_over_rho_pow_2152": e100 / frac**N_GYROID,
        })
        print(f"  C* n={n}: rho={frac:.4f} E100={e100:.4f}", flush=True)
    return out


def figure_y_index(env_f: np.ndarray, anchor: np.ndarray) -> int:
    """Long-section plane: the y slice with the most envelope voxels."""
    return int(np.argmax((env_f & ~anchor).sum(axis=(0, 2))))


def redraw_figures() -> None:
    rec = json.loads((RESULTS / "round4_bridge.json").read_text())
    saved = np.load(RESULTS / "round4_bridge_fields.npz")
    shape = tuple(int(v) for v in saved["shape"])
    r = rec["refinement_r"]
    fields = {k: np.unpackbits(saved[k])[: int(np.prod(shape))].reshape(shape).astype(bool) for k in LABELS}
    passive = bridge(NELX, NELY, NELZ).passive_solid
    B = np.load(RESULTS / "bridge.npz")["xphys"] >= THRESHOLD
    members = B & ~passive
    envelope = (ndimage.binary_dilation(members) & ~passive) | members
    rows = rec["variants"]
    section_figure(
        FIGURES / "round4_bridge_sections.png",
        {k: (fields[k], f"{LABELS[k]}, C = {rows[k]['compliance_sum']:.3f}") for k in LABELS},
        r, figure_y_index(upsample(envelope, r), upsample(passive, r)),
    )
    compliance_figure(FIGURES / "round4_bridge_compliance.png", rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, default=4, help="fine voxels per coarse voxel edge")
    ap.add_argument("--period", type=float, default=12.0, help="lattice period in fine voxels")
    ap.add_argument("--sweep", default="3:12,3:8,2:6", help="extra r:period pairs, compliance only")
    ap.add_argument("--cstar-sizes", default="8,12,16,24", help="voxels per period for the C* table")
    ap.add_argument("--no-mesh", action="store_true")
    ap.add_argument("--figures-only", action="store_true", help="redraw figures from the saved fields and JSON")
    args = ap.parse_args()
    if args.figures_only:
        redraw_figures()
        return
    r, period = args.r, args.period
    t_start = time.time()
    B, passive, members, envelope, sig, sig_info = setup()
    rows, fields = run_config(r, period, B, passive, envelope, sig)
    shape = fields["solid"].shape
    anchor = upsample(passive, r)
    env_f = upsample(envelope, r)
    labels = LABELS
    best = min(rows, key=lambda k: rows[k]["compliance_sum"])
    best_lattice = min((k for k in rows if k != "solid"), key=lambda k: rows[k]["compliance_sum"])

    # Homogenized shortcut: periodic C* of the same gyroid (same period and thickness, same voxels).
    cell_n = int(round(period))
    if abs(cell_n - period) > 1e-9:
        raise ValueError("the homogenization check needs an integer period")
    cell = gyroid_infill((cell_n,) * 3, period, rows["gyroid"]["match"]["scale"])
    hom = effective_stiffness(cell)
    C_star = np.asarray(hom["C"])
    fb1 = fine_bridge(NELX, NELY, NELZ, 1)
    coarse_solid = solve_solid(B, fb1.forces, fb1.fixed, h=1.0)
    hom_res = homogenized(B, passive, envelope, C_star, fb1)
    homog = {
        "cell_voxels": cell_n,
        "cell_volume_fraction": float(cell.mean()),
        "C11": hom["C11"], "C12": hom["C12"], "C44": hom["C44"], "zener": hom["zener"],
        "min_eigenvalue": hom["min_eigenvalue"],
        "coarse_solid": {k: coarse_solid[k] for k in ("compliance_per_case", "compliance_sum")},
        "coarse_homogenized_gyroid": hom_res,
        "homogenized_ratio_over_coarse_solid": hom_res["compliance_sum"] / coarse_solid["compliance_sum"],
        "resolved_ratio_over_fine_solid": rows["gyroid"]["compliance_sum_over_solid"],
        "envelope_volume_fraction_of_resolved_gyroid": rows["gyroid"]["infill_fraction_of_envelope"],
    }
    print(f"  homogenized: {homog['homogenized_ratio_over_coarse_solid']:.3f} vs resolved {homog['resolved_ratio_over_fine_solid']:.3f}", flush=True)

    FIGURES.mkdir(parents=True, exist_ok=True)
    y_index = figure_y_index(env_f, anchor)
    section_figure(
        FIGURES / "round4_bridge_sections.png",
        {k: (fields[k], f"{labels[k]}, C = {rows[k]['compliance_sum']:.3f}") for k in fields},
        r, y_index,
    )
    compliance_figure(FIGURES / "round4_bridge_compliance.png", rows)
    np.savez_compressed(
        RESULTS / "round4_bridge_fields.npz",
        **{k: np.packbits(v.ravel()) for k, v in fields.items()},
        shape=np.array(shape),
    )

    meshes = {}
    if not args.no_mesh:
        from formfollowsforce.meshing import field_to_mesh, save_mesh, smooth_binary

        for name in dict.fromkeys([best, best_lattice]):
            mesh = field_to_mesh(smooth_binary(fields[name], 0.6), 0.5, PITCH_MM / r, outside=-0.1)
            stem = MODELS / f"bridge_round4_{name}_scale"
            meshes[name] = save_mesh(mesh, stem)
            meshes[name]["threemf"] = str(Path(meshes[name]["threemf"]).relative_to(ROOT))
            if name == best:
                meshes[name]["stl"] = str(Path(meshes[name]["stl"]).relative_to(ROOT))
            else:
                # A resolved lattice STL is tens of MB; the zipped 3MF carries the same triangles.
                stem.with_suffix(".stl").unlink()
                meshes[name]["stl"] = None
            print(f"  mesh {name}: {meshes[name]['faces']} faces, watertight={meshes[name]['watertight']}", flush=True)

    sweep = []
    for item in [t for t in args.sweep.split(",") if t]:
        rs, ps = item.split(":")
        srows, _ = run_config(int(rs), float(ps), B, passive, envelope, sig)
        sweep.append({
            "refinement_r": int(rs), "period_fine_voxels": float(ps),
            "period_mm": float(ps) * PITCH_MM / int(rs), "fine_pitch_mm": PITCH_MM / int(rs),
            "variants": {k: {kk: v[kk] for kk in ("compliance_per_case", "compliance_sum", "compliance_sum_over_solid", "solid_voxels", "match")} for k, v in srows.items()},
        })
    cstar = cstar_resolution(
        rows["gyroid"]["infill_fraction_of_envelope"], [int(v) for v in args.cstar_sizes.split(",") if v]
    )

    import scipy

    out = {
        "schema": "round4_bridge/1",
        "kind": "linear-elastic simulation; nothing printed or load-tested",
        "source_field": "results/bridge.npz xphys, cut at 0.3 (the reported binary in results/summary.json)",
        "units": "E = 1, nu = 0.3, total vertical force 1 per load case, coarse voxel = 1 length unit = 3 mm on the 240 mm scale model",
        "load_cases": list(LOAD_NAMES),
        "refinement_r": r,
        "fine_pitch_mm": PITCH_MM / r,
        "fine_shape": list(shape),
        "lattice_period_fine_voxels": period,
        "lattice_period_mm": period * PITCH_MM / r,
        "coarse": {
            "solid_voxels": int(B.sum()),
            "passive_voxels_kept_solid": int((B & passive).sum()),
            "member_voxels": int(members.sum()),
            "envelope_voxels": int(envelope.sum()),
            "envelope_rule": "members dilated by one coarse voxel across faces, outside deck and bearings",
            "member_volume_fraction_of_envelope": float(members.sum() / (envelope & ~passive).sum()),
        },
        "grading": {
            "signal": "max over the three load cases of element von Mises in the coarse solid design, nearest-member fill in the envelope, divided by the member median",
            "gyroid_thickness_multiplier": f"clip(s^{2 / (N_GYROID + 1):.3f}, 0.3, 3.0)",
            "grid_radius_multiplier": f"sqrt(clip(s^{2 / (N_GRID + 1):.3f}, 0.3, 3.0))",
            "exponent_rule": "local density proportional to strain-energy density^(1/(n+1)) with Gibson-Ashby n from docs/surfaces/lamp_and_modulus.md",
            **sig_info,
        },
        "variants": {k: {kk: vv for kk, vv in v.items()} for k, v in rows.items()},
        "best_overall": best,
        "best_lattice": best_lattice,
        "solid_wins": best == "solid",
        "homogenization_check": homog,
        "cstar_resolution": {
            "note": "periodic C* of one gyroid cell at the resolved gyroid's envelope volume fraction, against voxels per period; E100 from cubic C11, C12",
            "rows": cstar,
        },
        "sensitivity": sweep,
        "meshes": meshes,
        "seconds": round(time.time() - t_start, 1),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
    }
    (RESULTS / "round4_bridge.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"best={best} best_lattice={best_lattice} total {out['seconds']}s", flush=True)


if __name__ == "__main__":
    main()
