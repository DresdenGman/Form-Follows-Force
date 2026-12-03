"""Round-2 chair and bridge only.

Does not rebuild the lamp shade or the lattice coupon. Those stay as they
were so another branch can replace the TPMS module without a merge conflict.
The lamp *stand* is reanalyzed for volume match and buckling from the saved
density field.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from formfollowsforce.buckling import critical_load_factor
from formfollowsforce.fem3d import ndof
from formfollowsforce.portfolio import (
    _analyze_pair,
    _baseline_report,
    _emit_density_mesh,
    _history_csv,
    _markdown,
    _public_summary,
    _write,
    _write_numbers_tex,
)
from formfollowsforce.problems import (
    bridge,
    chair_bone,
    conventional_chair_3d,
    lamp_stand,
    match_solid_count,
    warren_truss,
)
from formfollowsforce.topopt import optimize, reanalyze
from formfollowsforce.viz import save_density, save_history, save_stress, write_animation


def _volume_block(opt_field: np.ndarray, baseline: np.ndarray, protected: np.ndarray) -> tuple[np.ndarray, dict]:
    target = int(np.count_nonzero(opt_field >= 0.5))
    matched, delta = match_solid_count(baseline, target, protected)
    info = {
        "optimized_solid_elements": target,
        "baseline_solid_elements": int(np.count_nonzero(matched >= 0.5)),
        "delta_elements": int(delta),
        "matched": int(delta) == 0,
        "optimized_volume_fraction": float((opt_field >= 0.5).mean()),
        "baseline_volume_fraction": float((matched >= 0.5).mean()),
    }
    return matched, info


def _cantilever_convergence() -> dict:
    """Fixed physical cantilever, three element sizes. E0 = 1, total tip load 1."""
    rows = []
    length, height, width = 1.0, 0.4, 0.4
    for nL in (10, 20, 40):
        h = length / nL
        nH = max(2, int(round(height / h)))
        nW = max(2, int(round(width / h)))
        # Even counts keep the multigrid path available; Jacobi is used either way.
        nelx, nely, nelz = nL - (nL % 2), nH - (nH % 2), nW - (nW % 2)
        h = length / nelx
        solid = np.ones((nelx, nely, nelz))
        # Stiffness of a unit-element mesh scales with element size h, so the
        # modulus passed to the unit-element kernel is E * h.
        moduli_scale = h
        n = ndof(nelx, nely, nelz)
        fixed = np.zeros(n, dtype=bool)
        ny, nz = nely + 1, nelz + 1
        for iy in range(nely + 1):
            for iz in range(nelz + 1):
                fixed[3 * (iy * nz + iz) : 3 * (iy * nz + iz) + 3] = True
        forces = np.zeros(n)
        tip = []
        for iy in range(nely + 1):
            for iz in range(nelz + 1):
                tip.append(nelx * ny * nz + iy * nz + iz)
        for nid in tip:
            forces[3 * nid + 2] = -1.0 / len(tip)
        report = reanalyze(solid, forces, fixed, threshold=None, penal=1.0, young=moduli_scale)
        rows.append(
            {
                "elements": [nelx, nely, nelz],
                "element_size": h,
                "ndof": int(n),
                "compliance": report["compliance"],
                "kind": "simulation",
                "note": "Solid cantilever, fixed physical size 1 x 0.4 x 0.4, total tip load 1, E0=1.",
            }
        )
        print("  convergence", rows[-1], flush=True)
    return {"cases": rows, "kind": "simulation"}


def _save_stress(path: Path, vm: np.ndarray, pitch: float) -> None:
    solid = np.isfinite(vm)
    vals = vm[np.isfinite(vm)]
    p95 = float(np.percentile(vals, 95)) if vals.size else 1.0
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, vm=vm.astype(np.float32), p95=np.float32(p95), pitch=np.float32(pitch))


def rebuild(root: Path) -> None:
    root = Path(root)
    results, media, models = root / "results", root / "media", root / "models"
    summary = json.loads((results / "summary.json").read_text())
    summary["round"] = 2

    print("== mesh convergence ==", flush=True)
    summary["mesh_convergence"] = _cantilever_convergence()

    print("== lamp stand volume + buckling (saved density, no shade rebuild) ==", flush=True)
    lamp = np.load(results / "lamp_stand.npz")
    shape = lamp["xphys"].shape
    problem = lamp_stand(*shape)
    opt_bin = (lamp["xphys"] >= 0.5).astype(float)
    protected = problem.passive_solid if problem.passive_solid is not None else np.zeros(shape, dtype=bool)
    matched, info = _volume_block(opt_bin, lamp["baseline"], protected)
    base = reanalyze(matched, problem.forces, problem.fixed, threshold=None, penal=1.0)
    opt = reanalyze(opt_bin, problem.forces, problem.fixed, threshold=None, penal=1.0)
    info["optimized_binary_compliance"] = opt["compliance"]
    info["baseline_compliance"] = base["compliance"]
    info["stiffness_ratio_baseline_over_optimized"] = base["compliance"] / opt["compliance"]
    info["source"] = "reanalysis of results/lamp_stand.npz; shade meshes were not regenerated"
    summary.setdefault("designs", {}).setdefault("lamp_stand", {})
    summary["designs"]["lamp_stand"]["volume_match"] = info
    summary["designs"]["lamp_stand"]["buckling"] = critical_load_factor(
        1e-9 + opt_bin * (1 - 1e-9), problem.forces[:, 0], problem.fixed
    )
    print("  lamp volume", info, flush=True)
    print("  lamp buckling", summary["designs"]["lamp_stand"]["buckling"].get("load_factor"), flush=True)

    print("== bone chair ==", flush=True)
    t0 = time.time()
    problem = chair_bone(36, 24, 48)
    res = optimize(
        problem.forces,
        problem.fixed,
        nelx=36,
        nely=24,
        nelz=48,
        volfrac=0.14,
        penal=3.0,
        rmin=1.8,
        filter_mode="robust",
        beta_max=16.0,
        eta_delta=0.12,
        maxiter=40,
        change_tol=0.02,
        store_every=2,
        passive_solid=problem.passive_solid,
        passive_void=problem.passive_void,
        mirror="y",
        verbose=True,
    )
    chair_seconds = time.time() - t0
    print(f"  chair done {res.iterations} iters in {chair_seconds:.1f}s c={res.compliance:.4g}", flush=True)
    pair = _analyze_pair(problem, res.xphys, "chair_bone")
    protected = problem.passive_solid
    opt_des = int(np.count_nonzero((pair["binary_field"] >= 0.5) & ~protected))
    rough = conventional_chair_3d(36, 24, 48, max(opt_des, 1), problem)
    matched, vinfo = _volume_block(pair["binary_field"], rough, protected)
    # conventional_chair_3d's target argument is ignored for the final count; trim exactly.
    base = _baseline_report(problem, matched)
    ratio = base["compliance"] / pair["binary"]["compliance"]
    summary["designs"]["chair_bone"] = {
        "optimization": res.summary(),
        "analysis": {k: v for k, v in pair.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in base.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": ratio,
        "uniform_compliance": res.history[0]["compliance"],
        "seconds": round(chair_seconds, 3),
        "elements": [36, 24, 48],
        "ndof": int(problem.forces.shape[0]),
        "volume_match": vinfo,
        "note": (
            "Robust projection (eroded objective, dilated volume, intermediate field meshed). "
            "One-element seating surface and one-element shoes; the back is designable. "
            "3-D linear elasticity, E0=1. Simulation only."
        ),
    }
    save_density(media / "fields" / "chair_bone_slices.png", res.xphys, "Bone chair, intermediate projection")
    save_stress(
        media / "fields" / "chair_bone_stress.png",
        pair["von_mises"],
        pair["binary_field"] > 0.5,
        "Bone chair von Mises, sit load, binary reanalysis",
    )
    save_history(media / "fields" / "chair_bone_history.png", res.history, "Bone chair")
    _history_csv(results / "chair_bone_history.csv", res.history)
    write_animation(res.frames, media / "animations" / "chair_bone.gif", media / "animations" / "chair_bone.mp4", fps=6)
    write_animation(res.frames, media / "animations" / "chair_convergence.gif", None, fps=6)
    np.savez_compressed(results / "chair_bone.npz", xphys=res.xphys, baseline=matched)
    pitch = 180.0 / 48
    _emit_density_mesh(
        models, media, summary, "chair_bone", res.xphys, matched, pitch, problem.passive_void,
        full_height_mm=820.0, title="Bone chair",
        threshold=float(pair["binary"]["threshold"] or 0.5),
    )
    _save_stress(results / "stress_chair_bone.npz", pair["von_mises"], pitch)
    print("  chair volume", vinfo, "ratio", ratio, flush=True)

    print("== bridge ==", flush=True)
    t0 = time.time()
    problem = bridge(80, 16, 24)
    resb = optimize(
        problem.forces,
        problem.fixed,
        nelx=80,
        nely=16,
        nelz=24,
        volfrac=0.16,
        penal=3.0,
        rmin=1.6,
        filter_mode="robust",
        beta_max=16.0,
        eta_delta=0.12,
        maxiter=32,
        change_tol=0.02,
        store_every=2,
        passive_solid=problem.passive_solid,
        mirror="y",
        verbose=True,
    )
    bridge_seconds = time.time() - t0
    print(f"  bridge done {resb.iterations} iters in {bridge_seconds:.1f}s c={resb.compliance:.4g}", flush=True)
    pairb = _analyze_pair(problem, resb.xphys, "bridge")
    target = int(np.count_nonzero(pairb["binary_field"] >= 0.5))
    warren, winfo = warren_truss(80, 16, 24, problem.passive_solid, target)
    # warren_truss already trims; reaffirm exactness
    warren, delta = match_solid_count(warren, target, problem.passive_solid)
    winfo["baseline_solid_elements"] = int(np.count_nonzero(warren >= 0.5))
    winfo["optimized_solid_elements"] = target
    winfo["delta_elements"] = int(delta)
    winfo["matched"] = int(delta) == 0
    winfo["optimized_volume_fraction"] = float((pairb["binary_field"] >= 0.5).mean())
    winfo["baseline_volume_fraction"] = float((warren >= 0.5).mean())
    baseb = _baseline_report(problem, warren)
    ratiob = baseb["compliance"] / pairb["binary"]["compliance"]
    summary["designs"]["bridge"] = {
        "optimization": resb.summary(),
        "analysis": {k: v for k, v in pairb.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in baseb.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": ratiob,
        "uniform_compliance": resb.history[0]["compliance"],
        "seconds": round(bridge_seconds, 3),
        "elements": [80, 16, 24],
        "ndof": int(problem.forces.shape[0]),
        "volume_match": winfo,
        "load_cases": list(problem.load_names),
        "note": (
            "Robust projection. One-element deck. Left abutment fixed, right abutment a roller. "
            "Load cases: uniform deck, half-span, midspan patch, each of total force 1. "
            "Baseline is a Warren truss trimmed to the same solid-element count. "
            "Scale-model study, not an engineered footbridge. Simulation only."
        ),
    }
    save_density(media / "fields" / "bridge_slices.png", resb.xphys, "Bridge, intermediate projection")
    save_stress(
        media / "fields" / "bridge_stress.png",
        pairb["von_mises"],
        pairb["binary_field"] > 0.5,
        "Bridge von Mises, uniform deck, binary reanalysis",
    )
    save_history(media / "fields" / "bridge_history.png", resb.history, "Bridge")
    _history_csv(results / "bridge_history.csv", resb.history)
    write_animation(resb.frames, media / "animations" / "bridge.gif", media / "animations" / "bridge.mp4", fps=6)
    np.savez_compressed(results / "bridge.npz", xphys=resb.xphys, baseline=warren)
    pitch = 240.0 / 80
    _emit_density_mesh(
        models, media, summary, "bridge", resb.xphys, warren, pitch, None,
        full_height_mm=pitch * 24 * (5000.0 / 240.0),
        title="Bridge",
        threshold=float(pairb["binary"]["threshold"] or 0.5),
    )
    summary["meshes"]["bridge"]["scale_span_mm"] = 240.0
    summary["meshes"]["bridge"]["concept_span_mm"] = 5000.0
    summary["meshes"]["bridge"]["scale_to_full_span"] = 5000.0 / 240.0
    import trimesh
    from formfollowsforce.meshing import save_mesh, scale_mesh

    summary["meshes"]["bridge"]["full"] = save_mesh(
        scale_mesh(trimesh.load(models / "bridge_scale.stl"), 5000.0 / 240.0),
        models / "bridge_full",
    )
    summary["meshes"]["bridge"]["scale_to_full"] = 5000.0 / 240.0
    _save_stress(results / "stress_bridge.npz", pairb["von_mises"], pitch)
    print("  bridge volume", winfo, "ratio", ratiob, flush=True)

    print("== bridge buckling on a 2x restriction ==", flush=True)
    coarse = pairb["binary_field"][::2, ::2, ::2]
    coarse = (coarse >= 0.5).astype(float)
    cproblem = bridge(*coarse.shape)
    # The restricted grid may not match bridge()'s even-size assumptions; bridge() accepts any size.
    summary["designs"]["bridge"]["buckling"] = critical_load_factor(
        1e-9 + coarse * (1 - 1e-9), cproblem.forces[:, 0], cproblem.fixed
    )
    summary["designs"]["bridge"]["buckling"]["mesh_note"] = (
        f"Uniform-deck load on the optimized layout restricted to {list(coarse.shape)} "
        "(every other element). The factor is for that mesh, not the 80×16×24 design mesh."
    )
    print("  bridge buckling", summary["designs"]["bridge"]["buckling"].get("load_factor"), flush=True)

    _write(results / "summary.json", _public_summary(summary))
    _write(results / "convergence.json", summary["mesh_convergence"])
    (results / "SUMMARY.md").write_text(_markdown(summary))
    _write_numbers_tex(results / "numbers.tex", summary)
    print("round 2 structures written", flush=True)


if __name__ == "__main__":
    rebuild(Path("/workspace"))
