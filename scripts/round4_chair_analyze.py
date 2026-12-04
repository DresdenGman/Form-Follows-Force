"""Round 4, step 2: binarize the finer chair, match a baseline, scale to units.

Reads results/chair_bone_round4_opt.npz from scripts/round4_chair_optimize.py.
Writes results/round4_chair.json, results/chair_bone_round4.npz,
results/stress_chair_bone_round4.npz, the round-4 chair meshes, field plots,
and the convergence animation. Round-3 files are read, never overwritten.

Every number is a linear-elastic simulation. UltiMaker PLA 3250 MPa is the
datasheet XY modulus, not a measurement of these parts.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy import ndimage
from skimage.morphology import skeletonize

from formfollowsforce.binarize import load_path_report, select_binary
from formfollowsforce.buckling import critical_load_factor
from formfollowsforce.geometry import mesh_from_density
from formfollowsforce.meshing import save_mesh, scale_mesh
from formfollowsforce.problems import chair_bone, conventional_chair_3d, grow_to_solid_count, match_solid_count
from formfollowsforce.topopt import reanalyze
from formfollowsforce.units import G, PLA, scale_3d
from formfollowsforce.viz import save_density, save_history, save_stress, write_animation

ROOT = Path(__file__).resolve().parents[1]
RESULTS, MEDIA, MODELS = ROOT / "results", ROOT / "media", ROOT / "models"
HEIGHT_MM = 180.0
FORCE_N = 2.0 * G  # 2000 g on the seat, sit case


def member_thickness_mm(field: np.ndarray, pitch_mm: float) -> dict:
    """Local member thickness on the medial skeleton: 2 * EDT - 1 voxels, in mm.

    A one-voxel plate reads 1 voxel, a three-voxel bar 3. Voxel units, so this
    is a coarse reading of the grid the solver saw, not of the smoothed mesh.
    """
    solid = np.asarray(field) >= 0.5
    edt = ndimage.distance_transform_edt(np.pad(solid, 1))[1:-1, 1:-1, 1:-1]
    skel = skeletonize(solid)
    t = (2.0 * edt[skel > 0] - 1.0) * pitch_mm
    return {
        "median_mm": float(np.median(t)),
        "p10_mm": float(np.percentile(t, 10)),
        "p90_mm": float(np.percentile(t, 90)),
        "max_mm": float(t.max()),
        "skeleton_voxels": int((skel > 0).sum()),
        "method": "2*EDT-1 voxels on the 3-D medial skeleton (skimage.skeletonize), times the pitch",
    }


def sit_compliance(field, forces, fixed) -> float:
    r = reanalyze(field, forces[:, 0], fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")
    return r["compliance"]


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default="", help="read chair_bone_round4_<tag>_opt.* and write *_<tag> outputs")
    parser.add_argument(
        "--match-volume-cm3",
        type=float,
        default=None,
        help="trim or grow the binary field to the nearest element count of this solid volume",
    )
    args = parser.parse_args()
    stem = "chair_bone_round4" + (f"_{args.tag}" if args.tag else "")
    json_name = "round4_chair" + (f"_{args.tag}" if args.tag else "") + ".json"
    t0 = time.time()
    opt = np.load(RESULTS / f"{stem}_opt.npz")
    meta = json.loads((RESULTS / f"{stem}_opt.json").read_text())
    xphys = opt["xphys"]
    shape = tuple(xphys.shape)
    problem = chair_bone(*shape, backrest_pad=True)
    pitch = HEIGHT_MM / shape[2]
    intermediate = float(meta["optimization"]["compliance_final"])
    print(f"round 4 grid {shape}, pitch {pitch:.4f} mm, intermediate c={intermediate:.5g}", flush=True)

    # 1. Binary field with a load-path check. No dilation is applied unless every
    #    plain threshold is a hinge; that would be reported.
    chosen = select_binary(xphys, problem.forces, problem.fixed, intermediate, precond="amg")
    if not chosen["ok"]:
        raise SystemExit(f"no binary field kept the load path: {chosen}")
    field = chosen["field"]
    volume_match = None
    if args.match_volume_cm3 is not None:
        # Nearest whole-element count to the requested solid volume. A short field
        # grows by whole face layers inside the non-void region. A long one is cut at a
        # higher threshold of the same intermediate field (the threshold whose solid
        # count first reaches the target), and only the tie remainder is trimmed from
        # buried voxels. Peeling the whole excess from buried voxels instead leaves
        # checkerboard porosity in the thick parts, which is a trimming artifact and
        # not the optimized shape. The change is reported.
        target = int(round(args.match_volume_cm3 * 1e3 / pitch**3))
        before = int(field.sum())
        match_threshold = chosen["threshold"]
        tie_trim = 0
        if before < target:
            field, vdelta, vlayers = grow_to_solid_count(field, target, ~problem.passive_void, problem.passive_solid)
        else:
            match_threshold = float(np.sort(xphys.ravel())[::-1][target - 1])
            cut = np.where(xphys >= match_threshold, 1.0, 0.0)
            field, vdelta = match_solid_count(cut, target, problem.passive_solid)
            tie_trim = int(cut.sum()) - int(np.asarray(field).sum())
            vlayers = 0
        field = field.astype(float)
        path = load_path_report(field, problem.forces, problem.fixed)
        if not path["ok"]:
            raise SystemExit(f"volume-matched field lost the load path: {path}")
        volume_match = {
            "target_volume_cm3": args.match_volume_cm3,
            "target_solid_elements": target,
            "solid_elements_at_selected_threshold": before,
            "threshold": match_threshold,
            "solid_elements_after": int(field.sum()),
            "delta_elements": int(vdelta),
            "tie_elements_trimmed": tie_trim,
            "layers_grown": int(vlayers),
            "load_path_after": path["ok"],
        }
        print(f"  volume match {volume_match}", flush=True)
    binary = reanalyze(field, problem.forces, problem.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")
    n_solid = int(field.sum())
    t_used = volume_match["threshold"] if volume_match else chosen["threshold"]
    print(f"  binary t={t_used:.4g} dilated={chosen['dilated']} solids={n_solid} c={binary['compliance']:.5g}", flush=True)

    # 2. Conventional four-leg frame, thickened layer by layer, trimmed to the same solid count.
    protected = problem.passive_solid
    allowed = ~problem.passive_void
    # Same construction as round 3: conventional_chair_3d at the designable solid count,
    # then whole face layers inside the non-void region until the count is reached, then
    # trimmed from buried voxels farthest from the center. For the 0.14 run the frame
    # already exceeds the count (0 layers); the equal-volume run needs layers.
    rough = conventional_chair_3d(*shape, int(np.count_nonzero(field[~protected])), problem)
    base_field, delta, layers = grow_to_solid_count(rough, n_solid, allowed, protected)
    base_path = load_path_report(base_field, problem.forces, problem.fixed)
    base = reanalyze(base_field, problem.forces, problem.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")
    ratio = base["compliance"] / binary["compliance"]
    print(f"  baseline solids={int(base_field.sum())} delta={delta} layers={layers} c={base['compliance']:.5g} ratio={ratio:.4g}", flush=True)

    # 3. Units: sit case only, as in round 3.
    sit = sit_compliance(field, problem.forces, problem.fixed)
    print("  buckling (solid skeleton, sit load)", flush=True)
    tb = time.time()
    try:
        buckle = critical_load_factor(field, problem.forces[:, 0], problem.fixed, n_modes=3)
    except MemoryError as exc:  # pragma: no cover - machine dependent
        buckle = {"converged": False, "load_factor": None, "error": f"MemoryError: {exc}"}
    buckle["seconds"] = round(time.time() - tb, 1)
    dim = scale_3d(
        compliance=sit,
        p95_von_mises=binary["p95_von_mises_solid"],
        load_factor=buckle.get("load_factor"),
        element_size_m=pitch * 1e-3,
        force_n=FORCE_N,
    )
    dim["compliance_sit"] = sit
    dim["load"] = "2000 g on the seat, sit load case only, scale model"
    print(f"  sit c={sit:.6g} deflection={dim['deflection_mm']:.3g} mm buckling={dim['buckling_load_factor']}", flush=True)

    # 4. Round 3 on the same physical footing (its own grid, read from the repo).
    r3 = np.load(RESULTS / "chair_bone.npz")
    r3_field = r3["binary"]
    r3_problem = chair_bone(*r3_field.shape)
    r3_pitch = HEIGHT_MM / r3_field.shape[2]
    r3_sit = sit_compliance(r3_field, r3_problem.forces, r3_problem.fixed)
    r3_dim = scale_3d(compliance=r3_sit, p95_von_mises=0.0, load_factor=None, element_size_m=r3_pitch * 1e-3, force_n=FORCE_N)

    def physical(fld, p, defl):
        vol = float(fld.sum()) * p**3
        return {
            "solid_elements": int(fld.sum()),
            "pitch_mm": p,
            "solid_volume_cm3": vol / 1e3,
            "sit_deflection_mm": defl,
            "stiffness_n_per_mm": FORCE_N / defl,
            "stiffness_per_volume_n_per_mm_per_cm3": FORCE_N / defl / (vol / 1e3),
            "thickness": member_thickness_mm(fld, p),
        }

    compare = {
        "round3": physical(r3_field, r3_pitch, r3_dim["deflection_mm"]),
        "round4": physical(field, pitch, dim["deflection_mm"]),
        "note": (
            "Different grids, same 135 x 90 x 180 mm domain, same loads. Volume is the voxel "
            "solid volume the solver saw, not a weighed print. Stiffness is 2000 g over the "
            "simulated sit deflection."
        ),
    }
    compare["round4_over_round3"] = {
        k: compare["round4"][k] / compare["round3"][k]
        for k in ("solid_volume_cm3", "sit_deflection_mm", "stiffness_n_per_mm", "stiffness_per_volume_n_per_mm_per_cm3")
    }
    compare["round4_over_round3"]["median_thickness"] = (
        compare["round4"]["thickness"]["median_mm"] / compare["round3"]["thickness"]["median_mm"]
    )
    print("  compare", json.dumps(compare["round4_over_round3"]), flush=True)

    # 5. Files.
    np.savez_compressed(RESULTS / f"{stem}.npz", xphys=xphys, binary=field, baseline=base_field)
    np.savez_compressed(
        RESULTS / f"stress_{stem}.npz",
        vm=binary["von_mises"].astype(np.float32),
        p95=np.float32(binary["p95_von_mises_solid"]),
        pitch=np.float32(pitch),
        p95_mpa=np.float32(dim["p95_von_mises_mpa"]),
        unit=np.array("MPa"),
    )
    mesh = mesh_from_density(field, pitch, threshold=0.5, void=problem.passive_void, sigma=0.4)
    base_mesh = mesh_from_density(base_field, pitch, threshold=0.5, void=problem.passive_void, sigma=0.4)
    save_mesh(mesh, MODELS / f"{stem}_scale")
    save_mesh(base_mesh, MODELS / f"{stem}_baseline_scale")
    height = float(mesh.bounds[1, 2] - mesh.bounds[0, 2])
    save_mesh(scale_mesh(mesh, 820.0 / max(height, 1e-9)), MODELS / f"{stem}_full")
    fields = MEDIA / "fields"
    save_density(fields / f"{stem}_slices.png", field, "Bone chair round 4, binary")
    save_stress(fields / f"{stem}_stress.png", binary["von_mises"], field > 0.5, "Bone chair round 4 von Mises, binary, both cases")
    history = []
    import csv

    with open(RESULTS / f"{stem}_history.csv") as fh:
        for row in csv.DictReader(fh):
            history.append({k: float(v) for k, v in row.items()})
    save_history(fields / f"{stem}_history.png", history, "Bone chair, round 4")
    frames = [f for f in opt["frames"]]
    write_animation(frames, MEDIA / "animations" / f"{stem}.gif", MEDIA / "animations" / f"{stem}.mp4", fps=6)

    out = {
        "label": "simulation",
        "grid": list(shape),
        "pitch_mm": pitch,
        "optimization": meta,
        "binary": {
            "threshold": t_used,
            "load_path_threshold_selected": chosen["threshold"],
            "dilated": chosen["dilated"],
            "compliance": binary["compliance"],
            "intermediate_compliance": intermediate,
            "binary_over_intermediate": binary["compliance"] / intermediate,
            "solid_elements": n_solid,
            "volume_fraction_of_grid": binary["volume_fraction"],
            "p95_von_mises_solid": binary["p95_von_mises_solid"],
            "trials": chosen["trials"],
        },
        "baseline": {
            "kind": "conventional four-leg frame (conventional_chair_3d), thickened by whole face layers inside the non-void region, trimmed to the same solid count",
            "layers_added": layers,
            "compliance": base["compliance"],
            "solid_elements": int(base_field.sum()),
            "delta_elements": int(delta),
            "matched": int(delta) == 0,
            "load_path": base_path["ok"],
        },
        "stiffness_ratio_baseline_over_optimized_binary": ratio,
        "buckling": buckle,
        "dimensional": dim,
        "material": {"name": PLA["name"], "young_mpa": PLA["young_pa"] / 1e6, "note": "datasheet XY modulus, not measured"},
        "round3_vs_round4": compare,
        "volume_match": volume_match,
        "seconds_analysis": round(time.time() - t0, 1),
    }
    (RESULTS / json_name).write_text(json.dumps(out, indent=2, default=str))
    print(f"written in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
