"""Round-4 follow-up check: the round-3 chair re-solved on the round-4 grid (sit case). Simulation only."""
import json, sys
import numpy as np
from formfollowsforce.problems import chair_bone
from formfollowsforce.topopt import reanalyze
from formfollowsforce.binarize import load_path_report
root = sys.argv[1] if len(sys.argv) > 1 else str(__import__("pathlib").Path(__file__).resolve().parents[1])
r3 = np.load(f"{root}/results/chair_bone.npz")["binary"] >= 0.5
shape = (48, 32, 64)
idx = [np.minimum((np.arange(n) + 0.5) * m / n, m - 1).astype(int) for n, m in zip(shape, r3.shape)]
fine = r3[np.ix_(*idx)].astype(float)
pr = chair_bone(*shape)
void_overlap = int((fine > 0.5)[pr.passive_void].sum())  # kept: the voids only constrain optimization
fine[pr.passive_solid] = 1.0
h, F, E = 180.0 / 64, 19.6133, 3250.0
c = reanalyze(fine, pr.forces[:, 0], pr.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")["compliance"]
out = {
    "method": "round-3 binary field resampled nearest-neighbor from 36x24x48 to 48x32x64, passive solid of chair_bone(48,32,64) added; passive void NOT applied, so the geometry is the round-3 object",
    "solid_elements": int(fine.sum()),
    "voxels_in_fine_passive_void_kept": void_overlap,
    "solid_volume_cm3": float(fine.sum() * h**3 / 1e3),
    "load_path_ok": bool(load_path_report(fine, pr.forces, pr.fixed)["ok"]),
    "sit_compliance": c,
    "sit_deflection_mm": c * F / (E * h),
}
print(json.dumps(out, indent=2))
json.dump(out, open(f"{root}/results/chair_round3_on_round4_grid.json", "w"), indent=2)
