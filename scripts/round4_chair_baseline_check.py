"""Round-4 follow-up check. Compliance of the conventional frames before the buried-voxel trim (no perforation, more material)."""
import json
import sys

import numpy as np
from scipy import ndimage

from formfollowsforce.problems import chair_bone, conventional_chair_3d
from formfollowsforce.topopt import reanalyze

root = sys.argv[1] if len(sys.argv) > 1 else str(__import__("pathlib").Path(__file__).resolve().parents[1])
out = {}
cases = [
    ("round3", f"{root}/results/chair_bone.npz", False),
    ("round4", f"{root}/results/chair_bone_round4.npz", True),
    ("round4_equalvol", f"{root}/results/chair_bone_round4_equalvol.npz", True),
]
for name, path, pad in cases:
    d = np.load(path)
    f = d["binary"] >= 0.5
    pr = chair_bone(*f.shape, backrest_pad=pad)
    target = int(f.sum())
    frame = conventional_chair_3d(*f.shape, int(np.count_nonzero(f & ~pr.passive_solid)), pr) >= 0.5
    struct = ndimage.generate_binary_structure(3, 1)
    layers = 0
    while int(frame.sum()) < target:
        frame = (ndimage.binary_dilation(frame, structure=struct) & ~pr.passive_void) | frame
        layers += 1
    opt = reanalyze(f.astype(float), pr.forces, pr.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")["compliance"]
    trimmed = reanalyze((d["baseline"] >= 0.5).astype(float), pr.forces, pr.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")["compliance"]
    full = reanalyze(frame.astype(float), pr.forces, pr.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")["compliance"]
    out[name] = {
        "optimized_solids": target,
        "optimized_compliance": opt,
        "trimmed_baseline_compliance": trimmed,
        "ratio_trimmed": trimmed / opt,
        "untrimmed_frame_solids": int(frame.sum()),
        "untrimmed_frame_layers": layers,
        "untrimmed_frame_compliance": full,
        "ratio_untrimmed_lower_bound": full / opt,
    }
    print(name, json.dumps(out[name]), flush=True)
json.dump(out, open(f"{root}/results/chair_baseline_untrimmed_check.json", "w"), indent=2)
