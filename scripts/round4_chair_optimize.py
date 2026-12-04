"""Round 4, step 1: a finer, thinner bone chair.

Same chair problem and the same 135 x 90 x 180 mm scale domain as rounds 2-3,
on a 48 x 32 x 64 grid (pitch 2.8125 mm instead of 3.75 mm). The round-3 chair
started from a one-voxel dilation of the round-2 field, which is why it reads
as a thick frame. This run starts from uniform gray instead, with a robust
(eroded / intermediate / dilated) projection whose beta is continued from 1 to
16, so the length scale comes from the filter and the projection rather than
from a dilation after the fact.

One change to the problem: a one-element passive backrest panel under the
lean load (``chair_bone(..., backrest_pad=True)``), the counterpart of the
one-element seating surface. Without it a slender back post leaves most of the
lean-load nodes off the solid, every threshold fails the load-path check, and
the only way back is the dilation that made round 3 thick. The sit case is
unchanged.

Writes results/chair_bone_round4_opt.npz (fields + frames) and
results/chair_bone_round4_history.csv. The binary field, the matched baseline,
units, and pictures are made by scripts/round4_chair_analyze.py.

Simulation only. Nothing here was printed or measured.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np

from formfollowsforce.problems import chair_bone
from formfollowsforce.topopt import optimize

ROOT = Path(__file__).resolve().parents[1]

SHAPE = (48, 32, 64)
PARAMS = dict(
    volfrac=0.14,  # dilated-field budget on designable cells, as in round 2
    penal=3.0,
    rmin=2.4,  # elements; 2.4 x 2.8125 mm = 6.75 mm, the same physical radius as round 2
    filter_mode="robust",
    beta0=1.0,
    beta_max=16.0,
    beta_every=12,
    eta_delta=0.12,
    maxiter=100,
    change_tol=0.01,
    move=0.1,
    mirror="y",
    precond="amg",
    store_every=2,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--maxiter", type=int, default=PARAMS["maxiter"])
    parser.add_argument("--volfrac", type=float, default=PARAMS["volfrac"])
    parser.add_argument("--tag", default="", help="suffix for the output files, e.g. 'equalvol'")
    args = parser.parse_args()
    params = dict(PARAMS, maxiter=args.maxiter, volfrac=args.volfrac)
    stem = "chair_bone_round4" + (f"_{args.tag}" if args.tag else "")

    problem = chair_bone(*SHAPE, backrest_pad=True)
    print(f"chair_bone {SHAPE} ndof={problem.forces.shape[0]} params={params}", flush=True)
    t0 = time.time()
    res = optimize(
        problem.forces,
        problem.fixed,
        nelx=SHAPE[0],
        nely=SHAPE[1],
        nelz=SHAPE[2],
        passive_solid=problem.passive_solid,
        passive_void=problem.passive_void,
        verbose=True,
        **params,
    )
    seconds = time.time() - t0
    print(f"done {res.iterations} iterations in {seconds:.0f}s, intermediate c={res.compliance:.6g}", flush=True)

    results = ROOT / "results"
    np.savez_compressed(
        results / f"{stem}_opt.npz",
        xphys=res.xphys,
        x=res.x,
        frames=np.asarray(res.frames, dtype=np.float32),
    )
    with open(results / f"{stem}_history.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(res.history[0].keys()))
        writer.writeheader()
        writer.writerows(res.history)
    meta = {
        "shape": list(SHAPE),
        "params": params,
        "seconds": round(seconds, 1),
        "ndof": int(problem.forces.shape[0]),
        "optimization": res.summary(),
        "uniform_compliance": res.history[0]["compliance"],
    }
    (results / f"{stem}_opt.json").write_text(json.dumps(meta, indent=2, default=str))


if __name__ == "__main__":
    main()
