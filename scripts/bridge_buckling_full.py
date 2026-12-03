"""One-shot full-resolution bridge buckling. Writes /tmp/fff-buckle-result.txt."""

import time

import numpy as np

from formfollowsforce.buckling import critical_load_factor
from formfollowsforce.problems import bridge

br = (np.load("results/bridge.npz")["xphys"] >= 0.5).astype(float)
print("solid", int(br.sum()), "shape", br.shape, flush=True)
problem = bridge(*br.shape)
t0 = time.time()
out = critical_load_factor(br, problem.forces[:, 0], problem.fixed, n_modes=3)
print("seconds", round(time.time() - t0, 1), flush=True)
print("factor", out.get("load_factor"), "accepted", out.get("accepted_positive"), flush=True)
print("free", out.get("n_free"), "err", out.get("error"), flush=True)
kept = {k: out[k] for k in out if k != "eigenvalues"}
open("/tmp/fff-buckle-result.txt", "w").write(repr(kept))
