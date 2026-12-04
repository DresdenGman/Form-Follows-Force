"""Round 4 chair: the backrest panel and the matched baseline helper."""

import numpy as np

from formfollowsforce.binarize import load_path_report
from formfollowsforce.problems import chair_bone, conventional_chair_3d, grow_to_solid_count


def test_backrest_pad_puts_every_lean_node_on_material():
    plain = chair_bone(24, 16, 32)
    padded = chair_bone(24, 16, 32, backrest_pad=True)
    # Same loads and supports; only the passive panel is new.
    assert np.array_equal(plain.forces, padded.forces)
    assert np.array_equal(plain.fixed, padded.fixed)
    assert np.all(padded.passive_solid[plain.passive_solid])
    assert int(padded.passive_solid.sum()) > int(plain.passive_solid.sum())
    assert not np.any(padded.passive_solid & padded.passive_void)
    report = load_path_report(padded.passive_solid.astype(float), padded.forces, padded.fixed)
    assert report["cases"][1]["loaded_nodes_off_solid"] == 0
    # A panel only one element thick in depth.
    added = padded.passive_solid & ~plain.passive_solid
    assert len(np.unique(np.argwhere(added)[:, 0])) == 1


def test_grow_to_solid_count_matches_a_larger_target():
    problem = chair_bone(24, 16, 32, backrest_pad=True)
    rough = conventional_chair_3d(24, 16, 32, 10, problem)
    target = int(rough.sum()) + 800
    field, delta, layers = grow_to_solid_count(rough, target, ~problem.passive_void, problem.passive_solid)
    assert delta == 0
    assert layers >= 1
    assert int(field.sum()) == target
    assert not np.any(field[problem.passive_void] > 0.5)
    assert np.all(field[problem.passive_solid] > 0.5)


def test_round3_baseline_is_regenerated_bit_for_bit():
    """scripts/round3.py's baseline construction rebuilds the stored round-3 baseline."""
    from pathlib import Path

    stored = np.load(Path(__file__).resolve().parents[1] / "results" / "chair_bone.npz")
    field, baseline = stored["binary"], stored["baseline"]
    problem = chair_bone(*field.shape)
    opt_des = int(np.count_nonzero((field >= 0.5) & ~problem.passive_solid))
    rough = conventional_chair_3d(*field.shape, opt_des, problem)
    rebuilt, delta, layers = grow_to_solid_count(rough, int(field.sum()), ~problem.passive_void, problem.passive_solid)
    assert delta == 0 and layers == 2
    assert np.array_equal(rebuilt >= 0.5, baseline >= 0.5)
