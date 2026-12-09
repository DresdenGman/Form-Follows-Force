import numpy as np
import pytest

from formfollowsforce.joints import (
    BOLT_D0,
    bearing_resistance,
    bolt_group_forces,
    cut_holes,
    edge_distance,
    formed_growth,
    hole_bearing_loads,
    node_xy,
    preload,
    shear_resistance,
    slip_resistance,
    solid_nodes,
    solid_plate_fe,
    tightening_torque,
)


def test_bolt_group_shares_a_centred_force_equally_and_balances_a_moment():
    bolts = np.array([[0.0, 0.0], [100.0, 0.0], [200.0, 0.0]])
    f = bolt_group_forces(bolts, [0.0, -300.0], [100.0, 0.0])
    assert np.allclose(f, [[0.0, -100.0]] * 3)
    # Off-centre: forces still sum to the load, and moments about any point balance.
    F, P = np.array([40.0, -650.0]), np.array([255.0, 12.5])
    f = bolt_group_forces(bolts, F, P)
    assert np.allclose(f.sum(0), F)
    m_bolts = np.sum(bolts[:, 0] * f[:, 1] - bolts[:, 1] * f[:, 0])
    assert np.isclose(m_bolts, P[0] * F[1] - P[1] * F[0])
    # The bolt nearest the load takes the most.
    assert np.argmax(np.hypot(*f.T)) == 2


def test_en1993_resistances_of_an_m6_8_8_bolt():
    assert np.isclose(shear_resistance(), 0.6 * 800 * 20.1 / 1.25)  # 7.72 kN
    assert np.isclose(preload(), 0.7 * 800 * 20.1)  # 11.26 kN
    assert np.isclose(slip_resistance(), 0.2 * preload() / 1.1)
    assert 12.0 < tightening_torque() < 15.0  # N m, k = 0.2
    # Bearing: e = 12.5 mm in 5 mm S235 -> k1 = 2.5, alpha_b = 12.5 / 19.8.
    assert np.isclose(bearing_resistance(12.5, 5.0), 2.5 * (12.5 / (3 * 6.6)) * 360 * 6 * 5 / 1.25)
    # Below the EN 1993-1-8 minimum edge distance the resistance falls, and never goes negative.
    assert bearing_resistance(1.0, 5.0) == 0.0
    assert bearing_resistance(8.0, 5.0) < bearing_resistance(12.0, 5.0)


def test_solid_plate_fe_matches_a_cantilever_and_returns_the_reaction():
    h, L, b, t, P = 1.0, 200.0, 20.0, 5.0, 100.0
    solid = np.ones((int(b / h), int(L / h)), dtype=bool)
    ny = solid.shape[0]
    fixed = {iy: (True, True) for iy in range(ny + 1)}  # x = 0 column (node id = ix * (ny + 1) + iy)
    tip = np.array([int(L / h) * (ny + 1) + iy for iy in range(ny + 1)])
    r = solid_plate_fe(solid, h, t, [(tip, np.tile([0.0, -P / len(tip)], (len(tip), 1)))], fixed)
    I = t * b**3 / 12
    w_beam = P * L**3 / (3 * 210_000 * I)
    w_fe = -r["U_mm"][2 * tip + 1, 0].mean()
    assert abs(w_fe / w_beam - 1) < 0.05  # bilinear quads are slightly stiff; shear adds a little
    assert np.isclose(r["reactions"][1::2, 0].sum(), P)
    # Bending stress at mid-span (away from the clamped root), one half element in from the fibre.
    sx = np.abs(r["stress"][0, :, int(L / 2 / h), 0]).max()
    assert abs(sx / (P * (L / 2 - h / 2) * (b / 2 - h / 2) / I) - 1) < 0.02


def test_hole_in_a_strip_under_tension_matches_the_finite_width_stress_concentration():
    # Open hole, d / W = 0.22: Kt on the net section 3 - 3.14 r + 3.667 r^2 - 1.527 r^3 = 2.47
    # (Heywood's fit, as given in Peterson's Stress Concentration Factors), 3.17 on the gross
    # stress. On a 0.25 mm pixel raster the element-centre peak lands within 10% of that. Finer
    # pixels do not converge: at 0.1 mm the staircase edge overshoots (about 3.7), so the
    # chair's holes are checked at 0.25 mm and this test is the calibration.
    h, W, L, t, sig = 0.25, 30.0, 60.0, 1.0, 10.0
    solid = cut_holes(np.ones((int(W / h), int(L / h)), dtype=bool), h, [(L / 2, W / 2)])
    ny, nx = solid.shape
    left = np.arange(ny + 1)
    right = nx * (ny + 1) + np.arange(ny + 1)
    fixed = {int(n): (True, False) for n in left}
    fixed[int(ny // 2)] = (True, True)
    f = np.zeros((len(right), 2))
    f[:, 0] = sig * W * t / ny
    f[[0, -1], 0] /= 2
    r = solid_plate_fe(solid, h, t, [(right, f)], fixed)
    sx = r["stress"][0, ..., 0]
    far = sx[:, int(8 / h)].mean()
    assert abs(far / sig - 1) < 0.01
    ratio = 6.6 / W
    kt_gross = (3 - 3.14 * ratio + 3.667 * ratio**2 - 1.527 * ratio**3) / (1 - ratio)
    assert abs(sx.max() / sig / kt_gross - 1) < 0.10


def test_hole_bearing_loads_sum_to_the_bolt_force_and_sit_on_the_loaded_side():
    h = 0.5
    solid = cut_holes(np.ones((80, 80), dtype=bool), h, [(20.0, 20.0)])
    nodes, f = hole_bearing_loads(solid, h, (20.0, 20.0), (0.0, -300.0))
    assert np.allclose(f.sum(0), [0.0, -300.0])
    xy = node_xy(nodes, solid.shape[0], h)
    assert (xy[:, 1] <= 20.0 + 1e-9).all()  # the bolt pushes down, on the lower half of the hole
    assert np.all(np.hypot(xy[:, 0] - 20.0, xy[:, 1] - 20.0) <= BOLT_D0 / 2 + 0.75 * h + 1e-9)
    assert solid_nodes(solid)[nodes].all()


def test_edge_distance_and_bend_growth():
    h = 0.5
    solid = np.ones((50, 100), dtype=bool)  # 50 x 25 mm
    assert abs(edge_distance(solid, h, (25.0, 12.5)) - 12.5) <= h
    assert formed_growth(0.4, 2) == pytest.approx(0.4)
    assert formed_growth(0.4, 1) == pytest.approx(0.2)
