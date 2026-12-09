import numpy as np
import pytest

from formfollowsforce.plate import flexural_rigidity, navier_patch, patch_load, plate_fd


def test_navier_uniform_square_plate_matches_timoshenko_table():
    # Simply supported square plate under uniform load (patch = whole plate):
    # w_max = 0.00406 q a^4 / D, M_max = 0.0479 q a^2 (Timoshenko & Woinowsky-Krieger, table 8).
    a, t, q = 400.0, 3.0, 0.01
    r = navier_patch(a, a, t, q * a * a, a / 2, a / 2, a, a, a / 2, a / 2)
    D = flexural_rigidity(t)
    assert r["w"] == pytest.approx(0.00406 * q * a**4 / D, rel=2e-3)
    assert r["mx"] == pytest.approx(0.0479 * q * a**2, rel=2e-3)


@pytest.mark.parametrize("centre,size,point", [((219.5, 195.0), (200.0, 200.0), (219.5, 195.0)),
                                               ((150.0, 120.0), (100.0, 80.0), (147.0, 117.0))])
def test_finite_differences_match_navier_for_a_patch_load(centre, size, point):
    a, b, t, P, h = 439.0, 390.0, 2.0, 1300.0, 2.5
    nx, ny = round(a / h), round(b / h)
    res = plate_fd(a, b, t, nx, ny, patch_load(a, b, nx, ny, P, "rect", centre, size))
    i, j = round(point[0] / (a / nx)), round(point[1] / (b / ny))
    ref = navier_patch(a, b, t, P, *centre, *size, i * a / nx, j * b / ny)
    assert res["w"][j, i] == pytest.approx(ref["w"], rel=5e-3)
    assert res["mx"][j, i] == pytest.approx(ref["mx"], rel=1e-2)
    assert res["my"][j, i] == pytest.approx(ref["my"], rel=1e-2)
    assert res["edge_total_n"] == pytest.approx(P)


def test_patch_load_sums_to_the_force_for_a_disc():
    f = patch_load(439.0, 390.0, 176, 156, 1300.0, "disc", (219.5, 170.0), 200.0)
    assert f.sum() == pytest.approx(1300.0)


def test_line_support_holds_the_plate_and_balances_the_load():
    a, b, t, P = 300.0, 200.0, 2.0, 1000.0
    nx, ny = 120, 80
    res = plate_fd(a, b, t, nx, ny, patch_load(a, b, nx, ny, P, "disc", (150.0, 100.0), 80.0), line_rows=(40,),
                   contact=False)
    assert np.abs(res["w"][40]).max() == 0.0
    assert res["line_total_n"] + res["edge_total_n"] == pytest.approx(P)
    assert res["line_total_n"] > 0.5 * P  # the load sits on the support


def test_one_sided_support_lets_go_where_the_plate_lifts():
    # Two support lines, the load outside them: the plate rocks over the nearer line, so a
    # two-sided support at the farther line would have to pull it down. A one-sided support
    # lets go there, and the plate rises off it.
    a, b, t, P = 300.0, 200.0, 2.0, 1000.0
    nx, ny = 120, 80
    load = patch_load(a, b, nx, ny, P, "disc", (150.0, 40.0), 60.0)
    both = plate_fd(a, b, t, nx, ny, load, line_rows=(30, 50), contact=False)
    one = plate_fd(a, b, t, nx, ny, load, line_rows=(30, 50), contact=True)
    assert min(both["line_reactions"][50]) < 0
    assert min(min(v) for v in one["line_reactions"].values()) >= 0
    assert one["contact_nodes"][50] < nx - 1
    assert one["w"][50].min() < 0  # lifted off where released (w positive is in the load direction)
    assert one["line_total_n"] + one["edge_total_n"] == pytest.approx(P)


def test_rolling_rib_balances_its_moment_and_matches_a_fixed_rib_under_a_centred_load():
    a, b, t, P = 300.0, 200.0, 2.0, 1000.0
    nx, ny = 60, 40
    rows, rocker = (16, 24), {16: -20.0, 24: 20.0}  # legs 20 mm either side of the bolt line at y = 100
    centred = patch_load(a, b, nx, ny, P, "disc", (150.0, 100.0), 80.0)
    fixed = plate_fd(a, b, t, nx, ny, centred, line_rows=rows)
    roll = plate_fd(a, b, t, nx, ny, centred, line_rows=rows, rocker=rocker)
    assert abs(roll["rib_roll_rad"]) < 1e-12
    assert roll["w"] == pytest.approx(fixed["w"], abs=1e-9)
    off = patch_load(a, b, nx, ny, P, "disc", (150.0, 60.0), 80.0)
    roll = plate_fd(a, b, t, nx, ny, off, line_rows=rows, rocker=rocker)
    moment = sum(roll["line_reactions"][j].sum() * e for j, e in rocker.items())
    assert abs(moment) < 1e-6 * P * 20.0
    assert min(min(v) for v in roll["line_reactions"].values()) >= 0
    assert roll["line_total_n"] + roll["edge_total_n"] == pytest.approx(P)
    # A rib free to roll supports the web less well than one held still.
    held = plate_fd(a, b, t, nx, ny, off, line_rows=rows)
    assert roll["von_mises"].max() > held["von_mises"].max()


def test_clamped_square_plate_matches_timoshenko_table():
    # Clamped square plate, uniform load: w_max = 0.00126 q a^4 / D and edge moment
    # -0.0513 q a^2 at the middle of each edge (Timoshenko & Woinowsky-Krieger, table 35).
    a, t, q, n = 400.0, 3.0, 0.01, 160
    res = plate_fd(a, a, t, n, n, patch_load(a, a, n, n, q * a * a, "rect", (a / 2, a / 2), (a, a)), edges="clamped")
    D = flexural_rigidity(t)
    assert res["w"].max() == pytest.approx(0.00126 * q * a**4 / D, rel=1e-2)
    assert res["my"][0, n // 2] == pytest.approx(-0.0513 * q * a**2, rel=2e-2)
