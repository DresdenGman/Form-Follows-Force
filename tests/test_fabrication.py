"""Round 5: the laser-cut steel side plate. Units, loads, geometry, and file output."""

import numpy as np
import pytest

from formfollowsforce import fem2d
from formfollowsforce.fabrication import (
    EN12520_BACK_N,
    EN12520_FRONT_EDGE_N,
    EN12520_SEAT_N,
    STEEL_E_MPA,
    ChairGeometry,
    Member,
    PlateProblem,
    analyze_plate,
    cut_metrics,
    extract_members,
    match_area,
    match_area_per_member,
    member_buckling,
    outline_polygons,
    polygon_area,
    rasterize_members,
    side_plate_problem,
    write_dxf,
)
from formfollowsforce.problems import LinearProblem


def _cantilever(L=400.0, b=40.0, h=5.0, P=100.0):
    nelx, nely = int(L / h), int(b / h)
    n = fem2d.ndof(nelx, nely)
    fixed = np.zeros(n, bool)
    F = np.zeros((n, 1))
    for iy in range(nely + 1):
        nid = fem2d.node_index(0, iy, nely)
        fixed[2 * nid] = fixed[2 * nid + 1] = True
        F[2 * fem2d.node_index(nelx, iy, nely) + 1, 0] = -P / (nely + 1)
    pp = PlateProblem(LinearProblem(F, fixed, None, None, nelx=nelx, nely=nely), ChairGeometry(), h, ("tip",))
    return pp, nelx, nely


def test_steel_plate_units_match_beam_theory():
    L, b, t, P = 400.0, 40.0, 6.0, 100.0
    pp, nelx, nely = _cantilever(L, b, 5.0, P)
    r = analyze_plate(np.ones((nely, nelx)), pp, t)
    tip = -r["U_mm"][2 * fem2d.node_index(nelx, nely // 2, nely) + 1, 0]
    I = t * b**3 / 12
    assert abs(tip / (P * L**3 / (3 * STEEL_E_MPA * I)) - 1) < 0.02
    # Bending stress at the root, element centers 2.5 mm inside the fiber.
    sx = np.abs(r["stress"][0][..., 0][:, 0]).max()
    expected = P * L * (b / 2 - 2.5) / I
    assert abs(sx / expected - 1) < 0.05
    # Mass: 400 x 40 x 6 mm of steel at 7850 kg/m^3.
    assert abs(r["mass_kg_per_plate"] - 400 * 40 * 6 * 1e-9 * 7850) < 1e-9


def test_side_plate_loads_are_en12520_magnitudes_shared_by_two_plates():
    pp = side_plate_problem(h=5.0)
    f = pp.problem.forces.reshape(-1, 2, 2)
    seat_back = f[:, :, 0].sum(0)
    edge = f[:, :, 1].sum(0)
    assert np.allclose(seat_back, [-EN12520_BACK_N / 2, -EN12520_SEAT_N / 2])
    assert np.allclose(edge, [0.0, -EN12520_FRONT_EDGE_N / 2])
    # No load sits on a node that only touches void.
    assert not (pp.problem.passive_solid & pp.problem.passive_void).any()


def test_members_follow_a_straight_bar_and_area_matching_is_exact():
    h = 5.0
    field = np.zeros((40, 60))
    field[18:24, 5:55] = 1.0  # a 30 mm wide horizontal bar
    ms = extract_members(field, h)
    assert ms, "no member found"
    longest = max(ms, key=lambda m: m.length)
    assert abs(longest.a[1] - longest.b[1]) <= h  # horizontal to within one element
    assert 20.0 <= longest.width <= 40.0
    target = int(field.sum())
    matched, scale = match_area(ms, target, field.shape, h, fillet_mm=0.0)
    assert abs(int(matched.sum()) - target) <= 0.01 * target  # within a pixel row; nothing trimmed


def test_euler_buckling_of_a_bar_in_pure_compression():
    h, t, P = 2.5, 4.0, 200.0
    L, w = 300.0, 20.0
    nelx, nely = int(L / h), int(w / h)
    n = fem2d.ndof(nelx, nely)
    fixed = np.zeros(n, bool)
    F = np.zeros((n, 1))
    for iy in range(nely + 1):
        nid = fem2d.node_index(0, iy, nely)
        fixed[2 * nid] = True
        if iy == nely // 2:
            fixed[2 * nid + 1] = True
        F[2 * fem2d.node_index(nelx, iy, nely), 0] = -P / (nely + 1)  # push toward x = 0
    pp = PlateProblem(LinearProblem(F, fixed, None, None, nelx=nelx, nely=nely), ChairGeometry(), h, ("push",))
    field = np.ones((nely, nelx))
    r = analyze_plate(field, pp, t)
    bar = Member((0.0, w / 2), (L, w / 2), w)
    rows = member_buckling([bar], r["stress"], field, h, t)
    comp = rows[0]["compression"]
    assert comp is not None
    assert abs(comp["axial_n"] + P) < 0.02 * P
    expected = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12) / L**2 / P
    assert abs(comp["factor"] / expected - 1) < 0.03


def test_outline_dxf_and_cut_metrics(tmp_path):
    h = 1.0
    field = np.zeros((60, 80))
    field[10:50, 10:70] = 1.0
    field[25:35, 30:50] = 0.0  # one hole
    polys = outline_polygons(field, h, tol_mm=0.5)
    assert len(polys) == 2
    areas = sorted(abs(polygon_area(p)) for p in polys)
    assert abs(areas[1] - 60 * 40) < 0.05 * 60 * 40
    m = cut_metrics(polys)
    assert m["pierces"] == 2
    assert abs(m["cut_length_mm"] - (2 * (60 + 40) + 2 * (20 + 10))) < 0.1 * 260
    path = tmp_path / "part.dxf"
    write_dxf(path, polys)
    text = path.read_text()
    assert text.count("POLYLINE") == 2 and text.strip().endswith("EOF")


def test_rasterized_plate_keeps_forced_solid_and_void():
    pp = side_plate_problem(h=5.0)
    p = pp.problem
    bars = [Member((50.0, 0.0), (50.0, 440.0), 30.0), Member((450.0, 0.0), (450.0, 440.0), 30.0)]
    f = rasterize_members(bars, p.passive_solid.shape, pp.h, keep=p.passive_solid, forbid=p.passive_void, fillet_mm=8.0)
    assert (f[p.passive_solid] == 1).all()
    # A fillet may reach at most the fillet radius into the void, never further.
    from scipy import ndimage

    deep_void = ndimage.binary_erosion(p.passive_void, iterations=3)
    assert (f[deep_void] == 0).all()


def test_per_member_widening_closes_the_step_of_axis_aligned_bars():
    pp = side_plate_problem(h=5.0)
    p = pp.problem
    from formfollowsforce.fabrication import conventional_members

    ms = conventional_members(pp.geometry)
    kw = dict(fillet_mm=8.0, keep=p.passive_solid, forbid=p.passive_void)
    target = int(rasterize_members(ms, p.passive_solid.shape, pp.h, 0.8, **kw).sum()) + 37  # between two steps
    f, widened = match_area_per_member(ms, target, p.passive_solid.shape, pp.h, 0.8, **kw)
    assert abs(int(f.sum()) - target) <= 0.01 * target
    assert len(widened) == len(ms) and all(w.width >= 0.0 for w in widened)
    again = rasterize_members(widened, p.passive_solid.shape, pp.h, 0.8, **kw)
    assert np.array_equal(again, f)  # the returned members reproduce the returned field


def test_kinked_bar_buckles_over_its_whole_path():
    """Two collinear pieces of one skeleton path are one column: a kink braces nothing."""
    h, t, P = 2.5, 4.0, 200.0
    L, w = 300.0, 20.0
    nelx, nely = int(L / h), int(w / h)
    n = fem2d.ndof(nelx, nely)
    fixed = np.zeros(n, bool)
    F = np.zeros((n, 1))
    for iy in range(nely + 1):
        nid = fem2d.node_index(0, iy, nely)
        fixed[2 * nid] = True
        if iy == nely // 2:
            fixed[2 * nid + 1] = True
        F[2 * fem2d.node_index(nelx, iy, nely), 0] = -P / (nely + 1)
    pp = PlateProblem(LinearProblem(F, fixed, None, None, nelx=nelx, nely=nely), ChairGeometry(), h, ("push",))
    field = np.ones((nely, nelx))
    r = analyze_plate(field, pp, t)
    halves = [Member((0.0, w / 2), (L / 2, w / 2), w, 0, L), Member((L / 2, w / 2), (L, w / 2), w, 0, L)]
    rows = member_buckling(halves, r["stress"], field, h, t)
    euler = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12) / L**2 / P
    assert abs(rows[0]["compression"]["factor"] / (4 * euler) - 1) < 0.05  # each half alone: 4x too optimistic
    assert abs(rows[0]["chain"]["compression"]["factor"] / euler - 1) < 0.03
    assert rows[0]["governing_factor"] == rows[1]["governing_factor"] == rows[0]["chain"]["compression"]["factor"]


def test_sway_check_sums_leg_capacity_with_k_equal_two():
    from formfollowsforce.fabrication import sway_check

    g = ChairGeometry()
    legs = [Member((50.0, 0.0), (50.0, 430.0), 20.0), Member((450.0, 0.0), (450.0, 430.0), 20.0)]
    seat = Member((50.0, 440.0), (450.0, 440.0), 25.0)  # not a leg: above the rail and horizontal
    rows = [{"axial_n_by_case": [-300.0]}, {"axial_n_by_case": [-100.0]}, {"axial_n_by_case": [-999.0]}]
    out = sway_check(legs + [seat], rows, 1.0, 5.0, g)
    pcr = np.pi**2 * STEEL_E_MPA * (20.0 * 5.0**3 / 12) / (2 * 430.0) ** 2
    assert abs(out["factor"] - 2 * pcr / 400.0) < 1e-9
    assert set(out["legs"]) == {"rear", "front"}


def test_sway_leg_with_split_foot_counts_one_branch():
    from formfollowsforce.fabrication import sway_check

    g = ChairGeometry()
    # rear leg: shaft from (60, 80) up to (60, 420), foot split into two branches to the floor
    shaft = Member((60.0, 80.0), (60.0, 420.0), 16.0)
    branch_a = Member((40.0, 0.0), (60.0, 80.0), 16.0)
    branch_b = Member((60.0, 80.0), (90.0, 0.0), 16.0)
    front = Member((450.0, 0.0), (450.0, 420.0), 16.0)
    rows = [{"axial_n_by_case": [-500.0]}, {"axial_n_by_case": [-200.0]}, {"axial_n_by_case": [300.0]},
            {"axial_n_by_case": [-50.0]}]
    out = sway_check([shaft, branch_a, branch_b, front], rows, 1.0, 5.0, g)
    rear = out["legs"]["rear"]
    assert set(rear["path"]) == {0, 1}  # shaft plus the shorter branch, not both branches
    assert abs(rear["length_mm"] - (340.0 + np.hypot(20.0, 80.0))) < 1e-9


def test_back_post_bolt_holes_match_the_reclined_back_panel():
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("fab_chair", Path(__file__).resolve().parents[1] / "scripts" / "fab_chair.py")
    fc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fc)
    g = ChairGeometry()
    centers = [q.mean(axis=0) for q in fc._bolt_holes(g)[3:]]
    along = [np.hypot(*(c - centers[0])) for c in centers]
    panel = fc._panels(g)["back_panel"]["polygons"][1:4]  # one flange's holes
    flange = [abs(q.mean(axis=0)[1] - panel[0].mean(axis=0)[1]) for q in panel]
    assert np.allclose(along, flange, atol=0.05)


def _fab_chair_module():
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("fab_chair", Path(__file__).resolve().parents[1] / "scripts" / "fab_chair.py")
    fc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fc)
    return fc


def test_bend_deduction_for_any_angle_matches_the_ninety_degree_formula():
    fc = _fab_chair_module()
    for t in (fc.SEAT_T, fc.BACK_T):
        assert abs(fc._bend_deduction_angle(90.0, t, t) - fc._bend_deduction(t)) < 1e-12
    assert abs(fc._bend_deduction_angle(0.0, 4.0)) < 1e-12


def test_cross_brace_meets_the_seat_tray_and_the_plate_feet():
    fc = _fab_chair_module()
    g = ChairGeometry()
    geo = fc._brace_geometry(g)
    # Lip on the rear face of the tray's rear return flange, and the tray holes at the lip-hole height.
    assert abs(geo["x_top"] + fc.BRACE_T / 2 - fc._seat_span(g)[0]) < 1e-9
    tray = fc._panels(g)["seat_panel"]
    flat_y = fc.PANEL_FLANGE - (g.seat_height - fc.BRACE_TOP_HOLE_Y)  # from the rear flange's free edge
    formed_y = g.seat_height - fc.PANEL_FLANGE + flat_y
    assert abs(formed_y - fc.BRACE_TOP_HOLE_Y) < 1e-9
    assert len(tray["polygons"]) == 1 + 6 + 2
    # Plate holes behind the web by the tab geometry, low on the rear foot.
    for x, y in geo["plate_holes"]:
        assert g.foot_back[0] - 20 < x < g.foot_back[1]
        assert y < 45
    # Flat pattern: tab holes BRACE_EDGE from the free edge, outside the bend lines.
    fl = fc._brace_flat(g)
    for u, _ in fl["holes_flat"][:4]:
        assert abs(fl["half"] - abs(u) - fc.BRACE_EDGE) < 1e-9
        assert abs(u) > fl["u_bend"]


def test_cross_brace_checks_pass_on_the_production_plate():
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    npz = root / "results" / "fab_chair" / "production.npz"
    if not npz.exists():
        pytest.skip("production plate not generated")
    fc = _fab_chair_module()
    g = ChairGeometry()
    cut = np.load(npz)["cut"]
    sway = {"legs": {"rear": {"compression_n": 605.0}, "front": {"compression_n": 78.0}}}
    ch = fc._brace_checks(g, cut, 5.0, sway, fc._brace_part(g))
    assert ch["governing"]["passes"]
    assert min(ch["plate_hole_edge_distance_mm"]) >= 1.2 * fc.BOLT_D0
    # Hand check of the diagonal force: H / 2 over the across-chair share, both diagonals acting.
    d = ch["diagonal"]
    assert abs(d["force_both_diagonals_n"] - fc.LEG_SIDEWAYS_N / 2 / d["across_chair_share"]) < 1e-9


def test_seat_web_plate_check_passes_and_the_two_millimetre_web_did_not():
    fc = _fab_chair_module()
    fc.PLATE_MM = 5.0  # coarse grid for the test; the driver uses 2.5 mm
    fc.PAD_STEP_MM = 30.0
    g = ChairGeometry()
    panels = fc._panels(g)
    assert panels["seat_panel"]["thickness_mm"] == fc.SEAT_T
    ch = fc._seat_web_checks(g, panels)
    assert ch["governing"]["passes"]
    # The 2 mm web of round 5, alone under the test pad: past yield by plate theory.
    a, b = fc.PANEL_GAP - fc.PANEL_CLEARANCE, fc._seat_span(g)[1]
    r = fc._web_plate(a, b, 2.0, fc.EN12520_SEAT_N, (a / 2, g.seat_pad_center - fc._seat_span(g)[0]), g.seat_pad_width)
    assert r["von_mises"].max() > fc.S235_YIELD_MPA


def test_seat_panel_holes_do_not_depend_on_the_sheet_thickness():
    # The side-flange holes are placed from the formed geometry, so a thicker sheet moves
    # the bend lines but not the formed hole positions.
    fc = _fab_chair_module()
    g = ChairGeometry()
    seat = fc._panels(g)["seat_panel"]
    bd = seat["bend"]["deduction_mm"]
    ys = sorted({round(float(q.mean(axis=0)[1]), 6) for q in seat["polygons"][3:]})
    length = fc._seat_span(g)[1]
    assert ys == sorted({round(f * length + fc.PANEL_FLANGE - bd, 6) for f in fc.HOLE_FRACTIONS})


def test_heel_is_forced_solid_under_the_rear_foot_and_not_a_support():
    plain = side_plate_problem(h=2.5)
    heeled = side_plate_problem(h=2.5, g=ChairGeometry(heel=10.0))
    added = heeled.problem.passive_solid & ~plain.problem.passive_solid
    ys, xs = np.nonzero(added)
    assert added.any()
    assert ((xs + 0.5) * 2.5).min() < 2.5 and ((xs + 0.5) * 2.5).max() <= ChairGeometry().foot_back[1]
    assert ((ys + 0.5) * 2.5).max() <= 10.0
    # Same supports and loads: the heel only changes where the chair tips.
    assert (heeled.problem.fixed == plain.problem.fixed).all()
    assert np.allclose(heeled.problem.forces, plain.problem.forces)
    assert not (heeled.problem.passive_solid & heeled.problem.passive_void).any()


def test_reinforcement_widens_only_the_legs_and_the_post_fillet_fills_the_corner():
    fc = _fab_chair_module()
    from formfollowsforce.fabrication import Member

    g = ChairGeometry()
    ms = [Member((50.0, 0.0), (50.0, 430.0), 16.0), Member((450.0, 0.0), (440.0, 430.0), 30.0),
          Member((60.0, 437.5), (460.0, 437.5), 16.0), Member((30.0, 800.0), (90.0, 450.0), 20.0)]
    out, changed = fc._reinforce(ms, 1.0, g)
    assert [c["member"] for c in changed] == [0]  # the thin leg; the wide leg, the rail and the post stay
    assert out[0].width == fc.LEG_MIN_WIDTH_MM and out[1:] == ms[1:]
    plain = side_plate_problem(h=1.0, g=ChairGeometry(heel=10.0))
    filled = side_plate_problem(h=1.0, g=ChairGeometry(heel=10.0, post_fillet=30.0))
    added = filled.problem.passive_solid & ~plain.problem.passive_solid
    ys, xs = np.nonzero(added)
    x0 = g.post_front_x(g.seat_height)
    assert added.any() and (ys + 0.5).min() >= g.seat_height and (ys + 0.5).max() <= g.seat_height + 30.0
    assert (xs + 0.5).max() <= x0 + 30.0
    # A quarter-circle fillet, (1 - pi / 4) r^2, plus the sliver the 8 deg recline of the post face
    # adds behind it, r^2 tan(8 deg) / 2.
    expected = (1 - np.pi / 4) * 30.0**2 + 30.0**2 * np.tan(np.radians(g.back_recline_deg)) / 2
    assert abs(added.sum() / expected - 1) < 0.05
    assert not (filled.problem.passive_solid & filled.problem.passive_void).any()


def test_tray_deflection_matches_the_point_load_formula_for_a_small_pad():
    fc = _fab_chair_module()
    P, L, I, z = 1300.0, 439.0, 55000.0, 150.0
    x = L / 2 - z
    exact = P * x * (3 * L**2 - 4 * x**2) / (48 * fc.STEEL_E_MPA * I)
    assert abs(fc._tray_deflection(P, 1.0, L, I, z) / exact - 1) < 1e-2
    assert fc._tray_deflection(P, 200.0, L, I, z) < exact  # a spread pad sags less than a point load


def test_cross_brace_top_holes_are_vertical_slots():
    fc = _fab_chair_module()
    part = fc._brace_part(ChairGeometry())
    holes = [q for q in part["polygons"][1:] if np.ptp(q[:, 0]) < 10]  # the holes, not the outline
    spans = sorted(round(float(np.ptp(q[:, 1])), 3) for q in holes)
    assert spans[:4] == [round(fc.BOLT_D0, 3)] * 4 or all(abs(s - fc.BOLT_D0) < 0.05 for s in spans[:4])
    assert all(abs(s - (fc.BOLT_D0 + 2 * fc.SLOT_TRAVEL_MM)) < 1e-6 for s in spans[4:]) and len(spans) == 6
