"""Round 5: a full-size chair whose side plates can be laser-cut from steel sheet.

    python scripts/fab_chair.py            # optimizations are cached in results/fab_chair/
    python scripts/fab_chair.py --fresh    # rerun them

Pipeline (src/formfollowsforce/fabrication.py):

1. Side plate at full size (500 x 820 mm, seat 450 mm high, back reclined 8 deg),
   5 mm elements, EN 12520 domestic-seating load magnitudes (seat 1300 N with
   back 450 N; seat front edge 1300 N), shared by two plates.
2. SIMP with robust projection at three material budgets.
3. For each: the binary (organic) plate, its straight-member version at exactly
   the same area, and a conventional four-bar plate at the same area.
4. Each analyzed as S235 steel at 3, 4, 5, 6 mm: displacement, stress away
   from the loads, and Euler buckling of every bar out of the plate's plane.
5. The lightest straight-member plate that keeps a yield factor >= 2 and a bar
   buckling factor >= 3 (design margins chosen here, not taken from EN 12520)
   is the production design, re-checked at 1.25 mm and on the 1 mm cut raster
   (the lowest yield factor governs): DXF cut files, parts list, cost proxies,
   and figures.

Everything is a linear-elastic simulation. Nothing was cut, welded or tested.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from formfollowsforce.fabrication import (
    EN12520_BACK_N,
    EN12520_FRONT_EDGE_N,
    EN12520_SEAT_N,
    S235_YIELD_MPA,
    STEEL_DENSITY_KG_M3,
    STEEL_E_MPA,
    analyze_plate,
    conventional_members,
    cut_metrics,
    extract_members,
    match_area,
    match_area_per_member,
    member_buckling,
    sway_check,
    outline_polygons,
    polygon_area,
    rasterize_members,
    side_plate_problem,
    write_dxf,
)
from formfollowsforce.topopt import optimize

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "fab_chair"
MODELS = ROOT / "models" / "fab_chair"
MEDIA = ROOT / "media" / "fab_chair"

VOLFRACS = (0.08, 0.12, 0.18)
THICKNESSES = (3.0, 4.0, 5.0, 6.0)
YIELD_MARGIN = 2.0
BUCKLING_MARGIN = 3.0
FILLET_MM = 8.0
CUT_MM, CUT_TOL_MM, CUT_SMOOTH_MM = 0.5, 0.3, 1.5  # raster, Douglas-Peucker tolerance, smoothing for the DXF
OPT = dict(penal=3.0, rmin=4.0, filter_mode="robust", beta0=1.0, beta_max=16.0, beta_every=20,
           maxiter=160, move=0.1, eta_delta=0.12)


def _binary(xphys, problem):
    b = (xphys >= 0.5).astype(float)
    b[problem.passive_solid] = 1.0
    b[problem.passive_void] = 0.0
    return b


def _summary(r, buck=None, members=None, scale=1.0):
    out = {
        "thickness_mm": r["thickness_mm"],
        "area_mm2": r["area_mm2"],
        "mass_kg_per_plate": r["mass_kg_per_plate"],
        "yield_factor_away_from_loads": r["yield_factor_away_from_loads"],
        "cases": r["cases"],
    }
    if buck is not None:
        # Braced (K = 1) check, each skeleton chain as one column: see member_buckling.
        comp = [b["governing_factor"] for b in buck if b.get("governing_factor") is not None]
        out["min_bar_buckling_factor"] = min(comp) if comp else None
        out["min_bar_buckling_factor_per_segment"] = min(
            (b["compression"]["factor"] for b in buck if b["compression"]), default=None)
        out["bars_in_compression"] = len(comp)
        if members is not None:
            out["sway_buckling"] = sway_check(members, buck, scale, r["thickness_mm"])  # default ChairGeometry, as in side_plate_problem
    return out


def _total_compliance(r):
    return sum(c["compliance_n_mm"] for c in r["cases"])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fresh", action="store_true")
    args = ap.parse_args()
    for d in (OUT, MODELS, MEDIA):
        d.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    pp_opt = side_plate_problem(h=5.0)  # optimization grid
    pp = side_plate_problem(h=2.5)  # analysis grid: every version is rasterized and checked here
    p, h, g = pp.problem, pp.h, pp.geometry
    po = pp_opt.problem
    print(f"side plate: optimize {po.nelx} x {po.nely}, analyze {p.nelx} x {p.nely} (h = {h} mm)", flush=True)

    designs = {}
    sweep = []
    for vf in VOLFRACS:
        cache = OUT / f"opt_vf{int(vf * 100):02d}.npz"
        if cache.exists() and not args.fresh:
            xphys = np.load(cache)["xphys"]
            meta = json.loads(cache.with_suffix(".json").read_text())
        else:
            t0 = time.time()
            res = optimize(po.forces, po.fixed, nelx=po.nelx, nely=po.nely, volfrac=vf, passive_solid=po.passive_solid,
                           passive_void=po.passive_void, **OPT)
            xphys = res.xphys
            meta = {"volfrac": vf, "iterations": res.iterations, "seconds": round(time.time() - t0, 1),
                    "intermediate_compliance_unit": res.compliance, "params": OPT}
            np.savez_compressed(cache, xphys=xphys)
            cache.with_suffix(".json").write_text(json.dumps(meta, indent=2))
        organic = _binary(np.kron(xphys, np.ones((2, 2))), p)  # 5 mm field on the 2.5 mm grid
        target = int(organic.sum())
        members = extract_members(_binary(xphys, po), pp_opt.h)
        straight, scale = match_area(members, target, organic.shape, h, fillet_mm=FILLET_MM,
                                     keep=p.passive_solid, forbid=p.passive_void)
        conv_m = conventional_members(g)
        conventional, cscale = match_area(conv_m, target, organic.shape, h, fillet_mm=FILLET_MM,
                                          keep=p.passive_solid, forbid=p.passive_void)
        if abs(int(conventional.sum()) - target) > 0.01 * target:
            # One common width jumps in steps of ~1000 elements here (axis-aligned bars gain a
            # pixel row together): widen the back post, then the stretcher, then the legs, one at a time.
            order = [3, 2, 0, 1]
            conventional, widened = match_area_per_member([conv_m[i] for i in order], target, organic.shape, h,
                                                          cscale, fillet_mm=FILLET_MM, keep=p.passive_solid,
                                                          forbid=p.passive_void)
            conv_m = [widened[order.index(i)] for i in range(len(conv_m))]
        designs[vf] = dict(xphys=xphys, organic=organic, straight=straight, members=members, scale=scale,
                           conventional=conventional, conv_members=conv_m, cscale=cscale, meta=meta)
        print(f"vf {vf}: solids organic {target}, straight {int(straight.sum())} (scale {scale:.3f}), "
              f"conventional {int(conventional.sum())} (scale {cscale:.3f})", flush=True)
        for t in THICKNESSES:
            row = {"volfrac": vf, "thickness_mm": t,
                   "area_residual_vs_organic": {"straight": int(straight.sum()) / target - 1,
                                                "conventional": int(conventional.sum()) / target - 1}}
            for name, f, ms, sc in (("organic", organic, None, None), ("straight", straight, members, scale),
                                    ("conventional", conventional, conv_m, cscale)):
                r = analyze_plate(f, pp, t)
                buck = member_buckling(ms, r["stress"], f, h, t, sc) if ms is not None else None
                row[name] = _summary(r, buck, ms, sc if sc is not None else 1.0)
                row[name]["total_compliance_n_mm"] = _total_compliance(r)
            sweep.append(row)

    # Production choice: the lightest straight plate meeting both margins on the
    # analysis grid AND after mesh refinement. Stress at the corners rises as the
    # mesh is refined, so each candidate is re-checked at h / 2 (1.25 mm, from the
    # same bars) and at 1 mm on the cut raster itself; the governing yield factor is
    # the lowest of the three.
    ok = [r for r in sweep if (r["straight"]["yield_factor_away_from_loads"] or 0) >= YIELD_MARGIN
          and (r["straight"].get("min_bar_buckling_factor") or 0) >= BUCKLING_MARGIN]
    ok.sort(key=lambda r: r["straight"]["mass_kg_per_plate"])
    pp2, pp1 = side_plate_problem(h=h / 2), side_plate_problem(h=1.0)
    rejected = []
    choice = None
    for cand in ok:
        vf, t = cand["volfrac"], cand["thickness_mm"]
        d = designs[vf]
        st2 = rasterize_members(d["members"], (pp2.problem.nely, pp2.problem.nelx), pp2.h, d["scale"],
                                fillet_mm=FILLET_MM, keep=pp2.problem.passive_solid, forbid=pp2.problem.passive_void)
        fine = rasterize_members(d["members"], (pp1.problem.nely, pp1.problem.nelx), 1.0, d["scale"],
                                 fillet_mm=FILLET_MM, keep=pp1.problem.passive_solid, forbid=pp1.problem.passive_void)
        rs = [analyze_plate(d["straight"], pp, t), analyze_plate(st2, pp2, t), analyze_plate(fine, pp1, t)]
        refinement = {
            "h_mm": [h, h / 2, 1.0],
            "source": ["analysis grid", "same bars at h / 2", "same bars at 1 mm (the DXF is traced from the same bars at 0.5 mm)"],
            "area_mm2": [r["area_mm2"] for r in rs],
            "total_compliance_n_mm": [_total_compliance(r) for r in rs],
            "max_displacement_mm": [max(c["max_displacement_mm"] for c in r["cases"]) for r in rs],
            "max_von_mises_away_from_loads_mpa": [S235_YIELD_MPA / r["yield_factor_away_from_loads"] for r in rs],
            "yield_factor_away_from_loads": [r["yield_factor_away_from_loads"] for r in rs],
        }
        refinement["governing_yield_factor"] = min(refinement["yield_factor_away_from_loads"])
        print(f"candidate vf {vf} t {t}: refinement", json.dumps(refinement), flush=True)
        if refinement["governing_yield_factor"] >= YIELD_MARGIN:
            choice = cand
            break
        rejected.append({"volfrac": vf, "thickness_mm": t, "refinement": refinement})
    if choice is None:
        raise SystemExit("no straight plate met the margins after refinement")
    print(f"production: volfrac {vf}, t = {t} mm, {choice['straight']['mass_kg_per_plate']:.2f} kg/plate", flush=True)

    # Cut geometry at 1 mm from the same bars, then DXF.
    # Cut geometry: the same bars on a 0.5 mm raster, Gaussian-smoothed and simplified. On a
    # 1 mm raster a bar a few degrees off the axis keeps visible pixel steps; at 0.5 mm the
    # smoothing removes them and each bar edge becomes one straight segment.
    ppc = side_plate_problem(h=CUT_MM)
    cut = rasterize_members(d["members"], (ppc.problem.nely, ppc.problem.nelx), CUT_MM, d["scale"],
                            fillet_mm=FILLET_MM, keep=ppc.problem.passive_solid, forbid=ppc.problem.passive_void)
    side_polys = outline_polygons(cut, CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM)
    bolt_holes = _bolt_holes(g)
    side_all = side_polys + bolt_holes
    write_dxf(MODELS / "side_plate.dxf", side_all)
    side_cut = cut_metrics(side_all)
    side_area = sum(polygon_area(q) for q in side_polys)
    panels = _panels(g)
    for name, info in panels.items():
        write_dxf(MODELS / f"{name}.dxf", info["polygons"], lines_open=info["bend_lines"])
        info.update(cut_metrics(info["polygons"]))
    mass_side = abs(side_area) * t * 1e-9 * STEEL_DENSITY_KG_M3
    parts = [
        {"part": "side plate", "qty": 2, "material": f"S235 sheet {t:g} mm", "process": "laser cut",
         "cut_length_mm": side_cut["cut_length_mm"], "pierces": side_cut["pierces"], "bends": 0,
         "mass_kg": mass_side},
    ]
    for name, info in panels.items():
        parts.append({"part": name.replace("_", " "), "qty": 1, "material": "S235 sheet 2 mm", "process": "laser cut + press brake",
                      "cut_length_mm": info["cut_length_mm"], "pierces": info["pierces"], "bends": info["bends"],
                      "mass_kg": info["mass_kg"]})
    bolts = 2 * (len(bolt_holes))
    totals = {
        "parts": sum(q["qty"] for q in parts),
        "distinct_parts": len(parts),
        "cut_length_m": sum(q["qty"] * q["cut_length_mm"] for q in parts) / 1000,
        "pierces": sum(q["qty"] * q["pierces"] for q in parts),
        "bends": sum(q["qty"] * q["bends"] for q in parts),
        "welds": 0,
        "bolts_m6": bolts,
        "steel_mass_kg": sum(q["qty"] * q["mass_kg"] for q in parts),
    }
    print("parts", json.dumps(totals), flush=True)

    # Conventional plate, for the same cost proxies.
    # The conventional cut file is matched again, at the cut raster, to the straight plate's cut
    # area: widths matched on the 2.5 mm grid give about 5% more steel at 0.5 mm, because that
    # grid rounds its axis-aligned bars and fillets differently. Cut cost is compared at equal steel.
    ckw = dict(fillet_mm=FILLET_MM, keep=ppc.problem.passive_solid, forbid=ppc.problem.passive_void)
    cshape = (ppc.problem.nely, ppc.problem.nelx)
    order = [3, 2, 0, 1]
    conv_raster, widened = match_area_per_member([d["conv_members"][i] for i in order], int(cut.sum()), cshape,
                                                 CUT_MM, d["cscale"], tol=0.005, **ckw)
    conv_cut_members = [widened[order.index(i)] for i in range(len(widened))]
    conv_polys = outline_polygons(conv_raster, CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM) + bolt_holes
    conv_cut = cut_metrics(conv_polys)
    conv_cut["raster_area_mm2"] = float(conv_raster.sum() * CUT_MM * CUT_MM)
    conv_cut["widths_mm"] = [m.width * d["cscale"] for m in conv_cut_members]
    write_dxf(MODELS / "side_plate_conventional.dxf", conv_polys)

    np.savez_compressed(OUT / "production.npz", organic=d["organic"], straight=d["straight"],
                        conventional=d["conventional"], fine=fine.astype(np.uint8),
                        cut=cut.astype(np.uint8))
    final = {name: analyze_plate(d[name], pp, t) for name in ("organic", "straight", "conventional")}
    probes = _probes(d["straight"], pp, t)
    tipping = _tipping(cut, g, t, parts)
    print("tipping", json.dumps(tipping), flush=True)
    print("probes", json.dumps(probes), flush=True)
    buck = {name: member_buckling(ms, final[name]["stress"], d[name], h, t, sc)
            for name, ms, sc in (("straight", d["members"], d["scale"]), ("conventional", d["conv_members"], d["cscale"]))}
    _figures(pp, d, final, t, sweep, choice, refinement)

    out = {
        "label": "linear-elastic simulation of a full-size steel side plate; not a test, not a certification",
        "loads": {
            "source": ("EN 12520 (domestic seating) static-load magnitudes as recorded in two public laboratory test reports, read 6 December 2026: TÜV SÜD (Shanghai) report 70.404.25.11641.01, 2025-06-20, a dining chair to EN 12520:2024 (seat 1300 N with back 450 N, 10 cycles; seat front edge 1300 N, 10 cycles); and SGS report SDHL1603002667FT, 2016-03-18, to BS EN 12520:2015, which quotes the EN 1728 clauses (same forces, minimum back force 410 N = the force that just prevents rearward overturning, front-edge load 100 mm in from the front edge). Not a purchased copy of the standard; placement simplified and stated below"),
            "seat_n": EN12520_SEAT_N, "back_n": EN12520_BACK_N, "front_edge_n": EN12520_FRONT_EDGE_N,
            "plates": g.plates, "per_plate": pp.load_totals_n,
            "seat_pad": {"center_mm_from_back": g.seat_pad_center, "width_mm": g.seat_pad_width},
            "back_pad": {"height_above_seat_mm": g.back_load_height, "pad_mm": g.back_pad_height},
            "front_edge_strip_mm": g.front_edge_strip,
        },
        "material": {"steel_E_mpa": STEEL_E_MPA, "yield_mpa": S235_YIELD_MPA, "density_kg_m3": STEEL_DENSITY_KG_M3,
                     "note": "nominal values (EN 1993-1-1, EN 10025-2, EN 1991-1-1), not coupon tests"},
        "geometry": {k: getattr(g, k) for k in g.__dataclass_fields__},
        "element_mm": h,
        "margins": {"yield_factor_min": YIELD_MARGIN, "bar_buckling_factor_min": BUCKLING_MARGIN,
                    "stress_exclusion_band_mm": 10.0,
                    "note": "chosen design margins, not values from EN 12520; the yield factor is the lowest over "
                            "the three meshes of the refinement check, stress within 10 mm of the seat line, post "
                            "face and feet excluded (load and support artifacts)"},
        "optimizations": {str(v): designs[v]["meta"] for v in VOLFRACS},
        "sweep": sweep,
        "production": {
            "volfrac": vf, "thickness_mm": t,
            "versions": {k: _summary(v, buck.get(k), *({"straight": (d["members"], d["scale"]),
                                                          "conventional": (d["conv_members"], d["cscale"])}.get(k, ())))
                         | {"total_compliance_n_mm": _total_compliance(v)} for k, v in final.items()},
            "straight_over_organic_compliance": _total_compliance(final["straight"]) / _total_compliance(final["organic"]),
            "conventional_over_straight_compliance": _total_compliance(final["conventional"]) / _total_compliance(final["straight"]),
            "members": [{"a": m.a, "b": m.b, "width_mm": m.width * d["scale"]} for m in d["members"]],
            "conventional_members": [{"a": m.a, "b": m.b, "width_mm": m.width * d["cscale"]} for m in d["conv_members"]],
            "bars": buck["straight"],
            "refinement": refinement,
            "test_predictions": probes,
            "rearward_tipping": tipping,
            "rejected_after_refinement": rejected,
            "parts": parts,
            "panels": {name: {k: info[k] for k in ("blank_mm", "formed_mm", "thickness_mm", "bend", "beam_check")}
                       for name, info in panels.items()},
            "panels_status": "first layout with a beam hand check only; not released for cutting (see docs/FABRICATION.md)",
            "totals": totals,
            "side_plate_cut": side_cut,
            "side_plate_cut_raster_area_mm2": float(cut.sum() * CUT_MM * CUT_MM),
            "conventional_side_plate_cut": conv_cut,
        },
        "seconds": round(time.time() - t_start, 1),
    }
    (ROOT / "results" / "fab_chair.json").write_text(json.dumps(out, indent=2, default=float))
    _assembly_mesh(fine, g, t, panels)
    print("written", flush=True)


def _probes(field, pp, t):
    """Predicted displacements at points a dial gauge can reach, for the full-size
    test in docs/LOAD_TEST_PROTOCOL.md. The seat + back case is split into its seat
    part (vertical forces) and back part (horizontal forces) so each can be applied
    and checked alone; linear, so they scale with load. Per plate, i.e. half the
    chair load on each of two plates, with the feet fixed (a rigid floor that
    does not let them slide)."""
    from formfollowsforce import fem2d
    from formfollowsforce.fabrication import PlateProblem
    from formfollowsforce.problems import LinearProblem

    p, g, h = pp.problem, pp.geometry, pp.h
    F0 = p.forces[:, 0]
    seat, back = F0.copy(), F0.copy()
    seat[0::2] = 0.0
    back[1::2] = 0.0
    F = np.column_stack([seat, back, p.forces[:, 1]])
    split = PlateProblem(LinearProblem(F, p.fixed, p.passive_solid, p.passive_void, nelx=p.nelx, nely=p.nely),
                         g, h, ("seat", "back", "front_edge"))
    U = analyze_plate(field, split, t)["U_mm"]
    post_mid = g.post_front_x(g.height - 20) - g.back_post_width / 2
    points = {
        "seat_front_top_vertical": ((g.seat_front - 10, g.seat_height), 1),
        "seat_middle_top_vertical": ((g.seat_pad_center, g.seat_height), 1),
        "back_post_top_horizontal": ((post_mid, g.height - 20), 0),
    }
    out = {"note": "simulated, per plate, feet fixed; mm for the full EN 12520 magnitude of each load alone",
           "loads_n_per_chair": {"seat": EN12520_SEAT_N, "back": EN12520_BACK_N, "front_edge": EN12520_FRONT_EDGE_N}}
    for name, ((x, y), comp) in points.items():
        ix, iy = int(round(x / h)), int(round(y / h))
        dof = 2 * fem2d.node_index(ix, iy, p.nely) + comp
        out[name] = {"x_mm": ix * h, "y_mm": iy * h,
                     **{case: float(U[dof, k]) for k, case in enumerate(("seat", "back", "front_edge"))}}
    return out


def _tipping(cut, g, t, parts):
    """Rearward tipping of the whole chair under the back load, by statics (not FE).

    The model fixes the feet, so it can pull a foot down. A real chair on a floor
    cannot: it tips about the rear edge of its rear feet when the back load's
    moment exceeds the restoring moment of the seat load and the chair's own
    weight. EN 1728 (as quoted in the SGS report cited in docs/FABRICATION.md)
    applies the back force only up to the force that just prevents rearward
    overturning, with a stated minimum of 410 N, so this number is checked
    against both 450 N and 410 N. Loads where this model puts them.
    """
    ys, xs = np.nonzero(cut > 0.5)
    x_plate = float(((xs + 0.5) * CUT_MM).mean())
    m_plate = 2 * len(xs) * CUT_MM * CUT_MM * t * 1e-9 * STEEL_DENSITY_KG_M3
    x0, seat_depth = _seat_span(g)
    by = {q["part"]: q for q in parts}
    m_seat, m_back = by["seat panel"]["mass_kg"], by["back panel"]["mass_kg"]
    yb = g.seat_height + BACK_PANEL_BOTTOM + BACK_PANEL_LEN / 2 * np.cos(np.radians(g.back_recline_deg))
    m = m_plate + m_seat + m_back
    x_cog = (m_plate * x_plate + m_seat * (x0 + seat_depth / 2) + m_back * g.post_front_x(yb)) / m
    edge = g.foot_back[0]
    arm = g.seat_height + g.back_load_height
    weight = m * 9.81
    out = {"method": "statics about the rear edge of the rear feet; chair weight from the cut raster and panel blanks",
           "chair_mass_kg": m, "cog_x_mm": x_cog, "tipping_edge_x_mm": edge, "back_load_height_mm": arm}
    for name, seat in (("back_alone", 0.0), ("with_seat_1300n", EN12520_SEAT_N)):
        out[f"tipping_back_force_n_{name}"] = (seat * (g.seat_pad_center - edge) + weight * (x_cog - edge)) / arm
    return out


HOLE_FRACTIONS = (0.15, 0.5, 0.85)
BACK_PANEL_BOTTOM = 80.0  # mm above the seat
BACK_PANEL_LEN = 330.0


def _seat_span(g):
    x0 = g.post_front_x(g.seat_height) + 5.0
    return x0, g.seat_front - x0


def _bolt_holes(g, d_mm=6.6, n=24):
    """M6 clearance holes: three along the seat rail, three along the back post."""
    holes = []
    y_rail = g.seat_height - g.seat_rail / 2
    x0, depth = _seat_span(g)
    for frac in HOLE_FRACTIONS:  # same fractions as the panel flanges, so the holes line up
        holes.append((x0 + frac * depth, y_rail))
    # The back panel is reclined with the post, so its flange holes sit at frac * BACK_PANEL_LEN
    # *along the slope*; on the plate that is a vertical rise of frac * BACK_PANEL_LEN * cos(recline).
    cos_r = np.cos(np.radians(g.back_recline_deg))
    for frac in HOLE_FRACTIONS:
        y = g.seat_height + BACK_PANEL_BOTTOM + frac * BACK_PANEL_LEN * cos_r
        holes.append((g.post_front_x(y) - g.back_post_width / 2, y))
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return [np.column_stack([x + d_mm / 2 * np.cos(ang), y + d_mm / 2 * np.sin(ang)]) for x, y in holes]


PANEL_T = 2.0  # mm, seat and back panel sheet
PANEL_FLANGE = 30.0  # outside height of every flange
PANEL_GAP = 440.0  # clear distance between the two side plates
PANEL_CLEARANCE = 1.0  # total, so the folded panel drops between the plates
BEND_RADIUS = 2.0  # inside radius, assumed equal to the thickness
BEND_K = 0.4  # neutral-axis factor, an assumed typical air-bend value; the shop's own table governs
HOLE_BELOW_SURFACE = 12.5  # bolt-hole center below the panel's outside surface (mid seat rail / mid post strip)


def _bend_deduction(t=PANEL_T, r=BEND_RADIUS, k=BEND_K):
    """90 deg bend: flat length = sum of outside legs - deduction per bend."""
    allowance = np.pi / 2 * (r + k * t)
    return 2 * (r + t) - allowance


def _panel_beam_check(force_n, pad_mm, span_mm, web_mm, t=PANEL_T, flange=PANEL_FLANGE):
    """Hand calculation, not FE: the panel as a simply supported beam across the
    plates. Section: the web (web_mm x t) with one return flange (t x flange) at
    each end, hanging down. Load: force over a central pad. Also the elastic
    buckling stress of the web as a long plate in compression (k = 4).
    NOT checked: local bending of the thin web under the pad between the return
    flanges, the bolted flange joints, and any dynamic load."""
    a_web, a_fl = web_mm * t, 2 * t * (flange - t)
    y_web, y_fl = t / 2, t + (flange - t) / 2  # from the top surface
    yc = (a_web * y_web + a_fl * y_fl) / (a_web + a_fl)
    inertia = (web_mm * t**3 / 12 + a_web * (yc - y_web) ** 2
               + 2 * t * (flange - t) ** 3 / 12 + a_fl * (y_fl - yc) ** 2)
    moment = force_n / 4 * (span_mm - pad_mm / 2)
    s_bottom = moment * (flange - yc) / inertia
    s_top = moment * yc / inertia
    s_cr = 4 * np.pi**2 * STEEL_E_MPA / (12 * (1 - 0.3**2)) * (t / web_mm) ** 2
    flat_i = web_mm * t**3 / 12
    return {
        "method": "hand calculation: simply supported beam across the plates, channel section; not FE",
        "force_n": force_n, "pad_mm": pad_mm, "span_mm": span_mm, "moment_n_mm": moment,
        "second_moment_mm4": inertia, "flange_tip_tension_mpa": s_bottom, "web_compression_mpa": s_top,
        "yield_factor": S235_YIELD_MPA / max(s_bottom, s_top),
        "web_plate_buckling_stress_mpa": s_cr, "web_buckling_factor": s_cr / s_top,
        "midspan_deflection_mm_point_load": force_n * span_mm**3 / (48 * STEEL_E_MPA * inertia),
        "same_panel_without_return_flanges": {"second_moment_mm4": flat_i,
                                               "bending_stress_mpa": moment * (t / 2) / flat_i},
        "not_checked": "local bending of the web under the pad between the return flanges; joints; dynamic loads",
    }


def _panels(g):
    """Seat and back panels as flat patterns for 2 mm sheet.

    Each panel is a tray: two side flanges that bolt to the side plates, and two
    return flanges (front/rear on the seat, top/bottom on the back) that stiffen
    it across the 440 mm span. All four fold the same way (down on the seat,
    rearward on the back). The flat pattern is the formed size minus a bend
    deduction per bend, with square corner notches; bend lines go on a BEND
    layer. Holes are placed from the formed geometry so they meet the plate holes.
    """
    t, F = PANEL_T, PANEL_FLANGE
    bd = _bend_deduction()
    w_out = PANEL_GAP - PANEL_CLEARANCE  # outside width of the folded panel
    bend = F - bd / 2  # bend-line position from a flat edge
    notch = bend + t  # corner notch, with a relief of one thickness
    ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    out = {}
    for name, length, force, pad in (("seat_panel", _seat_span(g)[1], EN12520_SEAT_N, g.seat_pad_width),
                                     ("back_panel", BACK_PANEL_LEN, EN12520_BACK_N, g.seat_pad_width)):
        fw, fl = w_out + 2 * F - 2 * bd, length + 2 * F - 2 * bd  # flat width (across the chair), flat length
        outline = np.array([
            [notch, 0], [fw - notch, 0], [fw - notch, notch], [fw, notch], [fw, fl - notch], [fw - notch, fl - notch],
            [fw - notch, fl], [notch, fl], [notch, fl - notch], [0, fl - notch], [0, notch], [notch, notch]], dtype=float)
        holes = []
        for x in (F - HOLE_BELOW_SURFACE, fw - (F - HOLE_BELOW_SURFACE)):  # measured from each side flange's free edge
            for frac in HOLE_FRACTIONS:
                y = frac * length + (F - bd)  # formed position along the panel -> flat
                holes.append(np.column_stack([x + 3.3 * np.cos(ang), y + 3.3 * np.sin(ang)]))
        bends = [np.array([[bend, notch], [bend, fl - notch]]), np.array([[fw - bend, notch], [fw - bend, fl - notch]]),
                 np.array([[notch, bend], [fw - notch, bend]]), np.array([[notch, fl - bend], [fw - notch, fl - bend]])]
        mass = (abs(polygon_area(outline)) - 6 * np.pi * 3.3**2) * t * 1e-9 * STEEL_DENSITY_KG_M3
        out[name] = {"polygons": [outline] + holes, "bend_lines": bends, "bends": 4, "mass_kg": mass,
                     "blank_mm": [fw, fl], "formed_mm": [w_out, length, F], "thickness_mm": t,
                     "bend": {"inside_radius_mm": BEND_RADIUS, "k_factor": BEND_K, "deduction_mm": bd,
                              "bend_line_from_edge_mm": bend, "corner_notch_mm": notch,
                              "note": "assumed air-bend values; re-flatten with the shop's own bend table"},
                     "beam_check": _panel_beam_check(force, pad, w_out, length)}
    return out


def _assembly_mesh(fine, g, t, panels):
    """A 3-D mesh of the assembled chair for rendering only: side plates extruded
    from the 1 mm raster of the bars, seat and back panels as plain 2 mm boxes
    (their flanges are not modeled)."""
    import trimesh
    from skimage import measure

    from scipy import ndimage

    # Same Gaussian smoothing as the DXF outline, so the mesh edges are the cut edges, not pixel steps.
    smooth = ndimage.gaussian_filter(np.pad(fine.astype(np.float32), 4), 1.5)[3:-3, 3:-3]
    vol = np.repeat(smooth[None, :, :], int(round(t)), axis=0)  # (z=thickness, y, x)
    vol = np.pad(vol, 1)
    verts, faces, _, _ = measure.marching_cubes(vol, 0.5)
    verts = verts - 1.0
    verts[:, 1:] -= 1.0  # the extra 4 - 3 = 1 cell of smoothing pad in y and x
    verts += 0.5  # voxel index -> mm at voxel centers, as outline_polygons does; the plate spans [0, t]
    # axes: (thickness, y_up, x_depth) -> chair coords (x depth, y width, z up)
    side = trimesh.Trimesh(np.column_stack([verts[:, 2], verts[:, 0], verts[:, 1]]), faces[:, ::-1], process=True)
    width = 440.0
    left = side.copy()
    right = side.copy()
    right.apply_translation((0, width + t, 0))
    seat_depth = panels["seat_panel"]["formed_mm"][1]
    x0 = g.post_front_x(g.seat_height) + 5.0
    seat = trimesh.creation.box(extents=(seat_depth, width, 2.0))
    seat.apply_translation((x0 + seat_depth / 2, t + width / 2, g.seat_height - 1.0))  # top surface on the seat line
    back = trimesh.creation.box(extents=(2.0, width, BACK_PANEL_LEN))
    ang = np.radians(g.back_recline_deg)
    back.apply_transform(trimesh.transformations.rotation_matrix(-ang, (0, 1, 0)))
    yc = g.seat_height + BACK_PANEL_BOTTOM + BACK_PANEL_LEN / 2 * np.cos(ang)
    back.apply_translation((g.post_front_x(yc) - 1.0, t + width / 2, yc))  # front surface on the post face
    chair = trimesh.util.concatenate([left, right, seat, back])
    chair.export(MODELS / "assembly.stl")


def _figures(pp, d, final, t, sweep, choice, refinement):
    g, h = pp.geometry, pp.h
    ext = (0, g.depth, 0, g.height)
    names = [("organic", "Organic optimum"), ("straight", "Straight-member, for laser cutting"), ("conventional", "Conventional frame")]
    vmax = max(np.percentile(final[n]["von_mises"][0][d[n] > 0.5], 99) for n, _ in names)
    fig, axs = plt.subplots(1, 3, figsize=(12, 6.6), facecolor="white")
    for ax, (n, title) in zip(axs, names):
        vm = np.where(d[n] > 0.5, final[n]["von_mises"][0], np.nan)
        im = ax.imshow(vm, origin="lower", extent=ext, cmap="magma_r", vmin=0, vmax=vmax)
        c = final[n]["cases"]
        ax.set_title(f"{title}\nseat+back: max disp {c[0]['max_displacement_mm']:.3f} mm", fontsize=11)
        ax.set_xlabel("mm")
        ax.set_aspect("equal")
    fig.colorbar(im, ax=axs, shrink=0.7, label="von Mises, seat + back case (MPa)")
    fig.suptitle(f"Side plate, S235 steel {t:g} mm, the same {final['organic']['area_mm2'] / 1e2:.0f} cm² of plate in all three. "
                 "Seat 1300 N + back 450 N (EN 12520 magnitudes), shared by two plates. Simulation.", fontsize=10)
    fig.savefig(MEDIA / "three_plates.png", dpi=130, bbox_inches="tight")
    plt.close(fig)

    # Drawing preview of the production side plate.
    cut = np.load(OUT / "production.npz")["cut"]
    polys = outline_polygons(cut.astype(float), CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM) + _bolt_holes(g)
    fig, ax = plt.subplots(figsize=(5.4, 8))
    for q in polys:
        qq = np.vstack([q, q[:1]])
        ax.plot(qq[:, 0], qq[:, 1], color="#1b1b1b", lw=1.0)
    for m in d["members"]:
        ax.plot([m.a[0], m.b[0]], [m.a[1], m.b[1]], color="#c8553d", lw=0.6, ls="--")
    ax.set_aspect("equal")
    ax.set_xlim(-20, g.depth + 20)
    ax.set_ylim(-20, g.height + 20)
    ax.set_title(f"side_plate.dxf  (S235, {t:g} mm, cut 2 off)\nblack: cut path   red dashed: bar axes", fontsize=10)
    ax.grid(True, lw=0.3, alpha=0.4)
    ax.set_xlabel("mm")
    fig.savefig(MEDIA / "side_plate_drawing.png", dpi=140, bbox_inches="tight")
    plt.close(fig)

    # Mass vs margins over the sweep.
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for name, color in (("organic", "#7a7368"), ("straight", "#c8553d"), ("conventional", "#3d6fc8")):
        xs = [r[name]["mass_kg_per_plate"] for r in sweep]
        ys = [r[name]["yield_factor_away_from_loads"] for r in sweep]
        ax.scatter(xs, ys, s=22, color=color, label=name)
    ax.axhline(YIELD_MARGIN, color="k", lw=0.8, ls=":")
    ax.scatter([choice["straight"]["mass_kg_per_plate"]], [choice["straight"]["yield_factor_away_from_loads"]],
               s=140, facecolors="none", edgecolors="k", label="production choice (2.5 mm mesh)")
    gov = refinement["governing_yield_factor"]
    ax.scatter([choice["straight"]["mass_kg_per_plate"]], [gov], marker="v", s=60, color="k",
               label=f"same plate, lowest over refined meshes ({gov:.2f})")
    ax.set_yscale("log")
    ax.set_xlabel("steel mass per side plate (kg)")
    ax.set_ylabel("yield factor away from loads (S235)\n2.5 mm analysis mesh")
    ax.set_title("Every plate in the sweep, 3 material budgets x 4 thicknesses. Simulation.", fontsize=10)
    ax.legend(fontsize=8)
    fig.savefig(MEDIA / "sweep.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
