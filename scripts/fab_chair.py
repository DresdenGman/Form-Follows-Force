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
    ChairGeometry,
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
HEEL_MM = 10.0  # forced-solid heel behind the rear foot pad (round 5d): the chair tips about x = 0, not x = 20
# Round 5e production reinforcement. Loaded through its bolts (_joint_checks), the plate chosen in
# round 5 failed in three places the top-edge model had hidden or never loaded: the sharp corner
# where the back post meets the seat rail, the thin legs under the EN 1728 leg forward load, and
# the 8 mm inside fillets. The production plate (cut file, mass, test predictions, joints) is the
# chosen straight plate with these changes; the comparisons at equal area keep the plate as cut
# from the optimizer.
POST_FILLET_MM = 30.0  # forced-solid fillet, back post front face to seat rail top
LEG_MIN_WIDTH_MM = 28.0  # every leg bar (near-vertical, below the seat rail) at least this wide
PROD_FILLET_MM = 20.0  # inside-corner fillet radius of the production plate (8 mm in the comparisons)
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
    # The optimization grid has no heel (round 5's cached designs); every plate that is analyzed
    # or cut carries it as forced solid.
    pp_opt = side_plate_problem(h=5.0)  # optimization grid
    g_cut = ChairGeometry(heel=HEEL_MM)
    pp = side_plate_problem(h=2.5, g=g_cut)  # analysis grid: every version is rasterized and checked here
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
    pp2, pp1 = side_plate_problem(h=h / 2, g=g_cut), side_plate_problem(h=1.0, g=g_cut)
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

    # Round 5e: the production plate is the chosen straight plate, reinforced (see POST_FILLET_MM).
    g_prod = ChairGeometry(heel=HEEL_MM, post_fillet=POST_FILLET_MM)
    prod_members, widened_legs = _reinforce(d["members"], d["scale"], g)
    prod_pp = {hh: side_plate_problem(h=hh, g=g_prod) for hh in (h, h / 2, 1.0, CUT_MM)}
    prod_field = {hh: rasterize_members(prod_members, (q.problem.nely, q.problem.nelx), hh, d["scale"],
                                        fillet_mm=PROD_FILLET_MM, keep=q.problem.passive_solid,
                                        forbid=q.problem.passive_void) for hh, q in prod_pp.items()}
    rs_prod = [analyze_plate(prod_field[hh], prod_pp[hh], t) for hh in (h, h / 2, 1.0)]
    prod_refinement = {
        "h_mm": [h, h / 2, 1.0],
        "model": "the round 5 top-edge load model (loads on the seat line and post face, 10 mm bands excluded)",
        "area_mm2": [r["area_mm2"] for r in rs_prod],
        "total_compliance_n_mm": [_total_compliance(r) for r in rs_prod],
        "max_displacement_mm": [max(c["max_displacement_mm"] for c in r["cases"]) for r in rs_prod],
        "max_von_mises_away_from_loads_mpa": [S235_YIELD_MPA / r["yield_factor_away_from_loads"] for r in rs_prod],
        "yield_factor_away_from_loads": [r["yield_factor_away_from_loads"] for r in rs_prod],
    }
    prod_refinement["governing_yield_factor"] = min(prod_refinement["yield_factor_away_from_loads"])
    prod_bars = member_buckling(prod_members, rs_prod[0]["stress"], prod_field[h], h, t, d["scale"])
    prod_sway = sway_check(prod_members, prod_bars, d["scale"], t)
    reinforced = {
        "changes": {"post_fillet_mm": POST_FILLET_MM, "leg_min_width_mm": LEG_MIN_WIDTH_MM,
                    "inside_fillet_mm": PROD_FILLET_MM, "comparison_fillet_mm": FILLET_MM,
                    "widened_legs": widened_legs},
        "members": [{"a": m.a, "b": m.b, "width_mm": m.width * d["scale"]} for m in prod_members],
        "refinement": prod_refinement,
        "summary": _summary(rs_prod[0], prod_bars, prod_members, d["scale"]) | {"total_compliance_n_mm": _total_compliance(rs_prod[0])},
        "bars": prod_bars,
        "mass_kg_per_plate_2p5mm_grid": rs_prod[0]["mass_kg_per_plate"],
    }
    print("reinforced", json.dumps({k: reinforced["summary"].get(k) for k in ("yield_factor_away_from_loads", "min_bar_buckling_factor", "mass_kg_per_plate")}),
          json.dumps(prod_refinement["yield_factor_away_from_loads"]), flush=True)

    # Cut geometry at 1 mm from the same bars, then DXF.
    # Cut geometry: the same bars on a 0.5 mm raster, Gaussian-smoothed and simplified. On a
    # 1 mm raster a bar a few degrees off the axis keeps visible pixel steps; at 0.5 mm the
    # smoothing removes them and each bar edge becomes one straight segment.
    ppc = side_plate_problem(h=CUT_MM, g=g_cut)  # the comparisons' cut raster (conventional match below)
    cut = prod_field[CUT_MM]  # the production plate, reinforced
    # The unreinforced straight plate on the same raster, for the cut-cost comparison at equal steel.
    cut_cmp = rasterize_members(d["members"], (ppc.problem.nely, ppc.problem.nelx), CUT_MM, d["scale"],
                                fillet_mm=FILLET_MM, keep=ppc.problem.passive_solid, forbid=ppc.problem.passive_void)
    cmp_polys = outline_polygons(cut_cmp, CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM)
    side_polys = outline_polygons(cut, CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM)
    bolt_holes = _bolt_holes(g)
    brace_holes = _plate_brace_holes(g)
    side_all = side_polys + bolt_holes + brace_holes
    write_dxf(MODELS / "side_plate.dxf", side_all)
    side_cut = cut_metrics(side_all)
    side_cut_compare = cut_metrics(cmp_polys + bolt_holes)  # unreinforced, same holes as the conventional file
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
        parts.append({"part": name.replace("_", " "), "qty": 1, "material": f"S235 sheet {info['thickness_mm']:g} mm",
                      "process": "laser cut + press brake",
                      "cut_length_mm": info["cut_length_mm"], "pierces": info["pierces"], "bends": info["bends"],
                      "mass_kg": info["mass_kg"]})
    brace = _brace_part(g)
    write_dxf(MODELS / "cross_brace.dxf", brace["polygons"], lines_open=brace["bend_lines"])
    parts.append({"part": "cross-brace", "qty": 1, "material": f"S235 sheet {BRACE_T:g} mm",
                  "process": "laser cut + press brake", "cut_length_mm": brace["cut_length_mm"],
                  "pierces": brace["pierces"], "bends": 3, "mass_kg": brace["mass_kg"]})
    bolts = 2 * (len(bolt_holes) + len(brace_holes)) + 2  # + 2 brace-to-seat-tray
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
    conv_raster, widened = match_area_per_member([d["conv_members"][i] for i in order], int(cut_cmp.sum()), cshape,
                                                 CUT_MM, d["cscale"], tol=0.005, **ckw)
    conv_cut_members = [widened[order.index(i)] for i in range(len(widened))]
    conv_polys = outline_polygons(conv_raster, CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM) + bolt_holes
    conv_cut = cut_metrics(conv_polys)
    conv_cut["raster_area_mm2"] = float(conv_raster.sum() * CUT_MM * CUT_MM)
    conv_cut["widths_mm"] = [m.width * d["cscale"] for m in conv_cut_members]
    write_dxf(MODELS / "side_plate_conventional.dxf", conv_polys)

    np.savez_compressed(OUT / "production.npz", organic=d["organic"], straight=d["straight"],
                        conventional=d["conventional"], fine=prod_field[1.0].astype(np.uint8),
                        cut=cut.astype(np.uint8))
    final = {name: analyze_plate(d[name], pp, t) for name in ("organic", "straight", "conventional")}
    probes = _probes(prod_field[h], prod_pp[h], t)
    floor_y = min(float(q[:, 1].min()) for q in side_polys)
    rear_contact = min(float(q[q[:, 1] <= floor_y + 0.5, 0].min()) for q in side_polys if (q[:, 1] <= floor_y + 0.5).any())
    tipping = _tipping(cut, g, t, parts, rear_contact)
    brace_checks = _brace_checks(g, cut, t, prod_sway, brace)
    print("brace", json.dumps(brace_checks["governing"]), flush=True)
    _brace_figure(brace)
    web_checks = _seat_web_checks(g, panels)
    print("panel webs", json.dumps(web_checks["governing"]), flush=True)
    joints = _joint_checks(g, {"members": prod_members, "scale": d["scale"]}, t, panels, brace)
    print("joints", json.dumps(joints["governing"]), flush=True)
    joints["before_and_after_0p5mm"] = _joint_figure(g, d, t, panels, brace, prod_members)
    # The unreinforced plate at the finer mesh too, for the record.
    joints["before_reinforcement_0p25mm"] = _joint_checks_at(g, d, t, panels, brace, min(JOINT_MESHES), FILLET_MM, 0.0)["plate"]
    web_study = _seat_web_study(g)
    print("web study", json.dumps(web_study["options"]), flush=True)
    _web_figure(g, panels, web_study)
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
            "reinforced": reinforced,
            "test_predictions": probes,
            "rearward_tipping": tipping,
            "rejected_after_refinement": rejected,
            "parts": parts,
            "panels": {name: {k: info[k] for k in ("blank_mm", "formed_mm", "thickness_mm", "bend", "beam_check")}
                       for name, info in panels.items()},
            "panels_status": "beam and plate checks (panel_webs); flat patterns use assumed bend values, so not released for cutting until a shop re-flattens them (see docs/FABRICATION.md)",
            "totals": totals,
            "side_plate_cut": side_cut,
            "side_plate_cut_without_brace_holes": side_cut_compare,
            "cross_brace": {
                "status": "designed and hand-checked; not FE; not cut",
                "flat_mm": [2 * brace["flat"]["half"], brace["flat"]["s_bend"] + BRACE_LIP - brace["flat"]["bd_top"]
                            - brace["flat"]["s_bar"][0]],
                "thickness_mm": BRACE_T, "bar_width_mm": BRACE_BAR,
                "bends": {"tabs_deg": 90.0, "top_lip_deg": brace["flat"]["top_bend_deg"],
                          "inside_radius_mm": BRACE_R, "k_factor": BEND_K,
                          "deduction_90_mm": brace["flat"]["bd90"], "deduction_top_mm": brace["flat"]["bd_top"],
                          "note": "assumed air-bend values; re-flatten with the shop's own bend table"},
                "plate_holes_xy_mm": [list(map(float, q)) for q in brace["flat"]["geometry"]["plate_holes"]],
                "tray_holes": {"flange": "seat tray rear return flange", "z_mm": [-BRACE_TOP_HOLES, BRACE_TOP_HOLES],
                               "below_seat_surface_mm": g.seat_height - BRACE_TOP_HOLE_Y},
                "mass_kg": brace["mass_kg"],
                "checks": brace_checks,
                "effect_on_sway": "with the brace and the seat tray as a diaphragm, the leg tops cannot sway, so the "
                                  "legs are braced columns (K = 1) and the braced bar check governs "
                                  "(versions.straight.min_bar_buckling_factor); sway_buckling is the unbraced chair",
            },
            "joints": joints,
            "panel_webs": web_checks,
            "seat_web_study": web_study,
            "side_plate_cut_raster_area_mm2": float(cut.sum() * CUT_MM * CUT_MM),
            "unreinforced_cut_raster_area_mm2": float(cut_cmp.sum() * CUT_MM * CUT_MM),
            "conventional_side_plate_cut": conv_cut,
        },
        "seconds": round(time.time() - t_start, 1),
    }
    (ROOT / "results" / "fab_chair.json").write_text(json.dumps(out, indent=2, default=float))
    _assembly_mesh(prod_field[1.0], g, t, panels)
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


def _tipping(cut, g, t, parts, edge):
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
    m_brace = by["cross-brace"]["mass_kg"] if "cross-brace" in by else 0.0
    x_brace = _brace_geometry(g)["web_x"](BRACE_BEND_Y / 2)
    yb = g.seat_height + BACK_PANEL_BOTTOM + BACK_PANEL_LEN / 2 * np.cos(np.radians(g.back_recline_deg))
    m = m_plate + m_seat + m_back + m_brace
    x_cog = (m_plate * x_plate + m_seat * (x0 + seat_depth / 2) + m_back * g.post_front_x(yb) + m_brace * x_brace) / m
    arm = g.seat_height + g.back_load_height
    weight = m * 9.81
    out = {"method": "statics about the rearmost point of the side plate's cut outline on the floor; chair weight from "
                     "the cut raster, panel blanks and brace",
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


SEAT_T = 4.0  # mm, seat panel sheet (2 mm in round 5; its web bent past yield under the seat pad)
BACK_T = 2.5  # mm, back panel sheet (2 mm in round 5; its web fell just under the yield margin with clamped edges)
PANEL_FLANGE = 30.0  # outside height of every flange
PANEL_GAP = 440.0  # clear distance between the two side plates
PANEL_CLEARANCE = 1.0  # total, so the folded panel drops between the plates
# Inside bend radius: assumed equal to the sheet thickness.
BEND_K = 0.4  # neutral-axis factor, an assumed typical air-bend value; the shop's own table governs
HOLE_BELOW_SURFACE = 12.5  # bolt-hole center below the panel's outside surface (mid seat rail / mid post strip)


def _bend_deduction(t, r=None, k=BEND_K):
    """90 deg bend: flat length = sum of outside legs - deduction per bend."""
    r = t if r is None else r
    allowance = np.pi / 2 * (r + k * t)
    return 2 * (r + t) - allowance


def _panel_beam_check(force_n, pad_mm, span_mm, web_mm, t, flange=PANEL_FLANGE):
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
    """Seat and back panels as flat patterns (seat SEAT_T, back BACK_T sheet).

    Each panel is a tray: two side flanges that bolt to the side plates, and two
    return flanges (front/rear on the seat, top/bottom on the back) that stiffen
    it across the 440 mm span. All four fold the same way (down on the seat,
    rearward on the back). The flat pattern is the formed size minus a bend
    deduction per bend, with square corner notches; bend lines go on a BEND
    layer. Holes are placed from the formed geometry so they meet the plate holes.
    """
    F = PANEL_FLANGE
    w_out = PANEL_GAP - PANEL_CLEARANCE  # outside width of the folded panel
    ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    out = {}
    for name, length, force, pad, t in (("seat_panel", _seat_span(g)[1], EN12520_SEAT_N, g.seat_pad_width, SEAT_T),
                                        ("back_panel", BACK_PANEL_LEN, EN12520_BACK_N, g.seat_pad_width, BACK_T)):
        bd = _bend_deduction(t)
        bend = F - bd / 2  # bend-line position from a flat edge
        notch = bend + t  # corner notch, with a relief of one thickness
        fw, fl = w_out + 2 * F - 2 * bd, length + 2 * F - 2 * bd  # flat width (across the chair), flat length
        outline = np.array([
            [notch, 0], [fw - notch, 0], [fw - notch, notch], [fw, notch], [fw, fl - notch], [fw - notch, fl - notch],
            [fw - notch, fl], [notch, fl], [notch, fl - notch], [0, fl - notch], [0, notch], [notch, notch]], dtype=float)
        holes = []
        if name == "seat_panel":  # cross-brace lip, on the rear return flange (flat y = 0 is the rear edge)
            for z in (-BRACE_TOP_HOLES, BRACE_TOP_HOLES):
                holes.append(np.column_stack([fw / 2 + z + 3.3 * np.cos(ang), F - (g.seat_height - BRACE_TOP_HOLE_Y)
                                              + 3.3 * np.sin(ang)]))
        for x in (F - HOLE_BELOW_SURFACE, fw - (F - HOLE_BELOW_SURFACE)):  # measured from each side flange's free edge
            for frac in HOLE_FRACTIONS:
                y = frac * length + (F - bd)  # formed position along the panel -> flat
                holes.append(np.column_stack([x + 3.3 * np.cos(ang), y + 3.3 * np.sin(ang)]))
        bends = [np.array([[bend, notch], [bend, fl - notch]]), np.array([[fw - bend, notch], [fw - bend, fl - notch]]),
                 np.array([[notch, bend], [fw - notch, bend]]), np.array([[notch, fl - bend], [fw - notch, fl - bend]])]
        mass = (abs(polygon_area(outline)) - len(holes) * np.pi * 3.3**2) * t * 1e-9 * STEEL_DENSITY_KG_M3
        out[name] = {"polygons": [outline] + holes, "bend_lines": bends, "bends": 4, "mass_kg": mass,
                     "blank_mm": [fw, fl], "formed_mm": [w_out, length, F], "thickness_mm": t,
                     "bend": {"inside_radius_mm": t, "k_factor": BEND_K, "deduction_mm": bd,
                              "bend_line_from_edge_mm": bend, "corner_notch_mm": notch,
                              "note": "assumed air-bend values; re-flatten with the shop's own bend table"},
                     "beam_check": _panel_beam_check(force, pad, w_out, length, t)}
    return out


# --------------------------------------------------------------------------- seat web (round 5c)
# The beam check above treats each panel as a channel across the plates. The web itself is a
# thin plate held by its four flanges, and under the seat pad it also bends locally, between
# the flanges. `formfollowsforce.plate` solves that plate (finite differences, validated
# against the Navier series). At 2 mm the seat web reaches about 260 MPa under the 1300 N
# pad: it would yield. A laser-cut rib under the web was studied (`_seat_web_study`) and
# dropped: held by one bolt at each end, it rolls about the bolt line and makes the web worse
# for a pad off its axis. The seat panel is 4 mm instead.

PLATE_MM = 2.5  # finite-difference grid of the production check
STUDY_MM = 5.0  # grid of the option study (5 mm is within 3% of 2.5 and 1.25 mm at the peak)
PAD_STEP_MM = 10.0  # pad positions, front to back
RIB_W, RIB_T, RIB_H = 80.0, 3.0, 40.0  # the studied rib: a 3 mm U, open upward, centred on the middle seat bolt


EDGES = ("simple", "clamped")  # the flanges hold the web somewhere between these two; checks take the worse


def _web_plate(a, b, t, force, centre, pad, shape="disc", rows=(), rocker=None, h=PLATE_MM, edges="simple"):
    from formfollowsforce.plate import patch_load, plate_fd

    nx, ny = int(round(a / h)), int(round(b / h))
    return plate_fd(a, b, t, nx, ny, patch_load(a, b, nx, ny, force, shape, centre, pad),
                    line_rows=rows, rocker=rocker, edges=edges)


def _combined_web_stress(res, t, b_sub, s_global):
    """Largest surface von Mises stress: plate bending, amplified for the in-plane
    compression the tray's bending puts on the web (1 / (1 - s / s_cr) with the web's
    plate buckling stress), plus that compression itself; both surfaces."""
    from formfollowsforce.plate import von_mises

    s_cr = 4 * np.pi**2 * STEEL_E_MPA / (12 * (1 - 0.3**2)) * (t / b_sub) ** 2
    amp = 1.0 / (1.0 - s_global / s_cr)
    sx, sy, txy = res["stress_x"] * amp, res["stress_y"] * amp, res["stress_xy"] * amp
    vm = max(von_mises(sx - s_global, sy, txy).max(), von_mises(-sx - s_global, -sy, -txy).max())
    return float(vm), {"web_buckling_stress_mpa": s_cr, "amplification": amp}


def _pad_positions(g, b):
    r = g.seat_pad_width / 2
    return np.arange(r, b - r + 1e-6, PAD_STEP_MM)


def _seat_web_checks(g, panels):
    """Plate checks of both panel webs under the EN 12520 forces, on top of the beam check.
    Seat: 1300 N on a 200 mm disc, at the test position and at every position front to back
    (centred across the chair). Back: 450 N on the 200 x 100 mm pad. Each web is a plate on
    its four flanges, solved once with simply supported and once with clamped edges (the
    real flanges are in between); the worse governs. The tray's bending compression on the
    web (from the beam check, full load) is added everywhere. Linear, no membrane action."""
    a = PANEL_GAP - PANEL_CLEARANCE
    out = {"method": "finite-difference Kirchhoff plate (formfollowsforce.plate) on the four flanges, simply supported "
                     f"and clamped, the worse governing; {PLATE_MM:g} mm grid, linear, no membrane action; plus the "
                     "tray's bending compression on the web from the beam check, with plate amplification. Not 3-D FE."}

    def case(t, b, force, centre, pad, shape, sc):
        rows = []
        for e in EDGES:
            r = _web_plate(a, b, t, force, centre, pad, shape=shape, edges=e)
            vm, extra = _combined_web_stress(r, t, b, sc)
            rows.append({"edges": e, "plate_bending_von_mises_mpa": float(r["von_mises"].max()),
                         "combined_von_mises_mpa": vm, "max_deflection_mm": float(r["w"].max()), **extra})
        worst = max(rows, key=lambda q: q["combined_von_mises_mpa"])
        return {**worst, "combined_by_edges_mpa": {q["edges"]: q["combined_von_mises_mpa"] for q in rows}}

    seat = panels["seat_panel"]
    t, (x0, b) = seat["thickness_mm"], _seat_span(g)
    sc = seat["beam_check"]["web_compression_mpa"]
    en_y = g.seat_pad_center - x0
    test = case(t, b, EN12520_SEAT_N, (a / 2, en_y), g.seat_pad_width, "disc", sc)
    scan = [{"pad_from_rear_flange_mm": float(yp),
             **case(t, b, EN12520_SEAT_N, (a / 2, yp), g.seat_pad_width, "disc", sc)} for yp in _pad_positions(g, b)]
    worst = max(scan, key=lambda q: q["combined_von_mises_mpa"])
    out["seat"] = {"thickness_mm": t, "plate_mm": [a, b], "pad": f"{g.seat_pad_width:g} mm disc", "tray_compression_mpa": sc,
                   "test_position": {"pad_from_rear_flange_mm": en_y, **test,
                                     "yield_factor": S235_YIELD_MPA / test["combined_von_mises_mpa"]},
                   "any_position": {"positions": [{k: q[k] for k in ("pad_from_rear_flange_mm", "edges", "combined_von_mises_mpa")}
                                                  for q in scan],
                                    "worst": worst, "yield_factor": S235_YIELD_MPA / worst["combined_von_mises_mpa"],
                                    "note": "covers the front-edge load position (100 mm in from the front edge) if "
                                            "that load uses the same 200 mm pad"}}
    back = panels["back_panel"]
    tb, bb = back["thickness_mm"], BACK_PANEL_LEN
    y_back = (g.back_load_height - BACK_PANEL_BOTTOM) / np.cos(np.radians(g.back_recline_deg))
    bcase = case(tb, bb, EN12520_BACK_N, (a / 2, y_back), (g.seat_pad_width, g.back_pad_height), "rect",
                 back["beam_check"]["web_compression_mpa"])
    out["back"] = {"thickness_mm": tb, "plate_mm": [a, bb], "pad_mm": [g.seat_pad_width, g.back_pad_height],
                   "pad_from_bottom_flange_mm": float(y_back), "tray_compression_mpa": back["beam_check"]["web_compression_mpa"],
                   **bcase, "yield_factor": S235_YIELD_MPA / bcase["combined_von_mises_mpa"]}
    yield_type = {"seat_web_test_position": out["seat"]["test_position"]["yield_factor"],
                  "seat_web_any_position": out["seat"]["any_position"]["yield_factor"],
                  "back_web": out["back"]["yield_factor"],
                  "seat_tray_beam": seat["beam_check"]["yield_factor"], "back_tray_beam": back["beam_check"]["yield_factor"]}
    buckling = {"seat_web": seat["beam_check"]["web_buckling_factor"], "back_web": back["beam_check"]["web_buckling_factor"]}
    out["not_checked"] = ("membrane action and plasticity (both lower the stress); the flanges' real rotational "
                          "stiffness (bracketed by the two edge conditions); the bolted joints; dynamic and fatigue loads")
    out["governing"] = {"yield_type_factor": min(yield_type.values()), "yield_type_by_check": yield_type,
                        "buckling_factor": min(buckling.values()), "buckling_by_check": buckling,
                        "margins": {"yield": YIELD_MARGIN, "buckling": BUCKLING_MARGIN},
                        "passes": bool(min(yield_type.values()) >= YIELD_MARGIN and min(buckling.values()) >= BUCKLING_MARGIN)}
    return out


def _seat_web_study(g):
    """Options for the seat web, compared by plate bending alone (no tray compression):
    the worst surface von Mises stress over every pad position front to back, and at the
    test position. Without a rib, and with the studied rib under the web, its two legs as
    one-sided line supports either held still or, as a rib bolted once at each end really
    is, free to roll about the bolt line (moment balance, no friction)."""
    a = PANEL_GAP - PANEL_CLEARANCE
    x0, b = _seat_span(g)
    y_axis = HOLE_FRACTIONS[1] * b
    hy = b / int(round(b / STUDY_MM))
    rows = tuple(int(round((y_axis + s * (RIB_W - RIB_T) / 2) / hy)) for s in (-1, 1))
    rocker = {jr: jr * hy - y_axis for jr in rows}
    en_y = g.seat_pad_center - x0
    out = {"method": f"finite-difference Kirchhoff plate, simply supported edges, {STUDY_MM:g} mm grid, plate bending "
                     "only (no tray compression), pad centred across the chair; a comparison of options, not the check",
           "rib": {"section": f"U open upward, {RIB_W:g} x {RIB_H:g} mm outside, {RIB_T:g} mm sheet",
                   "legs_from_rear_flange_mm": [jr * hy for jr in rows], "bolt_line_from_rear_flange_mm": y_axis},
           "options": []}
    configs = [(t, None) for t in (2.0, 3.0, 4.0)] + [(t, k) for t in (2.0, 3.0) for k in ("held", "rolling")]
    for t, rib in configs:
        kw = {} if rib is None else {"rows": rows, "rocker": rocker if rib == "rolling" else None}
        worst, test = 0.0, None
        for yp in _pad_positions(g, b):
            r = _web_plate(a, b, t, EN12520_SEAT_N, (a / 2, yp), g.seat_pad_width, h=STUDY_MM, **kw)
            worst = max(worst, float(r["von_mises"].max()))
        r = _web_plate(a, b, t, EN12520_SEAT_N, (a / 2, en_y), g.seat_pad_width, h=STUDY_MM, **kw)
        test = float(r["von_mises"].max())
        out["options"].append({"web_mm": t, "rib": rib or "none", "test_position_mpa": test, "worst_position_mpa": worst,
                               "worst_yield_factor": S235_YIELD_MPA / worst})
    return out


# --------------------------------------------------------------------------- cross-brace (round 5b)
# The side plates were optimized in 2-D, and nothing joined them below the seat, so the
# chair could sway sideways (sway_check). The brace is one laser-cut 4 mm sheet in the
# frontal plane under the back of the seat: an X between a top bar and a bottom bar. The
# bottom bar's ends fold 90 deg into tabs, each bolted (2 x M6) to the solid rear-foot pad of
# a side plate; the top bar's lip bends a few degrees to lie flat on the seat tray's rear
# return flange and bolts to it (2 x M6). The side-plate outline does not change.

BRACE_T = 4.0  # sheet, mm
BRACE_BAR = 40.0  # width of every bar of the brace
BRACE_TAB = 40.0  # outside length of each bottom tab
BRACE_EDGE = 15.0  # bolt centre from the tab's free edge
BRACE_R = 4.0  # inside bend radius, assumed = t
BRACE_TOP_HALF = 170.0  # half-length of the top bar (inside the tray's corner notches)
BRACE_TOP_HOLES = 150.0  # top bolts at z = +-150 mm from the centre
BRACE_WEB_LOW = (50.0, 20.0)  # (x, y) of the web mid-plane low on the rear foot
BRACE_BEND_Y = 418.0  # top bend line, just below the tray's rear flange (y 420-450)
BRACE_TOP_HOLE_Y = 435.0  # mid-height of the tray's rear flange
BRACE_BOTTOM_BAR_Y = (5.0, 45.0)  # bottom bar, y range along the web, clear of the floor
BRACE_LIP = 28.0  # lip above the top bend
LEG_SIDEWAYS_N = 300.0  # EN 1728 leg sideways static load (with 1000 N on the seat), as quoted in the SGS report
BOLT_D0, BOLT_D, BOLT_AS, BOLT_FUB = 6.6, 6.0, 20.1, 800.0  # M6 8.8 in a 6.6 mm clearance hole
# Round 5e: the brace's two top-lip holes are vertical slots. The brace is stiff vertically in its
# own plane; bolted tight at both ends it would be forced to follow the seat tray down under the
# seat load and its diagonals would buckle (see _joint_checks). The slots let the lip slide
# vertically while it still holds the tray across the chair.
SLOT_TRAVEL_MM = 1.5  # each way from the nominal position
SLOT_BEARING = 0.6  # EN 1993-1-8 Table 3.4: slotted hole, long axis perpendicular to the force
S235_FU = 360.0
GAMMA_M2 = 1.25


def _bend_deduction_angle(angle_deg, t, r=None, k=BEND_K):
    """Bend deduction for a bend of ``angle_deg`` (outside setback x2 minus bend allowance)."""
    r = t if r is None else r
    a = np.radians(angle_deg)
    return 2 * np.tan(a / 2) * (r + t) - a * (r + k * t)


def _brace_geometry(g):
    """Formed geometry of the brace, side-elevation (x, y) and across the chair (u = z, 0 at the centre)."""
    x_top = _seat_span(g)[0] - BRACE_T / 2  # lip mid-plane on the rear face of the tray's rear flange
    (xl, yl) = BRACE_WEB_LOW
    k = (x_top - xl) / (BRACE_BEND_Y - yl)  # dx/dy of the web
    theta = np.arctan(k)
    xw0 = xl - k * yl
    web_x = lambda y: xw0 + k * y  # noqa: E731
    normal = np.array([np.cos(theta), -np.sin(theta)])  # web normal in side view, pointing forward
    w_out = PANEL_GAP - PANEL_CLEARANCE  # outside width over the tabs
    offset = BRACE_T / 2 - BRACE_TAB + BRACE_EDGE  # bolt centre from the web mid-plane, along the normal
    y_c = 0.5 * sum(BRACE_BOTTOM_BAR_Y)
    plate_holes = []
    for y in (y_c - 10.0, y_c + 10.0):
        p = np.array([web_x(y), y]) + offset * normal
        plate_holes.append(p)
    return {"theta_deg": float(np.degrees(theta)), "web_x": web_x, "xw0": xw0, "k": k, "normal": normal,
            "x_top": x_top, "w_out": w_out, "y_bar": y_c, "plate_holes": plate_holes}


def _brace_flat(g, h=0.5):
    """Flat pattern of the brace on a raster (u across, s along the web), with bend lines and holes.

    Returns the raster, its origin, and the polygons in flat millimetres."""
    from scipy import ndimage
    from skimage.draw import polygon as fill_polygon

    geo = _brace_geometry(g)
    ct = np.cos(np.radians(geo["theta_deg"]))
    bd90 = _bend_deduction_angle(90.0, BRACE_T, BRACE_R)
    top_angle = geo["theta_deg"]  # the lip bends back to vertical
    bd_top = _bend_deduction_angle(top_angle, BRACE_T, BRACE_R)
    half = geo["w_out"] / 2 + BRACE_TAB - bd90  # centre to tab free edge, flat
    u_bend = half - (BRACE_TAB - bd90 / 2)  # bend line of each tab, flat
    s0, s1 = BRACE_BOTTOM_BAR_Y[0] / ct, BRACE_BOTTOM_BAR_Y[1] / ct
    s_bend = BRACE_BEND_Y / ct
    s_lip = s_bend + BRACE_LIP - bd_top
    sc = 0.5 * (s0 + s1)
    W = BRACE_BAR
    pieces = [
        [(-half, s0), (half, s0), (half, s1), (-half, s1)],  # bottom bar with both tabs
        [(-BRACE_TOP_HALF, s_bend - 30.0), (BRACE_TOP_HALF, s_bend - 30.0), (BRACE_TOP_HALF, s_lip),
         (-BRACE_TOP_HALF, s_lip)],  # top bar and lip
    ]
    st = s_bend - 15.0
    for sgn in (-1, 1):  # the two diagonals of the X, bottom corner to the opposite top corner
        a = np.array([sgn * (u_bend - W / 2), sc])
        b = np.array([-sgn * (BRACE_TOP_HALF - W / 2), st])
        d = (b - a) / np.linalg.norm(b - a)
        n = np.array([-d[1], d[0]]) * W / 2
        pieces.append([tuple(a - n), tuple(b - n), tuple(b + n), tuple(a + n)])  # ends lie inside the bars
    u_min, s_min = -half - 5, s0 - 5
    nu, ns = int(np.ceil((2 * half + 10) / h)), int(np.ceil((s_lip - s0 + 10) / h))
    field = np.zeros((ns, nu), dtype=bool)
    for q in pieces:
        q = np.asarray(q)
        rr, cc = fill_polygon((q[:, 1] - s_min) / h, (q[:, 0] - u_min) / h, field.shape)
        field[rr, cc] = True
    r = int(round(FILLET_MM / h))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = xx * xx + yy * yy <= r * r
    closed = ndimage.binary_closing(np.pad(field, r + 1), structure=disk)[r + 1:-r - 1, r + 1:-r - 1]
    field = closed | field
    rows_s = s_min + (np.arange(ns) + 0.5) * h
    field[rows_s < s0] = False  # nothing below the bottom bar (floor clearance)
    holes_flat = [(sgn * (half - BRACE_EDGE), sc + dv) for sgn in (-1, 1) for dv in (-10.0, 10.0)]
    holes_flat += [(sgn * BRACE_TOP_HOLES, s_bend + (BRACE_TOP_HOLE_Y - BRACE_BEND_Y)) for sgn in (-1, 1)]
    bends = [np.array([[sgn * u_bend, s0], [sgn * u_bend, s1]]) for sgn in (-1, 1)]
    bends.append(np.array([[-BRACE_TOP_HALF, s_bend], [BRACE_TOP_HALF, s_bend]]))
    return {"field": field, "h": h, "origin": (u_min, s_min), "half": half, "u_bend": u_bend, "s_bend": s_bend,
            "s_bar": (s0, s1), "s_top_diag": st, "holes_flat": holes_flat, "bend_lines": bends,
            "bd90": bd90, "bd_top": bd_top, "top_bend_deg": top_angle, "geometry": geo}


def _slot(u, s, r, travel, n=13):
    """Stadium-shaped slot, long axis along s, centre (u, s), half-straight ``travel``."""
    a1 = np.linspace(0, np.pi, n)
    a2 = np.linspace(np.pi, 2 * np.pi, n)
    top = np.column_stack([u + r * np.cos(a1), s + travel + r * np.sin(a1)])
    bot = np.column_stack([u + r * np.cos(a2), s - travel + r * np.sin(a2)])
    return np.vstack([top, bot])


def _brace_part(g):
    """Brace flat pattern as DXF polygons (flat mm), plus cut metrics and mass."""
    fl = _brace_flat(g)
    u0, s0 = fl["origin"]
    polys = [q + np.array([u0, s0]) for q in outline_polygons(fl["field"].astype(float), fl["h"], tol_mm=CUT_TOL_MM,
                                                              smooth_mm=CUT_SMOOTH_MM)]
    ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    holes = [np.column_stack([u + BOLT_D0 / 2 * np.cos(ang), s + BOLT_D0 / 2 * np.sin(ang)]) for u, s in fl["holes_flat"][:4]]
    holes += [_slot(u, s, BOLT_D0 / 2, SLOT_TRAVEL_MM) for u, s in fl["holes_flat"][4:]]  # top lip: vertical slots
    area = (float(fl["field"].sum()) * fl["h"] ** 2 - 6 * np.pi * (BOLT_D0 / 2) ** 2
            - 2 * 2 * SLOT_TRAVEL_MM * BOLT_D0)
    shift = np.array([fl["half"] + 5.0, -fl["s_bar"][0] + 5.0])  # DXF origin at the lower-left corner
    polys = [q + shift for q in polys + holes]
    bends = [b + shift for b in fl["bend_lines"]]
    return {"polygons": polys, "bend_lines": bends, "flat": fl, "area_mm2": area,
            "mass_kg": area * BRACE_T * 1e-9 * STEEL_DENSITY_KG_M3, **cut_metrics(polys)}


def _plate_brace_holes(g, n=24):
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return [np.column_stack([x + BOLT_D0 / 2 * np.cos(ang), y + BOLT_D0 / 2 * np.sin(ang)])
            for x, y in _brace_geometry(g)["plate_holes"]]


def _bearing(e1, e2, t, d0=BOLT_D0, d=BOLT_D, fu=S235_FU):
    """EN 1993-1-8 Table 3.4 bearing resistance of one bolt in one ply, no partial factor
    beyond gamma_M2 (newtons)."""
    k1 = min(2.8 * e2 / d0 - 1.7, 2.5)
    ab = min(e1 / (3 * d0), BOLT_FUB / fu, 1.0)
    return k1 * ab * fu * d * t / GAMMA_M2


def _brace_checks(g, cut, t_plate, sway, part):
    """Hand checks of the brace under the EN 1728 leg sideways static load and as a
    stability brace. Not FE. Forces per chair. See docs/FABRICATION.md."""
    from scipy import ndimage

    from formfollowsforce.fabrication import ec3_buckling_resistance

    fl, geo = part["flat"], part["flat"]["geometry"]
    H = LEG_SIDEWAYS_N
    A, I = BRACE_BAR * BRACE_T, BRACE_BAR * BRACE_T**3 / 12
    # Diagonal, between the centres of its end joints, in the plane of the brace.
    du = (fl["u_bend"] - BRACE_BAR / 2) + (BRACE_TOP_HALF - BRACE_BAR / 2)
    ds = fl["s_top_diag"] - 0.5 * sum(fl["s_bar"])
    L_d = float(np.hypot(du, ds))
    c = du / L_d  # horizontal (across-chair) share of the diagonal's axial force
    n_both = H / 2 / c  # both diagonals act, one in tension and one in compression
    n_tension_only = H / c  # the compression diagonal ignored
    pcr_d = np.pi**2 * STEEL_E_MPA * I / L_d**2  # pinned at both ends, about the weak axis, full length
    L_bot = 2 * fl["u_bend"]
    pcr_bot = np.pi**2 * STEEL_E_MPA * I / L_bot**2
    # Side plate around its brace holes: edge distance from the cut raster.
    # Padded, so the raster's own border (the floor and the back of the domain) counts as an edge.
    edt = ndimage.distance_transform_edt(np.pad(cut > 0.5, 1))[1:-1, 1:-1] * CUT_MM
    hole_edge = [float(edt[int(round(y / CUT_MM)), int(round(x / CUT_MM))]) for x, y in geo["plate_holes"]]
    # Bolts, two per joint, each taking half (tension-only diagonal force, the larger case).
    # Top joint: the lip lies on the tray's rear flange, so the across-chair force is shear and
    # bearing in that plane. Bottom joint: the tab lies on the plate, so the across-chair force
    # pulls the bolts in tension; the diagonal's in-plane (vertical) part is shear and bearing.
    n_vert = n_tension_only * ds / L_d
    shear = 0.6 * BOLT_FUB * BOLT_AS / GAMMA_M2
    tension = 0.9 * BOLT_FUB * BOLT_AS / GAMMA_M2
    notch = PANEL_FLANGE - _bend_deduction(SEAT_T) / 2 + SEAT_T
    top_bolt = np.hypot(H, n_vert) / 2
    bottom_shear, bottom_pull = n_vert / 2, H / 2
    bear_top = {
        "tray_rear_flange": _bearing(e1=(PANEL_GAP - PANEL_CLEARANCE) / 2 - notch - BRACE_TOP_HOLES,
                                         e2=PANEL_FLANGE - 15.0, t=SEAT_T),
        "brace_lip_4mm_slotted": SLOT_BEARING * _bearing(
            e1=BRACE_TOP_HALF - BRACE_TOP_HOLES,
            e2=min(BRACE_LIP - (BRACE_TOP_HOLE_Y - BRACE_BEND_Y) - SLOT_TRAVEL_MM,
                   BRACE_TOP_HOLE_Y - BRACE_BEND_Y - SLOT_TRAVEL_MM), t=BRACE_T),
    }
    bear_bottom = {"brace_tab_4mm": _bearing(e1=10.0, e2=BRACE_EDGE, t=BRACE_T),
                   "side_plate_5mm": _bearing(e1=min(hole_edge), e2=min(hole_edge), t=t_plate)}
    bolts = {
        "top": {"per_bolt_n": top_bolt, "shear_factor": shear / top_bolt,
                "bearing_factors": {k: v / top_bolt for k, v in bear_top.items()}},
        "bottom": {"per_bolt_shear_n": bottom_shear, "per_bolt_tension_n": bottom_pull,
                   "shear_factor": shear / bottom_shear, "tension_factor": tension / bottom_pull,
                   "bearing_factors": {k: v / bottom_shear for k, v in bear_bottom.items()}},
        "method": "EN 1993-1-8 Table 3.4, M6 8.8, fu 360 MPa for S235, gamma_M2 1.25",
    }
    # The foot below the bolts bends out of its plane, carrying H down to the floor.
    y_low = min(y for _, y in geo["plate_holes"])
    y_mid = float(np.mean([y for _, y in geo["plate_holes"]]))
    rows = range(int(round(1.0 / CUT_MM)), int(round(y_low / CUT_MM)))
    w_foot = min(float(cut[r, : int(round(g.depth / 2 / CUT_MM))].sum()) * CUT_MM for r in rows)
    m_foot = H * y_mid
    s_foot = 6 * m_foot / (w_foot * t_plate**2)
    # The tab carries the across-chair force from the web to its bolts (lever from the web face).
    lever = BRACE_TAB - BRACE_EDGE
    s_tab = 6 * H * lever / ((fl["s_bar"][1] - fl["s_bar"][0]) * BRACE_T**2)
    # Stability bracing (AISC 360-16 Appendix 6.2.1, panel bracing): required stiffness and strength.
    sum_p = 2 * sum(leg["compression_n"] for leg in sway["legs"].values()) if sway else 0.0
    L_b = g.seat_height - g.seat_rail
    beta_req = 2 * sum_p / (0.75 * L_b)
    k_brace = STEEL_E_MPA * A / L_d * c**2  # one diagonal, tension only; bolt slip not included
    p_req = 0.004 * sum_p
    checks = {
        "method": "hand calculation, not FE: the brace as a pin-jointed X between a top and a bottom bar",
        "load": {"leg_sideways_n": H, "source": "EN 1728 leg sideways static load test as quoted in SGS report "
                 "SDHL1603002667FT (seat 1000 N plus up to 300 N horizontally at seat level, towards the "
                 "restrained feet, 10 cycles)"},
        "brace_plane_tilt_deg": geo["theta_deg"],
        "diagonal": {"length_mm": L_d, "across_chair_share": c, "section_mm": [BRACE_BAR, BRACE_T],
                     "force_both_diagonals_n": n_both, "force_tension_only_n": n_tension_only,
                     "tension_yield_factor": S235_YIELD_MPA * A / n_tension_only,
                     "compression_euler_factor": pcr_d / n_both,
                     "compression_ec3_curve_c_factor": ec3_buckling_resistance(A, pcr_d) / n_both,
                     "slenderness": L_d / (BRACE_T / np.sqrt(12))},
        "bottom_bar": {"length_mm": L_bot, "force_n": H, "euler_factor": pcr_bot / H,
                       "ec3_curve_c_factor": ec3_buckling_resistance(A, pcr_bot) / H},
        "bolts": bolts,
        "plate_hole_edge_distance_mm": hole_edge, "edge_distance_min_mm": 1.2 * BOLT_D0,
        "foot_out_of_plane": {"moment_n_mm": m_foot, "min_width_mm": w_foot, "stress_mpa": s_foot,
                              "yield_factor": S235_YIELD_MPA / s_foot},
        "tab_bending": {"lever_mm": lever, "stress_mpa": s_tab, "yield_factor": S235_YIELD_MPA / s_tab},
        "stability_bracing": {"method": "AISC 360-16 Appendix 6.2.1 panel bracing, phi = 0.75; sum of leg "
                              "compressions of both plates in the governing case of sway_check",
                              "sum_leg_compression_n": sum_p, "storey_height_mm": L_b,
                              "required_stiffness_n_per_mm": beta_req, "brace_stiffness_n_per_mm": k_brace,
                              "stiffness_ratio": k_brace / beta_req if beta_req else None,
                              "required_strength_n": p_req,
                              "note": "brace stiffness from the steel alone; slip in the 0.6 mm hole clearance "
                                      "is not included"},
        "seat_tray_shear_mpa": H / (_seat_span(g)[1] * SEAT_T),
        "top_lip_slots": {"travel_each_way_mm": SLOT_TRAVEL_MM, "bearing_reduction": SLOT_BEARING,
                          "edge_distance_slot_end_to_lip_edge_mm":
                              BRACE_LIP - (BRACE_TOP_HOLE_Y - BRACE_BEND_Y) - SLOT_TRAVEL_MM,
                          "note": "vertical slots, bolts snug-tight with locking nuts, so the lip slides "
                                  "vertically; see production.joints.brace_compatibility"},
        "not_checked": "the seat tray as a diaphragm beyond its average shear stress; fatigue; the slack of "
                       "the top slots across the chair (0.6 mm, taken as an initial out-of-plumbness)",
    }
    yield_type = {
        "diagonal_tension": checks["diagonal"]["tension_yield_factor"],
        "foot_out_of_plane": checks["foot_out_of_plane"]["yield_factor"],
        "tab_bending": checks["tab_bending"]["yield_factor"],
        "bolts": min([bolts["top"]["shear_factor"], *bolts["top"]["bearing_factors"].values(),
                      bolts["bottom"]["shear_factor"], bolts["bottom"]["tension_factor"],
                      *bolts["bottom"]["bearing_factors"].values()]),
    }
    buckling = {"diagonal_both_acting": checks["diagonal"]["compression_euler_factor"],
                "bottom_bar_tension_only": checks["bottom_bar"]["euler_factor"]}
    checks["governing"] = {
        "yield_type_factor": min(yield_type.values()), "yield_type_by_check": yield_type,
        "buckling_factor": min(buckling.values()), "buckling_by_check": buckling,
        "margins": {"yield": YIELD_MARGIN, "buckling": BUCKLING_MARGIN},
        "passes": bool(min(yield_type.values()) >= YIELD_MARGIN and min(buckling.values()) >= BUCKLING_MARGIN
                       and min(hole_edge) >= 1.2 * BOLT_D0),
    }
    return checks


# --------------------------------------------------------------------------- joints (round 5e)
# The side-plate model puts the panel loads on the plate's top edge and post face. The panels
# really hang between the plates on bolts, so every panel force enters a plate at three 6.6 mm
# holes. _joint_checks loads the cut plate (holes included, 0.25 mm pixels) through its bolts,
# under the three EN load cases and two ways of standing on the floor, and checks the bolts
# (EN 1993-1-8), the fit of the folded parts, and the brace's vertical compatibility.
JOINT_MESHES = (0.25, 0.5)  # 0.25 mm is calibrated against the open-hole concentration in tests/test_joints.py
LEG_FORWARD_SEAT_N = 1000.0  # EN 1728 leg forward static load, as recorded in round 5b from the SGS report
LEG_FORWARD_N = 400.0  # horizontal, forward, at seat level
FOOT_BAND_MM = 10.0  # stress next to the supported floor nodes is a support artifact, as in analyze_plate
HOLE_RING_MM = 2.0  # "at a hole": within this distance of the hole's edge


def _plate_hole_sites(g):
    seat_back = [tuple(np.mean(q, axis=0)) for q in _bolt_holes(g)]
    return {"seat": seat_back[:3], "back": seat_back[3:],
            "brace": [tuple(map(float, q)) for q in _brace_geometry(g)["plate_holes"]]}


def _tray_deflection(force_n, pad_mm, span_mm, inertia, z_from_centre):
    """Deflection (mm) of a simply supported beam (span, E I) under a central pad load, at a
    distance z from midspan, by integrating the bending moment twice (no shear deformation)."""
    xs = np.linspace(0.0, span_mm, 4001)
    q = np.where(np.abs(xs - span_mm / 2) <= pad_mm / 2, force_n / pad_mm, 0.0)
    shear = force_n / 2 - np.concatenate([[0.0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(xs))])
    moment = np.concatenate([[0.0], np.cumsum(0.5 * (shear[1:] + shear[:-1]) * np.diff(xs))])
    kappa = moment / (STEEL_E_MPA * inertia)
    slope = np.concatenate([[0.0], np.cumsum(0.5 * (kappa[1:] + kappa[:-1]) * np.diff(xs))])
    w = np.concatenate([[0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * np.diff(xs))])
    w -= xs / span_mm * w[-1]  # w(0) = w(L) = 0
    return float(-np.interp(span_mm / 2 - z_from_centre, xs, w))  # downward positive


def _reinforce(members, scale, g):
    """Leg bars (near-vertical, wholly below the seat rail, as in sway_check) widened to
    LEG_MIN_WIDTH_MM. Returns the new members and the list of changes."""
    from formfollowsforce.fabrication import Member

    y_top = g.seat_height - g.seat_rail / 2 + 2.5
    out, changed = [], []
    for i, m in enumerate(members):
        dx, dy = abs(m.b[0] - m.a[0]), abs(m.b[1] - m.a[1])
        if max(m.a[1], m.b[1]) <= y_top and dy >= dx and m.width * scale < LEG_MIN_WIDTH_MM:
            out.append(Member(m.a, m.b, LEG_MIN_WIDTH_MM / scale, m.path, m.path_length))
            changed.append({"member": i, "from_mm": m.width * scale, "to_mm": LEG_MIN_WIDTH_MM})
        else:
            out.append(m)
    return out, changed


def _joint_checks(g, d, t, panels, brace_part, meshes=JOINT_MESHES):
    """Run _joint_checks_at on each mesh; plate factors govern as the lowest over the meshes, the
    rest (bolts, compatibility, fit) is taken from the finest."""
    runs = {hh: _joint_checks_at(g, d, t, panels, brace_part, hh) for hh in meshes}
    fine = runs[min(meshes)]
    out = dict(fine)
    out["element_mm"] = list(meshes)
    out["plate"] = {f"{hh:g}mm": r["plate"] for hh, r in runs.items()}
    gov = dict(fine["governing"])
    gov["plate_yield_factor"] = min(r["governing"]["plate_yield_factor"] for r in runs.values())
    gov["plate_yield_factor_by_mesh"] = {f"{hh:g}mm": r["governing"]["plate_yield_factor"] for hh, r in runs.items()}
    gov["bar_buckling_factor_braced"] = min(r["governing"]["bar_buckling_factor_braced"] for r in runs.values())
    gov["passes"] = bool(gov["plate_yield_factor"] >= YIELD_MARGIN and gov["bar_buckling_factor_braced"] >= BUCKLING_MARGIN
                         and gov["bolt_factor"] >= YIELD_MARGIN)
    out["governing"] = gov
    return out


def _joint_checks_at(g, d, t, panels, brace_part, h, fillet=None, post_fillet=None, fields=None):
    from formfollowsforce.fabrication import ChairGeometry, member_buckling
    from formfollowsforce.joints import (
        GAMMA_M3_ULS,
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

    fillet = PROD_FILLET_MM if fillet is None else fillet
    post_fillet = POST_FILLET_MM if post_fillet is None else post_fillet
    pj = side_plate_problem(h=h, g=ChairGeometry(heel=HEEL_MM, post_fillet=post_fillet))
    p = pj.problem
    solid0 = rasterize_members(d["members"], (p.nely, p.nelx), h, d["scale"], fillet_mm=fillet,
                               keep=p.passive_solid, forbid=p.passive_void) > 0.5
    sites = _plate_hole_sites(g)
    all_holes = sites["seat"] + sites["back"] + sites["brace"]
    solid = cut_holes(solid0, h, all_holes)
    ny = solid.shape[0]
    nodes = np.flatnonzero(solid_nodes(solid))
    nxy = node_xy(nodes, ny, h)
    floor = nodes[nxy[:, 1] == 0.0]
    floor_x = node_xy(floor, ny, h)[:, 0]
    feet = {"rear": floor[floor_x < g.depth / 2], "front": floor[floor_x >= g.depth / 2]}

    # Per plate: half of each force, on the panel that carries it, at its pad centre.
    half = 1.0 / g.plates
    y_seat = g.seat_height
    yb = g.seat_height + g.back_load_height
    cases = {
        "seat_and_back": {"groups": {"seat": ((0.0, -EN12520_SEAT_N * half), (g.seat_pad_center, y_seat)),
                                     "back": ((-EN12520_BACK_N * half, 0.0), (g.post_front_x(yb), yb))},
                          "stopped": "rear", "seat_force_n": EN12520_SEAT_N},
        "front_edge": {"groups": {"seat": ((0.0, -EN12520_FRONT_EDGE_N * half),
                                           (g.seat_front - g.front_edge_strip / 2, y_seat))},
                       "stopped": "rear", "seat_force_n": EN12520_FRONT_EDGE_N},
        "leg_forward": {"groups": {"seat": ((LEG_FORWARD_N * half, -LEG_FORWARD_SEAT_N * half),
                                            (g.seat_pad_center, y_seat))},
                        "stopped": "front", "seat_force_n": LEG_FORWARD_SEAT_N},
    }
    names = list(cases)
    bolt_forces, loads = {}, []
    for name, c in cases.items():
        ids, fs = [], []
        bolt_forces[name] = {}
        for grp, (force, point) in c["groups"].items():
            bf = bolt_group_forces(np.array(sites[grp]), np.array(force), np.array(point))
            bolt_forces[name][grp] = bf
            for centre, f in zip(sites[grp], bf):
                n_, f_ = hole_bearing_loads(solid, h, centre, f)
                ids.append(n_)
                fs.append(f_)
        loads.append((np.concatenate(ids), np.vstack(fs)))

    # Supports. "clamped": every floor node held both ways (the model of rounds 5-5d and the clamped
    # test set-up). "floor": the foot against the test stops held both ways, the other foot only
    # vertically, free to slide (no friction counted): the frame can splay.
    variants = {"clamped": ({int(n): (True, True) for n in floor}, names)}
    for stopped in ("rear", "front"):
        cs = [n for n in names if cases[n]["stopped"] == stopped]
        other = "front" if stopped == "rear" else "rear"
        fixed = {int(n): (True, True) for n in feet[stopped]}
        fixed.update({int(n): (False, True) for n in feet[other]})
        variants[f"floor_{stopped}_stopped"] = (fixed, cs)

    ys, xs = np.nonzero(solid)
    cx, cy = (xs + 0.5) * h, (ys + 0.5) * h
    hole_d = np.min([np.hypot(cx - x, cy - y) for x, y in all_holes], axis=0) - BOLT_D0 / 2
    away = cy >= FOOT_BAND_MM
    at_hole = away & (hole_d <= HOLE_RING_MM)
    rest = away & ~at_hole

    def hole_disp(U, k, centre):
        ring = np.hypot(nxy[:, 0] - centre[0], nxy[:, 1] - centre[1]) <= BOLT_D0 / 2 + 0.75 * h
        return np.array([U[2 * nodes[ring], k].mean(), U[2 * nodes[ring] + 1, k].mean()])

    geo = brace_part["flat"]["geometry"]
    lip = np.array([geo["x_top"], BRACE_TOP_HOLE_Y])
    I_tray = panels["seat_panel"]["beam_check"]["second_moment_mm4"]
    span = PANEL_GAP - PANEL_CLEARANCE
    fl = brace_part["flat"]
    du = (fl["u_bend"] - BRACE_BAR / 2) + (BRACE_TOP_HALF - BRACE_BAR / 2)
    ds = fl["s_top_diag"] - 0.5 * sum(fl["s_bar"])
    L_d = float(np.hypot(du, ds))
    s_vert = ds / L_d
    A_d, I_d = BRACE_BAR * BRACE_T, BRACE_BAR * BRACE_T**3 / 12
    pcr_d = np.pi**2 * STEEL_E_MPA * I_d / L_d**2

    plate, compat = {}, {}
    for vname, (fixed, cs) in variants.items():
        idx = [names.index(n) for n in cs]
        t0 = time.time()
        res = solid_plate_fe(solid, h, t, [loads[i] for i in idx], fixed)
        print(f"joints {h:g} mm: {vname}: {res['dofs']} dofs, {time.time() - t0:.0f} s", flush=True)
        vm = res["von_mises"][:, ys, xs]
        if fields is not None:
            for j, name in enumerate(cs):
                fields[(vname, name)] = np.where(solid, res["von_mises"][j], np.nan)
        rows = member_buckling(d["members"], res["stress"], solid.astype(float), h, t, d["scale"])
        out = {}
        for j, name in enumerate(cs):
            k_all = int(np.argmax(np.where(away, vm[j], -1)))
            k_hole = int(np.argmax(np.where(at_hole, vm[j], -1)))
            k_rest = int(np.argmax(np.where(rest, vm[j], -1)))
            comp = [(r["member"], r["axial_n_by_case"][j]) for r in rows
                    if r["axial_n_by_case"][j] is not None and r["axial_n_by_case"][j] < 0]
            bars = []
            for r in rows:
                N = r["axial_n_by_case"][j]
                if N is None or N >= 0:
                    continue
                w = r["width_mm"]
                pcr = np.pi**2 * STEEL_E_MPA * (w * t**3 / 12) / r["length_mm"] ** 2
                bars.append(pcr / -N)
                ch = r["chain"]
                Ns = [rows[i]["axial_n_by_case"][j] for i in ch["members"] if rows[i]["axial_n_by_case"][j] is not None]
                if Ns and min(Ns) < 0:
                    pc = np.pi**2 * STEEL_E_MPA * (ch["width_mm"] * t**3 / 12) / ch["length_mm"] ** 2
                    bars.append(pc / -min(Ns))
            R = res["reactions"][:, j]
            reac = {foot: {"x_n": float(R[2 * fn].sum()), "y_n": float(R[2 * fn + 1].sum())} for foot, fn in feet.items()}
            out[name] = {
                "max_von_mises_mpa": float(vm[j][k_all]), "at_xy_mm": [float(cx[k_all]), float(cy[k_all])],
                "max_at_holes_mpa": float(vm[j][k_hole]), "at_holes_xy_mm": [float(cx[k_hole]), float(cy[k_hole])],
                "max_elsewhere_mpa": float(vm[j][k_rest]), "elsewhere_xy_mm": [float(cx[k_rest]), float(cy[k_rest])],
                "yield_factor": S235_YIELD_MPA / float(vm[j][k_all]),
                "min_bar_buckling_factor_braced": float(min(bars)) if bars else None,
                "compressed_bars": len(comp),
                "floor_reactions_n": reac,
                "max_displacement_mm": float(np.sqrt(res["U_mm"][0::2, j] ** 2 + res["U_mm"][1::2, j] ** 2).max()),
            }
            # Brace compatibility: the seat tray, bolted tight to the plate, moves with its three
            # seat bolts as a rigid body; the brace's top lip sits on its rear flange, 150 mm either
            # side of the centre, where the tray also sags as a beam. The bottom tabs move with the
            # rear foot. A tight brace would be squeezed by the difference.
            hs = np.array([hole_disp(res["U_mm"], j, c) for c in sites["seat"]])
            rs = np.array(sites["seat"]) - np.mean(sites["seat"], axis=0)
            a = hs.mean(axis=0)
            theta = float(np.sum(rs[:, 0] * hs[:, 1] - rs[:, 1] * hs[:, 0]) / np.sum(rs**2))
            rl = lip - np.mean(sites["seat"], axis=0)
            u_lip = a + theta * np.array([-rl[1], rl[0]])
            u_bot = np.mean([hole_disp(res["U_mm"], j, c) for c in sites["brace"]], axis=0)
            sag = _tray_deflection(cases[name]["seat_force_n"], g.seat_pad_width, span, I_tray, BRACE_TOP_HOLES)
            shorten = float(-(u_lip[1] - u_bot[1]) + sag)
            n_diag = STEEL_E_MPA * A_d / L_d * shorten * s_vert
            compat.setdefault(name, {})[vname] = {
                "plate_lip_minus_foot_vertical_mm": float(u_lip[1] - u_bot[1]),
                "tray_sag_at_lip_bolts_mm": sag, "brace_shortening_if_tight_mm": shorten,
                "diagonal_force_if_tight_n": float(n_diag),
                "diagonal_euler_factor_if_tight": float(pcr_d / n_diag) if n_diag > 0 else None,
            }
        plate[vname] = out

    # Bolts: the largest force on each bolt of a group over the three cases (per plate).
    worst = {}
    for grp in ("seat", "back"):
        fmax = max(float(np.hypot(*bf.T).max()) for c in bolt_forces.values() for gname, bf in c.items() if gname == grp)
        e_plate = min(edge_distance(solid0, h, c) for c in sites[grp])
        t_panel = SEAT_T if grp == "seat" else BACK_T
        e_panel = PANEL_FLANGE - HOLE_BELOW_SURFACE  # hole to the flange's free edge
        worst[grp] = {
            "max_bolt_force_n": fmax,
            "shear_factor": shear_resistance() / fmax,
            "bearing_factors": {f"side_plate_{t:g}mm": bearing_resistance(e_plate, t) / fmax,
                                f"{grp}_panel_flange_{t_panel:g}mm": bearing_resistance(e_panel, t_panel) / fmax},
            "edge_distance_plate_mm": e_plate, "edge_distance_panel_mm": e_panel,
            "slip_factor_preloaded": slip_resistance(gamma=GAMMA_M3_ULS) / fmax,
        }
    torque = tightening_torque()
    bd_seat, bd_back = _bend_deduction(SEAT_T), _bend_deduction(BACK_T)
    fit = {
        "rule": "with a real deduction of (assumed + delta) per 90 deg bend, the formed width over a tray's side "
                "flanges, or over the brace's tabs, grows by delta (two bends); a tab hole moves delta / 2 from "
                "the brace web",
        "clear_gap_mm": PANEL_CLEARANCE,
        "max_extra_deduction_mm": PANEL_CLEARANCE / formed_growth(1.0, 2),
        "brace_tab_hole_shift_limit_mm": (BOLT_D0 - BOLT_D) / formed_growth(1.0, 1),
        "assumed_deductions_mm": {"seat_4mm": bd_seat, "back_2.5mm": bd_back, "brace_4mm_90deg": fl["bd90"]},
        "note": "a part narrower than the gap (delta < 0) leaves a gap at the flanges; shim it with washers "
                "rather than pull the flanges in with the bolts",
    }
    # Forward tipping in the leg forward test: about the front edge of the front feet.
    x_front = float(node_xy(feet["front"], ny, h)[:, 0].max())
    gov_plate = min(r["yield_factor"] for v in plate.values() for r in v.values())
    gov_bars = min(r["min_bar_buckling_factor_braced"] for v in plate.values() for r in v.values()
                   if r["min_bar_buckling_factor_braced"])
    bolt_min = min([w["shear_factor"] for w in worst.values()]
                   + [f for w in worst.values() for f in w["bearing_factors"].values()])
    compat_tight = min(c["diagonal_euler_factor_if_tight"] for cc in compat.values() for c in cc.values()
                       if c["diagonal_euler_factor_if_tight"])
    return {
        "method": ("2-D plane-stress FE of the cut side plate on 0.25 mm pixels with its eight bolt holes cut out "
                   "(solid pixels only, direct solve), each panel force put on its bolts by the elastic bolt-group "
                   "method and on each hole as a cosine-weighted bearing load; EN 1993-1-8 for the bolts. Linear, "
                   "nominal S235; not 3-D, not a test"),
        "element_mm": h,
        "loads": {"seat_and_back": "seat 1300 N on the seat pad + back 450 N rearward at the back pad (EN 12520)",
                  "front_edge": "1300 N at the centre of the front 80 mm strip (EN 12520)",
                  "leg_forward": (f"seat {LEG_FORWARD_SEAT_N:.0f} N on the seat pad + {LEG_FORWARD_N:.0f} N forward at "
                                  "seat level (EN 1728 leg forward static load, as recorded from the SGS report in "
                                  "round 5b; the stops are taken at the front feet, an assumption)"),
                  "per_plate": "half of each"},
        "supports": {"clamped": "every floor node of both feet held both ways (rounds 5-5d, and the clamped test)",
                     "floor_rear_stopped": "rear foot held both ways (test stops), front foot vertical only",
                     "floor_front_stopped": "front foot held both ways (test stops), rear foot vertical only"},
        "stress_note": (f"von Mises at element centres, excluding the {FOOT_BAND_MM:g} mm band at the floor; 'at holes' "
                        f"is within {HOLE_RING_MM:g} mm of a hole edge. A 0.25 mm pixel hole lands within 10% of the "
                        "finite-width open-hole concentration (tests/test_joints.py); a finer pixel overshoots"),
        "plate": plate,
        "bolts": {"per_plate_groups": worst, "bolt": "M6 8.8 in 6.6 mm holes",
                  "preload_n": preload(), "tightening_torque_nm_k02": torque,
                  "note": ("bearing with e1 = e2 = the smallest edge distance; slip with the full EN 1993-1-8 preload "
                           "0.7 fub As, mu 0.2 (untreated surfaces), gamma_M3 1.25; the torque uses a nominal k = 0.2 "
                           "and the bolt supplier's value governs")},
        "brace_compatibility": {"diagonal_euler_n": pcr_d, "diagonal_length_mm": L_d, "vertical_share": s_vert,
                                "by_case": compat,
                                "note": ("if the brace were bolted tight at both ends, its diagonals would have to "
                                         "shorten with the tray; the top lip is therefore slotted vertically "
                                         f"(+-{SLOT_TRAVEL_MM:g} mm) and its bolts are snug-tight only")},
        "bend_fit": fit,
        "forward_tipping": {"edge_x_mm": x_front,
                            "overturning_n_mm": LEG_FORWARD_N * g.seat_height,
                            "restoring_seat_n_mm": LEG_FORWARD_SEAT_N * (x_front - g.seat_pad_center),
                            "factor_without_chair_weight": LEG_FORWARD_SEAT_N * (x_front - g.seat_pad_center)
                            / (LEG_FORWARD_N * g.seat_height)},
        "governing": {"plate_yield_factor": gov_plate, "bar_buckling_factor_braced": gov_bars,
                      "bolt_factor": bolt_min, "brace_diagonal_factor_if_tight": compat_tight,
                      "margins": {"yield": YIELD_MARGIN, "buckling": BUCKLING_MARGIN},
                      "passes": bool(gov_plate >= YIELD_MARGIN and gov_bars >= BUCKLING_MARGIN
                                     and bolt_min >= YIELD_MARGIN)},
    }


def _joint_figure(g, d, t, panels, brace_part, prod_members):
    """Von Mises maps, plate loaded through its bolts, before and after the round 5e reinforcement."""
    h = 0.5
    runs = {}
    for label, members, fil, post in (("as cut from the optimizer (round 5d)", d["members"], FILLET_MM, 0.0),
                                       ("reinforced (round 5e)", prod_members, PROD_FILLET_MM, POST_FILLET_MM)):
        f = {}
        j = _joint_checks_at(g, {"members": members, "scale": d["scale"]}, t, panels, brace_part, h, fil, post, f)
        runs[label] = (f, j["plate"])
    show = [("floor_rear_stopped", "seat_and_back", "seat 1300 N + back 450 N, rear feet stopped"),
            ("floor_front_stopped", "leg_forward", "leg forward: seat 1000 N + 400 N forward, front feet stopped")]
    fig, axes = plt.subplots(2, 2, figsize=(10, 11.5))
    vmax = 235.0
    for i, (label, (f, plate)) in enumerate(runs.items()):
        for k, (v, c, title) in enumerate(show):
            ax = axes[k, i]
            im = ax.imshow(f[(v, c)], origin="lower", extent=(0, f[(v, c)].shape[1] * h, 0, f[(v, c)].shape[0] * h),
                           cmap="magma_r", vmin=0, vmax=vmax)
            r = plate[v][c]
            ax.plot(*r["at_xy_mm"], marker="o", mfc="none", mec="tab:cyan", ms=14, mew=2)
            ax.set_title(f"{label}\n{title}\nmax {r['max_von_mises_mpa']:.0f} MPa (circle), yield factor "
                         f"{r['yield_factor']:.2f}", fontsize=8.5)
            ax.set_xlim(-5, g.depth + 5)
            ax.set_ylim(-5, g.height + 5)
            ax.set_aspect("equal")
    fig.colorbar(im, ax=axes, shrink=0.6, label="von Mises (MPa), 5 mm S235; colour scale ends at the 235 MPa yield")
    fig.suptitle("Side plate loaded through its bolt holes (0.25 mm checks in results; this figure 0.5 mm pixels). "
                 "Simulation, not a test.", fontsize=9)
    fig.savefig(MEDIA / "joint_check.png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return {"element_mm": h, "runs": {label: plate for label, (_, plate) in runs.items()}}


def _brace_mesh(g, t):
    """3-D mesh of the formed brace for rendering: web, tabs and lip from the flat raster at 1 mm, bends sharp."""
    import trimesh
    from skimage import measure

    fl = _brace_flat(g, h=1.0)
    geo = fl["geometry"]
    th = np.radians(geo["theta_deg"])
    u0, s0 = fl["origin"]
    field = fl["field"]
    ns, nu = field.shape
    s_grid = s0 + (np.arange(ns) + 0.5) * fl["h"]
    u_grid = u0 + (np.arange(nu) + 0.5) * fl["h"]
    meshes = []
    regions = {
        "web": (np.abs(u_grid)[None, :] <= fl["u_bend"]) & (s_grid[:, None] <= fl["s_bend"]),
        "lip": (s_grid[:, None] > fl["s_bend"]) & np.ones((1, nu), bool),
        "tabs": (np.abs(u_grid)[None, :] > fl["u_bend"]) & np.ones((ns, 1), bool),
    }
    centre_y = t + PANEL_GAP / 2  # across-chair centre in assembly coordinates
    for name, mask in regions.items():
        f = (field & mask).astype(np.float32)
        if f.sum() == 0:
            continue
        vol = np.pad(np.repeat(f[None], int(round(BRACE_T)), axis=0), 1)
        verts, faces, _, _ = measure.marching_cubes(vol, 0.5)
        w = verts[:, 0] - 1 + 0.5 - BRACE_T / 2  # through the thickness, about the mid-plane
        s = s0 + (verts[:, 1] - 1 + 0.5) * fl["h"]
        u = u0 + (verts[:, 2] - 1 + 0.5) * fl["h"]
        if name == "web":
            x = geo["xw0"] + s * np.sin(th) + w * np.cos(th)
            y = s * np.cos(th) - w * np.sin(th)
            zc = u
        elif name == "lip":
            x = geo["x_top"] + w
            y = BRACE_BEND_Y + (s - fl["s_bend"])
            zc = u
        else:  # tabs: folded rearward against the plates' inner faces
            sgn = np.sign(u)
            d = np.abs(u) - fl["u_bend"]
            x = geo["xw0"] + s * np.sin(th) - d * np.cos(th)
            y = s * np.cos(th) + d * np.sin(th)
            zc = sgn * (geo["w_out"] / 2 - BRACE_T / 2) + w * sgn
        verts3 = np.column_stack([x, centre_y + zc, y])
        meshes.append(trimesh.Trimesh(verts3, faces[:, ::-1], process=True))
    return trimesh.util.concatenate(meshes)


def _assembly_mesh(fine, g, t, panels):
    """A 3-D mesh of the assembled chair for rendering only: side plates extruded
    from the 1 mm raster of the bars, seat and back panels as plain boxes of their sheet thickness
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
    seat = trimesh.creation.box(extents=(seat_depth, width, SEAT_T))
    seat.apply_translation((x0 + seat_depth / 2, t + width / 2, g.seat_height - SEAT_T / 2))  # top surface on the seat line
    back = trimesh.creation.box(extents=(BACK_T, width, BACK_PANEL_LEN))
    ang = np.radians(g.back_recline_deg)
    back.apply_transform(trimesh.transformations.rotation_matrix(-ang, (0, 1, 0)))
    yc = g.seat_height + BACK_PANEL_BOTTOM + BACK_PANEL_LEN / 2 * np.cos(ang)
    back.apply_translation((g.post_front_x(yc) - BACK_T / 2, t + width / 2, yc))  # front surface on the post face
    chair = trimesh.util.concatenate([left, right, seat, back, _brace_mesh(g, t)])
    chair.export(MODELS / "assembly.stl")


def _web_figure(g, panels, study):
    """Seat web: plate stress at the test position for 2 mm and the production thickness."""
    a = PANEL_GAP - PANEL_CLEARANCE
    x0, b = _seat_span(g)
    pad = g.seat_pad_center - x0
    t_prod = panels["seat_panel"]["thickness_mm"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), constrained_layout=True)
    res = [_web_plate(a, b, t, EN12520_SEAT_N, (a / 2, pad), g.seat_pad_width) for t in (2.0, t_prod)]
    vmax = float(res[0]["von_mises"].max())
    for ax, r, t in zip(axes, res, (2.0, t_prod)):
        im = ax.imshow(r["von_mises"], origin="lower", extent=(0, a, 0, b), cmap="magma", vmin=0, vmax=vmax)
        ax.set_title(f"{t:g} mm web: max {r['von_mises'].max():.0f} MPa, deflection {r['w'].max():.1f} mm", fontsize=10)
        ax.set_xlabel("across the chair (mm)")
        ax.set_ylabel("from the rear flange (mm)")
        ax.add_patch(plt.Circle((a / 2, pad), g.seat_pad_width / 2, fill=False, color="w", lw=1, ls=":"))
    fig.colorbar(im, ax=axes, shrink=0.85, label="plate bending, surface von Mises (MPa)")
    fig.suptitle("Seat web under 1300 N on a 200 mm disc (dotted), simply supported on its four flanges; "
                 "linear plate, finite differences; S235 yields at 235 MPa", fontsize=9)
    fig.savefig(MEDIA / "seat_web_plate.png", dpi=130)
    plt.close(fig)


def _brace_figure(brace):
    """Flat pattern of the cross-brace: cut path, bend lines, holes."""
    fig, ax = plt.subplots(figsize=(8, 7))
    for q in brace["polygons"]:
        qq = np.vstack([q, q[:1]])
        ax.plot(qq[:, 0], qq[:, 1], color="k", lw=1)
    for b in brace["bend_lines"]:
        ax.plot(b[:, 0], b[:, 1], color="tab:red", lw=1, ls="--")
    ax.set_aspect("equal")
    ax.set_xlabel("mm")
    ax.set_title(f"cross_brace.dxf (S235, {BRACE_T:g} mm, flat pattern)\nblack: cut path   red dashed: bend lines "
                 f"(tabs 90 deg, top lip {brace['flat']['top_bend_deg']:.1f} deg)", fontsize=10)
    ax.grid(alpha=0.25)
    fig.savefig(MEDIA / "cross_brace_drawing.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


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
    polys = (outline_polygons(cut.astype(float), CUT_MM, tol_mm=CUT_TOL_MM, smooth_mm=CUT_SMOOTH_MM) + _bolt_holes(g)
             + _plate_brace_holes(g))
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
