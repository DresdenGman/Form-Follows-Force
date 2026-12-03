"""Round 4: seat the finished gyroid shade on the binarized lamp stand, on the meshes.

Round 3 checked the socket against element centers of a 0.3-threshold stand
density and assumed the shade's z = 0 sits on the top of the stand. This script
uses the two files that would be printed:

- stand: ``models/lamp_stand_only_scale.stl``, the 0.5-threshold binary stand
  (the field that the stand's compliance, ratio, and buckling factor describe);
- shade: ``examples/surfaces/gyroid_shade_finished.stl``.

The socket is an open tube with no axial stop. Under its own weight the shade
slides down the stand until the bore touches the stand. Because the bore is a
circle, the two do not touch at a height z exactly when every point of the
stand's cross-section at z lies inside the bore radius there. So the test uses
the largest radius of each stand cross-section, r_stand(z), and the smallest
radius of each shade cross-section, r_bore(z), both from exact mesh sections.

Writes docs/surfaces/round4_lamp_fit.json, the figure
docs/surfaces/figures/lamp_fit_round4.png, the centered stand part
examples/surfaces/lamp_round4_stand.stl, and the seated two-body assembly
examples/surfaces/lamp_round4_assembly.stl. Geometry only: no tolerance stack,
no friction, no print shrinkage.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parents[2]
STAND = ROOT / "models" / "lamp_stand_only_scale.stl"
SHADE = ROOT / "examples" / "surfaces" / "gyroid_shade_finished.stl"
OUT_JSON = ROOT / "docs" / "surfaces" / "round4_lamp_fit.json"
OUT_FIG = ROOT / "docs" / "surfaces" / "figures" / "lamp_fit_round4.png"
OUT_STAND = ROOT / "examples" / "surfaces" / "lamp_round4_stand.stl"
OUT_ASSEMBLY = ROOT / "examples" / "surfaces" / "lamp_round4_assembly.stl"

# Nominal socket from docs/surfaces/round3.md, for the record only; the test uses the mesh.
NOMINAL_BORE_MM = 15.5
NOMINAL_DEPTH_MM = 9.0
DZ = 0.05  # mm, section spacing and drop step


def radial_profile(mesh: trimesh.Trimesh, zs: np.ndarray, which: str) -> np.ndarray:
    """Largest (``max``) or smallest (``min``) radius of the section at each z. NaN if empty."""
    out = np.full(zs.shape, np.nan)
    sections = mesh.section_multiplane(plane_origin=[0.0, 0.0, 0.0], plane_normal=[0.0, 0.0, 1.0], heights=list(zs))
    for i, sec in enumerate(sections):
        if sec is None or len(sec.vertices) == 0:
            continue
        r = np.hypot(sec.vertices[:, 0], sec.vertices[:, 1])
        out[i] = r.max() if which == "max" else r.min()
    return out


def main() -> None:
    stand = trimesh.load_mesh(STAND)
    shade = trimesh.load_mesh(SHADE)
    # The stand mesh is written in element-center coordinates; its axis is the xy center
    # of its bounds (the field is mirror-symmetric in x and y).
    axis = 0.5 * (stand.bounds[0, :2] + stand.bounds[1, :2])
    stand.apply_translation([-axis[0], -axis[1], 0.0])
    stand_top = float(stand.bounds[1, 2])
    stand_bottom = float(stand.bounds[0, 2])

    z_stand = np.arange(stand_bottom + DZ, stand_top, DZ)
    r_stand = radial_profile(stand, z_stand, "max")
    z_shade = np.arange(float(shade.bounds[0, 2]) + DZ, float(shade.bounds[1, 2]), DZ)
    r_bore = radial_profile(shade, z_shade, "min")
    socket_bottom = float(shade.bounds[0, 2])
    # Bore radius over the socket proper (below the shade's z = 0).
    in_socket = z_shade <= 0.0
    bore_socket = r_bore[in_socket & np.isfinite(r_bore)]

    def clearance_at(offset: float) -> tuple[float, float]:
        """Smallest r_bore - r_stand over the overlap, and the stand height where it occurs."""
        z_in_shade = z_stand - offset
        ok = (z_in_shade >= z_shade[0]) & (z_in_shade <= z_shade[-1]) & np.isfinite(r_stand)
        if not np.any(ok):
            return np.inf, np.nan
        bore = np.interp(z_in_shade[ok], z_shade, np.nan_to_num(r_bore, nan=np.inf))
        gap = bore - r_stand[ok]
        k = int(np.argmin(gap))
        return float(gap[k]), float(z_stand[ok][k])

    # Round 3's assumption: shade z = 0 on the top of the stand.
    assumed_offset = stand_top
    assumed_gap, assumed_where = clearance_at(assumed_offset)

    # Drop the shade from above the stand until the first contact.
    offset = stand_top - socket_bottom + 1.0
    seated = None
    while offset > stand_bottom:
        gap, where = clearance_at(offset - DZ)
        if gap <= 0.0:
            seated = offset
            break
        offset -= DZ
    if seated is None:
        raise SystemExit("the shade passed the whole stand without touching it")
    contact_gap, contact_z = clearance_at(seated)
    engaged = stand_top - (seated + socket_bottom)
    # Radial play above the contact, inside the socket.
    z_in = z_stand - seated
    band = (z_in >= socket_bottom) & (z_in <= 0.0) & np.isfinite(r_stand)
    bore_band = np.interp(z_in[band], z_shade, np.nan_to_num(r_bore, nan=np.inf))
    play = bore_band - r_stand[band]

    result = {
        "label": "geometry check on meshes, not a fitted joint or a measurement",
        "stand_stl": str(STAND.relative_to(ROOT)),
        "shade_stl": str(SHADE.relative_to(ROOT)),
        "stand_height_mm": stand_top - stand_bottom,
        "stand_top_mm": stand_top,
        "socket_bottom_in_shade_frame_mm": socket_bottom,
        "bore_radius_mesh_mm": {"min": float(bore_socket.min()), "median": float(np.median(bore_socket)), "max": float(bore_socket.max())},
        "nominal": {"bore_radius_mm": NOMINAL_BORE_MM, "depth_mm": NOMINAL_DEPTH_MM},
        "round3_assumption": {
            "shade_z0_at_stand_mm": assumed_offset,
            "min_radial_gap_mm": assumed_gap,
            "at_stand_z_mm": assumed_where,
            "interferes": bool(assumed_gap <= 0.0),
        },
        "seated": {
            "shade_z0_at_stand_mm": seated,
            "drop_below_stand_top_mm": stand_top - seated,
            "contact_stand_z_mm": contact_z,
            "contact_radial_gap_mm": contact_gap,
            "stand_length_inside_socket_mm": engaged,
            "radial_play_in_socket_mm": {
                "min": float(play.min()),
                "median": float(np.median(play)),
                "max": float(play.max()),
            },
            "drop_step_mm": DZ,
        },
        "method": (
            "Exact planar sections every 0.05 mm. r_stand(z) is the largest vertex radius of the stand "
            "section, r_bore(z) the smallest of the shade section. No contact at z iff r_stand < r_bore "
            "there, because the bore is a circle. The shade is lowered in 0.05 mm steps until the first "
            "height with r_stand >= r_bore."
        ),
    }

    # Parts and assembly.
    OUT_STAND.parent.mkdir(parents=True, exist_ok=True)
    stand.export(OUT_STAND)
    placed = shade.copy()
    placed.apply_translation([0.0, 0.0, seated])
    assembly = trimesh.util.concatenate([stand, placed])
    assembly.export(OUT_ASSEMBLY)
    bodies = assembly.split(only_watertight=False)
    result["exports"] = {
        "stand_part": str(OUT_STAND.relative_to(ROOT)),
        "shade_part": str(SHADE.relative_to(ROOT)) + f" (unchanged; translate by z = {seated:.2f} mm to seat it)",
        "assembly": str(OUT_ASSEMBLY.relative_to(ROOT)),
        "assembly_bytes": OUT_ASSEMBLY.stat().st_size,
        "assembly_bodies": len(bodies),
        "stand_watertight": bool(stand.is_watertight),
        "shade_watertight": bool(shade.is_watertight),
        "note": "The assembly file is two separate bodies in one STL, for viewing. It is not one printable solid.",
    }
    OUT_JSON.write_text(json.dumps(result, indent=2))

    # Figure: meridian profiles around the joint, and the seated assembly.
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(12, 7.4), dpi=130, gridspec_kw={"width_ratios": [1, 1.1]})
    lo = seated + socket_bottom - 25.0
    keep = z_stand >= lo
    ax0.plot(r_stand[keep], z_stand[keep], color="#7a6a58", lw=1.6, label="stand, largest section radius")
    ax0.plot(-r_stand[keep], z_stand[keep], color="#7a6a58", lw=1.6)
    zz = z_shade + seated
    sock = z_shade <= 3.5
    ax0.plot(r_bore[sock], zz[sock], color="#3f5a72", lw=1.6, label="shade, smallest section radius (bore)")
    ax0.plot(-r_bore[sock], zz[sock], color="#3f5a72", lw=1.6)
    ax0.axhline(contact_z, color="#b04a2f", lw=0.9, ls="--", label=f"first contact, z = {contact_z:.1f} mm")
    ax0.axhline(stand_top, color="#888", lw=0.8, ls=":", label=f"stand top, z = {stand_top:.1f} mm")
    ax0.set_xlabel("radius from the stand axis (mm)")
    ax0.set_ylabel("height above the stand base plane (mm)")
    ax0.set_title("Socket on the binary stand, mesh sections", fontsize=11)
    ax0.legend(fontsize=8, loc="lower left")
    ax0.set_aspect("equal")
    ax0.set_ylim(lo, stand_top + 6)
    ax0.set_xlim(-30, 30)

    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    ax1.remove()
    ax1 = fig.add_subplot(1, 2, 2, projection="3d")
    for mesh, base in ((stand, np.array([0.62, 0.58, 0.52])), (placed, np.array([0.42, 0.52, 0.60]))):
        faces = np.asarray(mesh.faces)
        # Cut away the front quarter instead of skipping faces, so the socket shows.
        tri = np.asarray(mesh.vertices)[faces]
        cx = tri.mean(axis=1)
        tri = tri[~((cx[:, 0] < 0) & (cx[:, 1] < 0))]
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
        light = np.array([0.35, -0.55, 0.76]) / np.linalg.norm([0.35, -0.55, 0.76])
        shade_v = np.clip(np.abs(n @ light), 0, 1)
        rgba = np.clip(0.25 + 0.75 * shade_v[:, None] * base, 0, 1)
        ax1.add_collection3d(Poly3DCollection(tri, facecolors=rgba, edgecolors="none", linewidths=0))
    z_lo, z_hi = stand_bottom, seated + float(shade.bounds[1, 2]) + 2.0
    ax1.set_xlim(-50, 50)
    ax1.set_ylim(-50, 50)
    ax1.set_zlim(z_lo, z_hi)
    ax1.set_box_aspect((100, 100, z_hi - z_lo))
    ax1.view_init(elev=14, azim=-135)
    ax1.set_axis_off()
    ax1.set_title("Seated assembly, front quarter cut away", fontsize=11)
    fig.suptitle(
        "Lamp, round 4: finished gyroid shade on the 0.5-threshold binary stand. Geometry of the STL files; "
        "matplotlib, not a render, not a print.",
        fontsize=10,
        y=0.995,
    )
    fig.subplots_adjust(left=0.07, right=0.99, top=0.9, bottom=0.08, wspace=0.05)
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG)
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
