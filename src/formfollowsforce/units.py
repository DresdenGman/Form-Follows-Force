"""Nondimensional solves scaled to a stated material and a stated test load.

The 3-D kernel uses E = 1, element size h = 1, and a total applied force of 1.
For that normalization

    δ = c · F / (E · h)
    σ = σ_unit · F / h²
    λ = λ_unit · E · h² / F

with δ the work-equivalent deflection c/F of the unit problem, σ_unit the
von Mises number from that same unit solution, and λ_unit the buckling factor
of that unit load. These follow from K scaling as E·h and geometric stiffness
scaling as σ·h with σ ~ F/h².

The modulus and the strength are datasheet typical values for printed
coupons. They are not measurements of any model in this repository.
"""

from __future__ import annotations

# UltiMaker PLA technical data sheet v5.00, 20 April 2022.
# ASTM D3039, specimens printed at 100% infill on an UltiMaker S5.
# https://um-support-files.ultimaker.com/materials/2.85mm/tds/PLA/Ultimaker-PLA-TDS-v5.00.pdf
PLA = {
    "name": "UltiMaker PLA",
    "source": "UltiMaker PLA TDS v5.00, 20 April 2022, ASTM D3039, 100% infill printed coupons",
    "url": "https://um-support-files.ultimaker.com/materials/2.85mm/tds/PLA/Ultimaker-PLA-TDS-v5.00.pdf",
    "young_pa": 3250e6,
    "young_note": (
        "Nominal Young's modulus is the datasheet XY typical value, 3250 MPa. "
        "The same sheet lists 3292 MPa (YZ) and 3071 MPa (Z). Not measured here."
    ),
    "yield_xy_pa": 52.5e6,
    "break_z_pa": 33.1e6,
    "strength_note": (
        "Nominal in-plane yield is 52.5 MPa (XY tensile stress at yield). "
        "The Z tensile stress at break on the same sheet is 33.1 MPa, and upright coupons showed no yield. "
        "p95 von Mises is compared with both. Isotropic linear elasticity does not model print layers."
    ),
}

G = 9.80665


def scale_3d(
    *,
    compliance: float,
    p95_von_mises: float,
    load_factor: float | None,
    element_size_m: float,
    force_n: float,
    young_pa: float = PLA["young_pa"],
) -> dict:
    """Map one unit-load 3-D solve onto SI units."""
    if element_size_m <= 0 or force_n <= 0 or young_pa <= 0:
        raise ValueError("element size, force, and modulus must be positive")
    delta_m = float(compliance) * force_n / (young_pa * element_size_m)
    stress_pa = float(p95_von_mises) * force_n / element_size_m**2
    factor = None if load_factor is None else float(load_factor) * young_pa * element_size_m**2 / force_n
    critical_force = None if load_factor is None else float(load_factor) * young_pa * element_size_m**2
    return {
        "deflection_mm": delta_m * 1e3,
        "p95_von_mises_mpa": stress_pa / 1e6,
        "buckling_load_factor": factor,
        "buckling_load_n": critical_force,
        "buckling_load_g": None if critical_force is None else critical_force / G * 1e3,
        "element_size_mm": element_size_m * 1e3,
        "force_n": force_n,
        "force_g": force_n / G * 1e3,
        "young_mpa": young_pa / 1e6,
    }


def scale_plane_stress(
    *,
    compliance: float,
    p95_von_mises: float,
    element_size_m: float,
    thickness_m: float,
    force_n: float,
    young_pa: float = PLA["young_pa"],
) -> dict:
    """Plane-stress unit square, unit thickness, onto a sheet of thickness ``thickness_m``.

    K scales as E·t (the element size cancels). Mesh displacements are in
    element-length units, so a physical length picks up one factor of h.
    """
    delta_m = float(compliance) * element_size_m * force_n / (young_pa * thickness_m)
    # Unit-mesh stress used E=1 and h=1. Physical stress scales as F / (t·h).
    stress_pa = float(p95_von_mises) * force_n / (thickness_m * element_size_m)
    return {
        "deflection_mm": delta_m * 1e3,
        "p95_von_mises_mpa": stress_pa / 1e6,
        "element_size_mm": element_size_m * 1e3,
        "thickness_mm": thickness_m * 1e3,
        "force_n": force_n,
        "force_g": force_n / G * 1e3,
        "young_mpa": young_pa / 1e6,
        "note": "Plane-stress side frame. One frame of the stated thickness, not the pair.",
    }
