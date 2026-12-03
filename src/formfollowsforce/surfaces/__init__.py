"""TPMS sheets, skeletal networks, and a discrete catenoid check.

Headline functions
------------------
``tpms_field(kind, grid, cell_size, thickness)``
    Implicit solid (negative inside) for a gyroid, Schwarz P, Schwarz D,
    Neovius, or Fischer–Koch S surface. ``variant="sheet"`` thickens the
    mid-surface; ``variant="skeletal"`` fills one labyrinth.
``mesh_field(field, grid)``
    Marching-cubes mesh plus area, enclosed volume, and a watertight check.
``graded_thickness(density_field, t_min, t_max)``
    Map a ``[0, 1]`` density, such as a later topology-optimization result,
    onto the ``thickness`` argument of ``tpms_field``.

The math, the measured density table, and the catenoid error are in
``docs/surfaces/README.md``.
"""

from formfollowsforce.surfaces.grid import make_grid
from formfollowsforce.surfaces.mesh import (
    MeshMetrics,
    implicit_box,
    implicit_cylinder,
    implicit_inset_box,
    implicit_sphere,
    implicit_surface_of_revolution,
    intersect_fields,
    mesh_field,
    relative_density,
    voxel_volume_fraction,
)
from formfollowsforce.surfaces.minimal import (
    catenoid_area,
    catenoid_radius,
    relax_catenoid,
    relax_to_minimal,
)
from formfollowsforce.surfaces.homogenize import (
    cartesian_lattice,
    compression_modulus,
    fit_gibson_ashby,
    gyroid_sheet,
    match_parameter,
    solid_reference,
)
from formfollowsforce.surfaces.lamp import (
    ShadeSpec,
    keep_largest_component,
    printability,
    shade_field,
    transmission_from_bulb,
)
from formfollowsforce.surfaces.tpms import (
    CITATIONS,
    TPMS_KINDS,
    graded_cell_size,
    graded_thickness,
    level_set_formula,
    sweep_cell_volume_fractions,
    tpms_field,
    tpms_phi,
)

__all__ = [
    "CITATIONS",
    "TPMS_KINDS",
    "MeshMetrics",
    "ShadeSpec",
    "cartesian_lattice",
    "catenoid_area",
    "compression_modulus",
    "fit_gibson_ashby",
    "gyroid_sheet",
    "catenoid_radius",
    "graded_cell_size",
    "graded_thickness",
    "implicit_box",
    "implicit_cylinder",
    "implicit_inset_box",
    "implicit_sphere",
    "implicit_surface_of_revolution",
    "intersect_fields",
    "keep_largest_component",
    "level_set_formula",
    "make_grid",
    "match_parameter",
    "mesh_field",
    "printability",
    "relax_catenoid",
    "relax_to_minimal",
    "relative_density",
    "shade_field",
    "solid_reference",
    "sweep_cell_volume_fractions",
    "transmission_from_bulb",
    "tpms_field",
    "tpms_phi",
    "voxel_volume_fraction",
]
