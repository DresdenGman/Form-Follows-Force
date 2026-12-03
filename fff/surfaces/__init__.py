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

from fff.surfaces.grid import make_grid
from fff.surfaces.mesh import (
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
from fff.surfaces.minimal import (
    catenoid_area,
    catenoid_radius,
    relax_catenoid,
    relax_to_minimal,
)
from fff.surfaces.tpms import (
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
    "catenoid_area",
    "catenoid_radius",
    "graded_cell_size",
    "graded_thickness",
    "implicit_box",
    "implicit_cylinder",
    "implicit_inset_box",
    "implicit_sphere",
    "implicit_surface_of_revolution",
    "intersect_fields",
    "level_set_formula",
    "make_grid",
    "mesh_field",
    "relax_catenoid",
    "relax_to_minimal",
    "relative_density",
    "sweep_cell_volume_fractions",
    "tpms_field",
    "tpms_phi",
    "voxel_volume_fraction",
]
