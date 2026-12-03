"""Meshing, implicit trimming, and watertight exports."""

from __future__ import annotations

import numpy as np
import pytest

from formfollowsforce.surfaces import (
    implicit_box,
    implicit_cylinder,
    implicit_inset_box,
    implicit_sphere,
    implicit_surface_of_revolution,
    intersect_fields,
    make_grid,
    mesh_field,
    relative_density,
    tpms_field,
    voxel_volume_fraction,
)


def test_implicit_primitives_have_the_right_sign_and_distance():
    grid = make_grid((-2.0, -2.0, -2.0), 4.0, 5)
    box = implicit_box(grid, (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
    # The center sample of this grid is the origin.
    assert box[2, 2, 2] == pytest.approx(-1.0, abs=1e-12)
    sphere = implicit_sphere(grid, 1.25, center=(0.0, 0.0, 0.0))
    assert sphere[2, 2, 2] == pytest.approx(-1.25, abs=1e-12)
    cylinder = implicit_cylinder(grid, 0.8, axial_min=-0.5, axial_max=0.5)
    assert cylinder[2, 2, 2] == pytest.approx(-0.5, abs=1e-12)
    # z of that sample is 0, inside the slab; a high corner is outside.
    assert cylinder[0, 0, 0] > 0.0
    shade = implicit_surface_of_revolution(
        grid,
        lambda z: np.full_like(z, 0.6),
        axial_min=-0.4,
        axial_max=0.4,
    )
    assert shade[2, 2, 2] < 0.0
    assert shade[0, 2, 2] > 0.0


def test_intersection_is_the_pointwise_maximum():
    left = np.array([-1.0, 0.4, -0.2])
    right = np.array([-0.25, -0.5, 0.3])
    assert np.allclose(intersect_fields(left, right), np.maximum(left, right))


def test_sphere_mesh_is_watertight_and_close_in_volume():
    radius = 1.0
    grid = make_grid((-1.25, -1.25, -1.25), 2.5, 32)
    mesh, metrics = mesh_field(implicit_sphere(grid, radius), grid)
    exact = 4.0 / 3.0 * np.pi * radius**3
    assert metrics.is_watertight
    assert metrics.is_winding_consistent
    assert metrics.volume == pytest.approx(exact, rel=0.02)
    assert metrics.surface_area == pytest.approx(4.0 * np.pi * radius**2, rel=0.03)
    assert np.linalg.norm(mesh.centroid) < 0.03


def test_box_mesh_respects_axis_lengths():
    lower = np.array([0.0, 0.0, 0.0])
    upper = np.array([2.0, 1.0, 0.5])
    grid = make_grid((-0.3, -0.3, -0.2), (2.6, 1.6, 0.9), (36, 28, 24))
    mesh, metrics = mesh_field(implicit_box(grid, lower, upper), grid)
    exact = float(np.prod(upper - lower))
    assert metrics.is_watertight
    assert metrics.volume == pytest.approx(exact, rel=0.05)
    spacing = np.array([2.6 / 35.0, 1.6 / 27.0, 0.9 / 23.0])
    assert np.all(np.abs(mesh.bounds[0] - lower) <= 1.5 * spacing)
    assert np.all(np.abs(mesh.bounds[1] - upper) <= 1.5 * spacing)


def test_closed_gyroid_sheet_is_watertight_and_cylinder_trim_stays_inside():
    grid = make_grid((-0.5, -0.5, -0.5), 1.0, 26)
    sheet = tpms_field("gyroid", grid, cell_size=0.5, thickness=0.08, variant="sheet")
    x, y, z = grid[0][:, 0, 0], grid[1][0, :, 0], grid[2][0, 0, :]
    margin = 1.5 * float(x[1] - x[0])
    closed = intersect_fields(sheet, implicit_inset_box(grid, margin))
    mesh, metrics = mesh_field(closed, grid)
    assert metrics.is_watertight
    assert metrics.volume is not None and metrics.volume > 0.0
    assert metrics.surface_area > 0.0
    assert 0.0 < metrics.voxel_volume_fraction < 0.5

    radius = 0.32
    trimmed = intersect_fields(
        sheet,
        implicit_cylinder(grid, radius, axial_min=-0.32, axial_max=0.32),
    )
    trimmed_mesh, _trimmed_metrics = mesh_field(trimmed, grid)
    rho = np.hypot(trimmed_mesh.vertices[:, 0], trimmed_mesh.vertices[:, 1])
    slack = float(x[1] - x[0])
    assert np.all(rho <= radius + slack)
    assert np.all(trimmed_mesh.vertices[:, 2] <= 0.32 + slack)
    assert np.all(trimmed_mesh.vertices[:, 2] >= -0.32 - slack)
    # Silence unused-variable lint if an editor looks at y, z; they document the axes.
    assert y[0] < y[-1] and z[0] < z[-1]


def test_relative_density_inside_a_region():
    grid = make_grid((0.0, 0.0, 0.0), 1.0, 28, sample="centers")
    field = tpms_field("gyroid", grid, 1.0, 0.0, variant="skeletal")
    whole = voxel_volume_fraction(field)
    assert whole == pytest.approx(0.5, abs=0.02)
    region = implicit_box(grid, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    # Every center sample of this grid is inside the unit box.
    assert relative_density(field, region) == pytest.approx(whole, abs=1e-12)


def test_export_roundtrip_and_missing_isosurface(tmp_path):
    grid = make_grid((-1.2, -1.2, -1.2), 2.4, 22)
    mesh, metrics = mesh_field(implicit_sphere(grid, 1.0), grid)
    stl_path = tmp_path / "sphere.stl"
    obj_path = tmp_path / "sphere.obj"
    mesh.export(stl_path)
    mesh.export(obj_path)
    import trimesh

    reloaded = trimesh.load(stl_path)
    assert reloaded.is_watertight
    assert reloaded.volume == pytest.approx(metrics.volume, rel=1e-3)
    obj = trimesh.load(obj_path)
    assert len(obj.faces) > 0
    with pytest.raises(ValueError):
        mesh_field(np.ones(grid[0].shape), grid)


def test_revolution_profile_trims_a_sheet():
    grid = make_grid((-0.7, -0.7, -0.15), (1.4, 1.4, 1.3), (24, 24, 22))

    def radius(z):
        t = np.clip(z, 0.0, 1.0)
        return 0.22 + 0.2 * (1.0 - t)

    sheet = tpms_field("schwarz_p", grid, cell_size=0.45, thickness=0.05, variant="sheet")
    shade = implicit_surface_of_revolution(grid, radius, axial_min=0.0, axial_max=1.0)
    mesh, metrics = mesh_field(intersect_fields(sheet, shade), grid)
    assert metrics.is_watertight
    rho = np.hypot(mesh.vertices[:, 0], mesh.vertices[:, 1])
    slack = 1.4 / 23.0
    assert np.all(rho <= radius(mesh.vertices[:, 2]) + slack)
    assert np.all((mesh.vertices[:, 2] >= -slack) & (mesh.vertices[:, 2] <= 1.0 + slack))
