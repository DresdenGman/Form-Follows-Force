"""Thin shade: rays, one connected shell, printability fields."""

from __future__ import annotations

import numpy as np

from formfollowsforce.surfaces.lamp import (
    ShadeSpec,
    _ray_voxel,
    keep_largest_component,
    shade_field,
    transmission_from_bulb,
)
from formfollowsforce.surfaces.mesh import mesh_field


def test_ray_hits_occupied_voxel_and_misses_empty_space():
    solid = np.zeros((8, 8, 8), dtype=bool)
    solid[4, 4, 4] = True
    kind, _face, _z = _ray_voxel(solid, np.array([1.2, 4.2, 4.2]), np.array([1.0, 0.0, 0.0]))
    assert kind == "hit"
    kind, face, _z = _ray_voxel(solid, np.array([1.2, 1.2, 1.2]), np.array([1.0, 0.0, 0.0]))
    assert kind == "exit"
    assert face == "+x"


def test_coarse_shade_is_mostly_one_piece_and_watertight():
    spec = ShadeSpec(
        height=28.0,
        radius_bulb=12.0,
        radius_rim=20.0,
        band_half_width=2.2,
        thickness_bulb=1.6,
        thickness_rim=1.0,
        cell_bulb=8.0,
        cell_rim=12.0,
        pitch=0.85,
        margin=2.0,
    )
    field, grid = shade_field(spec)
    solid = field <= 0.0
    kept, dropped = keep_largest_component(solid)
    assert dropped < 0.08
    assert kept.sum() > 100
    field = np.array(field, copy=True)
    field[~kept] = 1.0
    _mesh, metrics = mesh_field(field, grid)
    assert metrics.is_watertight
    assert metrics.volume is not None and metrics.volume > 0.0
    report = transmission_from_bulb(kept, spec, grid, n_rays=400)
    total = report.hit_solid + report.escape_top + report.escape_bottom + report.escape_side
    assert total == 1.0
    assert 0.0 < report.pore_transmission < 1.0
    assert report.n_lower > 0 and report.n_upper > 0
