"""Rims, the transmission knob, and the Zener algebra. Full coupons stay in the example script."""

from __future__ import annotations

import numpy as np
from scipy import ndimage

from formfollowsforce.surfaces.anisotropy import directional_young, effective_stiffness, solid_reference_stiffness
from formfollowsforce.surfaces.homogenize import gyroid_sheet
from formfollowsforce.surfaces.lamp import (
    ShadeSpec,
    _band_edges,
    band_probe,
    build_finished_solid,
    hardware_mask,
    remove_small_features,
)


def _small_spec(**overrides) -> ShadeSpec:
    values = dict(
        height=28.0,
        radius_bulb=14.0,
        radius_rim=22.0,
        band_half_width=1.4,
        pitch=1.15,
        margin=2.0,
        rim_height=2.6,
        seat_height=6.0,
        seat_inner=6.0,
        seat_outer=9.0,
        min_feature=1.2,
    )
    values.update(overrides)
    return ShadeSpec(**values)


def test_solid_rings_and_socket_are_occupied_and_specks_go():
    spec = _small_spec(pitch=0.9, height=32.0, rim_height=3.2)
    solid, grid, info = build_finished_solid(spec, [1.6, 1.2, 0.9, 0.85], [8.0, 10.0, 12.0, 14.0])
    X, Y, Z = grid
    hardware = hardware_mask(grid, spec)
    assert np.any(hardware)
    assert float(solid[hardware].mean()) > 0.95
    assert float(Z[solid].max()) > spec.height - spec.rim_height
    assert info["largest_drop"] < 0.05
    _labels, count = ndimage.label(solid)
    assert count == 1
    # A loose voxel far from the hardware does not survive the size cut.
    speck = np.zeros_like(solid)
    speck[1, 1, 1] = True
    cleaned, removed = remove_small_features(speck, spec.pitch, spec.min_feature, np.zeros_like(speck))
    assert removed == 1
    assert not cleaned.any()


def test_a_thicker_sheet_passes_fewer_radial_rays():
    spec = _small_spec(pitch=1.05)
    edges = _band_edges(spec, 4)
    z0, z1 = edges[2]
    thick, grid, _info = build_finished_solid(spec, [1.8, 1.8, 2.2, 1.8], [8.0, 8.0, 8.0, 8.0])
    thin, _, _info = build_finished_solid(spec, [0.9, 0.9, 0.85, 0.9], [16.0, 16.0, 16.0, 16.0])
    thick_pass = band_probe(thick, spec, grid, z0, z1, n_theta=24, n_z=2)
    thin_pass = band_probe(thin, spec, grid, z0, z1, n_theta=24, n_z=2)
    assert thin_pass > thick_pass


def test_periodic_solid_cell_recovers_isotropic_moduli():
    result = solid_reference_stiffness(n=4, nu=0.3)
    assert result["max_abs_error"] < 1e-9
    assert abs(result["zener"] - 1.0) < 1e-9
    assert result["min_eigenvalue"] > 0.0
    for value in result["young"].values():
        assert abs(value - 1.0) < 1e-9
    # Off-axis direction, not one of the three stored axes.
    assert abs(directional_young(result["compliance"], [1.0, 2.0, 3.0]) - 1.0) < 1e-9
    gyroid = effective_stiffness(gyroid_sheet(6, 1, 1.2))
    assert gyroid["min_eigenvalue"] > 0.0
    assert gyroid["zener"] > 0.0
    assert all(value > 0.0 for value in gyroid["young"].values())
