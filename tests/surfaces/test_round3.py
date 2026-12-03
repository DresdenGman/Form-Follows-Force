"""Rims, the transmission knob, and the Zener algebra. Full coupons stay in the example script."""

from __future__ import annotations

import numpy as np
from scipy import ndimage

from formfollowsforce.surfaces.anisotropy import cubic_constants, gyroid_oriented, shear_modulus, zener_from_e111
from formfollowsforce.surfaces.homogenize import compression_modulus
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


def test_zener_is_one_when_the_directional_moduli_match():
    young = 0.95
    shear = 0.26
    constants = cubic_constants(young, young, shear)
    assert abs(constants["zener_from_e110"] - 1.0) < 1e-9
    assert abs(zener_from_e111(young, young, shear) - 1.0) < 1e-9
    # The solid coupon is the method check: one compression, one shear, both finite.
    solid = np.ones((6, 6, 6), dtype=bool)
    compression = compression_modulus(solid)
    shear_result = shear_modulus(solid)
    assert 0.5 < compression["young"] < 1.2
    assert shear_result["shear"] > 0.0
    gyroid = gyroid_oriented(8, 1.4, np.array([1.0, 1.0, 1.0]))
    assert 0.2 < float(gyroid.mean()) < 0.8
