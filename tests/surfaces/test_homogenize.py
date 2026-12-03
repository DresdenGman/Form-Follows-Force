"""Voxel compression modulus and the Gibson–Ashby fit."""

from __future__ import annotations

import numpy as np
import pytest

from formfollowsforce.surfaces.homogenize import (
    cartesian_lattice,
    compression_modulus,
    fit_gibson_ashby,
    gyroid_sheet,
    match_parameter,
    solid_reference,
)


def test_solid_coupon_recovers_youngs_modulus():
    # Same boundary conditions as the lattices. Coarse hexes sit a little under 1.
    report = solid_reference(8)
    assert report["young"] == pytest.approx(1.0, rel=0.08)


def test_power_law_fit_recovers_known_coefficients():
    rho = np.array([0.2, 0.3, 0.4])
    ratio = 0.5 * rho**2
    fit = fit_gibson_ashby(rho, ratio)
    assert fit["C"] == pytest.approx(0.5, rel=1e-6)
    assert fit["n"] == pytest.approx(2.0, rel=1e-6)
    assert fit["max_abs_residual"] < 1e-9


def test_density_match_on_a_small_grid():
    parameter, solid, fraction = match_parameter(
        lambda thickness: gyroid_sheet(12, 1, thickness),
        0.30,
        0.2,
        4.0,
    )
    assert 0.2 < parameter < 4.0
    assert fraction == pytest.approx(0.30, abs=0.03)
    assert solid.shape == (12, 12, 12)
    grid_parameter, grid, grid_fraction = match_parameter(
        lambda radius: cartesian_lattice(12, 1, radius),
        fraction,
        0.4,
        5.0,
    )
    assert grid_parameter > 0.0
    assert grid_fraction == pytest.approx(fraction, abs=0.05)


def test_gyroid_coupon_is_softer_than_the_solid():
    solid = gyroid_sheet(10, 1, 1.5)
    report = compression_modulus(solid)
    assert 0.0 < report["young"] < solid_reference(10)["young"]
