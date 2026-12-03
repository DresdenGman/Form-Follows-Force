"""Discrete area gradient and the analytic catenoid check."""

from __future__ import annotations

import numpy as np
import pytest

from formfollowsforce.surfaces import catenoid_area, catenoid_radius, relax_catenoid
from formfollowsforce.surfaces.minimal import area_gradient, cylinder_mesh, mesh_area


def test_catenoid_area_matches_the_integral():
    a = 1.0
    height = 0.5
    z = np.linspace(-height, height, 100_001)
    radius = a * np.cosh(z / a)
    # ds/dz = cosh(z/a) on the catenoid, so the integrand is 2π r cosh(z/a).
    integrand = 2.0 * np.pi * radius * np.cosh(z / a)
    numeric = float(np.sum((integrand[1:] + integrand[:-1]) * 0.5 * np.diff(z)))
    assert catenoid_area(a, height) == pytest.approx(numeric, abs=1e-8)
    assert float(catenoid_radius(0.0, a)) == pytest.approx(a)
    assert float(catenoid_radius(height, a)) == pytest.approx(a * np.cosh(height / a))


def test_area_gradient_matches_finite_differences():
    vertices, faces, boundary = cylinder_mesh(1.1, 0.45, 8, 5)
    gradient = area_gradient(vertices, faces)
    eps = 1e-6
    # An interior vertex, one step in from the bottom ring.
    index = 8 + 3
    assert not boundary[index]
    for dim in range(3):
        plus = vertices.copy()
        minus = vertices.copy()
        plus[index, dim] += eps
        minus[index, dim] -= eps
        finite = (mesh_area(plus, faces) - mesh_area(minus, faces)) / (2.0 * eps)
        assert gradient[index, dim] == pytest.approx(finite, abs=1e-5)


def test_relaxed_cylinder_matches_the_analytic_catenoid():
    result = relax_catenoid()
    relaxed = result.relaxation
    boundary = relaxed.boundary
    vertices = relaxed.vertices
    ring = result.ring_radius
    assert np.allclose(np.hypot(vertices[boundary, 0], vertices[boundary, 1]), ring, atol=1e-10)
    assert np.allclose(np.abs(vertices[boundary, 2]), result.height, atol=1e-10)
    assert relaxed.area_final < relaxed.area_initial
    assert relaxed.residual_final < 0.05 * relaxed.residual_initial
    # The starting cylinder is about 0.13 off the catenoid. The relaxed mesh
    # on the default 48×25 grid is much closer; 0.002 is a regression guard,
    # not the measured error (that lives in docs/surfaces/measured.json).
    assert result.max_abs_radius_error < 0.002
    assert result.max_abs_radius_error < 0.05 * result.initial_max_abs_radius_error
    assert result.max_rel_radius_error < 0.002
    assert abs(result.area_rel_error) < 0.005
