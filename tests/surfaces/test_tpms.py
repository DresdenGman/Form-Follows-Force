"""Implicit TPMS fields: formulas, thickness, grading, volume fraction."""

from __future__ import annotations

import numpy as np
import pytest

from formfollowsforce.surfaces import (
    TPMS_KINDS,
    graded_cell_size,
    graded_thickness,
    level_set_formula,
    make_grid,
    sweep_cell_volume_fractions,
    tpms_field,
    tpms_phi,
)


def _point(x, y, z):
    return (np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(z, dtype=float))


def test_catalog_and_formulas():
    assert TPMS_KINDS == ("gyroid", "schwarz_p", "schwarz_d", "neovius", "fischer_koch_s")
    assert "sin(X) cos(Y)" in level_set_formula("gyroid")
    assert level_set_formula("schwarz-p") == level_set_formula("primitive")
    assert "cos(2X)" in level_set_formula("fks")
    assert "4 cos(X) cos(Y) cos(Z)" in level_set_formula("neovius")
    with pytest.raises(ValueError):
        level_set_formula("lidinoid")


def test_known_phi_values():
    origin = _point(0.0, 0.0, 0.0)
    cell = 1.7  # value at the origin does not depend on a uniform cell size
    assert tpms_phi("gyroid", origin, cell) == pytest.approx(0.0, abs=1e-12)
    assert tpms_phi("schwarz_d", origin, cell) == pytest.approx(0.0, abs=1e-12)
    assert tpms_phi("fischer_koch_s", origin, cell) == pytest.approx(0.0, abs=1e-12)
    assert tpms_phi("schwarz_p", origin, cell) == pytest.approx(3.0, abs=1e-12)
    assert tpms_phi("neovius", origin, cell) == pytest.approx(13.0, abs=1e-12)
    # ω = 1 when λ = 2π, so (π/2, 0, 0) is a unit-frequency sample.
    sample = _point(0.5 * np.pi, 0.0, 0.0)
    assert tpms_phi("gyroid", sample, 2.0 * np.pi) == pytest.approx(1.0, abs=1e-12)


def test_periodicity_and_cell_scaling():
    point = np.array([0.37, -1.2, 0.55])
    cell = 0.5
    base = float(tpms_phi("neovius", _point(*point), cell))
    shifted = point + np.array([cell, -2.0 * cell, 3.0 * cell])
    assert float(tpms_phi("neovius", _point(*shifted), cell)) == pytest.approx(base, abs=1e-10)
    doubled = float(tpms_phi("gyroid", _point(*(2.0 * point)), 2.0 * cell))
    original = float(tpms_phi("gyroid", _point(*point), cell))
    assert doubled == pytest.approx(original, abs=1e-10)


def test_uniform_array_cell_size_matches_scalar():
    grid = make_grid((0.1, -0.2, 0.3), 0.8, 7)
    scalar = tpms_field("diamond", grid, 0.4, 0.05, variant="sheet")
    array = tpms_field("diamond", grid, np.full(grid[0].shape, 0.4), 0.05, variant="sheet")
    assert np.allclose(scalar, array, rtol=0.0, atol=1e-12)


def test_sheet_and_skeletal_offsets_and_signs():
    # Gyroid at the origin is on the mid-surface. With ω = 1, ||∇φ|| = sqrt(3),
    # so the skeletal field is an approximate signed distance and a sheet is
    # centered on that surface.
    origin = _point(0.0, 0.0, 0.0)
    cell = 2.0 * np.pi
    assert float(tpms_field("gyroid", origin, cell, 0.2, variant="sheet")) == pytest.approx(-0.1, abs=1e-12)
    assert float(tpms_field("gyroid", origin, cell, 0.0, variant="skeletal")) == pytest.approx(0.0, abs=1e-12)
    # At (π/2, 0, 0), φ = 1 and ||∇φ|| = 1, so |φ|/||∇φ|| = 1.
    far = _point(0.5 * np.pi, 0.0, 0.0)
    assert float(tpms_field("gyroid", far, cell, 0.2, variant="sheet")) == pytest.approx(0.9, abs=1e-12)
    step = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)
    moved = 1e-4 * step
    field = float(tpms_field("gyroid", _point(*moved), cell, 0.0, variant="skeletal"))
    assert field == pytest.approx(1e-4, abs=1e-8)


def test_field_matches_finite_difference_gradient():
    point = np.array([0.31, -0.22, 0.17])
    cell = 0.73
    eps = 1e-5
    for kind in TPMS_KINDS:
        def phi_at(q, kind=kind):
            return float(tpms_phi(kind, _point(*q), cell))

        grad = np.array(
            [
                (phi_at(point + eps * axis) - phi_at(point - eps * axis)) / (2.0 * eps)
                for axis in np.eye(3)
            ]
        )
        gnorm = float(np.linalg.norm(grad))
        phi = phi_at(point)
        skeletal = float(tpms_field(kind, _point(*point), cell, -0.02, variant="skeletal"))
        sheet = float(tpms_field(kind, _point(*point), cell, 0.05, variant="sheet"))
        assert skeletal == pytest.approx(phi / gnorm - (-0.02), abs=1e-6)
        assert sheet == pytest.approx(abs(phi) / gnorm - 0.025, abs=1e-6)


def test_thickness_is_a_pure_offset():
    # Away from the isolated points where ||∇φ|| is floored, changing the
    # thickness only shifts the implicit field.
    points = ((0.2, 0.1, -0.3), (0.55, -0.4, 0.25), (1.1, 0.7, 0.15))
    for point in points:
        grid = _point(*point)
        thin = float(tpms_field("schwarz_p", grid, 0.5, 0.04, variant="sheet"))
        thick = float(tpms_field("schwarz_p", grid, 0.5, 0.11, variant="sheet"))
        assert thin - thick == pytest.approx(0.5 * (0.11 - 0.04), abs=1e-12)
        narrow = float(tpms_field("neovius", grid, 0.5, -0.02, variant="skeletal"))
        wide = float(tpms_field("neovius", grid, 0.5, 0.04, variant="skeletal"))
        assert narrow - wide == pytest.approx(0.04 - (-0.02), abs=1e-12)


def test_sheet_rejects_negative_thickness_and_bad_variant():
    grid = make_grid((0.0, 0.0, 0.0), 0.4, 3)
    with pytest.raises(ValueError):
        tpms_field("gyroid", grid, 0.4, -0.01, variant="sheet")
    with pytest.raises(ValueError):
        tpms_field("gyroid", grid, 0.4, 0.01, variant="network")
    with pytest.raises(ValueError):
        tpms_field("gyroid", grid, 0.0, 0.01)


def test_graded_cell_size_matches_the_cumulative_phase():
    # 1/λ = 1 + x is linear, so the trapezoid rule is exact.
    grid = make_grid((0.0, 0.0, 0.0), (1.0, 0.3, 0.3), (25, 4, 4))
    cell = 1.0 / (1.0 + grid[0])
    phi = tpms_phi("gyroid", grid, cell)
    x = grid[0][:, 0, 0]
    expected = np.sin(2.0 * np.pi * (x + 0.5 * x * x))
    assert np.allclose(phi[:, 0, 0], expected, rtol=0.0, atol=1e-10)


def test_graded_maps():
    density = np.array([-0.2, 0.0, 0.5, 1.0, 1.4])
    thickness = graded_thickness(density, 0.02, 0.10)
    assert np.allclose(thickness, [0.02, 0.02, 0.06, 0.10, 0.10])
    curved = graded_thickness(np.array([0.25]), 0.0, 1.0, gamma=2.0)
    assert curved == pytest.approx(0.0625)
    sizes = graded_cell_size(np.array([0.0, 1.0]), 0.2, 0.5)
    assert np.allclose(sizes, [0.2, 0.5])
    with pytest.raises(ValueError):
        graded_cell_size(np.array([0.5]), 0.0, 0.4)
    with pytest.raises(ValueError):
        graded_thickness(np.array([0.5]), 0.0, 1.0, gamma=0.0)


def test_volume_fraction_is_monotone_and_balanced():
    sheets = sweep_cell_volume_fractions((0.05, 0.10, 0.16), variant="sheet", n=24)
    skeletal = sweep_cell_volume_fractions((-0.04, 0.0, 0.04), variant="skeletal", n=24)
    for kind in TPMS_KINDS:
        sheet_vf = [row["volume_fraction"] for row in sheets[kind]]
        skeletal_vf = [row["volume_fraction"] for row in skeletal[kind]]
        assert sheet_vf == sorted(sheet_vf)
        assert skeletal_vf == sorted(skeletal_vf)
        assert 0.0 < sheet_vf[0] < sheet_vf[-1] < 1.0
        assert 0.0 < skeletal_vf[0] < skeletal_vf[-1] < 1.0
    for kind in ("gyroid", "schwarz_p", "schwarz_d"):
        zero = skeletal[kind][1]["volume_fraction"]
        assert zero == pytest.approx(0.5, abs=0.02)
