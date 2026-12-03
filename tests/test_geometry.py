"""Lattices, marching cubes, and the 3MF container."""

from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np
import pytest

from formfollowsforce.meshing import export_3mf, field_to_mesh
from formfollowsforce.tpms import gyroid, schwarz_d, schwarz_p


def test_classical_level_sets_at_the_origin():
    assert gyroid(0.0, 0.0, 0.0, period=10.0) == pytest.approx(0.0, abs=1e-12)
    assert schwarz_p(0.0, 0.0, 0.0, period=10.0) == pytest.approx(3.0, abs=1e-12)
    # Diamond is zero at the origin: every term has a sine.
    assert schwarz_d(0.0, 0.0, 0.0, period=10.0) == pytest.approx(0.0, abs=1e-12)


def test_gyroid_changes_sign_inside_one_cell():
    period = 8.0
    # φ(period/4, period/2, 0) = sin(π/2)cos(π) = −1
    # φ(period/4, 0, 0) = sin(π/2)cos(0) = +1
    assert gyroid(period / 4, period / 2, 0.0, period) == pytest.approx(-1.0, abs=1e-9)
    assert gyroid(period / 4, 0.0, 0.0, period) == pytest.approx(1.0, abs=1e-9)


def test_sphere_isosurface_is_watertight_and_3mf_opens():
    n = 28
    axis = np.linspace(-1.2, 1.2, n)
    x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
    field = 0.7**2 - (x**2 + y**2 + z**2)  # positive inside the sphere
    mesh = field_to_mesh(field, level=0.0, pitch=1.0, outside=-1.0)
    assert mesh.is_watertight
    assert mesh.volume > 0
    path = Path("/tmp/fff-sphere.3mf")
    export_3mf(mesh, path)
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        assert "3D/3dmodel.model" in names
        xml = archive.read("3D/3dmodel.model").decode()
    assert "millimeter" in xml
    assert "<triangle" in xml


def test_shipped_primary_meshes_are_watertight():
    root = Path(__file__).resolve().parents[1] / "models"
    names = [
        "chair_rib_scale.stl",
        "chair_bone_scale.stl",
        "lamp_scale.stl",
        "bridge_scale.stl",
        "bridge_graded_gyroid_scale.stl",
        "coupon_gyroid.stl",
    ]
    present = [root / name for name in names if (root / name).exists()]
    if not present:
        pytest.skip("meshes are written by fff portfolio")
    import trimesh

    for path in present:
        mesh = trimesh.load(path)
        assert mesh.is_watertight, path.name
        assert mesh.volume > 0, path.name
