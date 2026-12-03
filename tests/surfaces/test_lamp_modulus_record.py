"""The shade and modulus write-up has to match the stored run."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import trimesh

from formfollowsforce.surfaces.homogenize import compression_modulus, fit_gibson_ashby, gyroid_sheet

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs" / "surfaces"


def _load():
    return json.loads((DOCS / "lamp_and_modulus.json").read_text(encoding="utf-8"))


def test_gibson_ashby_fit_matches_the_stored_points():
    data = _load()
    coupons = data["coupons"]
    text = (DOCS / "lamp_and_modulus.md").read_text(encoding="utf-8")
    for name in ("gyroid", "cartesian_grid"):
        rho = [row[name]["volume_fraction"] for row in coupons["rows"]]
        ratio = [row[name]["young_over_es"] for row in coupons["rows"]]
        fit = fit_gibson_ashby(rho, ratio)
        stored = coupons["gibson_ashby"][name]
        assert fit["C"] == pytest.approx(stored["C"], rel=1e-6)
        assert fit["n"] == pytest.approx(stored["n"], rel=1e-6)
        assert f"{stored['C']:.4f}" in text
        assert f"{stored['n']:.3f}" in text
    tx = data["shade"]["transmission"]
    for key in ("hit_solid", "escape_top", "escape_bottom", "escape_side", "pore_transmission", "pore_lower", "pore_upper"):
        assert f"{tx[key]:.4f}" in text
    assert f"{data['coupons']['solid_young']:.4f}" in text
    assert "cartesian_grid" in text


def test_one_stored_gyroid_coupon_recomputes():
    row = _load()["coupons"]["rows"][1]
    gyroid = row["gyroid"]
    solid = gyroid_sheet(24, 1, gyroid["thickness_voxels"])
    report = compression_modulus(solid)
    assert report["young"] == pytest.approx(gyroid["young"], rel=1e-3)
    assert abs(report["raw_volume_fraction"] - gyroid["volume_fraction"]) < 0.01


def test_shade_stl_is_one_watertight_piece():
    data = _load()["shade"]
    path = ROOT / "examples" / "surfaces" / "gyroid_shade_shell.stl"
    assert path.stat().st_size == data["stl_bytes"]
    assert path.stat().st_size < 3_500_000
    mesh = trimesh.load(path)
    assert mesh.is_watertight
    assert len(mesh.split(only_watertight=False)) == 1
    assert mesh.volume == pytest.approx(data["mesh"]["volume"], rel=1e-3)
    for name in ("shade_shell.png", "shade_transmission.png", "gibson_ashby.png"):
        figure = DOCS / "figures" / name
        assert figure.is_file() and figure.stat().st_size > 8_000
