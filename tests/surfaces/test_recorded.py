"""The written docs and the sample STL have to match a fresh run of the code."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
import trimesh

from formfollowsforce.surfaces import TPMS_KINDS, relax_catenoid, sweep_cell_volume_fractions

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs" / "surfaces"
FIGURES = (
    "tpms_gallery.png",
    "sheet_vs_skeletal.png",
    "graded_thickness.png",
    "graded_cell_size.png",
    "lampshade_trim.png",
    "catenoid_comparison.png",
)


def _load():
    path = DOCS / "measured.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _example():
    spec = importlib.util.spec_from_file_location(
        "render_and_measure",
        ROOT / "examples" / "surfaces" / "render_and_measure.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_recorded_volume_fractions_match_a_fresh_count():
    data = _load()
    cell = data["definitions"]["cell_size"]
    n = data["definitions"]["n"]
    for variant in ("sheet", "skeletal"):
        thicknesses = [row["thickness"] for row in data[variant]["gyroid"]]
        fresh = sweep_cell_volume_fractions(thicknesses, variant=variant, cell_size=cell, n=n)
        for kind in TPMS_KINDS:
            assert kind in data["formulas"]
            for old, new in zip(data[variant][kind], fresh[kind], strict=True):
                assert old["solid_count"] == new["solid_count"]
                assert old["sample_count"] == new["sample_count"]
                assert old["volume_fraction"] == pytest.approx(new["volume_fraction"], abs=1e-12)
                assert old["sample_count"] == n**3

    conv = data["convergence"]["gyroid_sheet"]
    for n_str, values in conv["by_n"].items():
        fresh = sweep_cell_volume_fractions(
            conv["thicknesses"],
            kinds=("gyroid",),
            variant="sheet",
            cell_size=cell,
            n=int(n_str),
        )["gyroid"]
        assert [row["volume_fraction"] for row in fresh] == pytest.approx(values, abs=1e-12)
    for n_str, value in data["convergence"]["gyroid_skeletal_zero"].items():
        fresh = sweep_cell_volume_fractions(
            (0.0,),
            kinds=("gyroid",),
            variant="skeletal",
            cell_size=cell,
            n=int(n_str),
        )["gyroid"]
        assert value == pytest.approx(fresh[0]["volume_fraction"], abs=1e-12)
    gap = 0.0
    for rows in data["skeletal"].values():
        by_t = {row["thickness"]: row["volume_fraction"] for row in rows}
        gap = max(gap, abs(by_t[0.0] - 0.5))
        for thickness in (0.04, 0.08):
            gap = max(gap, abs(by_t[thickness] + by_t[-thickness] - 1.0))
    assert data["convergence"]["skeletal_complement_gap"] == pytest.approx(gap, abs=1e-12)


def test_recorded_catenoid_matches_a_fresh_relaxation():
    cat = _load()["catenoid"]
    result = relax_catenoid(
        a=cat["a"],
        height=cat["height"],
        n_theta=cat["n_theta"],
        n_z=cat["n_z"],
        n_iter=cat["n_iter"],
    )
    assert result.max_abs_radius_error == pytest.approx(cat["max_abs_radius_error"], abs=1e-9)
    assert result.max_rel_radius_error == pytest.approx(cat["max_rel_radius_error"], abs=1e-9)
    assert result.rms_radius_error == pytest.approx(cat["rms_radius_error"], abs=1e-9)
    assert result.analytic_area == pytest.approx(cat["analytic_area"], abs=1e-12)
    assert result.relaxation.area_final == pytest.approx(cat["area_final"], abs=1e-9)
    assert result.max_abs_radius_error < 0.002


def test_readme_quotes_recorded_numbers_and_marks_unfinished_work():
    data = _load()
    text = (DOCS / "README.md").read_text(encoding="utf-8")
    assert "not a physical measurement" in text
    assert "TODO(Dresden):" in text
    assert "measured.json" in text
    for variant in ("sheet", "skeletal"):
        for rows in data[variant].values():
            for row in rows:
                assert f"{row['volume_fraction']:.4f}" in text
    for values in data["convergence"]["gyroid_sheet"]["by_n"].values():
        for value in values:
            assert f"{value:.4f}" in text
    cat = data["catenoid"]
    sample = data["sample_mesh"]
    for snippet in (
        f"{cat['max_abs_radius_error']:.6f}",
        f"{cat['max_rel_radius_error']:.6f}",
        f"{cat['rms_radius_error']:.6f}",
        f"{cat['initial_max_abs_radius_error']:.6f}",
        f"{cat['ring_radius']:.6f}",
        f"{cat['analytic_area']:.6f}",
        f"{cat['area_final']:.6f}",
        f"{sample['volume']:.4f}",
        f"{sample['surface_area']:.4f}",
        f"{sample['relative_density_in_shade']:.4f}",
        str(sample["stl_bytes"]),
        str(data["definitions"]["n"]),
        f"{data['convergence']['skeletal_complement_gap']:.6f}",
        f"{data['convergence']['gyroid_sheet_max_abs_diff_n64_n128']:.6f}",
    ):
        assert snippet in text


def test_figures_exist_and_sample_stl_is_the_recorded_solid():
    for name in FIGURES:
        path = DOCS / "figures" / name
        assert path.is_file()
        assert path.stat().st_size > 10_000
    data = _load()["sample_mesh"]
    path = ROOT / data["path"]
    assert path.stat().st_size == data["stl_bytes"]
    assert path.stat().st_size < 1_500_000
    mesh = trimesh.load(path)
    assert mesh.is_watertight
    assert mesh.volume == pytest.approx(data["volume"], rel=1e-3)
    assert mesh.area == pytest.approx(data["surface_area"], rel=1e-3)
    assert len(mesh.split(only_watertight=False)) == 1
    example = _example()
    removed = data["components_removed"]
    readme = (DOCS / "README.md").read_text(encoding="utf-8")
    if removed:
        assert f"produced {removed} closed specks" in readme
    else:
        assert "single connected solid" in readme
    z = mesh.vertices[:, 2]
    rho = np.hypot(mesh.vertices[:, 0], mesh.vertices[:, 1])
    slack = 2.0 * max(data["spacing"])
    assert np.all(rho <= example.lamp_radius(z) + slack)
    assert np.all(z >= -slack)
    assert np.all(z <= 1.0 + slack)
    # The profile constants are the ones the README formula uses.
    assert example.lamp_radius(0.0) == pytest.approx(example.RADIUS_BASE + example.RADIUS_RISE)
    assert example.lamp_radius(1.0) == pytest.approx(example.RADIUS_BASE)
    assert example.lamp_radius(1.2) == pytest.approx(example.lamp_radius(1.0))
    assert example.lamp_radius(-0.2) == pytest.approx(example.lamp_radius(0.0))
