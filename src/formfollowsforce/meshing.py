"""Voxel fields to printable meshes.

Marching cubes (Lorensen and Cline 1987, via scikit-image) runs on a scalar
field that has been padded with an "outside" value, so the extracted surface
closes instead of leaving a hole on the grid boundary. STL is written by
trimesh. 3MF is written directly: it is a zip of the 2015 core XML schema.
Units are millimeters whenever a pitch in millimeters is passed in.
"""

from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np
import trimesh
from scipy import ndimage
from skimage.measure import marching_cubes


def smooth_binary(solid: np.ndarray, sigma: float = 0.8) -> np.ndarray:
    """Gaussian blur of a 0/1 mask. Threshold later at 0.5 for rounded edges."""
    return ndimage.gaussian_filter(solid.astype(float), sigma=sigma)


def field_to_mesh(
    field: np.ndarray,
    level: float,
    pitch: float,
    origin=(0.0, 0.0, 0.0),
    outside: float | None = None,
) -> trimesh.Trimesh:
    """Extract the isosurface ``field = level``. Values above ``level`` are inside
    only if the caller constructed the field that way; marching cubes does not
    care. Pad with ``outside`` (default: just below ``level``) so the surface
    caps on the boundary.
    """
    if outside is None:
        outside = level - 1.0
    padded = np.pad(np.ascontiguousarray(field, dtype=np.float64), 1, constant_values=outside)
    try:
        verts, faces, normals, _ = marching_cubes(padded, level=level, spacing=(pitch, pitch, pitch))
    except ValueError as exc:
        raise ValueError(f"marching cubes found no surface at level {level}") from exc
    verts = verts - pitch + np.asarray(origin, dtype=float)
    mesh = trimesh.Trimesh(vertices=verts, faces=faces, vertex_normals=normals, process=False)
    return repair(mesh)


def repair(mesh: trimesh.Trimesh) -> trimesh.Trimesh:
    mesh.merge_vertices()
    mesh.update_faces(mesh.unique_faces() & mesh.nondegenerate_faces())
    mesh.remove_unreferenced_vertices()
    # Peeling a voxel solid to an exact element count leaves enclosed crumbs.
    # Marching cubes turns each crumb into its own shell, which reads as
    # speckle. Shells smaller than 2% of the largest one are dropped.
    parts = mesh.split(only_watertight=False)
    if len(parts) > 1:
        largest = max(len(part.faces) for part in parts)
        kept = [part for part in parts if len(part.faces) >= max(64, int(0.02 * largest))]
        if kept:
            mesh = trimesh.util.concatenate(kept)
            mesh.merge_vertices()
            mesh.update_faces(mesh.unique_faces() & mesh.nondegenerate_faces())
            mesh.remove_unreferenced_vertices()
    trimesh.repair.fix_winding(mesh)
    trimesh.repair.fix_normals(mesh, multibody=True)
    if not mesh.is_watertight:
        trimesh.repair.fill_holes(mesh)
    return mesh


def export_stl(mesh: trimesh.Trimesh, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    mesh.export(path, file_type="stl")
    return path


def export_3mf(mesh: trimesh.Trimesh, path: str | Path, unit: str = "millimeter") -> Path:
    """Write a single-object 3MF file. Coordinates are whatever is on the mesh."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    vertices = np.asarray(mesh.vertices, dtype=float)
    faces = np.asarray(mesh.faces, dtype=int)
    vert_xml = "\n".join(
        f'          <vertex x="{v[0]:.6f}" y="{v[1]:.6f}" z="{v[2]:.6f}"/>' for v in vertices
    )
    face_xml = "\n".join(
        f'          <triangle v1="{f[0]}" v2="{f[1]}" v3="{f[2]}"/>' for f in faces
    )
    model = f"""<?xml version="1.0" encoding="UTF-8"?>
<model unit="{unit}" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">
  <metadata name="Application">Form Follows Force</metadata>
  <resources>
    <object id="1" type="model">
      <mesh>
        <vertices>
{vert_xml}
        </vertices>
        <triangles>
{face_xml}
        </triangles>
      </mesh>
    </object>
  </resources>
  <build>
    <item objectid="1"/>
  </build>
</model>
"""
    content_types = """<?xml version="1.0" encoding="UTF-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>
</Types>
"""
    rels = """<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>
"""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", rels)
        zf.writestr("3D/3dmodel.model", model)
    return path


def save_mesh(mesh: trimesh.Trimesh, stem: Path) -> dict:
    """Write ``stem.stl`` and ``stem.3mf``. Return a small mesh report."""
    stl = export_stl(mesh, stem.with_suffix(".stl"))
    mf = export_3mf(mesh, Path(str(stem) + ".3mf"))
    bounds = mesh.bounds
    return {
        "stl": str(stl),
        "threemf": str(mf),
        "vertices": int(len(mesh.vertices)),
        "faces": int(len(mesh.faces)),
        "watertight": bool(mesh.is_watertight),
        "volume_mm3": float(mesh.volume) if mesh.is_watertight else None,
        "extents_mm": [float(v) for v in (bounds[1] - bounds[0])],
        "bounds_mm": bounds.tolist(),
    }


def scale_mesh(mesh: trimesh.Trimesh, factor: float) -> trimesh.Trimesh:
    out = mesh.copy()
    out.apply_scale(factor)
    return out
