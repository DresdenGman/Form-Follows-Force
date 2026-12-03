# Models

Triangle meshes in millimeters. `*_scale` is the file to print. `*_full` is the same mesh scaled toward a concept full size (a dining chair near 800 mm tall, a table lamp near 430 mm tall, a bridge notionally 5 m in span). The full-size files were not re-analyzed at that size and are not instructions to build furniture or a bridge.

| File | What it is |
| --- | --- |
| `chair_rib_scale` | Side frames extruded from the 2-D optimized chair profile |
| `chair_rib_baseline_scale` | Rectangular frame at matched solid count |
| `chair_bone_scale` | 3-D SIMP chair |
| `chair_bone_baseline_scale` | Four-leg conventional chair on the same grid |
| `lamp_scale` | Optimized stand unioned with a gyroid shade |
| `lamp_voronoi_scale` | Same stand, Voronoi strut shade |
| `lamp_baseline_scale` | Straight column and a plain shell shade |
| `bridge_scale` | Optimized bridge model, scale span 240 mm |
| `bridge_baseline_scale` | Truss-like baseline under the same deck |
| `bridge_graded_gyroid_scale` | Deck kept solid; mid-density webs replaced by a gyroid sheet |
| `coupon_gyroid`, `coupon_cartesian_grid` | Compression coupons, 4 mm cells |

Each `.stl` has a sibling `.3mf`. Whether a mesh is watertight is recorded in `results/summary.json` after `fff portfolio`. These are simulation geometries. No print in this round has been weighed.
