import runpy
import sys

sys.argv = ["render_blender.py", "--", "--root", "/workspace"]
ns = runpy.run_path("/workspace/scripts/render_blender.py")
root_fn = ns["_parse"]
hero = ns["render_hero"]
from pathlib import Path
import json

root = Path("/workspace")
manifest = json.loads((root / "results" / "render_manifest.json").read_text())
hero(root, manifest["hero"], root / "media" / "renders" / "hero.png")
print("hero written")
