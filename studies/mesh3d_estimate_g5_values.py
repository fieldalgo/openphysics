# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The G-5 one-size 3D documents and their estimates, computed with the code of a given checkout.

G-5 (coordinator decision 2026-11-29): for every document whose regions all share one element size,
the estimate with the transition terms is bit-identical to main before them. This script lists the
documents (the Studio cards' defaults, card 1 at Studio's suggested sizes, G-1's card 1 cases, the
G1 box sets of seeds 0-199 and the thick box of test_mesh3d_estimate_thin.py) and prints, as JSON,
the repr of each hand-off's float estimate (or the refusal) and Studio's mesh-size advice for card 1.
tests/simcase/mesh3d_estimate_g5_main.json holds its output for main c358762.

Run from the repository root with a checkout of main in another directory (meshloom stays the
installed one, whose kernel is built)::

    git worktree add <dir> c358762
    python studies/mesh3d_estimate_g5_values.py <dir>
"""
import copy, json, sys
from pathlib import Path

def setup(root):
    root = Path(root)
    for p in sorted(q for q in (root / "packages").glob("*/src") if q.parent.name != "meshloom"):
        sys.path.insert(0, str(p))
    sys.path.insert(0, str(root / "tests" / "simcase"))
    sys.path.insert(0, str(root / "tests" / "_support"))

def documents(root):
    import simcase
    from test_geometry_engine3d import doc, g1_doc
    static = Path(simcase.__file__).parent / "studio" / "static"
    card1 = json.loads((static / "model3d-layer-stack-3d.json").read_text())
    card2 = json.loads((static / "model3d-via-slab-3d.json").read_text())
    out = {"card1 default": card1, "card2 default": card2}
    for h in ("6.38 um", "14.2 um"):
        d = copy.deepcopy(card1); d["mesh"]["element_size"] = h; out[f"card1 at {h}"] = d
    for t, h in [(10, 40), (5, 40), (10, 20), (5, 20), (2, 40), (2, 20), (2, 15), (5, 15), (10, 15)]:
        d = copy.deepcopy(card1); d["geometry"]["parameters"]["t_ox"]["value"] = f"{t} um"
        d["mesh"]["element_size"] = f"{h} um"; out[f"G-1 card1 t_ox {t} um at {h} um"] = d
    for seed in range(200):
        out[f"G1 box set seed {seed}"] = g1_doc(seed)[0]
    out["thick box"] = doc([{"name": "b", "type": "box", "xmin": 2, "xmax": 6, "ymin": 2, "ymax": 6, "zmin": 0,
                             "zmax": 2, "material": "m"}], domain=(0, 10, 0, 10, 0, 4), size="0.4 mm")
    return out

def estimates(root):
    from simcase import geometry_engine3d as g, geometry_builders3d as b
    from simcase.geometry_document import parse, _pick
    res = {}
    for name, d in documents(root).items():
        data = getattr(d, "data", d)
        try:
            cx, comp, ho, info = g._prepare(data)
            res[name] = repr(float(ho.estimate))
        except Exception as exc:
            res[name] = f"refused: {type(exc).__name__}: {exc}"
    return res

if __name__ == "__main__":
    root = sys.argv[1]
    setup(root)
    import time; t = time.time()
    r = estimates(root)
    from simcase.studio import model3d_api
    from simcase.geometry_document import parse, _pick
    import simcase
    card1 = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json").read_text())
    r["advice card1"] = model3d_api._estimate_advice(card1, _pick(parse(card1), None))
    print(json.dumps(r, indent=0, sort_keys=True))
    print("seconds", time.time() - t, file=sys.stderr)
