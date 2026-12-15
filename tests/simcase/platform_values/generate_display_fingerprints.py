# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the display fingerprints that macOS and Windows compare in place of the Linux digests of D6 and
N2(i) (see tests/_support/platform_values.py).

Run on Linux from the repository root, with meshloom's kernel built:
``python tests/simcase/platform_values/generate_display_fingerprints.py``. Each drawing is fingerprinted only
after it reproduced the digest recorded for it (geometry3d_display_digests.json for D6,
geometry3d_display_array_digests.json for N2(i), every document of the full N2 set) and written to
tests/simcase/geometry3d_display_fingerprints.json; the script refuses to
run elsewhere and stops at the first mismatch. The fingerprints describe the recorded drawings, they are not
new values.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1]
sys.path[:0] = [str(TESTS / "_support"), str(TESTS / "simcase")]

from platform_values import ON_LINUX, write_fingerprints  # noqa: E402


def main():
    if not ON_LINUX:
        raise SystemExit("the recorded drawings are the Linux ones: run this on Linux")
    import test_geometry_display3d as G
    import test_geometry_display3d_curved as Cv
    import test_geometry_display3d_fixes as Fx
    out = {"d6": {}, "n2": {}}
    digests = json.loads(Cv.DIGESTS.read_text(encoding="utf-8"))["digests"]
    for name in ("C1", "C4", "C5", "C11"):
        D = Cv.shapes_of(getattr(G, name.lower())())
        if Cv.digest(D) != digests[name]:
            raise SystemExit(f"D6 {name}: digest differs from the recorded one; nothing written")
        out["d6"][name] = Cv.display_fingerprints(D)
    recorded = json.loads(Fx.ARRAY_DIGESTS.read_text(encoding="utf-8"))
    docs = {f"d7-{k}": Fx.nested_doc(*c) for k, c in enumerate(Fx.nested_cases())}
    docs.update({f"vias-{k}": Fx.via_doc(k) for k in (4, 10, 20)})
    docs.update({f"g1c-{s}": Fx.C.g1c_doc(s)[0] for s in Fx.SEEDS})
    for key, d in docs.items():
        D = Fx.shapes_of(d)
        if Fx._raised(D):
            continue
        if Fx._arrays_digest(D) != recorded[key]:
            raise SystemExit(f"N2 {key}: digest differs from the recorded one; nothing written")
        out["n2"][key] = Cv.display_fingerprints(D, measures=False)
    print(f"D6: 4 drawings, N2: {len(out['n2'])} documents reproduce their recorded digests")
    path = Cv.FINGERPRINTS
    write_fingerprints(path, out)
    print(f"wrote {path.name} ({path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
