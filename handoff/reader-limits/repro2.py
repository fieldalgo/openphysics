import copy, json, math
from fractions import Fraction
from pathlib import Path
import simcase
from simcase import Document, DocumentError, geometry_velocity
from physmat import units
CARD = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json").read_text())
def show(label, fn):
    try:
        r = fn(); print(f"{label}: returned {str(r)[:140]!r}")
    except DocumentError as e: print(f"{label}: DocumentError {str(e)[:160]!r}")
    except simcase.GeometryError as e: print(f"{label}: GeometryError {str(e)[:160]!r}")
    except Exception as e: print(f"{label}: BARE {type(e).__name__}: {str(e)[:160]!r}")
# length_to_pm
for i, v in enumerate([10**400, Fraction(10**400), Fraction(1, 3), 1e308, float("inf"), float("nan"), True, None, [1], "1e400", Fraction(10**5000), Fraction(1, 10**5000), 10**5000]):
    show(f"F length_to_pm({type(v).__name__}#{i}, 'um')", lambda v=v: (lambda g: (g.picometres, [d.code for d in g.diagnostics]))(units.length_to_pm(v, "um")))
# exact_complex offset
doc = copy.deepcopy(CARD)
for j, off in enumerate([10**400, Fraction(10**400), float("inf"), float("nan"), "1e400 um", "abc", 1e300, None, True, 10**5000]):
    show(f"G exact_complex offset={type(off).__name__}#{j}", lambda off=off: geometry_velocity.exact_complex(doc, "t_ox", off))
# range ends
def rng(ends, kind=None):
    t = copy.deepcopy(CARD); p = {"value": "10 um", "range": ends}
    if kind: p = {"kind": kind, "value": 1, "range": ends}
    t["geometry"]["parameters"]["t_ox" if not kind else "r"] = p
    return Document.from_dict(t)
show("B6 ratio range end Fraction(10**400)", lambda: rng([0, Fraction(10**400)], "ratio"))
show("B7 ratio range end 10**400", lambda: rng([0, 10**400], "ratio"))
show("B8 length range end 10**400", lambda: rng([0, 10**400]))
show("B9 length range end Fraction(10**400)", lambda: rng([0, Fraction(10**400)]))
# feature element_size
def feat(size):
    t = copy.deepcopy(CARD); comp = t["geometry"]["components"]["stack3d"]
    f = comp["features"][0]; f["element_size"] = size; return Document.from_dict(t)
show("H4 feature element_size '1e30 m'", lambda: feat("1e30 m"))
show("H5 feature element_size '1e-30 m'", lambda: feat("1e-30 m"))
show("H6 feature element_size '1e400 m'", lambda: feat("1e400 m"))
def compsize(size):
    t = copy.deepcopy(CARD); t["geometry"]["components"]["stack3d"]["element_size"] = size; return Document.from_dict(t)
show("H7 component element_size '1e30 m'", lambda: compsize("1e30 m"))
show("H8 mesh element_size '1e30 m' then run", lambda: simcase.run(Document.from_dict({**copy.deepcopy(CARD), "mesh": {"element_size": "1e30 m"}}), verbose=False))
