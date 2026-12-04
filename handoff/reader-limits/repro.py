import copy, json, sys, traceback
from fractions import Fraction
from pathlib import Path
import simcase
from simcase import Document, DocumentError
CARD = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json").read_text())

def probe(label, edit, call=None):
    t = copy.deepcopy(CARD); edit(t)
    try:
        (call or (lambda t: Document.from_dict(t)))(t)
        print(f"{label}: accepted")
    except DocumentError as e:
        print(f"{label}: DocumentError {str(e)[:160]!r}")
    except Exception as e:
        print(f"{label}: BARE {type(e).__name__}: {str(e)[:160]!r}")

big = Fraction(10**400)
probe("A1 Fraction(10**400) as domain xmax", lambda t: t["geometry"]["components"]["stack3d"]["domain"].__setitem__("xmax", big))
probe("A2 Fraction(10**400) as a material number", lambda t: [m.__setitem__(k, big) for m in t["materials"].values() if isinstance(m, dict) for k in list(m)[:1]])
probe("A3 Fraction(10**400) as element_size", lambda t: t["mesh"].__setitem__("element_size", big))
probe("A4 Fraction(1, 10**400) as domain xmax", lambda t: t["geometry"]["components"]["stack3d"]["domain"].__setitem__("xmax", Fraction(1, 10**400)))
probe("B1 ratio parameter value 10**400 (int)", lambda t: t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": 10**400}))
probe("B2 ratio parameter value Fraction(10**400)", lambda t: t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": big}))
probe("B3 ratio parameter value '1e400'", lambda t: t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": "1e400"}))
probe("B4 ratio parameter value 1e300 used", lambda t: (t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": 1e300}), t["geometry"]["components"]["stack3d"]["domain"].__setitem__("xmax", "200 * r / r")))
probe("B5 ratio param expression 10^400 via product", lambda t: (t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": "1e200 * 1e200"})))
probe("C1 parameter name with trailing newline", lambda t: t["geometry"]["parameters"].__setitem__("t_new\n", {"value": "1 um"}))
probe("C2 component name with trailing newline", lambda t: t["geometry"]["components"].__setitem__("stack3d\n", t["geometry"]["components"].pop("stack3d")))
probe("D1 parameter value 0 outside its range", lambda t: t["geometry"]["parameters"].__setitem__("t_ox", {"value": "0 um", "range": ["1 um", "20 um"]}))
probe("D2 ratio parameter value 0 outside its range", lambda t: t["geometry"]["parameters"].__setitem__("r", {"kind": "ratio", "value": 0, "range": [1, 2]}))
probe("E1 400 nested parentheses", lambda t: t["geometry"]["components"]["stack3d"]["domain"].__setitem__("xmax", "(" * 400 + "200" + ")" * 400))
def chain(t):
    p = t["geometry"]["parameters"]
    for i in range(400):
        p[f"c{i}"] = {"value": f"c{i+1}"} if i < 399 else {"value": "1 um"}
probe("E2 400-long parameter chain", chain)
probe("E3 400-deep JSON nesting in a material", lambda t: t["materials"].__setitem__("deep", (lambda d: d)(__import__('functools').reduce(lambda acc, _: {"a": acc}, range(400), 1))))
probe("H1 element_size 1e-30 m", lambda t: t["mesh"].__setitem__("element_size", "1e-30 m"))
probe("H2 element_size 1e30 m", lambda t: t["mesh"].__setitem__("element_size", "1e30 m"))
probe("H3 element_size 1e-15 m (below pm grid)", lambda t: t["mesh"].__setitem__("element_size", "1e-15 m"))
