import json, sys, base64
import numpy as np
sys.path.insert(0, "tests/simcase")
import test_studio_cad_study as t
out = sys.argv[1]
top = "body7/extrude6/sketch5/end"
mats = [t.material(), t.material("mat98", electrical_conductivity=None)]
bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat98")]
fixed = [dict(id="bc96", kind="fixed_temperature", kelvin=300, faces=[top])]
d = t.document("stacked_bond", t.POTENTIALS + fixed, dict(kind="joule"), materials=mats, bodies=bodies)
r = t.run(d, h=10.0)
assert r["ok"], r
rec = r["record"]
open(f"{out}/joule_insulating_bonded.json", "w").write(json.dumps(rec, indent=1))
f = rec["field"]
print("mesh", rec["mesh"]["nodes"], rec["mesh"]["tetrahedra"], "keys", list(f))
print("interfaces", rec["values"]["electric"]["interfaces"], list(rec["values"]["heat"]["interfaces"]))
def un(p, dt):
    return np.frombuffer(base64.b64decode(p["data"] if isinstance(p, dict) else p), dtype=dt)
print(type(f["potential_v"]), str(f["potential_v"])[:120])
