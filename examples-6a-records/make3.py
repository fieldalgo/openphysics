import json, sys
sys.path.insert(0, "tests/simcase")
import test_studio_cad_study as t
out = sys.argv[1]
top = "body7/extrude6/sketch5/end"
mats = [t.material(), t.material("mat98", electrical_conductivity=t.SIGMA / 2)]
d = t.document("stacked_bond", [dict(id="bc91", kind="potential", volts=0.01, faces=[t.START]),
                                dict(id="bc92", kind="potential", volts=0.0, faces=[top])],
               dict(kind="electric"), materials=mats,
               bodies=[dict(body="body3", material="mat90"), dict(body="body7", material="mat98")])
r = t.run(d, h=10.0)
assert r["ok"], r
rec = r["record"]
open(f"{out}/electric_bonded_conductors.json", "w").write(json.dumps(rec, indent=1))
v = rec["values"]
current = 0.01 / (0.005 / (t.SIGMA * 2e-4) + 0.005 / (t.SIGMA / 2 * 2e-4))
print(rec["mesh"]["nodes"], rec["mesh"]["tetrahedra"], "exact I", current)
print(json.dumps(v["interfaces"]), json.dumps(v["conditions"]), v["balance_a"], v["power_w"])
