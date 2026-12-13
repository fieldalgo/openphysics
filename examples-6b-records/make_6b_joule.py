import json, sys
sys.path.insert(0, "tests/simcase")
import test_studio_cad_structure as t
out = sys.argv[1]
joule = dict(id="study97", name="Busbar", kind="joule")
conditions = [dict(id="bc91", kind="potential", volts=0.1, faces=[t.LEFT]),
              dict(id="bc92", kind="potential", volts=0.0, faces=[t.RIGHT]),
              dict(id="bc70", kind="fixed_temperature", kelvin=300, faces=[t.LEFT, t.RIGHT])]
doc = t.document([*conditions, *t.AXIAL], dict(kind="thermo_structural", reference_kelvin=300, heat="study97"),
                 materials=[t.material(electrical_conductivity=1e5)], studies=[joule])
r = t.run(doc, h=10.0)
assert r["ok"], r
open(f"{out}/thermo_joule_steady.json", "w").write(json.dumps(r["record"], indent=1))
v = r["record"]["values"]
print(list(v), v["electric"]["power_w"], v["structure"]["thermal_work_j"])
