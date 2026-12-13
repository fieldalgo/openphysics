import json, sys
sys.path.insert(0, "tests/simcase")
import test_studio_cad_study as t
out = sys.argv[1]
fixed = [dict(id="bc94", kind="fixed_temperature", kelvin=300, faces=[t.LEFT, t.RIGHT])]
cases = {
 "transient_heat": t.document("plate", [dict(id="bc95", kind="fixed_temperature", kelvin=400, faces=[t.START])],
     dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=0.5, steps=4, save_every=2)),
     materials=[t.material(electrical_conductivity=None)]),
 "electric": t.document("plate", t.POTENTIALS, dict(kind="electric")),
 "joule": t.document("plate", t.POTENTIALS + fixed, dict(kind="joule", initial_kelvin=300, time=dict(end_s=4.0, steps=2))),
}
for k, d in cases.items():
    r = t.run(d, h=10.0)
    assert r["ok"], r
    s = json.dumps(r["record"], indent=1)
    open(f"{out}/{k}.json", "w").write(s)
    print(k, len(s), r["record"]["mesh"])
