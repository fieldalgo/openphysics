import json, sys
sys.path.insert(0, "tests/simcase")
import test_studio_cad_structure as t
out = sys.argv[1]
cases = {}
cases["structural_tension"] = t.document(t.AXIAL + [dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[t.RIGHT])],
                                         dict(kind="structural"))
held = [dict(id="bc81", kind="displacement", dx=0, faces=[t.LEFT, t.RIGHT])] + t.AXIAL[1:]
cases["thermo_steady_clamped"] = t.heated(dict(kind="thermo_structural", reference_kelvin=300), held)
warm = dict(id="study98", name="Warm-up", kind="transient_heat", initial_kelvin=300, time=dict(end_s=2.0, steps=4, save_every=2))
d = t.heated(dict(kind="thermo_structural", reference_kelvin=300, heat="study98"), t.AXIAL)
d["studies"].insert(0, warm)
cases["thermo_transient_free"] = d
bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat90")]
cases["structural_separated_overlap"] = t.document(
    [dict(id="bc87", kind="fixed", faces=[t.START]), dict(id="bc88", kind="displacement", dx=0, dy=0, dz=-0.001, faces=[t.UPPER_END])],
    dict(kind="structural"), fixture="stacked_bond", bodies=bodies, interfaces=[dict(bodies=["body3", "body7"], state="separated")])
for k, doc in cases.items():
    r = t.run(doc, h=10.0)
    assert r["ok"], (k, r)
    s = json.dumps(r["record"], indent=1)
    open(f"{out}/{k}.json", "w").write(s)
    v = r["record"]["values"]
    v = v.get("structure", v)
    print(k, len(s), r["record"]["mesh"]["nodes"], "balance", v["force_balance_n"], "lw", v["load_work_j"], "sw", v["stress_work_j"], "ov", v["overlaps"])
