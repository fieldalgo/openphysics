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
cases["thermo_steady_free"] = t.heated(dict(kind="thermo_structural", reference_kelvin=300), t.AXIAL)
upper = "body7/extrude6/sketch5/side/r-{}"
bodies = [dict(body="body3", material="mat90"), dict(body="body7", material="mat90")]
cases["thermo_separated_overlap"] = t.document(
    [dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[t.LEFT, upper.format("left")]),
     dict(id="bc85", kind="symmetry", faces=[t.LEFT, t.BOTTOM, t.START, upper.format("left"), upper.format("bottom"), t.UPPER_END])],
    dict(kind="thermo_structural", reference_kelvin=300), fixture="stacked_bond", bodies=bodies,
    interfaces=[dict(bodies=["body3", "body7"], state="separated")])
for k, doc in cases.items():
    r = t.run(doc, h=10.0)
    assert r["ok"], (k, r)
    s = json.dumps(r["record"], indent=1)
    open(f"{out}/{k}.json", "w").write(s)
    v = r["record"]["values"]
    v = v.get("structure", v)
    print(k, r["record"]["mesh"]["nodes"], "lw", v["load_work_j"], "sw", v["stress_work_j"], "tf", v.get("thermal_force_n"), "tw", v.get("thermal_work_j"), "ov", v["overlaps"])
