# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase material physmat:<name> --for <physics type>`` (``simcase.library_material``).

Registered before the code:

- L1: every physics type with every library record gives an entry whose values read back equal physmat's to the last
  bit, or a refusal that names every property not given.
- L2: the keys printed are the reader's own table of the type.
- L3: a value over temperature or wavelength, or along one direction, needs its condition; one accepted, one refused.
- L4: a document made with ``--into`` runs bit for bit as the one written by hand.
- L5: nothing is written without ``--into``, over a file, or on a refusal.
- L6 (the MCP tool gives the same text) is in test_mcp_server.py.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import physmat
import pytest
from physmat.units import q

from simcase import Document, run
from simcase.library_material import DIRECTIONS, UNDIRECTED, LibraryMaterialError, keys_read, library_entry, records
from simcase.registry import kind_of_type, physics_types
from simcase.slots import table_for

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: document key -> physmat key, typed here again
PHYSMAT_KEY = {"thermal_conductivity": "thermal_conductivity", "youngs_modulus": "youngs_modulus",
               "poisson_ratio": "poisson_ratio", "mass_density": "density", "linear_expansion_coefficient": "thermal_expansion",
               "electrical_conductivity": "electrical_conductivity", "dynamic_viscosity": "dynamic_viscosity",
               "specific_heat_capacity": "specific_heat"}


def command(*args, cwd):
    return subprocess.run([sys.executable, "-m", "simcase", "material", *map(str, args)], capture_output=True, text=True,
                          encoding="utf-8", cwd=cwd)


def reads(physics):
    return list(dict.fromkeys((table_for(kind_of_type(physics)).policy().get("reads") or {}).get(physics, [])))


def expected(material, key, temperature, wavelength):
    """physmat's own number, or None where the record has none."""
    if key == "refractive_index":
        return None if material.optical is None else complex(material.refractive_index(vacuum_wavelength=wavelength))
    if key == "volumetric_heat_capacity":
        parts = [expected(material, k, temperature, wavelength) for k in ("mass_density", "specific_heat_capacity")]
        return None if None in parts else parts[0] * parts[1]
    prop = material.properties.get(PHYSMAT_KEY.get(key))
    if prop is None:
        return None
    return float(prop.value) if isinstance(prop.value, (int, float)) else float(prop(temperature=temperature))


def read_back(key, value):
    if key == "refractive_index":
        return complex(value["n"], value["k"]) if isinstance(value, dict) else complex(value)
    return value if key == "poisson_ratio" else q(value, key)


def inside(material):
    """A temperature every table of the record covers (None: it has constants only), and a wavelength it covers."""
    spans = [p.value.range_k for p in material.properties.values() if hasattr(p.value, "range_k")]
    functions = [p for p in material.properties.values() if callable(p.value)]
    t = (max(s[0] for s in spans) + min(s[1] for s in spans)) / 2 if spans else 293.15 if functions else None
    if material.optical is None:
        return t, None
    low, high = material.valid_vacuum_wavelength
    return t, 1.55e-6 if low <= 1.55e-6 <= high else (low + high) / 2


def test_l1_l2_every_physics_type_with_every_record():
    given = refused = 0
    for name in records():
        material = physmat.material(name)
        temperature, wavelength = inside(material)
        constants = [k for k, p in material.properties.items() if isinstance(p.value, (int, float))]
        for physics in sorted(physics_types()):
            read = reads(physics)
            if not read:
                continue
            wanted = [k for k in read if not (k == "volumetric_heat_capacity"
                                              and {"mass_density", "specific_heat_capacity"} <= set(read))]
            conditions = {"wavelength": wavelength, "direction": DIRECTIONS.get(name)}
            missing = [k for k in wanted if k != "refractive_index" and expected(material, k, temperature or 293.15, wavelength) is None
                       or k == "refractive_index" and material.optical is None]
            if missing:
                with pytest.raises(LibraryMaterialError) as caught:
                    library_entry(name, physics, **conditions)
                assert all(k in str(caught.value) for k in missing), (name, physics)
                refused += 1
                continue
            mixed = temperature is not None and any(
                PHYSMAT_KEY.get(k) in constants for w in wanted
                for k in (("mass_density", "specific_heat_capacity") if w == "volumetric_heat_capacity" else (w,)))
            if temperature is not None and not mixed:
                conditions["temperature"] = temperature
            if mixed:                                # a constant beside a table: refused away from the constant's temperature
                with pytest.raises(LibraryMaterialError, match="not known to hold at"):
                    library_entry(name, physics, temperature=temperature, **conditions)
                continue
            entry = library_entry(name, physics, **conditions)
            assert set(entry) - {"source"} == set(wanted) <= set(read), (name, physics)
            for key in wanted:
                assert read_back(key, entry[key]) == expected(material, key, temperature, wavelength), (name, physics, key)
                assert f"{key}: " in entry["source"]
            given += 1
    assert given > 300 and refused > 1000, (given, refused)


def test_l2_the_keys_are_the_readers():
    for physics in physics_types():
        if reads(physics):
            assert keys_read(physics) == reads(physics)
        else:
            with pytest.raises(LibraryMaterialError, match="elsewhere than in materials"):
                keys_read(physics)
    with pytest.raises(LibraryMaterialError, match="did you mean .*mechanics.elasticity3d"):
        keys_read("elasticity3d")
    with pytest.raises(LibraryMaterialError, match="does not read mass_density; it reads youngs_modulus, poisson_ratio"):
        library_entry("copper", "mechanics.elasticity3d", keys=["mass_density"])


def test_l3_temperature():
    with pytest.raises(LibraryMaterialError, match=r"depends on temperature \(150 to 1357.6 K\); say at which"):
        library_entry("copper_vs_temperature", "thermal.steady3d")
    entry = library_entry("physmat:copper_vs_temperature", "thermal.steady3d", temperature=350.0)
    table = physmat.material("copper_vs_temperature").properties["thermal_conductivity"]
    assert q(entry["thermal_conductivity"], "thermal_conductivity") == float(table(temperature=350.0))
    assert "at 350.0 K" in entry["source"]
    with pytest.raises(LibraryMaterialError, match="outside"):
        library_entry("copper_vs_temperature", "thermal.steady3d", temperature=100.0)
    # a constant holds at its own temperature only
    assert library_entry("copper", "thermal.steady3d", temperature=293.15) == library_entry("copper", "thermal.steady3d")
    library_entry("copper", "thermal.steady3d", temperature=294.0)
    with pytest.raises(LibraryMaterialError, match="one constant at 293.15 K, not known to hold at 350 K; "
                                                   "physmat:copper_vs_temperature gives it"):
        library_entry("copper", "thermal.steady3d", temperature=350.0)
    with pytest.raises(LibraryMaterialError, match="states no temperature"):
        library_entry("SiO2", "thermal.steady3d", temperature=300.0)
    with pytest.raises(LibraryMaterialError) as caught:                        # its density is a constant beside the tables
        library_entry("inconel_718_vs_temperature", "thermal.transient3d", temperature=400.0)
    assert str(caught.value).endswith("mass_density is one constant at 293 K, not known to hold at 400 K")


def test_l3_wavelength_and_frequency(monkeypatch):
    with pytest.raises(LibraryMaterialError, match="depends on the wavelength"):
        library_entry("Si", "em.rays3d")
    assert library_entry("Si", "em.rays3d", wavelength=1.55e-6)["refractive_index"] == \
        physmat.material("Si").refractive_index(vacuum_wavelength=1.55e-6).real
    assert set(library_entry("Au", "em.modes2d", wavelength=1.55e-6)["refractive_index"]) == {"n", "k"}
    with pytest.raises(LibraryMaterialError, match="refractive_index"):
        library_entry("Si", "em.rays3d", wavelength=1e-6)
    # a permittivity is refused whatever the record says of its frequency
    import simcase.library_material as module
    record = physmat.Material("x", None, "s", properties={"relative_permittivity": physmat.Property(
        4.0, "-", "s", condition="at 1 GHz")})
    monkeypatch.setattr(module, "records", lambda: ["x"])
    monkeypatch.setattr(module.physmat, "material", lambda name: record)
    with pytest.raises(LibraryMaterialError, match="depends on frequency.*at 1 GHz"):
        library_entry("x", "em.electrostatics3d")


def test_l3_direction():
    with pytest.raises(LibraryMaterialError, match="values of youngs_modulus hold in_plane only"):
        library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus", "mass_density"])
    entry = library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus"], direction="in_plane")
    assert "in_plane values used as isotropic" in entry["source"]
    with pytest.raises(LibraryMaterialError, match="hold in_plane, not through_thickness"):
        library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus"], direction="through_thickness")
    with pytest.raises(LibraryMaterialError, match="not given along one direction"):
        library_entry("copper", "mechanics.elasticity3d", direction="in_plane")
    library_entry("fr4_in_plane", "mechanics.modes3d", keys=["mass_density"])      # a density has no direction


def test_l3_the_records_that_speak_of_a_direction_are_listed():
    """physmat has no field for it. A record that names a direction in its words is on the list, or is one of those that
    say their values are averages over all directions."""
    averages = {"tin", "silicon", "aluminum_nitride"}
    speaking = set()
    for name in records():
        material = physmat.material(name)
        words = " ".join([material.description, *((p.condition or "") for p in material.properties.values())])
        if re.search(r"in-plane|through-thickness|directi|oriented|parallel", words):
            speaking.add(name)
    assert speaking == set(DIRECTIONS) | averages
    assert set(UNDIRECTED) == {"mass_density", "specific_heat_capacity", "volumetric_heat_capacity"}


def test_a_missing_property_is_named_with_where_it_is():
    with pytest.raises(LibraryMaterialError) as caught:
        library_entry("copper", "joule.steady3d")
    text = str(caught.value)
    assert "gives no electrical_conductivity, which joule.steady3d reads" in text
    assert "physmat:copper_electrical gives electrical_conductivity" in text and "--keys thermal_conductivity" in text
    with pytest.raises(LibraryMaterialError, match=r"volumetric_heat_capacity \(no mass_density to make it from\)"):
        library_entry("copper_vs_temperature", "thermal.transient3d", temperature=350.0)
    with pytest.raises(LibraryMaterialError, match="a nonlinear record"):
        library_entry(physmat.nonlinear_names()[0], "mechanics.elasticity3d")
    with pytest.raises(LibraryMaterialError, match="Did you mean .*physmat:structural_steel"):
        library_entry("steel", "mechanics.elasticity3d")


def test_l4_into_a_document_runs_as_by_hand(tmp_path):
    model = json.loads((EXAMPLES / "elastic_regions.json").read_text(encoding="utf-8"))
    text = json.dumps(model).replace('"material": "steel"', '"material": "cu"')
    del model["materials"]
    model = {**json.loads(text), "materials": {}}
    (tmp_path / "model.json").write_text(json.dumps(model), encoding="utf-8")
    done = command("physmat:copper", "--for", "mechanics.elasticity2d", "--into", "model.json", "--name", "cu",
                   "-o", "new.json", cwd=tmp_path)
    assert (done.returncode, done.stderr) == (0, "")
    by_hand = {**model, "materials": {"cu": {"youngs_modulus": "123.5 GPa", "poisson_ratio": 0.35}}}
    ours, theirs = run(Document.load(tmp_path / "new.json")), run(Document.from_dict(by_hand))
    ours.save(tmp_path / "a"), theirs.save(tmp_path / "b")
    with np.load(tmp_path / "a" / "fields.npz") as a, np.load(tmp_path / "b" / "fields.npz") as b:
        numbers = [k for k in a if k != "metadata_json"]          # the text of the document (its source) and run times
        assert sorted(a) == sorted(b) and len(numbers) > 5 and all(a[k].tobytes() == b[k].tobytes() for k in numbers)


def test_l5_what_is_written(tmp_path):
    (tmp_path / "model.json").write_text((EXAMPLES / "elastic_regions.json").read_text(encoding="utf-8"), encoding="utf-8")
    before = (tmp_path / "model.json").read_bytes()
    done = command("physmat:copper", "--for", "mechanics.elasticity2d", cwd=tmp_path)
    assert done.returncode == 0 and json.loads(done.stdout) == library_entry("copper", "mechanics.elasticity2d")
    into = ("--into", "model.json", "--name", "cu", "-o")
    for args, words in ((("physmat:copper", "--for", "joule.steady3d", *into, "new.json"), "gives no electrical_conductivity"),
                        (("physmat:copper", "--for", "mechanics.elasticity2d", *into, "model.json"), "exists"),
                        (("physmat:copper",), "say for which physics with --for"),
                        (("physmat:copper", "--for", "thermal.steady3d", "--temperature", "350"), "has no unit"),
                        (("somewhere", "--for", "thermal.steady3d"), "is read as a results folder")):
        done = command(*args, cwd=tmp_path)
        assert (done.returncode, done.stdout) == (2, "") and words in done.stderr, args
    assert [p.name for p in tmp_path.iterdir()] == ["model.json"] and (tmp_path / "model.json").read_bytes() == before
