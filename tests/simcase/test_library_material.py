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

Amendment 1, registered before its code (conditions as physmat fields, several records in one call): M4
the frequency rule, M5 and M6 documents run bit for bit as those written by hand, M6 a shared property is refused over every
pair of records of one substance.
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
from simcase.library_material import (AT_FREQUENCY, STATIC_FIELD, LibraryMaterialError, _check_one_material, keys_read, library_entry,
                                      records)
from simcase.registry import kind_of_type, physics_types
from simcase.slots import table_for

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: document key -> physmat key, typed here again
PHYSMAT_KEY = {"thermal_conductivity": "thermal_conductivity", "youngs_modulus": "youngs_modulus",
               "poisson_ratio": "poisson_ratio", "mass_density": "density", "linear_expansion_coefficient": "thermal_expansion",
               "electrical_conductivity": "electrical_conductivity", "dynamic_viscosity": "dynamic_viscosity",
               "specific_heat_capacity": "specific_heat", "relative_permittivity": "relative_permittivity"}


def directions_of(name, keys):
    """The ``direction`` that these properties of the record need, or None."""
    material, found = physmat.material(name), []
    for key in keys:
        prop = material.properties.get(PHYSMAT_KEY.get(key))
        found.append(material.optical_direction if key == "refractive_index" else prop.direction if prop is not None else None)
    return ",".join(dict.fromkeys(d for d in found if d)) or None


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
    return value if key in ("poisson_ratio", "relative_permittivity") else q(value, key)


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
            conditions = {"wavelength": wavelength, "direction": directions_of(name, wanted)}
            missing = [k for k in wanted if k != "refractive_index" and expected(material, k, temperature or 293.15, wavelength) is None
                       or k == "refractive_index" and material.optical is None]
            if not missing and set(wanted) & set(AT_FREQUENCY) and physics not in STATIC_FIELD:
                with pytest.raises(LibraryMaterialError, match="is the static value"):
                    library_entry(name, physics, temperature=temperature, **conditions)
                continue
            if missing:
                with pytest.raises(LibraryMaterialError) as caught:
                    library_entry(name, physics, **conditions)
                assert all(k in str(caught.value) for k in missing), (name, physics)
                refused += 1
                continue
            mixed = temperature is not None and any(
                PHYSMAT_KEY.get(k) in constants for w in wanted
                for k in (("mass_density", "specific_heat_capacity") if w == "volumetric_heat_capacity" else (w,)))
            if temperature is not None and not mixed and "refractive_index" not in wanted:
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
    with pytest.raises(LibraryMaterialError, match="with no temperature of its own"):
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


def permittivity_record(monkeypatch, frequency):
    """A made-up record: the library has one permittivity, and it is static."""
    import simcase.library_material as module
    record = physmat.Material("made_up", None, "s", properties={"relative_permittivity": physmat.Property(
        4.0, "-", "s", reference_temperature=293.15, condition="at 1 GHz", frequency=frequency)})
    monkeypatch.setattr(module, "records", lambda: ["made_up"])
    monkeypatch.setattr(module.physmat, "material", lambda name: record)


STATIC, DRIVEN = "em.electrostatics2d", "em.driven3d"


@pytest.mark.parametrize("held, physics, frequency, words", [
    ((0.0, 0.0), STATIC, None, None), ((0.0, 0.0), STATIC, 1e9, "leave --frequency out"),
    ((0.0, 0.0), DRIVEN, None, "is the static value"), ((0.0, 0.0), DRIVEN, 1e9, "is the static value"),
    ((1e9, 2e9), STATIC, None, "holds at 1e.09 to 2e.09 Hz, and em.electrostatics2d is static"),
    ((1e9, 2e9), DRIVEN, None, "say at which with --frequency"), ((1e9, 2e9), DRIVEN, 1e9, None),
    ((1e9, 2e9), DRIVEN, 2e9, None), ((1e9, 2e9), DRIVEN, 2.01e9, "not at 2.01e.09 Hz"),
    ((1e9, 1e9), DRIVEN, 1.1e9, None), ((1e9, 1e9), DRIVEN, 1.12e9, "not at"), ((1e9, 1e9), DRIVEN, 0.89e9, "not at"),
    ((0.0, 1e9), STATIC, None, None), ((0.0, 1e9), STATIC, 1e6, "leave --frequency out"), ((0.0, 1e9), DRIVEN, 1e6, None),
    ((0.0, 1e9), DRIVEN, 0.0, "not at 0 Hz"), (None, STATIC, None, "in words only .at 1 GHz."), (None, DRIVEN, 1e9, "in words only .at 1 GHz.")])
def test_m4_frequency(monkeypatch, held, physics, frequency, words):
    permittivity_record(monkeypatch, held)
    if words is None:
        assert library_entry("made_up", physics, frequency=frequency)["relative_permittivity"] == 4.0
    else:
        with pytest.raises(LibraryMaterialError, match=words):
            library_entry("made_up", physics, frequency=frequency)


def test_m4_the_static_types_are_those_that_take_no_frequency():
    """Every type that reads a permittivity or loss tangent is static, or takes a frequency, or solves for one (modes)."""
    reading = {t for t in physics_types() if set(reads(t)) & set(AT_FREQUENCY)}
    assert set(STATIC_FIELD) <= reading
    taking = set()
    for physics in reading:
        entries = table_for(kind_of_type(physics)).entries
        if any(re.fullmatch(r"physics\.\*(\{[^}]*\b%s\b[^}]*\})?\.(target_)?frequency" % re.escape(physics), e["pattern"])
               and e["kind"] != "refused" for _c, e in entries):
            taking.add(physics)
    assert reading - taking - {"piezoelectric.modes3d"} == set(STATIC_FIELD)


def test_frequency_for_what_does_not_depend_on_it():
    with pytest.raises(LibraryMaterialError, match="leave --frequency out"):
        library_entry("copper", "thermal.steady3d", frequency=1e9)


def test_l3_direction():
    with pytest.raises(LibraryMaterialError, match=r"\(youngs_modulus: in the plane.*say --direction in_plane$"):
        library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus", "mass_density"])
    entry = library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus"], direction="in_plane")
    assert "youngs_modulus: holds along one direction (in the plane of the laminate or film), used as isotropic" in entry["source"]
    with pytest.raises(LibraryMaterialError, match="say --direction in_plane, not through_thickness"):
        library_entry("fr4_in_plane", "mechanics.modes3d", keys=["youngs_modulus"], direction="through_thickness")
    with pytest.raises(LibraryMaterialError, match="not given along one direction"):
        library_entry("copper", "mechanics.elasticity3d", direction="in_plane")
    library_entry("fr4_in_plane", "mechanics.modes3d", keys=["mass_density"])      # a density has no direction
    # one whose source does not say the direction has to be asked for too, and several directions are all named
    with pytest.raises(LibraryMaterialError, match="the source does not say which.*--direction unknown$"):
        library_entry("pet", "thermal.steady3d")
    for wrong in (None, "crystal_110", "unknown", "crystal_110,in_plane", "crystal_110,unknown,unknown"):
        with pytest.raises(LibraryMaterialError, match="say --direction crystal_110,unknown"):
            library_entry("Si", "mechanics.elasticity3d", direction=wrong)
    assert library_entry("Si", "mechanics.elasticity3d", direction="unknown, crystal_110")["youngs_modulus"] == "170000000000.0 Pa"
    for name in ("LiNbO3", "Al2O3", "MgF2", "TiO2"):
        with pytest.raises(LibraryMaterialError, match="ordinary ray only.*--direction ordinary_ray$"):
            library_entry(name, "em.modes2d", wavelength=1e-6)
        assert "ordinary ray only" in library_entry(name, "em.modes2d", wavelength=1e-6, direction="ordinary_ray")["source"]


def test_n4_a_temperature_with_a_refractive_index():
    index = library_entry("Si", "em.rays3d", wavelength=1.55e-6)
    assert library_entry("Si", "em.rays3d", wavelength=1.55e-6, temperature=300.1) == index      # its data are at 299.15 K
    with pytest.raises(LibraryMaterialError, match="given at 299.15 K, not known to hold at 600 K"):
        library_entry("Si", "em.rays3d", wavelength=1.55e-6, temperature=600.0)
    with pytest.raises(LibraryMaterialError, match="states no temperature, not known to hold at 293.15 K"):
        library_entry("Au", "em.modes2d", wavelength=1.55e-6, temperature=293.15)
    with pytest.raises(LibraryMaterialError, match="temperature 1 K outside"):
        library_entry("standard_air", "flow.navier_stokes2d", keys=["mass_density"], temperature=1.0)


def test_n3_a_mean_is_called_a_mean():
    source = library_entry("zirconia_3y", "mechanics.frame3d", keys=["linear_expansion_coefficient"])["source"]
    assert "linear_expansion_coefficient: mean value over a range of temperature, mean over 20-1000 C" in source
    assert "constant at" not in source
    assert "constant at 293.15 K" in library_entry("copper", "mechanics.frame3d", keys=["linear_expansion_coefficient"])["source"]


def substance(name):
    return re.sub("_(vs_temperature|electrical|in_plane|through_thickness)$", "", name)


def test_m6_a_property_two_records_give_is_refused():
    names, pairs = records(), 0
    for i, one in enumerate(names):
        for two in names[i + 1:]:
            if substance(one) != substance(two):
                continue
            have = [set(physmat.material(n).properties) for n in (one, two)]
            for physics in ("thermal.steady3d", "joule.steady3d", "mechanics.modes3d", "thermal.buoyant2d"):
                shared = [k for k in reads(physics) if all(PHYSMAT_KEY.get(k) in h for h in have)]
                if not shared:
                    continue
                with pytest.raises(LibraryMaterialError, match=f"more than one of the records gives {shared[0]} "):
                    library_entry([one, two], physics, keys=shared, temperature=350.0)
                pairs += 1
    assert pairs >= 10
    # heat capacity is one record's: density of one and specific heat of the other do not make it
    with pytest.raises(LibraryMaterialError, match=r"volumetric_heat_capacity \(density and specific heat of one record\)"):
        library_entry(["brass_c26000", "brass_c26000_electrical"], "thermal.transient3d", keys=["volumetric_heat_capacity"])
    with pytest.raises(LibraryMaterialError, match="named twice"):
        library_entry(["copper", "physmat:copper"], "thermal.steady3d")
    # the two directions of FR-4 are one material, and both directions are asked for
    with pytest.raises(LibraryMaterialError, match="say --direction in_plane,through_thickness"):
        library_entry(["fr4_in_plane", "fr4_through_thickness"], "mechanics.thermoelastic3d",
                      keys=["youngs_modulus", "thermal_conductivity"])


SAME = ("Cu copper copper_electrical copper_vs_temperature", "Al aluminum aluminum_electrical aluminum_vs_temperature",
        "Au gold gold_electrical", "Ag silver silver_electrical", "Si Si_visible silicon silicon_vs_temperature",
        "SiO2 fused_silica", "H2O liquid_water liquid_water_vs_temperature", "standard_air dry_air dry_air_vs_temperature",
        "tungsten tungsten_electrical tungsten_vs_temperature", "molybdenum molybdenum_electrical molybdenum_vs_temperature",
        "brass_c26000 brass_c26000_electrical", "stainless_steel_304 stainless_steel_304_electrical",
        "ti6al4v ti6al4v_electrical", "fr4_in_plane fr4_through_thickness")


def test_records_of_different_materials_are_not_put_together():
    for one, two in (("copper", "aluminum_electrical"), ("stainless_steel_304", "ti6al4v_electrical"),
                     ("aluminum_6061_t6", "aluminum_electrical")):
        with pytest.raises(LibraryMaterialError, match=f"physmat:{one} and physmat:{two} are records of different materials"):
            library_entry([one, two], "joule.steady3d")
    # which records are one substance, over every pair of the library
    names = physmat.names() + physmat.thermomechanical_names() + physmat.electrical_names() + physmat.temperature_table_names()
    one = set()
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            try:
                _check_one_material([a, b])
            except LibraryMaterialError:
                continue
            one.add(frozenset((a, b)))
    groups = {frozenset(n for n in names if n == a or frozenset((a, n)) in one) for a in names}
    assert {g for g in groups if len(g) > 1} == {frozenset(g.split()) for g in SAME}
    # one material under two names: Cu is the optical record of copper
    entry = library_entry(["Cu", "copper"], "mechanics.thermoelastic3d", keys=["youngs_modulus"])
    assert entry["youngs_modulus"] == "123500000000.0 Pa"


def same_numbers(ours, theirs, folder):
    ours.save(folder / "a"), theirs.save(folder / "b")
    with np.load(folder / "a" / "fields.npz") as a, np.load(folder / "b" / "fields.npz") as b:
        numbers = [k for k in a if k != "metadata_json"]          # the text of the document (its source) and run times
        assert sorted(a) == sorted(b) and len(numbers) > 3
        return all(a[k].tobytes() == b[k].tobytes() for k in numbers)


def test_m6_two_records_make_a_joule_document(tmp_path):
    page = (EXAMPLES.parents[1] / "docs/packages/simcase/joule_steady3d.md").read_text(encoding="utf-8")
    model = json.loads(re.search(r"```json\n(.*?)```", page, re.S).group(1))
    assert "copper" in model["materials"]
    del model["materials"]["copper"]
    (tmp_path / "model.json").write_text(json.dumps(model), encoding="utf-8")
    done = command("physmat:copper", "physmat:copper_electrical", "--for", "joule.steady3d", "--into", "model.json",
                   "--name", "copper", "-o", "new.json", cwd=tmp_path)
    assert (done.returncode, done.stderr) == (0, "")
    new = Document.load(tmp_path / "new.json")
    sigma = new.si["materials"]["copper"]["electrical_conductivity"]
    model["materials"]["copper"] = {"thermal_conductivity": "396.9 W/(m K)", "electrical_conductivity": f"{sigma!r} S/m"}
    assert sigma == physmat.material("copper_electrical").properties["electrical_conductivity"].value
    assert same_numbers(run(new), run(Document.from_dict(model)), tmp_path)


def test_m5_water_in_an_electrostatic_document(tmp_path):
    model = json.loads((EXAMPLES / "em_electrostatics_two_layer_capacitor.json").read_text(encoding="utf-8"))
    name = list(model["materials"])[0]
    del model["materials"][name]
    (tmp_path / "model.json").write_text(json.dumps(model), encoding="utf-8")
    done = command("physmat:liquid_water_vs_temperature", "--for", "em.electrostatics2d", "--temperature", "25 degC", "--into",
                   "model.json", "--name", name, "-o", "new.json", cwd=tmp_path)
    assert (done.returncode, done.stderr) == (0, "")
    model["materials"][name] = {"relative_permittivity": 78.304}
    assert same_numbers(run(Document.load(tmp_path / "new.json")), run(Document.from_dict(model)), tmp_path)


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
    assert same_numbers(run(Document.load(tmp_path / "new.json")), run(Document.from_dict(by_hand)), tmp_path)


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
                        (("physmat:copper", "somewhere", "--for", "thermal.steady3d"), "only library materials"),
                        (("somewhere", "--for", "thermal.steady3d"), "is read as a results folder")):
        done = command(*args, cwd=tmp_path)
        assert (done.returncode, done.stdout) == (2, "") and words in done.stderr, args
    assert [p.name for p in tmp_path.iterdir()] == ["model.json"] and (tmp_path / "model.json").read_bytes() == before
