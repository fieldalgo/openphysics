# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The slot table of format 0.3 documents (units batch C4, check P2-12, shared part).

The frozen ``slot_table.json`` equals its generator; every quantity slot names a registry
quantity placed in documents or materials; every path of the shared parts (envelope,
geometry, materials, mesh, study, results) of every converted example and fixture matches
exactly one slot; and a path in no slot is ``E-KEY-UNKNOWN`` at that path. The physics
entries, ``study.tracking`` and ``results.mode_overlap`` are each kind's slots, which arrive
with that kind's commit; no kind brings slots yet.
"""

from __future__ import annotations

import functools
import importlib.util
import json
from importlib import resources
from pathlib import Path

import pytest
from physmat import units

import simcase
from simcase import registry, slots
from simcase.resolve import resolve_text
from simcase.schema import Document

import units_toy_kind as toy

ROOT = Path(__file__).resolve().parents[2]
HARNESS = ROOT / "tools" / "units_batch"
#: the Studio files of the imported simcase package (the installed wheel in the installed-package run)
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
KIND_PATHS = (("physics",), ("study", "tracking"), ("results", "mode_overlap"))


@pytest.fixture
def toy_kind():
    with toy.registered():
        yield


def test_the_frozen_table_equals_its_generator():
    assert slots._main(["--check"]) == 0
    text = resources.files("simcase").joinpath(slots.TABLE_FILE).read_text(encoding="utf-8")
    assert text == slots.generate()
    table = json.loads(text)
    assert table["format"] == slots.TABLE_FORMAT
    # the kinds that read format 0.3 at this step of the units batch: heat (C5), electric and Joule (C6),
    # mechanics (C7), waveguide modes (C8)
    assert table["kinds"] == {"thermal.steady2d": ["thermal.steady2d"], "thermal.transient2d": ["thermal.transient2d"],
                              "electric_joule": ["electric.steady2d", "joule.steady2d", "joule.temperature2d"],
                              "mechanics": ["mechanics.elasticity2d", "mechanics.thermoelastic2d"],
                              "em.modes2d": ["em.modes2d"], "em.cavity3d": ["em.cavity3d"],
                              "em.driven3d": ["em.driven3d"],
                              "thermal_phase_change2d": ["thermal.phase_change2d"],
                              "species_transport2d": ["species.transport2d"],
                              "participating_radiation2d": ["thermal.participating_radiation2d"],
                              "acoustics_thermoviscous2d": ["acoustics.thermoviscous2d"],
                              "vibroacoustic_exterior3d": ["mechanics.vibroacoustic_exterior3d"],
                              "em.eddy_current_axisymmetric": ["em.eddy_current_axisymmetric"],
                              "em.tm0_axisymmetric": ["em.tm0_axisymmetric"],
                              "flow2d": ["flow.navier_stokes2d", "flow.stokes2d"],
                              "em.electrostatics2d": ["em.electrostatics2d"],
                              "em.magnetostatics2d": ["em.magnetostatics2d"],
                              "flow3d": ["flow.navier_stokes3d", "flow.stokes3d"],
                              "em.electrostatics3d": ["em.electrostatics3d"],
                              "em_induction_heating3d": ["em.induction_heating3d"],
                              "piezoelectric_dynamic3d": ["piezoelectric.harmonic3d", "piezoelectric.modes3d"],
                              "em_magnetic3d": ["em.eddy_current3d", "em.magnetostatics3d"],
                              "topology3d": ["mechanics.topology3d"],
                              "topology2d": ["mechanics.topology2d"],
                              "cohesive2d": ["mechanics.cohesive2d"],
                              "crack3d": ["mechanics.crack3d"],
                              "em.electrostatic_actuation2d": ["em.electrostatic_actuation2d"],
                              "em.transient_electroquasistatic2d": ["em.transient_electroquasistatic2d"],
                              "em.electroquasistatic2d": ["em.electroquasistatic2d"],
                              "em.transient_electroquasistatic3d": ["em.transient_electroquasistatic3d"],
                              "em.electroquasistatic3d": ["em.electroquasistatic3d"],
                              "thermal_phase_change3d": ["thermal.phase_change3d"],
                              "cohesive3d": ["mechanics.cohesive3d"],
                              "thermal.transient_conjugate2d": ["thermal.transient_conjugate2d"],
                              "homogenization": ["mechanics.homogenization2d", "mechanics.homogenization3d",
                                                 "thermal.homogenization2d", "thermal.homogenization3d"],
                              "mechanics_shell": ["mechanics.plate2d", "mechanics.shell3d"],
                              "em.transient_eddy2d": ["em.transient_eddy2d"],
                              "em.transient_eddy3d": ["em.transient_eddy3d"],
                              "em.moving_conductor3d": ["em.moving_conductor3d"],
                              "em.eddy_current2d": ["em.eddy_current2d"],
                              "em.induction_heating_axisymmetric": ["em.induction_heating_axisymmetric"],
                              "rotating_machine2d": ["em.rotating_machine2d", "em.rotating_machine_static2d"],
                              "electrochemistry2d": ["electrochemistry.secondary2d", "electrochemistry.tertiary2d"],
                              "porous2d": ["flow.darcy2d", "flow.darcy_transient2d",
                                           "mechanics.poroelasticity2d"],
                              "frame3d": ["mechanics.frame3d", "mechanics.frame_buckling3d",
                                          "mechanics.frame_modes3d"],
                              "structural_dynamics3d": ["mechanics.prestressed_modes3d", "mechanics.random_vibration3d",
                                                        "mechanics.response_spectrum3d", "mechanics.rotating_modes3d"],
                              "cyclic_wheel3d": ["mechanics.cyclic_modes3d"], "cyclic_wheel_static3d": ["mechanics.cyclic_elasticity3d"],
                              "prestressed_harmonic3d": ["mechanics.prestressed_harmonic3d"],
                              "thermoelectric3d": ["thermoelectric.steady3d", "thermoelectric.transient3d"],
                              "frame_large_displacement3d": ["mechanics.frame_large_displacement3d"],
                              "shell_large_displacement3d": ["mechanics.shell_large_displacement3d"],
                              "thermal.conjugate2d": ["thermal.conjugate2d"],
                              "thermal.buoyant2d": ["thermal.buoyant2d"],
                              "thermal.low_mach_buoyant2d": ["thermal.low_mach_buoyant2d"],
                              "thermal.transient_buoyant2d": ["thermal.transient_buoyant2d"],
                              "compressible_flow2d": ["flow.compressible2d"],
                              "thermal.state_space3d": ["thermal.state_space3d"],
                              "mechanics.state_space3d": ["mechanics.state_space3d"],
                              "thermal.buoyant3d": ["thermal.buoyant3d"],
                              "thermal.conjugate3d": ["thermal.conjugate3d"],
                              "transient_flow": ["flow.transient_navier_stokes2d", "flow.transient_navier_stokes3d"],
                              "semiconductor2d": ["semiconductor.steady2d"],
                              "mechanics_contact2d": ["mechanics.contact2d"],
                              "mechanics.explicit_dynamics3d": ["mechanics.explicit_dynamics3d"],
                              "phase_field_fracture2d": ["mechanics.phase_field_fracture2d"],
                              "laminate_damage2d": ["mechanics.laminate_damage2d"],
                              "phase_field_fracture3d": ["mechanics.phase_field_fracture3d"],
                              "thin_film2d": ["flow.thin_film2d"],
                              "fsi2d": ["fsi.steady2d", "fsi.transient2d"],
                              "richards2d": ["flow.richards2d"],
                              "mhd_duct2d": ["flow.mhd_duct2d"], "mhd2d": ["flow.mhd2d"],
                              "mhd3d": ["flow.mhd3d"], "mhd_duct_heat2d": ["thermal.mhd_duct2d"],
                              "tracing3d": ["em.charged_particles3d", "em.rays3d", "flow.particles3d"],
                              "elastohydrodynamic_contact": ["mechanics.elastohydrodynamic_contact"],
                              "mechanics_shell_modes": ["mechanics.plate_buckling2d", "mechanics.plate_modes2d",
                                                        "mechanics.shell_buckling3d", "mechanics.shell_modes3d"],
                              "mechanics_nonlinear3d": ["mechanics.contact3d",
                                                        "mechanics.finite_strain_plasticity3d",
                                                        "mechanics.hyperelasticity3d", "mechanics.plasticity3d"],
                              "thermal.steady3d": ["thermal.steady3d"],
                              "thermal.transient3d": ["thermal.transient3d"], "joule3d": ["electric.steady3d", "joule.steady3d",
                                                                                         "joule.transient3d"],
                              "mechanics.thermoelastic3d": ["mechanics.thermoelastic3d"],
                              "mechanics3d": ["mechanics.buckling3d", "mechanics.elasticity3d", "mechanics.harmonic3d",
                                              "mechanics.modes3d", "mechanics.transient3d",
                                              "mechanics.vibroacoustic3d"],
                              "mechanics.transient_thermoelastic3d": ["mechanics.transient_thermoelastic3d"],
                              "moisture3d": ["mechanics.hygrothermal3d", "moisture.transient3d"],
                              "piezoelectric3d": ["piezoelectric.static3d"],
                              "acoustics3d": ["acoustics.modes3d", "acoustics.pressure3d"]}
    patterns = [(e["pattern"], e.get("physics_kind") or "", e["kind"]) for e in table["slots"]]
    assert patterns == sorted(patterns)


def test_every_quantity_slot_names_a_registry_quantity_of_documents_or_materials():
    entries = slots.shared_slots() + [{**e, "physics_kind": toy.NAME} for e in toy.SLOTS]
    slots._validate(entries)
    checked = 0
    for e in entries:
        if e["kind"] in ("quantity", "material_property"):
            q = units.quantity(e["quantity"])
            assert {"document", "material"} & set(q.places), e["pattern"]
            checked += 1
        assert e["kind"] in slots.SLOT_KINDS
    assert checked > 30
    bad = {**slots.shared_slots()[0], "pattern": "physics.*.speed", "kind": "quantity", "quantity": "effective_index"}
    with pytest.raises(ValueError, match="not placed in documents or materials"):
        slots._validate([bad])


@pytest.mark.parametrize("pattern", ["a..b", "a.", "[]", "geometry<round>.x", "mesh.*{x}.y", "a b"])
def test_malformed_patterns_are_refused(pattern):
    with pytest.raises(ValueError):
        slots.compile_pattern(pattern)


def test_patterns_match_keys_items_guards_and_literals():
    table = slots.SlotTable([{"pattern": "physics.*{a|b}.x", "kind": "string"},
                             {"pattern": 'materials.*["n.1"]', "kind": "string"},
                             {"pattern": "geometry<v1>.components.*.features[].points[][]", "kind": "shape"}], None)
    tree = {"physics": {"p": {"type": "a"}, "q": {"type": "c"}}, "geometry": {"version": 1}}
    assert table.match(["physics", "p", "x"], tree)
    assert not table.match(["physics", "q", "x"], tree)
    assert table.match(["materials", "m", "n.1"], tree)
    assert table.match(["geometry", "components", "c", "features", 0, "points", 3, 1], tree)
    assert not table.match(["geometry", "components", "c", "features", "0", "points", 3, 1], tree)
    assert not table.match(["geometry", "components", "c", "features", 0, "points", 3, 1], {"geometry": {}})


def _paths(node, prefix=()):
    """Every path of an authored tree, objects and lists included."""
    yield prefix
    if isinstance(node, dict):
        for k, v in node.items():
            yield from _paths(v, prefix + (k,))
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from _paths(v, prefix + (i,))


def _leaves_consumed(slot, value) -> bool:
    """A leaf slot reads its whole value (a tagged array, {n, k}, a component object, a selector);
    a model object or a reference object has slots of its own."""
    if slot["kind"] == "structural":
        return False
    if "TA" in slot.get("forms", ()) and isinstance(value, dict) and "values" in value and "model" not in value:
        return True                                    # as the resolver: an array before an object with slots
    opens = {"MODEL", "OBJECT"} & set(slot.get("forms", ()))
    return not (opens and isinstance(value, dict) and ("model" in value or "OBJECT" in opens))


def _check_closure(tree, table, label, skip=KIND_PATHS):
    """Every path outside ``skip`` (the kinds' own parts) matches exactly one slot; returns the count."""
    count, consumed = 0, []
    for path in _paths(tree):
        value = tree
        for part in path:
            value = value[part]
        if not path or any(path[:len(k)] == k for k in skip):
            continue
        if any(path[:len(c)] == c for c in consumed):
            continue
        found = table.match(list(path), tree)
        assert len(found) == 1, (label, path, [e["pattern"] for e in found])
        if _leaves_consumed(found[0], value):
            consumed.append(path)
        count += 1
    return count


if (HARNESS / "convert_v02.py").is_file():
    # the installed-package run copies the fixture documents but not the harness code (here the
    # converter), and a skip would fail that run

    def _converter():
        spec = importlib.util.spec_from_file_location("_units_batch_convert_v02_for_slots", HARNESS / "convert_v02.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    _CORPUS = (sorted((ROOT / "examples" / "simcase").glob("*.json")) + sorted((HARNESS / "fixtures" / "v02").glob("*.json"))
               + sorted((HARNESS / "fixtures" / "v03").glob("*.json")))

    @pytest.mark.parametrize("path", _CORPUS, ids=lambda p: f"{p.parent.name}/{p.stem}")
    def test_every_shared_path_of_every_converted_document_matches_one_slot(path):
        """A 0.2 document through the converter, a committed 0.3 document as it is. A kind that reads
        format 0.3 has its physics paths checked too (P2-12)."""
        data = json.loads(path.read_text(encoding="utf-8"))
        if data["openphysics"] == "0.2":
            data, _writer = _converter().convert(data)
        tree = json.loads(json.dumps(data))
        kind = registry.kind_of(tree)
        from simcase import multiphysics
        if kind is multiphysics.KIND:
            # each physics entry is read as its own kind's single-physics view (D2)
            for name, entry in tree["physics"].items():
                entry_kind = registry.kind_of_type(entry["type"])
                view = multiphysics._view_tree(tree, name, entry_kind)
                assert _check_closure(view, slots.table_for(entry_kind), f"{path.stem}.{name}", skip=()) > 10
            return
        if kind.slots is None:
            assert _check_closure(tree, slots.table_for(None), path.stem) > 5
        else:
            assert _check_closure(tree, slots.table_for(kind), path.stem, skip=()) > 10


def test_every_shared_path_of_the_toy_document_matches_one_slot(toy_kind):
    table = slots.table_for(registry.kind_of(toy.document()))
    assert _check_closure(toy.document(), table, "toy") > 10


def _closed(tree, label) -> int:
    tree = json.loads(json.dumps(tree))
    return _check_closure(tree, slots.table_for(registry.kind_of(tree)), label, skip=())


def test_every_path_of_every_built_in_document_matches_one_slot():
    """P2-12 over the built-in documents (``simcase.examples.EXAMPLES``), units batch C11a."""
    from simcase import examples
    assert len(examples.EXAMPLES) >= 20
    for name, data in examples.EXAMPLES.items():
        assert data["openphysics"] == "0.3", name
        assert _closed(data, f"built-in {name}") > 10


def _studio_documents() -> dict:
    """The Studio starters and the output of every JS document builder, as the page writes them
    (dumped by ``studio_document_builders.cjs``); skipped without node."""
    import os
    import shutil
    import subprocess
    import tempfile
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; the cjs suite runs the builders itself")
    with tempfile.TemporaryDirectory() as folder:
        dump = Path(folder) / "builders.json"
        done = subprocess.run([node, "--test", str(ROOT / "tests" / "simcase" / "studio_document_builders.cjs")],
                              capture_output=True, text=True, encoding="utf-8", cwd=ROOT,
                              env={**os.environ, "OPENPHYSICS_STUDIO_BUILDER_DUMP": str(dump),
                                   "OPENPHYSICS_STUDIO_STATIC": str(STATIC)})
        assert done.returncode == 0, done.stdout + done.stderr
        return {label: json.loads(text) for label, text in json.loads(dump.read_text(encoding="utf-8")).items()}


def test_every_path_of_every_studio_starter_and_builder_document_matches_one_slot():
    """P2-12 over the Studio starters and JS builder documents (units batch C11a). The geometry
    lab's new document is geometry only (it has no physics block, geometry_lab.md): its paths are
    checked against the shared slots."""
    docs = _studio_documents()
    assert {"geometry lab starter geometry_v1_soi_strip", "geometry lab starter geometry_v1_imprint_rib",
            "heat default", "optical default core"} <= set(docs)
    for label, data in docs.items():
        if "physics" not in data:
            assert _check_closure(json.loads(json.dumps(data)), slots.table_for(None), label) > 5
        else:
            assert _closed(data, label) > 10


@pytest.mark.parametrize("path, key", [
    (("geometry",), "length_unti"), (("geometry", "domain"), "zmax2"), (("geometry", "shapes", 0), "colour"),
    (("geometry", "background"), "mesh_size"), (("mesh",), "fine"), (("study",), "times"), (("results",), "vtu"),
    (("materials", "steel"), "description"), (("materials", "steel"), "E"), (("physics", "bar"), "wavelenght"),
    ((), "comment")])
def test_a_path_in_no_slot_is_e_key_unknown_at_that_path(toy_kind, path, key):
    data = toy.document(results={"save_fields": True})
    node = data
    for part in path:
        node = node[part]
    node[key] = "1 mm"
    result = resolve_text(json.dumps(data))
    where = ".".join(str(p) for p in path + (key,)).replace(".0.", "[0].")
    assert ("E-KEY-UNKNOWN", where) in [(d.code, d.path) for d in result.diagnostics]
    assert result.document() is None


@pytest.mark.parametrize("old, parent, new, words", [
    ("size", ("mesh",), "element_size", ()), ("min_angle", ("mesh",), "minimum_angle", ()),
    ("mesh_size", ("geometry", "shapes", 0), "element_size", ()),
    ("young_modulus_pa", ("materials", "steel"), "youngs_modulus", ()),
    ("outward_flux_w_m2", ("physics", "bar"), "inward_heat_flux", ("negated",)),
    ("E", ("physics", "bar"), "youngs_modulus", ()), ("time_s", ("study",), "time", ())])
def test_an_unknown_key_says_what_to_write(toy_kind, old, parent, new, words):
    data = toy.document()
    node = data
    for part in parent:
        node = node[part]
    node[old] = 1
    result = resolve_text(json.dumps(data))
    [d] = [d for d in result.diagnostics if d.code == "E-KEY-UNKNOWN"]
    assert new in d.message and all(w in d.message for w in words)
    assert d.fix is None                                 # a renamed key, or a negation, is never a fix


def test_refused_keys_come_first_with_their_own_code(toy_kind):
    result = resolve_text(json.dumps(toy.document(physics__bar__absolute_pressure="2 bar",
                                                  materials={"steel": {"base": "physmat:Si"}})))
    codes = [(d.code, d.path) for d in result.diagnostics]
    assert ("E-ABSOLUTE-AS-LOAD", "physics.bar.absolute_pressure") in codes
    assert ("E-KEY-UNKNOWN", "materials.steel.base") in codes


def test_a_kind_override_changes_only_that_kind(toy_kind):
    doc = Document.from_dict(toy.document(name=toy.DELETE))
    assert doc.si["name"] == "untitled" and doc.si["results"] == {"save_fields": True, "plots": False}
    shared = slots.table_for(None)
    assert "default" not in shared.match(["name"], {})[0]
    assert shared.policy().get("library") is None
    assert slots.table_for(registry.kind_of(toy.document())).policy()["library"] == "any"


def test_required_slots_and_value_forms(toy_kind):
    result = resolve_text(json.dumps(toy.document(geometry__domain={"xmin": 0, "xmax": True, "ymin": "1"})))
    codes = [(d.code, d.path) for d in result.diagnostics]
    assert ("E-VALUE-FORM", "geometry.domain.xmax") in codes
    assert ("E-VALUE-FORM", "geometry.domain.ymin") in codes
    assert ("E-KEY-MISSING", "geometry.domain.ymax") in codes


@functools.lru_cache(maxsize=None)
def _pattern_by_pattern(table, path, below: bool) -> list:
    """The patterns that match one path of keys (list indices as 0, the only thing a pattern does not tell apart)."""
    return [(compiled[:-1] if below else compiled, e)
            for compiled, e in table._by_length.get(len(path) + (1 if below else 0), ())
            if not (below and compiled[-1].kind != "key") and all(s.matches(p) for s, p in zip(compiled, path))]


def _uncached(table, path, tree, below: bool) -> list:
    """match (or children) evaluated pattern by pattern, as before the shape cache, once per distinct path of keys."""
    keys = tuple(0 if isinstance(p, int) else p for p in path)
    return [e for compiled, e in _pattern_by_pattern(table, keys, below) if slots._guards_hold(compiled, path, tree)]


def _listed_paths(node, prefix=()):
    yield list(prefix)
    if isinstance(node, dict):
        for k, v in node.items():
            yield from _listed_paths(v, prefix + (k,))
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from _listed_paths(v, prefix + (i,))


def test_the_shape_cache_gives_the_slots_of_pattern_by_pattern_matching():
    """Every path of every repository document with a geometry (and Studio's): the cached match and
    children are the uncached lists, in order, for the document's kind and for the shared table."""
    skip = {".git", "node_modules", "target", "build", "dist"}
    files = sorted({p for p in ROOT.rglob("*.json") if not skip & set(p.relative_to(ROOT).parts)}
                   | set(STATIC.rglob("*.json")))
    checked = 0
    for path in files:
        try:
            tree = json.loads(path.read_text(encoding="utf-8-sig"))
        except (ValueError, UnicodeDecodeError):
            continue
        if not isinstance(tree, dict) or not ({"geometry", "physics"} & set(tree)):
            continue
        try:
            kind = registry.kind_of(tree)
        except Exception:
            kind = None
        for table in {id(t): t for t in (slots.table_for(None), slots.table_for(kind))}.values():
            for p in _listed_paths(tree):
                assert table.match(p, tree) == _uncached(table, p, tree, False), (path.name, p)
                assert table.children(p, tree) == _uncached(table, p, tree, True), (path.name, p)
                checked += 1
    assert checked > 10_000


@pytest.mark.parametrize("kind", ["heat", "mechanics.prestressed_modes3d"])
def test_a_kind_does_not_list_the_accept_that_every_entry_has(kind):
    """The dot inside a kind's name is not a level of the document."""
    row = {"pattern": f"physics.*{{{kind}}}.accept", "kind": "accept", "physics_kind": "any"}
    with pytest.raises(ValueError, match="a kind does not add its own"):
        slots._validate([row])
