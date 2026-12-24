# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closure checks of the units and naming batch over everything that ships (units batch C11a).

- No document that ships or that a tool or benchmark writes is format 0.2: no
  ``"openphysics": "0.2"``, no ``units`` block and no ``_k``/``_m``-suffixed document key in the
  examples (JSON files and Python document literals), the built-in documents, the Studio
  starters, the format 0.3 fixtures, or any JSON file or document literal (a dict with an
  ``"openphysics"`` key) under ``tools/`` and ``benchmarks/``. The frozen
  ``tools/units_batch/fixtures/v02/`` documents are the P2-1 baseline's inputs and stay. Names a
  document chooses (materials, physics entries, components, parameters, selections) are not
  keys of the format and are not checked for suffixes.
- P2-11 over every shipped example, solved by ``python -m simcase run`` in a process of its own (the examples test
  leaves the solve to this one): it ends with exit code 0 and saves something; no key or array name of ``summary.json``, ``fields.npz``
  or the VTU exports ends in a unit token; no ``*_unit`` key; every ``field_units`` entry
  names a registry quantity and holds its canonical unit; every other array is on the closed
  structural list; axisymmetric and em results carry no ``_per_depth`` name; the supported
  layouts hold new identifiers only; every quantity a summary echoes as a value object has
  ``result`` in its registry places.

P2-12 over everything (examples, fixtures, built-ins, Studio starters and JS builder documents)
is in ``test_slots.py``; the geometry adapters' parts are checked here, with (a).
"""

from __future__ import annotations

import ast
import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest
import simcase
from example_documents import OTHERS, UNITS, Commands, solved_by
from physmat import units

ROOT = Path(__file__).resolve().parents[2]
FROZEN_V02 = ROOT / "tools" / "units_batch" / "fixtures" / "v02"
#: the Studio files of the imported simcase package (the installed wheel in the installed-package run)
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
SUFFIXED = re.compile(r"_(k|m)$")
#: containers whose keys are names a document chooses, not keys of the format
NAMED = {"materials", "physics", "components", "parameters", "selections"}


def _documents_in(value):
    if isinstance(value, dict):
        if "openphysics" in value:
            yield value
        for item in value.values():
            yield from _documents_in(item)
    elif isinstance(value, list):
        for item in value:
            yield from _documents_in(item)


def _format_keys(value, named=False):
    """The keys of the format in a document (a chosen name is skipped, its value is not)."""
    if isinstance(value, dict):
        for key, item in value.items():
            if not named:
                yield key
            yield from _format_keys(item, named=key in NAMED and not named)
    elif isinstance(value, list):
        for item in value:
            yield from _format_keys(item)


def _problems(doc) -> list:
    out = []
    if str(doc.get("openphysics")) == "0.2" and not isinstance(doc.get("openphysics"), bool):
        out.append('"openphysics": "0.2"')
    if "units" in doc:
        out.append("a units block")
    suffixed = sorted({k for k in _format_keys(doc) if isinstance(k, str) and SUFFIXED.search(k)})
    if suffixed:
        out.append(f"suffixed keys {suffixed}")
    return out


def _python_literals(path: Path):
    """``(line, document)`` of every dict literal with an ``"openphysics"`` key in a Python file;
    a dict that is not wholly literal gives its literal keys and its format value."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Dict)
                and any(isinstance(k, ast.Constant) and k.value == "openphysics" for k in node.keys)):
            continue
        try:
            yield node.lineno, ast.literal_eval(node)
        except ValueError:
            partial = {}
            for key, value in zip(node.keys, node.values):
                if isinstance(key, ast.Constant) and isinstance(key.value, str):
                    try:
                        partial[key.value] = ast.literal_eval(value)
                    except ValueError:
                        partial[key.value] = None
            yield node.lineno, partial


def _studio_starters() -> dict:
    """The geometry lab's starters: the JSON literals of ``geometry-lab-starters.mjs``."""
    text = (STATIC / "geometry-lab-starters.mjs").read_text(encoding="utf-8")
    found = dict(re.findall(r"^\s*(\w+):(\{.*\}),?$", text, re.M))
    return {name: json.loads(literal) for name, literal in found.items()}


def test_no_shipped_or_tool_document_is_format_0_2():
    from simcase import examples
    checked, found = 0, []

    def check(label, doc):
        nonlocal checked
        checked += 1
        found.extend((label, p) for p in _problems(doc))
    for name, data in examples.EXAMPLES.items():
        check(f"built-in {name}", data)
    starters = _studio_starters()
    assert set(starters) == {"geometry_v1_soi_strip", "geometry_v1_imprint_rib"}
    for name, data in starters.items():
        check(f"Studio starter {name}", data)
    for root in (ROOT / "examples", ROOT / "tools", ROOT / "benchmarks"):
        for path in sorted(root.rglob("*.json")):
            if FROZEN_V02 in path.parents:
                continue
            data = json.loads(path.read_text(encoding="utf-8"))
            for doc in _documents_in(data):
                check(str(path.relative_to(ROOT)), doc)
        for path in sorted(root.rglob("*.py")):
            for line, doc in _python_literals(path):
                check(f"{path.relative_to(ROOT)}:{line}", doc)
    assert found == []
    # pre-registered floor: the 32 example JSON files, the 55 fixtures and the built-ins at least
    assert checked >= 100, checked


def test_the_geometry_adapters_write_format_0_3_parts():
    """sipi.geometry_v1 and meshine.geometry_v1 write format 0.3 parts: with the envelope a user
    adds, no units block and no suffixed key, and every path of the geometry and mesh parts
    matches exactly one slot (P2-12)."""
    pytest.importorskip("sipi")
    import meshine.geometry_v1 as meshine_v1
    import sipi.geometry_v1 as sipi_v1
    from meshine import shapes
    from sipi import templates
    from test_slots import _closed
    outs = {
        "sipi microstrip": sipi_v1.to_geometry_v1(templates.microstrip(width=0.3e-3, substrate_height=0.2e-3,
                                                                       eps_r=4.3, thickness=35e-6)),
        "sipi masked": sipi_v1.to_geometry_v1(templates.with_surface_mask(
            templates.microstrip(width=0.3e-3, substrate_height=0.2e-3, eps_r=4.3, thickness=35e-6),
            thickness=20e-6, eps_r=3.5)),
        "meshine rib": meshine_v1.to_geometry_v1(shapes.rib_waveguide(slab_thickness=0.3, size_core=0.1,
                                                                      size_far=0.6)[0], length_unit="um"),
        "meshine fiber": meshine_v1.to_geometry_v1(shapes.circular_fiber(core_radius=1.0, domain_radius=4.0,
                                                                         size_core=0.2), length_unit="um"),
    }
    for label, out in outs.items():
        assert "units" not in out, label
        parts = {"openphysics": "0.3", **{k: out[k] for k in ("geometry", "mesh", "materials") if k in out}}
        assert _problems(parts) == [], label
        closed = {"openphysics": "0.3", **{k: out[k] for k in ("geometry", "mesh") if k in out}}
        assert _closed(closed, label) > 10, label


def test_the_suffix_check_finds_a_0_2_key_and_skips_chosen_names():
    doc = {"openphysics": "0.3", "materials": {"low_k": {"thermal_conductivity": "1 W/(m K)"}},
           "physics": {"heat_m": {"type": "thermal.steady2d"}}}
    assert _problems(doc) == []
    doc["physics"]["heat_m"]["conductivity_w_mk"] = 1.0
    doc["physics"]["heat_m"]["temperature_k"] = 300.0
    assert _problems(doc) == ["suffixed keys ['temperature_k']"]
    assert _problems({"openphysics": "0.2", "units": {"length": "m"}})[:2] == ['"openphysics": "0.2"', "a units block"]


# ---- P2-11 over every shipped example -------------------------------------------------------------

UNIT_TOKEN = re.compile(r"_(k|m|s|w|j|jk|pa|deg|m2|um|nm|hz|v|a|w_m2|w_mk|w_m3|w_m2k|j_m3k|s_m|s_per_m|n_m3|"
                        r"per_m|db_cm|db_90deg)$")
#: arrays without a registry quantity: connectivity, ids, region and edge tables, text and JSON
#: blocks; the union of the per-family structural lists, closed
STRUCTURAL = {"triangles", "tetrahedra", "regions", "region_names", "triangle_regions", "tetrahedron_regions",
              "edges", "tet_edges",
              "edge_orientation", "edge_signs", "pec_edge_ids", "wall_names", "prescribed_node_ids",
              "prescribed_components", "electric_prescribed_node_ids", "thermal_prescribed_node_ids", "field_layout",
              "result_format", "metadata_json", "field_representation", "mode_tracking_json", "open_boundary_json",
              "study_parameter", "frame_transform", "cluster_ids", "cluster_offsets", "cluster_completeness",
              "mode_count_policy", "normalization", "search", "electric_field_location",
              "wet_node_ids", "wet_triangles",   # the surface of a solid vibrating in an unbounded fluid
              "cavitated",   # the thin film documents' node flags, 0 or 1
              "contact_node_ids", "contact_pair_index", "contact_active", "contact_state", "contact_paired",
              "contact_normal",   # mechanics.contact3d with friction: the nodal unit normal (a direction, no unit)
              "pairing_status",
              "ports", "element_order",   # em.driven3d's saved fields: the port names in order and the element order
              "member_connectivity", "member_of_element", "section_point_offsets",   # the frame documents' members
              "prestress_prescribed_node_ids", "prestress_prescribed_components",    # the static supports of prestressed modes
              "multiplicity", "nodal_diameters", "nodal_diameter_share",   # mechanics.cyclic_modes3d: counts and a part of one
              "response_node_ids",  # the nodes of mechanics.random_vibration3d's response points
              "critical_point_kind",   # mechanics.frame_large_displacement3d: "limit" or "bifurcation" per point
              "critical_point_after_step",   # mechanics.shell_large_displacement3d: the state before each point
              # the conjugate heat documents' flow sub-mesh: its connectivity and its nodes' indices in the region mesh
              "flow_triangles", "flow_tetrahedra", "flow_edges", "flow_node_to_node", "flow_node_part",
              "semiconductor_nodes",   # semiconductor.steady2d: the mask of the nodes that carry carriers
              # the laminate documents' per-triangle ply, height and mode numbers and the failed plies of ply_discount
              "governing_ply", "governing_height", "failure_mode", "matrix_failed", "fiber_failed",
              "interpolated",   # mechanics.explicit_dynamics3d: the outputs between two steps of the integrator
              # the fluid–structure documents: each side's connectivity and vertices in the whole mesh, the kept instants
              "fluid_triangles", "fluid_edges", "solid_triangles", "solid_edges", "fluid_node_map", "solid_node_map",
              "kept_time_index",
              "hexahedra", "hexahedron_regions",   # the connectivity and regions of a grid of hexahedra
              "electric_on",   # joule.transient3d: 1 on the intervals with the voltage on, else 0
              "humidity_node_ids",   # the moisture documents: the nodes that hold a prescribed humidity
              "seepage_active",   # flow.richards2d: true at an active seepage node
              # laminate damage: step, triangle, ply and mode number of every lost tooth
              "event_step", "event_triangle", "event_ply", "event_mode",
              # the liquid-metal ducts: the wall edges or faces that carry a sheet current
              "wall_edges", "wall_faces",
              "interface_lower_edges", "interface_upper_edges",      # mechanics.cohesive2d: node pairs of its interface
              "humidity_node_ids",                    # moisture.transient3d: the nodes with a prescribed humidity
              "front_node_ids", "front_end_condition",               # mechanics.crack3d: its crack front, by code
              # the tracing documents: the release, the end and the arrival of every particle, as indices
              "release_index", "final_status", "arrival_boundary", "final_tetrahedron", "reflection_count",
              "release_names", "boundary_names", "refraction_count", "facet_normal_count", "path_offsets",
              # em.electrostatic_actuation2d: which points of its curve are stable and how many motions are not; its mode shapes
              # (per unit mass per depth, a scale without a meaning)
              "curve_stable", "curve_unstable_modes", "mode_shape",
              # flow.richards2d: 0 flux, 1 ponded, -1 limited at an atmospheric node
              "atmospheric_state",
              "atmospheric_state",
              "interface_lower_faces", "interface_upper_faces",      # mechanics.cohesive3d: its six-node faces
              "interface_axes",                              # and the unit vectors of its local frames
              # mechanics.plasticity3d: the step of a path of load cases, and a count of integration points per tetrahedron
              "load_step", "apex_points"}
#: summary maps keyed by names the document chooses (materials, regions, terminals)
SUMMARY_NAMED = {"materials", "outward_current_per_depth", "outward_current"}
#: without two that take minutes, with the types and layouts of transient_channel_startup.json and transient_duct_startup3d.json
EXAMPLES = sorted(p for p in (ROOT / "examples" / "simcase").glob("*.json") if solved_by(p.stem) == UNITS)
#: run with ``--strict`` too: its mesh resolves the damage band wherever the crack runs, so it has nothing to accept
STRICT = {"phase_field_edge_crack"}


def _keys(tree, skip=("resolved_inputs", "regions", "defaults_applied", "diagnostics"), named=False):
    """The summary's own keys (a name the document chooses is skipped, its value is not)."""
    if isinstance(tree, dict):
        for key, value in tree.items():
            if not named:
                yield key
            if key not in skip:
                yield from _keys(value, skip, named=key in SUMMARY_NAMED and not named)
    elif isinstance(tree, list):
        for item in tree:
            yield from _keys(item, skip)


def _echoed_quantities(tree, skip=("resolved_inputs", "defaults_applied", "diagnostics", "field_units",
                                   "field_shapes", "regions")):
    """``(key, value object)`` of every summary entry written as ``{"value"|"values"|"re", "unit"}``."""
    if isinstance(tree, dict):
        for key, value in tree.items():
            if key in skip:
                continue
            if isinstance(value, dict) and "unit" in value and {"value", "values", "re"} & set(value):
                yield key, value
            else:
                yield from _echoed_quantities(value, skip)
    elif isinstance(tree, list):
        for item in tree:
            yield from _echoed_quantities(item, skip)


def _vtu_names(folder: Path) -> set:
    names = set()
    for vtu in folder.rglob("*.vtu"):
        names |= set(re.findall(r'<DataArray[^>]*\bName="([^"]+)"', vtu.read_text(encoding="utf-8", errors="replace")))
    return names


@pytest.fixture(scope="module")
def commands():
    python = Commands(sys.path)
    yield python
    python.close()


def saved_example(path, tmp_path, commands):
    """(document, summary, array names, VTU names) of an example's saved files, after a run as shipped."""
    from simcase import export
    data = json.loads(path.read_text(encoding="utf-8"))
    folder = commands.solve(path, tmp_path, *(["--strict"] if path.stem in STRICT else []))
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    arrays = []
    vtu = set()
    if (folder / "fields.npz").exists():
        with np.load(folder / "fields.npz", allow_pickle=False) as archive:
            arrays = list(archive.files)
        target = tmp_path / "vtu"
        target.mkdir()
        for function, name in (("export_fields", "fields.vtu"), ("export_time_series", "series"),
                               ("export_sweep", "sweep")):
            try:
                getattr(export, function)(folder / "fields.npz", target / name)
            except Exception:                            # a layout this export does not take
                continue
        vtu = _vtu_names(target)
    return data, summary, arrays, vtu


def test_p2_11_covers_every_example():
    assert len({p.stem for p in EXAMPLES}) == len(EXAMPLES) >= 30
    others = {p.stem for p in (ROOT / "examples" / "simcase").glob("*.json")} - {p.stem for p in EXAMPLES}
    assert others == set(OTHERS)                                 # the others exist, and their files solve them
    file = OTHERS["published_square_cylinder_shedding"]
    (listed,) = re.findall(r'BY_COMMAND = \{(.+)\}', (ROOT / file).read_text(encoding="utf-8"))
    assert set(re.findall(r'"(\w+)"', listed)) == {stem.removeprefix("published_") for stem, where in OTHERS.items() if where == file}


@pytest.mark.parametrize("name", [p.stem for p in EXAMPLES])
def test_p2_11_result_names_and_units_over_every_example(name, tmp_path, commands):
    # Each case runs its own example, so the parts of a CI run share them out.
    from simcase.export import RETIRED_LAYOUTS, SUPPORTED_LAYOUTS
    data, summary, arrays, vtu = saved_example({p.stem: p for p in EXAMPLES}[name], tmp_path, commands)
    if name in STRICT:
        assert "accept" not in json.dumps(data) and not [d for d in summary["diagnostics"] if d["severity"] == "warning"], name
    names = list(_keys(summary)) + list(arrays)
    assert not [k for k in names if UNIT_TOKEN.search(k)], name
    assert not [k for k in names if k.endswith("_unit") and k != "length_unit"], name
    vtu_quantities = {n.split("_mode_")[0] for n in vtu}
    assert not [n for n in vtu if UNIT_TOKEN.search(n)], (name, sorted(vtu))
    for array, unit in summary.get("field_units", {}).items():
        quantity = units.quantity(array)
        assert unit == quantity.unit, (name, array, unit)
    assert set(arrays) - set(summary.get("field_units", {})) <= STRUCTURAL, (name, sorted(
        set(arrays) - set(summary.get("field_units", {})) - STRUCTURAL))
    types = {p.get("type") for p in data["physics"].values()}
    geometry = data["geometry"]
    axisymmetric = "version" in geometry and any(c.get("dimension") == "axisymmetric"
                                                for c in geometry["components"].values())
    if axisymmetric or types & {"em.modes2d", "em.cavity3d"}:
        assert not [k for k in names + sorted(vtu_quantities) if "_per_depth" in k], name
    if "field_layout" in summary:
        assert summary["field_layout"] not in RETIRED_LAYOUTS, name
    assert not set(RETIRED_LAYOUTS) & set(SUPPORTED_LAYOUTS)
    for key, value in _echoed_quantities(summary):
        try:
            quantity = units.quantity(key)
        except Exception:
            continue                                         # a structural or composite key, checked by its kind
        assert "result" in quantity.places, (name, key)
