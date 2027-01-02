# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The 3D chain of a multiphysics model in Studio: electric conduction, heat and thermal stress on one 3D component, one
way or with the temperature going back into the conduction through an accepted loop.

``multiphysics_api`` asks this module which documents are a chain Studio runs (``concerns``, ``refusal``), whether
one is too large for the page (``size_refusal`` before anything is solved, ``mesh_refusal`` when the first physics
has built its mesh) and what the reply of a run holds (``payload``, and ``partial_payload`` for a run that was
stopped). The run itself is ``simcase.multiphysics.run``: nothing is solved or interpolated here.

A reply does not carry the volume arrays (122 MB as JSON at 63,000 nodes). It carries the outer surface of the
mesh and, for each field the page draws, the engine's values there as float32 for the drawing, with two ranges in
float64: the one on the surface, which is what a picture of the surface can show, and the one of the whole array
with where each extreme is and whether that place is on the surface. A vector field comes as its stored
components and as their magnitude, which is the norm of each stored row and no result of the engine's own. The
place given for an extreme in a tetrahedron is the mean of its four nodes.
"""

from __future__ import annotations

import base64
import json

import numpy as np

from physmat import units
from simcase import DEFAULT_ELEMENT_COUNT_LIMIT, build_thermal3d_mesh, estimate_mesh3d, examples, multiphysics
from .bodies import USER_FACING
from .thermal_api import json_value

#: the types of the chain: the label and file-name prefix of a new entry, the entry it starts with (boundary names of
#: a component that holds one ``layers`` feature), and the arrays of its result that the page draws
TYPES = {
    "electric.steady3d": {
        "label": "Electric conduction", "prefix": "dc",
        "entry": {"type": "electric.steady3d", "prescribed_electric_potential": {"left": "0.1 V", "right": "0 V"}},
        "fields": ("electric_potential", "current_density", "joule_power_density")},
    "thermal.steady3d": {
        "label": "Heat transfer", "prefix": "heat",
        "entry": {"type": "thermal.steady3d", "prescribed_temperature": {"left": "300 K"}},
        "fields": ("temperature", "heat_flux")},
    "mechanics.thermoelastic3d": {
        "label": "Thermal stress", "prefix": "structure",
        "entry": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                  "supports": {"left": "fixed"}},
        "fields": ("displacement", "von_mises_stress", "stress")},
}
#: the two links of the chain, as ``type.port`` pairs, sent in the capabilities. The page's own coupling suggestion
#: comes from the ports of the types, not from here.
LINKS = (("electric.steady3d.joule_power_density", "thermal.steady3d.heat_source_density"),
         ("thermal.steady3d.temperature", "mechanics.thermoelastic3d.temperature"))
#: the shipped document a new 3D model starts from
TEMPLATE = "multiphysics_joule_thermoelastic_bar3d"
#: the largest chain this page runs, in tetrahedra. Measured on one machine with one BLAS thread (see the page's
#: documentation): the largest size tried whose slowest of three runs took under the 60 s fixed beforehand (50.7 s).
#: There the reply and the saved run were 3.02 MB and the first picture took 0.34 s, under the 4 MiB and 3 s fixed
#: beforehand. The engine's own limit (mesh.element_count_limit) is above it.
LIMIT_TETRAHEDRA = 417_792
#: the largest surface this page draws, in surface triangles. A reply grows with the surface, not with the volume:
#: about 132 bytes for each surface triangle (measured on the bar and on plates one layer thick). 28,000 keeps a
#: reply under the 4 MiB fixed beforehand: a plate of 27,192 surface triangles has a reply of 3.42 MiB. A thin, wide
#: body reaches this bound far below ``LIMIT_TETRAHEDRA``.
LIMIT_SURFACE_TRIANGLES = 28_000
#: what a coupling hands over, read from the two summaries the engine writes: (quantity, sent, received), each a
#: path of keys in the summary of the physics on that side
HANDED_OVER = {
    "joule_power_density": {"kind": "total", "sent": ("balance", "joule_power"), "received": ("generated_heat_rate",)},
    "temperature": {"kind": "range", "sent": ("minimum_temperature", "maximum_temperature"),
                    "received": ("minimum_temperature", "maximum_temperature")},
}
#: the six stored components of a symmetric tensor that are drawn, as (row, column)
TENSOR = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def _types(tree: dict) -> list:
    physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
    return [p.get("type") for p in physics.values() if isinstance(p, dict)]


def _on_3d(tree: dict) -> bool:
    geometry = tree.get("geometry") if isinstance(tree.get("geometry"), dict) else {}
    components = geometry.get("components") if isinstance(geometry.get("components"), dict) else {}
    return any(isinstance(c, dict) and c.get("dimension") == "3d" for c in components.values())


def concerns(tree: dict) -> bool:
    """Whether the document is a multiphysics model on a 3D component with two or more physics, one of them of the
    chain's types: then this module's rules decide whether Studio runs it. Every other document, a model of 2D
    regions with a 3D type added among them, is the 2D rules', with the sentences they had."""
    types = _types(tree)
    return tree.get("openphysics") == multiphysics.ENVELOPE and len(types) >= 2 and _on_3d(tree) and any(
        isinstance(t, str) and t in TYPES for t in types)


#: the type whose conductivity can follow a coupled temperature, and its kind, whose other types take no coupling
ELECTRIC, ELECTRIC_KIND = "electric.steady3d", "joule3d"


def port_condition(kind_name: str, type_name: str, port: dict):
    """What the page is told of a port beside its description: None for a port it always shows; for the temperature
    that goes into an electric conduction, when it shows it (only a conductivity that follows the temperature reads
    it, so a chain of constant conductivities looks as it did); False for that port on the other types of the kind,
    which take no coupling."""
    if port["direction"] != "input" or port["name"] != "temperature" or kind_name != ELECTRIC_KIND:
        return None
    return "conductivity_model" if type_name == ELECTRIC else False


def iterates(tree: dict) -> bool:
    """Whether the document has an accepted loop: its members are then solved again at every iteration."""
    study = tree.get("study") if isinstance(tree.get("study"), dict) else {}
    return isinstance(study.get("loops"), list) and bool(study["loops"])


def loop_tolerances(doc) -> dict:
    """{the sorted members of a loop, joined by commas: its tolerance in K}. The engine reports an iteration before it tests it, and a stop
    must not throw away the iteration that settles. Only the temperature of a chain's loop is relaxed, and the check lets
    a tolerance stand on no other port; the engine reads it as a difference (``multiphysics``)."""
    return {",".join(sorted(loop["physics"])): units.convert(loop["tolerance"]["value"], "temperature_difference").value
            for loop in doc.si["study"].get("loops", [])} if iterates(doc.data) else {}


def refusal(tree: dict) -> str | None:
    """Why Studio does not run this chain model (None when it does): a physics of another type among them, or a structure of
    ten-node tetrahedra. Whether the couplings are right, and everything else, is the engine's check to say."""
    others = sorted({t for t in _types(tree) if isinstance(t, str) and t not in TYPES})
    if not others:
        physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
        second = [name for name, entry in physics.items() if isinstance(entry, dict) and entry.get("element_order") == 2]
        return (f"Studio's multiphysics page draws four-node tetrahedra, and physics.{second[0]}.element_order is 2. Run the "
                "model with simcase run, or remove element_order to run it here.") if second else None
    return ("Studio runs a 3D multiphysics model whose physics are electric.steady3d, thermal.steady3d and "
            f"mechanics.thermoelastic3d; this model also has {', '.join(others)}. Give every physics one of the "
            "three types, or remove the others, to run it here.")


class TooLarge(Exception):
    """A chain whose mesh, once built, is above what this page runs. Its message is written for users."""


def _too_many(count: int, how: str = "", said: str = "") -> str:
    return (f"This model has {how}{count:,} tetrahedra{said}. Studio's multiphysics page runs a 3D chain of up to "
            f"{LIMIT_TETRAHEDRA:,}. Use a larger mesh.element_size, or run it with simcase run.")


def size_refusal(tree: dict) -> str | None:
    """Why the chain is too large for this page, as far as it is known before anything is solved (None when it
    is not). A stack of layers is counted exactly. Another geometry has an estimate only: above the bound it is
    refused here as an estimate, and below it ``mesh_refusal`` counts the mesh the first physics builds. The
    engine's own refusals of the mesh come back in the engine's words, with ``limit_note`` where it applies."""
    try:
        estimate = estimate_mesh3d(tree)
        count, kind = int(estimate.tetrahedra), estimate.count
        if kind == "lower bound" and count <= LIMIT_TETRAHEDRA:
            mesh = build_thermal3d_mesh(tree)                # the footprint is too large for the estimate to count
            count, kind = int(mesh.num_tets), "exact"
    except USER_FACING as exc:
        return refused_words(tree, exc)
    if count <= LIMIT_TETRAHEDRA:
        return None
    if kind == "exact":
        return _too_many(count)
    return _too_many(count, "at least ") if kind == "lower bound" else _too_many(count, "about ", " (an estimate)")


#: the engine's refusals of a mesh for ``mesh.element_count_limit``: of its estimate before meshing, of its count after
LIMIT_CODES = ("E-MESH-ESTIMATE", "E-MESH-COUNT")
LIMIT_PATH = "mesh.element_count_limit"


def _of_limit(diagnostic) -> bool:
    return getattr(diagnostic, "code", None) in LIMIT_CODES and getattr(diagnostic, "path", None) == LIMIT_PATH


def limit_note(tree: dict, diagnostics) -> str:
    """What this page adds to the engine's refusal of a mesh above ``mesh.element_count_limit`` ("" for any other
    refusal). The engine's words are right for ``simcase run``, where a higher limit lets the model through. On
    this page the bound stays ``LIMIT_TETRAHEDRA``: when the limit that refused the mesh (the document's, or the
    engine's default) is above that bound, so is the model, and the note says that raising the limit does not let
    it run here. A document whose own limit is at or below the bound gets the engine's words alone: with a higher
    limit the model may run here."""
    mesh = tree.get("mesh") if isinstance(tree.get("mesh"), dict) else {}
    limit = mesh.get("element_count_limit", DEFAULT_ELEMENT_COUNT_LIMIT)
    if not any(_of_limit(d) for d in diagnostics or ()) or isinstance(limit, bool) or not isinstance(limit, int) \
            or limit <= LIMIT_TETRAHEDRA:
        return ""
    return (f" Studio's multiphysics page runs a 3D chain of up to {LIMIT_TETRAHEDRA:,} tetrahedra whatever "
            "mesh.element_count_limit is: raising it helps simcase run, not a run on this page.")


def noted(words: str, note: str) -> str:
    """The engine's words with this page's note after them, as sentences: the engine's refusals of the limit do
    not all end in a full stop."""
    return words if not note else words + ("" if words.rstrip().endswith((".", "!", "?")) else ".") + note


def refused_words(tree: dict, exc) -> str:
    """The words of a refusal of the engine (one line per error) with ``limit_note`` after the line of the limit."""
    note = limit_note(tree, getattr(exc, "diagnostics", ()))
    lines = str(exc).split("\n")
    if note:
        at = next((i for i, line in enumerate(lines) if line.startswith(LIMIT_PATH + ":")), len(lines) - 1)
        lines[at] = noted(lines[at], note)
    return "\n".join(lines)


def mesh_refusal(mesh) -> str | None:
    """Why the mesh the first physics built is too large for this page (None when it is not): more tetrahedra than
    the bound, where only an estimate was known before, or a surface with more triangles than the page draws."""
    if int(mesh.num_tets) > LIMIT_TETRAHEDRA:
        return _too_many(int(mesh.num_tets))
    triangles = int(np.asarray(mesh.outward_boundary_faces()).reshape(-1, 3).shape[0])
    if triangles > LIMIT_SURFACE_TRIANGLES:
        return (f"The surface of this model's mesh has {triangles:,} triangles. Studio's multiphysics page draws a 3D "
                f"chain of up to {LIMIT_SURFACE_TRIANGLES:,}. Use a larger mesh.element_size, or run it with simcase "
                "run.")
    return None


def loop_mesh_refusal(doc) -> str | None:
    """``mesh_refusal`` of a document with a loop, on the mesh its physics build: no physics is handed over before the
    loop has converged, and a model too large for the page is to be refused before the first iteration."""
    built = build_thermal3d_mesh(doc)                 # the mesh itself, or the mesher's result that holds it
    return mesh_refusal(getattr(built, "mesh", built))


def template() -> bytes:
    """The shipped bar of the chain, as a document to start from."""
    return json.dumps(examples.document(TEMPLATE), indent=2, ensure_ascii=True).encode("ascii")


# -- the reply of a run ---------------------------------------------------------------------------------------

def is_result(results: dict) -> bool:
    """Whether every result is of a mesh of tetrahedra (the chain's), so that the reply is this module's."""
    return bool(results) and all(hasattr(r, "tetrahedra") and hasattr(r, "mesh") for r in results.values())


def _b64(array, kind: str) -> str:
    return base64.b64encode(np.ascontiguousarray(array, dtype=kind).tobytes()).decode("ascii")


class Surface:
    """The outer surface of a mesh of tetrahedra: its nodes, its triangles, and the tetrahedron and the boundary
    name of each triangle."""

    def __init__(self, mesh):
        faces = np.asarray(mesh.outward_boundary_faces(), dtype=np.int64)
        self.nodes, inverse = np.unique(faces, return_inverse=True)
        self.triangles = inverse.reshape(-1, 3)
        tets = np.asarray(mesh.tets, dtype=np.int64)
        count = np.int64(int(np.asarray(mesh.nodes).shape[0]) + 1)

        def key(rows):
            rows = np.sort(rows, axis=1)
            return (rows[:, 0] * count + rows[:, 1]) * count + rows[:, 2]
        every = tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3)
        keys, owner = key(every), np.repeat(np.arange(len(tets)), 4)
        order = np.argsort(keys, kind="stable")
        wanted = key(faces)
        self.owner = owner[order][np.searchsorted(keys[order], wanted)]       # an outer face has one tetrahedron
        self.names = sorted(mesh.tagged_faces)
        named = np.full(len(faces), -1, dtype=np.int64)
        position = {int(k): i for i, k in enumerate(wanted)}
        for index, name in enumerate(self.names):
            for k in key(np.asarray(mesh.tagged_faces[name], dtype=np.int64).reshape(-1, 3)):
                if int(k) in position:
                    named[position[int(k)]] = index
        self.name_of = named
        self.on_surface_node = np.zeros(int(np.asarray(mesh.nodes).shape[0]), dtype=bool)
        self.on_surface_node[self.nodes] = True
        self.on_surface_tet = np.zeros(len(tets), dtype=bool)
        self.on_surface_tet[self.owner] = True


def _mesh(mesh, surface: Surface) -> dict:
    nodes = np.asarray(mesh.nodes, dtype=float)
    return {"dimension": 3, "unit": "m",
            "counts": {"nodes": int(nodes.shape[0]), "tetrahedra": int(mesh.num_tets),
                       "surface_nodes": int(len(surface.nodes)), "surface_triangles": int(len(surface.triangles))},
            "positions": _b64(nodes[surface.nodes], "<f4"),
            "triangles": surface.triangles.tolist(),
            "regions": np.asarray(mesh.regions, dtype=np.int64)[surface.owner].tolist(),
            "region_names": list(mesh.region_names),
            "boundaries": {"names": list(surface.names), "triangle": surface.name_of.tolist()}}


def _extreme(values, index: int, where, on_surface) -> dict:
    return {"value": float(values[index]), "index": int(index), "position": [float(c) for c in where[index]],
            "on_surface": bool(on_surface[index])}


def _field(name: str, component, unit: str, location: str, values, surface: Surface, nodes, centroids) -> dict:
    """One drawn map of ``values`` (one float64 per node or per tetrahedron)."""
    values = np.asarray(values, dtype=float)
    if location == "node":
        shown, where, flag = values[surface.nodes], nodes, surface.on_surface_node
    else:
        shown, where, flag = values[surface.owner], centroids, surface.on_surface_tet
    low, high = int(np.argmin(values)), int(np.argmax(values))
    return {"name": name, "component": component, "unit": unit, "location": location,
            "values": _b64(shown, "<f4"),
            "surface": {"min": float(shown.min()), "max": float(shown.max())},
            "volume": {"min": _extreme(values, low, where, flag), "max": _extreme(values, high, where, flag)}}


def _fields(type_name: str, res, summary: dict, surface: Surface) -> list:
    arrays = res.arrays()
    nodes = np.asarray(arrays["node_coordinates"], dtype=float)
    centroids = nodes[np.asarray(arrays["tetrahedra"], dtype=np.int64)].mean(axis=1)
    out = []
    for name in TYPES[type_name]["fields"]:
        array = np.asarray(arrays[name], dtype=float)
        unit = summary["field_units"][name]
        location = "node" if summary["field_locations"][name] == "nodes" else "element"
        make = lambda component, values: out.append(
            _field(name, component, unit, location, values, surface, nodes, centroids))
        if array.ndim == 1:
            make(None, array)
        elif array.ndim == 2:
            for axis, label in enumerate(summary["field_components"][name]):
                make(label, array[:, axis])
            make("magnitude", np.linalg.norm(array, axis=1))
        else:
            labels = np.asarray(summary["field_components"][name]).reshape(3, 3)
            for row, column in TENSOR:
                make(str(labels[row, column]), array[:, row, column])
    return out


def _physics(type_name: str, res, surface: Surface) -> dict:
    summary = res.summary()
    return {"type": type_name, "summary": json_value(summary), "fields": _fields(type_name, res, summary, surface)}


def _read(summary: dict, path: tuple):
    value = summary
    for key in path:
        value = value[key]
    return json_value(value)


def handed_over(couplings: dict, summaries: dict, evaluated: dict | None = None) -> dict:
    """For each coupling record, what the two physics' summaries say went over it: the total on each side for a
    density, the range on each side for a temperature. Each number is one the engine wrote, with where it stands.
    ``evaluated`` {physics: node temperatures}: what an electric conduction took its conductivity at, which it saves as
    the array ``evaluation_temperature`` and not in its summary; that side then has ``array`` and no keys."""
    out = {}
    for name, record in couplings.items():
        known = HANDED_OVER.get(record.get("quantity"))
        source, (target, _, port) = record["from"].partition(".")[0], record["to"].partition(".")
        if known is None or source not in summaries or target not in summaries:
            continue
        sides, at = {}, (evaluated or {}).get(target) if port == "temperature" else None
        for side, physics in (("sent", source), ("received", target)):
            if side == "received" and at is not None:
                sides[side] = {"physics": physics, "summary_keys": [], "array": "evaluation_temperature",
                               "values": [{"value": float(v), "unit": "K"} for v in (np.min(at), np.max(at))]}
                continue
            paths = known[side] if known["kind"] == "range" else (known[side],)
            paths = [(p,) if isinstance(p, str) else tuple(p) for p in paths]
            sides[side] = {"physics": physics, "summary_keys": [".".join(p) for p in paths],
                           "values": [_read(summaries[physics], p) for p in paths]}
        out[name] = {"kind": known["kind"], **sides}
    return out


def payload(result) -> dict:
    """The reply of a whole chain run: the engine's top summary, the surface, and each physics' summary and maps."""
    summary = result.summary()
    types = {name: result.doc.si["physics"][name]["type"] for name in result.results}
    first = next(iter(result.results.values()))
    surface = Surface(first.mesh)
    summaries = {name: res.summary() for name, res in result.results.items()}
    evaluated = {name: res.evaluation_temperature for name, res in result.results.items()
                 if getattr(res, "evaluation_temperature", None) is not None}
    return {"result": summary["result"], "name": summary["name"], "solve_order": summary["solve_order"],
            "couplings": summary["couplings"], "loops": summary["loops"], "timing": summary["timing"],
            "diagnostics": summary["diagnostics"], "mesh": _mesh(first.mesh, surface),
            "handed_over": handed_over(summary["couplings"], summaries, evaluated),
            "physics": {name: _physics(types[name], res, surface) for name, res in result.results.items()}}


def settled_loops(doc, kept: dict, events: list) -> list:
    """The records of the loops that had converged when a run was stopped, as the engine writes them in a whole run: from
    the events of the run and the loops of the document."""
    out = []
    for loop in doc.si["study"].get("loops", []):
        mine = [e for e in events if isinstance(e.get("physics"), list) and sorted(e["physics"]) == sorted(loop["physics"])]
        ended = next((e for e in mine if e["event"] == "loop_finished"), None)
        if ended is not None and all(name in kept for name in loop["physics"]):
            out.append({"physics": list(ended["physics"]), "method": loop["method"], "tolerance": dict(loop["tolerance"]),
                        "relaxation": float(loop["relaxation"]), "iterations": ended["iterations"], "converged": True,
                        "residuals": [{"value": e["residual"], "unit": e["unit"]} for e in mine
                                      if e["event"] == "loop_iteration"]})
    return out


def partial_payload(doc, kept: dict, order: list, seconds: dict, events: list = ()) -> dict:
    """What a stopped run leaves: the physics solved before the stop, each as in a whole run, and the loops that had
    converged. The coupling records belong to a whole run and are not here."""
    types = {name: doc.si["physics"][name]["type"] for name in kept}
    first = next(iter(kept.values()))
    surface = Surface(first.mesh)
    names = [name for group in order for name in group]
    found = []
    for res in kept.values():
        for item in res.summary().get("diagnostics", []):
            if item not in found:
                found.append(item)
    return {"result": multiphysics.RESULT_FORMAT, "name": doc.si.get("name"), "solve_order": order, "couplings": {},
            "loops": settled_loops(doc, kept, list(events)),
            "timing": {"physics": {name: {"value": seconds[name], "unit": "s"} for name in kept if name in seconds}},
            "diagnostics": json_value(found), "mesh": _mesh(first.mesh, surface), "handed_over": {},
            "stopped": {"solved": list(kept), "not_solved": [name for name in names if name not in kept]},
            "physics": {name: _physics(types[name], res, surface) for name, res in kept.items()}}


def stopped_words(solved: list, not_solved: list) -> str:
    return (f"Run stopped after {solved[-1]}. What was solved before the stop is kept ({', '.join(solved)}); "
            f"{', '.join(not_solved)} {'was' if len(not_solved) == 1 else 'were'} not solved, and this run is not "
            "complete.")
