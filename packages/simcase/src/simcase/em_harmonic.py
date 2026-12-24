# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What the 2D and axisymmetric time-harmonic field kinds share: phasors, the skin-depth check, region checks.

``em.eddy_current2d`` (``simcase.em_eddy2d``) and ``em.induction_heating_axisymmetric``
(``simcase.em_induction_heating_axisymmetric``) write a current or a flux density as one value (phase 0) or as
``{"amplitude": .., "phase": ..}``. The amplitude is the **peak**, not the rms, and the value in time is
``amplitude cos(2 pi f t + phase)``: the phasor ``amplitude exp(-i phase)`` of the public ``exp(-i omega t)`` convention.
"""

from __future__ import annotations

import cmath
import math

import numpy as np

from . import em_axisymmetric as common

#: said beside the temperatures of the induction heating kinds
COUPLING = ("one way: the temperature does not change the electrical conductivity or any other property, and nothing melts; "
            "check the maximum temperature against the melting points")
PHASE = ("peak phasors, not rms, in the public exp(-i omega t) convention: a quantity X is Re(X exp(-i omega t)) in time; "
         "amplitude and phase of an input mean amplitude cos(2 pi f t + phase)")


# ----------------------------------------------------------------------------- phasors

def phasor_slots(pattern, quantity, **extra):
    """The slots of a phasor input: one value, or an object with ``amplitude`` and ``phase``."""
    return [{"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", "OBJECT"], **extra},
            {"pattern": f"{pattern}.amplitude", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"],
             "required": True},
            {"pattern": f"{pattern}.phase", "kind": "quantity", "quantity": "phase_shift", "forms": ["QS", "AV"]}]


def phasor(spec) -> complex:
    """The peak phasor under exp(-i omega t) of an SI phasor input; exactly real at phase 0."""
    if not isinstance(spec, dict):
        return complex(float(spec), 0.0)
    amplitude, phase = float(spec["amplitude"]), float(spec.get("phase", 0.0))
    return complex(amplitude, 0.0) if phase == 0 else cmath.rect(amplitude, -phase)


def check_phasor(spec, where):
    """An amplitude object holds a nonnegative amplitude (a sign is a phase of 180 deg)."""
    if isinstance(spec, dict) and float(spec["amplitude"]) < 0:
        common.refuse(f"{where}.amplitude: a peak amplitude is not negative; write a phase of 180 deg",
                      f"{where}.amplitude", "E-DOMAIN")


def shown_phasor(doc, spec, where):
    if not isinstance(spec, dict):
        return f"{common.shown(doc, where)} peak"
    text = f"{common.shown(doc, f'{where}.amplitude')} peak"
    return text + (f" at {common.shown(doc, f'{where}.phase')}" if "phase" in spec else "")


# ----------------------------------------------------------------------------- materials

def region_materials(h):
    """``{region: material}`` of the regions a component meshes, ``background`` included; a feature that later ones cover
    entirely is not one."""
    out = {"background": h.background.get("material")}
    out.update({r["name"]: r["material"] for r in h.regions()})
    left = {c.region for c in h.complex().cells if not c.void}
    return {r: m for r, m in out.items() if m is not None and r in left}


def check_field_materials(doc, h, type_name):
    """A real positive relative_permeability and a nonnegative electrical_conductivity in every material used."""
    materials = doc.si.get("materials") or {}
    for mname in dict.fromkeys(region_materials(h).values()):
        if mname == common.VACUUM:
            continue
        at = f"materials.{mname}"
        if common.authored_is_complex(doc, mname, "relative_permeability"):
            common.refuse(f"{at}.relative_permeability: {type_name} takes a real relative_permeability; write one number",
                          f"{at}.relative_permeability", "E-VALUE-FORM")
        if not float(np.real(materials[mname].get("relative_permeability", 1))) > 0:
            common.refuse(f"{at}.relative_permeability: must be > 0", f"{at}.relative_permeability", "E-DOMAIN")
        sigma = materials[mname].get("electrical_conductivity", 0.0)
        if isinstance(sigma, dict):
            common.refuse(f"{at}.electrical_conductivity: {type_name} takes a constant electrical_conductivity; a "
                          "temperature table or model is not taken", f"{at}.electrical_conductivity")
        if not float(sigma) >= 0:
            common.refuse(f"{at}.electrical_conductivity: must not be negative", f"{at}.electrical_conductivity",
                          "E-DOMAIN")


def field_tables(doc, region_materials_):
    """The engine's ``electrical_conductivity`` and ``relative_permeability`` tables of the meshed regions."""
    return {"electrical_conductivity": {r: float(v) for r, v in common.region_table(
                doc, region_materials_, "electrical_conductivity", 0.0).items()},
            "relative_permeability": {r: float(np.real(v)) for r, v in common.region_table(
                doc, region_materials_, "relative_permeability", 1.0).items()}}


def check_walls(p, key, path, h):
    """The names of ``{boundary: 0 Wb/m}`` flux walls; any other value is refused."""
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for bname, value in (p.get(key) or {}).items():
        at = f"{path}.{key}.{bname}"
        common.check_boundary_name(bname, at, allowed, axis, what=key, interior=interior)
        if float(value) != 0.0:
            common.refuse(f"{at}: a wall holds 0 Wb/m; for a field from outside give applied_magnetic_flux_density", at,
                          "E-DOMAIN")


def check_walls_meshed(p, key, path, mesh):
    for tag in p.get(key) or {}:
        if tag not in mesh.boundary_edges:
            at = f"{path}.{key}.{tag}"
            common.refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without "
                          "mesh edges)", at, "E-SELECTION-UNKNOWN")


# ----------------------------------------------------------------------------- skin depth

def skin_depth(frequency, conductivity, permeability) -> float:
    """``sqrt(2 / (omega mu sigma))`` in metres; infinite at 0 Hz."""
    from scipy.constants import mu_0
    product = math.pi * frequency * mu_0 * permeability * conductivity
    return 1.0 / math.sqrt(product) if product > 0 else math.inf


def document(doc, type_name, function):
    """A validated copy of ``doc`` (a document or its tree) of ``type_name``: the findings of a solve belong to its result."""
    from .schema import Document
    doc = Document.from_dict(doc) if not isinstance(doc, Document) else doc.copy()
    doc.validate()
    _name, p, path = common.entry(doc)
    if p["type"] != type_name:
        common.refuse(f"{function} takes {type_name} documents, not {p['type']}", f"{path}.type")
    return doc


def skin_depth_table(mesh, tables, frequency) -> dict:
    """``{conducting region: (skin depth (m), surface element size (m), elements per skin depth)}`` at ``frequency``.

    The size is the longest edge of the region's triangles that have an edge on an interface to another
    conductivity, where the current crowds; of all its triangles when none has. Outer sides do not count: they are
    usually symmetry planes."""
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    sigma = np.array([tables["electrical_conductivity"][r] for r in names])[regions]
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(triangles)), 3)
    longest = np.linalg.norm(nodes[edges[:, 0]] - nodes[edges[:, 1]], axis=1).reshape(3, -1).max(axis=0)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    twin = np.flatnonzero(np.all(edges[order[1:]] == edges[order[:-1]], axis=1))
    one, two = owner[order[twin]], owner[order[twin + 1]]
    differs = sigma[one] != sigma[two]
    surface = np.zeros(len(triangles), dtype=bool)
    surface[one[differs]] = surface[two[differs]] = True
    out = {}
    for i, name in enumerate(names):
        value = tables["electrical_conductivity"][name]
        mine = regions == i
        if value <= 0 or not mine.any():
            continue
        chosen = mine & surface if (mine & surface).any() else mine
        size = float(longest[chosen].max())
        depth = skin_depth(frequency, value, tables["relative_permeability"][name])
        out[name] = (depth, size, depth / size)
    return out


def warn(doc, code, path, message):
    """Append a warning found after the solve; ``accept`` of the value at ``path`` acknowledges it."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    found = Diagnostic(code, path, message)
    accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
    reason = (accepts.get(path) or {}).get(code)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def warn_skin_depth(doc, table, frequency):
    """``W-SKIN-DEPTH`` for each region with less than one element per skin depth at its surface."""
    for name, (depth, size, ratio) in table.items():
        if ratio < 1:
            warn(doc, "W-SKIN-DEPTH", "mesh.element_size", (
                f"region {name!r}: the elements at its surface are up to {size:.4g} m long and the skin depth at "
                f"{frequency:.6g} Hz "
                f"is {depth:.4g} m, {ratio:.2g} elements per skin depth; the loss and the resistance are not resolved. Give "
                f"the region an element_size of {depth / 2:.3g} m or less"))


def with_skin_depth_warnings(doc, mesh, tables, frequency):
    """``doc``, or a copy of it with ``W-SKIN-DEPTH`` when a region needs it: a finding of a run belongs to its result only."""
    table = skin_depth_table(mesh, tables, frequency)
    if any(ratio < 1 for _depth, _size, ratio in table.values()):
        doc = doc.copy()
        warn_skin_depth(doc, table, frequency)
    return doc


def skin_summary(table) -> dict:
    """The summary's ``skin_depth`` object: null depths at 0 Hz."""
    from .results_common import value_object as vo
    return {name: {"skin_depth": vo(depth, "skin_depth"), "surface_element_size": vo(size, "element_size"),
                   "elements_per_skin_depth": None if math.isinf(ratio) else float(ratio)}
            for name, (depth, size, ratio) in table.items()}


# ----------------------------------------------------------------------------- saving

def save(result, type_name, outdir):
    """Write ``summary.json``, ``model.json``, ``log.txt`` and ``fields.npz`` into a folder without earlier results."""
    from pathlib import Path
    from . import results_common
    outdir = Path(outdir)
    reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
    existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
    if existing:
        raise FileExistsError(f"{type_name} output already contains result paths: {', '.join(existing)}; choose a "
                              "fresh output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    summary = result.summary()
    (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
    (outdir / "log.txt").write_text("\n".join(result.log) + "\n", encoding="utf-8")
    results_common.write_model_json(result.doc, outdir / "model.json")
    if result.doc.si["results"]["save_fields"]:
        np.savez_compressed(outdir / "fields.npz", **result.arrays(), result_format=np.array(result.result_format),
                            field_layout=np.array(result.field_layout), metadata_json=results_common.metadata_json(summary))
    return outdir
