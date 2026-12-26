# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.tm0_axisymmetric``: scattering parameters of a body of revolution with coaxial and radial ports.

A format 0.3 document with one version 1 ``axisymmetric`` component meshed by ``mesh.element_size``
(``simcase.em_axisymmetric``) names its ports (an ordered list of boundary names), an optional
``open_boundary`` (an arc of a sphere centred on the axis, outside which space is homogeneous), optional
``magnetic_walls`` (n x H = 0), optional ``reference_impedance`` per coaxial port, and one frequency or a
tagged array of them. It is solved with ``galerkin.axisymmetric_tm0.solve_axisymmetric_tm0`` under
exp(-i omega t): S[f, i, j] = b_i / a_j, the input impedance, the port characteristic impedance and
propagation constant, the incident, radiated and Joule powers and, when fields are saved, H_phi and
(E_r, E_z) at the triangle centroids for each driven port.

Perfect conductors are holes: void features (``material: null``) and a void background. Every exterior
boundary that is not a port, the open boundary, a magnetic wall or the symmetry axis is a conducting wall
(tangential E = 0). Materials give ``relative_permittivity`` and ``relative_permeability`` (a number or
``{re, im}`` with Re > 0 and Im >= 0 under exp(-i omega t); default 1) and ``electrical_conductivity``
(default 0 S/m, added to the permittivity as i sigma / omega).

Refused before meshing, by name: no port, a name listed twice or under two conditions, the symmetry axis
or an interface selection as a boundary, a name the component does not have, a gain material, a
frequency of 0, a reference impedance for a name that is not a port. The solver's own checks (a port that
is not a straight segment z = const or r = R, a frequency at or above a port's first higher mode, an open
boundary that is not a sphere centred on the axis, ...) are refused after meshing (``E-CONTRACT``) at
the physics entry, in the solver's words, which name the document's own boundary names.
"""

from __future__ import annotations

import csv
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

#: the sum over the ports of the solver's ``higher_mode_error`` above which a port is too near (W-PORT-NEAR)
HIGHER_MODE_LIMIT = 0.03
TYPE = "em.tm0_axisymmetric"
RESULT_FORMAT = "simcase-em-tm0-axisymmetric-result/1"
#: scattering.json and scattering.csv (``write_scattering``)
S_LAYOUT = "em-tm0-axisymmetric-s-v1"
#: the field arrays of fields.npz when fields are saved: (F, P, M) at the triangle centroids
FIELD_LAYOUT = "em-tm0-axisymmetric-centroid-v1"
_CSV_HEADER = ("frequency_hz", "port_out", "port_in", "magnitude", "phase_degrees", "re", "im")
_GAIN = "the TM0 solver is passive: give Im {key} >= 0 (loss) under exp(-i omega t)"


def tm0_slots():
    """The physics slots of em.tm0_axisymmetric (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV", "TA"],
            "required": True},
           {"pattern": f"{p}.ports", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.ports[]", "kind": "string"},
           {"pattern": f"{p}.open_boundary", "kind": "string"},
           {"pattern": f"{p}.magnetic_walls", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.magnetic_walls[]", "kind": "string"},
           {"pattern": f"{p}.reference_impedance", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.reference_impedance.*", "kind": "quantity", "quantity": "reference_impedance",
            "forms": ["QS", "AV"]}]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permittivity", "relative_permeability", "electrical_conductivity"]}},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: vacuum permittivity (relative_permittivity 1)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"}]
    return tuple(out + common.common_slots(TYPE, True))


def validate(doc) -> None:
    h, _names = common.validate_component(doc, TYPE, void_background=True)
    name, p, path = common.entry(doc)
    for mname, record in (doc.si.get("materials") or {}).items():
        for key in ("relative_permittivity", "relative_permeability"):
            if key not in record:
                continue
            value = complex(record[key])
            at = f"materials.{mname}.{key}"
            braced = common.authored_is_complex(doc, mname, key)
            if value.imag < 0:
                common.refuse(f"{at}: " + _GAIN.format(key=key), at + (".im" if braced else ""), "E-DOMAIN")
            if not value.real > 0:
                common.refuse(f"{at}: the TM0 solver takes a real part > 0 (got {value.real:g})",
                              at + (".re" if braced else ""), "E-DOMAIN")
    if any(f <= 0 for f in common.frequencies(p)):
        common.refuse(f"{path}.frequency: {TYPE} solves at frequencies > 0 Hz (the static limit is another "
                      "physics)", f"{path}.frequency", "E-DOMAIN")
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    from ._csv_names import check
    for i, port in enumerate(p.get("ports") or []):
        check(port, f"{path}.ports[{i}]")
    ports = common.check_boundary_list(p, "ports", path, allowed, axis, what="a port", interior=interior)
    if not ports:
        common.refuse(f"{path}.ports: name at least one port (a boundary name)", f"{path}.ports", "E-KEY-MISSING")
    walls = common.check_boundary_list(p, "magnetic_walls", path, allowed, axis, what="a magnetic wall",
                                       interior=interior)
    groups = {"ports": ports, "magnetic_walls": walls}
    if "open_boundary" in p:
        common.check_boundary_name(p["open_boundary"], f"{path}.open_boundary", allowed, axis,
                                   what="the open boundary", interior=interior)
        groups["open_boundary"] = [p["open_boundary"]]
    common.disjoint(groups, path)
    for port in (p.get("reference_impedance") or {}):
        at = f"{path}.reference_impedance.{port}"
        if port not in ports:
            common.refuse(f"{at}: {port!r} is not one of the ports {ports}", at, "E-SELECTION-UNKNOWN")
        if not complex(p["reference_impedance"][port]).imag == 0:
            common.refuse(f"{at}: a reference impedance is a real resistance > 0 here", at, "E-DOMAIN")


def _value(v):
    """A material value as the solver takes it: a float when real, a complex otherwise."""
    z = complex(v)
    return z.real if z.imag == 0 else z


def solver_call(doc, mesh, region_materials):
    """The keyword arguments of ``solve_axisymmetric_tm0`` of a validated document on its mesh (nothing is
    solved): every value in SI under exp(-i omega t), per region of the mesh."""
    _name, p, _path = common.entry(doc)
    f = common.frequencies(p)

    def table(key, default):
        return {r: _value(v) for r, v in common.region_table(doc, region_materials, key, default).items()}
    sigma = {r: float(np.real(v)) for r, v in
             common.region_table(doc, region_materials, "electrical_conductivity", 0.0).items()}
    references = {port: float(np.real(v)) for port, v in (p.get("reference_impedance") or {}).items()}
    return {"frequency": f[0] if not isinstance(p["frequency"], list) else np.array(f),
            "ports": tuple(p["ports"]),
            "relative_permittivity": table("relative_permittivity", 1.0),
            "relative_permeability": table("relative_permeability", 1.0),
            "electrical_conductivity": sigma if any(sigma.values()) else None,
            "open_boundary": p.get("open_boundary"),
            "magnetic_walls": list(p.get("magnetic_walls") or []) or None,
            "reference_impedance": references or None}


def _refuse_missing_edges(doc, mesh):
    _name, p, path = common.entry(doc)
    named = [(f"{path}.ports[{i}]", n) for i, n in enumerate(p["ports"])]
    named += [(f"{path}.magnetic_walls[{i}]", n) for i, n in enumerate(p.get("magnetic_walls") or [])]
    if "open_boundary" in p:
        named.append((f"{path}.open_boundary", p["open_boundary"]))
    for at, name in named:
        if name not in mesh.boundary_edges:
            common.refuse(f"{at}: no mesh edge lies on {name!r} (a side that borders a void only, or a selection "
                          "without mesh edges)", at, "E-SELECTION-UNKNOWN")


def warn_near_ports(doc, solved) -> None:
    """``W-PORT-NEAR`` when the solver's ``higher_mode_error`` adds up over the ports to more than ``HIGHER_MODE_LIMIT``, with
    the length to add at each port at the worst frequency."""
    from physmat.units import Diagnostic
    from .diagnostics import report_late
    total = np.sum(solved.higher_mode_error, axis=1).max(axis=1)                        # of each frequency
    at = int(np.argmax(total))
    if not total[at] > HIGHER_MODE_LIMIT:
        return
    share, near = 0.5 * HIGHER_MODE_LIMIT / len(solved.ports), []
    for name, worst, decay in zip(solved.ports, solved.higher_mode_error[at].max(axis=1), solved.higher_mode_attenuation_constant[at]):
        if worst > share:
            near.append(f"{name!r} by {np.log(worst / share) / (2.0 * decay):.2g} m")
    report_late(doc, Diagnostic("W-PORT-NEAR", f"{common.entry(doc)[2]}.ports", (
        "a port is too near a discontinuity: modes above TEM reach it, and it is a magnetic wall to them, so the scattering "
        f"parameters at {solved.frequency[at]:.6g} Hz may be off by about {min(total[at], 1.0):.2g} however fine the mesh is. "
        f"Lengthen the uniform line at {' and '.join(near)} or more, and compare (the phase reference moves with the port)")))


#: ``scattering_error`` above which the mesh is reported (W-WAVELENGTH-MESH): chosen on 200 documents, of which 26 were off by
#: more than 0.05
SCATTERING_ERROR_LIMIT = 0.035
#: the smallest part of the present size that the warning gives to try at once
LARGEST_REFINEMENT = 0.25


def scattering_error(solved, relative_permittivity, relative_permeability, electrical_conductivity=None) -> np.ndarray:
    """An estimate of the mesh error of S, (F, P, P): the magnitude of ``scattering_error_parts`` over all regions."""
    return np.abs(scattering_error_parts(solved, relative_permittivity, relative_permeability,
                                         electrical_conductivity).sum(axis=-1))


def scattering_error_parts(solved, relative_permittivity, relative_permeability, electrical_conductivity=None) -> np.ndarray:
    """The part of each region, (F, P, P, R) and complex, from the fields; the material values are {region: value}.

    S is a quadratic functional of the field, so its error is that functional of the field's error e:
    |omega / 4 int (mu e_H,q e_H,d + eps e_E,q . e_E,d) dV| for unit incidence of 1 W, without a conjugate. e is taken as the
    difference between the field of a triangle and its averages at the nodes, over the triangles of the same region."""
    from scipy.constants import epsilon_0, mu_0
    mesh = solved.mesh
    triangles, regions, names = np.asarray(mesh.triangles), np.asarray(mesh.regions), list(mesh.region_names)
    corner = np.asarray(mesh.nodes, dtype=float)[triangles]
    one, two = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    area = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0]) / 2.0
    volume = 2.0 * np.pi * corner[:, :, 0].mean(axis=1) * area
    # a node of each region that meets there: averages do not cross an interface, where E jumps
    pairs, node = np.unique(np.column_stack([np.repeat(regions, 3), triangles.ravel()]), axis=0, return_inverse=True)
    node = node.reshape(-1, 3)
    weight = np.bincount(node.ravel(), np.repeat(area, 3), len(pairs))
    eps = np.array([complex(relative_permittivity[n]) for n in names])[regions]
    mu = np.array([complex(relative_permeability[n]) for n in names])[regions]
    sigma = np.array([float((electrical_conductivity or {}).get(n, 0.0)) for n in names])[regions]
    ports = len(solved.ports)
    out = np.zeros((len(solved.frequency), ports, ports, len(names)), dtype=complex)
    for f, frequency in enumerate(solved.frequency):
        omega = 2.0 * np.pi * frequency
        constant = np.column_stack([mu_0 * mu, *[epsilon_0 * eps + 1j * sigma / omega] * 2])
        errors = []
        for q in range(ports):
            field = np.column_stack([solved.magnetic_field[f, q], solved.electric_field[f, q]])
            error = np.empty((len(triangles), 3, 3), dtype=complex)
            for a in range(3):
                load = np.repeat(area * field[:, a], 3)
                mean = (np.bincount(node.ravel(), load.real, len(pairs))
                        + 1j * np.bincount(node.ravel(), load.imag, len(pairs))) / weight
                error[:, :, a] = mean[node] - field[:, a][:, None]
            errors.append(error)
        for q in range(ports):
            for d in range(ports):
                # int of a product of two linear functions over a triangle, from the corners
                product = (np.sum(errors[q] * errors[d], axis=1) + errors[q].sum(axis=1) * errors[d].sum(axis=1)) / 12.0
                part = np.sum(constant * product, axis=1) * volume
                out[f, q, d] = omega / 4.0 * (np.bincount(regions, part.real, len(names))
                                              + 1j * np.bincount(regions, part.imag, len(names)))
        out[f] /= np.sqrt(np.outer(solved.incident_power[f], solved.incident_power[f]))[:, :, None]
    return out


def warn_mesh(doc, solved, kwargs) -> None:
    """``W-WAVELENGTH-MESH`` at ``mesh.element_size`` when ``scattering_error`` is above ``SCATTERING_ERROR_LIMIT``."""
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    parts = scattering_error_parts(solved, kwargs["relative_permittivity"], kwargs["relative_permeability"],
                                   kwargs["electrical_conductivity"])
    errors = np.abs(parts.sum(axis=-1))
    at = np.unravel_index(int(np.argmax(errors)), errors.shape)
    error = float(errors[at])
    if not error > SCATTERING_ERROR_LIMIT:
        return
    mesh, worst = solved.mesh, int(np.argmax(np.abs(parts[at])))
    corner = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)[np.asarray(mesh.regions) == worst]]
    one, two = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    edges = np.linalg.norm(corner - np.roll(corner, 1, axis=1), axis=2).mean(axis=1)
    length = float(np.average(edges, weights=np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0])))
    size = float(doc.si["mesh"]["element_size"])
    controlled = bool(doc.si["mesh"].get("controls")) and length > 1.5 * size    # the element_size does not set this region
    # the error falls as h^(4/3) at a right-angled edge; far outside that range the estimate says little of the size
    ratio = max((0.6 * SCATTERING_ERROR_LIMIT / error) ** 0.75, LARGEST_REFINEMENT)
    report_late(doc, Diagnostic("W-WAVELENGTH-MESH", "mesh.element_size", (
        f"the mesh is coarse for the field: the scattering parameters at {solved.frequency[at[0]]:.6g} Hz may be off by about "
        f"{min(error, 1.0):.2g}. The largest part comes from region {list(mesh.region_names)[worst]!r}, whose elements are "
        f"{length:.2g} m long. The element_size is {size:.3g} m; try "
        + (f"{ratio * length:.2g} m or less in the mesh.controls entry of that region" if controlled else f"{ratio * size:.2g} m or less")
        + (", a first step," if ratio == LARGEST_REFINEMENT else ",") + " and compare")))


def run(doc, verbose=True):
    from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
    doc.validate()
    _name, _p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_missing_edges(doc, mesh)
    kwargs = solver_call(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        solved = solve_axisymmetric_tm0(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    warn_near_ports(doc, solved)
    warn_mesh(doc, solved, kwargs)
    result = TM0AxisymmetricRunResult(doc, mesh, region_materials, kwargs, solved,
                                      {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


@dataclass
class TM0AxisymmetricRunResult:
    """An em.tm0_axisymmetric result in SI under exp(-i omega t).

    ``solved`` is galerkin's ``AxisymmetricTM0Result`` for the document's ports, in order: frequency (F,)
    in Hz; scattering_parameter (F, P, P), S[f, i, j] = b_i / a_j for a unit incident wave at port j, the
    others matched; input_impedance and characteristic_impedance (F, P) in Ohm; propagation_constant
    (F, P) in 1/m; incident_power, radiated_power and joule_power (F, P) in W; magnetic_field (F, P, M)
    H_phi in A/m and electric_field (F, P, M, 2) (E_r, E_z) in V/m at the triangle centroids.
    """
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    timings: dict
    log: list

    @property
    def ports(self) -> list:
        return list(self.solved.ports)

    def __getattr__(self, name):
        # the solver's quantity fields, read through: scattering_parameter, input_impedance, ...
        if name in ("frequency", "scattering_parameter", "input_impedance", "characteristic_impedance",
                    "propagation_constant", "incident_power", "radiated_power", "joule_power", "magnetic_field",
                    "electric_field"):
            return np.asarray(getattr(self.__dict__["solved"], name))
        raise AttributeError(name)

    @property
    def fields_saved(self) -> bool:
        return bool(self.doc.si["results"].get("save_fields"))

    def result_lines(self) -> list:
        lines = [f"ports {self.ports}; {len(self.frequency)} frequency value(s); time convention exp(-i omega t); "
                 "S[i, j] = b_i / a_j for a unit incident wave at port j, the other ports matched"]
        for k, f in enumerate(self.frequency):
            for i, out in enumerate(self.ports):
                for j, inc in enumerate(self.ports):
                    z = self.scattering_parameter[k, i, j]
                    lines.append(f"f {f:.12g} Hz: S[{out}, {inc}] = {z.real:.12g}{z.imag:+.12g}i (|S| {abs(z):.8g})")
            if self.solver_arguments.get("open_boundary"):
                lines.append(f"f {f:.12g} Hz: radiated power per unit incident wave " + ", ".join(
                    f"{p} {self.radiated_power[k, j]:.8g} W" for j, p in enumerate(self.ports)))
        return lines

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "region_names": np.array(self.mesh.region_names, dtype=str), "frequency": self.frequency}
        for key in ("scattering_parameter", "input_impedance", "characteristic_impedance", "propagation_constant",
                    "incident_power", "radiated_power", "joule_power"):
            out[key] = getattr(self, key)
        if self.fields_saved:
            out["field_layout"] = np.array(FIELD_LAYOUT)
            out["magnetic_field"] = self.magnetic_field
            out["electric_field"] = self.electric_field
        return out

    def field_specs(self) -> dict:
        """The ``field_*`` maps of the saved arrays (``results_common.field_maps``); the port names, in
        matrix order, are ``ports`` of the summary."""
        f, p = len(self.frequency), len(self.ports)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes",
                                    "shape": [len(self.mesh.nodes), 2], "components": ["r", "z"]},
               "frequency": {"quantity": "frequency", "location": "frequencies", "shape": [f]},
               "scattering_parameter": {"quantity": "scattering_parameter", "location": "frequency_port_port",
                                        "shape": [f, p, p]}}
        for key in ("input_impedance", "characteristic_impedance", "propagation_constant", "incident_power",
                    "radiated_power", "joule_power"):
            out[key] = {"quantity": key, "location": "frequency_port", "shape": [f, p]}
        if self.fields_saved:
            out["magnetic_field"] = {"quantity": "magnetic_field", "location": "triangle_centroid",
                                     "shape": list(self.magnetic_field.shape)}
            out["electric_field"] = {"quantity": "electric_field", "location": "triangle_centroid",
                                     "shape": list(self.electric_field.shape), "components": ["r", "z"]}
        return out

    def summary(self) -> dict:
        doc = self.doc
        name, p, _path = common.entry(doc)

        def complex_matrix(values, quantity):
            values = np.asarray(values)
            return {"unit": results_common.units.quantity(quantity).unit,
                    "time_convention": results_common.TIME_CONVENTION,
                    "re": np.real(values).tolist(), "im": np.imag(values).tolist()}

        def real_matrix(values, quantity):
            return {"unit": results_common.units.quantity(quantity).unit, "values": np.asarray(values).tolist()}
        zin = np.asarray(self.input_impedance)
        out = {"result_format": RESULT_FORMAT, "name": doc.si["name"], "physics_type": TYPE,
               "coordinate_system": "axisymmetric", "time_convention": results_common.TIME_CONVENTION,
               "diagnostics": [d.as_dict() for d in doc.diagnostics],
               "defaults_applied": list(doc.defaults_applied), "resolved_inputs": doc.resolved_inputs(),
               "timing": results_common.timing(self.timings["mesh"], self.timings["solve"]),
               "frequency": results_common.tagged_array(self.frequency, "frequency"),
               "ports": self.ports, "open_boundary": p.get("open_boundary"),
               "magnetic_walls": list(p.get("magnetic_walls") or []),
               "other_boundaries": "conducting walls (tangential E = 0); void features and a void background are "
                                   "perfect conductors",
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles))},
               "scattering_parameter": complex_matrix(self.scattering_parameter, "scattering_parameter"),
               "scattering_parameter_layout": "[frequency][i][j]: b at port i of ports for a unit incident wave at "
                                              "port j",
               # nan on a radial port (no input impedance there): written as null
               "input_impedance": {"unit": "Ohm", "time_convention": results_common.TIME_CONVENTION,
                                   "re": [[None if math.isnan(z.real) else float(z.real) for z in row] for row in zin],
                                   "im": [[None if math.isnan(z.imag) else float(z.imag) for z in row]
                                          for row in zin]},
               "characteristic_impedance": complex_matrix(self.characteristic_impedance, "characteristic_impedance"),
               "propagation_constant": complex_matrix(self.propagation_constant, "propagation_constant"),
               "incident_power": real_matrix(self.incident_power, "incident_power"),
               "radiated_power": real_matrix(self.radiated_power, "radiated_power"),
               "joule_power": real_matrix(self.joule_power, "joule_power"),
               "port_layout": "[frequency][j]: port j of ports (driven at port j for the powers)",
               "fields_saved": self.fields_saved}
        out.update(results_common.field_maps(self.field_specs()))
        if self.fields_saved:
            out["field_layout"] = FIELD_LAYOUT
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz", "scattering.json", "scattering.csv")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        np.savez_compressed(outdir / "fields.npz", **self.arrays(), metadata_json=results_common.metadata_json(summary))
        write_scattering(outdir, self.ports, self.frequency, self.scattering_parameter)
        return outdir


def write_scattering(outdir, ports, frequencies, matrices):
    """Write the ``em-tm0-axisymmetric-s-v1`` layout: ``scattering.json`` (ports, frequencies in Hz and, per
    frequency, S[i][j] as {re, im}) and ``scattering.csv`` (one row per frequency and port pair: the
    frequency, the output and input ports, |S|, its phase in degrees, re and im). Every number is written
    with ``repr`` so that reading it back gives the same float. Returns the two paths."""
    outdir = Path(outdir)
    ports = [str(p) for p in ports]
    frequencies = [float(f) for f in frequencies]
    matrices = [np.asarray(m, dtype=complex) for m in matrices]
    record = {"layout": S_LAYOUT, "time_convention": results_common.TIME_CONVENTION, "ports": ports,
              "frequency_unit": "Hz", "frequencies": frequencies,
              "matrix_index": "S[i][j]: b at port i of ports for a unit incident wave at port j",
              "scattering_parameter": [[[{"re": float(z.real), "im": float(z.imag)} for z in row] for row in m]
                                       for m in matrices]}
    json_path, csv_path = outdir / "scattering.json", outdir / "scattering.csv"
    json_path.write_text(json.dumps(record, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(_CSV_HEADER)
        for f, m in zip(frequencies, matrices):
            for i, out in enumerate(ports):
                for j, inc in enumerate(ports):
                    z = complex(m[i, j])
                    writer.writerow([repr(f), out, inc, repr(abs(z)), repr(math.degrees(math.atan2(z.imag, z.real))),
                                     repr(z.real), repr(z.imag)])
    return json_path, csv_path


def read_scattering_json(path):
    """``(ports, frequencies, S (F, P, P))`` of a ``scattering.json``."""
    record = json.loads(Path(path).read_text(encoding="utf-8"))
    if record.get("layout") != S_LAYOUT:
        raise ValueError(f"{path}: not an {S_LAYOUT} file")
    s = np.array([[[complex(z["re"], z["im"]) for z in row] for row in m] for m in record["scattering_parameter"]])
    return record["ports"], record["frequencies"], s


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    extra = []
    if p.get("open_boundary"):
        extra.append(f"open boundary {p['open_boundary']}")
    if p.get("magnetic_walls"):
        extra.append(f"magnetic walls {list(p['magnetic_walls'])}")
    if p.get("reference_impedance"):
        extra.append("reference impedance " + ", ".join(
            f"{port} {shown(doc, f'{path}.reference_impedance.{port}')}" for port in p["reference_impedance"]))
    background = doc.component.background.get("material")
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, TM0 scattering of an axisymmetric component ({common.domain_text(doc)}), "
            f"background {background if background is not None else 'void (a perfect conductor)'}\n"
            f"  ports {list(p['ports'])}" + (f"; {'; '.join(extra)}" if extra else "")
            + "; every other exterior boundary a conducting wall; void features are perfect conductors\n"
            f"  frequency {shown(doc, f'{path}.frequency')}; element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: S, input and characteristic impedance (Ohm), propagation constant (1/m), powers (W); "
            "exp(-i omega t)")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=43,
    validate=validate, run=run, summary=summary_text, result_types=(TM0AxisymmetricRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for " + TYPE, slots=tm0_slots(),
    forms_03=frozenset({"v1"})))
