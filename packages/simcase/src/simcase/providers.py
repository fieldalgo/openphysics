# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Physics providers: the installed distributions whose kinds the registry holds.

A provider is an installed distribution that registers one entry point in the group
``openphysics.providers``. The entry point names a callable that returns a provider:
an object with ``name``, ``version``, ``protocol`` (``PROTOCOL``), ``kinds()`` (the
``registry.PhysicsKind`` objects it adds) and ``manifest()`` (JSON data describing each
kind, checked by ``check_manifest``). simcase's own kinds are the built-in provider
``openphysics-fem``, registered by simcase's distribution and always loaded first.

The registry loads providers on its first lookup: the built-in provider, then every other
entry point in name order. A provider that fails to import, raises, declares another
protocol version, returns an invalid manifest or claims a type string or kind name that
another provider holds is listed as unavailable with its error; its kinds are left out and
the other providers and the built-in kinds still load. ``providers()`` lists them all.

The contract is docs/packages/simcase/providers.md. What protocol 1 holds fixed is recorded as
data in ``provider_protocol_1.json`` (``protocol_contract``): in 0.x that surface breaks only with
a new protocol version; the rest of the protocol is unstable in 0.x.
"""

from __future__ import annotations

import importlib
import json
import math
import re
from dataclasses import dataclass, field
from importlib import metadata
from typing import Any, Callable, Iterable

from . import registry

#: the entry-point group a provider distribution registers its provider in
GROUP = "openphysics.providers"
#: the protocol version this simcase reads; a provider declaring another one is unavailable
PROTOCOL = 1
#: every protocol version this simcase reads, oldest first; a provider declaring another is unavailable.
#: A breaking change to a recorded protocol surface (``provider_protocol_<n>.json``) needs a new
#: version. When protocol 2 is added, protocol 1 stays in this tuple for at least one minor release
#: after the release that adds it (docs/packages/simcase/providers.md, "Stability"); remove it only then.
SUPPORTED_PROTOCOLS = (PROTOCOL,)
#: the built-in provider: simcase's own kinds, and the entry point simcase registers for them
BUILTIN = "openphysics-fem"
BUILTIN_ENTRY_POINT = "simcase.providers:builtin_provider"

PROCESSES = ("in_process", "worker")
DIRECTIONS = ("input", "output")
LOCATIONS = ("node", "element", "grid", "scalar")
COMBINES = ("single", "sum")

_KIND_KEYS = {"types", "field", "engine", "process", "ports", "ui"}
_KIND_REQUIRED = _KIND_KEYS - {"ui"}
_PORT_KEYS = {"name", "direction", "quantity", "unit", "location", "combine"}
_WORD = re.compile(r"[a-z][a-z0-9_]*\Z")
_PROVIDER_NAME = re.compile(r"[a-z0-9][a-z0-9._-]*\Z")


class ProviderError(ValueError):
    """What is wrong with a provider; ``path`` names the manifest entry when there is one."""

    def __init__(self, message: str, path: str = ""):
        super().__init__(f"{path}: {message}" if path else message)
        self.path = path


@dataclass(frozen=True)
class ProviderInfo:
    """One provider as ``providers()`` lists it.

    ``status`` is ``"available"`` or ``"unavailable"``. An unavailable provider has its
    ``error`` and no kinds; ``name`` is then the entry point's name, and ``version`` and
    ``protocol`` are None when the provider never returned them."""
    name: str
    version: str | None
    distribution: str | None
    protocol: int | None
    status: str
    error: str | None = None
    #: the provider's manifest (``check_manifest``-valid JSON data); None when unavailable
    manifest: dict | None = field(default=None, compare=False)

    @property
    def kinds(self) -> tuple[str, ...]:
        """The names of the kinds this provider adds, in manifest order."""
        return tuple(self.manifest["kinds"]) if self.manifest else ()

    def as_dict(self) -> dict:
        """JSON data: what a user interface lists for this provider."""
        return {"name": self.name, "version": self.version, "distribution": self.distribution,
                "protocol": self.protocol, "status": self.status, "error": self.error,
                "kinds": json.loads(json.dumps(self.manifest["kinds"])) if self.manifest else {}}


def _supported() -> str:
    return ", ".join(str(v) for v in SUPPORTED_PROTOCOLS)


def protocol_contract(version: int = PROTOCOL) -> dict:
    """What protocol ``version`` holds fixed, as JSON data: the entry-point group, the provider
    attributes, the ``PhysicsKind`` fields and defaults, the manifest keys and values, and the
    listing keys. Read from simcase's package data without loading any provider.

    Raises ``ProviderError`` for a version this simcase does not read."""
    from importlib import resources
    if type(version) is not int or version not in SUPPORTED_PROTOCOLS:
        raise ProviderError(f"protocol {version!r} is not one this simcase reads (supported protocols: "
                            f"{_supported()})")
    text = resources.files(__package__).joinpath(f"provider_protocol_{version}.json").read_text(encoding="utf-8")
    return json.loads(text)


# ---------------------------------------------------------------------------------------------
# the manifest

def _check_json(value: Any, path: str) -> None:
    """``value`` is JSON data: dicts with string keys, lists, strings, finite numbers, booleans, None."""
    if value is None or isinstance(value, (str, bool)):
        return
    if isinstance(value, int):
        return
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ProviderError("is not a finite number (JSON has no NaN or infinity)", path)
        return
    if isinstance(value, list):
        for i, item in enumerate(value):
            _check_json(item, f"{path}[{i}]")
        return
    if isinstance(value, dict):
        for key, item in value.items():
            if not isinstance(key, str):
                raise ProviderError(f"has the key {key!r}, which is not a string", path)
            _check_json(item, f"{path}.{key}" if path else key)
        return
    raise ProviderError(f"is a {type(value).__name__}, which is not JSON data", path)


def _string(value: Any, path: str, pattern: re.Pattern | None = None) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ProviderError("must be a non-empty string", path)
    if pattern is not None and not pattern.match(value):
        raise ProviderError(f"{value!r} must be lowercase letters, digits and underscores, "
                            f"starting with a letter", path)
    return value


def _one_of(value: Any, allowed: tuple[str, ...], path: str) -> str:
    if value not in allowed:
        raise ProviderError(f"{value!r} is not one of " + ", ".join(f'"{a}"' for a in allowed), path)
    return value


def _check_port(port: Any, path: str) -> None:
    from physmat import units                       # physmat's quantity registry names the ports

    if not isinstance(port, dict):
        raise ProviderError("must be an object", path)
    unknown = sorted(set(port) - _PORT_KEYS)
    if unknown:
        raise ProviderError(f"has unknown keys {unknown}", path)
    for key in ("name", "direction", "quantity", "unit", "location"):
        if key not in port:
            raise ProviderError(f"is missing {key!r}", path)
    _string(port["name"], f"{path}.name", _WORD)
    direction = _one_of(port["direction"], DIRECTIONS, f"{path}.direction")
    name = _string(port["quantity"], f"{path}.quantity")
    try:
        quantity = units.quantity(name)
    except (units.UnitError, TypeError) as error:
        raise ProviderError(f"{name!r} is not a quantity of physmat's registry ({error})",
                            f"{path}.quantity") from None
    unit = _string(port["unit"], f"{path}.unit")
    if unit != quantity.unit:
        raise ProviderError(f"{unit!r} is not the SI unit of {name}, {quantity.unit!r}", f"{path}.unit")
    _one_of(port["location"], LOCATIONS, f"{path}.location")
    if direction == "input":
        if "combine" not in port:
            raise ProviderError("is an input and is missing 'combine'", path)
        _one_of(port["combine"], COMBINES, f"{path}.combine")
    elif "combine" in port:
        raise ProviderError("is an output; 'combine' belongs to inputs only", f"{path}.combine")


def _check_kind(entry: Any, path: str) -> None:
    if not isinstance(entry, dict):
        raise ProviderError("must be an object", path)
    unknown = sorted(set(entry) - _KIND_KEYS)
    if unknown:
        raise ProviderError(f"has unknown keys {unknown}", path)
    missing = sorted(_KIND_REQUIRED - set(entry))
    if missing:
        raise ProviderError(f"is missing {missing}", path)
    types = entry["types"]
    if not isinstance(types, list) or not types:
        raise ProviderError("must be a non-empty list of type strings", f"{path}.types")
    for i, t in enumerate(types):
        _string(t, f"{path}.types[{i}]")
    if len(set(types)) != len(types):
        raise ProviderError("names a type more than once", f"{path}.types")
    _string(entry["field"], f"{path}.field", _WORD)
    _string(entry["engine"], f"{path}.engine")
    _one_of(entry["process"], PROCESSES, f"{path}.process")
    ports = entry["ports"]
    if not isinstance(ports, list):
        raise ProviderError("must be a list", f"{path}.ports")
    seen = set()
    for i, port in enumerate(ports):
        _check_port(port, f"{path}.ports[{i}]")
        if port["name"] in seen:
            raise ProviderError(f"repeats the port name {port['name']!r}", f"{path}.ports[{i}].name")
        seen.add(port["name"])
    if "ui" in entry and not isinstance(entry["ui"], dict):
        raise ProviderError("must be an object of data (labels, groups, units, ranges)", f"{path}.ui")


def check_manifest(manifest: Any, kinds: Iterable[registry.PhysicsKind] | None = None) -> dict:
    """Check a provider manifest and return it; raise ``ProviderError`` naming the bad entry.

    A manifest is ``{"kinds": {<kind name>: {...}}}``, JSON data only. Each kind has
    ``types``, ``field``, ``engine``, ``process`` (``PROCESSES``), ``ports`` and optionally
    ``ui``; each port has ``name``, ``direction`` (``DIRECTIONS``), ``quantity`` (a name of
    physmat's quantity registry), ``unit`` (that quantity's SI unit, compared as a string),
    ``location`` (``LOCATIONS``) and, for an input, ``combine`` (``COMBINES``). Given the
    provider's ``kinds``, the manifest must describe exactly those kinds and their types."""
    _check_json(manifest, "")
    if not isinstance(manifest, dict):
        raise ProviderError("a manifest must be an object with 'kinds'")
    unknown = sorted(set(manifest) - {"kinds"})
    if unknown:
        raise ProviderError(f"a manifest has only 'kinds'; unknown keys {unknown}")
    entries = manifest.get("kinds")
    if not isinstance(entries, dict):
        raise ProviderError("must be an object keyed by kind name", "kinds")
    for name, entry in entries.items():
        _check_kind(entry, f"kinds.{name}")
    if kinds is not None:
        kinds = tuple(kinds)
        names = [k.name for k in kinds]
        if sorted(names) != sorted(entries):
            raise ProviderError(f"describes the kinds {sorted(entries)}; the provider's kinds() "
                                f"are {sorted(names)}", "kinds")
        for kind in kinds:
            if set(entries[kind.name]["types"]) != set(kind.types):
                raise ProviderError(f"lists {sorted(entries[kind.name]['types'])}; the kind claims "
                                    f"{sorted(kind.types)}", f"kinds.{kind.name}.types")
    if json.loads(json.dumps(manifest)) != manifest:
        raise ProviderError("does not survive a JSON round trip")
    return manifest


# ---------------------------------------------------------------------------------------------
# the built-in provider

def _out(name: str, quantity: str, unit: str, location: str) -> dict:
    return {"name": name, "direction": "output", "quantity": quantity, "unit": unit, "location": location}


def _in(name: str, quantity: str, unit: str, location: str) -> dict:
    return {**_out(name, quantity, unit, location), "direction": "input", "combine": "single"}


#: the outputs every document of a built-in kind saves in its fields.npz under the port's
#: name when it saves fields (``results.save_fields``, true by default; false saves no
#: fields.npz). A "scalar" port is not on the mesh: one value per mode, for example. An input
#: port is read in a multiphysics document (``simcase.multiphysics``) from the coupling into it:
#: em.modes2d takes a node temperature (K) and uses its mean over each triangle.
_THERMAL_PORTS = [_out("temperature", "temperature", "K", "node"),
                  _out("heat_flux", "heat_flux", "W/m^2", "element")]
_BUILTIN_MANIFEST = {
    "electric_joule": {
        "field": "electric", "engine": "galerkin", "process": "in_process",
        "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                  _out("electric_field", "electric_field", "V/m", "element"),
                  _out("current_density", "current_density", "A/m^2", "element"),
                  _out("joule_power_density", "joule_power_density", "W/m^3", "element")]},
    "mechanics": {
        "field": "structure", "engine": "galerkin", "process": "in_process",
        "ports": [_out("displacement", "displacement", "m", "node"),
                  _out("strain", "strain", "1", "element"),
                  _out("stress", "stress", "Pa", "element"),
                  _in("temperature", "temperature", "K", "node")]},
    "thermal.transient2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                            "ports": _THERMAL_PORTS},
    "thermal.steady2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                         "ports": [*_THERMAL_PORTS,
                                   _in("heat_source_density", "joule_power_density", "W/m^3", "element")]},
    "thermal.steady3d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                         "ports": [_out("temperature", "temperature", "K", "node"),
                                   _in("heat_source_density", "joule_power_density", "W/m^3", "element")]},
    "thermal.transient3d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("temperature", "temperature", "K", "node"),
                                      _in("heat_source_density", "joule_power_density", "W/m^3", "element")]},
    # no temperature output: electric.steady3d, a type of this kind, solves no heat and saves no temperature. It is the
    # one type of the kind that takes part in couplings, and the temperature is what its conductivity is evaluated at
    "joule3d": {"field": "electric", "engine": "galerkin", "process": "in_process",
                "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                          _out("current_density", "current_density", "A/m^2", "element"),
                          _out("joule_power_density", "joule_power_density", "W/m^3", "element"),
                          _in("temperature", "temperature", "K", "node")]},
    "thermoelectric3d": {"field": "electric", "engine": "galerkin", "process": "in_process",
                         "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                   _out("temperature", "temperature", "K", "node")]},
    # temperature is an input: a coupled entry takes it and makes no heat solve; every document of the kind saves it
    "mechanics.thermoelastic3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                  "ports": [_out("displacement", "displacement", "m", "node"),
                                            _out("stress", "stress", "Pa", "element"),
                                            _in("temperature", "temperature", "K", "node"),
                                            _in("interface_force", "force", "N", "node")]},
    "mechanics.transient_thermoelastic3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                            "ports": [_out("displacement", "displacement", "m", "node"),
                                                      _out("stress", "stress", "Pa", "element"),
                                                      _out("temperature", "temperature", "K", "node")]},
    "moisture3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("relative_humidity", "relative_humidity", "1", "node"),
                             _out("displacement", "displacement", "m", "node"),
                             _out("stress", "stress", "Pa", "element")]},
    "mechanics3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                    "ports": [_out("displacement", "displacement", "m", "node"),
                              _out("stress", "stress", "Pa", "element"),
                              _out("frequency", "frequency", "Hz", "scalar")]},
    "em.cavity3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                    "ports": [_out("resonant_frequency", "resonant_frequency", "Hz", "scalar")]},
    "piezoelectric3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                        "ports": [_out("displacement", "displacement", "m", "node"),
                                  _out("electric_potential", "electric_potential", "V", "node"),
                                  _out("stress", "stress", "Pa", "element")]},
    # piezoelectric modes and lossless harmonic response: the modal frequencies are scalars
    "piezoelectric_dynamic3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                "ports": [_out("resonant_frequency", "resonant_frequency", "Hz", "scalar")]},
    "acoustics3d": {"field": "acoustics", "engine": "galerkin", "process": "in_process",
                    "ports": [_out("acoustic_pressure", "acoustic_pressure", "Pa", "node"),
                              _out("frequency", "frequency", "Hz", "scalar")]},
    "em.driven3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                    "ports": [_out("scattering_parameter", "scattering_parameter", "1", "scalar"),
                              _out("electric_field", "electric_field", "V/m", "element")]},
    "em.eddy_current_axisymmetric": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                     "ports": [_out("impedance", "impedance", "Ohm", "scalar"),
                                               _out("inductance", "inductance", "H", "scalar")]},
    "em.tm0_axisymmetric": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("scattering_parameter", "scattering_parameter", "1", "scalar"),
                                      _out("magnetic_field", "magnetic_field", "A/m", "element")]},
    # the velocity is saved at the P2 degrees of freedom (nodes, then edge midpoints), which no port location
    # names; the pressure is a node field
    "flow2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
               "ports": [_out("pressure", "pressure", "Pa", "node")]},
    # nonlinear 3D solids (plasticity): node displacement and element stress, as mechanics3d
    "mechanics_nonlinear3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                              "ports": [_out("displacement", "displacement", "m", "node"),
                                        _out("stress", "stress", "Pa", "element")]},
    # 3D flow: the pressure is a node field, as in flow2d
    "flow3d": {"field": "flow", "engine": "galerkin", "process": "in_process",
               "ports": [_out("pressure", "pressure", "Pa", "node")]},
    # transient Navier-Stokes flow (2D and 3D): the pressure per vertex at every instant after the first
    "transient_flow": {"field": "flow", "engine": "galerkin", "process": "in_process",
                       "ports": [_out("pressure", "pressure", "Pa", "node")]},
    "em.electrostatics2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                      _out("electric_field", "electric_field", "V/m", "element")]},
    # the document's own numbers come first; the only field is the displacement at the requested voltages
    "em.electrostatic_actuation2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                     "ports": [_out("displacement", "displacement", "m", "node")]},
    # conduction and polarization together: the potential and the field, at every instant or every frequency
    "em.transient_electroquasistatic2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                          "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                                    _out("electric_field", "electric_field", "V/m", "element")]},
    "em.electroquasistatic2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                          _out("electric_field", "electric_field", "V/m", "element")]},
    "em.transient_electroquasistatic3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                          "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                                    _out("electric_field", "electric_field", "V/m", "element")]},
    "em.electroquasistatic3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                                "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                          _out("electric_field", "electric_field", "V/m", "element")]},
    "em.magnetostatics2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("magnetic_vector_potential", "magnetic_vector_potential", "Wb/m", "node"),
                                      _out("magnetic_flux_density", "magnetic_flux_density", "T", "element")]},
    "em.electrostatics3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                      _out("electric_field", "electric_field", "V/m", "element")]},
    # 3D induction heating: the temperature is a node field, the induced loss density an element field
    "em_induction_heating3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                               "ports": [_out("temperature", "temperature", "K", "node"),
                                         _out("heat_source_density", "heat_source_density", "W/m^3", "element")]},
    # 3D magnetostatics and eddy currents: the permeability of every tetrahedron (the secant one in B-H media)
    "em_magnetic3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                      "ports": [_out("relative_permeability", "relative_permeability", "1", "element")]},
    # 3D topology optimization: the filtered density of every tetrahedron and the final design's displacement
    "topology3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("filtered_density", "filtered_density", "1", "element"),
                             _out("displacement", "displacement", "m", "node")]},
    # 3D particle tracing: the fields a document solves for its particles (the paths have no mesh location)
    "tracing3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                  "ports": [_out("pressure", "pressure", "Pa", "node"),
                            _out("electric_potential", "electric_potential", "V", "node"),
                            _out("electric_field", "electric_field", "V/m", "element")]},
    # 2D transient eddy currents: the potential at the nodes and the flux density per triangle, at every instant
    # 2D porous media (Darcy flow and Biot consolidation): the pore pressure per node, the Darcy velocity per triangle
    # thin films: the pressure on the walls (a complex amplitude for a squeezed film)
    "thin_film2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
                    "ports": [_out("pressure", "pressure", "Pa", "node")]},
    # 2D phase-field brittle fracture: the node displacement and damage at the end of the load path
    "phase_field_fracture2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                               "ports": [_out("displacement", "displacement", "m", "node"),
                                         _out("damage", "damage", "1", "node")]},
    # a laminate pulled in its plane: the damage of every ply per triangle at the end of the path
    "laminate_damage2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                          "ports": [_out("fiber_damage", "fiber_damage", "1", "element"),
                                    _out("matrix_damage", "matrix_damage", "1", "element")]},
    # 3D phase-field brittle fracture: the node displacement and damage at the end of the load path
    "phase_field_fracture3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                               "ports": [_out("displacement", "displacement", "m", "node"),
                                         _out("damage", "damage", "1", "node")]},
    "porous2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
                 "ports": [_out("pore_pressure", "pore_pressure", "Pa", "node"),
                           _out("darcy_velocity", "darcy_velocity", "m/s", "element")]},
    # 2D drift-diffusion: the potential and the carrier densities per node, at each point (the equilibrium first)
    "mechanics.explicit_dynamics3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                      "ports": [_out("displacement", "displacement", "m", "node"),
                                                _out("velocity", "velocity", "m/s", "node")]},
    "semiconductor2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                        "ports": [_out("electric_potential", "electric_potential", "V", "node"),
                                  _out("electron_concentration", "electron_concentration", "1/m^3", "node"),
                                  _out("hole_concentration", "hole_concentration", "1/m^3", "node")]},
    "em.transient_eddy2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("magnetic_vector_potential", "magnetic_vector_potential", "Wb/m", "node"),
                                      _out("magnetic_flux_density", "magnetic_flux_density", "T", "element")]},
    # 2D time-harmonic eddy currents: the potential at the nodes and the flux density per triangle, at every frequency
    "em.eddy_current2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                          "ports": [_out("magnetic_vector_potential", "magnetic_vector_potential", "Wb/m", "node"),
                                    _out("magnetic_flux_density", "magnetic_flux_density", "T", "element")]},
    # axisymmetric induction heating: the loss density per triangle and the temperature
    "em.induction_heating_axisymmetric": {
        "field": "electromagnetics", "engine": "galerkin", "process": "in_process",
        "ports": [_out("joule_power_density", "joule_power_density", "W/m^3", "element"),
                  _out("temperature", "temperature", "K", "node")]},
    # 3D transient eddy currents: the flux density per tetrahedron at every instant
    "em.transient_eddy3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("magnetic_flux_density", "magnetic_flux_density", "T", "element")]},
    # 3D steady moving conductors: the flux density and the current density sigma (E + v x B) per tetrahedron
    "em.moving_conductor3d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                              "ports": [_out("magnetic_flux_density", "magnetic_flux_density", "T", "element"),
                                        _out("current_density", "current_density", "A/m^2", "element")]},
    # plates and shells: the reaction forces at the mesh vertices (every engine path saves them)
    "mechanics_shell": {"field": "structure", "engine": "galerkin", "process": "in_process",
                        "ports": [_out("reaction_force", "reaction_force", "N", "node")]},
    # 3D frames: the reaction forces at the nodes (static documents)
    # 2D species transport: the concentrations are saved per species by name; the reaction heat at the nodes (saved
    # when a reaction gives its enthalpy) is the output a heat coupling would read
    "species_transport2d": {"field": "chemistry", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("heat_source_density", "heat_source_density", "W/m^3", "node")]},
    # thermoviscous acoustics: the complex pressure at the nodes, per frequency
    # a solid in an unbounded fluid: the surface pressure is at the wet nodes only, which no port location names
    "vibroacoustic_exterior3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                 "ports": [_out("displacement", "displacement", "m", "node"),
                                           _out("radiated_power", "radiated_power", "W", "scalar")]},
    "acoustics_thermoviscous2d": {"field": "acoustics", "engine": "galerkin", "process": "in_process",
                                  "ports": [_out("acoustic_pressure", "acoustic_pressure", "Pa", "node")]},
    # 2D phase change: the temperature and liquid fraction histories at the nodes
    "thermal_phase_change2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                               "ports": [*_THERMAL_PORTS, _out("liquid_fraction", "liquid_fraction", "1", "node")]},
    # 3D phase change: the temperature and liquid fraction histories at the nodes
    "thermal_phase_change3d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                               "ports": [*_THERMAL_PORTS, _out("liquid_fraction", "liquid_fraction", "1", "node")]},
    # 2D conduction and radiation in a medium: the temperature at the nodes
    "participating_radiation2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                                  "ports": [*_THERMAL_PORTS]},
    # liquid metals in a magnetic field: the potential (at the nodes in a duct's section only) and the current
    "mhd_duct2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("current_density", "current_density", "A/m^2", "element")]},
    "mhd2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
              "ports": [_out("current_density", "current_density", "A/m^2", "element")]},
    "mhd3d": {"field": "flow", "engine": "galerkin", "process": "in_process",
              "ports": [_out("current_density", "current_density", "A/m^2", "element")]},
    # the same section with its temperature: along the duct the bulk is what warms, so no temperature field is offered
    "mhd_duct_heat2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                        "ports": [_out("current_density", "current_density", "A/m^2", "element")]},
    # a lubricated contact: the pressure and the gap on its own grid
    "elastohydrodynamic_contact": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                   "ports": [_out("pressure", "pressure", "Pa", "grid"), _out("gap", "gap", "m", "grid")]},
    "frame3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                "ports": [_out("reaction_force", "reaction_force", "N", "node")]},
    # base excitation by modal superposition: response spectrum and random vibration
    "structural_dynamics3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                              "ports": [_out("displacement", "displacement", "m", "node"),
                                        _out("frequency", "frequency", "Hz", "scalar")]},
    # the harmonic response of a body under static load: the complex displacement at every frequency
    "prestressed_harmonic3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                               "ports": [_out("displacement", "displacement", "m", "node"),
                                         _out("stress", "stress", "Pa", "element"),
                                         _out("frequency", "frequency", "Hz", "scalar")]},
    # periodic unit cells: the effective tensor, stiffness or conductivity by type (one per cell, not on the mesh)
    "homogenization": {"field": "structure", "engine": "galerkin", "process": "in_process",
                       "ports": [_out("elasticity_tensor", "elasticity_tensor", "Pa", "scalar"),
                                 _out("thermal_conductivity", "thermal_conductivity", "W/(m K)", "scalar")]},
    # 2D topology optimization: the filtered density of every triangle and the final design's displacement
    "topology2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("filtered_density", "filtered_density", "1", "element"),
                             _out("displacement", "displacement", "m", "node")]},
    # 3D frames under large displacements: the reaction forces at the nodes, per state of the path
    "frame_large_displacement3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                   "ports": [_out("reaction_force", "reaction_force", "N", "node")]},
    # shells under large displacements: per state of the path
    "shell_large_displacement3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                                   "ports": [_out("displacement", "displacement", "m", "node")]},
    # 2D delamination: the displacement at the end of the path (the interface nodes twice) and the forces per step
    "cohesive2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("displacement", "displacement", "m", "node"),
                             _out("force_per_depth", "force_per_depth", "N/m", "scalar")]},
    # 3D delamination: the displacement at the end of the path on the ten-node mesh and the forces per step
    "cohesive3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("displacement", "displacement", "m", "node"),
                             _out("force", "force", "N", "scalar")]},
    # a box with one planar crack: ten-node displacement (the crack faces' nodes twice) and K along the front
    "crack3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                "ports": [_out("displacement", "displacement", "m", "node")]},
    # 2D rotating machine: rotor and stator in one node set (rotor first, in its own frame)
    "rotating_machine2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                           "ports": [_out("magnetic_vector_potential", "magnetic_vector_potential", "Wb/m", "node"),
                                     _out("magnetic_flux_density", "magnetic_flux_density", "T", "element"),
                                     _out("torque", "torque", "N m", "scalar")]},
    # 2D electrochemistry: the electrolyte potential at the nodes (concentrations are saved per species by name)
    "electrochemistry2d": {"field": "electrochemistry", "engine": "galerkin", "process": "in_process",
                           "ports": [_out("electric_potential", "electric_potential", "V", "node")]},
    # 2D conjugate heat: the temperature at the mesh vertices and the flow's velocity at its own nodes
    "thermal.conjugate2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("temperature", "temperature", "K", "node"),
                                      _out("velocity", "velocity", "m/s", "node")]},
    # 3D conjugate heat: the temperature at the mesh vertices and the flow's velocity at its own nodes
    "thermal.conjugate3d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("temperature", "temperature", "K", "node"),
                                      _out("velocity", "velocity", "m/s", "node"),
                                      _out("interface_force", "force", "N", "node"),
                                      _in("heat_source_density", "joule_power_density", "W/m^3", "element")]},
    # 2D transient conjugate heat: the temperature at the mesh vertices and the steady flow's velocity at its own nodes
    "thermal.transient_conjugate2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                                      "ports": [_out("temperature", "temperature", "K", "node"),
                                                _out("velocity", "velocity", "m/s", "node")]},
    # 2D buoyant flow: the temperature at the mesh vertices and the flow's velocity at its own nodes
    "thermal.buoyant2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                          "ports": [_out("temperature", "temperature", "K", "node"),
                                    _out("velocity", "velocity", "m/s", "node")]},
    # 2D transient buoyant flow: the same ports at the last output instant
    "thermal.transient_buoyant2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                                    "ports": [_out("temperature", "temperature", "K", "node"),
                                              _out("velocity", "velocity", "m/s", "node")]},
    # 2D low-Mach natural convection of a gas: the same ports
    "thermal.low_mach_buoyant2d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                                   "ports": [_out("temperature", "temperature", "K", "node"),
                                             _out("velocity", "velocity", "m/s", "node")]},
    # a state-space model: saved as files, no field to pass on
    "thermal.state_space3d": {"field": "heat", "engine": "galerkin", "process": "in_process", "ports": []},
    "mechanics.state_space3d": {"field": "structure", "engine": "galerkin", "process": "in_process", "ports": []},
    # one sector of a wheel: its shapes are complex and on the sector only, so no displacement of a body to pass on
    "cyclic_wheel3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                       "ports": [_out("frequency", "frequency", "Hz", "scalar")]},
    # the same wheel under static loads: the displacement of every sector
    "cyclic_wheel_static3d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                              "ports": [_out("displacement", "displacement", "m", "node")]},
    # 2D contact: node displacement and element stress, as mechanics
    "mechanics_contact2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("displacement", "displacement", "m", "node"),
                                      _out("stress", "stress", "Pa", "element")]},
    # 2D fluid–structure interaction: the fluid's pressure per vertex of its own (reference) mesh, as in flow2d; the
    # solid's displacement is saved at its P2 degrees of freedom, which no port location names
    "fsi2d": {"field": "structure", "engine": "galerkin", "process": "in_process",
              "ports": [_out("pressure", "pressure", "Pa", "node")]},
    # 2D variably saturated flow (Richards equation): the pressure head per node (at every instant when transient), as
    # porous2d gives its pore pressure
    "richards2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("pressure_head", "pressure_head", "m", "node")]},
    # 2D compressible flow: the pressure and temperature per triangle (cell averages) at the end time; no input
    "compressible_flow2d": {"field": "flow", "engine": "galerkin", "process": "in_process",
                            "ports": [_out("pressure", "pressure", "Pa", "element"),
                                      _out("temperature", "temperature", "K", "element")]},
    # natural frequencies (the modes types) and load factors (the buckling types) of plates and shells
    "mechanics_shell_modes": {"field": "structure", "engine": "galerkin", "process": "in_process",
                              "ports": [_out("frequency", "frequency", "Hz", "scalar"),
                                        _out("load_factor", "load_factor", "1", "scalar")]},
    "em.modes2d": {"field": "electromagnetics", "engine": "galerkin", "process": "in_process",
                   "ports": [_out("effective_index", "effective_index", "1", "scalar"),
                             {"name": "temperature", "direction": "input", "quantity": "temperature", "unit": "K",
                              "location": "element", "combine": "single"}]},
    # 3D buoyant flow: the temperature at the mesh vertices and the flow's velocity at its own nodes
    "thermal.buoyant3d": {"field": "heat", "engine": "galerkin", "process": "in_process",
                          "ports": [_out("temperature", "temperature", "K", "node"),
                                    _out("velocity", "velocity", "m/s", "node")]},
}


class BuiltinProvider:
    """``openphysics-fem``: the kinds of ``registry.BUILTIN_MODULES``, unchanged."""

    name = BUILTIN
    protocol = PROTOCOL

    @property
    def version(self) -> str:
        from . import __version__
        return __version__

    def kinds(self) -> tuple[registry.PhysicsKind, ...]:
        # each module registers its kind when imported and keeps it as ``KIND`` (a module of two kinds keeps
        # both as ``KINDS``): the kind objects come from the modules, not from whatever the registry holds
        # under their names
        modules = [importlib.import_module(f"{registry.__package__}.{m}") for m in registry.BUILTIN_MODULES]
        by_name = {k.name: k for m in modules for k in getattr(m, "KINDS", (m.KIND,))}
        return tuple(by_name[name] for name in _BUILTIN_MANIFEST)

    def manifest(self) -> dict:
        kinds = {k.name: k for k in self.kinds()}
        return {"kinds": {name: {"types": sorted(kinds[name].types), **json.loads(json.dumps(entry))}
                          for name, entry in _BUILTIN_MANIFEST.items()}}


def builtin_provider() -> BuiltinProvider:
    """The entry point of ``openphysics-fem`` in simcase's distribution metadata."""
    return BuiltinProvider()


# ---------------------------------------------------------------------------------------------
# discovery

_PROVIDERS: list[ProviderInfo] = []


def _entry_points() -> list[metadata.EntryPoint]:
    """Every entry point of ``GROUP`` in the installed distributions, in name order."""
    return sorted(metadata.entry_points(group=GROUP), key=lambda ep: (ep.name, ep.value))


def _distribution(ep: metadata.EntryPoint) -> str | None:
    dist = getattr(ep, "dist", None)
    return dist.metadata["Name"] if dist is not None else None


def _is_builtin(ep: metadata.EntryPoint) -> bool:
    return ep.name == BUILTIN and ep.value == BUILTIN_ENTRY_POINT and (_distribution(ep) or "simcase") == "simcase"


def _add(make: Callable[[], Any], name: str, distribution: str | None) -> ProviderInfo:
    """Load one provider (``make()`` returns it) and register its kinds, all or none."""
    version = protocol = None
    kinds: tuple = ()
    before = dict(registry._KINDS)
    owners = dict(registry._OWNERS)
    try:
        provider = make()
        if provider is None:
            raise ProviderError("the entry point returned None, not a provider")
        version = getattr(provider, "version", None)
        protocol = getattr(provider, "protocol", None)
        if getattr(provider, "name", None) != name:
            raise ProviderError(f"the provider calls itself {getattr(provider, 'name', None)!r}; "
                                f"its entry point is named {name!r}")
        if not isinstance(version, str) or not version:
            raise ProviderError(f"version {version!r} is not a non-empty string")
        if protocol not in SUPPORTED_PROTOCOLS:
            raise ProviderError(f"declares protocol {protocol!r}; this simcase reads protocol {PROTOCOL} "
                                f"(supported protocols: {_supported()})")
        kinds = tuple(provider.kinds())
        for kind in kinds:
            if not isinstance(kind, registry.PhysicsKind):
                raise ProviderError(f"kinds() returned {kind!r}, not a registry.PhysicsKind")
        if len({k.name for k in kinds}) != len(kinds):
            raise ProviderError("kinds() returns two kinds of one name")
        manifest = json.loads(json.dumps(check_manifest(provider.manifest(), kinds)))
        mine = {k.name for k in kinds}
        for kind in kinds:
            owner = owners.get(kind.name)
            if owner is not None and owner != name:
                raise ProviderError(f"kind {kind.name!r} is already provided by {owner!r}")
            # a kind of this name registered outside any provider gives way to the provider's
            if before.get(kind.name) is not None and before[kind.name] is not kind and owner is None:
                del registry._KINDS[kind.name]
            registry.register(kind)
        # a provider's modules may register kinds on import (the built-in ones do): every kind
        # added or replaced while it loaded must be one of its kinds()
        touched = sorted(n for n, k in registry._KINDS.items() if before.get(n) is not k and n not in mine)
        if touched:
            raise ProviderError(f"registered kinds that kinds() does not return: {touched}")
        for kind in kinds:
            registry._OWNERS[kind.name] = name
    except Exception as error:                          # any failure leaves this provider out
        registry._KINDS.clear()
        registry._KINDS.update(before)
        registry._OWNERS.clear()
        registry._OWNERS.update(owners)
        for kind in kinds:                              # its kinds registered before discovery, too
            if registry._KINDS.get(kind.name) is kind and kind.name not in owners:
                del registry._KINDS[kind.name]
        if name == BUILTIN:                             # without the built-in kinds nothing runs
            raise
        return ProviderInfo(name, version if isinstance(version, str) and version else None, distribution,
                            protocol if type(protocol) is int else None, "unavailable",
                            f"{type(error).__name__}: {error}")
    return ProviderInfo(name, version, distribution, protocol, "available", manifest=manifest)


def _unavailable(name: str, distribution: str | None, error: BaseException | str) -> ProviderInfo:
    message = error if isinstance(error, str) else f"{type(error).__name__}: {error}"
    return ProviderInfo(name, None, distribution, None, "unavailable", message)


def _load() -> None:
    """Load the built-in provider, then every other entry point in name order (``registry`` calls it once).

    An error of the built-in provider propagates: without its kinds no document runs. An
    error of any other provider, its metadata included, lists that provider as unavailable."""
    _PROVIDERS.clear()
    _PROVIDERS.append(_add(BuiltinProvider, BUILTIN, "simcase"))
    try:
        points = _entry_points()
    except Exception as error:                          # unreadable metadata: the built-in kinds still load
        _PROVIDERS.append(_unavailable("(entry points)", None, error))
        return
    loaded = {BUILTIN}
    for ep in points:
        name = getattr(ep, "name", "(unnamed entry point)")
        try:
            if _is_builtin(ep):
                continue
            distribution = _distribution(ep)
        except Exception as error:                      # unreadable distribution metadata
            _PROVIDERS.append(_unavailable(name, None, error))
            continue
        if not isinstance(name, str) or not _PROVIDER_NAME.match(name):
            _PROVIDERS.append(_unavailable(str(name), distribution, f"ProviderError: entry point name {name!r} "
                                           "must be lowercase letters, digits, '.', '_' and '-'"))
            continue
        if name in loaded:
            _PROVIDERS.append(_unavailable(name, distribution,
                                           f"ProviderError: provider name {name!r} is already loaded"))
            continue
        loaded.add(name)
        _PROVIDERS.append(_add(lambda ep=ep: ep.load()(), name, distribution))


def providers() -> tuple[ProviderInfo, ...]:
    """Every provider in load order, available or not: built-in first, then by entry-point name."""
    registry.kinds()                                     # the first lookup loads the providers
    return tuple(_PROVIDERS)
