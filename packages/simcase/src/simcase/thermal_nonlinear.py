# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation and natural convection keys of the steady heat kinds (thermal.steady2d, thermal.steady3d).

A document gives ``radiation: {name: {emissivity, ambient_temperature}}`` and ``natural_convection:
{name: {heat_transfer_coefficient, ambient_temperature, reference_temperature_difference, exponent}}``,
h = h_ref (|T - T_amb| / dT_ref)^n with dT_ref 1 K and n 0.25 by default. galerkin takes
``radiation={tag: (emissivity, ambient)}`` and ``natural_convection={tag: (h0, ambient, n)}`` with
h0 = h_ref / dT_ref**n. A non-converging Newton solve (``galerkin.thermal.HeatNewtonError``) is
refused with E-DOMAIN at ``physics.<name>``.
"""
from .diagnostics import DocumentError

#: the steady natural keys besides inward_heat_flux, with the words of their refusals
NATURAL_KEYS = {"convection": "Convection", "radiation": "Radiation", "natural_convection": "Natural convection",
                "enclosure_radiation": "Radiation exchange"}


def has_nonlinear(p) -> bool:
    """Whether an SI physics entry gives a nonempty radiation or natural convection key. An empty object
    names no boundary and is the same as an absent key (as ``convection: {}`` is): galerkin is not given
    it and the result format does not change."""
    return bool(p.get("radiation")) or bool(p.get("natural_convection"))


def check_values(p, path, refuse, prescribed=None):
    """Refuse a natural convection reference temperature difference at or below 0 K (E-DOMAIN): the one
    value of these keys the reader's quantity ranges do not already bound (an emissivity outside [0, 1],
    an ambient or prescribed temperature at or below 0 K and a negative coefficient are refused by the
    reader, at their own paths). ``prescribed`` is accepted for the callers' symmetry and not used."""
    del prescribed
    for key, c in (p.get("natural_convection") or {}).items():
        where = f"{path}.natural_convection.{key}.reference_temperature_difference"
        if float(c["reference_temperature_difference"]) <= 0:
            refuse(f"{where}: must be > 0", where, "E-DOMAIN")


def anchoring(p) -> bool:
    """Whether a natural face key holds the temperature: a convection or natural_convection with a positive
    heat_transfer_coefficient, or a radiation with a positive emissivity."""
    return (any(float(c["heat_transfer_coefficient"]) > 0 for c in (p.get("convection") or {}).values())
            or any(float(c["heat_transfer_coefficient"]) > 0 for c in (p.get("natural_convection") or {}).values())
            or any(float(c["emissivity"]) > 0 for c in (p.get("radiation") or {}).values()))


#: radiation exchange between surfaces (galerkin's ``enclosure_radiation``): the kinds that read it
ENCLOSURE = "enclosure_radiation"
ENCLOSURE_TYPES = "thermal.steady2d (planar region documents) and thermal.steady3d"


def enclosure_inputs(p) -> dict:
    """galerkin's ``enclosure_radiation={tag: (emissivity, ambient K)}`` of an SI physics entry, or {} when the
    key is absent or empty (an empty object names no boundary, as for ``radiation``)."""
    return {key: (float(c["emissivity"]), float(c["ambient_temperature"]))
            for key, c in (p.get(ENCLOSURE) or {}).items()}


def refuse_enclosure(p, path, refuse, reason) -> None:
    """Refuse a nonempty ``enclosure_radiation`` by name where it is not read (E-CONTRACT at the key)."""
    if p.get(ENCLOSURE):
        refuse(f"{path}.{ENCLOSURE}: radiation exchange between surfaces is read by {ENCLOSURE_TYPES}; {reason}",
               f"{path}.{ENCLOSURE}", "E-CONTRACT")


def check_enclosure(p, path, refuse) -> None:
    """One radiation model per boundary: a name in both ``radiation`` and ``enclosure_radiation`` is refused
    (E-CONTRACT at the enclosure entry)."""
    both = [k for k in (p.get(ENCLOSURE) or {}) if k in (p.get("radiation") or {})]
    if both:
        where = f"{path}.{ENCLOSURE}.{both[0]}"
        refuse(f"{where}: {both[0]} also has a radiation entry; a boundary takes one radiation model, radiation "
               "(to the surroundings only) or enclosure_radiation (with the other listed boundaries and the "
               "surroundings)", where, "E-CONTRACT")


def natural_coefficient(c) -> tuple:
    """galerkin's (h0, ambient, n) of a natural_convection entry in SI: h0 = h_ref / dT_ref**n, so that
    h_ref (|dT| / dT_ref)^n = h0 |dT|^n; with dT_ref = 1 K, h0 is h_ref exactly."""
    n = float(c["exponent"])
    return float(c["heat_transfer_coefficient"]) / float(c["reference_temperature_difference"]) ** n, \
        float(c["ambient_temperature"]), n


def nonlinear_inputs(p) -> dict:
    """galerkin's ``radiation`` and ``natural_convection`` keywords of an SI physics entry (absent keys
    give no keyword, so a document without them calls galerkin as before)."""
    out = {}
    if p.get("radiation"):
        out["radiation"] = {key: (float(c["emissivity"]), float(c["ambient_temperature"]))
                            for key, c in p["radiation"].items()}
    if p.get("natural_convection"):
        out["natural_convection"] = {key: natural_coefficient(c) for key, c in p["natural_convection"].items()}
    if p.get(ENCLOSURE):
        out[ENCLOSURE] = enclosure_inputs(p)
    return out


def newton_refusal(name, kind, exc, *, tables=False) -> DocumentError:
    """The refusal of galerkin's ``HeatNewtonError`` (a nonlinear heat solve that did not converge): E-DOMAIN
    at ``physics.<name>``, with the Newton iterations it made. ``tables``: the document gives a
    temperature table of thermal_conductivity, which the words then name too."""
    where = f"physics.{name}"
    iterations = max(len(getattr(exc, "history", ())) - 1, 0)
    return DocumentError(f"the {kind} solve does not converge with these values ({exc}; {iterations} Newton "
                         "iterations); check the " + ("thermal_conductivity tables, the " if tables else "")
                         + "radiation and natural convection values and the temperatures.",
                         path=where, code="E-DOMAIN")


def summary_inputs(p, vo) -> dict:
    """The ``radiation`` and ``natural_convection`` inputs of a result summary (only the nonempty keys given)."""
    out = {}
    if p.get("radiation"):
        out["radiation"] = {tag: {"emissivity": vo(c["emissivity"], "emissivity"),
                                  "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                            for tag, c in p["radiation"].items()}
    if p.get("natural_convection"):
        out["natural_convection"] = {
            tag: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"], "heat_transfer_coefficient"),
                  "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature"),
                  "reference_temperature_difference": vo(c["reference_temperature_difference"],
                                                         "temperature_difference"),
                  "exponent": vo(c["exponent"], "natural_convection_exponent")}
            for tag, c in p["natural_convection"].items()}
    if p.get(ENCLOSURE):
        out[ENCLOSURE] = {tag: {"emissivity": vo(c["emissivity"], "emissivity"),
                                "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                          for tag, c in p[ENCLOSURE].items()}
    return out


#: (document key, galerkin result field without _per_depth) of the nonlinear terms
NONLINEAR_RATES = (("radiation", "outward_radiative_heat_rate"),
                   ("natural_convection", "outward_natural_convective_heat_rate"))
