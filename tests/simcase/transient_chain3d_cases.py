# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Documents of the transient 3D chain (current, heat in time, thermal stress) and the single documents that solve its parts.

The bar is that of ``chain3d_feedback_cases``: 20 x 10 x 5 mm along z."""

import copy

import chain3d_feedback_cases as steady

AREA, LENGTH, SIGMA, K, T0, E, EXPANSION = (steady.AREA, steady.LENGTH, steady.SIGMA, steady.K, steady.T0, steady.E, steady.EXPANSION)
CAPACITY = 3e6                                     # J/(m^3 K)
TAU = LENGTH ** 2 * CAPACITY / (9.869604401089358 * K)      # s, of the bar with both ends held
ENDS = steady.ENDS


def seconds(values):
    return {"unit": "s", "values": [float(t) for t in values]}


def chain(times, h=steady.SIZES[0], alpha=None, volts=steady.VOLTS, window=None, heat=ENDS, structure=True, structure_time=None,
          route="extrude", k=K, nu=0.0, supports=None, loop=None, back=None):
    """The transient chain. ``alpha``: the conductivity follows the temperature, and the temperature goes back in a loop."""
    d = steady.base(route, h)
    d["openphysics"] = "0.3/multiphysics.1"
    bar = steady.material(f"{SIGMA!r} S/m" if alpha is None else steady.model(alpha), k, structure)
    bar["volumetric_heat_capacity"] = f"{CAPACITY!r} J/(m^3 K)"
    if structure:
        bar["poisson_ratio"] = nu
    d["materials"] = {"bar": bar}
    d["study"] = {"type": "transient", "time": seconds(times)}
    d["physics"] = {"dc": {"type": "electric.steady3d", "prescribed_electric_potential": {"z0": f"{volts!r} V", "z1": "0 V"}},
                    "heat": {"type": "thermal.transient3d", "initial_temperature": "300 K", **copy.deepcopy(heat)}}
    if window is not None:
        d["physics"]["dc"]["electric_potential_window"] = [f"{float(t)!r} s" for t in window]
    d["couplings"] = {"joule_heat": {"from": "dc.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}}
    if alpha is not None if back is None else back:
        d["couplings"]["feedback"] = {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}
        d["study"]["loops"] = [loop or steady.loop(1.0, "1e-9 K", 60)]
    if structure:
        left, _right, bottom, _top = steady.SIDES[route]
        d["physics"]["structure"] = {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                     "supports": supports or {"z0": "roller", "z1": "roller", left: "roller", bottom: "roller"}}
        d["couplings"]["thermal_load"] = {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}
        if structure_time is not None:
            d["study"]["structure_time"] = seconds(structure_time)
    return d


def joule(document, tolerance="1e-10 K"):
    """The ``joule.transient3d`` document of the current and the heat of a ``chain``."""
    d = {k: copy.deepcopy(document[k]) for k in ("name", "geometry", "mesh")}
    dc, heat = document["physics"]["dc"], document["physics"]["heat"]
    bar = document["materials"]["bar"]
    d.update(openphysics="0.3", study={"type": "transient", "time": copy.deepcopy(document["study"]["time"])},
             materials={"bar": {key: bar[key] for key in ("electrical_conductivity", "thermal_conductivity", "volumetric_heat_capacity")}},
             physics={"j": {**copy.deepcopy(heat), **{k: copy.deepcopy(v) for k, v in dc.items() if k != "initial_temperature"},
                            "type": "joule.transient3d",
                            "iteration": {"temperature_tolerance": tolerance, "relative_tolerance": 1e-12, "iteration_limit": 200,
                                          "relaxation_factor": 1.0}}})
    return d


def stressed(document, source):
    """The ``mechanics.transient_thermoelastic3d`` document of the heat and the structure of a ``chain`` heated by ``source``, W/m^3."""
    d = {k: copy.deepcopy(document[k]) for k in ("name", "geometry", "mesh")}
    bar = {k: v for k, v in document["materials"]["bar"].items() if k != "electrical_conductivity"}
    entry = {**copy.deepcopy(document["physics"]["heat"]), **copy.deepcopy(document["physics"]["structure"]),
             "type": "mechanics.transient_thermoelastic3d", "heat_source_density": f"{source!r} W/m^3"}
    window = document["physics"]["dc"].get("electric_potential_window")
    if window is not None:
        entry["heat_source_window"] = window
    d.update(openphysics="0.3", study={"type": "transient", "time": copy.deepcopy(document["study"]["time"])},
             materials={"bar": bar}, physics={"s": entry})
    return d


def late_peak(times, off, h=steady.SIZES[1], structure_time=None):
    """A soft heater of low conductivity under a stiff plate, every face held along its normal and z1 at 300 K: the largest stress is
    in the plate, where the heat arrives after the voltage is switched off at ``off``."""
    d = chain(times, h=h, window=(times[0], off), heat={"prescribed_temperature": {"z1": "300 K"}}, structure_time=structure_time,
              supports={key: "roller" for key in ("z0", "z1", *steady.SIDES["extrude"])})
    d["geometry"] = steady.base("extrude", h, ("bar", "plate"))["geometry"]
    bar = d["materials"]["bar"]
    d["materials"]["plate"] = {**bar, "electrical_conductivity": f"{1e3 * SIGMA!r} S/m"}
    bar["youngs_modulus"] = f"{1e-3 * E!r} Pa"
    return d


def three_parts(times, window, structure_time, parts, lengths, fixed="300 K"):
    """Boxes in a row along x, 3 x 2 mm in section and ``lengths`` mm long, held at both ends; 20 mV across the y faces of the last
    one. ``parts``: sigma, k, C, E and alpha of each, in SI."""
    ends = [0, *(sum(lengths[:i + 1]) for i in range(len(lengths)))]
    mm = {"ymin": 0, "ymax": 3, "zmin": 0, "zmax": 2}
    units = {"electrical_conductivity": "S/m", "thermal_conductivity": "W/(m K)", "volumetric_heat_capacity": "J/(m^3 K)",
             "youngs_modulus": "Pa", "linear_expansion_coefficient": "1/K"}
    names = [f"p{i}" for i in range(len(parts))]
    return {
        "openphysics": "0.3/multiphysics.1", "name": "Parts in a row", "mesh": {"element_size": "1 mm"},
        "geometry": {"version": 1, "components": {"c": {
            "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": ends[-1], **mm}, "background": {"material": None},
            "features": [{"name": n, "type": "box", "xmin": a, "xmax": b, **mm, "material": n} for n, a, b in zip(names, ends, ends[1:])]}}},
        "materials": {n: {"poisson_ratio": 0.3, **{k: f"{v!r} {u}" for (k, u), v in zip(units.items(), part)}}
                      for n, part in zip(names, parts)},
        "physics": {"dc": {"type": "electric.steady3d", "prescribed_electric_potential": {f"{names[-1]}.y0": "20 mV", f"{names[-1]}.y1": "0 V"},
                           "electric_potential_window": [f"{float(t)!r} s" for t in window]},
                    "heat": {"type": "thermal.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"x1": fixed}},
                    "structure": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                  "supports": {"x0": "fixed", "x1": "fixed"}}},
        "couplings": {"joule_heat": {"from": "dc.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"},
                      "thermal_load": {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}},
        "study": {"type": "transient", "time": seconds(times), "structure_time": seconds(structure_time)}}
