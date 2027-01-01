# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Documents and closed forms of the 3D chain whose conductivity follows the temperature.

The bar is 20 x 10 x 5 mm along z, its ends at 300 K and its sides insulated. With a resistivity linear in the
temperature, rho = (1 + alpha theta) / sigma0 and theta = T - 300 K, one current density j crosses every section and
k theta'' = -j^2 rho. So (k / sigma0) (theta + alpha theta^2 / 2) = phi (V - phi) / 2 at every point (Kohlrausch),
and theta is a ratio of cosines (alpha > 0) or of hyperbolic cosines (alpha < 0). For alpha < 0 the steady states
end at V^2 = 4 k / (sigma0 |alpha|)."""

import copy
import math

LENGTH, WIDTH, HEIGHT = 0.02, 0.01, 0.005          # m
AREA = WIDTH * HEIGHT
SIGMA, K, T0 = 1e5, 10.0, 300.0                    # S/m, W/(m K), K
E, EXPANSION = 2e11, 1.2e-5                        # Pa, 1/K
VOLTS = 0.2
ALPHA = 0.004                                      # 1/K
LIMIT = math.sqrt(4 * K / (SIGMA * ALPHA))         # V: the end of the steady states for -ALPHA, 0.3162 V
SIZES = (0.0025, 0.00125, 0.000625)
SIDES = {"extrude": ("left", "right", "bottom", "top"), "meshloom": ("x0", "x1", "y0", "y1")}
ENDS = {"prescribed_temperature": {"z0": "300 K", "z1": "300 K"}}


def model(alpha, top=None, sigma=SIGMA):
    """sigma(T) as the ``linear_resistivity`` record, up to ``top`` (by default 0.98 of the way to its pole)."""
    if top is None:
        top = 1500.0 if alpha >= 0 else T0 + 0.98 / abs(alpha)
    return {"model": "linear_resistivity", "reference_conductivity": f"{sigma!r} S/m", "reference_temperature": "300 K",
            "resistivity_temperature_coefficient": f"{alpha!r} 1/K",
            "valid": {"temperature": ["200 K", f"{top!r} K"]}}


def loop(relaxation=0.5, tolerance="1e-9 K", iterations=400):
    return {"physics": ["dc", "heat"], "method": "fixed_point",
            "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": tolerance},
            "max_iterations": iterations, "relaxation": relaxation}


def base(route, h, materials=("bar",)):
    share = LENGTH / len(materials)
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 0,
                     "layers": [{"name": m, "thickness": share, "material": m} for m in materials]}]
    else:
        features = [{"name": m, "type": "box", "xmin": 0, "xmax": WIDTH, "ymin": 0, "ymax": HEIGHT,
                     "zmin": i * share, "zmax": (i + 1) * share, "material": m} for i, m in enumerate(materials)]
    return {"name": "Chain with feedback",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": WIDTH, "ymin": 0, "ymax": HEIGHT, "zmin": 0, "zmax": LENGTH},
                "background": {"material": None}, "features": features}}},
            "mesh": {"element_size": f"{h!r} m"}}


def material(conductivity, k=K, solid=True):
    out = {"electrical_conductivity": conductivity, "thermal_conductivity": f"{k!r} W/(m K)"}
    if solid:
        out.update(youngs_modulus=f"{E!r} Pa", poisson_ratio=0.0, linear_expansion_coefficient=f"{EXPANSION!r} 1/K")
    return out


def feedback(route="extrude", h=SIZES[0], alpha=ALPHA, volts=VOLTS, heat=ENDS, structure=True, conductivities=None, k=K,
             **step):
    """The chain with ``heat.temperature`` back into ``dc.temperature`` in an accepted loop."""
    conductivities = conductivities or {"bar": model(alpha)}
    d = base(route, h, tuple(conductivities))
    d["openphysics"] = "0.3/multiphysics.1"
    d["materials"] = {m: material(c, k, structure) for m, c in conductivities.items()}
    d["physics"] = {"dc": {"type": "electric.steady3d", "initial_temperature": "300 K",
                           "prescribed_electric_potential": {"z0": f"{volts!r} V", "z1": "0 V"}},
                    "heat": {"type": "thermal.steady3d", **copy.deepcopy(heat)}}
    d["couplings"] = {"joule_heat": {"from": "dc.joule_power_density", "to": "heat.heat_source_density",
                                     "transfer": "same_mesh"},
                      "feedback": {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}}
    if structure:
        left, _right, bottom, _top = SIDES[route]
        d["physics"]["structure"] = {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                     "supports": {"z0": "roller", "z1": "roller", left: "roller", bottom: "roller"}}
        d["couplings"]["expansion"] = {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}
    d["study"] = {"type": "single", "loops": [loop(**step)]}
    return d


def joule(document, tolerance="1e-9 K", relaxation=0.5, iterations=400):
    """The electric and heat members of ``document`` as one ``joule.steady3d`` document."""
    d = {key: copy.deepcopy(document[key]) for key in ("name", "geometry", "mesh")}
    d["openphysics"] = "0.3"
    d["materials"] = {m: {key: record[key] for key in ("electrical_conductivity", "thermal_conductivity")}
                      for m, record in copy.deepcopy(document["materials"]).items()}
    d["physics"] = {"joule": {**copy.deepcopy(document["physics"]["dc"]), **copy.deepcopy(document["physics"]["heat"]),
                              "type": "joule.steady3d",
                              "iteration": {"temperature_tolerance": tolerance, "relaxation_factor": relaxation,
                                            "iteration_limit": iterations}}}
    return d


def highest(alpha, volts=VOLTS):
    """theta in the middle of the bar, K."""
    return (math.sqrt(1 + alpha * volts ** 2 * SIGMA / (4 * K)) - 1) / alpha


def current(alpha, volts=VOLTS):
    """A, through the bar."""
    p = _phase(alpha, volts)
    return 2 * p / LENGTH * math.sqrt(K * SIGMA / abs(alpha)) * AREA


def mean(alpha, volts=VOLTS):
    """The mean of theta along the bar, K: a wall pushes back with E EXPANSION AREA times this."""
    p = _phase(alpha, volts)
    return (math.tan(p) / p - 1) / alpha if alpha > 0 else (1 - math.tanh(p) / p) / -alpha


def _phase(alpha, volts):
    z = 0.5 * volts * math.sqrt(abs(alpha) * SIGMA / K)
    return math.atan(z) if alpha > 0 else math.atanh(z)
