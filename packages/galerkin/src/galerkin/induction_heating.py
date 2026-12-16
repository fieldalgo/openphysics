# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Induction heating: one-way transfer of an axisymmetric eddy-current loss to steady heat.

The eddy-current result's element loss density (``joule_power_density``, the volume mean of
``1/2 sigma |omega A_phi|^2`` on each element, W/m^3) becomes an ElementHeatSource of a steady
axisymmetric heat solve on the same mesh. One way: the conductivity of the eddy-current solve
does not depend on the temperature here, and nothing is iterated. No interpolation: the thermal
mesh must equal the eddy-current mesh (an exactly matching copy is accepted). The winding's own
resistive loss (the stranded coils carry none in the eddy-current solve) and the loss of an
impressed ``current_density`` are not part of the source. See
docs/packages/galerkin/induction_heating.md. NumPy only.
"""
import copy
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .core.checks import refuse_live
from .coupling import Field, transfer
from .eddy_current_axisymmetric import AxisymmetricEddyCurrentResult
from .heat_source import MESH_MISMATCH, ElementHeatSource
from .thermal import AxisymmetricSteadyHeatResult, solve_steady_heat_outward
from ._public import ResultSurface, outward_from_inward, refuse_text

__all__ = ["SteadyInductionHeatResult", "solve_steady_induction_heat"]


@dataclass(frozen=True)
class SteadyInductionHeatResult(ResultSurface):
    """Owned eddy-current and thermal snapshots of an axisymmetric induction-heating solve.

    ``eddy_current`` is the AxisymmetricEddyCurrentResult whose loss heated the body and
    ``thermal`` the AxisymmetricSteadyHeatResult of the heat stage. generated_heat_rate is the
    heat the thermal stage received from the loss and outward_heat_rate the heat leaving the
    body through its boundary (Dirichlet, flux and convection), both in W over the full
    revolution; in a steady state they are equal, and generated_heat_rate equals the
    eddy-current ``joule_power``.
    """

    eddy_current: AxisymmetricEddyCurrentResult
    thermal: AxisymmetricSteadyHeatResult
    generated_heat_rate: float
    outward_heat_rate: float

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "heat rates"
    UNITS = MappingProxyType({"generated_heat_rate": "W", "outward_heat_rate": "W"})


def _agree(actual, expected, name, scale):
    if not (np.isfinite(actual) and np.isfinite(expected) and np.isfinite(scale)):
        raise ValueError(f"{name} must be finite")
    if abs(actual - expected) > 1e-10 * max(abs(expected), scale, np.finfo(float).tiny):
        raise ValueError(f"{name} disagrees with the integrated eddy-current loss")


def _owned(result):
    """A deep copy whose arrays keep the read-only contract of the public result."""
    owned = copy.deepcopy(result)
    for value in [*vars(owned).values(), owned.mesh.nodes, owned.mesh.triangles, owned.mesh.regions,
                  *owned.mesh.boundary.values(), *owned.mesh.boundary_edges.values()]:
        if isinstance(value, np.ndarray):
            value.setflags(write=False)
    return owned


def solve_steady_induction_heat(mesh, *, eddy_current_result, thermal_conductivity, prescribed_temperature,
                                inward_heat_flux=None, convection=None):
    """Heat a body by its axisymmetric eddy-current loss, without iteration, in SI.

    First call ``galerkin.eddy_current_axisymmetric.solve_axisymmetric_eddy_current``, then pass
    its result here with the same mesh (coordinates (r, z) in metres; an exactly matching copy is
    accepted). Its ``joule_power_density`` is the element heat source; nothing is interpolated or
    averaged, and a mesh with other coordinates, connectivity or regions is refused.
    thermal_conductivity: k > 0 in W/(m K), a scalar or {region name: k} over every region (air
    and coils included: the heat equation is solved on the whole mesh).
    prescribed_temperature: {node index: K}; inward_heat_flux: {edge tag: W/m^2, positive in};
    convection: {edge tag: (h W/(m^2 K), ambient K)}; as ``galerkin.thermal.solve_steady_heat``
    with coordinate_system="axisymmetric". Untagged edges off the axis are insulated; the axis
    is a symmetry line.

    Returns a SteadyInductionHeatResult (W over the full revolution). A str for a quantity raises
    TypeError (SI numbers only).
    """
    outward_flux = outward_from_inward(inward_heat_flux, "inward_heat_flux")   # a non-mapping: ValueError
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(eddy_current_result, AxisymmetricEddyCurrentResult):
        raise ValueError("eddy_current_result must be an AxisymmetricEddyCurrentResult")
    eddy = _owned(eddy_current_result)
    # The loss lives on the eddy-current mesh; the identity transfer refuses any other thermal mesh.
    loss = Field(eddy.mesh, eddy.joule_power_density, location="element", unit="W/m^3",
                 name="element heat source")
    loss = transfer(loss, mesh, message=MESH_MISMATCH)
    source = ElementHeatSource(mesh, loss.values)
    if np.any(source.values < 0):
        raise ValueError("the eddy-current loss density must be nonnegative")
    # galerkin's own caller: the private outward-form heat solve (the public flux negated once above).
    heat = solve_steady_heat_outward(copy.deepcopy(mesh), conductivity=thermal_conductivity,
                                     dirichlet=prescribed_temperature, heat_source=source,
                                     outward_flux=outward_flux, convection=convection,
                                     coordinate_system="axisymmetric")
    refuse_live(heat.temperature, "solve_steady_induction_heat thermal inputs")
    power = float(np.sum(heat.generated_heat_rate))
    _agree(power, eddy.joule_power, "the generated heat rate", 0.0)
    boundary = (-heat.reaction_heat_rate + heat.outward_prescribed_heat_rate + heat.outward_convective_heat_rate)
    scale = float(np.sum(abs(heat.reaction_heat_rate) + abs(heat.outward_prescribed_heat_rate)
                         + abs(heat.outward_convective_heat_rate)))
    outward = float(np.sum(boundary))
    _agree(outward, power, "the outward heat rate", scale)
    return SteadyInductionHeatResult(eddy, heat, power, outward)
