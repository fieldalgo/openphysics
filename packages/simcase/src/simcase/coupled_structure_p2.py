# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.thermoelastic3d`` at ``element_order`` 2 in a multiphysics document: the structure of a coupled chain on ten-node
tetrahedra, the same mesh with a node on every edge.

The temperature and the force of a fluid come on the four-node mesh of the coupling. A heat solve whose own temperature is
quadratic (``thermal.conjugate3d``) also gives the values at the edge midpoints (``TenNodeTemperature``), and a flow the forces
there (``fluid_load3d``); without them the temperature is linear between the vertices. The solver is
``galerkin.solve_thermoelasticity_3d``, as in the kind's own documents. See docs/packages/simcase/multiphysics_document.md.
"""
from __future__ import annotations

import time

import numpy as np
from galerkin.coupling import Field

from . import _small_strain, fluid_load3d, mesh3d_locking
from . import mechanics3d as m3
from . import thermal3d as t3


class TenNodeTemperature(Field):
    """The node temperatures of a mesh as ``galerkin.coupling.Field`` holds them, with those of a quadratic temperature at edge
    midpoints: ``ends`` (E, 2), pairs of nodes of the mesh, and ``midpoints`` (E,) in K. ``galerkin.coupling.transfer`` gives the
    plain field; a coupling (``multiphysics._transfer``) keeps the midpoints."""

    def __init__(self, mesh, values, ends, midpoints, *, unit="K", name="temperature"):
        super().__init__(mesh, values, location="node", unit=unit, name=name)
        ends, midpoints = np.array(ends, dtype=np.int64).reshape(-1, 2), np.array(midpoints, dtype=float)
        if midpoints.shape != (len(ends),) or not np.all(np.isfinite(midpoints)):
            raise ValueError("the midpoint temperatures must be finite, one for each edge")
        for key, array in (("ends", ends), ("midpoints", midpoints)):
            array.setflags(write=False)
            object.__setattr__(self, key, array)

    def transferred(self, mesh, *, regions=True, message="field mesh does not match"):
        """The same values on ``mesh``, which must be this field's mesh."""
        return TenNodeTemperature(mesh, self.on_mesh(mesh, regions=regions, message=message), self.ends, self.midpoints,
                                  unit=self.unit)


def quadratic_temperature(result, part, kept) -> TenNodeTemperature:
    """The quadratic temperature of a ``thermal.conjugate3d`` result on ``part``, whose nodes are the nodes ``kept`` of its mesh."""
    temperature, n = np.asarray(result.heat.temperature, dtype=float), len(result.mesh.nodes)
    to_part = np.full(n, -1)
    to_part[kept] = np.arange(len(kept))
    ends = to_part[np.asarray(result.heat.edges, dtype=np.int64)]
    inside = (ends >= 0).all(axis=1)
    return TenNodeTemperature(part, temperature[kept], ends[inside], temperature[n:][inside])


def at_edges(quadratic, ends):
    """The node of ``quadratic`` on each edge given by its two vertices (E, 2); -1 where the mesh has no such edge."""
    n = np.int64(quadratic.linear_mesh.num_nodes)

    def key(pairs):
        pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=1)
        return pairs[:, 0]*n + pairs[:, 1]
    own = key(quadratic.edges)
    order = np.argsort(own, kind="stable")
    wanted = key(ends)
    at = order[np.minimum(np.searchsorted(own[order], wanted), len(own) - 1)]
    return np.where(own[at] == wanted, n + at, -1)


def temperatures(field, quadratic):
    """(ten-node temperatures, whether the heat solve gave those at the midpoints): a linear temperature has the mean of an edge's
    two vertices at its midpoint."""
    at = np.asarray(field.values, dtype=float)
    out = np.concatenate([at, at[np.asarray(quadratic.edges)].mean(axis=1)])
    if not isinstance(field, TenNodeTemperature):
        return out, False
    node = at_edges(quadratic, field.ends)
    found = node >= 0
    if len(np.unique(node[found])) != len(quadratic.edges):
        raise RuntimeError("the quadratic temperature does not reach every edge of the structure")
    out[node[found]] = field.midpoints[found]
    return out, True


class CoupledThermoelastic3DP2RunResult(m3.CoupledThermoelastic3DRunResult):
    """``CoupledThermoelastic3DRunResult`` at element_order 2: every node array holds the ten-node dofs of ``quadratic`` (the
    mesh's nodes, then one node per edge) and ``tetrahedra`` is (T, 10). ``temperature`` is what the solid was given there."""

    field_layout = m3.FIELD_LAYOUT_COUPLED_P2

    def __init__(self, *args, quadratic, quadratic_temperature, **kwargs):
        super().__init__(*args, **kwargs)
        self.quadratic, self.quadratic_temperature = quadratic, quadratic_temperature

    @property
    def node_coordinates(self):
        return self.quadratic.nodes

    @property
    def tetrahedra(self):
        return self.quadratic.tets

    _faces = m3.Mechanics3DP2RunResult._faces
    _support_points = m3.Mechanics3DP2RunResult._support_points
    _support_shares = m3.Mechanics3DP2RunResult._support_shares

    def arrays(self) -> dict:
        out = super().arrays()
        out.update({"node_coordinates": np.asarray(self.quadratic.nodes, dtype=float),
                    "tetrahedra": np.asarray(self.quadratic.tets, dtype=np.int64)})
        return out

    def summary(self) -> dict:
        result = super().summary()
        result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["temperature_between_vertices"] = "quadratic" if self.quadratic_temperature else "linear"
        return result


def solve(doc, mesh, route, built, t_mesh, verbose, field, how, force=None):
    """``mechanics3d._solve_given`` on the ten-node mesh of ``mesh``. ``field`` is the coupled temperature, ``force`` the force of
    a fluid or None."""
    from galerkin import QuadraticMesh3D

    from .thermal import hottest_lines, in_celsius, log_lines_03
    name = doc.sole_physics()[0]
    whole = built.whole if isinstance(built, m3.SolidPart) else (mesh, route, built)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, *whole))
    t0 = time.perf_counter()
    quadratic = QuadraticMesh3D(mesh)
    m3.check_size(mesh, quadratic=quadratic)
    at_vertices = m3.support_inputs(doc, mesh, built)[0]
    m3.check_rigid_motions(doc, mesh, at_vertices, route)                                 # the rank is that of the vertex pairs
    fixed, supports, axes = m3.support_inputs(doc, mesh, built, quadratic)
    mesh3d_locking.warn(doc, quadratic, fixed)
    temperature, quadratic_temperature = temperatures(field, quadratic)
    mech_kwargs = m3.mechanics_inputs(doc, mesh, fixed)
    load = None if force is None else fluid_load3d.load(mesh, force, float(
        doc.si["physics"][name].get(fluid_load3d.LEVEL, 0.0)), m3.INTERFACE, quadratic)
    if load is not None:
        mech_kwargs["traction"] = load.traction
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    coldest = float(np.min(temperature))
    if coldest < 0:
        m3._refuse(f"physics.{name}: the coupled temperature falls to {coldest:.6g} K, below 0 K; check the physics that "
                   "gives it", f"physics.{name}", "E-DOMAIN")
    solid = m3._elastic_p2(doc, mesh, quadratic, fixed, mech_kwargs, temperature, np.asarray(field.values), how)
    result = CoupledThermoelastic3DP2RunResult(doc, mesh, temperature, solid, route, supports,
                                               {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, axes, quadratic=quadratic,
                                               quadratic_temperature=quadratic_temperature)
    if load is not None:                # the stretching of a thin wall, judged on the mesh's own nodes
        _small_strain.note_stretching(doc, mesh, np.asarray(solid.displacement)[:mesh.num_nodes],
                                      {**mech_kwargs, "prescribed_displacement": at_vertices},
                                      direct_fallback=m3.direct_fallback(mesh))
        result.fluid_load = load.summary(fluid_load3d.check_deformation(doc, name, mesh, load, solid.displacement))
    i = result.maximum_displacement_node
    printed = [doc.summary(),
               f"element_order 2: {quadratic.num_nodes} ten-node dofs; the temperature is "
               f"{'quadratic' if quadratic_temperature else 'linear'} between the vertices",
               f"temperature (coupled): {temperature.min():.12g} K to {temperature.max():.12g} K" + in_celsius(doc, temperature),
               *hottest_lines(doc, result.hottest_by_region()),
               *([] if load is None else [load.line()]),
               f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}; "
               f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa",
               *m3.rounding_lines(m3.rounding_summary([solid])),
               *m3.solver_lines(m3.solver_report(doc, solid))]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result
