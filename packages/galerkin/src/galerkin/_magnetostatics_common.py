# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 2D magnetostatics and eddy-current solvers share: the input checks of permeability,
conductors and flux walls, and the P1/P2 field space.

Package-private: galerkin.magnetostatics and galerkin.eddy_current import these names so that
neither reads the other's private helpers. Moved unchanged from galerkin.magnetostatics.
"""
from collections.abc import Mapping, Sequence

import numpy as np

from .core.checks import real_array
from .core.triangles import triangle_geometry
from .mesh import refuse_untagged
from ._public import refuse_text
from . import _electrostatics_p2 as p2


def positive_real(value, name):
    if isinstance(value, (complex, np.complexfloating)) or np.iscomplexobj(value):
        raise ValueError(f"{name} must be real: a complex permeability (loss) is outside linear magnetostatics")
    number = real_array(value, name)
    if number.shape != ():
        raise ValueError(f"{name} must be a scalar")
    if not number > 0:
        raise ValueError(f"{name} must be strictly positive")
    return float(number)


def check_element_order(value):
    if isinstance(value, (bool, np.bool_)) or value not in (1, 2):
        raise ValueError("element_order must be 1 (linear P1) or 2 (quadratic P2)")
    return int(value)


def field_space(mesh, element_order, curved_edges):
    """None for P1, or the P2 space (curved by curved_edges) for element_order=2."""
    if check_element_order(element_order) == 1:
        if curved_edges is not None:
            raise ValueError("curved_edges needs element_order=2")
        return None
    triangle_geometry(mesh)
    return p2.curve(p2.space(mesh), mesh, curved_edges)


def region_ids(mesh):
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("a region table needs a mesh with regions and region_names")
    return np.asarray(mesh.regions, dtype=int), list(mesh.region_names)


def relative_permeability(mesh, value, nonlinear=()):
    """(M,) positive real relative permeability from a scalar or an exact region-name table; the regions
    named in ``nonlinear`` (magnetic_material) are left out of the table and get 1 here."""
    if isinstance(value, Mapping):
        regions, names = region_ids(mesh)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value and n not in nonlinear]
        if unknown or missing:
            raise ValueError("relative_permeability regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        refuse_untagged(regions)
        table = np.array([1.0 if n in nonlinear else positive_real(value[n], f"relative_permeability in region {n!r}")
                          for n in names])
        return table[regions]
    if isinstance(value, np.ndarray) and value.ndim > 0:
        raise ValueError("relative_permeability must be a scalar or a region-name table, not an element array")
    return np.full(len(mesh.triangles), positive_real(value, "relative_permeability"))


def conductor_elements(mesh, selection, name):
    """Sorted element ids of a conductor: a region name, a sequence of region names or element ids."""
    if isinstance(selection, str):
        selection = [selection]
    if isinstance(selection, Sequence) and selection and all(isinstance(s, str) for s in selection):
        regions, names = region_ids(mesh)
        unknown = [s for s in selection if s not in names]
        if unknown:
            raise ValueError(f"conductor {name!r} names regions {unknown} that are not in mesh.region_names")
        ids = np.flatnonzero(np.isin(regions, [names.index(s) for s in selection]))
    else:
        raw = np.asarray(selection)
        if raw.dtype.kind not in "iu" or raw.ndim != 1:
            raise ValueError(f"conductor {name!r} must be given by region names or a 1-D array of element ids")
        ids = np.unique(raw.astype(int))
        if len(ids) != len(raw):
            raise ValueError(f"conductor {name!r} repeats an element id")
        if len(ids) and (ids[0] < 0 or ids[-1] >= len(mesh.triangles)):
            raise ValueError(f"conductor {name!r} has element ids outside the mesh")
    if not len(ids):
        raise ValueError(f"conductor {name!r} has no elements")
    return ids


def conductor_sets(mesh, conductors, with_current):
    """{name: (element ids, current)}; conductors must not share elements."""
    if conductors is None:
        return {}
    if not isinstance(conductors, Mapping) or not all(isinstance(k, str) for k in conductors):
        raise ValueError("conductors must map conductor names to " +
                         ("(region names or element ids, current)" if with_current else "region names or element ids"))
    sets, owner = {}, {}
    for name, spec in conductors.items():
        if with_current:
            if not isinstance(spec, tuple) or len(spec) != 2:
                raise ValueError(f"conductor {name!r} must be (region names or element ids, current in A)")
            selection, current = spec
            refuse_text(f"current of conductor {name!r}", current)     # the selection may name regions
            current = float(real_array(current, f"current of conductor {name!r}"))
        else:
            selection, current = spec, 1.0
        ids = conductor_elements(mesh, selection, name)
        for e in ids:
            if int(e) in owner:
                raise ValueError(f"conductors {owner[int(e)]!r} and {name!r} overlap (they share element {int(e)})")
            owner[int(e)] = name
        sets[name] = (ids, current)
    return sets


def prescribed_potential(mesh, data, axisymmetric, space=None):
    """{dof: A} of prescribed_magnetic_vector_potential ({tag: Wb/m or callback (x, y) -> Wb/m}); with a P2
    ``space`` an edge tag also holds its edges' midpoint dofs (a callback is read at the midpoint, on the
    circle for a curved edge) and a node tag every edge between two of its nodes."""
    if data is None:
        return {}
    if not isinstance(data, Mapping):
        raise ValueError("prescribed_magnetic_vector_potential must map boundary edge or node tags to values")
    held = {}
    nodes = mesh.nodes
    points = nodes if space is None else np.concatenate([nodes, nodes[space.edges].mean(axis=1)])
    if space is not None and space.moved:
        for dof, point in space.moved.items():
            points[dof] = point
    for tag, value in data.items():
        if tag in mesh.boundary_edges:
            edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            ids = np.unique(edges)
            if axisymmetric and len(edges) and np.all(nodes[edges, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
            if space is not None and len(edges):
                ids = np.concatenate([ids, [space.edge_dof[(int(a), int(b))] for a, b in np.sort(edges, axis=1)]])
        elif tag in mesh.boundary:
            ids = np.unique(np.asarray(mesh.boundary[tag], dtype=int))
            if axisymmetric and len(ids) and np.all(nodes[ids, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
            if space is not None and len(ids):
                ids = p2.extend(space, ids)
        else:
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} is not a tag of "
                             "mesh.boundary_edges or mesh.boundary")
        if not len(ids):
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} has no nodes")
        if callable(value):
            values = real_array(value(points[ids, 0], points[ids, 1]), f"prescribed_magnetic_vector_potential[{tag!r}]")
            values = np.broadcast_to(values, ids.shape)
        else:
            values = np.full(len(ids), float(real_array(value, f"prescribed_magnetic_vector_potential[{tag!r}]")))
        for i, v in zip(ids, values):
            i = int(i)
            if i in held and held[i] != v:
                raise ValueError(f"prescribed_magnetic_vector_potential gives node {i} two values")
            held[i] = float(v)
    return held
