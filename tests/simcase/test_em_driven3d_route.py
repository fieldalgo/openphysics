# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d`` through the document route: the meshes, fixed before the kind exists and before any solve.

Registration v2 of the em.driven3d validation: one box component [0, a] x [0, b] x [0, L] m with a = 0.02,
b = 0.01, L = 0.04, boundary selections "port_in" (z = 0), "port_out" and "end" (z = L), background
physmat:vacuum, meshed by the document's ``mesh.element_size`` h = a / (2 m), m = 1, 2, 4, 8 (order 1 uses
m = 2, 4, 8 and order 2 m = 1, 2, 4). geometry_engine3d meshes are unstructured, so the canonical hash of
every level is recorded here before any solve. The kind does not exist yet: the hashes come from a document
with the same geometry, selections and mesh slot typed as ``em.cavity3d`` (the mesh does not depend on the
physics entry; whole-face selections leave the mesh unchanged). Once the kind exists, its criterion 1 test
asserts that each ``em.driven3d`` document meshes to these hashes before it solves.

The measured h of a level (its largest tetrahedron edge, used for the orders) is recorded beside its hash.

Revision of the registration before any result (2026-12-09, criterion 5): the driven field is one field per
driven port, so the VTU arrays are named E_re_<port> and E_im_<port>, <port> being the document's port name,
and the port order is written in the FieldData conventions. A port name with a character outside letters,
digits, "_", "-" and "." cannot name a VTU array and is refused before meshing (E-CONTRACT), not replaced.
"""

import copy
import hashlib

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import build_mesh3d  # noqa: E402

A, B, L = 0.02, 0.01, 0.04
SELECTIONS = {"port_in": {"boundary": "domain.z0"}, "port_out": {"boundary": "domain.z1"},
              "end": {"boundary": "domain.z1"}}
LEVELS = {1: (2, 4, 8), 2: (1, 2, 4)}

# m -> (canonical SHA-256, nodes, tetrahedra, measured h = largest edge in m)
MESHES = {1: ("56b95cb0e04ec3326381fb794f476f933091d43c2a5f210e299a2608e6d2f60b", 60, 104, 0.013626893517694208),
          2: ("303974571bd6615cb0b6340adec0ca47ff81ee6479ff712fe038e9a2fd42c6c1", 227, 637, 0.00862264009140004),
          4: ("b514b850bfbf883175c01b270f5f8877603af949336814e6750545854cf87028", 1027, 3690, 0.005278576789671066),
          8: ("3667c0a3ad0b31c54da9085c4b5aeb2961dada350f75dc89836a4e988db41de0", 5531, 23832,
              0.002776512370093747)}


def element_size(m):
    return A / (2 * m)


def guide(physics, m):
    """The registered document: the box, its selections and the mesh slot, with the given physics entry."""
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": A, "ymin": 0, "ymax": B, "zmin": 0, "zmax": L},
            "background": {"material": "physmat:vacuum"}, "features": [], "selections": copy.deepcopy(SELECTIONS)}
    return {"openphysics": "0.3", "name": "rectangular guide", "geometry": {"version": 1, "components": {"guide": comp}},
            "materials": {}, "physics": {"em1": physics}, "mesh": {"element_size": f"{element_size(m)!r} m"}}


def cavity_typed(m):
    return guide({"type": "em.cavity3d", "search": "near_target", "mode_count": 1, "boundary": "pec",
                  "target_frequency": "10 GHz"}, m)


def canonical_sha256(mesh):
    """Each tetrahedron's vertices sorted by (x, y, z), rows sorted, (T, 12) float64 C-contiguous SHA-256."""
    p = mesh.nodes[mesh.tets[:, :4]]
    rows = sorted(tuple(c for v in sorted(map(tuple, t)) for c in v) for t in p)
    return hashlib.sha256(np.ascontiguousarray(np.array(rows, dtype=np.float64)).tobytes()).hexdigest()


def measured_h(mesh):
    p = mesh.nodes[mesh.tets]
    edges = p[:, [0, 0, 0, 1, 1, 2]] - p[:, [1, 2, 3, 2, 3, 3]]
    return float(np.linalg.norm(edges, axis=2).max())


@pytest.mark.parametrize("m", [1, 2, 4])
def test_registered_meshes(m):
    mesh = build_mesh3d(cavity_typed(m)).mesh
    assert (canonical_sha256(mesh), mesh.num_nodes, mesh.num_tets, measured_h(mesh)) == MESHES[m]


@pytest.mark.slow
def test_registered_mesh_finest():
    mesh = build_mesh3d(cavity_typed(8)).mesh
    assert (canonical_sha256(mesh), mesh.num_nodes, mesh.num_tets, measured_h(mesh)) == MESHES[8]


def test_levels_cover_the_registration():
    assert sorted({m for ms in LEVELS.values() for m in ms}) == sorted(MESHES)


# ---------------------------------------------------------------- the kind's unknown-count limit (E-MESH-COUNT)
# The exact free unknowns of the registered levels (order 1 at m = 2, 4, 8 and order 2 at m = 1, 2, 4 are the
# registered ones; the others are counted for the record), from the mesh alone, before any assembly.
FREE_UNKNOWNS = {1: {1: 57, 2: 555, 4: 3545, 8: 24772}, 2: {1: 438, 2: 3404, 4: 20822, 8: 140750}}


def driven(m, element_order):
    return guide({"type": "em.driven3d", "frequency": "10 GHz", "ports": ["port_in", "port_out"],
                  "element_order": element_order}, m)


def driven_mesh(m, element_order):
    from simcase import Document, em_driven3d
    from simcase import thermal3d as t3
    doc = Document.from_dict(driven(m, element_order))
    doc.validate()
    mesh, _route, built = t3.build(doc)
    return em_driven3d.solver_call(doc, mesh, built)


@pytest.mark.parametrize("element_order", [1, 2])
@pytest.mark.parametrize("m", [1, 2, 4])
def test_free_unknowns_of_the_registered_levels(m, element_order):
    from simcase import em_driven3d
    mesh, kwargs, _tags = driven_mesh(m, element_order)
    assert em_driven3d.check_size(mesh, kwargs) == FREE_UNKNOWNS[element_order][m]


@pytest.mark.slow
@pytest.mark.parametrize("element_order", [1, 2])
def test_free_unknowns_of_the_finest_level(element_order):
    from simcase import em_driven3d
    mesh, kwargs, _tags = driven_mesh(8, element_order)
    count = em_driven3d.free_unknowns(mesh, kwargs["port_faces"], element_order)
    assert count == FREE_UNKNOWNS[element_order][8]
    assert (count <= em_driven3d.MAXIMUM_UNKNOWNS[element_order]) == (element_order == 1)


@pytest.mark.parametrize("element_order", [1, 2])
@pytest.mark.parametrize("m", [1, 2])
def test_free_unknowns_equal_the_solver_free_block(m, element_order):
    from galerkin import maxwell3d
    from simcase import em_driven3d
    mesh, kwargs, _tags = driven_mesh(m, element_order)
    free = maxwell3d._setup(mesh, kwargs["frequency"], kwargs["relative_permittivity"], kwargs["port_faces"],
                            kwargs["absorbing_faces"], element_order)[6]
    assert em_driven3d.free_unknowns(mesh, kwargs["port_faces"], element_order) == len(free)


@pytest.mark.parametrize("element_order", [1, 2])
def test_a_mesh_over_the_limit_is_refused_before_the_solve(monkeypatch, element_order):
    """Toy limits one below and at the m = 1 count: over it the document is refused by name and the solver is
    never called; at it the check passes and the solver is reached."""
    from galerkin import maxwell3d
    from simcase import Document, DocumentError, em_driven3d

    class Reached(Exception):
        pass

    def solver(*args, **kwargs):
        raise Reached
    monkeypatch.setattr(maxwell3d, "scattering_matrix_3d", solver)
    count = FREE_UNKNOWNS[element_order][1]
    monkeypatch.setitem(em_driven3d.MAXIMUM_UNKNOWNS, element_order, count - 1)
    with pytest.raises(DocumentError) as err:
        em_driven3d.run(Document.from_dict(driven(1, element_order)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert f"{count:,} free unknowns at element_order {element_order}" in str(err.value)
    monkeypatch.setitem(em_driven3d.MAXIMUM_UNKNOWNS, element_order, count)
    with pytest.raises(Reached):
        em_driven3d.run(Document.from_dict(driven(1, element_order)), verbose=False)
