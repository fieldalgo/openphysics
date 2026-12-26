# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupling layer: mesh identity, node/element fields, same-mesh transfer, one-way chains."""
import copy

import numpy as np
import pytest

from galerkin.coupling import Field, MeshSignature, OneWayChain, transfer
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh


def region_mesh():
    mesh = rectangle_mesh(1., 1., 2, 2)
    mesh.regions = np.zeros(mesh.num_triangles, dtype=int)
    mesh.region_names = ["solid"]
    return mesh


def changed(mesh, change):
    other = copy.deepcopy(mesh)
    if change == "coordinates":
        other.nodes *= 2
    elif change == "cell_order":
        other.triangles = other.triangles[::-1].copy()
    elif change == "node_order":
        other.triangles = np.roll(other.triangles, 1, axis=1)
    elif change == "regions":
        other.regions[0] = 1
    elif change == "names":
        other.region_names = ["different"]
    elif change == "no_regions":
        other.regions = None
        other.region_names = None
    return other


def test_signature_matches_equal_copy_and_ignores_boundary_tags():
    mesh = region_mesh()
    signature = MeshSignature(mesh)
    other = copy.deepcopy(mesh)
    other.boundary = {}
    other.boundary_edges = {}
    assert signature.matches(other)
    assert signature.matches(other, regions=False)


@pytest.mark.parametrize("change", ["coordinates", "cell_order", "node_order"])
def test_signature_rejects_geometry_or_ordering(change):
    mesh = region_mesh()
    other = changed(mesh, change)
    assert not MeshSignature(mesh).matches(other)
    assert not MeshSignature(mesh).matches(other, regions=False)


@pytest.mark.parametrize("change", ["regions", "names", "no_regions"])
def test_signature_regions_compared_only_when_asked(change):
    mesh = region_mesh()
    other = changed(mesh, change)
    assert not MeshSignature(mesh).matches(other)
    assert MeshSignature(mesh).matches(other, regions=False)


def test_signature_owns_read_only_copies():
    mesh = region_mesh()
    signature = MeshSignature(mesh)
    mesh.nodes *= 2
    mesh.regions[0] = 1
    assert not signature.matches(mesh, regions=False)
    for value in (signature.nodes, signature.triangles, signature.regions):
        with pytest.raises(ValueError):
            value[0] = 0
    assert signature.region_names == ("solid",)


@pytest.mark.parametrize("location,count", [("node", "num_nodes"), ("element", "num_triangles")])
def test_field_owned_float64_read_only(location, count):
    mesh = region_mesh()
    values = np.arange(getattr(mesh, count))
    field = Field(mesh, values, location=location, unit="K")
    values[:] = 7
    assert field.values.dtype == np.float64
    np.testing.assert_array_equal(field.values, np.arange(getattr(mesh, count)))
    with pytest.raises(ValueError):
        field.values[0] = 1.
    assert (field.location, field.unit) == (location, "K")
    assert field.on_mesh(copy.deepcopy(mesh)) is field.values


@pytest.mark.parametrize("bad", [[1.], [np.nan] * 9, [np.inf] * 9, [1j] * 9,
                                 [True] * 9, ["1"] * 9, np.ones((9, 1))])
def test_field_rejects_invalid_values(bad):
    with pytest.raises(ValueError, match=r"^node field must be finite real shape \(N,\)$"):
        Field(region_mesh(), bad, location="node", unit="K")
    with pytest.raises(ValueError, match=r"^my source must be finite real shape \(M,\)$"):
        Field(region_mesh(), bad[:8] if len(bad) == 9 else bad, location="element", unit="W/m^3",
              name="my source")


def test_field_rejects_overflow_location_unit_and_mesh():
    mesh = region_mesh()
    huge = np.longdouble("1e400")
    if np.isfinite(huge):
        with pytest.warns(RuntimeWarning), pytest.raises(ValueError, match="^node field exceeds floating-point range$"):
            Field(mesh, np.full(mesh.num_nodes, huge), location="node", unit="K")
    with pytest.raises(ValueError, match="location"):
        Field(mesh, np.ones(mesh.num_nodes), location="edge", unit="K")
    for unit in ("", None, 1):
        with pytest.raises(ValueError, match="unit"):
            Field(mesh, np.ones(mesh.num_nodes), location="node", unit=unit)
    with pytest.raises(ValueError, match="galerkin.mesh.Mesh"):
        Field(object(), [1., 2., 3.], location="node", unit="K")


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_field_refuses_live_values(library):
    module = pytest.importorskip(library)
    mesh = region_mesh()
    if library == "jax":
        values = module.numpy.ones(mesh.num_nodes)
    else:
        values = module.ones(mesh.num_nodes, dtype=module.float64)
    with pytest.raises(TypeError, match="^temperature: .*NumPy"):
        Field(mesh, values, location="node", unit="K", name="temperature")


def test_on_mesh_uses_caller_message():
    mesh = region_mesh()
    field = Field(mesh, np.ones(mesh.num_triangles), location="element", unit="W/m^3")
    with pytest.raises(ValueError, match="^source mesh differs$"):
        field.on_mesh(changed(mesh, "names"), message="source mesh differs")
    np.testing.assert_array_equal(field.on_mesh(changed(mesh, "names"), regions=False),
                                  np.ones(mesh.num_triangles))


def test_transfer_is_identity_on_same_mesh():
    mesh = region_mesh()
    field = Field(mesh, np.linspace(300., 310., mesh.num_nodes), location="node", unit="K")
    target = copy.deepcopy(mesh)
    moved = transfer(field, target)
    assert moved.values.tobytes() == field.values.tobytes()
    assert (moved.location, moved.unit) == ("node", "K")
    assert moved.signature.matches(target)


def test_transfer_without_regions_binds_to_target_regions():
    mesh = region_mesh()
    field = Field(mesh, np.ones(mesh.num_nodes), location="node", unit="K")
    target = changed(mesh, "regions")
    moved = transfer(field, target, regions=False)
    assert moved.signature.matches(target)
    assert not moved.signature.matches(mesh)


@pytest.mark.parametrize("change", ["coordinates", "cell_order", "node_order", "regions", "names"])
def test_transfer_refuses_different_mesh(change):
    mesh = region_mesh()
    field = Field(mesh, np.ones(mesh.num_triangles), location="element", unit="W/m^3")
    with pytest.raises(ValueError, match="does not match"):
        transfer(field, changed(mesh, change))
    with pytest.raises(ValueError, match="Field"):
        transfer(np.ones(mesh.num_triangles), mesh)


class StageError(ValueError):
    def __init__(self, stage, exc, **context):
        self.stage = stage
        self.context = context
        super().__init__(f"[{stage}] {exc}")


def test_chain_records_completed_stages_in_order():
    chain = OneWayChain(StageError)
    with chain.stage("heat"):
        pass
    with chain.stage("mechanics", time_index=3):
        pass
    assert chain.completed == ("heat", "mechanics")


def test_chain_failure_carries_stage_context_and_cause():
    chain = OneWayChain(StageError)
    with chain.stage("heat"):
        pass
    cause = KeyError("node 4")
    with pytest.raises(StageError, match=r"^\[transfer\] 'node 4'$") as caught:
        with chain.stage("transfer", time_index=2, time_s=.5):
            raise cause
    assert caught.value.stage == "transfer"
    assert caught.value.context == {"time_index": 2, "time_s": .5}
    assert caught.value.__cause__ is cause
    assert chain.completed == ("heat",)


def test_chain_requires_error_factory():
    with pytest.raises(ValueError, match="error"):
        OneWayChain(None)


# Tetrahedral meshes (galerkin.mesh3d.Mesh3D). The tests above are those of triangle meshes, kept as they were.

def solid_mesh():
    mesh = box_mesh(.02, .01, .005, 2, 1, 1)             # metres; 12 nodes, 12 tetrahedra, one region
    mesh.regions = np.zeros(mesh.num_tets, dtype=int)
    mesh.region_names = ["solid"]
    return mesh


def changed3d(mesh, change):
    other = copy.deepcopy(mesh)
    if change == "coordinates":                          # one coordinate, by the smallest step a float can take
        other.nodes[3, 1] = np.nextafter(other.nodes[3, 1], np.inf)
    elif change == "cell_order":
        other.tets = other.tets[::-1].copy()
    elif change == "node_order":
        other.tets = np.roll(other.tets, 2, axis=1)      # an even permutation: the same tetrahedra, renumbered
    elif change == "regions":
        other.regions[0] = 1
        other.region_names = ["solid", "other"]
    elif change == "names":
        other.region_names = ["different"]
    elif change == "no_regions":
        other.regions = None
        other.region_names = None
    return other


def test_a_tetrahedral_signature_matches_an_equal_copy_and_ignores_the_face_tags():
    mesh = solid_mesh()
    signature = MeshSignature(mesh)
    assert signature.triangles is None and signature.tets.shape == (mesh.num_tets, 4)
    assert MeshSignature(region_mesh()).tets is None
    other = copy.deepcopy(mesh)
    other.boundary = {}
    other.tagged_faces = {}
    assert signature.matches(other)
    assert signature.matches(other, regions=False)
    with pytest.raises(ValueError):
        signature.tets[0, 0] = 1


def test_a_tetrahedral_signature_holds_nodes_tetrahedra_and_regions_and_nothing_else():
    """Not in the signature: the node sets and faces of the boundary names, the faces between regions and their
    names, and the named faces inside. Each physics names its own faces on the shared mesh."""
    mesh = solid_mesh()
    signature = MeshSignature(mesh)
    face = np.array([[0, 1, 2]])
    for name, value in (("boundary", {"inlet": np.array([0, 1])}), ("tagged_faces", {"inlet": face}),
                        ("interfaces", {(0, 1): face}), ("interface_names", {(0, 1): "seam"}),
                        ("interior_faces", {"plate": face})):
        other = copy.deepcopy(mesh)
        assert hasattr(other, name)
        setattr(other, name, value)
        assert signature.matches(other), name
        assert Field(mesh, np.ones(mesh.num_nodes), location="node", unit="K").on_mesh(other) is not None
    renamed = copy.deepcopy(mesh)
    renamed.region_names = ["another name"]               # the same region indices under another name
    assert not signature.matches(renamed)
    assert signature.matches(renamed, regions=False)


def test_a_tetrahedral_signature_and_field_are_copies_that_cannot_be_written():
    mesh = solid_mesh()
    as_built = copy.deepcopy(mesh)
    values = np.linspace(300., 310., mesh.num_nodes)
    field = Field(mesh, values, location="node", unit="K")
    kept = field.values.copy()
    # the mesh and the values the field was built from change afterwards
    mesh.nodes[0, 0] += 1.
    mesh.tets[0] = mesh.tets[0][::-1]
    mesh.regions[0] = 7
    mesh.region_names.append("added")
    values[:] = 0.
    assert field.signature.matches(as_built)              # still the mesh it was built on
    assert not field.signature.matches(mesh)              # and not what that mesh has become
    np.testing.assert_array_equal(field.values, kept)
    for stored in (field.signature.nodes, field.signature.tets, field.signature.regions, field.values):
        assert not stored.flags.writeable
        with pytest.raises(ValueError):
            stored[0] = 0
    assert field.signature.region_names == ("solid",)


@pytest.mark.parametrize("change", ["coordinates", "cell_order", "node_order"])
def test_a_tetrahedral_signature_rejects_geometry_or_ordering(change):
    mesh = solid_mesh()
    other = changed3d(mesh, change)
    assert not MeshSignature(mesh).matches(other)
    assert not MeshSignature(mesh).matches(other, regions=False)


@pytest.mark.parametrize("change", ["regions", "names", "no_regions"])
def test_a_tetrahedral_signature_compares_regions_only_when_asked(change):
    mesh = solid_mesh()
    other = changed3d(mesh, change)
    assert not MeshSignature(mesh).matches(other)
    assert MeshSignature(mesh).matches(other, regions=False)


@pytest.mark.parametrize("location", ["node", "element"])
def test_a_field_on_tetrahedra_holds_node_or_element_values(location):
    mesh = solid_mesh()
    count = mesh.num_nodes if location == "node" else mesh.num_tets
    values = np.arange(count, dtype=np.int64)
    field = Field(mesh, values, location=location, unit="K")
    assert field.values.dtype == np.float64 and field.values.shape == (count,)
    values[0] = 99
    assert field.values[0] == 0.
    with pytest.raises(ValueError):
        field.values[0] = 1.
    assert (field.location, field.unit) == (location, "K")
    assert field.on_mesh(copy.deepcopy(mesh)) is field.values


@pytest.mark.parametrize("bad", [[1.], [np.nan] * 12, [np.inf] * 12, [1j] * 12, [True] * 12, ["1"] * 12,
                                 np.ones((12, 1))])
def test_a_field_on_tetrahedra_rejects_invalid_values_with_the_same_words(bad):
    mesh = solid_mesh()                                  # 12 nodes and 12 tetrahedra
    with pytest.raises(ValueError, match=r"^node field must be finite real shape \(N,\)$"):
        Field(mesh, bad, location="node", unit="K")
    with pytest.raises(ValueError, match=r"^my source must be finite real shape \(M,\)$"):
        Field(mesh, bad, location="element", unit="W/m^3", name="my source")


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_a_field_on_tetrahedra_refuses_live_values(library):
    module = pytest.importorskip(library)
    mesh = solid_mesh()
    if library == "jax":
        values = module.numpy.ones(mesh.num_nodes)
    else:
        values = module.ones(mesh.num_nodes, dtype=module.float64)
    with pytest.raises(TypeError, match="^temperature: .*NumPy"):
        Field(mesh, values, location="node", unit="K", name="temperature")


@pytest.mark.parametrize("location", ["node", "element"])
def test_transfer_is_the_identity_on_the_same_tetrahedral_mesh(location):
    mesh = solid_mesh()
    count = mesh.num_nodes if location == "node" else mesh.num_tets
    field = Field(mesh, np.linspace(300., 310., count) / 3., location=location, unit="K")
    target = copy.deepcopy(mesh)
    moved = transfer(field, target)
    assert moved.values.tobytes() == field.values.tobytes()      # the same machine numbers: nothing is computed
    assert (moved.location, moved.unit) == (location, "K")
    assert moved.signature.matches(target)


@pytest.mark.parametrize("change", ["coordinates", "cell_order", "node_order", "regions", "names"])
def test_transfer_refuses_a_different_tetrahedral_mesh_with_the_callers_words(change):
    mesh = solid_mesh()
    field = Field(mesh, np.ones(mesh.num_tets), location="element", unit="W/m^3")
    with pytest.raises(ValueError, match="^field mesh does not match$"):
        transfer(field, changed3d(mesh, change))
    with pytest.raises(ValueError, match="^the heat mesh differs$"):
        transfer(field, changed3d(mesh, change), message="the heat mesh differs")


def test_transfer_without_regions_binds_to_the_target_tetrahedral_regions():
    mesh = solid_mesh()
    field = Field(mesh, np.ones(mesh.num_nodes), location="node", unit="K")
    target = changed3d(mesh, "regions")
    moved = transfer(field, target, regions=False)
    assert moved.signature.matches(target)
    assert not moved.signature.matches(mesh)


def test_a_field_keeps_to_its_own_kind_of_mesh():
    flat, solid = region_mesh(), solid_mesh()
    on_triangles = Field(flat, np.ones(flat.num_nodes), location="node", unit="K")
    on_tetrahedra = Field(solid, np.ones(solid.num_nodes), location="node", unit="K")
    # a triangle field refuses a tetrahedral mesh with the words it had before tetrahedra were taken
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh\.Mesh$"):
        on_triangles.on_mesh(solid)
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh\.Mesh$"):
        transfer(on_triangles, solid, message="never said")
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh3d\.Mesh3D$"):
        on_tetrahedra.on_mesh(flat)
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh3d\.Mesh3D$"):
        transfer(on_tetrahedra, flat, message="never said")
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh\.Mesh or a galerkin\.mesh3d\.Mesh3D$"):
        Field(object(), [1., 2., 3.], location="node", unit="K")
    for field in (on_triangles, on_tetrahedra):
        with pytest.raises(ValueError, match="^mesh must be a galerkin"):
            field.signature.matches(None)


def test_meshes_that_are_not_p1_tetrahedra_are_refused():
    from galerkin.hexahedra import box_hex_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    words = r"^mesh must be a galerkin\.mesh\.Mesh or a galerkin\.mesh3d\.Mesh3D$"
    quadratic = QuadraticMesh3D.from_mesh(solid_mesh())
    with pytest.raises(ValueError, match=words):
        Field(quadratic, np.ones(len(quadratic.nodes)), location="node", unit="K")
    bricks = box_hex_mesh([0., .01, .02], [0., .01], [0., .005])
    with pytest.raises(ValueError, match=words):
        Field(bricks, np.ones(len(bricks.nodes)), location="node", unit="K")
    with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh3d\.Mesh3D$"):
        MeshSignature(solid_mesh()).matches(quadratic)


def test_the_element_fields_of_triangle_solvers_still_refuse_tetrahedra():
    """ElementHeatSource, ElementConductivity and ElementPermittivity are inputs of the triangle solvers: a
    tetrahedral mesh is refused as before, although a Field now takes one."""
    from galerkin.electric import ElementConductivity
    from galerkin.electrostatics import ElementPermittivity
    from galerkin.heat_source import ElementHeatSource
    solid = solid_mesh()
    for wrapper in (ElementHeatSource, ElementConductivity, ElementPermittivity):
        with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh\.Mesh$"):
            wrapper(solid, np.ones(solid.num_tets))
        with pytest.raises(ValueError, match=r"^mesh must be a galerkin\.mesh\.Mesh$"):
            wrapper(object(), [1., 2., 3.])
        flat = region_mesh()
        assert wrapper(flat, np.ones(flat.num_triangles)).values.shape == (flat.num_triangles,)

