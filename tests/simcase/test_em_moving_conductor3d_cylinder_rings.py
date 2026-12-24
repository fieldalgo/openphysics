"""mesh.cylinder_rings of em.moving_conductor3d: "aligned" samples cylinder sides with meshloom's
aligned_rings, so a pipe can translate along its axis; the default ("staggered", also accepted by name)
is meshloom's own sampling, and its refusal of that motion names the key. Never switched on for the
document: a mesh does not change because a motion was added.
"""
import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("compiled kernel required", allow_module_level=True)

from simcase import Document, DocumentError, build_mesh3d, run  # noqa: E402

PIPE = {"openphysics": "0.3", "name": "Copper pipe moving along its axis",
        "geometry": {"version": 1, "components": {"box": {
            "dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": -100, "xmax": 100, "ymin": -100, "ymax": 100, "zmin": -50, "zmax": 50},
            "background": {"material": "air"},
            "features": [{"name": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 40, "zmin": -50, "zmax": 50,
                          "material": "copper"},
                         {"name": "bore", "type": "cylinder", "cx": 0, "cy": 0, "r": 30, "zmin": -50, "zmax": 50,
                          "material": "air"}]}}},
        "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}, "air": {}},
        "physics": {"fall": {"type": "em.moving_conductor3d",
                             "motion": {"pipe": {"region": "pipe",
                                                 "translation": {"velocity": ["0 m/s", "0 m/s", "0.01 m/s"]}}},
                             "applied_flux_density": ["1 mT", "0 mT", "0 mT"],
                             "flux_walls": ["x0", "x1", "y0", "y1", "z0", "z1"]}},
        "mesh": {"element_size": "10 mm"}}


def _pipe(rings=None):
    data = copy.deepcopy(PIPE)
    if rings is not None:
        data["mesh"]["cylinder_rings"] = rings
    return data


def _refusal(data):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    return err.value


def _side_normals(result, name):
    mesh = result.mesh
    p = np.asarray(mesh.nodes)[np.asarray(result.provenance_faces[f"{name}.side"])]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


@pytest.mark.parametrize("rings", [None, "staggered"])
def test_a_pipe_moving_along_its_axis_is_refused_without_the_key_and_the_refusal_names_it(rings):
    err = _refusal(_pipe(rings))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.fall.motion.pipe")
    assert "the body's shape changes under the motion" in str(err)
    assert "The face lies on the side of cylinder 'bore'" in str(err)
    assert 'Write mesh.cylinder_rings: "aligned"' in str(err)


def test_a_pipe_moving_along_its_axis_is_accepted_with_the_key():
    result = run(Document.from_dict(_pipe("aligned")), verbose=False)
    summary = result.summary()
    assert summary["motion"]["peclet_max"] < 0.25
    assert {k: summary["mesh"][k] for k in ("cylinder_rings", "slivers")} == {"cylinder_rings": "aligned", "slivers": 0}
    assert "W-MESH-SLIVERS" not in [w.code for w in result.warnings]


def _rod(size):
    """One cylinder through the slab: meshloom's via_in_slab builder."""
    data = _pipe("aligned")
    box = data["geometry"]["components"]["box"]
    box["domain"] = {"xmin": -100, "xmax": 100, "ymin": -100, "ymax": 100, "zmin": 0, "zmax": 100}
    box["features"] = [{"name": "rod", "type": "cylinder", "cx": 0, "cy": 0, "r": 30, "zmin": 0, "zmax": 100,
                        "material": "copper"}]
    data["mesh"]["element_size"] = size
    return data


def test_both_routes_sample_aligned_sides_and_slivers_are_reported():
    # the default and "staggered" by name: the same refusal above, meshloom's own sampling
    for built, names in ((build_mesh3d(_pipe("aligned")), ("pipe", "bore")), (build_mesh3d(_rod("7 mm")), ("rod",))):
        for name in names:
            assert np.abs(_side_normals(built, name)[:, 2]).max() <= 1e-12
        sampled = [d.message for d in built.diagnostics if d.code == "I-SURFACE-SAMPLED"]
        assert sampled and all("aligned rings (mesh.cylinder_rings)" in m for m in sampled)
    # the rod at 7 mm: meshloom leaves 8 tetrahedra below its 15 degree sliver bound, and the mesh says so
    (warning,) = [d for d in built.diagnostics if d.code == "W-MESH-SLIVERS"]
    assert warning.path == "mesh.cylinder_rings"
    assert warning.message.startswith(f"{built.raw['stats']['slivers_left']} of {len(built.mesh.tets)} tetrahedra")
    assert built.raw["stats"]["slivers_left"] > 0


def test_the_key_is_refused_where_it_cannot_apply():
    data = _pipe("aligned")
    for f in data["geometry"]["components"]["box"]["features"]:
        f["type"], f["cz"] = "sphere", 0
        for key in ("zmin", "zmax"):
            del f[key]
    data["geometry"]["components"]["box"]["features"][1]["r"] = 30
    err = _refusal(data)
    assert (err.code, err.path) == ("E-CONTRACT", "mesh.cylinder_rings"), str(err)
    err = _refusal(_pipe("rotated"))
    assert err.path == "mesh.cylinder_rings", str(err)
