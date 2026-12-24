# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d``: the kind's contract on toy inputs (not the registered cases).

The documents here are a toy guide (0.03 x 0.012 x 0.02 m) unlike the registered validation guide; the
checks are the refusals by name, the summary and the registration of the kind. Refusals after meshing come
from the solver's own checks, which run before any factorization; the solver is never asked for a value
here.
"""

import copy

import pytest

from simcase import Document, DocumentError, registry

TOY = {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0, "zmax": 0.02}
BOX = {"name": "slab", "type": "box", "xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0,
       "zmax": 0.005, "material": "dielectric"}


def toy(physics=None, materials=None, features=(), domain=None, mesh="0.01 m"):
    comp = {"dimension": "3d", "length_unit": "m", "domain": dict(domain or TOY),
            "background": {"material": "physmat:vacuum"}, "features": copy.deepcopy(list(features)),
            "selections": {"a": {"boundary": "domain.z0"}, "b": {"boundary": "domain.z1"}}}
    entry = {"type": "em.driven3d", "frequency": "7 GHz", "ports": ["a", "b"]}
    entry.update(physics or {})
    return {"openphysics": "0.3", "name": "toy guide", "geometry": {"version": 1, "components": {"g": comp}},
            "materials": copy.deepcopy(materials or {}), "physics": {"em1": entry}, "mesh": {"element_size": mesh}}


def refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    return err.value.code, err.value.path, str(err.value)


def test_the_kind_is_registered_with_its_type():
    kind = registry.kind_of_type("em.driven3d")
    assert kind is not None and kind.name == "em.driven3d" and kind.fresh_output
    assert registry.kind_of(toy()) is kind


def test_a_valid_toy_document_and_its_summary():
    doc = Document.from_dict(toy({"absorbing": [], "element_order": 2}))
    doc.validate()
    text = doc.summary()
    assert "em.driven3d" in text and "ports ['a', 'b']" in text and "every other outer face PEC" in text
    assert "element_order 2" in text


def test_element_order_defaults_to_one():
    doc = Document.from_dict(toy())
    doc.validate()
    assert "element_order 1" in doc.summary()


@pytest.mark.parametrize("physics,code,path,words", [
    ({"ports": []}, "E-KEY-MISSING", "physics.em1.ports", "at least one port"),
    ({"ports": ["nowhere"]}, "E-SELECTION-UNKNOWN", "physics.em1.ports[0]", "nowhere"),
    ({"ports": ["a"], "absorbing": ["a"]}, "E-CONTRACT", "physics.em1.absorbing[0]", "also a port"),
    ({"ports": ["a", "a"]}, "E-CONTRACT", "physics.em1.ports[1]", "listed twice"),
    ({"element_order": 3}, "E-VALUE-FORM", "physics.em1.element_order", "not one of 1, 2"),
    ({"driven_port": "a"}, "E-KEY-UNKNOWN", "physics.em1.driven_port", ""),
    ({"ports": ["a", "b c"]}, "E-CONTRACT", "physics.em1.ports[1]", "VTU array"),
])
def test_document_refusals(physics, code, path, words):
    got = refusal(toy(physics))
    assert got[0] == code and got[1] == path and words in got[2]


def test_a_permeability_is_refused_by_name():
    data = toy(materials={"dielectric": {"relative_permittivity": 2, "relative_permeability": 2}}, features=[BOX])
    code, path, message = refusal(data)
    assert (code, path) == ("E-CONTRACT", "materials.dielectric.relative_permeability")
    assert "relative_permeability" in message


def test_a_gain_material_is_refused():
    data = toy(materials={"dielectric": {"relative_permittivity": {"re": 2, "im": -0.1}}}, features=[BOX])
    code, path, _ = refusal(data)
    assert code in ("E-GAIN", "E-DOMAIN") and path.startswith("materials.dielectric.relative_permittivity")


def test_a_sweep_is_refused():
    data = toy()
    data["study"] = {"type": "sweep", "parameter": "physics.em1.frequency", "values": {"unit": "GHz", "values": [6, 7]}}
    code, path, _ = refusal(data)
    assert path.startswith("study")


def test_a_flat_geometry_block_is_refused():
    data = toy()
    data["mesh"] = {"subdivision_count": [2, 2, 2]}
    with pytest.raises(DocumentError):
        Document.from_dict(data).validate()


# ---------------------------------------------------------------- export layouts, on toy arrays (no solve)

def test_the_scattering_layout_round_trips(tmp_path):
    from simcase import em_driven3d as ed
    ports = ["a", "b"]
    s = [[complex(-0.0210, 0.00186), complex(0.7380, -0.6413)], [complex(0.7380, -0.6413), complex(1e-300, -0.0)]]
    json_path, csv_path = ed.write_scattering(tmp_path, ports, [7e9], [s], 2)
    got_ports, frequencies, matrices, order = ed.read_scattering_json(json_path)
    assert (got_ports, frequencies, order) == (ports, [7e9], 2)
    assert matrices[0].tolist() == s
    frequencies, matrices = ed.read_scattering_csv(csv_path, ports)
    assert frequencies == [7e9] and matrices[0].tolist() == s
    header = csv_path.read_text(encoding="utf-8").splitlines()[0]
    assert header == "frequency_hz,port_out,port_in,magnitude,phase_degrees,re,im"
    record = __import__("json").loads(json_path.read_text(encoding="utf-8"))
    assert record["layout"] == "em-driven3d-s-v1" and record["time_convention"] == "exp(-i omega t)"


def test_the_scattering_layout_refuses_a_misshaped_matrix(tmp_path):
    from simcase import em_driven3d as ed
    with pytest.raises(ValueError):
        ed.write_scattering(tmp_path, ["a", "b"], [7e9], [[[1, 0]]], 1)


def test_the_centroid_layout_exports_real_and_imaginary_parts(tmp_path):
    import numpy as np
    pytest.importorskip("meshio")
    from simcase import export
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    field = np.array([[[1 + 2j, 3 - 4j, 0.5j]], [[-1, 0, 2 + 0.25j]]])
    path = tmp_path / "fields.npz"
    np.savez_compressed(path, node_coordinates=nodes, tetrahedra=np.array([[0, 1, 2, 3]]), electric_field=field,
                        ports=np.array(["a", "b"]), element_order=np.int64(2),
                        field_layout=np.array("em-driven3d-centroid-v1"))
    out = export.export_fields(path, tmp_path / "e.vtu")
    meta = export.read_field_data(out)
    assert meta["units"] == {"E_re_a": "V/m", "E_im_a": "V/m", "E_re_b": "V/m", "E_im_b": "V/m"}
    assert meta["conventions"]["time_convention"] == "exp(-i omega t)"
    assert meta["conventions"]["element_order"] == 2 and meta["conventions"]["ports"] == ["a", "b"]
    mesh = __import__("meshio").read(out)
    assert np.array_equal(mesh.cell_data["E_re_a"][0], field[0].real)
    assert np.array_equal(mesh.cell_data["E_im_b"][0], field[1].imag)
    assert export.SUPPORTED_LAYOUTS[17] == "em-driven3d-centroid-v1"                      # later layouts go after it
    assert "tetrahedron_regions" not in mesh.cell_data and "region_names" not in meta["conventions"]   # an earlier file


def test_a_saved_run_exports_the_region_of_each_tetrahedron(tmp_path):
    import json
    from pathlib import Path
    import numpy as np
    meshio = pytest.importorskip("meshio")
    from simcase import export, run
    example = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "em_driven3d_dielectric_slab.json"
    result = run(Document.load(example), verbose=False)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as saved:
        regions, names = saved["tetrahedron_regions"], [str(n) for n in saved["region_names"]]
    assert names == list(result.mesh.region_names) == json.loads((out / "summary.json").read_text(encoding="utf-8"))["region_names"]
    vtu = export.export_fields(out / "fields.npz", tmp_path / "e.vtu")
    meta = export.read_field_data(vtu)
    assert meta["conventions"]["region_names"] == names and "tetrahedron_regions" not in meta["units"]
    cells = meshio.read(vtu)
    assert np.array_equal(cells.cell_data["tetrahedron_regions"][0], regions)
    slab = next(i for i, name in enumerate(names) if name in result.solver_arguments["relative_permittivity"]
                and result.solver_arguments["relative_permittivity"][name] != 1.0)
    z = result.mesh.nodes[result.mesh.tets][regions == slab].mean(axis=1)[:, 2]
    other = result.mesh.nodes[result.mesh.tets][regions != slab].mean(axis=1)[:, 2]
    assert len(z) and not np.any((other > z.min()) & (other < z.max()))


def test_a_square_port_is_refused_after_meshing_as_a_coded_kind_refusal():
    # z0 and z1 of a 12 mm x 12 mm cross-section are square: the solver refuses them before any
    # factorization, and the kind reports that as its own refusal, naming the boundary name, not its tag.
    from simcase import run
    square = {"xmin": 0, "xmax": 0.012, "ymin": 0, "ymax": 0.012, "zmin": 0, "zmax": 0.02}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(toy(domain=square)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.em1.ports")
    assert str(err.value).startswith("physics.em1: ") and "'a'" in str(err.value)
    assert "domain.z0" not in str(err.value)


def test_the_default_run_saves_one_field_per_port():
    # Regression: the run passed each port's index as driven_port while the guide solver takes the port's tag (a
    # str), so every document with the default results.save_fields raised TypeError before any result.
    import numpy as np
    from simcase import run
    result = run(Document.from_dict(toy()), verbose=False)
    assert len(result.fields) == 2
    arrays = result.arrays()
    assert arrays["electric_field"].shape == (2, len(result.mesh.tets), 3)
    assert list(arrays["ports"]) == ["a", "b"]
    for d, field in enumerate(result.fields):
        # each driven solve answers its own column of the scattering matrix
        assert np.allclose(field.scattering_parameter, result.scattering_parameter[:, d], rtol=0, atol=1e-12)
