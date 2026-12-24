# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``export_fields``, ``export_time_series`` and ``export_xdmf`` of the 3D electromagnetic and acoustic results: every saved field is in the
file, with its values, its unit and the region of each tetrahedron."""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

meshio = pytest.importorskip("meshio")
pytest.importorskip("meshloom")
from simcase import export  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: the arrays that are fields on the mesh, by kind
FIELDS = {
    "acoustic_duct": ["acoustic_pressure"],
    "acoustic_box_modes": ["acoustic_pressure"],
    "em_electrostatics3d_layered_plate": ["electric_potential", "electric_field", "electric_flux_density", "relative_permittivity"],
    "magnetostatics_iron_rod_in_solenoid": ["relative_permeability", "current_density", "magnetic_flux_density", "magnetic_field"],
    "em_electrode_pair3d": ["electric_potential", "electric_field", "current_density"],
    "eddy_current_coaxial_line": ["relative_permeability", "electrical_conductivity", "current_density", "magnetic_flux_density",
                                  "joule_power_density"],
    "induction_rod_in_solenoid": ["electrical_conductivity", "heat_source_density", "magnetic_flux_density", "temperature", "heat_flux",
                                  "generated_heat_rate", "reaction_heat_rate", "outward_convective_heat_rate"]}


def saved(name, tmp_path, change=None):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if change is not None:
        change(data)
    out = run(Document.from_dict(data), verbose=False).save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as archive:
        arrays = {key: archive[key] for key in archive.files}
    return out / "fields.npz", arrays, json.loads((out / "summary.json").read_text(encoding="utf-8"))


def expected(arrays, summary, names, index=None):
    """The arrays that the file must hold, written here from the saved ones."""
    out = {}
    for name in names:
        location, values = summary["field_locations"][name], arrays[name]
        if location.startswith("times"):
            parts = {name: values[index]}
        elif location.startswith(("frequencies", "modes")):
            word = "mode" if location.startswith("modes") else "frequency"
            parts = {f"{name}_{word}_{k}": values[k] for k in range(len(values))}
        else:
            parts = {name: values}
        for label, part in parts.items():
            for key, value in ({f"{label}_real": part.real, f"{label}_imag": part.imag} if part.dtype.kind == "c" else {label: part}).items():
                out[key] = (value, location.endswith("nodes"), summary["field_units"][name])
    return out


def check(mesh, block, arrays, summary, wanted):
    np.testing.assert_array_equal(mesh.points, arrays["node_coordinates"])
    np.testing.assert_array_equal(mesh.cells_dict["tetra"], arrays["tetrahedra"])
    np.testing.assert_array_equal(mesh.cell_data["tetrahedron_regions"][0], arrays["tetrahedron_regions"])
    assert set(mesh.point_data) == {k for k, v in wanted.items() if v[1]}
    assert set(mesh.cell_data) == {k for k, v in wanted.items() if not v[1]} | {"tetrahedron_regions"}
    for key, (value, at_nodes, unit) in wanted.items():
        np.testing.assert_array_equal(mesh.point_data[key] if at_nodes else mesh.cell_data[key][0], value)
        assert block["units"][key] == unit
    assert set(block["units"]) == set(wanted) and block["conventions"]["region_names"] == summary["region_names"]
    assert ("time_convention" in block["conventions"]) == any(key.endswith("_imag") for key in wanted)
    assert block["conventions"].get("amplitude", "peak").startswith("peak") and ("amplitude" in block["conventions"]) == (
        "time_convention" in block["conventions"])
    assert "exp(-i omega t)" in block["conventions"].get("time_convention", "exp(-i omega t)")


@pytest.mark.parametrize("name", FIELDS)
def test_every_saved_field_is_in_the_vtu(name, tmp_path):
    fields, arrays, summary = saved(name, tmp_path)
    vtu = export.export_fields(fields, tmp_path / "view.vtu")
    block = export.read_field_data(vtu)
    check(meshio.read(vtu), block, arrays, summary, expected(arrays, summary, FIELDS[name]))
    if "frequency" in arrays and np.ndim(arrays["frequency"]) == 1:
        assert block["conventions"]["frequency"] == {"unit": "Hz", "values": arrays["frequency"].tolist()}
    elif "frequency" in json.dumps(summary["resolved_inputs"]):                    # a run at one frequency
        assert block["conventions"]["frequency"] == {"unit": "Hz", "values": [summary["frequency"]["value"]]}
    else:
        assert "frequency" not in block["conventions"]
    left = set(summary["field_locations"]) - set(FIELDS[name]) - {"node_coordinates", "tetrahedra", "tetrahedron_regions"}
    mesh_sizes = {len(arrays["node_coordinates"]), len(arrays["tetrahedra"])}
    assert not any(mesh_sizes & set(arrays[key].shape) for key in left)      # what stays behind is no field on the mesh


@pytest.mark.parametrize("name, names, steps", [
    ("transient_eddy3d_coaxial_line_sine", ["relative_permeability", "electrical_conductivity", "magnetic_flux_density", "current_density"], 5),
    ("em_charging_layered_plate3d", ["electric_potential", "electric_field", "free_charge"], 4)])
def test_every_saved_time_of_a_transient_is_in_the_series(name, names, steps, tmp_path):
    def few(data):
        time = data["study"]["time"]
        time["values"] = time["values"][:steps]
    fields, arrays, summary = saved(name, tmp_path, few)
    assert len(arrays["time"]) == steps
    last, second = export.export_fields(fields, tmp_path / "last.vtu"), export.export_fields(fields, tmp_path / "second.vtu", time_index=1)
    for vtu, index in ((last, steps - 1), (second, 1)):
        check(meshio.read(vtu), export.read_field_data(vtu), arrays, summary, expected(arrays, summary, names, index))
    with pytest.raises(IndexError):
        export.export_fields(fields, tmp_path / "none.vtu", time_index=steps)
    pvd = export.export_time_series(fields, tmp_path / "series")
    files = sorted(pvd.parent.glob("*.vtu"))
    assert len(files) == steps and all(repr(float(t)) in pvd.read_text(encoding="utf-8") for t in arrays["time"])
    assert files[-1].read_bytes() == last.read_bytes()
    with meshio.xdmf.TimeSeriesReader(export.export_xdmf(fields, tmp_path / "series.xdmf")) as reader:
        reader.read_points_cells()
        assert reader.num_steps == steps
        time, point_data, cell_data = reader.read_data(1)
        assert time == arrays["time"][1]
        for key, (value, at_nodes, _unit) in expected(arrays, summary, names, 1).items():
            np.testing.assert_array_equal(point_data[key] if at_nodes else cell_data[key][0], value)


def test_paths_are_refused_with_the_reason(tmp_path):
    fields, _arrays, _summary = saved("tracing_glass_ball_rays", tmp_path)
    with pytest.raises(ValueError, match="holds the paths of rays, which are lines and not fields on the mesh"):
        export.export_fields(fields, tmp_path / "rays.vtu")


def test_the_paths_of_every_tracing_kind_have_the_reason():
    from simcase import export3d
    from simcase.tracing3d import FIELD_LAYOUTS
    assert set(export3d.PATHS) == set(FIELD_LAYOUTS.values())


def test_a_file_that_does_not_fit_its_mesh_is_refused(tmp_path):
    fields, arrays, _summary = saved("eddy_current_coaxial_line", tmp_path)
    for name, value in (("current_density", arrays["current_density"][:-1]), ("tetrahedron_regions", -1 - arrays["tetrahedron_regions"])):
        broken = tmp_path / f"{name}.npz"
        np.savez_compressed(broken, **{**arrays, name: value})
        with pytest.raises(ValueError, match=name):
            export.export_fields(broken, tmp_path / f"{name}.vtu")
