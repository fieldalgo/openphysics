# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d`` reports a mesh too coarse for its waves (``W-WAVELENGTH-MESH``), against the closed form of a guide
with one dielectric slab. The layers need no compiled mesher. The registered judgement on 240 random guides is in
docs/packages/simcase/em_driven3d.md; here are one case of each kind."""
import json
from pathlib import Path

import numpy as np

from galerkin import maxwell3d
from simcase import Document, cli, em_driven3d, run

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "em_driven3d_dielectric_slab.json"
WAVELENGTH = "W-WAVELENGTH-MESH"


def guide(element_size, permittivity=4.0, order=1, slab=0.01, **mesh):
    """A 20 mm x 10 mm guide, 15 mm of vacuum on both sides of a slab, at 10 GHz."""
    layers = [("near", 0.015, "physmat:vacuum"), ("slab", slab, "glass"), ("far", 0.015, "physmat:vacuum")]
    return {"openphysics": "0.3", "name": "slab guide", "geometry": {"version": 1, "components": {"guide": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 0.02, "ymin": 0, "ymax": 0.01, "zmin": 0, "zmax": 0.03 + slab},
                "background": {"material": "physmat:vacuum"},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": n, "thickness": t, "material": m} for n, t, m in layers]}]}}},
            "materials": {"glass": {"relative_permittivity": permittivity}},
            "physics": {"em1": {"type": "em.driven3d", "frequency": "10 GHz", "ports": ["z0", "z1"],
                                "element_order": order}},
            "mesh": {"element_size": element_size}, "results": {"save_fields": False, "plots": False}}


def exact(permittivity, slab=0.01):
    k, cut = 2 * np.pi * 10e9 / 299792458.0, np.pi / 0.02
    b0, b1 = np.sqrt(k * k - cut * cut), np.sqrt(permittivity * k * k - cut * cut + 0j)
    r, p = (b0 - b1) / (b0 + b1), np.exp(1j * b1 * slab)
    through = (1 - r * r) * p / (1 - r * r * p * p) * np.exp(2j * b0 * 0.015)
    return r * (1 - p * p) / (1 - r * r * p * p) * np.exp(2j * b0 * 0.015), through


def solved(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == WAVELENGTH]


def error(result, permittivity):
    s = result.scattering_parameter
    back, through = exact(permittivity)
    return max(abs(s[0, 0] - back), abs(s[1, 0] - through))


def test_a_coarse_guide_is_reported_and_the_advised_size_mends_it():
    coarse, found = solved(guide("5 mm"))
    assert error(coarse, 4.0) > 0.05 and len(found) == 1
    assert found[0].path == "mesh.element_size" and "region 'glass'" in found[0].message
    advised = found[0].message.split("; try ")[1].split(" or less")[0]
    assert "element_order 2 with" in found[0].message
    fine, again = solved(guide("4 mm", order=2))
    assert not again and error(fine, 4.0) < 0.01
    assert float(advised.split()[0]) < 0.004 and advised.endswith(" m")
    assert WAVELENGTH in "\n".join(coarse.log) and coarse.summary()["diagnostics"][-1]["code"] == WAVELENGTH


def test_each_material_is_counted_by_its_own_wavelength():
    """The same mesh: vacuum passes, a slab of permittivity 9 does not, and one that absorbs the wave counts less."""
    doc = Document.from_dict(guide("4 mm", 9.0, order=2, slab=0.02))
    from simcase import build_thermal3d_mesh
    mesh, kwargs, _tags = em_driven3d.solver_call(doc, build_thermal3d_mesh(doc), None)

    def estimate(eps):
        return em_driven3d.mesh_error_estimate(mesh, {**kwargs, "relative_permittivity": {**kwargs[
            "relative_permittivity"], "glass": eps}})
    vacuum, dense, lossy = estimate(1.0), estimate(9.0), estimate(9.0 + 9.0j)
    assert vacuum[0] < 0.05 < dense[0] and dense[1] == "glass" and lossy[0] < dense[0]


def test_one_document_run_twice_is_told_once():
    doc = Document.from_dict(guide("5 mm"))
    run(doc, verbose=False), run(doc, verbose=False)
    assert [d.code for d in doc.diagnostics].count(WAVELENGTH) <= 1


def test_the_advice_stays_under_the_limit_of_unknowns():
    """At permittivity 9 order 1 needs more unknowns than the kind takes, so only order 2 is offered."""
    _result, found = solved(guide("3 mm", 9.0))
    assert "; try element_order 2 with" in found[0].message


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    coarse = guide("5 mm")
    accepted = guide({"value": "5 mm", "accept": {WAVELENGTH: "a first look"}})
    for name, data, status in (("coarse", coarse, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (WAVELENGTH in capsys.readouterr().err) == (status == 3)


def test_the_shipped_example_is_quiet_and_the_matrix_is_the_engines():
    result, found = solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    assert not found
    direct = maxwell3d.scattering_matrix_3d(result.mesh, **result.solver_arguments)
    assert np.array_equal(result.scattering_parameter, direct.scattering_parameter)
