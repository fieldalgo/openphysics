# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solver`` of ``em.magnetostatics3d`` documents, and the memory check before a direct solve.

Registered before the implementation: ``hx-pcg`` gives the direct solve's flux density, energy and inductance to
1e-9, only when the document asks for it; a document without the key keeps its bits and its summary; what the
iteration does not take, and a missing PyAMG, are refused before any mesh; a direct solve expected to need more than 1.5
times the memory available is refused and one between 0.6 and 1.5 times prints a note before it starts (0.6: the
estimate can be low); a container's limit counts.
"""
import copy
import functools
import sys

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase import em_magnetic3d as em
from simcase.available_memory import available_bytes

SOLVER = "physics.field.solver"


def document(shape="solenoid", size="1.2 mm", **physics):
    side = 10.0
    domain = {f"{axis}{end}": value for axis in "xyz" for end, value in (("min", 0.0), ("max", side))}
    features = [{"name": "stack", "type": "layers", "z0": 0,
                 "layers": [{"name": "air", "thickness": side, "material": "air"}]}]
    entry = {"type": "em.magnetostatics3d"}
    if shape == "solenoid":
        entry["coils"] = {"c": {"type": "solenoid", "center": ["5 mm", "5 mm"], "inner_radius": "1.5 mm",
                                "outer_radius": "2.5 mm", "zmin": "0 mm", "zmax": "10 mm", "turns": 1,
                                "current": "3 A"}}
    else:
        features.append({"name": "wire", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 0,
                         "zmax": side, "material": "iron"})
        entry.update(conductors={"w": {"region": "wire", "terminals": ["wire.z0", "wire.z1"], "current": "2 A"}},
                     flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"])
    entry.update(physics)
    return {"openphysics": "0.3", "name": "coil in air", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": domain, "background": {"material": None},
        "features": features}}},
        "materials": {"air": {"relative_permeability": 1}, "iron": {"relative_permeability": 50}},
        "physics": {"field": entry}, "mesh": {"element_size": size}}


@functools.lru_cache(maxsize=None)
def solved(shape, solver):
    data = document(shape) if solver is None else document(shape, solver=solver)
    return run(Document.from_dict(data), verbose=False)


def refusal(data):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    return caught.value


@pytest.mark.parametrize("shape", ["solenoid", "conductor"])
def test_hx_pcg_gives_the_direct_solves_fields(shape):
    pytest.importorskip("pyamg")
    direct, iterated = solved(shape, None), solved(shape, "hx-pcg")
    B = direct.magnetic_flux_density
    assert np.max(np.abs(iterated.magnetic_flux_density - B)) <= 1e-9*np.max(np.abs(B))
    assert abs(iterated.magnetic_energy - direct.magnetic_energy) <= 1e-9*direct.magnetic_energy
    for form in ("inductance", "inductance_energy_form"):
        L = getattr(direct, form)
        assert np.max(np.abs(getattr(iterated, form) - L)) <= 1e-9*np.max(np.abs(L))
    report = iterated.summary()["solver"]
    assert report["requested"] == report["path"] == "hx-pcg" and report["iterations"] > 0
    assert report["last_correction"] <= report["largest_accepted_correction"] == 1e-12      # permeabilities of one size
    assert report["last_correction"] < report["estimated_error"] < 2e-12
    assert any(line.startswith("solver hx-pcg: ") for line in iterated.log)


def test_a_document_without_the_key_is_the_direct_solve_and_says_nothing_new():
    absent, named = solved("solenoid", None), solved("solenoid", "direct")
    for name, values in absent.arrays().items():
        assert values.tobytes() == named.arrays()[name].tobytes(), name
    for result in (absent, named):
        assert "solver" not in result.summary() and result.solver_report is None
        assert not any("solver" in line for line in result.log)


@pytest.fixture
def no_mesh(monkeypatch):
    def built(*args, **kwargs):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(em.t3, "build", built)


def test_what_the_iteration_does_not_take_is_refused_before_meshing(no_mesh, monkeypatch):
    nonlinear = document(solver="hx-pcg")
    nonlinear["materials"]["air"] = {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000,
                                                  "saturation_flux_density": "1.5 T"}}
    magnet = document(solver="hx-pcg")
    magnet["materials"]["air"] = {"remanent_flux_density": ["0 T", "0 T", "1 T"]}
    for data, key in ((nonlinear, "materials.air.bh_model"), (magnet, "materials.air.remanent_flux_density")):
        error = refusal(data)
        assert error.path == SOLVER and key in str(error)
    assert refusal(document(solver="amg")).path == SOLVER
    eddy = document(solver="hx-pcg", frequency="1 kHz")
    eddy["physics"]["field"]["type"] = "em.eddy_current3d"
    assert refusal(eddy).path == SOLVER
    monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
    error = refusal(document(solver="hx-pcg"))
    assert error.path == SOLVER and 'pip install "galerkin[amg]"' in str(error)


def memory(monkeypatch, ratio):
    """Make the direct solve of ``document()`` need ``ratio`` times the memory available."""
    result = solved("solenoid", None)
    needed = em.direct_solve_bytes(len(result.vector_potential), result.mesh.num_nodes,
                                   np.ptp(result.mesh.nodes, axis=0))
    monkeypatch.setattr("simcase.available_memory.available_bytes",
                        lambda: None if ratio is None else int(needed/ratio))


@pytest.mark.parametrize("ratio", [None, 0.5])
def test_enough_or_unknown_memory_changes_nothing(ratio, monkeypatch, capsys):
    solved("solenoid", None)
    memory(monkeypatch, ratio)
    result = run(Document.from_dict(document()), verbose=False)
    assert capsys.readouterr().err == "" and not any("memory" in line for line in result.log)


@pytest.mark.parametrize("ratio", [0.7, 1.3])
def test_a_tight_direct_solve_prints_its_note_before_it_starts(ratio, monkeypatch, capsys):
    memory(monkeypatch, ratio)
    solve, seen = em.solve_magnetostatics, []

    def watched(*args, **kwargs):
        seen.append(capsys.readouterr().err)
        return solve(*args, **kwargs)
    monkeypatch.setattr(em, "solve_magnetostatics", watched)
    result = run(Document.from_dict(document()), verbose=False)
    assert len(seen) == 1 and seen[0].startswith("note: memory may run out (the estimate can be a third too low): the direct solve of")
    assert 'physics.field.solver to "hx-pcg"' in seen[0] and "galerkin[amg]" in seen[0]
    assert seen[0].strip() in result.log


def test_a_direct_solve_far_over_the_memory_is_refused_and_told_what_to_do(monkeypatch):
    memory(monkeypatch, 1.6)
    monkeypatch.setattr(em, "solve_magnetostatics", lambda *args, **kwargs: pytest.fail("a solve started"))
    error = refusal(document())
    assert (error.code, error.path) == ("E-DOMAIN", SOLVER)
    assert 'set physics.field.solver to "hx-pcg"' in str(error) and "mesh.element_size" in str(error)
    magnet = document()
    magnet["materials"]["air"] = {"remanent_flux_density": ["0 T", "0 T", "1 T"]}
    error = refusal(magnet)
    assert "enlarge mesh.element_size" in str(error) and "hx-pcg" not in str(error)


def test_an_iteration_that_fails_factors_only_when_the_memory_allows(monkeypatch):
    pytest.importorskip("pyamg")
    from galerkin import _curl_iterate
    memory(monkeypatch, 1.6)
    accepted = run(Document.from_dict(document(solver="hx-pcg")), verbose=False)
    assert accepted.solver_report["path"] == "hx-pcg"
    monkeypatch.setattr(_curl_iterate, "solve", lambda *args, **kwargs: None)
    error = refusal(document(solver="hx-pcg"))
    assert "direct_fallback is off, so nothing was factored" in str(error)
    memory(monkeypatch, 0.5)
    fallen = run(Document.from_dict(document(solver="hx-pcg")), verbose=False)
    assert fallen.summary()["solver"] == {"requested": "hx-pcg", "path": "direct-fallback", "iterations": None,
                                          "last_correction": None, "largest_accepted_correction": None,
                                          "estimated_error": None}
    assert "solver hx-pcg: not accepted; solved by the direct factorization instead" in fallen.log
    assert fallen.magnetic_flux_density.tobytes() == solved("solenoid", None).magnetic_flux_density.tobytes()


def test_the_estimate_and_its_verdict():
    n, box = 100_000, (10.0, 10.0, 10.0)
    cube = em.direct_solve_bytes(n + 10, 10, box)
    assert 1.2 < cube/2**30 < 1.6                                        # measured: 1.9 GiB at 127,487
    assert em.direct_solve_bytes(n + 10, 10, (24.0, 24.0, 3.0)) < 0.6*cube
    assert em.direct_solve_bytes(n + 10, 10, (1.0, 1.0, 1.0)) == pytest.approx(cube)
    assert [em.memory_verdict(needed, 100) for needed in (60, 61, 150, 151)] == [None, "warn", "warn", "refuse"]
    assert em.memory_verdict(1e30, None) is None


def tree(root, files):
    for name, text in files.items():
        path = root/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="ascii")


MEMINFO = "MemTotal: 16000 kB\nMemFree: 100 kB\nMemAvailable: 8000 kB\n"


@pytest.mark.parametrize("name,files,expected", [
    ("machine only", {}, 8000*1024),
    ("version 2", {"proc/self/cgroup": "0::/a/b\n", "sys/fs/cgroup/a/b/memory.max": "max\n",
                   "sys/fs/cgroup/a/b/memory.current": "5\n", "sys/fs/cgroup/a/memory.max": "5000000\n",
                   "sys/fs/cgroup/a/memory.current": "4000000\n",
                   "sys/fs/cgroup/a/memory.stat": "anon 1\ninactive_file 1500000\n"}, 2_500_000),
    ("version 1", {"proc/self/cgroup": "5:cpu,cpuacct:/x\n4:memory:/box\n",
                   "sys/fs/cgroup/memory/box/memory.limit_in_bytes": "3000000\n",
                   "sys/fs/cgroup/memory/box/memory.usage_in_bytes": "1000000\n"}, 2_000_000),
    ("no limit in version 1", {"proc/self/cgroup": "4:memory:/\n",
                               "sys/fs/cgroup/memory/memory.limit_in_bytes": "9223372036854771712\n",
                               "sys/fs/cgroup/memory/memory.usage_in_bytes": "1000\n"}, 8000*1024),
    ("already over", {"proc/self/cgroup": "0::/\n", "sys/fs/cgroup/memory.max": "100\n",
                      "sys/fs/cgroup/memory.current": "200\n"}, 0)])
def test_the_available_memory_is_the_smaller_of_machine_and_container(name, files, expected, tmp_path):
    tree(tmp_path, {"proc/meminfo": MEMINFO, **files})
    assert available_bytes("linux", tmp_path) == expected


def test_memory_that_cannot_be_read_is_unknown(tmp_path):
    assert available_bytes("linux", tmp_path) is None and available_bytes("another system") is None
    if sys.platform != "darwin":                       # its call is macOS's own: elsewhere there is none, and no error
        assert available_bytes("darwin") is None


def test_the_input_document_is_not_changed():
    data = document(solver="direct")
    before = copy.deepcopy(data)
    Document.from_dict(data).validate()
    assert data == before


def test_the_energy_beside_iron_of_a_large_permeability_does_not_go_through_the_assembled_matrix():
    """A wide thin plate of mu_r = 1e6 over a coil: 0.5 a K a was 2e-11 off, the sum over the tetrahedra's B is not."""
    from types import SimpleNamespace

    from scipy.constants import mu_0

    from galerkin import Mesh3D, box_mesh
    from galerkin.magnetostatics3d import curl_current_density
    from simcase.em_magnetic3d import solve_magnetostatics
    size, heights = 10e-3, np.array([0, 2, 4, 4.2, 4.4, 5.5, 6.7, 8.3, 10])*1e-3
    box = box_mesh(size, size, size, 8, 8, 8)
    nodes = box.nodes.copy()
    nodes[:, 2] = heights[np.rint(nodes[:, 2]/size*8).astype(int)]
    mesh = Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    plate = (abs(centre[:, :2]/size - 0.5) < 0.38).all(axis=1) & (abs(centre[:, 2] - 4.2e-3) < 0.2e-3)

    def winding(x):
        """The current sheet of a coil about the box's axis: H along z, falling over 1 mm."""
        r = np.hypot(x[..., 0] - size/2, x[..., 1] - size/2)
        return 1000.0*np.clip((3e-3 - r)/1e-3, 0, 1)[..., None]*np.array([0.0, 0.0, 1.0])
    for permeability, bound in ((1e6, 1e-13), (100.0, 1e-13)):
        inputs = SimpleNamespace(mesh=mesh, currents=[1.5], unit_current_densities=[curl_current_density(mesh, winding)],
                                 relative_permeability=np.where(plate, permeability, 1.0), curves={}, magnets={}, space=None,
                                 flux_walls=("x0", "x1", "y0", "y1", "z0", "z1"), solver_info=None)
        (B, _a, energy, *_rest), _inductance = solve_magnetostatics(inputs)
        summed = 0.5*np.sum(mesh.volumes()*np.sum(B**2, axis=1)/(mu_0*inputs.relative_permeability))
        assert energy == pytest.approx(summed, rel=bound, abs=0)
