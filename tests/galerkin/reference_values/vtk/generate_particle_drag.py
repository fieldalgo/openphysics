# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""VTK end points of spheres with drag in a flow on a tetrahedral mesh (registered check P13).

    python tests/galerkin/reference_values/vtk/generate_particle_drag.py OUTPUT_DIRECTORY

writes particle_drag.json (openphysics.reference-values/1). Run it in a separate environment with vtk 9.7.3 and
NumPy; nothing from openphysics is imported.

``vtkLagrangianParticleTracker`` with ``vtkLagrangianMatidaIntegrationModel`` (Schiller-Naumann drag, gravity and
buoyancy) and ``vtkRungeKutta4`` follows 12 spheres through a box of tetrahedra whose vertices carry the fluid
velocity, by VTK's own cell locator and interpolation. VTK chooses each step from the cell size and the speed, so
no sphere starts near rest (its first step would be too long to be stable, see ``failed_or_discarded``), and the
position at the end time is read from the path by cubic Hermite interpolation. The step factor is reduced
until the end points stop moving; those of the finest are stored, with the change from the one before.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import vtk
from particle_drag_case import DIAMETER, END, FLUID, GRAVITY, PARTICLE, VISCOSITY, flow, mesh, particles
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_particle_drag.py"
CONSUMER = "tests/galerkin/test_reference_particle_tracing.py"

FACTORS = (4e-5, 2e-5, 1e-5)
POINTS = vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS


def trace(factor):
    nodes, tets = mesh()
    x, v = particles()

    def array(name, values, to):
        data = numpy_to_vtk(np.ascontiguousarray(values, dtype=float), deep=1)
        data.SetName(name)
        to.AddArray(data)
    grid, points, cells = vtk.vtkUnstructuredGrid(), vtk.vtkPoints(), vtk.vtkCellArray()
    points.SetData(numpy_to_vtk(nodes, deep=1))
    cells.SetData(4, numpy_to_vtkIdTypeArray(tets.astype(np.int64).ravel(), deep=1))
    grid.SetPoints(points)
    grid.SetCells(vtk.VTK_TETRA, cells)
    array("FlowVelocity", flow(nodes), grid.GetPointData())
    array("FlowDensity", np.full(len(nodes), FLUID), grid.GetPointData())
    array("FlowDynamicViscosity", np.full(len(nodes), VISCOSITY), grid.GetPointData())
    seeds, points = vtk.vtkPolyData(), vtk.vtkPoints()
    points.SetData(numpy_to_vtk(x, deep=1))
    seeds.SetPoints(points)
    array("InitialVelocity", v, seeds.GetPointData())
    array("ParticleDensity", np.full(len(x), PARTICLE), seeds.GetPointData())
    array("ParticleDiameter", np.full(len(x), DIAMETER), seeds.GetPointData())
    outside = vtk.vtkGeometryFilter()
    outside.SetInputData(grid)
    outside.Update()
    surface = outside.GetOutput()
    array("SurfaceType", np.full(surface.GetNumberOfCells(), 1.0), surface.GetCellData())
    model = vtk.vtkLagrangianMatidaIntegrationModel()
    model.SetGravity(*GRAVITY)
    model.SetInputArrayToProcess(0, 1, 0, POINTS, "InitialVelocity")
    model.SetInputArrayToProcess(2, 2, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_CELLS, "SurfaceType")
    for i, port, name in ((3, 0, "FlowVelocity"), (4, 0, "FlowDensity"), (5, 0, "FlowDynamicViscosity"),
                          (6, 1, "ParticleDiameter"), (7, 1, "ParticleDensity")):
        model.SetInputArrayToProcess(i, port, 0, POINTS, name)
    tracker = vtk.vtkLagrangianParticleTracker()
    tracker.SetIntegrationModel(model)
    tracker.SetIntegrator(vtk.vtkRungeKutta4())
    tracker.SetInputData(grid)
    tracker.SetSourceData(seeds)
    tracker.SetSurfaceData(surface)
    tracker.SetStepFactor(factor)
    tracker.SetStepFactorMin(0.5 * factor)
    tracker.SetStepFactorMax(1.5 * factor)
    tracker.SetMaximumNumberOfSteps(10 ** 8)
    tracker.SetMaximumIntegrationTime(1.05 * END)
    tracker.Update()
    out = tracker.GetOutput()
    clock = vtk_to_numpy(out.GetPointData().GetArray("IntegrationTime"))
    speed = vtk_to_numpy(out.GetPointData().GetArray("ParticleVelocity"))
    place = vtk_to_numpy(out.GetPoints().GetData()).astype(float)
    seed = vtk_to_numpy(out.GetCellData().GetArray("SeedId"))
    end, length, steps = np.empty_like(x), np.empty(len(x)), []
    for c in range(out.GetNumberOfCells()):
        ids = out.GetCell(c).GetPointIds()
        ids = np.array([ids.GetId(i) for i in range(ids.GetNumberOfIds())])
        t, p, w = clock[ids], place[ids], speed[ids]
        if t[-1] < END:
            raise RuntimeError(f"particle {seed[c]} ended at {t[-1]} s, before {END} s")
        i = int(np.searchsorted(t, END)) - 1
        h, s = t[i + 1] - t[i], (END - t[i]) / (t[i + 1] - t[i])
        end[seed[c]] = ((1 + 2 * s) * (1 - s) ** 2 * p[i] + s * (1 - s) ** 2 * h * w[i]
                        + s * s * (3 - 2 * s) * p[i + 1] + s * s * (s - 1) * h * w[i + 1])
        length[seed[c]] = np.linalg.norm(np.diff(p[:i + 2], axis=0), axis=1).sum()
        steps.append(i + 1)
    return end, length, (min(steps), max(steps))


# --- records (the v1 rules of ../scikit-fem/generate_acoustics3d.py) -------------------------------------------------

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    began, runs = time.time(), []
    for factor in FACTORS:
        runs.append(trace(factor))
        print(factor, runs[-1][2], round(time.time() - began, 1), "s")
    changes = [float((np.linalg.norm(b[0] - a[0], axis=1) / b[1]).max()) for a, b in zip(runs, runs[1:])]
    print("largest change of an end point over the path length:", changes)
    arrays = {"end_position": runs[-1][0], "path_length": runs[-1][1]}
    inputs = {
        "box": "[-1, 1]^3 m, 5^3 cubes of six tetrahedra, interior vertices moved by 0.08 (sin(9y+1), sin(8z+2), "
               "sin(7x+3)) m; particle_drag_case.mesh()",
        "flow": "0.3 (-y + 0.3 sin 2z, x, 0.5 cos 2x) m/s at the vertices, linear in each tetrahedron",
        "particle_diameter_m": DIAMETER, "particle_density_kg_per_m3": PARTICLE, "dynamic_viscosity_pa_s": VISCOSITY,
        "mass_density_kg_per_m3": FLUID, "gravitational_acceleration_m_per_s2": list(GRAVITY), "end_time_s": END,
        "particles": "k = 0..11: position (0.5 cos(k/2), 0.5 sin(k/2), 0.1 + 0.03 k) m, velocity 0.2 (cos k, sin k, 0) m/s",
        "values": "position of each particle at the end time and the length of its path",
    }
    digest = values_digest(arrays)
    names = {"end_position": "m", "path_length": "m"}
    record = {
        "schema": "openphysics.reference-values/1", "case": "particle_drag",
        "physics": "spheres with Schiller-Naumann drag, gravity and buoyancy in a given flow on a tetrahedral mesh",
        "comparison": "different-discretization",
        "role": "independent code-to-code reference: VTK's cell locator, interpolation and Runge-Kutta steps on the "
                "same mesh and vertex velocities; not convergence evidence",
        "references": [{
            "tool": "vtk", "version": vtk.vtkVersion().GetVTKVersion(),
            "build": f"PyPI wheel vtk-{vtk.vtkVersion().GetVTKVersion()} (cp312, manylinux x86_64)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://gitlab.kitware.com/vtk/vtk",
            "install": {"kind": "pip", "command": f"python -m pip install vtk=={vtk.vtkVersion().GetVTKVersion()}",
                        "lock": "none; a separate environment with vtk and NumPy"},
            "settings": {"tracker": "vtkLagrangianParticleTracker, vtkLagrangianMatidaIntegrationModel, vtkRungeKutta4",
                         "step_factors": list(FACTORS), "steps_of_a_particle_at_the_finest": list(runs[-1][2])},
            "discretization": {"kind": "linear interpolation on vtkTetra cells, Runge-Kutta 4 in time"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh and flow from the NumPy rule beside the generator; no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64 (path points stored by VTK as float32)",
                        "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(time.time() - began, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["mesh, vertex velocities, fluid and particle properties, gravity with buoyancy, start",
                    "drag law: 1 + 0.15 Re^0.687 times Stokes drag"],
        "not_matched": ["point location, time integration and step choice are VTK's"],
        "reference_self_check": ["largest change of an end point over its path length between successive step factors: "
                                 + ", ".join(f"{c:.2e}" for c in changes)],
        "failed_or_discarded": ["a first choice of start velocities, 0.2 (cos k, sin 2k, 0), left particle 11 nearly at "
                                "rest; its first VTK step was 0.26 s at factor 1e-3, longer than the relaxation time, "
                                "and diverged. The start speeds were made equal; nothing else was changed"],
        "not_run": ["macOS and Windows", "walls: no particle reaches one"],
        "values": [{"name": n, "unit": names[n], "dtype": a.dtype.str, "shape": list(a.shape), "data": a.ravel().tolist()}
                   for n, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "not logged; source: generator"},
        "regeneration": [],
    }
    path = out / "particle_drag.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main(sys.argv[1])
