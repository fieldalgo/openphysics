# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared helpers of the open-boundary validation (tests/simcase/test_open_boundary_*.py): the
documents Studio's optical-shapes-v9 builder writes, mesh scaling, the solve, the slab reference.

Since slice T2 the builder adds a second search (pml.pml_additional_searches, 16 near
(t + 1.444) / 2) to an open document. The engine validations of P1 and P3 (V1 to V8, mode
identity, group index) validate the PML and the post-processing, not the selection: they solve
the single-search documents of P1, ``build(..., single=True)``, the builder's document without that
key (byte for byte what the builder wrote before T2). The Studio defaults, with both searches, are
covered by W1, W4 and W6 (test_pml_additional_searches.py) and the Studio checks.

Mesh scaling multiplies every element length of the built document (mesh.element_size, the
grading's near and far, each shape's element_size); refinement_distance is a distance and stays.
"""
from __future__ import annotations

import copy
import functools
import hashlib
import json
import multiprocessing
import shutil
import subprocess
import unittest.mock
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pytest

import physmat
import refsol.lossy_slab
import simcase
from simcase import Document, run

HERE = Path(__file__).resolve().parent
#: the imported simcase package's page modules: the source tree here, the installed wheel in the installed-package run
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
FIXTURES = HERE / "studio_session_fixtures"
WAVELENGTH = 1.55e-6
DB = 10 * np.log10(np.e)

_BUILD = r"""
const O = await import(process.argv[1]);
const [kind, modes, t, target, edges, single] = process.argv.slice(2);
const strip = {name: 'Core', type: 'rect', material: 'Silicon', x: -250, y: 0, w: 500, h: 220};
const film = {name: 'Film', type: 'rect', material: 'Silicon', x: -1500, y: 0, w: 3000, h: 220};
const substrate = {name: 'Substrate', type: 'rect', material: 'Silicon', x: -1500, y: -1200, w: 3000, h: 700};
const shapes = {template: [strip], slab: [film, substrate], strip_substrate: [strip, substrate]}[kind];
const openBoundary = {edges: JSON.parse(edges), thickness: Number(t)};
if (target !== '-') openBoundary.target = Number(target);
const state = {electric: false, heat: false, structure: false, optics: true, wavelength: 1550, coreMesh: 30,
  modeCount: Number(modes), shapes};
const setup = {materials: {Core: 'Silicon', Oxide: 'Silica', Heater: ''}};
let doc;
if (Number(t) === 1000) doc = O.opticalDocument({...state, openBoundary}, setup);
else {
  // another thickness: the builder's own extrusion of its closed document (the page offers 1 um only)
  const B = await import(new URL('workspace-open-boundary.mjs', process.argv[1]).href);
  const checked = B.checkOpenBoundary({...openBoundary, thickness: 1000}, shapes);
  doc = B.applyOpenBoundary(O.opticalDocument(state, setup), {...checked, thickness: Number(t)});
}
// P1's single-search document: the key deleted, every other key in its place
if (single === 'single' && doc.physics.em1.pml) delete doc.physics.em1.pml.pml_additional_searches;
process.stdout.write(JSON.stringify(doc));
"""
ALL = {"left": "open", "right": "open", "bottom": "open", "top": "open"}
TOP_BOTTOM = {"left": "closed", "right": "closed", "bottom": "open", "top": "open"}
CLOSED = {"left": "closed", "right": "closed", "bottom": "closed", "top": "closed"}


def node():
    found = shutil.which("node")
    if found is None:
        pytest.skip("node is not installed; the studio_open_boundary.cjs suite checks the page modules")
    return found


def build(kind, modes, thickness=1000, target="-", edges=ALL, script=_BUILD, single=False):
    """The document Studio's optical-shapes-v9 builder writes (exact text); with ``single`` P1's
    single-search document (without pml.pml_additional_searches)."""
    done = subprocess.run([node(), "--input-type=module", "-e", script, (STATIC / "workspace-optical.mjs").as_uri(),
                           kind, str(modes), str(thickness), str(target), json.dumps(edges), "single" if single else "both"],
                          capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    return done.stdout


def scaled(text, factor):
    d = json.loads(text)
    nm = lambda v: f"{float(v.split()[0]) * factor:g} nm"       # noqa: E731
    d["mesh"]["element_size"] = nm(d["mesh"]["element_size"])
    for key in ("near", "far"):
        d["mesh"]["grading"][key] = nm(d["mesh"]["grading"][key])
    for shape in d["geometry"]["shapes"]:
        if "element_size" in shape:
            shape["element_size"] = nm(shape["element_size"])
    return d


def nearest(d, count=8):
    """The document with a search of ``count`` candidates near its target instead of the shipped 32. The finer meshes of a
    convergence study take it, a third of the solves: the first mode is the same, which the coarsest mesh checks."""
    d = copy.deepcopy(d)
    assert d["physics"]["em1"]["pml"]["pml_search_mode_count"] == 32
    d["physics"]["em1"]["pml"]["pml_search_mode_count"] = count
    return d


def solve(d):
    d = copy.deepcopy(d)
    d["results"] = {"plots": False}
    r = run(Document.from_dict(d), False)
    point = r.open_boundary[0]
    chosen = {c["candidate"]: c for c in point["candidates"]}
    fraction = [chosen[i]["physical_l2_fraction"] for i in point["selected_candidates"]]
    return r.effective_index[0], r.propagation_loss()[0] / 100, np.asarray(fraction), point["candidates"]


def two_at_a_time(function, arguments):
    """[function(a) for a in arguments], in two processes: the meshes of a convergence study do not depend on each
    other. Each process solves with the caller's thread settings. Give the largest first. ``function`` belongs to
    this module, which the processes import by name."""
    with ProcessPoolExecutor(2, mp_context=multiprocessing.get_context("spawn")) as pool:
        return list(pool.map(function, arguments))


def loss_of(d):
    """The losses of the document's modes in dB/cm."""
    return solve(d)[1]


def group_index_of(d):
    """(group index, effective index) of the first mode, and the reasons of the method."""
    d = copy.deepcopy(d)
    d["results"] = {**d.get("results", {}), "plots": False}
    r = run(Document.from_dict(d), False)
    return complex(r.group_index()[0, 0]), complex(r.effective_index[0, 0]), r.group_index_method["reasons"]


def silicon_and_silica():
    return tuple(complex(physmat.material(name).refractive_index(vacuum_wavelength=WAVELENGTH))
                 for name in ("Si", "SiO2"))


def slab_reference(pol):
    si, sio2 = silicon_and_silica()
    return refsol.lossy_slab.substrate_leaky_mode(refractive_index=(sio2, si, sio2, si), thickness=(0.22e-6, 0.5e-6),
                                                  vacuum_wavelength=WAVELENGTH, pol=pol)


def db_per_cm(n):
    return 4 * np.pi * n.imag / WAVELENGTH * DB / 100


def fixed_order_limit(h, values, p):
    """L0 of the least-squares fit L = L0 + C h**p with the order p fixed, over any number of levels."""
    h, values = np.asarray(h, float), np.asarray(values, float)
    design = np.column_stack([np.ones_like(h), h ** p])
    (l0, _), *_ = np.linalg.lstsq(design, values, rcond=None)
    return float(l0)


def physical_modes(candidates):
    return [complex(c["effective_index"]["re"], c["effective_index"]["im"]) for c in candidates
            if c["physical_l2_fraction"] >= 0.97 and c["effective_index"]["re"] > 1.45 and c["relative_residual"] <= 1e-8
            and "negative_imaginary_index" not in c["reasons"]]


def searches_once():
    """A context in which each distinct search of the PML mode solver (the same mesh, materials, layer, target and count, to the bit)
    is solved once: several documents of one design differ only in what they select from the same candidates. The arrays are handed
    out as copies. For a module fixture; a test that changes the solver itself must not use it."""
    from simcase import physics_pml_modes as kernel
    original, kept = kernel.solve_modes, {}

    def solve_modes(mesh, eps, k0, n_target, count, **options):
        arrays = [mesh.nodes, mesh.triangles, eps, *(options[k] for k in sorted(options))]
        key = (float(k0), float(n_target), int(count), *sorted(options),
               *(hashlib.sha256(repr((np.shape(a), np.asarray(a).dtype.str)).encode() + np.asarray(a).tobytes()).digest()
                 for a in arrays))
        if key not in kept:
            kept[key] = original(mesh, eps, k0, n_target, count, **options)
        n, space, et, ez = kept[key]
        return n.copy(), space, et.copy(), ez.copy()
    return unittest.mock.patch.object(kernel, "solve_modes", solve_modes)


@functools.lru_cache(maxsize=None)
def reference_modes(text, target):
    """The physical modes of a 32-candidate search near ``target``, a tuple; solved once per document."""
    wide = json.loads(text)
    wide["physics"]["em1"]["pml"].pop("pml_additional_searches", None)      # one search, near target
    wide["physics"]["em1"]["pml"]["pml_search_mode_count"] = 32
    wide["physics"]["em1"]["target_effective_index"] = target
    return tuple(physical_modes(solve(wide)[3]))


def mode_near(d, z):
    """The variant's mode nearest the reference mode z, by a search targeted at Re z (32 candidates)."""
    d = copy.deepcopy(d)
    d["physics"]["em1"]["pml"].pop("pml_additional_searches", None)         # one search, near Re z
    d["physics"]["em1"]["target_effective_index"] = round(float(z.real), 6)
    d["physics"]["em1"]["pml"]["pml_search_mode_count"] = 32
    n, loss, fraction, _ = solve(d)
    physical = fraction >= 0.97
    assert physical.any(), ("no physical mode near", z, n, fraction)
    i = np.flatnonzero(physical)[np.argmin(abs(n[physical] - z))]
    return n[i], loss[i]


def independent(reference, d, where):
    for z, l in zip(*reference):
        n, loss = mode_near(d, z)
        assert abs(n.real - z.real) <= 5e-4, (where, n, z)
        assert abs(loss / l - 1) <= 0.01, (where, loss, l)
