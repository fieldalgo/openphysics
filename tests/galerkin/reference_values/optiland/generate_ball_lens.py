# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Optiland traces of a ray bundle through a glass ball (registered check G12).

    python tests/galerkin/reference_values/optiland/generate_ball_lens.py OUTPUT_DIR

writes ball_lens.json (openphysics.reference-values/1). Run it in a separate environment with Optiland 0.7.0;
nothing from openphysics is imported.

The ball (radius 0.5, index 1.5, in air) is two spherical surfaces 1.0 apart; Optiland's axis z is the case's x. The
40 rays are those of tests/galerkin/ray_lens_cases.py bundle(), by the same rule. Lengths are Optiland's
millimetres here and metres there: geometrical optics has no length of its own.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np
from optiland.materials import IdealMaterial
from optiland.optic import Optic
from optiland.rays import RealRays

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_ball_lens.py"
CONSUMER = "tests/galerkin/test_ray_tracing.py"

RADIUS, GLASS, COUNT, SEED = 0.5, 1.5, 40, 7
FOCUS = GLASS * RADIUS / (2 * (GLASS - 1))


def bundle():
    rng = np.random.default_rng(SEED)
    radius, angle = 0.5 * RADIUS * np.sqrt(rng.uniform(0, 1, COUNT)), rng.uniform(0, 2 * np.pi, COUNT)
    d = np.column_stack([np.ones(COUNT), rng.uniform(-0.05, 0.05, (COUNT, 2))])
    centre = np.column_stack([np.zeros(COUNT), radius * np.cos(angle), radius * np.sin(angle)])
    return centre - 0.9 * d, d / np.linalg.norm(d, axis=1)[:, None]


def trace(x, d):
    """The points on the plane x = FOCUS and the directions there."""
    lens = Optic()
    lens.add_surface(index=0, radius=np.inf, thickness=1.0)
    lens.add_surface(index=1, radius=RADIUS, thickness=2 * RADIUS, material=IdealMaterial(n=GLASS), is_stop=True)
    lens.add_surface(index=2, radius=-RADIUS, thickness=FOCUS - RADIUS)
    lens.add_surface(index=3)
    lens.set_aperture(aperture_type="EPD", value=0.5)
    lens.set_field_type(field_type="angle")
    lens.add_field(y=0)
    lens.add_wavelength(value=0.55, is_primary=True)
    # the first surface's vertex is Optiland's origin: the ball's centre lies at z = RADIUS
    rays = RealRays(x[:, 1], x[:, 2], x[:, 0] + RADIUS, d[:, 1], d[:, 2], d[:, 0], np.ones(COUNT), np.full(COUNT, 0.55))
    lens.surface_group.trace(rays)
    end = np.column_stack([rays.z - RADIUS, rays.x, rays.y])
    return end, np.column_stack([rays.N, rays.L, rays.M])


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
    began = time.time()
    x, d = bundle()
    end, direction = trace(x, d)
    if not np.allclose(end[:, 0], FOCUS, rtol=0, atol=1e-12):
        raise RuntimeError("the rays did not end on the focal plane")
    arrays = {"focal_plane_position": np.ascontiguousarray(end), "ray_direction": np.ascontiguousarray(direction)}
    units = {"focal_plane_position": "m", "ray_direction": "1"}
    inputs = {"radius": RADIUS, "refractive_index": GLASS, "focal_plane": FOCUS, "ray_count": COUNT, "seed": SEED,
              "start": x.tolist(), "direction": d.tolist(),
              "values": "points on the plane x = focal_plane, the ball's centre being the origin, and directions there"}
    digest = values_digest(arrays)
    version = metadata.version("optiland")
    record = {
        "schema": "openphysics.reference-values/1", "case": "ball_lens",
        "physics": "geometrical rays through a glass ball in air",
        "comparison": "different-discretization",
        "role": "independent code-to-code reference: Optiland intersects exact spheres, without a mesh",
        "references": [{
            "tool": "optiland", "version": version, "build": f"PyPI wheel optiland-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT", "source": "https://github.com/HarrisonKramer/optiland",
            "install": {"kind": "pip", "command": f"python -m pip install optiland=={version}",
                        "lock": "none; a separate environment"},
            "settings": {"trace": "Optic.surface_group.trace of RealRays, NumPy backend, IdealMaterial(n=1.5)"},
            "discretization": {"kind": "sequential trace through two exact spherical surfaces"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIR",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(time.time() - began, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["radius, index, focal plane and rays"],
        "not_matched": ["galerkin meets flat triangles whose corners lie on the sphere; Optiland meets the sphere"],
        "reference_self_check": [], "failed_or_discarded": [], "not_run": ["macOS and Windows"],
        "values": [{"name": n, "unit": units[n], "dtype": a.dtype.str, "shape": list(a.shape), "data": a.ravel().tolist()}
                   for n, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "not logged; source: generator"},
        "regeneration": [],
    }
    path = out / "ball_lens.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main(sys.argv[1])
