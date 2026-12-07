# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Test support for galerkin.reduced_heat3d: the R2 checkerboard and a greedy stopped after a fixed number of steps.

``greedy_steps`` repeats the loop of build_reduced_steady_heat_3d (the same training set, start and
orthonormalisation, on the product's internal _Affine) and stops after ``steps`` basis vectors. It is
not part of the public API: it exists so a test can reach the first basis vectors of R2, whose public
build is refused at max_basis. ``bound_at`` evaluates relative_error_bound with the first n vectors.
"""
import numpy as np

from galerkin import reduced_heat3d as rh
from galerkin.mesh3d import Mesh3D, box_mesh

R2_NAMES = ["r1", "r2", "r3", "r4"]
R2_RANGE = {"thermal_conductivity": {n: (0.1, 10.0) for n in R2_NAMES},
            "heat_transfer_coefficient": {"z1": (1.0, 100.0)}}
R2_SOURCE = {"r1": 1e6, "r2": 0.0, "r3": 0.0, "r4": 0.0}


def checkerboard(n=16):
    box = box_mesh(1.0, 1.0, 0.25, n, n, n//4)
    centroid = box.nodes[box.tets].mean(axis=1)
    labels = (centroid[:, 0] > 0.5).astype(int) + 2*(centroid[:, 1] > 0.5).astype(int)
    return Mesh3D(box.nodes, box.tets, regions=labels, region_names=R2_NAMES, tagged_faces=box.tagged_faces)


def greedy_steps(mesh, steps, *, parameter_range, prescribed_temperature, heat_source_density=None,
                 ambient_temperature=None, training_size=512, seed=0):
    """(affine, basis, mu_bar): the first ``steps`` vectors of the product greedy."""
    keys, bounds = rh._ranges(mesh, parameter_range)
    regions = [n for k, n in keys if k == "thermal_conductivity"]
    tags = [n for k, n in keys if k == "heat_transfer_coefficient"]
    pieces = rh.adapter.AffineHeat3D(mesh, regions, tags, dict(ambient_temperature or {}), prescribed_temperature,
                                     heat_source_density, None)
    mu_bar = np.sqrt(bounds[:, 0]*bounds[:, 1])
    logs = np.log(bounds)
    training = np.exp(logs[:, 0] + np.random.default_rng(seed).random((training_size, len(keys)))*(logs[:, 1] - logs[:, 0]))
    affine = rh._Affine(pieces, mu_bar)
    basis = np.zeros((len(pieces.free), 0))
    candidate = mu_bar
    for _ in range(steps):
        vector = affine.full(candidate)
        for _ in range(2):
            vector -= basis @ (basis.T @ (affine.inner @ vector))
        vector /= np.sqrt(vector @ (affine.inner @ vector))
        basis = np.column_stack([basis, vector])
        affine.add(basis, vector)
        bounds_now = np.array([affine.online(mu, mu_bar)[1] for mu in training])
        candidate = training[int(np.argmax(bounds_now))]
    return affine, basis, mu_bar


def bound_at(affine, mu, mu_bar, n):
    """relative_error_bound at mu with the first n basis vectors."""
    q = len(mu)
    matrix = sum(t*a[:n, :n] for t, a in zip(mu, affine.reduced_ops))
    rhs = affine.reduced_rhs0[:n] + sum(t*b[:n] for t, b in zip(mu, affine.reduced_rhs))
    c = np.linalg.solve(matrix, rhs)
    phi = np.concatenate([[1.0], mu, -np.kron(c, mu)])
    dual = np.linalg.norm(affine.residual_terms[:, :1 + q + q*n] @ phi)
    return dual/np.sqrt(np.min(mu/mu_bar))/np.sqrt(c @ (matrix @ c))
