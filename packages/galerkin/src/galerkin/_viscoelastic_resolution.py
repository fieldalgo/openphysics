# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a viscoelastic flow result says about its own mesh: the resolution indicators of galerkin.viscoelastic_flow2d.

Private. Read from a finished result: the P1 log-conformation Psi and the polymer stress tau_p at the vertices of a
triangle mesh. For a vertex v with triangles T(v), h_v the largest longest edge of T(v), |.| the spectral norm of a
symmetric 2x2 matrix and w(v) = |tau_p(v)| / max over the vertices of |tau_p|:

- B_w(v) = w(v) h_v max over T, T' in T(v) of |grad Psi_T - grad Psi_T'|_F, the Frobenius norm of the whole jump
  (the xx, xy and yy parts of both gradient components, xy counted twice), so the value does not change when the
  mesh and the flow are rotated together. Zero for a Psi linear across the patch.
- A_w(v) = w(v) max over T in T(v) and the vertices u of T of |Psi(u) - Psi(v)|.
- B and A: the same without the weight w.

Vertices listed in ``excluded`` (where Psi is held, at an inflow) get 0; they still enter their neighbours' values.
"""
import numpy as np

__all__ = []

NAMES = ("B_w", "A_w", "B", "A")


def spectral_norm(m):
    """|m|, the largest absolute eigenvalue of the symmetric 2x2 matrices m (..., 2, 2)."""
    m = np.asarray(m, dtype=float)
    a, b, c = m[..., 0, 0], 0.5 * (m[..., 0, 1] + m[..., 1, 0]), m[..., 1, 1]
    return np.abs(0.5 * (a + c)) + np.hypot(0.5 * (a - c), b)


def _gradients(nodes, triangles):
    """(T, 3, 2) the gradients of the three barycentric functions of every triangle."""
    p = nodes[triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    g1 = np.stack([d2[:, 1], -d2[:, 0]], axis=1) / det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], axis=1) / det[:, None]
    return np.stack([-g1 - g2, g1, g2], axis=1)


def _patches(n, triangles):
    """(N, K) the triangles of each vertex, padded with -1."""
    owner = triangles.ravel()
    cell = np.repeat(np.arange(len(triangles)), 3)
    order = np.argsort(owner, kind="stable")
    owner, cell = owner[order], cell[order]
    counts = np.bincount(owner, minlength=n)
    start = np.concatenate([[0], np.cumsum(counts)[:-1]])
    out = np.full((n, max(int(counts.max()), 1)), -1, dtype=int)
    out[owner, np.arange(len(owner)) - start[owner]] = cell
    return out


def weight(tau):
    """w (N,) in [0, 1]: |tau_p| / max |tau_p| (0 everywhere when there is no polymer stress)."""
    size = spectral_norm(tau)
    top = float(np.max(size)) if size.size else 0.0
    return size / top if top > 0 else np.zeros_like(size)


def indicators(nodes, triangles, psi, tau, excluded=(), names=NAMES):
    """{name: (N,) values} for the indicators of the module docstring (``names`` of NAMES), and "h": h_v (N,);
    psi and tau (N, 2, 2)."""
    nodes = np.asarray(nodes, dtype=float)
    triangles = np.asarray(triangles, dtype=int)
    psi = np.asarray(psi, dtype=float)
    n = len(nodes)
    comp = np.stack([psi[:, 0, 0], 0.5 * (psi[:, 0, 1] + psi[:, 1, 0]), psi[:, 1, 1]], axis=1)       # (N, 3)
    grad = np.einsum("tak,tad->tkd", comp[triangles], _gradients(nodes, triangles))                   # (T, 3, 2)
    flat = (grad * np.array([1.0, np.sqrt(2.0), 1.0])[None, :, None]).reshape(len(triangles), 6)
    patch = _patches(n, triangles)
    present = patch >= 0
    vectors = np.where(present[..., None], flat[np.where(present, patch, 0)], np.nan)                # (N, K, 6)
    gap = np.sqrt(np.nansum((vectors[:, :, None, :] - vectors[:, None, :, :]) ** 2, axis=-1))
    gap[~(present[:, :, None] & present[:, None, :])] = 0.0
    jump = gap.max(axis=(1, 2))
    p = nodes[triangles]
    longest = np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1)                    # (T,)
    h = np.where(present, longest[np.where(present, patch, 0)], 0.0).max(axis=1)
    B = h * jump
    w = weight(tau)
    out = {"B_w": w * B, "B": B}
    if "A" in names or "A_w" in names:
        edges = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
        step = spectral_norm(psi[edges[:, 0]] - psi[edges[:, 1]])
        A = np.zeros(n)
        np.maximum.at(A, edges[:, 0], step)
        np.maximum.at(A, edges[:, 1], step)
        out.update({"A_w": w * A, "A": A})
    out = {name: out[name] for name in names}
    excluded = np.asarray(list(excluded), dtype=int)
    for values in out.values():
        values[excluded] = 0.0
    out["h"] = h
    return out
