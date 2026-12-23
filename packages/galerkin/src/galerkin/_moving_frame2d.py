# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The moving frame of a porous absorber in the boundary-layer solve, planar (x, y) or axisymmetric (r, z): Biot's equations in the frame's displacement u and the
pore pressure p (Atalla, Panneton and Debergue, J. Acoust. Soc. Am. 104, 1444, 1998).

exp(-i omega t); S(u) the frame's stress in vacuum, rho and K the fluid of the same pores in a frame at rest:

    div S(u) + omega^2 r u + g grad p = 0,      div W + p / K = 0,      W = grad p / (omega^2 rho) - g u,

W the total displacement (1 - phi) u + phi U. The weak form, int S(u):eps(v) - omega^2 r u.v - g (grad p.v + u.grad q) +
grad p.grad q / (omega^2 rho) - p q / K, is symmetric, and its natural conditions are S n = 0 and W.n continuous: a face towards
gas, another porous region or a pressure needs nothing. Here it is multiplied by rho0 omega^2, as ``_thermoviscous2d.solve_layer``
writes the pressure, whose own blocks already hold rho and K. In (r, z) the weights hold 2 pi r, the strain has the hoop part u_r / r,
and u_r = 0 on the axis. Package-private."""
import numpy as np
import scipy.sparse as sp

from ._thermoviscous2d import TRACE, assemble, energy, hoop_mass, volume, work


def hoop(b, cells, grad, w, phi, points):
    """(int phi_i phi_j / r^2, int phi_i d_d phi_j / r) over ``cells`` of an axisymmetric mesh, the parts of the strain u_r / r."""
    return hoop_mass(b)[cells], np.einsum("tq,qi,tqjd->tdij", w / points[cells][..., 0], phi, grad, optimize=True)


class Frames:
    """The frames of a mesh: their unknowns, matrices and mounting.

    ``materials`` [(cells, r, g, lambda, N)]; ``sheets`` {interface tag: kg/m^2, 0 for a cloth without mass}; ``held`` [(edges, normal
    displacement per edge, slides)] of the walls; ``glued`` the interface tags of layers at rest that hold the frame's face. A cloth that the
    frame carries is a sheet with a flow resistance across it: p_0 - p = -i omega R (W - u).n is the airtight sheet and an interior impedance R. Two frames that touch share their displacement there."""

    def __init__(self, b, gas, materials, sheets, held, glued=()):
        self.b, self.scale = b, gas.rho * gas.omega ** 2
        t = np.concatenate([cells for cells, *_ in materials])
        r, g, lam, n = (np.concatenate([np.full(len(m[0]), m[k], dtype=complex) for m in materials]) for k in (1, 2, 3, 4))
        self.dofs, local = np.unique(b.space.cells[t], return_inverse=True)
        self.number = np.full(b.n2, -1)
        self.number[self.dofs] = np.arange(len(self.dofs))
        self.size = m = len(self.dofs)
        local, w2 = local.reshape(-1, 6), gas.omega ** 2
        grad, w, phi, _psi, points = volume(b)
        grad, w = grad[t], w[t]
        mass = np.einsum("tq,qi,qj->tij", w, phi, phi, optimize=True)
        full = np.einsum("tq,tqic,tqjd->tcdij", w, grad, grad, optimize=True)     # int d_c phi_i d_d phi_j
        trace = full[:, 0, 0] + full[:, 1, 1]

        around = hoop(b, t, grad, w, phi, points) if b.axisymmetric else None

        def stress(lam, n):
            """int S(u):eps(v) with Lame's constants per triangle."""
            lam, n = lam[:, None, None], n[:, None, None]
            parts = [[n * (np.swapaxes(full[:, c, d], 1, 2) + (trace if c == d else 0.0)) + lam * full[:, c, d] for d in (0, 1)] for c in (0, 1)]
            if around is not None:                                       # eps = u_r / r around the axis, and its share of div u
                squared, mixed = around
                parts[0][0] = parts[0][0] + (lam + 2 * n) * squared
                for d in (0, 1):
                    parts[0][d] = parts[0][d] + lam * mixed[:, d]
                    parts[d][0] = parts[d][0] + lam * np.swapaxes(mixed[:, d], 1, 2)
            return sp.bmat([[assemble(local, local, parts[c][d], (m, m)) for d in (0, 1)] for c in (0, 1)], format="csr")

        def moved(value):
            """int value u.v."""
            return sp.block_diag([assemble(local, local, value[:, None, None] * mass, (m, m))] * 2, format="csr")

        slope = np.einsum("tq,qi,tqjd->tdij", w, phi, grad, optimize=True)        # int phi_i d_d phi_j

        def coupled(value):
            """int value grad p.v, (2 m, n2)."""
            return sp.vstack([assemble(local, b.space.cells[t], value[:, None, None] * slope[:, d], (m, b.n2)) for d in (0, 1)],
                             format="csr")

        self.lost_stress, self.lost_mass, self.lost_coupling = stress(lam.imag, n.imag), moved(r.imag), coupled(g.imag)
        elastic, inert = stress(lam, n), moved(r)
        self.own, self.coupling = elastic - w2 * inert, -coupled(g)
        self.stiffness = abs(elastic).diagonal() + w2 * abs(inert).diagonal()
        for tag, density in sheets.items():
            skin, pull = self._sheet(tag, t)
            self.own, self.coupling = self.own - w2 * density * skin, self.coupling - pull
            self.stiffness += w2 * density * skin.diagonal()
        self.held, self.value = np.zeros(2 * m, dtype=bool), np.zeros(2 * m, dtype=complex)
        if b.axisymmetric:
            self.held[:m] = b.on_axis[self.dofs]                         # u_r = 0 there
        for index, shift, slides in held:
            self._hold(index, shift, slides)
        for tag in glued:
            nodes = np.unique(self.number[self._sides(tag, t)[2]])
            self._put(np.concatenate([nodes, nodes + m]), np.zeros(2 * len(nodes)), 0.0)

    def _sides(self, tag, cells):
        """(edges, whether side 1 is the frame's, the nodes on the frame, those on the other side) of an interface."""
        index, one, two = self.b.interfaces[tag]
        inside = np.isin(self.b.owner[index], cells)
        return index, inside, np.where(inside[:, None], one, two), np.where(inside[:, None], two, one)

    def _sheet(self, tag, cells):
        """(int u.v, int (p_frame - p_gas) n.v) over a sheet, n out of the frame. The sheet closes the pores: gas, frame and pore
        air share its normal displacement, and the frame carries the pressure difference and the sheet's inertia."""
        b, m = self.b, self.size
        index, inside, frame, gas = self._sides(tag, cells)
        local = np.einsum("bs,si,sj->bij", b.measure[index], TRACE, TRACE)
        own = self.number[frame]
        mass = assemble(own, own, local, (m, m))
        pull = [assemble(own, frame, side * local, (m, b.n2)) - assemble(own, gas, side * local, (m, b.n2))
                for side in (np.where(inside, 1.0, -1.0) * b.normal[index].T)[:, :, None, None]]
        return sp.block_diag([mass, mass], format="csr"), sp.vstack(pull, format="csr")

    def _hold(self, index, shift, slides):
        normal = self.b.normal[index]
        for c in (0, 1):
            on = np.abs(normal[:, c]) > 0.5 if slides else np.ones(len(index), dtype=bool)
            at = c * self.size + self.number[self.b.dofs[index[on]]].ravel()
            self._put(at, np.repeat(shift[on] * normal[on, c], 3), np.max(np.abs(shift), initial=0.0))

    def _put(self, at, value, size):
        """Hold the unknowns ``at``, which may repeat, at ``value``."""
        one = np.zeros(2 * self.size, dtype=complex)
        one[at] = value
        if np.any(np.abs(one[at] - value) > 1e-9 * size) or np.any(
                self.held[at] & (np.abs(self.value[at] - value) > 1e-9 * max(size, np.abs(self.value).max()))):
            raise ValueError("two walls that hold a moving frame ask for different displacements where they meet: a wall that vibrates "
                             "beside one that does not (put the second in sliding_walls), or a curved wall with outward_normal_velocity")
        self.held[at], self.value[at] = True, value

    def extend(self, matrix, load, x, held):
        """The system of (p, u) from that of p: (matrix, load, x, held, scale)."""
        s = self.scale
        whole = sp.bmat([[matrix, s * self.coupling.T], [s * self.coupling, s * self.own]], format="csr")
        size = np.sqrt(np.mean(np.abs(matrix.diagonal())) / (s * self.stiffness))
        return (whole, np.concatenate([load, np.zeros(2 * self.size)]), np.concatenate([x, self.value]), np.concatenate([held, self.held]),
                np.concatenate([np.ones(len(x)), size]))

    def powers(self, p, u, reaction, omega):
        """(lost in the frame, what its motion adds to the loss in the pores, the power of the walls that move it)."""
        frame = -0.5 * omega * energy(u, self.lost_stress)              # the moduli are E (1 - i eta)
        pores = 0.5 * omega * (omega ** 2 * energy(u, self.lost_mass) + 2 * work(u, self.lost_coupling @ p))
        return frame, pores, 0.5 * work(u, 1j * omega * reaction / self.scale)

    def displacement(self, u):
        """(n2, 2), nan off the frames."""
        out = np.full((self.b.n2, 2), complex(np.nan, np.nan))
        out[self.dofs] = u.reshape(2, -1).T
        return out
