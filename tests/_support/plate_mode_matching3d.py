"""Mode matching for a thin layer over a part of a duct's section, and for one that covers a side cavity of a box: numpy only,
no finite elements.

exp(-i omega t); a layer lets p1 - p2 = Z v through, v from side 1 to side 2. Rigid walls, SI units. Cosine modes on rigid
sections, so finite lengths are exact for each mode."""
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from numpy.polynomial.legendre import leggauss


def _cosines(size, count):
    """(wave numbers, norms) of the cosines that are orthonormal on (0, size)."""
    n = np.arange(count)
    return n * np.pi / size, np.sqrt(np.where(n, 2.0, 1.0) / size)


def _along(square):
    k = np.sqrt(np.asarray(square, dtype=complex))
    return np.where(k.imag < 0, -k, k)


def _cot_csc(k, length):
    """cot and 1 / sin of k length, without overflow for a mode that dies out."""
    once = np.exp(1j * k * length)
    return 1j * (1 + once ** 2) / (once ** 2 - 1), 2j * once / (once ** 2 - 1)


def _open_edge(edge, size, trials, modes):
    """Trial functions sqrt(1 - t^2) T_2n(t), t = x / edge, for a jump on (0, edge) that dies out like the root of the distance
    from the rim at ``edge``: (integrals with the section's cosines, their mass matrix, integrals of the cosines on (0, edge))."""
    k, norm = _cosines(size, modes)
    angle, weight = leggauss(int(k[-1] * edge) // 2 + 4 * trials + 40)
    angle, weight = np.pi / 4 * (angle + 1), np.pi / 4 * weight
    t, slope = np.sin(angle), np.cos(angle)                     # dt = slope d(angle), and sqrt(1 - t^2) = slope
    shape = slope[:, None] * chebvander(t, 2 * trials - 2)[:, ::2]
    weight = weight * slope * edge
    waves = np.cos(np.outer(t * edge, k)) * norm
    return (shape * weight[:, None]).T @ waves, (shape * weight[:, None]).T @ shape, weight @ waves


def duct_with_patch(Z, *, frequency, rho, c, velocity, size, lengths, patch, end, trials=10, modes=400):
    """A duct of section ``size`` driven at z = 0 with ``velocity``, with a layer Z on 0 < x < patch[0], 0 < y < patch[1] at
    z = lengths[0] and the impedance ``end`` at lengths[1] behind it. (mean pressure at the drive, at the end, on side 1 and
    side 2 of the layer, the share of the power that the layer takes)."""
    w = 2 * np.pi * frequency
    (kx, _), (ky, _) = _cosines(size[0], modes), _cosines(size[1], modes)
    k = _along((w / c) ** 2 - kx[:, None] ** 2 - ky ** 2)
    wave = w * rho / k                                          # p / v of a mode that travels
    drive = np.zeros((modes, modes))
    drive[0, 0] = velocity * np.sqrt(size[0] * size[1])
    cot, csc = _cot_csc(k, lengths[0])
    front, given = 1j * wave * cot, 1j * wave * csc * drive      # p1 = given - front V
    turn, back = np.exp(1j * k * lengths[1]), (end - wave) / (end + wave)
    behind = wave * (1 + back * turn ** 2) / (1 - back * turn ** 2)                        # p2 = behind V
    (one, mass1, all1), (two, mass2, all2) = (_open_edge(e, s, trials, modes) for e, s in zip(patch, size))
    admittance = 1 / (front + behind)                            # V = admittance (given - jump)
    left = np.einsum("pm,rm,mn->prn", one, one, admittance, optimize=True)
    matrix = np.einsum("prn,qn,sn->pqrs", left, two, two, optimize=True) + np.einsum("pr,qs->pqrs", mass1, mass2) / Z
    right = one @ (admittance * given) @ two.T
    jump = np.linalg.solve(matrix.reshape(right.size, -1), right.ravel()).reshape(right.shape)
    V = admittance * (given - one.T @ jump @ two)
    p0 = 1j * wave * (cot * drive - csc * V)
    ends = wave * V * turn * (1 + back) / (1 - back * turn ** 2)
    whole, share = np.sqrt(size[0] * size[1]), np.outer(all1, all2) / (patch[0] * patch[1])
    lost = 0.5 * np.real(1 / Z) * np.einsum("pq,pr,qs,rs->", jump.conj(), mass1, mass2, jump).real
    return np.array([p0[0, 0] / whole, ends[0, 0] / whole, np.sum(share * (given - front * V)), np.sum(share * behind * V),
                     lost / (0.5 * np.sum(p0 * drive).real)])


def side_cavity(Z, *, frequency, rho, c, velocity, box, opening, depth, fluid, trials=10, modes=400):
    """A rigid box driven over z = 0 with ``velocity``; in its wall x = box[0] the opening (y0, y1, z0, z1), covered by the
    layer, and behind it a rigid cavity of that section and ``depth`` that holds ``fluid`` (density, bulk modulus). (mean
    pressure at the drive, on side 1 and side 2 of the layer, the layer's share of the power)."""
    w, (lx, ly, lz), (y0, y1, z0, z1) = 2 * np.pi * frequency, box, opening
    k = w / c

    def meet(start, stop, size):
        """Integrals of the opening's cosines times the wall's."""
        (own, norm), (wall, wall_norm) = _cosines(stop - start, trials), _cosines(size, modes)
        x, weight = leggauss(int(wall[-1] * (stop - start)) // 2 + 2 * trials + 40)
        x, weight = start + (stop - start) * (x + 1) / 2, (stop - start) / 2 * weight
        return x, weight, np.cos(np.outer(x - start, own)) * norm, np.cos(np.outer(x, wall)) * wall_norm

    y, wy, own_y, wall_y = meet(y0, y1, ly)
    z, wz, own_z, wall_z = meet(z0, z1, lz)
    over_y, over_z = (own_y * wy[:, None]).T @ wall_y, (own_z * wz[:, None]).T @ wall_z
    (ky, _), (kz, _) = _cosines(ly, modes), _cosines(lz, modes)
    kx = _along(k * k - ky[:, None] ** 2 - kz ** 2)
    room = 1j * w * rho * _cot_csc(kx, lx)[0] / kx                # p1 = direct - room V
    (qy, _), (qz, _) = _cosines(y1 - y0, trials), _cosines(z1 - z0, trials)
    kc = _along(w * w * fluid[0] / fluid[1] - qy[:, None] ** 2 - qz ** 2)
    inside = 1j * w * fluid[0] * _cot_csc(kc, depth)[0] / kc      # p2 = inside V
    left = np.einsum("pm,rm,mn->prn", over_y, over_y, room, optimize=True)
    matrix = np.einsum("prn,qn,sn->pqrs", left, over_z, over_z, optimize=True).reshape(trials ** 2, -1)
    level = 1j * w * rho * velocity / (k * np.sin(k * lz))        # without the opening p = level cos(k (lz - z))
    direct = np.outer((own_y * wy[:, None]).sum(axis=0), (own_z * wz[:, None]).T @ (level * np.cos(k * (lz - z))))
    V = np.linalg.solve(matrix + np.diag((inside + Z).ravel()), direct.ravel()).reshape(trials, trials)
    # mean over the drive of what each wall mode sends back: only those without a change along y
    sent = over_y[:, 0] @ V @ over_z / np.sqrt(ly) * _cosines(lz, modes)[1]
    drive = level * np.cos(k * lz) - np.sum(1j * w * rho * sent / (kx[0] ** 2 * lx))
    root = np.sqrt((y1 - y0) * (z1 - z0))
    lost = 0.5 * np.real(Z) * np.sum(abs(V) ** 2)
    return np.array([drive, (inside + Z)[0, 0] * V[0, 0] / root, inside[0, 0] * V[0, 0] / root,
                     lost / (0.5 * drive.real * velocity * lx * ly)])


def extrapolated(solve, modes):
    """The value for ever more modes, from ``modes`` and twice as many: the error falls as 1 / modes."""
    return 2 * solve(2 * modes) - solve(modes)
