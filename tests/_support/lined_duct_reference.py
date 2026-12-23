"""A duct with a porous lining behind a rigid wall, solved by mode matching, apart from every finite-element code.

Half a planar duct: the airway 0 < y < h (y = 0 the centre plane), the lining h < y < h + d along 0 < x < length, hard
walls elsewhere. exp(-i omega t); a plane wave of 1 Pa arrives from the left and leaves to the right for good."""
import numpy as np
import scipy.linalg

from porous_reference import plain
from thermoviscous_reference import Air


class LinedDuct:
    def __init__(self, foam, h, d, length, air=Air(), lining_modes=36, duct_modes=18, degree=40, plate=None):
        w, (rho, bulk) = air.omega, foam.fluid(air)
        (rho0, bulk0), g = plain(air), np.polynomial.legendre.leggauss(degree + 4)
        x, weight = g
        legendre = np.polynomial.legendre
        value = legendre.legvander(x, degree)
        slope = np.stack([legendre.legval(x, legendre.legder(row)) for row in np.eye(degree + 1)], axis=1)
        # the two hat functions, then polynomials that vanish at both ends
        shape = np.column_stack([(1 - x) / 2, (1 + x) / 2, value[:, 2:] - value[:, :-2]])
        steep = np.column_stack([np.full(len(x), -0.5), np.full(len(x), 0.5), slope[:, 2:] - slope[:, :-2]])
        # with a plate of impedance ``plate`` on the lining the two layers have their own value at y = h
        n, own = 2 * degree + 1 + (plate is not None), 1 if plate is None else 2 * degree + 1
        inner = np.arange(degree - 1)
        layers = ((np.r_[0, 1, 3 + inner], h, rho0, bulk0), (np.r_[own, 2, degree + 2 + inner], d, rho, bulk))
        light, stiff, soft = (np.zeros((n, n), dtype=complex) for _ in range(3))
        for dofs, size, r, k in layers:
            at = np.ix_(dofs, dofs)
            mass = (shape.T * weight) @ shape * size / 2
            light[at] += mass / r
            soft[at] += mass / k
            stiff[at] += (steep.T * weight) @ steep * 2 / size / r
        if plate is not None:
            stiff[np.ix_([1, own], [1, own])] += -1j * w / plate * np.array([[1, -1], [-1, 1]])
        square, modes = scipy.linalg.eig(w * w * soft - stiff, light)
        wave = np.sqrt(square + 0j)
        wave = np.where(wave.imag < 0, -wave, wave)
        keep = np.argsort(wave.imag)[:lining_modes]
        self.wave, modes = wave[keep], modes[:, keep]
        modes = modes / np.sqrt(np.einsum("im,ij,jm->m", modes, light, modes))
        y, number = (x + 1) / 2 * h, np.arange(duct_modes)
        duct = np.cos(np.outer(y, number) * np.pi / h) * np.sqrt((2 - (number == 0)) / h)
        self.share = (duct * (weight * h / 2)[:, None]).T @ (shape @ modes[layers[0][0]])
        axial = np.sqrt((w / air.c) ** 2 - (number * np.pi / h) ** 2 + 0j)
        # pressure continuous over the airway; velocity over the whole height, none on the lining's end walls
        arrive = np.zeros(duct_modes, dtype=complex)
        arrive[0] = np.sqrt(h)
        gain, along, over = self.share.T @ (axial[:, None] * self.share) / rho0, np.diag(self.wave), np.exp(1j * self.wave * length)
        system = np.block([[along + gain, (gain - along) * over], [(along - gain) * over, -along - gain]])
        right = np.r_[2 * self.share.T @ (axial * arrive) / rho0, np.zeros(lining_modes)]
        both = np.linalg.solve(system, right)
        self.forward, self.backward, self.length, self.h = both[:lining_modes], both[lining_modes:], length, h
        passed = self.share @ (over * self.forward + self.backward)
        self.transmission_loss = float(-20 * np.log10(abs(passed[0]) / np.sqrt(h)))
        z = w / self.wave[0] * self.share[0, 0] ** 2 / (rho0 * air.c)
        self.one_mode_loss = float(-20 * np.log10(abs(2 / (2 * np.cos(self.wave[0] * length)
                                                           - 1j * np.sin(self.wave[0] * length) * (z + 1 / z)))))

    def airway_mean(self, x):
        """The pressure's mean over the airway at x, in Pa."""
        x = np.asarray(x)[..., None]
        waves = self.forward * np.exp(1j * self.wave * x) + self.backward * np.exp(1j * self.wave * (self.length - x))
        return waves @ self.share[0] / np.sqrt(self.h)
