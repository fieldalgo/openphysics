# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Earthquake response of a simply supported beam by a response spectrum (Biggs).

A steel beam of 240 in with a section of 1.4577 x 14 in (E = 30e6 lb/in^2, mass density 0.0098 lb s^2/in^4) stands on two supports that move together. The spectrum is that
of a base acceleration that falls from +g to -g within 0.1 s. Published for the first mode: J. M. Biggs, Introduction to Structural Dynamics (1964), as
quoted by the Abaqus Benchmarks Guide 2016, 1.4.8: 6.1 Hz, a participation factor of 1.27324, 14.2 mm and 140.4 MPa at mid-span.

Bending is antisymmetric about the neutral plane and symmetric about mid-span and mid-width, so an eighth of the beam is solved.

    python examples/galerkin/verification_spectrum_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d
from verification_common import held_on, run

TITLE = "Biggs' beam under a response spectrum"
REFERENCE = {"frequency": (6.1, "Hz"), "participation factor": (1.27324, ""), "displacement": (14.2, "mm"), "stress": (140.4, "MPa")}
LADDER = (2, 4, 8)                          # cells over half of the depth
CI_LADDER = LADDER[:2]
INCH, PSI = 0.0254, 6894.757
SPAN, WIDTH, DEPTH = 240*INCH, 1.4577244*INCH, 14*INCH
STEEL = dict(youngs_modulus=30e6*PSI, poisson_ratio=0.3, mass_density=0.0098*PSI/INCH**2)
FREQUENCY, ACCELERATION = (5.0, 6.0, 6.098, 7.0, 8.0), (2.0, 1.6667, 1.6399, 1.4286, 1.4530)        # Hz, in g


def solve(n):
    along = int(round(SPAN/2/(DEPTH/2/n)))
    mesh = box_mesh(SPAN/2, DEPTH/2, WIDTH/2, along, n, max(1, n//8))
    held = held_on(mesh, [(0, 0.0, (1,)), (0, SPAN/2, (0,)), (1, 0.0, (0,)), (2, 0.0, (2,))])
    spectrum = DesignSpectrum(modal_damping_ratio=0.02, frequency=FREQUENCY, spectral_acceleration=np.array(ACCELERATION)*386.4*INCH)
    result = solve_response_spectrum_3d(mesh, prescribed_displacement=held, excitation_direction=(0.0, 1.0, 0.0), spectrum=spectrum,
                                        mode_count=1, combination='srss', **STEEL)
    middle = int(np.argmin(np.linalg.norm(mesh.nodes - (SPAN/2, 0.0, 0.0), axis=1)))
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    last = np.flatnonzero(centre[:, 0] > SPAN/2*(1 - 1/along))
    stress = np.linalg.lstsq(np.column_stack([np.ones(len(last)), centre[last, 1]]), result.stress[last, 0, 0], rcond=None)[0] @ (1.0, DEPTH/2)
    # the participation factor of the mode scaled to 1 at mid-span
    shape = result.modal_displacement[0]/result.modal_coordinate[0]
    return {"frequency": float(result.natural_frequency[0]), "participation factor": float(abs(result.participation_factor[0]*shape[middle, 1])),
            "displacement": float(result.displacement[middle, 1]*1e3), "stress": float(stress/1e6)}


if __name__ == '__main__':
    run(globals())
