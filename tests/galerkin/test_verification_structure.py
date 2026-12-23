# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, structures.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import numpy as np
import pytest

import verification_assembled_beam as assembled_beam
import verification_cohesive_beam as cohesive_beam
import verification_curved_beam as curved_beam
import verification_deep_beam_vibration as deep_beam_vibration
import verification_double_cross as double_cross
import verification_fibre_composite as fibre_composite
import verification_incompressible_cylinder as incompressible_cylinder
import verification_l_bracket as l_bracket
import verification_laminated_strip as laminated_strip
import verification_long_cylinder_buckling as long_cylinder
import verification_panel_with_hole as panel_with_hole
import verification_plate_cracks as plate_cracks
import verification_plate_modes as plate_modes
import verification_random_beam as random_beam
import verification_rotating_blade as rotating_blade
import verification_skew_plate as skew_plate
import verification_spectrum_beam as spectrum_beam
import verification_spinning_disc as spinning_disc
import verification_square_pad as square_pad
import verification_strip_footing as strip_footing
import verification_tension_shear_path as tension_shear_path
import verification_tensioned_bar as tensioned_bar
import verification_thick_plate_modes as thick_plate_modes
import verification_twisted_beam as twisted_beam
import verification_wrapped_cylinder as wrapped_cylinder


def test_centre_crack_short_ladder():
    """NAFEMS fracture test 1.1 as quoted: K_I/K0 = 1.325; 3 % on the short ladder."""
    values = [plate_cracks.solve(refinement, ("centre crack",)) for refinement in plate_cracks.CI_LADDER]
    print("centre crack:", values)
    assert abs(values[-1]["centre crack K_I/K0"] - 1.325) <= 0.03*1.325
    assert values[-1]["centre crack annulus change"] <= 0.005


def test_cracked_plates_follow_the_stated_geometry():
    """The area is that of the plate, both crack faces have the crack's length, and the edge crack opens at x = -b/2."""
    for name, (b, h, a, angle) in plate_cracks.PLATES.items():
        edge = name == "edge crack"
        along = np.array((np.cos(angle), np.sin(angle)))
        start, end = ((-b/2, 0.0), (a - b/2, 0.0)) if edge else (-a*along, a*along)
        width = b if edge else 2*b
        mesh = plate_cracks.cracked_plate(width, 2*h, start, end, [np.array(end)] if edge else [start, end], a/20)
        assert np.isclose(mesh.areas().sum(), 2*h*width, rtol=1e-8)
        faces = mesh.nodes[mesh.boundary_edges['crack']]
        length = np.linalg.norm(faces[:, 1] - faces[:, 0], axis=1).sum()
        assert np.isclose(length, 2*np.linalg.norm(np.subtract(end, start)), rtol=1e-6)


def test_skew_plate_short_ladder():
    """NAFEMS LE6 as quoted: 0.802 MPa; 6 % on the short ladder. The two criteria of the full ladder are
    recorded in the documentation with their verdicts and are not asserted here."""
    values = [skew_plate.solve(n)["principal stress"] for n in skew_plate.CI_LADDER]
    print("skew plate:", values)
    assert abs(values[-1] - 0.802) <= 0.06*0.802


def test_skew_plate_deflection_support_exceeds_the_thin_plate_answer():
    """Post hoc finding of the documentation: 0.8006 MPa is the thin-plate value; the soft support adds a part that grows with the thickness."""
    excess = [skew_plate.solve(None, thickness=t, lines=skew_plate.edge_graded(1/24, 1.6, t/20))["principal stress"] - 0.8006
              for t in (0.0025, 0.01)]
    print("above the thin-plate value:", excess)
    assert excess[0] > 0.005 and 1.7 <= excess[1]/excess[0] <= 2.4


def test_twisted_beam_short_ladder():
    """MacNeal-Harder values as quoted, thickness 0.32 in; 10 % on the short ladder."""
    for n in twisted_beam.CI_LADDER:
        values = twisted_beam.solve(n, thicknesses=(0.32,))
        print("twisted beam:", n, values)
    for name, value in values.items():
        assert abs(value - twisted_beam.REFERENCE[name][0]) <= 0.1*twisted_beam.REFERENCE[name][0]


def test_thick_plate_modes_short_ladder():
    """NAFEMS test 21 as quoted: the first frequency, 45.897 Hz, within 12 % on the short ladder."""
    values = [thick_plate_modes.solve(n) for n in thick_plate_modes.CI_LADDER]
    print("thick plate:", values)
    assert abs(values[-1]["mode (1, 1)"] - 45.897) <= 0.12*45.897


def test_deep_beam_vibration_short_ladder():
    """NAFEMS test 5 as quoted: 42.650 Hz within 10 % on the short ladder. The loaded cases run once, on the coarser
    mesh, and must come out stiffer than the published ones, as linear tetrahedra are."""
    coarse, fine = (deep_beam_vibration.solve(n, only_frequency=n > deep_beam_vibration.CI_LADDER[0])
                    for n in deep_beam_vibration.CI_LADDER)
    print("deep beam:", coarse, fine)
    assert abs(fine["frequency"] - 42.650) <= 0.10*42.650
    assert fine["frequency"] < coarse["frequency"]
    for name in ("static", "harmonic peak", "step peak"):
        assert 0.7*deep_beam_vibration.REFERENCE[name][0] < coarse[name] < deep_beam_vibration.REFERENCE[name][0]


@pytest.mark.filterwarnings("ignore::galerkin.hexahedra.HexDistortionWarning")
def test_curved_beam_short_ladder():
    """MacNeal-Harder curved beam: 27-node hexahedra within 2 % in the plane and 7 % across it on 12 cells."""
    values = [curved_beam.solve(n, kinds=(27,)) for n in curved_beam.CI_LADDER]
    print("curved beam:", values)
    for load, allowed in (("in-plane", 0.02), ("out-of-plane", 0.07)):
        assert abs(values[-1][f"{load}, 27-node"]/curved_beam.PUBLISHED[load] - 1) <= allowed


@pytest.mark.filterwarnings("ignore::galerkin.hexahedra.HexDistortionWarning")
def test_incompressible_cylinder_short_ladder():
    """MacNeal-Harder thick cylinder: 1 % on ten cells; the error does not grow as Poisson's ratio nears 0.5."""
    values = [incompressible_cylinder.solve(n) for n in incompressible_cylinder.CI_LADDER]
    print("incompressible cylinder:", values)
    for name, (published, _) in incompressible_cylinder.REFERENCE.items():
        assert abs(values[-1][name]/published - 1) <= 0.01, name
    for nodes in (27, 8):
        ratio = [values[0][f"nu {nu}, {nodes}-node"]/incompressible_cylinder.PUBLISHED[nu] for nu in (0.49, 0.4999)]
        assert abs(ratio[1]/ratio[0] - 1) <= 0.01


def test_double_cross_ladder():
    """NAFEMS FV2 as quoted: 1.5 %. The bound of 1 % is not met by the highest group; the documentation says why."""
    values = [double_cross.solve(n) for n in double_cross.CI_LADDER]
    print("double cross:", values)
    for name, (published, _) in double_cross.REFERENCE.items():
        assert abs(values[-1][name]/published - 1) <= 0.015, name


def test_laminated_strip_short_ladder():
    """NAFEMS R0031 test 1 as quoted: 5 %."""
    values = laminated_strip.solve(laminated_strip.CI_LADDER[-1])
    print("laminated strip:", values)
    for name, (published, _) in laminated_strip.REFERENCE.items():
        assert abs(values[name]/published - 1) <= 0.05, name


def test_wrapped_cylinder_short_ladder():
    """NAFEMS R0031 test 2 as quoted: 5 % on one cell a layer; the closed form of the example gives the quoted values to 1 %."""
    values = wrapped_cylinder.solve(wrapped_cylinder.CI_LADDER[-1])
    print("wrapped cylinder:", values)
    for name, (published, _) in wrapped_cylinder.REFERENCE.items():
        case, point = name.split(': ')
        assert abs(wrapped_cylinder.exact(case)[point]/published - 1) <= 0.01, name
        assert abs(values[name]/published - 1) <= 0.05, name


def test_tension_shear_path_short_ladder():
    """Bent stress path: 0.6 % of the published isotropic strains, and an error against the rate equations that falls with the steps."""
    values = [tension_shear_path.solve(steps) for steps in tension_shear_path.CI_LADDER]
    print("tension and shear:", values)
    for name, (published, _) in tension_shear_path.REFERENCE.items():
        if name.startswith("isotropic"):
            assert abs(values[-1][name]/published - 1) <= 0.006, name
    for law, corner in (("isotropic", "B"), ("kinematic", "C")):
        for quantity in ("strain xx", "strain xy"):
            name = f"{law}, {corner}: {quantity}"
            coarse, fine = (abs(v[name] - tension_shear_path.exact(law)[name]) for v in values)
            assert fine <= 0.6*coarse, name


def test_strip_footing_short_ladder():
    """Prandtl's bearing capacity from above, 10 % with four cells under the footing, and a settled plateau."""
    values = strip_footing.solve(strip_footing.CI_LADDER[-1])
    print("strip footing:", values)
    top = values["bearing capacity"]
    assert strip_footing.CAPACITY <= top <= 1.10*strip_footing.CAPACITY
    assert abs(values["pressure at 80 % of the settlement"]/top - 1) <= 0.005


def test_assembled_beam_short_ladder():
    """NAFEMS test 5 as quoted: 4 % on four cells per metre; the assembled parts give the frequency of the whole mesh."""
    for n in assembled_beam.CI_LADDER:
        values = assembled_beam.solve(n)
        print("assembled beam:", n, values)
        assert abs(values["assembled"]/values["whole"] - 1) <= 1e-3
    assert abs(values["assembled"]/42.650 - 1) <= 0.04


def test_rotating_blade_short_ladder():
    """Rayleigh quotient as quoted: 3 % at rest and at every speed on ten cells along the blade."""
    values = rotating_blade.solve(rotating_blade.CI_LADDER[-1])
    print("rotating blade:", values)
    for name, (published, _) in rotating_blade.REFERENCE.items():
        assert abs(values[name]/published - 1) <= 0.03, name


def test_tensioned_bar_short_ladder():
    """Timoshenko's frequencies as quoted, with and without tension: 0.5, 1.5 and 2.5 % for the three modes."""
    values = tensioned_bar.solve(tensioned_bar.CI_LADDER[-1])
    print("bar under tension:", values)
    for case, row in tensioned_bar.PUBLISHED.items():
        for k, (published, bound) in enumerate(zip(row, (0.005, 0.015, 0.025)), 1):
            assert abs(values[f"{case}, mode {k}"]/published - 1) <= bound, (case, k)


def test_plate_modes_short_ladder():
    """NAFEMS FV15, FV16 and FV22 as quoted on 16 cells a side: 5, 1.5 and 3 %; the shell repeats the plate. The bounds registered for the
    two rhombic plates are not met on 32 cells; the documentation gives the numbers."""
    values = [plate_modes.solve(n) for n in plate_modes.CI_LADDER]
    print("plates:", values)
    for test, bound in (("FV15", 0.05), ("FV16", 0.015), ("FV22", 0.03)):
        for k, published in enumerate(plate_modes.TESTS[test][2], 1):
            assert abs(values[-1][f"{test}, mode {k}"]/published - 1) <= bound, (test, k)
    for k in range(1, 7):
        assert abs(values[-1][f"FV16 as a shell, mode {k}"]/values[-1][f"FV16, mode {k}"] - 1) <= 1e-3


def test_l_bracket_short_ladder():
    """Lateral buckling of an L-bracket, 1.155 N as quoted: 5 %."""
    values = [l_bracket.solve(n)["buckling load"] for n in l_bracket.CI_LADDER]
    print("L-bracket:", values)
    assert abs(values[-1]/1.155 - 1) <= 0.05


def test_random_beam_short_ladder():
    """NAFEMS test 5R as quoted: 15 % on four elements per metre, the densities rising towards the target."""
    values = [random_beam.solve(n) for n in random_beam.CI_LADDER]
    print("random vibration of a beam:", values)
    for name, (published, _) in random_beam.REFERENCE.items():
        assert abs(values[-1][name]/published - 1) <= 0.15, name
        assert abs(values[-1][name] - published) < 0.5*abs(values[0][name] - published), name


def test_spectrum_beam_short_ladder():
    """Biggs' beam as quoted: frequency 4 %, participation factor 1 %, displacement and stress 12 % with four cells over half the depth."""
    values = spectrum_beam.solve(spectrum_beam.CI_LADDER[-1])
    print("response spectrum of a beam:", values)
    for name, bound in (("frequency", 0.04), ("participation factor", 0.01), ("displacement", 0.12), ("stress", 0.12)):
        assert abs(values[name]/spectrum_beam.REFERENCE[name][0] - 1) <= bound, name


def test_fibre_composite_short_ladder():
    """Boron fibres in aluminium as quoted from Sun and Vaidya: 3 % with 32 cells around the fibre."""
    values = [fibre_composite.solve(n) for n in fibre_composite.CI_LADDER]
    print("fibre composite:", values)
    for name, (published, _) in fibre_composite.REFERENCE.items():
        assert abs(values[-1][name]/published - 1) <= 0.03, name


def test_spinning_disc_short_ladder():
    """Dugdale's critical speed as quoted, 2650 rpm: 5 % with 8 x 48 cells. The coarsest mesh is far too stiff (24 %)."""
    values = spinning_disc.solve(spinning_disc.CI_LADDER[-1])
    print("spinning disc:", values)
    assert abs(values["critical speed"]/2650 - 1) <= 0.05


def test_panel_with_hole_short_ladder():
    """The shortened panel against Abaqus S9R5 on eight rings: force 3 %, buckling loads 13 % (they rise with the mesh). The bounds registered
    for the full ladder and their verdicts are in the documentation; that of the second load is not met."""
    values = panel_with_hole.solve(panel_with_hole.CI_LADDER[-1])
    print("panel with a hole:", values)
    for name, (published, _) in panel_with_hole.REFERENCE.items():
        assert abs(values[name]/published - 1) <= (0.03 if name.startswith("force") else 0.13), name


def test_long_cylinder_short_ladder():
    """Timoshenko and Gere's critical stress as tabulated, 0.281 GPa with four waves around and one half-wave: 3 % on 16 cells."""
    values = long_cylinder.solve(long_cylinder.CI_LADDER[0])
    print("long cylinder:", values)
    assert abs(values["critical stress"]/0.281 - 1) <= 0.03
    assert (values["waves around"], values["half-waves along"]) == (4, 1)


def test_cohesive_beam_short_ladder():
    """Code_Aster's forces on the peeled beam at six openings: 4 % with elements of 1 mm."""
    values = cohesive_beam.solve(cohesive_beam.CI_LADDER[0])
    print("peeled beam:", values)
    for name, (reference, _) in cohesive_beam.REFERENCE.items():
        assert abs(values[name]/reference - 1) <= 0.04, name


def test_square_pad_short_ladder():
    """Steinbrenner's differences of settlement as tabulated by Bowles: 1 % with 5,000 nodes."""
    values = square_pad.solve(square_pad.CI_LADDER[0])
    print("square pad:", values)
    for name, (published, _) in square_pad.REFERENCE.items():
        assert abs(values[name]/published - 1) <= 0.01, name
