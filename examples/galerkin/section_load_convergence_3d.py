# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check the finite-interface heater at switch-off and after one second of cooling."""
import numpy as np

from galerkin.section_convergence3d import check_section_mesh_convergence_3d

if __package__:
    from . import elastic_interface_heater_3d as joint
else:
    import elastic_interface_heater_3d as joint


def main():
    rate = 64
    relative_tolerance = .02
    indices = (rate, 2 * rate)
    time = np.linspace(0., 2., 2 * rate + 1)
    histories, bonds = [], []
    for nx, ny, nz in ((6, 4, 3), (12, 8, 4), (16, 10, 6)):
        mesh, _, _, finite, _ = joint.solve_heater_interfaces(
            time, nx=nx, ny=ny, nz=nz, sample_indices=indices, quadratic=True, compare_perfect=False)
        histories.append(finite)
        bonds.append(joint.heater.measure_heater_patch(mesh, finite)[1])

    # Set example-specific criteria before comparing the three meshes.
    # The separate force and moment floors keep small loads on meaningful SI scales.
    print("1 V for 1 s, 1 s cooling, dt = 1/64 s. All meshes use quadratic displacements.")
    print("Adjacent-mesh tolerances: 2% plus 1 mN for force or 0.0001 N mm for moment.")
    for row, index in enumerate(indices):
        report = check_section_mesh_convergence_3d(
            histories, sample_index=index, position=joint.heater.BOND_CUT_CENTER, outward_normal=[-1., 0., 0.],
            regions="heater", relative_tolerance=relative_tolerance, force_tolerance=1e-3, moment_tolerance=1e-7)
        force, moment = report.loads["force_x"], report.loads["bending_moment_y"]
        print(f"\nt = {index/rate:g} s, free half, outward normal -x")
        print("Adjacent cut geometry:", " -> ".join(map(str, report.element_counts)), "tetrahedra")
        print("  area changes (m^2):", *(f"{x:.3g}" for x in report.area_changes))
        print("  centroid shifts (m):", *(f"{x:.3g}" for x in report.centroid_shifts))
        print(" tets     cut Fx (N)  change Fx (%)    cut My (N mm)  change My (%)   bond My (N mm)  sum (N mm)  |sum/bond| (%)")
        for i, count in enumerate(report.element_counts):
            bond = bonds[i][row].moment[1]
            value = moment.values[i]
            fx_change = None if i == 0 else force.relative_changes[i-1]
            my_change = None if i == 0 else moment.relative_changes[i-1]
            balance = None if bond == 0. else abs((value + bond) / bond)
            print(f"{count:5d} {force.values[i]:14.7f} {_percent(fx_change):>14s} {1e3*value:16.8f} "
                  f"{_percent(my_change):>14s} {1e3*bond:16.8f} {1e3*(value+bond):11.8f} {_percent(balance):>15s}")
        print("Last two adjacent mesh changes within tolerance:"
              f" Fx={force.last_two_within_tolerance}, My={moment.last_two_within_tolerance}")
        for label, trend in (("Fx", force), ("My", moment)):
            reasons = []
            for change, fine, passed in zip(trend.absolute_changes, trend.values[1:], trend.within_tolerance):
                if change <= relative_tolerance * abs(fine):
                    reasons.append("within 2%")
                elif passed:
                    reasons.append("needs absolute allowance")
                else:
                    reasons.append("exceeds combined allowance")
            print(f"  {label} pairs:", " / ".join(reasons))


def _percent(ratio):
    return "-" if ratio is None else f"{100*ratio:.4f}"


if __name__ == "__main__":
    main()
