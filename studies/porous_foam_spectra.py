# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.porous_acoustics against the measured absorption of two foams (registered as P11, report only).

    python studies/porous_foam_spectra.py FOLDER

FOLDER holds alphas.csv, targets.csv, JCAL_params_Pinta.csv and JCAL_params_Basotect.csv of the FOAM 02 data set, which is
not part of this repository: A. Caiazzo and others, "FOAM 02: A dataset of impedance tube measurements with different
materials and diameter variations", Acta Acustica 9 (50), 2025, https://doi.org/10.1051/aacus/2025033; data at
https://zenodo.org/records/18242697 (the record's metadata says CC BY 4.0, its text Apache License 2.0).

The parameters were identified from these same spectra, so agreement checks an implementation of the model and predicts
nothing. Specimens 100 mm wide, 200 to 1600 Hz; the air is dry air at 20 degC, since the record does not give the
laboratory's. A second on one thread.
"""
from pathlib import Path
import sys
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(p / "src") for p in (ROOT / "packages").iterdir()]

from galerkin.porous_acoustics import JohnsonChampouxAllard, PorousMaterialWarning  # noqa: E402

AIR = dict(mass_density=1.2043, speed_of_sound=343.2)
GAS = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
#: the one-hot columns of targets.csv
THICKNESS = {30: 0, 40: 1, 50: 2, 60: 3}
WIDE, FOAMS = 5, {"Pinta": 7, "Basotect": 8}


def absorption(row, frequency):
    """The absorption at normal incidence of a rigidly backed layer from a row of a parameter file."""
    thickness, _diameter, porosity, permeability, viscous, thermal, resistivity, tortuosity = row
    foam = JohnsonChampouxAllard(porosity=porosity, airflow_resistivity=resistivity, tortuosity=tortuosity,
                                 viscous_characteristic_length=viscous, thermal_characteristic_length=thermal,
                                 static_thermal_permeability=permeability, **GAS)
    z = np.array([foam.surface_impedance(frequency=f, thickness=thickness * 1e-3, **AIR) for f in frequency])
    zc = AIR["mass_density"] * AIR["speed_of_sound"]
    return 1 - np.abs((z - zc) / (z + zc)) ** 2


def main(folder):
    read = lambda name, **k: np.genfromtxt(folder / name, delimiter=",", encoding="utf-8-sig", **k)
    spectra, targets = read("alphas.csv"), read("targets.csv")
    frequency = np.linspace(150, 1600, spectra.shape[1])
    use = frequency >= 200
    rows = []
    for foam, column in FOAMS.items():
        table = read(f"JCAL_params_{foam}.csv", skip_header=1)
        for thickness, place in THICKNESS.items():
            measured = spectra[(targets[:, place] == 1) & (targets[:, WIDE] == 1) & (targets[:, column] == 1)][:, use]
            (row,) = table[(table[:, 0] == thickness) & (table[:, 1] == 100)]
            off = absorption(row, frequency[use]) - measured.mean(axis=0)
            rows.append(np.sqrt(np.mean(off ** 2)))
            print(f"{foam:9s} {thickness} mm: rms {rows[-1]:.3f}, largest {np.abs(off).max():.3f}; scatter of {len(measured)} "
                  f"spectra, rms {np.sqrt(np.mean(measured.std(axis=0, ddof=1) ** 2)):.3f}")
    print(f"rms at most 0.05 in {sum(r <= 0.05 for r in rows)} of 8, at most 0.03 in {sum(r <= 0.03 for r in rows)}")


if __name__ == "__main__":
    warnings.simplefilter("ignore", PorousMaterialWarning)                   # some identified lengths have Lambda > Lambda'
    main(Path(sys.argv[1]))
