# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.explicit_dynamics3d: the contact checks found by a user's drop case (review of 2026-12-24).

A rod dropped onto a floor with its contact named after the wrong face, a run that ends before contact, and the
averaged contact force against rho c v A.
"""
from __future__ import annotations

import copy
import json
import re
from pathlib import Path

import numpy as np

from simcase import Document, run

ROOT = Path(__file__).resolve().parents[2]


def solved(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def codes(result):
    return {d.code: d for d in result.doc.diagnostics}



def rod_drop(boundary="z0", end_ms=0.15, outputs=151, normal=(0, 0, 1), point_y="0 mm"):
    """A rod 10 x 10 x 50 mm (E 3 GPa, nu 0.35, rho 1190) dropped at 4.43 m/s from 0.01 mm onto the plane z = 0;
    rho c v A = 837 N, contact time 2 L / c = 63 us."""
    return {"openphysics": "0.3", "name": "rod drop",
            "geometry": {"version": 1, "components": {"rod": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0.01, "zmax": 50.01},
                "background": {"material": None},
                "features": [{"name": "rod", "type": "layers", "z0": 0.01,
                              "layers": [{"name": "pmma", "thickness": 50, "material": "pmma"}]}]}}},
            "materials": {"pmma": {"youngs_modulus": "3 GPa", "poisson_ratio": 0.35, "mass_density": "1190 kg/m^3"}},
            "physics": {"drop": {"type": "mechanics.explicit_dynamics3d",
                                 "initial_velocity": {"pmma": ["0 m/s", "0 m/s", "-4.43 m/s"]},
                                 "contact": {"floor": {"boundary": boundary, "rigid_plane": {
                                     "point": ["0 mm", point_y, "0 mm"], "normal": list(normal)}}}}},
            "study": {"type": "transient",
                      "time": {"unit": "ms", "values": [float(v) for v in np.linspace(0, end_ms, outputs)]}},
            "mesh": {"element_size": "2.5 mm"}}


def test_a_side_face_named_for_the_floor_is_named_and_refused_under_strict():
    # "bottom" of a layers body in 3D is the side y = ymin: only its lower edge touches, the rod sinks 0.25 mm and
    # rebounds at half speed; before, no warning and exit 0 under --strict
    r = solved(rod_drop("bottom"))
    found = codes(r)
    assert "W-CONTACT-FACING" in found and "90 degrees away" in found["W-CONTACT-FACING"].message
    assert "W-CONTACT-OUTSIDE-FACE" in found and found["W-CONTACT-OUTSIDE-FACE"].path.endswith(".contact.floor.boundary")
    assert found["W-CONTACT-OUTSIDE-FACE"].severity == "warning" and found["W-CONTACT-OUTSIDE-FACE"].acknowledged is None


def test_the_right_face_a_tilted_floor_and_a_sphere_name_neither():
    tilt = rod_drop(normal=(0, float(np.sin(np.pi/4)), float(np.cos(np.pi/4))), point_y="-0.02 mm")
    sphere = json.loads((ROOT / "examples" / "simcase" / "explicit_sphere_indentation.json").read_text(encoding="utf-8"))
    for tree in (rod_drop("z0"), tilt, sphere):
        found = codes(solved(tree))
        assert "W-CONTACT-FACING" not in found and "W-CONTACT-OUTSIDE-FACE" not in found


def test_a_run_that_ends_before_contact_says_when_it_would_touch():
    r = solved(rod_drop(end_ms=0.001, outputs=11))
    found = codes(r)
    assert "I-CONTACT-NOT-TOUCHED" in found
    when = float(re.search(r"would touch at about t = ([0-9.e+-]+) s", found["I-CONTACT-NOT-TOUCHED"].message).group(1))
    assert abs(when/(0.01e-3/4.43) - 1) < 1e-3


def test_the_averaged_contact_force_is_the_plateau_and_does_not_depend_on_the_outputs():
    plateau = 1190.0*np.sqrt(3e9/1190.0)*4.43*1e-4                          # rho c v A, 837 N
    sparse, dense = (solved(rod_drop(outputs=n)).summary()["contact"] for n in (31, 151))
    for c in (sparse, dense):
        averaged = c["peak_averaged_total_force"]["values"][2]
        assert abs(averaged/plateau - 1) < 0.1 and c["peak_total_force"]["values"][2] > 1.4*plateau
    assert abs(sparse["peak_averaged_total_force"]["values"][2]/dense["peak_averaged_total_force"]["values"][2] - 1) < 0.02
