# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact, plasticity and large-deformation documents as the 3D screen writes them (the one physics entry at
``physics.solid``), for the run record fixtures of the screen's checks
(studio_session_fixtures/model3d-contact-run-record.json, model3d-plasticity-run-record.json and
model3d-hyperelasticity-run-record.json; test_studio_nonlinear3d_fixtures.py checks they are the route's records).

Each is a shipped example's geometry and material with one fixed face and an asymmetric load, so that no
reaction is zero by symmetry and the largest displacement and stress lie at one node and one tetrahedron
(post hoc: the shipped examples themselves load a homogeneous or symmetric body, where the location of a
maximum is a tie the BLAS kernel's rounding decides)."""
import json
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _solid(name: str, entry: dict) -> dict:
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    data["physics"] = {"solid": entry}
    return data


def contact_card() -> dict:
    """A rigid sphere pressed off centre into a block fixed at z0."""
    return _solid("contact_sphere_on_block", {
        "type": "mechanics.contact3d", "supports": {"z0": "fixed"},
        "contact": {"ball": {"slave": "z1", "rigid_sphere": {"center": ["1.3 mm", "1.7 mm", "54 mm"],
                                                             "radius": "50 mm",
                                                             "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}}})


def plasticity_card() -> dict:
    """The steel bar fixed at x0, a traction with bending on x1, loaded past yield and partly unloaded."""
    return _solid("plasticity_bar_cycle", {
        "type": "mechanics.plasticity3d", "supports": {"left": "fixed"},
        "traction": {"right": ["150 MPa", "5 MPa", "2 MPa"]},
        "load_factors": {"values": [0.5, 1, 1.5, 0.75]}})


def hyperelasticity_card() -> dict:
    """The rubber block fixed at x0, a dead traction on x1 (5 steps, element_order 2)."""
    return _solid("hyperelastic_block_stretch", {
        "type": "mechanics.hyperelasticity3d", "supports": {"left": "fixed"},
        "traction": {"right": ["0.4 MPa", "0.03 MPa", "0.01 MPa"]}, "load_steps": 5, "element_order": 2})
