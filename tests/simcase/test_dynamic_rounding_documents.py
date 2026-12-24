# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``rounding_correction`` in the summaries of ``mechanics.harmonic3d`` and ``mechanics.transient3d``: only when galerkin
corrected a slender body."""
import pytest

from simcase import Document, cli, mechanics3d, run


def bar(kind, thickness, **physics):
    """A steel bar 1 m long, clamped at x = 0, under its own weight."""
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                 "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": thickness, "zmin": 0, "zmax": thickness},
                 "features": [{"name": "bar", "type": "layers", "z0": 0,
                               "layers": [{"name": "steel", "thickness": thickness, "material": "steel"}]}]}
    return {"openphysics": "0.3", "name": "slender bar",
            "geometry": {"version": 1, "components": {"bar": component}},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
            "physics": {"bar": {"type": kind, "supports": {"left": "fixed"},
                                "body_force_density": ["0 N/m^3", "0 N/m^3", "-77000 N/m^3"], **physics}},
            "mesh": {"element_size": f"{thickness} mm"}}


def summary(data):
    return run(Document.from_dict(data), verbose=False).summary()


@pytest.mark.parametrize("thickness, corrected", [(4, True), (40, False)])
def test_the_transient_summary_says_what_a_correction_left(thickness, corrected):
    # the first bending period of the beam is 0.31 s at 4 mm; 20 steps a period
    period = 0.31 * 4 / thickness
    times = {"unit": "s", "values": [period / 20 * k for k in range(9)]}
    data = bar("mechanics.transient3d", thickness)
    data["study"] = {"type": "transient", "time": times}
    found = summary(data)
    assert ("rounding_correction" in found) == corrected
    if corrected:
        left = found["rounding_correction"]
        assert set(left) == {"relative_velocity", "relative_strain_rate"} and 0 < max(left.values()) <= 1e-6


@pytest.mark.parametrize("thickness, corrected", [(2, True), (40, False)])
def test_the_harmonic_summary_says_it_by_frequency(thickness, corrected):
    found = summary(bar("mechanics.harmonic3d", thickness, frequency={"unit": "Hz", "values": [0, 1]}))
    assert ("rounding_correction" in found) == corrected
    if corrected:
        assert len(found["rounding_correction"]) == 2
        for left in filter(None, found["rounding_correction"]):
            assert set(left) == {"relative_displacement", "relative_strain"} and 0 < max(left.values()) <= 1e-6


@pytest.mark.parametrize("kind, key", [("mechanics.harmonic3d", "frequency"), ("mechanics.transient3d", "supports")])
def test_a_run_warns_when_much_can_be_left(kind, key, monkeypatch, tmp_path, capsys):
    import json
    monkeypatch.setattr(mechanics3d, "ROUNDING_WARNED", 1e-16)
    data = bar(kind, 2, **({"frequency": {"unit": "Hz", "values": [0, 1]}} if key == "frequency" else {}))
    if key == "supports":
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0.03 * k for k in range(4)]}}

    def warned(data):
        doc = run(Document.from_dict(data), verbose=False).doc
        return [d for d in doc.diagnostics if d.code == "W-ROUNDING-UNCERTAIN"]
    found, = warned(data)
    assert found.path == f"physics.bar.{key}" and "of itself" in found.message
    path = tmp_path / "bar.json"
    path.write_text(json.dumps(data))
    assert cli.main(["run", str(path), "--strict", "--out", str(tmp_path / "out")]) == 3
    assert "W-ROUNDING-UNCERTAIN" in capsys.readouterr().err
    data["physics"]["bar"]["accept"] = {"W-ROUNDING-UNCERTAIN": "checked against a beam"}
    assert warned(data)[0].acknowledged is not None
    monkeypatch.undo()
    assert not warned(data)


def test_a_refused_static_frequency_is_not_told_to_give_damping(monkeypatch):
    """0 Hz on a bar too slender for ten-node tetrahedra: the words of a static solve."""
    from galerkin import structural_harmonic3d
    from simcase.diagnostics import DocumentError
    monkeypatch.setattr(structural_harmonic3d, "_inverse_one_norm", lambda factor: 1e16)
    said = {}
    for hz in (0, 1):
        with pytest.raises(DocumentError) as refused:
            summary(bar("mechanics.harmonic3d", 40, frequency={"unit": "Hz", "values": [hz]}))
        assert refused.value.code == "E-DOMAIN" and refused.value.path == "physics.bar.frequency"
        said[hz] = str(refused.value)
    assert "at 0 Hz. The body is too slender" in said[0] and "natural frequency" not in said[0] and "damping" not in said[0]
    assert "at 1 Hz (a natural frequency without damping; move the frequency or give damping)" in said[1]


def test_a_refusal_beside_a_resonance_says_what_to_do(monkeypatch):
    import numpy as np
    from galerkin import _elasticity3d
    from simcase.diagnostics import DocumentError
    monkeypatch.setattr(_elasticity3d, "ROUNDING_REFUSED", np.zeros(2))
    with pytest.raises(DocumentError, match="close to a resonance.*move the frequency, give the damping") as refused:
        summary(bar("mechanics.harmonic3d", 2, frequency={"unit": "Hz", "values": [1]}))
    assert refused.value.code == "E-DOMAIN" and refused.value.path == "physics.bar.frequency"
