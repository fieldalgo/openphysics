# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a warning advises can be done, and helps; what it counts can be read.

The advice of ``W-P1-LOCKING`` in a multiphysics document, ``W-FIELD-RESOLUTION`` where two parts meet at a point, the share of
``W-INLET-TEMPERATURE`` in a run without heat and the small shares of ``W-CONTACT-WITHOUT-AREA``. When each is given is tested beside its type."""
import re
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, examples, run
from simcase.conjugate_heat2d import INLET_ADVICE, inlet_words
from simcase.contact_without_area import _tell


def told(document, code):
    """The messages of ``code`` of a run."""
    run_of = run(Document.from_dict(document), verbose=False)
    return [d.message for result in (getattr(run_of, "results", None) or {"": run_of}).values() for d in result.doc.diagnostics if d.code == code]


def tube(size="1.4 mm", bore="0.9 mm"):
    document = examples.document("coupled_heated_tube")
    document["mesh"]["element_size"] = size
    document["geometry"]["components"]["tube"]["features"][1]["element_size"] = bore
    return document


def test_a_coupled_structure_is_told_of_ten_node_tetrahedra_and_takes_them():
    document = tube()
    message, = told(document, "W-P1-LOCKING")
    assert "Use element_order 2, or a smaller element size" in message
    document["physics"]["structure"]["element_order"] = 2
    Document.from_dict(document).validate()


def test_a_transient_chain_which_takes_no_ten_node_tetrahedra_is_not_told_of_them():
    from simcase.schema import DocumentError
    document = examples.document("multiphysics_current_pulse3d")
    structure, = (p for p in document["physics"].values() if p["type"] == "mechanics.thermoelastic3d")
    structure.pop("accept", None)
    assert not any("element_order" in message for message in told(document, "W-P1-LOCKING"))
    structure["element_order"] = 2
    with pytest.raises(DocumentError, match="element_order"):
        Document.from_dict(document).validate()


@pytest.mark.parametrize("share, words", [(0.049, "4.9 % of the largest"), (0.996, "100 % of the largest"), (7.2, "14.4 W, more than any other heat rate"),
                                          (1.8e297, "W, more than any other heat rate")])
def test_the_share_of_an_inlet_can_be_read(share, words):
    said = inlet_words(share, 2.0 if share < 1e3 else 2.2e-308, "the largest", "W", np.array([300.0, 310.0]))
    assert words in said and said.endswith(INLET_ADVICE)
    assert not re.search(r"e\+\d+ %", said)


def test_an_inlet_of_a_run_with_one_temperature_is_rounding():
    document = tube()
    cooling = document["physics"]["cooling"]
    del cooling["inward_heat_flux"]
    cooling["prescribed_temperature"] = {"bore.bottom": "333.3 K"}
    cooling["convection"] = {"wall.side": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "333.3 K"}}
    for message in told(document, "W-INLET-TEMPERATURE"):           # whether rounding gives one at all is the machine's
        assert "that is rounding, and nothing has to change" in message and " % of" not in message and INLET_ADVICE not in message


def board(gap):
    """Two squares of 1000 times the permittivity of the rest between two electrodes, which meet at a point or stay ``gap`` mm apart."""
    square = lambda name, at: {"name": name, "type": "rect", "x": at, "y": at, "w": 4 - at if at else 2, "h": 4 - at if at else 2,  # noqa: E731
                               "material": "dense"}
    return {"openphysics": "0.3", "name": "two squares", "geometry": {"version": 1, "components": {"section": {
        "dimension": "2d", "depth": None, "length_unit": "mm", "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4},
        "background": {"material": "thin"}, "features": [square("one", 0), square("other", 2 + gap)]}}},
        "materials": {"thin": {"relative_permittivity": 1}, "dense": {"relative_permittivity": 1000}},
        "physics": {"field": {"type": "em.electrostatics2d", "prescribed_electric_potential": {"bottom": "0 V", "top": "1 V"}}},
        "mesh": {"element_size": "0.5 mm"}, "study": {"type": "single"}}


def test_smaller_elements_are_not_the_whole_advice_where_two_parts_meet_at_a_point():
    """From 0.5 to 0.13 to 0.041 mm, as advised, the error of the touching squares goes from 8.6 to 7.0 to 6.6 %; with a gap the first advice is enough."""
    message, = told(board(0), "W-FIELD-RESOLUTION")
    assert "The regions 'one' and 'other' meet only at a point near (0.002, 0.002) m" in message
    assert message.endswith("Let them overlap or share a side there, or leave a gap between them")
    document = board(0.3)
    message, = told(document, "W-FIELD-RESOLUTION")
    assert "meet only" not in message
    document["mesh"]["element_size"] = re.search(r"element_size of about (\S+ m)", message)[1]
    assert not told(document, "W-FIELD-RESOLUTION")


@pytest.mark.parametrize("share, point, bounded, mild", [(0.05, 3, True, True), (0.101, 3, True, False), (0.05, 2, True, False),
                                                         (0.05, 3, False, False)])
def test_a_small_share_over_a_contact_without_area(share, point, bounded, mild):
    """Milder words only where they were measured: in 3D, between terminals, up to a tenth of the current."""
    doc = SimpleNamespace(si={"physics": {"dc": {}}}, data={"physics": {"dc": {}}}, diagnostics=[])
    _tell(doc, (share, "bar", "pad", np.zeros(point), None), bounded=bounded)
    (found,) = doc.diagnostics
    assert ("about 5 % of a terminal's current goes over it" in found.message) == mild
    assert ("do not use the currents and the power of this answer" in found.message) != mild
    assert "depends on the mesh" in found.message
