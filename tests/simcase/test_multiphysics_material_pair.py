# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-MATERIAL-PAIR`` in a multiphysics document.

Each entry of a chain reads only the properties of its own physics (the electric entry the electrical conductivity, the
heat entry the thermal one), so no entry saw a pair that two physics read, one property each: a chain of a conductor with
the thermal conductivity of an insulator said nothing where the Joule document of the same problem warns. The document is
checked once more on its materials as written, with the same code, path and words as the Joule document."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, multiphysics, run

ROOT = Path(__file__).resolve().parents[2]
STRIP = json.loads((ROOT / "examples" / "simcase" / "multiphysics_joule_thermoelastic_strip.json").read_text())


def chain(structure=False, **strip):
    d = copy.deepcopy(STRIP)
    if not structure:
        del d["physics"]["structure"], d["couplings"]["expansion"]
    d["materials"]["strip"].update(strip)
    return d


def joule_twin(c):
    d = copy.deepcopy(c)
    heat, dc = d["physics"]["heat"], d["physics"]["dc"]
    d["openphysics"] = "0.3"
    d["physics"] = {"joule": {**{k: v for k, v in heat.items() if k != "type"}, "type": "joule.steady2d",
                              "prescribed_electric_potential": dc["prescribed_electric_potential"]}}
    d.pop("couplings", None)
    d["materials"]["strip"] = {k: v for k, v in d["materials"]["strip"].items()
                               if k in ("electrical_conductivity", "thermal_conductivity")}
    return d


def pairs(d):
    return [(x.code, x.path, x.message, x.acknowledged) for x in Document.from_dict(d).diagnostics
            if x.code == "W-MATERIAL-PAIR"]


WRONG = dict(electrical_conductivity="796200 S/m", thermal_conductivity="0.351 W/(m K)")   # a metal's sigma, a plastic's k


def test_a_chain_warns_as_the_joule_document():
    found = pairs(chain(**WRONG))
    assert len(found) == 1 and found == pairs(joule_twin(chain(**WRONG)))


def test_once_though_three_entries_read_the_material():
    assert len(pairs(chain(structure=True, **WRONG))) == 1


def test_the_example_is_quiet():
    assert pairs(STRIP) == []


def test_a_library_material_is_refused_as_in_the_joule_document():
    """The kinds of this chain read no library properties: a library material beside written ones cannot reach the check."""
    from simcase.schema import DocumentError
    d = chain()
    d["geometry"]["components"]["strip"]["background"]["material"] = "physmat:copper"
    codes = []
    for tree in (d, joule_twin(d)):
        with pytest.raises(DocumentError) as refused:
            Document.from_dict(tree)
        codes.append(sorted({x.code for x in refused.value.diagnostics if x.severity == "error"}))
    assert codes[0] == codes[1] and codes[0]


def test_a_value_out_of_range_is_judged_as_in_the_joule_document():
    d = chain(electrical_conductivity="1e12 S/m", thermal_conductivity="0.351 W/(m K)")
    codes = {x.code for x in Document.from_dict(d).diagnostics}
    assert "W-MAGNITUDE" in codes and pairs(d) == pairs(joule_twin(d))


def test_accept_on_the_material_acknowledges_it():
    d = chain(**WRONG)
    d["materials"]["strip"]["thermal_conductivity"] = {"value": "0.351 W/(m K)",
                                                       "accept": {"W-MATERIAL-PAIR": "a filled polymer"}}
    (found,) = pairs(d)
    assert found[3] == "a filled polymer"


def test_the_check_changes_no_result(monkeypatch):
    def arrays(result):
        out = {}
        for name, res in sorted(result.results.items()):
            raw = res._raw_arrays() if hasattr(res, "_raw_arrays") else dict(res.fields)
            for key, value in raw.items():
                out[f"{name}.{key}"] = np.asarray(value)
        return out
    checked = arrays(run(Document.from_dict(chain(**WRONG)), verbose=False))
    monkeypatch.setattr(multiphysics, "_check_material_pairs", lambda result: None)
    bare = arrays(run(Document.from_dict(chain(**WRONG)), verbose=False))
    assert checked.keys() == bare.keys() and all(np.array_equal(checked[k], bare[k]) for k in bare)
