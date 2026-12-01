# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cost of the 3D estimate of a graded document far over its limit, with and without its work bounds.

The grading's term of the estimate is a quadrature whose cost is linear in its cells
(``simcase.mesh3d_grading.excess``). Two rules bound the work: a cell limit of 2.5 times
``mesh.element_count_limit`` and a stop as soon as a lower bound of the estimate is over the limit
(tests/simcase/test_mesh3d_estimate_work.py). This script measures one document in one process:
CPU seconds, peak memory and what the refusal says.

The three documents are Studio card 1 with one grading added: its oxide at 1 / 40 / 150 um
("oxide 1"), its oxide at 0.5 / 40 / 150 um ("oxide 0.5") and its via at 0.35 / 40 / 200 um
("via 0.35").

    python studies/mesh3d_estimate_work_cost.py "oxide 1"                  # both rules (the engine)
    python studies/mesh3d_estimate_work_cost.py "oxide 1" --no-stop        # the cell limit only
    python studies/mesh3d_estimate_work_cost.py "oxide 1" --full           # neither rule: the full count

``--full`` on "oxide 0.5" is the run behind the stored constant ``FULL_OXIDE_HALF_MICRON`` of the
test above: it needs about 8 GiB and several minutes, which is why no test repeats it.

Run from the repository root. Reported, not gated.
"""
import json
import resource
import sys
import time
from pathlib import Path

import simcase
from simcase import estimate_mesh3d, mesh3d_grading

CARD1 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
CASES = {"oxide 1": ("SiO2", 1, 40, 150), "oxide 0.5": ("SiO2", 0.5, 40, 150),
         "via 0.35": ({"feature": "via"}, 0.35, 40, 200)}


def document(name):
    select, near, far, distance = CASES[name]
    doc = json.loads(CARD1.read_text(encoding="utf-8"))
    doc["mesh"]["controls"] = [{"select": select, "near": f"{near} um", "far": f"{far} um",
                                "refinement_distance": f"{distance} um"}]
    return doc


def main():
    name, flags = sys.argv[1], sys.argv[2:]
    mesh3d_grading.EARLY_STOP = not flags
    if flags == ["--full"]:
        mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT = 1e9
    start = time.process_time()
    try:
        said = f"accepted: about {estimate_mesh3d(document(name)).tetrahedra}"
    except Exception as exc:
        said = str(exc).split(" tetrahedra")[0].split(": ")[1]
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    print(json.dumps({"case": name, "rules": {(): "both", ("--no-stop",): "cell limit only",
                                              ("--full",): "none"}[tuple(flags)],
                      "refused": said, "cpu_s": round(time.process_time() - start, 2), "peak_rss_MiB": round(peak)}))


if __name__ == "__main__":
    main()
