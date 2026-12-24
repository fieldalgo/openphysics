# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between deformable bodies: the judged runs too long for CI and the injected defects
(docs/packages/galerkin/explicit_dynamics3d.md, validation of contact between deformable bodies).

Diagnostic only: it asserts nothing and required CI never runs it. Each record is one JSON line on stdout. Run from
the repository root with one BLAS thread:

    OPENBLAS_NUM_THREADS=1 python studies/explicit_pair_contact3d.py d2 6 4     # D2 Hertz, a*/h = 4 (minutes)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_pair_contact3d.py d2 8 8     # a*/h = 8
    OPENBLAS_NUM_THREADS=1 python studies/explicit_pair_contact3d.py d2 12 16   # a*/h = 16 (an hour or more)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_pair_contact3d.py inject a   # D11 injection (a) to (g)
"""
import json
import sys

sys.path.insert(0, "tests/galerkin")

import numpy as np  # noqa: E402

import explicit_pair_contact_cases as pc  # noqa: E402
from galerkin import _pair_contact as pcm  # noqa: E402


def inject(which):
    """One injected defect, patched into this process only, and the measure that should catch it."""
    out = {}
    if which == "a":
        init = pcm.PairContact.__init__
        def one_pass(self, *a, **k):
            init(self, *a, **k)
            odd = (self.pass_of % 2) == 1
            self.k = np.where(odd, 0.0, 2*self.k)
        pcm.PairContact.__init__ = one_pass
        a_ = pc.bars(40, order=("a_x1", "b_x0"), outputs=101); b_ = pc.bars(40, order=("b_x0", "a_x1"), outputs=101)
        out["d5"] = bool(np.array_equal(a_["displacement"], b_["displacement"]))
        out["d4_6_4"] = pc.patch(6, 4)
    elif which == "b":
        step = pcm.PairContact.step
        def no_reaction(self, u0, u1, state, *more):
            new, nodal, e, d, g, om = step(self, u0, u1, state, *more)
            f = np.zeros((self.n, 3)); np.add.at(f, self.node, new["force"])
            return new, f.ravel(), e, d, g, om
        pcm.PairContact.step = no_reaction
        out["d3a"] = pc.cubes(friction=0.0)
    elif which == "c":
        step = pcm.PairContact.step
        def twice(self, u0, u1, state, *more):
            new, nodal, e, d, g, om = step(self, u0, u1, state, *more)
            return new, nodal, e, 2*d, g, om
        pcm.PairContact.step = twice
        out["d6"] = pc.friction_blocks()
    elif which == "d":
        pcm.PairContact.frequency_sq = lambda self, formed, masters, phi: 0.0
        out["d7"] = pc.step_check_bars(40)
    elif which == "e":
        orig = pcm.boxes_of_triangles
        pcm.boxes_of_triangles = lambda x, tri, moved=None, inflation=0.0, penetration=0.0: orig(x, tri, moved=moved)
        pc.BARS["V"] = 2.0
        r = pc.bars(40)
        out["d1_2V"] = {k: v for k, v in r.items() if k not in ("displacement", "contact_force")}
    elif which == "f":
        proj = pcm.PairContact._project
        def face_normal(self, x0, x1, penetration, *more):
            tri, masters, phi, gap, normal, edge = proj(self, x0, x1, penetration, *more)
            for i, (slave, master) in enumerate(self.passes):
                sl = self.slices[i]
                tag = self.tags[master]
                n_f = tag.frame(x1)[0]
                has = tri[sl] >= 0
                idx = np.flatnonzero(has) + sl.start
                normal[idx] = n_f[tri[idx]]
            return tri, masters, phi, gap, normal, edge
        pcm.PairContact._project = face_normal
        out["d3b"] = pc.cubes(friction=0.0)
    elif which == "g":
        init = pcm.PairContact.__init__
        def flat(self, *a, **k):
            init(self, *a, **k)
            for sl in self.slices:
                self.k[sl] = self.k[sl].mean()
        pcm.PairContact.__init__ = flat
        out["d4g"] = pc.patch(4, 4, graded=True)
    return {which: out}


def main(argv):
    if argv[:1] == ["d2"] and len(argv) == 3:
        yield pc.hertz(int(argv[1]), float(argv[2]))
    elif argv[:1] == ["inject"] and len(argv) == 2 and argv[1] in "abcdefg":
        yield inject(argv[1])
    else:
        raise SystemExit("usage: explicit_pair_contact3d.py d2 N A_OVER_H | inject a..g")


if __name__ == "__main__":
    for record in main(sys.argv[1:]):
        print(json.dumps(record, default=float), flush=True)
