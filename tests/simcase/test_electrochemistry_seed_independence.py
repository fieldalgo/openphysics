# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A reaction with two ordered species gives the same bits whatever the process's string hashing.

The kinetics used to take their ordered species from a set, so the order in which their derivative terms entered the
Newton matrix (and so its round-off) followed PYTHONHASHSEED: the accelerating cell's single 50 s step at a collector
0.4 V below U converged from 0 V under one seed and was restarted under another. The species are now taken in sorted
order. The case runs in two subprocesses with different seeds, and every array of every state must be bit-identical.
The first step's check against two half steps refuses this step, so the check is switched off in the subprocesses:
the states themselves are compared."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = r"""
import hashlib, json, sys, warnings
sys.path.insert(0, sys.argv[1])
warnings.simplefilter("ignore", UserWarning)
import numpy as np
from test_electrochemistry_start_review import accelerating
from test_electrochemistry_solid_start import engine
import galerkin.electrochemistry as ec
ec._judge_halves = lambda *a, **k: ""                  # the half-step check would refuse it: compare the states
r = engine(accelerating(0.0, collector=-0.4, total=50.0))()
h = hashlib.sha256()
for s in r.states:
    for a in (s.electric_potential, s.electrode_potential, *s.concentration.values()):
        h.update(np.ascontiguousarray(a, dtype=float).tobytes())
    h.update(repr(sorted((k, float(v).hex()) for k, v in s.faradaic_current_per_depth.items())).encode())
print(json.dumps({"restarted": r.first_step_restarted, "iterations": [s.iteration_count for s in r.states],
                  "sha256": h.hexdigest()}))
"""


def _run(seed):
    env = dict(os.environ, PYTHONHASHSEED=str(seed))
    out = subprocess.run([sys.executable, "-c", SCRIPT, str(HERE)], env=env, capture_output=True, text=True,
                         check=True)
    return out.stdout.strip().splitlines()[-1]


def test_two_ordered_species_give_the_same_bits_under_two_hash_seeds():
    """Seeds 0 and 2 order the two names {"M", "P"} differently in a set (checked when this test was written)."""
    assert _run(0) == _run(2)
