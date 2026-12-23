# Results, 2026-12-23

W1 and W2 are **registered, not met**, whatever the runs that are missing would give. No product code was written.

- W1: 24 of 31 runs with e > 10 % warn (registered: 95 %). Three runs with e > 20 % are silent: H8 at n = 16, R/h = 200
  (68 %), n = 32, R/h = 400 (35 %) and n = 32, R/h = 800 (130 %).
- W2: 16 of 64 runs with e < 5 % warn (registered: at most 10 %). Were all 42 missing runs silent and below 5 %, it would
  still be 16 of 106. Twelve of the 16 are H3, bending, where e is at most 0.52 % at every R/h.
- W3 met: chi = 0 on the flat plate and on the 90 degree fold.
- W4: the estimate is within a factor of 3 in 5 of 42 warning runs (registered: 80 %).
- W5, W6: not run.
- W7: at R/h = 25 two runs with e < 5 % warn, both at n = 8: H3 (0.5 %) and H7 fine along the axis (0.8 %). Not met.
- W8: no run of H3 in one direction has e > 5 %; the second warning came on 17 of 18. The judged statement is empty.
- W9: silent on all 18 runs, but H8 is no real test: meshine gave a regular pattern on this rectangle (94 % paired,
  neighbours always opposite).
- V1 met: at most 6.1e-13 (chi), 0 (omega).

Missing: H4 and H5 (36 runs), and six runs of H7 at n = 32 (R/h = 200, 400, 800, both orientations).
Changed after the freeze: H1's edges get the exact displacement. The registered support, global x and y held, leaves the
translation along z free, and the engine refused it.

Why: at one chi the error depends on the load (H3 against C1: 0.5 % and 8 % at chi 0.64) and on the triangle pattern (H8
against C2 at chi 0.32: 130 % and 0.5 %). Geometry and thickness alone do not decide it.

Post hoc: `probe.py` measures eta, the largest misfit of the solved displacement to a quadratic over each vertex's
two rings of neighbours, over the largest displacement (`probe_eta.txt`, n = 8 and 16 only).

Run the scripts from this folder: calibrate.py, freeze.py, held.py, v1.py, probe.py.
