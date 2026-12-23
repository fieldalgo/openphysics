# Registration 2: stopped after calibration, 2026-12-23

The stop rule applies: neither candidate has at most 10 % false alarms on the calibration runs. No held-out case was run,
no threshold is frozen, no product code was written.

84 runs: 34 with e > 10 %, 31 of them with e > 20 %; 41 with e < 5 %. At the threshold the rule gives, both candidates warn on all
34 and all 31.

| Candidate | Threshold | Warnings among the 41 runs with e < 5 % | Cost, share of the solve |
|---|---|---|---|
| eta | 0.009 | 11 (27 %) | 0.7 to 4.9 % |
| z | 0.0018 | 32 (78 %) | 0.1 to 0.5 % |
| z, membrane part (reported) | 0.0013 | 11 (27 %) | |
| z, bending part (reported) | 0.0012 | 32 (78 %) | |

One run sets every threshold: the cylinder with one-direction diagonals, n = 32, R/h = 100, e = 33 %, eta 0.91 %, z 0.18 %. Without
it eta would still have 9 of 41 (22 %).

Why: with one-direction diagonals the false field is smooth at the scale of the mesh. On that cylinder, from n = 8 to 32 at
R/h = 25, e falls 15 times and eta 130 times. Good runs have more roughness than that: pure bending at n = 8 has eta 3.0 % at e = 2.7 %.
A field that is smooth and wrong cannot be told from a right one on one mesh by its roughness.

The post hoc reading that led to registration 2 (54 of 58, 3 of 36) used n = 8 and 16 and a limit chosen on the same runs. n = 32
undid it.

Changes from the text: none in the rules. e contains the tangential displacement now, as registered, so it is up to about 1.5 times the
value of registration 1.

Post hoc, by mesh: on the structured grids with alternating diagonals alone (C1, C2, H2, H3, H7) both candidates separate the
runs: with every run of e > 10 % warned, 0 of 27 with e < 5 % warn, for eta at any limit from 0.056 to 0.12. The failures come
from one-direction diagonals and from the mesher's triangles (H8).
