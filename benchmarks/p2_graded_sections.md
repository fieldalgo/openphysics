# P2 with corner-graded meshes on reference line sections: results

Results of the study registered in
[p2_graded_sections_preregistration.md](p2_graded_sections_preregistration.md)
(commit `37e180b`, before any candidate ran), run with
`benchmarks/benchmark_p2_graded_sections.py`. The question is whether P2 on a
corner-graded mesh passes the accuracy and cost criteria that every grade candidate
of an independent study failed for SIPI's default line-section mesh.

## Verdict

**No setting passes.** No candidate meets both the accuracy criteria and the cost
criterion.

- **P2-graded at `h = f/4`** is the closest.
  - Accuracy passes everywhere: worst |error| 0.026 % (finite thickness) and 0.036 %
    (zero thickness), against the default's 0.067 to 0.530 %. Criteria 1, 2 and 4
    pass on all 25 sections, with half the default's nodes (median 0.50).
  - It fails criterion 3, cost: unknowns median 1.96 and maximum 4.53 (limits 1.6
    and 2.0); time median 1.76 and maximum 3.65 (limits 1.5 and 2.0). It would fail
    on time even if cost were counted in nodes.
- **Where its time goes.** Its meshing is cheaper than the default's (median 0.79×),
  but its solve costs 16× sipi's P1 solve (median). The default spends 94 % of its
  time meshing (median); the candidate spends 40 %. Per unknown, the galerkin P2
  solve here (two `capacitance_matrix` calls with their energy-route check) costs
  about 10× sipi's P1 solve: about 126 µs against 10 µs on MS1 t35. That is where a
  P2 setting would have to gain to meet the time limit. It is a performance finding;
  no library code was changed.
- **The same-mesh speed-up makes the time ratio worse, not better.** With meshine from
  commit `2216eb1` (read only), every mesh is node for node the same and meshing is
  about a third faster for both (median 0.65× and 0.68×). Because the default is
  mesh-bound and the P2 solve is not, the time ratio of P2-graded `f/4` rises to a
  median of 2.77 (maximum 4.31).
- **Other candidates.**
  - P2-graded at `f/8` and finer is more accurate (worst 0.002 % at `f/8`) and far
    more expensive (unknowns median 6 to 87).
  - P2 on the default sizing passes accuracy at edge_size × 2 and × 1 (worst 0.046 %
    and 0.020 % finite) but not cost (unknowns median 3.1 and 3.9; time 2.3 and 3.2).
    At × 4, GCPW t35 errs by 0.108 %.
  - P1-graded reaches 0.10 % only at `f/32`, where it costs 15× the unknowns.

## Departures from the registration

Each departure concerns the runner; candidates, levels, alpha and criteria are as
registered.

1. **Chunks.** The single run stopped after 10 sections at the session's two-hour
   limit for one background command. The other 15 ran as separate processes (two of
   them at once on the 4-CPU machine). Their reports were merged by
   `--merge` (`ce50162`). Times of the concurrent chunks may carry some load from the
   other chunk, in the baseline and the candidates alike.
2. **Isolation.** One of the concurrent chunks was killed by the system for memory
   (about 8 GB) on CMS1/1 t35, which records nothing. Its two sections (CMS1/1 t35,
   GCPW t35) were rerun alone with `--isolate` (`b329d70`): every candidate run in a
   child process, so that a killed run would count as a failure (criterion 4). None
   was killed in the rerun.
3. **The helper's floor.** The study's base (`2bf1b4d`) predates
   `corner_graded(...).floor`, so the runner computes the same floor itself (`54b9f05`).
4. **Speed-up comparison.** With `--speed-up`, the speed-up commit's meshine lacks
   `corner_graded`, so the runner takes this checkout's (`8fb926c`): the sizes are
   the same, and so are the meshes.

## Findings beyond the verdict

- **The section check passes for all 25 sections.** The default mesh reproduces the
  independent study's default errors within 0.005 percentage points (largest gap
  0.0043, GCPW t0), and its node counts wherever the study gives one. No section is
  excluded. The microstrip, coupled-microstrip and grounded-coplanar box was taken as
  320 h wide with 160 h of air, and the grounded-coplanar substrate as `eps_r 4.3`;
  the check confirms both.
- **meshine's point cap.** Every failure is meshine's `MeshSizeLimitError` (300,000
  points); no run failed otherwise.
  - P1-graded fails it on every microstrip-family section with finite thickness, at
    every level.
  - P2-graded fails it at `f/16` (MS0.5 t35, GCPW t35) and `f/32`.
  - Cause: the registered size function's corner term grows only as `d^mu` away from
    the corners (`mu` 0.5 for P1, 0.75 for P2). In the 320 h × 160 h boxes it stays
    below the linear `h + 0.15 d` far from the trace, so the far field fills with small
    elements. A corner term capped at a few `f` would avoid that. That is a design
    finding about this candidate, not a limit of P2 or P1.
- **The 1e-6-of-extent floor.** It binds in the large boxes (extent 358 mm: floor
  0.36 µm) from `f/8` on, and at `f/4` on MS0.5 t35 and GCPW t35. There the finer
  levels stop improving, for example GCPW t0 stays at −0.009 % and MS0.5 t0 at
  −0.003 %. In the 12 mm stripline boxes the floor is 12 nm and binds only at `f/16`
  and `f/32`. On the 17.5 µm and 35 µm traces, the floor is 1 to 2 % of the thickness
  and the errors still reach 5e-4 %. The floor does not touch the 0.10 % question.

## Mesh-generation time with the same-mesh speed-up

The default and P2-graded `f/4` meshes of every section, generated with this
checkout's meshine and with commit `2216eb1` (read only, through `PYTHONPATH`).
Mesh seconds; "solve" is unchanged.

| section | default mesh s | with `2216eb1` | P2-graded f/4 mesh s | with `2216eb1` | time ratio with `2216eb1` |
|---|---|---|---|---|---|
| SL0.5 t17.5 | 1.36 | 0.86 | 0.95 | 0.48 | 2.10 |
| SL0.5 t35 | 0.55 | 0.29 | 0.34 | 0.32 | 4.05 |
| SL0.5 t70 | 0.41 | 0.23 | 0.22 | 0.18 | 2.87 |
| SL0.25 t35 | 0.52 | 0.35 | 0.32 | 0.20 | 3.08 |
| SL2 t35 | 0.84 | 0.59 | 0.27 | 0.18 | 1.28 |
| CSL.4/.3 t35 | 0.96 | 0.64 | 0.64 | 0.58 | 2.65 |
| MS1 t17.5 | 78.61 | 39.72 | 67.88 | 29.34 | 2.45 |
| MS1 t35 | 27.54 | 15.28 | 25.92 | 15.38 | 2.94 |
| MS1 t70 | 10.63 | 6.89 | 11.40 | 7.17 | 3.24 |
| MS0.5 t35 | 30.94 | 18.49 | 28.50 | 17.12 | 2.79 |
| MS2 t35 | 29.76 | 15.42 | 28.15 | 16.17 | 3.17 |
| CMS1/1 t35 | 25.70 | 18.82 | 31.85 | 21.77 | 3.07 |
| GCPW t35 | 40.88 | 24.89 | 43.76 | 27.38 | 3.22 |
| SL0.25 t0 | 0.50 | 0.37 | 0.30 | 0.19 | 1.37 |
| SL0.5 t0 | 0.47 | 0.24 | 0.25 | 0.24 | 2.54 |
| SL1 t0 | 0.28 | 0.25 | 0.23 | 0.16 | 1.63 |
| SL2 t0 | 0.48 | 0.41 | 0.20 | 0.17 | 1.04 |
| CSL.4/.3 t0 | 0.54 | 0.35 | 0.34 | 0.28 | 2.33 |
| CSL.2/.1 t0 | 0.88 | 0.54 | 0.70 | 0.50 | 2.74 |
| CSL1/.2 t0 | 2.36 | 1.61 | 0.74 | 0.59 | 0.94 |
| MS0.5 t0 | 1.04 | 0.69 | 1.45 | 0.84 | 4.31 |
| MS1 t0 | 0.75 | 0.51 | 0.79 | 0.62 | 4.22 |
| MS2 t0 | 0.84 | 0.54 | 0.93 | 0.68 | 3.72 |
| CMS1/1 t0 | 1.46 | 1.15 | 1.53 | 1.11 | 2.77 |
| GCPW t0 | 13.66 | 9.32 | 7.51 | 4.56 | 1.17 |

Every mesh is the same node for node with either meshine. Median mesh speed-up:
0.65× (default), 0.68× (P2-graded `f/4`).

## Tables of the run

Run of commit `37e180b46f0d` (dirty checkout); Intel(R) Xeon(R) Processor @ 2.10GHz, 4 CPUs; Python 3.13.18; NumPy 2.5.4, SciPy 1.18.1.

### Section check (default mesh against the independent study)

| section | nodes | study nodes | quantity: default error % (study) | check | mesh s | solve s |
|---|---|---|---|---|---|---|
| SL0.5 t17.5 | 7859 | 7859 | Z0 -0.1372 (-0.137) | pass | 1.36 | 0.09 |
| SL0.5 t35 | 4546 | 4546 | Z0 -0.1719 (-0.172) | pass | 0.55 | 0.03 |
| SL0.5 t70 | 3215 | 3215 | Z0 -0.1864 (-0.186) | pass | 0.41 | 0.03 |
| SL0.25 t35 | 4659 | — | Z0 -0.1994 (-0.199) | pass | 0.52 | 0.04 |
| SL2 t35 | 7873 | — | Z0 -0.0670 (-0.067) | pass | 0.84 | 0.06 |
| CSL.4/.3 t35 | 7112 | 7112 | Zdiff -0.2263 (-0.226); Zcommon -0.1323 (-0.132) | pass | 0.96 | 0.10 |
| MS1 t17.5 | 114450 | — | Z0 -0.1364 (-0.136) | pass | 78.61 | 1.21 |
| MS1 t35 | 59104 | — | Z0 -0.1581 (-0.158) | pass | 27.54 | 0.60 |
| MS1 t70 | 30359 | — | Z0 -0.2042 (-0.204) | pass | 10.63 | 0.26 |
| MS0.5 t35 | 58750 | — | Z0 -0.2091 (-0.209) | pass | 30.94 | 0.73 |
| MS2 t35 | 61647 | — | Z0 -0.1145 (-0.115) | pass | 29.76 | 0.64 |
| CMS1/1 t35 | 63660 | — | Zdiff -0.1763 (-0.176); Zcommon -0.1199 (-0.120) | pass | 25.70 | 1.13 |
| GCPW t35 | 95521 | — | Z0 -0.2397 (-0.239) | pass | 40.88 | 1.18 |
| SL0.25 t0 | 3007 | 3007 | Z0 -0.3761 (-0.376) | pass | 0.50 | 0.03 |
| SL0.5 t0 | 2569 | 2569 | Z0 -0.4167 (-0.417) | pass | 0.47 | 0.02 |
| SL1 t0 | 2102 | 2102 | Z0 -0.5302 (-0.530) | pass | 0.28 | 0.02 |
| SL2 t0 | 2852 | 2852 | Z0 -0.3050 (-0.305) | pass | 0.48 | 0.02 |
| CSL.4/.3 t0 | 5298 | 5298 | Zdiff -0.4438 (-0.444); Zcommon -0.2690 (-0.269) | pass | 0.54 | 0.09 |
| CSL.2/.1 t0 | 7334 | 7334 | Zdiff -0.4306 (-0.431); Zcommon -0.2061 (-0.206) | pass | 0.88 | 0.14 |
| CSL1/.2 t0 | 11695 | 11695 | Zdiff -0.2629 (-0.263); Zcommon -0.1057 (-0.106) | pass | 2.36 | 0.22 |
| MS0.5 t0 | 6617 | 6617 | Z0 -0.3497 (-0.350) | pass | 1.04 | 0.06 |
| MS1 t0 | 5397 | 5397 | Z0 -0.3808 (-0.381) | pass | 0.75 | 0.04 |
| MS2 t0 | 5854 | 5854 | Z0 -0.2554 (-0.255) | pass | 0.84 | 0.05 |
| CMS1/1 t0 | 7780 | — | Zdiff -0.4802 (-0.480); Zcommon -0.3114 (-0.311) | pass | 1.46 | 0.13 |
| GCPW t0 | 41519 | — | Z0 -0.3707 (-0.375) | pass | 13.66 | 0.50 |

### Verdict per setting

| candidate | level | sections | worst finite % | worst zero % | (1) ≤ 0.10 % | (2) ≤ default + 0.02 | unknowns median / max | nodes median | time median / max | (3) cost | (4) no failure | passes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P2-graded | 4 | 25 | 0.026 | 0.036 | yes | yes | 1.96 / 4.53 | 0.50 | 1.76 / 3.65 | no | yes | no |
| P2-graded | 8 | 25 | 0.002 | 0.009 | yes | yes | 5.97 / 11.68 | 1.51 | 5.18 / 12.86 | no | yes | no |
| P2-graded | 16 | 25 | 0.001 | 0.009 | yes | yes | 17.24 / 43.58 | 4.34 | 24.39 / 78.88 | no | no: MS0.5 t35, GCPW t35 | no |
| P2-graded | 32 | 25 | 0.000 | 0.003 | yes | yes | 86.98 / 172.18 | 21.84 | 156.96 / 555.64 | no | no: MS1 t17.5, MS1 t35, MS1 t70, MS0.5 t35, MS2 t35, CMS1/1 t35, GCPW t35, GCPW t0 | no |
| P1-graded | 4 | 25 | 1.917 | 2.716 | no | no | 0.45 / 5.51 | 0.45 | 0.41 / 5.65 | no | no: MS1 t17.5, MS1 t35, MS1 t70, MS0.5 t35, MS2 t35, CMS1/1 t35, GCPW t35 | no |
| P1-graded | 8 | 25 | 0.703 | 0.657 | no | no | 1.09 / 21.48 | 1.09 | 1.09 / 30.74 | no | no: MS1 t17.5, MS1 t35, MS1 t70, MS0.5 t35, MS2 t35, CMS1/1 t35, GCPW t35, GCPW t0 | no |
| P1-graded | 16 | 25 | 0.203 | 0.180 | no | no | 4.09 / 53.26 | 4.09 | 5.87 / 95.10 | no | no: MS1 t17.5, MS1 t35, MS1 t70, MS0.5 t35, MS2 t35, CMS1/1 t35, GCPW t35, MS0.5 t0, GCPW t0 | no |
| P1-graded | 32 | 25 | 0.059 | 0.052 | yes | yes | 14.87 / 31.33 | 14.87 | 28.41 / 96.71 | no | no: MS1 t17.5, MS1 t35, MS1 t70, MS0.5 t35, MS2 t35, CMS1/1 t35, GCPW t35, MS0.5 t0, MS1 t0, MS2 t0, CMS1/1 t0, GCPW t0 | no |
| P2-default | 4 | 25 | 0.108 | 0.398 | no | yes | 2.52 / 3.85 | 0.64 | 1.83 / 2.86 | no | yes | no |
| P2-default | 2 | 25 | 0.046 | 0.201 | yes | yes | 3.08 / 3.90 | 0.78 | 2.31 / 3.16 | no | yes | no |
| P2-default | 1 | 25 | 0.020 | 0.132 | yes | yes | 3.95 / 3.99 | 1.00 | 3.22 / 4.56 | no | yes | no |

### Every run

| section | candidate | level | nodes | unknowns | mesh s | solve s | errors % | min edge m | floor m (unbounded) |
|---|---|---|---|---|---|---|---|---|---|
| SL0.5 t17.5 | P2-graded | 4 | 3916 | 15436 | 0.95 | 1.45 | Z0 -0.0256 | 3.84e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t17.5 | P2-graded | 8 | 6086 | 23969 | 1.19 | 2.65 | Z0 -0.0017 | 4.8e-07 | 9.77e-07 (9.77e-07) |
| SL0.5 t17.5 | P2-graded | 16 | 15102 | 59648 | 3.30 | 7.63 | Z0 -0.0001 | 6e-08 | 1.22e-07 (1.22e-07) |
| SL0.5 t17.5 | P2-graded | 32 | 51958 | 206321 | 15.69 | 27.97 | Z0 -0.0000 | 7.5e-09 | 1.53e-08 (1.53e-08) |
| SL0.5 t17.5 | P1-graded | 4 | 3742 | 3742 | 0.45 | 0.13 | Z0 -1.6738 | 1.75e-05 | 6.25e-05 (6.25e-05) |
| SL0.5 t17.5 | P1-graded | 8 | 5668 | 5668 | 0.67 | 0.19 | Z0 -0.7034 | 1.12e-05 | 2.21e-05 (2.21e-05) |
| SL0.5 t17.5 | P1-graded | 16 | 13001 | 13001 | 1.10 | 0.46 | Z0 -0.2034 | 3.84e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t17.5 | P1-graded | 32 | 47745 | 47745 | 5.57 | 2.37 | Z0 -0.0591 | 1.3e-06 | 2.76e-06 (2.76e-06) |
| SL0.5 t17.5 | P2-default | 4 | 5085 | 20045 | 1.06 | 1.80 | Z0 -0.0239 | 3.84e-06 | — |
| SL0.5 t17.5 | P2-default | 2 | 6164 | 24289 | 1.04 | 2.36 | Z0 -0.0098 | 1.92e-06 | — |
| SL0.5 t17.5 | P2-default | 1 | 7859 | 30935 | 1.35 | 2.77 | Z0 -0.0039 | 9.59e-07 | — |
| SL0.5 t35 | P2-graded | 4 | 2243 | 8738 | 0.34 | 0.85 | Z0 -0.0205 | 3.77e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t35 | P2-graded | 8 | 4401 | 17225 | 1.01 | 1.58 | Z0 -0.0013 | 4.71e-07 | 9.77e-07 (9.77e-07) |
| SL0.5 t35 | P2-graded | 16 | 13683 | 53970 | 2.89 | 6.14 | Z0 -0.0001 | 5.89e-08 | 1.22e-07 (1.22e-07) |
| SL0.5 t35 | P2-graded | 32 | 52381 | 207995 | 16.56 | 31.42 | Z0 +0.0000 | 7.36e-09 | 1.53e-08 (1.53e-08) |
| SL0.5 t35 | P1-graded | 4 | 2044 | 2044 | 0.26 | 0.09 | Z0 -1.8876 | 3.02e-05 | 6.25e-05 (6.25e-05) |
| SL0.5 t35 | P1-graded | 8 | 3575 | 3575 | 0.32 | 0.12 | Z0 -0.5958 | 1.12e-05 | 2.21e-05 (2.21e-05) |
| SL0.5 t35 | P1-graded | 16 | 12313 | 12313 | 1.14 | 0.47 | Z0 -0.1653 | 3.05e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t35 | P1-graded | 32 | 47708 | 47708 | 6.80 | 2.17 | Z0 -0.0479 | 1.18e-06 | 2.76e-06 (2.76e-06) |
| SL0.5 t35 | P2-default | 4 | 2802 | 10946 | 0.41 | 0.88 | Z0 -0.0467 | 7.54e-06 | — |
| SL0.5 t35 | P2-default | 2 | 3479 | 13613 | 0.43 | 1.21 | Z0 -0.0189 | 3.04e-06 | — |
| SL0.5 t35 | P2-default | 1 | 4546 | 17817 | 0.51 | 1.78 | Z0 -0.0076 | 1.88e-06 | — |
| SL0.5 t70 | P2-graded | 4 | 1345 | 5192 | 0.22 | 0.43 | Z0 -0.0187 | 3.8e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t70 | P2-graded | 8 | 3738 | 14557 | 0.79 | 1.45 | Z0 -0.0011 | 4.84e-07 | 9.77e-07 (9.77e-07) |
| SL0.5 t70 | P2-graded | 16 | 13771 | 54296 | 2.92 | 7.55 | Z0 -0.0001 | 6.1e-08 | 1.22e-07 (1.22e-07) |
| SL0.5 t70 | P2-graded | 32 | 53651 | 213029 | 20.05 | 39.14 | Z0 +0.0000 | 7.32e-09 | 1.53e-08 (1.53e-08) |
| SL0.5 t70 | P1-graded | 4 | 1074 | 1074 | 0.11 | 0.03 | Z0 -1.8609 | 2.67e-05 | 6.25e-05 (6.25e-05) |
| SL0.5 t70 | P1-graded | 8 | 3244 | 3244 | 0.30 | 0.11 | Z0 -0.4926 | 9.51e-06 | 2.21e-05 (2.21e-05) |
| SL0.5 t70 | P1-graded | 16 | 12371 | 12371 | 1.27 | 0.42 | Z0 -0.1464 | 3.83e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t70 | P1-graded | 32 | 47810 | 47810 | 7.53 | 2.12 | Z0 -0.0394 | 1.21e-06 | 2.76e-06 (2.76e-06) |
| SL0.5 t70 | P2-default | 4 | 1580 | 6134 | 0.21 | 0.51 | Z0 -0.0618 | 9.51e-06 | — |
| SL0.5 t70 | P2-default | 2 | 2238 | 8736 | 0.28 | 0.85 | Z0 -0.0242 | 5.19e-06 | — |
| SL0.5 t70 | P2-default | 1 | 3215 | 12578 | 0.35 | 1.10 | Z0 -0.0098 | 2.35e-06 | — |
| SL0.25 t35 | P2-graded | 4 | 2659 | 10384 | 0.32 | 0.83 | Z0 -0.0124 | 1.88e-06 | 3.91e-06 (3.91e-06) |
| SL0.25 t35 | P2-graded | 8 | 5914 | 23218 | 1.15 | 2.27 | Z0 -0.0008 | 2.36e-07 | 4.88e-07 (4.88e-07) |
| SL0.25 t35 | P2-graded | 16 | 19552 | 77332 | 5.32 | 9.74 | Z0 -0.0000 | 2.94e-08 | 6.1e-08 (6.1e-08) |
| SL0.25 t35 | P2-graded | 32 | 75567 | 300577 | 26.75 | 52.44 | Z0 +0.0000 | 6.7e-09 | 1.2e-08 (7.63e-09) |
| SL0.25 t35 | P1-graded | 4 | 2684 | 2684 | 0.29 | 0.10 | Z0 -1.2373 | 1.51e-05 | 3.13e-05 (3.13e-05) |
| SL0.25 t35 | P1-graded | 8 | 7492 | 7492 | 0.72 | 0.26 | Z0 -0.3858 | 5.74e-06 | 1.1e-05 (1.1e-05) |
| SL0.25 t35 | P1-graded | 16 | 28703 | 28703 | 3.44 | 1.17 | Z0 -0.1085 | 1.88e-06 | 3.91e-06 (3.91e-06) |
| SL0.25 t35 | P1-graded | 32 | 113241 | 113241 | 21.09 | 6.03 | Z0 -0.0306 | 7.17e-07 | 1.38e-06 (1.38e-06) |
| SL0.25 t35 | P2-default | 4 | 2996 | 11744 | 0.43 | 1.18 | Z0 -0.0479 | 5.74e-06 | — |
| SL0.25 t35 | P2-default | 2 | 3695 | 14499 | 0.47 | 1.30 | Z0 -0.0180 | 2.58e-06 | — |
| SL0.25 t35 | P2-default | 1 | 4659 | 18293 | 0.56 | 1.62 | Z0 -0.0074 | 1.2e-06 | — |
| SL2 t35 | P2-graded | 4 | 2033 | 7915 | 0.27 | 0.78 | Z0 -0.0178 | 7.54e-06 | 1.56e-05 (1.56e-05) |
| SL2 t35 | P2-graded | 8 | 3559 | 13876 | 0.55 | 1.25 | Z0 -0.0015 | 9.42e-07 | 1.95e-06 (1.95e-06) |
| SL2 t35 | P2-graded | 16 | 10490 | 41202 | 1.95 | 4.38 | Z0 -0.0001 | 1.18e-07 | 2.44e-07 (2.44e-07) |
| SL2 t35 | P2-graded | 32 | 38632 | 152960 | 10.27 | 24.27 | Z0 -0.0000 | 1.47e-08 | 3.05e-08 (3.05e-08) |
| SL2 t35 | P1-graded | 4 | 1759 | 1759 | 0.28 | 0.08 | Z0 -1.1526 | 3.28e-05 | 0.000125 (0.000125) |
| SL2 t35 | P1-graded | 8 | 2354 | 2354 | 0.27 | 0.08 | Z0 -0.5475 | 2.49e-05 | 4.42e-05 (4.42e-05) |
| SL2 t35 | P1-graded | 16 | 6133 | 6133 | 0.51 | 0.20 | Z0 -0.1456 | 7.54e-06 | 1.56e-05 (1.56e-05) |
| SL2 t35 | P1-graded | 32 | 22436 | 22436 | 2.27 | 0.82 | Z0 -0.0493 | 3.09e-06 | 5.52e-06 (5.52e-06) |
| SL2 t35 | P2-default | 4 | 3306 | 12885 | 0.35 | 1.02 | Z0 -0.0167 | 7.54e-06 | — |
| SL2 t35 | P2-default | 2 | 4856 | 18927 | 0.48 | 1.63 | Z0 -0.0069 | 3.77e-06 | — |
| SL2 t35 | P2-default | 1 | 7873 | 30721 | 0.76 | 2.72 | Z0 -0.0027 | 1.88e-06 | — |
| CSL.4/.3 t35 | P2-graded | 4 | 3220 | 12577 | 0.64 | 1.21 | Zdiff -0.0193; Zcommon -0.0108 | 2.1e-06 | 4.69e-06 (4.69e-06) |
| CSL.4/.3 t35 | P2-graded | 8 | 8111 | 31844 | 1.56 | 3.91 | Zdiff -0.0013; Zcommon -0.0007 | 2.56e-07 | 5.86e-07 (5.86e-07) |
| CSL.4/.3 t35 | P2-graded | 16 | 29011 | 114808 | 8.03 | 17.72 | Zdiff -0.0001; Zcommon -0.0000 | 3.43e-08 | 7.32e-08 (7.32e-08) |
| CSL.4/.3 t35 | P2-graded | 32 | 112296 | 446723 | 43.19 | 96.03 | Zdiff +0.0000; Zcommon +0.0000 | 6.1e-09 | 1.2e-08 (9.16e-09) |
| CSL.4/.3 t35 | P1-graded | 4 | 2678 | 2678 | 0.30 | 0.10 | Zdiff -1.9165; Zcommon -1.0567 | 1.74e-05 | 3.75e-05 (3.75e-05) |
| CSL.4/.3 t35 | P1-graded | 8 | 7475 | 7475 | 0.78 | 0.28 | Zdiff -0.5542; Zcommon -0.3035 | 7.33e-06 | 1.33e-05 (1.33e-05) |
| CSL.4/.3 t35 | P1-graded | 16 | 28193 | 28193 | 3.48 | 1.15 | Zdiff -0.1528; Zcommon -0.0846 | 2.1e-06 | 4.69e-06 (4.69e-06) |
| CSL.4/.3 t35 | P1-graded | 32 | 109725 | 109725 | 20.22 | 6.57 | Zdiff -0.0427; Zcommon -0.0237 | 7.6e-07 | 1.66e-06 (1.66e-06) |
| CSL.4/.3 t35 | P2-default | 4 | 3775 | 14782 | 0.64 | 1.67 | Zdiff -0.0727; Zcommon -0.0414 | 7.33e-06 | — |
| CSL.4/.3 t35 | P2-default | 2 | 5151 | 20199 | 0.75 | 1.90 | Zdiff -0.0297; Zcommon -0.0169 | 3.17e-06 | — |
| CSL.4/.3 t35 | P2-default | 1 | 7112 | 27897 | 0.95 | 2.92 | Zdiff -0.0119; Zcommon -0.0068 | 1.62e-06 | — |
| MS1 t17.5 | P2-graded | 4 | 113142 | 451405 | 67.88 | 60.70 | Z0 -0.0018 | 2.73e-07 | 5.35e-07 (5.35e-07) |
| MS1 t17.5 | P2-graded | 8 | 144459 | 576313 | 94.95 | 86.56 | Z0 -0.0006 | 1.82e-07 | 3.58e-07 (2.36e-08) |
| MS1 t17.5 | P2-graded | 16 | 296471 | 1183600 | 184.38 | 315.44 | Z0 -0.0005 | 1.48e-07 | 3.58e-07 (1.04e-09) |
| MS1 t17.5 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t17.5 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t17.5 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t17.5 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t17.5 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t17.5 | P2-default | 4 | 109450 | 436641 | 72.89 | 63.31 | Z0 -0.0180 | 3.91e-06 | — |
| MS1 t17.5 | P2-default | 2 | 111269 | 443791 | 75.77 | 62.12 | Z0 -0.0079 | 1.67e-06 | — |
| MS1 t17.5 | P2-default | 1 | 114450 | 456257 | 73.47 | 62.84 | Z0 -0.0035 | 9.77e-07 | — |
| MS1 t35 | P2-graded | 4 | 61038 | 243052 | 25.92 | 30.71 | Z0 -0.0015 | 2.73e-07 | 5.35e-07 (5.35e-07) |
| MS1 t35 | P2-graded | 8 | 92189 | 367298 | 36.26 | 54.64 | Z0 -0.0006 | 1.82e-07 | 3.58e-07 (2.36e-08) |
| MS1 t35 | P2-graded | 16 | 242998 | 969821 | 104.91 | 241.58 | Z0 -0.0005 | 1.37e-07 | 3.58e-07 (1.04e-09) |
| MS1 t35 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t35 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t35 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t35 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t35 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t35 | P2-default | 4 | 56292 | 224119 | 27.18 | 32.62 | Z0 -0.0356 | 6.69e-06 | — |
| MS1 t35 | P2-default | 2 | 57259 | 227911 | 26.56 | 31.40 | Z0 -0.0160 | 3.61e-06 | — |
| MS1 t35 | P2-default | 1 | 59104 | 235159 | 27.34 | 32.09 | Z0 -0.0069 | 1.65e-06 | — |
| MS1 t70 | P2-graded | 4 | 33701 | 133787 | 11.40 | 17.55 | Z0 -0.0014 | 2.73e-07 | 5.35e-07 (5.35e-07) |
| MS1 t70 | P2-graded | 8 | 64985 | 258573 | 22.37 | 47.75 | Z0 -0.0005 | 1.82e-07 | 3.58e-07 (2.36e-08) |
| MS1 t70 | P2-graded | 16 | 216057 | 861976 | 85.11 | 292.72 | Z0 -0.0004 | 1.52e-07 | 3.58e-07 (1.04e-09) |
| MS1 t70 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t70 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t70 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t70 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t70 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t70 | P2-default | 4 | 28439 | 112886 | 9.21 | 12.44 | Z0 -0.0700 | 1.32e-05 | — |
| MS1 t70 | P2-default | 2 | 29229 | 115999 | 9.78 | 13.04 | Z0 -0.0314 | 7.81e-06 | — |
| MS1 t70 | P2-default | 1 | 30359 | 120445 | 12.19 | 15.66 | Z0 -0.0138 | 3.91e-06 | — |
| MS0.5 t35 | P2-graded | 4 | 66796 | 266008 | 28.50 | 40.19 | Z0 -0.0013 | 1.91e-07 | 3.58e-07 (1.89e-07) |
| MS0.5 t35 | P2-graded | 8 | 117388 | 467984 | 47.17 | 86.66 | Z0 -0.0008 | 1.85e-07 | 3.58e-07 (8.36e-09) |
| MS0.5 t35 | P2-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t35 | P2-default | 4 | 56794 | 226139 | 25.43 | 32.57 | Z0 -0.0541 | 7.81e-06 | — |
| MS0.5 t35 | P2-default | 2 | 57560 | 229156 | 31.24 | 32.16 | Z0 -0.0240 | 3.29e-06 | — |
| MS0.5 t35 | P2-default | 1 | 58750 | 233851 | 30.72 | 31.68 | Z0 -0.0106 | 1.95e-06 | — |
| MS2 t35 | P2-graded | 4 | 60879 | 242361 | 28.15 | 49.97 | Z0 -0.0009 | 2.44e-07 | 5.35e-07 (5.35e-07) |
| MS2 t35 | P2-graded | 8 | 93645 | 373067 | 40.31 | 66.40 | Z0 -0.0003 | 1.88e-07 | 3.58e-07 (2.36e-08) |
| MS2 t35 | P2-graded | 16 | 250275 | 998786 | 112.90 | 283.72 | Z0 -0.0003 | 1.37e-07 | 3.58e-07 (1.04e-09) |
| MS2 t35 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t35 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t35 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t35 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t35 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t35 | P2-default | 4 | 56439 | 224641 | 33.08 | 35.96 | Z0 -0.0228 | 7.22e-06 | — |
| MS2 t35 | P2-default | 2 | 58218 | 231612 | 31.49 | 38.71 | Z0 -0.0100 | 3.29e-06 | — |
| MS2 t35 | P2-default | 1 | 61647 | 245063 | 33.89 | 39.88 | Z0 -0.0045 | 1.67e-06 | — |
| CMS1/1 t35 | P2-graded | 4 | 63450 | 252541 | 31.85 | 34.43 | Zdiff -0.0020; Zcommon -0.0012 | 2.12e-07 | 5.35e-07 (5.35e-07) |
| CMS1/1 t35 | P2-graded | 8 | 101681 | 404992 | 44.84 | 75.40 | Zdiff -0.0007; Zcommon -0.0005 | 1.74e-07 | 3.58e-07 (2.36e-08) |
| CMS1/1 t35 | P2-graded | 16 | 286614 | 1143670 | 131.52 | 369.30 | Zdiff -0.0006; Zcommon -0.0004 | 1.74e-07 | 3.58e-07 (1.04e-09) |
| CMS1/1 t35 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t35 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t35 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t35 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t35 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t35 | P2-default | 4 | 58007 | 230886 | 24.72 | 32.53 | Zdiff -0.0488; Zcommon -0.0314 | 6.55e-06 | — |
| CMS1/1 t35 | P2-default | 2 | 60124 | 239207 | 25.66 | 34.10 | Zdiff -0.0208; Zcommon -0.0138 | 3.35e-06 | — |
| CMS1/1 t35 | P2-default | 1 | 63660 | 253096 | 29.30 | 35.94 | Zdiff -0.0079; Zcommon -0.0056 | 1.65e-06 | — |
| GCPW t35 | P2-graded | 4 | 92117 | 366419 | 43.76 | 56.13 | Z0 -0.0024 | 1.83e-07 | 3.58e-07 (6.69e-08) |
| GCPW t35 | P2-graded | 8 | 223813 | 891870 | 108.12 | 203.76 | Z0 -0.0018 | 1.78e-07 | 3.58e-07 (2.95e-09) |
| GCPW t35 | P2-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P1-graded | 4 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t35 | P2-default | 4 | 68727 | 273150 | 31.84 | 41.70 | Z0 -0.1078 | 4.75e-06 | — |
| GCPW t35 | P2-default | 2 | 77798 | 308712 | 37.73 | 52.82 | Z0 -0.0460 | 2.26e-06 | — |
| GCPW t35 | P2-default | 1 | 95521 | 378049 | 47.13 | 57.71 | Z0 -0.0201 | 1.19e-06 | — |
| SL0.25 t0 | P2-graded | 4 | 1319 | 5153 | 0.30 | 0.44 | Z0 -0.0207 | 4.28e-07 | 9.77e-07 (9.77e-07) |
| SL0.25 t0 | P2-graded | 8 | 5026 | 19857 | 1.61 | 2.32 | Z0 -0.0015 | 3.05e-08 | 6.1e-08 (6.1e-08) |
| SL0.25 t0 | P2-graded | 16 | 19398 | 77116 | 7.35 | 10.79 | Z0 -0.0003 | 6.18e-09 | 1.2e-08 (3.81e-09) |
| SL0.25 t0 | P2-graded | 32 | 76256 | 304075 | 43.31 | 76.35 | Z0 -0.0003 | 5.78e-09 | 1.2e-08 (2.38e-10) |
| SL0.25 t0 | P1-graded | 4 | 1365 | 1365 | 0.18 | 0.05 | Z0 -1.4980 | 6.5e-06 | 1.56e-05 (1.56e-05) |
| SL0.25 t0 | P1-graded | 8 | 5167 | 5167 | 0.66 | 0.17 | Z0 -0.4396 | 1.71e-06 | 3.91e-06 (3.91e-06) |
| SL0.25 t0 | P1-graded | 16 | 19908 | 19908 | 4.59 | 0.82 | Z0 -0.1149 | 3.86e-07 | 9.77e-07 (9.77e-07) |
| SL0.25 t0 | P1-graded | 32 | 78202 | 78202 | 29.00 | 4.24 | Z0 -0.0341 | 1.02e-07 | 2.44e-07 (2.44e-07) |
| SL0.25 t0 | P2-default | 4 | 1528 | 5973 | 0.17 | 0.45 | Z0 -0.2491 | 5.74e-06 | — |
| SL0.25 t0 | P2-default | 2 | 2140 | 8421 | 0.23 | 0.81 | Z0 -0.1215 | 2.45e-06 | — |
| SL0.25 t0 | P2-default | 1 | 3007 | 11889 | 0.51 | 1.53 | Z0 -0.0612 | 1.43e-06 | — |
| SL0.5 t0 | P2-graded | 4 | 1039 | 4041 | 0.25 | 0.31 | Z0 -0.0293 | 8.42e-07 | 1.95e-06 (1.95e-06) |
| SL0.5 t0 | P2-graded | 8 | 3885 | 15334 | 1.30 | 1.83 | Z0 -0.0019 | 5.48e-08 | 1.22e-07 (1.22e-07) |
| SL0.5 t0 | P2-graded | 16 | 15164 | 60241 | 6.94 | 7.82 | Z0 -0.0002 | 6.51e-09 | 1.2e-08 (7.63e-09) |
| SL0.5 t0 | P2-graded | 32 | 58972 | 235045 | 33.49 | 44.44 | Z0 -0.0002 | 5.77e-09 | 1.2e-08 (4.77e-10) |
| SL0.5 t0 | P1-graded | 4 | 742 | 742 | 0.10 | 0.03 | Z0 -1.9417 | 1.29e-05 | 3.13e-05 (3.13e-05) |
| SL0.5 t0 | P1-graded | 8 | 2800 | 2800 | 0.35 | 0.09 | Z0 -0.5534 | 3.28e-06 | 7.81e-06 (7.81e-06) |
| SL0.5 t0 | P1-graded | 16 | 10838 | 10838 | 1.83 | 0.43 | Z0 -0.1785 | 8.26e-07 | 1.95e-06 (1.95e-06) |
| SL0.5 t0 | P1-graded | 32 | 42895 | 42895 | 13.91 | 2.01 | Z0 -0.0402 | 1.93e-07 | 4.88e-07 (4.88e-07) |
| SL0.5 t0 | P2-default | 4 | 1158 | 4501 | 0.13 | 0.36 | Z0 -0.3202 | 1.12e-05 | — |
| SL0.5 t0 | P2-default | 2 | 1737 | 6799 | 0.24 | 0.61 | Z0 -0.1614 | 5.62e-06 | — |
| SL0.5 t0 | P2-default | 1 | 2569 | 10127 | 0.46 | 1.20 | Z0 -0.0804 | 2.81e-06 | — |
| SL1 t0 | P2-graded | 4 | 840 | 3249 | 0.23 | 0.25 | Z0 -0.0360 | 1.71e-06 | 3.91e-06 (3.91e-06) |
| SL1 t0 | P2-graded | 8 | 3025 | 11909 | 1.01 | 1.08 | Z0 -0.0023 | 1.21e-07 | 2.44e-07 (2.44e-07) |
| SL1 t0 | P2-graded | 16 | 11809 | 46843 | 5.38 | 5.11 | Z0 -0.0001 | 7.63e-09 | 1.53e-08 (1.53e-08) |
| SL1 t0 | P2-graded | 32 | 45907 | 182840 | 24.06 | 34.54 | Z0 -0.0001 | 5.77e-09 | 1.2e-08 (9.54e-10) |
| SL1 t0 | P1-graded | 4 | 444 | 444 | 0.06 | 0.02 | Z0 -2.7160 | 2.63e-05 | 6.25e-05 (6.25e-05) |
| SL1 t0 | P1-graded | 8 | 1644 | 1644 | 0.24 | 0.06 | Z0 -0.6032 | 6.8e-06 | 1.56e-05 (1.56e-05) |
| SL1 t0 | P1-graded | 16 | 6222 | 6222 | 1.33 | 0.21 | Z0 -0.1805 | 1.6e-06 | 3.91e-06 (3.91e-06) |
| SL1 t0 | P1-graded | 32 | 23809 | 23809 | 7.33 | 1.01 | Z0 -0.0517 | 4.06e-07 | 9.77e-07 (9.77e-07) |
| SL1 t0 | P2-default | 4 | 793 | 3045 | 0.10 | 0.22 | Z0 -0.3976 | 2.15e-05 | — |
| SL1 t0 | P2-default | 2 | 1322 | 5149 | 0.19 | 0.40 | Z0 -0.2014 | 1.07e-05 | — |
| SL1 t0 | P2-default | 1 | 2102 | 8245 | 0.27 | 0.72 | Z0 -0.1318 | 5.82e-06 | — |
| SL2 t0 | P2-graded | 4 | 846 | 3265 | 0.20 | 0.30 | Z0 -0.0283 | 1.67e-06 | 3.91e-06 (3.91e-06) |
| SL2 t0 | P2-graded | 8 | 3192 | 12561 | 1.05 | 1.12 | Z0 -0.0014 | 1.03e-07 | 2.44e-07 (2.44e-07) |
| SL2 t0 | P2-graded | 16 | 12391 | 49165 | 4.70 | 6.50 | Z0 -0.0001 | 7.58e-09 | 1.53e-08 (1.53e-08) |
| SL2 t0 | P2-graded | 32 | 48350 | 192567 | 25.97 | 33.75 | Z0 -0.0001 | 6.36e-09 | 1.2e-08 (9.54e-10) |
| SL2 t0 | P1-graded | 4 | 484 | 484 | 0.11 | 0.02 | Z0 -1.5502 | 2.63e-05 | 6.25e-05 (6.25e-05) |
| SL2 t0 | P1-graded | 8 | 1780 | 1780 | 0.34 | 0.07 | Z0 -0.3750 | 6.52e-06 | 1.56e-05 (1.56e-05) |
| SL2 t0 | P1-graded | 16 | 6664 | 6664 | 1.52 | 0.32 | Z0 -0.1161 | 1.66e-06 | 3.91e-06 (3.91e-06) |
| SL2 t0 | P1-graded | 32 | 25955 | 25955 | 8.62 | 1.18 | Z0 -0.0316 | 4.07e-07 | 9.77e-07 (9.77e-07) |
| SL2 t0 | P2-default | 4 | 877 | 3369 | 0.12 | 0.25 | Z0 -0.3041 | 2.33e-05 | — |
| SL2 t0 | P2-default | 2 | 1582 | 6174 | 0.23 | 0.48 | Z0 -0.1297 | 1.08e-05 | — |
| SL2 t0 | P2-default | 1 | 2852 | 11222 | 0.46 | 0.96 | Z0 -0.0756 | 6.1e-06 | — |
| CSL.4/.3 t0 | P2-graded | 4 | 2054 | 8073 | 0.34 | 0.74 | Zdiff -0.0299; Zcommon -0.0183 | 5.34e-07 | 1.17e-06 (1.17e-06) |
| CSL.4/.3 t0 | P2-graded | 8 | 7968 | 31595 | 1.78 | 3.83 | Zdiff -0.0020; Zcommon -0.0012 | 3.34e-08 | 7.32e-08 (7.32e-08) |
| CSL.4/.3 t0 | P2-graded | 16 | 30583 | 121780 | 8.60 | 17.33 | Zdiff -0.0003; Zcommon -0.0002 | 5.11e-09 | 1.2e-08 (4.58e-09) |
| CSL.4/.3 t0 | P2-graded | 32 | 120531 | 481058 | 43.86 | 121.53 | Zdiff -0.0003; Zcommon -0.0002 | 5.12e-09 | 1.2e-08 (2.86e-10) |
| CSL.4/.3 t0 | P1-graded | 4 | 1588 | 1588 | 0.19 | 0.06 | Zdiff -1.9651; Zcommon -1.1693 | 8.61e-06 | 1.88e-05 (1.88e-05) |
| CSL.4/.3 t0 | P1-graded | 8 | 6167 | 6167 | 0.74 | 0.27 | Zdiff -0.5685; Zcommon -0.3290 | 2.34e-06 | 4.69e-06 (4.69e-06) |
| CSL.4/.3 t0 | P1-graded | 16 | 23587 | 23587 | 4.33 | 1.17 | Zdiff -0.1538; Zcommon -0.0923 | 5.41e-07 | 1.17e-06 (1.17e-06) |
| CSL.4/.3 t0 | P1-graded | 32 | 92708 | 92708 | 23.53 | 4.91 | Zdiff -0.0435; Zcommon -0.0252 | 1.46e-07 | 2.93e-07 (2.93e-07) |
| CSL.4/.3 t0 | P2-default | 4 | 2287 | 8975 | 0.21 | 0.77 | Zdiff -0.3309; Zcommon -0.1993 | 7.32e-06 | — |
| CSL.4/.3 t0 | P2-default | 2 | 3474 | 13717 | 0.46 | 1.34 | Zdiff -0.1658; Zcommon -0.0997 | 3.29e-06 | — |
| CSL.4/.3 t0 | P2-default | 1 | 5298 | 21013 | 0.59 | 2.27 | Zdiff -0.0820; Zcommon -0.0498 | 1.74e-06 | — |
| CSL.2/.1 t0 | P2-graded | 4 | 2911 | 11479 | 0.70 | 1.07 | Zdiff -0.0278; Zcommon -0.0092 | 1.95e-07 | 3.91e-07 (3.91e-07) |
| CSL.2/.1 t0 | P2-graded | 8 | 11317 | 44951 | 2.57 | 5.21 | Zdiff -0.0018; Zcommon -0.0006 | 1.22e-08 | 2.44e-08 (2.44e-08) |
| CSL.2/.1 t0 | P2-graded | 16 | 44228 | 176272 | 12.97 | 31.26 | Zdiff -0.0007; Zcommon -0.0003 | 6e-09 | 1.2e-08 (1.53e-09) |
| CSL.2/.1 t0 | P2-graded | 32 | 174305 | 695978 | 64.61 | 222.32 | Zdiff -0.0007; Zcommon -0.0003 | 5.02e-09 | 1.2e-08 (9.54e-11) |
| CSL.2/.1 t0 | P1-graded | 4 | 3772 | 3772 | 0.39 | 0.18 | Zdiff -1.7757; Zcommon -0.6093 | 2.93e-06 | 6.25e-06 (6.25e-06) |
| CSL.2/.1 t0 | P1-graded | 8 | 14844 | 14844 | 2.09 | 0.73 | Zdiff -0.4692; Zcommon -0.1648 | 7.51e-07 | 1.56e-06 (1.56e-06) |
| CSL.2/.1 t0 | P1-graded | 16 | 58165 | 58165 | 12.95 | 3.64 | Zdiff -0.1331; Zcommon -0.0460 | 1.83e-07 | 3.91e-07 (3.91e-07) |
| CSL.2/.1 t0 | P1-graded | 32 | 229760 | 229760 | 80.17 | 18.64 | Zdiff -0.0341; Zcommon -0.0120 | 4.55e-08 | 9.77e-08 (9.77e-08) |
| CSL.2/.1 t0 | P2-default | 4 | 3302 | 13055 | 0.32 | 1.36 | Zdiff -0.2706; Zcommon -0.0967 | 2.13e-06 | — |
| CSL.2/.1 t0 | P2-default | 2 | 4852 | 19255 | 0.57 | 2.11 | Zdiff -0.1534; Zcommon -0.0509 | 1.26e-06 | — |
| CSL.2/.1 t0 | P2-default | 1 | 7334 | 29183 | 0.93 | 3.55 | Zdiff -0.0763; Zcommon -0.0251 | 5.07e-07 | — |
| CSL1/.2 t0 | P2-graded | 4 | 2871 | 11296 | 0.74 | 1.02 | Zdiff -0.0168; Zcommon -0.0063 | 4.76e-07 | 7.81e-07 (7.81e-07) |
| CSL1/.2 t0 | P2-graded | 8 | 10950 | 43444 | 4.27 | 5.42 | Zdiff -0.0011; Zcommon -0.0004 | 2.63e-08 | 4.88e-08 (4.88e-08) |
| CSL1/.2 t0 | P2-graded | 16 | 42197 | 168098 | 23.78 | 32.29 | Zdiff -0.0002; Zcommon -0.0001 | 5.68e-09 | 1.2e-08 (3.05e-09) |
| CSL1/.2 t0 | P2-graded | 32 | 165119 | 659086 | 135.12 | 182.73 | Zdiff -0.0002; Zcommon -0.0001 | 5.63e-09 | 1.2e-08 (1.91e-10) |
| CSL1/.2 t0 | P1-graded | 4 | 2734 | 2734 | 0.67 | 0.15 | Zdiff -1.0924; Zcommon -0.4086 | 6.43e-06 | 1.25e-05 (1.25e-05) |
| CSL1/.2 t0 | P1-graded | 8 | 10398 | 10398 | 2.40 | 0.43 | Zdiff -0.2960; Zcommon -0.1148 | 1.65e-06 | 3.13e-06 (3.13e-06) |
| CSL1/.2 t0 | P1-graded | 16 | 40794 | 40794 | 14.27 | 2.44 | Zdiff -0.0832; Zcommon -0.0317 | 4.06e-07 | 7.81e-07 (7.81e-07) |
| CSL1/.2 t0 | P1-graded | 32 | 161575 | 161575 | 93.99 | 10.15 | Zdiff -0.0216; Zcommon -0.0086 | 9.38e-08 | 1.95e-07 (1.95e-07) |
| CSL1/.2 t0 | P2-default | 4 | 3912 | 15460 | 0.74 | 1.70 | Zdiff -0.1587; Zcommon -0.0606 | 3.23e-06 | — |
| CSL1/.2 t0 | P2-default | 2 | 6625 | 26305 | 1.17 | 3.31 | Zdiff -0.0894; Zcommon -0.0323 | 1.61e-06 | — |
| CSL1/.2 t0 | P2-default | 1 | 11695 | 46582 | 2.33 | 5.97 | Zdiff -0.0454; Zcommon -0.0169 | 8.36e-07 | — |
| MS0.5 t0 | P2-graded | 4 | 6642 | 26159 | 1.45 | 2.57 | Z0 -0.0233 | 8.94e-07 | 1.95e-06 (1.95e-06) |
| MS0.5 t0 | P2-graded | 8 | 19465 | 77298 | 4.08 | 10.09 | Z0 -0.0031 | 1.52e-07 | 3.58e-07 (1.22e-07) |
| MS0.5 t0 | P2-graded | 16 | 72324 | 288353 | 16.82 | 70.10 | Z0 -0.0030 | 1.52e-07 | 3.58e-07 (7.63e-09) |
| MS0.5 t0 | P2-graded | 32 | 285282 | 1139299 | 93.10 | 519.19 | Z0 -0.0030 | 1.52e-07 | 3.58e-07 (4.77e-10) |
| MS0.5 t0 | P1-graded | 4 | 36460 | 36460 | 4.19 | 2.04 | Z0 -1.4206 | 1.34e-05 | 3.12e-05 (3.12e-05) |
| MS0.5 t0 | P1-graded | 8 | 142132 | 142132 | 23.86 | 10.02 | Z0 -0.3907 | 3.61e-06 | 7.81e-06 (7.81e-06) |
| MS0.5 t0 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t0 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS0.5 t0 | P2-default | 4 | 5153 | 20229 | 0.91 | 1.78 | Z0 -0.1983 | 9.75e-06 | — |
| MS0.5 t0 | P2-default | 2 | 5774 | 22710 | 0.92 | 1.98 | Z0 -0.0986 | 4.88e-06 | — |
| MS0.5 t0 | P2-default | 1 | 6617 | 26081 | 1.03 | 2.62 | Z0 -0.0493 | 2.44e-06 | — |
| MS1 t0 | P2-graded | 4 | 4628 | 18136 | 0.79 | 1.64 | Z0 -0.0273 | 1.79e-06 | 3.91e-06 (3.91e-06) |
| MS1 t0 | P2-graded | 8 | 14127 | 56004 | 2.82 | 6.91 | Z0 -0.0021 | 1.52e-07 | 3.58e-07 (2.44e-07) |
| MS1 t0 | P2-graded | 16 | 52896 | 210770 | 11.81 | 39.93 | Z0 -0.0019 | 1.52e-07 | 3.58e-07 (1.53e-08) |
| MS1 t0 | P2-graded | 32 | 208668 | 833093 | 59.71 | 268.67 | Z0 -0.0019 | 1.52e-07 | 3.58e-07 (9.54e-10) |
| MS1 t0 | P1-graded | 4 | 18551 | 18551 | 1.61 | 0.82 | Z0 -1.6603 | 3.12e-05 | 6.25e-05 (6.25e-05) |
| MS1 t0 | P1-graded | 8 | 72957 | 72957 | 8.17 | 3.72 | Z0 -0.5309 | 9.44e-06 | 1.56e-05 (1.56e-05) |
| MS1 t0 | P1-graded | 16 | 287462 | 287462 | 49.41 | 24.24 | Z0 -0.1402 | 1.78e-06 | 3.91e-06 (3.91e-06) |
| MS1 t0 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS1 t0 | P2-default | 4 | 4008 | 15649 | 0.58 | 1.26 | Z0 -0.2502 | 1.95e-05 | — |
| MS1 t0 | P2-default | 2 | 4622 | 18103 | 0.69 | 1.61 | Z0 -0.1267 | 9.74e-06 | — |
| MS1 t0 | P2-default | 1 | 5397 | 21200 | 0.84 | 1.89 | Z0 -0.0631 | 4.87e-06 | — |
| MS2 t0 | P2-graded | 4 | 4404 | 17240 | 0.93 | 1.52 | Z0 -0.0159 | 1.67e-06 | 3.91e-06 (3.91e-06) |
| MS2 t0 | P2-graded | 8 | 14374 | 56986 | 3.17 | 5.89 | Z0 -0.0013 | 1.52e-07 | 3.58e-07 (2.44e-07) |
| MS2 t0 | P2-graded | 16 | 54973 | 219062 | 13.11 | 37.34 | Z0 -0.0012 | 1.52e-07 | 3.58e-07 (1.53e-08) |
| MS2 t0 | P2-graded | 32 | 216981 | 866317 | 60.18 | 281.51 | Z0 -0.0012 | 1.52e-07 | 3.58e-07 (9.54e-10) |
| MS2 t0 | P1-graded | 4 | 18567 | 18567 | 1.47 | 0.75 | Z0 -1.0745 | 3.13e-05 | 6.25e-05 (6.25e-05) |
| MS2 t0 | P1-graded | 8 | 73567 | 73567 | 8.50 | 3.83 | Z0 -0.3406 | 9.42e-06 | 1.56e-05 (1.56e-05) |
| MS2 t0 | P1-graded | 16 | 291067 | 291067 | 61.09 | 23.91 | Z0 -0.0868 | 1.95e-06 | 3.91e-06 (3.91e-06) |
| MS2 t0 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| MS2 t0 | P2-default | 4 | 3809 | 14852 | 0.47 | 1.31 | Z0 -0.1607 | 1.94e-05 | — |
| MS2 t0 | P2-default | 2 | 4609 | 18047 | 0.75 | 1.42 | Z0 -0.0803 | 9.7e-06 | — |
| MS2 t0 | P2-default | 1 | 5854 | 23026 | 0.73 | 2.02 | Z0 -0.0400 | 4.85e-06 | — |
| CMS1/1 t0 | P2-graded | 4 | 5645 | 22196 | 1.53 | 2.04 | Zdiff -0.0355; Zcommon -0.0229 | 1.67e-06 | 3.91e-06 (3.91e-06) |
| CMS1/1 t0 | P2-graded | 8 | 17608 | 69909 | 5.69 | 8.74 | Zdiff -0.0034; Zcommon -0.0022 | 1.68e-07 | 3.58e-07 (2.44e-07) |
| CMS1/1 t0 | P2-graded | 16 | 65431 | 260876 | 26.87 | 50.06 | Zdiff -0.0032; Zcommon -0.0020 | 1.74e-07 | 3.58e-07 (1.53e-08) |
| CMS1/1 t0 | P2-graded | 32 | 257415 | 1028021 | 131.80 | 373.42 | Zdiff -0.0032; Zcommon -0.0020 | 1.62e-07 | 3.58e-07 (9.54e-10) |
| CMS1/1 t0 | P1-graded | 4 | 19211 | 19211 | 2.66 | 1.19 | Zdiff -2.0313; Zcommon -1.3218 | 2.66e-05 | 6.25e-05 (6.25e-05) |
| CMS1/1 t0 | P1-graded | 8 | 75196 | 75196 | 13.86 | 4.71 | Zdiff -0.6566; Zcommon -0.4260 | 6.51e-06 | 1.56e-05 (1.56e-05) |
| CMS1/1 t0 | P1-graded | 16 | 296396 | 296396 | 82.95 | 25.54 | Zdiff -0.1796; Zcommon -0.1149 | 1.63e-06 | 3.91e-06 (3.91e-06) |
| CMS1/1 t0 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| CMS1/1 t0 | P2-default | 4 | 5077 | 19910 | 0.93 | 2.59 | Zdiff -0.3747; Zcommon -0.2289 | 1.93e-05 | — |
| CMS1/1 t0 | P2-default | 2 | 6243 | 24572 | 1.19 | 2.57 | Zdiff -0.1909; Zcommon -0.1155 | 9.67e-06 | — |
| CMS1/1 t0 | P2-default | 1 | 7780 | 30718 | 1.71 | 3.04 | Zdiff -0.0913; Zcommon -0.0564 | 4.84e-06 | — |
| GCPW t0 | P2-graded | 4 | 16091 | 63846 | 7.51 | 7.45 | Z0 -0.0238 | 4.03e-07 | 9.77e-07 (9.77e-07) |
| GCPW t0 | P2-graded | 8 | 46102 | 183649 | 19.68 | 25.14 | Z0 -0.0094 | 1.82e-07 | 3.58e-07 (6.1e-08) |
| GCPW t0 | P2-graded | 16 | 164255 | 655635 | 81.12 | 160.17 | Z0 -0.0093 | 1.53e-07 | 3.58e-07 (3.81e-09) |
| GCPW t0 | P2-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t0 | P1-graded | 4 | 82347 | 82347 | 18.05 | 4.21 | Z0 -1.4616 | 6.62e-06 | 1.56e-05 (1.56e-05) |
| GCPW t0 | P1-graded | 8 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t0 | P1-graded | 16 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t0 | P1-graded | 32 | failed: MeshSizeLimitError: more than 300000 points; check sizes / min_angle |||||||
| GCPW t0 | P2-default | 4 | 16795 | 66718 | 5.47 | 6.83 | Z0 -0.2797 | 4.75e-06 | — |
| GCPW t0 | P2-default | 2 | 25220 | 100415 | 7.97 | 11.12 | Z0 -0.1434 | 2.44e-06 | — |
| GCPW t0 | P2-default | 1 | 41519 | 165612 | 13.23 | 19.52 | Z0 -0.0652 | 1.19e-06 | — |
