# Pre-registration: P2 with corner-graded meshes on reference line sections

Registered on 2026-11-29, before any candidate below was run. The criteria,
candidates and sections are fixed here. Any departure during the study is recorded
in the results page (`p2_graded_sections.md`) and never applied silently.

## Question

Does quadratic P2 on a corner-graded mesh pass the accuracy and cost criteria that
every grade and corner-size candidate of an independent study failed for SIPI's
default line-section mesh (P1, `grade = 0.15`)? That study found:

- default Z0 errors of −0.067 to −0.239 % (finite thickness) and −0.106 to
  −0.530 % (zero thickness);
- the only candidate that met 0.10 % (corner edge/4 with grade 0.10: −0.023 to
  −0.080 %) exceeded the cost limits.

## Sections

The 25 sections of `benchmarks/_reference_sections.py`: geometry from
`sipi.templates`, with the reference impedances and default errors of the
independent study (an independent P2 FEM on refined meshes, `|L2 − L1| ≤ 5e-6`; GCPW
t = 35 µm at L1, `|L1 − L0|` 7.0e-5; Cohn's exact form for the zero-thickness
striplines).

| family | finite thickness (mm) | zero thickness |
|---|---|---|
| stripline, b = 1, eps_r 4, box 12 b | w 0.5 with t 0.0175, 0.035, 0.07; w 0.25 and 2 with t 0.035 | w 0.25, 0.5, 1, 2 |
| coupled stripline, eps_r 3.5 | (w, s) = (0.4, 0.3), t 0.035 | (0.4, 0.3), (0.2, 0.1), (1, 0.2) |
| microstrip, h = 1, eps_r 4.3, box 320 h, air 160 h | w 1 with t 0.0175, 0.035, 0.07; w 0.5 and 2 with t 0.035 | w 0.5, 1, 2 |
| coupled microstrip, same box | w 1, s 1, t 0.035 | w 1, s 1 |
| grounded coplanar, same box | w 0.5, gap 0.25, ground width 4, t 0.035 | same |

The grounded coplanar substrate is taken as `eps_r 4.3`, the microstrip substrate;
the request does not state it. The quantities are Z0 for one signal, and the
differential `2 Z_odd` and common `Z_even / 2` impedances for a pair.

**Section check, before any candidate.** The default mesh (`CrossSection.mesh()`,
P1, `grade 0.15`) must reproduce the study's default error of every quantity
within 0.005 percentage points, and its node count where the study gives one. A
section that does not is excluded from the verdict and reported.

## Baseline

`CrossSection.mesh()` with its defaults, solved through
`CrossSection.mesh().line_parameters()` (sipi's own P1 capacitance), on this
checkout and this machine. Its nodes and its time (mesh generation plus the
solve, best of two runs) are the denominators of the cost ratios. The independent
study measured with SIPI 8f08849 on engine 96aad05f. Here the in-repository `sipi`
package is used on a later engine. The section check above verifies that this
baseline matches the study's.

## Candidates

Every candidate keeps the default mesh's domain, regions, conductor node sets and
`min_angle`. The mesh's size function is replaced inside `CrossSection.mesh()`,
with no library change. The candidates are solved with
`galerkin.capacitance_matrix` (`element_order` 1 or 2). Z0, Zdiff and Zcommon come
from sipi's `LineParameters`, from the same C and C0.

With `f` the section's smallest feature (layer thickness, trace width or gap,
sipi's rule before its `/ 100`) and `F` the default far size (`max(width, height)
/ 24`), the candidate size function is

```text
size(x) = min(F, h + 0.15 d_trace(x), corner(x))
corner  = shapes.corner_graded(F, corners, length = f (F/h)^(1/mu_min), alpha, order, domain)
```

`corner` equals `h` at distance `f` from a corner and falls algebraically toward it
as `(d/f)^mu`, with `mu = 1 − alpha/order`. Away from the traces the size grows
with the default `grade` 0.15. The floor is the helper's: where the size equals the
distance, and at least 1e-6 of the extent.

- **Corners and alpha.** Every trace corner (`Trace.corners()`, signal and
  coplanar grounds alike) is a corner.
  - A zero-thickness end has `alpha = 1/2`.
  - A corner of a finite-thickness trace in a homogeneous dielectric (stripline) has
    `alpha = 2/3` (a 90° metal corner).
  - A finite-thickness corner on a dielectric interface (the bottom corners of a
    surface trace) has `alpha = 1/2`. This is a conservative choice: its exact
    exponent depends on `eps_r` and lies between those values.
  - Layer-interface corners against the box walls are not graded (no singularity
    there).
- **Levels.** `h = f/4, f/8, f/16, f/32`.

| candidate | order | sizing |
|---|---|---|
| P2-graded | 2 | the size function above, `order = 2` in `mu` |
| P1-graded | 1 | the same with `order = 1` |
| P2-default | 2 | the default size function, with `edge_size` × 4, × 2 and × 1 (the default) |

## Criteria

These are the independent study's criteria. Each setting (candidate and level) is
judged over the sections that pass the section check.

1. Every finite-thickness section and quantity: `|error| ≤ 0.10 %`.
2. No quantity, zero thickness included, worse than the default by more than 0.02
   percentage points: `|error| ≤ |default error| + 0.02`.
3. Cost against the default, over the reference sections:
   - unknowns ratio, median ≤ 1.6 and maximum ≤ 2.0;
   - time ratio (mesh generation plus solve), median ≤ 1.5 and maximum ≤ 2.0.

   Unknowns are nodes for P1, and nodes plus edges for P2: the size of the system
   solved, stricter than nodes. Node ratios are reported as well. The study measured
   cost over 72 templates; here it is measured over these sections, a difference the
   results state.
4. No section that meshes and solves with the default fails (an error or a missing
   value).

The answer is the cheapest passing setting with its cost ratios, or none. These
are reported apart from the verdict:

- the share of mesh-generation time, with the same-mesh speed-up commit `2216eb1`
  used read-only through `PYTHONPATH`;
- the sections where the 1e-6-of-extent floor binds, as in thin 17.5 µm and
  35 µm traces;
- every failure.

Tolerances, levels and criteria are not changed after this registration.
