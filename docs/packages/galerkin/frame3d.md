# 3D frames: beams and truss bars

**English** | [한국어](../../locales/ko/pages/packages/galerkin/frame3d.md)

`galerkin.frame3d` solves frames of straight two-node members in space: Timoshenko beams and truss bars. It covers
linear statics (`solve_frame_3d`), natural frequencies (`solve_frame_modes_3d`) and linear buckling
(`solve_frame_buckling_3d`). Each member uses one of five cross-sections, and can have end releases (hinges), line loads
and temperature changes.

```python
import numpy as np
from galerkin.frame3d import Member, i_section, solve_frame_3d

nodes = np.array([[0, 0, 0], [0, 4, 0], [6, 4, 0], [6, 0, 0]], float)      # m; a portal in the x-y plane
sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
steel = dict(section=sec, youngs_modulus=210e9, shear_modulus=81e9, mass_density=7850.0)
members = [Member(0, 1, orientation=(-1, 0, 0), **steel), Member(1, 2, orientation=(0, 1, 0), **steel),
           Member(2, 3, orientation=(1, 0, 0), **steel)]
held = {0: "clamped", 3: "clamped", 1: ("uz", "rx", "ry"), 2: ("uz", "rx", "ry")}
r = solve_frame_3d(nodes, members, held=held, force={1: (2e4, 0, 0)}, line_force_density={1: (0, -5e3, 0)})
r.displacement[1]            # m, global axes
r.bending_moment[1][:, 1]    # Mz along the beam, N m, at 11 stations
r.reaction_force[0], r.reaction_moment[0]
```

## Model

- **Unknowns.** Each node has (ux, uy, uz, rx, ry, rz) in global axes, in m and rad. A node that only truss bars
  meet has no rotations. Rotations of a node that every member meeting it releases are dropped as unknowns; a
  moment applied there is refused.
- **Local axes.** x̂ runs from a member's `start` node to its `end` node. ŷ is the part of the member's
  `orientation` vector orthogonal to x̂, and ẑ = x̂ × ŷ. A beam needs `orientation`; a truss bar ignores it.
- **Beam.** A two-node 3D Timoshenko element whose functions are the exact homogeneous solution of the Timoshenko
  equations: cubic deflection and quadratic section rotation, coupled through Φ = 12 E I/(κ G A L²) in each
  bending plane (Przemieniecki 1968, §5.6; Friedman and Kosmatka 1993). Bending in the x–y plane uses Iz and κy;
  bending in the x–z plane uses Iy and κz. Axial stretching (EA) and Saint-Venant torsion (GJ) are linear.
  - The stiffness is exact. Nodal values are therefore exact for nodal loads and, with the consistent loads of the
    same functions, for uniform member loads.
  - The element does not lock in shear: as Φ → 0 it becomes the Euler–Bernoulli Hermite element.
- **Truss bar** (`kind="truss"`). Axial stiffness only, pin-jointed. It takes no releases, no transverse line force
  and no temperature gradient.
- **End releases.** `released=(("rz", "end"), ...)` frees a local component (`ux`, `rx`, `ry` or `rz`) at the
  member's `"start"` or `"end"` from its node. The released end gets its own unknown, so stiffness, mass and
  geometric stiffness stay consistent; nothing is condensed. A member released in `rx` (or `ux`) at both ends is
  refused as a mechanism.
- **Mass.** Consistent mass of the same functions: translational ρA, rotary ρIy and ρIz, and torsional
  ρ(Iy + Iz), the polar moment of area, not J. A truss bar has linear translational mass.
- **Buckling.**
  - The static solve of the given loads sets each member's section forces: N, Vy, Vz, T, My, Mz.
  - The problem is (K + λ K_G) φ = 0. The axial force gives ∫ N (v'ᵀv' + w'ᵀw') dx + ∫ N (Ip/A) θx'ᵀθx' dx; the second
    term is pure torsional buckling of a doubly symmetric column, P = G J A/Ip.
  - **Lateral–torsional buckling.** The other section forces give the second-order part of their work on a geometrically
    exact beam: −½ M·(θ × θ') + Vy (θx w' + ½ θx θy) + Vz (−θx v' + ½ θx θz), θ the rotation vector. A beam bent about its
    strong axis, a frame loaded in its plane and a twisted shaft therefore buckle sideways, also without compression.
    Up to version 0.0.2 these terms were left out and the load factors of such frames were too high, or no buckling was found.
  - **Corners and moment loads.** Members that meet at a node share its rotation vector, so moments are in equilibrium at a
    corner without a correction. A nodal `moment` is *semitangential*: its work is M·θ. A moment with a fixed axis, or one
    that follows the section, has another critical value: a shaft on simple supports buckles at 4.911 E I/L here,
    and at 2π E I/L under Greenhill's torque.
  - **Releases.** The axis of a hinge turns with its node, and so does the rail of a sliding end (`ux`). The moment and the
    force that pass a released end about and along the other axes therefore enter K_G as ½ M·(θ × Φ) and s F·(θ × x̂), with Φ
    the turn of the hinge and s the slide. Two rotations released at one end act as one rotation vector, a
    constant-velocity joint. Under a torque a Cardan joint has another critical load. With `ux` and a
    rotation released at one end, the rail follows the node, not the member; the other choice changes the factor by about 1 %.
  - That torsional factor is **repeated**: under a uniform axial force every torsional shape of a member has the
    same λ, one per free twist unknown. On a section whose torsional load is the lower one (thin-walled open
    sections), the first modes can then all be torsional and hide the bending load. To get the bending load,
    either ask for more modes than the members have free twist unknowns and read `torsion_energy_fraction`
    (≈ 1 torsional, ≈ 0 bending), or pass `torsional_buckling=False`, which leaves the torsional term out.
  - **Left out:**
    - warping stiffness: torsional and lateral–torsional buckling of open sections such as I-sections is
      underestimated, and so is that of a beam whose clamp keeps the section from warping. This alone makes the load found
      lower: by 4.0 % for a narrow cantilever with L/h = 10 and h/b = 5 (M-S1), more for a shorter beam or an open section. It is
      on the safe side only for loads on the axis and sections with two axes of symmetry;
    - a shear centre off the centroid, and the extra terms of sections with one axis of symmetry or none (channels, tees,
      angles): **the true load can be lower**;
    - the height of a load: every load acts on the member's axis. **A load on the top flange buckles the beam earlier**: for a
      mid-span force on an IPE300 of 6 to 12 m the factor is 12 to 15 % too high. To model such a load, put it on the free end
      of a short, stiff member from the axis to the flange (M-T1);
    - the deflection before buckling, P-Δ and large rotation. **A flat arch or shallow frame snaps through at a lower load** than
      its factor says. A strip bent about its weak axis, or a round bar, also gets a finite factor although it does not
      buckle sideways: its moment is of the order of π E I/L, which turns the ends by radians. Read it as large deflection.

## Cross-sections

Each constructor returns a `Section`: A, (Iy, Iz) about ŷ and ẑ, J, (κy, κz) for shear along ŷ and ẑ, and section
points for stresses. The table states which values are exact.

| constructor | geometry | exact | approximate |
|---|---|---|---|
| `rectangle_section(width=b, height=h, poisson_ratio=ν)` | b along ŷ, h along ẑ | A, Iy = b h³/12, Iz = h b³/12; J by the Saint-Venant series (Timoshenko and Goodier 1970, §109), summed until a term < 1e-16 of the sum | κ = 10(1 + ν)/(12 + 11ν), Cowper (1966) |
| `circle_section(radius=r, poisson_ratio=ν)` | solid | A, I = π r⁴/4, J = π r⁴/2 | κ = 6(1 + ν)/(7 + 6ν), Cowper |
| `tube_section(tube_outer_radius=ro, tube_inner_radius=ri, poisson_ratio=ν)` | circular tube | A, I, J = π(ro⁴ − ri⁴)/2 | κ of Cowper's hollow circle, m = ri/ro |
| `i_section(height=h, flange_width=b, flange_thickness=tf, web_thickness=tw, poisson_ratio=ν)` | doubly symmetric, web along ẑ, no fillets | A, Iy, Iz of the three rectangles | J = (2 b tf³ + (h − 2tf) tw³)/3, thin-walled (Young and Budynas, *Roark's* 7th ed., Table 10.7); κz Cowper's thin-walled I, κy 5/6 of the flange area over A |
| `general_section(cross_section_area=, second_moment_of_area=(Iy, Iz), torsion_constant=, shear_correction_factor=(κy, κz), section_points=None)` | any, in principal centroidal axes | as given | — |

Not taken: sections whose axes are not principal (Iyz ≠ 0), and sections whose shear centre is off the centroid.

## Inputs and outputs

| keyword | meaning |
|---|---|
| `nodes` | (N, 3) m |
| `members` | `Member(start, end, section=, youngs_modulus=, shear_modulus=, mass_density=, linear_expansion_coefficient=, orientation=, released=(), kind="beam")` |
| `held` | {node: `"clamped"` \| `"pinned"` (translations) \| component names}, held at zero |
| `prescribed` | {node: {component: value}} m or rad |
| `force`, `moment` | {node: (3,)} N and N m in global axes |
| `line_force_density` | {member: (3,)} N/m, uniform along the member, or (2, 3), its start and end values of a linear load; in `line_force_axes` `"global"` (default) or `"local"` |
| `line_loads` | {member: [(a, b, q_a, q_b), ...]}: a load linear from q_a (3,) at a to q_b at b, 0 ≤ a < b ≤ L, m and N/m |
| `point_forces`, `point_moments` | {member: [(a, F or C (3,)), ...]} at 0 < a < L, m, N and N m (a load at an end goes on the node) |
| `member_load_axes` | the axes of `line_loads`, `point_forces` and `point_moments`: `"global"` (default) or `"local"` |
| `springs` | {node: {component: k}}: elastic supports in global axes, N/m for `ux`, `uy`, `uz` and N m per radian for `rx`, `ry`, `rz`; refused on a held or prescribed component |
| `temperature_change` | {member: ΔT} K, uniform |
| `temperature_gradient` | {member: (∂T/∂y, ∂T/∂z)} K/m across the section, in local axes. The hotter side expands, so the member bends away from it: thermal curvatures κz = −α ∂T/∂y and κy = +α ∂T/∂z |
| `stations` | points along each member where section forces are reported (default 11) |

**Loads inside members** add up: point loads at one position, and overlapping segments. Their load vectors come from
the element's own shape functions, so the nodal values stay exact, and the section forces, the station fields and
`largest_normal_stress` follow them piece by piece: N, V and T jump at point forces, M at point moments, and between
load points M is at most a cubic (its interior extremes are found). A station exactly at a point load reports the
section forces **after** the load (towards the member's end). Buckling integrates the geometric stiffness piece by
piece between load points. `springs` enter statics, modes and buckling; a frame held by springs alone is solved.
| `mode_count` | modes or buckling factors wanted |
| `torsional_buckling` | buckling only: include the axial-force torsion term (default `True`); `False` gives bending factors only |

**`FrameResult` holds:**
- `displacement`, `rotation` (N, 3) and `frame` (M, 3, 3), the rows x̂, ŷ, ẑ of each member;
- `position` (M, S), the distance from the start node;
- section forces on the face whose outward normal is +x̂, in local axes: `normal_force` (M, S) (tension positive),
  `shear_force` (M, S, 2) (Vy, Vz), `torsional_moment` (M, S) and `bending_moment` (M, S, 2) (My, Mz). Moments are
  right-handed about x̂, ŷ and ẑ;
- `reaction_force` and `reaction_moment` (N, 3) at held and prescribed components;
- `spring_force` and `spring_moment` (N, 3), −k u of the springs (`strain_energy` includes their k u²/2);
- `applied_force` and `applied_moment`, the nodal loads given;
- `strain_energy`, ∫ (N²/EA + V²/κGA + T²/GJ + M²/EI)/2;
- `normal_stress(member, section_points=None)`, which returns σ = N/A − Mz y/Iz + My z/Iy at each station and
  section point;
- `largest_normal_stress(member, section_points=None)`, which returns (σ, x, point index) of the largest |σ| along the
  member. Under uniform member loads σ at a section point is a quadratic in x, so it is evaluated at both ends and at
  the vertex: the result is exact, not the largest at the stations;
- `station_displacement` and `station_rotation` (M, S, 3) in global axes: the element's exact displacement and
  rotation at the stations, integrated from the member's end values (a released end's own unknowns) and its section
  forces: u' = N/EA + αΔT, φ' = T/GJ, θ' = M/EI plus the thermal curvature, w' = θ + V/κGA. Nodal displacements
  alone miss the deflection inside a member: a simply supported beam of one member under a uniform load has zero
  nodal deflection, and its midspan station gives 5wL⁴/384EI + wL²/8κGA. A truss bar has no rotation field
  (zeros) and a linear transverse displacement.

`member_axes(nodes, members)` returns the (M, 3, 3) axes the solves use, as `FrameResult.frame` reports them,
without solving; a load q_local in local axes is `R.T @ q_local` in global axes.

Section forces come from each member's end forces and the exact statics of its line load, so they are exact within
the member. Shear stresses are not reported.

**`FrameModesResult` holds:**
- `frequency` (Hz);
- `mode_displacement` and `mode_rotation` (1/m), scaled to a largest translation of +1 (a largest rotation of +1
  for a mode without translation);
- `modal_mass` (kg) = φᵀMφ of that shape;
- `torsion_energy_fraction`, the share of the mode's elastic energy in torsion.

**`FrameBucklingResult` holds:** `load_factor`, `buckling_displacement` and `buckling_rotation` on the same scale,
`torsion_energy_fraction`, and `prestress` (the static `FrameResult`).

**Refused, each by name (`ValueError`):**
- zero-length members;
- an orientation parallel to the member, or a missing one on a beam;
- non-positive or non-finite properties;
- ν outside (−1, 0.5);
- I or tube dimensions that do not fit;
- unknown components or releases, and release mechanisms;
- a transverse load or a temperature gradient on a truss bar;
- node indices out of range, and nodes that no member uses;
- a frame that is a mechanism or not supported enough (the free motions are named). The test does not depend on
  the unit of length: the free stiffness is Jacobi-scaled (D^-1/2 K D^-1/2, unit diagonal) before it is
  factored, and a scaled pivot at or below 1e-12 marks a mechanism. The static, modal and buckling solves use
  the scaled matrices too, and a static solve is refined with a compensated (twice working precision) residual. The same frame
  at lengths from 1e-5 m to 1e3 m gives the same dimensionless results to 1e-9
  (`tests/galerkin/test_frame3d_scale.py`). Good cantilevers of 3000 members keep scaled pivots above 1e-8;
  their rounding error is near the chain's n^4 condition number (up to 3e-6 of the tip deflection at 600 members);
- a component that is both held and prescribed;
- `mode_count` < 1 or above the free unknowns;
- `stations` < 2;
- buckling without any compressed member;
- buckling whose lowest factor lies above s, the load at which the stress of the frame reaches Young's modulus: "no positive load factor up to s,
  … linear buckling has no meaning beyond it, and a larger factor of the discrete equations is not returned". The bending terms often give such a factor to a frame that is pulled, and it follows the subdivision of the members.
  The stress is the largest at the section points, with T/√(J A) for the torque, over each member's own modulus; s is taken at the level above
  which a tenth of its integral over the volume lies, as for [3D solids](buckling3d.md). The frames tested here buckle at 0.14 of s or less.
  Factors above the first are returned as they are.

Text values and JAX or PyTorch values raise `TypeError`.

## Validation

Registered before implementation, in the beams/frames pre-registration and its amendment 1. Linux x86_64,
Python 3.12.3, one thread; the same results under OpenBLAS Haswell and SkylakeX.

| check | case | result |
|---|---|---|
| S1 | cantilever, tip force, L/h = 3 (Φ = 0.34), both planes, 1 and 7 elements, against PL³/(3EI) + PL/(κGA) | ≤ 5e-14 (gate 1e-12) |
| S2 | simple span, uniform load, 2 and 6 elements: midspan deflection, M and V at 11 stations per member | ≤ 1e-12 |
| S3 | axial, torsion (circle, tube, rectangle, I), uniform ΔT free and clamped, signed thermal-gradient tip values | ≤ 1e-12 |
| S4 | three-hinged portal (bases pinned, crown released): reactions and the moments along every member against statics | ≤ 1e-12 |
| S5 | space frame, 8 nodes and 10 members (oblique members, releases, a truss bar, line loads, ΔT), against a dense matrix solution written in the test from textbook element matrices | 2.9e-14 (gate 1e-10) |
| S6 | that frame under 3 random rotations: displacements rotate; section forces and frequencies unchanged | 1.4e-13 (gate 1e-11) |
| S7 | force and moment balance of reactions, nodal and member loads | moment 1.0e-9 N m in loads of 3e4 N over 5 m |
| S8 | determinate 6-bar space truss against the method of joints | ≤ 1e-12 |
| S9 | cantilever, L/h = 1000, against Euler–Bernoulli | **registered, not met**: 1.9e-7 (gate 1e-9). The difference is exactly the shear term E/(4κG)(h/L)², which a correct Timoshenko element keeps. Against the Timoshenko closed form: 4e-16 and 5e-13 with 1 and 10 elements (post hoc) |
| E1 | the faster assembly (one COO build, shared element matrices, a symmetric ordering of the sparse factorization) against the earlier engine on nine frames, per family | ≤ 1e-12 on eight of them; the 9 × 9 × 6 space grid's mode shapes **registered, not met**: 2.6e-12 (gate 1e-12), its frequencies 1.1e-13. The stiffness matrices differ by 1.3e-16 and the eigenvectors of close modes amplify that (post hoc: the earlier engine moved by 1.8e-13 with its members reordered). Measured once, when the change was made, against the engine of commit 4e0991443. Next: the comparison is not repeated; `tests/galerkin/test_frame3d_assembly_speed.py` checks every assembled matrix against a member-by-member sum (1e-14) and a sparse grid's nodal equilibrium |
| E2 | time of a 16 × 16-bay, 10-storey space grid of 8,330 members with line loads on its beams, one thread (before the faster assembly: static 30.2 s, six modes 31.9 s) | static **registered, not met**: median 5.1 s over eight runs, 4.1 to 6.0 s (gate 5 s); six modes median 9.1 s, 8.1 to 10.9 s (gate 10 s). The sparse factorization is about half of the static time. Next: the factorization is revisited after the study of a compiled direct solver |
| F1, F2 | Timoshenko frequencies, L/h = 5, pinned–pinned (exact quadratic) and clamped–free (Huang's equation): order between 64 and 128 elements, and the Richardson value | order 2.001–2.002; Richardson ≤ 4.9e-8 (gate 1e-5) |
| F3 | axial and torsional modes of a clamped–free bar against the discrete dispersion (ω h/c)² = 6(1 − cos kh)/(2 + cos kh) at 32 elements, and their order | ≤ 1e-10; order in [1.9, 2.1] |
| B1 | Euler buckling, L/h = 5000, 64 elements, four end conditions | ≤ 2.7e-7 (gate 1e-6) |
| B2 | Engesser buckling (refsol), L/h = 5, order and Richardson between 64 and 128 elements | order 2.000; Richardson ≤ 1.0e-8 (gate 1e-5) |
| B3 | pure torsional buckling of a thin-flanged I column, P = G J A/Ip, 4 and 32 elements; a tube whose flexural mode comes first | ≤ 1e-10; torsion_energy_fraction ≥ 0.999 and ≤ 1e-3 |
| B3, post hoc | that I column, 16 elements: the first 15 factors are the repeated torsional one; the lowest bending load is mode 16 with the term and mode 1 with `torsional_buckling=False` | equal to 1e-10; torsion_energy_fraction ≤ 1e-3; within 1.5e-3 of Engesser (strong axis) |
| M-L1, M-L2 | narrow beam: equal end moments on simple supports, π √(E I G J)/L; cantilever with a tip force, 4.0126 √(E I G J)/L²; 8 to 64 elements | order 1.995 to 2.003; Richardson ≤ 1.5e-7 (gate 1e-4) |
| M-L3 | simple supports, force at mid-span on the axis, 16.94 √(E I G J)/L² | 2.3e-4, the digits of 16.94 (gate 1e-3) |
| M-L4 | axial force and end moments together, (1 − P/Pz)(1 − P/Pt) = (M/M₀)², P/Pz = 0.3, 0.6, −0.5 | ≤ 1.7e-8 (gate 1e-3) |
| M-L5 | right-angle frame under end moments of either sign (Argyris et al.), 622.2 N mm | 1.9e-7 (gate 5e-3); the two signs agree to 5e-11 |
| M-L6 | L-shaped strip of Code_Aster SSLL105, published 1.088 and 0.680 N | 1.084 and 0.6787 N (gate 2 %) |
| M-L7 | round shaft under a semitangential torque, 4.91129 E I/L from the differential equation | 3.0e-6 (gate 1e-3) |
| M-C1 | pure compression: the new terms are not formed, so load factors keep every bit | equal |
| M-C2 | the terms against second differences of the energy with exact rotations, 20 random elements | ≤ 1e-6 |
| M-C3, M-C4 | the frame turned, members reversed, loads times 1e∓6; a load inside a member against one on a node | ≤ 1e-9 |
| M-H1 | one hinge (`rz`, `rx`) in a straight strip (three cases) and in a portal (two), against an independent geometrically exact beam | ≤ 6.2e-5 (gate 1e-3); without the term 79 to 105 % too high in the strips |
| M-H2 | the same with a soft member 1 mm long in place of the hinge | ≤ 9.6e-4 (gate 2e-3) |
| M-H3 | a sliding end (`ux`) in three angle frames, against the independent beam with a member soft along its axis | ≤ 7.2e-4 (gate 2e-3); without the term 1.67 to 4 times too high |
| M-H4 | 20 random frames with one to three released axes: members reversed, nodes renumbered, the frame turned, the hinge on the other member | ≤ 4.2e-11 (gate 1e-8) |
| M-H5 | the release term against second differences of the work with exact rotations | 5.0e-12 (gate 1e-6) |
| M-T1 | IPE300 of 6 and 12 m, mid-span force on the top flange by a stiff short member, against a Ritz solution without warping | 1.4e-3 (gate 1e-2) |
| M-S1 | cantilever L/h = 10, h/b = 5, against [`buckling3d`](buckling3d.md) (P2, extrapolated) | 2 %: **4.0 %: registered, not met** |
| M-S1, post hoc | the same solid, its clamped end free to warp (3 × 9 × 36 cells) | 0.26 % |
| M-I1 | injected faults seen by M-L1, M-L2 or M-L5 at 10 times their gates | shear terms left out and rotations per member: seen; **sign of the moments: registered, not met** (these cases do not depend on it; M-L3 is off by 0.9 and M-L6 by 33 %) |
| C1 | rectangle J against Timoshenko and Goodier's β (b/h = 1, 2, 4, 10); circle and tube | printed digits; ≤ 1e-14 |
| X1 | slender cantilever (L/h = 20) against `galerkin.elasticity3d` P2 solids (40 × 2 × 2 and 80 × 4 × 4) | beam 0.40 % above the finer solid (gate 1 %); solid change 0.15 % |
| T1 | the S5 frame without its truss bar and temperature, against stored PyNite 3.3.0 values (Euler–Bernoulli members; κ = 1e9 here) | displacements, rotations and member end forces ≤ 1e-8 |
| X | three frames with point forces and moments, partial linear loads (global and local axes) and support springs, against stored PyNite 3.3.0 values (`tests/galerkin/test_crosscheck_pynite_frame3d_loads.py`) | displacements, rotations and member end forces ≤ 1e-9 |

**Lateral–torsional buckling, notes on M-S1 and M-I1** (`tests/galerkin/test_frame3d_moment_buckling.py`). M-S1: the clamp of the solid keeps its end
section from warping, which the beam leaves free. The beam's load is the lower one. There is no plan to add warping stiffness. M-I1: these
three cases are the same for either sign of the moments, so they were the wrong ones to register; no change is planned.

**Loads inside members and springs** (`tests/galerkin/test_frame3d_loads.py`), one member unless noted:
- point forces on cantilevers and simply supported beams, at the load and along the member, against
  P a²(3L − a)/6EI + P a/κGA and P a²b²/3EIL + P a b/κGA L (≤ 1e-10), and the largest stress (P a b/L) c/I with no
  station at a (≤ 1e-12); point moments, axial and torsional point loads, and a station on a point load;
- a triangular load's largest moment w₀L²/9√3 at L/√3 (≤ 1e-12), triangular cantilever loads, a partial load,
  coincident and overlapping loads, and a member split at its loads with and without a hinge (≤ 1e-10);
- a rotational root spring PL³/3EI + PL/κGA + PL²/k and a beam on two springs (≤ 1e-10); springs of zero bitwise
  equal to none; the held limit converging at order 1 (the error falls by 10 from 1e7 to 1e8 times the member's
  stiffness); a column on a rotational base spring and a beam on a spring end against their characteristic
  equations at 32 parts (≤ 1e-5); a frame on springs alone at lengths 1e-5 to 1e3 m (≤ 1e-9);
- a column with an axial point force at mid-height against the two-segment buckling determinant (≤ 1e-5);
- the equilibrium of a space frame with every kind of load and springs (≤ 1e-10).

**Frequency error per mesh** (relative error of the frequency, L/h = 5, rectangle 0.1 × 0.2 m bending about its weak
axis). The error falls as the square of the element length: a mode needs roughly 30 elements per half-wave for
1e-4.

| elements | pinned–pinned modes 1, 2, 3 | clamped–free modes 1, 2, 3 |
|---|---|---|
| 16 | 4.0e-5, 5.8e-4, 2.5e-3 | 5.2e-6, 1.8e-4, 1.2e-3 |
| 32 | 9.8e-6, 1.4e-4, 6.2e-4 | 1.3e-6, 4.5e-5, 3.1e-4 |
| 64 | 2.4e-6, 3.5e-5, 1.5e-4 | 3.2e-7, 1.1e-5, 7.6e-5 |
| 128 | 6.1e-7, 8.8e-6, 3.9e-5 | 7.9e-8, 2.8e-6, 1.9e-5 |

The buckling load of a stocky column (L/h = 5) also converges at order 2: clamped–clamped needs 128 elements for
4e-5.

Not covered:
- warping torsion and bimoments;
- unsymmetric and non-principal sections, and shear-centre offsets;
- tapered or curved members, and rigid end offsets;
- point masses and Winkler foundations; springs in skewed axes; tension-only or gap springs;
- nonlinear analysis and transient dynamics;
- shear stresses;
- Studio (the [frame documents](../simcase/frame3d.md) run without it).

macOS and Windows are checked by CI, not here.
