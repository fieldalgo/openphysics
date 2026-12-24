# 3D frames: beams and truss bars

**English** | [한국어](../../locales/ko/pages/packages/galerkin/frame3d.md)

`galerkin.frame3d` solves frames of straight two-node members in space: Timoshenko beams and truss bars. It covers
linear statics (`solve_frame_3d`), natural frequencies (`solve_frame_modes_3d`) and linear buckling
(`solve_frame_buckling_3d`). Each member uses one of five cross-sections, and can have end releases (hinges), line loads
and temperature changes. [Geometrically nonlinear statics](#geometrically-nonlinear-statics)
(`solve_frame_3d_nonlinear`) follows large displacements and rotations by load control or arc length.
[Plastic hinges](#plastic-hinges) (`solve_frame_plastic_3d`) give the first-order plastic collapse load.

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
  - Up to 3,000 free unknowns the factors come from a dense solve. Above that ARPACK searches for them, and the factors below
    the highest returned one are counted from a factorization, so copies that identical columns share are not left out.
    Among many equal factors a search can stall; wider ones follow. If these stall too, a `ValueError` says how many of
    the factors found are equal and what to change.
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
    - the deflection before buckling, P-Δ and large rotation, which `solve_frame_3d_nonlinear` covers (see
      [Geometrically nonlinear statics](#geometrically-nonlinear-statics)).
**A flat arch or shallow frame snaps through at a lower load** than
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
  Factors above the first are returned as they are;
- buckling of more than 3,000 free unknowns whose search stalls among equal factors.
- buckling without any compressed member;
- buckling whose lowest factor lies above s, the load at which the stress of the frame reaches Young's modulus: "no positive load factor up to s,
  … linear buckling has no meaning beyond it, and a larger factor of the discrete equations is not returned". The bending terms often give such a factor to a frame that is pulled, and it follows the subdivision of the members.
  The stress is the largest at the section points, with T/√(J A) for the torque, over each member's own modulus; s is taken at the level above
  which a tenth of its integral over the volume lies, as for [3D solids](buckling3d.md). The frames tested here buckle at 0.14 of s or less.

Text values and JAX or PyTorch values raise `TypeError`.

## Geometrically nonlinear statics

`solve_frame_3d_nonlinear` follows the static path of a frame under λ times its nodal loads, with large
displacements and large rotations and small strain. It uses load control or arc length, and it finds limit points
and bifurcations on the way.

```python
import numpy as np
from galerkin.frame3d import Member, general_section, solve_frame_3d_nonlinear

# Bathe and Bolourchi's 45° bend: an arc of radius 100 in the x-y plane, clamped, a dead tip force along z
n = 8
phi = np.linspace(0.0, np.pi / 4, n + 1)
nodes = np.c_[100 - 100 * np.cos(phi), 100 * np.sin(phi), np.zeros(n + 1)]
sec = general_section(cross_section_area=1.0, second_moment_of_area=(1 / 12, 1 / 12), torsion_constant=1 / 6,
                      shear_correction_factor=(5 / 6, 5 / 6))
members = [Member(i, i + 1, section=sec, youngs_modulus=1e7, shear_modulus=5e6, orientation=(0, 0, 1))
           for i in range(n)]
r = solve_frame_3d_nonlinear(nodes, members, held={0: "clamped"}, force={n: (0, 0, 1)},
                             load_factors=np.linspace(100, 600, 6))
nodes[n] + r.displacement[-1, n]     # tip position at P = 600: (15.74, 47.15, 53.44) with 8 elements
r.rotation[-1, n]                    # rad, the rotation vector continued along the path
```

```python
# arc length through limit points: Lee's frame (tests/galerkin/frame3d_nonlinear_cases.py builds it)
r = solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                             arc_length={"stop_load_factor": 2.0, "max_steps": 400})
[(p.kind, p.load_factor) for p in r.critical_points]     # [("limit", 1.8547), ("limit", -0.9397)]
```

### API

`solve_frame_3d_nonlinear(nodes, members, *, held=None, force=None, moment=None, control="load", load_factors=None,
arc_length=None, relative_tolerance=1e-10, iteration_limit=25, critical_points=True, confirm_returns=True, on_state=None)` returns a
`FrameNonlinearResult`.

| keyword | meaning |
|---|---|
| `nodes`, `members`, `held` | as for `solve_frame_3d`. Holding exactly one rotation component of a node is refused: under large rotation that is not a constraint on any rotation coordinate. None, two or all three are accepted |
| `force` | {node: (3,)} N, dead loads: fixed in global axes, scaled by λ |
| `moment` | {node: (3,)} N m about fixed global axes, in planar models only (see the limits) |
| `control` | `"load"` or `"arc_length"` |
| `load_factors` | load control: an increasing sequence of load factors > 0. Each is solved by Newton from the previous converged state |
| `arc_length` | arc length: {`"initial"`, `"minimum"`, `"maximum"`: the step Δs (m, scaled displacement); `"max_steps"` (100); `"desired_iterations"` (5); `"stop_load_factor"`; `"stop_displacement"`: (node, `"ux"` \| `"uy"` \| `"uz"`, m)} |
| `relative_tolerance`, `iteration_limit` | the convergence test below, and at most this many Newton iterations per state (25) |
| `critical_points` | evaluate the critical-point indicators at every converged state (default `True`); under arc length, place the critical points |
| `confirm_returns` | when the doubling-back test fires, run the path again with half the step to tell a closed loop from a doubling back (default `True`; below). `False` makes no rerun, and neither does a path that `on_state` ended; the warning says so |
| `on_state` | a callable, called as `on_state(index, load_factor)` after each converged state is kept (index 1, 2, ...; 0 is the undeformed state), in the calling thread, so that a caller can show progress. `None` goes on; a non-empty `str` ends the path there with `stop_reason` `"caller"`, every state so far kept. On the last state of a path (the last load factor, or the state on an arc-length stop condition) its return value is ignored. An exception it raises propagates. The path is the same with or without it |

**`FrameNonlinearResult`** holds S converged states. The first is the undeformed state, at λ = 0. No unconverged state is
ever returned.
- `control`, `load_factor` (S,);
- `displacement` (S, N, 3) m;
- `rotation` (S, N, 3) rad, the nodal rotation as a rotation vector continued along the path, so a node that turns
  twice about z reads (0, 0, 4π). The same rotations as unit quaternions (w, x, y, z) are in `rotation_quaternion`
  (S, N, 4);
- `frame` (S, M, 3, 3), each member's corotational axes (rows x̂, ŷ, ẑ);
- `end_forces` (S, M, 12), the forces and moments the nodes apply to each member, in those axes, start then end;
- `normal_force` (S, M), N = EA ε of the strain below;
- `reaction_force` and `reaction_moment` (S, N, 3);
- `iteration_count` (S,), `residual_history` (S arrays of the scaled residual norm at each iteration) and
  `rounding_floor` (S, 2), the floors of the force test (N) and of the increment test (m);
- `negative_eigenvalue_count` and `determinant_sign` (S,), the two critical-point indicators;
  `negative_eigenvalue_count_determined` (S,), True where the count is known (-1 and False where it is not: see
  Indicators below); `inertia_method` (S,), how each count was taken (`"dense"`, `"ldl-diag"`, `"lanczos"`, `""` when not
  computed); `near_singular` (S,), True where the symmetric tangent is singular to rounding above the dense limit
  (critical, no count); `indicator_disagreement` (S,), True where they changed differently since the previous state;
  `tangent_asymmetry` (S,) = ‖K − Kᵀ‖/‖K‖ of the scaled free tangent;
- `stop_reason`, why the path ended: `"load_factors"` (load control, every load factor solved),
  `"stop_load_factor"` or `"stop_displacement"` (arc length: the last state is on that target), `"max_steps"` (arc
  length: the step budget ran out first), `"caller"` (`on_state` ended the path) or `"error"` (the `path` of a
  `FrameNonlinearError`);
- `critical_points`, a tuple of `FrameCriticalPoint` (arc length only), and `warnings`, a tuple of messages. Each
  warning is also issued as a `RuntimeWarning`;
- `path_return`, when the doubling-back test fired: the record of the rerun with half the step (`state`, `earlier`,
  `rerun_came_back`, `rerun`, `rerun_state`, `rerun_earlier`, `rerun_states`, `seconds`, `factorizations`, `log`,
  `reason`); `None` otherwise.

**`FrameCriticalPoint`** holds:
- `kind`, `"limit"` or `"bifurcation"`;
- `load_factor`, `displacement` and `rotation`;
- `bracket_load_factor` (2,) and `bracket_width`, the final bracket;
- `after_step`, the converged state its step started from;
- `null_vector` and `left_null_vector` (N, 6);
- at the bracket's two ends: `smallest_eigenvalue`, `negative_eigenvalue_count` and `determinant_sign`;
- `load_projection` |ψᵀq|/(‖ψ‖‖q‖);
- `refined`.

A step that cannot be completed raises **`FrameNonlinearError`**. Its message says why, and its `path` holds the
`FrameNonlinearResult` of every state that converged before it.

### Formulation

- **Beam: corotational, after Crisfield (1990) and Battini and Pacoste (2002).**
  - **The frame.** Each beam carries a frame Rr = [r1 r2 r3]: r1 along the current chord, r3 = r1 × q/|r1 × q| with
    q the mean of the two nodal ŷ axes, and r2 = r3 × r1.
  - **Local quantities.** Relative to that frame they are the elongation l − L0 and the local end rotations
    θ̄ = log(Rrᵀ R R0), where R is the nodal rotation and R0 the member's reference axes. They are computed from the
    total nodal rotations, never accumulated, so the solution does not depend on the load path.
  - **The local element.** It is the linear Timoshenko element above on its reference length L0 (the same exact
    Φ interpolation, so it does not lock), with the axial strain

    ε = (l − L0)/L0 + (1/(2 L0)) ∫ (v'² + w'² + (Ip/A) θx'²) dx, N = EA ε.

    v', w' and θx' come from the element's shape functions of the local rotations. The integral is over L0, not
    the current chord. The local energy EA L0 ε²/2 + θ̄ᵀ K_b θ̄/2 therefore gives N, the end moments
    K_b θ̄ + N H θ̄ and the Hessian K_b + EA L0 g gᵀ + N H. Here H is `solve_frame_buckling_3d`'s K_G for N = 1 and
    g = ∂ε/∂(l, θ̄). The geometric stiffness is thus part of the energy, not a tangent-only term. At the undeformed
    state the tangent is the linear stiffness, and at small load it reproduces linear buckling.
- **Bar:** N = EA(l − L0)/L0, tangent (EA/L0) e eᵀ + (N/l)(I − e eᵀ).
- **Rotations.**
  - The nodal rotations are unit quaternions, updated multiplicatively, q ← exp(Δθ/2) q, from rotation increments in
    global axes (spins). There is no 2π singularity.
  - A Newton correction that turns a node by π or more is refused, and so is a local end rotation above π/2: refine
    the mesh.
- **The tangent** is the consistent derivative of the internal force along spins, with the variation of the
  corotational projector. It is not symmetric away from equilibrium. Newton uses all of it and factors it by LU:
  dense up to 3000 free unknowns, sparse (`scipy.sparse.linalg.splu`) above. The element tangents are assembled
  once into a fixed pattern (duplicates summed in element order): a dense matrix up to 3000 free unknowns, a sparse
  (CSC) one above, so no dense matrix of the free unknowns is made there. Only the last converged state keeps its
  tangent and its factorization. Against the earlier assembly, this saves memory only below the limit: on a lattice
  dome of 2,904 free unknowns a 20-step arc-length path took 387 s against 397 s, with 1.1 GB against 3.2 GB. Above it,
  a dome of 3,042 took 37 s against 149 s and 0.39 GB against 2.6 GB, and one of 9,834 took 80 s against 426 s for
  three steps (1.6 GB against 9.2 GB), with the same states (one thread).
- **Loads.**
  - **Forces** are dead loads.
  - **Moments** have a fixed global axis. In 3D such a moment does path-dependent work on the spins, so it has no
    potential. It is accepted only in a **planar** model: all nodes in one plane, the forces in it, the moments
    normal to it, and each beam's `orientation` in it or normal to it. There the rotations of a loaded node stay
    about one axis and commute, and axial, semi-tangential and quasi-tangential moments coincide.
  - At every converged state the out-of-plane rotation of each moment-loaded node must stay at most 1e-8 rad.
    Otherwise the path has bifurcated out of the plane, and the solve stops with the typed error.

### Path following

- **Load control.** Newton at each load factor from the previous converged state.
  - A step warns when its scaled displacement increment per unit load factor exceeds 5 times the previous step's.
    For the first step, the previous one is the linear increment K₀⁻¹ q. Such a step may have jumped to another
    branch.
  - A step also warns when the critical-point indicators changed since the previous one.
  - **Every step is checked for a jump.** Neither rule above sees a snap-through that lands on a branch which is
    stable again: the two-bar truss loaded to 3 P_max in one step lands on the inverted branch (uy −0.236 for a
    rise of 0.1), and Williams' toggle loaded to 1.1 P_max in 10 equal steps snaps to uy −0.512, both silently
    before this check. The step is solved again from its start to its middle load (state m), and it is accepted
    when m lies within 0.3 of the chord's length from the chord's middle and the secant rate ‖Δu‖/|Δλ| is at most
    1.5 times the larger tangent rate ‖K⁻¹q‖ at the step's two ends. On a branch u(λ) the first measure tends to 0
    as the step shrinks and stays at most 0.21 on the approach to a limit point (u ∝ √(λ* − λ)); the second is at
    most 1 wherever ‖du/dλ‖ is monotone in the step. A jump keeps m on one side of it (about 0.5), and the secant
    rate of the piece that holds it doubles with each halving. A step that fails either test is repeated in two
    halves, each tested the same way, up to 12 halvings. The step warns ("the path jumped") when a piece still
    fails then, when a half step does not converge, or when the two halves end elsewhere than the step. It costs
    one more Newton solve per step, more for a step that fails the first test. *Post hoc:* the factors 0.3 and 1.5
    were chosen after measuring at most 0.23 and 1.03 on the smooth paths of the tests (the circle, the 45° bend,
    Lee's frame, the truss and the toggles below their limits, the bend at P = 600 in one step) and 0.36 to 0.5
    on the jumps.
  - **What stays undetected.** A jump that is small against the continuous motion of the same step: when its
    middle state stays within 0.3 of the chord from the middle and the secant rate within 1.5 times the tangent
    rates, the step is not halved and the jump is not seen. Shorter steps make such a jump stand out. A
    bifurcation passed on the primary branch is not a jump: only the indicator rule sees it, and only when the
    count of K_s or the sign of det K changes. Arc length remains the way through a limit point.
- **Arc length: Crisfield's cylindrical form.** The constraint is ‖Δu‖ = Δs on the scaled increment of the step,
  without a load term. Translations count as they are; rotations count as L_c times the rotation vector of each
  node's rotation relative to the step's start. L_c is the mean member length.
  - **Predictor.** The tangent direction K⁻¹ q, its sign chosen so that it makes an acute angle with the previous
    converged increment (positive λ on the first step).
  - **Corrector.** In each iteration the quadratic in the iterative load factor is solved. Of its two roots, the one
    whose increment makes the smallest angle with the previous converged increment is taken.
  - **Failure.** Complex roots, or no convergence, halve Δs, at most 10 times. Then the typed error is raised.
  - **Step size.** After a step Δs ← Δs √(desired_iterations / iterations), clipped to [minimum, maximum].
  - **The turn of the path.** A converged step is repeated at half the arc length (down to `minimum`) when its
    chord makes more than 0.25 rad with the path's tangent at either end, or when its load factor moved against
    the sense of both tangents (an even number of limit points inside the step). The angles are taken in the
    plane of (u, μ) with μ = λ ‖K₀⁻¹ q‖, a length, so they do not depend on the size of q; the tangent is
    ±(K⁻¹ q, ‖K₀⁻¹ q‖), with the predictor's sign at the start and the sign that keeps its u part along the chord
    at the end. A step that jumps over a limit point and the next one turns the path by about π and is caught.
    *Post hoc:* 0.25 rad was chosen after measuring at most 0.21 on the registered gates' paths (G11 to G13 with
    their explicit steps), which therefore run unchanged.
  - **Stop.** The path stops at `stop_load_factor`, at `stop_displacement` or after `max_steps`, and
    `stop_reason` says which.
    - **Landing.** The step that passes a stop condition is shortened onto it: regula falsi (Illinois) on the arc
      length from the step's start, along the step's direction, until a state past the target by at most 1e-12
      relative. For `stop_load_factor` Newton then solves at exactly that load factor from there, so the last
      load factor equals it. Before, the 8-element 45° bend asked for 600 with the first default start ended at
      603.59 with `max_steps` 400, and at 97.95 after the default 100 steps, without saying so.
    - **Out of steps.** A path that reaches `max_steps` before a given stop condition has `stop_reason`
      `"max_steps"` and also warns, naming the condition and the load factor reached; it is not an error, and its
      states are all converged. Without a stop condition `max_steps` is the requested end, without a warning.
- **The arc-length start value.** When `initial` is not given, the first step is

  Δs₀ = 0.01 D ‖v₀‖/‖v₀‖_∞, v₀ = K₀⁻¹ q (scaled),

  with D the diagonal of the box around the nodes. The first predictor then moves the largest scaled unknown by
  1 % of the frame's size. Δs₀ depends on the direction of q only, not on its size, and the ratio of the two norms
  takes the number of unknowns out, so a finer mesh gets the same physical step. `minimum` defaults to Δs₀/1000
  and `maximum` to 10 Δs₀; the turn limit above keeps a long step from jumping a limit point.
  - **It replaces** the first default, Δs₀ = min(0.1 ‖K₀⁻¹ q‖, 0.05 L_c), which had been chosen post hoc after a
    first trial on the two-bar truss. That default grew with the size of q: Williams' toggle with 2 elements per
    member found both limit points (34.30 and 31.41) with a reference load of 100, and none, without a warning,
    with 1000 or 1e4. There the cap 0.05 L_c set the start, and its tenfold `maximum`, 3.2, was eight times the
    toggle's rise of 0.39.
    With the new default and the turn limit the toggle's path in λ c is the same for c = 100, 1000 and 1e4 (to
    8e-15) and both limits are found. *Post hoc:* the fraction 0.01 and the box diagonal are design choices made
    after the review that found the dependence; no registered threshold uses the default.
- **Convergence test** (with rounding floors).
  - **Force.** ‖r‖ ≤ `relative_tolerance` (‖q‖ + ‖f_int‖) + F, with rotational entries divided by L_c. q is the
    reference load, without λ, so the test does not vanish where the path crosses λ = 0. F = 64 eps Σ_e (EA/L0)_e
    |x_e|_max is the rounding floor of computing EA(l − L0)/L0.
  - **Increment.** The scaled Newton correction must also be at most 1e-12 L_c + 64 eps max|x|.
  - Both floors are reported with every state (`rounding_floor`).
- **Critical points.** They are evaluated at converged states only.
  - **Indicators.** The number of negative eigenvalues of the symmetric part of the scaled tangent K_s, from its
    LDLᵀ inertia (Bunch–Kaufman) up to 3000 free unknowns. And the sign of det K from the LU. det alone misses an
    even number of simultaneous crossings; the count catches them when K is symmetric.
  - **The count above 3000 unknowns** is first taken from an LDLᵀ with diagonal pivots (`inertia_method`
    "ldl-diag"): SuperLU with a symmetric minimum-degree ordering in its symmetric mode, so P K_s Pᵀ = L D Lᵀ when
    it kept the diagonal, and the count is the number of negative pivots. It is used only when SuperLU kept the
    diagonal (`perm_r == perm_c`; it does not where the diagonal is exactly zero), no pivot is zero or not finite,
    the largest entry of U is at most 1e8 times the tangent's, and a random right-hand side solves to a backward
    error of 1e-10. These checks catch pivot growth and a bad solve; they are not a proof. Otherwise (and when
    SuperLU reports that factor exactly singular) the count is taken by Lanczos (`"lanczos"`): λ_min of K_s
    (`eigsh`, smallest algebraic), then the eigenvalues nearest zero (shift and invert at 0) in sets of 12, 24, 48,
    … until the most negative one found reaches λ_min (to 1e-8) and a positive one is found. ARPACK can miss a copy
    of a repeated eigenvalue while that test holds, and symmetric frames have repeated eigenvalues (on matrices of 2
    to 5 equal blocks, a review found that first count wrong in 88 of 1,293; the diagonal-pivot LDLᵀ above takes
    such matrices, and was right on all 6,098 of that review's cases). Two checks complete it:
    - (a) *a direct question*: the smallest eigenvalue μ of K_s + τ V Vᵀ (`eigsh`, smallest algebraic, from a
      seeded start), V the orthonormalised eigenvectors of the negative eigenvalues counted and τ = 2 |λ_min|.
      μ ≥ 0: no negative eigenvalue lies outside V's span. μ < 0: its eigenvector joins V, the count rises by one,
      and the question is asked again, at most 8 times. It finds a missed copy however far from zero it lies, and
      a λ_min that ARPACK settled above the smallest eigenvalue;
    - (b) when K is symmetric to 1e-8 (dead loads), *the sign of det K* from the path's LU must equal (−1)^count.
      That catches every odd number of missed eigenvalues.

    A count that fails (b), or a question that still finds a negative eigenvalue at its 8th round, is not verified.
    On 700 held-out matrices of 2 to 6 equal or nearly equal blocks (50 to 360 unknowns) the first count was wrong
    25 or 26 times (by OpenBLAS kernel) and the completed count never; 1 or 4 of them got no count. On 50 tangents
    of symmetric domes and a grid above 3000 unknowns (ten of them given a zero diagonal, as a multiplier row gives,
    so that Lanczos counts them) no count was wrong, but those ten were all critical, so frame tangents have not yet
    exercised the two checks. It is
    still not a proof: an even number of missed eigenvalues that the question does not find within ARPACK's
    tolerance stays possible, and a μ within 1e-10 ‖K_s‖∞ of zero makes the state critical. The question cost a
    median 1.4 times the first count's time on those matrices, and up to about 270 times where a smallest-algebraic
    run converged slowly. When the count is not verified (the eigensolver does not converge, n − 2 eigenvalues do
    not reach λ_min, or a check above fails) the solve stops with `FrameNonlinearError` naming the state. Where a block's positive eigenvalues crowd near zero (spread
    evenly in log over 1e-6 or less to 1), the question may not converge, so the solve stops there where the first count
    alone gave a count; nothing wrong is returned, and it has not been seen on a frame tangent. When an
    eigenvector found (by Lanczos, or by four steps of inverse iteration with the LDLᵀ) gives ‖K_s v‖ ≤
    1e-10 ‖K_s‖∞ (a verified bound on the eigenvalue nearest zero), the tangent is singular to rounding: the state is critical (`near_singular`), its count -1
    with `negative_eigenvalue_count_determined` False, and the critical points are found from the sign of det K
    there. The Lanczos count costs more than LDLᵀ when the negative eigenvalues are many or spread out.
  - **Planar runs with moments.** There K_s is not K, so its count is reported, not trusted. The moment-loaded
    circle's K_s gains negative eigenvalues near ψ = π while det K keeps its sign.
  - **Placement.** A change of either indicator between two converged states is placed by bisection on the arc
    length from the earlier state, until the bracket is at most 1e-6 L_c in scaled displacement. The load factor,
    displacement and rotation are then interpolated linearly in the bracket to the zero of the eigenvalue of K_s
    that crossed zero: number k in ascending order, k the smaller of the two counts (with 1000 free unknowns or
    fewer; above, and when only det K changed, the eigenvalue of smallest magnitude).
  - **Several critical points in one step.** After one is placed, the next is placed from the upper end of its
    bracket, while the indicators there still differ from those at the end of the step. A step whose count changes
    by two or more is first repeated at half the arc length (down to `minimum`), so that a bifurcation and a limit
    point close together get a step each.
  - **A step that left its branch.** A step whose indicators changed is also repeated at half the arc length (down
    to `minimum`) when the arc-length step from its start, half its chord long along the chord, does not converge:
    that is the first state the placement bisects to, and with no state there the step's end is not joined to its
    start by the branch. On the shallow pinned arch of the tests (span 2 m, rise 0.15 m, 20 chords) the default
    steps used to leave the branch after state 3: the critical point there could not be placed, and the path found
    limits at 1.0404, −2.658, 2.690 and −1.126 and reached λ = 1, where the arch with steps of at most 5 mm has one
    limit point, 0.893092, and never reaches λ = 1. With the check the default steps give that one limit point.
    The check proves nothing either way (a long step can still change branch without a critical point on its way):
    limit `maximum` and compare two step sizes before relying on a path past a limit point.
  - **Branch continuity (every step).** A converged step whose increment turns by more than 30° from the previous
    step's, or whose corrector moved the predictor by more than 0.5 Δs, is tested: an arc-length step from its start,
    half its chord long along the chord, must converge to a state within 0.25 of the chord of the chord's middle
    (in the plane of (u, λ ‖K₀⁻¹q‖)). A step that fails is repeated at half the arc length; at `minimum` it is kept
    and warns ("the branch-continuity test failed"; `mechanics.frame_large_displacement3d` raises
    `W-PATH-BRANCH-UNSURE`). The 30° and 0.5 were chosen on a development sweep of 72 shallow arches as the
    candidates with the fewest factorizations that kept every path that followed its 5 mm reference (with 10° the
    halvings moved one such path to another branch); there the test changed no path. It is a sign, not a proof:
    on that sweep 18 paths left their branch without failing it. The test does not see a step that changes branch
    smoothly, and an unstable end state says more (`negative_eigenvalue_count`).
  - **Doubling back (every state).** After each converged arc-length state i the engine looks for the nearest
    earlier state j with d(i, j) ≤ 0.25 ds_i, i − j ≥ 3 and some state between them at least 5 ds_i from j, where
    d is the scaled norm of (u, λ ‖K₀⁻¹q‖) and ds_i the arc length of the step that reached i. It warns once per
    path ("arc-length state i came back within … of state j …: the path may have doubled back onto a branch it
    already followed, or the equilibrium path may be a closed loop"; `mechanics.frame_large_displacement3d` raises
    `W-PATH-DOUBLED-BACK`). The test reads the converged states only and factors nothing; load control does not run
    it. The 0.25 and 5 are the largest leave and the smallest radius of the candidates (radius 0.25, 0.5 or 1; leave
    3 or 5), measured on the tests' arch with the default steps (it comes back at state 84, near its states before
    the limit) and on the 72 development arches. A closed equilibrium path warns too; a return farther than
    0.25 ds does not, nor does a path that moves to another branch without coming back to its own states.
  - **A rerun with half the step (when the doubling-back test fires).** The warning always stays; the rerun only adds
    what it found to it. When the negative-eigenvalue count at i is not the count at j, or either is not determined,
    no rerun is made (it could not show a closed loop) and the warning says so. Otherwise the engine runs the path
    again from the start with half the step: `initial`, `minimum` and `maximum` are half the first run's first
    accepted arc length, its minimum and the largest of its accepted arc lengths **up to state i** (nothing after the
    return), up to 2 i states; the other options are as given. It logs one line first (logger `galerkin.frame3d`,
    INFO: "arc-length state i came back to state j; rerunning with half the step to see whether it comes back there
    too"). When the rerun comes back too, at a state i′ whose nearest qualifying j′, with the same count as i′, lies
    within 0.25 ds_i of state j, the warning adds "the path may be a closed loop of the equilibrium path; this does
    not prove it" (`path_return["rerun_came_back"]`). Otherwise it adds the reason (the rerun stopped, reached its
    stop condition or 2 i states without coming back, or came back elsewhere or with other counts). The rerun changes
    none of the returned states and costs up to another solve of the path: its time, factorizations and states are
    in `path_return`. `confirm_returns=False` switches it off.
    Why the warning stays: no closed loop has yet been confirmed on a frame whose true path is known. On a frame
    whose path comes back (an arch of rise 0.15 m, 20 chords, 1e-3 sideways, at 11 to 14 kN), an earlier version took
    the rerun's step from the whole path, steps after the return included, so the same return was told "doubled
    back" at 100 steps and "closed loop" at 600. With the steps up to the return only, all four keep the same outcome.
    Halving the options as given is not enough: a path that cut its first step and never reached its maximum is the
    same path with them halved (the tests' arch).
  - **Kind.** With ψ the left null vector of K and q the reference load, |ψᵀq| > 1e-3 ‖ψ‖‖q‖ makes a limit
    point, anything else a bifurcation. With a symmetric K (asymmetry ≤ 1e-8: dead loads) ψ is the eigenvector of
    K_s that crossed zero, so the kind does not depend on how close the bracket's end is; otherwise ψ comes from
    inverse iteration with the LU at the bracket end nearer the zero.
  - **Bifurcations of symmetric models.** At a bifurcation of a perfectly symmetric model the tangent is nearly
    singular along the buckling mode, and the rounding of the internal force, amplified by it, keeps the Newton
    correction above the increment test. The bisection then stops before 1e-6 L_c: the bracket it reached is
    reported, with `refined` False and a warning. On the 8-element pinned arches of the tests (half-angles 30° and
    60°) it reaches 2.4e-5 to 6.5e-3 m in scaled displacement, and the interpolated load factor is the same, to
    1e-6, with the default steps and with fixed steps long enough to hold the bifurcation and the limit point in
    one step. Amendment 2's placement to 1e-6 L_c is not reached there. Before these changes the bisection gave up
    at once, the bracket was the whole step, and a long step called the bifurcation a "limit" at a wrong load (on
    the 30° arch 3.77, 2.27 and 4.37 for 3.92 with fixed steps of 0.8, 1 and 1.2).
    The warning gives the bracket reached in units of L_c (the mean member length), as the placement tolerance is.
    The record's `bracket_width` is in the model's length unit. Near such a point the iteration counts, and so where
    the bisection stops and the steps that follow, are set by rounding: the same frame in m and in mm can take other
    steps after it and report other states, along the same equilibrium path. A shallow dome of 3 rings and 7 ribs
    (rise 1 m, 50 kN at the apex) has the same states in m and mm up to its bifurcation at λ 1.589, and different
    steps after it, with the same later limit point (to 1e-12). With the SkylakeX kernel its bisection stops at
    7.5e-5 L_c in m and at 1.2e-3 L_c in mm.
  - **No branch switching.** The path stays on the primary branch through a bifurcation. To follow a buckled branch,
    add an imperfection, for example a lateral force of 1e-3 times the load at the loaded node.

### Limits and refusals

- **Small strain**, linear elastic. No warping, no shear-centre offset, static only.
- **Moments in planar models only.** A moment in a non-planar model is refused: only fixed-axis moments in planar
  models are supported, and semi-tangential moments are not supported in this version.
- **No follower loads and no member loads.** `line_force_density`, `line_loads`, `point_forces` and
  `point_moments` are refused by name. So are `prescribed`, `springs`, `temperature_change`,
  `temperature_gradient`, end releases, a single held rotation component and a zero reference load.
- **Mechanisms are refused.** Before the path starts, the undeformed tangent (the linear stiffness) goes through
  `solve_frame_3d`'s mechanism test: the stiffness scaled to a unit diagonal, a pivot at or below 1e-12. A frame
  that fails it raises `FrameNonlinearError` with the same words as `solve_frame_3d` ("the frame is a mechanism or
  not supported enough: …", naming the free motions), and its `path` holds the undeformed state only. A beam
  pinned at both ends is free to twist and is refused, and so is a frame without supports under balanced loads.
- **A singular tangent along the path stops it.** Every converged state's tangent K goes through the same test,
  on the pivots of its LU (K itself, because with fixed-axis moments K is not symmetric and its symmetric part can
  be singular where K is not). A state that fails it raises `FrameNonlinearError` with those words, and the state
  is the last one in the error's `path`. This is an error, not a warning: every later step would solve with that
  singular matrix, so what it returned would not be a result. The state is either a mechanism that the load
  opened, or a critical point hit to rounding, where the branch to follow is not determined (there is no branch
  switching). A critical point that the path brackets is still placed as above: the bracket of 1e-6 L_c keeps its
  ends far from the threshold.
- **No branch switching** (see above).
- **The (Ip/A) θx'² term** of the strain is a physical second-order term, not a discretisation error, so it does
  not vanish with refinement. It shortens a twisted member. It moves the bend's tip by 1.1e-4, at 8 and at 64
  elements alike, and on S4's strip Ip/A = 75.
- **Load control** cannot pass a limit point. A step past one either fails, with the typed error, or lands on
  another branch, with a warning (G16 and the jump check above, which also says what it does not see).

### Elements per member

A member that carries compression needs several elements for its buckling load: one element per member is up to
49 % high. **Use at least `BUCKLING_ELEMENTS_PER_MEMBER` = 4 elements per member** (a member from joint to joint),
exported by `galerkin.frame3d` so that a caller can warn below it. With 4 the first critical load of the path is
within 1 % of the converged linear buckling load in every case measured; with 3 the clamped-clamped column is
2.4 % high. The first critical load of the path (arc length with the default steps), relative to
`solve_frame_buckling_3d` at 64 elements per member (steel, E = 210 GPa and ν = 0.3; a 0.06 × 0.1 column of 3 m buckling about
its weak axis, the docs portal's I section on 4 m columns and a 6 m beam with pinned bases, vertical loads on the
column tops, sway):

| case | 1 | 2 | 3 | 4 | 6 | 8 elements per member |
|---|---|---|---|---|---|---|
| pinned column | 21.71 % | 0.80 % | 0.20 % | 0.09 % | 0.04 % | 0.04 % |
| clamped-free column | 0.76 % | 0.06 % | 0.02 % | 0.01 % | 0.01 % | 0.01 % |
| clamped-pinned column | 48.92 % | 2.67 % | 0.70 % | 0.29 % | 0.12 % | 0.08 % |
| clamped-clamped column | (no free bending unknown) | 1.51 % | 2.40 % | 0.93 % | 0.31 % | 0.20 % |
| sway portal | 0.39 % | 0.18 % | 0.16 % | 0.15 % | 0.15 % | 0.15 % |

- Every first critical point is a bifurcation, placed to 1e-6 L_c (the columns' and the portal's lateral residual
  is exactly zero, so the bisection converges).
- The values at 8 elements are not zero because the path's critical load includes the shortening before buckling,
  which linear buckling leaves out: 0.01 % to 0.13 % on the columns and 0.15 % on the stocky portal (the path at 32
  elements against linear buckling at 64). The 64-element linear loads are within 0.03 % to 0.4 % of Euler's
  π²EI/(KL)² (the difference is the shear deformation of the Timoshenko element).
- The worst case is the shortest half-wave: the clamped-clamped column's mode has a half-wave of half the member.
  A member whose mode has more half-waves needs about 2 elements per half-wave in the same way.
- *Post hoc:* the cases and the 1 % bound were chosen after the review that found the 49 %.

### Validation of the nonlinear solve

Registered before implementation in the large-displacement pre-registration and its amendments 1 and 2. Linux
x86_64, Python 3.12.3, one thread, OpenBLAS Haswell and SkylakeX kernels. Gates in `tests/galerkin/test_frame3d_nonlinear*.py`
(the 64-element bend, the 40- and 80-element Lee frames, the 28- and 56-element toggles are `slow`).

| gate | case | registered threshold | measured (the larger of the two kernels) | verdict |
|---|---|---|---|---|
| G1 | tangent at the undeformed state vs the linear K: the docs portal, a 3D frame of beams (one with Φ ≥ 0.1) and bars in seeded orientations, a planar frame with moments | ≤ 1e-12 | 2.1e-16 | met |
| G2 | the same three at λ with max\|u\| ≤ 1e-6 L_min and λ/λ_cr ≤ 1e-6, against `solve_frame_3d` | ≤ 1e-5 for displacements, rotations and end forces | ≤ 1.1e-6, except the space frame's end forces 9.1e-6 | met |
| G3 | the circle (L = 10, EI = GJ = 100, EA = 1e4, GA = 5e3), n = 4, 8, 16, 16 steps, against the discrete closed form (node k at R_n(sin kα, 1 − cos kα), R_n/R − 1 ≈ −α⁴/1920) | ≤ 1e-9 L, ≤ 1e-9 rad at every node and step | 9.8e-16 L, 4.4e-15 rad | met |
| G4 | the circle at ψ = 2π in 4, 8, 16 steps, and rotated into a seeded 3D plane | \|tip\| ≤ 1e-9 L; 2π ± 1e-9; runs ≤ 1e-9 L | 5.4e-16 L; 4.4e-15; 4.1e-16 L | met |
| G5 | 20 seeded states (strain 1.2e-3 to 7.7e-3, total rotations up to 3π, local ≤ 0.25 rad), beams and bars: central differences of the internal force | ‖K_fd − K‖/‖K‖ ≤ 1e-6 | 1.1e-10 | met |
| G6 | asymmetry ‖K − Kᵀ‖/‖K‖ at every converged state of the bend and S4 (dead loads) | reported; expected ≤ 1e-8 | ≤ 3.5e-16 (Lee ≤ 1.2e-16) | as expected |
| G7 | objectivity, 3 seeded rotations (one near π), the G5 states and the converged 8-element bend | ≤ 1e-10 | 1.2e-12 | met |
| G8 | 45° bend, 64 elements, 60 steps, J = 1/6, against (22.24, 58.78, 40.19) at P = 300 and (15.68, 47.15, 53.47) at 600 | each coordinate within 0.05 | (22.2452, 58.7789, 40.1918), (15.6855, 47.1501, 53.4748): ≤ 0.0055 | met |
| G9 | the bend, 8 elements, P = 600 in 6, 20 and 60 steps | ≤ 1e-8 L | 9.0e-17 L | met |
| G10 | Newton order on the bend, 8 elements, 6 steps, the last iteration triple above 100 times the rounding floor F | ≥ 1.8 in every step | **registered, not met**: 0.33, −4.67, −0.19, −0.03, 0.12, 0.26 | not met |
| G11 | von Mises two-bar truss (a = 1, h = 0.1, EA = 1) by arc length, against P = 2EA z(1/l − 1/L0) | path ≤ 1e-10; limit loads and apex deflections ≤ 1e-6; both "limit" | path 1.5e-14; loads 2.2e-11, deflections 9.7e-12 and 2.6e-12; both "limit" | met |
| G12 | Lee's frame, 10, 20, 40, 80 elements per member, by arc length | traversed; both limits "limit"; λ_max differences falling, \|λ40 − λ80\| ≤ 1e-3 λ80 | λ_max 1.854708, 1.854661, 1.854656, 1.854656; differences 4.7e-5, 4.1e-6, 5.4e-7; 2.9e-7 λ80 | met |
| G13 | Williams' toggle, 7, 14, 28, 56 elements per member | ψ = 0.0247 monotonic, no indicator change to twice the rise; ψ = 0.02985 a maximum and a minimum, "limit"; P_max differences falling, 28 vs 56 ≤ 1e-3 | as stated at every mesh; P_max 33.9379, 33.9351, 33.9349, 33.9349; differences 2.7e-3, 2.4e-4, 3.2e-5; 9.3e-7 | met |
| G14 | five injected faults | each caught by a named gate | all caught (below) | met |
| G15 | the 8-element bend in its units, at lengths × 1000 with E, G × 1e-6, rotated by a seeded Q (2.9 rad) and translated | dimensionless path ≤ 1e-8 | 3.6e-15 | met |
| G16 | the truss under load control to 1.5 P_max in one and in two steps; a tension path and a path below 0.9 P_max in 10 steps | a warning or the typed error; no warning on the controls | both raise the typed error (25 iterations reached); no warnings | met |

**G10 is registered, not met.** The order estimate needs three successive scaled residuals above 100 F.
- **Why the estimate fails here.** In the bend the residual is dominated by the axial forces of stiff members
  (EA L²/EI ≈ 1.2e3 per element). It rises and falls in the first iterations of each load step of 100. Once the
  iterates are close, Newton takes it from about 1 to its rounding plateau in one or two iterations. That plateau
  is about 1e-8, far below F ≈ 4e-6.
- **What it measures instead.** No triple above the floor lies in that last phase, so the estimate measures the
  pre-asymptotic iterations.
- **Post hoc, the same run.** The Newton corrections fall as e_{k+1} = C e_k², with C between 0.004 and 56 per m
  in every step, the same on both kernels. The tangent matches finite differences to 1.1e-10 (G5).
- **Next:** a convergence-order measure that does not rest on the pre-asymptotic residual, registered before it is
  used.

**Post hoc decision (G11).** The critical points' load factor, displacement and rotation are interpolated to the
zero of K_s's smallest eigenvalue inside the final bracket, as described above. This was decided before G11 ran,
on reading amendment 2: a bracket of 1e-6 L_c bounds the apex deflection only to about 7e-6 of the first limit's
0.042, against G11's 1e-6. With the bracket's midpoint the limit loads are within 6.2e-11.

**Soft criteria** (reported, not gates):
- **S1, the circle against the elastica** x = L sin ψ/ψ, y = L(1 − cos ψ)/ψ. The largest tip error along the path is
  3.2e-4, 1.9e-5, 1.2e-6 and 7.4e-8 L at 4, 8, 16 and 32 elements. Its order is 4.06, 4.02 and 4.00, as the closed
  form's −α⁴/1920 predicts.
- **S2, the bend at 8 elements, P = 600:** (15.737, 47.153, 53.437), inside the published 8-element scatter.
  - Errors against G8's reference: 0.057, 0.018, 0.008 and 0.0055 at 8 to 64 elements.
  - Observed order (16, 32, 64): 2.00, 1.99, 2.00. The Richardson value is (15.6847, 47.1500, 53.4754).
  - With the Saint-Venant J = 0.140577 at 64 elements: (22.1130, 58.5358, 40.4800) and (15.5586, 46.8917, 53.6072),
    within 6e-4 of the independent rod solution with that J.
  - The (Ip/A) θx'² term moves the tip by 1.1e-4 at 8 and at 64 elements.
- **S3, Lee's frame:** upper limit 1.85466, 0.25 % above the λ ≈ 1.85 read from Kadapa's figure; lower limit
  −0.93961; observed order 2.9.
- **S4, the right-angle frame** (30 × 0.6 strip, E = 71240, ν = 0.31). The perfect frame gives a bifurcation
  (ψᵀq ≈ 1e-35), the same at 10, 20 and 40 elements per leg to 1e-3.
  - **The load direction is not stated in the sources read**, so both in-plane directions normal to the loaded leg
    are reported. Neither is chosen by its result.
  - Leg 240, load +y: 1.0845. With the 1e-3 lateral imperfection, the tip's out-of-plane displacement reaches 10 at
    λ = 1.082. Leg 240, load −y: 0.6789.
  - Leg 255, load +y: 0.9606.
  - References: 1.09 (Simo and Vu-Quoc, via ANSYS VM216), 1.036 (BEAM188), about 1.075 at leg 255. They disagree;
    this is a comparison only.
- **S5, Williams' toggle at ψ = 0.02985:** snap load 33.935 and the minimum after it 31.297, for the full model and
  the load at the apex. No verified value exists to compare with.
- **S6, a clamped square column under axial load, by arc length.** The first critical point is a bifurcation at
  1.0000820 times `solve_frame_buckling_3d`'s factor at 8 and 16 elements: the axial shortening before buckling.
  Its two equal bending modes cross together. det K keeps its sign there, and the count of K_s changes by two.
- **S7, asymmetry against the residual.** Along the bend's Newton iterations the asymmetry falls with the residual,
  from 1.3e-4 at a scaled residual of 6.6e5 to 1e-16 at convergence. In the moment-loaded circle it stays at
  equilibrium and grows with ψ, to 1.2e-3 at ψ = 2π: a fixed-axis moment's out-of-plane load stiffness.
- **S8, time and kernels.**
  - Measuring every gate and soft criterion takes 208 s (Haswell) and 238 s (SkylakeX), 150 s and 174 s of that
    in S4's twenty-four paths.
  - The default (not slow) new tests take 18 s (Haswell) and 16 s (SkylakeX); the slow ones 36 s and 46 s, the
    80-element Lee frame the longest (22 s and 30 s). On a shared machine, two runs differ by up to 25 %.
  - The two kernels give the same load factors and positions to 1e-11 relative. They differ only in rounding-level
    quantities (G1, G3, G7) and in the residual histories.

**Fault injections (G14).** Each fault was injected into the code once, in memory, and the gate tests run.
- Dropping the local K_G from the force is caught by G5.
- Dropping the projector variation from K is caught by G5, and by G9, whose 6-step run then does not converge.
- An additive instead of a multiplicative rotation update is caught by G5, and by G4, whose 16-step circle then
  stops converging before ψ = π.
- The wrong quadratic root is caught by G11 and G12.
- The sign of the moment is caught by G3 and G4.

G3 does not see the first three faults: N = 0 on the circle, and Newton still converges there.

## Plastic hinges

`solve_frame_plastic_3d` finds the first-order plastic collapse of a frame. λ times the given loads is raised from
0, and a component of a member end yields when it reaches its capacity, until the frame is a mechanism. The result is
the collapse load factor λ_c, the events on the way and the mechanism.

```python
import numpy as np
from galerkin.frame3d import Member, i_section, plastic_moments, solve_frame_plastic_3d

# Neal's portal in the x-y plane: columns 4 m, beam 2 x 3 m with a node at midspan, fixed feet
nodes = np.array([[0, 0, 0], [0, 4, 0], [3, 4, 0], [6, 4, 0], [6, 0, 0]], float)
sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
steel = dict(section=sec, youngs_modulus=210e9, shear_modulus=81e9)
members = [Member(0, 1, orientation=(-1, 0, 0), **steel), Member(1, 2, orientation=(0, 1, 0), **steel),
           Member(2, 3, orientation=(0, 1, 0), **steel), Member(3, 4, orientation=(1, 0, 0), **steel)]
(tp, mpy, mpz), squash = plastic_moments(sec, yield_stress=355e6)      # N m and N
held = {k: ("uz", "rx", "ry") for k in range(5)}                       # in-plane only
held[0] = held[4] = "clamped"
r = solve_frame_plastic_3d(nodes, members, held=held, force={1: (1e4, 0, 0), 2: (0, -1e4, 0)},
                           plastic_moment={i: (None, None, mpz) for i in range(4)},
                           squash_load={i: squash for i in range(4)})
r.load_factor                # λ_c = 6 M_p/(H h + V a): the combined mechanism
[(e.member, e.end, e.component, e.kind) for e in r.events]
r.mechanism.plastic_rotation # (M, 2, 3) rad, the hinge rotations of the mechanism
print(r.summary())
```

### Method

- **Hinges at member ends.** `plastic_moment = {member: (T_p, M_py, M_pz)}` gives the capacities of a member's ends
  in its local axes: the torque and the bending moments about ŷ and ẑ. A component left None stays elastic. A hinge
  can only form at a node, so a member that needs one inside its span is subdivided (see the span warning below).
- **Per-component yield.** Each component is elastic–perfectly plastic on its own: |T| ≤ T_p, |M_y| ≤ M_py,
  |M_z| ≤ M_pz, with no interaction between the components and none with the axial force (the classical hinge of
  Neal and Horne). What this leaves out is said below, with numbers.
- **Events.** The structure of the moment is the frame with every yielded component released as an end release of
  `solve_frame_3d`, so it carries its capacity as a fixed end moment. Its linear solve under the loads gives the
  rate of every end moment, nodal displacement and plastic rotation; the state at λ is accumulated from these
  rates. The step to the next event is the smallest Δλ ≥ 0 at which an elastic component reaches its capacity.
- **Torsion is one hinge per member.** Without a torque inside a member its torsion is constant, so both ends reach
  T_p together. A torsion hinge releases rx at the member's start only; the member keeps its torque.
- **Ties.** Components that reach their capacities at the same step (|Δλ_k − Δλ_min| ≤ 1e-12 Δλ_min) are released
  one at a time, in the fixed order (member, end, component); the others are set on their capacity and are released
  at Δλ = 0, one event each, if their moment still grows. A component whose moment rate is at most 1e-12 of the
  largest moment rate makes no event.
- **Unloading.** An active hinge whose moment times plastic rotation rate is below −1e-12 of the largest such
  product returns to elastic at the same λ (the first such hinge in the fixed order), recorded as an unloading.
  When the events at one λ lead back to an active set met before at that λ, the hinge whose unloading left it stays
  active until λ moves: its unloading made it yield again at Δλ = 0. Such cycles run on products at rounding level
  and on large ones alike, so the rule has no limit on the product. A kept hinge that turns against its moment in
  an accepted mechanism by more than 1e-9 of the largest product is checked below.
- **The end.** A released structure is singular when `solve_frame_3d`'s mechanism test (a pivot of the stiffness
  scaled to a unit diagonal at or below 1e-12) fails, or when three steps of inverse iteration put its smallest
  eigenvalue at or below 1e-12 of its largest row sum; the pivot test alone passed an exactly singular released
  portal (smallest eigenvalue 9e-16, smallest pivot² 1.4e-11). Its null vectors φ are then found (densely, up to
  3000 free unknowns):
  - when the loads do no work on them (|f·φ| ≤ 1e-9 ‖f‖‖φ‖, scaled), they are a free motion that carries no load,
    such as a node whose ends have all yielded turning freely: the rates are solved with the null components zero,
    and the run goes on;
  - otherwise φ is the projection of f on the null space, oriented f·φ > 0. Its kinematic load Σ M θ_p / (f·φ)
    over the active hinges (M at ± capacity; Σ capacity × |θ_p| / (f·φ) when the signs below pass) equals λ for an
    exact null vector, by virtual work. Below λ (1 − 1e-7), which no mechanism can give, the structure is nearly,
    not exactly, singular, and the step is solved as a regular one; above λ (1 + 1e-6) likewise. So is a mode that
    bends a member: an exact mechanism moves its members rigidly, so its end forces vanish, and a mode with
    max |end force| > 1e-12 × max(EA/L) × max |φ| is a near mechanism of a structure that still has a little
    stiffness (true mechanisms measure 1e-16 to 4e-14; the near mechanisms that ended up to 4.9e-5 too low without a
    warning, about 1e-9). Then every active
    hinge must turn with its moment in φ (moment × plastic rotation ≥ −1e-12 of the largest product). If one does
    not, the first such hinge unloads (as above) and the run goes on. When all do, the frame is a mechanism with mode
    φ, and λ_c is the larger of λ and λ_kin. The state is in equilibrium and within every capacity, so λ ≤ λ_c.
    λ_kin is an upper bound only for an exact mechanism, so λ_c may be above the collapse load to within 1e-6.
    λ_kin comes from the capacities and the mode, whereas λ is accumulated over the steps, and steps through a
    nearly singular structure can leave it about 1e-8 short.
  - **Guard.** When the accepted mechanism has a hinge kept by the cycle rule that turns against its moment by more
    than 1e-9 of the largest product, the signed λ_kin cannot see it. The unsigned Σ capacity × |θ_p| / (f·φ), an
    upper bound for an exact mechanism, is then compared. Above λ_c (1 + 1e-6), the run warns (`RuntimeWarning`),
    naming the hinge and giving the bracket between λ_c and that load; it does not stop.
  - A run that, after a mode failed the kinematic check, finds no further event at that λ ends with that mode,
    `stop_reason` "inexact_mechanism" and a `RuntimeWarning`. The warning checks the state. If it is in equilibrium
    (residual ≤ 1e-8 of the loads) and within every capacity, it says λ is a lower bound of the collapse load;
    otherwise it says λ is not a proven bound and gives the residual. The run also ends so when the regular step
    after a rejected mode leaves equilibrium by more than 1e-6 of the loads (a nearly singular structure can make a
    rate of 1e11): that step is undone and the run ends at the state before it. Reaching `max_events` is always a
    stop (`FramePlasticError`): either the run was cut short, and a larger `max_events` lets it go on, or it cycles
    at one λ, and a larger `max_events` does not help. The error does not tell which. A cycle is rare but not absent: 1 of 2,000 random space frames here, and 3 of 2,528 in an independent check. Its state was then
    within about 1e-6 of the collapse load, but that is not shown, and the error gives its equilibrium residual.
- **Every load grows with λ**, the dead load too: there is no constant load beside the proportional one.
- **First order.** The collapse load ignores the change of the frame's shape. A frame whose elastic buckling load
  factor λ_cr is not far above λ_c collapses lower; the Merchant–Rankine formula 1/λ_f = 1/λ_c + 1/λ_cr is the
  usual estimate of that failure load. It is named here, not computed.

### API

`solve_frame_plastic_3d(nodes, members, *, held=None, force=None, moment=None, line_force_density=None,
line_force_axes="global", line_loads=None, point_forces=None, member_load_axes="global", plastic_moment=None,
squash_load=None, max_events=None, stations=11)` returns a `FramePlasticResult`.

| keyword | meaning |
|---|---|
| `nodes`, `members`, `held`, `force`, `moment`, `line_force_density`, `line_force_axes`, `line_loads`, `point_forces`, `member_load_axes` | as for `solve_frame_3d`; all of them are multiplied by λ |
| `plastic_moment` | {member: (T_p, M_py, M_pz)} N m, required; None for a component that stays elastic |
| `squash_load` | {member: N_p} N, for the axial share (optional) |
| `max_events` | events after which the run stops (default 4 × the number of hinge components: one torsion component per member, two per bending capacity) |
| `stations` | points along each member where the span check reads (default 11) |

`plastic_moments(section, *, yield_stress)` returns `((T_p, M_py, M_pz), N_p)` for a section from
`rectangle_section`, `circle_section`, `tube_section` or `i_section`: M_p = σ_y Z with the plastic modulus Z, T_p
from the sand heap with τ_y = σ_y/√3 (von Mises), and N_p = σ_y A.

| section | Z_y, Z_z | T_p |
|---|---|---|
| rectangle b (ŷ) × h (ẑ) | b h²/4, h b²/4 | τ_y s²(3l − s)/6, s the smaller and l the larger side |
| circle r | 4r³/3 | 2π r³ τ_y/3 |
| tube r_o, r_i | 4(r_o³ − r_i³)/3 | 2π(r_o³ − r_i³) τ_y/3 |
| I section | the three rectangles' plastic moduli | the sum of the three rectangles' sand heaps: an approximation, as the I section's J is |

A section from `general_section` has no shape: give its capacities directly.

`FramePlasticResult` fields, for E events, N nodes and M members:

| field | meaning |
|---|---|
| `load_factor` | λ_c (NaN in an error's partial result) |
| `events` | tuple of `FramePlasticEvent`: `load_factor`, `member`, `end` ("start" or "end"; a torsion hinge is at the start), `component` ("rx", "ry", "rz"), `sign` of its section moment, `kind` "hinge" or "unloading" |
| `displacement`, `rotation` | (E, N, 3) m and rad, global axes, at each event |
| `normal_force` | (E, M, 2) N at the (start, end) |
| `torsional_moment`, `bending_moment` | (E, M) and (E, M, 2, 2) N m: the section values at the member ends, (start, end) × (My, Mz) |
| `plastic_rotation` | (E, M, 2, 3) rad, (start, end) × (rx, ry, rz): the jump of the rotation along +x̂ across each hinge (start: member − node; end: node − member), so moment × plastic rotation ≥ 0 |
| `mechanism` | `FramePlasticMode`: `displacement` (N, 3) m, `rotation` (N, 3) rad and `plastic_rotation` (M, 2, 3) rad of the mechanism, scaled to a largest plastic rotation of 1 rad, the loads doing positive work; the members move rigidly |
| `largest_normal_force` | (M,) N, the largest \|N\| of each member over the events |
| `axial_share`, `axial_share_not_checked` | (M,) \|N\|/N_p at the last event (NaN without a squash load), and the members that carry axial force without one |
| `interaction_measure` | (M, 2) (T/T_p)² + (\|M_y\|/M_py + \|M_z\|/M_pz)² at each end at the last event |
| `stop_reason` | "mechanism", "inexact_mechanism" (see the end of the run above), or why a partial result stopped: "squash_load", "max_events", "no_mechanism" |
| `warnings` | the messages issued |

`summary()` gives a few lines: λ_c, the events, the largest interaction measure and axial share, and the members
whose axial share was not checked.

### What per-component yield leaves out

- **Combined bending and torsion.** Per-component yield lets each component reach its capacity whatever the others
  do, so it overestimates a section under combined actions. On the L-shaped cantilever (legs a = b, equal
  capacities, a load normal to its plane), the clamp carries M = T = P a: per component λ_c = M_p/a, while the
  circular rule (T/T_p)² + (M/M_p)² ≤ 1 gives M_p/(a√2), so per component is 1.41 times higher.
- **The interaction warning.** At λ_c the run computes (T/T_p)² + (|M_y|/M_py + |M_z|/M_pz)² at every end, absent
  capacities left out, and warns `FramePlasticInteractionWarning` naming the end with the largest value when it
  exceeds 1.05: the collapse load may then be too high. At or below 1 a solid section is proven within yield (the
  yield surface is convex, and t times the sand heap plus bending at σ_y √(1 − t²) satisfies von Mises); a sum of
  squares would not be safe (a square section yields fully under equal M_y and M_z at m_y = m_z = 2/3, where the
  sum of squares is 0.89). The L cantilever with a = b gives 2. For the I section T_p is itself approximate.
- **Axial force.** The axial force reduces the plastic moments, which per-component yield leaves out. For a
  rectangle at N/N_p = 0.5 the interaction capacity is M_p (1 − (N/N_p)²) = 0.75 M_p, so the per-component capacity
  M_p is 1/(1 − 0.5²) = 1.33 times it. With `squash_load`, a member whose |N|/N_p exceeds 0.15 at λ_c warns
  `FramePlasticInteractionWarning` (design rules start to reduce M_p there: AISC's M_pc = 1.18 (1 − P/P_y) M_p ≤ M_p;
  Chen and Sohal 1995), saying the collapse load is too high. A member that carries axial force without a squash
  load is listed in `axial_share_not_checked` and in the summary, without a warning. A frame with columns near
  their squash load is outside the method's range.

### Warnings, refusals and limits

- **`FramePlasticSpanWarning`.** After each event the stations of every member with capacities are read; when an
  interior station exceeds a capacity by more than 1e-9, the run warns, naming the member, the component and the
  largest ratio. A hinge then belongs inside the member, so the collapse load is an upper bound of the subdivided
  frame's: subdivide the member. Nodal loads never warn (the moments are linear along a member); a distributed load
  does unless its span hinge falls on a node.
- **Refused before the run** (`ValueError`): no `plastic_moment`, or one that gives no capacity; a capacity on a
  truss bar; a capacity on a component the member releases (`released`), named; a capacity that is not finite and
  positive; a frame that is a mechanism, with `solve_frame_3d`'s words.
- **Stopped during the run** (`FramePlasticError`, whose `partial` holds the events so far, `load_factor` NaN and
  `mechanism` None): no component's moment grows under the loads; no event within λ ≤ 1e6 × the first-yield λ (no
  mechanism forms); `max_events` reached (a run that cycles); a member reaching its squash load (|N|/N_p = 1: the
  run stops there and says at which λ, with no collapse load). The message and a warning in `partial` give the
  equilibrium residual of the last state; above 1e-8 of the loads they say its λ is not a load the frame was shown
  to carry.
- **Not in this version:** second order (P-Δ with hinges), interaction surfaces, strain hardening, local buckling,
  cyclic loads and shakedown, hinges inside members, prescribed displacements, springs, temperature loads and point
  moments inside members.

### Validation of plastic hinges

Registered before implementation, with an amendment and its review. Linux x86_64, Python 3.12, one thread, OpenBLAS
Haswell and SkylakeX (the larger value shown). `tests/galerkin/test_frame3d_plastic.py` and
`tests/galerkin/test_frame3d_plastic_lp.py`. The limit-analysis LP of the tests is built from the member geometry
alone (the static theorem: equilibrium of the basic forces N, T, M_y and M_z at both ends, and every component
within its capacity), solved by HiGHS with feasibility tolerances 1e-10, then polished by solving its active set as
a linear system.

| check | case | result |
|---|---|---|
| P1 | clamped beam (8 M_p/L) and propped cantilever (6 M_p/L) under a central load; Neal's portal at three load ratios (beam, sway and combined mechanism); two crossing clamped beams (8 M_p1/L₁ + 8 M_p2/L₂); the L-shaped space cantilever with clamp bending, torsion and corner bending governing in turn | ≤ 2.3e-13 (gate 1e-9) |
| P1 | the propped cantilever's deflection under the load at collapse, 0.0625 M_p L²/(EI), shear made negligible (κ = 1e6, I/A = 5e-5 m²) | 1.9e-10 (gate 1e-9) |
| P2 | clamped beam under uniform q, 16 M_p/L², n = 2 to 32 elements | ≤ 9.4e-15 (gate 1e-9) |
| P2 | propped cantilever under uniform q against 2(L + x)M_p/(x L (L − x)) at its best node (x from the propped end), n = 2 to 32; and against 11.657 M_p/L² | ≤ 1.6e-14 (gate 1e-9); 2.6e-4 at n = 32 (gate 0.5 %) |
| P3 | 40 held-out frames (15 planar portals of 1–3 bays and 1–4 storeys, 15 space frames with turned columns and random T_p, M_py, M_pz, 10 grillages of 3 × 3 to 4 × 4 beams) and 10 with ties (6 symmetric with equal capacities, 3 pitched portals, a braced bay), each solved once per kernel, against the LP | ≤ 3.9e-11 on these 50 frames (gate 1e-8) |
| P3, post hoc | random space frames, before the kinematic check of the mode: a review's 415 (its own LP) and 200 development frames; after it: the 200, the 500 development portals and grids, and the 50 frames above again | before: 10 of the 415 low by 1e-5 to 1.2e-4, 2 of the 200 low by 1.4e-4 and 3.1e-4; after: ≤ 6.6e-10, ≤ 4.1e-11 and ≤ 3.9e-11 (both kernels), no run left with a lower bound |
| P3, post hoc, second step | with the kinematic check's first limits (1e-8 below λ; the cycle rule keeping a hinge only for a product above −1e-9 of the largest): a review's 1,422 random space frames (its own LP), and 1,000 development space frames of a new seed; then with 1e-7 and no limit on the cycle rule | first limits: 6 of the 1,422 fail, 3 ending far too low as mechanisms (0.540, 0.840 and 0.972 of the LP; mode gaps −1.15e-8 and −1.12e-8) and 3 cycling to `max_events` on large products; 6 of the 1,000 (5 cycling, one 2.4e-8 low). After: the review's four failing frames within 5.1e-10 against this LP, both kernels (tests); the review's monkeypatch of the same constants: all 1,440 frames of its twelve seeds within 3.6e-7 (the next 2.7e-8); the 1,000: 999 within 6.8e-9, the other 2.4e-8 low (1.9e-8 on SkylakeX: its mode's own kinematic load is 2.7e-8 below the LP, the conditioning of a nearly singular structure), no stop and no warning; the 200, the 500 and the 50 above unchanged |
| P3, post hoc, third step | an independent check's 2,011 random space frames (its own LP, new seeds); then with the bending check of the mode (rejected above q = 1e-12) and the undo of a regular step that leaves equilibrium by more than 1e-6: its six failing frames, and 2,000 development space frames (seeds 20261229 and 20261230), both kernels | before: 4 of the 2,011 ended 2.3e-6 to 4.9e-5 low with no warning (near mechanisms, q about 1e-9; true mechanisms 1.4e-16 to 4.4e-14), and one stopped at `max_events` with a partial load factor 8.6 % above the LP. After: the four within 2e-12 to 4.5e-8 above the LP; that stop and one more frame end as "inexact_mechanism" within 5e-7 of the LP (tests). The 2,000: no ending more than 2.4e-8 below the LP, the largest above 5.0e-8; one frame (dev space 592 of 20261230, 60 members) stops at `max_events`, its message giving the state's residual (3.7e-7 of the loads, λ 5e-7 above the LP); the 500 and the 50 above unchanged |
| P4 | those frames: the loads' work on the mechanism against Σ capacity × \|plastic rotation\|, and the sign of every active hinge's moment × plastic rotation | ≤ 1.5e-11 (gate 1e-8); smallest product −7.5e-13 of the largest (gate −1e-12) |
| P5 | those frames at λ_c: every component within its capacity, every active hinge at it | exceeded by 1.3e-13 at most (gate 1e-9) |
| P6 | the first event against the smallest capacity/\|moment\| of `solve_frame_3d` under the loads, three frames | ≤ 1.1e-15 (gate 1e-12) |
| P7 | an unloading whose collapse load equals the LP's: 500 development frames searched | 326 and 331 of them (Haswell, SkylakeX); one is a test; 17 of the 50 held-out frames unload, and all meet the LP |
| P8 | the span warning: the propped cantilever under uniform q warns at every n; its ratio falls with n | warns at every n; ratio 1.04, 1.04125, 1.00925, 1.0031, 1.00036 for n = 2, 4, 8, 16, 32: **registered, not met** from 2 to 4. Both n put the span hinge at the node L/2 (the best node at both), so the moment diagram at collapse is the same and the stations of n = 4 sample nearer its peak |
| P8 | no warning: the clamped beam at even n, P1's cases, the 50 frames with nodal loads | none |
| P9 | `solve_frame_3d` unchanged: the frame tests, and every static solve's results in them | 312 passed; all 359 solves bitwise equal to the previous engine's, both kernels |
| P11 | the 50 frames at λ_c: the virtual work of the nodal displacements against the members' elastic deformation work and the plastic rotations times the virtual end moments, for the loads and three random virtual load sets | ≤ 3.2e-12 (gate 1e-8) |
| P12 | `plastic_moments`: Z by ∫\|z\| dA on fine strips, T_p by the sand heap's volume on a grid, N_p = σ_y A; the rectangle with b > h too | ≤ 7.2e-7 (gate 1e-6); closed forms ≤ 2e-16 (gate 1e-12) |
| P13 | the L cantilever with a = b warns, measure 2; an axial share of 0.2 warns and 0.1 does not | as stated; the interaction warning fires on 28 of the 50 frames (every space frame and grillage) |
| fault | the sign check before collapse left out: the first of the 500 development frames that then misses the LP | 1.42e-3 too low; 33 of the 500 miss |

Found on development frames and changed before the held-out run: `_factor`'s pivot test alone passed an exactly
singular released portal (13 % too high a collapse load), so the singularity test has the eigenvalue estimate; and
a grid cycled between an unloading and its re-yield at one λ, so the rule for an active set met again was added.
Changed after it (post hoc, from the review above): that eigenvalue estimate also took nearly singular space frames
for mechanisms, too low by up to 3.1e-4, so a mode must pass the kinematic check. Its first limits (1e-8 below λ,
and a limit of −1e-9 on the cycle rule's products) were too tight on a second review's frames and were set to 1e-7
and no limit; `max_events` became a stop in every case, and the ending without a mechanism became
"inexact_mechanism". On a third check's frames a mode passed every check while still bending its members: without
the bending check a result could be low by up to 5e-5 with no warning (4 of 2,011 random space frames). With it,
and with the undo of a regular step that leaves equilibrium, no frame met so far ends more than 2.4e-8 low
without a warning.

Not covered by a gate: distributed loads other than the two uniform ones, the squash-load stop and the axial
warning beyond one column frame (no held-out frame has squash loads), the free-motion branch on its own, and frames
above 3000 free unknowns at a singular step.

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
- material nonlinearity other than first-order plastic hinges at member ends ([Plastic hinges](#plastic-hinges)),
  and transient dynamics (large displacements: see [Geometrically nonlinear statics](#geometrically-nonlinear-statics));
- shear stresses;
- Studio (the [frame documents](../simcase/frame3d.md) run without it).

macOS and Windows are checked by CI, not here.
