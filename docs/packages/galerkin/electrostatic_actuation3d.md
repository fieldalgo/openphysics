# Electrostatic actuation and pull-in in 3D

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatic_actuation3d.md)

[Documentation home](../../README.md)

`galerkin.electrostatic_actuation3d` couples a stiff elastic structure with the electric field around it, in 3D: the deflection at a
voltage, the voltage–displacement curve, the pull-in voltage and the natural frequencies under a voltage. Use it where the field at the sides matters, such as for a beam
narrower than about five gaps; [the 2D engine](electrostatic_actuation.md) leaves that field out. The solid may carry a uniform initial stress,
such as the residual stress of a film.

**It does not judge surface ripples.** A solid so soft that they could give way before pull-in is refused, see [Limits](#limits).

**A model cut at planes of symmetry does not see the structure tilt.** `stable` then means stable within that symmetry, and the result says so in
`symmetry_note`. Check the voltage on the whole structure when it could tilt, twist or bend sideways. The beam below does none of these first: the whole of it has the
same limit as its quarter.

```python
import numpy as np
from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.electrostatic_actuation3d import electrostatic_actuation_path_3d, solve_electrostatic_actuation_3d
from galerkin.mesh3d import box_mesh

# a quarter of a clamped silicon beam, 100 x 10 x 2 um, 2 um above the ground, in a block of air
grid = box_mesh(50e-6, 15e-6, 8e-6, 8, 3, 4)                  # half the length, half the width of the air, height
_, y, z = grid.nodes[grid.tets].mean(axis=1).T
beam = (y < 5e-6) & (z > 2e-6) & (z < 4e-6)
mesh = QuadraticMesh3D(Mesh3D(grid.nodes, grid.tets, regions=np.where(beam, 0, 1), region_names=("solid", "gap"),
                              tagged_faces=grid.tagged_faces))

model = dict(youngs_modulus=169e9, poisson_ratio=0.22, ground="z0", sliding_boundary=("x1", "y0"),     # planes of symmetry
             prescribed_displacement={"x0": (0, 0, 0), "x1": (0, None, None), "y0": (None, 0, None)},
             initial_stress=np.diag([20e6, 0, 0]))             # 20 MPa of tension along the beam
curve = electrostatic_actuation_path_3d(mesh, **model)
curve.stability_limit_electric_potential                      # the usable limit, V: 388.0 on this coarse mesh (about 6 s)
curve.pull_in_electric_potential                              # the voltage maximum, V: the same state here
state = solve_electrostatic_actuation_3d(mesh, electric_potential=[100.0, 200.0], **model)
state.travel, state.electric_force                            # over the gap; N on this quarter
```

## Method

- **Solid:** St. Venant–Kirchhoff on straight-sided ten-node tetrahedra, with the stress `initial_stress` added in the given shape.
- **Field:** P2 potential on the deformed gap, pulled back to the given mesh. A Laplace extension moves the gap with the surface.
- **Coupling:** one discrete potential for both. The force is its exact derivative, the motion of the gap's interior included.
- **Solves:** the solid, the potential and the motion of the gap are factored separately, since one factorization of all of them
  grows too fast in 3D. The coupled Newton step is solved by GMRES with the exact tangent. A solve that does not reach its
  tolerance gives no state: the step is halved, and the curve ends with an error if that does not help.
- **Curve:** pseudo-arc-length steps from V = 0; pull-in is the first maximum of V.
- **Stability:** the lowest eigenvalues of the stiffness, with the field and the gap condensed, relative to the solid without a voltage
  (`lowest_stiffness_ratio`). They are 1 without a voltage and zero where stability is lost. Lanczos iterations find them, and more
  are asked for as long as all that were found are negative.
- **Another branch nearby:** a structure that tilts has a second branch beside its curve. A step in which the limit cannot be located is taken back
  and halved. When the solid leans very slightly from the start, the search can step over to the tilted branch. The limit is then the last stable state that was
  found: 0.3 to 0.9 % low where this was looked at, on the safe side, and dependent on `arc_step`. `lowest_stiffness_ratio` is not zero there; when it is above 1e-3,
  `limit_note` and a RuntimeWarning say so.

## Natural frequencies

`solve_electrostatic_actuation_modes_3d` gives the frequencies of small undamped vibration about the stable static state at each voltage.
The source holds the voltage while the solid vibrates. With the beam above:

```python
from galerkin.electrostatic_actuation3d import solve_electrostatic_actuation_modes_3d

modes = solve_electrostatic_actuation_modes_3d(mesh, mass_density=2330.0, electric_potential=[200.0, 350.0], mode_count=2, **model)
modes.unbiased_frequency                                      # Hz: 1.852e6 and 9.795e6, without a voltage (about 3 s)
modes.frequency                                               # (voltage, mode): 1.769e6 and 9.784e6 at 200 V, 1.447e6 and 9.792e6 at 350 V
```

- The field softens the solid; tension and the stretch of a large deflection stiffen it. The square of the lowest frequency reaches zero
  where stability is lost, except at a limit that was only approached (`limit_note`). In between it need not fall steadily: the beam of T9 has 7.04 MHz at 0 V, 6.89 at 100 V, 7.58 at 200 V and zero
  at 210.8 V.
- `K_c φ = (2πf)² M φ`: `K_c` is the exact tangent of the static problem, with the field and the motion of the gap condensed, `M` the consistent
  mass of the given shape. `K_c` is inverted by conjugate gradients. A second iteration counts the eigenvalues below the
  highest one given, so that a missed mode is noticed.
- `mass_normalized_displacement` holds the modes with unit generalized mass. **A model cut at planes of symmetry has only the modes with that
  symmetry**: the quarter above has no sideways, twisting or antisymmetric bending mode. Model the whole beam to find those.
- `electrical_condition="fixed_charge"` (open circuit) is refused: the frequencies differ and are not computed.

## Inputs

- **`mesh`**: a `QuadraticMesh3D` with two regions, the solid and the gap, sharing their nodes. Boundaries are its `tagged_faces`.
- **`ground`**: the tag or tags of the grounded electrode. The whole surface of the solid on the gap is at the voltage.
- **`prescribed_displacement`**: `{tag: (0 or None, 0 or None, 0 or None)}`, 0 holds the component.
- **`sliding_boundary`**: tags of gap walls across an axis along which the gap's mesh slides: planes of symmetry. The other walls stay.
  Charge and force are then those of the part that is modelled, and stability is judged only for motions with that symmetry (`symmetry_note`).
  A side of the solid held in some directions only brings the same note, since it may be a plane of symmetry too.
- **`initial_stress`** (Pa, tension positive): a symmetric 3 × 3 matrix. Where it does not balance on the free faces, the solid
  deforms before any voltage is applied. That deformation is solved for and is part of every `displacement` and `travel`, the
  first state at 0 V included. A stress that buckles the solid is refused.
- **`maximum_travel`**, **`electric_potential`**, **`arc_step`**: as in 2D. The curve ends at a travel of 0.6 by default. A beam that stretches can pull in
  beyond it (that of T9 at 0.64), and then `pull_in_index` is `None`: raise `maximum_travel`.

`PullInError` is raised for a voltage at or above the limit, `SoftSolidError` for a solid that is too soft, and `ActuationConvergenceError` when the curve
cannot be continued, an iteration for the eigenvalues that does not converge included. Each carries the curve found so far in `path`; it is `None` only when not even
the state without a voltage was found.

## Validation

The criteria were registered before the code. Linux, Python 3.12, one thread.

| Check | Criterion | Result | Verdict |
|---|---|---|---|
| T1, column with a uniform field, without and with a stress along the gap, two meshes | curve and maximum to 1e-9 | within 1e-9 | met |
| T2, residual and tangent against derivatives of the potential | 1e-7, 1e-6; symmetric to 1e-12 | as registered | met |
| T3, a slice held in plane strain against the 2D engine | differences fall, finest ≤ 0.5 % | 3.4, 0.69, 0.14 %; the 2D value itself is about 0.07 % off | met |
| T4, force at a small voltage against `solve_electrostatic_force_3d` | differences fall, finest ≤ 2 % | 8.1, 2.4, 0.85 % | met |
| T5, compression that makes the stiffness singular, against `buckling3d` on the same mesh | 1e-6 | within 1e-6 | met |
| T8, travel at half the maximum against a staggered scikit-fem solve | ≤ 0.5 % | 0.11 %; 0.03 % on a finer mesh | met |
| T6, frequencies without a voltage, three stresses, against `prestressed_modes3d` on the same mesh | 1e-8 | 2e-12 | met |
| T7, the beam of T9 without a voltage against the beam equation, +100, 0, −100 MPa | ≤ 1, 1, 2 % | +0.33, +0.50, +0.97 % | met |
| T9, a published narrow beam, three stresses: frequency without a voltage | ≤ 3 % | +1.3, +0.6, −0.3 % for +100, 0, −100 MPa | met |
| T9, the same: voltage and deflection at pull-in | ≤ 5 % | voltage +2.0, +1.3, +1.0 %; deflection 0.0, +0.3, +2.2 % for +100, 0, −100 MPa | met |
| T10, lowest eigenvalue at the maximum; count of negative ones against a dense solve, also past a second instability | ≤ 1e-3; equal | as registered | met |
| T10, the square of the lowest frequency at the maximum over that without a voltage | ≤ 1e-3 | 1.4e-6 | met |
| T11, lengths 1e-9 to 1 m; a half against the whole (also for the frequencies) | 1e-9; 1e-6 | as registered | met |
| T12, refusals and stalled iterations | typed errors, no state | as registered | met |
| T13, injected faults | all caught | ten of ten; frequencies: nine of nine, one only after a test was added | met |
| T14, one run of the beam of T9 | ≤ 15 min | 33 s on the mesh of T9 (4,845 nodes), 8.1 min on one with half the element size (35,409 nodes, 6 GB) | met |
| T14, all new fast tests together, those of the frequencies included | ≤ 30 s | 51 to 68 s | registered, not met |
| T15, a stress out of balance on a free block | its stretch is in the result | equal to 1e-12 | met |
| T17, layers and beams in the 2D engine, which judges ripples, up to 0.98e-3 of the modulus | pull-in is the limit in each | four of four | met |
| T18, a slice held in plane strain against the 2D engine: lowest frequency over that without a voltage, at 0.5 and 0.9 of the maximum | differences fall, finest ≤ 0.5 % | 0.36, 0.08, 0.02 %; 3.9, 0.91, 0.21 % | met |
| T19, small meshes against a dense solve: six modes at 99.9 % of the maximum, and frequencies that come twice | 1e-8, none missed | as registered | met |
| T20, column in a uniform field at 1900 V: square of the frequency | 1e-7 | 2.3e-8 | met |

- **T14, the tests.** The registered 30 s left too little for the frequencies; those of the curve alone took 28 s when judged. Tests for the tilting plate
  and for a point that is not located came after an independent review. No test was dropped or marked slow to meet the gate.
- **T14, the run, is the time after a change.** The finer mesh first took 17.8 min, over the gate. Another elimination order (nested dissection) brought it down; the voltage is the same to 1e-11.
- **Cost of the frequencies** on the beam of T9: three modes at 0, 100 and 200 V in 31 s; one mode at 0 V on the finer mesh in 88 s and 4 GB.
- **T18 to T20** were registered after the curve was finished and before any code of the frequencies. T20 compares with the exact equation of the
  rod, `k cot(k H)` = field spring over modulus, instead of its P2 discretization, which is stricter.
- **T8, changed after a result.** The first scikit-fem solve took the force from the elements at the surface alone. It agreed within
  0.4 % on the first mesh, by chance: on finer ones it was 0.9 and 1.0 % off. At a sharp edge that force converges very slowly:
  about as the cube root of the element size. It was 1 to 4 % low on the meshes tried. The reference now uses the force of the whole gap; the criterion is the registered one.
- **T9** compares with a computation, not a measurement: R. C. Batra, M. Porfiri, D. Spinello, J. Sound Vib. 309 (2008) 600–612, tables 4 to 6,
  whose own error is not given. Clamped beam 25 × 0.25 × 0.5 µm, gap 1 µm. Halving the elements moves the voltage by 0.10 % (211.01 V without a stress)
  and the frequency by −0.62 % (6.997 MHz).

## Limits

- **Ripples are not judged**, and every result says so (`ripples_note`). `SoftSolidError` is raised when the electric pressure ε V²/(2 g²), in the
  narrowest gap a state can have, exceeds 1e-3 of Young's modulus before a limit is found. Below it, a wave much shorter than the solid is
  thick loses at most 0.4 % of its stiffness to the field: the two balance at 1/(4 (1 − ν²)), at least 0.25, of the modulus.
  This holds for a smooth surface under small strain. **At a sharp edge the field is singular and nothing rules ripples out.**
- **Planes of symmetry hide other motions.** A silicon plate of 12 × 12 × 2 µm on a post of 2 × 2 × 6 µm, 1 µm above the ground, tilts at 1299 V. A quarter of it is stable
  up to the end of its curve at about 3200 V.
- Motions that the mesh does not resolve are not found. Compare two meshes.
- The solid must be a conductor of one material. No contact after pull-in, no dynamics, no stress that varies through the
  thickness (which curls a cantilever), no curved elements, no layered or deformable dielectric.
- Frequencies are undamped, for a fixed voltage, and those of the modelled part. The motion of air is not included.
- Large travel can fold the gap's mesh near a sharp edge. The curve then ends with `ActuationConvergenceError` and what was found.
- Not verified: macOS, Windows, installed wheels.
