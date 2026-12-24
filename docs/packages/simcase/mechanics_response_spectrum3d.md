# Peak response of a 3D component to a design spectrum (`mechanics.response_spectrum3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_response_spectrum3d.md)

[Documentation home](../../README.md)

`mechanics.response_spectrum3d` estimates the peak displacement, stress, support reaction and base shear of
one supported `3d` component whose supports are shaken by an earthquake or a shock, given as a design response
spectrum. The lowest natural modes each respond with the spectrum value at their frequency, and the modal
peaks are combined by SRSS or CQC. The solve is
[`galerkin.response_spectrum3d.solve_response_spectrum_3d`](../galerkin/response_spectrum3d.md), which holds
the method and its limits. Geometry, mesh routes, boundary names, supports and materials are those of
[`mechanics.modes3d`](mechanics_modes3d.md). Studio does not open this type.

```json
{
  "openphysics": "0.3",
  "name": "Cantilever, response spectrum",
  "geometry": {"version": 1, "components": {"beam": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 100},
    "background": {"material": "steel"}}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7800 kg/m^3"}},
  "physics": {"quake": {
    "type": "mechanics.response_spectrum3d",
    "supports": {"x0": "fixed"},
    "excitation_direction": [0, 1, 0],
    "design_spectrum": {
      "modal_damping_ratio": 0.05,
      "period": {"unit": "s", "values": [0.0001, 0.01, 0.03, 0.5, 4.0]},
      "spectral_acceleration": {"unit": "m/s^2", "values": [3.0, 3.0, 7.5, 7.5, 0.9]}},
    "mode_count": 8,
    "combination": "cqc",
    "zero_period_acceleration": "3 m/s^2",
    "rigid_response": "lindley_yow",
    "element_order": 2}},
  "mesh": {"element_size": "20 mm"}
}
```

The box above needs `meshloom`, the 3D mesher that is built from source. A plain box also runs without it, written as
[one `layers` feature](../../capabilities.md#3d-shapes-that-need-meshloom); the support `x0` is then named `left`.

```sh
python -m simcase example response_spectrum_cantilever -o cantilever.json
python -m simcase run cantilever.json
```

```python
from simcase import Document, run
result = run(Document.load("cantilever.json"))
result.frequency                          # (8,) Hz
result.cumulative_effective_mass_ratio    # (8,) share of the mass the modes carry
result.displacement                       # (N, 3) m, combined peaks, relative to the base
result.base_shear                         # (3,) N
```

**The example's mesh is coarse, so the run warns** ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)), and `simcase run --strict` exits 3. It has 2 elements across the beam; at 7 mm it still has fewer than 6 and takes over 30 s.

The spectrum values are for illustration only.
The run takes about 4 s on ten-node tetrahedra ([element
order](#element-order)).

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in `mechanics.modes3d` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`; this key or `prescribed_displacement` is required. Every held component moves with the base |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: components held at zero [one by one](mechanics_modes3d.md#holding-single-components) |
| `physics.<name>.mode_count` | required: how many of the lowest modes, 1 to 100 |
| `physics.<name>.excitation_direction` | required: three bare numbers, the direction the base moves in; normalized |
| `physics.<name>.design_spectrum.modal_damping_ratio` | required: the damping the spectrum was made for, between 0 and 1; every mode is taken at it |
| `physics.<name>.design_spectrum.frequency` or `.period` | exactly one: at least two breakpoints, strictly increasing and above 0, `{"unit": "Hz", "values": […]}` or `{"unit": "s", …}` |
| `physics.<name>.design_spectrum.spectral_acceleration` or `.spectral_displacement` | exactly one: the pseudo-acceleration Sa or the displacement Sd at each breakpoint, above 0 |
| `physics.<name>.combination` | required: `"cqc"` or `"srss"` |
| `physics.<name>.zero_period_acceleration` | optional, such as `"3 m/s^2"`: adds the static response of the mass the modes leave out. Absent: no correction |
| `physics.<name>.rigid_response` | optional, `"lindley_yow"`: adds the parts of the modes that move with the base, and the mass the modes leave out, with their signs ([rigid modes](#keys)). It needs `zero_period_acceleration` above 0. Absent: `combination` alone |
| `physics.<name>.accept` | `{"W-MODES-INCOMPLETE": "reason"}`, `{"W-CLOSE-MODES": "reason"}`, `{"W-RIGID-MODES": "reason"}`: acknowledges a warning below; `W-P1-LOCKING`, of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), likewise |
| `physics.<name>.element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra, which do not lock in bending; [element order](#element-order)) |
| `mesh.element_size` | required |

A spectrum given in multiples of standard gravity is multiplied by 9.80665 to give m/s²: `g` is the gram here, so
`{"unit": "g", …}` is refused.

Between breakpoints the spectrum is a straight line on log-log axes. It is not extended: a mode outside the
breakpoints is refused after the eigenvalue solve (`E-DOMAIN` at `design_spectrum`), with the mode's number
and frequency.

The keys are checked before any solve. Both or neither of a pair, lists of different lengths, a zero
direction and a damping ratio of 0 or 1 are refused at their path. Loads (`traction`, `gauge_pressure`,
`body_force_density`, …) are refused by name: the type shakes the supports and takes no load on the body. So
are the spectrum's keys written outside `design_spectrum`, Rayleigh damping and a power spectral density.

**Too few modes.** When the modes carry less than 90 % of the total mass and
`zero_period_acceleration` is absent or 0, the run warns with `W-MODES-INCOMPLETE`: the peaks can be too small. Ask more
modes or give the zero-period acceleration. With `--strict` the unacknowledged warning gives exit code 3.
The total mass includes the mass at the supports, which no mode carries, so a coarse mesh lowers the share.

A `zero_period_acceleration` corrects only for modes that move with the base. When it could matter, the run looks for the next
mode too, one more eigenvalue solve. Where the spectrum from that mode on is still above the zero-period acceleration, it also warns with `W-MODES-INCOMPLETE` when
those modes could raise a largest displacement, stress or base shear by more than 5 %. The number is an upper bound: it takes
all the missing mass at the highest value of the spectrum from there on. Ask modes up to where the spectrum comes down. An axially shaken steel bar,
500 × 50 × 30 mm, came out 80 to 84 % too small with 1 to 6 modes, without a word, before this check (2026-12-24).
The largest stress of each part and the force on each support were compared with those of all the modes on 1080 random small bodies with a light or slender part:
among 3099 runs without this warning and without `W-RIGID-MODES`, 2 were off by more than 10 %, at most 16 %.

**Close modes.** SRSS takes the peaks of the modes as unrelated. Where natural frequencies lie close together, as the two
bending modes of a square section, they are not. With `"srss"` the run forms CQC of the same modes too, and warns with
`W-CLOSE-MODES` when it changes a largest displacement, stress or base shear by more than 5 %. The result stays SRSS. Use `"cqc"`.

**Rigid modes.** Above the peak of the spectrum a mode moves partly with the base, and the more so the closer the spectrum is to the
zero-period acceleration. Those parts of all the modes and the missing mass come together, but SRSS and CQC take them as
unrelated and mostly come out too small. The run warns with `W-RIGID-MODES` when adding them with their signs changes a largest
displacement, stress or base shear by more than 5 %. The result is unchanged. Set `rigid_response: "lindley_yow"`: it adds them so
(Lindley and Yow, as in NRC Regulatory Guide 1.92; [method](../galerkin/response_spectrum3d.md#method)), and the warning goes. Without
a zero-period acceleration above 0 the key is refused, because the part of a mode that moves with the base is measured against it.

The example of this page has a base shear of 176.5 N with the key and 153.1 N without. Against time histories 402 of 564 runs with
two flat design spectra came out more than 10 % too small without the key, and 16 with it; none more than 10 % too large. What the
key does not cover are several modes far below the peak, under about a third of its frequency: 87 of 320 such runs with three other
spectra stayed more than 10 % too small, up to 27 %, 65 of them without a warning
([measurements](../galerkin/response_spectrum3d.md#validation)).

## Element order

`element_order: 2` solves on galerkin's ten-node `QuadraticMesh3D` of the mesh. A support then holds every vertex and
edge node of its faces. Nodal arrays are on every ten-node dof, `tetrahedra` is (T, 10), stresses are the volume mean of
each tetrahedron, the layout is `response-spectrum3d-p2-node-tet-regions-v1`, and the summary adds `element_order` and `mesh.quadratic_nodes`. Absent
or `1`, a document runs as before, to the bit.

The size bound is 76,000 displacement unknowns: a compact cube of 75,141 peaks at 3,548 MiB, under the 4 GiB line of the
bound (one BLAS thread, 4-core 15 GiB Linux container, 2026-12-24). How wide elements may be against the thickness is on
the [harmonic page](mechanics_harmonic3d.md#element-order).

## Results

The result format is `mechanics.response_spectrum3d-result-v1`, layout
`response-spectrum3d-p1-node-tet-regions-v1`. `fields.npz` holds the mesh, the held components and every
array of the engine's result, unchanged. The names are the engine's, except `frequency` (`natural_frequency`)
and the `missing_mass_` arrays (`residual_`):

- per mode: `frequency`, `participation_factor`, `effective_mass`, `effective_mass_ratio`,
  `cumulative_effective_mass_ratio`, `spectral_acceleration`, `modal_coordinate`, `modal_displacement`
  (n, N, 3), `modal_stress` (n, T, 3, 3), `modal_reaction_force` (n, N, 3), `modal_base_shear` (n, 3);
- combined: `displacement` (N, 3), `stress` (T, 3, 3), `reaction_force` (N, 3), `base_shear` (3,);
- with a zero-period acceleration, the missing-mass part `missing_mass_displacement`, `missing_mass_stress`,
  `missing_mass_reaction_force`, `missing_mass_base_shear`;
- with `rigid_response`, `rigid_response_coefficient` (n,), the share of each mode that moves with the base.

`summary.json` has the envelope, field maps, route, regions, materials, mesh and supports of the 3D mechanics
types, the spectrum and choices as read, and:

| Summary key | Meaning |
|---|---|
| `modes` | per mode: frequency, participation factor, effective mass and its ratio, the cumulative ratio, Sa, and with `rigid_response` the share that moves with the base |
| `total_mass`, `all_mode_effective_mass`, `missing_mass` | kg: the body, what every mode together would carry, and the part of it the modes leave out |
| `peak_displacement_by_axis` | per axis: the largest combined displacement, its node and position |
| `peak_stress_by_component` | on xx, yy, zz, yz, xz, xy: the largest combined stress in Pa, its tetrahedron and centroid |
| `base_shear` | N, per axis |

The combined values are peaks without a sign, taken component by component. They do not happen together, so no
displacement norm and no von Mises stress is formed from them.

A run and the direct engine call on the same mesh give identical arrays.
`simcase.solve_response_spectrum3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_response_spectrum3d` refuses what `run` refuses before the solve. Export to other formats
refuses this layout; read `fields.npz`.

## Validation

In these checks "the example" is on a 25 mm mesh, as when they were registered.

`tests/simcase/test_mechanics_response_spectrum3d.py` holds the checks fixed before implementation
(2026-12-23). Measured on Linux, Python 3.12, one OpenBLAS thread, with the Haswell and SkylakeX kernels; both
give the same verdicts. All are met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B1–B3 | The example through `simcase.run`, on an existing mesh, on its read-back and as saved, against `solve_response_spectrum_3d` called with SI inputs written in the test | every array identical, with dtype and shape | identical |
| RS1 | Peaks combined in the test from the modes of a `mechanics.modes3d` document: its own consistent mass matrix, participation factors, log-log spectrum, SRSS and CQC double sum | 1e-9 of the largest value | ≤ 2.8e-15 |
| RS2 | Effective-mass ratios of the first three bending modes of the beam (ν = 0) at 12.5 mm, against Euler–Bernoulli 0.6131, 0.1883, 0.0647 | 0.5, 1.5, 2.5 % | 0.06, 0.38, 1.16 % |
| RS3 | Mode 1 of RS2 at 50, 25, 12.5 mm | the error's size falls | −0.51, −0.20, +0.06 % |
| U1 | The example in m, Pa, ms and mm/s² | 1e-9 | identical |
| W1 | Less than 90 % of the mass, with and without the correction, and more than 90 % | the warning only without the correction and below 90 % | passes |

RS3's error changes sign at the finest mesh: the solid is not the beam (L/h = 20), so its limit is not
exactly zero. Eight deliberate mistakes each make the test file fail: the period read as a frequency, Sd read
as Sa, the combination, the zero-period acceleration, the direction or the damping ignored, and the warning
given always or never.

The engine's own validation, with the one registered criterion it misses, is in
[Response spectrum analysis](../galerkin/response_spectrum3d.md#validation).

At `element_order: 2` (registered 2026-12-23 before the code; `tests/galerkin/test_structural_time_and_base_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| O1, O2 | as for [`mechanics.harmonic3d`](mechanics_harmonic3d.md#validation) | SHA-256 identical | identical |
| R1 | frequencies, effective masses and combined peak displacements against a hand superposition of the ten-node modes | 1e-8 | 2.9e-11 |
| R2 | base excitation: the effective masses of all modes of a small mesh against rᵀM_f M_ff⁻¹ M_fᵀr | 1e-8 | 5.6e-16 |

## Limitations

- One direction per document. Combine directions yourself (SRSS or 100-30-30).
- With several modes below about a third of the frequency of the spectrum's peak, the peaks can be more than 10 % too small with
  every setting and without a warning (up to 25 % with every mode that matters). SRSS and CQC take the largest value of a sum of slow
  and fast modes as no further above its root mean square than those of the modes; it is. Measured with made ground motions, not with
  recorded ones ([limits of the engine](../galerkin/response_spectrum3d.md#limits)).
- One damping ratio, that of the spectrum. No building-code spectrum shapes: give the breakpoints.
- Linear tetrahedra (`element_order: 1`) are stiff in bending, and the run warns of it ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)); see the [measurements of
  `mechanics.modes3d`](mechanics_modes3d.md#limitations). On the example, against the Euler–Bernoulli beam (40.90 Hz;
  the stress of its first mode at the support for the same deflection is 2.60 MPa):

  | Elements | f₁ | Largest peak displacement | Largest peak stress component | Run time |
  |---|---|---|---|---|
  | linear, 25 mm | 50.44 Hz | 82.4 µm | 1.99 MPa | 1 s |
  | linear, 7.3 mm | 42.04 Hz | 138.1 µm | 3.58 MPa | 25 s |
  | ten-node, 20 mm (the example) | 41.02 Hz | 148.1 µm | 2.62 MPa | 4 s |

  The largest stress is at the edge of the clamped face, where it is singular: with a Poisson's ratio above 0 it grows without
  end as the elements shrink, about as size^-0.3 (2.06, 2.49, 2.62 and 2.67 MPa on 40, 25, 20 and 16.7 mm). Read a stress away
  from the clamp: beyond 5 % of the length it moves by 0.3 % from 20 to 16.7 mm (2.22 and 2.23 MPa).
- The size bound is 100,000 displacement unknowns (76,000 at `element_order: 2`), and 50,000,000 values in the per-mode arrays.
- Parts a few micrometres across: the eigenvalue solve converges less well than on larger parts.
- Headless only: Studio does not open this type. No multiphysics coupling.
- Verified on Linux.
