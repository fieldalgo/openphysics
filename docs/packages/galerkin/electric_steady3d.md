# Steady 3D DC electric conduction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electric_steady3d.md)

`galerkin.electric3d.solve_steady_electric_3d` solves
∇·J = 0, J = σE, and E = −∇V on conforming linear tetrahedra in SI units.
Pass a [Mesh3D](mesh3d_format.md) with metre coordinates and tagged exterior
faces. Conductivity is in S/m and must be finite and positive. Pass a scalar,
a mapping with one scalar per `mesh.region_names` entry, or a (T,) array in
the exact order of `mesh.tets`. Conductivity is constant within each element.

Prescribe scalar voltages with `{exterior_face_tag: voltage}`. Terminal node
sets must be disjoint, and every connected component must contain a terminal.
All other exterior faces have natural zero normal current. This initial API
uses NumPy and SciPy with isotropic materials and voltage boundaries.

```python
from galerkin import box_mesh
from galerkin.electric3d import solve_steady_electric_3d
from galerkin.thermal3d import solve_steady_heat_3d

mesh = box_mesh(0.4, 0.2, 0.3, 4, 2, 2)
electric = solve_steady_electric_3d(
    mesh, electrical_conductivity=8.0,
    prescribed_electric_potential={"x0": 6.0, "x1": 1.0},
)
thermal = solve_steady_heat_3d(
    mesh, thermal_conductivity=4.0,
    prescribed_temperature={int(i): 300.0 for i in mesh.boundary["x0"]},
    heat_source_density=electric.joule_power_density,
)
```

| Result | Shape and SI unit |
|---|---|
| `electric_potential` | (N,) V in node order |
| `electric_field`, `current_density` | (T, 3) V/m and A/m² |
| `electrical_conductivity`, `joule_power_density` | (T,) S/m and W/m³ |
| `inward_current` | Face tag → A, positive into the body |
| `joule_power`, `inward_electric_power` | W integrated over the volume and W supplied by the terminals |

A system of up to 10,000 free potentials, and a larger one whose factorization is quick, is factorized as a symmetric positive definite one (the ordering of
the 3D heat and electrostatic solves), and any other is [solved by iteration](#solving-by-iteration). Factorized, a `joule.steady3d` document of
73,955 nodes takes about 20 s and 1.1 GiB on one thread, and the work grows roughly with the square of the node count.

### Conductors that no terminal touches

Inside a good conductor in a poor medium the potential differences are smaller than the rounding of the potential, and a current or a
power computed from the potential loses its digits. When the free residual or the power balance refuses such a solution, it is corrected with the
same factor from the residual of the potential differences. The corrections are kept apart from the potential, and the field, the currents and the
power come from the differences of all of them. A solution that passes the checks is returned as it is.

A conductor in an insulator needs more. Its potential is set by the current that crosses the insulator, whose net value over the conductor's
surface must be zero, and beside a conductor that carries current no residual sees that value: at a ratio of 1e16 the factorization takes any
potential for it. So each conductor that no terminal touches, with all that touches it poorer by at least 1e3, is also checked by itself, whatever lies elsewhere. Where its net current exceeds 1e-8 of the sum of the magnitudes that
cross its surface, its potential is solved for from those currents, with a second factor. The same is done
where conductivities differ by more than 1e8 and, in some connected part of one material, the rounding of the potential would make more than
1e-8 of the field. It ends when a round changes the field in every part by at most 1e-11 (1e-7 in thin elements, where rounding stops it earlier); else the problem is refused. An iteration leaves
these problems to the factorization.

Until 2026-12-25 this error went unsaid: a copper core in plastic in copper had a field in the plastic wrong by any factor. Against references in extended precision, on 8,600 random problems (ratios up to
1e17, layers as thin as 1e-6 of the others, conductors in conductors, both iterations), 386 fields were wrong by more than 1e-6 in some part
without a word and 278 problems were refused; now one field is, and none is refused. A cube, two cubes, a plate and a cube off the middle inside a cube of 6, 12 and 18 elements an edge are solved at every ratio
from 1e13 to 1e300, with potentials and terminal currents within 3e-12 of the limit of an infinitely good conductor.

A solve that meets this takes 2.5 to 3.5 times as long with one conductor, 5 to 10 times with about a hundred, and 1.7 to 2.1 times the memory. The others keep their bits,
and their time within 1.1 times.

The memory of a solve that is not corrected was to stay within 1.10 times (registered 2026-12-24): with 343 conductors it is 1.11 times. **Registered, not met.**

The cause is that the conductances across the surface of every conductor are held beside the potential.

**Limits.** Up to a ratio of 1e8 the field is not looked at in this way unless one such conductor lies in another: the one wrong field left in these problems is 1.2e-6 at a ratio of 3e7. Beside
layers 1e-5 as thin as the others it can be more: 1.5e-4 in one material at a ratio of 1e6, which is 6e-7 of the largest field. Beyond 1e8, too, three fields of 1,723 other problems, all beside such layers, were wrong by up to 1.2e-5 without a word. In a layer 1e-7 as thin as
the others the current density is wrong by 2e-5 at a ratio of 1e8, and larger ratios are refused. A conductor in a conductor in a conductor, each in an insulator of
1e-40, is refused: the current of the innermost is 1e-80 of the outermost's.

The current density inside a good conductor can be lost where the potential, the terminal currents and the power are right, when that conductor carries
too small a part of the power for the balance to see it. So the net current of the elements is also computed at every node that no terminal holds. Where it
exceeds 1e-10 of the largest sum of magnitudes at a node, the solution is corrected in the same way. Until 2026-12-24 this error went unsaid: of 1,998 random boxes with ratios
up to 1e14, 45 had a current density wrong by more than 1e-6, 6 by more than 10 % and the worst by a factor of 4, and in layers in series it reached a factor of 200. Now the boxes are within
2e-10 of the reference and the 3,000 problems within 1e-7. In three equal layers in series, where the exact current density is known, it is within 1e-12 at a ratio of 1e26.

### Solving by iteration

A system of more than 10,000 free potentials is solved by conjugate gradients, with the
[acceptance test](thermal3d.md#optional-amg-preconditioner) of the steady heat solve: a correction on the recomputed residual of at most 1e-10 of the largest
potential difference. When it is not accepted, or the free residual or the power balance refuses its result, the system is
factorized and that decides, with the refusals of the factorization. `solver_path` of the result says what was done.

`preconditioner` chooses. `"diagonal"` and `"amg"` always try the iteration above 10,000 free potentials, whatever the shape of the mesh; `"amg"` needs PyAMG
(`pip install "galerkin[amg]"`). Without it (`None`) the preconditioner is the diagonal, and the iteration is tried only where the factorization would take
longer: a sheet or a wire, straight, coiled or folded, is factorized quickly and takes many iterations, and so does a problem of many terminals.
Which it is, is counted on the graph of the matrix, the nodes and the edges that join them:

- The factorization's work is W = Σ s (s + b)², over separators of s nodes that cut the mesh into ever smaller parts, down to 1/64 of the nodes, where b counts
  the nodes of earlier separators that the part touches. A separator is the smallest set of nodes at one distance, in edges, from an end of the part,
  among those that leave a fifth of it on either side.
- The iteration's work is the entries of the matrix, times the largest such distance H, times the solves: one for the potential, and one for every
  terminal away from the reference potential ([below](#terminal-currents-and-power)).
- The iteration is tried where W is at least 25 times that product.

These are whole numbers that depend on the mesh and the terminals only, so a problem is solved the same way on every machine, however the body is turned or
scaled. Counting them takes up to 0.4 s for 180,000 nodes, mostly less than a tenth of the factorization. The conductivities and the shape of the elements are not looked at.
Each solve of a conductivity that follows the temperature, or of a time interval, is decided by itself, since no factorization is reused between
them. A thin body that is factorized keeps the memory of the factorization; give `preconditioner` to save it (161,604 nodes of a 200 × 200 × 3 sheet: 5.6 s and
0.6 GiB factorized, 12 s and 0.1 GiB iterated).

Until 2026-12-31 `None` factorized at every size. Answers of large problems changed by rounding: by at most 1.1e-11 of the voltage and
5.5e-12 of the largest current on 60 problems of 15,600 to 35,900 nodes (conductivity ratios up to 1e12, conductors in insulators and without a terminal,
thin layers, up to 10 terminals), and none is refused that was solved. Boxes of the given numbers of elements, one thread of a 4-core Linux x86-64 machine,
the median of three runs of the electric solve and its process's peak memory:

| Elements | Nodes | Terminals | Factorized | Default |
|---|---|---|---|---|
| 36 × 36 × 36, two metals | 50,653 | 2 | 8.4 s, 777 MiB | 1.5 s, 199 MiB |
| 110 × 25 × 25 | 75,036 | 2 | 10.1 s, 1129 MiB | 2.5 s, 227 MiB |
| 56 × 56 × 16, ratio 1e6 | 55,233 | 2 | 7.5 s, 838 MiB | 2.1 s, 203 MiB |
| 70 × 50 × 10 | 39,831 | 2 | 3.0 s, 427 MiB | 1.3 s, 180 MiB |
| 36 × 36 × 36 | 50,653 | 10 | 8.9 s, 793 MiB | 4.4 s, 201 MiB |
| 36 × 36 × 36 | 50,653 | 37 | 11.1 s, 799 MiB | factorized |
| 250 × 40 × 6 | 72,037 | 2 | 2.9 s, 515 MiB | factorized |
| 160 × 120 × 3 | 77,924 | 2 | 2.0 s, 410 MiB | factorized |
| 500 × 10 × 10 | 60,621 | 2 | 1.5 s, 354 MiB | factorized |

On 29 further bodies of 27,500 to 236,000 nodes (coils, folded wires and sheets, hollow boxes, perforated plates, heat sinks, separate pieces, blocks) 14 were
iterated. 13 of them took at most 1.2 times as long as the factorization, 8 at most 0.6 times. The other one, a heat sink with fins two elements thick, took 2.2 s in place
of 1.4 s, beyond the limit of 1.3 times that had been set.

An open lattice, wires two or three elements thick crossing in all three directions, is slower too, by 1.2 to 2.1 times: with wires 3 thick and 10 apart, 1.0 to 2.2 s at 41,600
nodes and 9.0 to 13.3 s at 174,080. No argument and no key of a document asks for the factorization of a large problem that the default iterates.

A problem whose iteration is not accepted pays for both. The default tried it on 40 of the 60 above and left 9 of them to the factorization, with a floating
conductor in an insulator, a layer down to 1/1,000 of an element thin or, once, 10 terminals. They took 1.1 to 1.8 times as long as the factorization alone (0.4 to 1.2 s more) and
at most 4 % more memory.

### Terminal currents and power

The solver sums reactions from the assembled stiffness matrix at each terminal.
The supplied power is Σ Vₖ Iₖ, computed relative to a voltage datum per connected
component to avoid cancellation under a common voltage shift. A terminal away
from that datum takes its reaction from a second solve with the datum at the
terminal itself, which reuses the factorization: a good conductor held far from
the datum stores potentials near its terminal value, and once a poor conductor in
series carries a tiny current, the drop I R across the good conductor is below
their resolution, so a reaction summed from them keeps a rounding floor of about
ε Σ|K||V|. The potential, the fields and the Joule power density are those of
the first solve. For each
tetrahedron the dissipated power density is J·E. All element values follow
`mesh.tets` in its original order, and their volume-weighted sum is
`joule_power`. The heat solver accepts that array directly on the same mesh.
Re-solve the electric problem after changing the geometry or reordering elements.
For a complete run with a convection-cooled terminal, see the
[3D Joule heating example](../../../examples/galerkin/joule_heating_3d.py).
The transfer is one-way and the electrical conductivity is independent of temperature.

## Temperature-dependent material evaluation

The coupled solver can use the existing
`galerkin.temperature_joule_heating.ConductivityModel`, alone or mixed with
constant conductivities in a named-region mapping. For each material law, all
nodes of its tetrahedra must lie inside the model's inclusive Kelvin range.
The callback receives the arithmetic mean of the four nodal temperatures of
each tetrahedron and returns one finite positive S/m value per mean.
The steady DC solve uses the resulting conductivity array for one voltage
state. The transient coupling determines when to sample voltage and temperature.
For an isolated conductor at fixed voltage, greater resistance means lower
total Joule power. Terminal current is positive into the conductor, and the
element source J·E in W/m³ is nonnegative.

## Validation

- The [3D coupling regression](../../../tests/galerkin/test_joule_heating_3d_coupling.py)
  uses a 20 mm bar with two equally long layers, conductivities 1 and 3 S/m,
  thermal conductivities 1 and 2 W/(m K), and a 10 × 10 mm cross-section.
  A 2 V drop gives 15 mA and 0.030 W. One end rejects heat to 300 K with
  h = 100 W/(m² K), giving an analytical peak of 305.4375 K at the insulated end.
  The test checks local source values in both materials, independent integration
  at the cooled face, and temperature at nodes and element centroids across three meshes.
- The [scikit-fem coupling comparison](../../../tests/galerkin/test_crosscheck_skfem_joule_heating_3d.py)
  uses an electrode covering half an end face. Each solver independently computes the
  voltage, the heat source and the temperature rise. The relative tolerance for those
  fields, terminal power, volume heating and convective cooling is 10⁻⁹.

- A 0.4 m × 0.2 m × 0.3 m bar with σ = 8 S/m and ΔV = 5 V has
  R = L/(σA) = 5/6 Ω, 6 A through the bar, and 30 W dissipated. Three
  mesh resolutions check the linear voltage and constant E, J and J·E.
- Two serial slabs with lengths 0.1 m and 0.3 m and conductivities 2 and
  8 S/m check the piecewise linear voltage and continuous normal current.
  The test reverses tetrahedron order and checks that the heat solver
  consumes each J·E value in that order and generates the terminal power.
- A graded bar with σ(x) = 2 + x (x in metres from 0 to 1) checks the
  converging current against the logarithmic resistance. Doubling the
  number of midpoint-sampled material slabs gives second-order convergence.
- scikit-fem assembles and solves an independent P1 model on the same
  tetrahedra with a two-material checkerboard and nonzero transverse field.
  It independently selects the regions and terminal nodes from coordinates.
  The gate is 10⁻¹⁰ global relative difference for V, E, J, J·E, both
  terminal currents and both integrated powers.

- A fixed-voltage two-layer resistor with a temperature-dependent heater and a constant lead is checked at three temperatures and three spatial refinements against the series resistance, piecewise voltage, and local J·E.
