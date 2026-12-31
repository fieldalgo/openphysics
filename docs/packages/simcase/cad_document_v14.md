# CAD document version 14: temperature-dependent materials and coupled solves

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v14.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 13](cad_document_v13.md) · [Version 15](cad_document_v15.md) · [Version 11](cad_document_v11.md) · [Version 10](cad_document_v10.md)

**Status: contract, implemented.** This page is the contract for stage 7b of Studio CAD: physics that
couple through temperature. Studio and the CAD worker read and validate version 14 and upgrade it to the
current version. All 19 cases registered for it in the
[coupled physics acceptance corpus](cad_coupling_acceptance.md) are wired and run. The questions of
section 14 were answered by the user (Q1 to Q3). A later change may amend this page. The amending change must edit this page, its Korean counterpart
and the affected tests together.

Version 14 extends [version 13](cad_document_v13.md). Where this page does not restate a rule, the
version 13 section applies unchanged, and through it versions 12 to 4. Version 14 adds:

- **temperature tables** for three material properties: `electrical_conductivity`, `young_modulus` and
  `thermal_expansion` may be given as a table of values against temperature, linear between its points
  (section 4);
- **two-way electro-thermal coupling**: a `joule` study whose conducting bodies have a conductivity
  table solves the electric and the heat problem together by fixed-point (Picard) iteration, with a
  convergence test, an iteration limit and a refusal (section 9);
- **temperature-dependent thermo-elasticity**: a `thermo_structural` study evaluates `young_modulus`
  and `thermal_expansion` at each tetrahedron's temperature (section 9);
- **coupled thermo-elasticity (structure → heat)**: a `thermo_structural` study over a transient heat
  study may set `coupling.thermoelastic`, so that the heat equation takes the quasi-static thermoelastic
  heat `−T₀ β tr(ε̇)` and heat and structure are solved together in every interval (section 9); in a
  steady or static study the term is zero and nothing changes;
- the **iteration history** in the records of coupled runs, and the rule that a document without a
  table gives the same records as version 13 (section 10).

Not in this version (section 14): temperature tables for `thermal_conductivity`, `density`,
`specific_heat` and `poisson_ratio`; tables against any variable other than temperature; Newton's
method for the coupled solve; contact conductance that depends on pressure and heat transfer across a
gap that opens or closes (they need contact mechanics first, section 14); solving the heat on the
deformed geometry; inertia (elastic waves); large deformation; plasticity and creep; sweeps of table
points.

**Why a new version.** A version 13 reader refuses a property that is an object, not a number, with
`CAD_SCHEMA`, and a coupled `joule` run means more than a version 13 run of the same document. So a
document with a table cannot be a version 13 file. Changing what version 13 means is not allowed once it
lands. A version 14 file is refused by version 13 readers with `CAD_VERSION_NEWER`. The upgrade from
version 13 changes only the version; a document without a table means what it meant before, and gives
the same records (section 10).

## 1. Document

The document shape of version 13, part document or assembly, with `version` 14. A material property
that takes a table (section 4) holds either a number, as before, or a table object:

```json
{"id": "mat4", "name": "Doped silicon", "thermal_conductivity": 150, "density": 2330,
 "specific_heat": 700,
 "electrical_conductivity": {"kelvin": [250, 300, 400, 500], "values": [1200, 1000, 760, 610]},
 "young_modulus": 1.69e11, "poisson_ratio": 0.22,
 "thermal_expansion": {"kelvin": [250, 500], "values": [2.2e-6, 3.4e-6]}}
```

A `joule` study may carry `coupling` (section 5):

```json
{"id": "study9", "name": "Heater at 5 V", "kind": "joule",
 "coupling": {"tolerance_k": 1e-6, "iterations": 50, "relaxation": 1}}
```

and a `thermo_structural` study over a transient heat study may couple back:

```json
{"id": "study11", "name": "Quench", "kind": "thermo_structural", "reference_kelvin": 293.15,
 "heat": "study10", "coupling": {"thermoelastic": true}}
```

## 2. Identifiers

Unchanged.

## 3. Units

Temperatures in tables are kelvin, and table values are in the property's unit of versions 10 and 11
(S/m, Pa, 1/K). A length-unit change leaves tables unchanged. Studio may show temperatures in °C as it
shows other temperatures; the document stores kelvin.

| Field | Unit | Range |
|---|---|---|
| `kelvin` entries | K | [1, 5000], strictly increasing |
| `values` of `electrical_conductivity` | S/m | as the number of version 10: (0, 10⁹] |
| `values` of `young_modulus` | Pa | (0, 10¹³] |
| `values` of `thermal_expansion` | 1/K | [−10⁻⁴, 10⁻³] |
| `coupling.tolerance_k` | K | [10⁻¹², 1] |
| `coupling.iterations` | 1 | whole number in [1, 200] |
| `coupling.relaxation` | 1 | (0, 1] |

## 4. Materials

**Temperature tables.** `electrical_conductivity`, `young_modulus` and `thermal_expansion` take either
a number (versions 10 and 11) or `{"kelvin": [...], "values": [...]}`, exactly these keys in this order:
two to 64 temperatures, strictly increasing, and as many values, each in the property's range (section
3). Between two points the property is linear in T; a table of two points is a straight line. Any other
property given as an object is refused with `CAD_SCHEMA` at its path. A table that breaks these rules is
refused, the first fault in this order, at these paths (P the property's path, such as
`/materials/0/electrical_conductivity`):

1. `CAD_SCHEMA` at P: a key missing or unknown, the keys out of order, a list that is not a list, fewer
   than 2 or more than 64 temperatures, or as many values as temperatures not given;
2. `CAD_SCHEMA` at `P/kelvin/<k>` or `P/values/<k>`: an entry that is not a finite number (first k);
3. `CAD_RANGE` at `P/kelvin/<k>`: a temperature outside [1, 5000] K (first k);
4. `CAD_SCHEMA` at `P/kelvin/<k>`: a temperature not above the one before it (k the later of the two);
5. `CAD_RANGE` at `P/values/<k>`: a value outside the property's range (first k).

Studio and the worker give the same code and path.

**Outside the table.** A property is evaluated only within its table: a temperature below the first or
above the last point is refused with `CAD_MATERIAL_RANGE` (section 11), naming the material, the
property, the body, the temperature found and the table's range. Nothing is extrapolated or held at the
end value (question Q3, the user's answer). A user who wants a constant beyond a point writes a last point
with the same value.

**Where a table is evaluated.** On the P1 mesh, at each tetrahedron's mean nodal temperature, as
galerkin evaluates its conductivity models (`galerkin.temperature_joule_heating.ConductivityModel`). For
`thermal_expansion`, the thermal strain is the integral of the table, not the product of a value and a
temperature difference (section 9).

**Assemblies.** Materials and body entries are those of version 13; a table applies wherever its
material is assigned, part-level default or instance body alike.

**What needs a temperature.** A table is used only where a solve gives a temperature: in a `joule` study
(`electrical_conductivity`) and in a `thermo_structural` study (`young_modulus`, `thermal_expansion`).
An `electric` study whose conducting body has a conductivity table, and a `structural` study whose body
has a `young_modulus` table, have no temperature to evaluate it at and are refused with
`CAD_MATERIAL_RANGE` `reason` `no_temperature` (question Q4).

## 5. Studies

The study kinds of versions 10 to 13. A `joule` study takes an optional `coupling` object
`{"tolerance_k"?, "iterations"?, "relaxation"?}`, written in this order, each optional with the
defaults 10⁻⁶ K, 50 and 1 (galerkin's defaults); a field equal to its default is not written, and an
empty `coupling` is not written. `coupling` has no effect on a study whose conducting bodies have no
table, and Studio says so; it is kept, so a table added later takes it.

A `thermo_structural` study takes an optional `coupling` object
`{"thermoelastic"?, "tolerance_k"?, "iterations"?, "relaxation"?}`, in this order: `thermoelastic`
(default false) turns on the coupled thermo-elasticity of section 9, and the other three are as for
`joule` and apply to its loop. `thermoelastic` true has an effect only when `heat` names a
`transient_heat` or a transient `joule` study: with a steady heat solve the thermoelastic heat is zero
(the strain does not change in time), the run is the uncoupled one and its record is too, and Studio
says so. A study that names a coupled `joule` heat study keeps that study's own `coupling` for the
electric loop; one loop then iterates the three fields (section 9). No other study kind takes `coupling`
(`CAD_SCHEMA`).

**Refusals of `coupling`.** Readers accept a field written at its default and an empty `coupling` (writers
leave both out). A `coupling` that breaks these rules is refused with the first fault, in this order,
with C the path `/studies/<i>/coupling`:

1. `CAD_SCHEMA` at C: `coupling` on a study kind that takes none, a `coupling` that is not an object, a
   key that the study's kind does not take (`thermoelastic` on a `joule` study included), or keys out of
   order;
2. `CAD_SCHEMA` at `C/<key>`: a value of the wrong type (`tolerance_k` and `relaxation` a finite number,
   `iterations` a whole number, `thermoelastic` true or false), the first such key in the written order;
3. `CAD_RANGE` at `C/<key>`: a value outside its range of section 3, the first such key in the written
   order.

Studio and the worker give the same code and path.

## 6. Conditions

Unchanged.

## 7. Editing operations and undo

- `setMaterialProperty(doc, id, key, value)` (version 10) takes a table for the three properties of
  section 4: the table is checked by the reader and replaces the number, or a number replaces the
  table. `materialTable(doc, id, key)` gives a copy of the table of a property, or null for a number or
  an unset property.
- `addStudy` and `editStudy` take `coupling` on a `joule` or `thermo_structural` study, written in the
  order of section 5; a field set to its default is removed, and a coupling left empty is not written.
  `editStudy` clears it with null. Changing the kind keeps the coupling fields the new kind takes (from
  `thermo_structural` to `joule`, all but `thermoelastic`) and drops the coupling of a kind that takes
  none.
- A unit change leaves tables and `coupling` unchanged.
- A sweep (version 12) of a material property refuses a property that holds a table with `CAD_SCHEMA`
  at `/studies/<i>/parameter` (sweeps of table points are not in this version).

## 8. Meshing

Unchanged. The mesh does not depend on tables.

## 9. The solves

**Order of refusals.** The order of version 13, with the material checks of versions 10 and 11 followed
by `CAD_MATERIAL_RANGE` `no_temperature` (section 4) before meshing; `CAD_MATERIAL_RANGE` for a
temperature outside a table and `CAD_COUPLING` come with the solve, after meshing.

**Coupled Joule solve (electric ↔ heat).** When a conducting body of a `joule` study has a conductivity
table, the run solves by Picard iteration from the temperature T₀ (steady: a uniform temperature, the
mean of the study's `fixed_temperature` values, or 293.15 K without one, question Q5; transient: the
temperature at the end of the previous interval):

1. evaluate σ on each conducting tetrahedron at the mean of T_k (section 4);
2. solve the electric problem of version 10 with that σ, giving the Joule heat q_J per tetrahedron;
3. solve the heat problem of version 10 with q + q_J, giving T*; T_{k+1} = T_k + ω (T* − T_k), ω the
   study's `relaxation`;
4. stop when both `max |T* − T_k| ≤ tolerance_k` and the largest relative change of σ over the
   conducting tetrahedra between iterations, `|σ_{k+1} − σ_k| / max(σ_{k+1}, σ_k)`, is at most 10⁻⁸;
   the converged state is that of the last iteration, T* = H(T_k) with σ(T_k) and V(σ(T_k)) (as
   galerkin returns it), so the record's fields are mutually consistent: `power_w` is the sum of
   `joule_w` and the heat balance holds; with ω < 1 the relaxed T_{k+1} is not recorded.

A steady run iterates once over the whole problem; a transient run iterates within each interval, from
the previous interval's temperature, as galerkin's `solve_transient_joule_heat_3d` does. When the
iteration does not converge within `iterations`, the run is refused with `CAD_COUPLING` `reason`
`iterations` (section 11) and no record is saved. Every rate of version 10 (as amended in 7a) is
computed from the converged state. The record's power balance (`power_w` against the Joule heat) and
heat balance hold at the converged state to the solver's precision, as in version 10.

**Temperature-dependent thermo-elasticity (heat → structure).** In a `thermo_structural` study the
heat solve of versions 10 and 11 runs first, coupled as above when it is a `joule` heat study. Then each
tetrahedron e with mean temperature T̄_e takes `E_e = E(T̄_e)` and the thermal strain

`ε_th,e = ∫ from T_ref to T̄_e of α(τ) dτ`,

the exact integral of the piecewise-linear table (a number α gives `α (T̄_e − T_ref)` as in version 11).
`T_ref` is the study's `reference_kelvin`, which must lie within the `thermal_expansion` table
(`CAD_MATERIAL_RANGE` otherwise). The elastic solve of version 11 then runs once with these element
values. Using the integral of the instantaneous coefficient means a table read from a handbook of
instantaneous α is entered as given; a handbook of mean (secant) α from a reference temperature is
converted by the user (question Q6).

**Coupled thermo-elasticity (structure → heat).** With `coupling.thermoelastic` true over a transient
heat study, the heat equation of version 10 on every body with the elastic properties takes the
quasi-static thermoelastic heat:

`ρc_ε ∂T/∂t − div(k grad T) = q + q_J − T₀ β tr(∂ε/∂t)`, with `β = E α / (1 − 2ν)` and
`ρc_ε = ρc − 3 T₀ α β`,

`ρc` the material's `density` times `specific_heat`, read as the handbook's capacity at constant
pressure (stress) as in every other study, `ρc_ε` the capacity at constant strain (question Q10, the
review's answer), `T₀` the study's `reference_kelvin` (the linearized theory; question Q11), `E` and `α` the body's values
at the tetrahedron's mean temperature (section 4), and `ε` the total strain of the elastic solve. Inertia
is left out (quasi-static: the structure is in equilibrium at every time). A body without the elastic
properties, or in a part of the model that the structure does not solve, takes no such heat. On the
P1 mesh the strain is constant in each tetrahedron, so the term is a heat source per tetrahedron and per
interval, `−T₀ β_e (tr ε_e^(n+1) − tr ε_e^(n)) / Δt`, backward Euler as the heat solve.

In each interval the run iterates (Picard, staggered): solve the heat with the source of the current
strain estimate, then the elastic problem of version 11 with the new temperature (and, under a coupled
`joule` heat study, the electric problem first with the new σ), until `max |T* − T_k| ≤ tolerance_k`,
the largest relative change of σ is at most 10⁻⁸ (when σ has a table) and the largest change of a
displacement component is at most 10⁻⁸ of the largest displacement (or 10⁻¹⁸ m, whichever is larger).
The first iterate of an interval takes the strain of the previous interval. Each iterate multiplies the
error by a factor that depends on how the body is restrained: `δ = T₀ β² / (ρc_ε (λ + 2μ))`, the coupling
number, under uniaxial strain (R8), and `−3 T₀ α β / ρc_ε` under free expansion, where `tr ε = 3 α θ`;
other restraints lie between. For metals both are about 0.01 to 0.04 in size (two or three iterations);
for the synthetic material of R8 the free factor is −0.9, and the unrelaxed loop of a free body does not
converge within the default `iterations`. A strongly coupled material therefore takes a `relaxation`
near `1 / (1 + 3 T₀ α β / ρc_ε)`. The relaxation applies to the temperature at which the structure is
solved, `T_k + ω (T* − T_k)`, so that it damps the thermoelastic heat too; the record keeps T*, the
sources that gave it and the structure of the last relaxed iterate, which is that of T* when ω = 1. A
loop that does not converge within `iterations` is refused with
`CAD_COUPLING` `reason` `iterations` and its `interval`. The initial strain is that of the initial
temperature, solved once at `t_0`. The structure is solved at every interval, so the record keeps the
structure at every saved time (section 10).

In a steady heat solve or a `structural` study the strain does not change in time and the term is zero;
the coupled study is then exactly the uncoupled one. The term moves heat in or out as a body expands or
contracts: a freely expanding body (`tr ε = 3 α θ`) heats exactly as in the uncoupled run, with `ρc`,
and a body held against expansion heats faster, with `ρc_ε`.

**Capacity at constant strain.** `ρc_ε` must be positive. A tetrahedron whose `ρc − 3 T₀ α β` is not
positive, with E and α at its mean temperature, is refused with `CAD_MATERIAL_PROPERTY` `reason`
`capacity` (section 11): before meshing for materials without tables (checked per body), during the
iteration for tables (the first iterate that breaks it). For metals `3 T₀ α β` is a few per cent of `ρc`
(about 4 % for aluminium at 293 K); only a synthetic material reaches the bound.

**Not coupled in this version.** Two other feedbacks were weighed. Solving the heat on the deformed
geometry changes lengths and areas by the strain, about `α ΔT`, 10⁻³ for 100 K in steel: of the order of
the terms that small-strain theory leaves out, so it gives no consistent gain without large
deformation (question Q2b). Contact conductance that depends on pressure, and gaps that open or close,
need contact mechanics first (question Q2c).

**Memory cap during the solve.** Every run's solve child runs under a memory cap, the server's memory
limit (8192 MB by default, version 12 section 8; since [version 16 section 31](cad_document_v16.md#31-a-solves-memory-limit) three quarters of the computer's memory), because the memory model
of version 12 undercounts the direct solver's fill on compact bodies (version 12 section 15, correction
of stage 7b). The refusal thresholds before solving stay those of version 12; the per-path term of that
correction (with `c` 1.80 for electric and 1.62 for structural, each the largest measured `F / n^1.65`, 1.708 and 1.531, divided by 0.95; since stage 7d the structural fill is `F = max(1.62 × n^1.65, 0.94 × n^1.733, 0.49 × n^1.789)`, version 12 section 15) is
shown by the estimate route as advice and refuses nothing. Since 2026-12-31 a large electric part that takes long to factorize is
[solved by iteration](../galerkin/electric_steady3d.md#solving-by-iteration) in much less memory; its term stays that of the factorization, which follows when
the iteration is not accepted.

The cap is held by a watchdog in the child, the same on every system: a thread reads the child's
resident memory every 20 ms and, when it reaches the limit less `min(512 MB, 0.05 × limit)` (7782.4 MB
for 8192 MB), writes the refusal and stops the child. It reads `VmRSS` on Linux
(`rss_watchdog`), the physical footprint on macOS (`footprint_watchdog`) and the working set
(`WorkingSetSize`) on Windows (`working_set_watchdog`). A watchdog is best effort: a run can pass the
limit by up to one polling window's rise less the margin, which was measured at no more than about
0.19 of the resident peak, since a single large allocation is touched at about 10 GB/s; polling faster
does not help.
An address-space limit cannot hold the cap itself: the address space a solve reserves without touching
grows with the solve, 1.1 to 2.4 times its resident growth (a structural plate at h 0.5: 1381 MB of
address space against a resident peak of 513 MB), so a limit near the cap would refuse runs whose
memory fits. A backstop bounds runaway allocation instead: on Linux `RLIMIT_AS` at three times the limit plus 64 MB plus the
address space the child has reserved but not made resident (`VmSize` less `VmRSS`) when the cap applies, after the warm-up below (`rlimit_as`; of the factor k each measured run needs in
place of 3, the largest is 2.247, on the 40:1 bar at 394 000 tetrahedra, and every other is at most
1.90), on
Windows a job object's limit on committed memory at three times the limit plus 64 MB plus 512 MB for the commit the child holds on entry (`job_object`; provisional, not
yet run on Windows); an allocation beyond it fails and the solve raises `MemoryError`. macOS has no
backstop: a `MemoryError` there, the watchdog not having fired, is the generic failure. The thresholds of version 12 before solving remain the first check.

A run stopped this way is refused with `CAD_RESULT_LIMIT` `reason` `memory`, `params`
`{"reason", "limit", "mechanism", "peak_mb"}` (`limit` the cap in MB, `mechanism` the one that fired:
`rss_watchdog`, `footprint_watchdog`, `working_set_watchdog`, `rlimit_as` or `job_object`, `peak_mb` the child's resident peak in MB: `VmHWM` on Linux,
`ru_maxrss` on macOS, `PeakWorkingSetSize` on Windows), without a path, and no record is saved; in a
sweep the point is refused and the next runs.

Before it sets the cap, the child makes one threaded 1024 × 1024 matrix product, so that the BLAS
library's per-thread buffers exist: OpenBLAS (seen with scipy-openblas 0.3.34) otherwise aborts the
process when it cannot allocate them at its first threaded call under the cap, instead of raising
`MemoryError`. A child that dies is still the generic failure, with one listed exception: a capped
child that exits with code 1 and whose standard error holds OpenBLAS's line
`OpenBLAS error: Memory allocation still failed after 10 retries, giving up.` is refused with
`CAD_RESULT_LIMIT` `memory`,
`mechanism` and `peak_mb` null. Any other library path that aborts instead of raising `MemoryError` is a
finding, recorded by the solve part's tests, not a refusal.

**Engine connection.** As before, through simcase's public API only. The solve part extends the wrappers:

- `solve_joule3d_coupled(mesh, prescribed_electric_potential, electrical_conductivity, heat_inputs, tolerance_k, iterations, relaxation)`:
  steady Picard on galerkin's `solve_steady_electric_3d` and the
  steady heat solve, returning the converged fields and the history, and
  `solve_transient_joule3d_coupled` its transient form, one loop per interval. Both loops run in
  galerkin's coupling layer (`galerkin.coupling`, moved there unchanged); they are this contract's own, called
  through these wrappers
  (question Q7): galerkin's `solve_transient_joule_heat_3d` checks every node against a
  `ConductivityModel` and adds a relative term to its test, where this contract evaluates and refuses
  on tetrahedron means with an absolute tolerance. Inside the wrappers, simcase may assemble and factor
  once per run or interval through galerkin's public functions and reuse that across iterations, provided
  the results equal those of the one-call solves to 10⁻¹² and the record's balances are checked at the
  converged state of each interval.
- `solve_linear_elastic3d(..., youngs_modulus, ..., thermal_strain)`: per-tetrahedron `E` and thermal
  strain. galerkin's `thermoelasticity3d.solve_thermoelasticity_3d` takes a constant or a table per
  region and a single α, so it needs per-element `youngs_modulus` and a per-element thermal strain
  (galerkin change).

**Cost and limits.** A coupled steady run costs one mesh and, per iteration, one electric and one heat
solve; a coupled transient run, that per iteration within each interval. A coupled thermo-elastic run
adds one elastic solve per iteration of each interval (with the factorization kept, a back-substitution
when E has no table), and its maps one displacement field per saved time. The memory model of version
12 and its thresholds before solving are unchanged.

**Advisory memory of a coupled run.** (A first-order thermo-elastic loop on one mesh that keeps its factorization has its own
figure instead, [version 16 section 21.2](cad_document_v16.md).) A coupled run holds its parts at once, where version 12 takes a
study as the larger of its parts, so the version 12 model reports 1.23 to 2.84 times less than a
coupled run's measured peak. The estimate route therefore shows, as advice only, for a study whose
estimate has `coupling`: the largest of the version 12 estimate, the per-path terms (version 12 section
15) and the coupled sum `145 + 2.49 × (k_h + k_s + k_e) × T / 1000` MB, with `k_h` the heat part's
slope of version 12 (2.493 transient, 1.851 steady), `k_s` the structure's (9.061, whenever the run
solves a structure, any `thermo_structural`) and `k_e` the electric part's (3.262, whenever the run
solves an electric part, a `joule` heat study coupled or not, also under a coupled thermo-elastic
study), each 0 for a part the run does not solve. Counting every part the run solves is the
conservative reading: a thermo-elastic run over a Joule heat study was not measured. The
factor 2.49 makes every measured coupled run at most 0.95 of the sum: measured on the plate, at commit
77c0695c5 (steel free to expand, coupled thermo-elastic: 1050.6, 1377.6 and 4918.0 MB at h 0.46,
0.41 and 0.31 mm, 56 089, 77 663 and 175 442 tetrahedra, 1.60, 1.48 and 1.32 times the uncoupled run,
the run at h 0.31 complete, 60 iterations in 5583 s; CJ1, coupled Joule: 404.7, 525.8 and 1361.1 MB,
1.42, 1.46 and 1.64 times, the run at h 0.31 complete, 90 iterations in 1840.2 s; the peaks at h 0.31
read as `VmHWM`). The largest ratio to the sum is 0.947, steel at h 0.31, which sets the factor (2.48
would give 0.951); every other run is at most 0.60. Stage 7b first set 2.24 on a lower bound of that run
(4436.2 MB, sampled before it stopped at the time limit) and refitted it upward when the complete run
exceeded it. With the measured factors of that run (SuperLU's entries) the summed model of the parts,
`145 + 3.0 × T / 1000 + 14 × F / 10⁶` over the structure's and the heat's F, gives 4826.2 MB, 0.98 of
the peak; where the remaining memory goes was not measured. The figure refuses nothing: the
thresholds before solving stay those of version 12, and the memory cap above holds the run.

**Results kept per saved interval.** A coupled thermo-elastic run keeps the converged structure result of
every saved interval until it ends, so its peak grows with the number it saves; the factor 2.49 was
fitted on runs saving 10 intervals. For a `thermo_structural` study with `coupling.thermoelastic` the
coupled sum therefore adds `(0.34 × max(0, n − 10) + 0.02 × max(0, N − 10)) × T / 1000` MB, with n the
number of saved intervals (the saved times after the initial one; the run keeps n + 1 structure results,
the initial solve's included), N the number of time steps and T the structure's tetrahedra. The first
part is the structure result kept per saved interval; the second the arrays the coupled loop appends at
every step whatever `save_every` is (temperatures, heat sources, capacities). Measured at h 0.6
mm (27 200 tetrahedra, 10 steps, `save_every` 1 and 2, at commit 41c13dfe1, with the elastic factorization
reused): 0.173 MB per 1000 tetrahedra per kept result and 0.017 per step. On the code without that reuse
(commit af0e60790), steel free to expand at h 0.31 mm (175 442 tetrahedra, `save_every` 1) kept 59.4 MB per
saved interval, 0.339 MB per 1000 tetrahedra for both parts together. The coefficients round those up and
keep them apart: 0.34 per saved interval, the whole measured figure without the per-step part taken off,
and 0.02 per step, so that a study saving few of many steps is not under-counted; at `save_every` 1 they
give 0.36 per saved step. Both rest on single runs, and the split was measured only on the reused
factorization, at h 0.6. The other parts of that peak did not grow: one structure solve's
rise held at 3.2 to 3.5 GB, the heat factorization at 471 MB, and the allocator's free space varied
between 95 and 187 MB without a trend. Beyond 10 intervals and 10 steps the term is extrapolated (50 saved
intervals of 50 steps at 175 000 tetrahedra would add about 2.5 GB). With the elastic factorization
reused the kept part measured about half its coefficient (0.173 against 0.34), so there the term
over-advises until it is refitted on more cases; it is not lowered for that path. The term only adds: no estimate decreases, and like the rest of the coupled
sum it refuses nothing.

**The advice in the estimate.** Every estimate that is not a refusal, a run's and each sweep point's,
has the key `memory_advice_mb` right after `memory_mb`: the largest of `memory_mb`, the per-path term
of version 12 section 15 and, for an estimate with `coupling`, the coupled sum above, in MB rounded up
to a whole number as `memory_mb`. `memory_mb` stays the value of version 12, the one its thresholds
compare. The key is advice: nothing is refused for it.

The time model of version 12 is multiplied by the
iteration count; the estimate route gives as typical the time for 8 iterations for a steady coupled
`joule` study, as measured on case CJ2 (8 iterations at h 0.46, 0.41, 0.31 and 0.285 mm, 5.4,
7.7, 21.0 and 28.1 s per iteration, 7.5 to 7.8 times the uncoupled run), 9 per interval for a
transient coupled `joule` study, as measured on case CJ1 (9 iterations per interval at h 0.46
and 0.41 mm), 6 per interval for a `thermo_structural` study with `coupling.thermoelastic`, as
measured on the plate with steel free to expand at the default relaxation (6 per interval at h 0.46
and 0.41 mm; the R8 synthetic material free at relaxation 0.5 took 7 to 8, 71 over 10 intervals, and a
held body 2), 9 per interval when such a study's heat study is also a coupled `joule` (the larger of
the two), and otherwise 5 iterations (steady) until those runs are measured (section 15); the
worst case is the time for the study's `iterations`. The typical count is never above the study's
`iterations`: the estimate takes the smaller of the measured count and `iterations`, so the typical time
never exceeds the worst. A study whose `iterations` is below the measured count stops there or is refused
with `CAD_COUPLING`, so it cannot make more iterations than that. The count the estimate reports as typical
(and the time warning's `iterations`) is this smaller one. Whether the typical count should depend on the
material, its table or the relaxation is open (a question for the user). The estimate of a coupled study keeps `time_s` (the typical time) and
adds, after it, `"coupling": {"iterations", "iterations_worst", "time_worst_s"}`. A study iterates, and so has the
key, when it uses a table or has `coupling.thermoelastic` over a transient heat study (even without a
table); the estimate of any other study has no such key and is byte for byte that of version 13, apart
from `memory_advice_mb` (above) and the `warning` of the time warning below when its typical time is
over the limit. A sweep's estimate gives each point the same,
and `time_worst_s` beside the sweep's `time_s` when any point is coupled. Neither refuses a run (the element and memory limits of version 12 do).

**The structure's time when its factorization is kept.** (On one mesh at first order, without a table of the expansion or a
Joule heat, [version 16 section 21.2](cad_document_v16.md) times such a run instead, whatever its path.) On the direct path, a coupled thermo-elastic
run whose Young's modulus has no table factors the elastic operator once and reuses it: each further
iteration is a back-substitution. Its structure part is then timed as
`13e-6 × T + 9.9e-12 × F^1.56 + I × (1.5e-9 × F + 0.6e-6 × T)` s, in place of version 12's structural
term times the iteration count: assembly once, one factorization, and one back-substitution per
iteration, with T the structure's tetrahedra, F the fill of version 12 section 15 and I the total
iterations of the run: every structure solve it makes, so for a transient study the iterations per
interval times the number of intervals (typical: the typical count above times the intervals; worst:
the study's `iterations` times the intervals). The heat part and the base are unchanged. Measured on the cube and the
plate, with the factorization reused: assembly 10 to 13 µs per
tetrahedron, once per operator; factorization 9.9e-12 × F^1.56 s; back-substitution 1.2 to 1.5 ns per
factor entry plus 0.4 to 0.6 µs per tetrahedron. The model takes the upper ends. It holds only where the
factorization is kept (no table on E, the direct path); the conjugate-gradient path and a table on E keep
version 12's term. The estimate runs before meshing, where the path is known to be direct only when
3N ≤ 10 000 (version 12 section 15), with N the nodes of the structure's mesh; the model takes the place
of the structural term only there. Where the path is not known (3N above 10 000), the structure part keeps
the rule of the conjugate-gradient path, version 12's structural term times the iteration count of this
section (the typical or worst count per interval, not I). Above 10 000 free unknowns galerkin factors only
a body that reaches far from its supports or has a spring interface, which is not known before meshing,
and there the model's factorization term (F^1.56, fitted on the cube and the plate) grows faster than
any run measured at those sizes. The model's effect on the estimate is therefore one-sided: it lowers the
time of a run whose path is known to be direct and whose E has no table, and leaves every other run's
time as version 14 gave it before the model. Even such a run can come out above version 14's earlier
value when it has very many intervals. Both the model's back-substitutions and version 12's structural
term scale with the iteration count, so the count cancels: the model is higher when the number of
intervals times (1.5e-9 × F / T + 0.6e-6) exceeds 0.379e-3, the structural slope per tetrahedron
(version 16 section 15.6; 0.282e-3 in version 12). That is about 200 intervals near 3N = 10 000 (F / T about 840)
and about 410 at 3N = 1 530 (F / T about 210); for example a
plate at h 1.3 mm (3N 6 162) over 400 steps, 42.4 → 50.2 s typical, and over 200 steps 35.3 → 32.7 s. A body that galerkin factors above 10 000 free unknowns is
timed by version 12's term as before; that it is not timed by this model is a limit of the estimate, not
measured here. The time only warns.

**Time warning.** Nothing is refused for its estimated time (a decision of the user, stage 7b). Studio
warns instead, beside the estimate it shows before a run is started, when the typical time exceeds the
study time limit: a run's `time_s` above `limits.time_s` (900 s), or, for a sweep, any point whose
`time_s` is above it (a sweep as a whole has no time limit, version 12 section 9). The warning has the
wording key `time_over_limit` and the parameters `{"time_s", "limit_s"}`, plus `iterations`, the typical
count of section 9, for a coupled study, and `points`, the values of the points concerned, for a sweep;
it names the typical time and the limit and suggests a coarser mesh. It does not stop the run from being
started: a run that takes longer is stopped by `CAD_RUN_TIMEOUT` as in version 12. A worst-case time
(`time_worst_s`) above the limit is shown in the estimate's words without a warning.

The estimate route gives the warning itself: an estimate over the limit has the key `warning` after
`limits`, `{"key": "time_over_limit", "params": {...}}`, the object Studio shows; an estimate under the
limit has no such key. For a sweep, `params.time_s` is the largest `time_s` among the points over the
limit and `iterations` the largest typical count among them. Studio shows the route's `warning`, and
derives the same object from the estimate by this rule when a server of an earlier stage gives none.

## 10. Results

**Records.** A run of a document without a table gives exactly the record of version 13: the same
result name, fields, values and maps, to the bit, apart from `record.document.version`. A run that
uses a table writes:

| Study | Result |
|---|---|
| `joule` with a conductivity table | `cad-joule-v3` |
| `thermo_structural` with a table, whose heat study is a coupled `joule`, or with `coupling.thermoelastic` over a transient heat study | `cad-structural-v3` |
| `transient_heat`, `electric`, steady heat, `structural` | unchanged names (no table can apply) |

`cad-joule-v3` is `cad-joule-v2` with one more key in `values`, `coupling`, after `heat`:

- steady: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`, the last two lists with
  one entry per iteration (the history), the last entry within the tolerances;
- transient: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`, each a list with one
  entry per interval: the iteration count and the last iteration's changes of that interval.

A transient coupled Joule run changes σ, and so the Joule heat, in every interval. In it (in
`cad-joule-v3` and in the heat part of a `cad-structural-v3` over it) each conducting body of the heat
part has `joule_w`, a list with one entry per interval: the Joule heat of that interval's last electric
solve, in W. Its keys are `generated_w`, `volume_mm3`, `stored_j`, `minimum_k`, `maximum_k`, `joule_w`
(and `thermoelastic_w` after it with coupled thermo-elasticity). `generated_w` stays one number, the
body's source plus its Joule heat of the last interval, and the electric part keeps the keys of version
10 from the last interval's electric solve, so its `joule_w` equals the last entry of the heat part's.
`balance_w` of interval k subtracts the sources and each body's `joule_w[k]` (and `thermoelastic_w[k]`)
from the stored heat's rate of change plus the outward rates; it is zero to the solver's precision. A
steady run has no such list.

`cad-structural-v3` is `cad-structural-v2` with, in its heat part, the `coupling` of the heat study when
it is a coupled `joule`, and in its structure part `thermal_strain_min` and `thermal_strain_max` (the
extremes of `ε_th,e` over the tetrahedra). With `coupling.thermoelastic`:

- `values.coupling`: `{"iterations", "temperature_change_k", "displacement_change_rel"}` (and
  `conductivity_change_rel` under a coupled `joule`), each a list with one entry per interval;
- the heat part's `bodies.<body>.thermoelastic_w`: a list with one entry per interval, the rate of the
  thermoelastic heat `−∫ T₀ β tr(ε̇) dV` over the body, which enters `balance_w` (the stored heat's
  rate of change plus the outward rates minus the generated heat minus the thermoelastic heat), still
  zero to the solver's precision; in such a run `stored_j` uses `ρc_ε`, the capacity of the equation.
  When `ρc_ε` changes from interval to interval (E or α with a table), `stored_j` accumulates each
  interval's stored heat: `stored_j[0] = ∫ ρc_ε,1 T(t₀) dV` with the first interval's capacity and
  `stored_j[s] = stored_j[s−1] + ∫ ρc_ε,s (T(t_s) − T(t_{s−1})) dV` with interval s's, so that its
  differences are the stored heat of the heat solve and `balance_w` stays exact;
- the structure values of version 11 at `load_time_s` (`t_end`), and, with maps kept, one displacement
  and one stress field per saved time of the heat study, beside its temperatures.

In `cad-structural-v3`, `values` is `{"electric"?, "heat", "coupling"?, "structure"}` in this order:
`coupling` is present when the heat study is a coupled `joule` or the study has `coupling.thermoelastic`,
and is one object, the Joule history and the thermo-elastic history in one (iterations and changes of
the loop that ran). A run whose only coupling is a table on `young_modulus` or `thermal_expansion` has
no `coupling`. With `coupling.thermoelastic` and maps kept, the field's `temperature_k`,
`displacement_m`, `von_mises_pa` and `principal_stress_pa` are each a list with one packed array per
saved time, followed by `saved_s`, the saved times, as in a transient heat record (version 10
section 10). The surface's `temperature`, `displacement`, `von_mises`, `principal_max` and
`principal_min` are lists the same way, and its ranges (`temperature_min`, `temperature_max`,
`von_mises_min`, `von_mises_max`, `principal_min_min`, `principal_max_max`) span all saved times. The
structure values stay single numbers at `load_time_s`.

Readers read the earlier names as written.

**Measured factorizations.** A run record's `measured` (version 12 section 10) may also hold `factors`,
after `max_rss_mb` (and before a sweep's `points`): for each phase that factored a matrix with galerkin's
sparse LU, `{"count", "max_nnz", "sum_nnz"}`, the number of factorizations in that phase and the largest
and the summed entries of their factors (SuperLU's own count of the factor's stored entries, the `nnz`
of scipy's `SuperLU` object, which includes the supernodal layout's padding and is read without
copying the factor; not the nonzeros of L plus those of U, which would need a copy). Its keys are among
`electric`, `heat` and `structure`, and a phase that factored nothing is left out; `count` is a whole
number of at least 1, and `max_nnz` and `sum_nnz` are whole numbers with `max_nnz` at most `sum_nnz`.
A sweep's own `measured.factors` combines its points': per phase, the counts and the sums added and the
largest of the largest kept. Like the rest of `measured`, it is not part of what a record means: it may be absent (records written
before it, or a run that factored nothing), readers accept it, and comparison and reproduction ignore it.
It is the measurement the memory model of the direct paths is fitted on.

Summaries (version 12) add `coupling/iterations` after the heat part (steady: the count; transient: the
largest per-interval count), and in `cad-structural-v3` `thermal_strain_min` and `thermal_strain_max`
after the structure part, both without a unit. Comparison takes a v3 record and a v2 record of the
same study as the same kind only when both use a table (a record with a table and one without are of different kinds, `CAD_COMPARE` `kind`).

## 11. Refusal codes

| Code | Meaning |
|---|---|
| `CAD_MATERIAL_RANGE` | `reason` `range`: a temperature outside a property's table (`material`, `property`, `body`, `kelvin`, `range` [first, last]), the hottest or coldest offending tetrahedron's mean, or `reference_kelvin` outside the `thermal_expansion` table; `reason` `no_temperature`: a table in a study that solves no temperature (`material`, `property`, `study`) |
| `CAD_MATERIAL_PROPERTY` | also `reason` `capacity`: a coupled thermo-elastic run where `ρc − 3 T₀ α β` is not positive (`body`, `material`, `property` `specific_heat`, `capacity_j_m3_k` the value found, and `kelvin` when E or α has a table) |
| `CAD_RESULT_LIMIT` | also `reason` `memory` during the solve: the solve child reached the memory cap (`limit`, `mechanism`, `peak_mb`; `mechanism` and `peak_mb` null for the one listed OpenBLAS abort; section 9), beside version 12's check after meshing (`values`, `limit`) |
| `CAD_COUPLING` | `reason` `iterations`: the coupled solve did not converge (`iterations`, `temperature_change_k`, and `conductivity_change_rel` when σ has a table, `displacement_change_rel` when thermo-elasticity is coupled, and `interval` for a transient run, the first that failed) |
| `CAD_SCHEMA`, `CAD_RANGE` | also for tables and `coupling` (sections 3 to 5) |

A `CAD_MATERIAL_RANGE` `range` refusal during the iteration names the iterate that left the table; the
iteration is not continued with a clipped value. Each heat solution T* counts as such an iterate, because
the convergence test evaluates the tables at it and a converged run records it: with a `relaxation` below 1,
a T* outside a table is refused even when the relaxed temperature `T_k + ω (T* − T_k)` lies inside.

## 12. Compatibility

- Version 14 readers read versions 1 to 13 and upgrade them by changing only the version.
- A document without a table, upgraded, gives the records of version 13 to the bit (section 10), so the
  6a to 7a acceptance cases keep their registered values.
- The new result names are read only by version 14 readers; earlier readers refuse them as unknown, as
  they refuse any newer record.

## 13. Who changes what

| Part | Changes | What |
|---|---|---|
| Schema and editing | `workspace-cad-schema.mjs`, `tools/studio_cad/document.rs`, `workspace-cad-physics.mjs`, record readers | Version 14 grammar alike in both readers; `setMaterialProperty`, `materialTable`, `coupling` in study operations; readers of `cad-joule-v3` and `cad-structural-v3` |
| Worker | `tools/studio_cad/` | Reading version 14 (the document reader is the schema part's); nothing else: the geometry does not change |
| Solve | `cad_study.py`, `cad_structure.py`, the wrappers, galerkin's per-element thermo-elastic inputs | The coupled Joule loop, its history and refusals; element E and thermal strain; the coupled thermo-elastic loop per interval (a heat step with a per-tetrahedron source given per interval, an elastic solve per iteration); the records; the measured iteration counts |
| Studio | material and study panels | Table editing (a small grid of K and value, with a plot), `coupling` fields (with `thermoelastic` and the notice that a steady heat study makes it inert), the iteration history with the result, the displacement over time, the new refusals in English and Korean |
| Acceptance | the acceptance page and cases | The references of section 15 as cases, and the byte identity of section 12 on the 6a to 7a corpus |

## 14. Questions for review

- **Q1 (user; answered 2026-12-14: as proposed) Scope of tables.** `electrical_conductivity`, `young_modulus`,
  `thermal_expansion` only. `thermal_conductivity` k(T) would make the heat solve itself nonlinear
  (galerkin's 3D heat solvers take constant k), and `density`, `specific_heat` and `poisson_ratio`
  matter less; they could follow in a later piece.
- **Q2 (user; answered 2026-12-14: include) Structure to heat.** Included as the quasi-static
  thermoelastic heat of section 9, opt-in per `thermo_structural` study over a transient heat study.
- **Q2b Heat on the deformed geometry.** Not proposed: the change of lengths and areas is of order
  `α ΔT` (10⁻³), the order small-strain theory already leaves out, so a consistent version needs large
  deformation (an updated mesh, a deformed face table, the heat solve on moved nodes) and gains little
  before it. It could follow large deformation.
- **Q2c Contact conductance that depends on pressure.** Out of scope. It needs, first, contact
  mechanics for touching pairs that are not bonded: non-penetration with a contact pressure solved
  from the elastic problem (today separated pairs may overlap, version 11), the opening and closing of
  gaps, and a face table that follows them; then a conductance law `h(p)` (and gap conductance across an
  open gap) as a new interface state with its own measured references. The preceding piece is a
  frictionless contact piece for the structure alone.
- **Q3 (user; answered 2026-12-14: as proposed) Outside the table.** Refuse (`CAD_MATERIAL_RANGE`). The alternatives are holding
  the end value or extrapolating the end segment, which hide a table that does not cover the run.
Questions Q4 to Q12 carry the schema part's answers, accepted in review on 2026-12-14 (Q10 with the change
from the first draft noted there).

- **Q4 Tables without a temperature.** Proposed: an `electric` or `structural` study refuses a table.
  The alternative is a study field giving a uniform temperature to evaluate it at. *Answer (accepted):*
  refuse, as proposed. A uniform temperature field would be a second way to set a temperature beside the
  heat studies, and a user who wants one runs a `joule` or `thermo_structural` study over a heat study
  with that temperature fixed.
- **Q5 Start of the steady iteration.** Proposed: a uniform temperature, the mean of the study's fixed
  temperatures, or 293.15 K without one. The start changes the iteration count, not the converged
  state, when the iteration converges. *Answer (accepted):* as proposed; the start is recorded nowhere but
  follows from the document, so a run stays reproducible.
- **Q6 Instantaneous or mean α.** Proposed: the table holds the instantaneous coefficient, integrated
  from `reference_kelvin` (section 9). *Answer (accepted):* as proposed. The instantaneous coefficient does
  not depend on a reference temperature, so one table serves studies with different `reference_kelvin`;
  a mean coefficient would be tied to the reference it was measured from. Studio's table editor names
  the coefficient "instantaneous".
- **Q7 Where the steady loop lives.** In simcase's wrapper (proposed, quicker) or in galerkin next to
  the transient one (shared with other front ends). *Answer (accepted):* simcase's wrapper for 7b, with the
  convergence test written as galerkin's so that it can move to galerkin unchanged when another front
  end needs it.
- **Q8 Convergence measure.** Proposed: galerkin's, the largest undamped temperature update and the
  largest relative change of σ. A residual-based test (the electric and heat residuals of the coupled
  system) is stricter but needs a second assembly per iteration. *Answer (accepted):* galerkin's measure, as
  proposed; the record also keeps the final balances (`balance_w`, `power_w` against the Joule heat),
  which show a converged state independently of the measure.
- **Q9 Newton.** Not proposed for 7b; Picard with relaxation converges for the usual metals and
  semiconductors. A strongly negative σ(T) (a thermistor near runaway) may need it. *Answer (accepted):* not
  in 7b; the `CAD_COUPLING` refusal's words suggest a `relaxation` below 1 when the changes oscillate.
- **Q10 (answered 2026-12-14 in review) Heat capacity in the coupled model.** `specific_heat` keeps one
  meaning in every study, the handbook's capacity at constant pressure (stress), and the coupled run
  uses `ρc_ε = ρc − 3 T₀ α β` (equal to `ρc − 9 K α² T₀`, K the bulk modulus) as the capacity at
  constant strain (section 9), refused with `CAD_MATERIAL_PROPERTY` `capacity` when not positive. A
  freely expanding body then heats exactly as in the uncoupled run. The first draft had read
  `specific_heat` as the capacity at constant strain.
- **Q11 Linearized temperature.** Proposed: `T₀` in the thermoelastic heat is `reference_kelvin` (the
  linear theory); using the current absolute temperature is the nonlinear form and differs by `ΔT / T₀`.
  *Answer (accepted):* `reference_kelvin`, as proposed: the linear theory keeps the loop's convergence factor
  δ fixed and matches the references R7 to R9.
- **Q12 One loop for three fields.** Proposed: a coupled `joule` heat study under a coupled
  thermo-elastic study iterates electric, heat and structure in one loop per interval. *Answer (accepted):*
  one loop, as proposed: nested loops would solve the electric problem to convergence for every
  structural iterate for no gain, since the temperature is the only field the three share.

## 15. Independent references and implementation notes

Each reference is independent of the code under test: a closed form or a one-dimensional quadrature of
it, or values stored from an external tool under the licence rule of the repository (no GPL code is
read; stored values by default).

- **R1 Insulated bar, linear σ(T), transient.** A bar of length L and section A, every face thermally
  insulated, voltage ΔV across its ends, σ = σ₀(1 + γ(T − T₀)) (a two-point table). The temperature
  stays uniform, and `C dθ/dt = P₀(1 + γθ)` with `P₀ = σ₀ A ΔV² / L` and `C` the heat capacity gives
  `θ(t) = (exp(γ P₀ t / C) − 1)/γ` and the current `I = σ₀(1 + γθ) A ΔV / L`. Backward Euler converges at
  first order in the time step; the space error is zero.
- **R2 Steady bar, ends held, linear σ(T).** The same bar with both end faces at T₀ (also the
  electrodes) and the sides insulated. The current density J is uniform; `k θ'' = −J²/(σ₀(1 + γθ))`
  integrates once to `(k/2) θ'² = (J²/(σ₀ γ)) ln((1 + γθ_m)/(1 + γθ))`, θ_m the midpoint value, and
  `L/2 = ∫₀^θ_m dθ / θ'(θ)`, `ΔV = ∫₀^L J/σ dx`. Two scalar equations for J and θ_m, solved by a root
  finder with an adaptive quadrature to 10⁻¹², give I and T(x); the run converges at second order in h
  for the temperature (L2) and the current.
- **R3 Free bar, α(T).** A body at a uniform temperature T, held only against rigid motion: the strain
  is `∫ from T_ref to T of α` in every direction and the stress is zero, exact on P1.
- **R4 Clamped bar, E(T) and α(T), uniform temperature.** Ends held axially, sides free, ν = 0: the
  axial stress is `−E(T) ∫ from T_ref to T of α`, exact on P1.
- **R5 Clamped bar, linear temperature, E(T).** Ends held axially at temperatures T₁ and T₂, sides
  insulated and free, ν = 0, α constant: the axial force is
  `N = −A α ∫₀^L (T(x) − T_ref) dx / ∫₀^L dx / E(T(x))`, a closed form for a linear E(T) (a logarithm),
  converging at second order in h when the mesh is refined in every direction (measured: the
  error falls by 3.75, 3.92 and 3.98 per halving of h); a bar refined along its axis with one cell
  across converges at about first order, since E is taken at each tetrahedron's mean temperature.
- **R6 Byte identity.** Every 6a to 7a case without a table, upgraded to version 14, gives its
  registered record to the bit.
- **R7 Free body, uniform heating, coupled.** A body held only against rigid motion (three symmetry
  planes), every face insulated, a uniform `heat_source_density` q, constant properties: the strain is
  `α θ` in every direction and `θ(t) = q t / (ρc)`, equal to the uncoupled run, exact in space and,
  being linear in time, in backward Euler. With the term left out (or of the wrong sign) the coupled
  run would heat as `q t / ρc_ε` (or `q t / (ρc − 6 T₀ α β)`): the case checks the term against the
  capacity.
- **R8 Bar in uniaxial strain, one end held.** A bar along x, its sides on symmetry planes (no lateral
  displacement), `u_x = 0` at x = 0, the end x = L free; thermally, x = 0 held at T₁ from t = 0, the rest
  insulated, starting at `T_ref`. The axial stress is zero, `ε_xx = β θ / (λ + 2μ)`, and the heat
  equation becomes `C ∂θ/∂t = k ∂²θ/∂x²` with `C = ρc_ε (1 + δ) = ρc − 3 T₀ α β + T₀ β² / (λ + 2μ)`:
  the uncoupled series solution with the diffusivity `k / C`,
  `θ = (T₁ − T_ref) [1 − Σ (4/((2n+1)π)) sin((2n+1)πx/(2L)) exp(−k ((2n+1)π/(2L))² t / C)]`.
  The run converges at second order in h and first order in Δt. With a synthetic material the coupling
  is checked well above the discretization error: `ν = 0.25`, `E = 10⁹ Pa`, `α = 10⁻³ /K`,
  `T₀ = 300 K` and `ρc = 3.8 × 10⁶ J/(m³·K)` give `β = 2 × 10⁶ Pa/K`, `λ + 2μ = 1.2 × 10⁹ Pa`,
  `ρc_ε = 2 × 10⁶ J/(m³·K)` (positive) and `δ = 0.5`, so `C = 3 × 10⁶` against `ρc = 3.8 × 10⁶`
  uncoupled.
- **R9 Held body, uniform heating.** Every displacement held, every face insulated, a uniform
  `heat_source_density` q: `tr ε = 0`, the term is zero and the capacity is `ρc_ε`, so
  `θ(t) = q t / (ρc − 3 T₀ α β)`, exact in space and time; with the synthetic material of R8 it heats 1.9
  times as fast as uncoupled. A material with `ρc − 3 T₀ α β ≤ 0` is refused with
  `CAD_MATERIAL_PROPERTY` `capacity` before meshing.
- **R10 Steady and static.** `coupling.thermoelastic` over a steady heat solve gives the uncoupled record
  to the bit, under its unchanged name.
- **External tools.** Proposed: none needed for R1 to R5 and R7 to R10. For a 3D check of the coupled solve, values
  stored from scikit-fem (BSD) assembly of the same Picard loop, as galerkin's 2D coupled solver is
  checked.
