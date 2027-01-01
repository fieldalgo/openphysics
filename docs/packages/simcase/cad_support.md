# Studio CAD: supported range and limits

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_support.md)

[Experimental workspace](workspace.md#dimensioned-cad-documents) · [CAD document version 9](cad_document_v9.md) · [Third-party components](../../third-party.md#source-built-executable)

What Studio CAD builds and solves, with every limit and its default in one place: the readers and
the worker (this section), and meshing, studies and runs (the server's sections). Each limit names the
refusal a document or run that passes it receives; the contracts of versions 4 to 17 remain the
normative text, and this page follows them.

## Building models: the readers and the worker

The worker (`openphysics-cad-worker`) is optional: `pip install "openphysics[cad]"` installs it as a platform wheel of the same release, or it is
built from source ([workspace](workspace.md#dimensioned-cad-documents), [notices](../../third-party.md#source-built-executable)).
Studio and the worker read the same document grammar; the worker replays it with SolidCraft v0.55.0
and returns bodies, faces and, for meshing, the PLC (worker protocol 10 for replays, 8 for listing a file's solids). It holds no state between
runs: every run, and every point of a sweep, replays its whole document.

### Which worker Studio runs

Studio runs `OPENPHYSICS_CAD_WORKER` when it is set, else the executable of an installed
`openphysics-cad-worker` wheel, else `openphysics-cad-worker` on PATH. `GET /api/model3d/cad/worker` says which,
without running it: `{ok, found, source, wheel_version, simcase_version, protocol, step_protocol, kernel_commit}`.
`source` is `variable`, `wheel` or `path` (null when none is found); `wheel_version` is the installed
`openphysics-cad-worker` wheel's version and `simcase_version` simcase's, each null when it is not installed;
`protocol`, `step_protocol` and `kernel_commit` are what a worker reply must carry. The executable's path is not
given. A worker of another release is used when its replies carry those values; the two versions show when they
differ.

In Studio, **Installed physics** (at the foot of the page) lists, under the physics providers, one line on the
CAD worker: where it comes from, what its replies must carry, simcase's version and the worker wheel's. When the
worker comes from the wheel and the wheel's version is not simcase's, a warning line follows (“The CAD worker wheel
is version 0.0.1 and Studio (simcase) is version 0.0.2; install the matching one with pip install "openphysics[cad]"”); with the
worker from the variable or PATH the wheel's version says nothing about the worker run, and no warning is given.
A refusal for a missing worker (`CAD_WORKER` `missing`) or a mismatched one (`CAD_VERSION` `worker` or
`worker_feature`) adds where Studio found the worker, or, when none is found, that it looked for
`OPENPHYSICS_CAD_WORKER`, then the wheel, then PATH.

### Features

| Feature | Since | What it takes |
|---|---|---|
| Sketches (points, lines, arcs, circles, constraints) on a built-in plane, a workplane or a planar face | v4, v5 | solved before the features; a sketch that is over- or under-constrained is `CAD_SKETCH_CONSTRAINTS` |
| Extrude, revolve, hole, boolean (`new`, `join`, `cut`, `intersect`) | v5 | closed regions of one sketch; a hole on a sketch of points only |
| Side splits, face references that follow edits | v4, v5 | |
| STEP import of a closed solid from a file kept in the document | v7 | what the kernel reads of AP203, AP214 and AP242 (editions 1–4): solids that read as closed and valid, or that the repair below makes valid |
| An assembly STEP file opened as an assembly document, and that file replaced | v16 | positions that turn and move a part; one that mirrors or scales it is `CAD_IMPORT` `placement`; at most 64 instances and 32 part definitions, each held where the file puts it ([guide](cad_assembly_step_guide.md)) |
| Fillet and chamfer on edges, face offset and delete | v7 | edges named by their two faces |
| Shell, linear, circular and mirror patterns, draft | v8 | |
| Sweep along a tangent path of lines and arcs, or a helix; loft through closed sections | v9 | |
| Repair of an imported body; an enclosure or a cavity as a region beside the solid | v16 | one body per command ([below](#clean-up-and-regions)) |

### Size limits of a document

| Limit | Value | Refusal |
|---|---|---|
| Document without its file texts (compact JSON) | 131,072 bytes | `CAD_SIZE` |
| Files kept in the document | 64, holding at most 10 MiB together | `CAD_RANGE`, `CAD_SIZE` |
| Commands | 512 from version 16; 128 in versions up to 15 | `CAD_SCHEMA` |
| Per sketch: points; lines, arcs, circles (each); constraints | 64; 64; 192 | `CAD_RANGE` |
| Workplanes | 32 | `CAD_RANGE` |
| Materials, body settings, interfaces | 128 each; body settings 512 from version 16 | `CAD_SCHEMA` |
| Faces of one condition, shell or draft; edges of one fillet or chamfer | 128; 64 | `CAD_RANGE` |
| Tools of one boolean; features of one pattern | 32; 64 | `CAD_RANGE` |
| Sections of one loft | 2 to 16, no sketch twice | `CAD_SCHEMA` |
| Feature applications of all patterns together | 256 | `CAD_PATTERN` `reason` `limit` |
| IDs | 1 to 64 characters of `A-Z a-z 0-9 _ - .` | `CAD_SCHEMA` |

### Values

| Value | Range | Refusal |
|---|---|---|
| A length (dimension, depth, diameter, pitch) | 0.00001 to 1,000,000 mm in the document unit | `CAD_RANGE` |
| Fillet, chamfer or offset size | 0.001 to 1000 mm | `CAD_RANGE` |
| Helix turns | 0.1 to 20 | `CAD_RANGE` |
| Tangency of consecutive sweep path curves | within 0.01 degrees | `CAD_SWEEP` `corner` |

### STEP files

- A file is read once per run; the worker keeps an index of a file's solids in its cache
  (`OPENPHYSICS_CAD_STEP_CACHE`, chosen by the server), keyed by the file's SHA-256, so that a file
  with many solids reads only the chosen one again. At most 10,000 solids are listed per file.
- **Damaged files.** The listing says when the file refers to entities it does not hold, and which of its solids are
  not listed. Two losses it cannot tell: a file cut short that is complete in itself, and a misspelt keyword of an
  assembly's occurrence, whose placement is then missing. Compare the listed solids with the part.
- **Size.** A solid the kernel cannot measure, far outside about 0.0001 mm to 1 km, is `CAD_IMPORT` `unmeasured`;
  its unit is then usually wrong.
- **Length unit.** Lengths are converted to millimetres from the unit the file states for each solid, which the
  listing names. A unit that is stated and cannot be read (an SI prefix or a unit name that does not exist, a
  conversion factor that is missing or not positive, two different length units) is `CAD_IMPORT` `units`; the
  worker does not guess it. A solid for which the file states no length unit is read in millimetres, and a solid
  that belongs to none of an assembly's products is read once, where it is drawn; the listing says so for both.
- **Repair.** A closed solid that fails the validity check is repaired before it is refused: first
  each vertex that lies off its edges' curves by at most 0.001 mm is moved to the point those curves
  share, then the kernel's repair runs once with a gap of 0.001 mm (version 7 section 4). A solid still
  invalid is `CAD_IMPORT` `invalid`.
- **Known open item.** The kernel's repair reports half a vertex's offset as the gap it closes, so in a
  file laid out as the worker's own export a vertex up to 0.002 mm off its edges is still accepted
  (0.00199 mm accepted, 0.00201 mm refused); in U7's file 0.0011 mm is refused.

### IGES files

- The worker reads an IGES file through the pinned kernel, which restates its solids (186) and trimmed
  or bounded surfaces (144, 143) as a STEP exchange; the STEP path above then reads that exchange,
  repair included. In Studio, File › Import CAD file… reads them as it reads STEP files
  ([workspace](workspace.md)).
- **Damaged files.** A Global section whose cards are not numbered 1, 2, 3 and so on is refused with `CAD_IMPORT`
  `read` (`params` `section` `G`): it states the unit, and with a card missing or out of place another field is
  read as the unit. A model space scale that is not a number is `CAD_IMPORT` `units`. A Directory section whose cards
  are not pairs numbered that way is refused as well (`section` `D`): every pointer in the file is a place in it.
- **Tolerance.** An IGES file states one resolution for the whole model (Global parameter 19), and the
  reader cuts it to 0.05 mm, while a STEP file states the tolerances its own system kept. So a part that
  closes only in a narrow window near its original tolerance can replay from STEP and read as needing
  repair from IGES; in this version such a part is refused as a wide gap is, with `CAD_IMPORT` `invalid`
  (version 16 section 4.6, question Q13). NIST CTC-05, written to IGES by cadmpeg from the STEP
  file in the test data, is such a part; the worker does not choose a tolerance the file does not state.
  The refusal ends by saying that the same part saved as STEP, whose tolerances are its system's own, may
  read where the IGES file does not.
- **Revolved lines.** IGES writers give cylinders, cones and flat ends as a line turned about an axis (120), and
  some STEP files do too. An import with `"surfaces": "analytic"` reads such a face as the cylinder, cone or
  plane it is, when it is exactly one (to 1e-9 of the part's size); any other line is left as written, and so
  are splines. Edges and face names stay. A solid that is refused that way is read again as written, and the
  reply's `surfaces` says which reading it is and why, how many faces were converted and how many stay as
  written. The listing shows the faces read so
  (`converted_faces`). An import without the key is read as before.
- **Loop directions.** IGES leaves the direction of a trimmed surface's loops to the file, and the
  kernel turns whole faces only to make shared edges agree. Each loop is read the way the file writes it;
  a loop of two pieces sharing both ends in model space alone (a hole of two arcs, a D of an arc and its
  chord) is settled as written (its direction would otherwise come down to rounding). A file whose faces
  write their holes on different sides of their outer loops, one with and one against, is read as needing
  repair (SMLib Test #98) and refused on import as `CAD_IMPORT` `invalid`.

### Clean-up and regions

- **Repair (stage 8c).** `repair` heals tolerance-scale defects and sews free edges paired within `gap_mm`
  (at most 1 mm) on one body; with `patch_holes`, a planar loop gets a plane patch and a non-planar loop a
  tangent patch when the kernel can make one (refused `kernel` otherwise). Gaps between planes or cylinders
  are first closed exactly by extending the faces beside them (`method` `"extend"`): a lid lifted off its
  walls or inset within its plane closes with no tolerance growth. Where the kernel sews instead, a sewn edge
  carries the gap as tolerance; the kernel's tolerance tests are excused when it is at most 4.1 times the gap
  closed there (Q14), and the body is refused `invalid` beyond it. Where a gap lies off both sides at once (a
  lid smaller than its walls and lifted off them), the exact path does not apply and the kernel sews within a
  tolerance as wide as the gap; the shape is then uncertain by that much (its volume and area can follow
  different sides). An `open` refusal reports the measures of the body it could measure (`measured_on`).
  A closed solid that fails only the kernel's cone-apex tests (`SmSurface #5` and `SmSurfOfRevolution #10`)
  is handed to a following `repair`, which first sets each cone's control-net row lying within `gap_mm` of its
  apex onto the apex (`method` `"apex"`, version 16 section 5.1). Faces keep their sources, no tolerance grows
  and nothing is excused. NIST STC-07 (AP242 edition 3) opens this way with a `repair` at 0.000006 mm or more.
- **Defeature (stage 8c).** `defeature` removes holes, fillets and chamfers at or under the given sizes,
  each a group kept whole; groups the kernel cannot remove are named in the refusal for `keep`.
- **Enclosure (stage 8d).** `enclosure` makes a box, a cylinder about x, y or z, or a sphere on the exact
  bounding box of bodies of one part, subtracted by default; inner faces carry no reference (select the
  shared face through the solid's reference or the contact). Assemblies are planned.
- **Cavity (stage 8d).** `cavity` makes one void per command, from a body with an inner shell
  (`BREP_WITH_VOIDS` or a Boolean); a region closed by several bodies together is not supported.

### Known not to work

| Case | What happens |
|---|---|
| A `repair` of a gap off both sides at once (a lid smaller than its walls and lifted off them), a gap whose partner is a spline, or a gap above `gap_mm` (version 16 section 5.1) | not closed exactly: the kernel sews within a tolerance as wide as the gap, so the shape is uncertain by that much, or the body stays open (`CAD_REPAIR` `open`) |
| A STEP or IGES file whose faces share edges three ways, so that the reader makes no solid (a fill or construction face sharing a solid's edges, as trimmed surfaces in one face set) | `CAD_IMPORT` `nonmanifold`, with the number of such edges and the faces using them (STEP face entity numbers; IGES 144 or 143 entry numbers); the worker does not guess which face to leave out, so the extra face is removed in the CAD system that wrote the file. A face that shares none of the solid's edges is listed beside it as a surface model |
| A sweep or sweep point whose value breaks a sketch (a constraint that cannot be met) | `CAD_SKETCH_CONSTRAINTS` for that document or point |
| A loft that the pinned kernel cannot skin (acceptance case T-156) | `CAD_LOFT` `kernel` |
| Loft sections whose centres turn back along the loft | `CAD_LOFT` `order` |
| A sweep whose profile reaches past a bend's centre; helix turns that overlap | `CAD_SWEEP` `self_intersection`, `helix` `overlap` |
| Two bodies that touch on free-form faces of their own (separate imports, or a part and the hole cut with a copy of it) | meshed where the two faces are the same surface to about 1e-8 mm, as when the hole is cut with the part itself, in Studio or in the CAD system the files come from. Otherwise refused, never meshed with a gap: `CAD_MESH_UNSUPPORTED` `contact` with `cause` `distance` and the distance in mm, or `gap`, `overlap` or `surface`. Files written with 6 decimals or fewer can fail this way (version 16 section 6.3) |
| The area of a disc's face after an offset (acceptance case W3) | the kernel rebuilds the disc's circle as a spline up to 8.1e-9 mm inside it, so the face is 1.7e-9 relative smaller than the circle's; the corpus checks it at 1e-8 (the user's decision of 2026-12-18) |
| A horn torus (a torus whose tube radius equals its centre radius, R = r) | the kernel's tessellation gives its face no triangle: a replay is refused with `CAD_WORKER` `display`, meshing with `CAD_MESH_UNSUPPORTED` `surface`; a STEP export still writes it |
| A face with an edge lying farther from its surface than the curve tolerance | meshing is refused with `CAD_MESH_UNSUPPORTED` `surface` and `cause` `off_surface` (version 16 section 10); Studio names the edge's faces and the distance, says that no mesh size changes it, and suggests a curve tolerance above that distance or a repair of the body |
| The area of a torus cut by a plane parallel to its axis (a spiric section) | as for W3, the faces bounded by the section are measured by the kernel's integral, and no closed form covers them: a torus of R 20 and r 5 cut to x ≤ 10 gives each of the two plane pieces 3.4e-7 relative too small and the torus face 6.5e-9 relative too large, the volume within 2.2e-15 (against independent one-dimensional integrals, measured on 2026-12-18); a limit of the kernel, with no acceptance case |
| The bounding box of a body with free-form faces other than helix walls | the kernel's box, which is not a bound: on SW4's helix tilted 0 to 60 degrees (2 and 20 turns) it lies up to 2.4e-4 mm outside the surface and up to 2.8e-4 mm inside it (at 30 degrees), leaving part of the surface out; with the axis untilted it is off by up to 8.2e-6 mm. Bodies of helix walls and planes alone get a closed-form box, within 1.4e-14 mm at every angle (measured on 2026-12-18) |

## Meshing, studies and runs: the server

The server meshes each run from the worker's PLC with meshloom, solves it with galerkin in a child
process and writes the run's record. Every limit below is checked before the work it protects, in the
order a run goes through them; the estimate route (`POST /api/model3d/cad/estimate`) answers the
same refusals before a run is started.

### Studies

| Study | Since | Record |
|---|---|---|
| Steady heat (a run without a study) | v6 | `cad-steady-heat-v4` |
| Transient heat (`time.steps` 1 to 10,000, at most 201 saved times) | v10 | `cad-transient-heat-v2` |
| Electric (potential electrodes) and Joule heating (steady or transient) | v10 | `cad-electric-v2`, `cad-joule-v2` |
| Linear structural, and thermo-structural on a heat study's temperature | v11 | `cad-structural-v2` |
| Parameter sweep of one of the above over 2 to 16 values | v12 | `cad-sweep-v2` |
| Two-way coupling: a Joule loop with a conductivity table, coupled thermo-elasticity, temperature tables of E and α | v14 | `cad-joule-v3`, `cad-structural-v3` |
| Structural studies at element order 2, with curved edges by choice, and on a study's listed bodies | v16 | `cad-structural-v2` or `cad-structural-v3`, as above |
| Natural frequencies and mode shapes (`modes`, 1 to 40 modes) of a held part or assembly, at element order 1 or 2 | v17 | `cad-modes-v1` |

Since version 13 the rates of held faces (`fixed_temperature` and `potential`) are read from the residual
assembled over all bodies, so runs write the record names above. Records of the earlier names
(`cad-steady-heat-v3`, `cad-transient-heat-v1`, `cad-electric-v1`, `cad-joule-v1`, `cad-structural-v1`,
`cad-sweep-v1`) are still read and exported as written; their values differ only where a held face meets a
bonded contact at an edge or a corner.

### Meshing

| Setting or check | Value | Refusal |
|---|---|---|
| Target size `h_mm`; curve tolerance `curve_tolerance_mm` | positive; positive and at most `h_mm` | `CAD_MESH_SIZE` |
| Time: F, the analytic curved faces of hole tools and pattern copies, counted in the worker's replay for meshing | at most 400 | `CAD_MESH_LIMIT` `reason` `time`, `params` `{estimate: F, limit: 400}` |
| Elements: the expected tetrahedra (version 6 section 8) | at most 750,000 with a structure, which is also its mesh's limit; 1,350,000 for a heat or electric run, whose mesh may have 900,000 (version 16 section 24) | `CAD_MESH_LIMIT` `reason` `elements` |
| Memory: the solve's calibrated peak memory before meshing | at most the memory limit | `CAD_MESH_LIMIT` `reason` `memory` |
| Mesh quality: positive volumes, every body and face present, face areas within 10⁻⁶ and body volumes within 10⁻⁶ plus the curved faces' deviation, no sliver (`V / h³` at least 10⁻¹²; flat tetrahedra are first removed where possible, version 9 section 7), a cone or sphere face sampled on its lattice with no angle below 15 degrees | as versions 6 and 9 state | `CAD_MESH_QUALITY` `reason` `orientation`, `missing`, `area`, `volume`, `sliver`, `angle`, `mesher` |
| A worker request longer than its limit | 60 s plus 3 s per MiB of file text | `CAD_WORKER` `timeout` |
| A worker past its memory limit, in any request | half of the computer's memory (of the container's limit where that is smaller), or `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB`: whole MB, or `off` (version 16 section 30) | `CAD_WORKER` `memory`, `params` `{limit_mb, peak_mb}` |
| A worker that ends without an answer (a fault of the program), in any request | — | `CAD_WORKER` `stopped`, `params` `{exit}`; its output is in the server's log |

The checks before meshing come in the order time (in the worker, during the replay), elements,
memory. A mesh is kept by its key (the document's geometry and mesh settings, the versions and the
settings) and reused by any run or sweep point with the same key.

**Meshes per part (version 15).** A study can give its own `mesh`, and a `joule` study also an
`electric_mesh`, a `thermo_structural` study without `heat` a `heat_mesh`. Each part of a run (electric,
heat, structure) takes the settings its study gives, else the run's. A resolved curve tolerance above the
resolved size is refused with `CAD_RANGE` at the field that came from the study, checking the parts in
that order, before the element limit. Parts with equal settings share one mesh. A run without these fields
meshes once and records exactly as version 14 does. With several meshes, the element and memory limits
apply to each mesh's own parts, and the estimate gives the largest mesh's `tetrahedra`, `nodes` and
`memory_mb`, plus `meshes` with one entry per mesh. `memory_advice_mb` counts the 145 MB base once and
adds, for each mesh, the largest of its parts' terms above the base. `time_s` counts the 2.2 s base for
each mesh, and a coupled study repeats only the solve terms. Transfer time is not modelled (version 15
section 8).

**Field transfer.** Where two consecutive solves of a one-way run share a mesh of first-order elements,
nothing is interpolated: the Joule heat goes to the heat solve and the temperature to the elastic solve through
simcase's `carry_field3d`, galerkin's same-mesh transfer, which compares the two meshes exactly and leaves the
values as they are. A study on listed bodies reads the temperature at its own nodes without it, and so do
second-order elements. Between two meshes the server moves the temperature by P1 interpolation
(heat to structure, heat to electric) and the Joule heat by a conservative projection rescaled per body
(electric to heat), through simcase's `interpolate_nodal3d` and `project_density3d`. A target point
outside its body in the source mesh is accepted within the body's limit: the two meshes' depth bounds of
the body plus 10⁻⁶ of its bounding-box diagonal, at least 10⁻⁶ mm. A mesh's depth bound for a body is the
largest over its curved faces of each face's bound: `deviation_mm` on a plane, cylinder or cone; on a
sphere, the exact depth of its triangles below the sphere fitted to its PLC vertices plus the fit's
residual (a fit with fewer than four vertices off one plane, or a residual above 10⁻⁶ mm, takes the torus
rule); on a torus or a free-form face 1.10 times `deviation_mm`, an empirical margin. These bounds serve
the transfer only; `deviation_mm` and the records are unchanged. Beyond the limit, or between
meshes of different bodies, the run is refused with `CAD_TRANSFER` `outside` or `bodies`. The record
adds `meshes` and `transfers`, and each target mesh keeps the field it received (version 15 sections 9
and 10). A coupled loop on several meshes moves the fields at every iterate: the temperature from the
heat mesh to the electric and structure meshes, the Joule and thermoelastic heat onto the heat mesh. The
target points are located once per pair of meshes. Its temperature change is judged on the heat mesh, the
conductivity change on the electric mesh and the displacement change on the structure's, and a coupled
record's `transfers` entries add `transfers_made` and the largest values over the run (version 15
section 9.5).

### Runs and their limits

| Limit | Value | Refusal |
|---|---|---|
| Memory limit of one solve | three quarters of the computer's memory (of the container's limit where that is smaller; 8,192 MB where it cannot be read), or `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` ([version 16 section 31](cad_document_v16.md#31-a-solves-memory-limit)) | before meshing `CAD_MESH_LIMIT` `memory`; on the mesh `CAD_RESULT_LIMIT` `memory`, `params` `{values, limit}` in MB |
| Resident memory of the solve child while it solves | the same limit, held by a watchdog (below) | `CAD_RESULT_LIMIT` `memory`, `params` `{reason, limit, mechanism, peak_mb}`, no record |
| A transient solve's temperature history, (steps + 1) × N | 2 × 10⁷ values | `CAD_RESULT_LIMIT` `solve` |
| A transient record's saved temperatures, saved × N | 5 × 10⁶ values | `CAD_RESULT_LIMIT` `record` |
| Time of a study run, and of each point of a sweep | 900 s | `CAD_RUN_TIMEOUT` (a sweep records the point and goes on) |
| Time of the synchronous steady heat route | 180 s | `CAD_HEAT_TIMEOUT` |
| Runs at once | one compute slot | `CAD_HEAT_BUSY` |
| A CAD request body (a document and its files) | 128 KiB plus 20 MiB | HTTP 413 |
| An export request body (a record with its maps) | 256 MiB | HTTP 413 |

**Checks added by versions 14 to 17.**

| Check | Value | Refusal |
|---|---|---|
| A material table's temperature (version 14) | within the table's first and last temperature; a table in a study that solves no temperature is refused | `CAD_MATERIAL_RANGE` `range`, `no_temperature` |
| The capacity at constant strain of coupled thermo-elasticity (version 14) | `ρc − 3 T₀ α β` positive | `CAD_MATERIAL_PROPERTY` `capacity` |
| A coupled loop (version 14) | converged within the study's `iterations` | `CAD_COUPLING` `iterations` |
| Element order 2 (version 16 section 15.3) | a `thermo_structural` study without `heat`, no material table, heat and structure on one mesh | `CAD_ELEMENT_ORDER` `heat_study`, `tables`, `meshes` |
| Displacement unknowns at element order 2 (version 16 section 15.6) | at most 820,000, provisional (the engine's bound) | before meshing `CAD_MESH_LIMIT` `unknowns`; after meshing `CAD_RESULT_LIMIT` `unknowns` |
| A condition's face in the volume mesh (version 16 section 11) | at least one triangle | `CAD_MESH_UNSUPPORTED` `no_triangle` |
| The worker's sampling for meshing (version 16 section 10) | another round only while 1.1 times the longest round so far is left; it stops 2 s before the request's limit | `CAD_WORKER` `timeout` with `during` `sampling` |
| A study's bodies (version 16 section 18) | no structural condition on faces of listed and left-out bodies; no heat coupled back to the structure; the study on one mesh | `CAD_STUDY_BODIES` `condition`, `coupled`, `not_built` |
| A worker without an option the run needs (version 16 sections 17 and 18) | the worker gives `edge_points` or `contact_pairs` | `CAD_VERSION` `worker_feature` |
| The memory of a natural-frequency study's factor ([version 17 section 6](cad_document_v17.md#6-size-memory-and-time)) | counted on the mesh before the factorization, on its low side, so a run it lets through can still stop at the watchdog | `CAD_STRUCTURE` `modes_memory` |

The memory model, in MB with T tetrahedra and N nodes, is 145 + k T / 1000 with k = 1.851 (steady
heat), 2.493 (transient heat, plus 8 × 10⁻⁶ per node and step beyond 10), 3.262 (electric) and 9.061
(structural); a Joule or thermo-structural run takes the largest of its solves. Before meshing, T is
1.86 times the expected tetrahedra and N is 0.35 T; a first-order structure solved once on one mesh, and the time of any study
solved so, take 1.2 times ([version 16 section 21.2](cad_document_v16.md#212-the-count-before-meshing)). Within the element limit
only structures can reach 8,192 MB; at that limit one that is coupled or on several meshes is refused before meshing above about 477,000 expected
tetrahedra, and a first-order one solved once above about 740,000. On a computer of less than about 11 GB the limit is lower and refuses more, and a model can be solved by another
method than on a larger computer (its answers then differ by rounding, on the five parts measured). The estimate route also
gives the expected time, 2.2 + Σ k T / 1000 s with k = 0.298, 0.370, 0.281 and 0.379, plus 0.001 T /
1000 s per transient step beyond 10. It is an estimate only; nothing is refused for it. When the typical time is
over the 900 s limit (a run's `time_s`, or any point of a sweep), the estimate adds `warning`
`time_over_limit` with `{time_s, limit_s}`, plus `iterations` for a coupled study and `points`, the sweep values
concerned; the run can still be started (version 14 section 9). For a coupled study the typical time uses the
measured typical iteration count, but never more than the study's `iterations`, so it does not exceed the worst case.
Since stage 7d a coupled thermo-elastic run whose E has no table keeps the structure's factorization,
and its estimate times the structure part as one factorization and one back-substitution per solve: 13 × 10⁻⁶ T +
9.9 × 10⁻¹² F^1.56 + I (1.5 × 10⁻⁹ F + 0.6 × 10⁻⁶ T) s, with F the structural factor entries below and I every
structure solve of the run (the iterations times the heat study's steps; `iterations` for the worst case).
It holds only where the path is known to be direct before meshing (3N at most 10,000 free unknowns on the
structure's mesh); above, and with a table on E, the structure part stays 0.379 T / 1000 s times the
iterations, as before. The heat part and the base are unchanged; on several meshes T, N and F are the
structure mesh's (version 14 section 9, version 15 section 8). It lowers the time of most runs on a known
direct path, and raises it slightly only for one with very many intervals (for example 400 heat steps).
Beside `memory_mb` (the model above, which alone refuses), the estimate gives `memory_advice_mb`, advice
only: the largest of the model, a term per solver path (on galerkin's direct path 145 + 3.0 T / 1000 +
14 F / 10⁶ MB with the factor's entries F = 1.80 n^1.65 electric and, since stage 7d, F = max(1.62 n^1.65,
0.94 n^1.733, 0.49 n^1.789) structural, measured on a slab and a cube up to about 97,000 free unknowns
and extrapolated beyond; on the
structural conjugate-gradient path 145 + 7.0 T / 1000 MB) and, for a coupled study, 145 + 2.49 Σ k T / 1000
MB over the parts it solves. A coupled thermo-elastic run keeps one structure result per saved interval, so
its coupled sum adds (0.34 × max(0, n − 10) + 0.02 × max(0, N − 10)) × T / 1000 MB for n saved intervals
and N steps on the structure's T tetrahedra (nothing up to 10 of each; 50 saved of 50 steps at 175,000
tetrahedra add about 2.5 GB; version 14 section 9). Before meshing the free unknowns n are taken as N (electric) or 3N
(structural), and a structural solve above 10,000 of them takes the larger of its two path terms, since its
path depends on how far the body reaches from its supports (version 12 section 15, version 14 section 9). Where
that path is open (at order 2 always: the factorization fallback runs wherever its check fits the memory limit,
and its term is its model at most the limit, so for a large mesh `memory_factor_mb` reads "up to the limit";
version 16 sections 15.4 and 15.6),
the estimate also gives the advice of each path, `memory_iterative_mb` and `memory_factor_mb`, right after
`memory_advice_mb`, which is the larger of the two; a body its supports let iterate needs about the first. Both models
are upper envelopes of measured runs (version 12 section 15).

**Memory cap during the solve.** The memory model undercounts the direct solver's fill on compact bodies,
so the solve child also runs under the memory limit (version 14 section 9). A watchdog thread in the child
reads its resident memory every 20 ms (`VmRSS` on Linux, the physical footprint on macOS, the working set
on Windows) and, at the limit less the smaller of 512 MB and 5 % of the limit, answers `CAD_RESULT_LIMIT`
`memory` and stops the child; `mechanism` is `rss_watchdog`, `footprint_watchdog` or `working_set_watchdog`
and `peak_mb` the child's resident peak. It is best effort: a single large allocation inside one 20 ms
window (measured at up to about 0.19 of the resident peak) can carry a run past the limit before it is
stopped. A backstop bounds runaway allocation at three times the limit plus 64 MB: `RLIMIT_AS` on Linux,
plus the address space the child has reserved but not made resident (`VmSize` less `VmRSS`) when the cap
applies (`rlimit_as`), and a job object's commit limit on Windows, plus 512 MB (`job_object`); an
allocation past it raises `MemoryError` and the run is refused the same way. macOS has no backstop: a
`MemoryError` there, the watchdog not having fired, is the generic failure (`CAD_HEAT`). The address space or commit a solve reserves without touching grows with
the solve (1.1 to 2.4 times its resident growth), which is why neither can hold the limit itself. Before
the backstop applies the child makes one threaded matrix product, because scipy's OpenBLAS exits the
process when it cannot allocate its thread buffers later; a child that still ends that way (exit code 1
with OpenBLAS's allocation message) is refused with `mechanism` and `peak_mb` null. A child that ends with any other
exception is refused with `CAD_HEAT` "The study worker did not finish: …" and the last exception line of its
error output, file paths cut to their last part; `params` `{reason: worker_failed, error}`, and `galerkin`
`{installed, required}` when the error is a name or module the installed galerkin lacks (one older than this
simcase), which the words then name, asking to reinstall them together.

**Whether an order 2 system is factored.** An order 2 elastic system whose iteration is not accepted is
factored only where the factorization's memory fits the limit (version 16 section 15.4). Its bound is the
smaller of two: 145 + 6.269e-7 n² MB for n unknowns, fitted on compact bodies, and the referee, 145 + 2.35e-5 MB
per estimated factor entry (`simcase.factor_entries_estimate_p2`: the one-unknown-per-node matrix of the same
pattern factored with galerkin's ordering, times 9). That is the general factor's; all but thin and small meshes are solved by a
Cholesky factor, whose referee counts what it holds (version 16 section 32). Every measured factorization is below both: 37 meshes from
10,668 to 263,016 unknowns (`tests/simcase/data/cad_factor_referee_p2.json`), among them deliberately awkward
shapes; a cube with a long arm, at 0.949 of the referee, sets its coefficient. Where the first bound fits, the
referee does not run. Otherwise it runs in a child limited to 0.3 of the memory limit, enforced as above: the
watchdog on Linux, Windows and macOS, and the backstop on Linux and Windows (macOS has none, so a referee that
outgrows its share there is stopped by the watchdog alone, and a `MemoryError` there counts as a referee that
failed). Its own peak was at most 0.23 of the factorization's, so a referee stopped at its limit means "does not
fit"; a referee that fails otherwise (an error, ten minutes) also means "does not fit", with its reason. A
`CAD_STRUCTURE` `unsolved` refusal says which: `params.factor_check` is `referee`, `referee_capped` or
`referee_failed` (with `factor_check_reason`). On a mesh measured nowhere the referee can still be low; the
solve child's memory cap above then stops the factorization, and the run solves the structure once more on the
same mesh (no new import or meshing) with the factorization forbidden, in the time that remains. The record's
`solver` then carries `memory_stop` {`limit_mb`, `peak_mb`, `mechanism`}, the stopped solve's limit, resident peak
and what stopped it, with `factorized` false. With less than 120 s of the run left, the first `CAD_RESULT_LIMIT`
`memory` refusal is the answer and says so; a second solve that is refused (for example `unsolved`) gives its own
refusal. An `unsolved` second solve has `factor_check` `memory_stop`, `factor_mb` the limit, and says that the
factorization was stopped at the memory limit and the iteration alone was not accepted.

**An order 2 iteration that cannot finish in time.** The solve child is told how much of the run's time is left
when it starts (900 s for the first solve, the remainder for the second). Its order 2 elastic iteration gets that
time minus 5 s, kept for the answer, as a limit (`galerkin.elasticity3d.iteration_time_limit`). After the solve, the answer (stress recovery, the record and
its JSON) took at most 0.7 s at 514,227 unknowns. The iteration
stops once its solve provably cannot end in time: after the first conjugate-gradient call, each of the at least
four calls takes at least 0.6 of its time. Without that, it would run until the run's own time limit refused it.
Where the factorization is allowed, it then factors. Otherwise the `CAD_STRUCTURE` `unsolved` refusal says the
iteration would not finish within the run's time, after how many iterations and seconds, and the least time it
needed. `params` add `stopped` `time`, `elapsed_s`, `at_least_s` and `iterations`. Where the factorization's bound
is a number (not `referee_capped`, `referee_failed` or after a memory stop) and the machine has that much physical
memory (as the operating system reports it on Linux and macOS), the words also name the memory limit that would
let it be factored and where it is set (the server's `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`). Elsewhere raising the limit could not help, so they do not. Nothing else compares the two
methods' times: neither is faster on every model. A compact cylinder of 139,968 unknowns took 74 s with AMG and
850 s factored (9.4 GB). A stacked bond of 60,897 took 29 s with AMG and 20 s factored. Bodies that reach far from
their supports are factored at once by the reach rule.

**Sweeps.** The points run in the order of their values, each a whole run (its document's checks,
meshing, the size checks, the solve). A refused point is recorded with its code, path and params and
the next point runs; cancelling keeps the finished points and marks the running one and the rest
`cancelled`, and with no finished point nothing is kept (`CAD_RUN_CANCELLED`). The status names the
running point (`point` of `points`).

**Measured cost.** Every record carries `measured`: the elapsed seconds, the seconds of each phase
(`mesh`, `electric`, `heat`, `structure`) and the solve child's own peak resident memory, null on
platforms other than Linux. It is not part of what the record means.

**Reuse.** A run takes from earlier runs what an edit left valid ([stage 7d-2](cad_stage7d2.md)): a kept
mesh of the same key, and the kept results of the parts that feed another part one way, which are the electric
part of a `joule` study without a table of σ and the electric and heat parts of a `thermo_structural`
study whose heat is not in a coupled loop, with the field transfers between their meshes; a coupled `joule`
loop that feeds a `thermo_structural` study's structure one way is kept whole, as one unit. They are kept
in the server's memory under keys of what each part reads, at most 1 GB besides the four meshes, and are
lost when the server restarts. The run's last part, a coupled loop that holds the structure or is the
run's last part, and a factorization are not kept. A
run that reuses gives the record of a full recompute, byte for byte apart from `run` and `measured`, and
`measured.reuse` lists the keys, what was reused with the seconds it saved, and what was recomputed and
why. A run request with `"reuse": false` reuses nothing and keeps what it computes.

### Exports

| Export | Route | Refusal |
|---|---|---|
| Mesh as Gmsh MSH 4.1 | `POST /api/model3d/cad/export/msh`, from a record or a document | `CAD_EXPORT` `maps`, `name` |
| Results as VTU, or a series as one ZIP | `POST /api/model3d/cad/export/vtu` | `CAD_EXPORT` `maps`, `meshio`; `CAD_SCHEMA` at `/time_index` |
| Summary, sweep and time series tables as CSV | `POST /api/model3d/cad/export/csv` | `CAD_EXPORT` `maps`, `kind`; `CAD_SCHEMA` at `/table` |
| Reproduction bundle (manifest, document, record) | `POST /api/model3d/cad/export/bundle` | `CAD_EXPORT` `kind` |

VTU export needs the optional extra `simcase[export]` (meshio).

### Known limits of the server's part

| Case | What happens |
|---|---|
| The same document, settings and kernel on processors of different generations | The mesh can differ (seen on one transient case at h 0.5). The mesh key does not name the processor, so records from two machines may differ beyond `run` and `measured`. Open. |
| A compact structural model on galerkin's direct path | Its memory was not measured; the structural slope comes from the iterative path and two elongated cantilevers. |
| Runs above 112,414 tetrahedra, transient runs above 100 steps, another processor | Outside the measured range of the memory and time models. |
| The memory cap on Windows and macOS | No passing record there yet: in the reporting platform run on main `0250f06ee` (run 50744409773) one memory-cap test failed on macOS and two on Windows, and the rest were skipped. macOS has no backstop; Windows' backstop (3 × the limit plus 64 MB plus 512 MB of commit) is provisional. |
| A model at F = 400 on a slower processor | Its replay for meshing was measured at 12.2 s (version 9, 400 holes) and 14.9 to 16.0 s (stage 6c, a hole of 16 points patterned 25 times), against the worker's limit, 60 s since stage 8; a slower machine may still reach `CAD_WORKER` `timeout`. |
| An imported solid whose reading and checking alone take longer than the worker's limit | Stopped with `CAD_WORKER` `timeout` at every try: a stopped request keeps nothing. The checks have a request of their own ([version 7 section 4](cad_document_v7.md)), so the time of the rest of the model does not count against them. |

## Known limits at the close of the CAD work

The CAD work closed on 2026-12-21. The limits below stay; each row names where it is described.

| Limit | What it means |
|---|---|
| MQ5b, an imported smooth loft of squares, stays registered | At h 2 and 1 mm with curve tolerance 0.01 its mesh is the same, so its smallest V / h_loc³ differs by exactly 8; its four worst tetrahedra are flat slivers whose vertices all lie on the boundary (dihedral angle 1.6 degrees, longest edge 0.156 mm). The tolerance sets their sample spacing, which interior point insertion does not reach. K2's definition is unchanged (the user's decision of 2026-12-18; [version 9 section 7](cad_document_v9.md#7-meshing)). |
| Registered cases not wired | **MQ5b** (above): at h 2 mm and curve tolerance 0.01 mm its smallest V/h³ is 7.47e-7, below the corpus floor of 1e-6 ([version 9 section 7](cad_document_v9.md#7-meshing)). **TH1**: at 0.5 s the insulated face's step order is 0.883, below 0.9. **TH3**: the stored heat's step orders pass (0.998 to 1.000), but its finest-level error exceeds the bound (4.999e-2 J against 1.577e-2 J, measured on 2026-12-21; 0.0471 J against 0.0158 J at 0.5 s on 2026-12-13). TH1 and TH3 are open findings on the bounds' modal P1 term; TH1b to TH1d and TH3c and TH3d are wired beside them ([physics corpus](cad_physics_acceptance.md)). **RF8**: the exact work of its solution is zero, so the relative balance check refuses it with `CAD_STRUCTURE` balance, `error_rel` 1.0, until the rounding floor of [version 11 section 14](cad_document_v11.md#14-questions-for-review-and-their-answers) is decided ([structure corpus](cad_structure_acceptance.md)). **O7, T12, T13, T14, A12, U3 and N3b** of stage 2 ([face tracking corpus](cad_face_tracking_acceptance.md)): each is blocked on the operation its row names; N3b, T12, A12 and U3 are covered by stage 3 cases (P1 to P4, F6, F8, U1), and T14 has no general split in stage 3. |
| The mesher's size floor | Refinement skips a circumcentre, subfacet or subsegment split of an element with an edge shorter than 1e-9 × the input's bounding-box diagonal and counts it (`stats.floor_skips`); the mesh is returned with the small tetrahedra it holds there. The CAD route refuses such a mesh below its sliver ratio; the geometry engine's route does not refuse on quality, so there it goes out silently. It is kept as a safeguard: no measured input reaches it. It bound where refinement ran towards an input vertex whose segments meet below 15 degrees: the geometry engine's footprint G1-L seed 112 (6.58 degrees, 6 splits stopped) and the 0.574-degree corner of meshloom's defect tests (41). Fixed at the close: meshloom now protects such a vertex with a ball where tetrahedra are refined for size only, not for shape, and both end above the floor (seed 112 with 18,619 tetrahedra instead of 30,065); a defect test still runs the corner without the balls to keep the floor itself tested. The 211 CAD mesh settings of [version 9 section 7](cad_document_v9.md#7-meshing) and the 35 G-RP2 meshes are unchanged ([meshloom overview](../meshloom/overview.md)). |
| Gate EC3's margin | galerkin's gate EC3 (nested spheres, capacitance order over the two finest sizes) is at 1.801 against its gate of 1.8. A mesher change can move it: the first form of MQ4's sliver points took it to 1.772, and its batch (#760) was reverted (#762) before the form that landed. Scaling all four sizes by 0.99 to 1.01 in steps of 0.0025 (nine runs), the order ranges from 1.768 to 2.521, and three of the nine fall below 1.8, all with sizes scaled below 1; the finest error is at most 1e-3 in all nine. That the order follows a stepwise change of the spheres' faceting with h is a guess that was not checked. The gate is unchanged. |
| G1-P prism set seed 33 | The geometry engine's prism set of seed 33 meshed in 12.2 s (13.9 s within the full geometry test) against 1.4 s before the points placed clear of unsplit subfacets, with 855 such points under their bound of half the boundary's points. Fixed at the close: that bound is now 0.2 of the boundary's points (the most the 211 CAD mesh settings use is 0.139, so their meshes are unchanged), and seed 33 meshes in 5.4 s with 361 such points (8.3 s within the geometry test, against 18.1 s on the kernel before). |
| The memory cap on macOS and Windows | No passing record there yet (the server's known limits above). |
| Refinement size floor: the small-angle protection does not hold for the size test and facet–facet wedges | Fixed at the close; see the size floor row above. The cause was neither the size test nor facet–facet wedges: near an input vertex whose segments meet below 15 degrees, a sliver at the vertex came back at half the size each time it was split, and the radius-edge ratio's small-angle exemption did not apply. |
| Seed 33 meshing time | Fixed at the close; see the G1-P seed 33 row above. |
| MQ5b's flat boundary slivers and K2 | MQ5b stays registered. At h 2 mm and curve tolerance 0.01 mm its smallest V / h_loc³ is 7.47e-7, below K2's floor of 1e-6; at h 1 mm with the same tolerance the mesh is the same and the value 5.98e-6 passes. The worst tetrahedra are lens slivers between two locked facets of one curved face, folded by about 4.3 degrees; locked facets are not split, so refinement cannot remove them. They show at h 2 because the requested size is far above the boundary's sample spacing (about 0.14 mm at that tolerance), and K2 divides by h_loc³. A point inward from the middle of the folded edge removes these slivers, but only when the radius-edge bound (1.4) is lifted for cap removal, and on other settings of the part corpus and cone profiles it lowers the smallest volume ratio; it was measured and not adopted (the user's decision of 2026-12-21). |
| Platform-test CAD failures on macOS and Windows (the tests R2, a first integral against finite differences, and N2, recorded display arrays) | Fixed at the close: R2's recorded values were computed on Linux and differ in their last bit (1 ulp) on the other systems, so it now compares within a relative 4 × machine epsilon, far inside the reference's own accuracy (relative 1e-13). N2's display circle took its cosines and sines from each system's math library, 1 ulp apart, which changed a constrained Delaunay diagonal; it now uses a correctly rounded table, so the three systems draw the same arrays, and the recorded fingerprints and their exact comparison are unchanged. Both pass on macOS and Windows, as does a new test of the correctly rounded circle. |

## Out of scope at the close of the CAD work

| Not done | Why |
|---|---|
| New physics in CAD studies, such as fluids and the transfer of electromagnetic fields between meshes | Optional items of the roadmap, not taken up by the CAD work. |
| The geometry key and the kept solids after stage 7d-2 (keeping the replay) | Keeping the replay saves 0.1 s or less, at most about 1.9 % of CA1x and 0.9 % of CA1x-3F ([stage 7d-2](cad_stage7d2.md), sections 3.1 and 7). |

<!-- BEGIN generated by tools/cad_support_page.py; do not edit by hand -->
## Supported scale and accuracy

Generated by `tools/cad_support_page.py` from `tests/simcase/data/cad_support_inventory.json`; do not edit it by hand. Every number below is copied from a registered case's record or a recorded run, named in the last table with its commit; the observed order and the time model's band are computed from those numbers. A study with no registered case says so. The limits before solving, the memory cap during the solve and what they do not promise are stated in [version 12 section 8](cad_document_v12.md#8-meshing-and-limits) and [version 14 section 9](cad_document_v14.md).

### Registered cases by study

A case that records several studies is listed once: a case with a sweep under Sweep, with its swept study as the inner study; every other case under the most coupled study it records, in the order coupled thermo-elastic, coupled Joule heating, thermo-structural, Joule heating, structural, electric, transient heat, steady heat. The table can therefore under-report the studies a case records, never over-report them.

| Study | Model | Registered cases | References | h (mm) | Tetrahedra | Parts / instances |
|---|---|---|---|---|---|---|
| Steady heat | Part document | S4-A7, S4-A9, S4-A10, S4-B1, S4-B2, S4-B3, S4-B5, S4-C1, S4-C2, S4-C3, S4-C5, S4-H1, S4-H2, S4-H3, S4-H4, S4-K1, S4-K3, S4-N1, S4-N2, S4-N3, S4-X1, S5-A1, S5-A2, S5-A3, S5-H1, S5-H2, S5-H3, S5-H4, S5-K6, S5-P1, S5-P2, S5-W2, S5-X4 | closed form, scikit-fem | 0.25–2 | 1,017–275,838 | 1 / 1 |
| Steady heat | Assembly | AS2, AS4, AS4R, AS5, AS8, AS13, AS18, AS30 | closed form | 2 | 1,978–3,848 | 1 / 2 |
| Transient heat | Part document | TH1b, TH1c, TH1d, TH2, TH2b, TH3c, TH3d, TH4, TH4b | closed form | 0.25–2 | 1,017–318,822 | 1 / 1 |
| Transient heat | Assembly | no registered case | — | — | — | — |
| Electric | Part document | EJ1, EJ4, EJ5, EJ6 | closed form | 1–2 | 1,017–6,623 | 1 / 1 |
| Electric | Assembly | AS6, AS29 | closed form | 2 | 1,978–1,990 | 1 / 2 |
| Joule heating | Part document | EJ2, EJ3, IV1 | closed form | 0.5–2 | 1,017–43,127 | 1 / 1 |
| Joule heating | Assembly | no registered case | — | — | — | — |
| Coupled Joule heating | Part document | CJ1, CJ2 | closed form | 0.5–2 | 1,017–43,127 | 1 / 1 |
| Coupled Joule heating | Assembly | CA1 | closed form | 2 | 1,990 | 1 / 2 |
| Structural | Part document | CP2, EL1, EL2, EL3, EL4, EL5, EL6, EL7, IV2, RS1 | closed form | 0.25–2 | 1,017–71,294 | 1 / 1 |
| Structural | Assembly | AS3, AS7 | closed form | 2 | 1,990–2,034 | 1 / 2 |
| Thermo-structural | Part document | CT1, CT2, CT3, TE1, TE2, TE3, TE4, TE5 | closed form | 0.5–2 | 1,017–112,363 | 1 / 1 |
| Thermo-structural | Assembly | no registered case | — | — | — | — |
| Coupled thermo-elastic | Part document | C3F, CE7, CE8, CE9 | closed form | 0.25–2 | 1,017–8,199 | 1 / 1 |
| Coupled thermo-elastic | Assembly | no registered case | — | — | — | — |
| Sweep | Part document | SW1, SW2, SW3, SW4, SW7, SW8 | closed form | 2 | 1,017–1,955 | 1 / 1 |
| Sweep | Assembly | AS14 | closed form | 2 | 3,848 | 1 / 2 |

### Error against the reference

Each case's error against its reference at each size, coarsest first, beside the bound the case asserts, both in the quantity's unit; and the observed order of the error between consecutive sizes.

| Case | Study | Model | Quantity | h (mm): error / bound | Observed order | Source |
|---|---|---|---|---|---|---|
| S4-A7.checks | Steady heat | Part document | A unit change mm → m → mm leaves the mesh measures and the heat rate | 2: passes; error not printed | — | S1 |
| S4-A9.checks | Steady heat | Part document | A box with a closed cavity meshes the solid only | 2: passes; error not printed | — | S1 |
| S4-A10.checks | Steady heat | Part document | A closed cavity enclosed by two bonded bodies meshes the solid only and carries the series field exactly | 2: passes; error not printed | — | S1 |
| S4-B1.checks | Steady heat | Part document | Series walls bonded (k1 ≠ k2): one heat rate, interface temperature and flux continuous | 2: passes; error not printed | — | S1 |
| S4-B2.checks | Steady heat | Part document | Concentric cylindrical walls bonded | 1: passes; error not printed | — | S1 |
| S4-B3.checks | Steady heat | Part document | Separated interface with both bodies anchored: no heat crosses it | 2: passes; error not printed | — | S1 |
| S4-B5.checks | Steady heat | Part document | A source in one bonded body leaves through the other | 1: passes; error not printed | — | S1 |
| S4-C1.checks | Steady heat | Part document | Convection on one face: Q = AΔT/(L/k + 1/h) | 2: passes; error not printed | — | S1 |
| S4-C2.checks | Steady heat | Part document | Prescribed inward flux on one face | 2: passes; error not printed | — | S1 |
| S4-C3.checks | Steady heat | Part document | Flux in and convection out, no fixed temperature: convection anchors the solve | 2: passes; error not printed | — | S1 |
| S4-C5.checks | Steady heat | Part document | Convection on a curved face | 1: passes; error not printed | — | S1 |
| S4-H1.checks | Steady heat | Part document | Version 4 plates keep their rates (5 mm → 8 W, 8 mm → 5 W) and get the pinned run material | 2: passes; error not printed | — | S1 |
| S4-H2.checks | Steady heat | Part document | Hollow cylinder: Q = 2πkLΔT/ln(r2/r1) and the logarithmic profile | 1: passes; error not printed | — | S1 |
| S4-H3.checks | Steady heat | Part document | Solid cylinder with a body source: T(r) = Ts + q(R² − r²)/(4k), generated = outflow | 0.5: passes; error not printed | — | S1 |
| S4-H4.checks | Steady heat | Part document | Spherical shell: Q = 4πkΔT/(1/r1 − 1/r2) | 1: passes; error not printed | — | S1 |
| S4-K1.checks | Steady heat | Part document | A material change reuses the mesh and makes a new result | 2: passes; error not printed | — | S1 |
| S4-K3.checks | Steady heat | Part document | A condition-only change reuses the mesh | 1: passes; error not printed | — | S1 |
| S4-N1.checks | Steady heat | Part document | P1 convergence on the hollow cylinder at h = 2, 1, 0.5 and 0.25 mm | 2; 1; 0.5; 0.25: passes; error not printed | — | S1 |
| S4-N2.checks | Steady heat | Part document | P1 convergence of the source cylinder at h, h/2, h/4 | 1; 0.5; 0.25: passes; error not printed | — | S1 |
| S4-N3.checks | Steady heat | Part document | Every heat run of this corpus conserves heat | 2; 1; 0.5: passes; error not printed | — | S1 |
| S4-X1.checks | Steady heat | Part document | Plate with an off-centre hole, convection on top: against a stored independent reference | 1: passes; error not printed | — | S1 |
| S5-A1.checks | Steady heat | Part document | Heat along a slab with patterned slots is exact | 2: passes; error not printed | — | S1 |
| S5-A2.checks | Steady heat | Part document | A patterned pin-fin heat sink against an independent solve | 1; 0.5: passes; error not printed | — | S1 |
| S5-A3.checks | Steady heat | Part document | Heat through a shelled tube's wall | 1: passes; error not printed | — | S1 |
| S5-H1.checks | Steady heat | Part document | An imported box with its four edges along z bevelled carries the exact slab field | 2: passes; error not printed | — | S1 |
| S5-H2.checks | Steady heat | Part document | A round-tripped ring takes conditions on its cylindrical walls | 1: passes; error not printed | — | S1 |
| S5-H3.checks | Steady heat | Part document | A round-tripped plate's hole edge can be rounded and its wall heated | 1: passes; error not printed | — | S1 |
| S5-H4.checks | Steady heat | Part document | Convergence on a round-tripped ring | 2; 1; 0.5: passes; error not printed | — | S1 |
| S5-K6.checks | Steady heat | Part document | Heat through a wall five times thinner than the size | 1: passes; error not printed | — | S1 |
| S5-P1.checks | Steady heat | Part document | A box on an inclined plane meshes and carries the exact linear field | 2: passes; error not printed | — | S1 |
| S5-P2.checks | Steady heat | Part document | Convection on an inclined face | 2: passes; error not printed | — | S1 |
| S5-W2.checks | Steady heat | Part document | A condition on a group holds on all its faces | 1: passes; error not printed | — | S1 |
| S5-X4.checks | Steady heat | Part document | An external part meshes within the chord bound and conserves heat | 1: passes; error not printed | — | S1 |
| AS2.face_area_mm2 | Steady heat | Assembly | face area | 2: 2.84e-14 / 1.00e-7 mm2 | — | S1 |
| AS2.face_centroid_mm | Steady heat | Assembly | face centroid | 2: 2.13e-14 / 1.00e-9 mm | — | S1 |
| AS2.face_normal | Steady heat | Assembly | face normal | 2: 7.27e-15 / 1.00e-12 | — | S1 |
| AS4.balance_w | Steady heat | Assembly | heat balance | 2: 3.55e-14 / 3.20e-8 W | — | S1 |
| AS4.conditions_w | Steady heat | Assembly | heat rate through a held face | 2: 2.84e-14 / 3.20e-8 W | — | S1 |
| AS4.interfaces_w | Steady heat | Assembly | heat rate through an interface | 2: 0 / 3.20e-8 W | — | S1 |
| AS4.maximum_k | Steady heat | Assembly | largest temperature | 2: 0 / 3.20e-7 K | — | S1 |
| AS4.minimum_k | Steady heat | Assembly | smallest temperature | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS4R.balance_w | Steady heat | Assembly | heat balance | 2: 2.84e-14 / 3.20e-8 W | — | S1 |
| AS4R.conditions_w | Steady heat | Assembly | heat rate through a held face | 2: 3.55e-14 / 3.20e-8 W | — | S1 |
| AS4R.interfaces_w | Steady heat | Assembly | heat rate through an interface | 2: 0 / 3.20e-8 W | — | S1 |
| AS4R.maximum_k | Steady heat | Assembly | largest temperature | 2: 0 / 3.20e-7 K | — | S1 |
| AS4R.minimum_k | Steady heat | Assembly | smallest temperature | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS5.conditions_w | Steady heat | Assembly | heat rate through a held face | 2: 3.15e-14 / 3.20e-8 W | — | S1 |
| AS8.conditions_w | Steady heat | Assembly | heat rate through a held face | 2: 2.13e-14 / 6.40e-8 W | — | S1 |
| AS8.interfaces_w | Steady heat | Assembly | heat rate through an interface | 2: 0 / 6.40e-8 W | — | S1 |
| AS8.minimum_k | Steady heat | Assembly | smallest temperature | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS13.checks | Steady heat | Assembly | Reruns give the same record; a moved instance gives another mesh key | 2: passes; error not printed | — | S1 |
| AS18.checks | Steady heat | Assembly | A gap or a penetration of 1e-9 mm is a contact: AS4's 32 W | 2: passes; error not printed | — | S1 |
| AS30.balance_w | Steady heat | Assembly | heat balance | 2: 5.60e-14 / 1.25e-8 W | — | S1 |
| AS30.conditions_w | Steady heat | Assembly | heat rate through a held face | 2: 4.44e-14 / 1.25e-8 W | — | S1 |
| AS30.interfaces_w | Steady heat | Assembly | heat rate through an interface | 2: 1.99e-14 / 1.25e-8 W | — | S1 |
| TH1b.balance | Transient heat | Part document | heat balance, relative to the stored change | 1: 2.17e-15 / 1.00e-9 | — | S1 |
| TH1c.stored_j | Transient heat | Part document | stored heat | 0.25: 1.36e-2 / 1.52e-1 J | — | S1 |
| TH1c.temperature_k_on_faces | Transient heat | Part document | temperature on faces | 0.25: 9.69e-2 / 1.86e-1 K | — | S1 |
| TH1d.stored_j | Transient heat | Part document | stored heat | 0.25: 1.36e-2 / 3.59e-1 J | — | S1 |
| TH1d.temperature_k_on_faces | Transient heat | Part document | temperature on faces | 0.25: 9.69e-2 / 2.75e-1 K | — | S1 |
| TH2.balance | Transient heat | Part document | heat balance, relative to the stored change | 2: 1.48e-15 / 1.00e-9 | — | S1 |
| TH2b.balance | Transient heat | Part document | heat balance, relative to the stored change | 2: 4.83e-15 / 1.00e-9 | — | S1 |
| TH3c.stored_j | Transient heat | Part document | stored heat | 0.25: 1.61e-3 / 3.46e-2 J | — | S1 |
| TH3d.stored_j | Transient heat | Part document | stored heat | 0.25: 1.61e-3 / 8.70e-2 J | — | S1 |
| TH4.balance | Transient heat | Part document | heat balance, relative to the stored change | 1: 6.72e-15 / 1.00e-9 | — | S1 |
| TH4.mean_temperature_k | Transient heat | Part document | mean temperature | 1: 1.05e-1 / 2.26e-1 K | — | S1 |
| TH4.mesh_area | Transient heat | Part document | mesh area | 1: 5.58e-1 / 1.24e0 mm2 | — | S1 |
| TH4.mesh_volume | Transient heat | Part document | mesh volume | 1: 1.54e0 / 3.10e0 mm3 | — | S1 |
| TH4b.balance | Transient heat | Part document | heat balance, relative to the stored change | 1: 7.56e-15 / 1.00e-9 | — | S1 |
| TH4b.mean_temperature_k | Transient heat | Part document | mean temperature | 1: 1.78e-1 / 3.72e-1 K | — | S1 |
| TH4b.mesh_area | Transient heat | Part document | mesh area | 1: 5.58e-1 / 1.24e0 mm2 | — | S1 |
| TH4b.mesh_volume | Transient heat | Part document | mesh volume | 1: 1.54e0 / 3.10e0 mm3 | — | S1 |
| EJ1.conditions_a | Electric | Part document | current through a held face | 2: 1.35e-13 / 2.50e-8 A | — | S1 |
| EJ1.potential_nodal_max_error_v | Electric | Part document | nodal potential | 2: 1.46e-16 / 1.00e-9 V | — | S1 |
| EJ1.power_w | Electric | Part document | Joule power | 2: 5.77e-15 / 2.50e-9 W | — | S1 |
| EJ4.conditions_a | Electric | Part document | current through a held face | 1: 1.54e-2 / 3.10e-2 A | — | S1 |
| EJ5.conditions_a | Electric | Part document | current through a held face | 2: 1.78e-15 / 1.33e-8 A | — | S1 |
| EJ5.interfaces_a | Electric | Part document | current through an interface | 2: 1.78e-15 / 1.33e-8 A | — | S1 |
| EJ5.potential_v_on_contact | Electric | Part document | potential on a contact | 2: 4.34e-18 / 1.00e-11 V | — | S1 |
| EJ5.power_w | Electric | Part document | Joule power | 2: 2.78e-17 / 1.33e-10 W | — | S1 |
| EJ6.checks | Electric | Part document | Changing the shape invalidates the result and the rerun follows the new shape | 2: passes; error not printed | — | S1 |
| AS6.conditions_a | Electric | Assembly | current through a held face | 2: 2.20e-13 / 2.00e-8 A | — | S1 |
| AS6.interfaces_a | Electric | Assembly | current through an interface | 2: 2.59e-13 / 2.00e-8 A | — | S1 |
| AS6.power_w | Electric | Assembly | Joule power | 2: 2.20e-14 / 2.00e-9 W | — | S1 |
| AS6.resistance_ohm | Electric | Assembly | resistance | 2: 5.55e-17 / 5.00e-12 ohm | — | S1 |
| AS29.conditions_a | Electric | Assembly | current through a held face | 2: 6.82e-13 / 5.00e-7 A | — | S1 |
| AS29.interfaces_a | Electric | Assembly | current through an interface | 2: 2.00e-15 / 5.00e-8 A | — | S1 |
| AS29.power_w | Electric | Assembly | Joule power | 2: 3.41e-13 / 5.00e-7 W | — | S1 |
| AS29.resistance_ohm | Electric | Assembly | resistance | 2: 1.30e-18 / 2.00e-12 ohm | — | S1 |
| EJ2.checks | Joule heating | Part document | Steady Joule heating in the bar gives a quadratic temperature | 2; 1; 0.5: passes; error not printed | — | S1 |
| EJ3.balance | Joule heating | Part document | heat balance, relative to the stored change | 2: 5.68e-15 / 1.00e-9 | — | S1 |
| EJ3.stored_j | Joule heating | Part document | stored heat | 2: 5.86e-14 / 1.00e-8 J | — | S1 |
| EJ3.temperature_k_in_body | Joule heating | Part document | temperature in the body | 2: 0 / 3.03e-7 K | — | S1 |
| IV1.checks | Joule heating | Part document | An independent P1 assembly on the route's own mesh gives the same discrete solution | 2: passes; error not printed | — | S1 |
| CJ1.current_a | Coupled Joule heating | Part document | current | 2: 4.24e-11 / 1.36e-7 A | — | S1 |
| CJ2.checks | Coupled Joule heating | Part document | A steady bar held at both ends with a linear sigma(T): R2's first integral, second order in h | 2; 1; 0.5: passes; error not printed | — | S1 |
| CA1.current_a | Coupled Joule heating | Assembly | current | 2: 2.77e-11 / 1.37e-7 A | — | S1 |
| CA1.interface_current_a | Coupled Joule heating | Assembly | current through the contact | 2: 2.78e-11 / 1.37e-7 A | — | S1 |
| CA1.interface_w | Coupled Joule heating | Assembly | heat at the contact | 2: 1.34e-14 / 8.00e-10 W | — | S1 |
| CA1.temperature_k_in_body | Coupled Joule heating | Assembly | temperature in the body | 2: 2.86e-10 / 1.00e-6 K | — | S1 |
| CP2.difference_load_work_j | Structural | Part document | difference in work of the loads | 2: 2.22e-16 / 2.00e-10 J | — | S1 |
| CP2.difference_max_displacement_mm | Structural | Part document | difference in largest displacement | 2: 3.82e-17 / 2.03e-11 mm | — | S1 |
| CP2.difference_max_von_mises_pa | Structural | Part document | difference in largest von Mises stress | 2: 0 / 2.00e-1 Pa | — | S1 |
| CP2.difference_reactions_n | Structural | Part document | difference in reaction force | 2: 0 / 1.00e-5 N | — | S1 |
| EL1.displacement_nodal_max_error_mm | Structural | Part document | nodal displacement | 2: 6.10e-20 / 2.00e-14 mm | — | S1 |
| EL1.face_mean_displacement_mm | Structural | Part document | mean face displacement | 2: 2.43e-17 / 2.00e-11 mm | — | S1 |
| EL1.load_work_j | Structural | Part document | work of the loads | 2: 2.22e-16 / 2.00e-10 J | — | S1 |
| EL1.loads_n | Structural | Part document | applied load | 2: 0 / 1.00e-5 N | — | S1 |
| EL1.principal_stress_pa | Structural | Part document | principal stress | 2: 3.01e-6 / 2.00e-1 Pa | — | S1 |
| EL1.reactions_n | Structural | Part document | reaction force | 2: 9.09e-12 / 1.00e-5 N | — | S1 |
| EL1.strain_energy_j | Structural | Part document | strain energy | 2: 2.36e-16 / 1.00e-10 J | — | S1 |
| EL1.von_mises_pa | Structural | Part document | von Mises stress | 2: 3.25e-6 / 2.00e-1 Pa | — | S1 |
| EL2.displacement_nodal_max_error_mm | Structural | Part document | nodal displacement | 1: 3.78e-19 / 6.00e-15 mm | — | S1 |
| EL2.principal_stress_pa | Structural | Part document | principal stress | 1: 3.28e-6 / 4.23e-2 Pa | — | S1 |
| EL2.von_mises_pa | Structural | Part document | von Mises stress | 1: 2.36e-6 / 5.70e-2 Pa | — | S1 |
| EL3.face_mean_displacement_mm | Structural | Part document | mean face displacement | 1: 2.37e0 / 4.76e0 % | — | S1 |
| EL4.face_mean_displacement_mm | Structural | Part document | mean face displacement | 1: 2.29e0 / 4.61e0 % | — | S1 |
| EL5.radial_displacement_max_error_mm | Structural | Part document | radial displacement | 0.5: 3.12e-1 / 6.23e-1 % | — | S1 |
| EL5.radial_displacement_mean_mm | Structural | Part document | mean radial displacement | 0.5: 1.51e-1 / 3.01e-1 % | — | S1 |
| EL6.radial_displacement_max_error_mm | Structural | Part document | radial displacement | 0.5: 2.22e0 / 4.44e0 % | — | S1 |
| EL6.radial_displacement_mean_mm | Structural | Part document | mean radial displacement | 0.5: 1.01e0 / 2.02e0 % | — | S1 |
| EL7.face_mean_displacement_mm | Structural | Part document | mean face displacement | 0.25: 4.00e-2 / 1.73e-1 % | — | S1 |
| IV2.checks | Structural | Part document | The independent elastic solver on the route's own mesh gives the same displacements | 1: passes; error not printed | — | S1 |
| RS1.face_mean_displacement_mm | Structural | Part document | mean face displacement | 2: 2.43e-17 / 2.00e-11 mm | — | S1 |
| AS3.conditions_w | Structural | Assembly | heat rate through a held face | 2: 1.61e-14 / 2.00e-9 W | — | S1 |
| AS3.load_work_j | Structural | Assembly | work of the loads | 2: 5.20e-18 / 1.25e-11 J | — | S1 |
| AS3.max_displacement_mm | Structural | Assembly | largest displacement | 2: 0 / 1.25e-15 mm | — | S1 |
| AS3.max_von_mises_pa | Structural | Assembly | largest von Mises stress | 2: 1.57e-7 / 5.00e-2 Pa | — | S1 |
| AS3.maximum_k | Structural | Assembly | largest temperature | 2: 0 / 5.00e-9 K | — | S1 |
| AS3.minimum_k | Structural | Assembly | smallest temperature | 2: 0 / 5.00e-9 K | — | S1 |
| AS7.load_work_j | Structural | Assembly | work of the loads | 2: 1.78e-15 / 6.00e-10 J | — | S1 |
| AS7.max_displacement_mm | Structural | Assembly | largest displacement | 2: 5.55e-17 / 6.01e-11 mm | — | S1 |
| AS7.max_von_mises_pa | Structural | Assembly | largest von Mises stress | 2: 5.42e-6 / 2.00e-1 Pa | — | S1 |
| AS7.reactions_n | Structural | Assembly | reaction force | 2: 3.27e-11 / 1.00e-5 N | — | S1 |
| CT1.displacement_nodal_max_error_mm | Thermo-structural | Part document | nodal displacement | 2: 6.78e-20 / 2.73e-14 mm | — | S1 |
| CT1.face_mean_displacement_mm | Thermo-structural | Part document | mean face displacement | 2: 2.43e-17 / 2.73e-11 mm | — | S1 |
| CT1.thermal_strain_extremes | Thermo-structural | Part document | thermal strain extremes | 2: 0 / 1.37e-12 | — | S1 |
| CT1.von_mises_pa | Thermo-structural | Part document | von Mises stress | 2: 4.19e-6 / 2.73e-1 Pa | — | S1 |
| CT2.principal_stress_pa | Thermo-structural | Part document | principal stress | 2: 2.22e-6 / 2.46e-1 Pa | — | S1 |
| CT2.reactions_n | Thermo-structural | Part document | reaction force | 2: 5.46e-12 / 1.23e-5 N | — | S1 |
| CT2.thermal_strain_extremes | Thermo-structural | Part document | thermal strain extremes | 2: 0 / 1.37e-12 | — | S1 |
| CT2.von_mises_pa | Thermo-structural | Part document | von Mises stress | 2: 2.24e-6 / 2.46e-1 Pa | — | S1 |
| CT3.checks | Thermo-structural | Part document | A clamped bar with a linear temperature and E(T): N from int dx / E(T(x)), second order in h | 2; 1; 0.5: passes; error not printed | — | S1 |
| TE1.displacement_nodal_max_error_mm | Thermo-structural | Part document | nodal displacement | 2: 7.12e-20 / 2.40e-14 mm | — | S1 |
| TE1.face_mean_displacement_mm | Thermo-structural | Part document | mean face displacement | 2: 2.08e-17 / 2.40e-11 mm | — | S1 |
| TE1.reactions_n | Thermo-structural | Part document | reaction force | 2: 2.53e-12 / 1.20e-5 N | — | S1 |
| TE1.von_mises_pa | Thermo-structural | Part document | von Mises stress | 2: 3.89e-6 / 2.40e-1 Pa | — | S1 |
| TE2.displacement_nodal_max_error_mm | Thermo-structural | Part document | nodal displacement | 2: 3.73e-20 / 1.56e-14 mm | — | S1 |
| TE2.principal_stress_pa | Thermo-structural | Part document | principal stress | 2: 2.99e-6 / 2.40e-1 Pa | — | S1 |
| TE2.reactions_n | Thermo-structural | Part document | reaction force | 2: 5.46e-12 / 1.20e-5 N | — | S1 |
| TE3.overlap_mm | Thermo-structural | Part document | overlap | 2: 1.56e-17 / 1.20e-11 mm | — | S1 |
| TE3.von_mises_pa | Thermo-structural | Part document | von Mises stress | 2: 3.99e-6 / 2.40e-1 Pa | — | S1 |
| TE4.face_mean_displacement_mm | Thermo-structural | Part document | mean face displacement | 0.5: 2.63e0 / 5.33e0 % | — | S1 |
| TE5.checks | Thermo-structural | Part document | The 6a slab's transient temperature loads a laterally held slab | 1; 0.5: passes; error not printed | — | S1 |
| C3F.current_a | Coupled thermo-elastic | Part document | current | 2: 3.85e-11 / 8.25e-8 A | — | S1 |
| C3F.principal_stress_pa | Coupled thermo-elastic | Part document | principal stress | 2: 5.14e-4 / 1.30e2 Pa | — | S1 |
| C3F.temperature_k_in_body | Coupled thermo-elastic | Part document | temperature in the body | 2: 2.57e-10 / 1.00e-6 K | — | S1 |
| C3F.thermoelastic_w_each_interval | Coupled thermo-elastic | Part document | thermoelastic heat per interval | 2: 7.40e-32 / 2.00e-10 W | — | S1 |
| CE7.face_mean_displacement_mm | Coupled thermo-elastic | Part document | mean face displacement | 2: 3.12e-12 / 2.00e-10 mm | — | S1 |
| CE7.stored_j | Coupled thermo-elastic | Part document | stored heat | 2: 3.87e-10 / 2.00e-8 J | — | S1 |
| CE7.temperature_k_in_body | Coupled thermo-elastic | Part document | temperature in the body | 2: 1.93e-10 / 3.10e-7 K | — | S1 |
| CE7.thermoelastic_w_each_interval | Coupled thermo-elastic | Part document | thermoelastic heat per interval | 2: 7.03e-11 / 1.80e-9 W | — | S1 |
| CE7.von_mises_pa | Coupled thermo-elastic | Part document | von Mises stress | 2: 1.48e-7 / 1.00e-2 Pa | — | S1 |
| CE8.face_mean_displacement_mm | Coupled thermo-elastic | Part document | mean face displacement | 0.25: 9.66e-6 / 1.18e-4 mm | — | S1 |
| CE8.temperature_k_on_faces | Coupled thermo-elastic | Part document | temperature on faces | 0.25: 6.62e-3 / 2.90e-2 K | — | S1 |
| CE9.principal_stress_pa | Coupled thermo-elastic | Part document | principal stress | 2: 5.96e-8 / 3.80e-2 Pa | — | S1 |
| CE9.stored_j | Coupled thermo-elastic | Part document | stored heat | 2: 0 / 3.80e-8 J | — | S1 |
| CE9.temperature_k_in_body | Coupled thermo-elastic | Part document | temperature in the body | 2: 0 / 3.19e-7 K | — | S1 |
| CE9.thermoelastic_w_each_interval | Coupled thermo-elastic | Part document | thermoelastic heat per interval | 2: 4.07e-31 / 3.80e-9 W | — | S1 |
| SW1.checks | Sweep (Electric) | Part document | A bar's resistance swept over its length: R = L / (sigma A) at every point | 2: passes; error not printed | — | S1 |
| SW2.checks | Sweep (Steady heat) | Part document | Heat through a slab swept over its thickness: k A dT / t, the steady heat run swept | 2: passes; error not printed | — | S1 |
| SW3.checks | Sweep (Structural) | Part document | A bar's extension swept over its length: delta = F L / (E A) | 2: passes; error not printed | — | S1 |
| SW4.load_work_j | Sweep (Structural) | Part document | work of the loads | 2: 8.88e-16 / 8.00e-10 J | — | S1 |
| SW4.max_displacement_mm | Sweep (Structural) | Part document | largest displacement | 2: 1.53e-16 / 8.11e-11 mm | — | S1 |
| SW7.conditions_w | Sweep (Transient heat) | Part document | heat rate through a held face | 2: 2.84e-14 / 9.43e-8 W | — | S1 |
| SW8.conditions_a | Sweep (Electric) | Part document | current through a held face | 2: 1.14e-13 / 5.00e-8 A | — | S1 |
| SW8.power_w | Sweep (Electric) | Part document | Joule power | 2: 5.77e-15 / 2.50e-9 W | — | S1 |
| SW8.resistance_ohm | Sweep (Electric) | Part document | resistance | 2: 9.54e-18 / 4.00e-12 ohm | — | S1 |
| AS14.checks | Sweep (Steady heat) | Assembly | A sweep of the part's width changes both instances | 2: passes; error not printed | — | S1 |

Notes on cases:

- S4-N3.checks: N3 has no mesh of its own: it re-runs the other 29 wired heat cases of stages 3 and 4 and checks each run's heat balance. Its sizes are those runs' sizes, at each h the largest of their meshes.

### Largest run measured

| Study | Model | Shape or case | Tetrahedra | Wall time (s) | Peak memory (MB) | Platform | Source |
|---|---|---|---|---|---|---|---|
| Steady heat | Part document | S4-N1.checks | 275,838 | 45.7 | 446.3 | Linux | S1 |
| Steady heat | Assembly | AS8.conditions_w | 3,848 | 2.1 | 119.2 | Linux | S1 |
| Transient heat | Part document | TH3d.stored_j | 318,822 | 313.2 | 1,595.9 | Linux | S1 |
| Electric | Part document | EJ4.conditions_a | 6,623 | 3.2 | 129.0 | Linux | S1 |
| Electric | Assembly | AS6.conditions_a | 1,990 | 2.2 | 120.2 | Linux | S1 |
| Joule heating | Part document | EJ2.checks | 43,127 | 11.5 | 224.3 | Linux | S1 |
| Coupled Joule heating | Part document | CJ2.checks | 43,127 | 47.2 | 241.4 | Linux | S1 |
| Coupled Joule heating | Assembly | CA1.current_a | 1,990 | 97.5 | 129.0 | Linux | S1 |
| Structural | Part document | EL7.face_mean_displacement_mm | 71,294 | 17.9 | 637.0 | Linux | S1 |
| Structural | Assembly | AS3.conditions_w | 2,034 | 2.0 | 128.4 | Linux | S1 |
| Thermo-structural | Part document | TE4.face_mean_displacement_mm | 112,363 | 29.8 | 1,108.0 | Linux | S1 |
| Coupled thermo-elastic | Part document | CE8.face_mean_displacement_mm | 8,199 | 436.6 | 494.9 | Linux | S1 |
| Sweep | Part document | SW3.checks | 1,955 | 5.7 | 127.8 | Linux | S1 |
| Sweep | Assembly | AS14.checks | 3,848 | 4.0 | 119.2 | Linux | S1 |

### Time model error

Recorded wall time over the estimate's time, per study, over the recorded runs that give both ([stage 7c section 3.2](cad_stage7c.md#32-the-time-model-keeps-its-coefficients)).

no recorded run with an estimate

### Limits

| Limit | Value | Source |
|---|---|---|
| Instances per assembly | 64 | S3 |
| Part definitions per assembly | 32 | S3 |
| Bodies per assembly | 256 | S3 |
| Tetrahedra per heat or electric run (steady, transient, electric, Joule) | 900,000 | S4 |
| Tetrahedra per run with a structure (structural, thermo-structural) | 750,000 | S4 |
| Tetrahedra per run of another three-dimensional document | 600,000 | S4 |
| Memory per run when measured (MB) | 8,192 | S2 |
| Time per study run (s) | 900 | S2 |

### Validity

- Shapes measured: —
- Platforms measured: Linux

| Source | File | Commit | Machine |
|---|---|---|---|
| S1 | `tests/simcase/data/cad_support_measurements.json` | `f7f4455e0` | Linux, 4 cores |
| S2 | `docs/packages/simcase/cad_document_v12.md` | `9199d4c7c` | — |
| S3 | `docs/packages/simcase/cad_document_v13.md` | `9199d4c7c` | — |
| S4 | `docs/packages/simcase/cad_document_v16.md` | `e98b9c2e1` | — |
<!-- END generated by tools/cad_support_page.py -->
