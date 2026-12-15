# Studio CAD: supported range and limits

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_support.md)

[Experimental workspace](workspace.md#dimensioned-cad-documents) · [CAD document version 9](cad_document_v9.md) · [Third-party components](../../third-party.md#source-built-executable)

What Studio CAD builds and solves, with every limit and its default in one place: the readers and
the worker (this section), and meshing, studies and runs (track C's sections). Each limit names the
refusal a document or run that passes it receives; the contracts of versions 4 to 12 remain the
normative text, and this page follows them.

## Building models: the readers and the worker

The worker (`openphysics-cad-worker`) is optional and built from source
([workspace](workspace.md#dimensioned-cad-documents), [notices](../../third-party.md#source-built-executable)).
Studio and the worker read the same document grammar; the worker replays it with SolidCraft v0.55.0
and returns bodies, faces and, for meshing, the PLC (worker protocol 8). It holds no state between
runs: every run, and every point of a sweep, replays its whole document.

### Features

| Feature | Since | What it takes |
|---|---|---|
| Sketches (points, lines, arcs, circles, constraints) on a built-in plane, a workplane or a planar face | v4, v5 | solved before the features; a sketch that is over- or under-constrained is `CAD_SKETCH_CONSTRAINTS` |
| Extrude, revolve, hole, boolean (`new`, `join`, `cut`, `intersect`) | v5 | closed regions of one sketch; a hole on a sketch of points only |
| Side splits, face references that follow edits | v4, v5 | |
| STEP import of a closed solid from a file kept in the document | v7 | what the kernel reads of AP203, AP214 and AP242 (editions 1–4): solids that read as closed and valid, or that the repair below makes valid |
| Fillet and chamfer on edges, face offset and delete | v7 | edges named by their two faces |
| Shell, linear, circular and mirror patterns, draft | v8 | |
| Sweep along a tangent path of lines and arcs, or a helix; loft through closed sections | v9 | |

### Size limits of a document

| Limit | Value | Refusal |
|---|---|---|
| Document without its file texts (compact JSON) | 131,072 bytes | `CAD_SIZE` |
| Files kept in the document | 64, holding at most 10 MiB together | `CAD_RANGE`, `CAD_SIZE` |
| Commands | 128 | `CAD_RANGE` |
| Per sketch: points; lines, arcs, circles (each); constraints | 64; 64; 192 | `CAD_RANGE` |
| Workplanes | 32 | `CAD_RANGE` |
| Materials, body settings, interfaces | 128 each | `CAD_RANGE` |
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
- **Repair.** A closed solid that fails the validity check is repaired before it is refused: first
  each vertex that lies off its edges' curves by at most 0.001 mm is moved to the point those curves
  share, then the kernel's repair runs once with a gap of 0.001 mm (version 7 section 4). A solid still
  invalid is `CAD_IMPORT` `invalid`.
- **Known open item.** The kernel's repair reports half a vertex's offset as the gap it closes, so in a
  file laid out as the worker's own export a vertex up to 0.002 mm off its edges is still accepted
  (0.00199 mm accepted, 0.00201 mm refused); in U7's file 0.0011 mm is refused.

### Known not to work

| Case | What happens |
|---|---|
| A sweep or sweep point whose value breaks a sketch (a constraint that cannot be met) | `CAD_SKETCH_CONSTRAINTS` for that document or point |
| A loft that the pinned kernel cannot skin (acceptance case T-156) | `CAD_LOFT` `kernel` |
| Loft sections whose centres turn back along the loft | `CAD_LOFT` `order` |
| A sweep whose profile reaches past a bend's centre; helix turns that overlap | `CAD_SWEEP` `self_intersection`, `helix` `overlap` |
| The area of an offset disc's face (acceptance case W3) | the kernel's integral is 1.7e-9 relative off, above the corpus's 1e-9; open |
| The bounding box of a body with free-form faces other than helix walls | the kernel's box of the faces' nets; exact only for bodies of helix walls and planes (up to 1.6e-4 mm off on a helix about a tilted axis otherwise) |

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
| Elements: the expected tetrahedra (version 6 section 8) | at most 600,000 | `CAD_MESH_LIMIT` `reason` `elements` |
| Memory: the solve's calibrated peak memory before meshing | at most the memory limit | `CAD_MESH_LIMIT` `reason` `memory` |
| Mesh quality: positive volumes, every body and face present, face areas within 10⁻⁶ and body volumes within 10⁻⁶ plus the curved faces' deviation, no sliver (`V / h³` at least 10⁻¹²), a cone face sampled on its lattice with no angle below 15 degrees | as versions 6 and 9 state | `CAD_MESH_QUALITY` `reason` `orientation`, `missing`, `area`, `volume`, `sliver`, `angle`, `mesher` |
| A worker replay longer than its limit | 20 s | `CAD_WORKER` `timeout` |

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

**Field transfer.** Between two meshes the server moves the temperature by P1 interpolation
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
| Memory limit of one solve | 8,192 MB, or `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` | before meshing `CAD_MESH_LIMIT` `memory`; on the mesh `CAD_RESULT_LIMIT` `memory`, `params` `{values, limit}` in MB |
| Resident memory of the solve child while it solves | the same limit, held by a watchdog (below) | `CAD_RESULT_LIMIT` `memory`, `params` `{reason, limit, mechanism, peak_mb}`, no record |
| A transient solve's temperature history, (steps + 1) × N | 2 × 10⁷ values | `CAD_RESULT_LIMIT` `solve` |
| A transient record's saved temperatures, saved × N | 5 × 10⁶ values | `CAD_RESULT_LIMIT` `record` |
| Time of a study run, and of each point of a sweep | 900 s | `CAD_RUN_TIMEOUT` (a sweep records the point and goes on) |
| Time of the synchronous steady heat route | 180 s | `CAD_HEAT_TIMEOUT` |
| Runs at once | one compute slot | `CAD_HEAT_BUSY` |
| A CAD request body (a document and its files) | 128 KiB plus 20 MiB | HTTP 413 |
| An export request body (a record with its maps) | 256 MiB | HTTP 413 |

The memory model, in MB with T tetrahedra and N nodes, is 145 + k T / 1000 with k = 1.851 (steady
heat), 2.493 (transient heat, plus 8 × 10⁻⁶ per node and step beyond 10), 3.262 (electric) and 9.061
(structural); a Joule or thermo-structural run takes the largest of its solves. Before meshing, T is
1.85 times the expected tetrahedra and N is 0.35 T. Within the element limit only structural runs can
reach 8,192 MB: refused before meshing above about 480,000 expected tetrahedra. The estimate route also
gives the expected time, 2.2 + Σ k T / 1000 s with k = 0.169, 0.370, 0.281 and 0.282, plus 0.001 T /
1000 s per transient step beyond 10. It is an estimate only; nothing is refused for it. When the typical time is
over the 900 s limit (a run's `time_s`, or any point of a sweep), the estimate adds `warning`
`time_over_limit` with `{time_s, limit_s}`, plus `iterations` for a coupled study and `points`, the sweep values
concerned; the run can still be started (version 14 section 9).
Beside `memory_mb` (the model above, which alone refuses), the estimate gives `memory_advice_mb`, advice
only: the largest of the model, a term per solver path (on galerkin's direct path 145 + 3.0 T / 1000 +
14 F / 10⁶ MB with the factor's entries F = c n^1.65, c 1.80 electric and 1.62 structural; on the
structural conjugate-gradient path 145 + 7.0 T / 1000 MB) and, for a coupled study, 145 + 2.49 Σ k T / 1000
MB over the parts it solves. Before meshing the free unknowns n are taken as N (electric) or 3N
(structural), and a structural solve above 10,000 of them takes the larger of its two path terms, since its
path depends on how far the body reaches from its supports (version 12 section 15, version 14 section 9). Both models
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
with OpenBLAS's allocation message) is refused with `mechanism` and `peak_mb` null.

**Sweeps.** The points run in the order of their values, each a whole run (its document's checks,
meshing, the size checks, the solve). A refused point is recorded with its code, path and params and
the next point runs; cancelling keeps the finished points and marks the running one and the rest
`cancelled`, and with no finished point nothing is kept (`CAD_RUN_CANCELLED`). The status names the
running point (`point` of `points`).

**Measured cost.** Every record carries `measured`: the elapsed seconds, the seconds of each phase
(`mesh`, `electric`, `heat`, `structure`) and the solve child's own peak resident memory, null on
platforms other than Linux. It is not part of what the record means.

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
| The memory cap on Windows and macOS | Written but not yet run there; Windows' backstop (3 × the limit plus 64 MB plus 512 MB of commit) is provisional. |
| A model at F = 400 on a slower processor | Its replay for meshing was measured at 12.2 s (version 9, 400 holes) and 14.9 to 16.0 s (stage 6c, a hole of 16 points patterned 25 times), against the worker's 20 s limit; a slower machine may still reach `CAD_WORKER` `timeout`. |
| Steady heat sweep points cancelled while solving | The steady heat child runs to its end (at most 180 s) and its answer is discarded. |
