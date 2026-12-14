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
