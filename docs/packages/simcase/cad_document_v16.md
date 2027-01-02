# CAD document version 16: imports, clean-up for analysis and regions

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v16.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 15](cad_document_v15.md) · [Version 13](cad_document_v13.md) · [Version 7](cad_document_v7.md) · [Support](cad_support.md)

**Status: implemented, apart from two parts.** The CAD worker and Studio read, check and run sections 3 to 7:
the IGES listing and import, the listing's `issues`, per-solid keys and open-shell keys, and the `repair`,
`defeature`, `enclosure` and `cavity` commands. A STEP assembly
opens as an assembly document, and its file can be replaced (sections 4.2 and 4.3). Not built yet: the enclosure
around an assembly (section 6.1, planned) and the import preview (section 10, planned, Q11). Second-order elements (section 15) are built;
curved second-order elements (section 17) are built, with the key opt-in, and a
study's bodies (section 18) is built. Self-weight and a uniform acceleration (section 19) are built. Adding files to an assembly (section 27) and second-order elements in a steady heat run (section 28) are drafts. A new structural study
starts at second order where that fits (section 29, built). The CAD worker has a memory limit (section 30, built), and a solve's follows the computer's
memory (section 31, built); a second-order
structure's factorization is counted by what it holds (section 32, built). This page is the contract for stage 8 of Studio CAD, its
first round: what a STEP file brings into a model (stage 8b), the operations that prepare an imported or
built shape for analysis (stage 8c), and the regions an analysis needs beside the parts (stage 8d).
The parts of section 13 implement it, and
the acceptance cases are registered apart from them (section 12). The user decided Q3, Q5 and Q9 on 2026-12-22
(stay within the pinned kernel), Q10, Q13 and Q14, and the coordinator Q1, Q2, Q4, Q4a, Q6 to Q8, Q11 and Q12
(section 14). A later change may amend this page. The amending change must edit this
page, its Korean counterpart and the affected tests together.

Version 16 extends [version 15](cad_document_v15.md). Where this page does not restate a rule, the
version 15 section applies unchanged, and through it versions 14 to 4. Version 16 adds:

- **STEP import of an assembly** as an assembly document (version 13): each part of the file a part
  definition, each placement an instance; names and colours kept for display (section 4);
- **diagnostics of open shells and face sets** in the file listing and in the `open` refusal, with what a
  repair would close (section 4.4);
- **IGES** import through the same reader, with its coverage and face references (section 4.6);
- two **clean-up features**: `repair` (gaps, and short edges and sliver faces at the kernel's tolerance
  scale) and `defeature` (small holes, fillets and chamfers removed by size) (section 5);
- two **region features**: `enclosure` (a box, cylinder or sphere around bodies, with a margin) and
  `cavity` (the void inside a body as a body of its own), and the rule for faces two bodies share
  (section 6);
- the **limits** of each operation and their refusals (sections 7 and 9).

Not in this version (section 14): merging faces (`merge_faces`), for a later version once the kernel
exposes it (the pin stays v0.55.0, Q5); healing that moves geometry beyond the kernel's tolerance-scale
heal (Q3); mid-surface extraction for shells, virtual topology beyond merging faces, and parametric links
to other CAD systems (Q9); regions enclosed by several bodies together (Q7); recognition of features by
anything but face kind and size (such as bosses, ribs and slots); IGES export, Parasolid, ACIS and native
formats; and mirrored or scaled placements.

**Why a new version.** The clean-up and region features are commands that a version 15 reader refuses
(`CAD_SCHEMA`, an unknown `op`), and the import's new keys (`format`, `name`, `appearance`) are unknown
keys there too. A version 16 file is refused by version 15 readers with `CAD_VERSION_NEWER`. The upgrade
from version 15 changes only the version (section 11).

**Kernel.** The kernel stays the one version 7 names (SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`).
Every operation below is stated against what that revision offers publicly, and the table in section 8
says which call each uses. Where the pinned revision has no public call for an operation, the operation
is marked so and its question is in section 14: changing the pin is the user's decision.

## 1. Document

The document shape of version 15, part document or assembly, with `version` 16. A part document's
`commands` and a part definition's `commands` may hold the features of sections 5 and 6; a file entry may
carry `format` (section 3); an `import` may carry `surfaces` (section 4.8), `name` and `appearance`, and an instance of an
assembly `source` (section 4). Nothing else changes.

## 2. Identifiers

The prefixes of version 4 and version 13, and `repair`, `defeature`, `enclosure` and `cavity` for
the new features. A body made by `enclosure` or `cavity` takes a new body ID from the document's
`next_id`, as an `import` does.

## 3. Files

A file entry is version 7's `{"id", "name", "sha256", "bytes", "text"}` with an optional
`"format": "step" | "iges"`. A file without `format` is STEP, so every version 15 file entry means what it
meant. The text rules of version 7 section 3 hold for both formats (IGES is fixed-column ASCII; a file that
does not decode, or holds a control character other than TAB, LF and CR, is refused with `CAD_IMPORT`
`encoding`). The 10 MiB total of version 7 is unchanged.

`format` is chosen when the file is added, from its first line and not from its name: a file whose first
line is `ISO-10303-21;` is STEP; a file whose first line is at least 80 characters long and has the letter
`S`, `C` or `B` in column 73 and the sequence number 1, right-justified, in columns 74 to 80 (blanks or zeros
before it, so both `S      1` and `S0000001`) is IGES. `S` is the fixed-column ASCII form; a compressed IGES
file (`C` in column 73) or a binary one (`B`) is refused
with `CAD_IMPORT` `format`, `params` `{"format": "iges", "form": "compressed"}` or `{"format": "iges", "form": "binary"}`. Any other file is refused with `CAD_IMPORT` `format`, `params` `{"format": null, "found"}`, `found` the first 80 characters.

## 4. Import

### 4.1 One solid, as in version 7

`{"op": "import", "id", "file", "body", "item", "occurrence", "name"?, "appearance"?}`. `file`, `body`,
`item` and `occurrence` are version 7's, with the same rules and refusals. New:

- `name`: the solid's display name, 1 to 80 characters, not only spaces; Studio fills it from the reader
  (the solid's label, else its part's name) and the user may edit it. It is not a reference: renaming
  changes no face, condition or mesh key. Renaming is one history entry, undone like any edit.
- `appearance`: `{"color": [r, g, b]}`, each 0 to 1, from the file's presentation style of the solid
  (the kernel's surface colour), or as the user sets it. Display only: it is in no mesh key and no record.

A version 15 import (neither key) reads and replays as before.

### 4.2 An assembly file as an assembly document

**Status: built.** The worker lists the file's tree and reads an import `unplaced`, the readers take the keys of
sections 4.2.3 and 4.2.4 and give their refusals, and Studio builds the document and replaces its file (section 4.3).
Importing chosen solids into a part document stays offered beside the assembly, and is the import dialog's default.

Importing a STEP file whose product tree places parts (`NEXT_ASSEMBLY_USAGE_OCCURRENCE`) may make an
**assembly document** (version 13) instead of bodies of one part. The worker lists the tree (section 4.2.1);
Studio builds the document from the listing (section 4.2.2), with no request of its own; the part definitions'
imports read each product once, unplaced (section 4.2.3); the file's text is held once (section 4.2.4).

#### 4.2.1 The listing's `tree`

`--step-list` gives `tree` after `solids`: `null` for a file without `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, else
`{"products", "occurrences"}`, from the kernel's product tree (each node's name, its transform in its parent in mm,
its own solids' items and its children). A node that holds solids is an **occurrence**; nodes that hold none are
kept only through the placements they compose (nested assemblies are flattened). An occurrence's composed transform
is T(root) · … · T(node), each T as the kernel stores it (x′ = R x + t); a root's own transform need not be the
identity.

- `products`: one entry per product that holds solids, in the order of its first occurrence, `{"name", "items"}`:
  `name` the node's name (the product's, as the listing's `names` give it), `items` the STEP items of its own solids
  that the reader placed in it, in reader order. Two nodes are one product when they hold the same items, in the same
  order; a solid the reader left out keeps its slot but is not an item, so two nodes that differ only by a left-out
  solid are two products.
- `occurrences`: one entry per occurrence, depth first in reader order,
  `{"occurrence", "product", "root", "name", "placement", "determinant", "scale"}`:
  - `occurrence` the path of child positions as in `solids` (section 4), `product` the index in `products`,
    `root` `true` for a root node's own solids (a path of length 1);
  - `name` the listing's `instance` of the occurrence's first solid where it is not empty, else the node's name;
  - `placement` the transform the file composes from the root to the node (the product of every transform along
    the path), as version 13's placement `{"translation", "rotation"}` in mm, `{}` for the identity. The worker
    writes it, so Studio converts no matrix. `translation` is omitted only when its three numbers are exactly 0.
    Entries of R within 1e-12 of 0 or ±1 are taken as exact; `rotation` is omitted when R is then the identity, and a
    quarter or half turn about x, y or z has an axis of entries 0 and ±1 and the angle exactly 90 or 180. Otherwise
    the angle is atan2(s, c) in degrees, with c = (trace R − 1)/2 and s = |vee(R − Rᵀ)|/2, and the axis is
    vee(R − Rᵀ) made unit; near a half turn, where vee vanishes, the axis is the longest column of (R + Rᵀ)/2 − c I,
    made unit and turned toward vee. At exactly 180° the first nonzero entry of the axis is positive, as version 13
    section 4 requires. Read back by version 13's construction, the rotation is R to about 1e-15: the same to
    rounding, not to the bit;
  - `determinant` and `scale`, the composed transform's determinant and the lengths of its three columns, each to
    1e-12, given for every occurrence and for information: the rigidity test is the kernel's own (section 4.2.2).
    Where that test fails (a mirror or a scale), `placement` is `null`, since no axis and angle describe it, and
    `determinant` and `scale` say which. A negative zero is written as 0 in an axis or a translation, and a rotation
    of at most 1e-12 rad is left out.
- A node with solids and children is an occurrence of its own product, its product being its own items only, and
  its children are occurrences of theirs, their placements composed through it, whatever becomes of its own solids
  (each child an instance at its composed placement). A product may occur at a root and below one: its root occurrence is then
  `root` like any other, and section 4.2.2 places it as an instance (below).
- A solid outside every product keeps the empty occurrence and appears in no occurrence.

#### 4.2.2 The document Studio builds

From the listing's `tree`, with the user's choice "as an assembly":

- each product becomes one **part definition**, named after the product, whose `commands` are one `import` per
  item of the product, in its order, with the product's first occurrence (root or not) and `"unplaced": true`
  (section 4.2.3), so that the part definition holds the product's own geometry, unplaced, read once;
- each occurrence that is not `root`, and each `root` occurrence of a product that also occurs below a root,
  becomes one **instance** of its product's part definition, named after the
  occurrence's `name`, with `"source": {"file", "occurrence"}`, the assembly's file and the occurrence, then the
  listing's `placement` (no `placement` key for `{}`), its translation converted from the listing's millimetres to
  the document's unit by one division, without rounding: a 3 in placement that the listing composes in millimetres
  can be written as 2.9999999999999996 (IA16), not 3. The screen may show fewer digits; the document keeps the number;
- the own solids of a root product that occurs nowhere else, and the solids outside every product, go to one part
  definition named after the file without its extension (from its last dot), as placed imports (their own
  occurrence, without `unplaced`), with one instance at the identity, so that they stay where the file draws them;
  they stay placed because a root's own transform need not be the identity;
- each instance gets one `fixed` constraint (version 13 section 5), so that every instance stays where the file
  places it and a run finds the assembly determined (a run refuses an instance with no constraint,
  `CAD_ASSEMBLY_CONSTRAINTS`), as Studio's "make an assembly" does; it is an ordinary constraint, which the user can
  delete to place the part by mates instead, and a re-import keeps the document's constraints as they are;
- the document's `unit` is the file's (section 4.7) where every solid states one unit, else mm.

Refusals, before any part is read, all `CAD_IMPORT` and none a reason to refuse the part import beside it:

- `placement`, `params` `{"occurrence", "determinant", "scale"}`, for the first occurrence in the listing's
  order whose composed transform mirrors (a determinant below 0) or scales (a STEP file can write both, as a
  CARTESIAN_TRANSFORMATION_OPERATOR_3D, and the kernel applies both; measured on hand-made files, section 12): the kernel's rigidity test fails, an
  entry of RᵀR − I or the determinant less 1 being off by more than 1e-9, the test the worker's move applies too, so
  that the listing and the import cannot disagree. Version 13 has no mirrored or scaled instance. For an IGES 124 on a 186, `occurrence` is
  `null` as before;
- `assembly_size`, `params` `{"instances", "instance_limit", "part_definitions", "part_definition_limit"}`, when
  the document would hold more than 64 instances or 32 part definitions (version 13's limits; its 256 bodies are
  checked by the reader as for any assembly).

Names: a part definition's or instance's name is the listing's, cut to 80 characters (at a character boundary)
and, where it would be empty or only spaces, "Part n" or the part definition's name followed by " n", n counting
from 1 in the listing's order. Two instances may have the same name; their IDs differ. Colours go to each
import's `appearance`, as in section 4.1; an import's `name` is written only where the solid's name differs from its
part definition's. A cut can make two names equal; no rule resolves by a name (IDs do, and section 4.3 matches by
the file's names, not the document's), so equal names change nothing but what the user reads.

#### 4.2.3 An unplaced import

`"unplaced": true` on an `import` with a non-empty `occurrence` reads the solid at that occurrence, as an import
without it does, and then applies the inverse of the occurrence's composed transform, so the body is the product's
own geometry. The key is part of the import's identity in the document, so of the replay's keys and of the mesh key
(section 11). The read itself is the placed read: a replay reads a solid once, and an unplaced and a placed import of
one solid share that read, the move applied after it. The move comes after the import's checks and repair, so validity, `accepted` and a hand-over are those of the placed
solid. It is the kernel's rigid move of the solid: the faces keep their order and sources; where the kernel can only
move the solid by renumbering its faces, the sources follow the kernel's history, and a face without one is refused
with `CAD_WORKER` `history`, as version 7 does. The body is the product's own geometry to rounding (about 1e-13 mm on
a 100 mm part), and an instance placed by the same transform gives the file's placed solid back to rounding. Writers put the key last among an import's keys, after
`appearance`. Refusals: `CAD_SCHEMA` at `/commands/<i>/unplaced` (a part definition's: under its
`/parts/<k>`) for a value other than `true`, for the key with an empty `occurrence`, and in a version 15
document; `CAD_IMPORT` `placement` as in section 4.2.2 when the occurrence's transform is not rigid. Studio writes
the key only in a part definition built by section 4.2.2; a reader accepts it in any import. Without the key an
import is read as before.

#### 4.2.4 The file text, once

An assembly may hold `files` of its own (version 13 refuses the key in an assembly; version 16 takes it), each as
version 7 gives a part document's files. A part definition's `import` names a file of its own part definition or of
the assembly; a part definition's file with the ID of an assembly file is refused with `CAD_SCHEMA` at
`/parts/<k>/files/<j>/id`, and a file of the assembly that no import names any longer is removed by the edit, as
version 7's editing removes a part document's file. Section 4.2.2 puts the STEP file once in the assembly's `files`, so a file is held once per document
whatever the number of part definitions reading it. Version 7's limits count each file once, over the assembly's
files and every part definition's: 10 MiB of file text in all, and 128 KiB of document without the texts. Measured on generated documents at the limits (32 part definitions, 64
instances, 218 to 256 imports within the 256 bodies, every name 80 characters, every import coloured, placements with
a rotation and sources): with an import `name` on every import, 79 to 81 KiB when the names are Latin letters and
127 to 129 KiB when they are Hangul (3 bytes each in UTF-8), so the limit can be met; with import names only
where they differ (above) and none differing, 66 to 77 KiB in Hangul. The documents Studio builds are larger, mostly
by the `"surfaces": "analytic"` it writes on every new import (section 4.8): at 32 part definitions, 64 instances and
218 imports with Hangul names of 80 characters, 138.9 KiB with an import name on every import, which is refused, and
85.6 KiB with none (**IA12**). Where a built document would exceed 128 KiB,
Studio refuses it with `CAD_SIZE` before any part is read, the message naming the size, and the user can import
chosen solids into a part or fewer products. The
server's time limit of a request (60 s + 3 s per MiB) counts each file once too. The worker gives a part
definition's replay the files it names, from either place. A whole read of a file is held for the request and shared
by every part definition. Where the import cache knows a solid's place in the file and the part definition imports
fewer than half of the file's solids, that solid is read alone, which reads the text again, so a file can be read
more than once per request; the replies are the same bytes either way, with the cache or without it. On the two
public assemblies of section 12 (PA1, PA2) this costs little (PA2's replay about 9 s warm either way). Reading a file
once per request whatever the number of part definitions is planned, once it keeps the replies' bytes independent
of the cache.

An instance's `source` (version 16) names a file of the assembly and an occurrence, a list of 1 to 32 integers from
0, written after `part` and before `placement`; it is refused with `CAD_SCHEMA` at `/instances/<i>/source`
otherwise, and `CAD_ID_UNKNOWN` at `/instances/<i>/source/file` for a file the assembly does not have. An edit keeps
it, except that giving the instance another part definition removes it and a copy of an instance has none (it is not
the file's). It is not part of the mesh key.

### 4.3 Re-import and replacement

Stage 7c's `replaceCadFile` applies to every part definition that names the file. For an assembly made by
section 4.2, the replacement of the assembly's file is one operation, one undo step and one notice over every part
definition that names it:

- **Products** are matched by the names on their path, then their items are remapped within the product as stage
  7c remaps a part's solids, so a product whose solids changed is still found; an unplaced import (section 4.2.3)
  then names the product's first occurrence in the new file.
- **Instances** are matched the same way, through their `source.occurrence`, which is rewritten to the new path, so
  a product inserted earlier in the new file shifts no instance. A kept instance takes the new file's placement
  where its own equals the old file's, and keeps its own otherwise, named in the notice (the coordinator's decision,
  QA1). "Equals" compares the instance's placement with the one the old file's text gives by section 4.2.1's rule,
  converted to the document's unit as the import converts it (above), not with a typed number and not a stored flag,
  within the tolerances of section 12's cases: each translation component within 1e-9 of the
  model size (the diagonal of the assembly's placed bounding box) and each entry of the rotation matrix the two
  placements give within 1e-12. An instance moved and moved back, even by a turn that rounding leaves a few units in
  the last place off, counts as not moved. An instance
  whose `fixed` constraint the user removed, to place it by mates, keeps its own placement and is named too. An instance whose occurrence the new file no longer has is reported in the notice and kept with its
  last placement and its old part definition's geometry (the coordinator's decision, Q6).
- **A vanished product**: its part definition keeps the old text as a file of its own (section 4.2.4), under a new ID
  from the assembly's `next_id`, and its imports' `file` names it, so that its geometry still replays.
- **Effects**, per part definition as stage 7c gives them and merged into the one notice: conditions, constraints,
  study `bodies` (section 18.1) and accepted bodies on the remapped imports. Where the texts would then exceed 10 MiB, the replacement is refused with `CAD_IMPORT` `size`,
`params` `{"bytes", "limit"}`, and the document is unchanged; the user can first delete those part definitions and
their instances, which the notice names, so that the old text is not kept, or import the new file as a new model. Instances the new file adds are not created by `replaceCadFile`; the user imports them.

Where stage 7c confirms a solid of the new file by its volume and centroid (within the tolerances for files
from other CAD systems), a solid listed with `measure_reliable` `false` (section 4.5), old or new, confirms
nothing: with one candidate of the same names on the path it is remapped as before, a rule that uses no
measure; with several, the replacement is refused with the candidates named, so the user chooses.

An import's `name` and `appearance` (section 4.1) are the document's: a replacement keeps them even where
the new file names or colours the matched solid otherwise, and the operation's notice says where the file
differs. A key the import does not have (an import made before version 16) is filled from the new file.
The listing's `layer` and `hidden` are shown when the user picks a solid and are not kept in the document.

### 4.4 Open shells and face sets

The file listing (`--step-list`, version 7 section 10) reports, for every solid it lists that is not
closed, what it is and what is missing, so that Studio can say why before the user picks it. A closed
solid carries the same five keys, all `null`.

| Key | Meaning |
|---|---|
| `open_kind` | `"open_solid"` when the file gives a solid (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `FACETED_BREP` or another `SOLID_MODEL`) whose shell does not close; `"surface_model"` for any other face set, such as a `SHELL_BASED_SURFACE_MODEL`, which the file declares without a solid |
| `free_edges` | for an `open_solid`, the number of edges used by one face only; `null` for a surface model |
| `largest_gap_mm` | for an `open_solid`: the distance from a free edge to another is the largest, along the first, of its distance to the second; each free edge's nearest is the one at the smallest such distance, and the key is the largest of those distances over the free edges. Where a loop has no pairs (a missing face), each of its edges' nearest is another edge of the same loop, so the value measures the hole's span, not a gap that sewing could close; `null` for a surface model |
| `loops` | for an `open_solid`, the free edges joined through their shared vertices, one entry per connected set, each `{"edges", "length_mm", "planar"}`, `planar` when the set lies within 1e-6 of its size of its best-fit (Newell) plane; `null` for a surface model |
| `repairable_at_mm` | for an `open_solid`, an **estimate** of the `gap_mm` of section 5.1 at which sewing would close the shell: when every free edge is the nearest of its nearest free edge and the two run alongside each other (their distance at most half the shorter one's length), the largest such distance, rounded up to the next multiple of 1e-6 mm (never below it), since the kernel pairs edges by its own distance, which can be a few units in the last place wider than the worker's (on a registered tilted lid the distance 0.05000000000000071 mm sews at 0.050001 mm and not at 0.05); else `null` (such as a missing face). The worker does not sew to find it; `null` for a surface model |

The worker computes the measures in its own pass over the reader's open body (Q2). `open_kind` is read
from the file's own entities, not from the warnings: the kernel's `imported_as_surfaces` and `open_body`
(section 4.5) still come as the kernel gives them, and Studio words the entry from `open_kind`.

Importing such a solid stays refused with `CAD_IMPORT` `open` (version 7 section 4), whose `params` gain
the same keys. Studio offers, beside the refusal, to import it with a `repair` at `repairable_at_mm`
(section 5.1) when that is not `null` and within its limit, and says that the value is an estimate: whether
the shell closes is the `repair`'s result (section 5.1 lists gaps that the stitch leaves open at any `gap_mm`), and a `repair` that leaves it open is refused with `open`
(the user's decision of 2026-12-22). A shell the `repair` sews at a gap wider than the body's own tolerance
passes the validity check only under section 5.1's excuse of the kernel's tolerance tests (Q14). In the document this is the `import` followed by a `repair` of the
same body: where the first command after an `import` that names its body is a `repair`, the import's
`open` refusal is deferred and the open body is handed to that `repair`, which closes it or is refused
with its own `open`; with any other command first, the import is refused with `open` as before. This
hand-over is for an `open_solid` only: a `surface_model` declares no solid, so its import stays refused
with `open` whatever follows, and no `repair` is offered for it. A face set with no shell at all is a
`surface_model`.

**A closed solid refused for its gaps.** A closed solid whose failures, after version 7's import repair
(0.001 mm) or where that repair fails in the kernel, are only SmBrep's gap tests #0 to #3 ("Bad Gap") and its
tolerance tests #5, #6, #59 and #82 (matched by class, number and name as in section 4.9: the gap tests named
"Bad Gap", the tolerance tests named "Tolerance"; the record valid, the faces kept), and whose
largest gap the kernel's gap repair certifies when asked up to a `repair`'s largest `gap_mm` (1 mm), is handed to
the `repair` that is the next command on its body, as an open solid is. The import keeps its `invalid` refusal
for that body: when the `repair`'s result passes the kernel's whole check the model goes on, and when the
`repair` is refused `invalid` (its result fails that check), the reply is the import's own `invalid` at the
import's path, the same as without the `repair`; the `repair`'s other refusals (`unsupported`, `history`,
`display`, `kernel`) are its own, at its path. No test is relaxed, and without a `repair` nothing changes. The
listing gives such a solid, after the keys above, `"hand_over": "tolerance"`, `checks` (a list of the failing
tests' names as the kernel's check reports them, not the categories of an `invalid` refusal's `checks`) and
`hand_over_gap_mm` (a number: that largest gap rounded up to the next 1e-6 mm, as `repairable_at_mm`); on every
other solid the three keys are absent, not `null`. Judging this repeats the import's repair and checks, so a
listing judges a solid only while it has at least three times the time it has already taken left before the
server's limit (version 7 section 10); after that the keys are absent, as on a solid that is not handed over, the
solid gives `"judged": false`, and the listing is otherwise complete. The key is absent on every other solid, one
judged or one with nothing to judge; it is never `true` or `null`. This is the one way a reply depends on the import cache (version 7 section 4),
which keeps a listing's judgments (these keys and section 4.9's `acceptable`) and the time the read took. With a
cache, a later listing of the same text gives the judgments of the first listing that judged every solid; failing
those, it judges by the time the first read took when it was made, not the moment it takes to fetch. Without a
cache, a listing judges by its own time. Near the limit the keys can therefore differ between machines, and
between a listing with the cache and one without. Every other key, and every import, replay and record, is the
same with or without the cache. An import under `accept` (section 4.9) takes, from the import cache, the verdict a
listing kept for it: the listing keeps each solid's `acceptable` tests under the name the import keeps its own
verdict under (the kernel, the worker's build, the protocol, the text's SHA-256, the item, the occurrence, the
reading without `surfaces`, with and without a following `repair`), so it answers only an import of that same solid,
read that way, by that worker. Every other import judges for itself. The reply is the same bytes either way. A `repair` whose kernel repair did only the gap step gives its face
history as section 5.1 sets out. Measured on NIST FTC-11 (AP242 edition 2): gaps of 0.0025 to 0.00375 mm,
`hand_over_gap_mm` 0.001876; a `repair` at 0.01, 0.004 or 0.002 mm is accepted, its 42 faces each its own STEP
face in order (face 7 still a torus); at 0.0015 mm, below `hand_over_gap_mm`, the reply is the import's own
`invalid`.

**A closed solid refused for its cones' apexes.** A closed solid whose failures, after version 7's import repair,
are only SMLib's surface pole test SmSurface #5 ("Bad Surf Pole Approximation") and generating-curve test
SmSurfOfRevolution #10 ("Dist U"), one or both, each reported on cones alone (every owner the check names is
`SmCone`) and matched by class, number and name as in section 4.9, and whose record is valid, is handed over in
the same way when section 5.1's apex step, within a `repair`'s largest `gap_mm` (1 mm), gives a solid with the same
faces that passes the kernel's whole check and encloses a volume. The listing gives it `"hand_over": "tolerance"`,
`checks` as above and `hand_over_gap_mm`: the largest distance a point of a row the step sets lies from its apex,
rounded up to the next 1e-6 mm. All else is as for a solid refused for its gaps: the import keeps its `invalid`
refusal, judges only when a `repair` follows, and the listing judges only while it has the time. Both tests are
among those section 4.9 lets through, so such a solid can also be listed `acceptable`; with `accept` the import
takes it as read and does not refuse it, and a `repair` that follows works on that body (section 4.9, "Accepted,
then repaired"). Measured on NIST STC-07 (AP242 edition 3), refused `invalid` for SmSurface #5 on 16 cone faces and
SmSurfOfRevolution #10 on 2: each of the 16 faces has one row of its control net up to 5.78e-6 mm off its apex;
`hand_over_gap_mm` 6e-06; a `repair` at 0.01 or 0.000006 mm is accepted with `method` `"apex"`, `apex_rows` 16 and
`largest_apex_move_mm` 5.778334996173659e-06, its 304 faces each its own STEP face, volume 1,726,246.14 mm³; at
0.000005 mm the reply is the import's own `invalid`. Its requests took 20 to 37 s where measured, inside the
server's limit (section 10).
Since section 4.11, a solid whose rows each lie within 0.001 mm of their apex, and which the fix makes valid, is not
refused or handed over: the import opens it valid by itself. This paragraph applies to the others, and to every
import under `accept`.

**Faces that share an edge with a solid.** Where the reader gives no solid at all (version 7's `empty`)
and the file's faces have edges each used by three or more faces, the faces could not be split into shells,
so a solid and a face beside it that shares its edges (a fill or construction surface) came in as one face
set. Such a file is refused with `CAD_IMPORT` `nonmanifold` in place of `empty`, `params`
`{"edges_over_two", "faces"}`: the number of such edges, and the faces that use them by the numbers the
format names faces with (STEP face entity numbers; for IGES the 144 or 143 directory entry numbers), at most
20, in increasing order. The worker does not guess which faces to leave out: the user removes the extra face
in the CAD system that wrote the file. A face set apart from the solid, sharing none of its edges, is listed
as its own `surface_model` beside the solid, as before.

**What is checked.** On the NIST MBE PMI test parts every listed solid that is not closed is one its file
declares as a surface model, so `open_kind` is checked there. None of those files holds an open solid: the
measures of an `open_solid` are checked only on hand-made test files.

### 4.5 The reader's warnings

The listing gains `issues`, the reader's warnings as structured entries, one per issue the kernel's import
report gives; the listing's `warnings` stay version 7's strings (version 7 section 4), unchanged, so a
reader of version 7's listing reads it as before. Each entry of `issues` is `{"code", "item", "part", "paths", "values", "message"}`. `code` is the kind of the kernel's
issue, written as a lowercase identifier; `item` the STEP entity number it concerns, or `null`; `part` the
product name, or `null`; `paths`, for each place the file puts the part, the product names from the root
to the product that holds it (names, not the positional `occurrence` of version 7, empty for the file as a
whole); `values` the counts the issue gives, as an object (below); `message` the kernel's English text. Studio words an issue from `code` and `values` and shows `message` beside it. `values` may be empty even
where the message gives a number (the kernel keeps some figures, such as an area difference, only in its
text), so Studio does not promise a number for every code. The codes are the kernel's issue kinds on the
pin:

| `code` | The kernel's issue | `values` |
|---|---|---|
| `not_imported` | the part could not be read from the file and is not in the model | `times` |
| `refused` | the kernel refuses the part's B-rep and its faces; it is not in the model, and `message` gives the reason | `times` |
| `imported_as_surfaces` | no solid could be made of the part: it came in as surfaces of its faces (an open body) | `times` |
| `face_left_out` | a face of the part could not be read or made and is left out | `faces` (1), `times` |
| `open_body` | the part's shell is not closed: it came in as an open body (section 4.4) | `times` |
| `faces_not_shown` | faces of the part could not be triangulated for display and are not shown | `faces` (the count), `times` |
| `needs_repair` | the kernel's check fails the part: modelling operations on it fail until it is repaired | `times` |
| `repaired` | something was repaired on the way (edges split at a pole, faces turned, gaps covered) | `times` |
| `file` | the file as a whole: its assembly structure, its limits, its entity ids (`item` and `part` `null`) | `times` |

`times` is how many times the issue came (a part not imported says so at each of its placements); `faces`
is given only for the two codes that concern faces. A code not in this table may come with a later kernel:
Studio shows it by its `message`.
The listing also gives, per solid, `name`, `color`, `layer`, `hidden`, `instance` and
`unit` (sections 4.6 and 4.7), and `measure_reliable`: `false` when the kernel's check fails the part
(`needs_repair` for the solid's `item`), even for a closed solid, else `true`. The measures of such a solid,
the volume first, are not to be trusted: Studio shows them as such and does not hand them on.

`face_colors`, per solid, lists the colours the file gives its faces, `[{"face", "color", "opacity"}]`,
`face` the number by which the format names the face (a STEP face entity number; for IGES the number its
`naming` uses, the 510 DE number or the restated one). It is listing information only, which Studio may
show: the document keeps no face colour, only the import's `appearance`.

### 4.6 IGES

The pinned kernel reads IGES 5.3 by restating it as an equivalent STEP exchange, read by the STEP reader
(`iges_import`). The worker lists an IGES file with its own request `--iges-list` (the protocol of the STEP
requests), whose reply is `--step-list`'s for the restated exchange with `"format": "iges"` and, per solid,
`"naming"`: `"de"` for a solid named by its IGES numbers, `"translation"` for one named by the restated
exchange (below). `names` keeps its meaning in both formats: the product names along the solid's path
(version 7 section 4); `naming` is only in `--iges-list`. The restatement puts every IGES model under one root product of its own
(`Import`), which is not in the file: `--iges-list` leaves it out of `occurrence` and `names`, so they start at
the file's own top product, as a STEP solid's do, and a solid in none of the file's products (402, 308) has
`[]` for both, as a STEP solid outside every product (version 7 section 4). An import puts the root's index 0
back at the head of the occurrence (the listing and the import read the same restatement); a refusal for an
occurrence gives it as the document wrote it. A restatement whose paths do not start at that root is not one
the worker knows and is refused with `CAD_WORKER` (it does not happen with the pinned kernel). The bodies, the product tree and the refusals therefore have the shape of STEP's
(sections 4.1 to 4.5), and no other reader is added. What Studio accepts:

| IGES | Read as |
|---|---|
| 186 manifold solid B-rep | a solid |
| 144 trimmed and 143 bounded surfaces | faces, sewn into a shell by their shared edges; a shell that closes is a solid, else an open body (`open`, section 4.4) |
| 124 transformation matrix | placements: every 124 that places a body (the transform of a 186 solid, a 308 or 408 subfigure, or a 402 group, and the 124s that transform it in turn) must be rigid (a mirror or a scale is `placement`, section 4.2); a 124 that frames a curve, a point or a surface is geometry and is read, the kernel transforming its points as given |
| 314 colour definitions and the directory entry's colour number | `appearance.color` |
| 406 form 15 (name), else a 308's own name, else the directory entry's label | `name` |
| 402 associativity of forms 1, 7, 14 and 15, 308 subfigure definition and 408 singular subfigure instance | the product tree (section 4.2) |
| Global parameters 14 and 15 (unit flag and unit name) | the length unit, converted to millimetres as STEP's |

Not read: levels (the directory entry's level number and 406 form 3 lists), so a body's layer is `null`.
A 104 conic arc of form 0 (a general conic) is restated by the worker as the conic it is before the kernel
reads the file **(the worker's preprocessing)**.

**References.** For a solid (186), `item` is the solid's directory entry (DE) number and a face is
referenced as `<body>/<import>/face/<n>`, n the DE number of its face entity (510), the decision on Q1. The
kernel restates the solids in DE order and each solid's faces in the order of its shells (the outer shell,
then the voids), leaving out a face it cannot read with the warning "face <DE>: not read", which the worker
counts; a worker test fixes this order (each face's centroid lies on its 510's surface, whatever order the
file lists the faces in), and the worker pairs the 186 solids with the restated ones in that order, which a
round trip of a hand-written assembly (402, 308) of several solids fixes. For a shell sewn from 144 and 143 surfaces, which faces fall into which shell is
not given by the restatement: `item` and n are the numbers of the restated exchange, and the listing marks
such a solid `"naming": "translation"`; matching them back to the DE numbers of the 144 and 143 entities waits
for measurements on public IGES files written by other systems (of the NIST CTC 01–05 parts), in a later
version (Q12).

**Refusals.** As STEP's (section 4.1), and: a compressed or binary file is `CAD_IMPORT` `format` (section 3);
a Global parameter 13 (model space scale) other than 1 is `CAD_IMPORT` `units`, `params` `{"scale"}`, since
the file's lengths would then not be in its stated unit.

**A limit of IGES.** An IGES file states one resolution for the whole model (Global parameter 19), and the
reader cuts it to 0.05 mm, while a STEP file states the tolerances its own system kept. So a part that closes
only in a narrow window near its original tolerance can replay from STEP and read as needing repair from
IGES; in this version such a part is refused as a wide gap is (Q13). The worker reads an IGES file at the
resolution the file states and does not choose a wider one; the refusal says that the same part saved as
STEP, whose tolerances are the system's own, may read where the IGES file does not.

**The unit read.** Every length the listing and the reply give is in millimetres, converted from the file's
unit. The listing also gives the unit each solid was read in, `unit` (such as `"mm"` or `"in"`), only where
the worker knows it, else `null`, so Studio shows it only when it is known. IGES gives it in its Global
parameters: the unit flag (14) decides when it is valid, else a known unit name (15); `unit` is one of
`"in"`, `"mm"`, `"ft"`, `"mi"`, `"m"`, `"km"`, `"mil"`, `"um"`, `"cm"` and `"uin"`, else `null` (the kernel then reads
millimetres and warns). For STEP the pinned kernel keeps no record of it, so the worker reads it from the file itself (section
4.7).

### 4.7 Units, unreadable solids and a worker that stops

The import checks of the worker and Studio add these names.

**The unit of a STEP solid.** The worker reads each solid's length unit from the file itself, each
representation with its own unit, and the listing's `unit` (section 4.6) gives it for STEP too: `null` where
the file states none, or where it states a size whose name is not in section 4.6's list. A solid with no
stated unit is read in millimetres.

**Refusals.**

| Code and reason | When | `params` |
|---|---|---|
| `CAD_IMPORT` `units` (STEP) | the unit stated for the solid has an unknown SI prefix or name, a missing or non-positive conversion factor, or its representations or context state two different length units | `format` `"step"`, `item`, `message` |
| `CAD_IMPORT` `units` (IGES) | as section 4.6 | `scale`, `null` when the scale is not a number |
| `CAD_IMPORT` `read` (IGES) | the Global cards, or the Directory cards, are not numbered 1 to n (the Directory cards also when they are odd in number); blank numbers are not judged | gains `section`, `"G"` or `"D"` |
| `CAD_IMPORT` `unmeasured` | the kernel cannot measure the imported solid (measured with boxes: 0.0001 mm to 1 km measure exactly, 0.00001 mm and 2 km fail); it was refused before as `CAD_EXTRUDE` | `body`, `message` |
| `CAD_WORKER` `stopped` | the worker ended without a reply | `exit` |

**Issues of the worker's own.** Beside the kernel's codes of section 4.5, the listing's `issues` take three
codes of the worker, each with `item`:

| `code` | The issue | `values` |
|---|---|---|
| `unit_missing` | the file states no unit for the solid; it is read in millimetres | none |
| `unit_unreadable` | the solid's stated unit cannot be read (as `units` above): that solid cannot be imported and its `measure_reliable` is `false`; the whole listing is refused only when no solid is usable | none |
| `outside_products` | the solid belongs to none of an assembly's products, so its placements are unknown | none |

The code `file` (section 4.5) gains two messages: the file refers to entities it does not hold, and solids of
the file are not listed.

**Known limits.** A STEP file cut short that is still complete in itself, and a misspelt assembly keyword,
still lose a solid or a placement without a warning.

### 4.8 Revolved lines read as the surfaces they are (`surfaces`)

IGES files, and some STEP files, write a cylinder, a cone or a flat end as a line turned about an axis (a
`SURFACE_OF_REVOLUTION`). The kernel holds such a face as a spline, so more solids fail its checks, meshing
takes longer and a flat end written so can be refused as open. An `import` may carry `"surfaces": "analytic"`,
after the version 7 keys and before `name` and `appearance`; any other value is refused with `CAD_SCHEMA` at
`/commands/<i>/surfaces`. Absent, the solid is read as written, as before.

- **What is converted.** A face on a surface of revolution whose generatrix is a line (a STEP `LINE`, a degree 1
  spline or a polyline of two points) is read as the cylinder, cone or plane it is, where it is one of them
  to 10⁻⁹ of the solid's size. The worker rewrites the surface's definition in the STEP text (a file's own, or an
  IGES file's restatement as STEP, section 4.6) before the kernel reads it; vertices, edges, faces and their
  numbers stay, so face references do not change. Nothing is fitted. Any other surface stays as written, as do
  a cone whose half angle is within 10⁻⁶ rad of 0 or of a right angle, a cone with vertices on both sides of its
  apex, and a surface that anything other than faces, colours and layers refers to.
- **Reply.** The import's reply gains `surfaces`, `{"read", "converted", "kept"}`: `read` is `"analytic"` or
  `"as_written"`, `converted` the number of the solid's faces read as an analytic surface, and `kept` the
  number that stay on the surface of revolution they are written on.
- **Fallback.** A solid refused when read with its conversions is read again as written, where the
  request's time allows (below): `read` is then `"as_written"`, `converted` 0, `kept` counts every such face,
  and `fallback` gives the refused reading's `{"code", "reason"}`. If the as-written reading is refused too,
  the import is refused with that refusal, as without the key, except where the file as written has no such
  solid (`reason` `item` or `empty`): then the converted reading's refusal stands, since the listing showed
  the solid. The second reading starts only when at least as much of the request's time is left as the first
  took; otherwise the first reading's refusal stands, so that a solid refused either way is refused by name
  and not by a timeout.
- **Listing.** The file listing (section 4.4) gives each solid that has converted faces
  `converted_faces`, a list of `{"face", "written": "surface_of_revolution", "read"}` with `read` one of
  `"cylinder"`, `"cone"` and `"plane"`, and an issue `repaired` (section 4.5) with `values` `{"converted": n}`.
  A solid that does not close with its conversions is listed as written, without either. The listing reports
  what the key would convert, whether or not an import carries it.
- **Version.** The key is version 16's (section 11, freezing). The worker takes it from one constant
  (`SURFACES_VERSION`) and Studio's reader from another (`CAD_SURFACES_VERSION`), so that it moves to a later version
  in one change if version 16 is released without it. Studio's import writes the key on every new import and words
  the reply's `surfaces`.

### 4.9 Solids that fail only the kernel's strict check (`accept`)

**Status: built, and confirmed on a public file.** Both readers take `accept` and
refuse another value, and Studio's import writes it; the CAD worker gives the listing's `acceptable` and the
replay's `accepted`, and Studio's server writes the records' `accepted_bodies`, as below. NIST FTC-11 (AP242 edition
2) is listed acceptable with SmBrep #0 to #3, is imported with the key and meshes, to 93,082 tetrahedra at h 4.46 mm.
No file in the repository fails only this section's tests (the hand-made solids tried fail other tests too, or
none), so that check runs on the public file, which is kept outside the repository. The import judges acceptability
only under `accept`, and the closed-solid hand-over of section 4.4 only when a `repair` follows; the listing judges
both. The answers are the same either way; only the work done differs. Some solids that read whole and closed fail the kernel's validity check only on
tests that do not change their shape for analysis: an edge that does not quite meet its corner, a cone whose
apex is a hair off its axis, a curve with an almost sharp bend. Today such a solid is refused (`CAD_IMPORT`
`invalid`). A document may accept one explicitly, by an import key; nothing is accepted without it, and every
result of that document says so.

- **Which tests.** A test is named by its class, number and label, as the kernel's check prints them
  (`<class>::Test #<n> <name>: <message>`): within one class the same number names different tests in different
  tables, so the number alone does not decide. A test is matched by its class, number and name (the label before
  its colon); the message after it can carry values and is shown, not compared. This
  version lets through only the tests seen on the public files the stage was measured on:

  | Test (class, number, label) | In words |
  |---|---|
  | SmBrep #0 "Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol" | an edge does not quite reach its first corner |
  | SmBrep #1 "Bad Gap: Vertex/Face gap across Edgeuse start larger than tol" | a corner lies slightly off a face, at an edge's start |
  | SmBrep #2 "Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol" | an edge does not quite reach its last corner |
  | SmBrep #3 "Bad Gap: Vertex/Face gap across Edgeuse end larger than tol" | a corner lies slightly off a face, at an edge's end |
  | SmFace #12 "Face->Vertex: Every Face->Vertex must classify back to the face" | a corner of a face lies just outside it |
  | SmFace #36 "Face Near missing Seam: Face Surface Seam has suspicious Edge near seam" | an edge runs close to where a round surface closes on itself |
  | SmSurface #5 "Bad Surf Pole Approximation: Surface is close to singular at boundary - should be tightened to exactly singular" | a surface almost, but not exactly, closes to a point (a cone's tip) |
  | SmSurfOfRevolution #10 "Dist U: Bad GenCurve eval does not map to Surface eval within dScaledZero" | a turned surface's profile does not quite match the surface |
  | SmBSplineCurve #13 "Bad CurveCusp: 2D BSplineCurve Warning: Extremely small radius of curvature (often an almost kink point - sometimes what's desired)" | a curve on a face bends almost to a point |
  | SmBSplineCurve #14 "Bad CurveCusp: 3D BSplineCurve Warning: Extremely small radius of curvature (often an almost kink point - sometimes what's desired)" | an edge's curve bends almost to a point |
  | SmBSplineCurve #15 "Bad Repeated CPts: BSplineCurve has Internal Coincident ControlPoints (causes internal point singularity)" | a curve repeats one of its control points |

  A solid that also fails any other test is refused `invalid` as before, with or without the key.
- **Closed, with a volume that can be trusted.** The solid must be closed (every edge used by two faces), and its
  volume must be one the kernel can be believed about: the kernel's volume and the volume of its display mesh (the
  signed volume of the mesh's closed triangles) differ by at most A × c, A the mesh's area and c the chord
  tolerance it was made with, since every triangle lies within c of the surface. A difference equal to A × c
  passes. A, c and the mesh volume come from one mesh, the display mesh at its chord tolerance c = 0.01 mm; for a solid of several shells (inner
  voids) A is the area of all of them and the volume their signed sum, a void's negative. Where the display mesh
  is too coarse for the bound to hold on a sound solid, this check uses a finer mesh, not a larger factor. The check is for a solid whose own
  reported volume cannot be trusted: one whose faces are slightly off can pass every kernel test while its volume
  reads wrong. Measured on the six public files and five sound controls, |ΔV| / (A × c) is at most 0.087 (NIST
  FTC-11, AP242 edition 2, whose small fillets the display mesh cuts coarsely), and 0.008 to 0.040 on the others: the bound holds with a margin of more than ten times, and no finer mesh was needed.
- **Listing.** Each solid that meets both gives `acceptable`:
  `{"tests", "volume_mm3", "mesh_volume_mm3", "bound_mm3"}`, `tests` a list of `{"class", "number", "label", "count"}` in the order above, the two volumes and
  the bound A × c; any other solid gives `null`. A test's `label` is the text the check prints after `#<n> `, its
  name and its message, values included. The listing judges this only for a closed solid whose import report says
  `needs_repair`, as the import reads it, and the solid's record must be valid; a solid the import's own repair
  makes valid gives `null`, since the import does not refuse it. A solid the listing had no time to judge
  (section 4.4) gives `null` too, with `"judged": false` beside it, so that it is told apart from a solid judged
  and found not acceptable. Studio shows the tests in words before the user
  imports.
- **Accepting.** An `import` may carry `"accept": "kernel_check"`, after `surfaces` and before `name`; any other
  value is refused with `CAD_SCHEMA` at `/commands/<i>/accept`. With it, a solid the listing calls acceptable is
  imported as read; a solid that is neither valid nor acceptable is refused as without the key, naming that
  import. On a solid that passes every test the key is allowed and changes nothing: the body carries no
  `accepted` and the record no entry for it. An `import` holds one solid, so the key is decided solid by solid;
  importing a file of several solids, Studio writes it only on the imports whose solids need it. The key is part of the document, so it is
  in every mesh key and every record of a run that uses the body, as the document holds it.
- **Accepted, then repaired.** A `repair` (section 5.1) that follows an accepted body's import repairs the body as
  read, not the result of version 7's import repair, and decides as it does for any body: its own refusals,
  `invalid` included, are at its own path (the import, which accepted the body, holds no refusal back, unlike the
  hand-over of section 4.4). The body keeps `accepted` in the reply and the records even where the repair leaves it
  passing every test, since it came in accepted.
- **Every result says so.** The replay's reply gives such a body `accepted` (its `tests`), in its `bodies` entry, in part and assembly replies alike, and every record of a run
  in which a body was accepted gains `accepted_bodies`: a list of `{"body", "tests"}`, absent when no body was.
  It is the record's last top-level key, on every kind of CAD record. A sweep's record holds one `accepted_bodies`
  at its top level: the bodies accepted in its finished points, each body once with the tests of the first point
  that accepted it; a refused point adds none, and the point entries carry no such key; `body` names the body as the record names bodies elsewhere, the qualified
  `<instance>:<body>` in an assembly, one entry for each instance of an accepted part body. Studio shows the warning
  beside the run's results. A record of a run without the key is unchanged.
- **A repair first.** A `repair` (section 5.1) may still follow the import; the key accepts only what the file's
  solid fails as read.

### 4.10 The import's volume check (stage 14, a warning)

**Status: built in the worker and the listing; Studio's wording of the warning is not yet in this version.** Every imported solid is checked once more, as the import gives it (before any repair, defeature or
region feature, so a later one does not change it): its
kernel volume V against the signed volume V_mesh of its display mesh at chord c = 0.01 mm (every shell's triangles, a
void's negative), against that mesh's area A, as section 4.9 checks an accepted solid. Every display triangle lies
within c of its surface, so a sound solid has |V − V_mesh| ≤ A · c whatever its size or unit; the threshold is that
bound, not a number fitted to files. A ratio r = |V − V_mesh| / (A · c) above 1 is a **warning**, never a refusal: the
body opens as the file gives it, geometry and record unchanged; no warning code is added, Studio words it from these
numbers. The import's entry in the reply's body (`bodies[k].import`) gains `"volume_check"`, its last key, and each
solid of the listing (`--step-list`, `--iges-list`) the same key, so the user is warned before importing:

- measured: `{"ratio", "exceeds", "volume_mm3", "mesh_volume_mm3", "bound_mm3"}`, `exceeds` true when r > 1 (r = 1
  passes, as in section 4.9);
- not measured: `{"checked": false, "reason"}`, `reason` `"open"` (the solid is not closed, as an import a `repair`
  takes over), `"no_volume"` (no positive volume to read), `"no_mesh"` (no display mesh) or, in the listing only,
  `"stopped"` (a solid the listing had no time to judge, section 4.4). It is never left out.

For a solid accepted under section 4.9 the numbers are meant to be those of the listing's `acceptable`, one measure of
the same mesh; no test checks this yet, as no file in the repository is accepted. On NIST FTC-11 (AP242 edition 2),
outside the repository, the accepted import gave r 0.0865 (5135.041 against 5130.306 mm³, bound 54.71 mm³), and its
body and PLC at h 14 mm were byte for byte those of the worker without the check. A replay's PLC is the same with the check as without (NIST CTC-01 `rd` and FTC-11 `rb`, compared byte for byte).

What it finds is a face off its own edges that the kernel's tests let through, the case of WR5: the 10 mm cube with
its top plane 0.15 mm above its edges and an accuracy of 0.005 mm in its file passes every test, its kernel volume
1015 mm³ and its display, which follows the edges, 1000 mm³, r = 2.5. Its sensitivity is in absolute terms: a face of
area a lifted by g changes V by about a · g, so it is found when a · g > A · c; a small face slightly off on a large part
can pass. A solid accepted under section 4.9 has passed this bound already, so it never warns here. Measured before it
was built, with the worker of main `f9f85c7f9`: 132 closed solids of the 49 NIST files, 40
controls and 96 IGES twins, largest r 0.092 (NIST FTC-11 `rb`), median 0.013, one above 1 (WR5); the check took at
most 0.20 s for one solid. With this version, on CTC-01 `rd`, CTC-05 `rd` and FTC-11 `rb`: r 0.021, 0.0014 and
0.092; their replay times best of three 1.70 → 1.65 s, 3.91 → 4.78 s and 0.58 → 0.61 s, for meshing 2.23 →
2.55 s, 6.22 → 6.30 s and 0.99 → 0.94 s, and their listings 1.71 → 2.08 s and 4.11 → 5.08 s (CTC-01, CTC-05). Those whole-request differences are within the
run-to-run spread of about 0.5 s; measured inside the worker, the check is one display mesh at c and one volume (0.003
to 0.005 s). In a replay that mesh is the display mesh, which the kernel keeps by record, so the reply's display mesh
then takes 0.002 s instead of 0.17 s (CTC-05) and the check adds next to nothing. The listing has no display mesh, so
there it costs that mesh: 0.16 s on CTC-05 and 0.07 s on CTC-01 measured inside the worker; median of five against the
worker without the check, CTC-04 AP203 1.05 → 1.65 s, CTC-02 `rc` 2.17 → 2.88 s and CTC-04 `rd` 1.48 → 1.85 s. The
check adds up to 0.7 s to a listing of the public files, and none was made cheaper.

### 4.11 Cone apex rows and sphere pole vertices set in place (stage 14, automatic)

**Status: built in the worker and the listing (cone apexes, then sphere poles). Studio's notice is not yet in this
version.** A closed solid that fails the kernel's check only because of its cones'
apexes or its spheres' poles is opened valid by the import, which says what it moved. The cone fix applies when all
three hold:

- **Only the apex tests.** The record is valid, and every test SMLib's check fails is SmSurface #5 ("Bad Surf Pole
  Approximation") or SmSurfOfRevolution #10 ("Dist U"), on cones alone, matched by class, number and name as in section
  4.9.
- **Within 0.001 mm.** On each cone face, a NURBS row on the boundary of its control net whose points all lie within
  0.001 mm of the cone's apex, and not all on it, is set onto the apex exactly. This is section 5.1's apex step, with
  a fixed limit of 0.001 mm in place of a `repair`'s `gap_mm`. The limit is a number in the worker, not a document
  field. A row farther off is not moved. NIST STC-07 (AP242 edition 3) needs 16 rows moved, up to 5.78e-6 mm.
- **Valid after.** The result has the same faces, passes the kernel's whole check and encloses a volume.

If any of the three fails, nothing moves, and the import goes on as before: its own repair, section 4.4's hand-over,
then section 4.9's `accept`. Faces, edges and vertices stay where they are, so every face keeps its STEP face. The fix
is tried before the import's own repair, and only on a solid that fails the check, so a file that opens now gives the
same bytes.

**Sphere poles.** The same holds for a sphere face's vertex at its pole. Where every test the check fails is SMLib's
SmFace #12 ("Face->Vertex", a vertex of a face that does not classify on it), each vertex of a sphere face that lies
within 0.001 mm of one of its sphere's poles, and not on it, is set onto that pole. That is every such vertex of the
solid's sphere faces, not only those of the faces that fail, as the check names the test and not the face. Edges,
faces and every other vertex stay as they are. A solid that fails both the cone tests and SmFace #12 gets both fixes, and opens only if the whole
check passes after both. A face of another kind that fails SmFace #12 is not fixed: setting sphere vertices does not
make the check pass, so the import goes on as before.

- **Reply.** The import's entry (`bodies[k].import`) gains `read_fix`, the list of the fixes the read made, `"apex"`
  before `"pole"`, each present only when it ran: `{"method": "apex", "rows", "largest_move_mm"}`, the cone rows moved,
  and `{"method": "pole", "vertices", "largest_move_mm"}`, the vertices moved, each with the largest distance moved. The
  list is never empty, and a later automatic fix adds a `method`; a reader takes no other value. The worker writes an
  object's keys in name order. Each solid of the listing gains the same list where the import would apply the fixes;
  that solid is then not `acceptable` and not handed over. The key is absent everywhere else. Studio says how many
  points it set and by at most how much.
- **Refused.** Where the fix was tried and did not make the solid valid, the import is refused `invalid` as before.
  The refusal's `message` adds why after the check's report: "the cone apex fix was tried:", "the sphere pole fix was
  tried:" or "the cone apex fix and the sphere pole fix were tried:". Then comes either "no apex row lies within 0.001 mm
  of its apex" or "no vertex of a sphere face lies within 0.001 mm of its pole", with "; the nearest lies X mm from it"
  where there is one; or "with its N rows set onto their apexes, up to X mm" (and "its N vertices set onto their poles,
  up to X mm"), ", the check still fails:" and that check's report.
- **Under `accept`.** An import with `"accept": "kernel_check"` does not apply the fix. The key names what the
  document accepts, the solid as read, so every record of such a document keeps its bytes: the body as read, `accepted`
  with the same tests, and no `read_fix`.
- **Keys and caches.** The fix runs in the worker, the same way every time, so the hash of the worker's sources,
  already in every mesh key and cache name, covers it. A file refused by an earlier worker is read again rather than
  answered from that worker's kept refusal.
- **Why the pole test fails.** SMLib calls a natural side of a surface approximately singular when every sample along
  it lies within half the face's tolerance, and singular only when they lie within about 1e-10 of each other
  (solidcore's `GetSingularities`). A cone cut just short of its apex therefore passes in a body of tight tolerance and
  fails in one of loose tolerance. NIST CTC-02 `rc` has cone rows near their apex and passes; STC-07's fail.
- **Measured.**
  - In the worker's unit tests, a cone cut 6e-6 mm short of its apex, in a body of tolerance 1e-3 mm, fails
    SmSurface #5 alone. The fix moves its one row by 1.47e-5 mm, and the body passes the whole check.
  - The repository's `cone_near_apex.step` is a 10 mm cone whose surface stops 2.4e-5 mm short of its tip, with an
    accuracy of 0.001 mm. It fails SmSurface #5 alone. With its row set onto the apex, its seam edge ends off the tip
    and the check fails SmFace #31, so the fix does not apply. The file is listed `acceptable`, refused `invalid` with
    that reason, and accepted under `accept`, as before.
  - The reader takes the net's tip end from the cone's apex vertex. A cone of one face and one seam whose vertex lies
    on its tip therefore reads exactly closed and passes. One whose vertex lies off its tip leaves the seam edge off
    the pole once its row is set (#31), or fails a loop gap. No hand-made file of that shape reaches the case where
    the fix applies.
  - NIST STC-07 (AP242 edition 3), outside the repository: before, the import refused it `invalid` and the listing
    called it `acceptable` for SmSurface #5 ×16 and SmSurfOfRevolution #10 ×2. Now it opens valid with
    `{"method": "apex", "rows": 16, "largest_move_mm": 5.778334996173659e-06}`, in the import and the listing.
  - NIST CTC-04 (`rd`, both copies), outside the repository: its solid "PartBody" fails only SmFace #12 ×3, on three
    sphere faces that are half turns of a whole-sphere net, each with its pole vertex used at both ends of its u range,
    4.4e-10 to 5.1e-10 mm from the pole. Of the candidate fixes tried on the whole solid, setting the three vertices
    onto their poles (largest move 5.098942182382159e-10 mm) makes the check pass. Giving the pcurve ends the pole's v
    (3.8e-11 in parameter), widening the faces' domains in v or in u (1e-6) leaves the three failures as they were.
    The import now opens both copies valid with `{"method": "pole", "vertices": 22, "largest_move_mm":
    9.580733761503223e-10}`: the 22 vertices of the solid's sphere faces within 0.001 mm of a pole, the three of the
    failing faces among them.
  - With both fixes, against the worker without them, 46 of the 49 public STEP documents give the same import and
    listing bytes; the other three are STC-07 and the two copies of CTC-04 `rd`, refused before and opened now.
  - In the worker's unit tests, a half sphere whose pole vertex lies 4.4e-10 mm off its pole, asked for SmFace #12,
    has that vertex set onto the pole and passes the whole check; at 2e-3 mm nothing moves. That hand-made half sphere
    passes the check as it is, so no file in the repository reaches the pole fix.

## 5. Clean-up features (stage 8c)

Each feature below edits one body of the part (`body`, `CAD_ID_UNKNOWN` at `/commands/<i>/body`
otherwise), in place: it is a `modify` feature in the sense of version 5 (its result replaces the body, and
the body's ID stays). Each is deterministic: the same document, kernel and worker give the same faces in
the same order. Each replays; none stores a shape. Undo is version 4's: adding, editing or deleting the
feature is one history entry, and undo restores the document before it.

The sizes of these features named `*_mm` (`gap_mm`, `short_edge_mm`, `sliver_mm`, `holes_mm`, `fillets_mm`,
`chamfers_mm`) are absolute millimetres whatever the document unit, as a mesh size `h_mm` is: a unit change
leaves them as they are. An enclosure's `margin` is a length in the document unit (section 6.1).

**Preview and apply.** A preview of a feature is the replay of the document with the feature added; applying
it adds the same command as one history entry. Both give the same answer, so a preview is never kept and
needs no key of its own, as for version 8's shell, pattern and draft. Studio shows what changed from the
body's measures before and after (volume, area, number of faces); a threshold on that change, such as a
largest volume change to confirm, is a setting of Studio, not of the document, so it is in no mesh key.

Face tracking follows version 5 section 7 and version 7 section 5: a face the feature keeps or modifies one
to one keeps its sources; a face it makes has the feature's own source (below); a face it removes loses its
sources, so a condition on it becomes pending (`deleted`) as in version 4. Where the kernel reports no exact
history for the step, the feature is refused with `CAD_WORKER` `history`, as version 7 does.

### 5.1 `repair`

`{"op": "repair", "id", "body", "gap_mm", "short_edge_mm"?, "sliver_mm"?, "patch_holes"?}`:

- `gap_mm` (> 0, at most 1 mm, `CAD_RANGE` otherwise): free edges that pair within it are sewn, as the
  kernel's repair does (each sewn edge takes a tolerance from its pair's gap). Version 7's import repair
  (0.001 mm, `patch_holes` off) still runs first, unchanged, so a `repair` sees what an import gives today.
- `short_edge_mm` and `sliver_mm` (optional, ≥ 0): edges shorter than `short_edge_mm` are
  collapsed into a vertex, and faces whose width (the largest distance across, measured between their two
  long edges) is below `sliver_mm` are removed, their neighbours meeting along one edge. The pinned kernel
  heals both only at the scale of the body's own tolerances (`heal_tolerance_defects`), so in this version
  each value is limited to the body's tolerance (the user's decision of 2026-12-22, Q3): a value above it
  is refused with `CAD_REPAIR` `unsupported`, `params` `{"key", "value", "tolerance_mm"}`. The keys stay so
  that a later kernel can widen the limit without a new grammar.
- `patch_holes` (default false): a loop of free edges no pair explains is closed by a new face: planar when
  every edge of the loop lies in one plane (the test of section 4.4's `planar`, within 1e-6 of the loop's
  size, made by the worker on the loop's points), else meeting its neighbours tangent. Off, such a loop leaves the body open and the
  feature is refused (`open`). A patch is a new face: its source is `<repair>/patch/<k>`, k in the order the
  kernel reports the loops, and its reference `<body>/<repair>/patch/<k>`.

**Extension first.** Before the kernel's repair, the worker closes each gap it can by extending the faces
beside it to their counterpart: where the faces on both sides of a gap are planes or cylinders, a face is
extended along its own surface (its surface unchanged, its boundary moved) until it meets the surface of the
face across the gap, so the shell closes with no edge tolerance above the body's own, and the extended faces
keep their sources. `gap_mm` is the upper limit of this path as of the other. The gaps it leaves go to the
kernel's repair as above, and only that path can need the excuse of Q14.

**The apex step, before both.** On a closed body whose kernel check fails only the two apex tests of section 4.4
(SmSurface #5 and SmSurfOfRevolution #10, on cones alone, matched by class, number and name), the worker first
tries this: on each cone face, a row on the boundary of the face's NURBS control net whose points all lie within
`gap_mm` of the cone's apex, and not all on it, is set to the apex exactly (a rational net keeps each point's
weight). Faces, edges and vertices stay as they are, so every face keeps its source and no tolerance grows. The
result is kept when it has the same faces, passes the kernel's whole check (with no excuse), encloses a volume and
draws (the tests of `invalid` and `display` below); `method` is then `"apex"`. Otherwise the step leaves nothing
behind and the body goes on to the paths above and below as if it had not been tried, so a `repair` too small for
the rows gives what it gave before. No file in the repository reaches this step: a hand-made cone with its apex
row opened does not fail the pole test as the public file does, so the worker's own tests check the rows and the
rule, and the public file (section 4.4) the whole step.

Faces rebuilt or sewn keep their sources: the kernel's repair does not move a face's surface or an edge's
curve, apart from the tolerance-scale heal. The model reply lists what the feature did, beside version 7's
`import` of the body: `bodies[i].repairs`, one entry per `repair` of the body in order,
`{"id", "nothing", "method", "repaired"}`, `method` the last path that closed the body: `"apex"` (the apex
step alone), `"extend"` (the extension alone), `"kernel"` (the kernel's repair) or `"worker"` (patches the worker
made, plane or tangent, sewn in), `repaired` version 7's `repaired` keys with `patched`, `planar_patches` (how many of the patches
are planes; the rest meet their neighbours tangent), `collapsed_edges` and `removed_slivers`, or `null` when `nothing` is true, and `tolerance_excused` and
`largest_tolerance_mm` (below; `false` and `null` when `nothing` is true). An `"apex"` entry's `repaired` also
gives `apex_rows` (the rows set) and `largest_apex_move_mm` (the largest distance a point of those rows lay from
its apex), its other counts 0, `healed` false and `largest_gap_mm` `null`, with `tolerance_excused` false and
`largest_tolerance_mm` `null`; no other entry has the two keys, so a repair accepted before keeps its reply and
record bytes. A loop that is not planar and
that the kernel cannot patch tangent to its neighbours is refused `kernel`, with the kernel's message.

Refusals, `CAD_REPAIR` at `/commands/<i>` with `params.reason`, the first that applies:

| Reason | When | Extra `params` |
|---|---|---|
| `unsupported` | above | `key`, `value`, `tolerance_mm` |
| `history` | the kernel's repair did only its gap step and a face of the result matches no face of the body it repaired, or more than one, or the heal's face map names another face (below) | `face` (`?<body>/<n>`, the face's position in the repaired body, as for `display`), `message` |
| `open` | the body is still open after the feature | `free_edges`, `largest_gap_mm`, `loops`, `repairable_at_mm` (section 4.4), `message`, and `measured_on`: `"result"`, or `"import"` when the repaired body cannot be measured (the kernel's open-edge count fails on it) and the keys are the imported body's |
| `invalid` | the result fails the validity check, or is closed and valid but encloses no volume: its volume cannot be measured or is at most 1e-9 of the cube of its bounding-box diagonal (`checks` then holds `"volume"`) | `checks`, `message`, and `volume_mm3` (`null` when it cannot be measured) for `"volume"` |
| `display` | the result passes the validity check but the reply's display mesh (chord 0.01 mm) gives one of its faces no triangle, as a large sewn tolerance can; checked right after the validity check, so the refusal names the repair rather than a later `CAD_WORKER` | `face` (`?<body>/<n>`, the face's position in the repaired body, as version 9 section 8's display tag), `largest_tolerance_mm`, `message` |
| `kernel` | the kernel refuses | `message`, and `faces` and `edges` the kernel names (references or tags; empty when it names none) |

The kernel's gap step (SmBrep #0 to #4: vertices moved, tolerances grown) gives no face history. Where the
kernel's repair did only that step, with nothing sewn, rebuilt or turned, the `repair` gives this history: each
face of the repaired body is the one face of the body it repaired that has the same parameter rectangle, the same
loops (the same number of edges in each loop, in order) and the same parameter surface (the NURBS form the face is
parameterised on, or its surface when it has none). All three must be equal to the bit. An analytic face the
repair writes back as its NURBS form is that face. Each face of the body it repaired is used once. When the
kernel's heal ran before the gap step, the heal's face map must name the same face for every face. No owner is
guessed: a face that matches no face, or more than one (twin faces alike in all three are never told apart by their
order), or that the heal's map gives another face, is refused `history` with the message "The repair's gap repair
gave face ?<body>/<n> of the repaired body no single face of the body it repaired, so its source would not hold".
Other repairs keep their history as before.

A body that needs nothing is not refused: the feature is kept, changes nothing and its reply says
`"nothing": true`, so a model built before a file was fixed replays. The one exception is a closed solid its
import handed over (section 4.4): when the kernel finds nothing to repair on it, the reply is the import's own
`invalid` at the import's path, as for a repair whose result still fails the check. A body accepted under
`accept` (section 4.9) is not handed over, and keeps `"nothing": true` with its `accepted`.

The validity check of `invalid` is the kernel's whole check, with one excuse (the user's decision of
2026-12-22, Q14). A sewn edge carries a tolerance a few times the gap it closed, so a result sewn at a gap
above the body's own tolerance fails the kernel's tolerance-bound tests, SmBrep's tests #5, #6, #59 and #82 named
"Tolerance" (matched by class, number and name, as in section 4.9: SmBrep numbers its tests again in each table, so
SmBrep #5 "Bad Gap" is another test).
Those four tests are excused when every failure they report lies on an edge this `repair` sewed or on an
end vertex of such an edge, and that edge's or vertex's tolerance is at most 4.1 times the gap the kernel
reports it closed at that place. Where the kernel reports no gap for the place, or another test fails as
well, nothing is excused and the result is `invalid` as before. There is no bound by `gap_mm`. The
kernel's failure names no edge, so the worker places it by tolerance: every edge and vertex whose tolerance
grew above the imported body's largest must be an edge the kernel reports it sewed (matched by its two
faces, at the nearest reported point among pairs of the same faces) or an end vertex of one, within 4.1
times that edge's gap (a vertex: the largest gap of its sewn edges), and the imported body must not fail
tests #5, #6, #59 or #82 itself. The factor
follows measurements: a sewn straight edge carried 2.83 times its gap, a sewn curved edge 4.00 to
4.006 times. Each entry of `bodies[i].repairs` says what was excused: `tolerance_excused` (true when the
check passed only by this excuse) and `largest_tolerance_mm` (the largest tolerance of an edge or vertex the
`repair` sewed; `null` when it sewed none). A body with such tolerances is exact only to them: later
features, meshing and measures on it hold within those tolerances, not within the body's own.
**Known not to work.** The extension closes a lid lifted off its walls (measured from 0.01 to 1 mm) and one
inset within its plane (up to 0.45 mm) exactly, where the faces are planes or cylinders and one face meets
the others. A gap off both sides at once (a lid smaller than its walls and lifted off them), a gap whose
partner is a spline, and a gap above `gap_mm` are outside it: there the kernel sews within a tolerance as
wide as the gap, and the shape is uncertain by that much (its volume and area can follow different sides).

### 5.2 `defeature`

`{"op": "defeature", "id", "body", "holes_mm"?, "fillets_mm"?, "chamfers_mm"?, "keep"?}` removes small
features by size, at least one of the three sizes given (`CAD_SCHEMA` otherwise), each > 0 and at most the
body's bounding-box diagonal (`CAD_RANGE`):

- **holes**: a hole is a set of cylindrical faces of one radius r on one axis (the kernel's `common_axis`)
  that form a closed ring by adjacency (`face_neighbours`), each end of the ring bounded by circular edges
  (`edge_circle`: a full circle or arcs that join into one), with 2r ≤ `holes_mm`, together with its bottom
  (a plane or cone on the same axis) when it is blind. A hole is told from a boss by its wall: where the
  outward normals of the wall's mesh point toward the axis it is a hole, where they point away a boss,
  which is not removed. Where the normals do not decide, the kernel's `classify_point` at the point of the
  axis halfway along the ring decides (outside the body a hole, inside a boss). Through and blind holes
  are both found; a counterbore is two holes.
- **fillets**: a blend face, a cylinder or torus face (`face_surface`) of radius (a torus's minor radius)
  ≤ `fillets_mm` tangent to exactly two faces that are not blends, along the edges it shares with each;
  its end faces need not be tangent. The corner faces (a sphere or torus) that join it to other blends are
  in its group, and so is every blend face that touches it (a fillet meeting another fillet, tangent or
  not, goes with it). Tangency is the kernel's test on the body's mesh (`Body::tangent_joins`: the normals of
  the two faces compared at stations along each shared edge, splines included) within 0.5 degrees.
  The half-cylinder end of a slot is not a fillet.
- **chamfers**: a planar face between two planar neighbours that are not parallel, leaning toward both,
  whose width across, measured by the worker as the distance between its two long edges, is
  ≤ `chamfers_mm`, and whose two long edges are the only edges it shares with them. `size_mm` is that
  width: a chamfer of 1 mm on each side is √2 mm wide.
- `keep`: face references (version 5 and 7) never removed, such as a hole a condition needs. A group
  (below) any of whose faces is in `keep` is kept whole, so a hole's wall is never left without its bottom.

The faces are chosen at replay, from the body as it is, in face order: the same body and sizes give the
same choice. Each hole, fillet (with its corner faces) or chamfer found is one **group**, removed or kept
whole. All the groups not kept are removed together by the kernel's face deletion (`delete_faces`), which
closes each gap by extending the neighbours. Where the kernel refuses, the worker halves: it tries each half
of the set, in face order, on the body as it is after each accepted deletion, and halves again where a half is
refused, down to the groups refused alone. Each accepted deletion is checked: one piece, valid, and every
source carried by the kernel's history. The groups removed therefore depend only on the body and the sizes,
never on time; time only separates a result from a named refusal. Where groups remain that cannot be
removed, the worker refuses the feature with `kernel`, naming them all; nothing is skipped silently. The
user then adds those groups to `keep` (after a stop at the time budget, also the `undecided` ones below)
and applies the feature again. The neighbours keep their sources
(modified); the removed faces lose theirs, and a face without a reference is named `?<body>/<n>`, n its
index before the removal (version 5 section 10).

The reply lists the groups found at or under the sizes given, removed or kept (a feature larger than its
size is not found and not listed): `[{"group", "kind", "size_mm", "faces", "kept"}]`, `group` its index in
face order of its first face, `kind` `hole`, `fillet` or `chamfer`, `size_mm` the diameter, radius or
width, `faces` its faces by reference or tag, `kept` true for a group `keep` holds; so Studio can show each
and let the user keep it. The list is `bodies[i].defeatures`, one entry `{"id", "groups", "params"}` per
`defeature` of the body in order (with `regrouped` after a second try, below), `params` the recognition's settings,
`{"tangent_deg": 0.5, "axis_point": 0.5}`.

Refusals, `CAD_DEFEATURE` with `params.reason`: `too_many` (more than the limit of section 7; `count`,
`limit`), `kernel` (`message`, and `failed`: every group that cannot be removed,
`[{"group", "kind", "size_mm", "faces", "message"}]`, each group the kernel refuses alone or whose deletion
leaves the body in pieces or not valid, the message saying which, and `complete`, always given: `true` when
every group was tried, `false` when the search stopped at its time budget before trying every group; and,
only when `complete` is `false`, `undecided`: the groups the removal had neither removed nor found failing
when it stopped, `[{"group", "kind", "size_mm", "faces"}]` in group order). A set can be refused for its combination while each of its
groups goes alone, so a stopped removal can have no group in `failed`; keeping the groups of `failed` and
`undecided` lets the other groups go. The message counts both: "The CAD kernel cannot remove the
defeature's groups together, and the time ran out with m of them undecided" when `failed` is empty, "The
CAD kernel cannot remove n of the defeature's groups found before the time ran out, and m more are
undecided" with both, and without the second clause when nothing is undecided; with `"complete": true` it is
"The CAD kernel cannot remove n of the defeature's groups"; each is followed by the kernel's message. The
budget is the request's time left (section 7's worker time, derived as the server derives it) less 2 s, or
58 s (the replay's 60 s less 2 s) where the request records no limit. A refusal with `"complete": false` can differ between machines, so
neither the server nor Studio stores or reuses it. Nothing found is not refused: `"groups": []`.

**A second try.** Where the kernel refuses the groups found at the asked sizes (`reason` `kernel`, `complete`
true), the worker tries once more with the survey's groups (below: this section's rules with each size the body's
bounding-box diagonal) of the kinds the `defeature` names whose `size_mm` is at most its size for that kind: a
hole's diameter, a chamfer's width, a fillet group's largest radius. A small round on a larger one is a group of
its own at a small size, and the kernel refuses to delete part of a tangent chain of rounds; the survey's group
holds the chain whole, so the second try leaves it. The second try uses what is left of the removal's time. Where
it has no group, has the same groups as the first, is refused, or runs out of time, the first refusal stands. A
result of the second try has `groups` as the second try found them, numbered (`group`) by their rows in the body's
survey, and `regrouped`: `{"refused", "left"}`, `refused` the first try's kernel message and `left` each group
found at the asked sizes that the second try did not take whole, `{"kind", "size_mm", "faces", "with"}`, `with` the
survey group that holds its first face, named by its row too (`{"group", "kind", "size_mm", "faces"}`, or `null`).
A first try's result and a refusal keep their own numbering, the place among the groups found at the asked sizes. A removal the kernel accepts the first time is answered as before,
without `regrouped`. Measured on 144 public NIST cases (0.3, 1 and 3 mm): 10 refusals become results (FTC-08
rc, FTC-10 rb and STC-08 edition 3 at 1 and 3 mm), no result changes and none becomes a refusal. No hand-made part
reproduces the kernel's refusal of part of a tangent chain, so this is confirmed on public files only.

**Kept results.** The import cache ([version 7 section 4](cad_document_v7.md)) also holds the result of
each `defeature` that succeeds (the body, its faces' sources and the reply), keyed by the worker's build,
the kernel and the document up to and including the command, and a later replay that agrees up to there
takes it instead of searching and removing again; refusals are not kept, and no reply depends on the cache.

**Recognition (Q4, Q4a).** The pinned kernel has no public feature recognition. The rules above are the
worker's, on the kernel's public face classification, adjacency and tangency (`face_surface`,
`face_neighbours`, `face_edge_indices`, `edge_circle`, `common_axis`, `classify_point`, `tangent_joins`) and
its face deletion; the kernel's own fillet records (`rounds`) cover only fillets it built itself, so they
are not used. Not found in this version: holes and fillets on spline faces (which have no analytic
surface), variable-radius fillets, bosses, ribs and slots. Features that meet are not separated: a hole
that meets a fillet is two groups. The tolerances (Q4a, the coordinator's decision of 2026-12-22 on
measurements on the NIST MBE PMI test parts): tangent edges there measure at most 0.390 degrees and
other edges at least 1.625 degrees, so 0.5 degrees separates them; the wall's normals decide hole or boss
where `classify_point` alone took 12 to 100 ms a call and read the outer wall of a ring part as a hole.

**Sizes.** `holes_mm`, `fillets_mm` and `chamfers_mm` are absolute sizes and are not tied to a mesh size, so
the document and its mesh keys do not depend on a mesh setting. Studio may propose each size from the mesh
size (by default 0.05 h, a measured value); the document stores the size the user applies, as an
absolute size.

**The sizes a body has.** Studio's defeature editor shows, before the user picks sizes, which
holes, fillets and chamfers a body has ("smallest hole ⌀ 3 mm, smallest fillet R 1 mm") and proposes sizes
from them. The face table cannot tell a hole from a boss or which blends form one group, and a preview at
large sizes would run the removal. So the replay takes a survey of one body, which runs this section's
search and removes nothing.

- **Request.** The worker's option `--defeature-survey=<body>` on a replay, and the key
  `"defeature_survey": "<body>"` on the server's replay request, which passes it on. Studio sends the document
  as it stands where the feature goes: for a new `defeature`, the document up to the place it is added; for an
  edited one, without that `defeature` and the commands after it. The option is not part of the document and
  enters no mesh key.
- **Search.** This section's rules on the body as the replay leaves it, with each of the three sizes the body's
  bounding-box diagonal, the largest a `defeature` accepts, so every group the rules find is found; no `keep`,
  no deletion. The same body gives the same groups in the same order. The search takes holes, then fillets, then
  chamfers, and a face taken by an earlier kind is not offered to a later one, so the survey reports the groups as
  found at those sizes: a `defeature` at smaller sizes can group a face differently (a cylindrical face taken as a
  hole here can be a fillet there). Studio reads the sizes from it. A `defeature` takes the groups it finds at its own sizes, and the
  survey's only for a second try after the kernel refuses (above).
- **Reply.** The replay's reply, unchanged, with `defeature_survey`:
  `{"body", "complete", "groups", "kinds", "params"}`, its objects' keys sorted as in the rest of the worker's
  reply. `groups` lists `[{"faces", "group", "kind", "size_mm"}]` in face order, as a `defeature`'s groups are
  listed without `kept`. `kinds` holds, for each kind found (`chamfer`, `fillet`, `hole`),
  `{"count", "largest_mm", "smallest_mm"}`; a kind not found is absent, and a body with none has `"groups": []`
  and `"kinds": {}`. `params` are the recognition's settings, as for a `defeature`.
- **Limits.** The search is not interrupted, so in this version `complete` is always `true`; the key is there for
  a later search that stops at a budget, and a reply with `"complete": false` would hold only what was found so
  far and would not be stored by the server or Studio. Section 7's limit of 500 removed faces does not apply:
  nothing is removed.
- **Part documents.** The survey is of a part document's body. An assembly's bodies are named only by
  qualified IDs (`inst4:body3`), which are not of a body ID's form, so on an assembly the option is refused as
  below: a qualified ID by the server with `CAD_SCHEMA`, an unqualified one by the worker with
  `CAD_ID_UNKNOWN`. A part definition's bodies are surveyed in the part document.
- **Refusals.** A value that is not of a body ID's form (1 to 64 letters, digits, `_`, `.` or `-`) is refused by the
  server with `CAD_SCHEMA` at `/defeature_survey` before the worker runs. The replay's refusals come next. A
  `<body>` that the document does not make is `CAD_ID_UNKNOWN`
  at `/defeature_survey`; a body the search cannot read (the kernel refuses its faces' classification) is
  `CAD_DEFEATURE` `kernel` with `message`, without `failed`; a body the kernel cannot measure (its bounding box) is
  `CAD_WORKER` with the kernel's message and no `params`.
- **Same bytes.** The rest of the reply is byte for byte the reply of the same replay without the option.

### 5.3 Merging faces (not in this version)

Joining faces on one surface into one face (`merge_faces`) is left to a later version: the pinned kernel
joins faces only internally (its planar regularization and its SMLib merge) and has no public call for it,
and the pin stays v0.55.0 (the user's decision of 2026-12-22, Q5). A document with `"op": "merge_faces"` is
refused with `CAD_SCHEMA`, as any unknown command is.

## 6. Regions (stage 8d)

### 6.1 `enclosure`

`{"op": "enclosure", "id", "body", "shape", "around", "margin", "axis"?, "subtract"?}` makes a new body
`body` (a `new` feature, version 5) around other bodies, for the air or fluid an analysis needs beside the
parts:

- `shape`: `box`, `cylinder` or `sphere`.
- `around`: the bodies (IDs of this part, or qualified IDs in an assembly) whose bounding box the
  enclosure is built on, or `"all"`, every body before the enclosure in the part (enclosures and cavities
  made earlier included). Each body is named once (`CAD_SCHEMA` at `/commands/<i>/around`); an empty list, or `"all"`
  with no body before it, is `CAD_ENCLOSURE` `empty`. **Implemented for the bodies of one part only:**
  qualified IDs of an assembly are planned (below) and refused with `CAD_ID_UNKNOWN` in this version.
- `margin`: for a box, either one length or `{"x": [low, high], "y": [low, high], "z": [low, high]}`, each
  ≥ 0, added beyond the bounding box on each side; for a cylinder `{"radial", "axial": [low, high]}` beyond
  the smallest cylinder about `axis` (`"x"`, `"y"` or `"z"`, default `"z"`; only a cylinder has one, and a
  box or sphere given `axis` is refused with `CAD_SCHEMA` at `/commands/<i>/axis`) that holds the box; for a sphere
  one length beyond the sphere about the box's centre through its corners. Lengths are in the document unit.
- `subtract` (default true): the bodies of `around` are removed from the enclosure, so the region is the
  space between them and its outer surface. With false the enclosure overlaps them, and the overlap is
  refused at meshing as version 6's `overlap`.

The bounding box is the exact axis-aligned box of version 7 (`measures.bbox`), so the enclosure is the same
on every replay. An enclosure takes a material and conditions like any body.

**Pieces.** One command makes one body. Where `subtract` leaves the enclosure in several pieces (a plate
whose long edges lie on a cylinder's side, with margin 0: four lumps meeting only along those edges, as
measured), it is refused with `CAD_ENCLOSURE` `pieces`, `params` `{"count", "bodies"}` (the number
of pieces and the bodies of `around`), and the message asks for a margin above 0.

Faces: the outer faces have the enclosure's own sources: `<enclosure>/x_low`, `x_high`, `y_low`, `y_high`,
`z_low`, `z_high` for a box; `<enclosure>/side`, `low`, `high` for a cylinder; `<enclosure>/surface` for a
sphere; references `<body>/<enclosure>/…`. The inner faces left by `subtract` lie on the enclosed bodies'
faces: they carry no reference of their own, and section 6.3 says how they are selected.

Refusals, `CAD_ENCLOSURE` with `params.reason`: `empty` (no body in `around`, with no other `params`; or `subtract` leaves no
region, as a box with margin 0 around a box does, with `bodies` the bodies of `around`), `pieces` (above), `kernel`
(`message`, `bodies` the kernel names), `invalid`, and `CAD_RANGE` for a margin outside [0, 1e6] mm, `params`
`{"value", "value_mm", "limit_mm"}` (`value` in the document unit, `limit_mm` the bound it crosses: 0 below,
1e6 above).

**Planned: an enclosure around an assembly (stage 8d, second step).** Not in readers or the worker yet: until
it is implemented, an assembly with the key below is refused as with any unknown key (`CAD_SCHEMA`). It is
built after the part-level enclosure above has landed and passed, and reuses it.

- **Where it lives.** An assembly gains an optional key `regions`, after `constraints`: a list of
  enclosures `{"op": "enclosure", "id", "body", "shape", "around", "margin", "axis"?, "subtract"?}` with the
  keys and rules above. A part definition cannot hold it, since a part definition replays on its own,
  without the other instances (version 13 section 9). A cavity stays in its part definition, since it lies
  within one body. The document version stays 16.
- **Names.** `id` and `body` come from the assembly's `next_id`, so they are unique across the assembly
  and never equal an instance ID. The region's body is named, wherever an assembly names a body, by the
  region's `id` as qualifier: `enclosure12:body13`; its faces `enclosure12:body13/enclosure12/x_low` and
  so on (the names above). No word is reserved, so every version 13 to 15 file, whatever its instance
  IDs, opens unchanged.
- **`around`.** Qualified body IDs of instances (`inst4:body3`), regions listed before it, or `"all"`
  (every placed instance body and every earlier region).
- **The box.** The worker places the instances by their stored placements (version 13 section 4), then
  takes the exact axis-aligned box of the placed bodies, not the box of a turned box; the stored numbers
  make it the same on every replay. When the constraint solve changes a placement, the region follows on
  the next replay and its face names stay.
- **`subtract` and shared faces.** With `subtract` the placed bodies are cut from the region. Its inner
  faces lie on the instances' faces, so version 13 section 7 finds those contacts as between any two
  bodies (bonded by default, `interfaces` to separate them), and section 6.3 applies unchanged. Without
  `subtract` the overlap is refused as version 13 interference.
- **Body order and pairs.** The region bodies come after every instance body (version 13 section 7), in
  `regions` order. A pair is written in body order wherever version 13 writes one: a contact tag
  `~inst4:body3|enclosure12:body13`, an `interfaces` entry
  `{"bodies": ["inst4:body3", "enclosure12:body13"]}`, and the `bodies` of a refusal or of the reply's
  `contacts`. Which list holds the
  qualifier decides what it names, as for part definitions and instances (version 13 section 7): a region's
  `id` is in neither. A region takes its own body entry (material, heat source, mesh size); it has no part
  definition default.
- **Editing.** Deleting an instance or region a later region names in `around` is `CAD_FEATURE_IN_USE`,
  as for features.

### 6.2 `cavity`

`{"op": "cavity", "id", "body", "from", "void"?}` makes a new body from the void inside the body `from`: the region
bounded by an inner shell of `from` (a `BREP_WITH_VOIDS` void, or the inside of a closed shell left by a
Boolean). It is a `new` feature; `from` is unchanged. A body with several voids gives the first by the
kernel's shell order; `"void"` (0-based) chooses another (the coordinator's decision, Q7: one void per
feature).

The cavity's faces lie on `from`'s inner faces. They have the cavity's own source `<cavity>/wall/<n>`, n
the index of `from`'s inner face it lies on, in `from`'s face order, and a reference
`<body>/<cavity>/wall/<n>`; a face of `from` and the cavity face on it are the two sides of one shared face
(section 6.3).

A region enclosed by several bodies together (the fluid inside a pipe with two flanges) needs capping
faces the files do not give; it is left to a later version (Q7).

Refusals, `CAD_CAVITY` with `params.reason`: `none` (the body has no void; `from`), `void` (no void of that
index; `void`, `count`), `kernel` (`message`, `faces`; also a void that holds a solid of its own, an island inside it, since no
piece is then bounded by the void's walls alone). The reply gives each body's number of voids,
`bodies[i].voids` (0 for a body without one), so Studio can say "void 1 of N".

### 6.3 Shared faces

An enclosure's inner faces and a cavity's walls lie on faces of other bodies. Meshing already makes the
faces two bodies share one surface of the mesh, imprinted on both (version 6 section 8, `contacts`). Version
16 keeps that rule and states it for regions:

- such a pair is a **contact** of version 6, between the region body and the other body, with the default
  interface state of version 6 section 5 (`bonded`); a region body has no `separated` interface by default,
  since nothing lies between them;
- a condition on a face of the solid body applies to that face; on the shared surface it is refused with
  version 6's refusal of a condition on a contact area, worded as version 6 words it;
- a selection by the region's face references selects its outer faces and walls; the shared surface is
  selected through the contact (version 6) or by the solid body's face reference;
- materials: each body has its own material, and the region's material does not change the solid's.

**Contacts on free-form surfaces (amends version 6 section 8).** Version 6 refuses a contact piece on a
surface of kind `other` with `CAD_MESH_UNSUPPORTED` `contact`. Version 16 allows it where both faces come
from one operation, so that they are the same surface by construction: an enclosure's inner faces against
the bodies of its `around`, and a cavity's walls against its `from` (the coordinator's decision). Any other
pair (separate imports, a hole cut with a copy of the part that stands in it, the bodies of an assembly) is measured,
and meshed only where its two faces are the same surface:

- the pieces of the contact found on the two bodies add up to the same area, to 1e-6 of the larger;
- at every point of the contact's mesh the two surfaces are one: the point's foot on the one and its foot on the other
  are at most half the distance apart within which the PLC takes two points for one, that is 5e-10 of the largest
  body's bounding-box diagonal and at least 5e-10 mm (1.4e-8 mm for a block of 20 x 20 x 4 mm). A point that lies off
  both alike, as the edges of an imported file do, has its two feet in one place. At the rim, where a point lies beside
  one of the surfaces, the bodies' edge tolerances decide instead. The first samples are measured at the middle of each
  triangle too;
- the rim of the contact is one line: the surface mesh of each body closes round it.

A pair that fails is refused with `CAD_MESH_UNSUPPORTED`, `params` `{"reason": "contact", "bodies", "cause"}`: `cause`
`"area"` with `areas_mm2`, one per body, `"distance"` with `distance_mm` (the largest found on that face), `limit_mm`
and `faces`, the reference of each body's face, or `"rim"` with `distance_mm`, how far apart the two lines run. The first body's triangles then serve both bodies, as on every contact.
How the faces are written does not matter: two of different degree, or split into different patches, may be one surface.
A face sampled on its spline although the kernel gives it as a torus (section 11) counts as a surface of kind `other`, and
a contact piece on it between two independent bodies is not measured but refused `contact`, with `cause`
`"loose_torus"`, `face`, `distance_mm` (how far the torus lies off that face, the largest of the contact's faces) and
`tolerance_mm`, the request's curve tolerance: a larger one, above that distance, samples the face on its torus.

Where the kernel fails to imprint one body of a part on the other, or gives a piece of their contact no face, the pair is
refused `contact` with `cause` `"kernel"` and the two bodies. A region made by an enclosure or a cavity takes its
contacts from its construction where that accounts for them, so it does not need that imprint.

**A part in the hole its own copy cut.** Where a `boolean` `cut` made a body with a tool that is a body still in the
part to the last bit (a second import of the same solid at the same place: every surface, curve, point and tolerance the
same), and neither has changed since, the walls of the hole are that body's faces. Their contact is then found from the
faces themselves, without the imprint, and the two are not independent for the rule of `"loose_torus"`. The pieces and
areas are those of the imprint. This needs every face of the body to be in the contact, whole on both bodies; any other
pair is imprinted and checked for overlap as before, among them a copy that was moved, scaled or repaired, a body that
reaches out of the other and one flush with a face of it.

This does not close a gap. Free-form faces that agree only to 1e-6 mm or worse, as in files written with few digits, are
not one surface: faces apart by that much are not found as a contact and `gap` refuses them, faces that press into each
other are an `overlap`, and between the limit above and about 1e-6 mm the refusal can also be `surface`. Cylinders and
planes are more forgiving (about 1e-5 mm in a part), because the kernel knows two of them for one. A
mesh with a contact piece on a free-form surface settles within 16 rounds instead of version 6's
8 (the coordinator's approval): its sampling chains run longer on free-form surfaces; every other mesh keeps
8, and a face still changing after its rounds is `surface`, as before.

**A face the construction covers whole reads no exposed area (amends version 6 section 8).** Version 6 gives a
face's `exposed_area_mm2` as its exact area less its pieces' areas, 0 only within 1e-9. A face that a region's
construction covers whole (an enclosure made with `subtract` against the bodies of its `around`, a cavity's walls
against its `from`), as the construction finds it (every region face that lies on a body matched by whole body
faces, their areas within 1e-6), reads 0 whatever the two integrals give, so that a condition on it is refused as on
a contact area and a fixed temperature or potential there anchors no body, as on any face the contact covers. A
face the construction covers only in part, and a contact the imprint finds (assemblies included), keep version 6's
rule.

**Many bodies on one (a board and its packages).** From 64 bodies in contact with one body, those apart from one
another are imprinted on it in one operation when the model is meshed, so that the time does not grow as the square of
their number; the pieces and their areas are the same. Bodies that touch one another are still imprinted one after
another.

## 7. Limits

| Limit | Value | Refusal |
|---|---|---|
| `repair` `gap_mm` | at most 1 mm | `CAD_RANGE` |
| `repair` `short_edge_mm`, `sliver_mm` | at most the body's tolerance (Q3) | `CAD_REPAIR` `unsupported` |
| faces one `defeature` removes | 500 (measured: a plate with 500 holes defeatures in under a second) | `CAD_DEFEATURE` `too_many` |
| face references in one `defeature`'s `keep` | 128; one face of a group keeps the whole group | `CAD_SCHEMA` |
| a `defeature` with none of the three sizes | refused | `CAD_SCHEMA` at `/commands/<i>` |
| bodies an `enclosure` is built around | 64 (version 13's instances) | `CAD_SCHEMA` |
| features of sections 5 and 6 in one part | counted with every feature in version 8's feature limit | version 8's |
| worker time | 60 s plus 3 s per MiB of file text for every request, the replay for meshing included ([version 7 section 10](cad_document_v7.md); before stage 8, 20 s and 30 s); a clean-up feature counts toward the replay that holds it | `CAD_WORKER` `timeout` |
| imported assembly | 64 instances, 32 part definitions (version 13) | `CAD_IMPORT` `assembly_size` |
| surface samples of the gap check, per pair of bodies (section 9) | 200 000, both bodies together; past it the samples are spaced wider | none: the check stays exact at any spacing |
| commands of a part document or of one part definition; body entries | 512 each; a document of version 15 or earlier keeps 128 (the materials and interfaces lists keep 128 in every version) | `CAD_SCHEMA` at `/commands` (`/parts/<i>/commands`) or `/bodies` |

**A list over its limit.** A list a user grows, one whose limit is 16 or more (the conditions, a fillet's edges, a
shell's open faces, the studies and the others of this and earlier versions), is refused with `CAD_SCHEMA` at the
list's path and `params` `{count, limit}`: its length and its limit. Studio's reader and the worker give the same
refusal, so that a client that sends a document to the server without Studio can name both. A short list of fixed
length (a pair, a vector) is refused as before, without `params`.

## 8. Kernel calls and the support table

| Operation | Pinned kernel call | Public on the pin |
|---|---|---|
| STEP assembly tree, names, colours, hidden, layers | the reader's product tree and imported bodies (`name`, `color`, `path`, `instance`, `hidden`, `layer`) | yes |
| open-shell diagnostics | the reader's `closed`, `file_faces`, `refused`; free-edge pairing as the repair does | yes: the free-edge measures are the worker's own pass (Q2) |
| IGES | `iges_import` (restated as STEP) | yes (section 4.6) |
| `repair` gaps, patches | `repair` (`gap`, `patch_holes`, `heal_first`) | yes |
| `repair` short edges, slivers above tolerance | none | no: limited to tolerance (Q3) |
| `defeature` | `delete_faces` (gap closed by extending neighbours) | yes; recognition by the worker (Q4) with the kernel's `tangent_joins` (Q4a) |
| merging faces | internal only | no: not in this version (Q5) |
| `enclosure` | box, cylinder and sphere builders; Boolean cut | yes |
| `cavity` | the body's shells; a solid from an inner shell | yes (measured: one void gives two shells and one region of exact volume, valid, and reads back from STEP) |
| shared faces | `imprint` (as the PLC does today) | yes |

The [support page](cad_support.md) gains a table for stage 8, filled from the registered cases when they
run: for each operation, what is supported, the measured time and face counts, and what is known not to
work.

## 9. Refusal codes

| Code | Reasons |
|---|---|
| `CAD_IMPORT` | gains `format` (sections 3 and 4.6), `units` (sections 4.6 and 4.7), `unmeasured` (section 4.7), `placement` and `assembly_size` (section 4.2), and `nonmanifold` (section 4.4); `open` gains the keys of section 4.4 |
| `CAD_REPAIR` (new) | `unsupported`, `history`, `open`, `invalid`, `display`, `kernel` |
| `CAD_DEFEATURE` (new) | `too_many`, `kernel` (a group that leaves the body in pieces or not valid is in its `failed`) |
| `CAD_ENCLOSURE` (new) | `empty`, `pieces`, `kernel`, `invalid` |
| `CAD_CAVITY` (new) | `none`, `void`, `kernel` |
| `CAD_WORKER` | gains `stopped` (section 4.7) |
| `CAD_MESH_UNSUPPORTED` | gains `gap` (below) and `no_triangle` (section 11) |
| `CAD_ELEMENT_ORDER` (new) | `heat_study`, `tables`, `meshes` (section 15.3) |
| `CAD_MESH_LIMIT`, `CAD_RESULT_LIMIT` | gain `unknowns` (section 15.6); `CAD_MESH_LIMIT` `elements` gains the keys of section 21 |
| `CAD_STRUCTURE` | gains `unsolved` (section 15.6) |
| `CAD_REF_UNRESOLVED` | a condition's face that resolves to no face of the model gains `params` `{"conditions"}` (below) |

**Gaps without contact (Q10).** Two bodies that do not touch but lie within a small distance of each other
were meshed as separate bodies with empty space between them, which a run treats as a perfect insulator (no
condition crosses it) and whose mesh grows as the gap narrows. Such a gap is refused when the mesh is
prepared, the user's decision of 2026-12-22: two bodies with no contact between them whose outer faces face
each other (outward normals with a dot product below −0.9) closer than the limit are refused with
`CAD_MESH_UNSUPPORTED` `gap`, `params` `{"bodies", "gap_mm", "limit_mm", "area_mm2", "faces"}`: the two
bodies, the smallest gap found, the limit, the area of the first body's faces that face the second within
the limit, and the two faces where the gap is smallest. The limit is 0.1 times the smaller of the two
bodies' mesh sizes, each body's size being h or its own mesh size when that is smaller. Faces in contact
are left out of the check, and the first such pair in body order is reported. The message says what to do:
close the gap so that the bodies touch, or set a mesh size that fits the gap.

A gap meant to be there, such as a thin clearance or a film between two parts, is refused all the same:
thin-film and gap elements are out of scope in this version.

Every new refusal of a command is at `/commands/<i>` of the part (or part definition) that holds the feature,
with `params.reason`, and leaves the model editable, as version 7's feature refusals do. Studio words each from
its code and `params`. Two kinds are not refusals of a command: the defeature survey's (section 5.2): `CAD_ID_UNKNOWN` at
`/defeature_survey` with `params` `{"body"}`, and `CAD_DEFEATURE` `kernel` with no path; and `CAD_ELEMENT_SHAPE` (section 17.3), whose `params` carry no `reason`.

**Faces of conditions that no longer resolve (stage 14).** A condition's face that resolves to no face of the model (a
clean-up with a larger size, an edited feature) is refused `CAD_REF_UNRESOLVED` with no path, as before, and now with
`params` `{"conditions": [{"id", "faces"}]}`: every condition, of every kind, in document order, whose faces include one
that resolves to nothing, with those faces only, in the condition's order. A condition whose faces all resolve is not
named. A face that a feature split into several still resolves (a group's reference names every face of it), so the list
holds only faces that are gone. It is found from the model's face table before anything is sampled, for a part and for an
assembly (whose faces are qualified by instance), so the refusal costs no more than the replay. A reference that is not a
condition's (a sketch plane or workplane on a face, an edge's faces) is refused at its command with a path, as before.

## 10. Worker protocol 10, extended

**Key order.** The worker writes the keys of every object in its replies in name order (its JSON writer keeps no other
order), so this page promises no key's position within a worker reply, and a reader finds a key by its name. The records
that Studio's server writes keep the order their sections give.

Version 16 keeps worker protocol 10 ([stage 7c section 1.1](cad_stage7c.md)), its number, requests and replies, and extends it with: the features of sections 5 and 6 in a
replay; in `--step-list` and `--iges-list` (section 4.6), per solid `name`, `color`, `instance`, `hidden`, `layer`, `unit`, `measure_reliable`, `face_colors`, the open-shell keys
of section 4.4, then the closed-solid hand-over's `hand_over`, `checks` and `hand_over_gap_mm` (section 4.4, only on a
solid handed over) `acceptable` (section 4.9, `null` on any other solid) and `judged` (section 4.4: `false`, only on a solid not judged for want of time), in `--iges-list` alone `naming` (section 4.6), the structured `issues` of section 4.5 (beside version 7's `warnings` strings), and, once section 4.2 is built, the listing's `tree` (section 4.2.1); and
the replies of sections 5 and 6 (`repaired`, with `tolerance_excused` and `largest_tolerance_mm` of section
5.1, the groups of `defeature`, the enclosure's and cavity's faces, and an accepted body's `accepted`, section
4.9). A `CAD_MESH_UNSUPPORTED` `surface` refusal (version 6 section 8) may carry `cause` `"off_surface"`, after
`reason` and `face`: a side of the face too short to split has an end that is a sample of an edge lying farther from
the face's surface than the curve tolerance, so no split brings it within; `distance_mm` (a number, the farther
such end's distance from the surface) and `edge_faces` (the faces of that edge, as face references) follow. They are
absent with any other cause, in parts and assemblies alike. In a `--plc` reply each `face_table` entry may carry
`vector_area_mm2` (section 16), the face's exact vector area; no other reply carries it.
The number stayed 10 because no worker had been released with protocol 10, so nothing answers in its earlier form,
and raising it would only change the protocol every stored record and cache key carries; from here on, the first
change of the requests or replies after a released worker raises it. A worker of protocol 10 without one of these
extensions is refused by name where a request needs it: a version 16 document it cannot read with its reader's
`CAD_VERSION_NEWER`, an option it does not know with `CAD_WORKER` (*Unknown worker option …*), a `--plc` reply
without the keys its option asks for with `CAD_VERSION` `worker_feature` (below), and a listing without `issues`, the
product tree or a solid's `measure_reliable`, `open_kind` or `acceptable` with `CAD_VERSION` `worker_feature` `listing`,
before Studio reads it (it would otherwise read a solid's measure as reliable and an open solid without its
diagnosis). It is answered without them, and not refused, in three places: a `surface` refusal without `cause`, a
sampling that runs into the limit, which the server stops as `CAD_WORKER` `timeout` without `during` (a sampling that a
later worker does not stop itself, but whose model it has kept, the server gives with both: "The model in the cache"),
and a `--plc` reply without `vector_area_mm2`, whose curved pressures read `no_exact` in section 16.
Studio and the Python side check protocol 10 and the pinned kernel, as before. Without a worker, a request is refused
`CAD_WORKER` with `params` `{"reason": "missing"}`. A replay for meshing whose sampling needs another round when too
little of the request's time is left for it (version 7 section 8, section 6.3's rounds; another round begins only
while 1.1 times the longest sampling so far is left), or whose sampling runs into the request's limit less 2 s for
the reply (it stops before its next refinement pass), is refused `CAD_WORKER`
with `params` `{"reason": "timeout", "during": "sampling"}`, the same refusal as a worker the server stops at its
limit, rather than answered with an earlier sampling: which samplings run depends on their results only, never on
the clock, so a request gives its one answer or this refusal. The refusal can differ between machines and their
load, so neither the server nor Studio keeps or reuses it, and it never enters the cache of the meshing input; the
same request asked again with time to spare meshes as any other. A worker of another release is refused `CAD_VERSION` with `params`
`{"reason": "worker", "protocol", "kernel", "expected_protocol", "expected_kernel"}`: the worker's protocol and kernel
commit as its reply gives them (`null` where it gives none), then this server's. A worker that answers but lacks the
planar boundary adapter or the curved edges' points is refused `CAD_VERSION` with
`{"reason": "worker_feature", "feature"}`, `feature` `"plc"`, `"edge_points"`, `"contact_pairs"` or, for a listing
without version 16's keys (above), `"listing"`. Each message names what to install.

**The import cache.** Version 7's cache of STEP reads ([version 7 section 10](cad_document_v7.md)) holds as
there, and no result depends on it. With a cache
the server also gives `OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S`, the shortest time limit, in seconds, of any
request on the same text (60 s + 3 s per MiB). The
worker keeps what a request read in memory and writes it into the cache only when the request ends within
that budget, so a request the server stops at its limit, or one that only a longer limit let finish, leaves
the cache as it was but for the model it had made (below), and the next request on the text reads as it did. An IGES file uses the same cache,
keyed by the restated STEP exchange the worker hands the reader (its SHA-256) rather than by the IGES text;
the worker's preprocessing and the kernel's restatement give the same exchange for the same file.

**The meshing input in the cache.** The reply of a `--plc` replay is kept in the same cache, under the same budget
and limit of size, and given again to the next `--plc` request with the same options on a document of the same
geometry, so a run with another material, load or study does not replay the commands again. The key is a hash of
the upgraded document, the request's options (`--h-mm`, `--curve-tolerance-mm`, `--edge-points`,
`--face-geometry`), the kernel, the reply protocol, the worker's sources and the kind of machine it was built for.
Left out of the document are its `name`, `next_id`, `materials`, `bodies`, `interfaces`, `conditions` and
`studies`, a file's `name` and `text` (its SHA-256 and size count), an import's `name` and `appearance`, and in an
assembly the names of the part definitions (with their `next_id`) and of the instances; every other key counts,
one that a later version adds included. The worker still reads and checks the whole document, and writes the
document's own fixed temperatures into the kept reply; a condition on a face the model does not have goes to the
replay, which refuses it. A reply is kept only when giving it back gives the same bytes, so no reply, mesh key or
record depends on it; refusals are not kept, and an entry whose checksum fails is made again. A run asked to reuse nothing
([stage 7d2 section 6](cad_stage7d2.md)) makes its mesh and its solves again, and reads the cache as any
request does. A server without a cache (`OPENPHYSICS_CAD_CACHE` empty) replays every time.

**The model in the cache.** What a replay makes before it draws or samples the faces depends on the geometry alone: the
bodies, their exact measures and face tables, and the contacts; for a `--plc` replay also each face's point that the
sampling starts from. It is kept in the same cache under the same budget, once per geometry. A plain replay
on the same geometry, after an edit of a material, a condition, a study or a name, draws the kept bodies; a `--plc`
request at any `--h-mm`, `--curve-tolerance-mm` or size of a `mesh_size` condition samples them. So a mesh
starts from the model the plain replay kept. An assembly's model also has its part definitions' bodies before their
placement, which its display meshes are made from. The key is that of the meshing input without these sizes and the
request's options. The bodies are kept in the kernel's native form, exact to the
bit, with the face areas already measured; a model that does not read back the same, or with a face the kernel has not
proved, is not kept.

As above, the worker reads and checks the whole document and writes the fixed temperatures into the reply, a condition
on a face the model does not have goes to the replay, a damaged entry is made again, and the reply is the same to the
byte. The display meshes, the contacts' rows and `geometry` are made from the kept bodies each time. A model that a
`--plc` replay refuses before the sampling is marked so, and that request goes to the replay, which says why. What an assembly's `--plc` replay asks of its contacts
is asked by the first such request on a model that a plain replay kept. A sampling
that is refused leaves its model, so that another size is asked at once. One refused for time (`during` `"sampling"`)
then carries `"model_kept": true` when this request has added to what is kept: asked again, it starts from there and has
that much more time, which may or may not be enough. A `--plc` replay writes the model into the cache, within the
budget, as soon as it is made and before the points and the sampling, so it is there too when the server stops the
request at its limit; the worker says so in the line `openphysics: model kept` on its error output, and the server then
refuses with `during` and `model_kept` as above. An entry took 0.03 to 2.7 MB on each of 42 public parts (37 MB
together), and 3.5 and 6.1 MB on two of them inside a block. The files of replays (these and the meshing inputs) take
at most half of the cache's 1 GiB, so that edits do not push out the imports.

**Changed in this extension: `surface_model` → `open_kind`.** The boolean `surface_model` of earlier drafts of
section 4.4 is replaced by `open_kind` (`"surface_model"` or `"open_solid"`), and the free-edge keys are
`null` for a surface model. A reader of the earlier key breaks, so the worker's listing and Studio's reading
of it change together, in one change.

**Defeature survey.** A replay takes the option `--defeature-survey=<body>` (section 5.2), which adds
`defeature_survey` to its reply and changes nothing else in it.

**Face geometry.** Studio's face list shows each face's surface, which a part reply's face table gives only
as its kind and centroid; an assembly reply's rows already carry `geometry` (version 13 section 9). A replay takes the
option `--face-geometry` (the server's replay request key `"face_geometry": true` passes it on; `false` or `null` is a plain replay, and any other value is refused with `CAD_SCHEMA` at `/face_geometry` before the worker runs), and with it each
face-table row of a plane, cylinder, cone or sphere in a part or an assembly reply carries `geometry` in the body's
coordinates: a plane `{"point_mm", "normal"}` (the face's outward unit normal), a cylinder
`{"axis_point_mm", "axis", "radius_mm"}`, a cone `{"axis_point_mm", "axis", "half_angle_deg"}` (its axis point the
apex, as version 13 gives it), a sphere `{"center_mm", "radius_mm"}`; a row of any other face has no `geometry`. An assembly row keeps its
`geometry` and `placed_geometry` as version 13 gives them, and gains `radius_mm` in both for a cylinder,
`half_angle_deg` for a cone and the sphere's geometry in both. A sphere's row thus has a `geometry` with
neither `normal` nor `axis`: the assembly constraint diagnostics read it as a face of no usable form, as they read
any other surface, which matters only where a constraint names a sphere face. Part and assembly rows give the same numbers for the
same face. Without the option nothing changes: no recorded reply differs by a byte. The option is not
part of the document and enters no mesh key.

**Import preview (planned, Q11).** No request of its own: `--step-list` and `--iges-list` take an optional
request key `"preview": true`, off by default. With it, each listed solid also carries a coarse preview
mesh (the kernel's triangulation at a chord tolerance of 1/200 of the solid's bounding-box diagonal) and
`open_edge_count`, so Studio can show a solid before it is imported. The form of the preview mesh is fixed
with its implementation; the worker does not implement it yet.

## 11. Compatibility

- **Reading.** Readers accept versions 1 to 16. A version 15 file is checked against the version 15 grammar
  first, then upgraded: `version` becomes 16. Nothing else changes.
- **Saving** writes version 16. An upgraded file replays with the same measures, references, conditions and
  mesh keys as the original.
- **Second-order elements.** A study without `element_order`, or with 1, runs and records as in
  version 15 bit for bit; section 15 gives the rest.
- **Records.** A run of a version 16 document that uses none of the new features gives the records of
  version 15 bit for bit apart from the embedded document's `version`, and apart from a structural record whose
  surface splits a node at a bonded contact's rim into one vertex per body, each with its own body's stress
  (version 11 section 10, `analysis_adapter` 3; the user's decision). A run that uses them embeds its
  document; the record versions are unchanged (the coordinator's decision, Q8).
- **A face with no triangle.** A face of the model with an exposed area can get no triangle of the mesh: the
  mesher can leave a very small face without one (NIST FTC-11, AP242 edition 2, face 1227). A record's
  per-face totals still name such a face with 0: `values.outward_w` of a heat result (steady, transient, and the
  heat of a thermo-structural or Joule run) in W, and `values.outward_a` of an electric result (an electric run and
  the electric part of a Joule run) in A. `field.boundary_faces` and `surface`, which hold the mesh's faces, leave
  it out. Version 6 section 13's rule that `field.boundary_faces` has exactly the keys of `outward_w`, and the same
  rule for `outward_a`, is relaxed for these faces only: a reader accepts such a key that `field.boundary_faces`
  lacks when its value is exactly 0 (in a record of several times, at every time), and refuses the record
  otherwise. The server's records are unchanged. A condition on such a face would act on nothing, so a run is
  refused after meshing and before the solve with `CAD_MESH_UNSUPPORTED` `no_triangle`,
  `params` `{"reason", "face", "condition"}`: the first condition the run solves with, in the document's order, that has a face with no
  triangle, and that face. The conditions checked are those of the parts the run solves (electric: `potential`,
  `current`; heat: `fixed_temperature`, `heat_flux`, `convection`; structure: `fixed`, `displacement`,
  `symmetry`, `pressure`, `force`), on the steady heat route and every study run, at element order 1 and 2. The
  message says what to do: take the face out of the condition, or mesh with a smaller size.
- **An assembly's file texts.** The 128 KiB of a document without its texts leaves out every part definition's
  file text, as a part document's own, and the 10 MiB of version 7 section 3 holds for all of them together; the
  server's time limit counts them all, and so does the limit the worker gives its own steps (section 5.2), so both
  stop a request at the same time. Readers before this counted a part definition's text in the 128 KiB, so an
  assembly whose part imported a file of more than about 128 KiB was refused `CAD_SIZE`, and checked 10 MiB per part
  definition.
- **Older Studio builds** read at most version 15 and refuse version 16 with `CAD_VERSION_NEWER`.
- **Freezing.** A document version freezes when the first release whose Studio writes it is published; a key
  or command that lands on main after that belongs to the next version.
- **A tilted plane left inexact by its neighbours (amends version 7 section 8).** A planar face that version 7 puts
  on its lattice but whose own points no longer lie in one plane by the exact orientation test once its neighbours'
  points are placed is given as the locked triangles of its own boundary points, joined in its plane, with no
  interior point. It is listed in `curved` as a plane sampled into triangles (surface `plane`, sampling `projection`),
  `deviation_mm` the largest distance of its points from the kernel's exact plane, and the area and volume checks use it as version 7 says. Without an exact
  plane the face is refused `surface` as before. The mesher cannot refine those triangles, so the elements next to
  such a face can be larger than the size there. Measured on NIST CTC-01 (AP242 rd) face 398 at h 7 mm: it meshes,
  the volume within 0.015 %.
- **A plane laid on its lattice late (amends version 7 section 8).** A tilted planar face that goes on its lattice
  late, after a neighbour's refinement has moved its samples off exact coplanarity, first samples each of its
  straight edges that nothing has sampled yet (no triangle has a side on it, it bounds no piece with kernel
  triangles, and no other body's edge lies along it): to the size, or, on a face narrower than the size, to the
  face's width (the largest distance of its boundary from the edge's line). Before, such an edge was left whole and
  the lattice was refined into needles from its two ends. Measured on NIST FTC-07 (AP242 rd) face 730 and STC-07
  (AP242 e3) face 8528 at their registered sizes: 5,472 triangles with a smallest angle of 0.005° become 582 with
  11.0°. This does not by itself make those parts mesh.
- **Where a curved face's points lie (amends version 9 section 7).** A sample point always lies on the face's own
  surface as the worker reads it (a spline the kernel reads as an analytic surface within the curve tolerance is
  that surface; otherwise the file's spline), and `deviation_mm` is measured from that surface. A shape the kernel
  recognises loosely, or one the worker fits, decides only how the points are laid out, never where they lie. The
  two bullets that follow are the two cases. Likewise a side counts as straight, for the rules of this section that
  take straight sides (a plane laid on its lattice late, a narrow planar face), when every sample of it lies on its
  chord, whatever curve the file stores.
- **A torus the kernel fits loosely (amends version 9 section 7).** The kernel reads a B-spline face as a torus
  when a torus lies within 1e-4 of the body's size of the face (checked on a 4 × 4 grid of the face, up to five
  times that), so the torus can lie farther from the face than a request's curve tolerance. A face whose spline the
  kernel gives as a torus, and whose kernel tessellation has a point farther from that torus than the request's
  curve tolerance, is sampled on its spline, as a free-form face is: `curved` lists it with surface `torus`, the
  face table's kind (version 5 section 7), and sampling `projection`, `deviation_mm` measured from the spline. A
  face whose torus lies within the tolerance keeps its torus sampling. Measured on NIST CTC-02 (AP242 e2): the torus
  of faces 2893 and 2895 (major radius 0.4386 mm, minor 7.975 mm) lies up to 0.1308 mm from the spline, where a
  least-squares torus would lie within 0.0163 mm; with this rule the part meshes at h 116.7, 58.4 and 29.2 mm, face
  2893's deviation 0.092 mm. Of the 42 corpus documents with a PLC at their middle size only this one changes; nine
  others with tori held by splines are byte for byte as before (largest distance 0.029 mm).
- **A narrow free-form band shaped as a cylinder (amends version 9 section 7).** A free-form face is laid out on the
  lattice of a cylinder fitted to its points (the axis along their largest principal direction, the circle across it
  by least squares) when all five hold: it is narrower than an eighth of the size (its width twice its kernel
  triangles' area over its boundary's length); it is longer than the size; one of its kernel triangles has an angle
  below 1.5°; every point of its kernel triangles and of its boundary lies within 0.01 of the curve tolerance of the
  fitted cylinder; and the cylinder's radius is at most ten widths. Each point of that lattice is then put on the
  face's own surface: `curved` lists the face with surface `other` and sampling `lattice`, `deviation_mm` measured
  from the face, and its edges are sampled at the lattice's step. Any other free-form face is sampled as before.
  Without the rule such a band, a fillet stored as a B-spline, is laid out by the version 6 sampling in needles.
  Measured on a 232.166 mm loft of NIST FTC-07's face 730 profile with a fillet of radius 0.15 mm (a loft makes every
  face a B-spline), at h 20.32 mm: fitted radius 0.150001 mm, residual 0.00056 mm; the fillet's 436 triangles with a
  smallest angle of 0.56° become 5,442 with 22.6°, its deviation 0.0458 mm both times; the part meshes, its volume
  within 0.13 % of the kernel's. With a fillet of radius 0.4318 mm the kernel's triangles reach 2.66° and the face is
  sampled as before.
- **Mesh key.** The features of sections 5 and 6 are part of the geometry, so they enter the mesh key as
  every feature does, and so do an import's `surfaces` (section 4.8) and `unplaced` (section 4.2.3), which change
  the geometry; `name`, `appearance` and an instance's `source` do not.
- **Assemblies from a file** (section 4.2). An assembly's own `files`, an instance's `source` and an import's
  `unplaced` are version 16 keys, each taken from one constant per reader (freezing, above); a version 15
  document with any of them is refused with `CAD_SCHEMA` at its path.

## 12. Registered cases

The acceptance cases of stage 8 were registered before implementation, against this page, in a corpus of
their own (`tests/simcase/cad_cleanup_cases.json`). Each case names its independent reference (an exact volume,
area or count from the file's construction, or a closed form for the analysis after clean-up). The families:

- **IA**: STEP assemblies (section 4.2). No file of the 49 public STEP files of the corpus holds an
  assembly, so every case is a hand-made file whose transforms are written independently of the worker, from
  explicit matrices; the tolerances are those of an exact construction read back, with the model size the diagonal
  of the whole assembly's placed bounding box. Two public assemblies check product identity on real files beside
  them: NIST's AM Bench plate layout (AMB2022-01, public domain, 3 products and 7 occurrences, one level; PA1, fetched
  and not stored) and STEPcode's AS1 (5 products, 18 occurrences, four levels; PA2, a reference only, its file stating
  no licence):
  - **IA1** two levels: a root places a sub-assembly, rotated, that places one part twice, beside a second part:
    2 part definitions, 3 instances; each `placement` against the composition done by hand (translation within
    1e-9 of the model size, every entry of the rotation matrix within 1e-12); each instance's placed bounding box
    against the listing's placed solid within 1e-9 of the model size; each part definition's own bounding box
    against its construction within the same;
  - **IA2** one part placed three times, turned 90° about z, 180° about x and 120° about (1, 1, 1): the first two
    written with axis entries 0 and ±1 and the angle exactly 90 and 180, the third's axis against the unit
    (1, 1, 1)/√3 within 1e-12 and its angle within 1e-12 degrees; the part read once (one import per item in one part
    definition);
  - **IA3** a mirrored placement and **IA4** a scaled one, written as a CARTESIAN_TRANSFORMATION_OPERATOR_3D (an
    axis3 of (0, 0, −1); a `scale` of 2): `CAD_IMPORT` `placement` with the occurrence, the determinant and the scale
    exact (measured: the kernel keeps both, a mirror with axis2 written or left out, determinant −1, and a scale of
    2, determinant 8, columns 2, the placed boxes equal to the hand composition); the same file imports into a part as
    before;
  - **IA5** 65 placements of one box, and 33 products of one box each: `CAD_IMPORT` `assembly_size` with the
    counts, before any part is read;
  - **IA6** names and colours: a usage name of 81 characters cut at 80 at a character boundary (with a Hangul
    character across the cut), an empty name, and a coloured product whose colour reaches every instance;
  - **IA7** the own solid of a root product placed nowhere else, and a solid outside every product: one part
    definition named after the file without its extension, at the identity, each body where the file draws it, the
    root's transform not the identity;
  - **IA8** the text once: two part definitions reading one file of 6 MiB are within the 10 MiB limit, and the
    document holds one copy of the text; it can be generated (padding entities), not stored;
  - **IA9** a replacement by the same file with one occurrence removed and one product renamed: instances kept by
    `source`, the removed one in the notice, the unplaced imports re-pointed (section 4.3);
  - **IA10** an unplaced and a placed import of one solid: two entries of the import cache, two mesh keys
    (worker unit test, no file needed beyond IA1's);
  - **IA11** a sub-assembly with a body of its own, and a product placed at a root and below it: each an instance
    of its product's part definition, placements as in IA1;
  - **IA12** the document size: the generated documents of section 4.2.4 at the limits, refused with `CAD_SIZE`
    when every Hangul name differs, built when none differs;
  - **IA13** deep nesting: one sub-assembly placed under two parents at depth 3 to 4, one part definition per leaf
    product, instance names repeated;
  - **IA14** one product of three solids placed twice: one part definition of three imports in reader order;
  - **IA15** two products of the same geometry and different items stay two part definitions; one product reached
    through two parents stays one;
  - **IA16** an assembly in inches: the document's unit `in`, placements in it exactly (25.4 mm);
  - **IA17** a `source` 32 deep read, 33 deep refused (the reader; the document can be generated);
  - **IA18** to **IA20** a replacement (section 4.3, QA1): an instance not moved takes the new file's placement; one
    moved and moved back counts as not moved; one moved, and one whose `fixed` the user removed, keep theirs and are
    named in the notice.
- **IO**: open shells: the listing's `free_edges`, `largest_gap_mm` and `repairable_at_mm` on shells with
  known gaps, and the import after `repair` at that gap;
- **CR**: `repair` on gaps of known width; `patch_holes` on a missing planar face (exact volume);
- **CD**: `defeature` on a plate with holes of several diameters and fillets of several radii: the faces
  removed, the volume after (exact), and the steady heat of the defeatured plate against the full one;
- **RE**: `enclosure` box, cylinder and sphere: the region's volume exact (enclosure minus bodies), its
  outer face references, a heat or electric run through a bonded region;
- **RC**: `cavity` of a hollow sphere and of a body with two voids (exact volumes);
- **RA**: an enclosure around an assembly (section 6.1, planned): the region's volume, its contact areas, and its
  box from the placed bodies.

## 13. Who changes what

| Part | Changes |
|---|---|
| Contract and readers | this page and its Korean counterpart; the readers (JS, Rust, Python) for version 16, the new keys and features, and the upgrade |
| Worker | the import tree, names and colours; the listing's `tree` and the unplaced import (section 4.2); the open-shell diagnostics; `repair`, `defeature`, `enclosure`, `cavity`; protocol 10's extensions; the measurements of section 7 |
| Server | the protocol 10 check; meshing of region bodies and shared faces; the limits |
| Studio | the import dialog for assemblies and open solids; the assembly built from the listing, `source` and the replacement of section 4.3; the clean-up and region features' forms, their replies and notices |
| Acceptance | the corpus of section 12 |
| IGES survey | IGES coverage (section 4.6) and the test that fixes the restatement order |

## 14. Questions for review

Answered:

- **Q3 (user, 2026-12-22).** Short edges and sliver faces are healed only at the kernel's tolerance scale in
  this version: `short_edge_mm` and `sliver_mm` stay, limited to the body's tolerance (section 5.1).
- **Q5 (user, 2026-12-22).** `merge_faces` is not in this version; it waits for a kernel that exposes a
  face merge, and the pin stays v0.55.0 (section 5.3).
- **Q6 (coordinator).** An instance whose occurrence a new file no longer has is kept with its old geometry
  and reported (section 4.3).
- **Q7 (coordinator).** `cavity` takes one void by index; regions enclosed by several bodies come in a later
  version (section 6.2).
- **Q8 (coordinator).** The record versions are unchanged (section 11).
- **Q13 (user, 2026-12-22, on measurements of public IGES files written by other systems).** In
  this version the worker reads an IGES file at the resolution the file states and repairs no wider gap: a
  part that does not close there is refused as a wide gap is (section 4.6). Reading at a wider resolution
  that the user chooses (an import key such as `tolerance_mm`, at most 0.05 mm, the kernel's limit) is a
  candidate for stage 8c, only with the width used and the change of volume and area reported, since a wider
  resolution can change which faces are read and so the faces conditions name. The worker never widens it on
  its own, and no width above 0.05 mm is offered (it would need another kernel).
- **Q10 (user, 2026-12-22).** Two bodies without contact whose outer faces face each other closer than 0.1
  times the smaller of their mesh sizes are refused before meshing with `CAD_MESH_UNSUPPORTED` `gap`
  (section 9). Models that were meshed before with such a gap are now refused; a gap meant to be there is
  refused too, thin-film and gap elements being out of scope.
- **Q9 (user, 2026-12-22).** Mid-surfaces, virtual topology beyond merging faces, and parametric links to
  other CAD systems are out of scope.
- **Q1 (coordinator, on a survey of the reader).** IGES is read through the kernel's restatement as STEP; a solid
  is named by its 186 DE number and its faces by their 510 DE numbers, in an order a worker test fixes;
  compressed and binary files and a scale other than 1 are refused (section 4.6).
- **Q4 (coordinator, 2026-12-22).** Holes, fillets and chamfers are found by the worker's rules on the
  kernel's face classification, with its public calls only; spline-face features, variable-radius fillets,
  bosses, ribs and slots are out of scope, and features that meet are separate groups. Studio proposes each
  size from the mesh size (by default 0.05 h); the document stores it as an absolute size (section 5.2).
- **Q4a (coordinator, 2026-12-22, on measurements).** Tangency is the kernel's `tangent_joins`
  within 0.5 degrees; a hole is told from a boss by the outward normals of its wall's mesh, with
  `classify_point` at the axis point halfway along the ring where they do not decide. All the groups are
  removed together; where the kernel refuses, every group that cannot be removed is reported in the
  `kernel` refusal (section 5.2).
- **Q2 (coordinator, 2026-12-22, on a classification of the NIST MBE PMI test parts).** The
  listing says of each solid that is not closed whether the file declares it a surface model or gives an
  open solid (`open_kind`); an open solid carries its free-edge count and largest gap, from the worker's
  own pass (section 4.4). The first part is checked on the NIST parts; open solids are checked only on
  hand-made test files, since those parts hold none.
- **Q11 (coordinator, 2026-12-22, on a measurement).** The import preview is an optional key
  `"preview": true` of `--step-list` and `--iges-list`, off by default, not a request of its own: each
  solid then carries a coarse preview mesh and `open_edge_count` (section 10). Planned; a preview costs well
  under the listing's own time.
- **Q14 (user, 2026-12-22, on measurements).** The validity check of a `repair` excuses the
  kernel's tolerance tests #5, #6, #59 and #82 where they fail only on the edges the `repair` sewed and
  their end vertices, with a tolerance at most 4.1 times the gap the kernel reports it closed there, and the
  reply reports it (`tolerance_excused`, `largest_tolerance_mm`); an earlier draft's bound by `gap_mm` is
  dropped (section 5.1). A sewn edge measured above 4.1 times its gap goes back to the user.
- **Q12 (coordinator).** In this version a shell sewn from 144 and 143 surfaces keeps the restated numbers,
  marked `"naming": "translation"`; matching them back to DE numbers waits for measurements on public IGES
  files written by other systems (of the NIST CTC 01–05 parts), in a later version (section 4.6). All five
  of those files read as sewn shells (`"naming": "translation"`).

- **QA1 (coordinator, 2026-12-23).** On replacing an assembly's file, a kept instance whose placement equals the
  old file's takes the new file's placement; one that differs, or whose `fixed` constraint was removed, keeps its own
  and is named in the notice (section 4.3). The file is the only authority on a section 4.2 assembly; keeping every
  old placement would show a stale assembly without a word.

None of these is open; section 15.8 holds the questions of second-order elements.

## 15. Second-order elements in structural studies

**Status: built.** Studio and the CAD worker read the key (section 15.1). The server
solves `structural` and `thermo_structural` studies at 2 on ten-node tetrahedra (sections 15.2 to 15.5),
refuses the combinations of section 15.3 with `CAD_ELEMENT_ORDER` and applies the limits of section 15.6.
Studio's study panel sets the order and shows its counts, notes and refusals. The ten-node VTU and XDMF export and the
summary's `element_order` pair are built (section 15.5), and so are the order 2 counts in Studio's estimate before a
run (section 15.6). The user approved second-order elements for the CAD path on
2026-12-22 ("start with second-order elements"). Version 11 section 8 ("tetrahedra are linear (P1)") still holds for every study without
the key; this section changes it only where `element_order` is 2.

### 15.1 The key

A `structural` or `thermo_structural` study takes an optional `element_order`, the whole number 1 or 2,
after the study's other keys and before `mesh` (version 15 section 5). Absent, it is 1, and the run is the
linear run of versions 11 to 15, unchanged to the bit: same mesh, same solve, same record. Writers leave
it out at 1; readers accept a written 1. One setting serves the whole study: in a `thermo_structural`
study at 2, its own steady heat solve and the elastic solve are both second order (the engine's
`mechanics.thermoelastic3d` solves both stages at the same order). A sweep (version 12) solves every point
at the swept study's order.

Refusals, in the reader, with S the path `/studies/<i>`:

1. `CAD_SCHEMA` at `S/element_order`: the key on another study kind (`transient_heat`, `electric`,
   `joule`, `sweep`), on a document of version 15 or earlier (an unknown key there, as before), a value
   that is not a whole number, or the key out of order;
2. `CAD_RANGE` at `S/element_order`: a whole number other than 1 or 2.

Studio and the worker give the same code and path. Editing (`addStudy`, `editStudy`) takes the key like
any other study field; setting it to 1 removes it. Setting `element_order` to 1, or clearing it, also clears
`element_shape` (section 17.1), unless the same edit gives `element_shape` a value; an edit that leaves
`element_shape` on a study whose `element_order` is not 2 is refused with the reader's `CAD_SCHEMA` at
`S/element_shape`. Changing the kind between `structural` and `thermo_structural` keeps both keys; changing it to
another kind drops them.

### 15.2 Elements

At 2 the run lifts the study's kept mesh, once, to ten-node tetrahedra: the mesh's vertices, then one node
at the midpoint of each edge, in galerkin's order (vertices first; edges (v0 v1), (v1 v2), (v2 v0),
(v0 v3), (v1 v3), (v2 v3)). The edges are **straight**: an edge node lies on the chord between its
vertices, not on the curved face. The mesh, its key, its node split at separated contacts and its sharing
at bonded contacts (version 6 sections 5 and 8) are those of the linear run, so an edge on a bonded
contact has one node, and an edge of a separated pair has one on each side.

**Curved faces.** A curved face is the polygonal face of the mesh at either order. The geometric error of
that face, order h² in the distance to the true surface (version 9 section 7), stays as it is at order 2;
only the field inside each tetrahedron becomes quadratic. Near a curved face the stress therefore does not
converge faster than the geometry allows, and Studio says so where a study at 2 has curved faces that carry
conditions. Curved (isoparametric) elements are not in this version.

### 15.3 What it meets

| Combination | At `element_order` 2 |
|---|---|
| `structural`, one body or bonded bodies | solved |
| separated contacts (version 11) | solved; each side's nodes, corner and edge, are its own |
| `thermo_structural` without `heat` (its own steady heat) | solved; heat and structure both second order |
| `thermo_structural` with `heat` (a `transient_heat` or `joule` study) | refused `CAD_ELEMENT_ORDER` `heat_study`: the named study is solved at order 1 and the engine's transient thermo-elasticity takes order 1 only |
| `coupling.thermoelastic` true (version 14) | refused as above, since it needs a transient heat study |
| a material table (version 14: E(T) or α(T); version 14 has no table of the thermal conductivity) on a body the study reads | refused `CAD_ELEMENT_ORDER` `tables` |
| heat and structure on different meshes (version 15: the resolved `heat_mesh` differs from `mesh`) | refused `CAD_ELEMENT_ORDER` `meshes`: section 9.2's transfer is P1 |
| reuse of a stored stage (stage 7d-2) | `element_order` enters the solve key of each unit it changes (heat and structure) and the factorization key, so an order 1 stage never serves an order 2 run, nor the reverse |

`CAD_ELEMENT_ORDER` (new) is a run-time refusal at `/studies/<i>/element_order`, with `params`
`{"reason", "element_order": 2}`, and with `"study"` (the named heat study's ID) for `heat_study` and
`"bodies"` (the IDs of the bodies with a table) and `"properties"` (the property keys tabled, such as
`"young_modulus"`) for `tables`. It comes after the material checks (version 11 section 9, step 4) and before
the anchor check. One reason is given per refusal: the first that applies, in the order `heat_study`,
`tables`, `meshes` (the coordinator's decision, Q16), so that the server and Studio agree. Studio shows it
before a run, as it shows the other run-time refusals, and the estimate route answers with it. The shared
fixture `tests/simcase/cad_v16_element_order.json` holds a document for each reason and one where two apply,
with the answer both sides give.

**Planned, not promised** (the coordinator's order, Q16): after this section lands, the combinations come in
this order, each once the server has solved it against a reference: material tables (E(T), α(T), and a table of
the thermal conductivity when one exists) at order 2, then the run's steady heat on its own at order 2 (the
heat run without a study, which takes no study key today), then a transient heat study, then the transfer between
different meshes.

### 15.4 The solve

As version 11 section 9 on the ten-node mesh, with these changes:

- **Every node of a face is held.** A support prescribes its components at every vertex and edge node of
  its exposed faces, a symmetry condition its normal component there, and a fixed temperature every vertex
  and edge node of its faces. Holding only the vertices would leave the edge nodes between them free.
- **Loads.** A `pressure` and a `force` are the same tractions as at order 1, integrated with the six-node
  shape functions of each face; the exposed area A of a `force` is the mesh's (the faces are flat), so the
  applied force still sums to F exactly.
- **Thermal strain.** The temperature is the heat solve's value at every ten-node node, so the thermal
  strain varies quadratically inside a tetrahedron, `σ = C(ε − α (T − T_ref) I)` at each quadrature point;
  version 11's mean of the four nodal temperatures applies at order 1 only.
- **The rigid-motion rule** and the other checks before the solve are those of order 1, on the same faces.
- **Solver path.** As at order 1: the iteration first, a body whose supports reach far factored at once,
  and a factorization when the iteration is not accepted. An answer whose ordinary corrections fail the
  acceptance test is first corrected up to three more times from a residual in twice the working precision, under
  the same test ([solver](../galerkin/elasticity3d.md)). A factorization is used only where its memory
  bound is within the run's memory limit: the smaller of the compact model, 145 + 6.269 × 10⁻⁷ n² MB for n
  unknowns (the most compact body measured; about 113,000 unknowns at 8,192 MB), and the referee, 145 + 2.35 ×
  10⁻⁵ MB per estimated factor entry (`simcase.factor_entries_estimate_p2`), or, for the Cholesky factor that solves all
  but thin and small meshes, the count of section 32; the referee runs only where the compact
  model does not fit, in a child limited to 0.3 of the memory limit; a referee stopped at that limit, or failing
  otherwise, means "does not fit" ([support page](cad_support.md)). Otherwise the iteration alone, and a system
  it does not solve is refused (section 15.6). The order 2 iteration is given the run's time left minus 5 s
  (`galerkin.elasticity3d.iteration_time_limit`) and stops as soon as its solve provably cannot end in time;
  where the factorization is allowed it then factors, otherwise the system is unsolved (section 15.6). The engine's factored bound of 76,000 unknowns does not apply on the CAD path.
  Where PyAMG is installed on the server (`galerkin[amg]`, which a `simcase[studio]` install brings except on
  Linux aarch64, Windows ARM64 and Python 3.15, where PyPI has no PyAMG wheel), the iteration is preconditioned with one
  smoothed-aggregation AMG V-cycle in place of the diagonal, which on ten-node tetrahedra is the coarse step of a
  two-level cycle: one block Gauss-Seidel sweep on the ten-node operator before and after a V-cycle of the
  hierarchy built on the first-order operator of the vertices ([3D elasticity](../galerkin/elasticity3d.md));
  which systems are iterated, the factorization and its guard, and the acceptance of the result are the same. Its iteration cap is lower: min(⌈100 n^(1/3)⌉, 2,500)
  in place of ⌈100 n^(1/3)⌉, of which the first solve takes three fifths (at most 1,500), and the budget summed
  over the solve's right-hand sides is that cap × n / 10,000. Accepted AMG solves on the order 2 CAD path took
  204 to 680 iterations in all (18,759 to 973,038 unknowns, two right-hand sides), so a system the AMG
  iteration does not accept is refused within minutes instead of running into the run's time limit. The
  diagonal iteration, the heat solve's iteration and the factorization keep their caps. Since PyAMG is optional, the same document can be
  solved on one server and refused on another: the refusal says which preconditioner was used.
- **Loads not yet checked by the engine.** The engine's order 2 path was checked under thermal strain only;
  the pressure and force loads above are compared with an independent ten-node solve before their
  cases are wired.

### 15.5 Results

The record keeps its kind and version (Q8). Only a study at 2 adds keys, so an order 1 record is unchanged
to the bit:

- `mesh` gains `"element_order": 2` and `"quadratic_nodes"`, the number of edge nodes;
- `solver`, after `mesh`, says what the elastic solve did: `{"preconditioner", "iterations", "factorized"}`, the
  iteration's preconditioner (`"diagonal"` or `"amg"`, `null` when nothing was iterated), its iterations over
  the solve's right-hand sides, and whether a factorization solved the system (galerkin's `solver_path` of its
  elastic result). It gains `memory_stop` only when the run's first solve was stopped at the memory limit and the
  structure was solved again with factorization forbidden: `{"limit_mb", "peak_mb", "mechanism"}`, the fields of
  the memory refusal that first attempt gave (`limit_mb` the study's memory limit, `peak_mb` the stopped solve's
  resident peak or `null`, `mechanism` `"rss_watchdog"`, `"footprint_watchdog"`, `"working_set_watchdog"`,
  `"rlimit_as"`, `"job_object"` or `null`); `factorized` is then `false` and `preconditioner` the second solve's.
  The second solve reuses the import and the mesh and has the run's remaining time as its own limit. It runs only
  when at least 120 s of the run's time limit remain as the first refusal arrives; otherwise the first refusal is
  the answer, its params unchanged, its message followed by " It was not solved again with the iteration alone:
  only {N} s of the run's time remained." (N the whole seconds left, at least 0); a refusal of the second
  solve (such as `unsolved`) is the run's answer. Without the key every record is as before. `solver` gains
  `refinement`, after `factorized` and before `memory_stop`, whose one value `"skipped"` says that the iteration's
  second solve was not run because the imbalance the solution's element stresses leave was at most 1e-13 of the load.
  The tests on the result keep their numbers, but it is one check fewer
  ([what that can hide](../galerkin/elasticity3d.md#the-second-solve-of-a-ten-node-call-refinement)). It appears only on
  such a record, never with `factorized` `true` (a factorization always solves it), so every other record stays as it
  is to the byte. An order 1 record has no `solver`;
- `values` are defined as at order 1, over every node of the ten-node mesh:
  - `reactions_n`: per support, the reaction summed over the held components of every vertex and edge node
    of its faces, each component counting for the first support in document order that holds it, as at
    order 1; they sum to the total reaction;
  - `loads_n`, `force_balance_n`: as at order 1, from the consistent nodal loads;
  - `load_work_j`: `Σ (f_applied + f_reaction) · u` over every node, without a factor ½;
  - `stress_work_j` and `strain_energy_j`: `∫ σ : ε(u) dV` and `½ ∫ σ : ε dV` with galerkin's third-order
    rule (the one of its thermal load and internal force, exact for these degrees), `stress_work_j` being
    `u` times the internal force, so that it equals `load_work_j` and, in a `structural` study, twice the sum of
    `strain_energy_j`, as at order 1;
  - `thermal_force_n` and `thermal_work_j`: `Σ_e Σ_a |∫_e C ε_th · ∇N_a dV|` over the ten shape functions,
    and `Σ_e |∫_e C ε_th : ε dV|`, with the same rule;
  - `overlaps`: over every coincident node of a separated pair, vertex and edge alike;
  - for `thermo_structural`, the heat part's rates per name from every held node, vertex and edge;
  - per body, `max_displacement_mm` over every node (an edge node can move more than the vertices);
    `max_von_mises_pa`, `min_principal_pa` and `max_principal_pa` over the tetrahedra of the stress's
    volume mean in each tetrahedron, the value the fields hold (below). The stress varies inside a
    tetrahedron, and its largest value at a point can exceed the largest mean. The definition is the same at
    order 1 and 2, so the two can be compared (the coordinator's decision, Q15). It is not a nodal peak: at a
    stress concentration it is lower than what a tool reports from stress extrapolated to the nodes. A sweep and
    a comparison with a first-order run read these.
  - per body, **the stress read at the nodes**: `max_von_mises_nodal_pa` and `max_von_mises_nodal_at_mm` right after
    `max_von_mises_pa`, `min_principal_nodal_pa` and `max_principal_nodal_pa` right after `max_principal_pa`. Each of the body's
    elements gives its stress at its own ten nodes; at each node the stress tensors of the body's elements that meet
    there are averaged, each element counting once, and von Mises and the principal stresses are taken of the average.
    Bodies are never mixed, since the stress jumps where two materials are bonded. The largest and smallest are over the vertices
    and the edge nodes, and `max_von_mises_nodal_at_mm` is the place `[x, y, z]` of the first in millimetres, in the
    record's mesh; of equal values the first node in the mesh's order is named.
    On 42 runs whose answer is known (strips in bending, a plate with a hole, a fillet, a tube; straight edges and curved)
    the nodal value was 11.5 % low to 7.3 % high, where `max_von_mises_pa` was 1.4 to 51 % low and never high. In bending it
    was within 1.3 % one thickness from the root with one element through the thickness. At a sharp inner corner, and at the edge
    of a held face (section 26), neither has a final value: the nodal one was 14 to 93 % above the mean on the strips.
    Order 1 has no such values: averaged at the nodes its means are further from the answer.
- **Fields.** `nodes_m` and `tetrahedra` stay the linear mesh's (its N vertices, four per tetrahedron), so a
  reader of order 1 fields reads the first N entries of each node array as before; `displacement_m` and
  `temperature_k` hold every node, the N vertices first, then the E edge nodes; a new field
  `quadratic_edges` (E rows of two vertex indices, in galerkin's order of its `QuadraticMesh3D`) places edge
  node N + k and rebuilds the ten-node tetrahedra. `von_mises_pa` and `principal_stress_pa` stay per
  tetrahedron, from the stress's volume mean. A new field `nodal_stress`, after `principal_stress_pa`, holds the stress
  read at the vertices: `{"nodes", "bodies", "von_mises_pa", "principal_pa"}`, one row for each vertex of each body, inner
  ones too, by body in the order of `region_names` and then by vertex. `nodes` is the vertex and `bodies` the body
  (`<u4`), `von_mises_pa` `<f8`, `principal_pa` three `<f8` a row, largest first. A vertex at a bonded contact has a row in each
  body. Edge nodes have none: the maps are linear between vertices, so a largest at an edge node is in the values only.
  `surface` gains `stress_reading` `"nodal_average"`, after `displacement`, and its `von_mises`, `principal_max`, `principal_min`
  and their ranges are then those rows (`<f4`). Without the key, at order 1 and in a record written before it, they are the
  volume-weighted means of the elements' means, as version 11 section 10 has them. Such an order 2 record has none of the
  nodal keys but, on curved edges, the first two values; it opens as before, and two records are compared by the element means
  where one lacks the nodal stress.
  The VTU and XDMF exports at 2 write ten-node tetrahedra
  (`tetra10`, VTK cell type 24): the points are the N vertices, then the edge midpoints in `quadratic_edges`
  order, so every node's value sits on its own point. With `nodal_stress` they hold the point data
  `von_mises_stress_nodal` (Pa; at an edge's midpoint the mean of its two ends, as the maps read), and a node that several bonded
  bodies share becomes a point of each: the first body in the record's order keeps the node's place, and the others' copies
  follow all nodes, by body and then by node. The Gmsh mesh export keeps the linear mesh. `surface` keeps the vertex values only (the surface, cuts and probes
  read the corner values, linear in each tetrahedron, as Studio's 3D path does at order 2).
- **Checks.** The relations and thresholds of version 11 section 10 hold unchanged (10⁻⁹ of the force and
  work scales). The ratios are measured on the registered order 2 cases before they are wired; if a
  ratio exceeds 10⁻⁹ there, the threshold comes back to the coordinator with the measurements, and it is
  not changed here. At order 1 a run may be corrected once before it is refused: a solution whose force or
  work check fails is solved again with galerkin's correction against the residual of its element stresses
  (`correction=True`: the second solve order 2 takes, which it skips where the imbalance is already below 10⁻¹³ of
  the load, above; an order 2 solution that then fails is refused, not corrected again), every value and field is
  taken from the corrected solution,
  and the same checks are made at the same 10⁻⁹; a run that still fails is refused with `CAD_STRUCTURE`
  `balance` as before. A solution that passes is not solved again and keeps its bits, and the record adds no
  key. Thin parts and nearly incompressible ones need it: a cantilever 50 × 10 × 1 mm at Poisson's ratio 0.49,
  h 0.5 and 0.4 mm, left 1.35·10⁻⁹ and 1.93·10⁻⁹ of the work (the residual of one factorization, about
  10⁻⁸ of the load where |K||u|/|f| is 5·10⁷), and the corrected solutions about 10⁻¹⁵; the same plate at 0.3 left
  3.09·10⁻⁹ under its own weight alone at h 0.5 mm, and 1.27·10⁻⁹ heated by 100 K through its thickness at
  h 0.25 mm. How far a first solution's rounding goes depends on the machine's BLAS kernel, so a run may be corrected
  on one machine and not on another; both answers pass the same checks.
- **Summary.** The run's summary (`cadRecordSummary` and `cad_sweep.record_summary`) echoes `element_order`
  as its first pair, `["element_order", n]` without a unit, when the run's study in the record's `document`
  has the key: a written 1 echoes 1, an absent key echoes nothing, so the summaries of existing runs do not
  change. The record adds no key: its `document` holds the study as written, and its `study` stays the
  study's ID.

### 15.6 Size and memory

A ten-node mesh has about 5.5 to 7 times the nodes of its vertices (vertices plus edges; 5.8 to 7.2 on the
order 2 calibration meshes, rising with the mesh's size), and three times as many structural unknowns, so a
model that runs at 1 can be refused at 2. Both are known before meshing:

- **Unknowns.** The estimate of version 12 section 8 gives the expected tetrahedra e (the estimate route's
  top-level `tetrahedra` is not e but version 12's corrected count, 1.86 times it, which its memory model uses;
  the refusal below reports e); at 2 the run
  estimates the structure's unknowns as 2.5 e + 91.81 e^(2/3), at least the counted unknowns of every order 2
  calibration mesh (15 meshes; 1.11 to 1.26 times the count above e = 50,000). An earlier estimate,
  3 (N + (N + T)), was 2.2 to 2.7 times too high on large meshes and 0.91 times the count on the coarsest. The
  heat solve has one unknown per node, a third of the structure's, and no estimate or limit of its own: the
  structure's binds first. Above 820,000 displacement unknowns, the engine's bound at order 2 (`mechanics.thermoelastic3d`,
  Limitations), the run is refused before meshing with `CAD_MESH_LIMIT` `reason` `unknowns`, `params`
  `{"reason", "estimate", "limit", "element_order", "tetrahedra", "volume_tetrahedra"}` (`tetrahedra` the
  expected tetrahedra e rounded up, `volume_tetrahedra` the estimate's volume term 4.734 Σ V_b / s_b³ at the
  target sizes rounded up; where the first is much larger than the second, thin walls, graded surfaces or local
  sizes set the mesh, and a larger mesh size barely lowers the unknowns; the reply's `graded_share` of section 21
  says whether those are curved surfaces or thin walls, which a larger size does lower), and after meshing with `CAD_RESULT_LIMIT` `reason`
  `unknowns` when the counted unknowns exceed it. The number is provisional: it is the engine's bound, and
  the user has not decided it.
- **Memory and time.** The models of version 12 section 8, fitted separately for order 2 by its rule (the
  largest excess over the base per 1000 tetrahedra, over runs above 5000) from 33 measured order 2 runs
  (`tests/simcase/data/cad_memory_calibration_p2.json`). Memory is the larger of the order 2 base, 190 MB, plus
  23.969 MB per 1000 tetrahedra for the structure (20.759 MB for a `thermo_structural` study's own heat solve)
  and the factorization's model of section 15.4 on that base, at most the limit. The base: a multi-body chip
  package of 1,531 tetrahedra peaked at 199.7 MB, 168 MB above its slope, plus the 22 MB CI's runner measures
  above the calibration's processor, rounded up to 5 MB. The structure's 23.969 is the largest need of the runs
  that the two-level AMG cycle solved, in a set of 54 (`tests/simcase/data/cad_order2_two_level.json`: 36 on generated parts, 18 on public
  parts up to 162,160 tetrahedra; the public ones reach 20.3 to 24.0), and covers the 20.522 that the runs without
  PyAMG need. Before meshing, the structure's memory counts at most 820,000 / 3.88 = 211,340 tetrahedra, more than
  any mesh within the unknowns' limit holds (269 meshes have at least 4.25 unknowns per tetrahedron, and one of 27
  tetrahedra per vertex 3.89): the estimate's factor of 1.86 would otherwise refuse for memory meshes that fit. Every run of the calibration and of
  `tests/simcase/data/cad_memory_route_p2.json` (public parts and the package, straight and curved) is then at
  most 0.90 of its estimate. Before meshing, a curved study (section 17) expects 1.11 times the tetrahedra of
  the straight study on the same part and size, and the unknowns, memory and time that follow from them: its mesh
  splits elements with two faces on one round face (35 meshes; largest 827-9999-907 at D/15, 2,451 against 2,221,
  1.104; the ratio is largest on small meshes, and the other parts measured 1.000 to 1.016). Where PyAMG loads, the advice (`memory_iterative_mb`, `memory_advice_mb`, and
  `memory_factor_mb` through its larger of the two) also counts the AMG hierarchy of an order 2 structure: 190 MB
  plus 36 MB per 1000 tetrahedra, at which every accepted AMG run measured is at most 0.90 of it
  (`tests/simcase/data/cad_memory_amg_p2.json`, straight and curved; the closest a multi-body chip package). The
  refusing `memory_mb` keeps the line above. Alone the AMG line would reach the default 8,192 MB at about 222,300
  tetrahedra, past the 820,000-unknown limit, which comes at about 179,000 (4.57 unknowns per tetrahedron
  measured on a bimetal cantilever; compact parts reach it sooner). Under a lower limit the refusing line can lie
  below what an AMG run needs: at 2,048 MB from 51,600 tetrahedra (a 56,023-tetrahedron beam peaked at 1,658 to
  1,732 MB) and at 4,096 MB from 108,500 (a 112,416-tetrahedron cantilever at 3,282 MB). Such runs are not refused
  for it; the watchdog and the second solve of section 15.4 cover one that outgrows the limit. Time is 3.801 s per
  1000 tetrahedra for the structure where PyAMG loads and 4.925 s where it does not, and 0.665 s for the own heat
  solve. 3.801 is the largest of that set but for one repeat; the generated parts reach 2.182 and the public parts of
  over 100,000 tetrahedra need 1.9 to 3.8, as their iterations differ (50 to 643 in all), so it cannot be read
  from the generated parts alone. The repeat took 619 s against 510 s, 12 % above this line: a spread of about 20 %
  between runs is not in the number. A computer with fewer cores can take longer: two of the parts took 396 and
  433 s on four cores, and 509 to 566 and 612 to 639 s on one. At order 1 the
  memory coefficients are unchanged, and the time's are 0.379 s for the structure (0.282 in version 12) and 0.298 s
  for steady heat (0.169): the largest of 30 public parts of up to 402,249 tetrahedra, each measured alone on four
  cores (`tests/simcase/data/cad_time_public_parts.json`); the small parts they were fitted on before need less. No
  part's estimate reaches the 900 s of the warning. The longest
  first-order structures are NIST FTC-07's, 81 s, and STC-07's, 103 s (545 and 622 s before a system whose iteration
  stalls was factored, by Cholesky fronts). Transient heat and electric keep the values of the small parts. The memory limit and its refusals are version 12's.
- **A system that is not solved.** Where the iteration is not accepted and a factorization would not fit the
  memory limit (section 15.4), the run is refused with `CAD_STRUCTURE` `reason` `unsolved`, `params`
  `{"reason", "unknowns", "factor_mb", "limit_mb", "preconditioner", "element_order"}` (`factor_mb` the
  factorization's bound of section 15.4, `limit_mb` the run's memory limit, `preconditioner` `"amg"` or
  `"diagonal"`), then, where the referee ran, `factor_check` (`"referee"`, `"referee_capped"` or
  `"referee_failed"`) and, for a referee that failed, `factor_check_reason`. The message: "The elastic system
  of {n} second-order unknowns was not solved: its iteration ({preconditioner} preconditioner) was not
  accepted, and factoring it would need about {factor_mb} MB, over the {limit_mb} MB limit. Use a larger mesh
  size or element order 1, or remove small features that keep the mesh fine; a model whose factorization fits
  the {limit_mb} MB limit is factored instead." With the diagonal preconditioner its last sentence ends "…is
  factored instead; installing PyAMG (galerkin[amg]) on the server may also solve it." A capped referee's
  message says "factoring it would need more than the {limit_mb} MB limit", a failed one's "the check of its
  factorization's memory failed ({reason}), so it was not factored". After a memory stop (section 15.4: the first
  solve began the factorization and the memory limit stopped it, so the second solve iterates alone) `factor_check`
  is `"memory_stop"`, `factor_mb` is the limit the factorization was stopped at (it needed more), and the message
  says what happened: "The elastic system of {n} second-order unknowns was not solved: its factorization was
  stopped at the {limit_mb} MB memory limit, and its iteration ({preconditioner} preconditioner) alone was not
  accepted." followed by the advice above. It never compares the compact bound with the limit, which can lie
  under it there.
- **An iteration stopped for time.** Where the order 2 iteration stops because it cannot finish within the run's
  time (section 15.4) and the factorization is not allowed, the refusal is the same `unsolved`, its `params` adding,
  before `factor_check`, `stopped` `"time"`, `elapsed_s` and `at_least_s` (seconds to one decimal: the time the
  iteration ran, and a lower bound on its solve's whole time from its start) and `iterations`. The message: "The
  elastic system of {n} second-order unknowns was not solved: its iteration ({preconditioner} preconditioner)
  would not finish within the run's time: after {k} iterations in {e} s it needed at least {b} s." (after a
  memory stop, "its factorization was stopped at the {limit_mb} MB memory limit, and its iteration…") followed by
  the advice above, and, only where `factor_check` is absent or `"referee"` and the machine's physical memory holds
  `factor_mb` (a memory the server cannot read, as on Windows, does not), " With a memory limit of at least
  {factor_mb} MB (the server's `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`) it would be factored instead." Nothing changes in
  records or at order 1.
- The estimate route answers with the order 2 counts (`element_order`, `quadratic_nodes`, `unknowns` and
  `limits.unknowns`); `quadratic_nodes` is then max(0, ⌈unknowns / 3 − N⌉), N the estimated nodes. While the
  structure's solver path is open (at order 1 when its free unknowns from above exceed 10,000; at order 2
  always, since the factorization of section 15.4 runs wherever its check fits the limit, which only the mesh
  decides), the estimate also gives `memory_iterative_mb` and `memory_factor_mb`, the advice of each path
  rounded up as `memory_advice_mb` is, right after it; `memory_advice_mb` is the larger of the two. At order 2
  the factorization's memory is its model of section 15.4 at most the memory limit: where the model is above
  the limit, `memory_factor_mb` equals `limits.memory_mb` and means "up to the limit": the run factors only
  where its check fits, and may then use as much as that or much less (an imported part of 215,313 unknowns:
  29 GB by the model, 1,742 MB measured). A reader shows it as such, beside `memory_iterative_mb`, the memory
  when the iteration is accepted. That term never refuses: `memory_mb` exceeds the limit only by the structure's
  line, as before. Otherwise neither key is given, and every
  existing key keeps its value. Studio's study panel shows the ratio before a mesh and the unknowns after one. Its
  estimate before a run of a study at `element_order` 2 shows the route's order 2 counts (`unknowns`,
  `quadratic_nodes`, `limits.unknowns`) and each solver path's memory, and beside them the route's answer for the same
  study at order 1 (its memory and time, or that it would be refused too), asked of the route with that study's
  `element_order` and `element_shape` left out and the document unchanged. Where the order 2 run is refused
  `CAD_MESH_LIMIT` and the order 1 run is not, Studio offers to solve at order 1: one edit, `element_order` 1, undone
  in one step, which also clears `element_shape` (section 15.1). The refusal's code and words are unchanged, and
  every figure shown is the route's.

### 15.7 Who changes what

| Part | Changes |
|---|---|
| Contract and readers | this section; the readers: the key and its refusals in Studio, the worker's reader and Python, alike |
| Server | the lift, the solve, the record keys, the checks' measurements, the size estimate and memory model, `CAD_ELEMENT_ORDER` |
| Studio | the study panel's setting, the notes on curved faces and element means, the estimate before a run |
| Acceptance | the registered cases, before they run: closed forms the linear run misses (a bending strip, a cantilever), a heat-stress layered box, an assembly with a bonded and a separated contact |
| Independent comparison | the comparison with an independent code on the same ten-node mesh |

### 15.8 Questions for review

Answered by the coordinator:

- **Q15 (stress maximum).** Element volume means, at order 1 and 2 alike, stated as not a nodal peak. Since then order 2
  also gives the stress read at the nodes, and its maps show it (section 15.5; a maintainer decision of 2026-12-25).
- **Q16 (refused combinations).** One reason per refusal, `heat_study`, then `tables`, then `meshes`, with
  shared fixtures; the planned order of section 15.3 (section 15.3).
- **Thresholds.** The 10⁻⁹ thresholds stay; a ratio above them goes to the coordinator with the
  measurement (section 15.5).

## 16. Condition amounts on the mesh

**Status: built.** The server computes the amounts and Studio shows them beside a run's results where `differs` is
true. A curved face is meshed as
flat triangles whose vertices lie on the face (version 9 section 7), so the mesh's area of a curved face,
and its volume of a curved body, are usually smaller than the geometry's (larger where a hole's circle, meshed
inside its circle, leaves more face or volume around it). A condition given per area or per volume
then applies a different amount from the one the user meant: a round end face of 8 segments gets about 90 %. The
solve does not change, and neither does the record: the server states, beside it, the amount meant and the
amount applied.

- **Where.** The server computes `amounts` from the document, the mesh and the exact areas and volumes, and
  returns it beside the record; it is never stored in the record, so a record's bytes, kind and version are as
  before (section 11, Q8). A finished run answers `GET /api/model3d/cad/runs/<id>` with
  `{"ok", "status": "done", "record", "amounts"}`, and the direct route `POST /api/model3d/cad/heat` with
  `{"ok", "record", "amounts"}`. A stored record is asked at `POST /api/model3d/cad/amounts` with
  `{"record"}`, answered `{"ok": true, "amounts"}`: the server replays the record's document for the exact
  areas, passes on that replay's refusal, refuses a record that is not a CAD record with `CAD_EXPORT` `kind`,
  and answers `null` for a record without its mesh (`maps` `"not kept"`) and for a sweep. Both ways compute
  alike. Where the computation fails, the server logs it and answers without `amounts`, so a finished solve
  is never lost. Its shape is
  `{"conditions": {<id>: entry}, "bodies": {<id>: entry}, "net_force": {<id>: entry}}`, each
  entry `{"quantity", "asked", "applied", "differs"}`. `asked` is the amount the condition gives on the exact
  geometry, `applied` the amount the mesh applies, and `differs` is true where they differ by more than 1 % of
  `asked`.
- **What is counted.** `quantity` is `"heat_w"` for a heat flux condition (the flux times the face's exact area
  and the mesh's) and a body's heat generation (its density times the body's exact volume and the mesh's);
  `"area_mm2"` for a convection condition, whose heat depends on the result, so its area alone; `"force_n"` for a
  pressure, the sum of p·A over its plane faces only. A pressure on a curved face pushes with p times the face's
  vector area, which a polygonal face keeps between opposite vertices, so comparing areas would report a loss that
  is not there: in `conditions`, a pressure on plane and curved faces lists the counted faces in `"faces"`, and one
  on curved faces only has no entry. Its curved faces are compared in `net_force` (below). A total force, a fixed
  temperature, a displacement and a potential have no entry.
- **Pressure on curved faces** (`net_force`). A pressure pushes on a face with −p∫n dA, n the body's outward normal,
  and the mesh with −p times the sum of its triangles' vector areas, which is the run's `loads_n/<id>` where all the
  pressure's faces are curved. The integral depends only on the face's boundary (½∮x×dx), so the mesh differs only
  where it cuts a curved rim into chords: a sphere's cap or a cone's side whose base circle is an n-gon pushes along
  its axis with the n-gon's area, 90 % at 8 pieces; a cylinder's side, whose straight rims are kept, and a closed face
  (a whole sphere or torus) push as asked. For each pressure with a curved face, `net_force` has one entry over its
  curved faces only, `{"quantity": "force_n", "asked", "applied", "off", "gross", "differs", "faces"}`: `asked` and
  `applied` the sizes of the exact and the meshed force vectors in N, `off` the size of their difference (so a force
  turned aside counts too), `gross` p times the faces' exact area (the force if every part pushed the same way),
  `faces` the curved faces counted, in the condition's order; `asked_vector` and `applied_vector` the two forces in N
  along the model's axes, the way the pressure pushes (−p∫n dA), so that a reader can tell a force turned aside from
  one that is smaller. `differs` is true where `off` is more than 1 % of the larger of `asked` and a floor, 10 % of
  `gross`: the floor keeps a force near zero, on a closed or symmetric face, from giving large shares of nothing, so
  such a face is marked where the mesh pushes with more than 0.1 % of `gross` that was not asked (a cylinder's whole
  side whose two rims are cut into unlike numbers of pieces).
  `off_of` names what a share of `off` is taken of: `"asked"` where `asked` is at least the floor, else `"gross"`.
  The exact vector area is the worker's `vector_area_mm2` of each face (section 10): half the integral of x × dx
  round the face's loops, exact on straight edges and to 1e-13 of the edge's largest |x|² on curved ones (the chord
  sums of 1, 2, 4, ... steps, extrapolated), with the sign of the body's outward normal: each face takes the sign of
  its own triangles in the kernel's display mesh, whose way is checked once per body by the kernel's exact point
  classification on either side of a plane face. It is left out where an edge's sums do not agree by 4,096 chords,
  where a face and its display triangles disagree, or where no plane face tells the display mesh's
  way (a body with no plane face, a ball or a ring, has none: its curved pressures read `no_exact`); no sign or value
  is guessed. The integral follows the face's edges, and so does the mesh,
  whose boundary is the edges' samples: the two compare one boundary. On an imported face whose edges lie off its
  surface the integral could differ from the face's own vector area; on 34 public parts (5,002 curved faces) no such
  face was found: the largest distance of a face's edges from it, times its perimeter, stayed under 1 % of its area on
  every curved face of 30 of them and of NIST STC-07 and CTC-02 `rc`, the distance taken as the kernel's closest-point
  distance of each edge's points at a quarter, a half and three quarters (on STC-07 and CTC-02 `rc` only where the
  edges' stated tolerances did not already bound it); on NIST CTC-05 `rd`'s 146 curved faces it was at most 7e-13 mm.
  NIST CTC-02 AP242 and CTC-04 AP242 and `rd` ran out of time before they were measured. Measured on every curved
  face, it made the largest replies several times slower, so the worker does not measure it. The faces of a closed
  body add up to nothing (to 1e-11 mm² on NIST CTC-01).
  Where a face has none, `asked`, `off` and `differs` are `null` with `"reason": "no_exact"`, and the server does not
  put an estimate in its place; where a touching body covers part of a face (the covered part's vector area is not
  known), they are `null` with `"reason": "partly_covered"`. Edges that follow the round faces (section 17) are
  counted by the curved triangles' vector areas, by the rule their areas use. The pressure's plane faces stay in
  `conditions`, unchanged.
- **Faces in a contact.** Where a condition's face is partly covered by a touching body, the amount meant is
  taken over the face's exact exposed area (`exposed_area_mm2`, version 6). Only where the worker could not
  compute the contact of the touching pair (its `area_mm2` is `null`) are `asked` and `differs` `null`, with
  `"reason": "partly_covered"`; such a pair is refused for meshing (`contact`), so this is rare.
- **Several meshes** (version 15): a thermal condition is counted on the heat mesh and a load on the structure's
  mesh, in one table.
- **Nothing to count.** A run with no entry has no `amounts` key. A run whose only counted condition is a pressure on
  curved faces has `amounts` with `net_force` alone, where before it had none.

## 17. Curved second-order elements

**Status: built; the key is opt-in.** The readers take `element_shape`, the worker gives `edge_points`, the
mesher prepares the mesh, and the server places the nodes and writes the record keys below. The user decided on
2026-12-23 to develop second-order elements whose edges follow the CAD's round faces. Straight edges stay the default
until measured results have been shown to the user. This section is new surface on the first unreleased document version: it
belongs to version 16 while version 16 is unreleased, and moves unchanged to version 17 if version 16 is released
first. Each reader takes the version of the key below from one constant, so the move changes that constant and the
section's place, not its text.

### 17.1 The key

A `structural` or `thermo_structural` study with `"element_order": 2` may carry `"element_shape": "curved"`, right
after `element_order`. Absent, the edges are straight, as in section 15; `"straight"` is not written. The key on a
study without `"element_order": 2`, or any other value, is refused with `CAD_SCHEMA` at
`/studies/<i>/element_shape`; in a document of a version before the key's, it is an unknown key. A study with the key
does not share its mesh with a straight one. Its PLC carries `edge_points` (section 17.2), so its mesh key differs,
and the mesh is prepared for curved edges in two steps. A triangle that the mesher put on
a flat face and that would turn over beside a round edge is cut anew, by the other diagonal or with a point in the
face. Then the elements whose two skin triangles would open flat along their common edge are split by a point inside
them. The triangles on round faces, the locked ones of thin walls, the mesher's points and the numbering of the PLC's
points stay as they are; the added points come after them. Without `edge_points` the mesh is byte for byte today's.
The mesh's `stats` gain, after version 9's `flat_removed` and in this order, each only where it happened:
`curved_split` `{"nodes", "left"}`, the points added inside and the tetrahedra that could not be split, and
`curved_unfolded` `{"flips", "nodes", "left"}`, the diagonals changed, the points added on flat faces and the
triangles that still fold. The edge nodes are then placed on the curved geometry (section 17.3).

### 17.2 The worker's edge points

The replay for meshing takes the option `--edge-points` beside `--plc`. Without it, the reply is byte for byte the
same as today. With it, the reply's `plc` (still version 2) gains one key, `edge_points`, written after `curved`:

```json
"edge_points": [[0, 4, [1.25, 0.0, 3.5]], [0, 7, null]]
```

- **Which edges.** Every edge of a locked facet (the triangles of a face that is not planar, and of a contact area on
  a curved surface; [version 6 section 8](cad_document_v6.md)), and every segment of a curved model edge's samples
  that only planar facets use (a circle that bounds or splits a planar face), each once, as `[a, b, point]` with
  `a < b` its two PLC vertex indices, the list sorted by `a`, then `b`. The PLC shares a vertex between the faces and bodies that touch at it, so an edge
  of a contact area, bonded or separated, has one entry, and both sides of it get the same point.
- **Which point.** The point of the exact geometry nearest the edge's chord midpoint: when the edge is a segment
  of a model edge's samples, on that edge's curve (the kernel's curve projection); else on the surface of the face
  the facet belongs to (its surface projection). An edge between two faces is always such a segment; a contact
  area's facets lie on the same surface on both sides. The point is in millimetres, written with the full precision
  of `vertices_mm`, and it projects onto itself within 1e-9 mm (the distance between the point and its own projection
  onto that curve or surface). The reply with the option is about twice as long as without it.
- **No point.** `null` where the kernel gives none: its projection fails, or does not reach 1e-9 mm. This
  happens on a face the kernel describes only by its own triangles, whose surface is reached through the kernel's
  face query. The worker does not fall back to the chord midpoint; what to do with such an edge is the server's
  (section 17.3).
- **Naming the face.** A triangle names its CAD face as every facet does: `tags[i]` of [version 6 section 8](cad_document_v6.md) (the
  face's reference, `?<body>/<n>`, or a contact tag `~<a>|<b>`). Locked facets are single triangles, so a mesh
  triangle on a curved face is one locked facet, and its edges are found in `edge_points` by their vertex pair.

### 17.3 Placing the nodes, and the faces left straight

The server places each edge node on the curved geometry and moves the inner vertices near the round faces with
them (a vertex of the skin never moves), then proves every element valid (its Jacobian positive throughout). An
element that cannot be made valid returns its whole face, with its rim, to straight edges, never a single edge;
a face that shares that rim, planar or not, then has straight edges along it. The mesh key names the mesher's mesh;
the record's nodes are the nodes after moving.

The record of a run with the key lists, in `mesh.straight_faces`, every face that has an edge whose middle node
is not at its exact point:

```json
"straight_faces": [{"face": "body3/hole4/sketch3/wall", "kept": "straight", "reason": "fold", "triangles": 12}]
```

- `face` the face's tag as in the PLC; `kept` `"straight"` (the whole face) or `"partly"`; `reason` `"fold"` (an
  element would fold), `"no_point"` (an edge of the face has `null` in `edge_points`), `"eased"` (reserved for edge nodes
  moved only part of the way, with `"partly"`, on a face that carries no condition; this version does not give it)
  or `"rim"` (a
  neighbour's rim went straight, with `"partly"`, also on a planar face); `triangles` the number of the face's skin
  triangles that have such an edge (with `"straight"`, all of them). The list is in PLC tag order and empty when every
  middle node is at its exact point. A record of a study without the key has no `straight_faces`.
- A face in the list that carries a condition is refused rather than solved, whatever its `kept` or `reason`
  (a loaded face of which only the rim went straight too), with `CAD_ELEMENT_SHAPE`, `params`
  `{"faces", "curve_tolerance_mm"}` and no `path`: `faces` its entries of the list, `curve_tolerance_mm` a curve
  tolerance to run with, a quarter of the largest chord gap over the edges of those faces (the ones with a condition),
  to three significant digits (twice as many pieces round each circle); without `curve_tolerance_mm` when one of them
  has the reason `"no_point"`. The message names how many faces with a condition cannot follow the round faces and
  advises the curve tolerance, or straight edges where there is none; Studio words it in English and Korean.

### 17.4 The record's nodes

A record of a run with the key gives, besides the fields of section 15.5:

- `nodes_m` (N, 3): the vertices after moving; the skin's are byte for byte the mesher's.
- `quadratic_edges` (E, 2): as in section 15.5, in the same order.
- `field.edge_nodes_m` (E, 3): the middle node of every edge, in the order of `quadratic_edges`, inner edges included
  (they move too), so that no reader takes an edge's middle as its midpoint. Only in records of a run with the key.
- `mesh.moved` `{"rings", "vertices", "edge_nodes", "least_jacobian"}`: the layers of elements around the round
  faces in which nodes moved (0 to 3), the inner vertices and edge nodes moved, and the least Jacobian left, as a
  ratio to the straight element's: the least of each element's 20 Bernstein coefficients, a proven lower bound,
  always above 0. Where a ring does not make every element valid, the inner nodes of the elements that
  fold are placed one by one; these need not lie in the rings. Where no element folds before the move, the moved
  nodes are kept only if this least value rises with the move; else the inner nodes stay where they were: `rings`,
  `vertices` and `edge_nodes` are 0, and `least_jacobian` is that of the mesh with only the middle nodes of its
  curved edges on the geometry.
- The mesh's JSON (`volume_mesh`) gains `edge_points` `{"edges", "points_m", "round_faces"}`; it is not in the
  record.
- The stress read at the nodes (section 15.5) comes from the elements as they are curved, at the nodes where they are after
  moving. On two registered cases at 12 pieces a circle the largest was 0.2 % high at a plate's hole and 2.0 % low at a
  bracket's fillet, against 7.2 % high and 6.8 % low with straight edges, and 9.1 % and 16.9 % low for `max_von_mises_pa`.
  At 8 pieces a circle, the default, the plate's hole reads 8.3 % low, and 12 pieces are advised.

Key order: in `field`, `edge_nodes_m` comes right after `quadratic_edges`; in `mesh`, after the mesher's `stats` and
section 15.5's `element_order` and `quadratic_nodes`, `moved` and then `straight_faces` (section 17.3), both always
present with the key (`straight_faces` empty when every middle node is at its exact point).

## 18. A study's bodies

**Status: accepted; built: the readers, Studio's edit rule, the worker's contact pairs, the server and Studio's study panel.** Studio's reader and the worker's take the key and give its refusals, and Studio's edits keep the lists (section 18.1). The worker gives the contact pairs with `--contact-pairs` (section 18.2.1). The server solves on the listed bodies at element order 1 and 2 (section 18.2: their own node numbering, contacts with left-out bodies free, anchor groups of listed bodies; section 18.3: the whole model's heat read at the listed nodes and edge nodes). It asks for the contact pairs, so a support or load on a face that left-out bodies cover, wholly or in part, acts on all of that face except the part another listed body covers, and the face is in the record's surface; a symmetry face takes its plane from its paired facets too. It gives the refusals of section 18.4 before meshing (`CAD_STUDY_BODIES` `condition`, a structural condition on faces of listed and left-out bodies), solves coupled heat and structure on one mesh with the thermoelastic term on the listed bodies only (section 18.4), sets aside the structural conditions wholly on left-out bodies, writes the record of section 18.5 (`mesh.solved_tetrahedra`, `values.unused_conditions`), keeps the list in the elastic solve's reuse key only, and estimates as on several meshes (section 18.5). Studio's study panel lists the model's bodies with a box each (every box ticked writes no key), names before the run the structural conditions a study leaves out and a condition the run refuses, and shows the result's bodies and unused conditions and the estimate's share. Not built: a study with the key on several meshes (version 15 section 8), refused with `CAD_STUDY_BODIES` `{"reason": "not_built", "study"}`. The coordinator accepted this section on 2026-12-23, after the
readings of the server, the worker and Studio. It comes from a customer walk: a model with
an air box cannot run a structural study today. The air covers every face of the part, so the part's supports and
loads no longer lie on exposed faces (`CAD_CONDITION_INTERFACE`), and the air has no elastic values
(`CAD_MATERIAL_PROPERTY`). A structural study may therefore name the bodies that take part in its elastic solve. The
mesh, and the heat of a thermo-structural study, stay the whole model's.

### 18.1 The key

A `structural` or `thermo_structural` study takes an optional `bodies`, a list of body identifiers of the model,
after `element_order` and `element_shape` (sections 15.1 and 17.1) and before `mesh` (version 15 section 5).
Absent, every body takes part, so every document of today means what it meant. In an assembly document each entry
is a qualified body, `<instance>:<body>` (version 13 section 6); an instance's bodies are listed one by one.
Writers write the list in the model's body order and leave the key out when it names every body; readers accept a
list that names every body, which solves as without the key. A sweep (version 12) solves every point of a swept
study that carries the key with the same list; `bodies` is not a swept parameter.

An edit that removes a body drops that body's entries from every study's `bodies`, in the same step, in Studio's
editor as in any writer. Such edits are: deleting the feature that makes the body; a `boolean` that consumes it as
a tool; a `defeature` or other feature that leaves fewer bodies; in an assembly, taking out an instance (a study's
list does not keep an instance in use, unlike a condition or a constraint), giving an instance a part definition
with no body of that ID, and a part edit after which the part makes no body of that ID, each for every qualified
entry it removes. An edit that renames a body (a feature's `body` key) renames its entries in place, and says
nothing. A file's replacement keeps the import's body IDs and refuses a file without a solid it had, so in a part
it removes no body; in an assembly it is a part edit. Undo and redo give back each document whole, list included.
Where an edit empties a list, it removes the key, so the study takes every body again, and its notice says so in
words, by the study's name ("Study S now takes every body: the bodies it named are gone"), so that the change is
not missed; where entries go and some stay, the notice names them ("Study S no longer names B, since that body no
longer exists"). A document that still
names a missing body is refused by the reader as below.

Refusals, in the reader, with S the path `/studies/<i>`:

1. `CAD_SCHEMA` at `S/bodies`: the key on another study kind (`transient_heat`, `electric`,
   `joule`, `sweep`), on a document of version 15 or earlier (an unknown key there, as before), a value that is
   not a list, an empty list, or the key out of order;
2. `CAD_SCHEMA` at `S/bodies/<j>`: an entry that is not a string, that names no body of the model, or that repeats
   an earlier entry.

### 18.2 The mesh and the elastic solve

- **The mesh is the whole model's.** The key is not in the mesh key (version 12 section 8), so a heat study and a
  structural study of one model share their mesh. It is in the solve's reuse key (stage 7d2 section 5): two runs
  that differ only in `bodies` share the mesh and the heat and solve the elastic part each.
- **The elastic solve uses the listed bodies' tetrahedra only.** A node that no listed tetrahedron uses carries no
  unknown; at element order 2 the edge nodes likewise (section 15.2).
- **Listed bodies share a node only where listed tetrahedra join them.** The node split is the whole model's (version
  6 section 8), so two bodies each bonded to a third share the nodes of the edge or point where they meet it, though
  not bonded to each other. For the elastic solve such a node is parted when the third body is left out: around each
  node, the listed tetrahedra are grouped by the faces they share (faces inside one body or of a bonded pair, the only
  faces the split leaves shared), and groups that the whole model joins only through faces of left-out tetrahedra
  each take a node of their own. A body's own tetrahedra around a node stay one node. Bodies whose tetrahedra around a
  node no faces join, such as two bonded bodies meeting only at an edge, do not share it: the whole model's split
  already gives each its own node there, since it joins tetrahedra only across faces, and the listed mesh keeps that.
  Where both meet at one node (groups to part there, and another listed group meeting them at that node without
  faces), that other group shares the node of each group to part whose body is bonded to its own (a bonded pair of
  the document's), and a node of its own where none is; bonded to both, it keeps the three joined.
  The copies are numbered after the listed mesh's other nodes; where no node is parted, the listed mesh, its numbering
  and the record are those before this rule. All structural kinds take it (`structural` at either order, curved or
  not, `modes`, and the structure of `thermo_structural` and of the couplings); the heat and the electric parts stay
  on the whole mesh.
- **Exposed faces.** For the elastic solve, a face of a listed body counts as exposed wherever no other listed body
  lies behind it: its exposed part (version 13 section 7) gains the parts it shares with unlisted bodies. Supports,
  symmetry, pressure and force may be placed there. A face shared by two listed bodies is a contact as before,
  bonded or separated as the document's `interfaces` say. This needs the worker: today a contact is one PLC tag
  per pair of bodies, its triangles and its one area for the whole pair (version 6 section 8), so the server cannot
  tell which covered triangles belong to which face. The worker therefore gives, on request, each contact facet its
  pair of faces and each pair of faces its area (section 18.2.1). Every check that
  reads a face's exposed area (the interface refusal, the anchor groups, the symmetry check and the area a total
  force is spread over) then reads, for the study, the area exposed or covered only by unlisted bodies. Whether a
  face is wholly covered for the study is decided by the pairs it lies in, never by comparing a pair's area with
  the face's area, which can differ by a few per cent on a file whose boundaries do not close (3 % on small faces
  of NIST FTC-11): a face with no exposed part is covered for the study when every pair it lies in is with a listed
  body.
- **18.2.1 The worker's contact pairs.** A `--plc` replay with the new option `--contact-pairs` (an extension of
  protocol 10, as `--edge-points`) gives two keys more; without the option neither is written and the reply is byte for byte
  today's. Each `contacts` entry (version 6 section 8) gains `pair_areas_mm2` beside `faces` (the worker writes its keys in sorted order): a list as long as
  `faces`, the area in mm² of the contact between each pair of faces, integrated as `area_mm2` is, the sum of
  the areas of the pieces on that pair, the list summing to `area_mm2` within its precision; where `faces` is empty
  (`area_mm2` `null`) it is empty too. The PLC gains `facet_pairs` beside `tags`: a list as long as `facets`,
  `null` for a facet in no contact, else the index in its contact's `faces` of the pair it lies on. Every contact
  facet lies on one pair, found by the same answer that gives `faces`; a contact facet whose pair is not among them
  is refused as a pair whose contact cannot be computed (`CAD_MESH_UNSUPPORTED` `contact`, version 6 section 8),
  with `params.face` the face it lies on, never written `null` or guessed. A worker that answers but lacks the option is
  refused `CAD_VERSION` `worker_feature` with `feature` `"contact_pairs"` (section 10). The server asks for the option
  for a study with `bodies` only. The keys do not change the mesh and do not enter the mesh key: the server keeps
  them beside the mesh, and carries each contact triangle's pair from its facet.
- **Contacts with left-out bodies.** A contact between a listed and an unlisted body is a free surface for the
  elastic solve: the unlisted body neither holds nor pushes. A contact between two unlisted bodies plays no part.
- **Rigid motion.** The listed bodies must be held as today: `CAD_STRUCTURE_ANCHOR` names a group of listed bodies,
  joined by bonded contacts between listed bodies only, that nothing holds.

### 18.3 Thermal expansion

A `thermo_structural` study takes its temperature from the heat solve of the whole model: its own steady heat
(version 14 section 9) on every body, the air included, or the heat study it names in `heat`, also on every body.
The elastic solve reads that temperature at the listed bodies' nodes (and edge nodes at element order 2). A node on
a face that a listed body shares with an unlisted one takes the heat solve's value there. The heat solve's
conditions, materials and refusals are the whole model's, as today: an unlisted body still needs its thermal
conductivity.

### 18.4 Conditions and materials

- A listed body without `young_modulus` or `poisson_ratio`, or without `thermal_expansion` in a
  `thermo_structural` study, is refused as today with `CAD_MATERIAL_PROPERTY`. An unlisted body needs none of them.
- Conditions belong to the document, not to a study, as a structural study passes over the heat conditions
  today. A structural condition (`fixed`, `displacement`, `symmetry`, `pressure`, `force`) whose faces all belong
  to unlisted bodies takes no part in the study and is not refused, so that a document may hold one structural
  study per part, each with its own supports and loads. It is said: the record lists it (section 18.5), and
  Studio shows such conditions before the run and with the result.
- A structural condition with faces on listed and on unlisted bodies is refused before meshing with
  `CAD_STUDY_BODIES` (new), since a total force would otherwise be shared over fewer faces than the user chose:
  `params` `{"reason": "condition", "condition", "face", "body"}`, the first such condition in the document's
  order, its first face on an unlisted body, and that face's body. A study left without any support keeps
  `CAD_STRUCTURE_ANCHOR` (section 18.2). A face of a listed body that other listed bodies cover wholly stays refused with
  `CAD_CONDITION_INTERFACE`, as today.
- A study whose structure takes part in a two-way coupling (a `thermo_structural` study with
  `coupling.thermoelastic`, version 14 section 5) solves on one mesh: the heat on every body, the structure on the
  listed bodies at the same nodes. On the listed bodies the heat takes the thermoelastic term `−T₀ β tr(∂ε/∂t)` and
  the capacity at constant strain `ρc − 3 T₀ α β` (version 14 section 9). A left-out body has no strain in the
  study: it takes no thermoelastic term, its capacity is `ρc` as given, and `CAD_MATERIAL_PROPERTY` `capacity` is
  checked on the listed bodies only (a left-out body whose own `ρc − 3 T₀ α β` would not be positive is not refused). A face that a left-out body covers stays inside the heat's model (the contact
  conducts as without the key) and is free for the structure unless a condition holds it (section 18.2.1). Without
  `coupling.thermoelastic`, a structure under a coupled Joule loop is fed one way: the loop does not read the
  structure, and the listed bodies read its last temperature at their nodes. Element order 2 keeps section 15.3,
  which refuses coupled thermo-elasticity. `CAD_STUDY_BODIES` `coupled` is no longer given.
- Thermal conditions belong to the heat solve and are checked on the whole model, as today. Section 11's
  `no_triangle` check takes the structural conditions of the listed bodies.

### 18.5 Records and the estimate

- **Record.** A structural record's `field` and `surface` hold the listed bodies only: `region_names` the listed
  bodies in the model's order, the nodes their tetrahedra use, and the faces exposed for the elastic solve (section
  18.2). `values.bodies` has the listed bodies, `values.overlaps` names only the separated pairs whose two bodies are both listed (the other side of a pair with a left-out body is not in the mesh, so its overlap is not measured), and `values.unused_conditions`, the last key of `values`, lists by id
  the structural conditions that took no part (section 18.4), in the document's order, only with the key and only
  when there are any. A thermo-structural record keeps its structure's values under `values.structure`, so there
  the two are `values.structure.bodies` and `values.structure.unused_conditions`, the last key of
  `values.structure`; `values` itself keeps its keys. The embedded document carries the key, so the record says which
  bodies were solved. `mesh` keeps the whole mesh's figures and gains `solved_tetrahedra`, the listed bodies'
  tetrahedra, right after `tetrahedra`, only with a key that leaves a body out (a list of every body gives the
  record without the key, SB4). A thermo-structural record's temperature is on the same
  listed nodes, also where the study solves its own heat on the whole model: the heat of the unlisted bodies is
  kept in no record of the run, and a heat study gives it. `accepted_bodies` (section 4.9) still names every
  accepted body of the run's model.
- **What a reader checks.** A record reader may refuse a record of a study with or without the key unless:
  `values.bodies` names the embedded study's `bodies` (every body of the model without the key) in the model's
  order; `field.region_names` is that list; `mesh.solved_tetrahedra` is present exactly with a key that leaves a body out and is at most
  `mesh.tetrahedra`; and `values.unused_conditions` is present exactly with the key and a structural condition whose
  faces all lie on unlisted bodies, and then lists exactly those conditions in the document's order (in a thermo-structural record, both under
  `values.structure`).
- **Estimate.** The estimate and `CAD_RESULT_LIMIT` count as for a run on several meshes (version 15 sections 8
  to 10): the heat on the whole mesh, the structure on the listed part of it. Before meshing, `CAD_MESH_LIMIT`
  `elements` counts the whole model, since the mesh is the whole model's, and the elastic solve's unknowns and
  memory (version 12 section 8, section 15.6) count the listed bodies' share of the expected tetrahedra, each body's
  part of version 12's count, computed in full for each body. The estimate's reply gives that share as
  `solved_tetrahedra`, right after its `tetrahedra`, only with a key that leaves a body out, so that Studio can say why the structure's
  figures are smaller than the mesh's. After meshing, the structure counts the listed
  bodies' tetrahedra and the nodes they use. A coupled study (section 18.4) repeats its solves over the loop's
  iterations as on one mesh, the structure's terms on the listed bodies' share, and gives `coupling` as version 14
  section 9 does.
- **The meshing of the bodies left out.** The run meshes the whole model. Where the study has a heat part, the heat is solved
  on every body and its time has their meshing in it. A first-order `structural` or `modes` study without one adds to `time_s`
  `1.2 × (0.10 V + 0.46 (L − V)) / 1000` s (`cad_limits.left_out_mesh_s`), with L the expected tetrahedra of the bodies left out
  and V their volume term: near surfaces the mesher refines longer. A cube that fills little of its box of air took
  47 s where the time said 7 before, and 77 now. On 13 first-order runs in a box of air (`tests/simcase/data/cad_left_out_mesh_time.json`) the
  time is 1.05 to 1.97 times the measured one; without the addition it was 0.14 to 0.96. Five of them were run after the numbers were set. No run is newly warned of the time limit:
  at the 750,000 tetrahedra a mesh may have, the time is at most 510 s, and a sweep is warned point by point. Second-order studies add nothing, since
  their own time comes close to the limit and some would be newly warned of; a second-order modes study of the same cube
  took 67 s of an expected 35.

### 18.6 Registered cases (proposed)

- **SB1**: a bar in tension inside an air box, the bar listed and the air not. Its displacement is exact (a field
  linear in space) at every node of the bar, at element order 1 and 2, and equals scikit-fem's elastic solve on the
  bar's tetrahedra of that very mesh within 1e-9 of the largest value: the part's own result on the same mesh.
- **SB2**: a cantilever inside an air box, against scikit-fem on the bar's tetrahedra of the same mesh, at element
  order 1 and 2.
- **SB3**: a uniformly heated free bar inside an air box (`thermo_structural`; the air with a conductivity and no
  elastic values): the free thermal expansion is exact, with the heat solved on the whole model.
- **SB4**: `bodies` naming every body gives the record of the same study without the key, apart from the embedded
  document.
- **SB5**: the refusals in order: the reader's (kind, empty list, unknown body, repeated body, order), a structural
  condition with faces on the part and on the air, a listed body without `young_modulus`; and an unlisted body without elastic values is
  accepted.
- **SB6**: two parts and two structural studies in one document, each study listing one part and the document
  holding each part's own support and load. Each study gives the result of its part solved alone on the same mesh,
  and lists the other part's conditions in `unused_conditions`.
- **SB7**: two bonded steel bars, insulated, both heated at q = ρc × 1 K/s, coupled thermo-elastically over a
  transient heat study, the study listing one bar on rollers. Both bars rise at exactly 1 K/s: the listed bar expands
  freely, so its thermoelastic heat gives `ρc` back, and the left-out bar has `ρc` by rule; the listed bar is free of
  stress and its displacement is affine with strain `α t`.
- **SB8**: the same coupling on two separate steel blocks, the listed one held on all its faces. The held block rises
  at q / (ρc − 3 T₀ α β), 1.0183923705722 K/s for steel at 300 K, and the left-out block at q / ρc, 1 K/s; the held
  block's principal stresses are −β (T − T₀).
- A Studio scenario: the air box document of the customer walk runs with the part listed.

### 18.7 Who changes what

| Part | Changes |
|---|---|
| Readers (JavaScript, the worker's Rust reader, Python) | the key, its place and its refusals (section 18.1) |
| Worker | `--contact-pairs`: `pair_areas_mm2` and `facet_pairs` (section 18.2.1) |
| Server | the elastic solve on the listed tetrahedra (its own numbering of their nodes, at order 1 and 2, curved included), the exposed faces, the refusals of section 18.4, the reuse key, the record and the estimate |
| Studio | the study panel's list of bodies, the conditions a study leaves out (before the run and with the result), the record reader, the estimate |
| Acceptance | the cases of section 18.6 |

### 18.8 Questions for review

1. The record holds the listed bodies only. The other choice, the whole mesh with the left-out bodies at zero
   displacement, would show the air as if it were held still; this section does not take it.
2. Heat and electric studies do not take the key. A later version may, for instance to leave a body out of a heat
   solve; nothing here depends on it.
3. `CAD_STUDY_BODIES` is a new code, for a condition that spans listed and unlisted bodies. The coordinator kept
   it over a new reason of `CAD_CONDITION_INTERFACE`, which today speaks of contacts only.
4. A sweep cannot sweep `bodies`. A study per list serves where several lists are wanted.

## 19. Self-weight and a uniform acceleration

**Status: built.** The readers (Studio's and the worker's) take the key and give its refusals, the server solves it at
element order 1, 2 and curved, in thermal and coupled studies, and writes the record of section 19.5, and Studio's study
panel sets the vector and shows the weights; the cases of section 19.7 are wired. A load from the bodies' own mass: a
structural study may carry one acceleration vector, and every body it solves takes the body force of its density
times that vector. Not in this section: rotation (a centrifugal load), an acceleration that varies in time, and
the weight of bodies a study leaves out carried as point masses (section 19.3).

### 19.1 The key

A `structural` or `thermo_structural` study takes an optional `acceleration_m_s2`, a list of three finite
numbers in m/s² in the model's axes, after `bodies` (section 18.1) and before `mesh` (version 15 section 5). Each
solved body takes the body force `f = ρ a` in N/m³, `ρ` its material's `density` and `a` the vector, at every
point of the body. Earth's gravity along the model's −z axis is therefore `[0, 0, -9.80665]`. The key is a vector of
acceleration rather than a gravity switch, so one key serves gravity, a steady linear acceleration and both together;
Studio offers gravity as a button that writes that vector.

**The sign.** The vector is the acceleration the field gives a free body, not the part's own motion. A part that
is itself accelerated by `a` (on a vehicle that brakes, a rotor's run-up taken as steady, a part on a shaker) is
loaded, in a frame that moves with it, as by the field `−a`: write `−a`, plus gravity where it acts. A part on a
lift that accelerates upward at 2 m/s² takes `[0, 0, -11.80665]`.

**The zero vector.** `[0, 0, 0]` means what no key means. The canonical form is no key: writers leave it out,
readers accept `[0, 0, 0]` (`-0` included) and solve it as without the key, and its record is the record of the
study without the key apart from the embedded document. Every document without the key reads, runs and records
as before, to the bit.

A sweep (version 12) solves every point of a swept study that carries the key with the same vector;
`acceleration_m_s2` is not a swept parameter. The key is in the elastic solve's reuse key (stage 7d2 section 5)
and not in the mesh key: two runs that differ only in the vector share the mesh and the heat.

Refusals, in the reader, with S the path `/studies/<i>`: `CAD_SCHEMA` at `S/acceleration_m_s2` for the key on
another study kind (`transient_heat`, `electric`, `joule`, `sweep`), on a document of version 15 or earlier (an
unknown key there, as before), the key out of order, or a value that is not a list of three finite numbers
(a boolean is not a number).

### 19.2 Materials

Every solved body (with `bodies`, the listed ones) needs `density` on its material, as version 10 states it
(positive, kg/m³). One that lacks it is refused at the check, before meshing, never taken as 0:
`CAD_MATERIAL_PROPERTY` with `params` `{"body", "material", "property": "density", "bodies"}`, `body` and
`material` the first such body in the model's order and its material, as version 10's params give one body, and
`bodies` every solved body without a density, in the model's order, so that one run shows every material to fix. It comes after the elastic properties in
version 11 section 9's order (`young_modulus`, `poisson_ratio`, `thermal_expansion`, then `density`). A body a
study leaves out needs no density. A zero vector needs no density.

### 19.3 Listed bodies

With `bodies` (section 18), only the listed bodies' weight is applied: a left-out body has no strain in the
study, and its weight does not reach the listed bodies through a contact, as its contact is free (section 18.2).
A part that rests on a left-out support therefore does not carry the support's weight, and a part hung from a
left-out frame is not loaded by the frame. The record's per-body weights name the listed bodies only (section
19.5), and Studio says, beside the study's bodies and with the result, that the weight of the bodies left out
is not applied. Carrying a left-out body's weight as a load on the faces it shares would need that body's support, which
the study does not solve.

### 19.4 The solve

- **Element orders.** At element order 1, 2 and 2 with `"element_shape": "curved"` (sections 15 and 17), and in
  `thermo_structural` studies (with their own heat or a named `heat` study) and in the coupled thermo-elastic
  study (section 18.4, version 14 section 9), where the body force is constant in time and is applied at every
  step. The weight acts from the start: the loop's first elastic solve, at the initial temperature, already
  carries it, so the record at t = 0 holds the sag under the weight, and a thermal movement is the change from
  that record, not the displacement itself. The weight's strain does not change in time and adds no
  thermoelastic heat.
- **Nodal loads.** The load is the consistent one, `F_i = ∫ ρ a N_i dV` over the solved tetrahedra, with the
  material's density on each. On four-node tetrahedra each vertex takes `ρ a V / 4`. On straight ten-node
  tetrahedra each vertex takes `−ρ a V / 20` and each edge node `ρ a V / 5`: a vertex's share is negative, which
  is right, and the loads sum to `ρ a V`. On curved ten-node tetrahedra the integral takes the element's
  Jacobian: its entries are linear, its determinant of degree 3, so a shape function times the determinant is of
  degree 5, and galerkin integrates it exactly (each shape function against the determinant's cubic form), so the
  loads, node by node, are exact and sum to `ρ a` times the curved element's volume.
- **The scales.** Every check whose scale reads the load includes the body force: the iteration's stopping test
  (relative to the right-hand side, the body force included), the order 2 refinement's `1e-13 of the load`
  (section 15.5), and the record's force and work checks (version 11 section 10), whose force scale gains the
  sum over the solved bodies of `|weight_n|`. A study whose only load is its weight is therefore never measured
  against a scale of zero or one taken from the surface loads alone.
- **Rigid motion.** The rule of `CAD_STRUCTURE_ANCHOR` is unchanged: a body force does not hold a body.
- **Size.** Nothing bounds the vector's size, as nothing bounds a force or a pressure. A vector entered in
  mm/s² by mistake is 1000 times too large; the record's total `weight_n`, in N, shows it: compare it with the
  part's known weight (its mass times g), which Studio shows beside the result.

### 19.5 Records

Only a study with a nonzero vector adds keys, so every other record is unchanged to the bit:

- `values.weight_n` right after `loads_n`: the total applied body force `[x, y, z]` in N, the sum of the bodies'
  weights;
- in `values.bodies`, each body's `weight_n` right after `volume_mm3`: `ρ a` times the volume of the body's
  solved elements (the mesh's volume, the curved one for curved elements), in N, which is the sum of that
  body's nodal loads;
- `force_balance_n` is the sum of the reactions, the loads and `weight_n`, zero up to the solver's precision
  (version 11 section 10 said "no body forces in this version"); with no other load, the reactions sum to
  `−weight_n`;
- `load_work_j` holds the body force's nodal loads in `f_applied`, so that it still equals `stress_work_j`;
- in a `thermo_structural` record, the two keys are under `values.structure`.

A record reader may refuse a record unless `weight_n` is present exactly with a nonzero vector, each body's
`weight_n` is its density times the vector times its volume within 1e-12 of the largest, the total is their sum,
and `force_balance_n` passes the check with the weight in the scale.

The estimate does not change: the vector adds no unknowns.

### 19.6 Refusal codes

| Code | Reasons |
|---|---|
| `CAD_SCHEMA` | at `S/acceleration_m_s2` (section 19.1) |
| `CAD_MATERIAL_PROPERTY` | `property` `density`, with `bodies` (section 19.2) |

### 19.7 Registered cases

Steel, `E` 200 GPa, `ρ` 7 800 kg/m³, `g` 9.80665 m/s², and `ν` 0 in SW1 to SW6. Each test writes its answer by
hand. A roller is exact only with `ν` 0: with `ν` ≠ 0 the exact field's `u_z` varies by `ν ρ g (x² + y²) / (2E)`
over the held face, which a roller holds flat, so no face support makes the hanging bar's closed form hold.

- **SW1**: a hanging bar 10 × 10 × 100 mm, z up, its top face on a roller (`u_z = 0`) and rollers on x = 0 and
  y = 0, under `[0, 0, -g]`. Then `σ_zz = ρ g z` (z from the free end), every other stress 0,
  `u_z = ρ g (z² − L²) / (2E)`, the free end moves by `ρ g L² / (2E)` = 1.912e-9 m and the largest stress is
  `ρ g L` = 7 649 Pa. Exact at element order 2 (the displacement is quadratic); at order 1 the error falls at
  order 2 in h over three sizes. A clamped top is not exact, nor a roller with `ν` ≠ 0. Registered, not met at
  order 1: between h 2.5 and 1.25 mm the largest nodal error fell at order 1.24, not at least 1.8 (8.25e-4,
  2.23e-4 and 9.47e-5 of the free end's movement at 5, 2.5 and 1.25 mm); at 0.625 mm, measured after the result,
  2.58e-5, order 1.88 from 1.25 mm, so the 1.25 mm mesh's largest error is the outlier.
- **SW1b**: the same bar with `ν` 0.3, confined: rollers on x = 0, x = a, y = 0, y = b and the top, so the strain
  is uniaxial. With `M = E (1 − ν) / ((1 + ν)(1 − 2ν))`: `σ_zz = ρ g z`, `σ_xx = σ_yy = ν / (1 − ν) ρ g z`,
  `u_z = ρ g (z² − L²) / (2M)`, the lateral displacement 0. Exact at element order 2.
- **SW2**: at order 1 and 2, the reactions sum to `ρ g V` within 1e-12 relative, and `weight_n` equals it.
- **SW3**: SW1's bar listed, with a steel block bonded under its free end and left out: the listed bar's stress
  and displacement are SW1's exactly, and `weight_n` is `ρ g V_bar`.
- **SW4**: two listed bars of different density stacked and bonded, hanging: the stress is `ρ₂ g z` in the lower
  bar and `ρ₂ g L₂ + ρ₁ g (z − L₂)` in the upper, the free end's movement the sum of the two; exact at order 2.
- **SW5**: units and sign: SW1 with `[0, 0, -2g]` (a lift accelerating upward at g) gives twice SW1's values;
  `[0, 0, 0]` gives the record without the key; a body without `density` is refused with `bodies`.
- **SW6**: `thermo_structural`: SW1 with uniform heating, the free expansion `α ΔT` added to SW1's displacement;
  and the coupled thermo-elastic study, the weight constant at every step.
- **SW7**: a comparison with an independent tool on a case without a closed answer, the bar's top clamped and
  `ν` 0.3: a stored value from CalculiX on the same geometry, run with one
  thread (`OMP_NUM_THREADS=1`, `CCX_NPROC_EQUATION_SOLVER=1`), whose results can differ silently with more.
- **SW8**: a study whose only load is its weight reaches the iteration's stop and passes the record's checks at
  order 1 and 2, on a mesh large enough to iterate.

### 19.8 Who changes what

| Part | Changes |
|---|---|
| Readers (JavaScript, the worker's Rust reader, Python) | the key, its place and its refusals (section 19.1) |
| galerkin | a body force per tetrahedron at order 1 and 2, curved included |
| Server | the density refusal, the nodal loads, the scales, the record (sections 19.2 to 19.5) |
| Studio | the study panel's vector (a gravity button writing `[0, 0, -9.80665]`, the sign rule in words), the note on left-out bodies, the record reader |
| Acceptance | the cases of section 19.7 |

## 20. A first-order structure that is too stiff

**Status: built in the server, the record's reader and Studio, which says it above the Bodies table, with a Solve at second order button.** Linear tetrahedra bend too little on a coarse mesh, and a run said nothing about it. The solution
itself shows it: its stress jumps between neighbouring tetrahedra. This section puts the estimate made from those jumps
([`linear_cell_stiffness`](../galerkin/elasticity3d.md)) into the record. It changes no value, field or refusal.

### 20.1 The key

The record gains the optional top-level key `stiff_cells`, right after `versions`, or right after
`unconfirmed_contacts` when the record has that key too:

`{"bodies": ["body1"], "ratio": 0.27, "of": "deflection", "poisson_ratio": 0.3}`

| Key | Meaning |
|---|---|
| `bodies` | the bodies of the one connected part that is the stiffest, in the record's body order; bonded bodies are one part |
| `ratio` | `1 − e / U`, at least 0 and below 1: `U` is the elastic energy of the run's stress, constant in each tetrahedron, and `e` the elastic energy of its difference from the same stress averaged at the nodes, within each material |
| `of` | what the ratio compares, below |
| `poisson_ratio` | the largest Poisson's ratio among `bodies` |

- `"deflection"`, where only given loads act: forces, pressures and self-weight (section 19). `ratio` estimates **the run's
  deflection over the true one**, the deflection being the displacement averaged with the loads as weights, so the ratio
  is that of the work the loads do (`load_work_j`). With one uniform force or pressure it is the mean displacement of the
  loaded face along the load; with the weight alone, the mean displacement along the acceleration, by mass. A ratio of
  0.27 says that the true part moves about 1 / 0.27 = 3.7 times as far on that average.
- `"energy"`, where a temperature strains the structure or a prescribed displacement is not zero: `ratio` estimates **the
  true elastic energy over the run's**. The run's energy is then the larger one, and a deflection may be off by another
  factor.

`ratio` is an estimate. On the CAD models measured (section 20.3) it was within 0.03 of the ratio against second-order
elements where that ratio is above 0.8, and up to 0.16 away below.

**The stresses of the bending are too low as well**, which the key does not measure and Studio says without a number. On two strips
60 mm long and 10 mm thick, bent by a force at the end, the von Mises stress on the surface one thickness from the root was,
as each element's mean:

| Size over thickness | `ratio` | Stress below the true one |
|---|---|---|
| 1 | 0.48 and 0.52 | 66 and 67 % |
| 1/2 | 0.71 and 0.70 | 24 and 24 % |
| 1/4 | 0.89 and 0.88 | 9 and 14 % |

The surface colours, which average those means at each vertex, were 69 and 67, 44 and 49, and 20 and 19 % below it. At a sharp inner
corner or the edge of a fixed face the largest stress has no true value to compare with.

### 20.2 When it is written

- Only for a `structural` study, or a `thermo_structural` study without `coupling.thermoelastic`, solved with first-order
  elements, on one mesh or several, over all bodies or a listed few. A study with a temperature table on `young_modulus`
  is not estimated, since the estimate takes one modulus per body.
- Only when the stiffest part's ratio is below `LEAST_RATIO` = 0.9, or below `LEAST_RATIO_THERE` = 0.95 when its largest
  Poisson's ratio is at least `NEARLY_INCOMPRESSIBLE` = 0.45: the constants of simcase's `W-P1-LOCKING`. The first keeps a
  bar in tension (0.99) and a mounting bracket (0.93, true 0.95) silent and reports every measured model whose true ratio is
  below 0.85. The second is stricter because the estimate is too mild near incompressibility: at 0.49 a thin cantilever
  whose true ratio is 0.11 was estimated at 0.25.
- Not for a part that expands freely: its stress must exceed `FREE_EXPANSION` = 10⁻³ of `E α ΔT`.
- Otherwise the record has no such key and stays as it is to the byte. An empty or `null` value is never written.
- A sweep's record has none; run the point's study alone to see it.

**No `stiff_cells` does not mean that the result is accurate.** A part 5 to 15 % too stiff may go unreported (a public test
part 6 % too stiff did), and the estimate sees neither a coarse curved face nor a stress peak that the mesh misses.

Like `unconfirmed_contacts`, the key is not part of what the record means: comparison, reproduction and the reuse keys
ignore it, because it is computed from values and inputs the record already holds and says how far to trust them, not what
they are. Readers accept it or its absence, and refuse a malformed one or one in another place. A Studio from before this
section does not read a record that has the key.

### 20.3 Registered cases

The true ratio is the first-order result over that of curved second-order elements at the same size.

| Case | Size (mm) | True | Estimate | Written |
|---|---|---|---|---|
| cantilever 50 × 10 × 1 mm, force at the end | 1 / 0.5 | 0.314 / 0.643 | 0.286 / 0.606 | yes |
| cantilever 50 × 10 × 5 mm, force at the end | 5 / 2.5 / 1.25 | 0.374 / 0.659 / 0.876 | 0.403 / 0.642 / 0.874 | yes |
| bar 50 × 10 × 5 mm in tension | 5 / 2.5 | 0.994 / 0.997 | 0.996 / 0.998 | no |
| plate 50 × 50 × 1 mm held on its sides, pressure | 2 / 1 | 0.267 / 0.344 | 0.221 / 0.312 | yes |
| two bonded strips 40 × 5 × 1 mm, force at the end | 1 / 0.5 | 0.586 / 0.847 | 0.583 / 0.834 | yes |
| the same strips heated by 100 K (`energy`) | 1 / 0.5 | 0.563 / 0.772 | 0.725 / 0.802 | yes |
| one listed body of two, 40 × 5 × 1 mm | 1 / 0.5 | 0.326 / 0.637 | 0.315 / 0.604 | yes |
| the thin cantilever under its weight alone | 1 / 0.5 | 0.321 / 0.645 | 0.297 / 0.609 | yes |
| the thick cantilever under its weight alone | 5 / 2.5 | 0.382 / 0.652 | 0.432 / 0.642 | yes |
| the bonded strips, two densities, their weight alone | 1 / 0.5 | 0.585 / 0.847 | 0.585 / 0.835 | yes |
| the bar hanging under its weight | 5 / 2.5 | 0.982 / 0.992 | 0.989 / 0.995 | no |
| the thin cantilever, a force, a pressure and its weight | 1 / 0.5 | 0.309 / 0.641 | 0.280 / 0.604 | yes |
| the thin cantilever at Poisson's ratio 0.49 | 1 | 0.110 | 0.252 | yes |
| NIST FTC-09 / FTC-10, bent | diagonal / 20 | 0.266 / 0.759 | 0.236 / 0.767 | yes |
| NIST FTC-11, bent | diagonal / 20 | 0.937 | 0.949 | no |

Under a body force the true stress varies inside an element, which a constant stress cannot follow; the rows with the
weight show no bias from it. The estimate took at most 0.4 s, on 188,111 tetrahedra, against 18.8 s for the structure's own solve.

## 21. The counts in the element-limit refusal

**Status: built in the server and Studio.** A run refused with `CAD_MESH_LIMIT` `reason` `elements` said how far
the estimate passed the limit, and nothing about why. This section adds keys to that refusal. Its code and present
keys (`reason`, `estimate`, `limit`) are unchanged. Section 21.4 gives the same keys to the mesher's own cap and to the
memory refusal, and a size to try to the count route.

| Key | Meaning |
|---|---|
| `tetrahedra` | the expected tetrahedra e of version 12 section 8, rounded up, before the factor of a curved study (section 15.6, 1.11) |
| `volume_tetrahedra` | e's volume term 4.734 Σ V_b / s_b³ (section 21.3), rounded up, as in section 15.6 |
| `whole` | `false` when the count stopped once it passed the limit: `estimate` and `tetrahedra` are then lower bounds |
| `h_mm` | the run's target size |
| `curve_tolerance_mm` | the curve tolerance the PLC was built at: the run's, else the worker's default, 0.1 mm or h where h is smaller |
| `graded_share` | the curved surfaces' share of the count, rounded to 3 digits: the surface grading 14.859 Σ G_b (section 21.3) over the count with it, counted in full even where the count stops |

The count stops in three places, each once the total has passed the limit: after the volume and surface terms, after the thin
walls (version 8 section 7), and inside the integral near `mesh_size` faces. A count that reaches the end is whole.

Studio says **at least** for a count that is not whole. Small features set the count where `tetrahedra` is at least
twice `volume_tetrahedra`. They are curved surfaces where `graded_share` is at least 0.2 (Studio's `TOLERANCE_SHARE`,
the one place it is set): there Studio says that a larger mesh size changes little and that a larger curve
tolerance helps. Below 0.2, thin walls or local mesh sizes set the count, which a larger size can lower. A flat
600 × 600 × 1 mm plate counts 347,376 at h 3 mm and 80,836 at h 6 mm, the same at any tolerance, and next to nothing of it is
curved. These are counts, not meshes (section 21.3). For a refused plate Studio then gives the plain sentence: use a larger size, or larger body
and face mesh sizes. The 21 public parts measured have shares of 0.22 to 0.79, so a curved part can fall just under
the line. It then reads the plain sentence and is not told that a larger curve tolerance would help. The same rule
applies to the `unknowns` refusal of section 15.6, which carries `graded_share` too. Before, both said "a larger
mesh size changes little" for any count at least twice the volume term, which was wrong for thin walls.
With curved surfaces setting the count, Studio gives twice the present tolerance as an example, if that is at most the target size, and names the cost: small
fillets get fewer pieces, so a peak stress in them reads lower. Where the target sizes set the count, it says to
use a larger size. It gives no number for either setting. The reply carries no advised value: on three parts a
setting advised by the estimate failed to mesh, as the mesh had 1.25 to 1.39 times the estimate's tetrahedra
([workspace guide](workspace.md)).

### 21.1 The surface-triangle limit of the sampling

**Status: built in the worker.** The worker samples at most 300,000 surface triangles, all faces of all bodies
together. On a thick body a closed boundary of that many already bounds about as many tetrahedra as Studio's element
limit allows.
A model that needed more was refused with `CAD_MESH_UNSUPPORTED` `reason` `surface` and the last face sampled, which
samples well: six plates of 250 × 250 × 0.8 mm, 1.6 mm apart, at h 2.4 mm were refused at the last plate's start face.
It is now refused with `CAD_MESH_UNSUPPORTED` `reason` `triangles`, and no face is named. The limit is unchanged.

| Key | Meaning |
|---|---|
| `triangles` | the number of surface triangles when the sampling stopped, more than `limit`: a lower bound of what the model needs, since the sampling stops once the count has passed the limit; for faces with a size far too small, the least they need, before any sampling (section 23) |
| `limit` | the worker's limit, 300,000 |
| `conditions` | only for faces with a size far too small: the IDs of the `mesh_size` conditions to make larger, in the document's order, the fewest without which the others' curved faces fit the limit (section 23) |

A larger mesh size or curve tolerance lowers the count, as for the element limit above.

Limitation: a thin plate has only about 1.5 tetrahedra per surface triangle, about 450,000 at this limit, so a model of
thin plates that would fit the element limit can be refused here first. Whether the limit changes is decided
separately; it is unchanged here.

### 21.2 The count before meshing

`POST /api/model3d/cad/count` takes `{doc, h_mm, curve_tolerance_mm}`, as the mesh route does, and meshes nothing.
It runs the mesh route's checks and the count, and answers `{ok: true, estimate, limit, margin}` with the keys of
the table above, also when the count is over the limit. A refusal that comes before the count (a replay's,
`CAD_MESH_SIZE`, `CAD_MESH`, a gap) is its answer. Like a mesh, it waits on the worker's replay at the given curve
tolerance, so it can take tens of seconds on a large file and can be stopped.

`margin` is `cad_limits.ESTIMATE_FACTOR`, 1.86, a safety factor on the count, which the memory estimate of version 12
section 8 already uses. The parts of the guide had 0.81 (the
bar), 1.25 (CTC-04) and 1.39 (the board); plates about as thick as the size and very small meshes, of a few
thousand tetrahedra, come closest to it or pass it. No new constant is set: when a better estimate is measured,
`ESTIMATE_FACTOR` is measured again. Studio's mesh form has **Count tetrahedra** beside **Generate tetrahedra**. It
shows the count at the fields' settings: **about** N counted, or **at least** N for a count that stopped. Over the
limit, the mesh would be refused. Within it at `margin` times the count, it is expected to fit the element limit;
that says nothing of the mesher's time, the mesh's quality or a run's memory, which are checked when it runs.
Otherwise it may still exceed the element limit, and the line gives the count at the margin. A field changed since
takes the line away. A curved study's run multiplies its count by section 17's factor; this route counts for the
mesh route, which has none.

The estimate route (version 12 section 8) names the count its figures scale: on one mesh, and for a study that lists
its bodies, its answer adds `counted`, the expected tetrahedra before the factor (rounded up, with a curved study's
factor of section 17), and `margin`, `ESTIMATE_FACTOR`, after `time_s` and `coupling`. A run on several meshes gives
neither.

**The time, and a first-order structure's memory, are for 1.2 times the count.** A study that solves each of its parts
once, on one mesh, has its `time_s` taken at `cad_limits.TIME_FACTOR`, 1.2, in place of 1.86, and the answer adds
`time_margin` after `margin`. 1.2 is the spread of about 20 % between two runs of one part (section 15.6). On 30 public
parts, at first order, every structure and heat run took less than this time, at most 0.86 of the line at the count itself, and on six of them
every thermo-structural study, at most 0.33 of this time; at second order 12
public parts took at most 1.16 times that line. The other kinds were timed on two to five parts each and stayed within this time: at most 0.84 of it
for transient heat of 100 steps, 0.73 for second order with curved edges, 0.54 for transient Joule heating, 0.53 for
second-order thermo-structural, straight or curved, and 0.50 for electric. A study that lists its bodies and solves once was timed at first order without a heat part (section 18.5), not otherwise. Where such a
study has a first-order structure, alone or after its heat, that structure's memory is taken at
`FIRST_ORDER_MEMORY_FACTOR`, 1.2, in `memory_mb` and in the refusal before meshing (version 12 section 8), and the answer
adds `memory_margin` after `time_margin`. The advice beside it (`memory_advice_mb` and its two paths, version 14 section 9)
takes that structure at 1.2 as well, so that the two are compared at one count. The heat beside it, a second-order structure, a heat or electric run, a coupled loop and
a run on several meshes keep 1.86 for their memory; the last two keep it for their time too, but for the coupled loop below. The element limit, the memory limit, the
tetrahedra and the nodes are unchanged, and so is the refusal after meshing, which reads the mesh itself.

**A coupled thermoelastic loop that keeps its factorizations** (section 25) is timed as the same study solved once, at 1.2
times the count, plus every solve of the loop:

`iterations × intervals × (0.0009 × H + 0.0081 × S) / 1000` s,

with H and S 1.2 times the counts of the heat's and of the structure's mesh (`cad_limits.LOOP_HEAT_S` and
`LOOP_STRUCTURE_S`; the listed bodies' for a study that lists them), the iterations the typical six or the study's limit
(version 14 section 9). The answer then has `time_margin`. It replaces version 14's rule, which took the time of a study solved
once as many times as an interval has iterations, whatever the intervals. That rule foresaw 6 to 29 times what such runs
now take, and warned of 900 s for runs of 72 to 250 s.

- **Where.** First order, one mesh, a transient heat study without an electric solve, and no table of Young's modulus or of the expansion.
  With a table of the modulus the structure is factored at every solve, with one of the expansion the heat is, since its
  capacity follows the temperature. These, a loop with Joule heat and a run on several meshes keep version 14's rule.
- **A factorization that would not fit.** The loop then iterates at every solve. It is expected not to fit where
  145 + 3 S / 1000 + 2.35 × 10⁻⁵ E MB is over the memory limit, with E = (6.2 + 15.5 v) S^(4/3) the entries section 25 counts and v
  the share of the count that the volume gives (near 0 for thin parts, 0.9 for a cube). Such a run takes the larger of the
  two times. Eighteen meshes counted 0.30 to 0.99 of E. At 8,192 MB a thin part is expected to fit up to
  about 450,000 counted tetrahedra and a cube up to about 205,000; a 100 mm cube counted at 214,177 is expected not to, and its mesh just did (8,047 MB).
- **Measured.** 25 runs of 14 public STEP files, a cube and a bar, 10,387 to 392,244 tetrahedra, with 10, 40 or 100 intervals, four of them
  in a box of air with the part listed: at most 0.61 of this time as they ran, and at most 0.64 with six iterations counted in every
  interval, since these loads can need fewer. The two numbers are the largest of ten of the runs; the other fifteen were run after they
  were fixed (`tests/simcase/data/cad_loop_time.json`).
- **Limits.** One material, one kind of load, four cores and a typical six iterations; a material whose loop needs more takes
  longer, up to `time_worst_s`. The time only warns.

**What such a loop holds.** Its advisory memory, `memory_advice_mb`, is the larger of `memory_mb` and

`P = 145 + (2.5 H + 5.5 S + 0.04 max(0, N − 10) H + 0.34 max(0, n − 10) S) / 1000 + 8 × 10⁻⁶ (5.3 + 4 v) S^(4/3)` MB,

with H, S and v as above, N the time steps and n the saved intervals (`cad_limits.loop_mb`). The last term is the one
factorization it keeps, at 8 bytes an entry. It replaces version 14's coupled sum, which stood for 4.2 to 9.3 times
the measured peak. `memory_mb`, which alone refuses, does not change; it is usually the larger, at 1.86 times the count, and Studio
then adds no advice. A run that saves many intervals can pass it.

- **One figure.** The loop factors wherever it fits (section 25), so no path is open and the answer has neither
  `memory_iterative_mb` nor `memory_factor_mb`.
- **A factorization not expected to fit** (above) leaves both open: `memory_iterative_mb` is P without its last term, and
  `memory_factor_mb`, like `memory_advice_mb`, is the memory limit, up to which the run may still factor.
- **Where.** The loops timed above. A table of Young's modulus or of the expansion, a Joule heat, several meshes and second order
  keep version 14's advice.
- **Measured.** 33 runs, up to 409,774 tetrahedra, with 10 to 100 intervals, five in a box of air and three that saved 40 to 100
  intervals, peaked at 0.41 to 0.88 of P. The numbers come from 27 of them; the other six, run after they were fixed, reached at most 0.79
  (`tests/simcase/data/cad_loop_time.json`). Not measured: a loop whose Cholesky factor is rejected as nearly singular and factored
  again, which holds both.

**Under a memory limit of 8,300 MB or more this margin never stops a first-order structure within its element limit before meshing**: the element limit
is 750,000 (section 24), and at 8,192 MB the memory refuses it from about 740,000 counted tetrahedra (with 1.86 it was refused from about 477,000,
and the element limit then was 600,000). Five runs that were refused so now start, and all finish. One at a time on four cores:

| NIST part | counted | mesh | expected at 1.86 | at 1.2 | peak | time |
|---|---|---|---|---|---|---|
| FTC-07, diagonal / 60 | 538,848 | 583,819 | 9,227 MB | 6,005 MB | 2,656 MB | 82 s |
| CTC-02 rc, diagonal / 20, curve tolerance 0.2 mm | 527,799 | 441,649 | 9,041 MB | 5,884 MB | 2,163 MB | 73 s |
| the same, thermo-structural | 527,799 | 441,649 | 9,041 MB | 5,884 MB | 1,397 MB | 286 s |
| CTC-04 rd, diagonal / 20, curve tolerance 0.12 mm | 514,491 | 590,891 | 8,816 MB | 5,740 MB | 4,720 MB | 112 s |
| the same, thermo-structural | 514,491 | 590,891 | 8,816 MB | 5,740 MB | 4,847 MB | 144 s |

On CTC-04 the Cholesky factor is computed and then not used, as the system is nearly singular; its memory is still held while the
system is factored again, which took the peak from 3,212 to 4,720 MB.

Such a run is stopped in three places: before meshing by the element limit, after meshing by the memory model at the mesh's own
count, and during the solve by the watchdog, which ends a run that passes the memory limit and says so
(`CAD_RESULT_LIMIT` `memory`, with the limit and the peak). The factor does not cover a count that is far too low, as of a body round
others (section 21.3); the later two do.

Studio adds "They are 1.86 times the count before meshing, about N tetrahedra (the safety factor)." With `time_margin` it says
"The tetrahedra, nodes and memory are 1.86 times the count before meshing, about N tetrahedra (the safety factor); the time
is for 1.2 times it.", and with `memory_margin` "The tetrahedra and nodes are 1.86 times …; the time is for 1.2 times it,
the memory for 1.2." Where
the mesh form shows a mesh at the run's settings, the estimate also says "This model's mesh at these settings has N
tetrahedra and M nodes (Generate tetrahedra); a run meshes it the same way. The figures above, and what they refuse,
are the estimate's."

### 21.3 How the tetrahedra are counted

The expected tetrahedra e of version 12 section 8 are a sum over the bodies, each with its exact volume V and its size s, the
smaller of the target size and its `mesh_size`:

`e = Σ (4.734 V / s³ + 2.415 A / s² + 0.621 B + W + 14.859 G + F)`

| Term | Meaning |
|---|---|
| V | the body's volume |
| A | the area of the faces that the mesher may cut itself. Beside a flat face it makes more tetrahedra than the volume alone gives, and a body only a few sizes thick is mostly beside a face |
| B | the triangles the worker fixes: curved faces, and the flat faces of thin walls (version 9 section 7) |
| W | the walls thinner than size / 1.26: 6.3 times the integral of version 8 section 7 where the mesher cuts the wall itself, else for each fixed triangle of the wall 3.2 tetrahedra on a curved face and 0.879 on a flat one. With the 0.621 of B a flat sheet one prism thick has 1.5 for each triangle: 3 tetrahedra between 2 triangles. Where two such flat walls of a body meet at an angle, one more for each wall thickness of the edge's length |
| G | the grading from the fine triangles of a curved face up to the size ([stage 7c](cad_stage7c.md) section 3.1). The fixed flat faces of thin walls, thin over at least half of their area, are left out: W already counts their triangles, and there is no volume behind them to grade |
| F | near `mesh_size` faces, what 6.3 times the integral of 1 / size³ − 1 / s³ has above 20 G |

The four fitted numbers come from 192 meshes of the CAD tests, on which the mesh has 0.58 to 1.60 times the count. Before, e was
6.3 V / s³, 3.2 for every fixed triangle of a thin wall, flat or not, and 20 G. That refused flat plates that fit, and counted a
plate about as thick as the size too low:

| Flat plates (mm) | Size (mm) | Mesh | Count now | Count before |
|---|---|---|---|---|
| 600 × 600 × 1 | 3 | 285,328 | 347,376 | over 688,276, refused |
| 600 × 600 × 1 | 6 | 72,848 | 80,836 | 168,286 |
| four of 200 × 200 × 1, 2 apart | 2 | 286,094 | 381,437 | over 733,540, refused |
| 400 × 400 × 1 | 2.5 | 183,191 | 231,713 | 458,155 |
| 200 × 200 × 1 | 1 | 421,806 | 384,492 | 252,000 |
| 100 × 100 × 1 | 1.2 | 66,029 | 61,608 | 36,458 |
| 250 × 250 × 1 | 1 | over 600,000 | 600,165, refused | 393,750, refused only after meshing |

*Refused* is by a structure's limit then, 600,000 tetrahedra; since section 24 raised it to 750,000, the last plate's count is within it.

Limits:

- Most of the gain is on plates and boards. On imported parts with many small curved faces the count is about as far off as before: on
  the public parts tried a mesh had 0.38 to 1.37 times it, and NIST FTC-11 is still counted up to 2.7 times too high.
- Flat sheets are still counted high, by up to a half, since the volume term counts them once more.
- **Boxes, tubes and ribs with very thin flat walls can still be counted too low**, by up to 1.14 times on 48 such walls of 0.1 to
  1.1 mm, 10 of them meshed for the first time after the rule was set. The mesh had 0.84 to 1.14 times the count on them, and 0.76 to
  0.99 times on flat slabs, with a pocket that leaves a thin spot or without. The factor of 1 on the edges is not fitted.
- This is the second form tried. The first, which also fitted the numbers of the thin walls, was no better than before on the parts and
  was dropped. The second was checked on plates and sizes that had not been meshed before; the parts themselves had been.
- **A body that lies round others, an enclosure of air or a block a part is set in, is counted too low.** The volume between the part's
  fine triangles and the target size is counted as if it lay inside the part, and outside there is more of it. On 13 public parts in
  a box of air 0.1 to 0.5 of their diagonal wider, the whole mesh had 1.05 to 2.7 times the count, and on 5 of them more than the
  safety factor of 1.86 covers: a model said to fit can be refused after meshing, or need more memory and time than was said.
- A flat sheet meets another limit first: the worker fixes at most 300,000 triangles over all bodies, about 450,000 tetrahedra of
  sheet, and refuses more with `CAD_MESH_UNSUPPORTED` `reason` `triangles`.

### 21.4 A size to try, the mesher's cap and the memory refusal

**Status: built in the server and Studio.** Three answers gain what this section gave the elements refusal.

- **A size to try.** A count over its limit adds `suggested_h_mm` and `suggested_estimate` where a larger target
  size, at the same curve tolerance, was counted within the limit at `margin` times its count. The first size tried
  is h (estimate × margin / limit)^(1/3), where the count would meet the limit over the margin if it went as 1 / h³
  as its volume term does. It is rounded up to two significant digits and counted afresh, as the route counts it:
  the worker samples the surfaces at each size, and thin walls, `mesh_size` faces and curved surfaces do not go as
  1 / h³ (one part's 2 mm sampling counted at 20 mm gave several times the count made at 20 mm). A size that does not
  fit is followed by one 1.25 times larger, three sizes at most (`cad_mesh.SIZE_TRIES`, `SIZE_STEP`), and no size is
  started once the request's counts have taken 20 s (`SEARCH_S`): each count waits on a worker replay, and on a part
  of a few hundred faces one takes 20 to 40 s, so there the refusal comes after one count and names no size. A count
  that stopped at its limit (`whole` false) is a lower bound, so the first size can be too small and the three sizes
  may not reach one that fits; the answer then names none. No size is
  searched for where curved surfaces set the count by this section's rule, a count at least twice its volume term
  with a share of at least 0.2 (`cad_mesh.FEATURE_BOUND` and `CURVED_SHARE`, the screen's `FEATURE_BOUND` and
  `TOLERANCE_SHARE`, which a test keeps equal): there a larger size changes little and the route looks for a
  tolerance instead (below). Asked again at the size named, the route answers within the limit at the margin, with the same count;
  like any count it says nothing of the mesh itself. A count over a structure run's limit (`structure_limit`, section
  24) also adds `suggested_structure_h_mm` and `suggested_structure_estimate`, by the same rule and the same margin
  against that limit, so a size named clears both of a structure run's tests: its count before meshing within the limit
  and the margin left for the mesh. The heat and electric runs' search goes first; the structure's takes what is left
  of the same 20 s. Where both would name the same size, only `suggested_h_mm` is given. Studio's status bar gives the count's longest wait as one
  replay's limit plus the 20 s in which another size may start.
- **A tolerance to try** (built in the server and Studio: the count's line gives the tolerance with its count and cost, and **Use N mm curve tolerance** types it into the curve tolerance field). Where curved surfaces set the count by the same rule, and the count at `margin` is over a limit, the
  route adds `suggested_curve_tolerance_mm` and `suggested_tolerance_estimate`: a larger curve tolerance at the same target size,
  counted afresh there. A larger size can even raise such a count: on NIST CTC-04 it goes from 597,000 at 47 mm to 665,000 at 94 mm.
  The first tried is t (estimate × margin / limit)^(1/0.85) (`cad_mesh.TOLERANCE_POWER`), at most the target size, rounded up to two
  significant digits; the next follows from the last count by the same rule. At most three are counted, in what is left of the
  same 20 s. A tolerance at which a face's sampled triangles would be flatter than a run takes (`CAD_MESH_QUALITY` `angle`), or that
  is refused, is **never named**; the next tried is then the geometric mean of it and the largest sound one. The route names the
  first whose count fits at the margin, else the largest sound one whose count is within the limit itself, whose mesh may still
  exceed it, else none. So unlike a size, a tolerance can be named that only "may fit": compare `suggested_tolerance_estimate`
  times `margin` with the limit. Asked again at the tolerance named, the route gives the same count. `suggested_structure_curve_tolerance_mm`
  and `suggested_structure_tolerance_estimate` are the same against `structure_limit`, given where they differ from the first pair.
  A larger tolerance changes the shape that is meshed: the chords of a curved face lie up to that far from it, so a hole's or a
  fillet's radius is off by up to the tolerance, and a peak stress in a small fillet reads lower.

  | NIST part, a first-order structure, default tolerance 0.1 mm | Count | Named for a structure | Count there |
  |---|---|---|---|
  | CTC-04 rd, size 46.8 mm | 596,921 | 0.18 mm (0.21 mm is too flat) | 344,093, may still exceed |
  | CTC-02 rc, size 58.4 mm | 983,717 | 0.38 mm | 305,016, fits at the margin; its mesh had 274,807 |
- **The mesher's cap.** A mesh that passes the element limit although its count was within it was refused with
  `CAD_MESH_LIMIT` and no params. It now carries `reason` `elements`, `after_meshing` `true`, the count before
  meshing as `estimate`, the `limit` and the keys of the table above, while the server still keeps the counts. The
  `limit` is 900,000, where the mesher stops for every run (section 24). The code is unchanged.
- **The memory refusal.** `CAD_MESH_LIMIT` `reason` `memory` keeps `estimate` and `limit` in MB and adds
  `tetrahedra`, `volume_tetrahedra`, `whole`, `h_mm`, `curve_tolerance_mm` and `graded_share`, of the whole model's
  count.

Studio words all three by this section's rule: where curved surfaces set the count, a larger curve tolerance (twice
the present one, where that is at most the target size) or a clean-up; otherwise a larger size. The tolerance is
the remedy measured on the guide's parts, where twice the default meshed and solved a part that a larger size did
not. The count's "may still exceed" line takes the same hint and says that Generate tells for sure; its "would be
refused" line names the size to try, with a button that types it into the size field.

### 21.5 A smaller size to try, where thin triangles come from the size

**Status: built in the server and in Studio, whose words for the `sliver` refusal and the time-out add the same sentence.** On a thin wall's large flat face whose rim is divided finely, the
sampling joins the rim to a lattice as coarse as the target size by fans of thin triangles, and the tetrahedra on them come out nearly
flat. Three public parts are refused for it (`CAD_MESH_QUALITY` `reason` `sliver`) at a tenth of their diagonal, and mesh at a
twentieth. The refusal said to try another curve tolerance or mesh size; it now also says which way.

- **The keys.** The `sliver` refusal adds `smaller_size` `true` and `h_mm`, the target size it was refused at, and its message ends
  "A mesh size smaller than 40.6 mm may also be worth trying." Without the advice neither key is given. The older keys, the
  condition for the refusal, the sampling and every mesh are as before.
- **The time limit.** `CAD_MESH_TIMEOUT` adds the same two keys, its first `params`, and the same sentence by the same rule, over all the bodies:
  the thin triangles hold the mesher up as well. On a 2.1 GHz machine with four cores the three parts are stopped at 180 s at a tenth
  of their diagonal, before they can be refused as `sliver`, and mesh in 100 to 129 s at a fifteenth. Without such triangles
  more elements only take longer, so nothing is said.
- **When.** On the flat faces of thin walls of the refused body, at least 5 % (`cad_mesh.THIN_FAN_SHARE`) of the triangles have an angle
  under 5 degrees and are longer than half the target size. The length tells the size's doing from the part's: a thin triangle that is
  short beside the size would be there at a smaller one too. So nothing is said once the size is small enough, for
  regular triangles, or for a body whose own `mesh_size` is below the target.
- **Not where more elements would be refused.** The count before meshing, and the same surface counted at half the size
  (`SMALLER_SIZE`), must both be within the run's limit (750,000 with a structure, 900,000 otherwise; section 24). The surface is not sampled
  again for it, so this is no count of a mesh at that size; the memory check is not asked either.

| Three parts, 35 models | Share of thin, long triangles |
|---|---|
| The three, at diagonal / 10 (refused) | 0.069 to 0.078 |
| The same, at / 20 and at / 30 (meshed) | 0.011 to 0.013, and 0.001 |
| Three files of a fourth part and three of a fifth, at / 10 | 0.057 to 0.061, and 0.078 to 0.097 |
| Every other model and size | at most 0.033 |

**No size is named, and none is promised to mesh.** Between / 10 and / 15 the same keys do not tell which size will do: at 33.9 mm two of
the three mesh with shares of 0.080 and 0.081 and the third is refused with 0.090, and at 40.6 mm all are refused, the first two with 0.069. All three mesh at
/ 13.5 and finer, but they are three files of one housing, so a rule for the size would rest on one shape. The 5 % was set on
these parts; no other part was refused as `sliver` to test it on.

## 22. A largest stress in a near-flat element

**Status: built in the server, the record's reader, the summary and Studio (section 22.4).** A mesh can hold a few
almost flat tetrahedra. The stress in such an element cannot be trusted, and since `max_von_mises_pa` is the largest single
tetrahedron's mean, one of them can set a body's largest stress: on a public test part 23.7 MPa, where the sound elements
reach 3.0 MPa. This section says so in the record. It changes no value, field or refusal.

### 22.1 The key

The record gains the optional top-level key `flat_maxima`. The optional notes follow `versions` in the order
`unconfirmed_contacts`, `stiff_cells`, `flat_maxima`, `held_edge_maxima` (section 26), each only when present; `transfers`
comes after them.

`{"shape_limit": 0.05, "bodies": {"body3": {"shape": 0.023, "elements": 12, "faces": ["body3/import2/face/12"], "touched": 1,
"longest_edge_mm": 9.8, "shortest_edge_mm": 0.31, "max_von_mises_without_flat_pa": 931600.0}}}`

| Key | Meaning |
|---|---|
| `shape_limit` | the shape below which an element is near-flat, `FLAT_SHAPE` |
| `bodies` | the bodies whose `max_von_mises_pa` sits in a near-flat element, in the record's body order; no other body is named |
| `shape` | the shape of that element |
| `elements` | how many of the body's elements are near-flat |
| `faces` | the references of the body's faces near the element with the largest stress: those it touches at a vertex, then those touched by an element that shares a vertex with it; empty when the element is deeper inside |
| `touched` | how many of `faces`, from the first, the element touches itself |
| `longest_edge_mm`, `shortest_edge_mm` | the longest and shortest of that element's six edges |
| `max_von_mises_without_flat_pa` | the largest von Mises stress over the body's other elements, a value of `field.von_mises_pa` to the bit; left out when all the body's elements are near-flat |

A record written before `faces` has none of these four keys. They say where the element is, not which size would mend it.

The **shape** of a tetrahedron is `6√2 V / L³`, `V` its volume and `L` its longest edge: 1 for a regular one, 0 for a flat one. An
element on curved edges (section 17) is taken as the straight one through its four corners, so one that is squeezed only by its
curved edges is not seen.

`max_von_mises_without_flat_pa` is **the largest without near-flat elements, not the right value**. On finer meshes of two parts
the largest stress fell below it. It can also be too low: on another part it was 0.972 MPa, and the largest at a third of the
size was 1.143 MPa, at another place. To check a largest stress, give the faces at
that place a smaller mesh size and solve again. A smaller target size alone may leave the elements beside a thin wall as they are:
on NIST CTC-03 rc, whose largest stands at a relief cut in a sheet of 1.9 mm, 15.1, 10 and 7.5 mm give 1,160, 1,135 and 1,265 MPa,
while 1 and 0.0625 mm on the cut's two faces give 1,554 and 2,884 MPa. **At a sharp inner corner the stress keeps growing as the
mesh gets finer and has no final value.** Give the corner its real radius.

### 22.2 When it is written

- For a body whose largest von Mises stress falls by at least `FLAT_DROP` = 1 % when its elements of a shape below `FLAT_SHAPE` = 0.05 are
  left out. Near-flat elements that do not hold the largest stress write nothing.
- The shape limit comes from 39 public files that mesh, each under a pressure and a heat load: 50 different meshes and loads
  that solved. Every largest stress there that stood in an element with a dihedral angle below 5 or above 175 degrees, and fell
  by more than 10 % without such elements, stood at a shape of 0.034 or less (0.039 on one part solved later); every other one at
  0.158 or more, and on finer meshes at 0.076 or more. A limit of 0.02 misses four of the first five, and 0.1 takes in some of the
  finer meshes' sound ones. Both rules measure flatness, so this does not prove the limit independently.
- The survey neither supports nor contradicts the 1 %: its smallest such drop was 11 %, and one of 6 % came on a finer mesh. The
  1 % only keeps differences without meaning out.
- For `structural` and `thermo_structural` studies of either element order, on straight or curved edges. On several meshes
  it is of the structure's mesh, with listed bodies of those, and in an assembly of each instance's body by its record name.
  Under `coupling.thermoelastic` over a transient heat study it is of the load time, as the values are, not of the saved times.
- Otherwise the record has no such key and stays as it is to the byte. An empty or `null` value is never written.

**No `flat_maxima` does not mean that the largest stress is right.** Not covered:

- `min_principal_pa` and `max_principal_pa`, which such an element can set in the same way;
- the stress read at the nodes at order 2 (section 15.5), in which a near-flat element counts as much as any other at its nodes. On
  nine public parts at order 2 with up to 204 near-flat elements, under one load each, leaving out every node they touch
  changed no body's largest nodal value; the false largest values found were all first order's;
- the exports: VTU and XDMF hold every element's stress, near-flat ones too.

At order 1 the surface colours average by volume and hardly see such an element.

Like `stiff_cells`, the key is not part of what the record means: comparison, reproduction and the reuse keys ignore it. Readers
accept it or its absence, and refuse a malformed one or one in another place. A Studio from before this section does not read
a record that has the key.

### 22.3 The summary, its table and a sweep's

The summary (version 12 section 10) of a record with the key ends with `max_von_mises_without_flat_pa`, then
`bodies/<body>/max_von_mises_without_flat_pa` for each noted body that has the value. The first is the largest over the whole model,
the noted bodies taken without their near-flat elements; it is there only when it is below the summary's `max_von_mises_pa` and
every noted body has the value. No other line changes, and without the key the summary and its CSV are as before to the byte.

A sweep's record has no such key, but its points' summaries have these lines. The sweep's CSV then has the columns, with an empty
cell for a point without them.

### 22.4 What Studio shows

Beside the Bodies table of a structural result, a note names each noted body: its largest von Mises stress sits in a nearly
flat element and may not be reliable, and other stresses in such elements, principal stresses included, may not be either.
It gives the largest value without nearly flat elements, or says that every element is nearly flat, and ends: "To check a largest stress, give the faces at that place a smaller mesh size and solve again. A smaller overall size may leave the elements beside a thin wall as they are. At a sharp inner corner the stress keeps growing as the mesh gets finer and has no final value: give the corner its real radius."
The faces' size comes first: on CTC-03 a smaller overall size left the elements beside a thin wall as they were, so the
largest stress at a sharp corner seemed to settle, while smaller sizes on the two faces there made it keep growing. In
an earlier survey of noted parts, lowering only the curve tolerance once made the largest stress far worse. The record
says which faces are near the noted element (`faces`), as references of the document. Neither the largest value nor the value
without nearly flat elements is called right. A true largest stress could fall in a nearly flat element; that was not
seen in six cases. Half the size can keep the
same flat element where the curve tolerance sets the triangles there: on CTC-03 under a pressure it held the largest value
at h and at h/2, and a curve tolerance of 0.04 mm removed it. The table keeps the largest value and adds the other in
brackets. Where the noted body holds the table's largest value, the colour map's sentence says first that this value sits
in a nearly flat element, and then, where the value without such elements is still above the colours' top, that it is one
tetrahedron's mean which the nodes' averaging spreads, so the colours end lower.
The comparison and a sweep's table name the new summary lines in the page's language: "Largest von Mises without nearly
flat elements" ("납작한 요소를 뺀 최대 폰 미제스"), with the summary name as the title. No number of the shape limit or of
`FLAT_DROP` is written in the words.

## 23. A mesh size on a curved face

**Status: built in the worker.** The size a `mesh_size` condition gives a face also divides the face itself when it is curved
(the user's decision of 2026-12-24). Before, the worker sampled every curved face to the run's `h` and curve tolerance alone,
although version 6 section 8 asks for `size(x)`; the condition only refined the volume beside it, and a larger count of
elements round a fillet left the fillet as coarse as it was.

- **The size.** A face with the condition, and the edges round it, are sampled to the smallest of `h`, the condition's size and
  what the curve tolerance gives. A size above what the tolerance already gives changes nothing: a fillet of radius 4 mm has 4
  pieces across a quarter turn at 0.1 mm, whatever larger size it is given.
- **A contact.** The faces of two bodies that touch are one surface of the mesh, sampled once: to the smaller of the two faces'
  sizes. An edge that several faces share, of one body or of both, has the smallest size of them.
- **The faces beside it.** Their triangles grow from the shared edge as the volume's do, by half the distance: at distance `d` from
  the samples of a sized face the size is at most its size and `d / 2`. Without this a hole's wall under a rounded edge sampled at
  0.25 mm is fanned out from it, with angles down to 3.6 degrees; with it, 15.7. The distance is to the sized face's samples; a
  planar face has them on its edges only. A curved face that lies close to a sized planar face without touching its edges can so
  be coarser than `size(x)`.
- **A planar face** is still divided by the mesher, which reads the same sizes; the worker samples its curved edges to the size.
- **Too small a size.** The least number of triangles the sized faces need follows from their areas and edges. Above the limit of
  section 21.1 the model is refused with `reason` `triangles` before any sampling, and `triangles` is that number.
  `conditions` names the conditions to make larger, those whose faces need the most, until the others fit the limit;
  the run's size and curve tolerance do not change the number. The bodies are counted in order up to the one that passes
  the limit, so a condition on a later body can be named by the next refusal.
- **The kept mesh.** The worker's kept meshing input is keyed by each face's size too. How the faces are grouped into conditions,
  and the conditions' names and order, do not matter. The server's mesh key held the sizes already.
- A document without a `mesh_size` condition gives the same reply as before, to the byte.

**Not read.** A body's own `mesh_size` still sizes only the volume and the planar faces: the worker samples the body's curved faces to
`h`. Give the size to the faces to divide them.

**A worked example.** A strip 40 mm wide, 120 mm long and 4 mm thick, with a hole of 8 mm at its middle, is held at one end and
pulled at the other (Poisson's ratio 0, second-order elements, `h` 8 mm). Howland's solution for a hole of a fifth of the
width in a long strip (R. C. J. Howland, 1930) gives a largest stress of about 3.14 times the applied one; 3 is the value for an
infinitely wide plate.

| Size on the hole's wall | Largest von Mises stress over the applied stress | Nodes |
|---|---|---|
| none, or 2 mm | 2.63, 2.62 | 498, 519 |
| 1 mm | 2.75 | 783 |
| 0.5 mm | 3.00 | 1,514 |
| 0.25 mm | 3.06 | 4,300 |
| none, `h` 2 mm and a curve tolerance of 0.05 mm everywhere | 2.79 | 5,268 |

The size of 2 mm changes little because the curve tolerance of 0.1 mm already divides this wall at 1.79 mm. The stress still rises
at 0.25 mm; the strip is finite in length and held at its end, so 3.14 is a guide, not the exact value of this model.

## 24. The element limit by kind of run

**Status: built in the server and Studio.** Studio shows `heat_electric_only` under the mesh's counts, words `structure_elements`, and weighs the count line against these limits (the [workspace guide](workspace.md)). A CAD mesh had at most 600,000
tetrahedra for every run. A heat or electric solve on more fits in the time and memory limits of version 12
section 8, so this section first raised the limit for heat and electric runs to 900,000. A run with a structure kept
600,000 until 2026-12-28, when the user raised it to 750,000 on the measurements below. The section changes no other 3D document's limit (`mesh.element_count_limit`, 600,000 by default), the
meshing time limit or the margin of section 21.2.

| Run | Refused before meshing when the estimate is over | Refused when the mesh has more than |
|---|---|---|
| steady heat, transient heat, electric, Joule; the mesh route | 1,350,000 (1.5 × 900,000) | 900,000 |
| structural, thermo-structural, at element order 1 or 2 | 750,000 | 750,000 |

- **Before meshing**, `CAD_MESH_LIMIT` `reason` `elements` keeps its keys (section 21). `limit` is the run's mesh limit
  in the table. A heat or electric run's refusal adds `estimate_limit`, the 1,350,000 its estimate was compared with.
  The estimate is a guess: on the parts of the guide a mesh had 0.81 to 1.39 times it. So a part whose estimate is a
  little over 900,000 is meshed, and a mesh over the limit is then refused, after the 2 to 3 minutes that took.
  The count before meshing now stops at 1,350,000 for every run, so a count kept for one run serves the others alike.
- **On the mesh**, the mesher stops at 900,000 tetrahedra for every run (`CAD_MESH_LIMIT`, unchanged). A run with a
  structure in it then compares the mesh's own count with 750,000, after the mesh is made or taken from the meshes
  kept, and refuses with `CAD_MESH_LIMIT` `reason` `structure_elements`, `tetrahedra` (the mesh's) and `limit`
  (750,000). The mesh stays kept: a heat or electric run at the same settings takes it. Before this section, a mesh made for
  a heat run could not pass 600,000, the limit then, so no kept mesh was over a structure's limit.
- **Several meshes** (version 15 section 8): each mesh has the limit of the solves on it. A heat mesh of a
  thermo-structural study can have up to 900,000 tetrahedra beside a structure mesh of up to 750,000. On one mesh
  with study bodies (section 18) the whole mesh is compared with 750,000, as its estimate is.
- **Replies.** The mesh route's reply gains `heat_electric_only`: `true` when the mesh has more than 750,000
  tetrahedra, so that Studio can say the mesh serves heat and electric runs only. The count route of section 21.2
  answers `limit` 900,000, `estimate_limit` 1,350,000 and `structure_limit` 750,000; over `structure_limit`, it names
  a size for a structure run as well (section 21.4). An estimate's `limits.tetrahedra` is its run's mesh limit.
- **Time and memory** keep their rules and refuse on their own. At 900,000 tetrahedra the time model of version 12
  section 8 expects 154 s for steady heat, 255 s for an electric solve, 407 s for steady Joule heating, 335 s for 10
  steps of transient heat, and 0.9 s for each step beyond 10. So a transient heat run on 900,000 tetrahedra is refused
  for time above about 637 steps, where at 600,000 it was refused above about 990. The memory model expects 2.5 GB for
  heat and 3.1 GB for an electric or Joule run, under the 8,192 MB limit. The time model was measured up to 112,414
  tetrahedra; at 900,000 it is extrapolated.

**A structure's 750,000.** The user's decision, on first-order steel parts held on one face and pressed on another, solved one at a
time on four cores with 15 GB and a memory limit of 12,288 MB:

| Tetrahedra | Shapes | Most memory | Longest run |
|---|---|---|---|
| up to 744,000 | a cube, plates, a bar, blocks held at one end, NIST CTC-01, CTC-03, CTC-05 and FTC-09 | 7.9 GB (a thick block held at one end, factored) | 710 s (CTC-05 at 724,000) |
| 842,000 to 881,000 | the same shapes, and CTC-04, CTC-05, FTC-06, FTC-08, FTC-10 and FTC-11 | 9.4 GB | 925 s (CTC-05) |

Every run up to 744,000 was solved. Near 880,000 CTC-05 passed the 900 s limit of a run: its first iteration does not converge, and
about 4,900 steps of it are lost before a second one does. The others there took at most 454 s.

- **No allowance before meshing.** The meshes had 0.96 to 1.34 times their count, so a count over the limit seldom gives a mesh within
  it, and to find out takes about two minutes.
- **Order 2 has the same element limit**, and its own of 820,000 unknowns (section 15.6), which comes far below it.
- **Memory can refuse first.** The memory estimate before meshing refuses a first-order structure from about 552,000 counted
  tetrahedra on a computer of 8 GB (a limit of 6,144 MB), 740,000 at 8,192 MB, and none within the element limit from 8,300 MB. So
  on a computer of 8 GB the higher limit changes little.
- **Where the estimates are too low.** After meshing, thick blocks that are factored took up to 1.18 times the memory estimate, below
  600,000 tetrahedra up to 1.10 times; the watchdog stops a run that passes the limit. CTC-05 took 2.1 to 2.4 times its
  expected time at every size, and is not warned of.
- **Not measured**: other computers, a run without PyAMG, parts in a box of air, several bodies.

Not changed: the margin 1.86, the meshing time limit, the worker's limit of 300,000 fixed
triangles (section 21.3), and the default limit of other 3D documents.

## 25. A first-order structure factored where its iteration stalls

**Status: built in the server.** A first-order structural study solves its elastic system once; a thermo-structural
study solves it once at the heat study's temperature, and a coupled thermoelastic run once per interval. Above 10,000
free unknowns galerkin iterates such a system first, where the body reaches at most 3.5 from its supports, and factors it
only when the iteration is not accepted: the diagonal, and from 262,116 free unknowns AMG after it where PyAMG loads
(`simcase.structure3d.AMG_FROM_FREE`). Where the diagonal does not converge, its iterations are lost: on NIST CTC-05
at 40 mm, 3,109 of them took 34 s before a factorization of 9 s. This section factors such a system early when a
count says its factorization is cheap and fits.

- **The question.** At iteration 300 of the first diagonal run (galerkin's `first_pause`), the server foresees the
  iterations the run needs from its residual: 300 + L(300) × 200 / (L(100) − L(300)), L(i) the decades the residual
  of iteration i is above the run's target (infinite where it does not fall). Within half the run's own limit (three
  fifths of galerkin's cap) the run goes on, and nothing is counted. A run that converges before iteration 300 is
  never asked.
- **The count.** Otherwise the server counts the factorization in a child process limited to 0.15 of the run's
  memory limit (1,229 MB at 8 GB): the one-unknown-per-node matrix of the free nodes factored with galerkin's
  ordering, as order 2's referee does (section 15.4). It gives E, the factor's entries times 9; F, its multiplications
  times 27; and A, the elastic matrix's entries.
- **The rule.** The system is factored at once when the counted factorization, 2.35 × 10⁻⁵ E MB (order 2's
  bound without its base), fits in what the run's memory limit leaves beside what the run holds at that moment, and
  F is at most 74,000 A (`cad_fill.FACTOR_WORK_BUDGET`). What the run holds is its resident memory as the watchdog
  reads it (`cad_memory.resident_mb`), read at each question, so a heat factorization or a loop's saved fields held at
  the time count against the limit. Otherwise, when the count is stopped at its limit, fails or takes too long, and on
  a platform without a reading of resident memory, the run goes on as before.
- **With a temperature.** One question serves every elastic solve of a run, counted once: the structure of a
  thermo-structural study, each interval of a coupled thermoelastic loop and each solve of a table of E. The loop's
  operator (`simcase.LinearElastic3D`) is asked at every solve that iterates; the first solve answered to factor
  builds the factorization, and once the operator keeps one, every later solve of the loop is solved by it at once,
  unasked (`reuse_factorization`; its record's `solver` has 0 iterations and `factorized` true). A solve whose run
  goes on iterates as before until a factorization is kept.
- **What stays.** A run that goes on keeps its iterations and its bits. Which systems are iterated, the reach of 3.5,
  the AMG threshold and order 2 are unchanged.
  A machine without PyAMG asks the same question. The record keeps its keys: `solver.iterations` is 300 and
  `solver.factorized` true where the system was factored at the question. The corrected solve of section 15.5 is
  asked again and takes the same count.
- **Limit.** A later solve whose own iteration would have been accepted is solved by the kept factorization instead,
  and moves within that iteration's tolerance; in the coupled runs measured none did. Order 2 is not asked.
- **Kept factorization at once.** Coupled thermoelastic runs, one at a time, the run's seconds with each later solve
  iterating first and with the kept factorization at once: CTC-05 at D/6 371 and 87 (structure 334 and 54), at D/12
  281 and 106 (248 and 67), CTC-03 at D/6 815 and 127 (754 and 62). Every saved field of every interval is the same
  to the bit, CTC-03's 16 solves answered to go on included (their iteration was not accepted and the same
  factorization followed), and the peak is unchanged (1.51, 1.53 and 1.76 GB): the factorization was already kept.
- **A coupled loop.** A coupled thermoelastic run's loop (`coupling.thermoelastic`, E without a table) solves the
  same matrix at every iterate of every interval, so its question is asked at the first iteration of each solve
  (`cad_fill.LOOP_PAUSE_AT`) and answers to factor wherever the counted factorization fits beside what the run holds,
  whether or not the iteration is foreseen to converge; the work budget is not weighed. Factored once, the
  factorization is kept for every later solve. A factorization that does not fit, a count stopped or failed and a
  platform without a reading of resident memory iterate as before. Not changed: a run that factors today (the same
  bits), a table of E (a new operator per solve, asked as a structure is), a thermo-structural study solved once, the
  estimate's `memory_mb`, the refusals and the run's time limit (its time and its advice: section 21.2). **A loop whose iteration converged today now has the
  factorization's answers**, within the iteration's tolerance, and **holds more memory**. Measured, one run at a time,
  today and with the loop's question (run s, structure s, peak MB, largest change of temperature, displacement and
  stress over the field's largest value): a 100 mm steel cube at D/40 (65,543 tetrahedra) 140 and 30, 130 and 21,
  532 and 715, 2.4 × 10⁻¹⁴, 2.1 × 10⁻¹⁴ and 8.7 × 10⁻¹⁴; at D/60 (209,041) 837 and 98, 809 and 73, 1,253 and 2,464,
  2.4 × 10⁻¹⁴, 2.0 × 10⁻¹⁴ and 1.1 × 10⁻¹³; NIST FTC-11 AP242 at D/20 (93,082) 56 and 27, 40 and 11, 714 and 729,
  temperatures unchanged, 4.7 × 10⁻¹⁵ and 1.0 × 10⁻¹⁵. The cube at D/60 counted 7.3 GB beside 0.75 GB held, against
  the 8 GB limit, and 145,000 multiplications per matrix entry, twice the budget a single solve weighs.
- **Measured.** Thermo-structural studies at D/20, one run at a time, the structure's seconds today and with the
  question: NIST FTC-07 712 and 30, STC-07 321 and 32, CTC-03 36 and 14, CTC-05 52 and 14; FTC-11 is asked and goes on
  (3.3 s both). The whole runs took 109, 130, 37, 43 and 17 s, each within its estimate. The run held 0.4 to 0.7 GB
  at the question beside a counted factorization of 1.0 to 1.9 GB. A coupled thermoelastic run of CTC-05, refused at
  the 900 s run limit today, finished in 407 s (361 s of structure over 58 solves, one count of 1.2 s; measured with
  the former factor).
- **Answers.** CTC-03 and CTC-05 at D/20, the latter also with a table of E, keep every field to the bit:
  today their iteration failed and the same factorization followed, so the question only reaches it sooner.
  A coupled thermoelastic run of CTC-05 at D/6, given 3,600 s instead of 900 s today, keeps every saved field of every
  interval to the bit and takes 1,875 s today (1,840 s of structure) against 407 s (368 s) with the question.
  FTC-07 and STC-07 move by at most 7.2 × 10⁻¹¹ of the largest displacement and 2.0 × 10⁻¹¹ of the largest von
  Mises stress; their temperatures are unchanged. A heated run that factors holds its factorization beside the
  temperature: STC-07 peaked at 1.65 GB with the question against 1.32 GB today, within the rule's memory test.
- **Where the numbers come from.** 74,000 lies between the largest count measured where factoring at once was faster
  (30,042, CTC-05 at 6.64 mm) and the one measured where AMG was (183,694, a compact cube of 147,852 free unknowns);
  it holds for a memory limit above 8 GB too. On every body measured that fits 8 GB, the memory rule decides alone.
  The count's child peaked at 0.10 to 0.11 of the bound above 100,000 free unknowns, so a count stopped at 0.15 of
  the limit stands for a factorization of about 11 GB. The first runs that converged took 307 to 1,183 iterations;
  at iteration 300 those that did not converge were foreseen at 1.6 to 21 times half their limit, those that
  converged at 0.16 to 0.67 times.

## 26. A largest stress at the edge of a held face

**Status: built in the server and the record's reader.** Where a face is held in every direction, the stress at its edge may have no
final value: it can go on growing as the mesh gets finer. On 14 public parts, one small plane face held, the largest stress of a
first-order run stood there under a pressure on 9, under the part's own weight on 11 and heated on 10. The record says so, as a fact about the
place. It changes no value, field, limit or refusal, and it does not say that the stress grows: of 16 parts on which the place was meshed
finer, it grew by the survey's rule on 4 and settled on 1.

The record gains the optional top-level key `held_edge_maxima`, after `flat_maxima` (section 22) where there is one, and before `transfers`:

`{"bodies": {"body3": {"conditions": ["bc5"]}}}`

- `bodies` names the bodies whose largest von Mises stress stands there, in the record's body order. The largest is the one the values
  are read by: at order 1 the element with `max_von_mises_pa`, at order 2 the body's elements that meet at the node of
  `max_von_mises_nodal_pa`. It stands there when a corner of one of these elements lies on the edge. **So a largest stress up to about one element away
  from the edge is named too**, at either order.
- **The edge** is the outline of the faces that supports hold in all three directions, together or alone: a `fixed` face, or one whose
  `displacement` and `symmetry` conditions give all three components. An edge between two such faces is none. A face held in one direction,
  as at a plane of symmetry, is a mirror and is not meant.
- `conditions` are the ids of the supports that hold the face there, in document order.
- It is written for `structural` and `thermo_structural` studies of either element order. On several meshes it is of the
  structure's mesh; under `coupling.thermoelastic` over a transient heat study of the load time, as the values are.
- Without such a body the record has no key and stays as it is to the byte. **No key does not mean that the largest stress has a final
  value**: at a sharp inner corner it has none either.

On 27 second-order runs of nine of those parts (the other five are over order 2's limits at a tenth of their diagonal too) the key was written
on 20. On one of them the largest stood more than half the mesh size from the edge, 0.8 of it; on 13 it stood on the edge itself.

Like `flat_maxima`, the key is not part of what the record means: comparison, reproduction and the reuse keys ignore it. Readers accept
it or its absence, and refuse a malformed one or one in another place. A Studio from before this section does not read a record that has it.

## 27. Adding files to an assembly

**Status: draft, not built.** Separately saved STEP and IGES files can be brought into one assembly. This section
is the contract for that. It adds no key, no command and no version: the document it produces is a version 16
assembly that today's readers take. The work is Studio's editing; section 27.4 says why the worker and the server need
nothing new.

### 27.1 What it builds on

- The listing (`--step-list`, `--iges-list`) and its `tree` (section 4.2.1), and Studio's assembly built from it
  (section 4.2.2), with unplaced imports (section 4.2.3).
- An assembly's own `files`, each held once, which any part definition's import may name (section 4.2.4).
- Version 13's editing: `makeCadAssembly`, `insertCadPart`, `addCadInstance`, `setCadPlacement` and the constraints
  (version 13 sections 5 and 8).
- The replay of an assembly gives each part definition the files it names from either place (section 4.2.4), and the
  server's time limit counts each file once.

### 27.2 Adding a file to an assembly

`addCadFile(doc, {name, text, listing, solids})` returns `{doc, parts, instances}`: the new part definitions' and
instances' IDs, in document order. `listing` is the file's listing reply; `solids` the solids the user chose where
the file has no tree, as the part import chooses them (`null` where it has one). One call is one history entry.

- **The file.** It joins the assembly's `files` once. The add looks for a file with the same SHA-256 (version 7
  section 3) in the assembly's `files` and in every part definition's. When the products it adds are all products
  the document already reads from that file (below), no file is added or moved: the add makes instances only. When it
  adds another product of a file a part definition holds, that file moves to the assembly's `files` in the same entry,
  its ID kept, so that every part definition can name it (section 4.2.4); from then on it is replaced by section 4.3's
  assembly path. A file held nowhere joins the assembly's `files`.
- **A file with a tree** (`tree` not `null`): section 4.2.2's construction, with its part definitions appended after
  the existing ones and its instances after the existing instances. Each instance has `source` and is placed where
  the file places it.
- **A file without a tree**: the chosen solids become one part definition named after the file (section 4.2.2's
  rule for names), with one placed import per solid (no `unplaced`) and one instance at the identity, so that they
  stay where the file draws them, as section 4.2.2 places the solids outside every product.
- **Constraints.** Each new instance gets one `fixed` constraint, as section 4.2.2 does, so the assembly stays
  determined and runs. The notice says that it holds the part where it stands and is not a structural support. The
  user deletes it to place the part by mates. Without any constraint on an instance a run is refused with
  `CAD_ASSEMBLY_CONSTRAINTS` (version 13 section 5): its `params.free` lists the instance with 6 degrees of freedom,
  3 translations and 3 turns, and Studio says which part can still move.
- **The same file again.** For a product the document already reads from that file (the same file, `item`,
  `occurrence` and `unplaced` in a part definition's imports, in the same order), no part definition is made: its
  new occurrences become instances of the existing part definition. A file without a tree whose chosen solids are
  exactly an existing part definition's placed imports gives a second instance of it. A new instance whose
  placement equals, number for number, that of an instance of the same part definition already in the document is
  moved beside it: by 1.1 times the part definition's bounding-box width along x, in +x, and on to the next such
  step while that place is taken, so a third copy stands two steps away. The notice gives the distance moved.
  Standing where the file places it, on the first, the copy would show nothing new on the screen, and after the
  first a file's placement says nothing about where a copy belongs. An instance placed by hand on another is refused
  by a run as interference (`CAD_MESH_UNSUPPORTED` `overlap`, version 13 section 7), as before.
- **Units.** The assembly's `unit` stays. Placements are converted from the listing's millimetres by one division
  (section 4.2.2), and each solid is read at its own stated unit (section 4.7), so a file in inches added to an
  assembly in millimetres keeps its true size and place.
- **Physics.** The new bodies have no body entries (no material), as a new import. The contact notice of version 13
  section 7 lists the pairs that appear after the next replay, bonded by default.
- **Refusals**, before any part is read; the document stays as it was. In this order, the first that applies:

  | Code and reason | When | `params` |
  |---|---|---|
  | `CAD_IMPORT` `placement` | an occurrence mirrors or scales, as section 4.2.2 | `{reason, occurrence, determinant, scale}` |
  | `CAD_IMPORT` `size` | the files would hold more than 10 MiB of text (a file already held adds nothing) | `{reason, bytes, limit}` |
  | `CAD_IMPORT` `assembly_size` | more than 64 instances or 32 part definitions after the add | `{reason, instances, instance_limit, part_definitions, part_definition_limit}`, the counts after the add |
  | `CAD_ASSEMBLY_LIMIT` `bodies` | more than 256 bodies over all instances after the add (the listing gives the solids, so this is known before reading) | `{reason, count, limit}` |
  | `CAD_SIZE` | the document without the file texts over 128 KiB | `{bytes, limit}` |

- **Undo.** One step: the undo gives back the document as it was before the add, byte for byte (the files, part
  definitions, instances, constraints and `next_id`), and the redo the document after it.

### 27.3 Starting an assembly from a part document

A part document becomes an assembly by `makeCadAssembly` (version 13 section 8): a new model whose one part
definition is the part document's geometry and whose one instance stands at the identity with `fixed`. The part
document, its history and its runs are not changed: its runs stay the part's, shown as runs of the earlier model,
and the assembly starts with none. Adding a file to an open part document is that conversion followed by
`addCadFile`, two entries in the new model's history, so one undo goes back to the converted assembly.

What moves, with every body and face qualified by the instance: the commands (clean-up, regions, imports with
their `accept`, `unplaced` and `surfaces`), the materials, body entries, interfaces, conditions (their `unresolved`
items included) and studies. The part's files stay in its part definition, so that replacing a file there (version
13's `editCadPart` with the file replacement of stage 7c) works as today; section 27.2 finds them by their SHA-256.
One change to today's `makeCadAssembly`:

- **A study's `bodies`** (section 18.1) are qualified too. Before this change they were not, and the conversion of a
  part document with such a study was refused with `CAD_SCHEMA` at `/studies/0/bodies/0`.

Nothing of a part document is refused. An `enclosure` moves with its part definition and encloses that part's
bodies only (the enclosure around an assembly is planned, section 6.1): a part added later stands outside it or
overlaps it, which a run refuses as interference. When the assembly holds one, the add's notice names it and says
that the parts added later lie outside it. The converted assembly's runs mesh the part document's PLC, with qualified names (version 13 section 10).

### 27.4 Who changes what

| Part | Changes |
|---|---|
| Studio | `addCadFile`, the change of section 27.3, the import dialog's "Add to this assembly" beside "New model", the notices (a copy moved beside the first, `fixed` as a hold and not a support, an enclosure that does not enclose the new part, free instances), English and Korean |
| Readers, worker, server | nothing: no new key, command or request; the readers' checks of sections 4.2.4 and 7 already hold every document this section builds |
| Acceptance | the cases of section 27.5 |

### 27.5 Registered cases (proposed)

Plates A and B, 100 × 100 × 10 mm, each in its own STEP file, B's file drawing it on A (z 10 to 20 mm); A of
k = 200 W/(m K), E = 200 GPa, B of k = 50 W/(m K), E = 70 GPa, both ν = 0 (or the side faces on rollers).

| Case | What | Expected |
|---|---|---|
| AF1 | add A's file, then B's; steady heat: A's bottom face at 300 K, B's top 10,000 W/m² in, the sides insulated | top 300 + q (L_A / k_A + L_B / k_B) = 302.5 K, the shared faces 300.5 K, at every node to the solver's tolerance (the field is linear, exact at order 1) |
| AF1s | the same plates, structural: A's bottom fixed, 1 MPa pressure on B's top | σ_zz = −1 MPa throughout; top displacement p (L_A / E_A + L_B / E_B) = 1.9286e-4 mm |
| AF2 | one STEP file holding both plates (an assembly file, and a file of two solids) against AF1's two files | the same mesh and fields node for node (the same PLC), to 1e-12 of the rise |
| AF3 | A's file added twice | one file in the document, one part definition, two instances, the second beside the first (1.1 × 100 mm in +x), and a run not refused for overlap; the second moved onto the first (10 mm up), the top at 301.0 K (one material) |
| AF3b | an instance placed by hand where another stands | the run refused with `CAD_MESH_UNSUPPORTED` `overlap` |
| AF4 | a part document with two bodies, a repair, an enclosure, conditions, a study with `bodies` and a sweep, converted | the same tetrahedra count and record values as the part document's run; the study's bodies qualified |
| AF5 | limits: an add that would make 33 part definitions, 65 instances, 257 bodies, 10 MiB plus one byte, 128 KiB plus one byte | each refusal of section 27.2 with its counts and limit; the document unchanged |
| AF6 | undo and redo of an add | byte-equal documents before and after |
| AF7 | an added instance's `fixed` deleted | `CAD_ASSEMBLY_CONSTRAINTS`, `free` the instance with 6 degrees of freedom |
| AF8 | B's file written in inches, added to an assembly in millimetres | B's measures and placement as AF1's, to rounding |

### 27.6 Decisions

The coordinator decided the three questions of this section's draft on 2026-12-25:

- each added instance gets `fixed`, and the notice says that it is a hold, not a support;
- a part document whose part holds an `enclosure` converts, and the add says the enclosure does not enclose the
  added parts;
- a copy of an instance standing exactly where an instance of the same part definition stands is moved beside it
  (section 27.2).

## 28. Second-order elements in a steady heat run

**Status: draft, not built.** The steady heat run may be solved with second-order elements, order 1 staying the
default; Studio recommends order 2 for models where air, or another poor conductor, surrounds a part. Section 15.3
planned this ("the run's steady heat on its own at order 2"); this section is its contract.

### 28.1 The key

The steady heat run takes an optional `element_order`, the whole number 1 or 2, beside `h_mm` and
`curve_tolerance_mm`: on the synchronous route (`/api/model3d/cad/heat`), on a run without `study` in the run route,
and on a sweep whose points are steady heat runs (a sweep without a base study, version 12), where it applies to
every point. The estimate route takes it too. It is a setting of the request, as `h_mm` is, not a key of the
document: the document version stays 16. Absent, it is 1, and the run is today's, unchanged to the bit.

- `CAD_SCHEMA` at `/element_order` for a value that is not a whole number; `CAD_RANGE` at `/element_order` for a
  whole number other than 1 or 2.
- A study keeps its own key (section 15.1): `transient_heat`, `electric`, `joule` and `sweep` studies refuse
  `element_order` as they do today.
- The first version solves straight-sided ten-node tetrahedra only; curved second-order elements (section 17) on
  this run come later.

### 28.2 What it meets

The steady heat run reads constant conductivities, heat sources, fixed temperatures, heat fluxes and convection
(version 6). All of them are solved at order 2, on one body, bonded bodies and separated contacts alike (the
thermo-structural study's own heat at order 2 meets the same, section 15.3). Five things the first version leaves
out are not part of this run today:

| Not in the first version | Today | When it comes |
|---|---|---|
| a conductivity that depends on temperature, k(T) | no document has one (version 14 tables are E(T) and α(T)) | refused with `CAD_ELEMENT_ORDER` at order 2 until order 2 takes it (galerkin's order 2 has no conductivity model) |
| radiation | no CAD condition | refused as above (galerkin's order 2 refuses radiation) |
| transient heat | a `transient_heat` study, which refuses the key (section 15.1) | planned in section 15.3's order |
| Joule heating and the electric part | `joule` and `electric` studies, which refuse the key | later |
| a thermal contact resistance | no CAD key | refused as above (galerkin's order 2 refuses a contact conductance) |

### 28.3 The solve

The run solves as a thermo-structural study's own heat does at order 2 (`cad_structure_p2.steady_heat`, through
`structure3d_p2.solve_steady_heat3d_p2`), on the same ten-node mesh lifted from the run's mesh:

- **The iteration first**: conjugate gradients with the diagonal, or with AMG where PyAMG loads (`galerkin[amg]`,
  optional), accepted by galerkin's correction and its residual and heat-balance checks. The preconditioner is the
  order 2 structure's (`cad_structure_p2.preconditioner`); the record's `solver` and the refusal below name the one
  used. AMG's temperatures are the diagonal's within the iteration's tolerance, not to the bit: within 1.1 × 10⁻¹⁴ to
  9.8 × 10⁻¹³ of the largest rise on the parts of section 28.5. Without PyAMG the path and bits are the diagonal's.
- **No fallback that can run out of memory.** Where the iteration is not accepted, the system is factored only
  where the factorization's memory bound is within the run's memory limit, as section 15.4 guards the structure's,
  counted for one unknown per node: the compact bound 145 + 6.269 × 10⁻⁷ n² MB for n free unknowns first, then, where
  it does not fit, the referee of section 15.4 on the one-unknown matrix of the free nodes (145 + 2.35 × 10⁻⁵ MB per
  counted factor entry), in a child limited to 0.3 of the memory limit. Where neither fits, or the referee is capped or
  fails, the run is refused with `CAD_HEAT` `reason` `unsolved`, never factored. `params`:
  `{"reason", "unknowns", "factor_mb", "limit_mb", "preconditioner", "element_order", "factor_check"}`, `factor_check`
  `"n2"`, `"referee"`, `"referee_capped"` or `"referee_failed"`, and `factor_check_reason` where the referee failed, in
  the order of `CAD_STRUCTURE` `unsolved`. The message: "The heat system of {n} second-order unknowns was not solved:
  its iteration ({preconditioner} preconditioner) was not accepted, and factoring it would need about {factor_mb} MB,
  over the {limit_mb} MB memory limit. Use a larger mesh size or element order 1." With `referee_capped` it reads
  "would need more than {factor_mb} MB"; with `referee_failed`, "and its factorization's size could not be counted
  within the {limit_mb} MB memory limit". `{preconditioner}` is the one the iteration used, `diagonal` or `amg` in the
  server's message; Studio writes "AMG preconditioner" and "diagonal preconditioner" ("AMG 전처리", "대각 전처리" in
  Korean). A run whose iteration is accepted, or whose factorization fits, keeps today's path and bits.
- **The study's own heat too.** The same guard applies to a `thermo_structural` study's own heat at order 2, which
  takes the same call (an amendment of section 15.4's scope); its refusal ends the run before the structure, as a
  heat refusal does today.
- **What was measured.** Today's galerkin call iterates first (the diagonal by default) and factors without that
  guard. On NIST FTC-08 in its air box, on a mesh with the flat tetrahedra of a worker defect that a separate change fixes, the
  diagonal iteration on 723,685 unknowns was not accepted after 604 s; the factorization then grew past 8.5 GB, and
  under a 13.5 GB address-space cap it failed with `MemoryError` (without the cap the kernel ended the process). With
  the defect fixed, the same model's iteration is accepted in 385 s.
- **A part neither solves.** NIST FTC-07 AP242 at a twentieth of its diagonal (620,883 free unknowns): with the
  diagonal the iteration is not accepted and the run is refused as `unsolved` after 544 s (its factorization would
  need more than 241,813 MB); with AMG the iteration runs to the order 2 child's 900 s and the run ends as
  `CAD_HEAT_TIMEOUT`, and given 3,600 s for the measurement it was still not accepted after 2,806 s. Why it does not
  converge was not measured. Neither run stops early.
- **Time.** The solve child is given 900 s from its start after meshing (180 s at order 1); the iteration has no
  deadline of its own. A solve not done by then ends the run as `CAD_HEAT_TIMEOUT`, on `/api/model3d/cad/heat` and
  on `/api/model3d/cad/runs` alike (and at each point of a sweep); a study run's `CAD_RUN_TIMEOUT` does not apply.

### 28.4 The record

The record keeps its kind and version (`cad-steady-heat-v4`), and an order 1 record is unchanged to the bit. At
order 2, as section 15.5 writes a study's:

- `mesh` gains `"element_order": 2` and `"quadratic_nodes"`; `solver`, after `mesh`, is
  `{"preconditioner", "iterations", "factorized"}`;
- `temperature_k` holds every node, the N vertices first, then the edge nodes, and `quadratic_edges` places them;
  `nodes_m`, `tetrahedra` and `surface` stay the linear mesh's, so a reader of order 1 fields reads the first N
  entries as before;
- `values` are defined as at order 1 over every node: the rates per name from every held node, vertex and edge, the
  balance, and per body the largest and smallest temperature over every node (an edge node can lie outside its
  vertices);
- the summary echoes `["element_order", 2]` first.

### 28.5 Size, memory and time

Measured with the iteration on the diagonal (PyAMG not used), on a 4-core machine with 15.7 GB, the solving
process's peak resident memory, 11 runs from 51,296 to 757,690 tetrahedra (public parts in air boxes, a cube in a
box, two parts alone):

| Model | Tetrahedra | Peak MB | Order 2 solve s, diagonal | with AMG |
|---|---|---|---|---|
| cube 50 mm in a box | 51,296 | 454 | 3.8 | |
| the same, air 2.5 mm | 225,950 | 1,505 | 34.5 | |
| NIST FTC-06 alone | 156,951 | 1,086 | 54.9 | |
| NIST FTC-06 in a box | 311,689 | 2,023 | 121.0 | 41.7 |
| NIST CTC-05 in a box | 366,630 | 2,327 | 164.5 | 58.1 |
| NIST FTC-08 in a box | 534,367 | 3,263 | 385.0 | 138.2 |
| NIST FTC-06, air 5 mm | 757,690 | 4,576 | 395.0 | 132.1 |

- **Memory.** The order 2 line `steady_heat_p2` of section 15.6, 190 MB plus 20.759
  MB per 1000 tetrahedra, was fitted on factored runs; it gives 15.9 GB for the last row, which a 14 GB limit
  refuses. For this run, iterated: 190 MB plus **6.7 MB per 1000 tetrahedra**, by section 15.6's rule (every
  measured run at most 0.90 of its estimate: these are 0.85 to 0.89; 6.60 is the least slope that meets it). It
  admits about 2.06 million tetrahedra at 14 GB, so the element limit (section 24) binds first. The line serves this
  run only: a `thermo_structural` study's own heat keeps `steady_heat_p2`, so that no other run's refusal changes. It
  was measured up to 757,690 tetrahedra; once built, a model near the element limit is measured and added here, and it
  must stay at most 0.90 of its estimate. A factorization, where section 28.3 allows one, is guarded by its own bound.
- **Before meshing.** The run solves once on one mesh, so before meshing its memory is taken at 1.2 times the count
  (`cad_limits.HEAT_RUN_ORDER2_MEMORY_FACTOR`, as a first-order structure solved once is), not at version 12's 1.86. The
  line then reaches the default 8,192 MB at about 995,000 counted tetrahedra, above the heat run's element limit, so it
  stops none of those before meshing: NIST FTC-06 rd in its box with the air at 4.6 mm counts 740,270, estimated 6,142 MB
  (9,416 MB at 1.86, which 8,192 MB refused), meshed 885,915 and peaked at 5,091 MB. After meshing the memory is taken at
  the mesh's own count, as before (`CAD_RESULT_LIMIT` `memory`). An air box can mesh 1.05 to 2.7 times its count, so
  under a smaller memory limit a run that passes before meshing can still be refused once meshed.
- **Time.** The order 2 solve took 0.07 to 0.99 s per 1000 tetrahedra without PyAMG: 0.07 to 0.72 on the 11 runs
  above, 0.10 to 0.99 on six more (the conditioning, not the size, sets it). With PyAMG it was about three times
  faster: 0.13 to 0.26 on four of the 11, 0.08 to 0.41 on the six. Order 2 takes 4.7 to 19 times the order 1 solve
  with the diagonal, 4.5 to 6.5 times with AMG. The six were each run alone with both iterations, steel with a fixed temperature on one face and a heat flux on the opposite one: a plate at 5,240 and
  668,399 tetrahedra, NIST CTC-03 and CTC-05 at D/20, STC-07 at D/20 and D/26
  (`tests/simcase/data/cad_time_heat_run_order2.json`). AMG's peaks were 0.69 to 0.87 of the iterated memory line.
- **The time line.** Without PyAMG, `time_s` is 2.2 s plus **1.25 s per 1000 tetrahedra**. The slope is above the
  largest (whole run s − 2.2) per 1000 tetrahedra of the six with the diagonal, 1.205 (STC-07 at D/20), so each of them
  took 0.30 to 0.97 of its line. It was 1.05, the order 1 run's slope plus 0.75 for the order 2 solve; STC-07 took 1.15
  and 1.02 of that at its two sizes. At 1.25 the time warning (over 900 s) starts at 718,240 tetrahedra, below the
  element limit of 900,000. Where PyAMG loads and AMG preconditions the iteration (`cad_structure_p2.preconditioner`,
  as the structure's line chooses `TIME_SLOPE_P2_AMG`), the slope is **0.75 s per 1000 tetrahedra**
  (`TIME_SLOPE_HEAT_ORDER2_AMG`). The six with AMG reach 0.619 (STC-07 at D/20). The value was then checked on five other
  models, chosen before they were run, as the product's run with other loads (k 237 W/(m K), 1e6 W/m³ and convection to 293 K): NIST FTC-10 rb alone, a thin part (127,487 tetrahedra,
  33.4 s); CTC-01 rd alone, a block (144,549, 37.9 s); STC-06 alone (157,472, 43.2 s); FTC-06 rd in its box (311,689,
  92.7 s); and FTC-08 in its box at h 8 mm (640,756, 227.2 s). They took 0.34 to 0.47 of the line. With AMG no count
  under the element limit reaches the time warning (900,000 tetrahedra: 677 s).

### 28.6 What order 2 does and does not do

The user guide and Studio say this, and no more:

- **It brings the part's temperature much nearer** where air surrounds it: NIST FTC-06 in its box at the default
  mesh, the part's largest temperature 5.0 % of the rise low at order 1 and 0.6 % at order 2, against order 2 with the
  air at 5 mm; NIST FTC-08, 3.2 % of the rise higher at order 2. On the same meshes:

  | Model in its air box, default mesh | Tetrahedra | Part's largest K, order 1 / 2 | Air vertices below the ambient, order 1 / 2 |
  |---|---|---|---|
  | cube 50 mm | 51,296 | 4,900.1 / 5,015.3 | 0 / 0 |
  | NIST FTC-06 | 311,689 | 13,328.2 / 13,925.9 | 203 (lowest 1,332 K below) / 0 |
  | NIST CTC-05 | 366,630 | 28,697.5 / 30,056.3 | 184 (2,229 K below) / 9 (485 K below) |
  | NIST FTC-08 | 534,367 | 2,974.4 / 3,060.9 | 175 (68.2 K below) / 0 |

- **On a part alone it changes little**: at most 0.5 % of the rise on two public parts, at h = 10 and 1000 W/(m² K).
- **It does not keep every temperature within its bounds.** On a coarse convection face, temperatures can still fall
  below the ambient: NIST CTC-05 in its box, 9 vertices, the lowest 485 K below (1.6 % of the rise; 184 vertices at
  order 1). The remedy stays a finer mesh on those faces. Studio never says that order 2 removes them.

### 28.7 Who changes what

| Part | Changes |
|---|---|
| Server | the key on the three routes and the estimate, the solve of section 28.3 with its guard and refusal, the record of section 28.4, the memory line of section 28.5 |
| Studio | the heat run's choice (1 or 2, 1 by default, the recommendation for models with air), its estimate, the record reader, the refusal's words in English and Korean |
| Acceptance | the cases of section 28.8 |

### 28.8 Registered cases (proposed)

| Case | What | Expected |
|---|---|---|
| HO1 | a slab with a uniform source between two fixed temperatures | the exact quadratic temperature at every node at order 2, to the solver's tolerance |
| HO2 | a slab with fixed temperature and convection, no source | order 1 and order 2 equal at the vertices (the field is linear) |
| HO3 | NIST FTC-06 in its box at the default mesh | the part's largest temperature within 1 % of the rise of order 2 at air 5 mm; every vertex within [ambient, part's largest] |
| HO4 | a run whose iteration is not accepted and whose factorization does not fit a test memory limit | `CAD_HEAT` `unsolved` with its `params`, before memory runs out |
| HO5 | any order 1 run with and without `"element_order": 1` | byte-equal records |
| HO6 | an order 2 record read by Studio | the vertex fields as at order 1, the summary's `element_order` |

### 28.9 Decisions

- The memory line of this run is 190 MB plus 6.7 MB per 1000 tetrahedra (the user, 2026-12-25); a
  `thermo_structural` study's own heat keeps its line.
- Curved second-order elements on this run come after the first version (the coordinator).
- The record's `temperature_k` holds every node, as section 15.5 (the coordinator).

## 29. The element order a new study starts with

**Status: built in Studio; the reader, the worker and the server do not change.** The cases of section 29.3 were walked in the browser on
small models; in DO6 the test gave the run's refusal. Section 15.1 leaves a study without `element_order` at first order, and Studio used to write
new studies so. First-order elements bend too little: on 14 public part shapes at a twentieth of their diagonal, of the nine whose second-order
run fitted, seven deflected 12.6 to 41.1 % less at first order than on curved second-order elements, while straight second order was within 2.4 %.
(The curved run used nearly the same mesh size, so this is a comparison and not a proof of convergence.) A new structural study
therefore starts at second order where that fits. This is a maintainer decision of 2026-12-25.

### 29.1 What does not change

- **A document means what it says.** Without `element_order` a study is first order, in every reader, over HTTP and in Python. There is
  no value for "automatic": a document always names the order its run takes, so it solves alike on another computer.
- Studies that exist keep their order, also when they are copied, renamed or edited.
- Only `structural` studies on a part document of version 16 start this way. Thermo-structural studies, studies of an assembly and
  documents of an earlier version start at first order as before; second order was not measured there. Studio makes a document of an
  earlier version a version 16 document when it opens it, so there a new structural study starts at second order too and the studies the
  document came with keep theirs. An earlier version is met only over HTTP and in Python.
- The limits, their codes and the refusals of order 2 (sections 15.3 and 15.6) are as they are.

### 29.2 How Studio chooses

1. **At birth** Studio writes the study with `element_order` 2 and remembers, in the page and not in the document, that nobody has chosen it yet. The panel
   says "Second order, if it fits". It writes `element_order` only: no `element_shape`, so the edges are straight.
2. **At the first estimate** of the study, by **Estimate size** or before its first run, which then asks for the estimate itself, Studio asks at
   order 2, and at order 1 where order 2 is refused.

   | Order 2 | Order 1 | Then |
   |---|---|---|
   | an estimate without `time_over_limit` | not asked | stays 2 |
   | `CAD_MESH_LIMIT`, `CAD_ELEMENT_ORDER`, or an estimate with `time_over_limit` | an estimate | becomes 1: one edit of its own, which removes the key (absent is 1) and which one Undo takes back |
   | refused | refused | nothing is chosen; the refusal is shown, and the next estimate chooses |
   | another refusal (a missing support, a face without a place) | not asked | nothing is chosen |

   At order 1 the panel says which one it was, with the refusal's or the estimate's figures: too many elements, too many unknowns, too
   much memory, a time over the 900 s at which a run is stopped, or a study that order 2 does not solve. The last comes from the
   heat (a temperature table, several meshes, section 15.3), so a structural study alone does not meet it today. It
   also says that first-order results can be much too stiff in bending and their stresses too low.

   When the first run asks, the page shows that it is estimating, with Stop; the edit comes first, then the run on the edited document. Stop
   there starts no run and chooses nothing. An estimate that fails for another reason than the refusals above (the worker's time limit, the
   connection) chooses nothing either, and the run starts at order 2, as the document says. The server keeps the count of an estimate, so the
   run after it does not count again.

   On the 14 shapes the time decides nothing that the unknowns do not where PyAMG is installed: it passes 900 s from 196,800 counted
   tetrahedra, the unknowns their limit from about 202,000. Without PyAMG it passes from 151,900, so NIST FTC-10 starts at order 1 there.
   Two computers can therefore choose differently for a new study, as they can where the memory limit differs (section 31); the
   document then says which order, and at that order the two solve the same system.
3. **It chooses once.** After that, or as soon as the user picks an order, takes the edit back, reloads the page, or opens the document again or restores it from browser recovery, the order
   is the user's. A later change of
   the mesh size, a face size or the model never changes it silently: order 2 over a limit is refused as today, and **Solve at first order** is offered.
   A change of the study's kind before anything is chosen starts it anew: `thermo_structural` drops the key, and `structural` writes 2 again. After
   the choice a change between the two keeps the order (section 15.1).
4. **Past a limit only on the mesh.** The count before meshing is a guess, so a run at order 2 can still be refused after
   meshing (`CAD_RESULT_LIMIT` `unknowns` or `memory`; one of the 14 shapes was). The order stays 2, the refusal says that the mesh and not the estimate
   was over, and the same button is offered. The mesh is kept, so the first-order run does not mesh again.

### 29.3 Cases

| Case | Passes when |
|---|---|
| DO1 a new structural study on a small bar | the document holds 2; the estimate and the run are order 2 |
| DO2 a part whose order 2 is over the unknowns' limit and whose order 1 fits | the first estimate leaves the document without the key; the words name the limit; one Undo gives 2 again, and it is not changed again |
| DO3 a part over the limit at both | the document stays at 2 and a larger size chooses |
| DO4 a table of Young's modulus | refused at both orders, since a structural study has no temperature to read it at (`CAD_ELEMENT_ORDER`, then `CAD_MATERIAL_RANGE`): nothing chosen, both refusals shown |
| DO5 the size is made smaller after the choice, past order 2's limit | refused, the document unchanged, the button there |
| DO6 a run refused on its mesh | the document unchanged, the button there; the run at order 1 reuses the mesh |
| DO7 saved before any estimate and opened again, reloaded, or restored from browser recovery | order 2, not chosen again |
| DO8 the kind changed to thermo-structural and back before any estimate | no key, then 2, still to be chosen |
| DO9 Stop while the first run estimates; an estimate that fails | no run and nothing chosen; the run at order 2 and nothing chosen |
| DO10 a new thermo-structural study; a new structural study of an assembly; a document without the key over HTTP, of version 16 or 15 | order 1, and nothing to choose; over HTTP the record of the same document as before |

## 30. The CAD worker's memory limit

**Status: built** (the user's decision of 2026-12-25). It changes no reply that is given and no protocol: the worker does
not know of the limit.

**The limit** is half of the computer's physical memory: 4 GB on a computer of 8 GB, 32 GB on one of 64 GB. Where the server
runs in a container (a Linux cgroup, version 1 or 2) whose memory limit is smaller than the computer's memory, it is half of
that. `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB` sets another: a positive whole number of MB, or `off` for no limit. Any other
value is an error that names the variable, as one of `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` is, and no CAD request is answered
until it is corrected.

**How it is held.** The server reads the resident memory of the worker it started every 0.02 s (Linux the resident set,
macOS the physical footprint, Windows the working set) and ends the worker once it is past the limit. A worker that has
already answered is not refused. Where the computer's memory or the worker's cannot be read there is no limit, and nothing
fails.

**Refusal**, on every request of the worker (a listing, the import read first, a rebuild, the replay for meshing, a STEP
export, an upgrade):

| Code and reason | When | `params` |
|---|---|---|
| `CAD_WORKER` `memory` | the worker's memory passed the limit | `limit_mb`, a whole number; `peak_mb`, the memory last read, rounded up to one decimal, so always above the limit |

It never names the part as the fault, and the model is unchanged. The time limit and every other refusal are as before.

**What it does not cover.**

- The mesher, and the solves, which have a limit of their own (section 31).
- The server's own memory. It holds a reply's bytes whole: the reply of 24 instances of NIST CTC-02 is 376 MiB, and reading it
  and writing the page's reply took at most 1,142 MiB on Linux, 3,076 MiB before the server read the display meshes as arrays
  (`cad_reply`, the same reply to the bit).
- Two workers at once: each has the whole limit, so together they can use all of the computer's memory.
- What the worker takes between two readings: it was ended 5 to 23 MiB past the limit in the runs measured (Linux).

**Why not a limit of the system's.** Under a limit on the address space (`RLIMIT_AS`) the worker mostly ended without an
answer, and once it answered `CAD_IMPORT` `unmeasured`: a lack of memory given as a fault of the part.

**Measured** on Linux with 4 cores. The largest peak of 48 public parts was 592 MiB plain and 897 MiB in a 10 mm air box, in
the replay for meshing. A rebuild of 24 instances of CTC-02 took 3,102 MiB, of 64 instances 7,885 MiB (it runs out of
time first on that computer). A 25 KB file that places one solid very many times took 2,864 MiB to list, the most, since a listing holds
at most 10,000 solids. So nothing measured that answers within its time limit is refused on a computer of 8 GB; on one of
4 GB the last two kinds can be.

## 31. A solve's memory limit

**Status: built** (the user's decision of 2026-12-26). It replaces the fixed default of 8,192 MB of version 12 section 8. No key
changes: `limits.memory_mb`, `limit`, `limit_mb` and `memory_factor_mb` give the number in force.

**The limit** of one solve is, in this order:

1. `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`, as before a positive whole number of MB; any other value is an error that names it.
2. Three quarters of the computer's physical memory, in whole MB rounded down, or of the container's limit where that is
   smaller (the reading of section 30): 6,144 MB on a computer of 8 GB, 12,288 MB on one of 16 GB, 49,152 MB on one of 64 GB.
3. 8,192 MB where the memory cannot be read.

A server reads the memory once and keeps that limit until it ends. It gives its number to each solve it starts, so the
estimate, the refusals before and after meshing, the watchdog and the solve's own choice of a method use one limit.

**What it decides.** Not only what is refused:

- **Refusals**: `CAD_MESH_LIMIT` `memory` before meshing, `CAD_RESULT_LIMIT` `memory` on the mesh, and the same while solving, when the
  watchdog stops the solve (version 14 section 9).
- **The method**: whether a second-order structure or heat may be factored (sections 15.4 and 28.3), a first-order structure is factored where
  its iteration stalls, and a coupled loop is factored once (section 25).
- **Figures of an estimate**: `memory_factor_mb` where the limit cuts it, and, for a coupled loop, whether its factorization is expected to fit,
  which its time and its advice follow (section 21.2).
- **The order a new structural study starts with** (section 29): where second order is refused for memory it starts at first order.

**So one model can be solved by another method on another computer, or start at another order.** Where both solve, the answers
differed only by rounding on the five second-order parts measured: a plate, a bar, a plate with a hole and NIST CTC-01 and FTC-06, at second order with 166,593 to 761,271 unknowns, were solved by iteration and by factorization, and the displacements
differ by at most 6 × 10⁻¹⁶ of the largest and the stresses by at most 3 × 10⁻¹². What differs is the time, 52 to 451 s against 21 to
130 s, and whether it is solved: at 2,048 MB NIST FTC-09, a thin plate, is not factored, and its iteration is not accepted after 422 s; at 8,192 MB
it is factored in 22 s, with 1,906 MB. To have one limit on several computers, set the variable.

**Against the fixed 8,192 MB**, for 30 public STEP files at a twentieth of their diagonal, refused for memory before meshing:

| Computer | First-order structures, of 30 | Coupled loops, of 30 | Second-order structures, of 19 |
|---|---|---|---|
| 4 GB | 2 | 12 | 10 |
| 8 GB | 0 | 2 | 0 |
| 16 GB and more | 0 | 0 | 0 |

At 8,192 MB none of them is refused. Above about 12,800 MB no run within its element limit is refused for memory before meshing (10,300 MB while a structure's limit was 600,000, section 24):
a coupled loop or a structure on several meshes is taken at 1.86 times its count, and at 12,288 MB it is refused from about 720,000. Large second-order parts
such as CTC-01 are factored from about 10,500 MB (from 21,000 MB before section 32).

**What it does not cover.** The limit is one solve's, and a server solves one at a time. The server and the browser took 1.6 GB together
while a part of 375,562 tetrahedra was solved. If a solve used all of its limit beside them and the system, a computer of 8 GB would
be short of memory by about 2 GB, and would slow down; the fixed limit left it short by about 4 GB. A CAD worker at work at the same time has its own limit of
half (section 30). A second-order factorization that just fits the limit takes 0.85 to 0.95 of it (section 32). Computers of 4, 8, 32 and 64 GB
were not used: their limits were set on one of 16 GB.

## 32. The memory counted for a second-order structure's factorization

**Status: built** (the user's decision of 2026-12-27). It replaces the referee's 145 + 2.35 × 10⁻⁵ MB per entry of section 15.4 for the
systems that galerkin factors by dense fronts. No key changes.

**Why.** That count is of the general factor (SuperLU). Since 2026-12-24 galerkin first makes a Cholesky factor by dense fronts for all but
thin and small meshes ([3D elasticity](../galerkin/elasticity3d.md)), and that takes about half the memory on large parts, so parts that would have
fitted the limit were iterated for minutes.

**The count.** With z the entries of the elastic matrix and m the most numbers the fronts hold at once, the factorization needs at most

> held + 60 + (42 z + 8.9 m) / 2²⁰ MB.

- z and m are counted on the nodes of the mesh, before any matrix is made (`simcase.dense_factor_counts_p2`), in the referee's child with its limits
  and its answers when it is stopped or fails. On the public parts that took at most 19 s and 1.2 GB, as long as the count it replaces.
- "held" is what the run holds as the factorization is about to begin. Before the solve that is 145 MB + 40 bytes per entry. Right before the
  factorization it is read (as the watchdog reads it), since an iteration that failed leaves its preconditioner and a heat solve its fields; where it then
  does not fit, nothing is factored and the refusal is `unsolved` with the count (section 15.6).
- 46 measured factorizations, from 0.5 to 11.2 GB, were 0.85 to 0.945 of it (`tests/simcase/data/cad_factor_fronts_p2.json`): boxes, plates, sheets, beams, two
  materials and nine public parts. The watchdog stops at 0.95 of the limit. They were made on Linux with glibc,
  to whose allocator the 8.9 bytes per number (8 and what it keeps) are fitted: on macOS and Windows the margin was not measured.

The compact model still comes first, and where it fits nothing is counted: up to about 113,000 unknowns at 8,192 MB.

**After a Cholesky factor that is refused.** It is refused for a nearly singular system: two materials whose stiffness differs 10⁸ times, or a
body that hangs on almost nothing (NIST CTC-03 AP242). The general factor takes more memory than was counted, so:

1. the Cholesky factor's memory is given back to the system first (measured with a factor of about 0.4 GB on Linux, macOS and Windows, and with one of
   several GB on Linux only);
2. a body that was not iterated yet (one that reaches far from its supports) is iterated;
3. only where the iteration was not accepted is the general factor tried. If the watchdog stops it, the run iterates once more, as section 15.4 says.

**What it costs.** A factored part takes 9 to 11 GB where its iteration took 3 to 4. A model that no method solves is refused later: one that was
refused after 370 s took up to 655 s.

**What it does not change**: the limit (section 31), the acceptance of a result, the limits of elements and unknowns, the estimate before the mesh
(`memory_factor_mb`, the advice and the time), and the counts of a first-order structure, a coupled loop (section 25) and steady heat (section 28.3).

**Public parts** at a twentieth of their diagonal and 12,288 MB, each solved alone on four cores, before and after:

| NIST part | Unknowns | Iterated before, s | Factored now, s | Peak before, MB | Peak now, MB |
|---|---|---|---|---|---|
| CTC-01 AP203 | 717,537 | 581 | 121 | 3,382 | 9,445 |
| CTC-01 AP242 | 716,292 | 716 | 135 | 3,388 | 9,746 |
| CTC-01 rd | 717,537 | 585 | 139 | 3,383 | 9,450 |
| STC-06 AP242 | 763,224 | 541 | 138 | 3,638 | 10,486 |
| FTC-10 AP242 | 650,430 | 447 | 133 | 3,102 | 9,633 |
| FTC-10 rb | 629,364 | 344 | 126 | 2,993 | 9,251 |
| FTC-06 rd | 761,271 | 538 | 148 | 3,626 | 10,908 |

The displacements and stresses differ by at most 5 × 10⁻¹³ of the largest. NIST CTC-03 AP242 at a tenth of its diagonal, which was not solved, is
solved in 557 s with 9,543 MB: iterated, refused by the Cholesky factor, and factored by the general one. FTC-06 needs 12,191 MB by the count, so a computer of 16 GB
that reports a little less still iterates it. Six parts of 15,888 to 233,007 unknowns that were factored or iterated before are solved the same way, to the same
bits and in the same time; so were four first-order parts.
