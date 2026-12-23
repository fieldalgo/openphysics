# Guide: opening an assembly STEP file

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_assembly_step_guide.md)

[Documentation home](../../README.md) · [Workspace](workspace.md#dimensioned-cad-documents) · [Supported range and limits](cad_support.md) · [Contract](cad_document_v16.md#42-an-assembly-file-as-an-assembly-document)

A STEP file written from a CAD assembly places parts: one bolt used six times, a bracket used twice. Studio can open
such a file as an **assembly**: each part once, placed as many times as the file places it. This guide says what you
see and what to check. It describes CAD document version 16 section 4.2, which is a draft: until its acceptance
cases pass, Studio's import dialog keeps **Chosen solids into a part** as the default, and the assembly is the choice
beside it.

## 1. Choose how to open it

Choose **File › Import CAD file…** and pick the STEP file. Studio lists its solids, one row per placement: a bolt
placed six times is six rows, each with the path of the assembly it sits in and its instance name. When the file has
an assembly tree, the dialog offers two ways:

- **As an assembly**: one part definition per part of the file, one instance per placement (below);
- **Chosen solids into a part**: the rows you tick become bodies of one part, each where the file draws it, as
  for a file without an assembly. Use it to take a few solids out of a large assembly, or when the assembly is refused.

## 2. What the assembly holds

- **One part definition per part.** Each part of the file that holds solids becomes one part definition, named after
  the part. Studio reads its solids once, at the part's own position, whatever the number of times the file places it.
- **One instance per placement**, named after the placement in the file (else after the part), with the position the
  file gives it. Nested sub-assemblies are flattened: you see the parts, each at its final position, and not the
  sub-assemblies.
- **Solids of the top-level assembly itself**, and solids outside every part, go to one part definition named after
  the file (without its extension), placed where the file draws them.
- **Every instance is fixed** where the file places it, by one `fixed` constraint each. To place a part by mates
  instead, delete its `fixed` constraint and add the mates.
- **The file is kept once** in the model, however many part definitions read it.
- **Names** longer than 80 characters are cut, and two instances may have the same name: Studio tells them apart by
  their IDs, which the tree shows on hover.

Check the instance count and the overall size against your CAD system before you go on. A part placed with a mirror
or a scale cannot be an instance (below).

## 3. When the assembly is refused

The dialog says why, and the part import beside it stays open:

| What you see | Why | What to do |
|---|---|---|
| A placement is mirrored or scaled | Instances are rigid: a mirrored or scaled copy of a part is a different shape | Import the solids into a part, or save the mirrored part as its own part in your CAD system |
| More than 64 instances or 32 part definitions | The assembly limits | Import the solids you need into a part, or split the file |
| The model would exceed 128 KiB | Very many long names, often in Korean (3 bytes per character) | Shorten the names in your CAD system, or import fewer parts |

## 4. Replacing the file with a newer one

When your CAD model changes, replace the file rather than importing it again: Studio keeps your materials, conditions
and studies. The replacement is one step, undone as one step, with one notice:

- each instance is found in the new file by its part and its path, even when parts were added before it;
- an instance you have not moved takes its new position from the new file; one you moved, and one you placed by mates,
  keeps its own position and is named in the notice; moving an instance and moving it back counts as not moved;
- an instance whose placement the new file no longer has stays where it was, with its old shape, and is named in the
  notice;
- a part the new file no longer has keeps its old shape, and the old file is kept for it. When that would make the
  model's files exceed 10 MiB, the replacement is refused and nothing changes; delete those parts first, or open the
  new file as a new model.

## 5. Limits

- Studio reads the assembly's structure and positions, not its constraints: every instance starts fixed.
- A part's shape is the same in every instance to rounding (about 1e-13 mm on a 100 mm part), not to the last bit.
- The import preview and the enclosure around an assembly are not built yet ([supported range](cad_support.md)).
