# Guide: from a STEP file to a checked heat and stress result

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_imported_part_guide.md)

[Documentation home](../../README.md) · [Workspace](workspace.md#dimensioned-cad-documents) · [Supported range and limits](cad_support.md)

This guide takes a STEP file of a chip package through Studio: import, materials, cooling, supports, mesh, solve, and the
checks that tell you whether to believe the numbers. The same steps apply to your own part.

The file is [`chip_package_quarter.step`](../../../examples/simcase/chip_package_quarter.step), a quarter of a 16 × 16 mm
package in millimetres. The materials are illustrative, isotropic and linear.

| Solid, in the file's order | Size (mm) | k (W/(m·K)) | E (Pa) | ν | α (1/K) |
|---|---|---|---|---|---|
| 1 post | 0.2 × 0.2 × 0.2, below z = 0 | 0.01 | 1e8 | 0.25 | 15e-6 |
| 2 substrate | 8 × 8 × 0.6 | 15 | 26e9 | 0.25 | 15e-6 |
| 3 die attach | 4 × 4 × 0.1 | 1.5 | 3e9 | 0.35 | 60e-6 |
| 4 die | 4 × 4 × 0.3 | 130 | 130e9 | 0.28 | 2.8e-6 |
| 5 mould compound | 8 × 8 × 1.0, over the die | 0.9 | 20e9 | 0.30 | 10e-6 |

**Why there is a post.** Warpage is the shape a package takes when nothing holds it, but a solve needs supports, and Studio
supports act on faces; there is no point support. A small, soft post under the centre holds the height without bending the
package. Draw one in your own CAD model when you want free warpage.

## 1. Before you start

Install Studio as the [quick start](workspace_quickstart.md) describes. CAD models also need the CAD worker and meshloom's
compiled kernel: `pip install "openphysics[cad]"` adds both ([where Studio looks for the worker](workspace.md#dimensioned-cad-documents)).

## 2. Import

Choose **File › Import CAD file…** and pick the STEP file. Studio lists its solids. Before you import, check three things:

- the **size** of each solid in millimetres: a part 25.4 or 1000 times too large or small has a unit error in the file;
- the **status**: *Ready* or *Repaired on import* can be used; an open solid cannot;
- the **number of solids**: bodies that should be separate materials must be separate solids.

Import all five. Under **Touching bodies**, every pair that should conduct heat and force must be listed. Touching bodies are
bonded unless you separate them. A pair that is missing has a gap in the CAD file: close it there.

## 3. Clean up small shapes, and add air if you need it

This package needs neither step; go on to section 4. A machined or moulded part often needs the first one. Both are under
**Clean-up and regions** in the inspector, and nothing changes until you press **Apply**.

**Remove small features.** Small holes, fillets and chamfers set their own small elements and cost time.

1. Under **Feature** choose **Remove small features**, and under **Body** the part.
2. Give the **Largest hole diameter (mm)**, **Largest fillet radius (mm)** and **Largest chamfer width (mm)** to remove. Studio
   proposes 0.05 × the mesh size; type your own. An empty box leaves that kind alone.
3. Press **Preview**. Studio lists every group it found. Tick **Keep** beside each one that matters: a hole that carries a
   bolt or a flow, a fillet where you will read the stress, a hole or edge you want to cool or hold.
4. Compare the volume, area and face count before and after. Tick the box **I have checked this change** and press
   **Apply** in the bar over the view.

If some groups cannot be removed, the preview is refused and lists them. Press **Keep the … groups that cannot be removed, and
preview again** to remove the rest.

Do not remove a fillet and then read the stress there: a sharp inner corner has no finite peak stress. To see what a
clean-up changed, solve both versions once at the same element size.

**Add a region around the part.** Use this when heat must also pass through still air, a gel or a potting compound.

1. Under **Feature** choose **Enclosure**, then a **Shape** (**Box**, **Cylinder** or **Sphere**) and a **Margin** in mm.
2. Leave **Leave out the enclosed bodies** ticked, so that the new body has the part's shape cut out of it.
3. Press **Preview**, check the volume, then **Apply**. A new body appears; give it its own material in the next section.
4. Set the outside temperature or cooling on the faces of the new body, not on the part inside it.

The new body only conducts heat. Air that moves carries far more, so for a part cooled by moving air set convection on the
part's own faces instead, as this guide does. **Cavity** fills a closed void inside a body in the same way.

## 4. Materials, power and cooling

Give each body its material from the table, with density 2000 kg/m³ and specific heat 900 J/(kg·K) (a steady solve does not
use them). Then set, on faces picked in the view:

- the die body: heat source density **1.041667e8 W/m³**. That is 2 W over the whole 8 × 8 × 0.3 mm die, so 0.5 W here;
- the top of the mould: convection, 50 W/(m²·K), ambient 298.15 K;
- the underside of the substrate: convection, 800 W/(m²·K), ambient 298.15 K.

## 5. Supports and the study

- **Symmetry** on the faces at x = 0 of the substrate, attach, die and mould, and on their faces at y = 0.
- A **prescribed displacement** with z = 0 on the underside of the post.

Add a **Thermo-structural** study with the stress-free temperature 448.15 K, the temperature at which the mould cured.

## 6. Choose the element size: do not keep the default

Once the file is imported, the target size is the diagonal of the part's box / 20, here 0.573 mm
([the size chosen from the part](workspace.md#the-size-chosen-from-the-part)). It follows the part's extent, not its
thickness, so for a large thin part it is far too coarse; for this package it is near a third of the thickness. Studio solves
with linear tetrahedra, which are too stiff in bending, so a coarse mesh gives **too little warpage**. A run that
is clearly too stiff carries an estimate of how much in its record (`stiff_cells`), but a part 5 to 15 % too stiff may have none:
**no estimate does not mean that the result is accurate**.

- Start with a size about a third of the thickness of the whole part. The package is 1.6 mm thick, so start at 0.5 mm.
- Use **Estimate size** before you run: it gives the elements, memory and time.
- If meshing stops with *nearly flat tetrahedra*, no result is made. Try a size 10 to 30 % away. Studio removes most of them
  itself: this quarter meshes at every size tried from 0.25 to 3 mm. The whole package, not cut along its symmetry planes,
  meshed at 7 of 10 sizes from 0.5 to 3 mm and stops at 1.6, 1.5 and 0.8 mm.
- A size that meshes is not a size that is accurate: at 2 mm this package's warpage is 35 % too small.

Choose **Run study**.

## 7. Check the result

**1. Heat balance.** The two cooled faces must carry the heat you put in. Here they carry 0.5 W together. If they do not, a
source or a power is wrong.

**2. Reactions.** Nothing pulls on this package, so the post's force along z must be zero to rounding.

**3. Halve the element size.** One mesh tells you nothing about its own error. Run again at 0.25 mm and compare:

| Element size (mm) | Nodes | Hottest point of the die above ambient (K) | Corner minus centre of the mould's top (µm) |
|---|---|---|---|
| 0.7 | 1,306 | 17.530 | −32.17 |
| 0.5 | 2,149 | 17.563 | −34.21 |
| 0.35 | 4,599 | 17.689 | −41.41 |
| 0.25 | 9,969 | 17.758 | −44.51 |
| Reference | | 17.858 | −47.29 |

The reference is CalculiX 2.21 on an independent mesh of 20-node bricks, whose last refinement changed it by less than
0.04 %. Meshes can differ slightly between computers, and with them the last digits.

The temperature moved by 1.1 % between 0.5 and 0.25 mm: it is good enough. The warpage moved by 30 %: the 0.5 mm value was
not usable, and 0.25 mm is still 5.9 % low.

**4. Extrapolate.** For linear elements the error falls about four times when the size is halved, so
*w ≈ w(h/2) + (w(h/2) − w(h)) / 3*. Here that gives −47.9 µm, within 1.4 % of the reference. Use it as an estimate, and only
when a third size confirms that the changes shrink.

**5. Compare with a hand calculation.** The thermal resistance from junction to ambient is 17.76 K / 2 W = 8.9 K/W. If all
the heat left evenly through the underside, the convection alone would give 1 / (800 × 0.016²) = 4.9 K/W. The result must be
larger, since heat has to spread from the die, and it is.

## 8. Before you use it on your own part

- **Do not read peak stress at a corner where two materials meet.** In a linear model it grows without limit as the mesh is
  refined. Read deflections, average stresses or stresses away from the corner.
- **Read the peak stress in a fillet with curved second-order elements, and cut the fillet finely.** In the study choose
  second order under **Element order** and tick **Curve the edges along round faces**; in the mesh form set **Curve tolerance (mm, optional)** to at most 0.012 times the
  fillet's radius: 0.012 mm for a radius of 1 mm. That cuts its quarter turn into 6 pieces or more. On the one stepped bar measured
  the stress read at the nodes was then within 2 % of the reference. With the default tolerance a 1 mm fillet gets 2 pieces, and
  first-order elements gave 9 to 32 % less than the reference over radii of 1 to 10 mm. The tolerance holds for every curved face
  of the part, so the mesh grows; estimate its size first. On a part with many small fillets, 0.012 times the smallest radius for the whole
  model can be refused (too many elements, or a face that cannot be cut so finely); then use it on a model cut down to the
  region of interest, or accept fewer pieces. [The measurements](workspace.md#element-order-of-a-structural-study-version-16).
- **Curved parts can hide a poor convergence test.** Small holes and rounds set their own element size, so halving the target
  may leave the mesh almost unchanged. Compare the node counts, not just the results.
- **A STEP file that writes flat faces as surfaces of revolution** can stop at *The CAD worker exceeded its time limit*.
  Export the part again from the CAD system that made it, or save it through another one.
- **Not modelled**: plasticity and creep of solder, relaxation of the mould compound, and materials that differ by direction.

## Evidence

Two imported files are held to closed forms by `tests/simcase/test_studio_cad_imported_solve.py`: a two-layer strip
(Timoshenko, 4.3 % low at a quarter of a layer) and a tube under pressure (Lamé, 0.12 %). The third test runs this guide's
package at 0.5 mm and checks its heat balance and the post's force. The three files were written by truck, an independent
open-source CAD kernel.
