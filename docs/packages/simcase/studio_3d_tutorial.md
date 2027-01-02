# Tutorial: your first 3D heat model in Studio

**English** | [한국어](../../locales/ko/pages/packages/simcase/studio_3d_tutorial.md)

[Documentation home](../../README.md)

<!-- Every *italic* span in sections 1–7 is a quote of the running Studio. Emphasis uses **bold** only.
tools/studio_browser/model3d_tutorial_browser.mjs performs the steps and fails, naming the sentence, when a quote
is not shown; the Korean page must quote the same spans in the same order. -->

This tutorial walks through Studio's two experimental 3D cards in the model workspace: a copper via in a layer
stack, and a copper via through a slab. You find a face and its names, fix a temperature on it, run the steady
heat solve, read the hottest point and the heat rates, change a parameter and compare two runs, cut through a
layer and export the cut, meet a mesh that is too fine, move a cylinder across a side of its domain, and save the
project. Every *italic* text in the steps is what Studio shows, word for word;
`tools/studio_browser/model3d_tutorial_browser.mjs` performs the steps in a browser and checks each one.

Numbers that depend on the mesh (the hottest point, heat rates, node and tetrahedron counts and a cut's range) are
those of meshloom 0.0.2 on 2026-11-29 (Linux). Another meshloom may give other digits; the script then names the
sentence and both values, and this page is updated. The other numbers (sources, volumes, estimates and the
suggested sizes) do not depend on the mesher.

## 0. Before you start

Install the packages and start the workspace as the [workspace quick start](workspace_quickstart.md) describes;
the browser opens `http://127.0.0.1:8765/workspace`. 3D meshing needs meshloom's compiled kernel, which the
installed meshloom wheel contains (from a source checkout, build it as the
[development guide](../../development.md#environment) describes). A 3D model is experimental: its page, its words
and its files may change in any release ([3D models](workspace.md#3d-models-experimental)).

Use the language selector in the title bar to switch between English and 한국어 in the 3D editor. You can switch while editing. For a fresh tab with the layer-stack example already open in Korean, use `/workspace?card=layer-stack-3d&fresh=1&lang=ko` on your Studio server. The tutorial below uses the English labels.

## 1. Open the layer-stack card and find a face

In the **Library**, under **3D models (experimental)**, the card *Via in a layer stack (3D heat)* reads *Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)*. Choose it. The tree shows the component as *Component 1 · 3D · µm*, its parameters *t_ox = 10 µm · via_w = 20 µm*, and the layers with their z ranges, *sub · 0–500 µm · oxide · 500–510 µm · top · 510–610 µm (covered in part by 2 (via))*.

Select **Form result** in the tree: the server's check formed *4 regions · 22 faces* from the exact geometry, and lists each region's volume, such as *Si (top) Si (top) · 4000000 µm³*. That volume times the source density is the card's 4 W.

Pick the via's top face, in the view or in the **Faces** list (face 4). The **Names** box reads *Face 4 · z = 510 µm* and lists first, under *Selects only this face:*, the name that selects it alone, *via.z1*; under *Shared with other faces:* it lists the names that also lie on the oxide's top around the via, *stack.oxide.top also selects face 3*. Because the face is inside the model, it adds *Interior face: hide Si (top), the region above it, with Regions in the view toolbar to see it.*

## 2. Fix a temperature on a picked face and run

Pick the top face of the stack (face 5, *Face 5 · z = 610 µm*). Under **Use for** choose **Fixed temperature**: the name field becomes *Boundary name* and is filled with *z1*: the face is the domain's top, and Studio names it in the style the card already uses for the bottom face, z0. Both names the **Names** box lists for this face, domain.z1 and stack.top.top, select it alone. Type 330 in **Temperature (K)** and choose **Apply**. Messages say *Fixed temperature 330 K on z1.* and the tree adds *Fixed temperature 2*, *z1 · 330 K*, under Heat transfer (3D).

Select **Study 1 · Steady**. Before you run, it lists what the run solves: *Conditions: z0 at 300 K; z1 at 330 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.* Choose **Run**. Studio meshes the component and solves in a separate process (*Meshing*, *Solving*, *Done*). When it ends, Messages say *Run 1 complete: maximum 363.756 K at the SiO2 / Si (top) interface. Its results belong to that run; editing the model does not change them.*, and the dock heading reads *Run 1 · solved from the current model*.

The run's page lists its values. *Temperature, max (whole model)* is the hottest point of the whole model, here at a node the oxide and the top silicon share. The heat rate through *z0* is *-0.317556 W* and through *z1* *-3.68244 W*, and the line under the table gives their sign: *Heat rate: positive into the model, negative out of it (a fixed temperature that removes heat shows a negative rate).* Both rates are negative, so heat leaves through both fixed faces; together they carry the 4 W the source puts in. The mesh line reads *Mesh: 1,551 nodes, 6,774 tetrahedra (meshloom). These are the current inputs.*

The default mesh is coarse through the 10 µm oxide: against a converged independent reference, the card's default mesh gives a Tmax rise about 8 % too low ([steady 3D heat, limits](thermal_steady3d.md)). Read Tmax as a first estimate, and refine Mesh 1 before you rely on it. Run as shipped, before the fixed temperature of step 2, the card warns `W-HEAT-RESOLUTION` ([mesh check](thermal_steady3d.md#mesh-check)): that check compares with quadratic elements on the same mesh, which are themselves a little low there, so it reads about 6 % where the converged reference gives 8 %. Against that reference, a mesh control of 4 µm on the via brings it within about 2 %, and one of 8 µm within about 4 %; both end the warning. The runs of this tutorial carry `W-SOURCE-RESOLUTION` instead, which answers first.

## 3. Change t_ox, run again and compare

Select **Parameters** and set **t_ox** to 5 um. The tree's layers become *sub · 0–500 µm · oxide · 500–505 µm · top · 505–605 µm (covered in part by 2 (via))*, and the dock heading now reads *Run 1 · the model changed since; press Run to update*. Mesh 1's estimate grows at the same element size, *size 40 µm · Estimate 25,000 tetrahedra · about 9 s*: the thinner oxide is meshed with smaller elements.

Choose **Run** again. Messages say *Run 2 complete: maximum 362.299 K in Si (top). Its results belong to that run; editing the model does not change them.* The hottest point is now inside the top silicon, not on its outer surface, and the colour bar's line says so: *Colours span the surface, 300–362.244 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.* The run's page reads *Mesh: 3,899 nodes, 19,571 tetrahedra (meshloom). These are the current inputs.* and names the other run's mesh: *Run 1 has a different mesh: 6,774 tetrahedra (this run 19,571).*

Open **Compare**. It shows Run 1 as A and Run 2 as B, and says first *Different meshes (A: 6,774 tetrahedra, B: 19,571): the heat-rate rows compare runs on different meshes.* The table gives each value of both runs with B − A, and *Inputs that differ* lists *Parameter t_ox: 10 µm → 5 µm*. Its last line explains the sign: *Heat rates keep the run table's sign: positive into the model, negative out of it.*

## 4. Cut through the middle of a layer and export the cut

Show Run 2's result. In the view toolbar, beside **Section** and **Apply**, open *Middle of a layer…* and choose *oxide (stack) · 500–505 µm*. Studio sets the section to z = *502.5*, the middle of the oxide, and applies it: the result shows the exact cut of the run's field, *Cut z = 502.5 µm: 346.315–351.913 K.*, and the line under the cut's legend reads *Colours use this cut's range, 346.315–351.913 K (5.6 K).* The disclosure *Why steps show* under it explains the small steps you see on a cut.

Choose **Cut (CSV)** beside **Apply** (its accessible name is *Cut (CSV) of the section shown*). Messages say *Cut (CSV) saved as via-in-a-layer-stack-3d-heat-cut-z-502.5um.csv.* The file starts with *# cut plane: z = 502.5 um (0.0005025 m)* and its columns are *x_m,y_m,z_m,temperature_K*: coordinates in metres, whatever the component's length unit.

## 5. When the mesh is too fine

Select **Mesh 1** and set **Element size** to 2 um. Studio estimates the mesh before it starts one, and this one is over the limit: Mesh 1's page reads *Mesh is not available: see Messages.*, and Messages say *Component 1 needs about 19,057,500 tetrahedra; the limit is 600,000. Element size 10.2 µm: under a minute (estimated about 45 s). Finest allowed: 6.38 µm, about 599,783 tetrahedra (estimated about 3 min).* The first size meshes in under a minute; the second is the finest the limit takes. Each has a button, *Use 10.2 µm* and *Use 6.38 µm*, that sets the element size. The time is estimated from the number of tetrahedra; a slower machine can take longer.

The refusal's **Details** start with *Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.*; the engine's code and its sentence, with the estimate's formula, are under *For support*. Choose **Undo** to go back to 40 µm.

## 6. Move the cylinder across a side (copper via card)

Go back to the **Library** and choose *Copper via through a slab (3D heat)*. A project holds one 3D model, and this one holds the layer-stack model with its two runs, so Studio asks first: *Open Copper via through a slab (3D heat)?*, with *This project holds Via in a layer stack (3D heat); a project holds one 3D model.* and *Replacing drops Via in a layer stack (3D heat) from this project: its document and its 2 runs.* It offers *Save and replace*, *Replace without saving*, *Open in a new tab* and *Cancel*. Choose *Open in a new tab*: the layer-stack model stays in this tab, and the new tab starts its own project with the copper via card. It says *This tab was opened for one 3D model: it offers no browser recovery and keeps none. Use File › Save for a file you can keep.*

The card is in metres, *Component 1 · 3D · m*, with one cylinder, *r 0.3 m · z 0–1 m*. Select *1 Cylinder via* in the tree and set **cx** to 0.8. The cylinder then crosses the domain's side x = 1 m, which the builder does not take. Messages say *Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element size (0.1 m) to the side; r = 0.19 m forms.* Each named value has a button, such as *Use cx = 0.6 m*; Studio names a value only after its check has formed and estimated the mesh with it. The **Details** start with *Cylinder via in Component 1 crosses the domain side x = 1 m.*, and the engine's code and sentence are under *For support*.

Choose *Use cx = 0.6 m*: cx becomes *0.6* and the refusal goes. Close this tab.

## 7. Save the project, and what the file holds

Back in the first tab, choose **File › Save**. Without a file chosen yet, Studio asks for a name and says what the file holds: *The file will hold Via in a layer stack (3D heat) (2 runs).* Choose **Download**. Messages say *Project file untitled-project.json sent to your browser's Downloads: Via in a layer stack (3D heat) (2 runs).*

The project file is JSON with *"format": "openphysics-studio-project"* and *"version": 2*. Its model entry has *"kind": "model3d"*, and its session (*"application": "model3d"*) holds the document and the *2 runs*, each run's record with its values and surface map. It does not hold the mesh or the view: after opening the file, Mesh 1 meshes again, and a run's cut and probe need the run computed again ([project files](workspace.md#project-files)).

## 8. Limits you meet

- A project holds one 3D model (step 6); another 3D card opens in a new tab or replaces it.
- The default mesh's Tmax rise is about 8 % low against the independent scikit-fem P2 reference
  ([steady 3D heat](thermal_steady3d.md)); refine Mesh 1 before relying on Tmax (step 2).
- Cut and surface CSV files are in metres (step 4).
- The mesh estimate and its times are upper bounds, not measurements (step 5).
- The mesh, the cut and the view are not saved; the runs are (step 7). Browser recovery keeps the 3D model's last copy (Library › Continue where you left off, or Workspace tools › Restore 3D model from this browser).

## Draw a solid from a blank model

Choose **New blank 3D model** in the model library or the 3D workspace. The new tab opens an XY sketch in millimetres. Click the corners of a straight-sided outline in order, then click the first point or **Close outline**. Concave outlines work. Set **Plane Z** and a signed **Extrusion height**, then choose **Extrude solid**.

**Push/pull face** is active after extrusion. Drag a cap to change its elevation, or drag a side to offset its sketch edge. The wire outline previews the edit. Release to apply it, or press Escape during the drag to cancel. Drag empty space to orbit and see the underside. Undo reverses one complete edit. **Sketch on XY** starts another solid, including at a different Z elevation. Enlarge **Domain** first if the new solid would extend beyond it.

The generated solid is a polygon extrusion in the project file. Select **Mesh** to generate tetrahedra. For a steady heat study, pick an outer face, choose **Use for → Fixed temperature**, enter its temperature, and apply it before selecting **Run**.

## Sketch on a face and cut a pocket (CAD version 5)

Status: these steps need a Studio that reads CAD version 5 (the [version 5 contract](cad_document_v5.md) is being implemented). With a version 4 document, use the **Dimensioned sketch** card instead.

1. In a version 5 CAD document, choose **New sketch**, plane `XY`, then **Sketch on plane**. The sketcher opens and says *sketch x → +X, sketch y → +Y, normal +Z*.
2. With **Line**, draw the four sides of a rectangle. Start each side on the end of the last one, so that it snaps and writes a `coincident` constraint; keep each side close to horizontal or vertical so that it gets that constraint. Add an `origin` constraint on the first corner, then `length` 40 on the bottom and 20 on the right side. The diagnostics line reads *fully constrained*.
3. Under the sketch, **Add feature** → `extrude`, operation `new`, depth 10. The solid has six faces and 8,000 mm³.
4. Choose **Sketch on a face** and click the top face. Draw a 10 × 6 rectangle on it, fixed with two `coordinate` constraints at (15, 7) and two lengths. Add an `extrude` with operation `cut`, the plate's body, depth 4 and **Flip** on: a pocket of 240 mm³, so 7,760 mm³ remain.
5. Turn on **Push/pull face** and drag the pocket floor down by 2 mm: the cut's depth becomes 6 and the volume 7,640 mm³. **Undo** takes it back in one step.
6. Try a sketch on the plate's bottom face: the sketcher says that sketch y runs toward −Y, opposite to the first sketch, because the bottom face looks down.
