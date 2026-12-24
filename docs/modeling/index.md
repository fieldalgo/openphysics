# Build a model: geometry, materials and mesh

**English** | [한국어](../locales/ko/pages/modeling/index.md)

[Documentation home](../README.md)

A calculation combines geometry, materials, a mesh, boundary conditions and a study.
`simcase` packages supported combinations into a JSON document; the Python route
composes package APIs explicitly.

| Stage | Responsibility and checks |
|---|---|
| Geometry and regions | Define the `simcase` domain/shapes or the mesher inputs. |
| Materials | Use `physmat` for optical properties/dispersion; follow solver/document contracts for thermal, electric and mechanical coefficients. |
| Mesh | Use `meshine` 2D triangles or the optional `gmshio` route; preserve region names and boundaries. |
| Physics, boundaries and units | Check the model-specific signs, units and boundary conditions in `galerkin`. |
| Study and execution | Select a supported `simcase` single/sweep/time study or explicit Python calls. |

Sharing a repository does not make arbitrary material/mesh/physics combinations
supported. In particular, optical dispersion models do not define thermal or electric conductivity.

## Geometry and mesh

- [meshine — a small quality triangle mesher for multi-material planar domains](../packages/meshine/overview.md)
- [gmshio — Gmsh meshes for the galerkin engine, without linking to Gmsh](../packages/gmshio/overview.md)
- [Geometry document: stage 0 contract](../packages/simcase/geometry_document.md)
- [Reading version 1 geometry (stage 1)](../packages/simcase/geometry_reader.md)
- [3D boxes and slab layers through meshloom (stage 5, experimental)](../packages/simcase/geometry_engine3d.md)
- [A layers component as a Wavebit RCWA stack (stage 3, first lowering, experimental)](../packages/simcase/geometry_wavebit.md)
- [Cell diagonals of the structured meshes](../packages/galerkin/mesh_diagonals.md)
- [Tutorial: analyse your own waveguide](../packages/simcase/waveguide_tutorial.md)


## Material properties and region assignment

- [physmat — material properties for physics solvers](../packages/physmat/overview.md)
- [Piecewise-constant materials on named regions](../packages/galerkin/multimaterial.md)
- [Heat documents with material regions](../packages/simcase/thermal_regions2d.md)
- [Temperature-dependent materials and coupled studies (CAD document version 14)](../packages/simcase/cad_coupled_studies.md)


## Documents and package boundaries

- [simcase — the model document and its headless runner](../packages/simcase/overview.md)
- [OpenPhysics architecture](../architecture.md)
- [Physics problems](../physics/index.md)

## Apply this to your model

- [Model a two-material wall, run it and inspect the heat flow](../packages/simcase/layered_wall_tutorial.md)
- [Choose units, signs and boundary conditions](boundaries-units.md)

- [Choose material data and its valid range](materials.md)
