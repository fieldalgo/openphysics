# Heat conduction

**English** | [한국어](../locales/ko/pages/physics/heat.md)

[Documentation home](../README.md)

Choose steady or transient heat, then rectangular or material-region geometry. Boundary signs, Kelvin temperatures, time samples and per-depth quantities are part of the model contract.

## First Python calculations

- [First heat calculation: a conducting slab](../packages/galerkin/thermal_tutorial.md)

- [Transient heat tutorial: where the input energy goes](../packages/galerkin/transient_tutorial.md)

- [First cooling calculation: a chip in an air channel](../packages/galerkin/conjugate_heat_tutorial.md)
- [First 3D heat document: a chip on a cooled plate](../packages/simcase/thermal_steady3d_tutorial.md)
- [First 3D heat document in time: a chip that warms up](../packages/simcase/thermal_transient3d_tutorial.md)
- [First 3D Joule heating documents: a copper strip that carries 232 A](../packages/simcase/joule3d_tutorial.md)
- [First unit cell: a circuit board with copper vias](../packages/simcase/homogenization_tutorial.md)
- [First freezing calculation: ice growing from a cold wall](../packages/galerkin/phase_change_tutorial.md)

## Execution routes and limits

Python and JSON/CLI support rectangular and region models. Studio supports rectangular models, and region models within its [region limits](../packages/simcase/thermal_studio.md#region-documents). Transient 2D heat takes flux/Robin sides in Python (constant, spatially varying or time-dependent) and as constants in JSON/CLI (not in Studio), and has no restart. Studio's 3D view runs steady and transient heat, the latter with constant fluxes and convection. For a subsequent mechanical solve, use the explicit coupling route below.

## Model documents and workflows

- [Headless steady heat in a rectangle](../packages/simcase/thermal_steady2d.md)
- [Steady outward-flux and convection documents](../packages/simcase/thermal_steady_boundary2d.md)
- [Headless transient heat in a rectangle](../packages/simcase/thermal_transient2d.md)
- [Heat documents with material regions](../packages/simcase/thermal_regions2d.md)
- [Steady heat on a 3D component (`thermal.steady3d`)](../packages/simcase/thermal_steady3d.md)
- [Temperature-dependent conductivity in heat documents (`temperature_table`)](../packages/simcase/thermal_conductivity_table.md)
- [Radiation exchange between surfaces in heat documents (`enclosure_radiation`)](../packages/simcase/thermal_enclosure_radiation.md)
- [Transient heat on a 3D component (`thermal.transient3d`)](../packages/simcase/thermal_transient3d.md)
- [Effective conductivity of periodic unit cells (`thermal.homogenization2d`, `thermal.homogenization3d`)](../packages/simcase/homogenization.md)
- [Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`)](../packages/simcase/conjugate_heat.md)
- [Natural convection in 2D documents (`thermal.buoyant2d`)](../packages/simcase/buoyant_flow.md)
- [Natural convection in 3D documents (`thermal.buoyant3d`)](../packages/simcase/buoyant_flow3d.md)
- [Natural convection in time in 2D documents (`thermal.transient_buoyant2d`)](../packages/simcase/transient_buoyant_flow.md)
- [Natural convection of a gas with large temperature differences (`thermal.low_mach_buoyant2d`)](../packages/simcase/low_mach_buoyant_flow.md)
- [State-space models from documents (`thermal.state_space3d`)](../packages/simcase/state_space3d.md)
- [Tutorial: effective properties of one cell, against laminate theory](../packages/galerkin/unit_cell_tutorial.md)
- [Multiphysics documents: steady heat coupled to the optical modes](../packages/simcase/multiphysics_document.md)
- [A finned heat sink, checked by hand](../packages/simcase/thermal_regions2d.md#example-a-finned-heat-sink)
- [Steady heat in Studio](../packages/simcase/thermal_studio.md)
- [Transient heat in Studio](../packages/simcase/thermal_transient_studio.md)


## Python contracts and formulations

- [Steady two-dimensional heat conduction](../packages/galerkin/thermal_steady2d.md)
- [Steady heat conduction on tetrahedral meshes](../packages/galerkin/thermal3d.md)
- [Transient heat conduction and energy balance on tetrahedral meshes](../packages/galerkin/transient_heat3d.md)
- [State-space models of a heat problem](../packages/galerkin/state_space3d.md)
- [Steady 2D outward heat flux and convection](../packages/galerkin/thermal_flux_robin.md)
- [Surface radiation to the surroundings, steady and transient 2D and 3D (Python)](../packages/galerkin/thermal_radiation.md)
- [Natural convection h(T) = h0 |T − T_amb|^n, steady 2D (planar and axisymmetric) and 3D (Python)](../packages/galerkin/thermal_radiation.md#natural-convection-ht-steady-2d)
- [Radiation exchange between surfaces of 2D enclosures, steady planar (Python)](../packages/galerkin/enclosure_radiation.md)
- [Radiation exchange between surfaces of 3D enclosures, steady (Python)](../packages/galerkin/enclosure_radiation_3d.md)
- [Temperature-dependent conductivity k(T), steady 2D and 3D (Python)](../packages/galerkin/thermal_nonlinear_conductivity.md)
- [Transient heat on a fixed P1 mesh](../packages/galerkin/transient_heat.md)
- [Solid–liquid phase change by the enthalpy method, transient 1D and 2D (Python)](../packages/galerkin/phase_change.md)
- [Solid–liquid phase change by the enthalpy method, transient 3D on tetrahedra (Python)](../packages/galerkin/phase_change3d.md)
- [Piecewise-constant materials on named regions](../packages/galerkin/multimaterial.md)
- [Natural convection with the flow solved: 2D steady Boussinesq (Python)](../packages/galerkin/buoyant_flow.md)
- [Natural convection in time with the flow solved: 2D transient Boussinesq (Python)](../packages/galerkin/transient_buoyant_flow.md)
- [Natural convection with the flow solved: 3D steady Boussinesq (Python)](../packages/galerkin/buoyant_flow3d.md)


## Validation records

- [Independent acceptance: steady heat conduction](../packages/galerkin/thermal_independent_validation.md)
- [Independent outward-flux and Robin thermal acceptance](../packages/galerkin/thermal_flux_robin_independent_validation.md)
- [Transient heat validation contract](../packages/galerkin/transient_heat_validation.md)
- [Transient heat independent acceptance](../packages/galerkin/transient_heat_independent_validation.md)
- [Independent headless thermal document validation](../packages/simcase/thermal_simcase_independent_validation.md)
- [Independent steady boundary headless acceptance](../packages/simcase/steady_boundary_independent_validation.md)
- [Independent steady thermal Studio validation](../packages/simcase/studio_thermal_independent_validation.md)
- [Transient Studio independent acceptance](../packages/simcase/studio_transient_thermal_independent_validation.md)


[Build a model](../modeling/index.md) · [Results and trust](../results/index.md) · [All physics](index.md)

[Heat-to-mechanics coupling](mechanics.md)

## Apply this to your model

- [Model a two-material wall, run it and inspect the heat flow](../packages/simcase/layered_wall_tutorial.md)
- [Choose units, signs and boundary conditions](../modeling/boundaries-units.md)
