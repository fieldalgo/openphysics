# Electric conduction and Joule heating

**English** | [한국어](../locales/ko/pages/physics/electric-joule.md)

[Documentation home](../README.md)

Distinguish a DC electric solve, one-way electric-to-heat transfer and temperature-dependent conductivity iteration. They have different inputs and convergence requirements; the latter is not a general coupled multiphysics framework.

## First Python calculations

- [3D DC conduction and Joule heating in a convection-cooled solid](../packages/galerkin/electric_steady3d.md)

- [First Joule calculation: electric power becomes heat](../packages/galerkin/joule_tutorial.md)

- [Temperature-dependent Joule tutorial: feedback and convergence](../packages/galerkin/temperature_joule_tutorial.md)

- [First induction heating calculation: a rod in a coil](../packages/galerkin/induction_heating_tutorial.md)

## Execution routes and limits

The Python electric API supports region conductivity and explicit Neumann gauges. JSON/CLI documents are [format 0.3](../packages/simcase/document_format.md): every value carries its unit, and `inward_current_density` and `inward_heat_flux` are positive entering the body. They take homogeneous rectangles for `electric.steady2d`, `joule.steady2d` and `joule.temperature2d` and material regions for all three; they have no sweeps or plots, and of these Studio runs only the region Joule documents ([Studio](../packages/simcase/electric_joule.md#studio-region-documents)). Temperature-dependent JSON gives `electrical_conductivity` as the declared `linear_resistivity` model, not arbitrary Python callbacks, and uses the Picard loop unless `iteration.method` is `"newton"` ([Newton iteration on documents](../packages/simcase/electric_joule.md#newton-iteration-on-documents)).

## Model documents and workflows

- [Electric and Joule heating documents](../packages/simcase/electric_joule.md)
- [Steady electric conduction on a 3D component (`electric.steady3d`)](../packages/simcase/electric_steady3d.md): the conduction alone, with a constant conductivity; in a [multiphysics document](../packages/simcase/multiphysics_document.md#a-conductivity-that-follows-the-temperature) the conductivity can follow the temperature, and Studio runs that chain
- [Steady Joule heating on a 3D component (`joule.steady3d`)](../packages/simcase/joule_steady3d.md): J·E as the heat, with a constant conductivity or one that follows the temperature; also in Studio
- [Transient Joule heating on a 3D component (`joule.transient3d`)](../packages/simcase/joule_transient3d.md): σ(T) by Picard per interval, a voltage window, headless
- [Thermoelectric coolers and generators on a 3D component (`thermoelectric.steady3d`, `thermoelectric.transient3d`)](../packages/simcase/thermoelectric3d.md): Seebeck, Peltier and Thomson effects, terminal currents, an external resistor, stepped currents
- [Induction heating of a 3D component (`em.induction_heating3d`)](../packages/simcase/em_induction_heating3d.md): stranded solenoid coils, 3D eddy-current loss as the heat source, one way; also in Studio
- [Induction heating of a body of revolution (`em.induction_heating_axisymmetric`)](../packages/simcase/em_induction_heating_axisymmetric.md): coaxial coils or a uniform axial field, one way; also in Studio


## Python contracts and formulations

- [Steady 2D electric conduction](../packages/galerkin/electric_steady2d.md)
- [Steady Joule heating](../packages/galerkin/joule_heating.md)
- [Temperature-dependent steady Joule heating](../packages/galerkin/temperature_joule_heating.md)
- [3D thermoelectric cooling and generation, steady and transient (Seebeck, Peltier, Thomson)](../packages/galerkin/thermoelectric3d.md)
- [Transient 3D voltage-driven Joule heating](../packages/galerkin/transient_joule_heat3d.md) · [Pulsed heater with thermal stress](../packages/galerkin/temperature_dependent_heater_3d.md)
- [PCB power planes: DC voltage drop with sipi.PowerPlane](../packages/sipi/overview.md#power-planes-dc-voltage-drop-ir-drop), built on the steady 2D conduction above


## Validation evidence

The three Python contracts and the JSON/CLI contract above record independent references, conservation checks and iteration acceptance conditions. Use their original thresholds.

[Build a model](../modeling/index.md) · [Results and trust](../results/index.md) · [All physics](index.md)
