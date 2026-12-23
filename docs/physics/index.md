# Physics problems

**English** | [한국어](../locales/ko/pages/physics/index.md)

[Documentation home](../README.md)

Choose the physical problem before the execution interface. Several OpenPhysics
packages participate in a calculation, but not every physics combination or interface is supported.

| Physics | Reading route |
|---|---|
| [Electromagnetics](electromagnetics.md) | Start with a waveguide cross-section, then choose scalar/vector modes, a wavelength sweep or a rectangular cavity. 2D scattering uses the Python engine only; electrostatics, magnetostatics, axisymmetric and driven 3D documents are listed in the [capability table](../capabilities.md). PML/leaky modes are candidates requiring independent mesh and PML checks, not certified physical poles. |
| [Heat conduction](heat.md) | Choose steady or transient heat, then rectangular or material-region geometry. Boundary signs, Kelvin temperatures, time samples and per-depth quantities are part of the model contract. |
| [Electric conduction and Joule heating](electric-joule.md) | Distinguish a DC electric solve, one-way electric-to-heat transfer and temperature-dependent conductivity iteration. They have different inputs and convergence requirements; the latter is not a general coupled multiphysics framework. |
| [Mechanics and thermal coupling](mechanics.md) | Choose plane stress or plane strain and define displacement constraints and loads. Prescribed-temperature mechanics, steady heat-to-mechanics and selected transient-heat snapshots are distinct explicit workflows on the same mesh. |
| Flow | [First cooling calculation](../packages/galerkin/conjugate_heat_tutorial.md), [first flow in time](../packages/galerkin/transient_navier_stokes_tutorial.md), [pressure loss in a pipe](../packages/simcase/flow2d.md#example-pressure-loss-in-a-pipe), [2D](../packages/simcase/flow2d.md), [3D](../packages/simcase/flow3d.md), [porous](../packages/simcase/porous2d.md) and [variably saturated (soil)](../packages/simcase/richards2d.md) flow documents. Laminar only: check the Reynolds number. |
| Acoustics | [First calculation: a muffler](../packages/galerkin/acoustics3d_tutorial.md), [a loudspeaker box](../packages/simcase/acoustics3d.md#example-a-loudspeaker-box), [pressure and modes of a 3D fluid](../packages/simcase/acoustics3d.md), [a vibrating solid beside a fluid](../packages/simcase/mechanics_vibroacoustic3d.md), [the sound of a solid in open air or water](../packages/simcase/mechanics_vibroacoustic_exterior3d.md). |
| Flow | [Pressure loss in a pipe](../packages/simcase/flow2d.md#example-pressure-loss-in-a-pipe), [2D](../packages/simcase/flow2d.md), [3D](../packages/simcase/flow3d.md), [porous](../packages/simcase/porous2d.md) and [variably saturated (soil)](../packages/simcase/richards2d.md) flow documents, and [thin films](../packages/simcase/thin_film2d.md) in bearings and gaps. Laminar only: check the Reynolds number. |
| Acoustics | [A loudspeaker box](../packages/simcase/acoustics3d.md#example-a-loudspeaker-box), [pressure and modes of a 3D fluid](../packages/simcase/acoustics3d.md), [a vibrating solid beside a fluid](../packages/simcase/mechanics_vibroacoustic3d.md), [the sound of a solid in open air or water](../packages/simcase/mechanics_vibroacoustic_exterior3d.md). |


## Distinguish coupling direction first

1. **Electric → heat:** transfer the electric result’s Joule source into heat on the same mesh.
2. **Temperature-dependent Joule:** iterate temperature-dependent conductivity for the bounded steady electric/heat problem.
3. **Heat → mechanics:** call mechanics separately with steady or stored transient temperatures; no feedback to heat.

Each route links its exact inputs and rejection conditions. The suite-wide availability table is in the [overview](../overview.md).
Piezoelectricity and electrochemistry have JSON documents but no reading route here yet; they are listed there.
