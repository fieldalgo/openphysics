# When your problem is only partly covered

**English** | [한국어](../locales/ko/pages/getting-started/partly-covered.md)

[Documentation home](../README.md) · [What OpenPhysics can solve](../capabilities.md)

The [capability table](../capabilities.md) says what can be solved. This page is about common problems that it covers in part:
how far you get today, and what to use for the rest. The numbers were measured on 2026-12-24.

| Problem | What runs today | What does not | Use for the rest |
|---|---|---|---|
| [Water in a pipe or duct](#water-in-a-pipe) | laminar flow, up to a Reynolds number of about 2300 | turbulent pressure loss and heat transfer | a friction-factor formula |
| [Sound-proof enclosure](#sound-through-a-wall) | sound through one wall, bending included; modes of the air inside | a whole box with air inside and an open room outside | the wall, and the measured absorption of the lining |
| [Heat sink with a fan](#a-heat-sink-with-a-fan) | laminar air between two fins, and the metal with a given film coefficient | the fan's curve, turbulence, the whole sink with its air in one run | one channel for the coefficient, then the metal |
| Loudspeaker | box and port tuning ([example](../packages/simcase/acoustics3d.md#example-a-loudspeaker-box)); sound of a moving surface into open air from [Python](../packages/galerkin/acoustics3d_boundary.md) | the driver (coil, magnet and cone in one model) | the driver's Thiele–Small data for the cone's speed |
| Lens | rays through any shape from [Python](../packages/galerkin/ray_tracing.md); balls and prisms in a document ([`em.rays3d`](../packages/simcase/tracing3d.md)) | a lens shape in a document, diffraction, how bright the focus is | an optical design program for tolerances and coatings |
| Ultrasonic sensor | resonance of the piezo disc ([`piezoelectric.modes3d`](../packages/simcase/piezoelectric_modes3d.md)) and its response to a voltage | the disc and the sound it sends into open air in one run | the face's speed from the first run in the [open-air Python solver](../packages/galerkin/acoustics3d_boundary.md) |
| Magnetic levitation | force between magnets on one axis from [Python](../packages/galerkin/magnetostatics.md); drag of a coil over a moving conductor ([`em.moving_conductor3d`](../packages/simcase/em_moving_conductor3d.md)) | the lift over a moving conductor: it came out 13 to 22 % low, on some meshes with the wrong sign, and nothing warns; whether a magnet stays where it floats | permanent magnets alone never hold one another stably (Earnshaw); a guide, spin or control is needed |

## Water in a pipe

Work out the Reynolds number first: Re = ρ v D / μ. Above about 2300 the flow is turbulent and no document here gives the real
pressure loss. The [Spalart–Allmaras solver](../packages/galerkin/rans.md) is experimental, planar and not for engineering
results.

- **Laminar** (oil in a hose, water in a thin tube): [`flow.navier_stokes2d`](../packages/simcase/flow2d.md#example-pressure-loss-in-a-pipe)
  on an axisymmetric component. Oil of 0.04 Pa s at 2 m/s in a 12 mm hose (Re 522) loses 17,793 Pa/m; Hagen–Poiseuille gives 17,778.
- **Turbulent**: Darcy–Weisbach, Δp = f (L/D) ρ v²/2. For a smooth pipe and Re up to about 100,000, f = 0.316 / Re^0.25 (Blasius);
  for a rough one take f from the Colebrook equation. Water at 1.5 m/s in a 25 mm pipe has Re 37,350 and loses about 10.2 kPa
  in 10 m. A laminar formula would say 0.77 kPa.

## Sound through a wall

[`mechanics.vibroacoustic3d`](../packages/simcase/mechanics_vibroacoustic3d.md) couples a plate to the air on both sides. This is
a 1 mm steel wall between two 50 mm layers of air. The air is driven at 1 mm/s on one side and leaves without reflection on
the other:

```json
{
  "openphysics": "0.3", "name": "1 mm steel wall between two layers of air",
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 101},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "source", "thickness": 50, "material": "air"},
      {"name": "wall", "thickness": 1, "material": "steel"},
      {"name": "room", "thickness": 50, "material": "air"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"},
                "air": {"speed_of_sound": "343 m/s", "mass_density": "1.2 kg/m^3"}},
  "physics": {"wall": {"type": "mechanics.vibroacoustic3d",
    "supports": {"left": "roller", "right": "roller", "bottom": "roller", "top": "roller"},
    "outward_normal_velocity": {"z0": "-1 mm/s"},
    "specific_acoustic_impedance": {"z1": "411.6 Pa s/m"},
    "frequency": {"unit": "Hz", "values": [125, 250, 500, 1000]}, "element_order": 2}},
  "mesh": {"element_size": "20 mm"}
}
```

The sound that gets through has the pressure ρ c ω |u|, where u is the wall's displacement in the run's report. Against
ρ c × 1 mm/s, the wave the same source would send without a wall, that is 15.3 dB less at 250 Hz, 28.2 dB at 500 Hz and
39.5 dB at 1000 Hz. At 125 Hz it is 2.8 dB **more**: the wall and the air behind it resonate, as in a real small box.

- With `roller` on the four sides the wall moves as one piece. Take `"fixed"` and the real size to see its bending modes, which
  let more sound through.
- **The whole box does not run.** The solver for [open air around a solid](../packages/galerkin/vibroacoustics3d_exterior.md)
  takes no air inside it, and a document's air ends at its domain. Gaps and lining, which often decide the result, are not in
  this wall either.

## A heat sink with a fan

1. **One channel for the film coefficient.** Solve the air between two fins with
   [`thermal.conjugate2d`](../packages/simcase/conjugate_heat.md) at the speed the fan gives. Check that Re, on twice the gap, is below about 2300.
   The example here: aluminium (200 W/(m K)) 0.5 mm thick on each side of a 3 mm gap, 40 mm long, 50 W/m into each, and air entering the
   gap at 3 m/s and 300 K (0.026 W/(m K), 1.85e-5 Pa s, 1.18 kg/m³, 1190 J/(m³ K)).
2. **Give the inlet to the air alone.** Draw the air as a feature and name its side in `selections`, `{"inlet": {"boundary": "air.left"}}`.
   The name `left` also holds the ends of the metal at the inlet's temperature: 81 of the 100 W/m then left there, and the fins were
   5.3 K warm in place of 30.7 K. `W-INLET-CONDUCTION` says so. `inward_heat_rate_per_depth` in the summary (`inward_heat_rate` in 3D) shows
   the heat of each boundary; that of the inlet should be nearly zero. A few millimetres of duct before the metal, as wide as the
   gap, settle the corner as well: 30.9 K.
3. **Two warnings are common here.** `W-TEMPERATURE-OUTSIDE-DATA` says that the air is somewhere a little colder than any temperature you
   gave, `W-ENERGY-BALANCE` that heat in and heat out differ by more than 1 %. Both mean that the thin warm layer at the wall is not resolved.
   Take smaller elements until the metal's temperature stands still: here 0.3 and 0.15 mm differ by 0.05 K.
4. **The coefficient** is the heat per area of fin over the mean fin temperature less the mean air temperature, the middle of inlet and
   outlet (304.7 K). Here it is 48 W/(m² K); Shah and London's formula for developing temperature between plates, constant flux, gives 52.
5. **The whole metal** in [`thermal.steady3d`](../packages/simcase/thermal_steady3d.md) with that coefficient and air temperature as `convection`.
   One pitch of the sink, a 3 mm base and fins 20 mm high with 2 W, reaches 330.6 K in 4 s; the fin formula gives 330.5 K.

The same pitch with its air as `thermal.conjugate3d` had not finished after 7 minutes with 1.5 mm elements.
