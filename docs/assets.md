# Bundled images, fixtures and data

**English** | [한국어](locales/ko/pages/assets.md)

This inventory connects bundled non-code assets to repository history and
generation inputs. The files listed below stay in the repository; the package
sdists and wheels do not ship them. The repository's original figures,
screenshots and fixtures carry its [Apache-2.0 license](../LICENSE); separately
identified material keeps the terms in [NOTICE](../NOTICE) and package
notices. Historical pictures are illustrations, not results from a new
validation run.

| Asset | Provenance and reproduction input |
|---|---|
| `examples/gmshio/hadley_rib_mesh.png` | `examples/gmshio/hadley_rib_mesh.py`, a plot of the example mesh |
| `examples/meshine/compare_with_gmsh.png` | `examples/meshine/compare_with_gmsh.py`, example mesh comparison |
| `examples/physmat/materials.png` | `examples/physmat/plot_materials.py`, plotted material functions; optical data retains the terms in `packages/physmat/NOTICE` |
| `docs/packages/simcase/geometry.png`, `mesh.png`, `results.png` | Screenshots of the project's own earlier Studio and SOI-strip example, introduced with the UI in commit `f44d7f8373f09ba9a7dbcd04066a0087485a3fd2` and retained through the package rename |
| `examples/simcase/soi_strip_results.png` | SOI-strip example plot introduced with the document runner and input in commit `07d4a89`; regenerated from the vector example with `python -m simcase run examples/simcase/soi_strip.json`; the plot path is now `packages/simcase/src/simcase/runner.py` |
| `docs/gallery/heated_plate.webp`, `heated_plate.png`, `coax.png`, `box_cavity.png` | Drawn by `examples/simcase/gallery.py` from `gallery_heated_plate.json`, `gallery_box_cavity.json` and the coax setup in the script; numbers and versions in the [gallery](gallery.md). The plate material values are approximate example inputs |
| `docs/gallery/public_benchmarks.png` | Drawn by `examples/galerkin/public_benchmarks.py` (default meshes, n = 1..16); numbers, versions and gates in [public benchmarks](packages/galerkin/public_benchmarks.md). Layer constants are approximate example inputs |
| `docs/gallery/chip_cooling_channel.png` | Drawn by `examples/galerkin/chip_cooling_channel.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/conjugate_heat_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/induction_heated_rod.png` | Drawn by `examples/galerkin/induction_heated_rod.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/induction_heating_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/cantilever_layout.png` | Drawn by `examples/galerkin/cantilever_layout.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/topology_optimization_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/magnet_motor_torque.png` | Drawn by `examples/galerkin/magnet_motor_torque.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/rotating_machine_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/muffler_transmission_loss.png` | Drawn by `examples/galerkin/muffler_transmission_loss.py` (default mesh). Numbers in the [guide](packages/galerkin/acoustics3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/freezing_front.png` | Drawn by `examples/galerkin/freezing_front.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/phase_change_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/roller_contact.png` | Drawn by `examples/galerkin/roller_contact.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/contact2d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/coupled_traces.png` | Drawn by `examples/galerkin/coupled_traces.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/electrostatics_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/shaft_spin_up.png` | Drawn by `examples/galerkin/shaft_spin_up.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/transient_navier_stokes_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/soft_strip_bending.png` | Drawn by `examples/galerkin/soft_strip_bending.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/hyperelasticity3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/busbar_losses.png` | Drawn by `examples/simcase/busbar_losses.py` (default mesh) from `eddy_current_busbar_pair.json`. Numbers in the [guide](packages/simcase/em_eddy_current_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/charging_insulation.png` | Drawn by `examples/simcase/charging_insulation.py` from `em_charging_two_layer_insulation.json`. Numbers in the [guide](packages/simcase/em_electroquasistatic_tutorial.md). Material values are example inputs |
| `docs/gallery/unit_cell_laminate.png` | Drawn by `examples/galerkin/unit_cell_laminate.py --cells 20` (NumPy 2.5.5, SciPy 1.18.1, matplotlib 3.11.2); numbers in the [unit cell tutorial](packages/galerkin/unit_cell_tutorial.md). The material constants are approximate example inputs |
| `docs/gallery/heated_strip_modes.png` | Drawn by `examples/galerkin/heated_strip_modes.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/prestressed_modes3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/spinning_blade.png` | Drawn by `examples/galerkin/spinning_blade.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/rotating_modes3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/beam_pull_in.png` | Drawn by `examples/galerkin/beam_pull_in.py` (default meshes; the finest is drawn). Numbers in the [guide](packages/galerkin/electrostatic_actuation_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/graded_rod_lens.png` | Drawn by `examples/galerkin/graded_rod_lens.py` (shortest step). Numbers in the [guide](packages/galerkin/ray_tracing_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/chip_stack.png` | Drawn by `examples/simcase/chip_stack.py` from `thermal_chip_stack3d.json`. Numbers in the [guide](packages/simcase/thermal_steady3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/elastic_arm.png` | Drawn by `examples/simcase/elastic_arm.py` from `elastic_arm3d.json`. Numbers in the [guide](packages/simcase/mechanics_elasticity3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/chip_warmup.png` | Drawn by `examples/simcase/chip_warmup.py` from `thermal_chip_warmup3d.json`. Numbers in the [guide](packages/simcase/thermal_transient3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/bimetal_strip.png` | Drawn by `examples/simcase/bimetal_strip.py` from `thermoelastic_bimetal3d.json`. Numbers in the [guide](packages/simcase/mechanics_thermoelastic3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/arm_modes.png` | Drawn by `examples/simcase/arm_modes.py` from `modes_arm3d.json`. Numbers in the [guide](packages/simcase/mechanics_modes3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/current_strip.png` | Drawn by `examples/simcase/current_strip.py` from `joule_strip3d.json` and `joule_strip_warmup3d.json`. Numbers in the [guide](packages/simcase/joule3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/damp_strip.png` | Drawn by `examples/simcase/damp_strip.py` from `moisture_compound3d.json` and `hygrothermal_strip3d.json`. Numbers in the [guide](packages/simcase/moisture3d_tutorial.md). Material values are approximate example inputs |
| `docs/gallery/via_cell.png` | Drawn by `examples/simcase/via_cell.py` from `homogenization_copper_via3d.json`. Numbers in the [guide](packages/simcase/homogenization_tutorial.md). Material values are approximate example inputs |
| `tests/gmshio/data/unit_square.geo`, `unit_square.msh` | Unit-square geometry and its mesh fixture, introduced together with the reader and assertions in commit `b2fe26a`; the `.geo` supplies the points, edges and physical tags |
| `tests/gmshio/data/meshine_utf8_names.msh` | One tetrahedron written by meshine's `write_msh` (region `공동`, boundary `é`), 365 bytes of UTF-8; read by `tests/gmshio/test_gmshio_file_encoding.py` so gmshio's tests need not import meshine |

The four simcase pictures were visually checked against the repository's own
UI/example content during publication review. They retain historical naming
and values. This review did not rerender them byte for byte or rerun the mesh
generator; Git authorship, co-introduction and the corresponding implementation
are the recorded provenance evidence.

Optical table and dispersion-coefficient sources are recorded in
`physmat._tables.REFERENCES`, material source strings and
[physmat/NOTICE](../packages/physmat/NOTICE); the upstream refractiveindex.info
database is CC0 1.0. Published benchmark numbers are attributed in
[galerkin-refsol/NOTICE](../packages/galerkin-refsol/NOTICE). Typical thermal and
mechanical constants labelled as handbook values are approximate example inputs;
the repository does not identify a specific handbook edition for every such
value, and they must not be represented as certified measurements or RII data.

Gmsh is installed separately and invoked through its executable/file interface.
Its program license is distinct from the numerical mesh output. No upstream
solver implementation is bundled in these fixture or image files.
