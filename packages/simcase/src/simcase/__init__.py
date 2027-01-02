# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""simcase — the model document and its headless runner.

    from simcase import Document, run
    doc = Document.load("model.json")     # geometry, materials, physics, mesh, study
    result = run(doc)                     # meshine -> physmat -> galerkin
    result.neff, result.group_index()
    result.save("out/")                   # summary.json, fields.npz, results.png

    $ python -m simcase example soi_strip -o model.json
    $ python -m simcase run model.json

The document is the contract between users, scripts and the optional studio: a
GUI edits this file; the engine runs it.

``run`` is a composition of stages that are public in their own right, so a GUI
can mesh without solving and a caching layer can redo only what changed:

    model = build_mesh(doc)               # geometry -> mesh -> materials
    parameter, values = study_points(doc)
    result = solve_point(model, doc.sole_physics()[1])
"""

__version__ = "0.0.2"
__all__ = ["Document", "DocumentError", "FORMAT", "examples", "__version__",
           "build_domain", "build_mesh", "MeshedModel", "study_points", "solve_point",
           "estimate_plate_shell_solve",
           "run", "RunResult", "ElectricJouleRunResult", "JouleConvergenceError", "MechanicsRunResult", "CavityRunResult", "ThermalRunResult", "TransientThermalRunResult", "SubspaceSweepResult", "VectorField", "ModeTrackingError", "ModeSelectionError",
           "MeshLimitError", "check_mesh_limits", "RegionComplexity", "region_complexity", "has_region_geometry", "void_area",
           "GeometryError", "parse_geometry", "evaluate_geometry", "build_mesh3d", "Mesh3DResult", "display_complex3d", "need_meshloom", "point_cap", "DEFAULT_ELEMENT_COUNT_LIMIT", "TETRAHEDRA_PER_VOLUME", "display_shapes3d", "Display3D", "estimate_mesh3d", "Mesh3DEstimate", "mesh3d_route",
           "build_thermal3d_mesh", "build_hexahedra3d", "quadratic_hexahedra3d", "estimate_hexahedra3d", "Hexahedra3DEstimate", "von_mises", "thermal3d_mesh_route", "thermal3d_takes_selections", "heat_rates_by_name", "mesh3d_from_mesher", "solve_fixed_temperature_heat3d", "solve_steady_heat3d", "solve_thermal3d", "build_joule3d_mesh", "solve_joule3d", "solve_thermoelectric3d", "solve_transient_thermal3d", "solve_transient_heat3d", "solve_electric3d", "LinearElastic3D", "one_solve_preconditioner", "solve_linear_elastic3d", "solve_structural_modes3d", "solve_structural_buckling3d", "modes_factor_counts", "solve_matched_contact3d", "ContactRefused", "quadratic_mesh3d", "curved_mesh3d", "solve_linear_elastic3d_p2", "amg_available", "amg_status", "dense_factor_counts_p2", "factor_entries_estimate_p2", "factor_counts_estimate", "solve_steady_heat3d_p2", "heat_rates_by_name_p2", "FACE_LOAD_P2", "FACE_MASS_P2", "TransferRefused", "carry_field3d", "interpolate_nodal3d", "plan_transfer3d", "project_density3d",
           "ContactsWithoutArea", "CONTACT_WITHOUT_AREA_SHARE", "unresolved_current",
           "TemperatureTable", "TableRangeError", "element_values", "record_factorizations", "CouplingError", "solve_joule3d_coupled", "solve_transient_joule3d_coupled",
           "CapacityError", "check_moisture3d", "solve_moisture3d", "solve_cohesive3d", "solve_transient_thermoelastic3d_coupled", "solve_thermoelastic3d", "thermoelastic3d_supports",
           "check_thermoelastic3d_supports", "solve_elasticity3d", "elasticity3d_supports", "check_elasticity3d",
           "solve_modes3d", "modes3d_supports", "check_modes3d", "solve_response_spectrum3d",
           "check_response_spectrum3d", "solve_random_vibration3d", "solve_vibroacoustic_exterior3d", "check_vibroacoustic_exterior3d", "check_random_vibration3d",
           "solve_prestressed_modes3d", "check_prestressed_harmonic3d", "solve_prestressed_harmonic3d", "check_prestressed_modes3d", "solve_rotating_modes3d",
           "check_rotating_modes3d", "build_cyclic_sector", "solve_cyclic_modes3d", "solve_cyclic_elasticity3d",
           "solve_buckling3d", "buckling3d_supports", "check_buckling3d", "solve_harmonic3d", "harmonic3d_supports",
           "check_harmonic3d", "solve_vibroacoustic3d", "check_vibroacoustic3d", "solve_transient3d",
           "transient3d_supports", "check_transient3d", "solve_plasticity3d", "plasticity3d_supports",
           "check_plasticity3d", "solve_hyperelasticity3d", "hyperelasticity3d_supports", "check_hyperelasticity3d",
           "solve_contact3d", "contact3d_supports", "check_contact3d", "solve_induction_heating3d",
           "solve_magnetic3d", "solve_piezoelectric3d", "piezoelectric3d_supports", "check_piezoelectric3d",
           "solve_piezoelectric_modes3d", "check_piezoelectric_modes3d", "solve_piezoelectric_harmonic3d",
           "check_piezoelectric_harmonic3d", "solve_acoustics3d", "check_acoustics3d", "solve_em_driven3d",
           "check_em_driven3d", "solve_topology3d", "check_topology3d", "topology3d_supports",
           "solve_rotating_machine2d", "machine_meshes", "solve_transient_eddy2d", "transient_eddy2d_mesh",
           "solve_finite_strain_plasticity3d", "finite_strain_plasticity3d_supports",
           "check_finite_strain_plasticity3d", "flow2d_mesh", "solve_flow2d", "solve_transient_eddy3d",
           "build_transient_eddy3d_mesh", "mesh3d_to_arrays", "mesh3d_from_arrays", "mesh3d_open_faces", "reader",
           "quantities",
"check_csv_name",
           "solve_conjugate_heat3d", "check_conjugate_heat3d",
           "conjugate_heat2d_mesh", "solve_conjugate_heat2d",
           "solve_flow3d", "check_flow3d",
           "porous2d_mesh", "solve_porous2d",
           "solve_contact2d", "richards2d_mesh", "solve_richards2d", "frame_model", "frame_member_axes",
           "semiconductor2d_mesh", "solve_semiconductor2d",
           "solve_explicit_dynamics3d", "check_explicit_dynamics3d", "solve_phase_field_fracture3d", "check_phase_field_fracture3d",
           "build_moving_conductor3d_mesh", "solve_moving_conductor3d",
           "band_average", "band_frequencies",
           "electrochemistry2d_mesh", "solve_electrochemistry2d",
           "contact2d_mesh", "solve_contact2d_meshed",
           "thermoviscous2d_mesh", "solve_thermoviscous2d",
           "transient_flow2d_mesh", "solve_transient_flow2d",
           "species_transport2d_mesh", "solve_species_transport2d", "species_transport2d_least_steps",
           "acoustic_places",
           "providers", "multiphysics", "registry", "result_types", "slots", "sweep_point", "sweep_values", "swept_quantity", "export",
           "frame_model", "frame_member_axes",
           "optimize", "OptimizationResult", "OptimizationError",
           "too_stiff_bodies",
           "uncertainty", "uncertainty_plan", "UncertaintyResult", "UncertaintyError",
           "fit", "FitResult", "FitError", "fit_check", "fit_parameter", "fit_difference_points", "fit_read",
           "run_points", "RunPointsError", "available_bytes", "resident_bytes", "open_files",
           "homogenized_material", "HomogenizedMaterial", "HomogenizedMaterialError", "add_material", "material_of_files",
           "evidence_of_types",
           "limit_blas_threads", "preview_mesh2d", "prescribed_velocity_vectors", "solve_with_warnings", "check_homogenization3d", "solve_homogenization3d",
           "eddy_current2d_mesh", "solve_eddy_current2d", "induction_heating_axisymmetric_mesh", "solve_induction_heating_axisymmetric"]
#: the variables that set the number of BLAS threads; OpenMP's is read by some BLAS builds and by other programs
_BLAS_THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
_OPENMP_THREADS = "OMP_NUM_THREADS"


def limit_blas_threads() -> bool:
    """One BLAS thread for this process and the ones it starts. Call it before NumPy or SciPy is imported.

    Returns whether it set them. After that import it is too late for this process: it warns, changes nothing and
    returns False. BLAS reads the variables once, and SciPy's own copy may be read later than NumPy's.

    The ``simcase`` and Studio commands call it. When other work keeps the processors busy, the BLAS threads of
    a sparse direct solve wait for each other at every small matrix product, and the solve can take many times
    as long. When the environment already has one of the thread variables, OpenMP's included and whatever its
    value, nothing changes and the result is False, without a warning. OpenMP's own is never set: other programs read it too.
    ``import simcase`` does not call this.
    """
    import os
    import sys
    if any(name in os.environ for name in (*_BLAS_THREADS, _OPENMP_THREADS)):
        return False
    if "numpy" in sys.modules or "scipy" in sys.modules:
        import warnings
        warnings.warn("limit_blas_threads() came after NumPy or SciPy was imported, so the number of BLAS threads is "
                      "unchanged; call it at the top of the program, before that import, or set OPENBLAS_NUM_THREADS=1 "
                      "before the program starts (in a notebook, restart the kernel first)", RuntimeWarning, stacklevel=2)
        return False
    os.environ.update(dict.fromkeys(_BLAS_THREADS, "1"))
    return True


_loading = False


def _load_runner() -> None:
    """Import the runner chain, in the order the package always imported it.

    ``import simcase`` alone stays light, so a consumer of a light submodule such as
    ``simcase.geometry_document`` does not pull in scipy, shapely or the solvers.
    The first access to any public name below loads all of them, with the same
    import side effects as before.
    """
    global _loading
    _loading = True
    try:
        _import_runner()
    finally:
        _loading = False


def _import_runner() -> None:
    from .electric_joule import ElectricJouleRunResult
    from galerkin.temperature_joule_heating import JouleConvergenceError
    from .mechanics import MechanicsRunResult
    from .cavity import CavityRunResult
    from .thermal import ThermalRunResult
    from .transient_thermal import TransientThermalRunResult
    from . import examples
    from .stage_domain import build_domain
    from .mesh_limits import MeshLimitError, check_mesh_limits
    from .complexity import RegionComplexity, region_complexity
    from .thermal_regions import has_region_geometry, void_area
    from .fields import VectorField
    from .runner import MeshedModel, RunResult, build_mesh, run, solve_point, study_points
    from .schema import FORMAT, Document, DocumentError
    from .subspace_result import SubspaceSweepResult
    from .tracking import ModeTrackingError
    from .physics_pml_modes import ModeSelectionError
    from .mechanics_mesh_check import estimate as estimate_plate_shell_solve
    from .geometry_document import GeometryError, parse as parse_geometry
    from .geometry_engine import evaluate as evaluate_geometry
    from .geometry_engine3d import DEFAULT_ELEMENT_COUNT_LIMIT, TETRAHEDRA_PER_VOLUME, Mesh3DResult, build_mesh3d, display_complex3d, need_meshloom, point_cap
    from .geometry_display3d import Display3D, display_shapes3d
    from .mesh3d_estimate import Mesh3DEstimate, estimate_mesh3d, mesh3d_route
    from .mesh3d_hexahedra import build_hexahedra3d, quadratic_hexahedra3d
    from .mechanics_hexahedra3d import Hexahedra3DEstimate, estimate_hexahedra3d
    from .thermal3d import build_thermal3d_mesh, heat_rates_by_name, mesh3d_from_mesher, solve_fixed_temperature_heat3d
    from .thermal3d import solve_steady_heat3d
    from .thermal3d import solve_thermal3d, thermal3d_mesh_route, thermal3d_takes_selections
    from .joule3d import build_joule3d_mesh, solve_joule3d
    from .thermoelectric3d import solve_thermoelectric3d
    from .contact_without_area import SHARE as CONTACT_WITHOUT_AREA_SHARE, Contacts as ContactsWithoutArea
    from .current_resolution import unresolved_current
    from .transfer3d import TransferRefused, carry_field3d, interpolate_nodal3d, plan_transfer3d, project_density3d
    from .structure3d import LinearElastic3D, one_solve_preconditioner, solve_linear_elastic3d, solve_structural_modes3d, solve_structural_buckling3d, modes_factor_counts, solve_matched_contact3d, ContactRefused
    from .structure3d_p2 import amg_available, amg_status, curved_mesh3d, dense_factor_counts_p2, factor_counts_estimate, factor_entries_estimate_p2, quadratic_mesh3d, solve_linear_elastic3d_p2, solve_steady_heat3d_p2
    from .thermal3d import FACE_LOAD_P2, FACE_MASS_P2, heat_rates_by_name_p2
    from .thermal_transient3d import solve_transient_heat3d, solve_transient_thermal3d
    from .joule3d import solve_electric3d
    from ._stiff_cells import too_stiff_bodies
    from .coupled3d import CouplingError, TableRangeError, TemperatureTable, element_values, solve_joule3d_coupled
    from .factorizations import record_factorizations
    from .coupled3d import solve_transient_joule3d_coupled
    from .coupled3d import CapacityError, solve_transient_thermoelastic3d_coupled
    from .mechanics3d import check_thermoelastic3d_supports, solve_thermoelastic3d, thermoelastic3d_supports
    from .mechanics3d import check_elasticity3d, elasticity3d_supports, solve_elasticity3d
    from .mechanics3d import check_modes3d, modes3d_supports, solve_modes3d, von_mises
    from .mechanics_dynamics3d import check_prestressed_modes3d, solve_prestressed_modes3d
    from .mechanics_prestressed_harmonic3d import check_prestressed_harmonic3d, solve_prestressed_harmonic3d
    from .mechanics_dynamics3d import check_rotating_modes3d, solve_rotating_modes3d
    from .mechanics_cyclic3d import build_cyclic_sector, solve_cyclic_modes3d
    from .mechanics_cyclic_static3d import solve_cyclic_elasticity3d
    from .mechanics_dynamics3d import check_random_vibration3d, solve_random_vibration3d
    from .vibroacoustic_exterior3d import check_vibroacoustic_exterior3d, solve_vibroacoustic_exterior3d
    from .mechanics_dynamics3d import check_response_spectrum3d, solve_response_spectrum3d
    from .mechanics3d import buckling3d_supports, check_buckling3d, solve_buckling3d
    from .mechanics3d import check_harmonic3d, harmonic3d_supports, solve_harmonic3d
    from .mechanics3d import check_vibroacoustic3d, solve_vibroacoustic3d
    from .mechanics3d import check_transient3d, solve_transient3d, transient3d_supports
    from .mechanics_nonlinear3d import check_plasticity3d, plasticity3d_supports, solve_plasticity3d
    from .mechanics_nonlinear3d import check_hyperelasticity3d, hyperelasticity3d_supports, solve_hyperelasticity3d
    from .mechanics_nonlinear3d import check_contact3d, contact3d_supports, solve_contact3d
    from .mechanics_nonlinear3d import (check_finite_strain_plasticity3d, finite_strain_plasticity3d_supports,
                                        solve_finite_strain_plasticity3d)
    from .mechanics_contact2d import contact2d_mesh, solve_contact2d, solve_contact2d_meshed
    from .mechanics_explicit3d import check_explicit_dynamics3d, solve_explicit_dynamics3d
    from .mechanics_fracture3d import check_phase_field_fracture3d, solve_phase_field_fracture3d
    from .mechanics_frame import build_model as frame_model, frame_member_axes
    from .moisture3d import check_moisture3d, solve_moisture3d
    from .mechanics_cohesive3d import solve_cohesive3d
    from .em_induction_heating3d import solve_induction_heating3d
    from .em_magnetic3d import solve_magnetic3d
    from .piezoelectric3d import check_piezoelectric3d, piezoelectric3d_supports, solve_piezoelectric3d
    from .piezoelectric_dynamic3d import (check_piezoelectric_harmonic3d, check_piezoelectric_modes3d,
                                          solve_piezoelectric_harmonic3d, solve_piezoelectric_modes3d)
    from .acoustics3d import check_acoustics3d, solve_acoustics3d
    from .em_driven3d import check_em_driven3d, solve_em_driven3d
    from .topology3d import check_topology3d, solve_topology3d, topology3d_supports
    from .conjugate_heat3d import check_conjugate_heat3d, solve_conjugate_heat3d
    from .conjugate_heat2d import conjugate_heat2d_mesh, solve_conjugate_heat2d
    from .porous2d import porous2d_mesh, solve_porous2d
    from .richards2d import richards2d_mesh, solve_richards2d
    from .semiconductor2d import semiconductor2d_mesh, solve_semiconductor2d
    from ._acoustic_bands import band_average, band_frequencies
    from .electrochemistry2d import electrochemistry2d_mesh, solve_electrochemistry2d
    from .acoustics_thermoviscous2d import solve_thermoviscous2d, thermoviscous2d_mesh
    from .homogenization import check_homogenization3d, solve_homogenization3d
    from ._acoustic_places import acoustic_places
    from .em_rotating_machine2d import machine_meshes, solve_rotating_machine2d
    from .em_transient_eddy2d import solve_transient_eddy2d, transient_eddy2d_mesh
    from .em_eddy2d import eddy_current2d_mesh, solve_eddy_current2d
    from .em_induction_heating_axisymmetric import (induction_heating_axisymmetric_mesh,
                                                    solve_induction_heating_axisymmetric)
    from .flow2d import flow2d_mesh, solve_flow2d
    from .velocity_profile import vectors as prescribed_velocity_vectors
    from .transient_flow import solve_transient_flow2d, transient_flow2d_mesh
    from .species_transport2d import (solve_species_transport2d, species_transport2d_least_steps,
                                      species_transport2d_mesh)
    from .flow3d import check_flow3d, solve_flow3d
    from .preview import preview_mesh2d
    from .engine_warnings import solve_with_warnings
    from .em_transient_eddy3d import build_transient_eddy3d_mesh, solve_transient_eddy3d
    from .em_moving_conductor3d import build_moving_conductor3d_mesh, solve_moving_conductor3d
    from .conductor_edges import digest_part as mesh3d_open_faces
    from .mesh3d_arrays import mesh3d_from_arrays, mesh3d_to_arrays
    from ._csv_names import check as check_csv_name
    from . import export, multiphysics, open_files, providers, quantities, reader, registry, slots
    from .registry import result_types
    from .sweep import sweep_point, sweep_values
    from .multiphysics_sweep import swept_quantity
    from .optimization import OptimizationError, OptimizationResult, optimize
    from .uncertainty_analysis import UncertaintyError, UncertaintyResult, uncertainty, uncertainty_plan
    from .parameter_fit import FitError, FitResult, fit, fit_check, fit_difference_points, fit_parameter, fit_read
    from .points import RunPointsError, run_points
    from .available_memory import available_bytes, resident_bytes
    from .result_evidence import evidence_of_types
    from .effective_material import (HomogenizedMaterial, HomogenizedMaterialError, add_material,
                                     homogenized_material, material_of_files)
    names = dict(locals())
    globals().update({k: names[k] for k in __all__ if k not in ("__version__", "limit_blas_threads")})


def __getattr__(name: str):
    if name in __all__ and not _loading:
        _load_runner()
        return globals()[name]
    raise AttributeError(f"module 'simcase' has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(__all__))
