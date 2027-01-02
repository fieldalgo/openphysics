# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""galerkin's kernels: the assembly and solve functions and the physics modules' helpers.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules). Nothing here is in a public ``__all__``, and no public name
equals a name of this namespace.

These functions compute in whatever consistent units their caller hands them (lengths
in the mesh's unit, coefficients in the units of the caller's physics) and keep their
names, positional coefficients and defaults: the units convention applies to the
public solvers, not here. They are re-exported here unchanged from the modules that
define them, so ``galerkin.kernels.assemble_stiffness is
galerkin.assembly.assemble_stiffness``. ``simcase`` and ``sipi`` call them directly
(an inter-package contract: both pin galerkin to one version).

This is not ``galerkin.core.kernels``: that module holds the closed-form element
matrices these assembly functions place, for galerkin's own modules.

- P1 assembly on triangles: ``assemble_stiffness(mesh, eps=1.0)``,
  ``assemble_mass(mesh, coeff=1.0)``, ``assemble_boundary_mass(mesh, edges, coeff=1.0)``
  and ``assemble_load(mesh, rho=0.0)`` (``galerkin.assembly``); on tetrahedra
  ``assemble_stiffness_3d``, ``assemble_mass_3d`` and ``tet_gradients``
  (``galerkin.assembly3d``); the Dirichlet solve ``solve_dirichlet(K, f, dirichlet)``
  (``galerkin.solver``);
- the check of a uniform time grid that the transient solvers use, ``uniform_step(t)``
  (``galerkin.core.checks``), so that a document is refused before its mesh is built;
- SciPy's BLAS at one thread for a stretch of small calls, ``one_blas_thread()``, and back at the number of before within it,
  ``blas_threads_of_before()`` (``galerkin.core.blas_threads``), so that an optimizer's own arithmetic has the same bits with any
  number of threads;
- the sparse factor of a symmetric positive definite matrix, ``spd_splu(matrix)``
  (``galerkin.core.solve``), so that a factor's size is estimated with the ordering galerkin factors with;
  ``out_of_memory(failure)``, whether a SuperLU factorization's exception says its memory could not be had
  (``galerkin.core.solve``), so that a caller maps it as galerkin's own solves do;
  SciPy's SuperLU functions ``splu``, ``spilu``, ``spsolve`` and ``factorized``, and ``arpack_inverse`` (the shift or mass
  inverse SciPy's eigs and eigsh would factor themselves), through galerkin's one entry
  (``galerkin.core.solve``), which refuses a structurally singular matrix before SuperLU can end the process on it;
  ``KeptFactors`` and ``keeping_factors(kept)``, within which a 3D conjugate heat solve uses the last factor again when its
  matrix is the same byte for byte (``galerkin.core.kept_factor``);
  ``node_factor_counts(graph, points)``, what the Cholesky factor of an elastic matrix will hold, from the pattern of its
  nodes (the package-private ``galerkin._elimination``);
  ``modes_factor_count(graph, points, free=None)``, what ``lowest_modes`` will factor for an elastic solid and on which
  path, from the pattern of its free nodes and their free components (the package-private ``galerkin._structural_eigen``);
- heat: the boundary system of the 2D heat solve, ``scalar_boundary_system``; the 3D
  source load and face-tag Dirichlet map, ``source_load_3d`` and ``dirichlet_from_faces``
  (all three from the package-private ``galerkin._heat_kernels`` since L2 commit 6, so
  that the clean public heat modules hold no removed name); and the region table
  look-up ``region_property`` (``galerkin.materials``);
- acoustics: ``cut_along_interfaces(mesh, tags, name)``, a planar mesh cut along interior edges and the two sides of
  each tag (``galerkin._interior_interfaces2d``); ``cut_along_interfaces_3d(mesh, None, tags, name)``, a Mesh3D cut along its
  ``interior_faces`` (``galerkin._interior_interfaces3d``); ``ThermoviscousBoundary``, the boundary edges of a planar or (r, z) mesh by
  condition, with their normals, measures, element heights and wall clearances, as
  ``galerkin.thermoviscous_acoustics`` sorts them (``galerkin._thermoviscous2d``);
- quadratic triangles: ``p2_space(mesh)``, the numbering of the P2 unknowns that the 2D
  P2 solves return (the vertices, then one per edge: ``edges``, ``cells`` and
  ``edge_dof``; the package-private ``galerkin._p2_geometry``);
- creeping flow: ``flow_inertia(mesh, velocity, weight=None, axisymmetric=False)``, the inertia that a finished Stokes solve left out
  (the package-private ``galerkin._flow_inertia``);
- the last step of a transient heat run: ``last_step_heat_3d(mesh, ..., linear_heat_source_density)``, its steady ten-node
  solve with the heat stored over the step as a source linear inside each tetrahedron (the package-private
  ``galerkin._last_step_heat3d``);
- transient FSI: ``fsi_sudden_start(first, peak_value, initial=0.0)``, whether an inflow starts suddenly for the time-step check
  (the package-private ``galerkin._fsi_time_step``);
- the load of a flow on a part: ``wall_force_3d(flow, tag, ...)``, the force of a solved 3D flow on one of its walls at the wall's
  vertices, ``WallForce`` (the package-private ``galerkin._fluid_load3d``), and ``NodalLoad(force)``, such forces as the value
  of a face tag in ``traction=`` of a 3D elastic solve on linear tetrahedra (``galerkin._elasticity3d``);
- mechanics: ``lame``, ``constitutive``, ``element_materials``,
  ``element_constitutive``, ``stiffness_and_stress``, ``stress_of``, ``body_load``,
  ``check_solution``, ``displacement``, ``at_fixed`` and ``vector_stiffness`` (the
  helpers of ``galerkin.elasticity``); ``thermal_coefficient``, ``physical_energy`` and
  ``verify_snapshot`` (those of ``galerkin.thermoelasticity``); all from the
  package-private ``galerkin._mechanics_kernels`` since L2 commit 8, so that the clean
  public mechanics modules hold no removed name;
- plates and shells: ``plate_mesh_error(mesh, result, inputs)``, the mesh's error estimated from a finished solve
  and ``plate_output_error(mesh, result, inputs)``, what a plate's values at vertices and centroids lose (``mesh_error``
  and ``output_error`` of the package-private ``galerkin._plate_mesh_error``);
- electrostatics in space: ``conductors_alone(shared_factor, conductors, rtol=, iterations=)``, the potentials of each conductor
  alone from what a solve left in its shared factor, for an estimate of its mesh error (the package-private
  ``galerkin._electrostatics3d_shared``);
- laminates: ``layer_shear_effect(mesh, result, inputs)``, what the shear correction factor of a finished solve does to
  its answer (of the package-private ``galerkin._layer_shear``); ``face_wrinkling(mesh, result, inputs)``, the load at which
  stiff skins on a soft core buckle in short waves (of the package-private ``galerkin._face_wrinkling``);
  ``buckles_below(mesh, inputs, load_factor)``, whether one buckles below a load factor, without solving for it, and
  ``estimated_load_factor(mesh, inputs)``, about the lowest one of a shell (of ``galerkin.plate_shell_buckling``);
- frames: ``frame_moments_lack(result)``, what the axial forces add to the members' largest bending moments;
  ``linear_frame_is_enough(result)`` and ``second_order_frame(result)``, the test of a
  linear static frame answer against equilibrium on the deformed frame (``linear_is_enough`` and ``second_order``
  of the package-private ``galerkin._frame_second_order``);
- contact: ``patch_elements``, the elements across a contact patch and how its largest pressure stands out (of the
  package-private ``galerkin._contact_patch``);
- solids with links, springs and bolts: ``connected_large_deflection(mesh, solved, ...)``, the estimate of
  ``galerkin.large_deflection`` for them (of the package-private ``galerkin._connected_large_deflection``);
  ``solve_connected_keeping(mesh, ...)``, the static solve and the system it solved (``galerkin.structural_connections3d``), and
  ``StressJumps(system)``, how wrong linear tetrahedra make it and its points (the package-private ``galerkin._connected_error``);
- the moving-mesh solves ``solve_steady_heat_moving``, ``solve_transient_heat_moving``,
  ``solve_steady_electric_moving``, ``solve_elasticity_moving``,
  ``solve_thermoelasticity_moving`` and ``solve_steady_thermoelasticity_moving`` (the
  package-private ``galerkin._moving`` since L2 commit 8; they were names of
  ``galerkin.shape``). The public route to them is ``motion=`` on the public solver,
  which negates inward data first: the heat mirrors take today's outward heat flux, as
  ``outward_heat_flux``, and the electric mirror the outward current density, as
  ``outward_current_density`` (A/m^2, positive leaves the body; the registry has no
  outward density name, and this internal keyword is not scanned), with registry names
  for the other quantities (the mechanics mirrors take ``youngs_modulus``,
  ``prescribed_displacement``, ``body_force_density``, ``stress_free_temperature``,
  ``linear_expansion_coefficient``, ...; mechanics has no inward or outward sign).

- electromagnetics (L3 commit 11; they were names of galerkin's top level, or of the
  internal ``galerkin.mode_coordinates``): the 2D edge kernels ``assemble_curlcurl``,
  ``assemble_edge_mass``, ``assemble_edge_grad`` and ``eval_edge_field``
  (``galerkin.edge``) and their 3D counterparts ``assemble_curlcurl_3d``,
  ``assemble_edge_mass_3d``, ``assemble_edge_grad_3d`` and ``eval_edge_field_3d``
  (``galerkin.edge3d``); the mode solve ``solve_modes`` and its pencil
  ``assemble_mode_system`` (the package-private ``galerkin._waveguide_kernels``); the
  modal PML and bend coordinates ``mode_coordinates`` and the scalar mode solve in them,
  ``scalar_coordinate_system`` and ``solve_scalar_coordinates``
  (``galerkin.mode_coordinates``); the 16 power, overlap, normalisation, coupling,
  confinement and effective-area functions of ``galerkin.mode_overlap``; and the radial
  PML ``radial_pml_coeffs`` (``galerkin.pml``). The mesh and the edge spaces they work on
  (``Mesh``, ``Mesh3D``, ``EdgeSpace``, ``EdgeSpace3D``) stay public. The cavity solvers have
  no kernel export (L3 commit 12): their bodies are private functions of the public
  ``galerkin.cavity`` and ``galerkin.material_cavity``, behind the public SI functions there.

  Complex values: these kernels compute in exp(+i omega t) (a passive loss is
  Im eps_r < 0 and a forward lossy mode has Im n_eff < 0; the field ``ez`` has
  E_z = 1j * ez), except ``radial_pml_coeffs``, which already follows exp(-i omega t)
  (its stretch is 1 + i sigma/k and the outgoing wave e^{ikr}). galerkin's public em
  functions convert in one place, ``galerkin._conventions``: a public complex output is
  ``to_public(kernel(to_kernel(x)))``, and the public path never conjugates
  ``radial_pml_coeffs``. Lengths are the mesh's unit and k0 its inverse: simcase hands
  ``solve_modes`` micrometre meshes scaled by the wavelength, with k0 = 2 pi.
"""

from .assembly import assemble_boundary_mass, assemble_load, assemble_mass, assemble_stiffness
from .assembly3d import assemble_mass_3d, assemble_stiffness_3d, tet_gradients
from .core.blas_threads import blas_threads_of_before, one_blas_thread
from .core.checks import uniform_step
from .core.kept_factor import KeptFactors, keeping_factors
from .core.solve import arpack_inverse, factorized, out_of_memory, spd_splu, spilu, splu, spsolve
from ._elimination import node_factor_counts
from ._structural_eigen import modes_factor_count
from .edge import assemble_curlcurl, assemble_edge_grad, assemble_edge_mass, eval_edge_field
from .edge3d import assemble_curlcurl_3d, assemble_edge_grad_3d, assemble_edge_mass_3d, eval_edge_field_3d
from .mode_coordinates import mode_coordinates, scalar_coordinate_system, solve_scalar_coordinates
from .mode_overlap import (centroid_field, confinement_factor, coupling_efficiency, effective_area,
                           interpolate_vector_field, normalize_scalar, normalize_vector, overlap_matrix,
                           scalar_confinement_factor, scalar_coupling_efficiency, scalar_effective_area,
                           scalar_overlap, scalar_power, vector_cross_power, vector_field_overlap, vector_power)
from .pml import radial_pml_coeffs
from .materials import region_property
from .solver import solve_dirichlet
from .structural_connections3d import solve_connected_keeping
from ._interior_interfaces2d import cut as cut_along_interfaces
from ._interior_interfaces3d import cut as cut_along_interfaces_3d
from ._heat_kernels import dirichlet_from_faces, scalar_boundary_system, source_load_3d
from ._connected_error import StressJumps
from ._connected_large_deflection import connected_large_deflection
from ._elasticity3d import NodalLoad
from ._flow_inertia import flow_inertia
from ._last_step_heat3d import last_step_heat_3d
from ._fluid_load3d import WallForce, wall_force_3d
from ._fsi_time_step import sudden_start as fsi_sudden_start
from ._p2_geometry import LOCAL_EDGES as p2_local_edges, space as p2_space
from ._thermoviscous2d import Boundary as ThermoviscousBoundary
from ._frame_second_order import linear_is_enough as linear_frame_is_enough, moments as frame_moments_lack, second_order as second_order_frame
from ._contact_patch import patch_elements
from ._electrostatics3d_shared import conductors_alone
from ._face_wrinkling import face_wrinkling
from ._layer_shear import layer_shear_effect
from ._thermal_buckling3d import BucklingScreen, BucklingTooLarge, highest_strain, lowest_modulus, thermal_buckling, thin_parts
from .plate_shell_buckling import buckles_below, estimated_load_factor
from ._plate_mesh_error import mesh_error as plate_mesh_error, output_error as plate_output_error
from ._mechanics_kernels import (at_fixed, body_load, check_solution, constitutive, displacement,
                                 element_constitutive, element_materials, lame, physical_energy,
                                 stiffness_and_stress, stress_of, thermal_coefficient, vector_stiffness,
                                 verify_snapshot)
from ._moving import (solve_elasticity_moving, solve_steady_electric_moving, solve_steady_heat_moving,
                      solve_steady_thermoelasticity_moving, solve_thermoelasticity_moving,
                      solve_transient_heat_moving)
from ._waveguide_kernels import assemble_mode_system, solve_modes

__all__ = [
    # P1 assembly and the Dirichlet solve
    "assemble_stiffness", "assemble_mass", "assemble_boundary_mass", "assemble_load",
    "tet_gradients", "assemble_stiffness_3d", "assemble_mass_3d", "solve_dirichlet",
    # the check of a uniform time grid
    "uniform_step",
    "one_blas_thread",
    "blas_threads_of_before",
    # the factor of a symmetric positive definite matrix
    "spd_splu",
    "out_of_memory",
    "KeptFactors",
    "keeping_factors",
    "node_factor_counts",
    "modes_factor_count",
    # heat
    "scalar_boundary_system", "source_load_3d", "dirichlet_from_faces", "region_property",
    # quadratic triangles: the numbering of the P2 dofs, and the corners of a triangle's three edges
    "p2_space", "p2_local_edges", "cut_along_interfaces_3d",
    # creeping flow: what it leaves out
    "flow_inertia", "fsi_sudden_start", "last_step_heat_3d",
    # the load of a flow on a part
    "WallForce", "wall_force_3d", "NodalLoad",
    # mechanics
    "lame", "constitutive", "element_materials", "element_constitutive", "stiffness_and_stress", "stress_of",
    "body_load", "check_solution", "displacement", "at_fixed", "vector_stiffness",
    "thermal_coefficient", "physical_energy", "verify_snapshot",
    # frames: the second-order check of a linear static solve
    "linear_frame_is_enough", "second_order_frame", "frame_moments_lack",
    # contact: the elements across a patch
    "patch_elements",
    # plates and shells: the mesh error estimated from a solve
    "buckles_below", "estimated_load_factor", "conductors_alone", "face_wrinkling", "layer_shear_effect", "plate_mesh_error", "plate_output_error",
    # heated solids: the thin parts under compression, and the temperature change at which one buckles
    "BucklingScreen", "BucklingTooLarge", "highest_strain", "lowest_modulus", "thermal_buckling", "thin_parts",
    # solids with links, springs and bolts: the large-deflection check of a linear static solve
    "connected_large_deflection", "StressJumps", "solve_connected_keeping",
    # moving-mesh solves
    "solve_steady_heat_moving", "solve_transient_heat_moving", "solve_steady_electric_moving",
    "solve_elasticity_moving", "solve_thermoelasticity_moving", "solve_steady_thermoelasticity_moving",
    # electromagnetics: edge elements, mode solve and coordinates, mode overlaps, radial PML
    "assemble_curlcurl", "assemble_edge_mass", "assemble_edge_grad", "eval_edge_field",
    "assemble_curlcurl_3d", "assemble_edge_mass_3d", "assemble_edge_grad_3d", "eval_edge_field_3d",
    "solve_modes", "assemble_mode_system", "mode_coordinates", "scalar_coordinate_system",
    "solve_scalar_coordinates",
    "vector_power", "vector_cross_power", "vector_field_overlap", "normalize_vector", "coupling_efficiency",
    "confinement_factor", "overlap_matrix", "centroid_field", "interpolate_vector_field", "effective_area",
    "scalar_power", "scalar_overlap", "normalize_scalar", "scalar_coupling_efficiency",
    "scalar_confinement_factor", "scalar_effective_area",
    "radial_pml_coeffs",
]
