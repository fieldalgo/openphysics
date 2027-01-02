# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Export saved fields to VTU for ParaView and other VTK viewers.

Reads a ``fields.npz`` written by ``save()`` and writes one mesh file with
meshio (MIT), installed by the optional extra ``simcase[export]``. The saved
``fields.npz`` stays the reference result; the export is a viewing copy.

Supported layouts:

- rectangle heat, format 0.3 (``thermal2d-p1-node-cell-v2``; with flux or
  convection sides ``thermal2d-p1-node-cell-boundary-v3``): point data
  ``temperature`` and the nodal ``generated_heat_rate_per_depth``,
  ``reaction_heat_rate_per_depth`` and ``residual_heat_rate_per_depth`` arrays,
  plus ``outward_prescribed_heat_rate_per_depth``,
  ``ambient_convective_heat_rate_per_depth``,
  ``outward_convective_heat_rate_per_depth`` and ``applied_heat_rate_per_depth``
  with boundary sides (W/m); cell data ``heat_flux``. Each name is its
  ``fields.npz`` name, and a ``<FieldData>`` block holds two ``UInt8`` arrays
  (UTF-8 JSON): ``units`` (each exported array's canonical unit, the same as
  ``field_units``) and ``conventions`` (the registry sign sentence of each signed
  array)
- transient rectangle heat, format 0.3 (``thermal2d-transient-p1-node-cell-v2``;
  with flux or convection sides ``thermal2d-transient-p1-node-cell-boundary-v2``):
  the same arrays plus ``heat_storage_rate_per_depth`` at one stored time
  (``time_index``, default the last), or every stored time with
  ``export_time_series``: one VTU per time plus a ParaView collection (``.pvd``)
  that records each ``time`` (s) as its timestep. The step rates are present from
  the second stored time on. Each VTU carries the same FieldData block
- region heat, format 0.3 (``thermal2d-p1-node-cell-regions-v2``,
  ``thermal2d-transient-p1-node-cell-regions-v2`` and the axisymmetric
  ``thermal-axisymmetric-p1-node-cell-regions-v2`` and
  ``thermal-axisymmetric-transient-p1-node-cell-regions-v2``): the rectangle
  arrays and FieldData block, plus the static integer cell data
  ``triangle_regions`` (no unit). An axisymmetric result has (r, z) points and
  full-revolution rates without ``_per_depth`` (W, J)
- the steady heat layouts with radiation and natural convection rates (``NONLINEAR_HEAT_LAYOUTS``:
  ``thermal2d-p1-node-cell-boundary-v4``, ``thermal2d-p1-node-cell-regions-v3`` and
  ``thermal-axisymmetric-p1-node-cell-regions-v3``) are refused by name: their VTU export is not
  supported yet; read the rates from fields.npz
- every layout saved before the units and naming batch (``RETIRED_LAYOUTS``: heat,
  electric, Joule, mechanics, waveguide modes and the cavity) is refused by name:
  re-create the document in format 0.3
- 3D PEC cavity, format 0.3 (``cavity3d-edge-v2``): tetrahedra on the saved
  ``node_coordinates`` (m) with cell data ``mass_normalized_electric_field_mode_<k>``
  at centroids (the saved arbitrary SI normalization, unit 1/m^(3/2)) and the
  FieldData block
- 3D cavity with materials and lossy walls, format 0.3
  (``cavity3d-edge-complex-v2``): VTK has no complex arrays, so each complex mode
  field becomes the cell data ``mass_normalized_electric_field_mode_<k>_real`` and
  ``_imag`` (unit 1/m^(3/2), the saved normalization under exp(-i omega t)), and the
  per-tetrahedron materials become ``relative_permittivity_real``/``_imag`` and
  ``relative_permeability_real``/``_imag`` (dimensionless); the FieldData block adds
  the time convention. Complex frequencies, quality factors and wall conductivities
  are not per cell and stay in ``fields.npz`` and ``summary.json``
- driven 3D guide, format 0.3 (``em-driven3d-centroid-v1``, ``em.driven3d`` with saved fields):
  tetrahedra on the saved ``node_coordinates`` (m) with cell data ``E_re_<port>`` and
  ``E_im_<port>`` per driven port (V/m at centroids, exp(-i omega t)) and the static integer
  ``tetrahedron_regions``; the FieldData block holds ``units`` and ``conventions`` (time convention,
  element order, port order, region names)
- 3D electromagnetics and acoustics, format 0.3 (``simcase.export3d``: ``acoustics.pressure3d`` and ``modes3d``, ``em.electrostatics3d``,
  ``electroquasistatic3d``, ``transient_electroquasistatic3d``, ``magnetostatics3d``, ``eddy_current3d``, ``transient_eddy3d``,
  ``moving_conductor3d`` and ``induction_heating3d``): every saved array at the nodes or the tetrahedra under its saved name, with the
  integer cell data ``tetrahedron_regions``
- electric conduction and Joule heating, format 0.3 (``electric-joule2d-p1-v2``, the
  layout of ``electric.steady2d``, ``joule.steady2d`` and ``joule.temperature2d``; and
  ``electric2d-p1-node-cell-regions-v2`` of region ``electric.steady2d`` and
  ``electric-joule2d-p1-node-cell-regions-v2`` of region ``joule.steady2d`` and
  ``electric-joule2d-temperature-p1-node-cell-regions-v2`` of region ``joule.temperature2d``,
  which add the static integer cell data ``triangle_regions``): point data
  ``electric_potential`` and the nodal ``joule_power_per_depth``,
  ``reaction_current_per_depth``, ``outward_prescribed_current_per_depth`` and
  ``residual_current_per_depth``; cell data ``electric_field``, ``current_density``,
  ``electrical_conductivity`` and ``joule_power_density`` at centroids. A Joule result
  adds ``temperature``, the nodal heat rates and cell ``heat_flux``; a
  temperature-dependent one adds ``evaluation_temperature``. Each name is its
  ``fields.npz`` name, and the FieldData block holds ``units`` and ``conventions``
- waveguide modes (``em-modes2d-p1-node-centroid-v2``, the layout of
  ``em.modes2d`` results tracked per mode, SI under exp(-i omega t)): points are
  the saved ``node_coordinates`` in metres. Each array is named by its
  ``fields.npz`` name with the per-mode suffix ``_mode_<k>`` (zero-based column)
  and, for a complex array, the parts ``_real``/``_imag``: a scalar result
  writes the nodal ``unnormalized_mode_field_mode_<k>`` (complex when lossy or
  with PML); a vector result writes the complex centroid field as cell data
  ``unnormalized_electric_field_mode_<k>_real``/``_imag`` (x, y, z; the saved
  relative normalization, maximum centroid |E| = 1) and the complex nodal
  longitudinal component as point data
  ``unnormalized_electric_field_z_mode_<k>_real``/``_imag``. Every mode VTU
  carries the static integer cell data ``regions`` and the FieldData ``units``
  and ``conventions`` (with ``time_convention`` when an array is complex).
  ``export_fields`` takes a single-point result; ``export_sweep`` writes one VTU
  per study point plus a ``.pvd`` collection whose timestep is the vacuum
  wavelength in metres for a strictly monotone wavelength sweep and the point
  index otherwise. PML results (``field_representation`` ``pml-*``) use the same
  layout: the arrays cover the absorbing layer too, where the fields are
  artificial. ``effective_index``, ``edges``, the edge line integrals, tracking
  and open-boundary diagnostics stay in ``fields.npz``. The subspace layout
  ``em-modes2d-subspace-raw-v2`` (raw eigenpair columns per cluster) is
  refused.
- 2D linear elasticity (``mechanics2d-p1-v2``, the layout of
  ``mechanics.elasticity2d``): point data ``displacement`` and the nodal
  ``applied_force_per_depth``, ``reaction_force_per_depth`` and
  ``residual_force_per_depth`` arrays as vectors with a zero z component; cell
  data one named scalar per saved component, by its ``field_components`` name:
  ``strain_xx``, ``strain_yy``, ``engineering_shear_strain_xy`` from ``strain``
  and ``stress_xx``, ``stress_yy``, ``stress_xy`` from ``stress``.
- steady heat then thermal stress (``thermoelastic2d-p1-v2``, the layout of
  ``mechanics.thermoelastic2d``): point data ``temperature`` and the nodal heat
  rates (W/m) as scalars, ``displacement`` and the nodal applied, thermal
  equivalent, body, traction, reaction and residual force arrays (N/m) as
  vectors; cell data ``heat_flux`` (vector), ``stress_zz`` and ``strain_zz``
  (scalars) and the named components of ``strain``, ``thermal_strain``
  (``thermal_strain_xx``, ..., ``engineering_shear_thermal_strain_xy``),
  ``elastic_strain`` and ``stress``. Both mechanics layouts carry the FieldData
  ``units`` and ``conventions``; the region mechanics layouts are not exported.

Dirichlet node lists, ``metadata_json`` and the summary are not copied: the
arrays named above are exported when the saved file holds them, nothing else.
A ``fields.npz`` without a ``field_layout`` array is refused: results saved
before their layout was recorded must be regenerated from their ``model.json``.

2D coordinates get z = 0, and 2D cell vectors get a zero z component, as VTK
expects. Times, frequencies and units stay in ``fields.npz`` and
``summary.json``. The ``.pvd`` collection is plain VTK XML written with the standard library.

``export_xdmf`` and ``export_cad_xdmf`` write the same arrays to one XDMF 3 file: a Temporal
collection over one mesh grid (every stored time of a transient heat result or CAD record, every
study point of a mode result, else one step at time 0), the data inline as XML through
``meshio.xdmf.TimeSeriesWriter`` (float64 with 17 significant digits, so exact), with no HDF5 file
and no h5py; the ``units`` and ``conventions`` are two ``Information`` elements of the ``Domain``.
Abaqus, Nastran and Exodus II meshes are in ``simcase.mesh_formats``.

``read_vtu`` reads a VTU file back (ours, or one VTK or ParaView wrote) with the standard library and numpy,
and ``write_vtu`` writes what it read as ``export_fields`` writes, so an export read and written again keeps
its bytes.
"""

import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from . import export3d

__all__ = ["export_fields", "export_time_series", "export_sweep", "export_xdmf", "export_cad_xdmf", "VtuData",
           "read_vtu", "write_vtu",
           "SUPPORTED_LAYOUTS", "RETIRED_LAYOUTS", "NONLINEAR_HEAT_LAYOUTS",
           "inject_field_data", "read_field_data", "CAD_RECORDS", "export_cad_record", "export_cad_time_series",
           "write_cad_msh"]

#: layout identifiers of results saved before the units and naming batch, each mapped to the
#: identifier that replaced it; such a fields.npz is refused by name. Each kind's commit of
#: the batch moves its identifiers here when it replaces them in SUPPORTED_LAYOUTS.
RETIRED_LAYOUTS: dict[str, str] = {
    "thermal2d-p1-node-cell-v1": "thermal2d-p1-node-cell-v2",
    "thermal2d-p1-node-cell-boundary-v2": "thermal2d-p1-node-cell-boundary-v3",
    "thermal2d-transient-p1-node-cell-v1": "thermal2d-transient-p1-node-cell-v2",
    "thermal2d-transient-p1-node-cell-boundary-v1": "thermal2d-transient-p1-node-cell-boundary-v2",
    "thermal2d-p1-node-cell-regions-v1": "thermal2d-p1-node-cell-regions-v2",
    "thermal2d-transient-p1-node-cell-regions-v1": "thermal2d-transient-p1-node-cell-regions-v2",
    "thermal-axisymmetric-p1-node-cell-regions-v1": "thermal-axisymmetric-p1-node-cell-regions-v2",
    "thermal-axisymmetric-transient-p1-node-cell-regions-v1": "thermal-axisymmetric-transient-p1-node-cell-regions-v2",
    "electric-joule2d-p1-v1": "electric-joule2d-p1-v2",
    "electric2d-p1-node-cell-regions-v1": "electric2d-p1-node-cell-regions-v2",
    "electric-joule2d-p1-node-cell-regions-v1": "electric-joule2d-p1-node-cell-regions-v2",
    "mechanics2d-p1-v1": "mechanics2d-p1-v2",
    "thermoelastic2d-p1-v1": "thermoelastic2d-p1-v2",
    "em-modes2d-p1-node-centroid-v1": "em-modes2d-p1-node-centroid-v2",
    "em-modes2d-subspace-raw-v1": "em-modes2d-subspace-raw-v2",
    "cavity3d-edge-v1": "cavity3d-edge-v2",
    "cavity3d-edge-complex-v1": "cavity3d-edge-complex-v2",
}

# rectangle heat (format 0.3): arrays under registry names, SI, with VTU unit metadata
_STEADY = "thermal2d-p1-node-cell-v2"
_STEADY_BOUNDARY = "thermal2d-p1-node-cell-boundary-v3"
_TRANSIENT = "thermal2d-transient-p1-node-cell-v2"
_TRANSIENT_BOUNDARY = "thermal2d-transient-p1-node-cell-boundary-v2"
_STEADY_REGIONS = "thermal2d-p1-node-cell-regions-v2"
_AXISYMMETRIC_REGIONS = "thermal-axisymmetric-p1-node-cell-regions-v2"   # (r, z) points; rates in W, plain names
_TRANSIENT_REGIONS = "thermal2d-transient-p1-node-cell-regions-v2"
_TRANSIENT_AXISYMMETRIC_REGIONS = "thermal-axisymmetric-transient-p1-node-cell-regions-v2"   # (r, z); W, plain names
_HEAT_03 = (_STEADY, _STEADY_BOUNDARY, _TRANSIENT, _TRANSIENT_BOUNDARY, _STEADY_REGIONS, _TRANSIENT_REGIONS,
            _AXISYMMETRIC_REGIONS, _TRANSIENT_AXISYMMETRIC_REGIONS)
_CAVITY = "cavity3d-edge-v2"
_CAVITY_COMPLEX = "cavity3d-edge-complex-v2"
_DRIVEN = "em-driven3d-centroid-v1"
# electric and Joule (format 0.3): arrays under registry names, SI, with VTU unit metadata
_ELECTRIC_JOULE = "electric-joule2d-p1-v2"
_ELECTRIC_REGIONS = "electric2d-p1-node-cell-regions-v2"   # electric.steady2d on material regions
_JOULE_REGIONS = "electric-joule2d-p1-node-cell-regions-v2"   # joule.steady2d on material regions
# joule.temperature2d on material regions: the region Joule arrays plus evaluation_temperature
_JOULE_TEMPERATURE_REGIONS = "electric-joule2d-temperature-p1-node-cell-regions-v2"
_ELECTRIC_LAYOUTS = (_ELECTRIC_JOULE, _ELECTRIC_REGIONS, _JOULE_REGIONS, _JOULE_TEMPERATURE_REGIONS)
_MODES = "em-modes2d-p1-node-centroid-v2"
_MODES_SUBSPACE = "em-modes2d-subspace-raw-v2"
#: steady heat layouts with radiation and natural convection rates (simcase.thermal_nonlinear): refused by
#: name, their VTU export is not supported yet
NONLINEAR_HEAT_LAYOUTS = ("thermal2d-p1-node-cell-boundary-v4", "thermal2d-p1-node-cell-regions-v3",
                          "thermal-axisymmetric-p1-node-cell-regions-v3")
# mechanics (format 0.3): arrays under registry names, SI, with VTU unit metadata
_MECHANICS = "mechanics2d-p1-v2"
_THERMOELASTIC = "thermoelastic2d-p1-v2"
_MECHANICS_LAYOUTS = (_MECHANICS, _THERMOELASTIC)
_TRANSIENT_LAYOUTS = (_TRANSIENT, _TRANSIENT_REGIONS, _TRANSIENT_BOUNDARY, _TRANSIENT_AXISYMMETRIC_REGIONS)
_REGION_LAYOUTS = (_STEADY_REGIONS, _TRANSIENT_REGIONS, _AXISYMMETRIC_REGIONS, _TRANSIENT_AXISYMMETRIC_REGIONS)
# the order of SUPPORTED_LAYOUTS is pinned by tests: new layouts go at the end
SUPPORTED_LAYOUTS = (_STEADY, _STEADY_BOUNDARY, _TRANSIENT, _CAVITY, _STEADY_REGIONS, _TRANSIENT_REGIONS,
                     _ELECTRIC_JOULE, _CAVITY_COMPLEX, _TRANSIENT_BOUNDARY, _MODES, *_MECHANICS_LAYOUTS,
                     _AXISYMMETRIC_REGIONS, _TRANSIENT_AXISYMMETRIC_REGIONS, _ELECTRIC_REGIONS, _JOULE_REGIONS,
                     _JOULE_TEMPERATURE_REGIONS, _DRIVEN, *export3d.LAYOUTS)
#: nodal arrays of the format 0.3 heat layouts; the steps rates start at the second stored time
_RATES_03 = ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "heat_storage_rate",
             "outward_prescribed_heat_rate", "ambient_convective_heat_rate", "outward_convective_heat_rate",
             "applied_heat_rate")
# planar layouts save the rates per depth; the axisymmetric ones over the full revolution (plain names)
_NODAL_03 = ("temperature", *(name + "_per_depth" for name in _RATES_03), *_RATES_03)
# electric and Joule arrays by VTK association; absent arrays are skipped (a plain electric
# result has no heat arrays, only joule.temperature2d has evaluation_temperature). Prescribed
# node lists are not exported.
_ELECTRIC_NODAL = ("electric_potential", "joule_power_per_depth", "reaction_current_per_depth",
                   "outward_prescribed_current_per_depth", "residual_current_per_depth",
                   "temperature", "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth",
                   "residual_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
                   "ambient_convective_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
                   "applied_heat_rate_per_depth", "evaluation_temperature")
_ELECTRIC_CELL_VECTORS = ("electric_field", "current_density", "heat_flux")
_ELECTRIC_CELL_SCALARS = ("electrical_conductivity", "joule_power_density")
# mechanics2d-p1-v2 and thermoelastic2d-p1-v2: (N,) nodal scalars, (N,2) nodal
# vectors, (T,2) cell vectors, (T,) cell scalars and (T,3) element arrays split
# into named scalar cell data, their field_components names in the saved order.
# Prescribed node and DOF lists stay in fields.npz; absent arrays are skipped.
_MECHANICS_NODAL_SCALARS = ("temperature", "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth",
                            "residual_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
                            "ambient_convective_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
                            "applied_heat_rate_per_depth")
_MECHANICS_NODAL = ("displacement", "applied_force_per_depth", "thermal_equivalent_force_per_depth",
                    "applied_body_force_per_depth", "applied_traction_force_per_depth", "reaction_force_per_depth",
                    "residual_force_per_depth")
_MECHANICS_CELL_VECTORS = ("heat_flux",)
_MECHANICS_CELL_SCALARS = ("stress_zz", "strain_zz")
_MECHANICS_CELL = {"strain": ("strain_xx", "strain_yy", "engineering_shear_strain_xy"),
                   "thermal_strain": ("thermal_strain_xx", "thermal_strain_yy", "engineering_shear_thermal_strain_xy"),
                   "elastic_strain": ("elastic_strain_xx", "elastic_strain_yy", "engineering_shear_elastic_strain_xy"),
                   "stress": ("stress_xx", "stress_yy", "stress_xy")}
# cavity3d-edge-complex-v2 static per-tetrahedron complex material arrays.
_CAVITY_COMPLEX_CELL = ("relative_permittivity", "relative_permeability")
_CAVITY_FIELD = "mass_normalized_electric_field"


def _meshio():
    try:
        import meshio
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ImportError("export needs meshio: pip install 'simcase[export]'") from error
    return meshio


def _points(nodes):
    nodes = np.asarray(nodes, dtype=float)
    if nodes.ndim != 2 or nodes.shape[1] not in (2, 3):
        raise ValueError("expected (N,2) or (N,3) node coordinates")
    if nodes.shape[1] == 2:
        nodes = np.column_stack([nodes, np.zeros(len(nodes))])
    return nodes


def _vector3(values):
    values = np.asarray(values, dtype=float)
    if values.shape[-1] == 2:
        values = np.concatenate([values, np.zeros(values.shape[:-1] + (1,))], axis=-1)
    return values


def _transient_at_03(data, index):
    """Point and cell data of a format 0.3 transient heat result at the stored time ``index``."""
    times = np.asarray(data["time"], dtype=float)
    point_data = {}
    for name in _NODAL_03:
        if name not in data:
            continue
        history = np.asarray(data[name], dtype=float)
        offset = len(times) - len(history)
        if index - offset >= 0:
            point_data[name] = history[index - offset]
    cell_data = {"heat_flux": [_vector3(np.asarray(data["heat_flux"])[index])]}
    return point_data, cell_data


def _heat_03(data, layout, time_index):
    points = _points(data["node_coordinates"])
    cells = [("triangle", np.asarray(data["triangles"], dtype=np.int64))]
    if layout in _TRANSIENT_LAYOUTS:
        index = range(len(data["time"]))[time_index]  # IndexError for an invalid index
        point_data, cell_data = _transient_at_03(data, index)
    else:
        point_data = {name: np.asarray(data[name], dtype=float) for name in _NODAL_03 if name in data}
        cell_data = {"heat_flux": [_vector3(data["heat_flux"])]}
    cell_data.update(_region_cell_data(data, layout))
    return points, cells, point_data, cell_data


#: exported arrays without a unit: the static region ids of a region layout
_STRUCTURAL = ("triangle_regions", "tetrahedron_regions")


def _unit_metadata(names, complex_names=()):
    """The FieldData ``units`` and ``conventions`` of the exported arrays: each array's
    canonical unit and, for a signed quantity, its registry sign sentence."""
    from physmat import units as registry
    found = {name: registry.quantity(name) for name in names}
    conventions = {"sign": {name: q.sign["en"] for name, q in found.items() if q.sign}}
    if complex_names:
        from .results_common import TIME_CONVENTION
        conventions["time_convention"] = TIME_CONVENTION
    return {name: q.unit for name, q in found.items()}, conventions


def _region_cell_data(data, layout):
    """Static dimensionless region IDs, without renumbering or interpolation."""
    if layout not in (*_REGION_LAYOUTS, _ELECTRIC_REGIONS, _JOULE_REGIONS, _JOULE_TEMPERATURE_REGIONS):
        return {}
    regions = np.asarray(data.get("triangle_regions"))
    if (regions.shape != (len(data["triangles"]),) or regions.dtype.kind not in "iu"
            or np.any(regions < 0)):
        raise ValueError("triangle_regions must contain one non-negative integer per triangle")
    return {"triangle_regions": [regions]}


def _electric_joule(data):
    points = _points(data["node_coordinates"])
    triangles = np.asarray(data["triangles"], dtype=np.int64)
    cells = [("triangle", triangles)]
    point_data, cell_data = {}, {}
    for name in _ELECTRIC_NODAL:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(points),):
                raise ValueError(f"{name}: expected one value per node, got shape {values.shape}")
            point_data[name] = values
    for name in _ELECTRIC_CELL_VECTORS:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(triangles), 2):
                raise ValueError(f"{name}: expected one 2D vector per triangle, got shape {values.shape}")
            cell_data[name] = [_vector3(values)]
    for name in _ELECTRIC_CELL_SCALARS:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(triangles),):
                raise ValueError(f"{name}: expected one value per triangle, got shape {values.shape}")
            cell_data[name] = [values]
    if "electric_potential" not in point_data:
        raise ValueError("an electric or Joule export needs the saved electric_potential array")
    return points, cells, point_data, cell_data


def _mechanics(data, layout):
    points = _points(data["node_coordinates"])
    triangles = np.asarray(data["triangles"], dtype=np.int64)
    cells = [("triangle", triangles)]
    point_data, cell_data = {}, {}
    for name in _MECHANICS_NODAL_SCALARS:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(points),):
                raise ValueError(f"{name}: expected one value per node, got shape {values.shape}")
            point_data[name] = values
    for name in _MECHANICS_NODAL:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(points), 2):
                raise ValueError(f"{name}: expected one 2D vector per node, got shape {values.shape}")
            point_data[name] = _vector3(values)
    for name in _MECHANICS_CELL_VECTORS:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(triangles), 2):
                raise ValueError(f"{name}: expected one 2D vector per triangle, got shape {values.shape}")
            cell_data[name] = [_vector3(values)]
    for name in _MECHANICS_CELL_SCALARS:
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(triangles),):
                raise ValueError(f"{name}: expected one value per triangle, got shape {values.shape}")
            cell_data[name] = [values]
    for name, components in _MECHANICS_CELL.items():
        if name in data:
            values = np.asarray(data[name], dtype=float)
            if values.shape != (len(triangles), 3):
                raise ValueError(f"{name}: expected three components per triangle, got shape {values.shape}")
            for k, component in enumerate(components):
                cell_data[component] = [np.ascontiguousarray(values[:, k])]
    if "displacement" not in point_data:
        raise ValueError(f"{layout} export needs the saved displacement array")
    return points, cells, point_data, cell_data


def _cavity(data):
    points = _points(data["node_coordinates"])
    cells = [("tetra", np.asarray(data["tetrahedra"], dtype=np.int64))]
    fields = np.asarray(data[_CAVITY_FIELD], dtype=float)
    cell_data = {f"{_CAVITY_FIELD}_mode_{k}": [fields[k]] for k in range(len(fields))}
    cell_data.update(_tetrahedron_regions(data))
    return points, cells, {}, cell_data


def _real_imag(values):
    """VTK has no complex arrays: one C-ordered float array per part."""
    values = np.asarray(values)
    return (np.ascontiguousarray(values.real, dtype=float),
            np.ascontiguousarray(values.imag, dtype=float))


def _cavity_complex(data):
    points = _points(data["node_coordinates"])
    tetrahedra = np.asarray(data["tetrahedra"], dtype=np.int64)
    cells = [("tetra", tetrahedra)]
    fields = np.asarray(data[_CAVITY_FIELD])
    if fields.ndim != 3 or fields.shape[1:] != (len(tetrahedra), 3):
        raise ValueError(f"{_CAVITY_FIELD}: expected shape (modes, tetrahedra, 3), got {fields.shape}")
    cell_data = {}
    for k in range(len(fields)):
        real, imag = _real_imag(fields[k])
        cell_data[f"{_CAVITY_FIELD}_mode_{k}_real"] = [real]
        cell_data[f"{_CAVITY_FIELD}_mode_{k}_imag"] = [imag]
    for name in _CAVITY_COMPLEX_CELL:
        values = np.asarray(data[name])
        if values.shape != (len(tetrahedra),):
            raise ValueError(f"{name}: expected one value per tetrahedron, got shape {values.shape}")
        real, imag = _real_imag(values)
        cell_data[f"{name}_real"] = [real]
        cell_data[f"{name}_imag"] = [imag]
    cell_data.update(_tetrahedron_regions(data))
    return points, cells, {}, cell_data


def _driven(data):
    """em-driven3d-centroid-v1: tetrahedra on the saved nodes with, per driven port p in the saved port order,
    cell data ``E_re_<p>`` and ``E_im_<p>`` (the complex centroid field of unit TE10 incidence at p, V/m), and
    ``tetrahedron_regions``, each an index into the saved ``region_names``. Files from before the regions were saved
    have none."""
    points = _points(data["node_coordinates"])
    tetrahedra = np.asarray(data["tetrahedra"], dtype=np.int64)
    ports = [str(p) for p in data["ports"]]
    fields = np.asarray(data["electric_field"])
    if fields.shape != (len(ports), len(tetrahedra), 3):
        raise ValueError(f"electric_field: expected shape (ports, tetrahedra, 3), got {fields.shape}")
    cell_data = {}
    for port, field in zip(ports, fields):
        real, imag = _real_imag(field)
        cell_data[f"E_re_{port}"] = [real]
        cell_data[f"E_im_{port}"] = [imag]
    cell_data.update(_tetrahedron_regions(data))
    return points, [("tetra", tetrahedra)], {}, cell_data


def _tetrahedron_regions(data):
    """The static cell data ``tetrahedron_regions`` of a 3D result, each an index into the saved ``region_names``, or none for a file
    from before they were saved."""
    if "tetrahedron_regions" not in data:
        return {}
    regions = np.asarray(data["tetrahedron_regions"])
    if regions.shape != (len(data["tetrahedra"]),) or regions.dtype.kind not in "iu" or np.any(regions < 0) \
            or ("region_names" in data and np.any(regions >= len(data["region_names"]))):
        raise ValueError("tetrahedron_regions must contain one index into region_names per tetrahedron")
    return {"tetrahedron_regions": [regions]}


def _driven_metadata(data, names):
    from .results_common import TIME_CONVENTION
    units = {name: "V/m" for name in names if name not in _STRUCTURAL}
    conventions = {"time_convention": TIME_CONVENTION, "element_order": int(data["element_order"]),
                   "ports": [str(p) for p in data["ports"]], "electric_field_location": "tetrahedron_centroid",
                   "driven": "E_re_<p>, E_im_<p>: the field for unit TE10 incidence at port p, other ports matched"}
    return _with_regions(data, (units, conventions))


def _with_regions(data, metadata):
    """``(units, conventions)`` with the names that the saved ``tetrahedron_regions`` index."""
    units, conventions = metadata
    if "tetrahedron_regions" in data and "region_names" in data:
        conventions = {**conventions, "region_names": [str(name) for name in data["region_names"]]}
    return units, conventions


def _modes_mesh(data):
    """Points in metres (the saved ``node_coordinates``), triangle cells and the static region
    IDs of a mode result."""
    points = _points(data["node_coordinates"])
    triangles = np.asarray(data["triangles"], dtype=np.int64)
    regions = np.asarray(data["regions"])
    if regions.shape != (len(triangles),) or regions.dtype.kind not in "iu" or np.any(regions < 0):
        raise ValueError("regions must contain one non-negative integer per triangle")
    return points, [("triangle", triangles)], {"regions": [regions]}


def _mode_arrays(data):
    """(study points, validated per-point arrays) of a mode result.

    A scalar result holds ``unnormalized_mode_field`` (points, nodes, modes); a vector result
    ``unnormalized_electric_field`` (points, triangles, modes, 3) and, when saved,
    ``unnormalized_electric_field_z`` (points, nodes, modes).
    """
    n_nodes, n_triangles = len(data["node_coordinates"]), len(data["triangles"])
    if "unnormalized_electric_field" in data:
        electric = np.asarray(data["unnormalized_electric_field"])
        if electric.ndim != 4 or electric.shape[1] != n_triangles or electric.shape[3] != 3:
            raise ValueError("unnormalized_electric_field: expected shape (points, triangles, modes, 3) with "
                             f"{n_triangles} triangles, got {electric.shape}")
        count, modes = electric.shape[0], electric.shape[2]
        arrays = {"unnormalized_electric_field": electric}
        if "unnormalized_electric_field_z" in data:
            longitudinal = np.asarray(data["unnormalized_electric_field_z"])
            if longitudinal.shape != (count, n_nodes, modes):
                raise ValueError(f"unnormalized_electric_field_z: expected shape {(count, n_nodes, modes)}, "
                                 f"got {longitudinal.shape}")
            arrays["unnormalized_electric_field_z"] = longitudinal
    elif "unnormalized_mode_field" in data:
        fields = np.asarray(data["unnormalized_mode_field"])
        if fields.ndim != 3 or fields.shape[1] != n_nodes:
            raise ValueError(f"unnormalized_mode_field: expected shape (points, nodes, modes) with {n_nodes} nodes, "
                             f"got {fields.shape}")
        count, arrays = fields.shape[0], {"unnormalized_mode_field": fields}
    else:
        raise ValueError(f"{_MODES} export needs the saved unnormalized_mode_field (scalar) or "
                         "unnormalized_electric_field (vector) array")
    values = np.asarray(data["vacuum_wavelength"])
    if values.shape != (count,):
        raise ValueError(f"vacuum_wavelength: expected one value per study point, {(count,)}, got {values.shape}")
    return count, arrays


def _modes_at(arrays, index):
    """Point and cell data of the modes at study point ``index``, named by the saved array
    with the suffix ``_mode_<k>`` and, for a complex array, ``_real``/``_imag``."""
    point_data, cell_data = {}, {}
    if "unnormalized_mode_field" in arrays:
        fields = arrays["unnormalized_mode_field"][index]
        for k in range(fields.shape[1]):
            name = f"unnormalized_mode_field_mode_{k}"
            if fields.dtype.kind == "c":
                point_data[f"{name}_real"], point_data[f"{name}_imag"] = _real_imag(fields[:, k])
            else:
                point_data[name] = np.ascontiguousarray(fields[:, k], dtype=float)
        return point_data, cell_data
    electric = arrays["unnormalized_electric_field"][index]
    for k in range(electric.shape[1]):
        real, imag = _real_imag(electric[:, k, :])
        cell_data[f"unnormalized_electric_field_mode_{k}_real"] = [real]
        cell_data[f"unnormalized_electric_field_mode_{k}_imag"] = [imag]
    if "unnormalized_electric_field_z" in arrays:
        longitudinal = arrays["unnormalized_electric_field_z"][index]
        for k in range(longitudinal.shape[1]):
            real, imag = _real_imag(longitudinal[:, k])
            point_data[f"unnormalized_electric_field_z_mode_{k}_real"] = real
            point_data[f"unnormalized_electric_field_z_mode_{k}_imag"] = imag
    return point_data, cell_data


def _modes_metadata(names):
    """The FieldData ``units`` and ``conventions`` of exported mode arrays (``<array>_mode_<k>``
    with ``_real``/``_imag`` parts) and of the cavity's per-tetrahedron materials
    (``<array>_real``/``_imag``): each name's unit is its saved array's; a complex part adds the
    time convention."""
    from physmat import units as registry
    import re
    pattern = re.compile(r"(.+?)(?:_mode_\d+)?(_real|_imag)?")
    units, signs, complex_ = {}, {}, False
    for name in names:
        if name == "regions":
            continue
        found = pattern.fullmatch(name)
        base = found.group(1)
        quantity = registry.quantity("unnormalized_electric_field" if base == "unnormalized_electric_field_z"
                                     else base)
        units[name] = quantity.unit
        if quantity.sign:
            signs[name] = quantity.sign["en"]
        complex_ = complex_ or found.group(2) is not None
    conventions = {"sign": signs}
    if complex_:
        from .results_common import TIME_CONVENTION
        conventions["time_convention"] = TIME_CONVENTION
    return units, conventions


def _modes(data):
    points, cells, static = _modes_mesh(data)
    count, arrays = _mode_arrays(data)
    if count != 1:
        raise ValueError(f"this em.modes2d result has {count} study points; export_fields writes a "
                         "single-point result. Use export_sweep(fields_npz, output_dir) for one VTU per "
                         "point and a .pvd collection")
    point_data, cell_data = _modes_at(arrays, 0)
    cell_data.update(static)
    return points, cells, point_data, cell_data


def _sweep_timesteps(data, count):
    """Vacuum wavelengths in metres of a strictly monotone wavelength sweep, else point indices."""
    values = np.asarray(data["vacuum_wavelength"], dtype=float)
    steps = np.diff(values)
    if str(data.get("study_parameter", "")).endswith(".vacuum_wavelength") and (
            np.all(steps > 0) or np.all(steps < 0)):
        return [float(v) for v in values]
    return [float(i) for i in range(count)]


def _refuse_subspace():
    raise ValueError(
        f"layout {_MODES_SUBSPACE!r} holds raw eigenpair columns per cluster (effective_index and the "
        "unnormalized_* fields of each column, frame_transform), not tracked modes; their VTU export is deferred. "
        "Read them from fields.npz, or run the sweep with resolved-mode tracking "
        f"(the default) for the per-mode layout {_MODES!r}")


def _layout(data):
    """The saved layout identifier. A file without one cannot be interpreted; a retired one is refused."""
    if "field_layout" not in data:
        raise ValueError(
            "fields.npz has no 'field_layout' array, so its layout cannot be identified. A result saved "
            "before its layout was recorded (em.modes2d results before em-modes2d-p1-node-centroid-v1) must "
            "be regenerated: run its model.json again into a new directory "
            "(python -m simcase run model.json -o <new directory>) and export that fields.npz")
    layout = str(data["field_layout"])
    if layout in RETIRED_LAYOUTS:
        raise ValueError(f"saved before the units and naming batch (layout {layout}); re-create the document in "
                         "format 0.3 and run it")
    if layout in NONLINEAR_HEAT_LAYOUTS:
        raise ValueError(f"layout {layout!r} holds radiation and natural convection heat rates; its VTU export is "
                         "not supported yet: read them from fields.npz")
    if layout in export3d.PATHS:
        raise ValueError(f"layout {layout!r} holds {export3d.PATHS[layout]}, which are lines and not fields on the mesh; their VTU export "
                         "is not supported: read position, path_position and path_offsets, where saved, from fields.npz")
    return layout


# -- unit metadata in VTU -------------------------------------------------------------------------

def _uint8_array(name: str, value) -> str:
    data = json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False).encode("utf-8")
    numbers = " ".join(str(b) for b in data)
    return (f'<DataArray type="UInt8" Name="{name}" NumberOfTuples="{len(data)}" format="ascii">\n'
            f"{numbers}\n</DataArray>\n")


def inject_field_data(path, units: dict, conventions: dict, extra: dict | None = None) -> None:
    """Insert the unit metadata into a VTU file meshio wrote.

    Adds ``<FieldData>`` as the first child of ``<UnstructuredGrid>`` with two ``UInt8`` arrays
    in ASCII: ``units``, the UTF-8 bytes of a JSON map of every exported array to its canonical
    unit, and ``conventions``, the UTF-8 bytes of a JSON object (the time convention of complex
    arrays and the sign sentences of signed quantities). ``UInt8``, not ``String``: meshio 5.3
    cannot read a ``String`` array back, and it drops field data when it writes VTU itself.
    Every other byte of the file stays as written. ``extra``: further JSON values, each a ``UInt8`` array of its
    name after those two (a frequency record's ``frequency_hz``)."""
    path = Path(path)
    data = path.read_bytes()
    tag = b"<UnstructuredGrid>"
    at = data.find(tag)
    if at < 0 or data.count(tag) != 1 or b"<FieldData" in data:
        raise ValueError(f"{path}: expected one VTU UnstructuredGrid without FieldData")
    block = ("\n<FieldData>\n" + _uint8_array("units", units) + _uint8_array("conventions", conventions)
             + "".join(_uint8_array(name, value) for name, value in (extra or {}).items())
             + "</FieldData>").encode("utf-8")
    path.write_bytes(data[:at + len(tag)] + block + data[at + len(tag):])


def read_field_data(path) -> dict:
    """The JSON values of the ``UInt8`` FieldData arrays of a VTU file, or of the ``Information`` elements
    of the ``Domain`` of an XDMF file written by ``export_xdmf``, read with ``xml.etree``."""
    root = ET.parse(path).getroot()
    out = {}
    if root.tag == "Xdmf":
        for info in root.iterfind("Domain/Information"):
            out[info.get("Name")] = json.loads(info.get("Value"))
        return out
    for array in root.iter("FieldData"):
        for item in array:
            raw = bytes(int(b) for b in (item.text or "").split())
            out[item.get("Name")] = json.loads(raw.decode("utf-8"))
    return out


def _load(fields_npz):
    with np.load(fields_npz, allow_pickle=False) as archive:
        return {key: archive[key] for key in archive.files}


def export_fields(fields_npz, output, *, time_index=-1):
    """Write the fields of a saved result to the VTU file ``output``.

    Region layouts also include static cell data ``triangle_regions``. Its IDs
    index ``region_names`` in the saved metadata/summary; no names or material
    properties are copied to VTU. Complex cavity fields are written as
    ``_real``/``_imag`` pairs; elasticity strain and stress components become
    named scalar cell data. ``time_index`` applies to transient layouts
    only. A waveguide mode result (``em-modes2d-p1-node-centroid-v2``) must
    hold one study point; ``export_sweep`` writes sweeps. Refuses to overwrite
    an existing file. Returns the output path.
    """
    output = Path(output)
    if output.suffix.lower() != ".vtu":
        raise ValueError("output must end in .vtu")
    if output.exists():
        raise FileExistsError(f"{output} already exists; choose a new file name")
    data = _load(fields_npz)
    layout = _layout(data)
    points, cells, point_data, cell_data = _single(data, layout, time_index)
    meshio = _meshio()
    mesh = meshio.Mesh(points, cells, point_data=point_data, cell_data=cell_data)
    meshio.vtu.write(output, mesh, binary=True, compression="zlib")
    metadata = _metadata(data, layout)
    if metadata is not None:
        inject_field_data(output, *metadata([*point_data, *cell_data]))
    return output


def _single(data, layout, time_index):
    """``(points, cells, point_data, cell_data)`` of one exported step of a supported layout."""
    if layout in _HEAT_03:
        return _heat_03(data, layout, time_index)
    if layout in _ELECTRIC_LAYOUTS:
        parts = _electric_joule(data)
        parts[3].update(_region_cell_data(data, layout))
        return parts
    if layout in _MECHANICS_LAYOUTS:
        return _mechanics(data, layout)
    if layout == _CAVITY:
        return _cavity(data)
    if layout == _CAVITY_COMPLEX:
        return _cavity_complex(data)
    if layout == _MODES:
        return _modes(data)
    if layout == _DRIVEN:
        return _driven(data)
    if layout in export3d.LAYOUTS:
        points, cells, static = export3d.mesh(data)
        index = range(len(export3d.times(data)))[time_index] if layout in export3d.TRANSIENT else None
        point_data, cell_data = export3d.arrays_at(data, index)
        return points, cells, point_data, {**cell_data, **static}
    if layout == _MODES_SUBSPACE:
        _refuse_subspace()
    raise ValueError(f"unsupported field layout {layout!r}; supported: {SUPPORTED_LAYOUTS}")


def _metadata(data, layout):
    """The function of the exported array names giving the ``units`` and ``conventions`` of a layout."""
    if layout in (*_HEAT_03, *_ELECTRIC_LAYOUTS, *_MECHANICS_LAYOUTS):
        return lambda names: _unit_metadata([name for name in names if name not in _STRUCTURAL])
    if layout in (_MODES, _CAVITY, _CAVITY_COMPLEX):
        return lambda names: _with_regions(data, _modes_metadata([n for n in names if n not in _STRUCTURAL]))
    if layout == _DRIVEN:
        return lambda names: _driven_metadata(data, list(names))
    if layout in export3d.LAYOUTS:
        return lambda names: export3d.metadata(data, names)
    return None


def _collection_target(output_dir, name):
    """Check a collection's file stem and output directory before anything is read or written."""
    if not isinstance(name, str) or not name or name in (".", "..") or any(
            c in name for c in '/\\:'):
        raise ValueError("name must be a plain file stem without path separators")
    output_dir = Path(output_dir)
    if os.path.lexists(output_dir) and (not output_dir.is_dir() or any(output_dir.iterdir())):
        raise FileExistsError(f"{output_dir} exists and is not an empty directory; "
                              "choose a new or empty output directory")
    return output_dir


def _write_collection(output_dir, name, points, cells, count, frames, metadata=None, width=None):
    """Write ``<name>_<k>.vtu`` per frame and the collection ``<name>.pvd``.

    ``frames`` yields ``count`` tuples ``(timestep, point_data, cell_data)`` in
    order; each timestep is written with ``repr`` so it round-trips exactly. With
    ``metadata`` (a function of the frame's array names giving ``units`` and
    ``conventions``), each VTU gets its FieldData unit block. ``width`` pads the
    frame number with zeros (default: at least 5 digits; 0 for none).
    Files are listed by relative POSIX name. On failure every file this call
    wrote, and the directory if it created it, are removed. Returns the ``.pvd``
    path.
    """
    meshio = _meshio()
    width = max(5, len(str(count - 1))) if width is None else width
    created_dir = not output_dir.exists()
    output_dir.mkdir(parents=True, exist_ok=True)
    written = []
    collection = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
    datasets = ET.SubElement(collection, "Collection")
    try:
        for index, (timestep, point_data, cell_data) in enumerate(frames):
            file_name = f"{name}_{index:0{width}d}.vtu"
            target = output_dir / file_name
            if os.path.lexists(target):
                raise FileExistsError(f"{target} appeared during export")
            mesh = meshio.Mesh(points, cells, point_data=point_data, cell_data=cell_data)
            written.append(target)
            meshio.vtu.write(target, mesh, binary=True, compression="zlib")
            if metadata is not None:
                inject_field_data(target, *metadata([*point_data, *cell_data]))
            ET.SubElement(datasets, "DataSet", timestep=repr(float(timestep)), group="", part="0",
                          file=file_name)
        pvd = output_dir / f"{name}.pvd"
        ET.indent(collection)
        with open(pvd, "xb") as stream:
            # Only a file this call created is removed on failure.
            written.append(pvd)
            ET.ElementTree(collection).write(stream, encoding="utf-8", xml_declaration=True)
    except BaseException:
        for path in written:
            try:
                path.unlink()
            except FileNotFoundError:
                pass
        if created_dir:
            try:
                output_dir.rmdir()
            except OSError:
                pass
        raise
    return pvd


def export_time_series(fields_npz, output_dir, *, name="fields"):
    """Write every stored time of a transient heat, 3D eddy-current or 3D electroquasistatic result for ParaView.

    Writes ``<name>_<k>.vtu`` for each stored time ``k`` (zero-padded) and the
    collection ``<name>.pvd`` into ``output_dir``, which must be new or empty;
    nothing is overwritten. Each VTU holds the arrays stored at that time, so
    ``reaction_w_per_m``, ``residual_w_per_m`` and ``storage_rate_w_per_m``
    appear from the second time on. The ``.pvd`` lists each file by a relative
    POSIX path with ``time_s`` as its timestep (written with ``repr``, so the
    value round-trips exactly). On failure, files written so far are removed.
    Region layouts include the same static ``triangle_regions`` in every VTU.
    Returns the ``.pvd`` path.
    """
    output_dir = _collection_target(output_dir, name)
    data = _load(fields_npz)
    layout = _layout(data)
    if layout in export3d.TRANSIENT:
        points, cells, static = export3d.mesh(data)
        steps = export3d.times(data)
        return _write_collection(output_dir, name, points, cells, len(steps), _frames_3d(data, steps, static), _metadata(data, layout))
    if layout not in _TRANSIENT_LAYOUTS:
        raise ValueError(f"time series export needs layout in {(*_TRANSIENT_LAYOUTS, *export3d.TRANSIENT)!r}, got {layout!r}")
    times = np.asarray(data["time"], dtype=float)
    if times.ndim != 1 or not len(times):
        raise ValueError("time must be a non-empty 1D array")
    points = _points(data["node_coordinates"])
    cells = [("triangle", np.asarray(data["triangles"], dtype=np.int64))]
    region_data = _region_cell_data(data, layout)

    def frames_03():
        for index, time in enumerate(times):
            point_data, cell_data = _transient_at_03(data, index)
            cell_data.update(region_data)
            yield time, point_data, cell_data

    def metadata(names):
        return _unit_metadata([name for name in names if name not in _STRUCTURAL])

    return _write_collection(output_dir, name, points, cells, len(times), frames_03(), metadata)


def _frames_3d(data, steps, static):
    for index, time in enumerate(steps):
        point_data, cell_data = export3d.arrays_at(data, index)
        yield time, point_data, {**cell_data, **static}


def export_sweep(fields_npz, output_dir, *, name="fields"):
    """Write every study point of a waveguide mode result for ParaView.

    Takes the layout ``em-modes2d-p1-node-centroid-v2`` with any number of
    study points and writes ``<name>_<k>.vtu`` per point ``k`` (zero-padded)
    plus the collection ``<name>.pvd`` into ``output_dir``, which must be new
    or empty. Each VTU holds that point's modes as ``export_fields`` writes
    them (points in metres, static ``regions``, the FieldData unit block). The
    ``.pvd`` timestep is the vacuum wavelength in metres when the saved
    ``study_parameter`` is the wavelength and the values are strictly
    monotone (every vector and PML sweep), and the point index otherwise (a
    scalar sweep of another parameter, or one whose values repeat or reverse);
    the values themselves stay in ``fields.npz``.
    On failure, files written so far are removed. The subspace layout is
    refused. Returns the ``.pvd`` path.
    """
    output_dir = _collection_target(output_dir, name)
    data = _load(fields_npz)
    layout = _layout(data)
    if layout == _MODES_SUBSPACE:
        _refuse_subspace()
    if layout != _MODES:
        raise ValueError(f"sweep export needs layout {_MODES!r}, got {layout!r}")
    points, cells, static = _modes_mesh(data)
    count, arrays = _mode_arrays(data)
    timesteps = _sweep_timesteps(data, count)

    def frames():
        for index in range(count):
            point_data, cell_data = _modes_at(arrays, index)
            cell_data.update(static)
            yield timesteps[index], point_data, cell_data

    return _write_collection(output_dir, name, points, cells, count, frames(), _modes_metadata)


# ---- XDMF (XML data inline; no h5py) ---------------------------------------------------------------------

def _xdmf_target(output):
    output = Path(output)
    if output.suffix.lower() != ".xdmf":
        raise ValueError("output must end in .xdmf")
    if output.exists():
        raise FileExistsError(f"{output} already exists; choose a new file name")
    return output


def _write_xdmf(output, points, cells, frames, metadata=None, extra=None):
    """Write one XDMF 3 file: a Temporal collection of ``frames`` (``(time, point_data, cell_data)``) over
    one mesh grid, every array inline as XML (``meshio.xdmf.TimeSeriesWriter``, format ``XML``: float64
    with 17 significant digits, exact), and the ``units`` and ``conventions`` of the union of the frames'
    array names as two ``Information`` elements of the ``Domain`` (JSON in ``Value``). The file is built in
    a temporary directory and created with exclusive creation, so an existing file is never replaced and
    nothing is left behind on failure. ``extra``: further JSON values, each an ``Information`` element of its name
    after those two. Returns the path."""
    import tempfile
    meshio = _meshio()
    names = []
    with tempfile.TemporaryDirectory() as tmp:
        scratch = Path(tmp) / "series.xdmf"
        with meshio.xdmf.TimeSeriesWriter(scratch, data_format="XML") as writer:
            writer.write_points_cells(points, cells)
            for time, point_data, cell_data in frames:
                writer.write_data(float(time), point_data=point_data, cell_data=cell_data)
                names += [name for name in (*point_data, *cell_data) if name not in names]
        tree = ET.parse(scratch)
    if metadata is not None:
        domain = tree.getroot().find("Domain")
        entries = [*zip(("units", "conventions"), metadata(names)), *(extra or {}).items()]
        for position, (key, value) in enumerate(entries):
            info = ET.Element("Information", Name=key,
                              Value=json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False))
            domain.insert(position, info)
    data = ET.tostring(tree.getroot(), encoding="utf-8", xml_declaration=True)
    with open(output, "xb") as stream:
        stream.write(data)
    return output


def export_xdmf(fields_npz, output):
    """Write the fields of a saved result to one XDMF file ``output`` (``.xdmf``) for ParaView.

    Every layout ``export_fields`` writes, as a Temporal collection over one mesh grid with the data
    inline as XML (no HDF5 file and no h5py): a transient layout holds every stored time (``Time``
    is the saved time in s, and each step the arrays its VTU holds), a waveguide mode result every
    study point (``Time`` is the ``.pvd`` timestep of ``export_sweep``: the vacuum wavelength in m for a
    strictly monotone wavelength sweep, else the point index), and every other layout one step at
    ``Time`` 0. The arrays and their names are those of the VTU export. The ``units`` and
    ``conventions`` of the exported arrays are two ``Information`` elements of the ``Domain``
    (``read_field_data`` reads them). Needs meshio (``simcase[export]``); refuses to overwrite an
    existing file. Returns the output path.
    """
    output = _xdmf_target(output)
    _meshio()
    data = _load(fields_npz)
    layout = _layout(data)
    if layout in _TRANSIENT_LAYOUTS:
        times = np.asarray(data["time"], dtype=float)
        if times.ndim != 1 or not len(times):
            raise ValueError("time must be a non-empty 1D array")
        points = _points(data["node_coordinates"])
        cells = [("triangle", np.asarray(data["triangles"], dtype=np.int64))]
        region_data = _region_cell_data(data, layout)
        frames = []
        for index, time in enumerate(times):
            point_data, cell_data = _transient_at_03(data, index)
            cell_data.update(region_data)
            frames.append((time, point_data, cell_data))
    elif layout in export3d.TRANSIENT:
        points, cells, static = export3d.mesh(data)
        frames = _frames_3d(data, export3d.times(data), static)
    elif layout == _MODES:
        points, cells, static = _modes_mesh(data)
        count, arrays = _mode_arrays(data)
        timesteps = _sweep_timesteps(data, count)
        frames = []
        for index in range(count):
            point_data, cell_data = _modes_at(arrays, index)
            cell_data.update(static)
            frames.append((timesteps[index], point_data, cell_data))
    else:
        points, cells, point_data, cell_data = _single(data, layout, -1)
        frames = [(0.0, point_data, cell_data)]
    return _write_xdmf(output, points, cells, frames, _metadata(data, layout))


# ---- Studio CAD run records (cad_document_v10.md and v11 section 10) -------------------------------------

#: the CAD run records whose fields these functions export
class Refused(ValueError):
    """A refusal of a CAD export (cad_document_v12.md sections 10 and 11): ``code``, ``params`` and the
    message, as the Studio functions and the server's routes give it."""

    def __init__(self, code, message, **params):
        super().__init__(message)
        self.code, self.params = code, params


CAD_RECORDS = ("cad-steady-heat-v4", "cad-transient-heat-v2", "cad-electric-v2", "cad-joule-v2",
               "cad-structural-v2", "cad-joule-v3", "cad-structural-v3", "cad-steady-heat-v3", "cad-transient-heat-v1",
               "cad-electric-v1", "cad-joule-v1", "cad-structural-v1", "cad-modes-v1", "cad-buckling-v1")
#: a frequency record's mode shapes (cad_document_v17.md section 7): one point vector ``mode_<n>`` per mode, from 1, in
#: the record's scale (largest displacement magnitude 1, dimensionless), and the frequencies as the field data
#: ``frequency_hz``
_CAD_MODE = "mode_"
_CAD_MODE_READING = ("mode_<n>: the shape of the n-th mode by rising frequency, scaled so that its largest displacement "
                     "magnitude is 1 and its largest component is positive; the size of the motion is not a result")
#: a buckling record's shapes (cad_document_v17.md section 17.7): one point vector ``buckling_<n>`` per factor, from 1, in
#: the record's scale, and the factors as the field data ``load_factor``; its prestress exports as a structural record's
_CAD_BUCKLING = "buckling_"
_CAD_BUCKLING_READING = ("buckling_<n>: the shape of the n-th buckling factor by rising factor, scaled so that its largest "
                         "displacement magnitude is 1 and its largest component is positive; the size of the shape is not "
                         "a result")
#: a record's field array -> (exported name, point or cell data); the names are physmat's quantities
_CAD_POINT = {"temperature_k": "temperature", "potential_v": "electric_potential", "displacement_m": "displacement"}
_CAD_CELL = {"current_density_a_m2": "current_density", "von_mises_pa": "von_mises_stress"}
#: the record's principal stresses (three per tetrahedron, largest first) become three scalar cell arrays
#: with the registry unit of ``stress``, as the 2D export writes ``stress_xx`` (cad_document_v12.md
#: section 10)
_CAD_PRINCIPAL = ("principal_stress_1", "principal_stress_2", "principal_stress_3")
_CAD_PRINCIPAL_ORDER = ("principal_stress_1 >= principal_stress_2 >= principal_stress_3: the eigenvalues of "
                        "the Cauchy stress, largest first")
#: the static integer cell data of a CAD export: each tetrahedron's index into the record's region_names
_CAD_REGIONS = "regions"
#: the point data of a record whose stress is read at the nodes (``field.nodal_stress``, cad_document_v16.md section 15.5), in
#: the registry unit of ``stress``
_CAD_NODAL = "von_mises_stress_nodal"
_CAD_NODAL_READING = ("von_mises_stress_nodal: the von Mises stress of the tensors of one body's elements averaged at each "
                      "vertex; at an edge's middle node the mean of its two ends")


def _unpacked(text, dtype, width=None):
    import base64
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def _cad_field(record):
    """``(field, nodes (N, 3) m, tetrahedra (T, 4), regions (T,))`` of a CAD run record, or ``ValueError``."""
    if not isinstance(record, dict) or record.get("result") not in CAD_RECORDS:
        found = record.get("result") if isinstance(record, dict) else type(record).__name__
        raise ValueError(f"expected a CAD run record ({', '.join(CAD_RECORDS)}), got {found!r}")
    field = record.get("field")
    if not isinstance(field, dict):
        raise ValueError(f"the {record['result']} record has no field to export")
    nodes = _unpacked(field["nodes_m"], "<f8", 3)
    tets = _unpacked(field["tetrahedra"], "<u4", 4).astype(np.int64)
    regions = _unpacked(field["regions"], "<u4").astype(np.int64)
    return field, nodes, tets, regions


#: a ten-node tetrahedron's edges in galerkin's order, which is VTK's (VTK_QUADRATIC_TETRA, meshio "tetra10")
_TET10_EDGES = np.array([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)])


def _cad_cells(field, nodes, tets):
    """``(points, cells)`` of a CAD field for meshio: the linear tetrahedra on ``nodes``, or, for a record at
    element_order 2 (``field.quadratic_edges``, cad_document_v16.md section 15.5), the vertices then the
    midpoint of each edge (on curved edges its own middle node, ``field.edge_nodes_m``, section 17.4) and ten-node tetrahedra ("tetra10", VTK type 24) whose edge nodes are found by their
    vertex pairs, so that the node arrays of every node apply."""
    if "quadratic_edges" not in field:
        return nodes, [("tetra", tets)]
    edges = _unpacked(field["quadratic_edges"], "<u4", 2).astype(np.int64)
    keys = edges[:, 0] * len(nodes) + edges[:, 1]
    order = np.argsort(keys, kind="stable")
    pairs = np.sort(tets[:, _TET10_EDGES], axis=2)
    wanted = pairs[:, :, 0] * len(nodes) + pairs[:, :, 1]
    at = np.searchsorted(keys[order], wanted)
    if np.any(at >= len(keys)) or np.any(keys[order][np.minimum(at, len(keys) - 1)] != wanted):
        raise ValueError("the record's quadratic_edges do not hold every edge of its tetrahedra")
    a, b = nodes[edges[:, 0]], nodes[edges[:, 1]]
    middle = _unpacked(field["edge_nodes_m"], "<f8", 3) if "edge_nodes_m" in field else (a + b) / 2
    points = np.vstack([nodes, middle])
    return points, [("tetra10", np.column_stack([tets, len(nodes) + order[at]]))]


def _cad_split(field, regions, points, cells, point_data):
    """``(points, cells, point_data)`` with the point data ``_CAD_NODAL`` where the record reads its stress at the nodes
    (``field.nodal_stress``); any other record as given. The stress jumps between bonded bodies, so a node that several
    bodies share becomes a point of each: the first body in the record's order keeps the node's place, and the others'
    copies follow all nodes, by body and then by node."""
    if "nodal_stress" not in field:
        return points, cells, point_data
    (kind, conn), = cells
    count = len(points)
    keys, local = np.unique(regions[:, None] * count + conn, return_inverse=True)
    body, node = np.divmod(keys, count)
    place = node.copy()
    kept = np.zeros(len(keys), dtype=bool)
    kept[np.unique(node, return_index=True)[1]] = True                    # keys ascend by body: the first is the first body's
    place[~kept] = count + np.arange(np.count_nonzero(~kept))
    source = np.concatenate([np.arange(count), node[~kept]])
    stress = field["nodal_stress"]
    rows = _unpacked(stress["bodies"], "<u4").astype(np.int64) * count + _unpacked(stress["nodes"], "<u4")
    values = _unpacked(stress["von_mises_pa"], "<f8")

    def at(body, node):
        found = np.minimum(np.searchsorted(rows, body * count + node), len(rows) - 1)
        if np.any(rows[found] != body * count + node):
            raise ValueError("the record's nodal_stress does not hold every vertex of its bodies")
        return values[found]

    ends = _unpacked(field["quadratic_edges"], "<u4", 2).astype(np.int64)
    corners = count - len(ends)
    middle = node >= corners
    shown = np.full(len(source), np.nan)
    shown[place[~middle]] = at(body[~middle], node[~middle])
    a, b = ends[node[middle] - corners].T
    shown[place[middle]] = (at(body[middle], a) + at(body[middle], b)) / 2
    data = {name: value[source] for name, value in point_data.items()}
    return points[source], [(kind, place[local].reshape(conn.shape))], {**data, _CAD_NODAL: shown}


def _cad_arrays(field, count, frame=None):
    """Point and cell data of a CAD field; ``frame`` picks one saved time of an array kept at every saved time
    (a transient temperature, and in a coupled record, cad_coupled_studies.md, the displacement and stresses
    too), the last one when None."""
    def at(value):
        return value[-1 if frame is None else frame] if isinstance(value, list) else value

    point_data, cell_data = {}, {}
    for key, name in _CAD_POINT.items():
        if key not in field:
            continue
        width = 3 if key == "displacement_m" else None
        point_data[name] = _unpacked(at(field[key]), "<f8", width).copy()
    for key, name in _CAD_CELL.items():
        if key in field:
            cell_data[name] = [_unpacked(at(field[key]), "<f8", 3 if key == "current_density_a_m2" else None).copy()]
    if "principal_stress_pa" in field:
        principal = _unpacked(at(field["principal_stress_pa"]), "<f8", 3)
        for k, name in enumerate(_CAD_PRINCIPAL):
            cell_data[name] = [principal[:, k].copy()]
    for n, shape in enumerate(field.get("mode_shapes", ()), 1):
        point_data[f"{_CAD_MODE}{n}"] = _unpacked(shape, "<f8", 3).copy()
    for n, shape in enumerate(field.get("buckling_shapes", ()), 1):
        point_data[f"{_CAD_BUCKLING}{n}"] = _unpacked(shape, "<f8", 3).copy()
    return point_data, cell_data


def _cad_extra(record):
    """The field data of a CAD export beyond ``units`` and ``conventions``: a frequency record's ``frequency_hz``, the
    frequency of each ``mode_<n>`` in order, and a buckling record's ``load_factor``, the factor of each ``buckling_<n>``;
    None for any other record."""
    if record.get("result") == "cad-buckling-v1":
        return {"load_factor": [float(f["load_factor"]) for f in record["values"]["factors"]]}
    if record.get("result") != "cad-modes-v1":
        return None
    return {"frequency_hz": [float(mode["frequency_hz"]) for mode in record["values"]["modes"]]}


def _cad_metadata(names):
    """``units`` and ``conventions`` of a CAD export: the registry's, the principal stresses taking the
    unit of ``stress`` and an ``order`` convention."""
    modes = [n for n in names if n.startswith(_CAD_MODE)]
    buckling = [n for n in names if n.startswith(_CAD_BUCKLING)]
    registry = [n for n in names if n not in (_CAD_REGIONS, _CAD_NODAL) and n not in _CAD_PRINCIPAL and n not in modes
                and n not in buckling]
    principal = [n for n in names if n in _CAD_PRINCIPAL]
    units, conventions = _unit_metadata(registry + (["stress"] if principal else []))
    if modes:
        units.update({n: "1" for n in modes})
        conventions["reading"] = {**conventions.get("reading", {}), _CAD_MODE + "<n>": _CAD_MODE_READING}
    if buckling:
        units.update({n: "1" for n in buckling})
        conventions["reading"] = {**conventions.get("reading", {}), _CAD_BUCKLING + "<n>": _CAD_BUCKLING_READING}
    if _CAD_NODAL in names:
        units[_CAD_NODAL] = units["von_mises_stress"]
        conventions["reading"] = {_CAD_NODAL: _CAD_NODAL_READING, **conventions.get("reading", {})}
    if principal:
        stress = units.pop("stress")
        conventions["sign"].pop("stress", None)
        units.update({n: stress for n in principal})
        conventions["order"] = {"principal_stress": _CAD_PRINCIPAL_ORDER}
    return units, conventions


def export_cad_record(record, output, *, time_index=None):
    """Write the fields of a Studio CAD run record (``CAD_RECORDS``) to ``output``: the bytes the server's
    ``POST /api/model3d/cad/export/vtu`` answers (cad_document_v12.md section 10).

    Tetrahedra on the record's ``nodes_m`` (m) with the static integer cell data ``regions`` (each
    tetrahedron's index into the record's ``field.region_names``) and, as the record holds them, the
    point data ``temperature`` (K), ``electric_potential`` (V; NaN at nodes only an insulator holds, as
    the record has it) and ``displacement`` (m), and the cell data ``current_density`` (A/m^2),
    ``von_mises_stress`` (Pa) and ``principal_stress_1``, ``_2`` and ``_3`` (Pa, the principal stresses
    in decreasing order; their unit is the registry's ``stress`` and ``conventions`` states the order). A record whose
    stress is read at the nodes (``field.nodal_stress``) adds the point data ``von_mises_stress_nodal`` (Pa), and a node
    that several bonded bodies share is then one point of each (``_cad_split``). The names are physmat's quantities, and the FieldData block holds their
    ``units`` and ``conventions`` as ``export_fields`` writes them.

    ``time_index``: for a record with saved times (``field.saved_s``), an integer from 0 to their number
    minus 1 writes the one VTU of that time, and None writes one ZIP of ``fields_<k>.vtu`` (k from 0, no
    padding) and ``fields.pvd`` (timesteps the saved times in s); for a record without saved times, -1
    or None writes its VTU. Any other value raises ``Refused`` ``CAD_SCHEMA`` (``path`` ``/time_index``).
    ``output`` ends in ``.zip`` for the ZIP and ``.vtu`` otherwise. The nodes are those of the record's
    split mesh: a separated contact keeps two nodes at one point. Refuses to overwrite an existing file;
    needs meshio (``simcase[export]``). Returns the output path.
    """
    output = Path(output)
    field, nodes, tets, regions = _cad_field(record)
    saved = isinstance(field.get("temperature_k"), list)
    count = len(field["temperature_k"]) if saved else 0
    valid = range(count) if saved else (-1,)
    if time_index is not None and (isinstance(time_index, bool) or not isinstance(time_index, int)
                                   or time_index not in valid):
        raise Refused("CAD_SCHEMA", f"time_index: {'an integer from 0 to ' + str(count - 1) if saved else '-1'} "
                      f"for this record, got {time_index!r}", path="/time_index")
    series = saved and time_index is None
    suffix = ".zip" if series else ".vtu"
    if output.suffix.lower() != suffix:
        raise ValueError(f"output must end in {suffix}")
    if output.exists():
        raise FileExistsError(f"{output} already exists; choose a new file name")
    if series:
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            pvd = _cad_series(record, Path(tmp) / "series", "fields", width=0)
            names = [*sorted((p.name for p in pvd.parent.glob("fields_*.vtu")), key=lambda n: int(n[7:-4])),
                     pvd.name]
            data = _stable_zip([(n, (pvd.parent / n).read_bytes()) for n in names])
        with open(output, "xb") as stream:
            stream.write(data)
        return output
    frame = time_index if saved else None
    point_data, cell_data = _cad_arrays(field, len(tets), frame)
    cell_data[_CAD_REGIONS] = [regions]
    meshio = _meshio()
    points, cells, point_data = _cad_split(field, regions, *_cad_cells(field, nodes, tets), point_data)
    mesh = meshio.Mesh(points, cells, point_data=point_data, cell_data=cell_data)
    meshio.vtu.write(output, mesh, binary=True, compression="zlib")
    inject_field_data(output, *_cad_metadata([*point_data, *cell_data]), extra=_cad_extra(record))
    return output


def _stable_zip(entries):
    """A ZIP of ``(name, bytes)`` in order, deflated, with a fixed time, so the same entries give the same bytes."""
    import io
    import zipfile
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in entries:
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
    return buffer.getvalue()


def export_cad_time_series(record, output_dir, *, name="fields"):
    """Write every saved time of a transient CAD record (``field.saved_s``) for ParaView.

    ``<name>_<k>.vtu`` per saved time ``k`` (from 0, without padding) as ``export_cad_record`` writes it,
    and the collection ``<name>.pvd`` whose timestep is the saved time in seconds (``repr``, exact), into
    ``output_dir``, which must be new or empty: with ``name`` ``fields``, the files of the ZIP that
    ``export_cad_record`` writes without a ``time_index``, byte for byte. On failure, the files written so
    far are removed. Returns the ``.pvd`` path.
    """
    return _cad_series(record, output_dir, name, width=0)


def export_cad_xdmf(record, output):
    """Write the fields of a Studio CAD run record (``CAD_RECORDS``) to one XDMF file ``output`` (``.xdmf``).

    The arrays, names, units and conventions of ``export_cad_record``, as ``export_xdmf`` writes them: a
    record with saved times (``field.saved_s``) holds every saved time (``Time`` in s), any other record
    one step at ``Time`` 0. Needs meshio (``simcase[export]``); refuses to overwrite an existing file.
    Returns the output path.
    """
    output = _xdmf_target(output)
    _meshio()
    field, nodes, tets, regions = _cad_field(record)
    saved = isinstance(field.get("temperature_k"), list)
    if saved and "saved_s" not in field:
        raise ValueError(f"the {record['result']} record has saved temperatures but no saved_s times")
    times = [float(t) for t in field["saved_s"]] if saved else [0.0]
    frames = []
    for index, time in enumerate(times):
        point_data, cell_data = _cad_arrays(field, len(tets), index if saved else None)
        cell_data[_CAD_REGIONS] = [regions]
        frames.append((time, point_data, cell_data))
    points, cells = _cad_cells(field, nodes, tets)
    if "nodal_stress" in field:                      # a second-order record: one step
        (time, point_data, cell_data), = frames
        points, cells, point_data = _cad_split(field, regions, points, cells, point_data)
        frames = [(time, point_data, cell_data)]
    return _write_xdmf(output, points, cells, frames, _cad_metadata, extra=_cad_extra(record))


def _cad_series(record, output_dir, name, width=None):
    output_dir = _collection_target(output_dir, name)
    field, nodes, tets, regions = _cad_field(record)
    if not isinstance(field.get("temperature_k"), list) or "saved_s" not in field:
        raise ValueError(f"the {record['result']} record has no saved times; use export_cad_record")
    times = [float(t) for t in field["saved_s"]]

    def frames():
        for index, time in enumerate(times):
            point_data, cell_data = _cad_arrays(field, len(tets), index)
            cell_data[_CAD_REGIONS] = [regions]
            yield time, point_data, cell_data

    return _write_collection(output_dir, name, nodes, [("tetra", tets)], len(times), frames(), _cad_metadata, width)


def write_cad_msh(record, path):
    """Write the mesh of a Studio CAD run record as Gmsh MSH 4.1 ASCII with ``meshine.write_msh``.

    Nodes in metres; each body is a volume physical group named by its ID (``field.region_names``);
    each exposed face the record shows (``field.boundary_faces``) is a surface physical group named by
    its face reference. The split mesh is written as the record holds it, so a separated contact keeps
    two nodes at one point; the faces between bonded bodies are not written (the record keeps them in
    no field). A name ``write_msh`` cannot keep raises its ``ValueError`` and nothing is written.
    Refuses to overwrite an existing file. Returns the path.
    """
    from meshine import TetMesh, write_msh
    path = Path(path)
    if path.suffix.lower() != ".msh":
        raise ValueError("path must end in .msh")
    if path.exists():
        raise FileExistsError(f"{path} already exists; choose a new file name")
    field, nodes, tets, regions = _cad_field(record)
    faces = {tag: _unpacked(tri, "<u4", 3).astype(np.int64) for tag, tri in field["boundary_faces"].items()}
    mesh = TetMesh(nodes=nodes, tetrahedra=tets, regions=regions, region_names=list(field["region_names"]),
                   boundary_faces=faces)
    return write_msh(mesh, path)


# ---- VTU read (standard library and numpy) ----------------------------------------------------------------

#: VTK linear cell types read by ``read_vtu``: id -> (meshio name, nodes per cell)
_VTK_CELLS = {1: ("vertex", 1), 3: ("line", 2), 5: ("triangle", 3), 9: ("quad", 4), 10: ("tetra", 4),
              12: ("hexahedron", 8), 13: ("wedge", 6), 14: ("pyramid", 5)}
_VTK_REFUSED = {2: "VTK_POLY_VERTEX", 4: "VTK_POLY_LINE", 6: "VTK_TRIANGLE_STRIP", 7: "VTK_POLYGON", 8: "VTK_PIXEL",
                11: "VTK_VOXEL", 21: "VTK_QUADRATIC_EDGE", 22: "VTK_QUADRATIC_TRIANGLE", 23: "VTK_QUADRATIC_QUAD",
                24: "VTK_QUADRATIC_TETRA", 25: "VTK_QUADRATIC_HEXAHEDRON", 26: "VTK_QUADRATIC_WEDGE",
                27: "VTK_QUADRATIC_PYRAMID", 42: "VTK_POLYHEDRON", 68: "VTK_LAGRANGE_CURVE",
                69: "VTK_LAGRANGE_TRIANGLE", 71: "VTK_LAGRANGE_TETRAHEDRON"}
_VTK_TYPES = {"Int8": "i1", "UInt8": "u1", "Int16": "i2", "UInt16": "u2", "Int32": "i4", "UInt32": "u4",
              "Int64": "i8", "UInt64": "u8", "Float32": "f4", "Float64": "f8"}


class VtuData:
    """A VTU file's mesh and arrays as ``read_vtu`` gives them and ``write_vtu`` takes them.

    ``points`` (N, 3); ``cells`` a list of ``(type, (n, k) array)`` blocks of consecutive cells of one type
    (meshio's names: vertex, line, triangle, quad, tetra, hexahedron, wedge, pyramid), in file order;
    ``point_data`` {name: (N,) or (N, c)}; ``cell_data`` {name: [one array per block]}; ``field_data``
    {name: value}: the ``units`` and ``conventions`` blocks of our exports as their JSON values, any other
    FieldData array as an array. Arrays keep the numeric type stored in the file, in native byte order; names
    keep the file order."""

    __slots__ = ("points", "cells", "point_data", "cell_data", "field_data")

    def __init__(self, points, cells, point_data=None, cell_data=None, field_data=None):
        self.points, self.cells = points, list(cells)
        self.point_data, self.cell_data = dict(point_data or {}), dict(cell_data or {})
        self.field_data = dict(field_data or {})

    def __repr__(self):
        return (f"VtuData(points={len(self.points)}, cells={[(t, len(c)) for t, c in self.cells]}, "
                f"point_data={list(self.point_data)}, cell_data={list(self.cell_data)}, "
                f"field_data={list(self.field_data)})")


def _vtu_refuse(path, message):
    raise ValueError(f"read_vtu: {path}: {message}")


def read_vtu(path):
    """Read a VTK XML unstructured grid (``.vtu``) with the standard library and numpy: a ``VtuData``.

    One ``Piece``; ``ascii``, ``binary`` and ``appended`` (``raw`` or ``base64``) arrays; ``UInt32`` or
    ``UInt64`` headers; no compressor or ``vtkZLibDataCompressor``; ``LittleEndian`` or ``BigEndian``; the
    linear cell types of ``VtuData``. The ``units`` and ``conventions`` FieldData of our exports come back as
    JSON values. Refused by name (``ValueError``): another ``VTKFile`` type, several pieces, the LZ4 and
    LZMA compressors, polygon, polyhedron, quadratic and other cell types, damaged base64 or zlib data,
    sizes that disagree with ``NumberOfPoints``/``NumberOfCells``, offsets that do not end at the
    connectivity length and node numbers out of range. Needs no extra (``write_vtu`` needs meshio).
    """
    import base64
    import binascii
    import zlib
    path = Path(path)
    raw = path.read_bytes()
    appended = b""
    start = raw.find(b"<AppendedData")
    if start >= 0:
        close = raw.find(b">", start)
        marker = raw.find(b"_", close)
        end = raw.rfind(b"</AppendedData>")
        if close < 0 or marker < 0 or end < marker:
            _vtu_refuse(path, "the AppendedData section is damaged (no '_' marker or no closing tag)")
        appended = raw[marker + 1:end]
        raw = raw[:close + 1] + raw[end:]
        appended_encoding = None
    try:
        root = ET.fromstring(raw)
    except ET.ParseError as error:
        _vtu_refuse(path, f"not well-formed XML: {error}")
    if root.tag != "VTKFile":
        _vtu_refuse(path, f"the root element is {root.tag!r}, not VTKFile")
    if root.get("type") != "UnstructuredGrid":
        _vtu_refuse(path, f"VTKFile type {root.get('type')!r} is not read; only UnstructuredGrid (.vtu)")
    order = {"LittleEndian": "<", "BigEndian": ">"}.get(root.get("byte_order", "LittleEndian"))
    if order is None:
        _vtu_refuse(path, f"byte_order {root.get('byte_order')!r} is neither LittleEndian nor BigEndian")
    header_type = root.get("header_type", "UInt32")
    if header_type not in ("UInt32", "UInt64"):
        _vtu_refuse(path, f"header_type {header_type!r} is not UInt32 or UInt64")
    header = np.dtype(order + _VTK_TYPES[header_type])
    compressor = root.get("compressor")
    if compressor not in (None, "", "vtkZLibDataCompressor"):
        _vtu_refuse(path, f"compressor {compressor} is not supported; only vtkZLibDataCompressor or none")
    compressed = bool(compressor)
    if start >= 0:
        node = root.find("AppendedData")
        appended_encoding = node.get("encoding", "raw") if node is not None else "raw"
        if appended_encoding not in ("raw", "base64"):
            _vtu_refuse(path, f"AppendedData encoding {appended_encoding!r} is neither raw nor base64")
    grids = root.findall("UnstructuredGrid")
    pieces = [piece for grid in grids for piece in grid.findall("Piece")]
    if len(grids) != 1 or len(pieces) != 1:
        _vtu_refuse(path, f"{len(pieces)} pieces in {len(grids)} grids; only one UnstructuredGrid with one Piece "
                          f"is read")
    piece = pieces[0]

    def b64(text, what):
        try:
            return base64.b64decode(text, validate=True)
        except (binascii.Error, ValueError) as error:
            _vtu_refuse(path, f"{what}: damaged base64 data ({error})")

    def blocks(header_bytes, body, what):
        """Inflate the zlib blocks described by a compression header."""
        values = np.frombuffer(header_bytes, dtype=header).astype(np.int64)
        count, size, last = values[:3]
        sizes = values[3:3 + count]
        out, at = [], 0
        for k, length in enumerate(sizes.tolist()):
            chunk = body[at:at + length]
            if len(chunk) != length:
                _vtu_refuse(path, f"{what}: compressed block {k} is truncated")
            try:
                data = zlib.decompress(chunk)
            except zlib.error as error:
                _vtu_refuse(path, f"{what}: damaged zlib block {k} ({error})")
            expected = last if (k == count - 1 and last) else size
            if len(data) != expected:
                _vtu_refuse(path, f"{what}: zlib block {k} inflates to {len(data)} bytes, expected {expected}")
            out.append(data)
            at += length
        return b"".join(out)

    def array(element, expected_tuples=None):
        name = element.get("Name", "")
        what = f"DataArray {name!r}"
        kind = element.get("type")
        if kind not in _VTK_TYPES:
            _vtu_refuse(path, f"{what} has type {kind!r}; read types are {', '.join(_VTK_TYPES)}")
        dtype = np.dtype(order + _VTK_TYPES[kind])
        components = int(element.get("NumberOfComponents", "1"))
        form = element.get("format", "ascii")
        if form == "ascii":
            tokens = (element.text or "").split()
            try:
                values = np.array([float(t) if dtype.kind == "f" else int(t) for t in tokens], dtype=dtype.newbyteorder("="))
            except ValueError as error:
                _vtu_refuse(path, f"{what}: ascii value that is not a number ({error})")
        else:
            if form == "binary":
                text = "".join((element.text or "").split())
                if compressed:
                    first = b64(text[:((3 * header.itemsize + 2) // 3) * 4], what)
                    count = int(np.frombuffer(first[:header.itemsize], dtype=header)[0])
                    length = ((3 + count) * header.itemsize + 2) // 3 * 4
                    payload = blocks(b64(text[:length], what)[:(3 + count) * header.itemsize], b64(text[length:], what),
                                     what)
                else:
                    decoded = b64(text, what)
                    size = int(np.frombuffer(decoded[:header.itemsize], dtype=header)[0])
                    payload = decoded[header.itemsize:header.itemsize + size]
                    if len(payload) != size:
                        _vtu_refuse(path, f"{what}: the data holds {len(payload)} bytes, the header says {size}")
            elif form == "appended":
                if start < 0:
                    _vtu_refuse(path, f"{what} is appended but the file has no AppendedData")
                offset = int(element.get("offset", "0"))
                if appended_encoding == "raw":
                    body = appended[offset:]
                    if compressed:
                        count = int(np.frombuffer(body[:header.itemsize], dtype=header)[0])
                        size = (3 + count) * header.itemsize
                        payload = blocks(body[:size], body[size:], what)
                    else:
                        size = int(np.frombuffer(body[:header.itemsize], dtype=header)[0])
                        payload = body[header.itemsize:header.itemsize + size]
                        if len(payload) != size:
                            _vtu_refuse(path, f"{what}: appended data ends after {len(payload)} of {size} bytes")
                else:
                    text = b"".join(appended[offset:].split()).decode("ascii", "replace")
                    if compressed:
                        first = b64(text[:((3 * header.itemsize + 2) // 3) * 4], what)
                        count = int(np.frombuffer(first[:header.itemsize], dtype=header)[0])
                        length = ((3 + count) * header.itemsize + 2) // 3 * 4
                        head = b64(text[:length], what)[:(3 + count) * header.itemsize]
                        sizes = np.frombuffer(head, dtype=header).astype(np.int64)[3:]
                        data_length = (int(sizes.sum()) + 2) // 3 * 4
                        payload = blocks(head, b64(text[length:length + data_length], what), what)
                    else:
                        first = b64(text[:((header.itemsize + 2) // 3) * 4], what)
                        size = int(np.frombuffer(first[:header.itemsize], dtype=header)[0])
                        length = (header.itemsize + size + 2) // 3 * 4
                        decoded = b64(text[:length], what)
                        payload = decoded[header.itemsize:header.itemsize + size]
            else:
                _vtu_refuse(path, f"{what} has format {form!r}; read formats are ascii, binary and appended")
            if len(payload) % dtype.itemsize:
                _vtu_refuse(path, f"{what}: {len(payload)} bytes is not a whole number of {kind} values")
            values = np.frombuffer(payload, dtype=dtype).astype(dtype.newbyteorder("="))
        if len(values) % components:
            _vtu_refuse(path, f"{what}: {len(values)} values is not a whole number of {components}-component tuples")
        tuples = len(values) // components
        if expected_tuples is not None and tuples != expected_tuples:
            _vtu_refuse(path, f"{what} holds {tuples} tuples, expected {expected_tuples}")
        return name, (values if components == 1 else values.reshape(tuples, components))

    try:
        n_points, n_cells = int(piece.get("NumberOfPoints")), int(piece.get("NumberOfCells"))
    except (TypeError, ValueError):
        _vtu_refuse(path, "the Piece has no valid NumberOfPoints and NumberOfCells")
    point_arrays = piece.findall("Points/DataArray")
    if len(point_arrays) != 1:
        _vtu_refuse(path, f"expected one Points DataArray, found {len(point_arrays)}")
    _, points = array(point_arrays[0], n_points)
    if points.ndim != 2 or points.shape[1] != 3:
        _vtu_refuse(path, f"Points must have 3 components, got shape {points.shape}")
    cell_arrays = {a.get("Name"): a for a in piece.findall("Cells/DataArray")}
    if "faces" in cell_arrays or "faceoffsets" in cell_arrays:
        _vtu_refuse(path, "polyhedron cells (faces, faceoffsets) are not read")
    for key in ("connectivity", "offsets", "types"):
        if key not in cell_arrays:
            _vtu_refuse(path, f"the Cells have no {key} array")
    connectivity = array(cell_arrays["connectivity"])[1]
    offsets = array(cell_arrays["offsets"], n_cells)[1].astype(np.int64)
    types = array(cell_arrays["types"], n_cells)[1].astype(np.int64)
    for code in np.unique(types).tolist():
        if code not in _VTK_CELLS:
            _vtu_refuse(path, f"cell type {_VTK_REFUSED.get(code, f'VTK cell type {code}')} ({code}) is not read; "
                              f"read types are the linear {', '.join(n for n, _ in _VTK_CELLS.values())}")
    sizes = np.array([_VTK_CELLS[t][1] for t in types.tolist()], dtype=np.int64)
    if n_cells and (not np.array_equal(offsets, np.cumsum(sizes)) or offsets[-1] != len(connectivity)):
        _vtu_refuse(path, f"offsets do not match the cell types or do not end at the connectivity length "
                          f"{len(connectivity)}")
    if len(connectivity) and (connectivity.min() < 0 or connectivity.max() >= n_points):
        _vtu_refuse(path, f"a cell uses a node number outside 0..{n_points - 1}")
    cells, bounds = [], []
    begin = 0
    for k in range(1, n_cells + 1):
        if k == n_cells or types[k] != types[begin]:
            name, width = _VTK_CELLS[int(types[begin])]
            first = 0 if begin == 0 else offsets[begin - 1]
            cells.append((name, connectivity[first:offsets[k - 1]].reshape(-1, width)))
            bounds.append((begin, k))
            begin = k
    point_data = dict(array(a, n_points) for a in piece.findall("PointData/DataArray"))
    cell_data = {}
    for element in piece.findall("CellData/DataArray"):
        name, values = array(element, n_cells)
        cell_data[name] = [values[a:b] for a, b in bounds]
    field_data = {}
    for element in root.iter("FieldData"):
        for item in element.findall("DataArray"):
            name, values = array(item)
            if name in ("units", "conventions") and item.get("type") == "UInt8":
                try:
                    values = json.loads(bytes(values.astype(np.uint8)).decode("utf-8"))
                except (UnicodeDecodeError, ValueError) as error:
                    _vtu_refuse(path, f"FieldData {name!r} is not UTF-8 JSON ({error})")
            field_data[name] = values
    return VtuData(points, cells, point_data, cell_data, field_data)


def write_vtu(data, path):
    """Write a ``VtuData`` to the VTU file ``path`` as ``export_fields`` writes: meshio (binary, zlib), then
    the ``units`` and ``conventions`` FieldData block when ``field_data`` holds both. ``write_vtu(
    read_vtu(a), b)`` gives ``a``'s bytes for a file ``export_fields`` wrote. Other FieldData is refused.
    Needs meshio (``simcase[export]``); refuses to overwrite a file. Returns the path."""
    path = Path(path)
    if path.suffix.lower() != ".vtu":
        raise ValueError("path must end in .vtu")
    if path.exists():
        raise FileExistsError(f"{path} already exists; choose a new file name")
    keys = set(data.field_data)
    if keys and keys != {"units", "conventions"}:
        raise ValueError(f"write_vtu writes only the units and conventions FieldData; got {sorted(keys)}")
    meshio = _meshio()
    # meshio holds wedges in its own node order and turns them back into VTK's when it writes
    cells = [(kind, block[:, [0, 2, 1, 3, 5, 4]] if kind == "wedge" else block) for kind, block in data.cells]
    mesh = meshio.Mesh(data.points, cells, point_data=data.point_data, cell_data=data.cell_data)
    meshio.vtu.write(path, mesh, binary=True, compression="zlib")
    if keys:
        inject_field_data(path, data.field_data["units"], data.field_data["conventions"])
    return path
