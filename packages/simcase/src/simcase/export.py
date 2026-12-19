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
  ``E_im_<port>`` per driven port (V/m at centroids, exp(-i omega t)); the FieldData block holds
  ``units`` and ``conventions`` (time convention, element order, port order)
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
Abaqus and Nastran meshes are in ``simcase.mesh_formats``.
"""

import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

__all__ = ["export_fields", "export_time_series", "export_sweep", "export_xdmf", "export_cad_xdmf",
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
                     _JOULE_TEMPERATURE_REGIONS, _DRIVEN)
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
_STRUCTURAL = ("triangle_regions",)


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
    return points, cells, {}, cell_data


def _driven(data):
    """em-driven3d-centroid-v1: tetrahedra on the saved nodes with, per driven port p in the saved port order,
    cell data ``E_re_<p>`` and ``E_im_<p>`` (the complex centroid field of unit TE10 incidence at p, V/m)."""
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
    return points, [("tetra", tetrahedra)], {}, cell_data


def _driven_metadata(data, names):
    from .results_common import TIME_CONVENTION
    units = {name: "V/m" for name in names}
    conventions = {"time_convention": TIME_CONVENTION, "element_order": int(data["element_order"]),
                   "ports": [str(p) for p in data["ports"]], "electric_field_location": "tetrahedron_centroid",
                   "driven": "E_re_<p>, E_im_<p>: the field for unit TE10 incidence at port p, other ports matched"}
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
    return layout


# -- unit metadata in VTU -------------------------------------------------------------------------

def _uint8_array(name: str, value) -> str:
    data = json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False).encode("utf-8")
    numbers = " ".join(str(b) for b in data)
    return (f'<DataArray type="UInt8" Name="{name}" NumberOfTuples="{len(data)}" format="ascii">\n'
            f"{numbers}\n</DataArray>\n")


def inject_field_data(path, units: dict, conventions: dict) -> None:
    """Insert the unit metadata into a VTU file meshio wrote.

    Adds ``<FieldData>`` as the first child of ``<UnstructuredGrid>`` with two ``UInt8`` arrays
    in ASCII: ``units``, the UTF-8 bytes of a JSON map of every exported array to its canonical
    unit, and ``conventions``, the UTF-8 bytes of a JSON object (the time convention of complex
    arrays and the sign sentences of signed quantities). ``UInt8``, not ``String``: meshio 5.3
    cannot read a ``String`` array back, and it drops field data when it writes VTU itself.
    Every other byte of the file stays as written."""
    path = Path(path)
    data = path.read_bytes()
    tag = b"<UnstructuredGrid>"
    at = data.find(tag)
    if at < 0 or data.count(tag) != 1 or b"<FieldData" in data:
        raise ValueError(f"{path}: expected one VTU UnstructuredGrid without FieldData")
    block = ("\n<FieldData>\n" + _uint8_array("units", units) + _uint8_array("conventions", conventions)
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
    if layout == _MODES_SUBSPACE:
        _refuse_subspace()
    raise ValueError(f"unsupported field layout {layout!r}; supported: {SUPPORTED_LAYOUTS}")


def _metadata(data, layout):
    """The function of the exported array names giving the ``units`` and ``conventions`` of a layout."""
    if layout in (*_HEAT_03, *_ELECTRIC_LAYOUTS, *_MECHANICS_LAYOUTS):
        return lambda names: _unit_metadata([name for name in names if name not in _STRUCTURAL])
    if layout in (_MODES, _CAVITY, _CAVITY_COMPLEX):
        return _modes_metadata
    if layout == _DRIVEN:
        return lambda names: _driven_metadata(data, list(names))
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
    """Write every stored time of a transient heat result for ParaView.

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
    if layout not in _TRANSIENT_LAYOUTS:
        raise ValueError(f"time series export needs layout in {_TRANSIENT_LAYOUTS!r}, got {layout!r}")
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


def _write_xdmf(output, points, cells, frames, metadata=None):
    """Write one XDMF 3 file: a Temporal collection of ``frames`` (``(time, point_data, cell_data)``) over
    one mesh grid, every array inline as XML (``meshio.xdmf.TimeSeriesWriter``, format ``XML``: float64
    with 17 significant digits, exact), and the ``units`` and ``conventions`` of the union of the frames'
    array names as two ``Information`` elements of the ``Domain`` (JSON in ``Value``). The file is built in
    a temporary directory and created with exclusive creation, so an existing file is never replaced and
    nothing is left behind on failure. Returns the path."""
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
        for position, (key, value) in enumerate(zip(("units", "conventions"), metadata(names))):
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
    inline as XML (no HDF5 file and no h5py): a transient heat layout holds every stored time (``Time``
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
               "cad-structural-v2", "cad-steady-heat-v3", "cad-transient-heat-v1", "cad-electric-v1", "cad-joule-v1",
               "cad-structural-v1")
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


def _cad_arrays(field, count, frame=None):
    """Point and cell data of a CAD field; ``frame`` picks one saved time of a transient temperature."""
    point_data, cell_data = {}, {}
    for key, name in _CAD_POINT.items():
        if key not in field:
            continue
        value = field[key]
        if isinstance(value, list):
            value = value[-1 if frame is None else frame]
        width = 3 if key == "displacement_m" else None
        point_data[name] = _unpacked(value, "<f8", width).copy()
    for key, name in _CAD_CELL.items():
        if key in field:
            cell_data[name] = [_unpacked(field[key], "<f8", 3 if key == "current_density_a_m2" else None).copy()]
    if "principal_stress_pa" in field:
        principal = _unpacked(field["principal_stress_pa"], "<f8", 3)
        for k, name in enumerate(_CAD_PRINCIPAL):
            cell_data[name] = [principal[:, k].copy()]
    return point_data, cell_data


def _cad_metadata(names):
    """``units`` and ``conventions`` of a CAD export: the registry's, the principal stresses taking the
    unit of ``stress`` and an ``order`` convention."""
    registry = [n for n in names if n != _CAD_REGIONS and n not in _CAD_PRINCIPAL]
    principal = [n for n in names if n in _CAD_PRINCIPAL]
    units, conventions = _unit_metadata(registry + (["stress"] if principal else []))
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
    in decreasing order; their unit is the registry's ``stress`` and ``conventions`` states the order). The names are physmat's quantities, and the FieldData block holds their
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
    mesh = meshio.Mesh(nodes, [("tetra", tets)], point_data=point_data, cell_data=cell_data)
    meshio.vtu.write(output, mesh, binary=True, compression="zlib")
    inject_field_data(output, *_cad_metadata([*point_data, *cell_data]))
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
    return _write_xdmf(output, nodes, [("tetra", tets)], frames, _cad_metadata)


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
