# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Successive-mesh changes in signed 3D section loads."""
import itertools
from collections.abc import Mapping
from dataclasses import dataclass
from math import dist, isclose, isfinite
from types import MappingProxyType

import numpy as np

from ._public import refuse_text
from .core.checks import optional_nonnegative_scalar, real_array
from .elasticity3d import Elasticity3DResult, SectionResultant3D
from .structural_transient3d import StructuralTransient3DResult
from .transient_thermoelasticity3d import ThermoelasticityHistory3DResult

__all__ = ["SectionLoadTrend3D", "SectionMeshConvergence3D", "check_section_mesh_convergence_3d"]


@dataclass(frozen=True)
class SectionLoadTrend3D:
    """Signed values on each mesh and changes between adjacent meshes, in the stated unit."""

    unit: str
    values: tuple[float, ...]
    absolute_changes: tuple[float, ...]
    relative_changes: tuple[float | None, ...]
    within_tolerance: tuple[bool, ...] | None

    @property
    def last_two_within_tolerance(self):
        """Agreement on the last two mesh pairs. None until a tolerance and three meshes are available."""
        if self.within_tolerance is None or len(self.within_tolerance) < 2:
            return None
        return all(self.within_tolerance[-2:])


@dataclass(frozen=True)
class SectionMeshConvergence3D:
    """Cut geometry and component trends, ordered from coarse to fine."""

    element_counts: tuple[int, ...]
    sections: tuple[SectionResultant3D, ...]
    loads: Mapping[str, SectionLoadTrend3D]
    time: float | None  # selected physical time in seconds for stored histories

    @property
    def area_changes(self) -> tuple[float, ...]:
        """Absolute cut area changes (m²) between adjacent meshes."""
        return tuple(abs(fine.area - coarse.area) for coarse, fine in zip(self.sections, self.sections[1:]))

    @property
    def centroid_shifts(self) -> tuple[float, ...]:
        """Distances (m) between cut centroids on adjacent meshes."""
        return tuple(dist(coarse.centroid, fine.centroid) for coarse, fine in zip(self.sections, self.sections[1:]))


def _trend(values, unit, atol, rtol):
    values = tuple(map(float, values))
    changes = tuple(abs(fine - coarse) for coarse, fine in itertools.pairwise(values))
    if not all(map(isfinite, changes)):
        raise ValueError("section load change exceeds floating-point range")
    relative = tuple(change / abs(fine) if fine else None for change, fine in zip(changes, values[1:]))
    passed = None
    if atol is not None or rtol is not None:
        passed = tuple(change <= (atol or 0.) + (rtol or 0.) * abs(fine)
                       for change, fine in zip(changes, values[1:]))
    return SectionLoadTrend3D(unit, values, changes, relative, passed)


def _cut(result, sample_index, plane):
    time = None
    family = type(result)
    if isinstance(result, (StructuralTransient3DResult, ThermoelasticityHistory3DResult)):
        if sample_index is None:
            raise ValueError("sample_index is required for stored histories")
        try:
            row = result.sample_indices.index(sample_index)
        except ValueError:
            raise ValueError("sample_index must be stored on every mesh") from None
        time = float(result.time[row])
        if isinstance(result, StructuralTransient3DResult):
            cut = result.section_resultant(sample_index=sample_index, **plane)
            return cut, result.stress.shape[1], (family, 1), time
        result = result.steps[row]
    elif sample_index is not None:
        raise ValueError("sample_index applies to stored histories only")
    if not isinstance(result, Elasticity3DResult):
        raise ValueError("results must contain solved static solids or stored solid histories")
    cut = result.section_resultant(**plane)
    return cut, result.stress.shape[0], (family, result.displacement_order), time


def check_section_mesh_convergence_3d(results, *, position, outward_normal, moment_origin=None, regions=None,
                                     sample_index=None, relative_tolerance=None, force_tolerance=None,
                                     moment_tolerance=None):
    """Compare signed Cartesian and resolved section loads on successively finer solved meshes.

    The plane, moment origin and region selection apply to every solve. Use at least two
    meshes of the same element order and model, in increasing tetrahedron count. Full
    thermal or structural histories use one stored input index at the same physical time.
    Each tolerance checks |fine - coarse| <= absolute + relative * |fine| separately
    for each scalar component. Absolute tolerances are in N and N m, respectively.
    Inspect area_changes (m²) and centroid_shifts (m) for changes to the physical cut.
    Agreement measures changes between samples. Shared discretization errors can persist. Equilibrium fixes many section loads:
    their agreement says nothing about stresses or displacements.
    """
    for name, value in (("position", position), ("outward_normal", outward_normal), ("moment_origin", moment_origin),
                        ("relative_tolerance", relative_tolerance), ("force_tolerance", force_tolerance),
                        ("moment_tolerance", moment_tolerance)):
        refuse_text(name, value)
    if sample_index is not None and (isinstance(sample_index, (bool, np.bool_))
                                     or not isinstance(sample_index, (int, np.integer)) or sample_index < 0):
        raise ValueError("sample_index must be a nonnegative integer")
    if relative_tolerance is not None:
        relative_tolerance = optional_nonnegative_scalar(relative_tolerance, "relative_tolerance")
        if not 0. < relative_tolerance <= 1.:
            raise ValueError("relative_tolerance must lie in (0, 1]")
    if force_tolerance is not None:
        force_tolerance = optional_nonnegative_scalar(force_tolerance, "force_tolerance")
    if moment_tolerance is not None:
        moment_tolerance = optional_nonnegative_scalar(moment_tolerance, "moment_tolerance")
    if regions is not None and not isinstance(regions, str):
        try:
            regions = tuple(regions)
        except TypeError as exc:
            raise ValueError("regions must contain material names") from exc
    plane = {"position": real_array(position, "position"), "outward_normal": real_array(outward_normal, "outward_normal"),
                 "moment_origin": None if moment_origin is None else real_array(moment_origin, "moment_origin"),
                 "regions": regions}
    counts, sections = [], []
    first_family = first_time = None
    try:
        meshes = iter(results)
    except TypeError as exc:
        raise ValueError("results must be an iterable of at least two solved solids or stored solid histories") from exc
    for level, result in enumerate(meshes, start=1):
        try:
            cut, count, family, time = _cut(result, sample_index, plane)
        except ValueError as exc:
            raise ValueError(f"mesh {level}: {exc}") from exc
        if counts:
            if count <= counts[-1]:
                raise ValueError("supply meshes in strictly increasing tetrahedron count")
            if family != first_family:
                raise ValueError("all meshes must use the same solid analysis and displacement order")
            if time is not None and not isclose(time, first_time, rel_tol=8. * np.finfo(float).eps, abs_tol=0.):
                raise ValueError("selected samples must have the same physical time on all meshes")
        else:
            first_family, first_time = family, time
        counts.append(count)
        sections.append(cut)
    if len(sections) < 2:
        raise ValueError("at least two mesh results are required")

    loads = {}
    for names, unit, atol in ((("force", "normal_force", "tangential_force"), "N", force_tolerance),
                              (("moment", "bending_moment", "torsional_moment"), "N m", moment_tolerance)):
        for name in names:
            values = [getattr(section, name) for section in sections]
            if np.ndim(values[0]) == 0:
                loads[name] = _trend(values, unit, atol, relative_tolerance)
            else:
                for axis, components in zip("xyz", zip(*values)):
                    loads[name + "_" + axis] = _trend(components, unit, atol, relative_tolerance)
    return SectionMeshConvergence3D(tuple(counts), tuple(sections), MappingProxyType(loads), first_time)
