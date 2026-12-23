# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Per-tetrahedron stiffness and expansion tables of the anisotropic path of the 3D elastic solves.

Component order and engineering shear as in ``anisotropic_material``. The isotropic solves never come here."""
from collections.abc import Mapping

import numpy as np

from ._public import refuse_text
from ._tetra_materials import refuse_live_3d
from .anisotropic_material import COMPONENTS, FIRST_INDEX, SECOND_INDEX, checked_tensors
from .core.checks import finite_scalar, real_array

_IDENTITY6 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
_ORDER = ", ".join(COMPONENTS)


def require_one_material(youngs_modulus, poisson_ratio, elasticity_tensor):
    """Refuse a material given twice, by halves or not at all."""
    isotropic = [name for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio))
                 if value is not None]
    if elasticity_tensor is not None:
        if isotropic:
            raise ValueError(f"give either elasticity_tensor or youngs_modulus and poisson_ratio, not both: "
                             f"elasticity_tensor came with {' and '.join(isotropic)}")
    elif len(isotropic) < 2:
        missing = [name for name in ("youngs_modulus", "poisson_ratio") if name not in isotropic]
        raise ValueError(f"the solid needs a material: {' and '.join(missing)} missing, and no elasticity_tensor")


def _region_entries(mesh, value, label):
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
    names = list(mesh.region_names)
    unknown, missing = [k for k in value if k not in names], [n for n in names if n not in value]
    if unknown or missing:
        raise ValueError(f"{label} regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    return names


def _readonly(values):
    values.flags.writeable = False
    return values


def tensor_table(mesh, value):
    """(T, 6, 6) from one stiffness, {region name: stiffness} or (T, 6, 6) in tetrahedron order."""
    label = "elasticity_tensor"
    refuse_text(label, value)
    refuse_live_3d(value, label)
    if isinstance(value, Mapping):
        names = _region_entries(mesh, value, label)
        tables = []
        for name in names:
            tensor = real_array(value[name], f"{label}[{name!r}]")
            if tensor.shape != (6, 6):
                raise ValueError(f"{label}[{name!r}] must have shape (6, 6) (components {_ORDER}), got {tensor.shape}")
            tables.append(tensor)
        return _readonly(mesh.by_region(checked_tensors(tables, lambda i: f"{label}[{names[i]!r}]")))
    tensor = real_array(value, label)
    if tensor.shape == (6, 6):
        one = checked_tensors(tensor[None], lambda i: label)
        return np.broadcast_to(one, (mesh.num_tets, 6, 6))
    if tensor.shape != (mesh.num_tets, 6, 6):
        raise ValueError(f"{label} must have shape (6, 6) (components {_ORDER}), be a mapping of region names to "
                         f"such tensors, or have shape ({mesh.num_tets}, 6, 6), got {tensor.shape}")
    return _readonly(checked_tensors(tensor, lambda i: f"{label} of tetrahedron {i}"))


def is_directional(value):
    """Whether an expansion input has components (an array, or a mapping that holds one)."""
    return any(np.ndim(v) for v in (value.values() if isinstance(value, Mapping) else (value,)))


def expansion_table(mesh, value):
    """(T, 6) in 1/K from a scalar (isotropic), six components, a mapping of regions to one or the other, or (T, 6)."""
    label = "linear_expansion_coefficient"
    refuse_live_3d(value, label)
    if isinstance(value, Mapping):
        names = _region_entries(mesh, value, label)
        directional = [np.ndim(value[name]) > 0 for name in names]
        if any(directional) and not all(directional):
            raise ValueError(f"{label} mixes scalars and six components over the regions: give every region the same "
                             "form (an isotropic alpha is (alpha, alpha, alpha, 0, 0, 0))")
        if not any(directional):
            table = np.array([finite_scalar(value[n], f"{label}[{n!r}]") for n in names])[:, None] * _IDENTITY6
        else:
            table = []
            for name in names:
                entry = real_array(value[name], f"{label}[{name!r}]")
                if entry.shape != (6,):
                    raise ValueError(f"{label}[{name!r}] must have shape (6,) (components {_ORDER}, engineering "
                                     f"shear), got {entry.shape}")
                table.append(entry)
        return _readonly(mesh.by_region(np.asarray(table)))
    if np.ndim(value) == 0:
        return _readonly(np.tile(finite_scalar(value, label) * _IDENTITY6, (mesh.num_tets, 1)))
    alpha = real_array(value, label)
    if alpha.shape == (6,):
        return _readonly(np.tile(alpha, (mesh.num_tets, 1)))
    if alpha.shape != (mesh.num_tets, 6):
        raise ValueError(f"{label} must be a scalar, have shape (6,) (components {_ORDER}, engineering shear), be a "
                         f"mapping of region names to one of these, or have shape ({mesh.num_tets}, 6), "
                         f"got {alpha.shape}")
    return _readonly(np.array(alpha))


def given_strain(mesh, value):
    """(T, 6) thermal strain from (T,) isotropic or (T, 6) values."""
    strain = real_array(value, "thermal_strain")
    if strain.shape == (mesh.num_tets,):
        strain = strain[:, None] * _IDENTITY6
    elif strain.shape != (mesh.num_tets, 6):
        raise ValueError(f"thermal_strain must be finite with shape ({mesh.num_tets},) or ({mesh.num_tets}, 6) "
                         f"(components {_ORDER}, engineering shear), got {strain.shape}")
    return _readonly(np.array(strain))


def strain_matrix(gradients):
    """(..., 6, n, 3): engineering strain components of the displacement basis for (..., n, 3) gradients."""
    b = np.zeros(gradients.shape[:-2] + (6,) + gradients.shape[-2:])
    for component, (i, j) in enumerate(zip(FIRST_INDEX, SECOND_INDEX)):
        b[..., component, :, i] = gradients[..., j]
        b[..., component, :, j] = gradients[..., i]
    return b


def element_blocks(tensor, gradients):
    """(..., n, n, 3, 3) B^T C B for (..., 6, 6) tensors and (..., n, 3) gradients."""
    b = strain_matrix(gradients)
    n = gradients.shape[-2]
    flat = b.reshape(b.shape[:-2] + (3 * n,))
    blocks = flat.swapaxes(-1, -2) @ (tensor @ flat)
    return blocks.reshape(blocks.shape[:-2] + (n, 3, n, 3)).swapaxes(-3, -2)


def components(strain):
    """(..., 6) engineering components of symmetric (..., 3, 3) strain tensors."""
    return strain[..., FIRST_INDEX, SECOND_INDEX] * np.array([1, 1, 1, 2, 2, 2])


def stress_tensor(tensor, elastic):
    """(..., 3, 3) stress of (..., 6) engineering elastic strains."""
    six = (tensor @ elastic[..., None])[..., 0]
    out = np.empty(six.shape[:-1] + (3, 3))
    out[..., FIRST_INDEX, SECOND_INDEX] = six
    out[..., SECOND_INDEX, FIRST_INDEX] = six
    return out
