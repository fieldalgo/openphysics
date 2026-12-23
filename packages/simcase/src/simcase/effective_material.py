# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The result of a 3D homogenization document as a material of another document.

``homogenized_material(result)`` takes a run result or a saved results folder of ``mechanics.homogenization3d`` or
``thermal.homogenization3d`` and gives the ``materials`` entry that stands for the cell: an ``orthotropic`` record (E1,
E2, E3; nu12, nu13, nu23; G12, G13, G23, along the cell's x, y, z) or a scalar ``thermal_conductivity``. The entry holds
the numbers themselves; no document names a results folder. ``simcase material`` is its command line.

A record cannot hold every stiffness. C0 is the cell's stiffness C without the twelve entries that couple normal and
shear, or two shear, components; the nine constants are exactly C0's. ``deviation`` is the largest |eigenvalue of
C0^-1 C - 1|: no strain has a strain energy in C that differs from the record's by more than that share of the record's.
Above ``DEVIATION_LIMIT`` the cell is refused, and the refusal says whether turned axes would do. For a conductivity the
same measure compares with a third of the trace.
"""
from __future__ import annotations

import itertools
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .homogenization import ELASTIC_3D, HEAT_3D, ORDER

#: the largest deviation a record may have
DEVIATION_LIMIT = 0.01
#: a tensor less symmetric than this comes from an inaccurate solve
ASYMMETRY_LIMIT = 1e-4
#: eigenvalues closer than this share of the largest leave the axes undetermined
AXES_GAP = 1e-2
#: the shears of a record in its order, as places in the tensor's order (xx, yy, zz, yz, xz, xy)
SHEARS = (5, 4, 3)
_FIRST, _SECOND = (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)


class HomogenizedMaterialError(ValueError):
    """A result that gives no material of a 3D document, or one that cannot be read."""


@dataclass(frozen=True)
class HomogenizedMaterial:
    """``material``: the entry for a document's ``materials``. ``physics_type``: the homogenization's.
    ``deviation``: how far the cell is from what the entry can hold (0: exactly)."""
    material: dict
    physics_type: str
    deviation: float


# ----------------------------------------------------------------------------- the tensor and what a record holds

def record_part(stiffness) -> np.ndarray:
    """C0: the (6, 6) stiffness without the entries an orthotropic record cannot hold."""
    kept = np.diag(np.diag(stiffness))
    kept[:3, :3] = stiffness[:3, :3]
    return kept


def deviation(tensor, held) -> float:
    """The largest relative difference of x . tensor . x from x . held . x over every x."""
    inverse = np.linalg.inv(np.linalg.cholesky(held))
    difference = inverse @ (tensor - held) @ inverse.T
    return float(np.abs(np.linalg.eigvalsh((difference + difference.T) / 2)).max())


def orthotropic_constants(stiffness) -> dict:
    """{key: three floats} of the record whose stiffness is ``record_part(stiffness)``."""
    compliance = np.linalg.inv(stiffness[:3, :3])
    young = 1 / np.diag(compliance)
    return {"youngs_modulus": [float(v) for v in young],
            "poisson_ratio": [float(-compliance[j, i] * young[i]) for i, j in ((0, 1), (0, 2), (1, 2))],
            "shear_modulus": [float(stiffness[i, i]) for i in SHEARS]}


def turned_axes(stiffness):
    """``(axes, deviation, determined)``: the perpendicular directions (columns) that the two contractions C_ijkk and
    C_ikjk have in common, nearest to x, y, z; the deviation along them; and whether they are the only ones. An
    orthotropic stiffness whose axes are determined has them here."""
    from galerkin.anisotropic_material import rotate_elasticity_tensor
    full = np.zeros((3, 3, 3, 3))
    for m, (i, j) in enumerate(zip(_FIRST, _SECOND)):
        for n, (k, l) in enumerate(zip(_FIRST, _SECOND)):
            full[i, j, k, l] = full[j, i, k, l] = full[i, j, l, k] = full[j, i, l, k] = stiffness[m, n]
    first, second = np.einsum("ijkk->ij", full), np.einsum("ikjk->ij", full)
    best = None
    for tensor in (first, second, first / np.trace(first) + second / np.trace(second)):
        values, vectors = np.linalg.eigh((tensor + tensor.T) / 2)
        gap = float(np.diff(values).min() / np.abs(values).max())
        if best is None or gap > best[0]:
            best = gap, vectors
    gap, vectors = best
    order = max(itertools.permutations(range(3)), key=lambda p: sum(abs(vectors[i, p[i]]) for i in range(3)))
    axes = vectors[:, order]
    axes = axes * np.where(np.diag(axes) < 0, -1.0, 1.0)
    if np.linalg.det(axes) < 0:
        axes[:, 2] *= -1
    along = rotate_elasticity_tensor(elasticity_tensor=stiffness, orientation=axes.T)
    return axes, deviation(along, record_part(along)), gap >= AXES_GAP


def _percent(value) -> str:
    return f"{100 * value:.3g} %"


def _refuse_coupled(stiffness, share):
    order = ORDER[ELASTIC_3D]
    held = record_part(stiffness)
    scale = np.sqrt(np.outer(np.diag(held), np.diag(held)))
    row, column = np.unravel_index(int(np.argmax(np.abs(stiffness - held) / scale)), (6, 6))
    row, column = sorted((int(row), int(column)))
    text = (f"the cell is not orthotropic along its x, y, z: a record's strain energy would be wrong by up to "
            f"{_percent(share)} (the limit is {_percent(DEVIATION_LIMIT)}). The largest coupling is C({order[row]}, "
            f"{order[column]}) = {stiffness[row, column]:.6g} Pa. ")
    axes, turned, determined = turned_axes(stiffness)
    if turned <= DEVIATION_LIMIT:
        angle = np.degrees(np.arccos(np.clip((np.trace(axes) - 1) / 2, -1, 1)))
        one, two = ([float(f"{v:.6g}") + 0.0 for v in axes[:, i]] for i in range(2))
        text += (f"It is orthotropic along turned axes ({angle:.4g} degrees from x, y, z; deviation {_percent(turned)}): "
                 f"axis_1 {one}, axis_2 {two}. If the microstructure can be drawn as a cell along them, homogenize that "
                 "cell and give these directions as material_axes")
    elif determined:
        text += (f"Turning does not help: along the only axes it could have, the deviation is still {_percent(turned)}. "
                 "Use the full tensor from Python (galerkin's elasticity_tensor)")
    else:
        text += ("Whether turned axes would do is undecided: two of its principal values agree too closely to fix the "
                 "axes. If the microstructure has perpendicular mirror planes, draw the cell along them")
    raise HomogenizedMaterialError(text)


# ----------------------------------------------------------------------------- reading a result

def _tensor_key(kind) -> str:
    return "elasticity_tensor" if kind == ELASTIC_3D else "thermal_conductivity"


def _checked(kind, tensor, summary, where):
    """The symmetric tensor of a result, or a refusal that starts with ``where``."""
    size = len(ORDER[kind])
    tensor = np.asarray(tensor, dtype=float)
    if tensor.shape != (size, size) or not np.isfinite(tensor).all():
        raise HomogenizedMaterialError(f"{where}: {_tensor_key(kind)} is not a finite ({size}, {size}) tensor")
    if summary.get("component_order") != list(ORDER[kind]):
        raise HomogenizedMaterialError(f"{where}: the component order is not {', '.join(ORDER[kind])}")
    try:
        shown = np.array([row["values"] for row in summary[_tensor_key(kind)]], dtype=float)
    except (KeyError, TypeError, ValueError):
        shown = None
    if shown is None or not np.array_equal(shown, tensor):
        raise HomogenizedMaterialError(f"{where}: summary.json and fields.npz do not hold the same {_tensor_key(kind)}")
    largest = float(np.abs(tensor).max())
    if not np.abs(tensor - tensor.T).max() <= ASYMMETRY_LIMIT * largest:
        raise HomogenizedMaterialError(f"{where}: the tensor is not symmetric within {ASYMMETRY_LIMIT:g} of its largest "
                                       "entry, so the solve behind it is not accurate")
    tensor = tensor / 2 + tensor.T / 2
    if not np.linalg.eigvalsh(tensor)[0] > 0:
        raise HomogenizedMaterialError(f"{where}: the tensor is not positive definite")
    return tensor


def _folder(path):
    """``(kind, tensor, summary)`` of a saved results folder."""
    folder = Path(path)
    try:
        summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise HomogenizedMaterialError(f"{folder}: no readable summary.json; give the results folder of a 3D "
                                       "homogenization document") from exc
    kind = _kind(summary.get("physics_type") if isinstance(summary, dict) else None, folder)
    try:
        with np.load(folder / "fields.npz", allow_pickle=False) as fields:
            tensor = fields[_tensor_key(kind)]
    except (OSError, ValueError, KeyError) as exc:
        raise HomogenizedMaterialError(f"{folder}: no {_tensor_key(kind)} in fields.npz (run the document with "
                                       "results.save_fields true)") from exc
    return kind, tensor, summary


def _kind(kind, where):
    if kind not in (ELASTIC_3D, HEAT_3D):
        flat = isinstance(kind, str) and kind.endswith(".homogenization2d")
        raise HomogenizedMaterialError(
            f"{where}: a result of {kind}; a material of a 3D document comes from {ELASTIC_3D} or {HEAT_3D}"
            + (" (a 2D cell does not give every constant: extrude it by one layer)" if flat else ""))
    return kind


def homogenized_material(result) -> HomogenizedMaterial:
    """The ``materials`` entry of a 3D homogenization ``result``: a run result or the path of a saved results folder.

    ``HomogenizedMaterialError`` when the cell is not orthotropic along x, y, z within ``DEVIATION_LIMIT`` (stiffness)
    or not isotropic within it (conductivity, which 3D heat documents take as one number), and for other results.
    """
    if isinstance(result, (str, Path)):
        kind, tensor, summary = _folder(result)
        where = str(result)
    else:
        kind = _kind(getattr(result, "kind", type(result).__name__), "the result")
        tensor, summary, where = result.tensor, result.summary(), "the result"
    tensor = _checked(kind, tensor, summary, where)
    if kind == ELASTIC_3D:
        held = record_part(tensor)
        share = deviation(tensor, held)
        if share > DEVIATION_LIMIT:
            _refuse_coupled(tensor, share)
        constants = orthotropic_constants(tensor)
        entry = {"orthotropic": {key: values if key == "poisson_ratio" else [f"{v!r} Pa" for v in values]
                                 for key, values in constants.items()}}
        measure = "from an orthotropic stiffness"
    else:
        mean = float(np.trace(tensor)) / 3
        share = deviation(tensor, mean * np.eye(3))
        if share > DEVIATION_LIMIT:
            shown = ", ".join(f"{v:.6g}" for v in np.linalg.eigvalsh(tensor))
            raise HomogenizedMaterialError(
                f"the cell does not conduct heat alike in every direction: its principal conductivities are {shown} "
                f"W/(m K), up to {_percent(share)} from their mean (the limit is {_percent(DEVIATION_LIMIT)}). 3D heat "
                "documents take one thermal_conductivity per material")
        entry = {"thermal_conductivity": f"{mean!r} W/(m K)"}
        measure = "from an isotropic conductivity"
    cell = " x ".join(f"{v:.6g}" for v in summary["cell_size"]["values"])
    entry["source"] = f"{kind} of \"{summary['name']}\", cell {cell} m; {_percent(share)} {measure}"
    return HomogenizedMaterial(entry, kind, share)


# ----------------------------------------------------------------------------- into a document

def add_material(tree, name, material) -> dict:
    """A copy of the authored 0.3 document ``tree`` with ``material`` as ``materials.<name>``; a name in use is refused."""
    if not isinstance(tree, dict) or tree.get("openphysics") != "0.3":
        raise HomogenizedMaterialError("the material goes into a format 0.3 document (\"openphysics\": \"0.3\")")
    materials = tree.get("materials", {})
    if not isinstance(materials, dict):
        raise HomogenizedMaterialError("materials: expected an object of materials by name")
    if not name or name in materials:
        raise HomogenizedMaterialError(f"materials.{name}: the document has a material of that name; choose another"
                                       if name else "give the material a name")
    return {**tree, "materials": {**materials, name: material}}


def write_with_material(model, name, material, out) -> Path:
    """Write the document file ``model`` with the material to the new file ``out``."""
    from . import reader
    model, out = Path(model), Path(out)
    try:
        tree, found = reader.parse(model.read_bytes())
    except OSError as exc:
        raise HomogenizedMaterialError(f"{model}: {exc.strerror or exc}") from exc
    if found:
        raise HomogenizedMaterialError(f"{model}: " + "; ".join(d.message for d in found))
    text = reader.dumps(add_material(tree, name, material), indent=2, ensure_ascii=False) + "\n"
    try:
        with open(out, "x", encoding="utf-8", newline="\n") as stream:          # never over a file, the model included
            stream.write(text)
    except FileExistsError as exc:
        raise HomogenizedMaterialError(f"{out}: the file exists; name a new one") from exc
    except OSError as exc:
        raise HomogenizedMaterialError(f"{out}: {exc.strerror or exc}") from exc
    return out
