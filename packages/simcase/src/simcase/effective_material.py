# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The result of a 3D homogenization document as a material of another document.

``homogenized_material(result)`` takes a run result or a saved results folder of ``mechanics.homogenization3d`` or
``thermal.homogenization3d`` and gives the ``materials`` entry that stands for the cell: an ``orthotropic`` record (E1,
E2, E3; nu12, nu13, nu23; G12, G13, G23, along the cell's x, y, z) or a ``thermal_conductivity``. The entry holds the
numbers themselves; no document names a results folder. ``simcase material`` is its command line.

A record cannot hold every stiffness. C0 is the cell's stiffness C without the twelve entries that couple normal and
shear, or two shear, components; the nine constants are exactly C0's. ``deviation`` is the largest |eigenvalue of
C0^-1 C - 1|: no strain has a strain energy in C that differs from the record's by more than that share of the record's.
Above ``DEVIATION_LIMIT`` the cell is refused, and the refusal says whether turned axes would do.

A conductivity K is one number, a third of its trace, where the same measure says that this does; else the three values on
its diagonal, along the cell's x, y, z, where those do; else it cannot be held. Three values are read by the physics types
the slot table lists only, so ``add_material`` leaves them out of a document of another type and says so.

A stiffness result that also has the cell's expansion and conductivity (its materials gave them) puts them in the entry, which
is then a material of ``mechanics.thermoelastic3d``. The record holds the expansion along its axes, alpha0, without the three
shears; sqrt((alpha - alpha0) . C0 (alpha - alpha0) / (alpha . C0 alpha)) is what a held, heated body misses, and above the
limit the cell is refused. A conductivity that cannot be held is left out there, and ``omitted`` says so."""
from __future__ import annotations

import itertools
import json
import re
import zipfile
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .homogenization import ELASTIC_3D, HEAT_3D, ORDER, THERMAL_KEYS

#: the largest deviation a record may have
DEVIATION_LIMIT = 0.01
#: a tensor less symmetric than this comes from an inaccurate solve
ASYMMETRY_LIMIT = 1e-4
#: rotation vectors the search for turned axes starts from: x, y, z as they are, and turned by 22.5 and 45 degrees about
#: the 13 directions between a cube's centre and its faces, edges and corners. How many of the best it descends from
_LINES = [v for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
_TURNS = [(0.0, 0.0, 0.0)] + [tuple(np.radians(turn) * np.array(v) / np.linalg.norm(v)) for turn in (22.5, 45.0)
                              for v in _LINES]
_DESCENTS = 8
#: the shears of a record in its order, as places in the tensor's order (xx, yy, zz, yz, xz, xy)
SHEARS = (5, 4, 3)
_FIRST, _SECOND = (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)


#: the largest member of fields.npz that is read: a (6, 6) tensor takes 416 bytes
TENSOR_BYTES = 4096
#: the shapes of the arrays read, and the one header numpy writes for a float64 array, without its shape
_SHAPES = {"elasticity_tensor": (6, 6), "thermal_conductivity": (3, 3), "linear_expansion_coefficient": (6,)}
_HEADER = re.compile(rb"\{'descr': '([<>]f8)', 'fortran_order': (False|True), 'shape': \(([0-9, ]+)\), \} *\n")
_NO_SUMMARY = "{where}: no readable summary.json; give the results folder of a 3D homogenization document"
#: what a cut, empty or foreign fields.npz raises
_UNREADABLE = (OSError, ValueError, KeyError, EOFError, RuntimeError, NotImplementedError, zipfile.BadZipFile, zlib.error)


class HomogenizedMaterialError(ValueError):
    """A result that gives no material of a 3D document, or one that cannot be read."""


@dataclass(frozen=True)
class HomogenizedMaterial:
    """``material``: the entry for a document's ``materials``. ``physics_type``: the homogenization's.
    ``deviation``: how far the cell is from what the entry can hold (0: exactly). ``expansion_deviation``: the same of
    its expansion, None without one. ``omitted``: why the entry has no conductivity although the result has, or None."""
    material: dict
    physics_type: str
    deviation: float
    expansion_deviation: float | None = None
    omitted: str | None = None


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


def expansion_deviation(expansion, held) -> float:
    """How much of the thermal stress of a held body the record misses without the shears of ``expansion`` (6,); ``held``
    is C0."""
    lost = np.where(np.arange(6) < 3, 0.0, expansion)
    whole = float(expansion @ held @ expansion)
    return float(np.sqrt(lost @ held @ lost / whole)) if whole > 0 else 0.0


def orthotropic_constants(stiffness) -> dict:
    """{key: three floats} of the record whose stiffness is ``record_part(stiffness)``."""
    compliance = np.linalg.inv(stiffness[:3, :3])
    young = 1 / np.diag(compliance)
    return {"youngs_modulus": [float(v) for v in young],
            "poisson_ratio": [float(-compliance[j, i] * young[i]) for i, j in ((0, 1), (0, 2), (1, 2))],
            "shear_modulus": [float(stiffness[i, i]) for i in SHEARS]}


def _full(stiffness) -> np.ndarray:
    """The (3, 3, 3, 3) tensor of a (6, 6) stiffness."""
    full = np.zeros((3, 3, 3, 3))
    for m, (i, j) in enumerate(zip(_FIRST, _SECOND)):
        for n, (k, l) in enumerate(zip(_FIRST, _SECOND)):
            full[i, j, k, l] = full[j, i, k, l] = full[i, j, l, k] = full[j, i, l, k] = stiffness[m, n]
    return full


def _along(full, axes) -> np.ndarray:
    """The (6, 6) stiffness along the perpendicular directions ``axes`` (columns)."""
    for _ in range(4):                      # each pass turns the first index and moves it to the end
        full = np.tensordot(full, axes, axes=(0, 0))
    return full[np.array(_FIRST)[:, None], np.array(_SECOND)[:, None], _FIRST, _SECOND]


def _common_axes(full) -> np.ndarray:
    """The principal directions of the contractions C_ijkk and C_ikjk, of the one that tells them apart best: exactly
    the axes of an orthotropic stiffness, but turned by a small coupling where two principal values are close."""
    first, second = np.einsum("ijkk->ij", full), np.einsum("ikjk->ij", full)
    best = None
    for tensor in (first, second, first / np.trace(first) + second / np.trace(second)):
        values, vectors = np.linalg.eigh((tensor + tensor.T) / 2)
        gap = float(np.diff(values).min() / np.abs(values).max())
        if best is None or gap > best[0]:
            best = gap, vectors
    return best[1]


def _named(axes) -> np.ndarray:
    """The same three lines as a rotation whose columns are the nearest to x, y, z."""
    order = max(itertools.permutations(range(3)), key=lambda p: sum(abs(axes[i, p[i]]) for i in range(3)))
    axes = axes[:, order]
    axes = axes * np.where(np.diag(axes) < 0, -1.0, 1.0)
    if np.linalg.det(axes) < 0:
        axes[:, 2] *= -1
    return axes


def turned_axes(stiffness):
    """``(axes, deviation)``: the perpendicular directions (columns, the nearest to x, y, z) with the smallest deviation
    a search finds. It starts from the common axes of the two contractions, from x, y, z and from ``_TURNS``, and
    descends from the ``_DESCENTS`` best of them; a local search, so no proof that no better axes exist."""
    from scipy.optimize import least_squares, minimize
    from scipy.spatial.transform import Rotation
    full = _full(stiffness)
    couplings = np.nonzero(np.triu(record_part(np.ones((6, 6))) == 0))

    def mixed(axes):                                              # the couplings, each relative to its two diagonal entries
        along = _along(full, axes)
        scale = np.sqrt(np.diag(along))
        return (along / np.outer(scale, scale))[couplings]

    def share(axes):
        along = _along(full, axes)
        return deviation(along, record_part(along))

    def turned(axes, vector):
        return axes @ Rotation.from_rotvec(vector).as_matrix()

    starts = [_named(_common_axes(full)), *(Rotation.from_rotvec(v).as_matrix() for v in _TURNS)]
    starts.sort(key=lambda axes: float(np.linalg.norm(mixed(axes))))                             # stable: the same every time
    found = []
    for start in starts[:_DESCENTS]:
        end = least_squares(lambda v: mixed(turned(start, v)), np.zeros(3), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        found.append(_named(turned(start, end.x)))
    best = min(found, key=share)
    if share(best) > DEVIATION_LIMIT:                             # the least couplings are not quite the least deviation
        end = minimize(lambda v: share(turned(best, v)), np.zeros(3), method="Nelder-Mead",
                       options={"initial_simplex": np.vstack([np.zeros(3), 0.05 * np.eye(3)]), "xatol": 1e-7,
                                "fatol": 1e-9})
        best = min((best, _named(turned(best, end.x))), key=share)
    least = share(best)
    best = max((axes for axes in (*found, best) if share(axes) <= least + 1e-9), key=np.trace)   # of equals, the least turn
    return best, share(best)


def _percent(value) -> str:
    return f"{100 * value:.3g} %"


def _refuse_coupled(stiffness, share, conductivity=None):
    order = ORDER[ELASTIC_3D]
    held = record_part(stiffness)
    scale = np.sqrt(np.outer(np.diag(held), np.diag(held)))
    row, column = np.unravel_index(int(np.argmax(np.abs(stiffness - held) / scale)), (6, 6))
    row, column = sorted((int(row), int(column)))
    text = (f"the cell is not orthotropic along its x, y, z: a record's strain energy would be wrong by up to "
            f"{_percent(share)} (the limit is {_percent(DEVIATION_LIMIT)}). The largest coupling is C({order[row]}, "
            f"{order[column]}) = {stiffness[row, column]:.6g} Pa. ")
    axes, turned = turned_axes(stiffness)
    if turned <= DEVIATION_LIMIT:
        angle = np.degrees(np.arccos(np.clip((np.trace(axes) - 1) / 2, -1, 1)))
        one, two = ([float(v) + 0.0 for v in axes[:, i]] for i in range(2))      # every digit: material_axes checks 1e-9
        text += (f"It is orthotropic along turned axes ({angle:.4g} degrees from x, y, z; deviation {_percent(turned)}): "
                 f"axis_1 {one}, axis_2 {two}. If the microstructure can be drawn as a cell along them, homogenize that "
                 "cell and give these directions as material_axes")
        if conductivity is not None:
            along = axes.T @ conductivity @ axes
            text += (". Along them three values of thermal_conductivity are "
                     f"{_percent(deviation(along, np.diag(np.diag(along))))} from the cell's")
    else:
        text += (f"No turned axes were found that would do: the smallest deviation of a search over directions is "
                 f"{_percent(turned)}. Use the full tensor from Python (galerkin's elasticity_tensor)")
    raise HomogenizedMaterialError(text)


# ----------------------------------------------------------------------------- reading a result

def _tensor_key(kind) -> str:
    return "elasticity_tensor" if kind == ELASTIC_3D else "thermal_conductivity"


def _checked(kind, tensor, summary, where, order="component_order"):
    """The symmetric tensor of a result, or a refusal that starts with ``where``."""
    size = len(ORDER[kind])
    tensor = np.asarray(tensor, dtype=float)
    if tensor.shape != (size, size) or not np.isfinite(tensor).all():
        raise HomogenizedMaterialError(f"{where}: {_tensor_key(kind)} is not a finite ({size}, {size}) tensor")
    if summary.get(order) != list(ORDER[kind]):
        raise HomogenizedMaterialError(f"{where}: the component order is not {', '.join(ORDER[kind])}")
    try:
        shown = np.array([row["values"] for row in summary[_tensor_key(kind)]], dtype=float)
    except (KeyError, TypeError, ValueError, OverflowError):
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


def _library_note(text: str) -> str:
    """What to do instead when ``text`` names a library material: this command does not read the library."""
    from .materials import LIBRARY_PREFIX, library_names
    name = text.removeprefix(LIBRARY_PREFIX)
    if name not in library_names():
        return ""
    return (f'. "{name}" is a material of the physmat library: a document names it as "{LIBRARY_PREFIX}{name}", or '
            "copies its numbers into a record of its own where its physics takes no library material")


def _checked_expansion(value, summary, where) -> np.ndarray:
    value = np.asarray(value, dtype=float)
    shown = summary.get("linear_expansion_coefficient")
    if value.shape != (6,) or not np.isfinite(value).all():
        raise HomogenizedMaterialError(f"{where}: linear_expansion_coefficient is not six finite numbers")
    if not isinstance(shown, dict) or shown.get("values") != value.tolist():
        raise HomogenizedMaterialError(f"{where}: summary.json and fields.npz do not hold the same "
                                       "linear_expansion_coefficient")
    return value


def _small_array(archive, key):
    """The array ``key`` of an open ``fields.npz``, or None. Only a tensor of a cell is read: the member's size is checked
    first, so a file that lies about it is refused before it is unpacked (at most 4 MB, from ``TENSOR_BYTES`` deflated).
    Its header is compared, not evaluated, and must state float64 numbers of the shape in ``_SHAPES``: any other type or
    shape is refused before an array is made of it."""
    name = f"{key}.npy"
    if name not in archive.namelist():
        return None
    member = archive.getinfo(name)
    # the compressed size bounds the unpacking too: zipfile flushes its decompressor whatever file_size says
    if max(member.file_size, member.compress_size) > TENSOR_BYTES or \
            member.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED):
        raise ValueError(f"{key} is too large")
    data = archive.read(name)
    if data[:8] != b"\x93NUMPY\x01\x00":                       # the version numpy writes for a header this short
        raise ValueError(f"{key} has an unknown array format")
    start = 10 + int.from_bytes(data[8:10], "little")
    header, shape = _HEADER.fullmatch(data[10:start]), _SHAPES[key]
    if header is None or header[3] != str(shape)[1:-1].encode():
        raise ValueError(f"{key} is no array of {shape} float64 numbers")
    values = np.frombuffer(data[start:], dtype=header[1].decode())
    if values.size != np.prod(shape):
        raise ValueError(f"{key} is not whole")
    return values.reshape(shape, order="F" if header[2] == b"True" else "C").astype(float)


def _saved(summary, fields, where):
    """``(kind, tensor, summary, {thermal key: array or None})`` of the bytes of a ``summary.json`` and an open or named
    ``fields.npz``; a refusal starts with ``where``."""
    try:
        summary = json.loads(summary.decode("utf-8"))
        json.dumps(summary, ensure_ascii=False).encode()        # half a surrogate pair cannot be shown or saved
    except (ValueError, RecursionError) as exc:
        raise HomogenizedMaterialError(_NO_SUMMARY.format(where=where)) from exc
    kind = _kind(summary.get("physics_type") if isinstance(summary, dict) else None, where)
    try:
        with zipfile.ZipFile(fields) as archive:
            tensor = _small_array(archive, _tensor_key(kind))
            thermal = {key: _small_array(archive, key) for key in THERMAL_KEYS}
        if tensor is None:
            raise ValueError("no such array")
    except _UNREADABLE as exc:
        raise HomogenizedMaterialError(f"{where}: no {_tensor_key(kind)} in fields.npz (run the document with "
                                       "results.save_fields true)") from exc
    return kind, tensor, summary, thermal


def _folder(path):
    """``_saved`` of a saved results folder."""
    folder = Path(path)
    try:
        summary = (folder / "summary.json").read_bytes()
    except OSError as exc:
        raise HomogenizedMaterialError(_NO_SUMMARY.format(where=folder) + _library_note(str(path))) from exc
    return _saved(summary, folder / "fields.npz", folder)


def _kind(kind, where):
    if kind not in (ELASTIC_3D, HEAT_3D):
        flat = isinstance(kind, str) and kind.endswith(".homogenization2d")
        raise HomogenizedMaterialError(
            f"{where}: a result of {kind}; a material of a 3D document comes from {ELASTIC_3D} or {HEAT_3D}"
            + (" (a 2D cell does not give every constant: extrude it by one layer)" if flat else ""))
    return kind


def homogenized_material(result) -> HomogenizedMaterial:
    """The ``materials`` entry of a 3D homogenization ``result``: a run result or the path of a saved results folder. A
    ``thermal_conductivity`` that is not isotropic within ``DEVIATION_LIMIT`` is three values along x, y, z.

    ``HomogenizedMaterialError`` when the cell is not orthotropic along x, y, z within ``DEVIATION_LIMIT`` (stiffness)
    or does not conduct heat along them within it (conductivity), when the expansion of a
    stiffness result shears by more than it, and for other results.
    """
    if isinstance(result, (str, Path)):
        return _material(*_folder(result), str(result))
    kind = _kind(getattr(result, "kind", type(result).__name__), "the result")
    tensor, summary, where = result.tensor, result.summary(), "the result"
    thermal = {key: getattr(getattr(result, part, None), key, None)
               for key, part in zip(THERMAL_KEYS, ("expansion", "conductivity"))}
    return _material(kind, tensor, summary, thermal, where)


def material_of_files(summary, fields, where="the result") -> HomogenizedMaterial:
    """``homogenized_material`` of a results folder's two files: the bytes of ``summary.json`` and an open
    ``fields.npz``. Refusals start with ``where`` in place of the folder."""
    return _material(*_saved(summary, fields, where), where)


def _material(kind, tensor, summary, thermal, where) -> HomogenizedMaterial:
    tensor = _checked(kind, tensor, summary, where)
    k = tensor if kind == HEAT_3D else None
    if kind == ELASTIC_3D and thermal["thermal_conductivity"] is not None:
        k = _checked(HEAT_3D, thermal["thermal_conductivity"], summary, where, "thermal_conductivity_component_order")
    try:
        name, cell = summary["name"], " x ".join(f"{float(v):.6g}" for v in summary["cell_size"]["values"])
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise HomogenizedMaterialError(f"{where}: the summary does not give the cell's name and cell_size") from exc
    if kind == ELASTIC_3D:
        held = record_part(tensor)
        share = deviation(tensor, held)
        if share > DEVIATION_LIMIT:
            _refuse_coupled(tensor, share, k)
        constants = orthotropic_constants(tensor)
        entry = {"orthotropic": {key: values if key == "poisson_ratio" else [f"{v!r} Pa" for v in values]
                                 for key, values in constants.items()}}
        measure = "from an orthotropic stiffness"
        shear, omitted, said = _thermal_part(entry, held, thermal, k, summary, where)
        measure += said
    else:
        shear = omitted = None
        value, share, held_as = _held_conductivity(tensor)
        if value is None:
            raise HomogenizedMaterialError(f"the cell does not conduct heat along its x, y, z alone: {held_as}. A material "
                                           "takes one value or three along its axes")
        entry = {"thermal_conductivity": value}
        measure = f"from {held_as}"
    entry["source"] = f"{kind} of \"{name}\", cell {cell} m; {_percent(share)} {measure}"
    return HomogenizedMaterial(entry, kind, share, shear, omitted)


def _held_conductivity(k):
    """``(what a material holds of a (3, 3) conductivity, its deviation, what that is)``: one value, else three along x, y,
    z, else None and what is wrong with three."""
    mean = float(np.trace(k)) / 3
    share = deviation(k, mean * np.eye(3))
    if share <= DEVIATION_LIMIT:
        return f"{mean!r} W/(m K)", share, "an isotropic conductivity"
    along = np.diag(k)
    share = deviation(k, np.diag(along))
    if share <= DEVIATION_LIMIT:
        return [f"{float(v)!r} W/(m K)" for v in along], share, "a conductivity along its x, y, z"
    row, column = max(((0, 1), (0, 2), (1, 2)), key=lambda at: abs(k[at]) / np.sqrt(along[at[0]] * along[at[1]]))
    return None, share, (f"its largest coupling is k({'xyz'[row]}, {'xyz'[column]}) = {k[row, column]:.6g} W/(m K), and three "
                         f"values along x, y, z would be wrong by up to {_percent(share)} (the limit is "
                         f"{_percent(DEVIATION_LIMIT)})")


def _thermal_part(entry, held, thermal, k, summary, where):
    """Add the expansion and the conductivity a stiffness result has to ``entry``. Returns the expansion's deviation, why
    the conductivity is left out, and what ``source`` says of both."""
    shear = omitted = None
    said = ""
    if any(thermal[key] is None and key in summary for key in THERMAL_KEYS):
        raise HomogenizedMaterialError(f"{where}: summary.json and fields.npz do not hold the same thermal properties")
    if thermal["linear_expansion_coefficient"] is not None:
        alpha = _checked_expansion(thermal["linear_expansion_coefficient"], summary, where)
        shear = expansion_deviation(alpha, held)
        if shear > DEVIATION_LIMIT:
            worst = 3 + int(np.argmax(np.abs(alpha[3:]) * np.sqrt(np.diag(held)[3:])))
            raise HomogenizedMaterialError(
                f"the cell's expansion shears: heated by 1 K it shears by {alpha[worst]:.6g} in {ORDER[ELASTIC_3D][worst]}, "
                f"which a record along x, y, z cannot hold; the thermal stress of a held body would be wrong by "
                f"{_percent(shear)} (the limit is {_percent(DEVIATION_LIMIT)}). Use the tensors from Python (galerkin's "
                "homogenize_thermal_expansion)")
        entry["orthotropic"]["linear_expansion_coefficient"] = [f"{float(v)!r} 1/K" for v in alpha[:3]]
        said += f", {_percent(shear)} from an expansion along its axes"
    if k is not None:
        value, share, held_as = _held_conductivity(k)
        if value is None:
            omitted = f"thermal_conductivity is left out: {held_as}; give it yourself where a document needs it"
            said += f"; {omitted}"
        else:
            entry["thermal_conductivity"] = value
            said += f", {_percent(share)} from {held_as}"
    return shear, omitted, said


# ----------------------------------------------------------------------------- into a document

def _taken(tree, material):
    """``(material, None)``, or without a ``thermal_conductivity`` of three values that no physics type of ``tree`` reads,
    and why. A document none of whose types reads the ``orthotropic`` record of a 3D solid is refused one."""
    from .slots import MATERIAL_LISTS, ORTHOTROPIC_SOLID_TYPES
    values = material.get("thermal_conductivity")
    physics = tree.get("physics")
    types = {p.get("type") for p in physics.values() if isinstance(p, dict)} if isinstance(physics, dict) else set()
    types = {t for t in types if isinstance(t, str)}
    directional = types & set(MATERIAL_LISTS["thermal_conductivity"]["list_types"])
    if "orthotropic" in material and types and not types & set(ORTHOTROPIC_SOLID_TYPES):
        raise HomogenizedMaterialError(
            f"a document of {', '.join(sorted(types))} does not read the cell's orthotropic stiffness, the record of a 3D "
            f"solid; it is read by {', '.join(ORTHOTROPIC_SOLID_TYPES)}"
            + (f". For its conductivity alone, homogenize the cell as {HEAT_3D}" if directional else ""))
    if not isinstance(values, list) or not types or directional:
        return material, None
    try:
        numbers = [float(v.removesuffix(" W/(m K)")) for v in values]
        mean = sum(numbers) / 3
        far = f"up to {_percent(max(abs(v / mean - 1) for v in numbers))} from their mean"
        shown = [", ".join(f"{v:.6g}" for v in row) for row in (sorted(numbers), numbers)]
    except (AttributeError, ValueError, ZeroDivisionError) as exc:
        raise HomogenizedMaterialError("the material's thermal_conductivity is not three values in W/(m K)") from exc
    limit, by = f"the limit is {_percent(DEVIATION_LIMIT)}", ", ".join(sorted(types))
    rest = {key: value for key, value in material.items() if key != "thermal_conductivity"}
    if not set(rest) - {"source"}:
        raise HomogenizedMaterialError(
            f"the cell does not conduct heat alike in every direction: its principal conductivities are {shown[0]} "
            f"W/(m K), {far} ({limit}). A document of {by} takes one thermal_conductivity per material")
    why = (f"thermal_conductivity is left out: its principal values are {shown[0]} W/(m K), {far}, and a material takes one "
           f"number ({limit}); give it yourself where a document needs it. Along x, y, z they are {shown[1]}; {by} does not "
           "read three values")
    if isinstance(rest.get("source"), str):
        rest["source"] += f"; {why}"
    return rest, why


def add_material(tree, name, material) -> tuple:
    """``(document, omitted)``: a copy of the authored 0.3 document ``tree`` with ``material`` as ``materials.<name>``, and
    why its conductivity was left out, or None. A name in use, and an ``orthotropic`` record the document's types do not
    read, are refused."""
    if not isinstance(tree, dict) or tree.get("openphysics") != "0.3":
        raise HomogenizedMaterialError("the material goes into a format 0.3 document (\"openphysics\": \"0.3\")")
    materials = tree.get("materials", {})
    if not isinstance(materials, dict):
        raise HomogenizedMaterialError("materials: expected an object of materials by name")
    if not name or name in materials:
        raise HomogenizedMaterialError(f"materials.{name}: the document has a material of that name; choose another"
                                       if name else "give the material a name")
    material, omitted = _taken(tree, material)
    return {**tree, "materials": {**materials, name: material}}, omitted


def document_problems(path) -> list[str]:
    """Why the document file ``path`` is refused, one line per error; empty when it is accepted."""
    from . import Document, DocumentError
    try:
        Document.load(Path(path)).validate()
    except DocumentError as exc:
        return [str(exc)]
    return []


def write_with_material(model, name, material, out) -> tuple:
    """Write the document file ``model`` with the material to the new file ``out``. ``(out, the material as written, what
    ``add_material`` left out)``."""
    from . import reader
    model, out = Path(model), Path(out)
    try:
        tree, found = reader.parse(model.read_bytes())
    except OSError as exc:
        raise HomogenizedMaterialError(f"{model}: {exc.strerror or exc}") from exc
    if found:
        raise HomogenizedMaterialError(f"{model}: " + "; ".join(d.message for d in found))
    tree, omitted = add_material(tree, name, material)
    text = reader.dumps(tree, indent=2, ensure_ascii=False) + "\n"
    try:
        with open(out, "x", encoding="utf-8", newline="\n") as stream:          # never over a file, the model included
            stream.write(text)
    except FileExistsError as exc:
        raise HomogenizedMaterialError(f"{out}: the file exists; name a new one") from exc
    except OSError as exc:
        raise HomogenizedMaterialError(f"{out}: {exc.strerror or exc}") from exc
    return out, tree["materials"][name], omitted
