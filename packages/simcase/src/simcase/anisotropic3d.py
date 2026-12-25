# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Material axes in 3D: orthotropic materials of ``mechanics.elasticity3d``, ``.thermoelastic3d`` and
``.hygrothermal3d``, and properties given as three values along the axes (``thermal_conductivity`` in the heat and
thermal stress types, ``diffusion_coefficient`` in the moisture types).

A material gives isotropic constants or an ``orthotropic`` record on its own axes 1, 2, 3: ``youngs_modulus``
(E1, E2, E3), ``poisson_ratio`` (nu12, nu13, nu23, with nu12 = -eps_22 / eps_11 under tension along axis 1),
``shear_modulus`` (G12, G13, G23) and, for the thermal strain, ``linear_expansion_coefficient`` (alpha1,
alpha2, alpha3). ``physics.<name>.material_axes`` turns the record per region: ``axis_1`` and ``axis_2`` are
global directions of any length, perpendicular to each other; axis 3 is their cross product. A region it does
not name has its material axes along x, y, z.

The solver takes one form of the stiffness and of the expansion for the whole mesh, so in a document with any
orthotropic region the isotropic regions are passed as tensors too. A document without one is passed as before.
The heat and moisture solvers take scalars and tensors side by side, so there only the regions of three values are.
"""

from __future__ import annotations

import numpy as np

from .diagnostics import DocumentError

RECORD = "orthotropic"
CONDUCTIVITY = "thermal_conductivity"
#: the constants the record replaces: a material gives them itself or in the record, not both
REPLACED = ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient")
#: record key -> the symbols of its three values, in order
VALUES = {"youngs_modulus": "E1, E2, E3", "poisson_ratio": "nu12, nu13, nu23", "shear_modulus": "G12, G13, G23",
          "linear_expansion_coefficient": "alpha1, alpha2, alpha3"}
#: the largest |cosine| between axis_1 and axis_2 that is taken as perpendicular
PERPENDICULAR_TOLERANCE = 1e-9
VON_MISES_NOTE = ("von Mises stress is a measure for isotropic materials; it does not judge the failure of the "
                  "orthotropic materials here (use the stress components on the material axes)")


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def axes_refusal(kind) -> str:
    """The words of a 3D kind that solves isotropic solids only."""
    return (f"{kind} takes isotropic materials only, which have no axes; orthotropic materials and their material_axes "
            "are read by mechanics.elasticity3d, mechanics.thermoelastic3d and mechanics.hygrothermal3d")


def physics_slots(p) -> list[dict]:
    """The ``material_axes`` rows of one physics pattern ``p``."""
    axis = {"kind": "quantity", "quantity": "material_axis", "forms": ["SL"], "required": True}
    return [{"pattern": f"{p}.material_axes", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.material_axes.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.material_axes.*.axis_1", **axis}, {"pattern": f"{p}.material_axes.*.axis_2", **axis}]


# ----------------------------------------------------------------------------- validation

def check_record(name, material):
    """Refuse a material that gives the replaced constants besides its record, a record without three values
    per property, and constants no elastic solid has."""
    where = f"materials.{name}"
    for key in REPLACED:
        if key in material:
            _refuse(f"{where}: a material is isotropic or orthotropic: remove {key} or orthotropic", f"{where}.{key}")
    record = material[RECORD]
    for key, symbols in VALUES.items():
        if key not in record:
            continue                # the reader has refused a missing required one
        value = record[key]
        if not isinstance(value, (list, tuple)) or len(value) != 3:
            count = len(value) if isinstance(value, (list, tuple)) else 1
            _refuse(f"{where}.{RECORD}.{key}: a 3D solid takes three values ({symbols}), got {count}; the two-value "
                    "record is for the plies of plates and shells", f"{where}.{RECORD}.{key}")
    _stiffness(name, record)


def _stiffness(name, record):
    from galerkin.anisotropic_material import orthotropic_elasticity_tensor
    where = f"materials.{name}.{RECORD}"
    try:
        return orthotropic_elasticity_tensor(**{key: tuple(float(v) for v in record[key])
                                                for key in ("youngs_modulus", "poisson_ratio", "shear_modulus")})
    except ValueError as exc:
        path = f"{where}.poisson_ratio" if "poisson" in str(exc).lower() else where
        _refuse(f"{path}: {exc}", path, "E-DOMAIN")


def check_expansion(name, material, kind):
    """Refuse a record without the expansion coefficients ``kind`` needs."""
    if "linear_expansion_coefficient" not in material[RECORD]:
        where = f"materials.{name}.{RECORD}.linear_expansion_coefficient"
        _refuse(f"{where}: {name} gives no thermal expansion coefficient; {kind} needs "
                f"linear_expansion_coefficient ({VALUES['linear_expansion_coefficient']}) for every orthotropic "
                "material", where, "E-PROPERTY-MISSING")


def axes_matrix(entry, path) -> np.ndarray:
    """The (3, 3) matrix whose columns are the material axes 1, 2, 3 in global coordinates."""
    unit = []
    for key in ("axis_1", "axis_2"):
        v = np.asarray(entry[key], dtype=float)
        size = float(np.max(np.abs(v), initial=0.0))
        if v.shape != (3,) or not size > 0:
            _refuse(f"{path}.{key}: give a nonzero global direction [x, y, z]", f"{path}.{key}")
        v = v / size
        unit.append(v / np.linalg.norm(v))
    first, second = unit
    cosine = float(first @ second)
    if abs(cosine) > PERPENDICULAR_TOLERANCE:
        angle = float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))
        _refuse(f"{path}.axis_2: axis_1 and axis_2 must be perpendicular; the angle between them is {angle:.9g} "
                "degrees", f"{path}.axis_2")
    second = second - cosine * first
    second = second / np.linalg.norm(second)
    return np.column_stack([first, second, np.cross(first, second)])


def check_axes(doc, plan, path, expansion=True, directional=(), records=True,
               turns="orthotropic materials") -> None:
    """Refuse ``<path>.material_axes`` entries that name no meshed region or an isotropic one, and axes that are
    not two perpendicular directions. ``directional`` are the regions with another property given along the axes,
    ``records`` is false for a type that reads no orthotropic record, and ``turns`` says what the axes of this type
    turn. Note once the turnable regions that give none (``I-DEFAULT-AXES``) and a record's expansion when the run
    reads none, ``expansion`` false (``I-UNUSED-PROPERTY``)."""
    from physmat.units import Diagnostic
    p = next(iter(doc.si["physics"].values()))
    materials = doc.si["materials"]
    axes = p.get("material_axes") or {}

    def turned(region):
        return region in directional or records and RECORD in materials[plan.regions[region]]
    for region, entry in axes.items():
        where = f"{path}.material_axes.{region}"
        if region not in plan.regions:
            _refuse(f"{where}: no meshed region of that name; expected one of {sorted(plan.regions)}. Layers of one "
                    "material are one region, named by the material; to turn them separately give each layer its "
                    "own region", where, "E-SELECTION-UNKNOWN")
        if not turned(region):
            _refuse(f"{where}: region {region!r} is of the isotropic material {plan.regions[region]!r}; "
                    f"material_axes turn {turns}", where)
        axes_matrix(entry, where)
    found = []
    plain = sorted(r for r in plan.regions if turned(r) and r not in axes)
    if plain:
        found.append(Diagnostic("I-DEFAULT-AXES", f"{path}.material_axes",
                                f"no material_axes for {', '.join(plain)}: the material axes 1, 2, 3 are the global "
                                "x, y, z"))
    if not expansion:
        for name in sorted(set(plan.regions.values())):
            if "linear_expansion_coefficient" in materials[name].get(RECORD, {}):
                found.append(Diagnostic("I-UNUSED-PROPERTY",
                                        f"materials.{name}.{RECORD}.linear_expansion_coefficient",
                                        "no physics of this run reads linear_expansion_coefficient; it is checked "
                                        "and not used"))
    for d in found:
        if not any(d.code == e.code and d.path == e.path for e in doc.diagnostics):
            doc.diagnostics.append(d)


def directional_regions(doc, table, key) -> list:
    """The regions of ``table`` ({region: material}) whose material gives ``key`` as three values, in its order."""
    materials = doc.si["materials"]
    return [r for r, m in table.items() if isinstance(materials[m].get(key), (list, tuple))]


def check_count(name, material, key, symbols) -> None:
    """Refuse a list of ``key`` that is not three values."""
    given = material.get(key)
    if isinstance(given, (list, tuple)) and len(given) != 3:
        where = f"materials.{name}.{key}"
        _refuse(f"{where}: one value, or three along the material axes ({symbols}); got {len(given)}", where)


def check_conductivity(doc, plan, path) -> list:
    """The regions with ``thermal_conductivity`` along the material axes, after refusing a wrong count and what the
    solver does not take beside them: a temperature table, radiation and natural convection."""
    from .thermal_conductivity_table import is_table
    materials = doc.si["materials"]
    for name, material in materials.items():
        check_count(name, material, CONDUCTIVITY, "k1, k2, k3")
    turned = directional_regions(doc, plan.regions, CONDUCTIVITY)
    if not turned:
        return turned
    name = plan.regions[turned[0]]
    for other in plan.regions.values():
        if is_table(materials[other].get(CONDUCTIVITY)):
            _refuse(f"materials.{other}.{CONDUCTIVITY}: a temperature table is not taken beside the three values of "
                    f"{name}; give {other} constant values", f"materials.{other}.{CONDUCTIVITY}")
    p = next(iter(doc.si["physics"].values()))
    for key in ("radiation", "natural_convection", "enclosure_radiation"):
        if p.get(key):
            _refuse(f"{path}.{key}: {key} is not taken with a {CONDUCTIVITY} along the material axes ({name}); use "
                    "convection, or one value", f"{path}.{key}")
    return turned


# ----------------------------------------------------------------------------- solver inputs and results

def along_axes(values, axes) -> np.ndarray:
    """The (3, 3) tensor on the global axes of three ``values`` along the columns of ``axes``."""
    from galerkin.anisotropic_material import principal_tensor
    return principal_tensor(principal_values=[float(v) for v in values], orientation=axes)


def conductivities(doc, table) -> dict:
    """The engine's ``thermal_conductivity`` per region: a float, a temperature table's model, or the tensor of three
    values along the region's material axes."""
    from .thermal_conductivity_table import conductivity_argument
    materials = doc.si["materials"]
    axes = region_axes(doc, table, directional_regions(doc, table, CONDUCTIVITY))
    return {r: along_axes(materials[m][CONDUCTIVITY], axes[r]) if r in axes
            else conductivity_argument(materials[m][CONDUCTIVITY]) for r, m in table.items()}


def principal_range(k) -> tuple:
    """(smallest, largest) conductivity in any direction, of (T,) values or (T, 3, 3) tensors."""
    k = np.asarray(k)
    k = np.linalg.eigvalsh(k) if k.ndim == 3 else k
    return k.min(), k.max()


def orthotropic_regions(doc, table) -> list:
    """The regions of ``table`` ({region: material}) whose material gives the record, in its order."""
    materials = doc.si["materials"]
    return [r for r, m in table.items() if RECORD in materials[m]]


def region_axes(doc, table, regions=None) -> dict:
    """{region: (3, 3) matrix of its material axes} of the orthotropic regions, or of ``regions``; the identity where
    the document gives none."""
    name, p = next(iter(doc.si["physics"].items()))
    axes = p.get("material_axes") or {}
    return {r: axes_matrix(axes[r], f"physics.{name}.material_axes.{r}") if r in axes else np.eye(3)
            for r in (orthotropic_regions(doc, table) if regions is None else regions)}


def elastic_kwargs(doc, table) -> dict:
    """The stiffness keywords of galerkin's 3D elastic solves: ``youngs_modulus`` and ``poisson_ratio`` per region,
    or ``elasticity_tensor`` per region when any region is orthotropic."""
    materials = doc.si["materials"]
    axes = region_axes(doc, table)
    if not axes:
        return {key: {r: float(materials[m][key]) for r, m in table.items()}
                for key in ("youngs_modulus", "poisson_ratio")}
    from galerkin.anisotropic_material import isotropic_elasticity_tensor, rotate_elasticity_tensor
    out = {}
    for r, m in table.items():
        if r in axes:
            out[r] = rotate_elasticity_tensor(elasticity_tensor=_stiffness(m, materials[m][RECORD]),
                                              orientation=axes[r])
        else:
            out[r] = isotropic_elasticity_tensor(youngs_modulus=float(materials[m]["youngs_modulus"]),
                                                 poisson_ratio=float(materials[m]["poisson_ratio"]))
    return {"elasticity_tensor": out}


def expansion(doc, table) -> dict:
    """``linear_expansion_coefficient`` per region: scalars, or six components (engineering shear) for every
    region when any is orthotropic."""
    materials = doc.si["materials"]
    key = "linear_expansion_coefficient"
    axes = region_axes(doc, table)
    if not axes:
        return {r: float(materials[m][key]) for r, m in table.items()}
    from galerkin.anisotropic_material import rotate_expansion_tensor
    out = {}
    for r, m in table.items():
        own = materials[m][RECORD][key] if r in axes else [materials[m][key]] * 3
        value = np.array([*(float(v) for v in own), 0.0, 0.0, 0.0])
        out[r] = rotate_expansion_tensor(linear_expansion_coefficient=value, orientation=axes[r]) if r in axes else value
    return out


def summary_entries(doc, table, directional=()) -> dict:
    """What a result with orthotropic regions, or ``directional`` ones (a property along the axes), adds to its
    summary: the axes used and, for a stiffness, the von Mises note."""
    orthotropic = orthotropic_regions(doc, table)
    turned = [r for r in table if r in orthotropic or r in directional]
    if not turned:
        return {}
    out = {"material_axes": axes_entry(region_axes(doc, table, turned))}
    return {**out, "von_mises_note": VON_MISES_NOTE} if orthotropic else out


def axes_entry(axes) -> dict:
    """The ``material_axes`` of a summary from {region: matrix}."""
    from .results_common import tagged_array
    return {r: {f"axis_{i + 1}": tagged_array(m[:, i], "material_axis") for i in range(3)}
            for r, m in axes.items()}


def shown_axes(doc, regions) -> dict:
    """{region: its given directions, or "global x, y, z"} for a text summary."""
    axes = next(iter(doc.si["physics"].values())).get("material_axes") or {}
    return {r: ({k: list(axes[r][k]) for k in ("axis_1", "axis_2")} if r in axes else "global x, y, z") for r in regions}


def conductivity_lines(doc) -> list:
    """The line a text summary adds for conductivities along the material axes (none without them)."""
    from . import thermal3d as t3
    turned = directional_regions(doc, t3._plan(doc).regions, CONDUCTIVITY)
    return [f"  regions with a thermal conductivity along the material axes: {shown_axes(doc, turned)}"] if turned else []


def text_lines(doc) -> list:
    """The lines a text summary adds for orthotropic materials (none without them)."""
    from . import thermal3d as t3
    names = orthotropic_regions(doc, t3._plan(doc).regions)
    if not names:
        return []
    return [f"  orthotropic regions, material axes: {shown_axes(doc, names)}", f"  {VON_MISES_NOTE}"]
