# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous sound absorbers and the absorption coefficient in the acoustic documents (``acoustics.pressure3d`` and
``acoustics.thermoviscous2d``): the keys ``porous_regions`` and ``absorption``, their checks and their results.

A porous region's material record holds the absorber's parameters; its ``porous_regions`` entry names the model that
reads them and the material of the gas in the pores. The materials are ``galerkin.porous_acoustics``'s."""
import math
import warnings

import numpy as np

from .diagnostics import DocumentError

MODELS = ("delany_bazley_miki", "johnson_champoux_allard")
#: what each model reads from the porous material, and from the gas besides its density and speed of sound
NEEDED = {"delany_bazley_miki": ("airflow_resistivity",),
          "johnson_champoux_allard": ("porosity", "airflow_resistivity", "tortuosity", "viscous_characteristic_length",
                                      "thermal_characteristic_length")}
OPTIONAL = {"delany_bazley_miki": (),
            "johnson_champoux_allard": ("static_thermal_permeability", "frame_mass_density")}
GAS_NEEDED = {"delany_bazley_miki": (),
              "johnson_champoux_allard": ("dynamic_viscosity", "thermal_conductivity", "specific_heat_capacity")}
#: of a frame that moves, besides its bulk density; the last two within these bounds
FRAME_PROPERTIES = ("youngs_modulus", "poisson_ratio", "mechanical_loss_factor")
FRAME_BOUNDS = {"poisson_ratio": 0.45, "mechanical_loss_factor": 1.0}
#: Pa; above it a warning asks whether the modulus is that of the solid, not that of the dry foam or fibre
LARGEST_FRAME_MODULUS = 1e8
FRAMES, MOUNTINGS = ("rigid", "limp", "moving"), ("bonded", "sliding")
PROPERTIES = NEEDED["johnson_champoux_allard"] + OPTIONAL["johnson_champoux_allard"]
#: the largest distance of the pressure (or, at a prescribed pressure, rho c times the normal velocity) on the absorption
#: boundary from its mean, over the incident wave's amplitude |p + rho c v| / 2 there
LARGEST_VARIATION = 1e-2
#: the first zero of J1 after 0: the first cut-on of a disc in axisymmetric sound
DISC_ROOT = 3.8317059702075125


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def note(doc, code, where, message, accept=None):
    """Add a warning once; ``accept`` is the {code: reason} of the object it belongs to (a porous region's own, or
    ``absorption``'s), which acknowledges it as a quantity's ``accept`` does."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    if not any((d.code, d.path, str(d.message)) == (code, where, message) for d in doc.diagnostics):
        found = Diagnostic(code, where, message)
        reason = (accept or {}).get(code)
        doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def accepted(doc, path, *keys):
    """The {code: reason} of the object at ``path`` + ``keys`` of the document as written (``accept`` is not resolved)."""
    at = doc.data
    for key in (*path.split("."), *keys):
        at = at.get(key) if isinstance(at, dict) else None
    return (at or {}).get("accept") if isinstance(at, dict) else None


# ----------------------------------------------------------------------------- slots

def slots(p, own_temperature):
    """The slots of both keys under the physics pattern ``p``; ``own_temperature``: the entry takes ambient_temperature."""
    e = f"{p}.porous_regions.*"
    at = {"pattern": f"{e}.ambient_temperature"}
    return [{"pattern": f"{p}.porous_regions", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": e, "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{e}.model", "kind": "enum", "values": list(MODELS), "required": True},
            {"pattern": f"{e}.gas", "kind": "string", "required": True},
            {"pattern": f"{e}.frame", "kind": "enum", "values": list(FRAMES)}, *_frame_slots(p, own_temperature),
            {**at, "kind": "quantity", "quantity": "ambient_temperature", "forms": ["QS", "AV"]} if own_temperature else
            {**at, "kind": "refused", "code": "E-CONTRACT", "message": "the physics entry's own ambient_temperature holds here too"},
            {"pattern": f"{e}.accept", "kind": "accept"},
            {"pattern": f"{p}.absorption", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.absorption.at", "kind": "string", "required": True},
            {"pattern": f"{p}.absorption.accept", "kind": "accept"}]


def _frame_slots(p, refused):
    """The slots of the mounting of a moving frame and of the sheets glued to it; ``refused`` in 3D."""
    if refused:
        return [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message":
                 "the 3D solver has no moving frame; planar acoustics.thermoviscous2d has"} for key in ("frame_mounting", "bonded_sheets")]
    return [{"pattern": f"{p}.frame_mounting", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.frame_mounting.*", "kind": "enum", "values": list(MOUNTINGS)},
            {"pattern": f"{p}.bonded_sheets", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.bonded_sheets.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.bonded_sheets.*.surface_mass_density", "kind": "quantity", "quantity": "surface_mass_density", "forms": ["QS", "AV"],
             "required": True}]


# ----------------------------------------------------------------------------- validation

def moving(p):
    """The porous regions whose frame moves."""
    return {region for region, entry in (p.get("porous_regions") or {}).items() if entry.get("frame") == "moving"}


def is_porous(record):
    return any(key in record for key in PROPERTIES)


def validate(doc, p, path, regions, frequencies, own_temperature):
    """Every check of ``porous_regions`` before meshing. ``regions`` {region: material} are the meshed ones."""
    records, entries = doc.si.get("materials") or {}, p.get("porous_regions") or {}
    for region, material in regions.items():
        if is_porous(records.get(material) or {}) and region not in entries:
            _refuse(f"region {region!r} holds the porous material {material!r}; name its model and gas in "
                    f"{path}.porous_regions.{region}", f"{path}.porous_regions", "E-KEY-MISSING")
    for region, entry in entries.items():
        where = f"{path}.porous_regions.{region}"
        if region not in regions:
            _refuse(f"{region!r} is not a region of the component (its regions: {', '.join(sorted(regions))})", where,
                    "E-SELECTION-UNKNOWN")
        if region in (p.get("narrow_ducts") or {}):
            _refuse(f"region {region!r} is also in narrow_ducts; a region holds one fluid", where)
        model, material, gas = entry["model"], regions[region], entry["gas"]
        record, at = records.get(material) or {}, f"materials.{material}"
        for key in ("mass_density", "speed_of_sound"):
            if key in record:
                _refuse(f"{material!r} is a porous material; the bulk density of its frame is frame_mass_density, and the "
                        f"{key} of the gas in its pores comes from {where}.gas", f"{at}.{key}")
        for key in NEEDED[model]:
            if key not in record:
                _refuse(f"the model {model} needs {key}", f"{at}.{key}", "E-PROPERTY-MISSING")
        for key in PROPERTIES:
            if key not in record:
                continue
            value = record[key]
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                _refuse("takes one constant value", f"{at}.{key}")
            if not (value > 0 and math.isfinite(value)) or key == "porosity" and value > 1 or key == "tortuosity" and value < 1:
                _refuse("above 0 and at most 1" if key == "porosity" else "at least 1" if key == "tortuosity" else
                        "finite and above 0", f"{at}.{key}", "E-DOMAIN")
            if key not in NEEDED[model] + OPTIONAL[model]:
                note(doc, "I-UNUSED-PROPERTY", f"{at}.{key}", f"the model {model} of region {region!r} does not read {key}")
        _check_frame(doc, entry, region, record, at, where, own_temperature)
        if gas not in records:
            _refuse(f"{gas!r} is not a name of materials", f"{where}.gas", "E-MATERIAL-UNKNOWN")
        if is_porous(records[gas]):
            _refuse(f"{gas!r} is itself a porous material; name the gas in the pores", f"{where}.gas")
        for key in ("mass_density", "speed_of_sound") + GAS_NEEDED[model]:
            value = records[gas].get(key)
            if value is None:
                _refuse(f"the model {model} of region {region!r} needs the gas's {key}", f"materials.{gas}.{key}",
                        "E-PROPERTY-MISSING")
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not (value > 0 and math.isfinite(value)):
                _refuse("one constant value above 0", f"materials.{gas}.{key}", "E-DOMAIN")
        if own_temperature and GAS_NEEDED[model]:
            t0 = entry.get("ambient_temperature")
            if t0 is None:
                _refuse(f"the model {model} needs it", f"{where}.ambient_temperature", "E-KEY-MISSING")
            if not (float(t0) > 0 and math.isfinite(float(t0))):
                _refuse("finite and above 0", f"{where}.ambient_temperature", "E-DOMAIN")
        _check_range(doc, p, path, region, regions, frequencies)


def _check_frame(doc, entry, region, record, at, where, solid):
    """The ``frame`` of an entry against its material; ``solid``: a 3D document, whose engine has no moving frame."""
    frame = entry.get("frame")
    if frame in ("limp", "moving") and entry["model"] == MODELS[0]:
        _refuse(f"{MODELS[0]} knows the flow resistivity alone; a frame that moves needs {MODELS[1]}", f"{where}.frame")
    if frame == "moving" and solid:
        _refuse("the 3D solver has no moving frame; planar acoustics.thermoviscous2d has", f"{where}.frame")
    for key in {"limp": ("frame_mass_density",), "moving": ("frame_mass_density", *FRAME_PROPERTIES)}.get(frame, ()):
        if key not in record:
            _refuse(f'"frame": "{frame}" of region {region!r} needs {key}', f"{at}.{key}", "E-PROPERTY-MISSING")
    if frame == "rigid" and "frame_mass_density" in record:
        note(doc, "I-UNUSED-PROPERTY", f"{at}.frame_mass_density", f"the rigid frame of region {region!r} does not read frame_mass_density")
    for key in FRAME_PROPERTIES:
        if key in record and frame != "moving":
            note(doc, "I-UNUSED-PROPERTY", f"{at}.{key}", f'the frame of region {region!r} does not read {key}; a frame with stiffness is "frame": "moving"')
        elif key in record:
            value, most = record[key], FRAME_BOUNDS.get(key)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                _refuse("takes one constant value", f"{at}.{key}")
            if not math.isfinite(value) or (value <= 0 if most is None else not 0 <= value <= most):
                _refuse("finite and above 0" if most is None else f"within 0 to {most:g}", f"{at}.{key}", "E-DOMAIN")
    if frame == "moving":
        value = record["youngs_modulus"]
        if value > LARGEST_FRAME_MODULUS:
            note(doc, "W-POROUS-RANGE", where, f"youngs_modulus of {at.split('.', 1)[1]!r}, {value:.3g} Pa, is that of a solid; a moving frame takes the modulus of the dry foam or "
                 "fibre as a whole, usually 10^4 to 10^6 Pa", accepted(doc, where.rsplit(".", 2)[0], "porous_regions", region))


def _check_range(doc, p, path, region, regions, frequencies):
    from galerkin.porous_acoustics import PorousMaterialWarning
    where, fluid = f"{path}.porous_regions.{region}", gas_of(doc, p, region)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", PorousMaterialWarning)
        try:
            made = material(doc, p, region, regions[region])
        except ValueError as exc:
            _refuse(str(exc), where, "E-DOMAIN")
        said = [str(w.message) for w in caught]
    if region in moving(p):
        if made.frame_mass_density < fluid["mass_density"]:
            _refuse(f"{made.frame_mass_density:.3g} kg/m^3 is below the gas's {fluid['mass_density']:.3g} kg/m^3", f"materials.{regions[region]}.frame_mass_density",
                    "E-DOMAIN")
        made = made.absorber
    for f in frequencies:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", PorousMaterialWarning)
            try:
                made.effective_fluid(frequency=f, **fluid)
            except ValueError as exc:
                _refuse(f"at {f:.6g} Hz: {exc}", where, "E-DOMAIN")
        texts = [str(w.message) for w in caught]
        said += [f"at {f:.6g} Hz: {text}" if text.startswith("frequency") else text for text in texts]
    for message in said:
        note(doc, "W-POROUS-RANGE", where, message, accepted(doc, path, "porous_regions", region))


def gas_of(doc, p, region):
    record = doc.si["materials"][p["porous_regions"][region]["gas"]]
    return {key: float(record[key]) for key in ("mass_density", "speed_of_sound")}


def material(doc, p, region, name):
    """The ``galerkin.porous_acoustics`` material of a porous region whose material record is ``name``."""
    from galerkin import porous_acoustics as engine
    entry, records = p["porous_regions"][region], doc.si["materials"]
    model, record = entry["model"], records[name]
    values = {key: float(record[key]) for key in NEEDED[model] + OPTIONAL[model] if key in record}
    if model == MODELS[0]:
        return engine.DelanyBazleyMiki(**values)
    gas = {key: float(records[entry["gas"]][key]) for key in GAS_NEEDED[model]}
    t0 = entry["ambient_temperature"] if "ambient_temperature" in entry else p["ambient_temperature"]
    frame = entry.get("frame")
    density = values.pop("frame_mass_density") if frame in ("rigid", "moving") and "frame_mass_density" in values else None
    pores = engine.JohnsonChampouxAllard(**values, **gas, ambient_temperature=float(t0))
    if frame != "moving":
        return pores
    return engine.MovingFrame(absorber=pores, frame_mass_density=density, **{key: float(record[key]) for key in FRAME_PROPERTIES})


def materials(doc, p, regions):
    """``{region: material}`` of the document's porous regions."""
    from galerkin.porous_acoustics import PorousMaterialWarning
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)               # ``validate`` has noted them
        return {region: material(doc, p, region, regions[region]) for region in p.get("porous_regions") or {}}


# ----------------------------------------------------------------------------- after meshing

def _fluid(doc, p, regions, region, f):
    from galerkin.porous_acoustics import PorousMaterialWarning
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        made = material(doc, p, region, regions[region])
        return getattr(made, "absorber", made).effective_fluid(frequency=f, **gas_of(doc, p, region))


def named(cell_regions, region_names, wanted):
    """Which elements lie in a region with one of the names ``wanted``; several regions may share a name."""
    return np.isin(cell_regions, [i for i, name in enumerate(region_names) if name in wanted])


def check_mesh(doc, p, regions, nodes, cells, cell_regions, region_names, frequencies, order):
    """``W-POROUS-MESH`` where a porous region's longest element edge is too long for the wave in the material at the
    highest frequency. ``cells`` are triangles or tetrahedra of elements of ``order``."""
    from galerkin.porous_acoustics import LARGEST_MATERIAL_STEP, frame_wavenumber
    f, limit = max(frequencies), LARGEST_MATERIAL_STEP[order]
    for region in p.get("porous_regions") or {}:
        q = np.asarray(nodes)[np.asarray(cells)[named(cell_regions, region_names, (region,))]]
        if not len(q):
            continue
        n = q.shape[1]
        step = max(float(np.linalg.norm(q[:, i] - q[:, j], axis=1).max()) for i in range(n) for j in range(i))
        rho, bulk = _fluid(doc, p, regions, region, f)
        k, wave = abs(2 * np.pi * f * np.sqrt(rho / bulk)), "the material"
        if region in moving(p):
            made = materials(doc, p, regions)[region]
            k, wave = frame_wavenumber(made, f, **gas_of(doc, p, region)), f"the slowest wave in its moving frame (youngs_modulus {made.youngs_modulus:.4g} Pa)"
        if k * step > limit * (1 + 1e-9):
            note(doc, "W-POROUS-MESH", "mesh.element_size", accept=accepted(doc, f"physics.{next(iter(doc.data['physics']))}", "porous_regions", region),
                 message=
                 f"at {f:.6g} Hz the longest element edge in the porous region {region!r}, {step * 1e3:.3g} mm, is {k * step:.3g} times "
                 f"1/|k| of {wave} (at most {limit:g}): use elements with edges of at most {limit / k * 1e3:.3g} mm there")


def check_walls(doc, p, path, sides, cells, cell_regions, region_names):
    """``W-POROUS-FRAME`` where a boundary with a velocity lies on a porous region. ``sides`` {boundary: its node numbers}."""
    from galerkin.porous_acoustics import lies_on, moving_wall_text
    for region in set(p.get("porous_regions") or {}) - moving(p):
        own = np.asarray(cells)[named(cell_regions, region_names, (region,))]
        for tag, v in (p.get("outward_normal_velocity") or {}).items():
            if float(np.real(v)) != 0 and len(own) and lies_on(sides[tag], own):
                note(doc, "W-POROUS-FRAME", f"{path}.porous_regions.{region}", f"outward_normal_velocity.{tag}: {moving_wall_text(region)}",
                     accepted(doc, path, "porous_regions", region))


def summary(doc, p, regions, frequencies):
    """Per porous region: its model, gas and material, and the effective density and bulk modulus per frequency."""
    from . import results_common
    vo, out = results_common.value_object, {}
    for region, entry in (p.get("porous_regions") or {}).items():
        rows = []
        for j, f in enumerate(frequencies):
            rho, bulk = _fluid(doc, p, regions, region, float(f))
            rows.append({"index": j + 1, "frequency": vo(float(f), "frequency"),
                         "mass_density": {"re": rho.real, "im": rho.imag, "unit": "kg/m^3"},
                         "bulk_modulus": {"re": bulk.real, "im": bulk.imag, "unit": "Pa"}})
        out[region] = {"model": entry["model"], "gas": entry["gas"], "material": regions[region]}
        if "ambient_temperature" in entry:
            out[region]["ambient_temperature"] = vo(float(entry["ambient_temperature"]), "ambient_temperature")
        if "frame" in entry:
            out[region]["frame"] = entry["frame"]
        if entry.get("frame") == "moving":
            record = doc.si["materials"][regions[region]]
            out[region].update({key: vo(float(record[key]), key) for key in ("frame_mass_density", *FRAME_PROPERTIES)})
        out[region]["effective_fluid"] = rows
    return out


# ----------------------------------------------------------------------------- the absorption coefficient

#: the conditions that drive sound into the gas when nonzero
DRIVES = ("prescribed_acoustic_pressure", "outward_normal_velocity")


def validate_absorption(p, path, keys):
    """The boundary of ``absorption`` carries a nonzero drive of ``keys``, and no other boundary drives: the
    coefficient 1 - |R|^2 reads the wave reflected back to the one source, so a second source changes it without a
    trace (in the shipped tube, 1 mm/s more at the far end gives 0.660 for 0.207 at 500 Hz; -1 mm/s gives -1.08 at
    2000 Hz)."""
    if p.get("absorption") is None:
        return
    at = p["absorption"]["at"]
    value = next((p[key][at] for key in keys if at in (p.get(key) or {})), None)
    if value is None or float(np.real(value)) == 0:
        _refuse(f"{at!r} has to carry a nonzero {' or '.join(keys)}"
                + ("; the 3D engine does not report the flow through a pressure boundary" if len(keys) == 1 else ""),
                f"{path}.absorption.at")
    others = sorted(f"{key}.{name}" for key in DRIVES for name, v in (p.get(key) or {}).items()
                    if name != at and complex(v) != 0)
    if others:
        _refuse(f"{at!r} has to be the only source for the sound_absorption_coefficient, but {', '.join(others)} also "
                "drives: the wave coming back to it would carry their sound too. Make the other drives zero, or "
                "drop absorption", f"{path}.absorption.at")


def absorption(doc, path, at, frequencies, pressures, mean, velocity, impedance, cut_on, velocities=None):
    """[coefficient or None] per frequency: 1 - |R|^2 with R = (z - rho c)/(z + rho c), z = mean p over the mean velocity
    into the gas. ``pressures`` (F, B) on the boundary; None, with a note, where they are not uniform. A boundary
    driven by a prescribed pressure has a uniform pressure by definition, so its caller gives ``velocities`` (F, Q),
    the normal velocity into the gas at points along it, and those are checked instead."""
    out = []
    held = velocities is not None
    for j, (f, p, m, v) in enumerate(zip(frequencies, pressures, mean, velocity)):
        # over the incident wave's amplitude |p + rho c v| / 2 (v into the gas), not the mean: at a node of the standing
        # wave the mean is near zero although the wave is plane
        incident = max(abs(m + impedance * v) / 2, np.finfo(float).tiny)
        values, centre, scale = (velocities[j], v, impedance) if held else (p, m, 1.0)
        spread = float(scale * np.abs(values - centre).max() / incident)
        if f > cut_on:
            note(doc, "W-ABSORPTION-PLANE-WAVE", f"{path}.absorption", accept=accepted(doc, path, "absorption"), message=
                 f"at {f:.6g} Hz, above the first cut-on of {at!r}, {cut_on:.6g} Hz, a second wave can travel there: "
                 "sound_absorption_coefficient assumes a plane one")
        if spread > LARGEST_VARIATION:
            note(doc, "W-ABSORPTION-PLANE-WAVE", f"{path}.absorption", accept=accepted(doc, path, "absorption"), message=
                 f"at {f:.6g} Hz the {'normal velocity' if held else 'pressure'} on {at!r} differs from its mean by up to "
                 f"{100 * spread:.3g} % of the incident wave's, so " + (
                     "the sound there is not a plane wave, or the mesh is too coarse for the velocity there, and no sound_absorption_coefficient is "
                     "given: move the boundary away from the absorber, refine the mesh, or drive it with outward_normal_velocity" if held else
                     "the sound there is not a plane wave and no sound_absorption_coefficient is given: move the boundary away from the absorber"))
            out.append(None)
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            r = 1.0 if v == 0 else (m / v - impedance) / (m / v + impedance)
        out.append(float(1 - abs(r) ** 2))
    return out


def planar_cut_on(points, radius_axis, speed):
    """The first cut-on (Hz) of a straight boundary with end ``points`` (2, 2); ``radius_axis``: its coordinates are (r, z)."""
    width = float(np.linalg.norm(points[1] - points[0]))
    if radius_axis and min(points[:, 0]) <= 1e-9 * max(points[:, 0]):
        return DISC_ROOT * speed / (2 * np.pi * width)
    return speed / (2 * width)


def _halved(points, tri):
    """Every triangle cut into four at the midpoints of its edges."""
    pairs = np.sort(np.stack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]], axis=1).reshape(-1, 2), axis=1)
    edges, number = np.unique(pairs, axis=0, return_inverse=True)
    a, b, c = (len(points) + number.reshape(-1, 3)).T
    new = np.concatenate([np.stack(x, axis=1) for x in ((tri[:, 0], a, c), (a, tri[:, 1], b), (c, b, tri[:, 2]), (a, b, c))])
    return np.concatenate([points, points[edges].mean(axis=1)]), new


def face_cut_on(nodes, faces, speed):
    """The first cut-on (Hz) of a flat face with rigid walls, linear elements on its triangles cut twice; None when
    ``faces`` are not flat or not in one piece."""
    from scipy.linalg import eigh
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import eigsh
    from .physics_em_modes2d import _arpack_rng
    used, tri = np.unique(faces, return_inverse=True)
    q, tri = np.asarray(nodes)[used], tri.reshape(-1, 3)
    for _ in range(2):
        q, tri = _halved(q, tri)
    d1, d2 = q[tri[:, 1]] - q[tri[:, 0]], q[tri[:, 2]] - q[tri[:, 0]]
    cross = np.cross(d1, d2)
    twice = np.linalg.norm(cross, axis=1)
    normal = cross[0] / twice[0]
    if np.abs((q - q[0]) @ normal).max() > 1e-6 * np.ptp(q, axis=0).max():
        return None
    n = len(q)
    assemble = lambda local: csr_matrix((local.ravel(), (np.repeat(tri, 3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel())), (n, n))
    e = np.stack([q[tri[:, 2]] - q[tri[:, 1]], q[tri[:, 0]] - q[tri[:, 2]], q[tri[:, 1]] - q[tri[:, 0]]], axis=1)
    stiff = assemble(np.einsum("tid,tjd->tij", e, e) / (2 * twice)[:, None, None])
    mass = assemble((twice / 24)[:, None, None] * (np.ones((3, 3)) + np.eye(3)))
    if connected_components(mass, directed=False)[0] != 1:
        return None
    if n <= 600:
        value = eigh(stiff.toarray(), mass.toarray(), eigvals_only=True, subset_by_index=[1, 1])[0]
    else:
        shift = -1.0 / np.ptp(q, axis=0).max() ** 2
        value = np.sort(eigsh(stiff.tocsc(), k=2, M=mass.tocsc(), sigma=shift, return_eigenvectors=False,
                              **_arpack_rng("eigsh")))[1]
    return float(speed * np.sqrt(value) / (2 * np.pi))
