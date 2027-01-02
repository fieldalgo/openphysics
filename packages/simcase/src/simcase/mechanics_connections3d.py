# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``bolts``, ``joints`` and ``connections`` of the 3D solid kinds (``mechanics3d``).

- ``bolts`` ({name: {"between": [region, region], "axial_force" | "adjustment"}}) cut a bolt along the plane two of its
  regions share and tighten it there. A bolt given by its ``axial_force`` is tightened in a solve without loads and
  locked at the adjustment it needed for the solve with them.
- ``joints`` ({name: {"between": [region, region], "friction_coefficient"}}) report the force and the largest normal stress
  across the plane two regions share. They change no bit of the solution: regions that touch are bonded, and there is no contact.
- ``connections`` hold ``links`` (rigid or distributing, from outer faces to a point), ``springs`` between their points or
  to ground and, in ``mechanics.modes3d``, ``point_masses`` on them.

A document with bolts or connections is solved by ``galerkin.structural_connections3d``; docs/packages/simcase/
mechanics_connections3d.md holds the contract.
"""

from __future__ import annotations

import copy
import time
from dataclasses import dataclass, field

import numpy as np

from galerkin.mesh3d import OUTWARD_FACES

from . import anisotropic3d, mesh3d_hexahedra, mesh_file, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError, acknowledge
from .split_regions import split_regions

#: the keys that need ``galerkin.structural_connections3d``
KEYS = ("bolts", "connections")
LINK_TYPES = ("rigid", "distributing")
POINT_COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
GROUND = "ground"
STIFFNESSES = ("translational_spring_stiffness", "rotational_spring_stiffness")
#: a spring on a distributing link fills (3 n)^2 entries for its n face nodes: 9 million here
MAXIMUM_SPREAD_NODES = 1000
#: a joint's normal stress above this part of the body's largest stress component is tension, below it is rounding
TENSION_TOLERANCE = 1e-9
#: a plane: the largest distance of its nodes from it, by the size of the face, and 1 - cos of its triangles' normals
PLANE_TOLERANCE = 1e-8
OPENS = "W-JOINT-OPENS"
PUSHES = "W-BOLT-PUSHES"
LOCKING = "W-P1-LOCKING"
SLIPS = "W-JOINT-SLIPS"
#: the friction a bolted joint is held to when it names none, a common value of dry steel: chosen, not measured
USUAL_FRICTION = 0.2
#: estimated computed over true stiffness-limited motion below which the run says so: the bolts' adjustment, and what the
#: loads move (galerkin.stress_recovery). Chosen on 200 documents, judged on others (the page)
LEAST_ADJUSTMENT, LEAST_MOTION = 0.95, 0.95
#: the estimated error of a loaded point's displacement above which the run says so, over the displacement; and the part of the largest
#: displacement below which a point rests
MOST_POINT_ERROR, ROUNDED = 0.05, 1e-6
UNCHECKED = "I-JOINT-UNCHECKED"
NO_ORDER = ("the order in which bolts are tightened makes no difference here: the problem is linear and every bolt ends "
            "at its axial_force; leave the key out")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def uses(p) -> bool:
    """Whether a physics entry has bolts or connections."""
    return any(p.get(key) for key in KEYS)


# ----------------------------------------------------------------------------- slots

def slots(p, static) -> list:
    """The rows of the physics pattern ``p``: every key when ``static``, else ``connections`` without loads."""
    def row(key, kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, **extra}

    def obj(key, **extra):
        return row(key, "structural", forms=["OBJECT"], **extra)

    def names(key, item, **extra):
        return [row(key, "structural", forms=["LIST"], required=True), row(f"{key}[]", item, **extra)]

    def q(key, quantity, *forms, **extra):
        return row(key, "quantity", quantity=quantity, forms=list(forms), **extra)

    def refused(key, message, code="E-CONTRACT"):
        return row(key, "refused", code=code, message=message)

    link, spring, mass = "connections.links.*", "connections.springs.*", "connections.point_masses"
    out = [obj("connections"), obj("connections.links"), obj(link),
           row(f"{link}.type", "enum", values=list(LINK_TYPES), required=True),
           *names(f"{link}.boundaries", "string"),
           q(f"{link}.position", "position", "SL", "TA", required=True),
           row(f"{link}.held", "structural", forms=["LIST"]),
           row(f"{link}.held[]", "enum", values=list(POINT_COMPONENTS)),
           refused(f"{link}.prescribed_displacement", "a link's point does not take a given motion; held lists the "
                   "components that stay at zero"),
           obj("connections.springs"), obj(spring), *names(f"{spring}.between", "string"),
           *(q(f"{spring}.{name}", name, "SL") for name in STIFFNESSES),
           q(f"{spring}.position", "position", "SL", "TA"),
           refused(f"{spring}.axes", "a spring acts along x, y and z; other axes are not taken"),
           refused("connections.bonded_interfaces", "regions that touch are bonded already; joints report the force "
                   "between two of them")]
    if static:
        out += [q(f"{link}.force", "force", "SL", "TA"), q(f"{link}.moment", "moment", "SL", "TA"),
                refused(mass, "a static solve has no inertia; point_masses belong to mechanics.modes3d. Give a weight as "
                        "the force of its link"),
                obj("bolts"), obj("bolts.*"), *names("bolts.*.between", "string"),
                q("bolts.*.axial_force", "axial_force", "QS", "AV"), q("bolts.*.adjustment", "adjustment", "QS", "AV"),
                *(refused(key, NO_ORDER) for key in ("bolts.*.order", "bolts.*.tightening_sequence", "tightening_sequence")),
                obj("joints"), obj("joints.*"), *names("joints.*.between", "string"),
                q("joints.*.friction_coefficient", "friction_coefficient", "BD")]
    else:
        no_load = "natural frequencies are those of the unloaded structure; a load's effect on them is not solved"
        out += [obj(mass), obj(f"{mass}.*"), q(f"{mass}.*.mass", "mass", "QS", "AV", required=True),
                q(f"{mass}.*.rotational_inertia", "rotational_inertia", "TA"),
                refused(f"{link}.force", no_load), refused(f"{link}.moment", no_load),
                refused("bolts", "a bolt's preload does not change the frequencies here (no stress stiffening), and "
                        "regions that touch are bonded already, which is a tightened bolt; leave bolts out",
                        "E-KEY-UNKNOWN"),
                refused("joints", "a joint reports the force of a static solve; use mechanics.elasticity3d",
                        "E-KEY-UNKNOWN")]
    return out


# ----------------------------------------------------------------------------- validation

def link_boundaries(p) -> list:
    """The boundary names of all links, in document order."""
    links = (p.get("connections") or {}).get("links") or {}
    return [name for link in links.values() for name in link["boundaries"]]


def holds(p) -> bool:
    """Whether a connection holds something against ground: a held component or a spring to ground."""
    given = p.get("connections") or {}
    return (any(link.get("held") for link in (given.get("links") or {}).values())
            or any(GROUND in spring["between"] for spring in (given.get("springs") or {}).values()))


def _three(value, path, name):
    if len(value) != 3:
        _refuse(f"{name} is a global [x, y, z] vector of three entries", path, "E-VALUE-FORM")


def _check_pair(pair, where, plan, comp, taken, label):
    if len(pair) != 2 or pair[0] == pair[1]:
        _refuse("give two different regions: [region, region]", where, "E-VALUE-FORM" if len(pair) != 2 else "E-CONTRACT")
    for i, region in enumerate(pair):
        if region not in plan.regions:
            hint = (" (layers of one material are one region; to separate them, give the material twice under two names, "
                    "or use box features)" if any(f.type == "layers" for f in comp.features) else "")
            _refuse(f"no region of that name; expected one of {t3.plain(sorted(plan.regions))}{hint}", f"{where}[{i}]",
                    "E-SELECTION-UNKNOWN")
    other = taken.setdefault(frozenset(pair), label)
    if other != label:
        _refuse(f"{other} lies between the same two regions; one entry holds their whole interface", where)


def validate(doc, plan, comp, p, path, check_name) -> None:
    """Every refusal that needs no mesh. ``check_name`` is ``mechanics3d._check_name``."""
    if mesh3d_hexahedra.wanted(doc.si) and (uses(p) or p.get("joints")):
        given = t3.plain(key for key in ("bolts", "joints", "connections") if p.get(key))
        _refuse(f"a document with {given} is solved on tetrahedra; leave out mesh.element_type", "mesh.element_type")
    if p.get("element_order") == 2 and uses(p) and p["type"] != "mechanics.modes3d":
        given = t3.plain(key for key in KEYS if p.get(key))
        _refuse(f"{path}.element_order: a document with {given} is solved on linear tetrahedra; leave out element_order",
                f"{path}.element_order")
    if p.get("preconditioner") is not None and uses(p):
        given = t3.plain(key for key in KEYS if p.get(key))
        _refuse(f"{path}.preconditioner: the solve of a document with {given} takes none; leave it out", f"{path}.preconditioner")
    materials = doc.si["materials"]
    for region, name in plan.regions.items() if uses(p) else ():
        if anisotropic3d.RECORD in materials.get(name, {}):
            _refuse(f"region {region!r} is orthotropic; a document with {t3.plain(k for k in KEYS if p.get(k))} takes "
                    "youngs_modulus and poisson_ratio only", f"materials.{name}.{anisotropic3d.RECORD}")
    taken = {}
    for name, bolt in (p.get("bolts") or {}).items():
        where = f"{path}.bolts.{name}"
        _check_pair(bolt["between"], f"{where}.between", plan, comp, taken, f"bolt {name}")
        given = [key for key in ("axial_force", "adjustment") if bolt.get(key) is not None]
        if len(given) != 1:
            _refuse("give axial_force (to tighten the bolt) or adjustment (to lock it where an earlier run left it)"
                    + (", not both" if given else ""), where)
        if given == ["axial_force"] and bolt["axial_force"] < 0:
            _refuse("a bolt is tightened in tension: axial_force must not be negative", f"{where}.axial_force", "E-DOMAIN")
    for name, joint in (p.get("joints") or {}).items():
        _check_pair(joint["between"], f"{path}.joints.{name}.between", plan, comp, taken, f"joint {name}")
        if joint.get("friction_coefficient") is not None and not joint["friction_coefficient"] > 0:
            _refuse("must be positive", f"{path}.joints.{name}.friction_coefficient", "E-DOMAIN")
    _validate_connections(p.get("connections") or {}, plan, comp, f"{path}.connections", check_name)
    if p.get("bolts") and not p.get("joints"):
        from physmat.units import Diagnostic
        found = Diagnostic(UNCHECKED, f"{path}.bolts", "no joints are given: the run reports no force between the parts "
                           "these bolts clamp, and warns only about faces across a bolt that lead from its head to its nut")
        if not any(d.code == found.code for d in doc.diagnostics):
            doc.diagnostics.append(found)


def _validate_connections(given, plan, comp, path, check_name):
    from galerkin.structural_connections3d import PointMass
    links = given.get("links") or {}
    if given and not links:
        _refuse("springs and point_masses act on the points of links; give at least one link", f"{path}.links",
                "E-KEY-MISSING")
    for name, link in links.items():
        where = f"{path}.links.{name}"
        if name == GROUND:
            _refuse("ground is the fixed end of a spring; give the link another name", where)
        if not link["boundaries"]:
            _refuse("give at least one outer face", f"{where}.boundaries", "E-VALUE-FORM")
        for i, boundary in enumerate(link["boundaries"]):
            check_name(plan, comp, boundary, f"{where}.boundaries[{i}]", "A link")
        for key in ("position", "force", "moment"):
            if link.get(key) is not None:
                _three(link[key], f"{where}.{key}", key)
        held = link.get("held")
        if held is not None:
            if link["type"] == "distributing":
                _refuse("the point of a distributing link follows its faces and cannot be held; use a spring to ground "
                        "or a rigid link", f"{where}.held")
            if len(set(held)) != len(held):
                _refuse("names a component twice", f"{where}.held")
            loads = [*(link.get("force") or (0, 0, 0)), *(link.get("moment") or (0, 0, 0))]
            for component in held:
                i = POINT_COMPONENTS.index(component)
                if loads[i] != 0:
                    key = "force" if i < 3 else "moment"
                    _refuse(f"loads the {'xyz'[i % 3]} component, which held keeps at zero ({component}): the load would "
                            "go into the hold and change nothing", f"{where}.{key}")
    for name, spring in (given.get("springs") or {}).items():
        where, ends = f"{path}.springs.{name}", spring["between"]
        if len(ends) != 2:
            _refuse('a spring joins two links, or a link and "ground"', f"{where}.between", "E-VALUE-FORM")
        for i, end in enumerate(ends):
            if end != GROUND and end not in links:
                _refuse(f'no link of that name; expected one of {t3.plain(sorted(links))}, or "ground"',
                        f"{where}.between[{i}]", "E-SELECTION-UNKNOWN")
        if ends[0] == ends[1]:
            _refuse('a spring joins two different links, or a link and "ground"', f"{where}.between")
        for key in STIFFNESSES:
            if spring.get(key) is not None:
                _three(spring[key], f"{where}.{key}", key)
        if not any(value > 0 for key in STIFFNESSES for value in spring.get(key) or ()):
            _refuse(f"give {' or '.join(STIFFNESSES)} with a positive entry", where)
        if spring.get("position") is not None:
            _three(spring["position"], f"{where}.position", "position")
    for name, body in (given.get("point_masses") or {}).items():
        where = f"{path}.point_masses.{name}"
        if name not in links:
            _refuse(f"no link of that name; expected one of {t3.plain(sorted(links))}", where, "E-SELECTION-UNKNOWN")
        try:
            PointMass(mass=body["mass"], rotational_inertia=body.get("rotational_inertia"))
        except ValueError as exc:
            _refuse(str(exc), f"{where}.rotational_inertia", "E-DOMAIN")


# ----------------------------------------------------------------------------- the model on a mesh

@dataclass
class Model:
    """A document's connections on a mesh. ``mesh`` is what the engine solves on: the bonded mesh, or its split copy with
    two nodes at every node of a bolt section. ``fixed`` and ``by_key`` are the supports in its numbers."""

    mesh: object
    split: object
    fixed: dict
    by_key: dict
    traction: dict | None
    bolts: dict = field(default_factory=dict)          # name: (tag, tag), the side a support holds along the axis last
    kwargs: dict = field(default_factory=dict)         # links, prescribed_points, springs, point_masses
    loads: dict = field(default_factory=dict)          # force, moment
    touched: np.ndarray = None                         # the nodes on which a connection acts
    missing: object = None                             # ``Missing`` of the solve

    def sections(self, p, adjustments=None):
        """The pretension sections: as the document gives them, or locked at ``adjustments`` ({name: m})."""
        from galerkin.structural_connections3d import PretensionSection
        out = {}
        for name, tags in self.bolts.items():
            bolt = p["bolts"][name]
            if adjustments is not None:
                out[name] = PretensionSection(tags, adjustment=adjustments[name])
            elif bolt.get("axial_force") is not None:
                out[name] = PretensionSection(tags, axial_force=float(bolt["axial_force"]))
            else:
                out[name] = PretensionSection(tags, adjustment=float(bolt["adjustment"]))
        return out


def side_tags(name, pair):
    """The solve mesh's tags of the two sides of a bolt's section."""
    return tuple(f"bolt:{name}:{region}" for region in pair)


def _plane_normal(mesh, faces):
    """The unit normal of the plane the triangles lie in, or None."""
    x = np.asarray(mesh.nodes, dtype=float)[faces]
    cross = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    total = cross.sum(axis=0)
    size = np.linalg.norm(total)
    if not size > 0.5 * np.linalg.norm(cross, axis=1).sum():
        return None
    normal = total / size
    points = x.reshape(-1, 3) - x[0, 0]
    flat = np.max(np.abs(points @ normal)) <= PLANE_TOLERANCE * np.max(np.abs(points))
    turned = cross @ normal / np.linalg.norm(cross, axis=1)
    return normal if flat and np.min(turned) > 1 - PLANE_TOLERANCE else None


def _split(p, mesh, path):
    """``(split, bolts, normals)``: the mesh with two sides at every bolt section, their tags and the planes' normals."""
    bolts = {name: side_tags(name, bolt["between"]) for name, bolt in (p.get("bolts") or {}).items()}
    if not bolts:
        return None, {}, {}
    pairs = {name: tuple(p["bolts"][name]["between"]) for name in bolts}
    try:
        split = split_regions(mesh, {pairs[name]: tags for name, tags in bolts.items()})
    except ValueError:
        for name, tags in bolts.items():                       # name the bolt whose regions do not meet
            try:
                split_regions(mesh, {pairs[name]: tags})
            except ValueError as exc:
                raise DocumentError(f"{exc}; a bolt needs two regions that touch in a face",
                                    path=f"{path}.bolts.{name}.between", code="E-CONTRACT") from exc
        raise
    normals, names, regions = {}, list(split.mesh.region_names), np.asarray(split.mesh.regions)
    for name, tags in bolts.items():
        at, pair = f"{path}.bolts.{name}.between", pairs[name]
        first, second = (split.mesh.tagged_faces[tag] for tag in tags)
        normals[name] = _plane_normal(split.mesh, first)
        if normals[name] is None:
            _refuse(f"{pair[0]} and {pair[1]} do not meet in one plane; a bolt is tightened across a plane", at)
        common = np.intersect1d(first, second)
        if common.size:
            beside = np.unique(regions[np.isin(split.mesh.tets, common).any(axis=1)])
            third = t3.plain([names[r] for r in beside if names[r] not in pair] or [pair[0]])
            _refuse(f"{third} is bonded to both {pair[0]} and {pair[1]} at the edge of this section, so the bolt cannot be "
                    "tightened there. Leave a gap around the bolt at its section.", at)
    return split, bolts, normals


def model(doc, mesh, built, axes, traction, load_mesh, size_limit, check_size, quadratic=None) -> Model:
    """The connections of ``doc`` on ``mesh``, every refusal that needs the mesh made. ``axes`` is {support: held
    components}; ``traction`` and ``load_mesh`` are ``mechanics3d._load_inputs``' result (None and ``mesh`` without
    loads); ``check_size(mesh, limit)`` refuses a mesh the engine cannot take. ``quadratic``: the ten-node mesh of ``mesh``
    at element_order 2, its size checked; the engine then solves on that of the returned model (no bolts there), whose
    ``fixed`` and ``by_key`` stay those of the vertices."""
    from galerkin.structural_connections3d import DistributingLink, PointMass, PointSpring, RigidLink
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    split, bolts, normals = _split(p, mesh, path)
    solve_mesh = load_mesh
    renumber = np.asarray if split is None else split.faces
    tagged = {tag: renumber(faces) for tag, faces in load_mesh.tagged_faces.items()}
    if split is not None:
        tagged.update({tag: split.mesh.tagged_faces[tag] for pair in bolts.values() for tag in pair})
        solve_mesh = split.mesh
    if quadratic is None:
        check_size(solve_mesh, size_limit)

    # one owner per node: a bolt section or a rigid link
    owner = {}

    def claim(nodes, label, at):
        other = next((owner[n] for n in nodes if n in owner), None)
        if other is not None:
            _refuse(f"{label} and {other} share nodes; each needs its own", at)
        owner.update(dict.fromkeys(nodes, label))

    touched = []
    for key, pair in bolts.items():
        nodes = np.unique(np.concatenate([tagged[tag].ravel() for tag in pair])).tolist()
        claim(nodes, f"bolt {key}", f"{path}.bolts.{key}.between")
        touched += nodes

    fixed, by_key = _supports(doc, mesh, built, split, axes)
    fixed, by_key, bolts = _free_doubles(solve_mesh, tagged, bolts, normals, fixed, by_key, path)

    given = p.get("connections") or {}
    springs = given.get("springs") or {}
    sprung = {end for spring in springs.values() for end in spring["between"]}
    faces_of, held, force, moment = {}, {}, {}, {}
    for key, link in (given.get("links") or {}).items():
        where = f"{path}.connections.links.{key}"
        chosen = []
        for i, boundary in enumerate(link["boundaries"]):
            faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
            if not len(faces):
                _refuse("selects no mesh face", f"{where}.boundaries[{i}]", "E-SELECTION-UNKNOWN")
            chosen.append(renumber(faces))
        faces_of[key] = np.concatenate(chosen)
        nodes = np.unique(faces_of[key])
        rigid = link["type"] == "rigid"
        if rigid:
            claim(nodes.tolist(), f"rigid link {key}", f"{where}.boundaries")
            clash = next((s for s, pairs in by_key.items() for n, _c in pairs if owner.get(n) == f"rigid link {key}"), None)
            if clash is not None:
                _refuse(f"support {clash!r} holds nodes of this rigid link, which move with its point; use held on the "
                        "link, a face that does not touch the support, or a distributing link", f"{where}.boundaries")
        elif any(owner.get(n, "").startswith("bolt") for n in nodes.tolist()):
            label = next(owner[n] for n in nodes.tolist() if owner.get(n, "").startswith("bolt"))
            _refuse(f"shares nodes with the section of {label}; choose a face away from it", f"{where}.boundaries")
        elif (key in sprung or quadratic is not None and key in (given.get("point_masses") or {})) and (spread := len(nodes) if quadratic is None else len(np.unique(quadratic.lift_faces(faces_of[key])))
                                ) > MAXIMUM_SPREAD_NODES:
            _refuse(f"the faces hold {spread:,} nodes; a distributing link with a spring{' or a point mass' if quadratic is not None else ''} takes at most "
                    f"{MAXIMUM_SPREAD_NODES:,}, because {'it' if quadratic is not None else 'the spring'} couples each of them with every other. Use a rigid link, "
                    "a smaller face or a larger mesh.element_size", f"{where}.boundaries", "E-MESH-COUNT")
        touched += nodes.tolist()
        held.update({(key, component): 0.0 for component in link.get("held") or ()})
        for load, out in (("force", force), ("moment", moment)):
            if link.get(load) is not None:
                out[key] = [float(v) for v in link[load]]

    def ends(spring):
        """The engine's order: a link first, None for ground."""
        first, second = spring["between"]
        return (second, None) if first == GROUND else (first, None if second == GROUND else second)

    records = {}
    for key, spring in springs.items():
        first, second = ends(spring)
        records[key] = PointSpring(first, second, position=spring.get("position"), **{
            q: [float(v) for v in spring.get(q) or (0.0, 0.0, 0.0)] for q in STIFFNESSES})
    masses = {key: PointMass(mass=float(body["mass"]), rotational_inertia=body.get("rotational_inertia"))
              for key, body in (given.get("point_masses") or {}).items()}
    tagged, names, traction = _shared_tags(tagged, faces_of, traction or {})
    links = {key: (RigidLink if link["type"] == "rigid" else DistributingLink)(
        names[key], position=[float(v) for v in link["position"]]) for key, link in (given.get("links") or {}).items()}
    if tagged.keys() != solve_mesh.tagged_faces.keys():
        solve_mesh = copy.copy(solve_mesh)
        solve_mesh.tagged_faces = tagged
        solve_mesh.boundary = {tag: np.unique(faces) for tag, faces in tagged.items()}
    if quadratic is not None:
        from galerkin import QuadraticMesh3D
        solve_mesh = quadratic if solve_mesh is mesh else QuadraticMesh3D(solve_mesh)
    kwargs = {"links": links or None, "prescribed_points": held or None, "springs": records or None}
    if masses:
        kwargs["point_masses"] = masses
    return Model(solve_mesh, split, fixed, by_key, traction or None, bolts, kwargs,
                 {"force": force or None, "moment": moment or None}, np.unique(np.array(touched, dtype=np.int64)))


def _shared_tags(tagged, faces_of, traction):
    """``(tags, {link: its tags}, traction)``: the face tags cut so that every link's faces are whole tags. galerkin tags an
    exterior face once, and a face can belong to a link, to another link and to a load."""
    links = list(faces_of)
    keys = {name: thermal3d_natural.face_keys(faces) for name, faces in faces_of.items()}
    out, names, loads = {}, {name: [] for name in links}, {}
    for tag, faces in tagged.items():
        member = [tuple(i for i, name in enumerate(links) if face in keys[name])
                  for face in map(tuple, np.sort(faces, axis=1).tolist())]
        groups = list(dict.fromkeys(member))
        for group in groups:
            part = tag if len(groups) == 1 else "|".join([tag, *(f"link:{links[i]}" for i in group)])
            out[part] = faces[[m == group for m in member]]
            for i in group:
                names[links[i]].append(part)
            if tag in traction:
                loads[part] = traction[tag]
    return out, {name: tuple(parts) for name, parts in names.items()}, loads


def _supports(doc, mesh, built, split, axes):
    """The held (node, component) pairs on the solve mesh, {pair: 0.0} and {support: pairs}, first support first."""
    owned, by_key = {}, {}
    for key, components in axes.items():
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        nodes = np.unique(faces if split is None else split.faces(faces)).tolist()
        by_key[key] = [(n, c) for n in nodes for c in components if (n, c) not in owned]
        owned.update(dict.fromkeys(by_key[key], key))
    return dict.fromkeys(sorted(owned), 0.0), by_key


def _free_doubles(mesh, tagged, bolts, normals, fixed, by_key, path):
    """Hold each tied displacement once. Across the axis the two sides of a bolt section move together, so a support that
    reaches both is given to the second. Along the axis they move apart by the adjustment: a support may hold one side,
    which the engine wants second."""
    x, drop, turned = np.asarray(mesh.nodes), set(), {}
    for name, pair in bolts.items():
        # the two copies of a node have its very coordinates
        sides = [nodes[np.lexsort(x[nodes].T)].tolist() for nodes in (np.unique(tagged[tag]) for tag in pair)]
        along = [c for c in range(3) if abs(normals[name][c]) >= 1e-14]
        held = [{(n, c) for n in side for c in along if (n, c) in fixed} for side in sides]
        if all(held):
            holder = next(key for key, pairs in by_key.items() if held[0].intersection(pairs))
            _refuse(f"support {holder!r} holds both sides of the section of bolt {name} along its axis, so the bolt "
                    "cannot be tightened there; put the section away from the support", f"{path}.bolts.{name}.between")
        turned[name] = pair[::-1] if held[0] else pair
        drop |= {(a, c) for a, b in zip(*sides) for c in range(3)
                 if c not in along and (a, c) in fixed and (b, c) in fixed}
    return ({k: v for k, v in fixed.items() if k not in drop},
            {key: [pair for pair in pairs if pair not in drop] for key, pairs in by_key.items()}, turned)


# ----------------------------------------------------------------------------- solving

def engine_refusal(exc, path, p, nonfinite) -> DocumentError:
    """The refusal of ``galerkin.structural_connections3d`` as a document's."""
    text = str(exc)
    if "unconstrained rigid-body modes" in text:
        advice = (" While a bolt is tightened, a part that only the bolt holds can slide along it: such a part needs a "
                  "support, or a joint that keeps it on its neighbour." if any(
                      bolt.get("axial_force") is not None for bolt in (p.get("bolts") or {}).values()) else "")
        return DocumentError(f"{path}.supports: {text}.{advice}", path=f"{path}.supports", code="E-CONTRACT")
    if "nonfinite" in text or "floating-point range" in text:
        return DocumentError(nonfinite, path=path, code="E-DOMAIN")
    if "mode_count must not exceed" in text:
        return DocumentError(f"{path}.{text}", path=f"{path}.mode_count", code="E-DOMAIN")
    return DocumentError(f"{path}: the solve with connections failed: {text}", path=path, code="E-CONTRACT")


def solve_static(doc, model, inputs, nonfinite):
    """``(tightened, loaded)``: the solve without loads that tightens the bolts (None when no bolt gives an axial force)
    and the one with the loads. Without loads a tightened document is solved once and both are that solution. ``model.missing`` gets
    what the mesh makes of them, while the factor is there: nothing keeps it."""
    from galerkin.kernels import solve_connected_keeping
    from galerkin.structural_connections3d import solve_connected_elasticity_3d
    name, p = next(iter(doc.si["physics"].items()))
    common = {"youngs_modulus": inputs["youngs_modulus"], "poisson_ratio": inputs["poisson_ratio"],
              "prescribed_displacement": model.fixed, **model.kwargs}
    loads = {"traction": model.traction, "body_force_density": inputs["body_force_density"], **model.loads}
    loaded = any(np.any(np.asarray(v, dtype=float)) for given in (loads["traction"], loads["force"], loads["moment"])
                 for v in (given or {}).values()) or np.any(np.asarray(loads["body_force_density"] or 0.0, dtype=float))
    tighten = any(bolt.get("axial_force") is not None for bolt in (p.get("bolts") or {}).values())
    first = system = None
    try:
        if tighten and loaded:
            first = solve_connected_elasticity_3d(model.mesh, pretension_sections=model.sections(p), **common)
        locked = None if first is None else {key: state.adjustment for key, state in first.pretension_sections.items()}
        solid, system = solve_connected_keeping(model.mesh, pretension_sections=model.sections(p, locked) or None,
                                                **common, **(loads if loaded or not tighten else {}))
        if tighten and not loaded:
            first = solid
        model.missing = judge_stiffness(p, system, first, solid)
    except ValueError as exc:
        raise engine_refusal(exc, f"physics.{name}", p, nonfinite) from exc
    finally:
        system = None                                          # a caller that holds the refusal holds this frame
    return first, solid


# ----------------------------------------------------------------------------- results

def interface(mesh, pair, at):
    """``(faces, first, second, normal)`` of the plane two regions share: its triangles, the tetrahedron on each side of
    them and the unit normal out of the first region."""
    tets, size = np.asarray(mesh.tets, dtype=np.int64), int(mesh.num_nodes)
    names, regions, sides = list(mesh.region_names), np.asarray(mesh.regions), []
    for region in pair:
        mine = np.flatnonzero(regions == names.index(region))
        slots = tets[mine][:, OUTWARD_FACES].reshape(-1, 3)
        low, middle, high = np.sort(slots, axis=1).T
        sides.append(((low*size + middle)*size + high, slots, np.repeat(mine, 4)))
    _, a, b = np.intersect1d(sides[0][0], sides[1][0], return_indices=True)
    # the faces inside a region occur twice there and never in the other one
    if not len(a):
        _refuse(f"regions {pair[0]} and {pair[1]} share no face; a joint needs two regions that touch in a face", at)
    faces = sides[0][1][a]
    normal = _plane_normal(mesh, faces)
    if normal is None:
        _refuse(f"{pair[0]} and {pair[1]} do not meet in one plane; a joint needs a plane", at)
    return faces, sides[0][2][a], sides[1][2][b], normal


def check_joints(p, mesh, path) -> None:
    """Refuse a joint whose regions do not meet in one plane of the mesh."""
    for name, joint in (p.get("joints") or {}).items():
        interface(mesh, joint["between"], f"{path}.joints.{name}.between")


def support_faces(doc, mesh, built, axes, model) -> list:
    """``[(faces, held components)]`` of the supports, in the numbers of the solved mesh."""
    renumber = np.asarray if model is None or model.split is None else model.split.faces
    return [(renumber(thermal3d_natural.selection_faces(doc, mesh, built, key)), components)
            for key, components in axes.items()]


def _normal_stress(stress, first, second, normal):
    """Pa: at each triangle of a plane, the larger normal stress of the tetrahedra on its two sides."""
    return np.max([np.einsum("i,tij,j->t", normal, stress[side], normal) for side in (first, second)], axis=0)


def _areas(corners):
    return np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2


def _tension(mesh, faces, first, second, normal, solid, tightened) -> dict:
    """What the stress says of a plane: ``maximum_normal_stress``, ``tensile_area_fraction`` (tension on either side) and
    ``opens``; and of the bolts alone ``tightened_tensile_area_fraction`` with ``opened_area_fraction``, the part in
    tension under the loads that was not in tension before them (both None without a ``tightened`` solution)."""
    def pulled(solution):
        stress = np.asarray(solution.stress, dtype=float)
        values = _normal_stress(stress, first, second, normal)
        return values, values > TENSION_TOLERANCE * float(np.abs(stress).max(initial=0.0))
    area = _areas(np.asarray(mesh.nodes, dtype=float)[faces])
    values, tensile = pulled(solid)
    before = None if tightened is None else pulled(tightened)[1]

    def part(chosen):
        return float(area[chosen].sum() / area.sum())
    return {"maximum_normal_stress": float(values.max()), "tensile_area_fraction": part(tensile),
            "opens": bool(tensile.any()),
            "tightened_tensile_area_fraction": None if before is None else part(before),
            "opened_area_fraction": None if before is None else part(tensile & ~before)}


def friction_needed(points, pressing, along) -> float:
    """The smallest friction coefficient with which a pressed plane can hold the forces ``along`` it (N, 2) at ``points`` (N, 2):
    no nodal friction above the coefficient times ``pressing`` (N,), not negative and with a positive sum.

    By the theorem of limit analysis it is the largest, over all rigid motions of the plane, of the power of the forces over
    the integral of pressing times speed. A motion without rotation gives force over pressing force."""
    points, pressing, along = (np.asarray(a, dtype=float) for a in (points, pressing, along))
    whole = along.sum(axis=0)
    arm = points - pressing @ points / pressing.sum()
    size = float(np.sqrt(pressing @ (arm**2).sum(axis=1) / pressing.sum()))
    if not size > 0:
        return float(np.linalg.norm(whole) / pressing.sum())
    arm = arm / size
    load = np.array([*whole, float(np.sum(arm[:, 0]*along[:, 1] - arm[:, 1]*along[:, 0]))])
    if not np.any(load):
        return 0.0
    shape = np.zeros((len(points), 2, 3))                        # nodal velocity from (vx, vy, rotation)
    shape[:, 0, 0] = shape[:, 1, 1] = 1.0
    shape[:, 0, 2], shape[:, 1, 2] = -arm[:, 1], arm[:, 0]
    used = pressing > 0
    shape, pressing = shape[used], pressing[used]
    best, weight = float(np.linalg.norm(whole) / pressing.sum()), pressing / 1.0
    for step in range(300):                                       # reweighted least squares: each motion is a lower bound
        motion = np.linalg.lstsq(np.einsum("n,nij,nik->jk", weight, shape, shape), load, rcond=1e-14)[0]
        speed = np.linalg.norm(shape @ motion, axis=1)
        now = float(load @ motion / (pressing @ speed))
        if now <= best*(1 + 1e-9) and step > 20:
            break
        best = max(best, now)
        weight = pressing / np.maximum(speed / speed.max(), 1e-9)
    return best


def joint_states(p, mesh, solid, held, traction=None, touched=(), tightened=None) -> dict:
    """Per joint ``normal_force`` (N, of the second region on the first, positive in tension), ``shear_force`` (N, along the
    plane, a size), ``twisting_moment`` (N m, a size, about the normal through the centre of pressure, or of the plane's nodes
    where nothing presses), ``required_friction_coefficient`` (``friction_needed``), ``unjudged`` (why there is no
    shear force, or None) and what ``_tension`` gives.

    The force on a region is what its tetrahedra carry at the nodes of the plane less the loads on them. A support along
    the normal (``held``, of ``support_faces``) adds a force nothing else gives, so the force is taken from the region that
    has none there. It is None where both have one, or where a link (``touched``) or a third region acts on the plane."""
    if not p.get("joints"):
        return {}
    x = np.asarray(mesh.nodes, dtype=float)
    tets, stress = np.asarray(mesh.tets, dtype=np.int64), np.asarray(solid.stress, dtype=float)
    regions, body, out = np.asarray(mesh.regions), p.get("body_force_density"), {}

    def force_on(mine, plane, normal):
        """``(along, across)``: the force that the tetrahedra ``mine`` pass through the plane, along ``normal``, and the (N, 3)
        force at each node of the plane. Both are None at a support along the normal, the second at any support."""
        owned = {tuple(f) for f in np.sort(tets[mine][:, OUTWARD_FACES].reshape(-1, 3), axis=1).tolist()}

        def reached(faces):
            faces = np.asarray(faces)
            faces = faces[plane[faces].any(axis=1)]
            return faces[np.array([tuple(sorted(f)) in owned for f in faces.tolist()], dtype=bool)]
        supported = {c for faces, components in held if len(reached(faces)) for c in components}
        if any(abs(normal[c]) >= 1e-14 for c in supported):
            return None, None
        corners = x[tets[mine]]
        edges = corners[:, 1:] - corners[:, :1]
        volume = np.abs(np.linalg.det(edges)) / 6
        gradient = np.linalg.inv(edges).transpose(0, 2, 1)
        gradient = np.concatenate([-gradient.sum(axis=1, keepdims=True), gradient], axis=1)
        nodal = np.einsum("tij,taj,t->tai", stress[mine], gradient, volume)
        carried = nodal @ normal
        if body is not None:
            carried -= (volume * (np.asarray(body, dtype=float) @ normal) / 4)[:, None]
            nodal -= (volume[:, None] * np.asarray(body, dtype=float) / 4)[:, None]
        on = plane[tets[mine]]
        force, at_node = float(carried[on].sum()), np.zeros((len(x), 3))
        np.add.at(at_node, tets[mine][on], nodal[on])
        for tag, load in (traction or {}).items():
            loaded = reached(mesh.tagged_faces[tag])
            share = _areas(x[loaded]) / 3
            area, load = float(share @ plane[loaded].sum(axis=1)), np.asarray(load, dtype=float)
            force -= area * (load @ normal)
            np.add.at(at_node, loaded, -(share[:, None] * load)[:, None])
        return force, None if supported else at_node[plane]

    def friction(plane, normal, at_node, force):
        """``(shear force, twisting moment, friction coefficient needed)`` of the (N, 3) forces at the nodes of a plane."""
        first = np.eye(3)[np.argmin(np.abs(normal))]
        first = np.cross(normal, first) / np.linalg.norm(np.cross(normal, first))
        axes = np.stack([first, np.cross(normal, first)])
        points, along, pressing = x[plane] @ axes.T, at_node @ axes.T, np.maximum(-(at_node @ normal), 0.0)
        presses = force is not None and force < 0
        centre = pressing @ points / pressing.sum() if presses else points.mean(axis=0)
        arm = points - centre
        # the bonded face also pulls somewhere; the parts press with what is left
        needed = friction_needed(points, pressing * (-force / pressing.sum()), along) if presses else None
        return (float(np.linalg.norm(along.sum(axis=0))), abs(float(np.sum(arm[:, 0]*along[:, 1] - arm[:, 1]*along[:, 0]))),
                needed)

    for name, joint in p["joints"].items():
        faces, first, second, normal = interface(mesh, joint["between"], None)
        plane = np.zeros(len(x), dtype=bool)
        plane[faces] = True
        ids = [list(mesh.region_names).index(region) for region in joint["between"]]
        near = plane[tets].any(axis=1)
        force = at_node = shear = twist = needed = unjudged = None
        third = sorted({list(mesh.region_names)[k] for k in regions[near & ~np.isin(regions, ids)]})
        if third:
            unjudged = f"{' and '.join(third)} also touches the edge of the joint and may carry a part of the force"
        elif plane[np.asarray(touched, dtype=np.int64)].any():
            unjudged = "a link acts on nodes at the edge of the joint, and which part takes its force there is not known"
        else:
            out_of = normal
            force, at_node = force_on(np.flatnonzero(near & (regions == ids[0])), plane, normal)
            if at_node is None:
                other, at_node = force_on(np.flatnonzero(near & (regions == ids[1])), plane, -normal)
                force, out_of = other if force is None else force, -normal
            if at_node is None:
                unjudged = "supports act on both parts at the edge of the joint, and how much each takes there is not known"
            else:
                shear, twist, needed = friction(plane, out_of, at_node, force)
        ratio = shear / -force if shear is not None and force is not None and force < 0 else None
        out[name] = {"normal_force": force, "shear_force": shear, "shear_to_normal_ratio": ratio, "twisting_moment": twist,
                     "required_friction_coefficient": needed, "unjudged": unjudged,
                     "extent": float(np.linalg.norm(np.ptp(x[plane], axis=0))),
                     **_tension(mesh, faces, first, second, normal, solid, tightened)}
    return out


def _region_faces(mesh) -> dict:
    """{(i, j): (faces, tetrahedra of i, tetrahedra of j)} of every two regions that touch, i < j."""
    tets, size = np.asarray(mesh.tets, dtype=np.int64), int(mesh.num_nodes)
    regions = np.asarray(mesh.regions)
    faces = tets[:, OUTWARD_FACES].reshape(-1, 3)
    low, middle, high = np.sort(faces, axis=1).T
    key, owner = (low*size + middle)*size + high, np.repeat(np.arange(len(tets)), 4)
    order = np.argsort(key, kind="stable")
    twice = np.flatnonzero(key[order][1:] == key[order][:-1])
    a, b = order[twice], order[twice + 1]
    apart = regions[owner[a]] != regions[owner[b]]
    a, b = a[apart], b[apart]
    swap = regions[owner[a]] > regions[owner[b]]
    a, b = np.where(swap, b, a), np.where(swap, a, b)
    pairs = np.stack([regions[owner[a]], regions[owner[b]]], axis=1)
    return {tuple(pair): (faces[a[mine]], owner[a[mine]], owner[b[mine]])
            for pair in np.unique(pairs, axis=0).tolist() for mine in [(pairs == pair).all(axis=1)]}


def clamped_states(p, model, solid, tightened) -> list:
    """The faces that bolts clamp and no joint names, as ``{"bolt", "between", **_tension}``.

    They are the faces across a bolt's axis on the way from the parts bonded to one end of its shank (a head, a nut, a
    threaded part) to those bonded to the other. A part that hangs on that way by one face only, like a welded lug, is
    not clamped. A face that the tightened bolt pulls on the whole is a part of the bolt itself."""
    if not p.get("bolts"):
        return []
    mesh, out = model.mesh, {}
    names, x = list(mesh.region_names), np.asarray(mesh.nodes, dtype=float)
    touching = _region_faces(mesh)
    named = {frozenset(joint["between"]) for joint in (p.get("joints") or {}).values()}
    shanks = {names.index(region) for bolt in p["bolts"].values() for region in bolt["between"]}
    for bolt, tags in model.bolts.items():
        normal = _plane_normal(mesh, mesh.tagged_faces[tags[0]])
        mine = {names.index(region) for region in p["bolts"][bolt]["between"]}
        ends = {i for pair in touching for i in pair if mine & set(pair)} - shanks
        across = {}
        for pair, (faces, first, second) in touching.items():
            corners = x[faces]
            cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
            flat = np.abs(cross @ normal) > (1 - PLANE_TOLERANCE) * np.linalg.norm(cross, axis=1)
            if not shanks & set(pair) and flat.any():
                across[pair] = faces[flat], first[flat], second[flat]
        while True:                                            # drop what hangs on by one face, or by none
            counts = [i for pair in across for i in pair]
            loose = {i for i in counts if counts.count(i) == 1} - ends
            if not loose:
                break
            across = {pair: value for pair, value in across.items() if not loose & set(pair)}
        for pair, (faces, first, second) in across.items():
            between = frozenset(names[i] for i in pair)
            if between in named or between in out:
                continue
            if tightened is not None:
                stress = np.asarray(tightened.stress, dtype=float)
                mean = np.mean([np.einsum("i,tij,j->t", normal, stress[side], normal) for side in (first, second)], axis=0)
                if mean @ _areas(x[faces]) > 0:
                    continue
            out[between] = {"bolt": bolt, "between": [names[i] for i in pair],
                            **_tension(mesh, faces, first, second, normal, solid, tightened)}
    return list(out.values())


def force_scale(p, solid) -> float:
    """N: the size of the loads and the bolt forces, against which a force is rounding."""
    forces = [abs(float(state.axial_force)) for state in (solid.pretension_sections or {}).values()] if p.get("bolts") else []
    return max([float(np.abs(np.asarray(solid.applied_force, dtype=float)).sum() + sum(
        np.abs(np.asarray(point.applied_force)).sum() for point in solid.points.values())), *forces])


def pushing(p, solid) -> dict:
    """{bolt: N} of the bolts that push under the loads, which a real bolt cannot."""
    if not p.get("bolts"):
        return {}
    forces = {name: float(state.axial_force) for name, state in solid.pretension_sections.items()}
    floor = TENSION_TOLERANCE * force_scale(p, solid)
    return {name: force for name, force in forces.items() if force < -floor}


def _cause(state, has_bolts, loaded) -> str:
    """Whether the bolts or the loads pull a plane apart, and what that means for the bolt force."""
    parts = ("real parts would separate there, and the bolts would take more of the load than given here; do not rely on "
             "axial_force_change, nor on axial_force where the loads pull on one side")
    alone = ("Bonded parts are pulled where they reach past the zone that the bolt presses; real ones lift off "
             "there. The bolt force stays nearly right while the loads are small against it; axial_force_change does not")
    if not has_bolts:
        return "The two parts are solved as bonded; real ones would separate there"
    before, opened = state["tightened_tensile_area_fraction"], state["opened_area_fraction"]
    if before is None:
        return ("Every bolt gives its adjustment, so this run cannot tell the bolts' part from the loads'; with axial_force "
                f"it can. If the loads cause it, {parts}")
    if not loaded or not opened:
        return f"Tightening causes it, not the loads ({100*before:.3g} % before them). {alone}"
    if not before:
        return f"The loads cause it: {parts}"
    return f"Tightening pulls {100*before:.3g} %. {alone}. The loads open another {100*opened:.3g} %: {parts}"


def _spring_energy(p, solid, tightened) -> float:
    """J held by the springs of ``solid``, less the forces of ``tightened`` when it is given."""
    total = 0.0
    for name, spring in ((p.get("connections") or {}).get("springs") or {}).items():
        for quantity, load in zip(STIFFNESSES, ("force", "moment")):
            value = np.asarray(getattr(solid.springs[name], load), dtype=float)
            if tightened is not None:
                value = value - np.asarray(getattr(tightened.springs[name], load), dtype=float)
            stiffness = np.asarray(spring.get(quantity) or (0.0, 0.0, 0.0), dtype=float)
            given = stiffness > 0
            total += float((value[given] ** 2 / stiffness[given]).sum()) / 2
    return total


def _missing(p, jumps, solid, before=None):
    """``(share, parts)``: the share of the true motion that ``solid`` lacks beyond ``before``, estimated from the stress over all
    bodies together with the springs (``galerkin.stress_recovery``), 0 when nothing is strained; and its stress jumps."""
    stress, moved = (np.asarray(getattr(solid, name), dtype=float) for name in ("stress", "displacement"))
    if before is not None:
        stress, moved = (value - np.asarray(getattr(before, name), dtype=float)
                         for value, name in ((stress, "stress"), (moved, "displacement")))
    parts = jumps.jumps(stress)
    lost, whole = jumps.energies(parts, moved)
    whole += _spring_energy(p, solid, before)
    return (lost/whole if whole > 0 else 0.0), parts


def _worst_point(jumps, parts, solid, before=None):
    """``(share, name, across)`` of the loaded point whose displacement beyond ``before`` is the most wrong, estimated: its error over its
    true displacement, and whether most of the error is across its force. None without a loaded point that moves."""
    loaded = [name for name, point in solid.points.items() if np.any(point.applied_force) or np.any(point.applied_moment)]
    if not loaded:
        return None
    errors, found = jumps.point_errors(parts), []
    for name in loaded:
        moved, error = np.asarray(solid.points[name].displacement, dtype=float), errors[name]
        if before is not None:
            moved = moved - np.asarray(before.points[name].displacement, dtype=float)
        size, force = np.linalg.norm(moved + error), np.asarray(solid.points[name].applied_force, dtype=float)
        if size > ROUNDED*np.abs(np.asarray(solid.displacement)).max():
            strength = np.linalg.norm(force)
            along = abs(error @ force)/strength if strength > 0 else 0.0
            found.append((float(np.linalg.norm(error)/size), name, bool(strength > 0 and 2*along**2 < error @ error)))
    return max(found, default=None)


@dataclass(frozen=True)
class Missing:
    """How much of the true motion a solve on linear tetrahedra lacks, estimated: the shares of the tightening and of the loads (None where
    there is none), and the most wrong loaded point, ``_worst_point``, where the loads' share is small. ``seconds``: what it took."""

    tightening: float | None
    loads: float | None
    point: tuple | None
    seconds: float


def judge_stiffness(p, system, tightened, solid) -> Missing | None:
    """The ``Missing`` of a solve, with the engine's ``system`` that gave ``solid``; None for other elements than linear tetrahedra, whose
    stress jumps say nothing, and for a solution that is not finite. The tightening and the loads are judged each by its own stress: a
    bolt's stress is far larger than the loads' and would hide them. Where the loads' energy is right, the displacement of each loaded
    point is judged by itself: across its force it can be far off, and that motion holds no energy."""
    from galerkin.kernels import StressJumps
    start = time.perf_counter()
    if not StressJumps.judges(system) or not all(
            np.isfinite(getattr(one, name)).all() for one in (solid, tightened) if one is not None for name in ("stress", "displacement")):
        return None
    jumps, tightening, loads, point = StressJumps(system), None, None, None
    if tightened is not None:
        tightening = _missing(p, jumps, tightened)[0]
    if tightened is not solid:
        loads, parts = _missing(p, jumps, solid, tightened)
        if 1 - loads >= LEAST_MOTION:
            point = _worst_point(jumps, parts, solid, tightened)
    return Missing(tightening, loads, point, time.perf_counter() - start)


def note_stiffness(doc, model, instead) -> None:
    """``W-P1-LOCKING`` when linear tetrahedra are too stiff for the tightening of the bolts or for the loads (``model.missing``).
    ``instead``: what solves the document without the error."""
    from . import _small_strain
    p, missing, said = next(iter(doc.si["physics"].values())), model.missing, []
    if missing is None:
        return
    if missing.tightening is not None and 1 - missing.tightening < LEAST_ADJUSTMENT:
        said.append(f"tightening: the adjustment of the bolts comes out about {100 * missing.tightening:.0f} % too small")
    if missing.loads is not None and 1 - missing.loads < LEAST_MOTION:
        others = [key for key in ("bolts", "springs") if p.get(key) or (p.get("connections") or {}).get(key)]
        said.append(f"loads: what they move comes out about {100 * missing.loads:.0f} % too small" + (
            f", and the share of a load that {' and '.join(others)} take is off" if others else ""))
    elif missing.point is not None and missing.point[0] > MOST_POINT_ERROR:
        share, name, across = missing.point
        said.append(f"loads: the displacement they give the point {name} is off by about {100 * share:.0f} % or more" + (
            ", most of it across its force" if across else ""))
    if said:
        where = mesh_file.WHERE if mesh_file.is_file(doc.component) else "mesh.element_size"
        _small_strain.add(doc, LOCKING, where, (
            "the stress jumps between neighbouring linear tetrahedra are large: they are too stiff here. " + "; ".join(said)
            + f". Use {instead}, or a smaller element size, at least 8 cells through a plate that bends"))


def _slip(joint, state, floor) -> str | None:
    """What to say of a joint whose friction may not hold the force along it, or None."""
    shear, force, twist, needed = (state[k] for k in (
        "shear_force", "normal_force", "twisting_moment", "required_friction_coefficient"))
    given = joint.get("friction_coefficient")
    limit = USUAL_FRICTION if given is None else float(given)
    if shear is None or not (shear > floor or twist > floor * state["extent"]) or needed is not None and needed <= limit:
        return None
    acts = f"{shear:.4g} N along the joint and a moment of {twist:.4g} N m about its normal act on it"
    pressed = (f"pressed with {-force:.4g} N it needs a friction coefficient of {needed:.3g} to hold them" if needed is not None else
               "nothing presses it")
    of = "its friction_coefficient" if given is not None else "a usual friction coefficient of dry steel; give the joint its own friction_coefficient"
    return (f"{acts}, and {pressed}; the limit is {limit:g}, {of}. The parts are solved as bonded and cannot "
            "slip: real ones would, and the bolts would then carry the load across their shanks")


def warn(doc, path, joints, clamped, pushed, loaded, scale=0.0) -> None:
    """``W-JOINT-OPENS`` once per joint, or face that a bolt clamps, with tension anywhere, ``W-JOINT-SLIPS`` once per joint
    of a bolted document that friction may not hold (``I-JOINT-UNCHECKED`` where that cannot be told), and ``W-BOLT-PUSHES`` once per bolt that pushes. ``scale`` (N): a force
    along a joint below ``TENSION_TOLERANCE`` of it is rounding."""
    from physmat.units import Diagnostic
    name = path.split(".", 1)[1]
    accepted = (doc.data.get("physics") or {}).get(name, {}).get("accept") or {}
    has_bolts = bool(doc.si["physics"][name].get("bolts"))

    def add(code, at, message):
        found = Diagnostic(code, at, message)
        doc.diagnostics.append(found if accepted.get(code) is None else acknowledge(found, accepted[code]))

    def opens(at, subject, state, force=None, more=""):
        if state["opens"]:
            add(OPENS, at, f"{subject} is in tension over {100*state['tensile_area_fraction']:.3g} % of its area (largest "
                f"normal stress {state['maximum_normal_stress']:.4g} Pa"
                + ("" if force is None else f"; total normal force {force:.4g} N")
                + f"). {_cause(state, has_bolts, loaded)}{more}")
    for key, state in joints.items():
        opens(f"{path}.joints.{key}", "the joint", state, state["normal_force"])
        slips = _slip(doc.si["physics"][name]["joints"][key], state, TENSION_TOLERANCE * scale) if has_bolts else None
        if slips is not None:
            add(SLIPS, f"{path}.joints.{key}", slips)
        if has_bolts and state["unjudged"] is not None:
            add(UNCHECKED, f"{path}.joints.{key}", f"whether this joint slips is not judged, and its shear_force is null: "
                f"{state['unjudged']}. Keep supports, links and other parts off the edge of the joint's face, or check the slip by hand")
    for state in clamped:
        opens(f"{path}.bolts.{state['bolt']}", f"the face between {' and '.join(state['between'])}, which this bolt clamps "
              "and no joint names,", state, more=". Small faces such as a nut's can be in tension on a coarse mesh only: "
              "compare with a smaller mesh.element_size")
    for key, force in pushed.items():
        loose = doc.si["physics"][name]["bolts"][key].get("axial_force") == 0
        add(PUSHES, f"{path}.bolts.{key}", f"the bolt pushes with {-force:.4g} N. " + (
            "It is not tightened (axial_force is 0), so whatever presses the parts together, their weight included, does "
            "this. A real bolt would be loose" if loose else "A real bolt cannot push: it would be loose, and the parts "
            "would carry this force themselves"))


def external_force(p, solid) -> np.ndarray:
    """N: applied nodal, support and link forces and those of the springs to ground, which add up to zero."""
    total = np.asarray(solid.applied_force).sum(axis=0) + np.asarray(solid.reaction_force).sum(axis=0)
    for point in solid.points.values():
        total = total + point.applied_force + point.reaction_force
    for name, spring in ((p.get("connections") or {}).get("springs") or {}).items():
        if GROUND in spring["between"]:
            total = total + solid.springs[name].force
    return total


def summary_entries(p, tightened, solid, joints) -> dict:
    """The summary's ``bolts``, ``joints`` and ``connections``, each when the document has it."""
    from . import results_common
    vo, ta = results_common.value_object, results_common.tagged_array
    out = {}
    if p.get("bolts"):
        out["bolts"] = {}
        for name, bolt in p["bolts"].items():
            state = solid.pretension_sections[name]
            before = None if tightened is None else float(tightened.pretension_sections[name].axial_force)
            out["bolts"][name] = {
                "between": list(bolt["between"]),
                "tightened_axial_force": None if before is None else vo(before, "axial_force"),
                "adjustment": vo(float(state.adjustment), "adjustment"),
                "axial_force": vo(float(state.axial_force), "axial_force"),
                "axial_force_change": None if before is None else vo(float(state.axial_force) - before, "axial_force")}
    if p.get("joints"):
        out["joints"] = {name: {"between": list(p["joints"][name]["between"]),
                                "normal_force": None if state["normal_force"] is None
                                else vo(state["normal_force"], "normal_force"),
                                "shear_force": None if state["shear_force"] is None else vo(state["shear_force"], "shear_force"),
                                "shear_to_normal_ratio": state["shear_to_normal_ratio"],
                                "twisting_moment": None if state["twisting_moment"] is None else vo(state["twisting_moment"], "moment"),
                                "required_friction_coefficient": state["required_friction_coefficient"],
                                "maximum_normal_stress": vo(state["maximum_normal_stress"], "normal_stress"),
                                "tensile_area_fraction": state["tensile_area_fraction"],
                                "tightened_tensile_area_fraction": state["tightened_tensile_area_fraction"],
                                "opened_area_fraction": state["opened_area_fraction"], "opens": state["opens"]}
                         for name, state in joints.items()}
    if p.get("connections"):
        out["connections"] = echo(p)
        for name, entry in out["connections"]["links"].items():
            point = solid.points[name]
            entry.update({"displacement": ta(point.displacement, "displacement"), "rotation": ta(point.rotation, "rotation"),
                          "force": ta(point.force, "force"), "moment": ta(point.moment, "moment"),
                          "reaction_force": ta(point.reaction_force, "reaction_force"),
                          "reaction_moment": ta(point.reaction_moment, "moment")})
        for name, entry in out["connections"].get("springs", {}).items():
            # the engine's first point is a link; a document may give ground first
            sign = -1.0 if entry["between"][0] == GROUND else 1.0
            entry.update({"force": ta(sign * solid.springs[name].force + 0.0, "force"),
                          "moment": ta(sign * solid.springs[name].moment + 0.0, "moment")})
    return out


def echo(p) -> dict:
    """The connections of a document as a result's summary names them."""
    from . import results_common
    given = p["connections"]
    out = {"links": {name: {"type": link["type"], "boundaries": list(link["boundaries"]),
                            "position": results_common.tagged_array(link["position"], "position"),
                            "held": list(link.get("held") or [])} for name, link in given["links"].items()}}
    if given.get("springs"):
        out["springs"] = {name: {"between": list(spring["between"])} for name, spring in given["springs"].items()}
    if given.get("point_masses"):
        out["point_masses"] = {name: {"mass": results_common.value_object(float(body["mass"]), "mass")}
                               for name, body in given["point_masses"].items()}
    return out


def text_lines(doc) -> list:
    """The lines a document's text summary adds."""
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    where, out = f"physics.{name}", []
    for key, bolt in (p.get("bolts") or {}).items():
        given = "axial_force" if bolt.get("axial_force") is not None else "adjustment"
        out.append(f"  bolt {key} between {' and '.join(bolt['between'])}: {given} "
                   f"{_authored(doc, f'{where}.bolts.{key}.{given}')}")
    for key, joint in (p.get("joints") or {}).items():
        out.append(f"  joint {key} between {' and '.join(joint['between'])} (bonded; no contact)")
    given = p.get("connections") or {}
    for key, link in (given.get("links") or {}).items():
        held = f", holds {' '.join(link['held'])}" if link.get("held") else ""
        out.append(f"  {link['type']} link {key} on {', '.join(link['boundaries'])}{held}")
    out += [f"  spring {key} between {' and '.join(s['between'])}" for key, s in (given.get("springs") or {}).items()]
    out += [f"  point mass on {key}: {_authored(doc, f'{where}.connections.point_masses.{key}.mass')}"
            for key in given.get("point_masses") or {}]
    return out
