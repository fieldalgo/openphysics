# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The execution line: what may not grow while coupled solves move into one shared layer.

Coupled physics is meant to run through one layer, ``galerkin.coupling``. Today four loops run there, each as
it was written and not as one algorithm: the multiphysics document's and the three of the CAD studies (steady
and transient conduction and heat, heat and structure). galerkin's own pair workflows still relax their own
iterates (docs/architecture.md, "The execution line"). Until the 3D chain of electric conduction, heat and structure is
solved through the shared layer by both the multiphysics document and the CAD studies, the things counted
here hold at the numbers below. A list here only shrinks: an entry that is gone is removed, and a new one
needs a stated reason in the change that adds it.

Counted, each from the imported packages (the source tree in a checkout, site-packages in the installed-wheel
run), with no solve:

- the built-in kinds and document types, and which types solve two physics in one type (``BUNDLED``);
- Studio's pages: its HTML pages and the pages a document opens on;
- the names of run-record formats;
- the CAD document's study kinds, its coupling keys and its version;
- the functions outside ``galerkin.coupling`` that relax an iterate themselves (``RELAXED_LOOPS``), a
  stand-in for "a coupled loop of its own", and the classes named ``...CouplingError`` or ``...NotConverged``.

The stand-in sees a function that multiplies by a value named ``relaxation`` or ``relaxation_factor``, or
that updates ``x = x + w * (y - x)`` inside a loop. It does not see an alternation without relaxation, a
factor under another name, several fields solved in one Newton system, or JavaScript.
"""
import ast
from pathlib import Path
import re

import pytest

import galerkin
import simcase
from simcase import export, providers
from simcase.studio import cad_export, cad_replay, cad_study

# The imported packages: the source tree in a checkout, site-packages in the installed-wheel run.
SIMCASE = Path(simcase.__file__).resolve().parent
GALERKIN = Path(galerkin.__file__).resolve().parent
STATIC = SIMCASE / "studio" / "static"
WHERE = 'docs/architecture.md, "The execution line"'

#: The built-in kinds and document types. A new type edits these with its reason, and says in ``BUNDLED``
#: whether it solves two physics.
#:
#: 126 since ``electric.steady3d``: the steady electric conduction that ``joule.steady3d`` solves before its
#: heat step, as a type of its own (one physics, so it is not on ``BUNDLED``). A 3D chain of electric
#: conduction, heat and structure needs an electric member that solves no heat. The type is there so that such
#: a chain can be links between types and not one more bundled type: a multiphysics document links it to
#: ``thermal.steady3d`` and ``mechanics.thermoelastic3d`` (docs/packages/simcase/multiphysics_document.md).
#:
#: 87 kinds and 127 types since ``thermal.transient_conjugate2d``: ``thermal.conjugate2d`` in time, a branch that was
#: finished and reviewed before this line was drawn and is landed as it stands (decided 2026-12-26). Like the steady
#: type it solves the fluid's flow and the heat of solid and fluid in one type, so it is on ``BUNDLED``; it adds no
#: coupling loop of its own (the flow is solved once, steady, and carried into the heat solve).
#:
#: 88 and 128 since ``thermal.buoyant3d``: steady 3D natural convection, begun before this line was drawn and
#: finished after it. It solves the flow and the temperature in one Newton system, so it cannot be split into a
#: link between two types; its 2D counterpart ``thermal.buoyant2d`` is on ``BUNDLED`` for the same reason.
MAX_KINDS = 88
MAX_TYPES = 128

#: Types whose name says that they solve two physics in one type.
BUNDLED_NAME = re.compile(r"^(joule|thermoelectric|piezoelectric|fsi)\.|thermoelastic|conjugate|vibroacoustic"
                          r"|induction_heating|mhd|buoyant|actuation|electrochem")

#: How many entries ``BUNDLED`` and ``RELAXED_LOOPS`` have. Removing an entry lowers its number here too, so
#: that a list which has shrunk cannot grow back to where it was.
MAX_BUNDLED = 35                  # 35 since thermal.buoyant3d (see MAX_KINDS)
MAX_RELAXED_LOOPS = 11

#: Document types that solve two physics in one type. A new pair is a coupling between two types, not a type.
BUNDLED = frozenset({
    "electrochemistry.secondary2d", "electrochemistry.tertiary2d", "em.electrostatic_actuation2d",
    "em.induction_heating3d", "em.induction_heating_axisymmetric", "flow.mhd2d", "flow.mhd3d", "flow.mhd_duct2d",
    "fsi.steady2d", "fsi.transient2d", "joule.steady2d", "joule.steady3d", "joule.temperature2d",
    "joule.transient3d", "mechanics.thermoelastic2d", "mechanics.thermoelastic3d",
    "mechanics.transient_thermoelastic3d", "mechanics.vibroacoustic3d", "mechanics.vibroacoustic_exterior3d",
    "piezoelectric.harmonic3d", "piezoelectric.modes3d", "piezoelectric.static3d", "thermal.buoyant2d",
    "thermal.conjugate2d", "thermal.conjugate3d", "thermal.low_mach_buoyant2d", "thermal.mhd_duct2d",
    "thermal.transient_buoyant2d", "thermal.transient_conjugate2d", "thermoelectric.steady3d",
    "thermoelectric.transient3d", "thermal.buoyant3d",
    # by judgement, their names do not say it: flow and deformation, moisture and deformation, film and contact
    "mechanics.poroelasticity2d", "mechanics.hygrothermal3d", "mechanics.elastohydrodynamic_contact",
})

#: Studio's HTML pages, and the pages of the workspace that a document opens on. ``sweep.html`` (2027-01-02) adds no physics,
#: no coupled loop and no record format: it gives the points of a multiphysics document to ``simcase.multiphysics.run``, which
#: solves them through the shared layer, and shows the files that ``simcase run`` writes.
HTML_PAGES = frozenset({"fit.html", "geometry-lab.html", "index.html", "sweep.html", "uncertainty.html", "workspace.html"})
DOCUMENT_ROUTES = frozenset({"frames", "model3d", "physics2d", "plates-shells", "tracing", "transient-magnetics"})

#: A string that names a run-record format.
RECORD_NAME = re.compile(r"(?:(?:cad|studio)-[a-z0-9-]+-v[0-9]+|[a-z0-9-]+-run-v[0-9]+)\Z")

#: The CAD records, those written today and the earlier versions still read. Saved files carry these names:
#: none is renamed or dropped here. ``cad-buckling-v1`` is added with the kind ``buckling``, under the maintainer
#: decision of 2026-12-31 that opens natural frequencies, contact, buckling and plasticity of CAD parts.
CAD_RECORDS = frozenset({
    "cad-buckling-v1", "cad-electric-v1", "cad-electric-v2", "cad-joule-v1", "cad-joule-v2", "cad-joule-v3",
    "cad-modes-v1", "cad-steady-heat-v3", "cad-steady-heat-v4", "cad-structural-v1", "cad-structural-v2", "cad-structural-v3", "cad-sweep-v1",
    "cad-sweep-v2", "cad-transient-heat-v1", "cad-transient-heat-v2",
})

#: Every other run-record format name in simcase: the multiphysics run, Studio's pages and its 3D model page.
OTHER_RECORDS = frozenset({
    "acoustics-modes3d-run-v1", "acoustics-pressure3d-run-v1", "em-driven3d-run-v1", "em-eddy-current3d-run-v1",
    "em-induction-heating3d-run-v1", "em-magnetostatics3d-run-v1", "em-moving-conductor3d-run-v1",
    "flow-navier-stokes3d-run-v1", "flow-stokes3d-run-v1", "joule-steady3d-run-v1",
    "mechanics-contact3d-friction-run-v1", "mechanics-contact3d-run-v1", "mechanics-elasticity3d-hexahedra-run-v1",
    "mechanics-elasticity3d-run-v1", "mechanics-explicit-dynamics3d-run-v1",
    "mechanics-finite-strain-plasticity3d-run-v1", "mechanics-homogenization3d-run-v1",
    "mechanics-hygrothermal3d-run-v1", "mechanics-hyperelasticity3d-run-v1", "mechanics-modes3d-hexahedra-run-v1",
    "mechanics-modes3d-run-v1", "mechanics-plasticity3d-run-v1", "mechanics-prestressed-modes3d-run-v1",
    "mechanics-rotating-modes3d-run-v1", "mechanics-thermoelastic3d-run-v1", "mechanics-topology3d-run-v1",
    "moisture-transient3d-run-v1", "multiphysics-run-v1", "piezoelectric-harmonic3d-run-v1",
    "piezoelectric-modes3d-run-v1", "studio-capabilities-v1", "studio-fit-run-v1", "studio-frame-run-v1",
    "studio-joule-regions-v1", "studio-magnetics2d-run-v1", "studio-physics2d-run-v1", "studio-shell-run-v1",
    "studio-thermal-steady-regions-v2", "studio-thermal-steady-regions-v3", "studio-thermal-steady-v2",
    "studio-thermal-steady-v3", "studio-thermal-transient-frame-v2", "studio-thermal-transient-history-v2",
    "studio-thermal-transient-regions-v2", "studio-thermal-transient-v2", "studio-tracing3d-run-v1",
    "thermal-conjugate3d-run-v1", "thermal-homogenization3d-run-v1", "thermal-steady3d-run-v1",
    "thermal-transient3d-run-v1", "thermoelectric-steady3d-run-v1", "thermoelectric-transient3d-run-v1",
})

#: The CAD document's study grammar: its version, its study kinds and the keys of a study's ``coupling``.
#: A maintainer decision of 2026-12-31 opens natural frequencies, contact, buckling and plasticity of CAD parts, and
#: nothing else. Under it version 17 adds the kinds ``modes``, the natural frequencies of a part or an assembly, and
#: ``buckling``, its linear buckling (docs/packages/simcase/cad_document_v17.md sections 2 and 17): each one physics, no
#: coupling and no coupled loop.
CAD_DOCUMENT_VERSION = 17
CAD_STUDY_KINDS = frozenset({"transient_heat", "electric", "joule", "structural", "thermo_structural", "modes",
                             "buckling", "sweep"})
CAD_COUPLING_KEYS = {"joule": ("tolerance_k", "iterations", "relaxation"),
                     "thermo_structural": ("thermoelastic", "tolerance_k", "iterations", "relaxation")}

#: Functions outside ``galerkin.coupling`` that relax an iterate themselves, as ``module:function``, with what
#: each iterates. One leaves this list when its loop runs in the shared layer.
RELAXED_LOOPS = {
    "galerkin.fsi:_Coupling._attempt": "fluid and structure, one time step",
    "galerkin.fsi:_Coupling._consistent_start": "fluid and structure, the start of a transient run",
    "galerkin.fsi:solve_fsi_steady_2d": "fluid and structure, steady",
    "galerkin.fsi3d:_couple": "fluid and structure in 3D",
    "galerkin.fsi3d_transient:_Coupled._attempt": "fluid and structure in 3D, one time step",
    "galerkin.induction_heating3d:solve_steady_temperature_induction_heat_3d": "eddy currents and heat",
    "galerkin.steady_joule_heat3d:solve_steady_temperature_joule_heat_3d": "conduction and heat in 3D, steady",
    "galerkin.temperature_joule_heating:solve_temperature_joule_heat_outward": "conduction and heat in 2D",
    "galerkin.thermal_mechanical:solve_gap_coupled_thermoelasticity": "heat and structure through a gap",
    "galerkin.transient_joule_heat3d:solve_transient_joule_heat_3d": "conduction and heat in 3D, transient",
    # not a loop: the factor there is a charge relaxation time. The stand-in cannot tell them apart.
    "simcase.em_electroquasistatic2d:_first_current": "not a coupled loop (a charge relaxation time)",
}

#: Classes outside ``galerkin.coupling`` whose name says that a coupled iteration failed.
COUPLING_ERRORS = frozenset({"galerkin.thermal_mechanical:GapCouplingError", "simcase.coupled3d:CouplingError",
                             "simcase.multiphysics:LoopNotConverged"})

_FACTORS = frozenset({"relaxation", "relaxation_factor"})


def _outer_functions(node, prefix=""):
    """(name, node) of every function of a module, a method as ``Class.method``; not the functions inside one."""
    for child in ast.iter_child_nodes(node):
        if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
            yield prefix + child.name, child
        elif isinstance(child, ast.ClassDef):
            yield from _outer_functions(child, prefix + child.name + ".")


def _names_a_factor(node):
    return any((isinstance(n, ast.Name) and n.id in _FACTORS) or (isinstance(n, ast.arg) and n.arg in _FACTORS)
               or (isinstance(n, ast.Constant) and isinstance(n.value, str) and n.value in _FACTORS)
               for n in ast.walk(node))


def _factor_of(node):
    """The name that ``w``, ``float(w)`` or ``1 - w`` stands for, or None."""
    while isinstance(node, ast.Call) and len(node.args) == 1 and not node.keywords:
        node = node.args[0]
    if isinstance(node, ast.Name):
        return node.id
    if (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Sub) and isinstance(node.left, ast.Constant)
            and node.left.value in (1, 1.0)):
        return _factor_of(node.right)
    return None


def _multiplies_by_its_relaxation(function):
    """True when ``function`` multiplies by a value named ``relaxation`` or ``relaxation_factor``, or by a name
    assigned from an expression that mentions one."""
    if not _names_a_factor(function):
        return False
    factors = set(_FACTORS)
    for node in ast.walk(function):
        if isinstance(node, ast.Assign) and _names_a_factor(node.value):
            factors.update(n.id for target in node.targets for n in ast.walk(target) if isinstance(n, ast.Name))
    return any(isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult)
               and {_factor_of(node.left), _factor_of(node.right)} & factors for node in ast.walk(function))


def _relaxes_in_a_loop(function):
    """True when ``function`` has ``x = x + w * (y - x)`` inside a ``for`` or ``while`` loop."""
    for loop in ast.walk(function):
        if not isinstance(loop, (ast.For, ast.While)):
            continue
        for node in ast.walk(loop):
            if not (isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.value, ast.BinOp)
                    and isinstance(node.value.op, ast.Add)):
                continue
            target = ast.dump(node.targets[0]).replace("Store()", "Load()")
            for kept, step in ((node.value.left, node.value.right), (node.value.right, node.value.left)):
                if (ast.dump(kept) == target and isinstance(step, ast.BinOp) and isinstance(step.op, ast.Mult)
                        and any(isinstance(side, ast.BinOp) and isinstance(side.op, ast.Sub)
                                and ast.dump(side.right) == target for side in (step.left, step.right))):
                    return True
    return False


def _shared_layer(module):
    return module == "galerkin.coupling" or module.startswith("galerkin.coupling.")


def relaxed_loops(module, tree):
    """``module:function`` for every function of the parsed ``tree`` that relaxes an iterate itself; none for a
    module of the shared layer."""
    if _shared_layer(module):
        return set()
    return {f"{module}:{name}" for name, function in _outer_functions(tree)
            if _multiplies_by_its_relaxation(function) or _relaxes_in_a_loop(function)}


def coupling_errors(module, tree):
    """``module:Class`` for every class of the parsed ``tree`` named ``...CouplingError`` or ``...NotConverged``;
    none for a module of the shared layer."""
    if _shared_layer(module):
        return set()
    return {f"{module}:{node.name}" for node in ast.walk(tree) if isinstance(node, ast.ClassDef)
            and node.name.endswith(("CouplingError", "NotConverged"))}


@pytest.fixture(scope="module")
def sources():
    """(dotted module, parsed tree) of every Python file of the imported galerkin and simcase, parsed once."""
    found = []
    for package in (GALERKIN, SIMCASE):
        for path in sorted(p for p in package.rglob("*.py") if "__pycache__" not in p.parts):
            module = ".".join(path.relative_to(package.parent).with_suffix("").parts)
            found.append((module.removesuffix(".__init__"), ast.parse(path.read_text(encoding="utf-8"))))
    assert len(found) > 500, "the packages' sources were not found beside the imported modules"
    return found


def _held(what, found, listed):
    """Fail when ``found`` has a name that ``listed`` lacks, or ``listed`` one that is gone."""
    new, stale = sorted(set(found) - set(listed)), sorted(set(listed) - set(found))
    assert not new, (f"{what} not on the list: {new}. These wait until coupled solves run through the shared "
                     f"layer ({WHERE}); a change that must add one edits this list and says why.")
    assert not stale, f"{what} on the list but gone: {stale}. Remove them: the list only shrinks."


def _counted(name, count, limit):
    """Fail when the list ``name`` has more entries than ``limit``, or fewer without the number lowered."""
    assert count <= limit, f"{name} has {count} entries, more than {limit}: it only shrinks ({WHERE})."
    assert count == limit, f"{name} has {count} entries, fewer than {limit}: lower the number here."


def _builtin():
    return providers.builtin_provider().manifest()["kinds"]


def test_the_builtin_kinds_and_types_do_not_grow():
    kinds = _builtin()
    types = [name for kind in kinds.values() for name in kind["types"]]
    assert len(types) == len(set(types))
    for what, count, limit in (("kinds", len(kinds), MAX_KINDS), ("document types", len(types), MAX_TYPES)):
        assert count <= limit, (f"{count} built-in {what}, more than {limit}. New ones wait until coupled solves "
                                f"run through the shared layer ({WHERE}); a change that must add one raises the "
                                "number here and says why.")
        assert count == limit, f"{count} built-in {what}, fewer than {limit}: lower the number here."


def test_no_new_type_solves_two_physics_in_one_type():
    types = {name for kind in _builtin().values() for name in kind["types"]}
    stale = sorted(BUNDLED - types)
    assert not stale, f"types on BUNDLED that are no longer built in: {stale}. Remove them: the list only shrinks."
    unlisted = sorted(name for name in types - BUNDLED if BUNDLED_NAME.search(name))
    assert not unlisted, (f"types whose name says they solve two physics, not on BUNDLED: {unlisted}. A new pair "
                          f"is a coupling between two types, not a type ({WHERE}).")
    _counted("BUNDLED", len(BUNDLED), MAX_BUNDLED)


def test_studio_has_no_new_page():
    _held("Studio HTML pages", {path.name for path in STATIC.glob("*.html")}, HTML_PAGES)
    text = (STATIC / "workspace-document-route.mjs").read_text(encoding="utf-8")
    body = re.sub(r"//[^\n]*", "", text[text.index("export function documentRoute"):])
    routes = set(re.findall(r"(?:return |\?)\s*'([a-z0-9-]+)'", body))
    assert routes, "no page name read from workspace-document-route.mjs: its layout changed, update this reading"
    _held("pages a document opens on", routes, DOCUMENT_ROUTES)


def test_no_new_run_record_format(sources):
    found = {node.value for module, tree in sources if module.startswith("simcase") for node in ast.walk(tree)
             if isinstance(node, ast.Constant) and isinstance(node.value, str) and RECORD_NAME.match(node.value)}
    cad = {name for name in found if name.startswith("cad-")}
    assert cad == CAD_RECORDS, f"the CAD record names changed: {sorted(cad ^ CAD_RECORDS)}. Saved files carry them."
    assert set(cad_export.RECORDS) | set(cad_export.SWEEPS) == CAD_RECORDS
    assert set(export.CAD_RECORDS) == set(cad_export.RECORDS)
    _held("run-record format names", found - cad, OTHER_RECORDS)


def test_the_cad_study_grammar_is_held():
    schema = (STATIC / "workspace-cad-schema.mjs").read_text(encoding="utf-8")

    def table(name):
        block = re.search(r"export const " + name + r"=Object\.freeze\(\{(.*?)\}\);", schema, re.S)
        assert block, f"{name} not read from workspace-cad-schema.mjs: its layout changed, update this reading"
        return {key: tuple(item.strip().strip("'\"") for item in items.split(",") if item.strip())
                for key, items in re.findall(r"([a-z_]+):Object\.freeze\(\[([^\]]*)\]\)", block.group(1))}

    version = re.findall(r"export const CAD_DOCUMENT_VERSION=(\d+);", schema)
    assert version == [str(CAD_DOCUMENT_VERSION)] and cad_replay.DOCUMENT_VERSION == CAD_DOCUMENT_VERSION, (
        f"the CAD document version is no longer {CAD_DOCUMENT_VERSION}: a new version adds no study kind and no "
        f"coupling key while coupled solves move into the shared layer ({WHERE}); then edit the number here.")
    kinds = set(table("CAD_STUDY_KEYS"))
    assert kinds == CAD_STUDY_KINDS, f"the CAD study kinds changed: {sorted(kinds ^ CAD_STUDY_KINDS)} ({WHERE})"
    assert set(cad_study.RESULTS) == CAD_STUDY_KINDS - {"sweep"}
    assert table("CAD_COUPLING_KEYS") == CAD_COUPLING_KEYS, f"the keys of a CAD study's coupling changed ({WHERE})"
    assert tuple(cad_study.COUPLING_DEFAULTS) == CAD_COUPLING_KEYS["joule"]


def test_no_new_coupled_loop_outside_the_shared_layer(sources):
    found = set().union(*(relaxed_loops(module, tree) for module, tree in sources))
    new, stale = sorted(found - set(RELAXED_LOOPS)), sorted(set(RELAXED_LOOPS) - found)
    assert not new, (f"functions that relax an iterate themselves, not on RELAXED_LOOPS: {new}. A coupled loop "
                     f"belongs in galerkin.coupling ({WHERE}); if this is not one, list it here with the reason.")
    assert not stale, f"RELAXED_LOOPS entries that relax nothing any more: {stale}. Remove them: the list only shrinks."
    _counted("RELAXED_LOOPS", len(RELAXED_LOOPS), MAX_RELAXED_LOOPS)
    errors = set().union(*(coupling_errors(module, tree) for module, tree in sources))
    _held("classes named ...CouplingError or ...NotConverged", errors, COUPLING_ERRORS)


LOOP = """
def solve(a, b, relaxation=1.0):
    x = a
    for _ in range(5):
        x = x + float(relaxation) * (b - x)
    return x
"""
BLEND = """
def run(loop, old, new):
    w = loop["relaxation"]
    return (1 - w) * old + w * new
"""
PLAIN_UPDATE = """
def march(d, out, omega):
    while True:
        d = d + omega * (out - d)
"""
PASSES_IT_ON = """
def solve(a, b, relaxation=1.0):
    return inner(a, b, relaxation=relaxation)
"""
INTERPOLATES = """
def mix(a, b, t):
    return (1 - t) * a + t * b
"""


@pytest.mark.parametrize("text, expected", [
    (LOOP, {"m:solve"}),
    (BLEND, {"m:run"}),
    (PLAIN_UPDATE, {"m:march"}),
    (PASSES_IT_ON, set()),
    (INTERPOLATES, set()),
    ("class C:\n    def step(self, x, y, relaxation_factor):\n        return x + relaxation_factor * (y - x)\n",
     {"m:C.step"}),
])
def test_the_stand_in_finds_a_relaxed_update_and_not_a_pass_through(text, expected):
    assert relaxed_loops("m", ast.parse(text)) == expected


def test_the_stand_in_leaves_the_shared_layer_out():
    loop = ast.parse(LOOP)
    assert relaxed_loops("galerkin.coupling.iteration", loop) == set()
    assert relaxed_loops("galerkin.coupling", loop) == set()
    assert relaxed_loops("galerkin.couplings", loop) == {"galerkin.couplings:solve"}
    errors = ast.parse("class GapCouplingError(ValueError):\n    pass\nclass Other:\n    pass\n")
    assert coupling_errors("galerkin.coupling.iteration", errors) == set()
    assert coupling_errors("m", errors) == {"m:GapCouplingError"}
