# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Small builders that write Gmsh ``.geo`` scripts.

Two levels are offered:

``Geo``
    A generic writer for planar geometries made of straight-sided polygons
    that tile the domain (materials of a waveguide cross-section, say).
    Shared edges and T-junctions are resolved automatically, so the caller
    lists each region as a plain polygon and gets a conforming mesh with one
    physical surface per region and named physical curves on the outer
    boundary.

Ready-made geometries
    ``rib_waveguide`` (Hadley 2002 benchmark), ``circular_fiber`` (step-index
    fiber cross-section) and ``box_cavity`` (3D rectangular resonator).

Names
    Every region and boundary name is written between double quotes
    (``Physical Surface("core")``) and must come back unchanged from Gmsh 4.15.2
    through the .msh ``$PhysicalNames`` section and ``read_msh``. So a name is a
    ``str`` without a double quote, NUL, a line break (any character ``str.splitlines``
    breaks at) or a lone surrogate, and at most ``MAX_NAME_BYTES`` (128) bytes in
    UTF-8. The empty name, spaces at either end, backslashes, tabs and the other
    control characters, and non-ASCII text all come back unchanged and are accepted.
    Anything other than a ``str`` raises ``TypeError``, a ``str`` that breaks the
    rule ``ValueError``; the message names the argument and gives the value's
    ``repr``. A name is checked before any text is written.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np

Point2 = tuple[float, float]

#: Two points closer than ``MERGE_EPS`` times the diagonal of the geometry's bounding
#: box are the same point. Dimensionless on purpose: a .geo script is written in
#: whatever unit its author chose, and an absolute merge distance means a different
#: thing in each. The same 220 nm device is 0.22 in micrometres and 2.2e-13 in metres.
MERGE_EPS = 1e-9

#: How far along a segment, as a fraction of that segment's own length, a point must sit
#: to count as strictly inside it. Separate from ``MERGE_EPS`` because a position along
#: a segment is dimensionless while a merge distance is a length, and one constant
#: cannot be right for both under a change of unit.
PARAM_EPS = 1e-9

#: The longest physical name, in UTF-8 bytes, that comes back from Gmsh unchanged.
#: Measured with Gmsh 4.15.2: the .msh keeps the first 128 bytes of a longer name and
#: cuts a multi-byte character in two at that edge.
MAX_NAME_BYTES = 128

#: The characters ``str.splitlines`` breaks a line at. In a name they split the
#: ``$PhysicalNames`` line of the .msh, and ``read_msh`` reads two lines.
_LINE_BREAKS = frozenset("\n\r\x0b\x0c\x1c\x1d\x1e\x85\u2028\u2029")


class Geo:
    """Planar polygon tiling -> .geo text (built-in Gmsh kernel)."""

    def __init__(self, *, merge_eps: float = MERGE_EPS, param_eps: float = PARAM_EPS):
        """``merge_eps`` (a fraction of the bounding-box diagonal) must be finite and
        non-negative, ``param_eps`` (a fraction of a segment) finite and in [0, 0.5):
        at 0.5 or above no T-junction is ever split, and the tiling meshes with a crack
        along each shared edge. Zero means exact matching."""
        self.merge_eps = _length("Geo", "merge_eps", merge_eps, zero=True)
        self.param_eps = _number("Geo", "param_eps", param_eps,
                                 "a finite real number in [0, 0.5)", "",
                                 lambda x: 0.0 <= x < 0.5)
        self.point_tol = 0.0                # a length; ``render`` derives it from the input
        self._regions: list[tuple[str, np.ndarray, float | None]] = []
        self._raw: list[str] = []
        self.default_lc: float = 0.1

    # -- input -------------------------------------------------------------

    def add_region(self, name: str, vertices: Sequence[Point2], lc: float | None = None) -> "Geo":
        """Add a simple polygon (vertices in order, no repetition of the first) as a material region.

        ``name`` is the region's physical surface name, a ``str`` that comes back from
        Gmsh unchanged (see *Names* in the module docstring); regions with the same
        name form one group.
        ``vertices`` is an (n>=3, 2) array of finite Python or NumPy real coordinates;
        ``lc``, the mesh size at its vertices, is ``None`` (use ``default_lc``) or a
        finite positive real number. Text raises ``TypeError``; booleans, complex
        numbers, NaN, infinities and every other non-number raise ``ValueError``.
        """
        _check_name("Geo.add_region", "name", name)
        v = _vertices("Geo.add_region", vertices)
        if lc is not None:
            _length("Geo.add_region", "lc", lc)
        self._regions.append((name, v, lc))
        return self

    def raw(self, line: str) -> "Geo":
        """Append a raw .geo statement (e.g. a mesh size field)."""
        self._raw.append(line)
        return self

    # -- output ------------------------------------------------------------

    def render(self, boundary_names: Callable[[Point2], str] | str = "outer") -> str:
        """Return the .geo script.

        ``boundary_names`` is either one name for the whole outer boundary or a
        function mapping an outer edge midpoint to a name (see ``box_sides``). The name,
        or each name the function returns, is checked as in *Names* in the module
        docstring; an error from the function's name gives the midpoint of the edge it
        was returned for. Anything other than a ``str`` or a callable raises
        ``TypeError``.
        """
        if isinstance(boundary_names, str):
            _check_name("Geo.render", "boundary_names", boundary_names)
        elif not callable(boundary_names):
            raise TypeError(f"Geo.render: boundary_names must be a str or a callable that "
                            f"maps an outer edge midpoint to a str; got {boundary_names!r}")
        if not self._regions:
            raise ValueError("no regions added")
        if any(lc is None for _name, _v, lc in self._regions):
            # an attribute, so it is checked where it is used: a finite positive number
            _length("Geo.render", "default_lc", self.default_lc)
        diag = self.extent()
        if not np.isfinite(diag) or diag <= 0.0:
            raise ValueError(
                "Geo.render: the geometry has no extent: the bounding box of every region "
                "vertex has a zero diagonal, so every vertex is the same point. Nothing here "
                "can be measured until the geometry has a finite extent.")
        self.point_tol = self.merge_eps * diag
        pts, pt_lc = self._unique_points()
        seg_ids: dict[tuple[int, int], int] = {}
        seg_use: dict[int, int] = {}
        loops: list[list[int]] = []

        for _name, verts, _lc in self._regions:
            ids = [self._find(pts, p) for p in verts]
            loop: list[int] = []
            for k in range(len(ids)):
                a, b = ids[k], ids[(k + 1) % len(ids)]
                for s, t in self._split_edge(pts, a, b, _name):
                    key = (min(s, t), max(s, t))
                    if key not in seg_ids:
                        seg_ids[key] = len(seg_ids) + 1
                    lid = seg_ids[key]
                    seg_use[lid] = seg_use.get(lid, 0) + 1
                    loop.append(lid if (s, t) == key else -lid)
            loops.append(loop)

        out = ["// generated by gmshio.geo.Geo"]
        for i, (p, lc) in enumerate(zip(pts, pt_lc), start=1):
            out.append(f"Point({i}) = {{{_num(p[0])}, {_num(p[1])}, 0, {_num(lc)}}};")
        for (s, t), lid in seg_ids.items():
            out.append(f"Line({lid}) = {{{s + 1}, {t + 1}}};")
        names_seen: dict[str, list[int]] = {}
        for sid, ((name, _v, _lc), loop) in enumerate(zip(self._regions, loops), start=1):
            out.append(f"Curve Loop({sid}) = {{{', '.join(str(l) for l in loop)}}};")
            out.append(f"Plane Surface({sid}) = {{{sid}}};")
            names_seen.setdefault(name, []).append(sid)
        for name, sids in names_seen.items():
            out.append(f'Physical Surface("{name}") = {{{", ".join(map(str, sids))}}};')

        boundary: dict[str, list[int]] = {}
        for (s, t), lid in seg_ids.items():
            if seg_use[lid] == 1:
                mid = tuple(0.5 * (pts[s] + pts[t]))
                if isinstance(boundary_names, str):
                    bname = boundary_names
                else:
                    bname = boundary_names(mid)
                    _check_name("Geo.render", "boundary_names", bname,
                                f" (returned for the outer edge with midpoint "
                                f"({float(mid[0])!r}, {float(mid[1])!r}))")
                boundary.setdefault(bname, []).append(lid)
        for name, lids in boundary.items():
            out.append(f'Physical Curve("{name}") = {{{", ".join(map(str, lids))}}};')
        out.extend(self._raw)
        return "\n".join(out) + "\n"

    # -- helpers -----------------------------------------------------------

    def extent(self) -> float:
        """Diagonal of the bounding box of every region vertex — the one length the
        caller supplies that every tolerance here is measured against."""
        lo = np.array([np.inf, np.inf])
        hi = np.array([-np.inf, -np.inf])
        for _name, verts, _lc in self._regions:
            lo = np.minimum(lo, verts.min(axis=0))
            hi = np.maximum(hi, verts.max(axis=0))
        return float(np.hypot(*(hi - lo)))

    def _unique_points(self):
        pts: list[np.ndarray] = []
        lcs: list[float] = []
        for _name, verts, lc in self._regions:
            size = self.default_lc if lc is None else lc
            for p in verts:
                i = self._find(pts, p, missing_ok=True)
                if i is None:
                    pts.append(np.asarray(p, dtype=float))
                    lcs.append(size)
                else:
                    lcs[i] = min(lcs[i], size)
        return pts, lcs

    def _find(self, pts, p, missing_ok: bool = False):
        for i, q in enumerate(pts):
            if abs(q[0] - p[0]) <= self.point_tol and abs(q[1] - p[1]) <= self.point_tol:
                return i
        if missing_ok:
            return None
        raise RuntimeError("internal: point not registered")

    def _split_edge(self, pts, a: int, b: int, region: str = "?") -> list[tuple[int, int]]:
        """Split segment a->b at every registered point lying strictly inside it."""
        pa, pb = pts[a], pts[b]
        d = pb - pa
        L2 = float(d @ d)
        if L2 == 0:
            raise ValueError(
                f"Geo.render: region {region!r} has a zero-length edge. Two consecutive "
                f"vertices fell within the merge distance {self.point_tol:g} "
                f"({self.merge_eps:g} of the {self.extent():g}-unit bounding-box diagonal) and "
                f"became one point. Either the polygon repeats a vertex, or the feature is "
                f"finer than {self.merge_eps:g} of the geometry that contains it.")
        inside: list[tuple[float, int]] = []
        for i, q in enumerate(pts):
            if i in (a, b):
                continue
            w = q - pa
            # a perpendicular distance takes the length tolerance; the position along the
            # segment below is dimensionless and takes the dimensionless one
            cross = abs(d[0] * w[1] - d[1] * w[0]) / np.sqrt(L2)
            if cross > self.point_tol:
                continue
            s = float(w @ d) / L2
            if self.param_eps < s < 1 - self.param_eps:
                inside.append((s, i))
        chain = [a] + [i for _, i in sorted(inside)] + [b]
        return list(zip(chain[:-1], chain[1:]))


def _check_name(function: str, argument: str, value, where: str = "") -> str:
    """``value`` when it can be written as a Gmsh physical name, else raise.

    A name is written between double quotes (``Physical Surface("name")``). It must come
    back from Gmsh 4.15.2 through the .msh ``$PhysicalNames`` section and ``read_msh``
    unchanged, so it is a ``str`` without a double quote, NUL, a line break (any
    character ``str.splitlines`` breaks at) or a lone surrogate, and at most
    ``MAX_NAME_BYTES`` bytes in UTF-8. The empty name, spaces at either end,
    backslashes, tabs and other control characters and non-ASCII text all come back
    unchanged and are accepted. ``generate`` writes the script, and ``read_msh`` reads
    the .msh, in the locale's encoding, which must be able to encode a non-ASCII name.

    Anything other than a ``str`` raises ``TypeError``, a ``str`` that breaks a rule
    ``ValueError``. Both messages name ``function`` and ``argument`` (followed by
    ``where``) and give the value's ``repr``.
    """
    if not isinstance(value, str):
        raise TypeError(f"{function}: {argument}{where} must be a str, not "
                        f"{type(value).__name__}; got {value!r}")
    problem = None
    for index, ch in enumerate(value):
        if ch == '"':
            problem = f'contains a double quote (") at index {index}, which ends the name early'
        elif ch == "\x00":
            problem = f"contains NUL at index {index}, at which Gmsh ends the name"
        elif ch in _LINE_BREAKS:
            problem = (f"contains the line break {ch!r} at index {index}, which splits the "
                       f"$PhysicalNames line of the .msh")
        elif "\ud800" <= ch <= "\udfff":
            problem = (f"contains the lone surrogate {ch!r} at index {index}, which UTF-8 "
                       f"cannot encode")
        if problem:
            break
    else:
        size = len(value.encode("utf-8"))
        if size > MAX_NAME_BYTES:
            problem = (f"is {size} bytes in UTF-8; Gmsh keeps only the first "
                       f"{MAX_NAME_BYTES}")
    if problem:
        raise ValueError(f"{function}: {argument}{where} must be a name that comes back from "
                         f"Gmsh unchanged, but it {problem}; got {value!r}")
    return value


def _num(x) -> str:
    """Format a number for .geo (repr of a Python float, never numpy's)."""
    return repr(float(x))


def _is_real(value) -> bool:
    """A Python or NumPy integer or float, not a boolean."""
    return (not isinstance(value, (bool, np.bool_))
            and isinstance(value, (int, float, np.integer, np.floating)))


def _number(function: str, name: str, value, wanted: str, bounds: str, ok) -> float:
    """``value`` as a float when it is a Python or NumPy real number and ``ok(float)``.

    The rule of galerkin's public numbers (``galerkin.solve_cavity_box``): text raises
    ``TypeError``; booleans, complex numbers, arrays, ``None`` and every number that
    fails ``ok`` raise ``ValueError``. Both messages say ``function: name must be
    wanted``; the ``ValueError`` adds ``bounds``. Callers still write the value they
    were given, through ``_num``.
    """
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{function}: {name} must be {wanted}, not text; got {value!r}")
    message = (f"{function}: {name} must be {wanted}{bounds} given as a Python or NumPy "
               f"integer or float; got {value!r}")
    if not _is_real(value):
        raise ValueError(message)
    try:
        number = float(value)
    except OverflowError:                       # a Python int beyond the float range
        raise ValueError(message) from None
    if not ok(number):                          # every ``ok`` is false for NaN
        raise ValueError(message)
    return number


def _length(function: str, name: str, value, *, zero: bool = False) -> float:
    """A finite length or mesh size above zero (at or above zero with ``zero=True``)."""
    if zero:
        return _number(function, name, value, "a finite non-negative real number",
                       f" (0 <= {name} < inf)", lambda x: 0.0 <= x < float("inf"))
    return _number(function, name, value, "a finite positive real number",
                   f" (0 < {name} < inf)", lambda x: 0.0 < x < float("inf"))


def _vertices(function: str, vertices) -> np.ndarray:
    """An (n>=3, 2) float array of finite Python or NumPy real coordinates."""
    try:
        cells = np.asarray(vertices, dtype=object)
    except ValueError:                          # a ragged sequence numpy will not hold
        cells = np.empty(0, dtype=object)
    if cells.ndim != 2 or cells.shape[1] != 2 or len(cells) < 3:
        raise ValueError(f"{function}: vertices must be an (n>=3, 2) array")
    v = np.empty(cells.shape)
    for index, x in np.ndenumerate(cells):
        if isinstance(x, (str, bytes)):
            raise TypeError(f"{function}: vertices must be finite real coordinates, not "
                            f"text; got {x!r}")
        if not _is_real(x):
            raise ValueError(f"{function}: vertices must be finite real coordinates given "
                             f"as Python or NumPy integers or floats; got {x!r}")
        try:
            v[index] = float(x)
        except OverflowError:                   # a Python int beyond the float range
            v[index] = np.inf
        if not np.isfinite(v[index]):
            raise ValueError(f"{function}: vertices must be finite real coordinates; "
                             f"got {x!r}")
    return v


def box_sides(xmin: float, xmax: float, ymin: float, ymax: float, eps: float = MERGE_EPS
              ) -> Callable[[Point2], str]:
    """Boundary namer for a rectangular domain: left / right / bottom / top.

    ``eps`` is a fraction of the box's own diagonal, not a distance. The same box is
    6 x 4 written in micrometres and 6e-6 x 4e-6 written in metres; a fixed distance
    names every edge of the second one "outer" and the solver loses its boundaries.

    Every bound is a finite real number with ``xmin < xmax`` and ``ymin < ymax``, and the
    box's width, height and diagonal are finite. ``eps`` is a finite real number at or
    above zero, and ``eps`` times the diagonal is less than half the shorter side, so no
    point is within the tolerance of two opposite sides. Text raises ``TypeError``;
    booleans, complex numbers, arrays, ``None`` and every other value outside these
    ranges raise ``ValueError`` naming the argument. Bounds are compared as Python
    floats, like the vertices they name, so NumPy float32 bounds are not subtracted in
    float32.

    Deliberately a twin of ``meshine.box_sides``: gmshio must not import meshine
    (Gmsh is GPL and stays isolated), so the two are kept identical by hand.
    """
    def real(name, value, non_negative=False):
        wanted = "a finite non-negative real number" if non_negative else "a finite real number"
        bounds = f" (0 <= {name} < inf)" if non_negative else ""
        if isinstance(value, (str, bytes)):
            raise TypeError(f"box_sides: {name} must be {wanted}, not text; got {value!r}")
        message = (f"box_sides: {name} must be {wanted}{bounds} given as a Python or NumPy "
                   f"integer or float; got {value!r}")
        if (isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, float, np.integer, np.floating))):
            raise ValueError(message)
        try:
            number = float(value)
        except OverflowError:                   # a Python int beyond the float range
            raise ValueError(message) from None
        if not np.isfinite(number) or (non_negative and number < 0):
            raise ValueError(message)
        return number

    given = {"xmin": xmin, "xmax": xmax, "ymin": ymin, "ymax": ymax}
    x0, x1, y0, y1 = (real(name, value) for name, value in given.items())
    for lo, hi, a, b in (("xmin", "xmax", x0, x1), ("ymin", "ymax", y0, y1)):
        if not a < b:
            raise ValueError(f"box_sides: need {lo} < {hi}; got {lo}={given[lo]!r}, "
                             f"{hi}={given[hi]!r}")
    with np.errstate(over="ignore"):
        width, height = x1 - x0, y1 - y0
        diagonal = float(np.hypot(width, height))
    if not np.isfinite([width, height, diagonal]).all():
        raise ValueError(f"box_sides: the box is too large: its width, height and diagonal "
                         f"must be finite; got xmin={xmin!r}, xmax={xmax!r}, ymin={ymin!r}, "
                         f"ymax={ymax!r}")
    tol = real("eps", eps, non_negative=True) * diagonal
    half = min(width, height) / 2
    if not tol < half:
        raise ValueError(f"box_sides: eps is too large for this box: eps times the diagonal, "
                         f"{tol!r}, must be less than half the shorter side, {half!r}, or a "
                         f"point is within it of two opposite sides; got eps={eps!r}")

    def namer(mid: Point2) -> str:
        x, y = mid
        if abs(x - x0) <= tol:
            return "left"
        if abs(x - x1) <= tol:
            return "right"
        if abs(y - y0) <= tol:
            return "bottom"
        if abs(y - y1) <= tol:
            return "top"
        return "outer"
    return namer


# ---------------------------------------------------------------------------
# ready-made geometries
# ---------------------------------------------------------------------------

def rib_waveguide(core_width: float = 3.0, core_thickness: float = 1.0,
                  slab_thickness: float = 0.0, domain_width: float = 18.0,
                  substrate_thickness: float = 10.0, cladding_thickness: float = 3.0,
                  lc_core: float = 0.1, lc_far: float = 0.5) -> str:
    """Rib waveguide cross-section as used in the Hadley (2002) benchmark.

    Regions: ``core`` (rib plus the outer slab of thickness ``slab_thickness``),
    ``box`` (substrate below y=0) and ``clad`` (above). Boundary curves are
    named left/right/bottom/top. Lengths in micrometres in the benchmark
    (width 3, thickness 1, slab 0..0.7, wavelength 1.15).

    The rib is ``core_width`` wide and ``core_thickness`` tall, centred at x=0 on
    y=0; the domain spans ``domain_width`` in x, from y=-``substrate_thickness``
    up to y=``cladding_thickness``. ``cladding_thickness`` is therefore the height
    of the top boundary above y=0, not the cladding above the rib. ``lc_core`` is
    the mesh size in the core, growing to ``lc_far`` within three core thicknesses.

    Every length and both mesh sizes must be a finite, strictly positive real
    number (``0 < value < inf``), except ``slab_thickness``, which may be zero.
    Each is a Python ``int`` or ``float`` or a NumPy integer or floating scalar.
    The parts must fit: ``slab_thickness < core_thickness``, ``core_width <
    domain_width`` and ``core_thickness < cladding_thickness``. The call raises
    before any text is written: ``TypeError`` for text, ``ValueError`` for
    anything else out of range, a boolean, a complex number, an array or ``None``;
    the message names the argument. A tiling finer than ``MERGE_EPS`` of the
    domain is still refused later, by ``Geo.render``.
    """
    f = "rib_waveguide"
    width = _length(f, "core_width", core_width)
    h = _length(f, "core_thickness", core_thickness)
    t = _length(f, "slab_thickness", slab_thickness, zero=True)
    for name, value in (("domain_width", domain_width),
                        ("substrate_thickness", substrate_thickness),
                        ("cladding_thickness", cladding_thickness),
                        ("lc_core", lc_core), ("lc_far", lc_far)):
        _length(f, name, value)
    if not t < h:
        raise ValueError(f"{f}: slab_thickness must be in [0, core_thickness), here "
                         f"[0, {h!r}); got {slab_thickness!r}")
    if not width < float(domain_width):
        raise ValueError(f"{f}: need core_width < domain_width, so that the rib fits "
                         f"inside the domain; got core_width={core_width!r}, "
                         f"domain_width={domain_width!r}")
    if not h < float(cladding_thickness):
        raise ValueError(f"{f}: need core_thickness < cladding_thickness: "
                         f"cladding_thickness is the height of the top boundary above y=0 "
                         f"and must clear the rib; got core_thickness={core_thickness!r}, "
                         f"cladding_thickness={cladding_thickness!r}")
    w, h, t = core_width / 2, core_thickness, slab_thickness
    W, B, C = domain_width / 2, substrate_thickness, cladding_thickness
    g = Geo()
    g.default_lc = lc_far
    if t == 0:
        core = [(-w, 0), (w, 0), (w, h), (-w, h)]
        clad = [(-W, 0), (-w, 0), (-w, h), (w, h), (w, 0), (W, 0), (W, C), (-W, C)]
    else:
        core = [(-W, 0), (W, 0), (W, t), (w, t), (w, h), (-w, h), (-w, t), (-W, t)]
        clad = [(-W, t), (-w, t), (-w, h), (w, h), (w, t), (W, t), (W, C), (-W, C)]
    box = [(-W, -B), (W, -B), (W, 0), (-W, 0)]
    g.add_region("core", core, lc=lc_core)
    g.add_region("box", box, lc=lc_far)
    g.add_region("clad", clad, lc=lc_far)
    # size = lc_core on the core, growing linearly to lc_far within 3 core thicknesses
    g.raw("Field[1] = Distance; Field[1].SurfacesList = {1}; Field[1].Sampling = 200;")
    g.raw(f"Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = {_num(lc_core)}; "
          f"Field[2].SizeMax = {_num(lc_far)}; Field[2].DistMin = 0; Field[2].DistMax = {_num(3 * h)};")
    g.raw("Background Field = 2;")
    g.raw("Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0;")
    return g.render(box_sides(-W, W, -B, C))


def circular_fiber(core_radius: float, domain_radius: float, lc_core: float,
                   lc_clad: float | None = None, core_name: str = "core",
                   clad_name: str = "clad", boundary_name: str = "outer") -> str:
    """Step-index fiber cross-section: circular core inside a circular cladding.

    Regions ``core`` and ``clad``; the outer circle is the physical curve
    ``outer``. Built from exact circle arcs, so mesh nodes lie on the true
    circle (the discretisation error is the usual O(h^2) polygonal one).

    ``core_radius``, ``domain_radius``, ``lc_core`` and ``lc_clad`` (the mesh
    sizes on the core and outer circles) must each be a finite, strictly positive
    real number (``0 < value < inf``) given as a Python ``int`` or ``float`` or a
    NumPy integer or floating scalar, with ``core_radius < domain_radius``.
    ``lc_clad=None`` means ``4 * lc_core``, which must itself be finite. The call
    raises before any text is written: ``TypeError`` for text, ``ValueError`` for
    anything else out of range, a boolean, a complex number, an array or ``None``
    (other than ``lc_clad``); the message names the argument.

    ``core_name``, ``clad_name`` and ``boundary_name`` are checked as in *Names* in the
    module docstring, and ``core_name`` must differ from ``clad_name``: Gmsh 4.15.2 refuses a second
    physical surface of the same name and leaves the cladding without one. The
    boundary may share a name with either region.
    """
    f = "circular_fiber"
    a = _length(f, "core_radius", core_radius)
    R = _length(f, "domain_radius", domain_radius)
    _length(f, "lc_core", lc_core)
    if lc_clad is not None:
        _length(f, "lc_clad", lc_clad)
    if not a < R:
        raise ValueError(f"{f}: need 0 < core_radius < domain_radius; got "
                         f"core_radius={core_radius!r}, domain_radius={domain_radius!r}")
    if lc_clad is None:
        with np.errstate(over="ignore"):        # a NumPy scalar would warn, then give inf
            lc_clad = lc_core * 4
        if not np.isfinite(float(lc_clad)):
            raise ValueError(f"{f}: lc_clad defaults to 4 * lc_core, which is not finite "
                             f"for lc_core={lc_core!r}; give lc_clad")
    for name, value in (("core_name", core_name), ("clad_name", clad_name),
                        ("boundary_name", boundary_name)):
        _check_name(f, name, value)
    if core_name == clad_name:
        raise ValueError(f"{f}: core_name and clad_name must differ, or Gmsh gives the "
                         f"cladding no physical surface; got {core_name!r} for both")
    a, R = core_radius, domain_radius
    lines = ["// generated by gmshio.geo.circular_fiber",
             f"Point(1) = {{0, 0, 0, {_num(lc_core)}}};"]
    for i, (x, y) in enumerate([(a, 0), (0, a), (-a, 0), (0, -a)], start=2):
        lines.append(f"Point({i}) = {{{_num(x)}, {_num(y)}, 0, {_num(lc_core)}}};")
    for i, (x, y) in enumerate([(R, 0), (0, R), (-R, 0), (0, -R)], start=6):
        lines.append(f"Point({i}) = {{{_num(x)}, {_num(y)}, 0, {_num(lc_clad)}}};")
    lines += ["Circle(1) = {2, 1, 3}; Circle(2) = {3, 1, 4}; Circle(3) = {4, 1, 5}; Circle(4) = {5, 1, 2};",
              "Circle(5) = {6, 1, 7}; Circle(6) = {7, 1, 8}; Circle(7) = {8, 1, 9}; Circle(8) = {9, 1, 6};",
              "Curve Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1};",
              "Curve Loop(2) = {5, 6, 7, 8}; Plane Surface(2) = {2, 1};",
              f'Physical Surface("{core_name}") = {{1}};',
              f'Physical Surface("{clad_name}") = {{2}};',
              f'Physical Curve("{boundary_name}") = {{5, 6, 7, 8}};']
    return "\n".join(lines) + "\n"


def box_cavity(a: float, b: float, d: float, lc: float, volume_name: str = "cavity",
               boundary_name: str = "pec") -> str:
    """Rectangular box [0,a]x[0,b]x[0,d] (OpenCASCADE kernel), all six faces tagged ``pec``.

    ``a``, ``b`` and ``d`` are the side lengths along x, y and z and ``lc`` the mesh size
    at the box corners, all in the script's own length unit. Each must be a finite,
    strictly positive real number (``0 < value < inf``) given as a Python ``int`` or
    ``float`` or a NumPy integer or floating scalar. The call raises before any text is
    written: ``TypeError`` for text (``"1"``), ``ValueError`` for zero, a negative
    number, NaN, an infinity, a boolean, a complex number, an array or ``None``. Either
    message names the argument. The volume is tagged ``volume_name`` and the six faces
    ``boundary_name``, each checked as in *Names* in the module docstring; the two may
    be the same name.
    """
    for name, value in (("a", a), ("b", b), ("d", d), ("lc", lc)):
        _length("box_cavity", name, value)
    _check_name("box_cavity", "volume_name", volume_name)
    _check_name("box_cavity", "boundary_name", boundary_name)
    return "\n".join([
        "// generated by gmshio.geo.box_cavity",
        'SetFactory("OpenCASCADE");',
        f"Box(1) = {{0, 0, 0, {_num(a)}, {_num(b)}, {_num(d)}}};",
        f"MeshSize {{ PointsOf{{ Volume{{1}}; }} }} = {_num(lc)};",
        f'Physical Volume("{volume_name}") = {{1}};',
        f'Physical Surface("{boundary_name}") = {{1, 2, 3, 4, 5, 6}};',
    ]) + "\n"
