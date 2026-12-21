"""Cases and closed forms of the rotating-machine checks (tests/galerkin/test_rotating_machine*.py).

SL: a slotless 4-pole machine with a radial sinusoidal magnet; SV: a solid copper rotor turning in the field of a DC
winding; CG: a 12-slot / 8-pole machine (cogging); RL: SL without magnet, voltage-driven. The closed forms solve
every annular layer per harmonic e^{in theta}: r^n, r^-n (or I_n, K_n of sqrt(i n Omega mu0 sigma) r in a conductor
seen from the rotor) plus a particular solution, with A and nu dA/dr continuous, regular at r = 0 and A = 0 outside.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.special import iv, ivp, kv, kvp

from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh
from galerkin.rotating_machine import solve_rotating_machine, solve_rotating_machine_static

MM = 1e-3
LENGTH = 0.05
IRON = 1000.0
B_REM = 1.2
RECOIL = 1.05
TURNS = 10.0
WALLS = {"outer": 0.0}


# -- meshes ---------------------------------------------------------------------------------------------------------

def regioned(mesh, name_of):
    """The mesh with regions renamed per element by name_of(old name, r, theta) of the centroid."""
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    r, th = np.hypot(c[:, 0], c[:, 1]), np.mod(np.arctan2(c[:, 1], c[:, 0]), 2*np.pi)
    old = [mesh.region_names[k] for k in mesh.regions]
    labels = [name_of(o, ri, ti) for o, ri, ti in zip(old, r, th)]
    names = sorted(set(labels), key=labels.index)
    regions = np.array([names.index(lab) for lab in labels])
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, regions, names)


def _sector(theta, centre, width):
    d = np.angle(np.exp(1j*(theta - centre)))
    return abs(d) < width/2


def sl_meshes(n_theta=96, diagonals="uniform"):
    s = n_theta//96
    rotor = disk_mesh([20*MM, 24*MM, 25*MM], [8*s, 4*s, 2*s], n_theta, ["rotor_iron", "magnet", "rotor_gap"],
                      diagonals=diagonals)
    stator = layered_annulus_mesh(25*MM, [26*MM, 30*MM, 40*MM], [2*s, 4*s, 5*s], n_theta,
                                  ["stator_gap", "band", "yoke"], diagonals=diagonals)

    def side(old, r, th):
        if old != "band":
            return old
        for k in range(4):
            if _sector(th, k*np.pi/2, np.pi/6):
                return f"side{k}"
        return "band"
    return rotor, regioned(stator, side)


SL_WINDING = {"a": {f"side{k}": TURNS*(-1)**k for k in range(4)}}
SL_MU = {"rotor_iron": IRON, "rotor_gap": 1.0, "stator_gap": 1.0, "band": 1.0, "yoke": IRON,
         **{f"side{k}": 1.0 for k in range(4)}}


def sl_remanence(x, y, p=2):
    th = np.arctan2(y, x)
    b = B_REM*np.cos(p*th)
    return np.stack([b*np.cos(th), b*np.sin(th)], axis=1)


SL_MAGNET = {"magnet": (sl_remanence, RECOIL)}
SL_NO_MAGNET = {"magnet": ((0.0, 0.0), RECOIL)}


def sv_meshes(n_theta=96, diagonals="uniform"):
    s = n_theta//96
    rotor = disk_mesh([20*MM, 23*MM], [10*s, 3*s], n_theta, ["copper", "rotor_gap"], diagonals=diagonals)
    stator = layered_annulus_mesh(23*MM, [26*MM, 30*MM, 40*MM], [3*s, 4*s, 5*s], n_theta,
                                  ["stator_gap", "band", "yoke"], diagonals=diagonals)

    def side(old, r, th):
        if old != "band":
            return old
        for k in range(2):
            if _sector(th, k*np.pi, np.pi/3):
                return f"side{k}"
        return "band"
    return rotor, regioned(stator, side)


SV_WINDING = {"a": {"side0": TURNS, "side1": -TURNS}}
SV_MU = {"copper": 1.0, "rotor_gap": 1.0, "stator_gap": 1.0, "band": 1.0, "yoke": IRON, "side0": 1.0, "side1": 1.0}
SV_SIGMA = 5.8e7
SV_SPEED = 274.0
SV_CURRENT = 100.0


def cg_meshes(n_theta=384, diagonals="uniform"):
    s = n_theta/384
    rotor = disk_mesh([20*MM, 24*MM, 25*MM], [int(8*s), int(4*s), int(2*s)], n_theta,
                      ["rotor_iron", "magnet", "rotor_gap"], diagonals=diagonals)
    stator = layered_annulus_mesh(25*MM, [26*MM, 34*MM, 40*MM], [int(2*s), int(8*s), int(5*s)], n_theta,
                                  ["stator_gap", "slots", "yoke"], diagonals=diagonals)
    def pole(old, r, th):
        if old != "magnet":
            return old
        for k in range(8):
            if _sector(th, k*np.pi/4, 40*2*np.pi/384):
                return f"pole{k}"
        return "interpole"

    def slot(old, r, th):
        if old != "slots":
            return old
        for m in range(12):
            if _sector(th, m*np.pi/6 + np.pi/12, 12*2*np.pi/384):
                return f"slot{m}"
        return "teeth"
    return regioned(rotor, pole), regioned(stator, slot)


def cg_remanence(sign):
    def br(x, y):
        th = np.arctan2(y, x)
        return np.stack([sign*B_REM*np.cos(th), sign*B_REM*np.sin(th)], axis=1)
    return br


CG_MAGNET = {f"pole{k}": (cg_remanence((-1)**k), RECOIL) for k in range(8)}
CG_MU = {"rotor_iron": IRON, "interpole": 1.0, "rotor_gap": 1.0, "stator_gap": 1.0, "teeth": IRON, "yoke": IRON,
         **{f"slot{m}": 1.0 for m in range(12)}}


def merged(rotor, stator, shift=0, rotor_angle=0.0):
    """One conforming mesh: the rotor turned by rotor_angle (= shift pitches), its circle nodes merged into the
    stator's. Returns (mesh, rotor node map, stator node map, element offset of the stator)."""
    r_r = np.hypot(*rotor.nodes.T)
    r_s = np.hypot(*stator.nodes.T)
    rc = np.flatnonzero(np.abs(r_r - r_r.max()) <= 1e-9*r_r.max())
    sc = np.flatnonzero(np.abs(r_s - r_s.min()) <= 1e-9*r_s.min())
    n = len(rc)
    j_r = np.rint(np.mod(np.arctan2(rotor.nodes[rc, 1], rotor.nodes[rc, 0]), 2*np.pi)/(2*np.pi/n)).astype(int) % n
    j_s = np.rint(np.mod(np.arctan2(stator.nodes[sc, 1], stator.nodes[sc, 0]), 2*np.pi)/(2*np.pi/n)).astype(int) % n
    stator_at = np.empty(n, dtype=int)
    stator_at[j_s] = sc
    cos, sin = np.cos(rotor_angle), np.sin(rotor_angle)
    turned = rotor.nodes @ np.array([[cos, sin], [-sin, cos]])
    keep = np.ones(len(rotor.nodes), dtype=bool)
    keep[rc] = False
    rotor_map = np.full(len(rotor.nodes), -1)
    rotor_map[keep] = len(stator.nodes) + np.arange(keep.sum())
    rotor_map[rc] = stator_at[(j_r + shift) % n]
    nodes = np.concatenate([stator.nodes, turned[keep]])
    triangles = np.concatenate([stator.triangles, rotor_map[rotor.triangles]])
    names = list(stator.region_names) + list(rotor.region_names)
    regions = np.concatenate([stator.regions, rotor.regions + len(stator.region_names)])
    mesh = Mesh(nodes, triangles, stator.boundary, stator.boundary_edges, regions, names)
    return mesh, rotor_map, np.arange(len(stator.nodes)), len(stator.triangles)


# -- closed forms ---------------------------------------------------------------------------------------------------

class Layer:
    """An annulus r_in < r < r_out of relative permeability mu; conducting (sigma, angular frequency omega seen in
    its own frame) or not; with particular solutions p(n, r), dp(n, r) per harmonic."""

    def __init__(self, r_in, r_out, mu, sigma=0.0, omega=0.0, particular=None):
        self.r_in, self.r_out, self.mu, self.sigma, self.omega = r_in, r_out, mu, sigma, omega
        self.particular = particular

    def basis(self, n, r):
        """(f1, f1', f2, f2') of the homogeneous solutions, scaled to stay finite: (r/r_out)^n, (r_in/r)^n, or
        I_n(k r)/I_n(k r_out) and K_n(k r)/K_n(k r_in) in a conductor."""
        if self.sigma and self.omega:
            k = np.sqrt(1j*n*self.omega*mu_0*self.mu*self.sigma)
            i_ref = iv(n, k*self.r_out)
            k_ref = kv(n, k*self.r_in) if self.r_in > 0 else 1.0
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                return iv(n, k*r)/i_ref, k*ivp(n, k*r)/i_ref, kv(n, k*r)/k_ref, k*kvp(n, k*r)/k_ref
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            f1 = (r/self.r_out)**n
            f2 = (self.r_in/r)**n if self.r_in > 0 else np.zeros_like(np.asarray(r, dtype=float))
            return f1, n*f1/r, f2, -n*f2/r


def harmonic(layers, n, source):
    """Coefficients per layer of harmonic n (complex), layer 0 regular at r = 0, A = 0 at the last r_out.
    source(layer index, n) -> (p(r), dp(r)) callables or None."""
    m = len(layers)
    size = 1 + 2*(m - 1)
    mat = np.zeros((size, size), dtype=complex)
    rhs = np.zeros(size, dtype=complex)

    def cols(i):
        return [0] if i == 0 else [1 + 2*(i - 1), 2 + 2*(i - 1)]

    def values(i, r):
        f1, d1, f2, d2 = layers[i].basis(n, r)
        if i == 0:
            return [f1], [d1]
        return [f1, f2], [d1, d2]

    def part(i, r):
        s = source(i, n)
        return (0.0, 0.0) if s is None else (s[0](r), s[1](r))
    row = 0
    for i in range(m - 1):
        r = layers[i].r_out
        nu_a, nu_b = 1/(mu_0*layers[i].mu), 1/(mu_0*layers[i + 1].mu)
        fa, da = values(i, r)
        fb, db = values(i + 1, r)
        pa, pb = part(i, r), part(i + 1, r)
        for c, v in zip(cols(i), fa):
            mat[row, c] += v
        for c, v in zip(cols(i + 1), fb):
            mat[row, c] -= v
        rhs[row] = pb[0] - pa[0]
        for c, v in zip(cols(i), da):
            mat[row + 1, c] += nu_a*v
        for c, v in zip(cols(i + 1), db):
            mat[row + 1, c] -= nu_b*v
        rhs[row + 1] = nu_b*pb[1] - nu_a*pa[1]
        row += 2
    r = layers[-1].r_out
    f, _ = values(m - 1, r)
    for c, v in zip(cols(m - 1), f):
        mat[row, c] += v
    rhs[row] = -part(m - 1, r)[0]
    x = np.linalg.solve(mat, rhs)
    residual = np.abs(mat @ x - rhs).max()/max(np.abs(rhs).max(), 1e-300)
    assert residual < 1e-9, residual
    coeffs = [x[cols(i)] for i in range(m)]

    def a(r, derivative=False):
        r = np.asarray(r, dtype=float)
        out = np.zeros(r.shape, dtype=complex)
        for i, layer in enumerate(layers):
            inside = (r >= layer.r_in) & (r <= layer.r_out) if i else (r <= layer.r_out)
            if i:
                inside &= ~(r <= layers[i - 1].r_out)
            if not np.any(inside):
                continue
            rr = r[inside]
            f, d = values(i, rr)
            v = sum(cf*(dd if derivative else ff) for cf, ff, dd in zip(coeffs[i], f, d))
            s = source(i, n)
            if s is not None:
                v = v + (s[1](rr) if derivative else s[0](rr))
            out[inside] = v
        return out
    return a


def magnet_particular(b_n):
    """Radial remanence Re[b_n e^{in theta}] e_r: lap A = (1/r) dB_r/dtheta -> a = C r, C = i n b_n / (1 - n^2)."""
    def make(n):
        c = 1j*n*b_n/(1 - n**2)
        return (lambda r: c*r), (lambda r: c + 0*r)
    return make


def current_particular(j_n):
    """Uniform-in-r J = Re[j_n e^{in theta}]: a'' + a'/r - n^2 a/r^2 = -mu0 j_n."""
    def make(n):
        if n == 2:
            c = -mu_0*j_n/4
            return (lambda r: c*r**2*np.log(r)), (lambda r: c*(2*r*np.log(r) + r))
        c = -mu_0*j_n/(4 - n**2)
        return (lambda r: c*r**2), (lambda r: 2*c*r)
    return make


def winding_harmonic(sides, n, current, r_in, r_out):
    """j_n of a winding of annular sectors [(centre, width, signed turns)] carrying current, spread over r_in..r_out:
    J = Re[sum_n j_n e^{in theta}], j_n = (1/pi) int J e^{-in theta}."""
    area = lambda width: 0.5*width*(r_out**2 - r_in**2)        # noqa: E731
    total = 0j
    for centre, width, turns in sides:
        density = turns*current/area(width)
        total += density/np.pi*np.exp(-1j*n*centre)*2*np.sin(n*width/2)/n
    return total


SL_SIDES = [(k*np.pi/2, np.pi/6, TURNS*(-1)**k) for k in range(4)]
SV_SIDES = [(0.0, np.pi/3, TURNS), (np.pi, np.pi/3, -TURNS)]


def sl_layers():
    return [Layer(0, 20*MM, IRON), Layer(20*MM, 24*MM, RECOIL), Layer(24*MM, 26*MM, 1.0), Layer(26*MM, 30*MM, 1.0),
            Layer(30*MM, 40*MM, IRON)]


def sl_field(rotor_angle=0.0, current=0.0, n_max=4001):
    """{n: a_n(r)} of SL in the stator frame: the magnet (harmonic 2, turned by rotor_angle) and the winding."""
    layers = sl_layers()
    out = {}
    for n in range(2, n_max + 1, 4):
        b = B_REM*np.exp(-2j*rotor_angle) if n == 2 else 0.0
        j = winding_harmonic(SL_SIDES, n, current, 26*MM, 30*MM) if current else 0.0
        if b == 0 and j == 0:
            continue

        def source(i, nn, b=b, j=j):
            if i == 1 and b:
                return magnet_particular(b)(nn)
            if i == 3 and j:
                return current_particular(j)(nn)
            return None
        out[n] = harmonic(layers, n, source)
    return out


def field_value(field, x, y):
    r, th = np.hypot(x, y), np.arctan2(y, x)
    return sum(np.real(a(r)*np.exp(1j*n*th)) for n, a in field.items())


def gap_torque(field, r, length=LENGTH):
    """Maxwell-stress torque at radius r in a source-free gap: -(L pi r / mu0) sum Re(i n a_n conj(a_n'))."""
    total = 0.0
    for n, a in field.items():
        total += np.real(1j*n*a(np.array([r]))[0]*np.conj(a(np.array([r]), True)[0]))
    return -length*np.pi*r/mu_0*total


def flux_linkage(field, sides, r_in, r_out, length=LENGTH, points=60):
    """L sum turns/area int A dS over annular sectors, Gauss-Legendre in r, exact in theta."""
    x, w = np.polynomial.legendre.leggauss(points)
    r = 0.5*(r_out - r_in)*x + 0.5*(r_out + r_in)
    w = 0.5*(r_out - r_in)*w
    total = 0.0
    for centre, width, turns in sides:
        area = 0.5*width*(r_out**2 - r_in**2)
        for n, a in field.items():
            radial = np.sum(w*r*a(r))
            angular = np.exp(1j*n*centre)*2*np.sin(n*width/2)/n
            total += turns/area*np.real(radial*angular)
    return length*total


def sv_steady(n_max=199):
    """(torque on the rotor, rotor loss) of SV in steady state."""
    torque, loss = 0.0, 0.0
    r_gap = 24.5*MM
    xg, wg = np.polynomial.legendre.leggauss(200)
    rr = 0.5*20*MM*(xg + 1)
    ww = 0.5*20*MM*wg
    for n in range(1, n_max + 1, 2):
        j = winding_harmonic(SV_SIDES, n, SV_CURRENT, 26*MM, 30*MM)
        layers = [Layer(0, 20*MM, 1.0, SV_SIGMA, SV_SPEED), Layer(20*MM, 26*MM, 1.0),   # omega per n: n Omega
                  Layer(26*MM, 30*MM, 1.0), Layer(30*MM, 40*MM, IRON)]

        def source(i, nn, j=j):
            return current_particular(j)(nn) if i == 2 else None
        a = harmonic(layers, n, source)
        torque += gap_torque({n: a}, r_gap)
        w = n*SV_SPEED
        loss += LENGTH*SV_SIGMA*np.pi*w**2*np.sum(ww*rr*np.abs(a(rr))**2)
    return torque, loss


# -- runs -----------------------------------------------------------------------------------------------------------

def sl_static(n_theta, angles, current=0.0, magnet=True, diagonals="uniform"):
    rotor, stator = sl_meshes(n_theta, diagonals)
    return rotor, stator, solve_rotating_machine_static(
        rotor, stator, rotor_angle=angles, relative_permeability=SL_MU, length=LENGTH,
        integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=SL_MAGNET if magnet else SL_NO_MAGNET,
        windings=SL_WINDING, current={"a": current}, prescribed_magnetic_vector_potential=WALLS)


def sl_turning(n_theta, periods=2, pitches=1, scheme="bdf2", diagonals="uniform", **kw):
    rotor, stator = sl_meshes(n_theta, diagonals)
    speed = 50*np.pi                          # 50 Hz electrical, p = 2
    pitch = 2*np.pi/n_theta
    dt = pitches*pitch/speed
    steps = int(round(periods*np.pi/(pitches*pitch)))
    t = dt*np.arange(steps + 1)
    return rotor, stator, solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=pitches*pitch*np.arange(steps + 1), relative_permeability=SL_MU,
        length=LENGTH, integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=SL_MAGNET, windings=SL_WINDING,
        prescribed_magnetic_vector_potential=WALLS, initial_state="magnetostatic", time_integration=scheme, **kw)


def sv_run(n_theta, duration, pitches=1, scheme="bdf2", diagonals="uniform"):
    rotor, stator = sv_meshes(n_theta, diagonals)
    pitch = 2*np.pi/n_theta
    dt = pitches*pitch/SV_SPEED
    steps = int(round(duration/dt))
    t = dt*np.arange(steps + 1)
    return rotor, stator, solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=pitches*pitch*np.arange(steps + 1), relative_permeability=SV_MU,
        length=LENGTH, integration_annulus_radii=(20*MM, 26*MM), windings=SV_WINDING, current={"a": SV_CURRENT},
        electrical_conductivity={"copper": SV_SIGMA}, prescribed_magnetic_vector_potential=WALLS,
        time_integration=scheme)


def cg_static(n_theta, angles, diagonals="uniform"):
    rotor, stator = cg_meshes(n_theta, diagonals)
    return rotor, stator, solve_rotating_machine_static(
        rotor, stator, rotor_angle=angles, relative_permeability=CG_MU, length=LENGTH,
        integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=CG_MAGNET,
        prescribed_magnetic_vector_potential=WALLS)


def magnetostatic_merged(rotor, stator, shift, mu, magnets, windings=None, current=0.0):
    """solve_magnetostatics on the merged mesh at rotor angle shift pitches: every magnet element its own region
    (the remanence at its centroid, turned into the stator frame); winding sides as conductors carrying turns x I.
    Returns (result, merged mesh, rotor node map)."""
    from galerkin.magnetostatics import solve_magnetostatics
    n = len(np.flatnonzero(np.abs(np.hypot(*stator.nodes.T) - np.hypot(*stator.nodes.T).min()) <= 1e-9))
    angle = 2*np.pi*shift/n
    mesh, rotor_map, _, offset = merged(rotor, stator, shift, angle)
    names = list(mesh.region_names)
    regions = mesh.regions.copy()
    table = {name: mu[name] for name in names if name in mu}
    centroid = rotor.nodes[rotor.triangles].mean(axis=1)
    cos, sin = np.cos(angle), np.sin(angle)
    turn = np.array([[cos, -sin], [sin, cos]])
    pm = {}
    for name, (br, recoil) in (magnets or {}).items():
        cells = np.flatnonzero(rotor.regions == rotor.region_names.index(name))
        values = br(centroid[cells, 0], centroid[cells, 1]) if callable(br) else np.tile(br, (len(cells), 1))
        for e, v in zip(cells, values):
            label = f"{name}#{e}"
            names.append(label)
            regions[offset + e] = len(names) - 1
            pm[label] = (tuple(turn @ v), recoil)
    used = sorted(set(regions))
    remap = {old: i for i, old in enumerate(used)}
    names = [names[i] for i in used]
    regions = np.array([remap[r] for r in regions])
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, regions, names)
    table = {k: v for k, v in table.items() if k in names}
    conductors = None
    if windings and current:
        conductors = {region: (region, turns*current) for spec in windings.values() for region, turns in spec.items()}
    result = solve_magnetostatics(mesh, relative_permeability=table, permanent_magnet=pm or None,
                                  conductors=conductors, prescribed_magnetic_vector_potential=WALLS)
    return result, mesh, rotor_map


def transient_still_rotor(n_theta=96, steps=40, dt=1e-4, diagonals="uniform"):
    """T5b: SV with the rotor held at 0 and the stator side0 a solid copper conductor driven by
    e(t) = sin(2 pi 50 t), the rotor shorted; against solve_transient_eddy_current on the merged mesh.
    Returns (relative max difference of A, relative max difference of the conductor currents)."""
    from galerkin.transient_eddy_current import solve_transient_eddy_current
    rotor, stator = sv_meshes(n_theta, diagonals)
    t = dt*np.arange(steps + 1)
    field = lambda tt: np.sin(2*np.pi*50*tt)      # noqa: E731
    mu = {k: v for k, v in SV_MU.items()}
    r = solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=np.zeros(len(t)), relative_permeability=mu, length=LENGTH,
        integration_annulus_radii=(20*MM, 26*MM), electrical_conductivity={"copper": SV_SIGMA, "side0": SV_SIGMA},
        electric_field={"side0": field}, prescribed_magnetic_vector_potential=WALLS)
    mesh, rotor_map, _, _ = merged(rotor, stator)
    sigma = {name: (SV_SIGMA if name in ("copper", "side0") else 0.0) for name in mesh.region_names}
    ref = solve_transient_eddy_current(
        mesh, time=t, electrical_conductivity=sigma, conductors={"cu": "copper", "s0": "side0"},
        electric_field={"cu": 0.0, "s0": field}, relative_permeability=mu, prescribed_magnetic_vector_potential=WALLS)
    a = ref.magnetic_vector_potential
    da = max(abs(a[:, :len(stator.nodes)] - r.stator_magnetic_vector_potential).max(),
             abs(a[:, rotor_map] - r.rotor_magnetic_vector_potential).max())/abs(a).max()
    # the machine's conductor currents from its own A by the same BDF2 differences
    currents = []
    for mesh_side, values, region, e in ((rotor, r.rotor_magnetic_vector_potential, "copper", 0*t),
                                         (stator, r.stator_magnetic_vector_potential, "side0", field(t))):
        cells = mesh_side.regions == mesh_side.region_names.index(region)
        tri = mesh_side.triangles[cells]
        p = mesh_side.nodes[tri]
        area = 0.5*np.abs((p[:, 1, 0] - p[:, 0, 0])*(p[:, 2, 1] - p[:, 0, 1])
                          - (p[:, 2, 0] - p[:, 0, 0])*(p[:, 1, 1] - p[:, 0, 1]))
        rate = np.zeros_like(values)
        rate[1] = (values[1] - values[0])/dt
        rate[2:] = (1.5*values[2:] - 2*values[1:-1] + 0.5*values[:-2])/dt
        mean_rate = (rate[:, tri].mean(axis=2)*area).sum(axis=1)
        currents.append(SV_SIGMA*(e*area.sum() - mean_rate))
    ref_currents = np.stack([ref.current["cu"], ref.current["s0"]], axis=1)
    mine = np.stack(currents, axis=1)
    mine[0] = 0.0
    dc = abs(mine - ref_currents).max()/abs(ref_currents).max()
    return da, dc


def rl_run(n_theta, inductance, volts=1.0, ohms=0.1, per_tau=200, taus=5, diagonals="uniform"):
    """T9: SL without remanence, rotor still, winding a voltage-driven through R."""
    rotor, stator = sl_meshes(n_theta, diagonals)
    tau = inductance/ohms
    dt = tau/per_tau
    t = dt*np.arange(taus*per_tau + 1)
    r = solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=np.zeros(len(t)), relative_permeability=SL_MU, length=LENGTH,
        integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=SL_NO_MAGNET, windings=SL_WINDING,
        electric_potential={"a": volts}, resistance={"a": ohms}, prescribed_magnetic_vector_potential=WALLS)
    exact = volts/ohms*(1 - np.exp(-t/tau))
    rows = {m: abs(r.current["a"][m*per_tau] - exact[m*per_tau])/exact[m*per_tau] for m in (1, 2, 5)}
    return {"tau": tau, "relative_errors": rows}


def sleeve_meshes(n_theta=192, diagonals="uniform"):
    s = n_theta//96
    rotor = disk_mesh([19*MM, 20*MM, 24*MM, 25*MM], [8*s, 1*s, 4*s, 2*s], n_theta,
                      ["rotor_iron", "sleeve", "magnet", "rotor_gap"], diagonals=diagonals)
    return rotor, sl_meshes(n_theta, diagonals)[1]


def energy_balance(n_theta, scheme, ohms=1.0, sleeve_sigma=1e6, periods=2, diagonals="uniform"):
    """T10: SL turning at 50 pi rad/s, winding a closed through R (V = 0), a conducting iron sleeve on the rotor:
    int -T Omega dt against int R I^2 dt + int P_sleeve dt + Delta W (trapezoidal)."""
    rotor, stator = sleeve_meshes(n_theta, diagonals)
    speed = 50*np.pi
    pitch = 2*np.pi/n_theta
    dt = pitch/speed
    steps = int(round(periods*np.pi/pitch))
    t = dt*np.arange(steps + 1)
    mu = dict(SL_MU, sleeve=IRON)
    r = solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=pitch*np.arange(steps + 1), relative_permeability=mu, length=LENGTH,
        integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=SL_MAGNET, windings=SL_WINDING,
        electric_potential={"a": 0.0}, resistance={"a": ohms}, electrical_conductivity={"sleeve": sleeve_sigma},
        prescribed_magnetic_vector_potential=WALLS, initial_state="magnetostatic", time_integration=scheme)
    trap = lambda y: float(np.sum(0.5*(y[1:] + y[:-1]))*dt)       # noqa: E731
    mechanical = trap(-r.torque*speed)
    winding = trap(ohms*r.current["a"]**2)
    sleeve = trap(r.joule_power)
    stored = float(r.magnetic_energy[-1] - r.magnetic_energy[0])
    return {"mechanical": mechanical, "winding": winding, "sleeve": sleeve, "stored": stored,
            "residual_over_mechanical": (mechanical - winding - sleeve - stored)/mechanical}


def t4_error(n_theta):
    """T4's emf error over the second electrical period (for the injections)."""
    rotor, stator, r = sl_turning(n_theta, periods=2)
    th = r.rotor_angle
    l0 = flux_linkage(sl_field(0.0, 0.0, n_max=2), SL_SIDES, 26*MM, 30*MM)
    l1 = flux_linkage(sl_field(np.pi/4, 0.0, n_max=2), SL_SIDES, 26*MM, 30*MM)
    c = l0 + 1j*l1
    e_ex = np.real(-2j*c*np.exp(-2j*th))*50*np.pi
    half = (len(th) - 1)//2
    return float(abs(r.induced_voltage["a"][half:] - e_ex[half:]).max()/abs(e_ex).max())
