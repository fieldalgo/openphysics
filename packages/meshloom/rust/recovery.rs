// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Segment recovery (M4 stage 3 of the pre-registered 3D plan; design note section 3).
//!
//! Every input segment must become a union of edges of the tetrahedralization. Starting
//! from the Delaunay tetrahedralization of the input points, round by round, every
//! piece of a segment that is not an edge is split once, where Si and Gärtner's rules
//! put the point (Si's thesis and IJNME 2011; the choice of Diazzi et al. 2023), so only
//! missing pieces get points (see [`split_parameter`]):
//! - the reference point p is the mesh neighbour of the piece's ends strictly inside its
//!   diametral ball that sees it under the largest angle;
//! - a piece of a segment with an acute end c (two segments meeting there at less than
//!   90 degrees) is split on the sphere about c through p (rule 2), or by rule 3 when
//!   that point is nearer the piece's far end than p; points about one vertex so build
//!   its protecting spheres lazily, only on missing segments;
//! - another piece at |e - p| from its end e nearer p when that is under half the piece
//!   (rule 1);
//! - a segment with two acute ends, a piece without a reference point, and a target
//!   outside the middle 62/64 of the piece: the middle.
//!
//! The parameter is a short dyadic within a relative 2^-24 of the piece around the
//! target, preferring one whose point is exactly a double. A round looks again only at
//! segments with a missing piece and at segments with a vertex next to a point the last
//! round inserted: an insertion removes an edge only when both its ends are on the new
//! point's cavity, so both become the point's neighbours.
//!
//! New points are S points `(a, b, t)` of the input segment a-b, inserted by the same
//! Bowyer-Watson kernel with the exact mixed predicates, so the result is the Delaunay
//! tetrahedralization (under the index-ordered perturbation) of the input points and
//! the S points. A piece shorter than 2^-`max_depth` of its segment is an error, not a
//! hang: termination after rounding the parameter is not proven (as for Diazzi et al.).
//!
//! The segments must be elementary and pairwise non-crossing (the output of the PLC
//! check: no point strictly inside a segment), so S points never coincide.

use crate::delaunay::{self, Error, Mesh};
use crate::mixed::{MixedCounters, MixedPoints, SPoint};
use crate::predicates::P3;
// the standard table with the fast hasher (no result depends on its order)
use crate::facet::FxMap as HashMap;

#[derive(Debug, Clone, Copy, Default)]
pub struct RecoveryStats {
    pub rounds: u32,
    pub protected_vertices: u32,
    pub protection_points: u32,
    pub bisection_points: u32,
    pub max_depth: u32,
    /// S points whose parameter puts the point exactly on a double
    pub exact_points: u32,
}

pub struct Recovered {
    pub tets: Vec<[u32; 4]>,
    pub s: Vec<SPoint>,
    /// For each segment, its vertices (global indices) in order from a to b.
    pub chains: Vec<Vec<u32>>,
    pub stats: RecoveryStats,
    pub kernel: delaunay::Stats,
    pub mixed: MixedCounters,
}

#[derive(Clone, Copy, Debug)]
struct Piece {
    seg: u32,
    t0: f64,
    t1: f64,
    u: u32,
    v: u32,
    /// the acute input end the piece is protected from (`NONE_END`), or `BOTH` for a
    /// whole segment whose two ends are acute
    toward: u32,
}

/// The most vertices a piece's walked stars may list before the split candidates are
/// taken from the grid instead (a star of an ordinary vertex has tens).
const STAR_CAP: usize = 512;
const NONE_END: u32 = u32::MAX;
const BOTH: u32 = u32::MAX - 1;

/// The mesh's points by cell of a uniform grid over the input's bounding box, by
/// approximate coordinates (`MixedPoints::near`): a query takes a margin far above
/// their error, so it returns every point in its box, and others. Points are only
/// added (recovery never removes one).
struct Grid {
    lo: P3,
    h: f64,
    k: [usize; 3],
    margin: f64,
    // per cell its last point, per point the cell's point before it (u32::MAX ends)
    head: Vec<u32>,
    next: Vec<u32>,
}

impl Grid {
    /// About `cells` cells, cubes, over the bounding box of `points`.
    fn new(points: &[P3], cells: usize) -> Grid {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for x in points {
            for c in 0..3 {
                lo[c] = lo[c].min(x[c]);
                hi[c] = hi[c].max(x[c]);
            }
        }
        let ext: [f64; 3] = std::array::from_fn(|c| (hi[c] - lo[c]).max(0.0));
        let scale = (0..3).map(|c| lo[c].abs().max(hi[c].abs())).fold(0.0, f64::max);
        let big = ext.iter().copied().fold(0.0, f64::max);
        let cells = cells.clamp(1, 1 << 22);
        let count = |h: f64| -> [usize; 3] {
            std::array::from_fn(|c| if h > 0.0 { ((ext[c] / h).floor() as usize + 1).min(1 << 22) } else { 1 })
        };
        let mut h = if big > 0.0 { big } else { 1.0 };
        for _ in 0..64 {
            let k = count(h / 2.0);
            if k[0].saturating_mul(k[1]).saturating_mul(k[2]) > cells {
                break;
            }
            h /= 2.0;
        }
        let k = count(h);
        Grid { lo, h, k, margin: 1e-7 * (scale + h), head: vec![u32::MAX; k[0] * k[1] * k[2]], next: Vec::new() }
    }

    fn index(&self, x: f64, c: usize) -> usize {
        let i = ((x - self.lo[c]) / self.h).floor();
        if i.is_nan() || i < 0.0 { 0 } else { (i as usize).min(self.k[c] - 1) }
    }

    fn add(&mut self, id: u32, x: &P3) {
        let cell = self.index(x[0], 0) + self.k[0] * (self.index(x[1], 1) + self.k[1] * self.index(x[2], 2));
        if self.next.len() <= id as usize {
            self.next.resize(id as usize + 1, u32::MAX);
        }
        self.next[id as usize] = self.head[cell];
        self.head[cell] = id;
    }

    /// The points in the cells that meet the box [lo, hi] grown by the margin.
    fn query(&self, lo: &P3, hi: &P3, out: &mut Vec<u32>) {
        let r: [(usize, usize); 3] = std::array::from_fn(|c| (self.index(lo[c] - self.margin, c), self.index(hi[c] + self.margin, c)));
        for z in r[2].0..=r[2].1 {
            for y in r[1].0..=r[1].1 {
                for x in r[0].0..=r[0].1 {
                    let mut id = self.head[x + self.k[0] * (y + self.k[1] * z)];
                    while id != u32::MAX {
                        out.push(id);
                        id = self.next[id as usize];
                    }
                }
            }
        }
    }
}

fn dist(a: &P3, b: &P3) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// A dyadic parameter in [lo, hi] (0 < lo <= hi < 1): the one with the fewest bits
/// whose point a + t (b - a) is exactly a double in every coordinate, else the one
/// with the fewest bits.
fn pick_t(lo: f64, hi: f64, exact: impl Fn(f64) -> bool) -> f64 {
    let mut fallback = None;
    for j in 1..=60 {
        let scale = 2f64.powi(j);
        let first = (lo * scale).ceil();
        let last = (hi * scale).floor();
        if first > last {
            continue;
        }
        // a few candidates per level, from the middle of the window out
        let mid = ((first + last) / 2.0).floor();
        for k in [mid, mid + 1.0, first, last] {
            if k < first || k > last {
                continue;
            }
            let t = k / scale;
            if t <= 0.0 || t >= 1.0 {
                continue;
            }
            if exact(t) {
                return t;
            }
            fallback.get_or_insert(t);
        }
        if j >= 40 && fallback.is_some() {
            break;
        }
    }
    fallback.unwrap_or((lo + hi) / 2.0)
}

/// Recovers every segment of `segments` (indices into `points`) as a union of edges.
/// A set of small integers below a bound: flags, and the members in insertion order.
struct Flags {
    on: Vec<bool>,
    members: Vec<usize>,
}

impl Flags {
    fn new(n: usize) -> Flags {
        Flags { on: vec![false; n], members: Vec::new() }
    }

    fn insert(&mut self, k: usize) {
        if !self.on[k] {
            self.on[k] = true;
            self.members.push(k);
        }
    }

    /// The members in increasing order; the set is then empty.
    fn take_sorted(&mut self) -> Vec<usize> {
        let mut m = std::mem::take(&mut self.members);
        for &k in &m {
            self.on[k] = false;
        }
        m.sort_unstable();
        m
    }
}

pub fn recover(points: &[P3], segments: &[[u32; 2]], max_depth: u32) -> Result<Recovered, Error> {
    delaunay::check_input(points)?;
    let n = points.len();
    for (k, s) in segments.iter().enumerate() {
        if s[0] as usize >= n || s[1] as usize >= n {
            return Err(Error::Input(format!("segment {k} refers to a point that does not exist")));
        }
        if s[0] == s[1] {
            return Err(Error::Input(format!("segment {k} has equal ends")));
        }
    }
    let order = delaunay::brio_order(points);
    // distinct points are required: S points are placed between input points
    {
        let mut by: Vec<u32> = (0..n as u32).collect();
        by.sort_unstable_by(|&i, &j| crate::predicates::lex_cmp(&points[i as usize], &points[j as usize]));
        if let Some(w) = by.windows(2).find(|w| crate::predicates::same_point(&points[w[0] as usize], &points[w[1] as usize])) {
            return Err(Error::Input(format!("points {} and {} coincide", w[0].min(w[1]), w[0].max(w[1]))));
        }
    }
    let mut mesh = Mesh::build(MixedPoints::new(points.to_vec()), &order, true)?;
    let mut stats = RecoveryStats::default();

    // pieces of each segment, in order along it
    let mut pieces: Vec<Vec<Piece>> = segments.iter().enumerate()
        .map(|(k, s)| vec![Piece { seg: k as u32, t0: 0.0, t1: 1.0, u: s[0], v: s[1], toward: NONE_END }])
        .collect();
    let mut incident: Vec<Vec<u32>> = vec![Vec::new(); n];
    for (k, s) in segments.iter().enumerate() {
        incident[s[0] as usize].push(k as u32);
        incident[s[1] as usize].push(k as u32);
    }
    let acute: Vec<bool> = (0..n).map(|v| is_acute(points, segments, &incident[v], v)).collect();
    let mut centres = vec![false; n];
    let mut hub_radius = vec![0.0f64; n];
    // two hubs joined by a segment are not protected (see below)
    let joined = |c: u32| incident[c as usize].iter()
        .any(|&j| segments[j as usize].iter().any(|&o| o != c && incident[o as usize].len() > HUB));
    let protect = |c: u32| !joined(c) || incident[c as usize].len() > JOINED
        || least_angle(points, segments, &incident[c as usize], c as usize) < THIN;
    let mut checked: HashMap<u32, bool> = HashMap::default();
    // each acute vertex's shell window: points of one shell on two of its segments at
    // angle θ must lie within about θ² of one radius (else each encroaches the other's
    // pieces), and the window is as wide as that allows, so that exact double points
    // fall in it (rounded points on needle facets' long edges move their sub-areas
    // past V3(a)'s bound): 2^-e of the radius, e = ceil(log2(1/θ²)) + 1 in 24..=30
    let shell_w: Vec<i32> = (0..n).map(|v| if acute[v] { shell_exponent(points, segments, &incident[v], v) } else { 24 }).collect();
    for (k, s) in segments.iter().enumerate() {
        pieces[k][0].toward = match (acute[s[0] as usize], acute[s[1] as usize]) {
            (true, true) => BOTH,
            (true, false) => s[0],
            (false, true) => s[1],
            (false, false) => NONE_END,
        };
    }

    // the segments to look at in a round: at first all; then those with a missing piece
    // in the last round and those with a piece whose two ends are both next to a point
    // it inserted (an edge that an insertion removes has both ends on the new point's
    // cavity, so both become its neighbours); the other pieces are still edges
    let profiling = std::env::var_os("MESHLOOM_PROFILE").is_some();
    let round_clock = std::time::Instant::now();
    let mut look: Vec<usize> = (0..segments.len()).collect();
    // the next round's segments, as flags (an insertion adds tens) and in order at the
    // round's end
    let mut next = Flags::new(segments.len());
    // each piece's segment by its ends, for the pieces an insertion may have removed
    let mut seg_of_s: Vec<u32> = Vec::new();
    let mut piece_seg: HashMap<(u32, u32), u32> = HashMap::default();
    // every point, for the split candidates near a piece
    let mut grid = Grid::new(points, n);
    for (i, x) in points.iter().enumerate() {
        grid.add(i as u32, x);
    }
    let mut near_box: Vec<u32> = Vec::new();
    for (k, s) in segments.iter().enumerate() {
        piece_seg.insert((s[0].min(s[1]), s[0].max(s[1])), k as u32);
    }
    // has_edge walks the star of its first vertex: start from the end with fewer
    // segments (a fan's centre has thousands)
    let degree = |x: u32| if (x as usize) < n { incident[x as usize].len() } else { 2 };
    let edge = |mesh: &mut Mesh<MixedPoints>, a: u32, b: u32| {
        if degree(a) <= degree(b) { mesh.has_edge(a, b) } else { mesh.has_edge(b, a) }
    };
    loop {
        // the pieces that are not edges
        let mut missing: Vec<(usize, usize)> = Vec::new();
        for &k in &look {
            for (i, p) in pieces[k].iter().enumerate() {
                if !edge(&mut mesh, p.u, p.v) {
                    missing.push((k, i));
                }
            }
        }
        for &(k, _) in &missing {
            next.insert(k);
        }
        stats.rounds += 1;
        if profiling {
            let c = mesh.g.n;
            eprintln!("meshloom profile: segment round {}: {} missing, {} points, mixed calls {} exact {} sos {}, {:.3} s",
                      stats.rounds, missing.len(), mesh.g.s.len(), c.calls, c.exact, c.sos, round_clock.elapsed().as_secs_f64());
        }
        if missing.is_empty() {
            break;
        }
        // one split of each missing piece, the pieces taken in BRIO order of their
        // middles (around a vertex with many segments the points of one sphere, inserted
        // in angular order, would each meet the long tetrahedra around it: a cavity as
        // large as the fan); each split point is chosen on the mesh as it is then (a
        // reference point from the round's start is stale: on thin needles that cost a
        // third more points), and a piece that an earlier insertion of the round made an
        // edge is left alone. A plan with a NaN parameter is such a piece, found by the
        // parameter of its middle
        let mut plans: Vec<(usize, f64, Rule)> = Vec::with_capacity(missing.len());
        let mut mids: Vec<f64> = Vec::new();
        // a hub (an input vertex with more than HUB segments, a fan's centre) at which a
        // piece is missing is protected first, Shewchuk-style: every segment at it gets a
        // point at one distance rc from it (rc = min of 2/3 of the distance to its
        // nearest neighbour, a third of each segment, half of each segment's first
        // piece), so that the thin wedges between its segments get common shells. Not so
        // two hubs joined by a segment (the corners of a strip whose sides are divided
        // differently): the shells of one encroach the pieces at the other, whose shells
        // encroach back, 88,753 nodes from 168 points; the lazy rules need 4,168. They
        // are protected all the same when they are large or their wedges very thin,
        // where the lazy rules are slow or do not end
        let mut hubs_now: Vec<u32> = Vec::new();
        for &(k, i) in &missing {
            let p = pieces[k][i];
            for c in [p.u, p.v] {
                if (c as usize) < n && incident[c as usize].len() > HUB && hub_radius[c as usize] == 0.0
                    && !hubs_now.contains(&c) && *checked.entry(c).or_insert_with(|| protect(c)) {
                    hubs_now.push(c);
                }
            }
        }
        for &c in &hubs_now {
            let xc = points[c as usize];
            let nb = mesh.neighbours(c);
            let m = mesh.g.view();
            let mut rc = f64::INFINITY;
            for w in nb {
                rc = rc.min(2.0 * dist(&xc, &m.rounded(m.from_id(w))) / 3.0);
            }
            for &j in &incident[c as usize] {
                let sj = segments[j as usize];
                let len = dist(&points[sj[0] as usize], &points[sj[1] as usize]);
                let ps = &pieces[j as usize];
                let first = if sj[0] == c { ps[0].t1 } else { 1.0 - ps[ps.len() - 1].t0 };
                rc = rc.min(len / 3.0).min(first * len / 2.0);
            }
            hub_radius[c as usize] = rc;
            for &j in &incident[c as usize] {
                let sj = segments[j as usize];
                let (a, b) = (&points[sj[0] as usize], &points[sj[1] as usize]);
                let len = dist(a, b);
                // the radii rc 2^k below the far end, then one of the coarsest grid with a
                // point within 2^-9 of it (common to segments whose lengths differ by a
                // rounding): the next segments' points then lie at the ends of a piece,
                // never inside it
                let mut radii = Vec::new();
                let mut r = rc;
                let near_end = len * (1.0 - 2f64.powi(-9));
                while r < near_end {
                    radii.push(r);
                    r *= 2.0;
                }
                if let Some(g) = grid_floor(rc, len * (1.0 - 2f64.powi(-10)), near_end) {
                    if radii.last().is_none_or(|&l| g > l) {
                        radii.push(g);
                    }
                }
                let exact = |t: f64| exact_point(a, b, t);
                for d in radii {
                    let tr = d / len;
                    let w = tr * 2f64.powi(-shell_w[c as usize]);
                    let t = if sj[0] == c { pick_t(tr - w, tr, exact) } else { pick_t(1.0 - tr, 1.0 - tr + w, exact) };
                    plans.push((j as usize, t, Rule::Centre(c)));
                }
            }
        }
        for &(k, i) in &missing {
            let p = pieces[k][i];
            if hubs_now.contains(&p.u) || hubs_now.contains(&p.v) {
                continue; // after the hub's protection, next round
            }
            plans.push((k, f64::NAN, Rule::Midpoint));
            mids.push(p.t0 + (p.t1 - p.t0) / 2.0);
        }
        // each plan with its parameter u (t, or the middle of the piece for a NaN plan),
        // put in a total order that does not depend on how the input numbers its points
        // and segments before the BRIO order (which draws its rounds and breaks its ties
        // by position in the array). The key is exact, from input coordinates and
        // parameters only: the segment's ends, the lexicographically smaller first; then
        // the position along the segment from that end (u, or u reversed when the
        // segment runs the other way: comparing reversed parameters needs no
        // arithmetic); on an equal key (one point planned twice) a fixed point before a
        // middle, then a centre rule by its vertex's coordinates. Plans equal in all of
        // these are the same split, and the second is skipped when it is reached.
        let fixed = plans.len() - mids.len();
        let mut plans: Vec<(usize, f64, Rule, f64, P3)> = plans.into_iter().enumerate().map(|(o, (k, t, rule))| {
            let (a, b) = (&points[segments[k][0] as usize], &points[segments[k][1] as usize]);
            let mid = if t.is_nan() { mids[o - fixed] } else { f64::NAN };
            let u = if t.is_nan() { mid } else { t };
            (k, t, rule, mid, std::array::from_fn(|c| a[c] + u * (b[c] - a[c])))
        }).collect();
        let lex = crate::predicates::lex_cmp;
        // a segment's ends from the smaller, and whether that is its second end
        let canon = |k: usize| {
            let (a, b) = (&points[segments[k][0] as usize], &points[segments[k][1] as usize]);
            if lex(a, b).is_gt() { (b, a, true) } else { (a, b, false) }
        };
        let centre = |r: &Rule| match r { Rule::Centre(c) => Some(points[*c as usize]), _ => None };
        plans.sort_by(|x, y| {
            let ((ax, bx, rx), (ay, by, ry)) = (canon(x.0), canon(y.0));
            let (ux, uy) = (if x.1.is_nan() { x.3 } else { x.1 }, if y.1.is_nan() { y.3 } else { y.1 });
            lex(ax, ay)
                .then_with(|| lex(bx, by))
                .then_with(|| match (rx, ry) {
                    // the same segment (equal ends), one direction
                    (false, false) => ux.total_cmp(&uy),
                    (true, true) => uy.total_cmp(&ux),
                    // equal ends but opposite directions: two input segments on one
                    // pair of points, which the input check refuses
                    _ => rx.cmp(&ry),
                })
                .then_with(|| x.1.is_nan().cmp(&y.1.is_nan()))
                .then_with(|| match (centre(&x.2), centre(&y.2)) {
                    (Some(a), Some(b)) => lex(&a, &b),
                    (a, b) => a.is_none().cmp(&b.is_none()),
                })
        });
        let at: Vec<P3> = plans.iter().map(|p| p.4).collect();
        for o in delaunay::brio_order(&at) {
            let o = o as usize;
            let (k, t, rule, mid, _) = plans[o];
            let s = segments[k];
            let (t, rule, i) = if t.is_nan() {
                let i = pieces[k].partition_point(|q| q.t1 <= mid);
                let p = pieces[k][i];
                // the stars that split_parameter walks (an end with at most HUB segments,
                // none for a piece protected from both ends): when one end's star is
                // among them, the piece is an edge exactly when the union holds the other
                // end (a star never lists its own centre), which saves `edge`'s walk
                let walked: Vec<u32> = if p.toward == BOTH { Vec::new() } else {
                    [p.u, p.v].into_iter().filter(|&x| degree(x) <= HUB).collect()
                };
                let cand = if walked.is_empty() {
                    if edge(&mut mesh, p.u, p.v) {
                        continue;
                    }
                    None
                } else if let Some(cand) = mesh.star_union_within(&walked, STAR_CAP) {
                    let is_edge = cand.contains(&p.u) || cand.contains(&p.v);
                    debug_assert_eq!(is_edge, edge(&mut mesh, p.u, p.v));
                    if is_edge {
                        continue;
                    }
                    Some(cand)
                } else {
                    if edge(&mut mesh, p.u, p.v) {
                        continue;
                    }
                    // the stars are big (a fan's rim vertex has thousands of neighbours):
                    // the neighbours of the walked ends that split_parameter keeps (those in
                    // the open ball on the diameter u v; the other end is not one, the piece
                    // not being an edge), found among the points near the ball instead
                    let (xu, xv) = (mesh.g.near(p.u), mesh.g.near(p.v));
                    let c: P3 = std::array::from_fn(|i| xu[i] + (xv[i] - xu[i]) / 2.0);
                    let r = dist(&xu, &xv) / 2.0;
                    near_box.clear();
                    grid.query(&std::array::from_fn(|i| c[i] - r), &std::array::from_fn(|i| c[i] + r), &mut near_box);
                    let inside: Vec<u32> = {
                        let m = mesh.g.view();
                        let (pu, pv) = (m.from_id(p.u), m.from_id(p.v));
                        near_box.iter().copied()
                            .filter(|&w| w != p.u && w != p.v && m.in_diametral_ball(m.from_id(w), pu, pv))
                            .collect()
                    };
                    let cand: Vec<u32> = inside.into_iter()
                        .filter(|&w| walked.iter().any(|&x| edge(&mut mesh, w, x)))
                        .collect();
                    debug_assert!({
                        let mut a = cand.clone();
                        a.sort_unstable();
                        let all = mesh.star_union(&walked);
                        let m = mesh.g.view();
                        let (pu, pv) = (m.from_id(p.u), m.from_id(p.v));
                        let mut b: Vec<u32> = all.into_iter()
                            .filter(|&w| w != p.u && w != p.v && m.in_diametral_ball(m.from_id(w), pu, pv)).collect();
                        b.sort_unstable();
                        a == b
                    }, "segment {k}: the candidates near the ball differ from the stars'");
                    Some(cand)
                };
                let (t, rule) = split_parameter(&mut mesh, points, s, &p, &acute, [degree(p.u), degree(p.v)], &hub_radius, &shell_w,
                                                cand);
                if !(t > p.t0 && t < p.t1) {
                    return Err(Error::Internal(format!(
                        "segment {}: a piece is too short to split (do segments cross?)", p.seg)));
                }
                (t, rule, i)
            } else {
                // the piece of segment k that holds t (pieces are in order of t)
                let i = pieces[k].partition_point(|q| q.t1 <= t);
                (t, rule, i)
            };
            let p = pieces[k][i];
            if !(t > p.t0 && t < p.t1) {
                continue;
            }
            let depth = (-(t - p.t0).min(p.t1 - t).log2()).ceil() as u32;
            if depth > max_depth {
                return Err(Error::Internal(format!(
                    "segment {} needs more than {max_depth} halvings near t = {}", p.seg, p.t0)));
            }
            let id = insert_s(&mut mesh, SPoint::seg(s[0], s[1], t), &mut stats)?;
            grid.add(id, &mesh.g.near(id));
            seg_of_s.push(k as u32);
            // a removed edge has both ends among the new point's neighbours: the
            // segments at each neighbour, except that at a vertex with many segments (a
            // fan's centre) only its pieces to other neighbours
            // (in no order: only sets of segments are built from them)
            let nb = mesh.inserted_neighbours(id);
            for &w in &nb {
                if (w as usize) >= n {
                    next.insert(seg_of_s[w as usize - n] as usize);
                } else if incident[w as usize].len() <= HUB {
                    for &j in &incident[w as usize] {
                        next.insert(j as usize);
                    }
                } else {
                    for &x in &nb {
                        if let Some(&j) = piece_seg.get(&(w.min(x), w.max(x))) {
                            next.insert(j as usize);
                        }
                    }
                }
            }
            piece_seg.remove(&(p.u.min(p.v), p.u.max(p.v)));
            piece_seg.insert((p.u.min(id), p.u.max(id)), k as u32);
            piece_seg.insert((id.min(p.v), id.max(p.v)), k as u32);
            match rule {
                Rule::Midpoint | Rule::Near => stats.bisection_points += 1,
                Rule::Centre(c) => {
                    stats.protection_points += 1;
                    if !centres[c as usize] {
                        centres[c as usize] = true;
                        stats.protected_vertices += 1;
                    }
                }
            }
            stats.max_depth = stats.max_depth.max(depth);
            // the halves: a segment whose two ends are acute is first split at its middle,
            // and each half is then protected from its own end
            let (lo, hi) = match p.toward {
                BOTH => (s[0], s[1]),
                c => (c, c),
            };
            pieces[k][i] = Piece { t1: t, v: id, toward: lo, ..p };
            pieces[k].insert(i + 1, Piece { t0: t, u: id, toward: hi, ..p });
        }
        look = next.take_sorted();
    }

    let chains: Vec<Vec<u32>> = pieces.iter()
        .map(|ps| std::iter::once(ps[0].u).chain(ps.iter().map(|p| p.v)).collect())
        .collect();
    let tets = mesh.tets();
    let kernel = mesh.stats();
    Ok(Recovered { tets, s: mesh.g.s.clone(), chains, stats, kernel, mixed: mesh.g.n })
}

/// A PLC after segment recovery: the recovered tetrahedralization, every facet's
/// subfacets (its constrained Delaunay triangulation with the S points on its
/// sub-segments, as global indices) and the subfacets that are not yet faces of the
/// tetrahedralization (facet recovery's work).
pub struct PlcRecovered {
    pub rec: Recovered,
    pub subfacets: Vec<Vec<[u32; 3]>>,
    pub missing: Vec<(u32, [u32; 3])>,
    pub plane: MixedCounters,
    /// The faces of `rec.tets`, sorted (`facetable::sorted`).
    pub faces: Vec<u128>,
}

/// The PLC check, segment recovery on its elementary sub-segments, then the subfacets.
pub fn recover_plc(plc: &crate::plc::Plc, max_depth: u32) -> Result<PlcRecovered, String> {
    let checked = crate::plc::check(plc).map_err(|e| e.msg)?;
    recover_checked(plc, checked, max_depth)
}

/// `recover_plc` after the caller's own PLC check (its result on this PLC).
pub fn recover_checked(plc: &crate::plc::Plc, checked: crate::plc::Checked, max_depth: u32)
    -> Result<PlcRecovered, String> {
    let clock = StageClock::start();
    let segs = checked.subsegments.clone();
    let rec = recover(&plc.points, &segs, max_depth).map_err(|e| e.to_string())?;
    clock.lap("segment recovery");
    let (subfacets, missing, plane_n, faces) = {
    let chain_of: HashMap<(u32, u32), &Vec<u32>> = segs.iter().zip(&rec.chains)
        .map(|(s, c)| ((s[0].min(s[1]), s[0].max(s[1])), c)).collect();
    let plane = crate::mixed::MixedPlane {
        m: crate::mixed::Mixed::new(&plc.points, &rec.s),
        n: std::cell::Cell::new(MixedCounters::default()),
    };
    let chain = |e: &(u32, u32)| -> Result<&Vec<u32>, String> {
        chain_of.get(&(e.0.min(e.1), e.0.max(e.1))).copied()
            .ok_or_else(|| format!("sub-segment {}-{} has no recovered chain", e.0, e.1))
    };
    let mut subfacets = Vec::with_capacity(checked.facets.len());
    for (f, info) in checked.facets.iter().enumerate() {
        let mut points = info.points.clone();
        let mut boundary = Vec::new();
        let on_boundary: std::collections::HashSet<(u32, u32)> = info.boundary.iter().copied().collect();
        for e in &info.boundary {
            let c = chain(e)?;
            points.extend(&c[1..c.len() - 1]);
            boundary.extend(c.windows(2).map(|w| (w[0], w[1])));
        }
        let mut inner = Vec::new();
        for e in info.inner.iter().filter(|e| !on_boundary.contains(&(e.0.min(e.1), e.0.max(e.1)))) {
            let c = chain(e)?;
            points.extend(&c[1..c.len() - 1]);
            inner.extend(c.windows(2).map(|w| (w[0], w[1])));
        }
        let tris = crate::facet::cdt(&plane, info.axis, &points, &boundary, &inner, info.flip)
            .map_err(|(_, m)| format!("facet {f} with its segment points: {m}"))?;
        subfacets.push(tris);
    }
    let faces = crate::facetable::sorted(&rec.tets);
    // the subfacets that are not faces, in subfacet order (one merge with the table)
    let keys: Vec<[u32; 3]> = subfacets.iter().flatten()
        .map(|t| { let mut k = *t; k.sort_unstable(); k }).collect();
    let present = crate::facetable::faces_present(&faces, &keys);
    let mut missing = Vec::new();
    let mut at = 0;
    for (f, tris) in subfacets.iter().enumerate() {
        for t in tris {
            if !present[at] {
                missing.push((f as u32, *t));
            }
            at += 1;
        }
    }
    clock.lap("subfacets");
    (subfacets, missing, plane.n.get(), faces)
    };
    Ok(PlcRecovered { rec, subfacets, missing, plane: plane_n, faces })
}

/// Stage timings on stderr when `MESHLOOM_PROFILE` is set (profiling only; no effect
/// on results).
pub struct StageClock(Option<std::cell::Cell<std::time::Instant>>);

impl StageClock {
    pub fn start() -> StageClock {
        StageClock(std::env::var_os("MESHLOOM_PROFILE").map(|_| std::cell::Cell::new(std::time::Instant::now())))
    }

    pub fn lap(&self, stage: &str) {
        if let Some(c) = &self.0 {
            let now = std::time::Instant::now();
            eprintln!("meshloom profile: {stage}: {:.3} s", (now - c.get()).as_secs_f64());
            c.set(now);
        }
    }
}

/// More segments than this at an input vertex make it a hub (a fan's centre): its star is
/// not walked for every piece at it.
const HUB: usize = 32;
/// Two hubs joined by a segment are left to the lazy rules up to this many segments at one:
/// with 5,000 they took 13 s where protection takes 1.6.
const JOINED: usize = 1024;
/// ... and down to this smallest angle between its segments: at 3.5e-4, where the angle's
/// square is a rounding of float32 coordinates, a fan of 18,000 did not end.
const THIN: f64 = 1.0 / 2048.0;

#[derive(Clone, Copy, Debug)]
enum Rule {
    /// the middle of the piece
    Midpoint,
    /// rule 1: on the sphere about the piece end nearer the reference point
    Near,
    /// rules 2 and 3: on a sphere about the acute input end c
    Centre(u32),
}

/// Where to split a missing piece of segment a-b (Si–Gärtner's rules, as in Si's thesis
/// and Diazzi et al. 2023). The reference point p is, among the mesh neighbours of the
/// piece's ends (not of an end with more than [`HUB`] segments, a fan's centre, whose
/// star is not walked) that lie strictly inside its diametral ball (exactly), the one seeing
/// the piece under the largest angle (in doubles; ties by index). With no such point,
/// or when a rule's point falls outside the middle 62/64 of the piece, the middle.
/// - Rule 1 (no acute end): the point at |u - p| from u when that is under half the
///   piece, else at |v - p| from v when that is, else the middle.
/// - Rule 2 (protected from the acute end c): the point at distance |c - p| from c;
///   rejected when it is nearer the far end than p, then
/// - Rule 3: with v0 that point and e the near end, at s(v0) - |p - v0| from c when
///   |p - v0| < |e - v0| / 2, else halfway between e and v0.
/// The parameter is a short dyadic within a relative 2^-24 of the piece around the
/// target, preferring an exact double point (so points of one centre lie on a common
/// sphere up to that).
fn split_parameter(mesh: &mut Mesh<MixedPoints>, points: &[P3], s: [u32; 2], p: &Piece, acute: &[bool],
                   degree: [usize; 2], hub_radius: &[f64], shell_w: &[i32], cand: Option<Vec<u32>>) -> (f64, Rule) {
    let (t, rule) = split_parameter_si(mesh, points, s, p, acute, degree, hub_radius, shell_w, cand);
    // on a segment at a protected hub, every split point lies on the hub's grid of radii
    // (see `grid_floor`), whichever rule chose it: a midpoint at a distance set by the
    // segment's length (float32 rim points make those differ by a rounding) would
    // encroach the pieces of the next segments of a thin fan, and they its
    let hub = |c: u32| hub_radius.get(c as usize).copied().unwrap_or(0.0) > 0.0;
    if matches!(rule, Rule::Centre(c) if hub(c)) {
        return (t, rule);
    }
    let (pa, pb) = (&points[s[0] as usize], &points[s[1] as usize]);
    let len = dist(pa, pb);
    let span = p.t1 - p.t0;
    let (lo, hi) = (p.t0 + span / 64.0, p.t1 - span / 64.0);
    // the hub end nearer the point
    let ends = [(s[0], t), (s[1], 1.0 - t)];
    let Some(&(c, _)) = ends.iter().filter(|&&(c, _)| hub(c)).min_by(|x, y| x.1.total_cmp(&y.1)) else {
        return (t, rule);
    };
    let from_a = c == s[0];
    let sd = |t: f64| if from_a { t * len } else { (1.0 - t) * len };
    let to_t = |d: f64| if from_a { d / len } else { 1.0 - d / len };
    let (dlo, dhi) = { let (x, y) = (sd(lo), sd(hi)); (x.min(y), x.max(y)) };
    let Some(g) = grid_floor(hub_radius[c as usize], sd(t).min(dhi), dlo) else {
        return (t, rule);
    };
    let target = to_t(g);
    if !(target >= lo && target <= hi) {
        return (t, rule);
    }
    let w = (if from_a { target } else { 1.0 - target }) * 2f64.powi(-shell_w[c as usize]);
    let exact = |t: f64| exact_point(pa, pb, t);
    (pick_t((target - w).max(lo), (target + w).min(hi), exact), Rule::Centre(c))
}

fn split_parameter_si(mesh: &mut Mesh<MixedPoints>, points: &[P3], s: [u32; 2], p: &Piece, acute: &[bool],
                      degree: [usize; 2], hub_radius: &[f64], shell_w: &[i32], cand: Option<Vec<u32>>) -> (f64, Rule) {
    let _ = acute;
    let mid = (p.t0 + (p.t1 - p.t0) / 2.0, Rule::Midpoint);
    if p.toward == BOTH {
        return mid;
    }
    let m = mesh.g.view();
    let (pu, pv) = (m.from_id(p.u), m.from_id(p.v));
    // a point's coordinates rounded to doubles (segment points without big integers)
    let rounded = |m: &crate::mixed::Mixed, q: crate::mixed::Pt| -> P3 {
        if let crate::mixed::Pt::S(k) = q {
            let sp = m.s[k as usize];
            if sp.kind() == crate::mixed::Kind::Segment {
                let (a, b) = (&m.input[sp.a as usize], &m.input[sp.b as usize]);
                if let (Some(x), Some(y), Some(z)) = (rounded_coordinate(a[0], b[0], sp.t), rounded_coordinate(a[1], b[1], sp.t),
                                                      rounded_coordinate(a[2], b[2], sp.t)) {
                    return [x, y, z];
                }
            }
        }
        m.rounded(q)
    };
    let (xu, xv) = (rounded(&m, pu), rounded(&m, pv));
    // the neighbours of both ends; an end with more than HUB segments (a fan's centre)
    // is not walked, its neighbours being thousands (only the other end's count)
    // (in no order: the choice below breaks ties by vertex number)
    let ends: Vec<u32> = [(p.u, degree[0]), (p.v, degree[1])].into_iter()
        .filter(|&(_, d)| d <= HUB).map(|(x, _)| x).collect();
    // (the caller may have walked them already, to test whether the piece is an edge)
    let cand = match cand {
        Some(c) => c,
        None => mesh.star_union(&ends),
    };
    let m = mesh.g.view();
    let mut best: Option<(f64, u32, P3)> = None;
    for w in cand {
        if w == p.u || w == p.v {
            continue;
        }
        let pw = m.from_id(w);
        if !m.in_diametral_ball(pw, pu, pv) {
            continue;
        }
        let x = rounded(&m, pw);
        // cos of the angle u-w-v: smaller is wider
        let (a, b) = (sub(&xu, &x), sub(&xv, &x));
        let c = dot(&a, &b) / (dot(&a, &a) * dot(&b, &b)).sqrt();
        if best.is_none_or(|(bc, bw, _)| c < bc || (c == bc && w < bw)) {
            best = Some((c, w, x));
        }
    }
    let Some((_, _, xp)) = best else { return mid };
    let (pa, pb) = (&points[s[0] as usize], &points[s[1] as usize]);
    let len = dist(pa, pb);
    let span = p.t1 - p.t0;
    let (lo, hi) = (p.t0 + span / 64.0, p.t1 - span / 64.0);
    let (target, rule) = match p.toward {
        NONE_END => {
            let (du, dv, l) = (dist(&xu, &xp), dist(&xv, &xp), span * len);
            if du < l / 2.0 {
                (p.t0 + du / len, Rule::Near)
            } else if dv < l / 2.0 {
                (p.t1 - dv / len, Rule::Near)
            } else {
                return mid;
            }
        }
        c => {
            // distances along the segment from c
            let from_a = c == s[0];
            let sd = |t: f64| if from_a { t * len } else { (1.0 - t) * len };
            let to_t = |d: f64| if from_a { d / len } else { 1.0 - d / len };
            let xc = &points[c as usize];
            let (near, far) = if from_a { (p.t0, p.t1) } else { (p.t1, p.t0) };
            let r = dist(xc, &xp);
            let v0 = to_t(r);
            let at = |t: f64| -> P3 { std::array::from_fn(|k| pa[k] + t * (pb[k] - pa[k])) };
            let xv0 = at(v0);
            let xfar = at(far);
            // about a protected hub (radius rc), radii are rounded down to a dyadic grid
            // rc 2^k (1 + j 2^-m), the coarsest grid with a point in the piece's window,
            // so the points of all its segments lie on common spheres: radii that differ
            // by a rounding, such as those of float32 rim points, encroach each other's
            // pieces without end in a thin fan. Rounded down, the reference point stays
            // farther from c
            let rc = hub_radius[c as usize];
            let (dlo, dhi) = { let (x, y) = (sd(lo), sd(hi)); (x.min(y), x.max(y)) };
            let shell = |d: f64| if rc > 0.0 && d > 0.0 { grid_floor(rc, d.min(dhi), dlo).unwrap_or(d) } else { d };
            if dist(&xv0, &xfar) >= dist(&xv0, &xp) {
                (to_t(shell(r)), Rule::Centre(c)) // rule 2
            } else {
                let (se, s0) = (sd(near), sd(v0));
                let pv0 = dist(&xp, &xv0);
                let r3 = if pv0 < (s0 - se) / 2.0 { s0 - pv0 } else { se + (s0 - se) / 2.0 };
                (to_t(shell(r3)), Rule::Centre(c))
            }
        }
    };
    if !(target >= lo && target <= hi) {
        return mid;
    }
    // the parameter: within 2^-24 of the piece; about an acute end within its shell
    // window of the distance from it, so that points of one shell lie at one distance
    // up to that (see `shell_exponent`)
    let w = match rule {
        Rule::Centre(c) => ((if c == s[0] { target } else { 1.0 - target }) * 2f64.powi(-shell_w[c as usize]))
            .max(if hub_radius.get(c as usize).is_some_and(|&r| r > 0.0) { 0.0 } else { span * 2f64.powi(-24) }),
        _ => span * 2f64.powi(-24),
    };
    let exact = |t: f64| exact_point(pa, pb, t);
    let t = pick_t((target - w).max(lo), (target + w).min(hi), exact);
    if exact(t) {
        return (t, rule);
    }
    // no exact double point in the window: one in a window 16 times as wide, if any
    // (a rounded point on a needle facet's long edge moves its sub-areas past V3(a))
    let t16 = pick_t((target - 16.0 * w).max(lo), (target + 16.0 * w).min(hi), exact);
    (if exact(t16) { t16 } else { t }, rule)
}

/// The largest point at most `d` and at least `lo` of the coarsest dyadic grid
/// rc 2^k (1 + j 2^-m), m = 0..=20, that has one (k from d; the grids are nested).
fn grid_floor(rc: f64, d: f64, lo: f64) -> Option<f64> {
    if !(d > 0.0 && d >= lo) {
        return None;
    }
    let base = rc * 2f64.powi((d / rc).log2().floor() as i32);
    (0..=20).map(|m| {
        let step = base * 2f64.powi(-m);
        base + ((d - base) / step).floor() * step
    }).find(|&g| g >= lo && g <= d)
}

/// The smallest distance between two of the unit vectors `u` (about the smallest angle
/// between them): a hash grid of cell 1/sqrt(n) and the 27 cells about each; 0 for fewer
/// than two.
fn shell_exponent(points: &[P3], segments: &[[u32; 2]], inc: &[u32], v: usize) -> i32 {
    let th = least_angle(points, segments, inc, v);
    if th > 0.0 { ((-(th * th).log2()).ceil() as i32 + 1).clamp(24, 30) } else { 30 }
}

/// The smallest angle between the segments `inc` at vertex v, as the chord of their directions.
fn least_angle(points: &[P3], segments: &[[u32; 2]], inc: &[u32], v: usize) -> f64 {
    let xv = &points[v];
    let dirs: Vec<P3> = inc.iter().map(|&j| {
        let s = segments[j as usize];
        let d = sub(&points[if s[0] as usize == v { s[1] } else { s[0] } as usize], xv);
        let l = dot(&d, &d).sqrt();
        [d[0] / l, d[1] / l, d[2] / l]
    }).collect();
    min_chord(&dirs)
}

fn min_chord(u: &[P3]) -> f64 {
    if u.len() < 2 {
        return 0.0;
    }
    let mut g = 1.0 / (u.len() as f64).sqrt();
    loop {
        let key = |p: &P3| -> [i64; 3] { std::array::from_fn(|k| (p[k] / g).floor() as i64) };
        let mut cells: std::collections::HashMap<[i64; 3], Vec<usize>> = std::collections::HashMap::new();
        for (i, p) in u.iter().enumerate() {
            cells.entry(key(p)).or_default().push(i);
        }
        let mut best = f64::INFINITY;
        for (i, p) in u.iter().enumerate() {
            let k = key(p);
            for dx in -1..=1 { for dy in -1..=1 { for dz in -1..=1 {
                if let Some(v) = cells.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                    for &j in v {
                        if j > i {
                            let d = sub(p, &u[j]);
                            best = best.min(dot(&d, &d).sqrt());
                        }
                    }
                }
            }}}
        }
        // a nearer pair than g is always found; otherwise widen the cells
        if best <= g || g >= 2.0 {
            return if best.is_finite() { best } else { 2.0 };
        }
        g *= 4.0;
    }
}

fn sub(a: &P3, b: &P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: &P3, b: &P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// True when two of the segments `inc` at vertex v meet at less than 90 degrees.
fn is_acute(points: &[P3], segments: &[[u32; 2]], inc: &[u32], v: usize) -> bool {
    let pv = &points[v];
    let other = |k: u32| {
        let s = segments[k as usize];
        &points[if s[0] as usize == v { s[1] } else { s[0] } as usize]
    };
    inc.iter().enumerate().any(|(i, &k1)| inc[i + 1..].iter().any(|&k2| {
        let (a, b) = (other(k1), other(k2));
        (0..3).map(|c| (a[c] - pv[c]) * (b[c] - pv[c])).sum::<f64>() > 0.0
    }))
}

fn exact_point(a: &P3, b: &P3, t: f64) -> bool {
    let input = [*a, *b];
    let s = [SPoint::seg(0, 1, t)];
    crate::mixed::Mixed::new(&input, &s).is_exact(crate::mixed::Pt::S(0))
}

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

/// Adds b to the nonoverlapping expansion e[..*n] (Shewchuk's grow-expansion, zeros
/// dropped).
fn grow(e: &mut [f64; 12], n: &mut usize, b: f64) {
    let mut q = b;
    let mut m = 0;
    for i in 0..*n {
        let (s, h) = two_sum(q, e[i]);
        q = s;
        if h != 0.0 {
            e[m] = h;
            m += 1;
        }
    }
    if q != 0.0 {
        e[m] = q;
        m += 1;
    }
    *n = m;
}

/// The exact a + t (b - a) as a nonoverlapping expansion (zeros dropped), with its
/// length; None when a term is not finite.
fn coordinate_expansion(a: f64, b: f64, t: f64) -> Option<([f64; 12], usize)> {
    let (s, es) = two_sum(b, -a);
    let (p, ep) = two_product(t, s);
    let (q, eq) = two_product(t, es);
    let terms = [a, p, ep, q, eq];
    if !terms.iter().all(|x| x.is_finite()) {
        return None;
    }
    let mut e = [0.0; 12];
    let mut n = 0;
    for x in terms {
        grow(&mut e, &mut n, x);
    }
    Some((e, n))
}

/// Sign of the expansion e[..n] minus x minus y, exactly.
fn sign_minus(e: &[f64; 12], n: usize, x: f64, y: f64) -> i8 {
    let mut f = *e;
    let mut m = n;
    grow(&mut f, &mut m, -x);
    grow(&mut f, &mut m, -y);
    if m == 0 { 0 } else if f[m - 1] > 0.0 { 1 } else { -1 }
}

/// a + t (b - a) rounded to the nearest double, ties to even (as
/// [`crate::mixed::Mixed::rounded`] for a segment point, without big integers).
fn rounded_coordinate(a: f64, b: f64, t: f64) -> Option<f64> {
    let (e, n) = coordinate_expansion(a, b, t)?;
    if n == 0 {
        return Some(0.0); // an exact zero is +0
    }
    let mut h: f64 = e[..n].iter().fold(0.0, |x, y| x + y);
    if !h.is_finite() {
        return None;
    }
    // move h to the double nearest the exact value: the exact value lies between the
    // midpoints to h's neighbours, a tie going to the even neighbour
    for _ in 0..4 {
        let (lo, hi) = (h.next_down(), h.next_up());
        // the midpoints h + (hi - h)/2 and h + (lo - h)/2, kept as two exact terms
        let above = sign_minus(&e, n, h, (hi - h) / 2.0);
        let below = sign_minus(&e, n, h, (lo - h) / 2.0);
        let even = |x: f64| x.to_bits() & 1 == 0;
        if above > 0 || (above == 0 && !even(h)) {
            h = hi;
        } else if below < 0 || (below == 0 && !even(h)) {
            h = lo;
        } else {
            return Some(h);
        }
    }
    None
}

fn insert_s(mesh: &mut Mesh<MixedPoints>, sp: SPoint, stats: &mut RecoveryStats) -> Result<u32, Error> {
    let id = mesh.g.push(sp);
    if exact_point(&mesh.g.input[sp.a as usize], &mesh.g.input[sp.b as usize], sp.t) {
        stats.exact_points += 1;
    }
    match mesh.insert(id)? {
        None => Ok(id),
        Some(v) => Err(Error::Internal(format!("the point on segment {}-{} at t = {} equals vertex {v}", sp.a, sp.b, sp.t))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::delaunay::verify_with;
    use std::collections::HashSet;

    fn lcg(s: &mut u64) -> f64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*s >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Recovers, then checks the result from the arrays: Delaunay over the input and S
    /// points (exact, under the perturbation), every segment a chain of edges from a to
    /// b through its own S points with increasing t.
    fn check(points: &[P3], segments: &[[u32; 2]]) -> Recovered {
        let r = recover(points, segments, 60).unwrap();
        let mut g = MixedPoints::new(points.to_vec());
        for sp in &r.s {
            g.push(*sp);
        }
        verify_with(&mut g, points.len() + r.s.len(), &r.tets).unwrap();
        let edges: HashSet<(u32, u32)> = r.tets.iter()
            .flat_map(|v| (0..4).flat_map(move |i| (i + 1..4).map(move |j| (v[i].min(v[j]), v[i].max(v[j])))))
            .collect();
        let mut used: HashSet<u32> = HashSet::new();
        for (k, c) in r.chains.iter().enumerate() {
            let s = segments[k];
            assert_eq!((c[0], *c.last().unwrap()), (s[0], s[1]), "segment {k}");
            for w in c.windows(2) {
                assert!(edges.contains(&(w[0].min(w[1]), w[0].max(w[1]))), "segment {k}: {w:?} is not an edge");
            }
            let mut last = 0.0;
            for &x in &c[1..c.len() - 1] {
                let sp = r.s[x as usize - points.len()];
                assert_eq!([sp.a, sp.b], s, "segment {k}");
                assert!(sp.t > last);
                last = sp.t;
                assert!(used.insert(x), "S point {x} on two segments");
            }
        }
        assert_eq!(used.len(), r.s.len());
        assert_eq!(r.s.len() as u32, r.stats.protection_points + r.stats.bisection_points);
        r
    }

    #[test]
    fn long_segments_through_a_point_cloud_are_recovered() {
        let mut s = 11u64;
        let mut pts: Vec<P3> = (0..600).map(|_| [lcg(&mut s), lcg(&mut s), lcg(&mut s)]).collect();
        // segments between far corners of the cloud: they pass close to many points
        let base = pts.len() as u32;
        // (three pairwise skew segments: crossing segments are invalid input)
        for c in [[-0.1, -0.1, -0.1], [1.1, 1.1, 1.1], [1.1, -0.1, 0.3], [-0.1, 1.1, 0.7], [0.4, 1.1, -0.1], [0.65, -0.1, 1.1]] {
            pts.push(c);
        }
        let segs = vec![[base, base + 1], [base + 2, base + 3], [base + 4, base + 5], [3, 77], [5, 401], [99, 500]];
        let r = check(&pts, &segs);
        assert!(r.stats.bisection_points > 0, "{:?}", r.stats);
        eprintln!("cloud: {:?} {:?}", r.stats, r.mixed);
    }

    /// The rounded segment points agree with the big-integer rounding.
    #[test]
    fn rounded_segment_points_agree_with_dyadic_arithmetic() {
        let mut s = 5u64;
        for k in 0..20000 {
            let pick = |s: &mut u64| match k % 3 {
                0 => (lcg(s) * 64.0).floor() / 8.0 - 4.0,
                1 => lcg(s) * 10.0 - 5.0,
                _ => (lcg(s) - 0.5) * 1e-20,
            };
            let a = [pick(&mut s), pick(&mut s), pick(&mut s)];
            let b = [pick(&mut s), pick(&mut s), pick(&mut s)];
            let t = if k % 2 == 0 { (lcg(&mut s) * 4096.0).floor().max(1.0) / 4096.0 } else { lcg(&mut s).max(1e-9) };
            let input = [a, b];
            let sp = [SPoint::seg(0, 1, t)];
            let want = crate::mixed::Mixed::new(&input, &sp).rounded(crate::mixed::Pt::S(0));
            let got: Vec<f64> = (0..3).map(|c| rounded_coordinate(a[c], b[c], t).unwrap()).collect();
            assert_eq!(got.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), want.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                       "{a:?} {b:?} {t}");
        }
    }

    #[test]
    fn acute_fans_are_protected() {
        // segments from the origin at 1, 5 and 30 degrees in the xy-plane, plus a cloud
        let mut s = 3u64;
        let mut pts: Vec<P3> = vec![[0.0, 0.0, 0.0]];
        let mut segs = Vec::new();
        for deg in [0.0f64, 1.0, 5.0, 30.0] {
            let a = deg.to_radians();
            pts.push([a.cos(), a.sin(), 0.0]);
            segs.push([0, pts.len() as u32 - 1]);
        }
        for _ in 0..300 {
            pts.push([lcg(&mut s) * 2.0 - 0.5, lcg(&mut s) * 2.0 - 1.0, lcg(&mut s) * 0.2 - 0.1]);
        }
        let r = check(&pts, &segs);
        // only the origin is acute, and only missing pieces are split (Si's rules 2 and 3
        // about it): the 1 and 5 degree spokes cannot all be edges
        assert_eq!(r.stats.protected_vertices, 1, "{:?}", r.stats);
        assert!(r.stats.protection_points >= 1 && r.stats.protection_points < 40, "{:?}", r.stats);
        eprintln!("fan: {:?}", r.stats);
    }

    #[test]
    fn cell_diagonals_of_a_cospherical_lattice_are_recovered() {
        let n = 5;
        let mut pts = Vec::new();
        let id = |i: usize, j: usize, k: usize| (i * n * n + j * n + k) as u32;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    pts.push([i as f64 * 0.25, j as f64 * 0.25, k as f64 * 0.25]);
                }
            }
        }
        let mut segs = Vec::new();
        for i in 0..n - 1 {
            for j in 0..n - 1 {
                // a body diagonal of every cell in one layer, the other face diagonal in the next
                segs.push([id(i, j, 1), id(i + 1, j + 1, 2)]);
                segs.push([id(i + 1, j, 3), id(i, j + 1, 3)]);
            }
        }
        let r = check(&pts, &segs);
        eprintln!("lattice: {:?}", r.stats);
    }

    #[test]
    fn a_twisted_prism_and_its_segments_are_recovered() {
        // Schonhardt: two triangles, the top one twisted by 30 degrees, joined by the
        // diagonals of the twisted side faces
        let mut pts = Vec::new();
        for (h, rot) in [(0.0f64, 0.0f64), (1.0, 30.0)] {
            for k in 0..3 {
                let a = (120.0 * k as f64 + rot).to_radians();
                pts.push([a.cos(), a.sin(), h]);
            }
        }
        let segs = vec![[0, 1], [1, 2], [2, 0], [3, 4], [4, 5], [5, 3], [0, 3], [1, 4], [2, 5], [0, 4], [1, 5], [2, 3]];
        let r = check(&pts, &segs);
        eprintln!("prism: {:?}", r.stats);
    }

    #[test]
    fn too_deep_recovery_and_bad_input_are_errors() {
        let mut s = 5u64;
        let mut pts: Vec<P3> = (0..400).map(|_| [lcg(&mut s), lcg(&mut s), lcg(&mut s)]).collect();
        pts.push([-0.1, -0.1, -0.1]);
        pts.push([1.1, 1.1, 1.1]);
        let segs = [[400, 401]];
        assert!(matches!(recover(&pts, &segs, 1), Err(Error::Internal(m)) if m.contains("halvings")));
        assert!(matches!(recover(&pts, &[[0, 0]], 60), Err(Error::Input(_))));
        assert!(matches!(recover(&pts, &[[0, 999]], 60), Err(Error::Input(_))));
        let mut twice = pts.clone();
        twice.push(pts[7]);
        assert!(matches!(recover(&twice, &[[0, 1]], 60), Err(Error::Input(m)) if m.contains("coincide")));
    }

    fn plc_of(points: Vec<P3>, facets: Vec<Vec<Vec<u32>>>) -> crate::plc::Plc {
        crate::plc::Plc { points, segments: Vec::new(), facets }
    }

    fn voxel(cells: &[[i32; 3]], tilt: bool) -> crate::plc::Plc {
        let set: HashSet<[i32; 3]> = cells.iter().copied().collect();
        let mut index: HashMap<[i32; 3], u32> = HashMap::default();
        let mut points = Vec::new();
        let mut facets = Vec::new();
        let mut pid = |c: [i32; 3], points: &mut Vec<P3>| *index.entry(c).or_insert_with(|| {
            let p = [c[0] as f64 * 0.25, c[1] as f64 * 0.25, c[2] as f64 * 0.25];
            points.push(if tilt {
                [2.0 * p[0] + p[1], -p[0] + 2.0 * p[1] + p[2], p[1] + 3.0 * p[2]]
            } else { p });
            points.len() as u32 - 1
        });
        for &c in cells {
            for axis in 0..3 {
                for side in [0, 1] {
                    let mut nb = c;
                    nb[axis] += if side == 1 { 1 } else { -1 };
                    if set.contains(&nb) {
                        continue;
                    }
                    let mut base = c;
                    base[axis] += side;
                    let (u, v) = [(1, 2), (2, 0), (0, 1)][axis];
                    let corners: Vec<u32> = [(0, 0), (1, 0), (1, 1), (0, 1)].iter().map(|&(du, dv)| {
                        let mut q = base;
                        q[u] += du;
                        q[v] += dv;
                        pid(q, &mut points)
                    }).collect();
                    facets.push(vec![corners]);
                }
            }
        }
        plc_of(points, facets)
    }

    #[test]
    fn subfacets_after_segment_recovery() {
        let fichera: Vec<[i32; 3]> = (0..8).map(|k| [k & 1, (k >> 1) & 1, (k >> 2) & 1]).filter(|c| *c != [1, 1, 1]).collect();
        let slab: Vec<[i32; 3]> = (0..12).map(|k| [k % 4, k / 4, 0]).collect();
        let mut prism_pts = Vec::new();
        for (h, rot) in [(0.0f64, 0.0f64), (1.0, 30.0)] {
            for k in 0..3 {
                let a = (120.0 * k as f64 + rot).to_radians();
                prism_pts.push([a.cos(), a.sin(), h]);
            }
        }
        let prism = plc_of(prism_pts, [[0, 2, 1], [3, 4, 5], [0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4], [2, 0, 3], [2, 3, 5]]
            .iter().map(|t| vec![t.to_vec()]).collect());
        // two stacked cells with their interface as a facet, and free points just above and
        // below it: the interface triangles stop being Delaunay (hull faces never do)
        let mut cube = voxel(&[[0, 0, 0], [0, 0, 1]], false);
        let corner = |p: P3, pts: &[P3]| pts.iter().position(|q| *q == p).unwrap() as u32;
        let iface = vec![vec![corner([0.0, 0.0, 0.25], &cube.points), corner([0.25, 0.0, 0.25], &cube.points),
                              corner([0.25, 0.25, 0.25], &cube.points), corner([0.0, 0.25, 0.25], &cube.points)]];
        cube.facets.push(iface);
        let mut seed = 21u64;
        for k in 0..40 {
            let (u, v) = (0.02 + 0.21 * lcg(&mut seed), 0.02 + 0.21 * lcg(&mut seed));
            let d = 0.0005 + 0.01 * lcg(&mut seed);
            cube.points.push([u, v, if k % 2 == 0 { 0.25 + d } else { 0.25 - d }]);
        }
        let near = recover_plc(&cube, 60).unwrap();
        eprintln!("interface with near points: {} subfacets, {} missing", near.subfacets.iter().map(|t| t.len()).sum::<usize>(), near.missing.len());
        assert!(!near.missing.is_empty(), "facet recovery has work to do");
        for (name, plc) in [("fichera", voxel(&fichera, false)), ("fichera tilted", voxel(&fichera, true)),
                            ("slab", voxel(&slab, false)), ("slab tilted", voxel(&slab, true)), ("prism", prism)] {
            let r = recover_plc(&plc, 60).unwrap();
            // every subfacet set covers its facet: as many triangles as the facet needs
            assert!(r.subfacets.iter().all(|t| !t.is_empty()), "{name}");
            eprintln!("{name}: {} points, {} S points, {} subfacets, {} missing", plc.points.len(), r.rec.s.len(),
                      r.subfacets.iter().map(|t| t.len()).sum::<usize>(), r.missing.len());
        }
    }
}
