// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Constrained Delaunay refinement (M5 stage 2 of the pre-registered 3D plan; lab
//! design note m5-refinement.md).
//!
//! Starts from the constrained Delaunay tetrahedralization of boundary recovery and
//! inserts points until no subsegment or subfacet is encroached and no tetrahedron of
//! the domain is too large (circumradius R > alpha h) or skinny (R / shortest edge >
//! B). Split classes in priority order:
//! 1. an encroached subsegment (a vertex strictly inside its diametral ball) is split
//!    at its midpoint, an S point on its input segment;
//! 2. an encroached subfacet (a vertex strictly inside its equatorial ball) is split at
//!    its circumcentre, an F point exactly in its facet's plane; if that point lies
//!    beyond a subsegment of the facet, or would encroach a subsegment, the subsegment
//!    is split instead;
//! 3. a bad tetrahedron is split at its circumcentre, a volume point (doubles); if the
//!    point lies beyond a subfacet, or would encroach a subfacet or a subsegment, those
//!    are queued and the point is not inserted.
//!
//! Every insertion is constrained Bowyer-Watson: the cavity is the set of tetrahedra
//! whose circumspheres contain the point (exact insphere with the index-ordered
//! perturbation), reached without crossing a subfacet, except subfacets that contain
//! the point, which are split with it. The number of inserted points is capped: hitting
//! the cap is an error, never a hang.

use std::collections::{BinaryHeap, HashMap, VecDeque};

use crate::delaunay::Geom;
use crate::facetrec::{face, key, Boundary, Complex, FastKey, NONE};
use crate::mixed::{MixedCounters, MixedPoints, Pt, SPoint};
use crate::predicates::P3;

#[derive(Debug, Clone, Copy)]
pub struct RefineOptions {
    /// target size: split a tetrahedron when R > alpha h (0: no size bound)
    pub h: f64,
    pub alpha: f64,
    /// radius-edge bound B (0: no quality bound)
    pub ratio: f64,
    /// protecting balls at the sharp apexes (State::balls); off only in the defect tests,
    /// which check that the size floor still stops the cascade they end
    pub protect: bool,
    pub max_points: usize,
    /// threads of the flip prescans and of smoothing: 1 runs them not at all (the sequential pass alone);
    /// more expects the caller to run refine() inside a rayon pool of that size. The
    /// output is the same for any value.
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, Default)]
pub struct RefineStats {
    pub segment_points: u32,
    pub facet_points: u32,
    pub volume_points: u32,
    pub rejected: u32,
    /// insertions that fell back to the minimal cavity (the tetrahedra holding the point)
    pub minimal: u32,
    /// subsegments left unsplit because doubles cannot split them (small input angles)
    pub exempt: u32,
    /// encroached subfacets left unsplit by the small-angle rule
    pub exempt_faces: u32,
    /// points inserted to remove slivers (dihedral refinement, M6 step 1)
    pub sliver_points: u32,
    /// slivers left: below the dihedral bound when refinement ended
    pub slivers_left: u32,
    /// volume vertices moved to remove slivers (M6 step 2)
    pub sliver_moves: u32,
    /// volume vertex moves by smoothing (M6 step 3)
    pub smooth_moves: u32,
    /// volume vertex moves of the floor repair (tetrahedra below Q_FLOOR or DIHEDRAL_MIN at the end)
    pub floor_moves: u32,
    /// compass searches the floor repair made, a vertex and its star each
    pub floor_searches: u32,
    /// 2-3 and 3-2 flips that improved quality (M6 step 3)
    pub flips: u32,
    /// edge removals (rings of 4 or more tetrahedra) that improved quality
    pub edge_removals: u32,
    /// Lawson flips restoring the Delaunay property after insertions.
    pub lawson_flips: u32,
    /// caps (remove_caps) found after the improvement passes
    pub cap_targets: u32,
    /// caps whose interior edge's ring was replaced by the star of a new point
    pub cap_removals: u32,
    /// of cap_removals: those whose star also took the layer around the ring
    pub cap_layers: u32,
    /// volume points placed clear of a subfacet that is never split (locked or exempt), in
    /// place of a circumcentre that encroached it or lay beyond it (State::off_locked)
    pub off_locked: u32,
    /// candidate positions tried for such points
    pub off_locked_tries: u32,
    /// refinement splits not made because the element is below the floor (State::floor)
    pub floor_skips: u32,
    /// tetrahedra left because their circumcentre is, or lies next to, a vertex (NEAR_VERTEX)
    pub near_vertex_skips: u32,
    /// volume points lost again: a later point's cavity held every tetrahedron on them
    pub lost_points: u32,
    /// the most times a point was put back at one place where one had been lost
    pub most_put_back: u32,
    /// tetrahedra left because their point had been put back at its place PUT_BACK_MAX times
    pub put_back_skips: u32,
    /// sharp input vertices given a protecting ball (State::balls)
    pub protected_apexes: u32,
}

/// Fewer faces than this in a 2-3 pass are tried without the prescan (flip_passes).
const PRESCAN_MIN: usize = 4096;

/// The ring of an edge, in star order: the first EDGE_RING_MAX + 1 tetrahedra on it and how
/// many of them there are.
type Ring = ([u32; EDGE_RING_MAX + 1], usize);

/// What a flip pass visits, in sorted order: faces, or edges as [a, b, 0].
type Key3 = [u32; 3];

#[derive(Clone, Copy, PartialEq, Eq, Default)]
enum Visit {
    #[default]
    None,
    Faces,
    Edges,
    /// edges of a tetrahedron worth improving (State::poor)
    PoorEdges,
}

/// A flip pass after the first lists only what a tetrahedron made since the pass before
/// touches: the rest was refused then, and a refusal depends only on the tetrahedra on the
/// face or edge (the points do not move, and a tetrahedron is replaced, never changed). A
/// replacement during the pass brings back what the replaced tetrahedra held, if the pass
/// would have listed it at its start and has not come to it yet. So the tries that can
/// succeed, and their order, are those of a pass over everything.
#[derive(Default)]
struct Watch {
    visit: Visit,
    /// tetrahedra from this id on were made during the pass
    from: u32,
    at: Key3,
    back: BinaryHeap<std::cmp::Reverse<Key3>>,
}

impl Watch {
    /// The next to visit: from the sorted `list` (with its place there), or brought back.
    fn next(&mut self, list: &[Key3], i: &mut usize) -> Option<(Key3, Option<usize>)> {
        let back = self.back.peek().map(|r| r.0);
        let (k, place) = match (list.get(*i).copied(), back) {
            (Some(a), b) if b.is_none_or(|b| a <= b) => {
                *i += 1;
                (a, Some(*i - 1))
            }
            (_, Some(b)) => (b, None),
            _ => return None,
        };
        while self.back.peek().is_some_and(|x| x.0 == k) {
            self.back.pop();
        }
        self.at = k;
        Some((k, place))
    }
}

/// A 2-3 flip try's shape verdict computed beforehand (flip_passes' prescan): the two
/// tetrahedra's vertex arrays it was computed on, and whether the try passes the shape
/// test (worth a flip, and accept).
#[derive(Clone, Copy)]
struct Pre23 {
    v: [[u32; 4]; 2],
    pass: bool,
}

/// (smallest dihedral angle in degrees, q) of four vertices in the given order (doubles).
fn shape_of_xyz(xyz: &[P3], v: [u32; 4]) -> (f64, f64) {
    let x = v.map(|i| xyz[i as usize]);
    let mut c = f64::NEG_INFINITY;
    for (i, j, k, l) in DIHEDRAL_PAIRS {
        let e = sub3(&x[j], &x[i]);
        let (n1, n2) = (cross(&e, &sub3(&x[k], &x[i])), cross(&e, &sub3(&x[l], &x[i])));
        let d = (dot(&n1, &n1) * dot(&n2, &n2)).sqrt();
        if !(d > 0.0) {
            return (0.0, 0.0);
        }
        c = c.max((dot(&n1, &n2) / d).clamp(-1.0, 1.0));
    }
    (smallest_angle(c), shape_q(&x))
}

/// shape_of_xyz on the vertices in sorted order (State::shape).
fn shape_sorted(xyz: &[P3], mut v: [u32; 4]) -> (f64, f64) {
    v.sort_unstable();
    shape_of_xyz(xyz, v)
}

/// State::accept's rule on shapes already computed: the new set raises the worst
/// (dihedral, q), or keeps the worst at least the floors and lowers the total badness.
fn accept_shapes(old: &[(f64, f64)], ns: &[(f64, f64)]) -> bool {
    let (wn, wo) = (State::worst_of(ns), State::worst_of(old));
    if State::better(wn, wo) {
        return true;
    }
    wn.0 >= wo.0.min(DIHEDRAL_MIN) && wn.1 >= wo.1.min(SMOOTH_FLOOR) && State::badness_of(ns) < State::badness_of(old) - 1e-9
}

/// The least worst q with which accept_shapes can take a new set, given the old set's worst
/// (dihedral, q): both its rules ask for as much, unless the smallest angle may still rise.
fn least_q(old: (f64, f64)) -> f64 {
    if old.0 >= DIHEDRAL_MIN { old.1.min(SMOOTH_FLOOR) } else { f64::NEG_INFINITY }
}

/// shape_sorted(v).1 alone, bit for bit: the same degeneracy test without the arc cosine.
fn q_sorted(xyz: &[P3], mut v: [u32; 4]) -> f64 {
    v.sort_unstable();
    let x = v.map(|i| xyz[i as usize]);
    for (i, j, k, l) in DIHEDRAL_PAIRS {
        let e = sub3(&x[j], &x[i]);
        let (n1, n2) = (cross(&e, &sub3(&x[k], &x[i])), cross(&e, &sub3(&x[l], &x[i])));
        if !((dot(&n1, &n1) * dot(&n2, &n2)).sqrt() > 0.0) {
            return 0.0;
        }
    }
    shape_q(&x)
}

/// The shape test of a 2-3 flip try (try_23): the two tetrahedra v1, v2 are worth a flip
/// (worst dihedral below DIHEDRAL_MIN or worst q at most 0.9) and the three new ones `cand`
/// are accepted.
fn shape_test_23(xyz: &[P3], v1: [u32; 4], v2: [u32; 4], cand: &[[u32; 4]; 3]) -> bool {
    let os = [shape_sorted(xyz, v1), shape_sorted(xyz, v2)];
    let old = State::worst_of(&os);
    if old.0 >= DIHEDRAL_MIN && old.1 > 0.9 {
        return false; // not worth a flip
    }
    // q first, without the arc cosine
    let least = least_q(old);
    if cand.iter().any(|&c| q_sorted(xyz, c) < least) {
        return false;
    }
    let ns: [(f64, f64); 3] = cand.map(|c| shape_sorted(xyz, c));
    accept_shapes(&os, &ns)
}

/// A side of a tetrahedron as `State::cavity` reads it: the face wound inward, the tetrahedron
/// across it, whether it is a subfacet, whether it is one of the 2D cavity, and the sign of the
/// point against it once asked for.
struct Side {
    f: [u32; 3],
    u: u32,
    sub: bool,
    plane: bool,
    o: Option<i8>,
}

/// Sets of tetrahedra for one search at a time, without hashing: a mark counts only when it
/// carries the number of the search under way.
#[derive(Default)]
struct Marks {
    now: u32,
    /// by tetrahedron: the search that took it and its place in that search's list
    at: Vec<(u32, u32)>,
    /// by tetrahedron: the search that found the point outside its circumsphere
    out: Vec<u32>,
    /// the tetrahedra taken, in the order they were, with their sides and whether they are in
    /// the cavity the search ended with
    list: Vec<u32>,
    sides: Vec<[Side; 4]>,
    within: Vec<bool>,
}

impl Marks {
    fn begin(&mut self, n: usize) {
        if self.now == u32::MAX {
            *self = Marks::default();
        }
        self.now += 1;
        if self.at.len() < n {
            self.at.resize(n, (0, 0));
            self.out.resize(n, 0);
        }
        self.list.clear();
        self.sides.clear();
        self.within.clear();
    }

    fn take(&mut self, t: u32, sides: [Side; 4]) {
        self.at[t as usize] = (self.now, self.list.len() as u32);
        self.list.push(t);
        self.sides.push(sides);
        self.within.push(true);
    }

    /// Whether the cavity holds u.
    fn holds(&self, u: u32) -> bool {
        u != NONE && self.slot(u).is_some_and(|i| self.within[i])
    }

    /// The sides the cavity has on its boundary.
    fn boundary(&self) -> impl Iterator<Item = &Side> {
        self.sides.iter().zip(&self.within).filter(|(_, w)| **w).flat_map(|(s, _)| s).filter(|s| !self.holds(s.u))
    }

    fn slot(&self, t: u32) -> Option<usize> {
        let (search, i) = self.at[t as usize];
        (search == self.now).then_some(i as usize)
    }

    fn is_out(&self, t: u32) -> bool {
        self.out[t as usize] == self.now
    }

    fn set_out(&mut self, t: u32) {
        self.out[t as usize] = self.now;
    }
}

struct State<'a> {
    g: MixedPoints,
    cx: Complex,
    xyz: Vec<P3>,
    /// per tetrahedron id, values of q_of, shape(..).0 and min_dihedral already computed
    /// (NaN: not yet); a vertex move clears the entries of its star (see `moved`)
    memo: TetMemo,
    /// insertion radius per vertex: an input vertex's shortest incident edge at the start,
    /// an inserted point's distance to its nearest neighbour when inserted (small-angle rule)
    rins: Vec<f64>,
    inside: Vec<bool>,
    /// per tetrahedron: the size h of its region (0: no size bound; negative: a hole, not
    /// refined for quality or size)
    hsz: Vec<f64>,
    /// subfacet -> its facets (two where touching shells share it)
    sub: HashMap<[u32; 3], Vec<u32>, FastKey>,
    /// subsegment -> chain index
    seg: HashMap<(u32, u32), u32, FastKey>,
    chains: Vec<Vec<u32>>,
    /// input segment (its end points, as ekey) -> its chains: the pieces an S point of that
    /// segment may split, found without scanning every subsegment
    chain_of: HashMap<(u32, u32), Vec<u32>>,
    /// per input vertex: whether two segments meet there at less than 60 degrees
    small_apex: Vec<bool>,
    /// Protecting balls (centre, radius): around each sharp apex, a ball of BALL_REL times the
    /// distance to the nearest other input point (State::protected), sorted by the centre's x
    balls: Vec<(P3, f64)>,
    /// the largest radius among `balls`
    ball_max: f64,
    /// per input vertex: the other end points of the input segments that end there
    seg_ends: Vec<Vec<u32>>,
    /// per chain: whether every input facet with that segment on its boundary is a single,
    /// unlocked triangle (the input is a free triangle surface there)
    tri_chain: Vec<bool>,
    /// per input vertex: whether every input segment ending there is one of tri_chain (an
    /// input vertex of a triangle surface, which the polygon path would have as a Steiner
    /// point on its facet)
    tri_vertex: Vec<bool>,
    /// what the flip pass under way visits
    watch: Watch,
    /// per facet: its input vertices, and the input edges of its loops
    fverts: Vec<Vec<u32>>,
    fedges: Vec<Vec<(u32, u32)>>,
    /// facets the caller locked (curved surfaces sampled on the surface): no point is
    /// inserted on them or on their edges
    locked_facet: Vec<bool>,
    locked_edge: std::collections::HashSet<(u32, u32)>,
    /// the subfacets being split on the current call chain
    splitting: Vec<[u32; 3]>,
    /// per facet: three input points spanning its plane, and the projection axis
    frame: Vec<([u32; 3], usize)>,
    opt: RefineOptions,
    stats: RefineStats,
    segq: VecDeque<(u32, u32)>,
    subq: VecDeque<[u32; 3]>,
    tetq: BinaryHeap<(u64, std::cmp::Reverse<[u32; 4]>, u32)>,
    /// slivers (minimum dihedral below DIHEDRAL_MIN), the lowest priority, worst first
    dihq: BinaryHeap<(std::cmp::Reverse<u64>, std::cmp::Reverse<[u32; 4]>, u32)>,
    n: MixedCounters,
    /// a graded size field (`h` given as a function): the size at a point is the smaller of
    /// its region's and the field's there
    size: Option<&'a crate::size::SizeField>,
    /// pile-up count P(N); None only when the largest absolute input coordinate is zero
    pileup: Option<Pileup>,
    /// places where a volume point was lost: how often one was put back there, and how often
    /// one was asked for past PUT_BACK_MAX
    lost: HashMap<[i64; 3], (u32, u32)>,
    /// SAME_PLACE x the largest absolute input coordinate
    place: f64,
    /// tetrahedra (sorted vertices) State::off_locked found no point for: not tried again
    off_failed: std::collections::HashSet<[u32; 4]>,
    /// State::cavity stops growing past this many tetrahedra (usize::MAX but in off_locked)
    cav_limit: usize,
    marks: Marks,
    /// no tetrahedron, subfacet or subsegment shorter than this (FLOOR_REL times the input's
    /// bounding-box diagonal) is split: refinement towards a small input angle stops here
    /// instead of at rounding
    floor: f64,
    _p: std::marker::PhantomData<&'a ()>,
}

/// M6 step 1: a tetrahedron (with a size) whose smallest dihedral angle is below this many
/// degrees is split at the lowest priority, unless its circumradius is below
/// SLIVER_FILTER h (its circumcentre would come too close to a vertex), up to
/// SLIVER_CAP times the points refinement inserted before (lfs-free cap).
const DIHEDRAL_MIN: f64 = 15.0;
const SLIVER_FILTER: f64 = 0.7;
const SLIVER_CAP: f64 = 0.10;
/// Boundary size (M6 design note; turned on after sliver removal, the owner's decision of
/// 2026-11-20): a subsegment longer than SEG_C alpha h, or a subfacet whose circumradius
/// exceeds FAC_C alpha h (h of the regions around them), is split even when not
/// encroached, so the boundary is discretized to the size before the volume.
/// FAC_C and ALPHA (Python) were chosen together on V8's C2 and C3 rows (2026-11-21:
/// FAC_C 0.68 with ALPHA 0.99-1.0 and 0.7 with 1.0 meet all of them, 0.5 and 0.75 do not), so V8 is
/// not an independent check of them.
const SEG_C: f64 = 1.0;
const FAC_C: f64 = 0.68;
/// Smoothing takes a move that raises the mean q of the star while its worst q stays at
/// least min(before, SMOOTH_FLOOR) (and the dihedral and ratio rules hold).
const SMOOTH_FLOOR: f64 = 0.5;
/// The plan's floor on q (V9): the floor repair works only on tetrahedra below it or below
/// DIHEDRAL_MIN, so a mesh that already meets both floors is not changed by it.
const Q_FLOOR: f64 = 0.30;
/// The most compass-search rounds of the floor repair per vertex (a bound, so the pass ends).
const FLOOR_ROUNDS: u32 = 200;
/// How often a tetrahedron whose circumcentre split a constraint instead is tried again.
const MAX_RETRIES: u8 = 3;
/// A tetrahedron whose circumcentre lies beyond a subfacet it may not split is split at the
/// circumcentre's projection on the facet when its longest edge exceeds LARGE_EDGE alpha h
/// and no vertex is within PROJECT_GAP alpha h of that point.
const LARGE_EDGE: f64 = 1.5;
const PROJECT_GAP: f64 = 0.5;
/// A facet point within SAME_POINT times its subfacet's circumradius R of a vertex of the
/// subfacet holding it is that vertex (split_facet_toward leaves the subfacet, counted in
/// exempt_subfacets, as for an exact match). The same holds for a tetrahedron's
/// circumcentre and a vertex of the tetrahedron holding it, with R the tetrahedron's
/// circumradius (split_tet leaves the tetrahedron, counted in rejected_points, as for an
/// exact match). 2^-40 = 9.1e-13:
/// - above the circumcentre's rounding: a few ulps of the coordinates |x| and of R; fuzz
///   seed 4 gave 3.7e-15 R (|x| = 82 R), 250 times below. Where the coordinates' ulps
///   exceed 2^-40 R (R < 2.4e-4 |x|) it catches no more than the exact comparison did.
/// - below any point refinement means to place: the new edge would be 1.1e12 times shorter
///   than R, so the subfacets on it have radius-edge ratios near 1e12 and splitting them
///   only repeats the case at a smaller scale; and 2^-40 R is far below the smallest input
///   feature (3e-8 of the diagonal at the geometry engine's tolerance) for R up to the
///   domain's size.
const SAME_POINT: f64 = 1.0 / (1u64 << 40) as f64;
/// A facet point within NEAR_POINT times its subfacet's circumradius R of any vertex of the
/// subfacets its 2D cavity removes is not inserted either (split_facet_toward leaves the
/// subfacet, counted in exempt_subfacets, as for SAME_POINT). A facet's triangulation is
/// constrained, not Delaunay, so two subfacets on one edge can have nearly the same circumcircle
/// without either being empty: their circumcentres lie far from every vertex but close to each
/// other, the second split puts a point next to the first, and the short edge they make starts a
/// cascade of skinny subfacets halving towards that point. Measured on a CAD hollow cylinder's
/// cap at h = 0.5 (R 0.24, circumcentres 1.1e-4 apart): about 40 facet splits, then a column of
/// tetrahedron splits above them, tetrahedra of 1.2e-11 h^3 and edges of 1.8e-4. 0.1:
/// - such a point makes an edge at least 10 times shorter than R, so the subfacets on it have
///   radius-edge ratios of 5 or more, over three times SUB_RATIO (1.5): they are split again and
///   the case repeats one scale down; the point never makes the facet better;
/// - measured on that cap: 1e-2 left part of the cascade (85,042 tetrahedra, 1.5e-6 h^3, 152
///   accepted points within 0.03 R), 0.1 removed it (78,944, 6.1e-6 h^3); 0.25 also changed the
///   mesh at h = 1, 0.1 did not; six other CAD meshes (a torus, a plate with a hole, a cylinder,
///   a slot, concentric rings, the hollow cylinder at h = 2) were unchanged or within one
///   tetrahedron, and a boss join lost 110 of 35,314 with the same smallest tetrahedron.
/// Termination: it only refuses points, so it adds no insertion and changes no bound on the
/// insertion radii of the points inserted; the subfacet it leaves is queued again when a later
/// insertion changes its neighbourhood, as for SAME_POINT. The tetrahedra's radius-edge bound
/// (V7) is checked as before.
const NEAR_POINT: f64 = 0.1;
/// A tetrahedron's circumcentre within NEAR_VERTEX times its circumradius of a vertex of the
/// cavity it would open is not inserted; the tetrahedron stays, counted in near_vertex_skips.
/// It is NEAR_POINT's rule for facets, for the same reason. In a Delaunay tetrahedralization no
/// vertex lies inside a circumsphere, so this happens only where constraints or flips kept a
/// tetrahedron whose circumsphere holds one. The short edge makes the ratio bound fill the space
/// round it with tetrahedra that grow from its length: the public part CTC-04 rd, on a surface
/// with longer triangles along its cylinders, got 823 with edges near 0.008 mm at h = 46.8 mm
/// from one point at 0.0022 of the circumradius, and Studio refused it; with its small fillets
/// removed, 66 below Studio's bound from one at 0.0112.
/// 1/64, not NEAR_POINT's 0.1: 62 CAD inputs that mesh insert points down to 0.021, six of
/// them below 0.12, and end within the bounds; 0.1 would change those meshes and 1/64 changes
/// none of the 62.
/// Termination: it only refuses points. The tetrahedron has left the queue, and refinement
/// queues one again only after a try at it inserted a point, or when an insertion makes it anew.
const NEAR_VERTEX: f64 = 1.0 / 64.0;

/// A volume point whose every tetrahedron lies in a later point's cavity is lost: no new
/// tetrahedron has it. Two circumcentres can each take the other out, and then the two are
/// put in and lost in turn without end (a strip of needle triangles on NIST FTC-07 ap242-e2:
/// 100,000 points at two places). A point is put back where one was lost at most this many
/// times; after that the tetrahedron that asks for it stays.
const PUT_BACK_MAX: u32 = 16;

/// Two places this near, times the largest absolute input coordinate, are one place (the
/// circumcentres that come again differ in their last digits).
const SAME_PLACE: f64 = 1e-7;

/// Tetrahedra left at one place for PUT_BACK_MAX before the input is refused: a guard that
/// ends refinement whatever makes the place asked for again.
const PUT_BACK_ASKS: u32 = 10_000;
/// Pile-up refusal P(N): when more than PILEUP_N accepted points lie within PILEUP_R x (the largest absolute input
/// coordinate) of one apex of a small input angle, refinement is splitting towards that apex without end (the
/// concentric-shell cascade down to the doubles' ulps; three inputs measured ran past 600 s) and stops with a named error.
/// PILEUP_R is degenerate_subfacet's radius. PILEUP_N was chosen on 2026-12-04: the meshing inputs measured put at
/// most 1,846 points there, and the three cascades measured pass 50,000 after 60-90 s.
const PILEUP_N: u32 = 50_000;
const PILEUP_R: f64 = 1e-6;

/// Lawson flips after one insertion, at most (they end on their own; this is a guard).
const LAWSON_CAP: u32 = 10_000;
/// Pieces of a chain on each side of a segment point's bisected position that insert checks
/// for holding the point.
const LONE_WINDOW: usize = 2;
/// A facet's frame triple is kept when the squared sine of its angle exceeds this (in
/// doubles); below it the s, r system of a facet point is ill-conditioned.
const FRAME_SIN2: f64 = 1e-8;
/// Small-angle rule for subsegments (encroachment): two input segments meeting below this
/// angle's cosine span a small angle. 60 degrees, the bound of small_apex (the 30-degree
/// variant measured in the (C) study's iteration 1 was slower and no better).
const SPAN_COS: f64 = 0.5;
/// Cosine of the smallest angle a triangle can have and still meet the radius-edge bound b
/// (its ratio is at least 1 / (2 sin theta) for its smallest angle theta; a tetrahedron is
/// at least as bad as any of its faces): an input angle below it forces a worse element.
fn ratio_cos(b: f64) -> f64 {
    let s = 1.0 / (2.0 * b);
    if s >= 1.0 { 0.0 } else { (1.0 - s * s).sqrt() }
}
/// Facet quality bound: a subfacet with a larger radius-edge ratio is split (2D Ruppert's
/// sqrt(2) with a margin).
const SUB_RATIO: f64 = 1.5;
/// A fast hasher for small integer keys (the shape memo), in place of the default SipHash:
/// the keys are vertex indices, not untrusted input.
/// Edge removal: the largest ring of tetrahedra around an edge it considers.
const EDGE_RING_MAX: usize = 7;

/// The point on segment [c, d] closest to x, as its parameter in [0, 1].
fn closest_t(x: &P3, c: &P3, d: &P3) -> f64 {
    let u = sub3(d, c);
    let uu = dot(&u, &u);
    if !(uu > 0.0) {
        return 0.0;
    }
    (dot(&sub3(x, c), &u) / uu).clamp(0.0, 1.0)
}

/// Distance from x to segment [c, d].
fn seg_dist(x: &P3, c: &P3, d: &P3) -> f64 {
    let t = closest_t(x, c, d);
    let q: P3 = std::array::from_fn(|k| c[k] + t * (d[k] - c[k]));
    let e = sub3(x, &q);
    dot(&e, &e).sqrt()
}

/// Thin parts of facets, before refinement: two input edges of one facet without a common
/// end point that lie a distance d apart over a length L. A subsegment is split while a
/// vertex of the other edge lies in its diametral ball, so both edges end in pieces of about
/// 2d where they are d apart: about L / (2d) points. When that estimate (the largest over
/// the parts of the shorter edge within d sqrt(2)^k of the other, k = 1..8) exceeds the point
/// cap, refinement ends at once with the error the cap would give, naming the facet; reaching
/// the cap point by point took hours on such inputs. It is an estimate, not a bound: points
/// of the two edges that fall exactly opposite each other need fewer. Locked facets get no
/// points and are skipped.
fn thin_facets(xyz: &[P3], fedges: &[Vec<(u32, u32)>], locked_facet: &[bool], cap: usize) -> Result<(), String> {
    for (fi, es) in fedges.iter().enumerate() {
        if es.len() < 4 || locked_facet[fi] {
            continue;
        }
        let len = |e: &(u32, u32)| { let d = sub3(&xyz[e.1 as usize], &xyz[e.0 as usize]); dot(&d, &d).sqrt() };
        // only pairs closer than the longest edge / (2 cap) can exceed the cap
        let reach = es.iter().map(len).fold(0.0, f64::max) / (2.0 * cap as f64);
        let bb: Vec<(P3, P3)> = es.iter().map(|&(a, b)| {
            let (p, q) = (xyz[a as usize], xyz[b as usize]);
            (std::array::from_fn(|k| p[k].min(q[k]) - reach), std::array::from_fn(|k| p[k].max(q[k]) + reach))
        }).collect();
        let mut order: Vec<usize> = (0..es.len()).collect();
        order.sort_by(|&i, &j| bb[i].0[0].total_cmp(&bb[j].0[0]));
        for (oi, &i) in order.iter().enumerate() {
            for &j in &order[oi + 1..] {
                if bb[j].0[0] > bb[i].1[0] {
                    break;
                }
                let (e, f) = (es[i], es[j]);
                if e.0 == f.0 || e.0 == f.1 || e.1 == f.0 || e.1 == f.1 || (0..3).any(|k| bb[j].0[k] > bb[i].1[k] || bb[i].0[k] > bb[j].1[k]) {
                    continue;
                }
                // along the shorter edge [a, b], distance to the other edge [c, d] (convex in t)
                let (s, o) = if len(&e) <= len(&f) { (e, f) } else { (f, e) };
                let (a, b, c, d) = (xyz[s.0 as usize], xyz[s.1 as usize], xyz[o.0 as usize], xyz[o.1 as usize]);
                let at = |t: f64| -> P3 { std::array::from_fn(|k| a[k] + t * (b[k] - a[k])) };
                let dist = |t: f64| seg_dist(&at(t), &c, &d);
                // the minimum by ternary search on the convex distance
                let (mut lo, mut hi) = (0.0f64, 1.0f64);
                for _ in 0..100 {
                    let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                    if dist(m1) <= dist(m2) { hi = m2 } else { lo = m1 }
                }
                let tm = (lo + hi) / 2.0;
                let dmin = dist(tm);
                if !(dmin > 0.0) || !(dmin < reach) {
                    continue;
                }
                let l = len(&s);
                let mut best = 0.0f64;
                for k in 1..=8 {
                    let r = dmin * std::f64::consts::SQRT_2.powi(k);
                    // the ends of {t : dist(t) <= r} around tm, by bisection
                    let edge = |inside: f64, outside: f64| -> f64 {
                        if dist(outside) <= r {
                            return outside;
                        }
                        let (mut i, mut o) = (inside, outside);
                        for _ in 0..60 {
                            let m = (i + o) / 2.0;
                            if dist(m) <= r { i = m } else { o = m }
                        }
                        i
                    };
                    let part = (edge(tm, 1.0) - edge(tm, 0.0)) * l;
                    best = best.max(part / (2.0 * r));
                }
                if best > cap as f64 {
                    return Err(format!("facet {fi} is thin: its input edges {}-{} and {}-{} are {:.3e} apart, \
                                        so refinement would need about {:.1e} points there, more than the cap of {} \
                                        (max_points); merge or widen that part of the input",
                                       s.0, s.1, o.0, o.1, dmin, best, cap));
                }
            }
        }
    }
    Ok(())
}

/// Thin gaps between facets, before refinement: two parts of the input a distance d apart
/// with no facet joining them, where no small-angle rule applies. Two cases:
/// - two unlocked facets whose planes are parallel in doubles (the test of the facet-facet
///   small-angle rule, which then exempts nothing) and that share no input point: over the
///   area A where they overlap seen along the normal, a vertex of one lies in the
///   equatorial ball of the subfacet across, so both are split until their subfacets have
///   a circumradius of about d: with two equilateral triangles of circumradius r = d sqrt 2
///   per point, 2 A / (5.196 d^2) points;
/// - an input segment that does not touch a facet F (neither end on F) and whose facets all
///   meet F's plane at 60 degrees or more (else the facet-facet rule exempts it): over the
///   length L_r of the segment within r of F, subsegments of length 2r, a strip of
///   equilateral subfacets of width 2r on F, and a mesh graded away from the segment with
///   slope 1 (an assumption) need about (2 pi + 0.5 + 0.770) L_r / r points; the largest over
///   r = d sqrt(2)^k, k = 1..8.
/// Parts whose estimate is below max(cap / 100, 1000) are left out, so the many small terms
/// of an ordinary surface do not add up; when the sum of the others exceeds the point cap,
/// refinement ends at once with the error the cap would give, naming the largest part.
/// Like thin_facets it is an estimate, not a bound: measured, refinement needed 1.4 to 4.3
/// times as many points (lab study meshloom-thin-gap, 2026-11-29).
fn thin_gaps(g: &mut MixedPoints, xyz: &[P3], facets: &[Vec<Vec<u32>>], subfacets: &[Vec<[u32; 3]>],
             frame: &[([u32; 3], usize)], fverts: &[Vec<u32>], fedges: &[Vec<(u32, u32)>], locked_facet: &[bool],
             cap: usize) -> Result<(), String> {
    const C_P: f64 = 2.0 * 1.299 * 2.0;
    const C_E: f64 = 2.0 * std::f64::consts::PI + 0.5 + 2.0 / 2.598;
    let thr = (cap as f64 / 100.0).max(1000.0);
    let nf = facets.len();
    let unit = |v: P3| -> Option<P3> {
        let l = dot(&v, &v).sqrt();
        (l > 0.0 && l.is_finite()).then(|| v.map(|x| x / l))
    };
    // per unlocked facet: unit normal (Newell, outer loop), area, bounding box of its subfacets
    let mut normal: Vec<Option<P3>> = vec![None; nf];
    let mut area = vec![0.0f64; nf];
    let mut bb: Vec<(P3, P3)> = vec![([0.0; 3], [0.0; 3]); nf];
    for fi in 0..nf {
        if locked_facet[fi] || subfacets[fi].is_empty() {
            continue;
        }
        let lp = &facets[fi][0];
        let mut n = [0.0f64; 3];
        for i in 0..lp.len() {
            let (a, b) = (xyz[lp[i] as usize], xyz[lp[(i + 1) % lp.len()] as usize]);
            let c = cross(&a, &b);
            for k in 0..3 {
                n[k] += c[k];
            }
        }
        normal[fi] = unit(n);
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for t in &subfacets[fi] {
            let q = t.map(|v| xyz[v as usize]);
            let c = cross(&sub3(&q[1], &q[0]), &sub3(&q[2], &q[0]));
            area[fi] += dot(&c, &c).sqrt() / 2.0;
            for p in q {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        bb[fi] = (lo, hi);
    }
    let live: Vec<usize> = (0..nf).filter(|&f| normal[f].is_some()).collect();
    let share = |a: usize, b: usize| -> bool {
        let (x, y) = (&fverts[a], &fverts[b]);
        let (mut i, mut j) = (0, 0);
        while i < x.len() && j < y.len() {
            match x[i].cmp(&y[j]) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => return true,
            }
        }
        false
    };
    let apart = |a: &(P3, P3), b: &(P3, P3), r: f64| (0..3).any(|k| b.0[k] > a.1[k] + r || a.0[k] > b.1[k] + r);
    // (estimate, description) of each part above thr
    let mut parts: Vec<(f64, String)> = Vec::new();

    // parallel facets
    let reach_p: Vec<f64> = area.iter().map(|a| (2.0 * a / (C_P * thr)).sqrt()).collect();
    let mut order = live.clone();
    order.sort_by(|&i, &j| bb[i].0[0].total_cmp(&bb[j].0[0]));
    for (oi, &i) in order.iter().enumerate() {
        let ni = normal[i].unwrap();
        for &j in &order[oi + 1..] {
            if bb[j].0[0] > bb[i].1[0] + reach_p[i] {
                break;
            }
            let reach = reach_p[i].min(reach_p[j]);
            if apart(&bb[i], &bb[j], reach) || share(i, j) {
                continue;
            }
            let nj = normal[j].unwrap();
            let c = cross(&ni, &nj);
            if dot(&c, &c) > 1e-12 {
                continue;
            }
            let d = dot(&ni, &sub3(&xyz[facets[j][0][0] as usize], &xyz[facets[i][0][0] as usize])).abs();
            if !(d < reach) {
                continue;
            }
            // one plane exactly (a facet inside a coplanar facet): no gap, whatever doubles say
            let [p, q, r] = frame[i].0;
            if d == 0.0 || g.orient3d([p, q, r, facets[j][0][0]]) == 0 {
                continue;
            }
            // overlap seen along the normal: the subfacets of both in facet i's plane basis
            let u = unit(cross(&ni, &if ni[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] })).unwrap();
            let v = cross(&ni, &u);
            let to2 = |t: &[u32; 3]| -> Vec<[f64; 2]> {
                let mut q: Vec<[f64; 2]> = t.iter().map(|&x| { let p = xyz[x as usize]; [dot(&p, &u), dot(&p, &v)] }).collect();
                if area2(&q) < 0.0 {
                    q.reverse();
                }
                q
            };
            let (ti, tj): (Vec<Vec<[f64; 2]>>, Vec<Vec<[f64; 2]>>) = (subfacets[i].iter().map(to2).collect(), subfacets[j].iter().map(to2).collect());
            let bx = |q: &Vec<[f64; 2]>| q.iter().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
                |(lo, hi), p| ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]));
            let bj: Vec<_> = tj.iter().map(bx).collect();
            let mut a = 0.0;
            for p in &ti {
                let b = bx(p);
                for (q, c) in tj.iter().zip(&bj) {
                    if c.0[0] > b.1[0] || b.0[0] > c.1[0] || c.0[1] > b.1[1] || b.0[1] > c.1[1] {
                        continue;
                    }
                    a += area2(&clip2(p, q)).abs();
                }
            }
            let n = 2.0 * a / (C_P * d * d);
            if n >= thr {
                parts.push((n, format!("facets {i} and {j} are parallel and {d:.3e} apart over an area of {a:.3e}, \
                                       with no facet joining them")));
            }
        }
    }

    // segments near facets they do not touch
    let mut on: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (fi, es) in fedges.iter().enumerate() {
        for &e in es {
            on.entry(e).or_default().push(fi as u32);
        }
    }
    let mut segs: Vec<((u32, u32), Vec<u32>)> = on.into_iter().filter(|(_, fs)| fs.iter().any(|&f| !locked_facet[f as usize])).collect();
    segs.sort_unstable();
    // subfacets of the live facets, by the low x of their boxes
    let mut tris: Vec<(usize, [u32; 3], (P3, P3))> = Vec::new();
    for &f in &live {
        for t in &subfacets[f] {
            let q = t.map(|v| xyz[v as usize]);
            tris.push((f, *t, (std::array::from_fn(|k| q[0][k].min(q[1][k]).min(q[2][k])),
                               std::array::from_fn(|k| q[0][k].max(q[1][k]).max(q[2][k])))));
        }
    }
    tris.sort_by(|a, b| a.2 .0[0].total_cmp(&b.2 .0[0]));
    let maxw = tris.iter().map(|t| t.2 .1[0] - t.2 .0[0]).fold(0.0f64, f64::max);
    for ((a, b), inc) in &segs {
        let (pa, pb) = (xyz[*a as usize], xyz[*b as usize]);
        let len = dot(&sub3(&pb, &pa), &sub3(&pb, &pa)).sqrt();
        if !(len > 0.0) {
            continue;
        }
        let reach = C_E * len / (std::f64::consts::SQRT_2 * thr);
        let sb: (P3, P3) = (std::array::from_fn(|k| pa[k].min(pb[k])), std::array::from_fn(|k| pa[k].max(pb[k])));
        let at = |t: f64| -> P3 { std::array::from_fn(|k| pa[k] + t * (pb[k] - pa[k])) };
        let start = tris.partition_point(|t| t.2 .0[0] < sb.0[0] - reach - maxw);
        // per near subfacet: its parameter of least distance and that distance
        let mut near: Vec<([P3; 3], f64, f64, usize)> = Vec::new();
        for (f, t, tb) in &tris[start..] {
            if tb.0[0] > sb.1[0] + reach {
                break;
            }
            if apart(&sb, tb, reach) || inc.contains(&(*f as u32)) || fverts[*f].binary_search(a).is_ok() || fverts[*f].binary_search(b).is_ok() {
                continue;
            }
            let q = t.map(|v| xyz[v as usize]);
            let dist = |s: f64| tri_dist(&at(s), &q);
            // ternary search on the convex distance; the distance changes by at most len per unit
            // of s, so a subfacet whose distance stays above reach over [lo, hi] is dropped early,
            // and the search ends once [lo, hi] is below a millionth of the distance
            let (mut lo, mut hi) = (0.0f64, 1.0f64);
            let mut far = false;
            for _ in 0..100 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                let (d1, d2) = (dist(m1), dist(m2));
                let low = d1.min(d2);
                if low - len * (hi - lo) >= reach {
                    far = true;
                    break;
                }
                if len * (hi - lo) <= 1e-6 * low {
                    break;
                }
                if d1 <= d2 { hi = m2 } else { lo = m1 }
            }
            if far {
                continue;
            }
            let tm = (lo + hi) / 2.0;
            let dm = dist(tm);
            if !(dm < reach) {
                continue;
            }
            // a segment exactly in F's plane (on F, as an edge of a facet inside a coplanar facet):
            // no gap across, whatever doubles say
            let [p, q2, r] = frame[*f].0;
            if dm == 0.0 || (g.orient3d([p, q2, r, *a]) == 0 && g.orient3d([p, q2, r, *b]) == 0) {
                continue;
            }
            // the facet-facet small-angle rule exempts the encroachments when a facet on the
            // segment meets F's plane below 60 degrees (as angle_below_60 measures it)
            let nf_ = normal[*f].unwrap();
            let pw = at(tm);
            let cf = closest_on_tri(&pw, &q);
            let exempt = inc.iter().any(|&g| {
                let Some(ng) = normal[g as usize] else { return false };
                let gp = xyz[facets[g as usize][0][0] as usize];
                let dir = cross(&nf_, &ng);
                let dd = dot(&dir, &dir);
                if !(dd > 1e-12) {
                    return false;
                }
                let (d1, d2) = (dot(&nf_, &q[0]), dot(&ng, &gp));
                let (x, y) = (cross(&ng, &dir), cross(&dir, &nf_));
                let pl: P3 = std::array::from_fn(|k| (d1 * x[k] + d2 * y[k]) / dd);
                let perp = |w: P3| -> P3 { let s = dot(&w, &dir) / dd; std::array::from_fn(|k| w[k] - s * dir[k]) };
                let (uf, ug) = (perp(sub3(&cf, &pl)), perp(sub3(&pw, &pl)));
                let (lf, lg) = (dot(&uf, &uf).sqrt(), dot(&ug, &ug).sqrt());
                lf > 0.0 && lg > 0.0 && dot(&uf, &ug) > 0.5 * lf * lg
            });
            if !exempt {
                near.push((q, tm, dm, *f));
            }
        }
        let Some(&(_, _, d, fd)) = near.iter().min_by(|x, y| x.2.total_cmp(&y.2)) else { continue };
        let mut best = 0.0f64;
        for k in 1..=8 {
            let r = d * std::f64::consts::SQRT_2.powi(k);
            let mut iv: Vec<(f64, f64)> = Vec::new();
            for (q, tm, dm, _) in &near {
                if *dm > r {
                    continue;
                }
                let dist = |s: f64| tri_dist(&at(s), q);
                let end = |inside: f64, outside: f64| -> f64 {
                    if dist(outside) <= r {
                        return outside;
                    }
                    let (mut i, mut o) = (inside, outside);
                    for _ in 0..60 {
                        let m = (i + o) / 2.0;
                        if dist(m) <= r { i = m } else { o = m }
                    }
                    i
                };
                iv.push((end(*tm, 0.0), end(*tm, 1.0)));
            }
            iv.sort_by(|x, y| x.0.total_cmp(&y.0));
            let (mut total, mut cur): (f64, Option<(f64, f64)>) = (0.0, None);
            for (lo, hi) in iv {
                match cur {
                    Some((c0, c1)) if lo <= c1 => cur = Some((c0, c1.max(hi))),
                    _ => {
                        if let Some((c0, c1)) = cur {
                            total += c1 - c0;
                        }
                        cur = Some((lo, hi));
                    }
                }
            }
            if let Some((c0, c1)) = cur {
                total += c1 - c0;
            }
            best = best.max(C_E * total * len / r);
        }
        if best >= thr {
            parts.push((best, format!("input edge {a}-{b} runs {d:.3e} from facet {fd}, which it does not touch, \
                                       with no facet joining them")));
        }
    }
    let sum: f64 = parts.iter().map(|p| p.0).sum();
    if sum > cap as f64 {
        let (_, what) = parts.iter().max_by(|x, y| x.0.total_cmp(&y.0)).unwrap();
        return Err(format!("thin gap: {what}, so refinement would need about {sum:.1e} points there, more than \
                            the cap of {cap} (max_points); merge or widen that part of the input"));
    }
    Ok(())
}

/// Twice the signed area of a 2D polygon.
fn area2(q: &[[f64; 2]]) -> f64 {
    let n = q.len();
    (0..n).map(|i| q[i][0] * q[(i + 1) % n][1] - q[(i + 1) % n][0] * q[i][1]).sum::<f64>() / 2.0
}

/// A convex polygon clipped by a convex polygon (both counter-clockwise), Sutherland-Hodgman.
fn clip2(subject: &[[f64; 2]], clipper: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = subject.to_vec();
    for i in 0..clipper.len() {
        if out.is_empty() {
            break;
        }
        let (a, b) = (clipper[i], clipper[(i + 1) % clipper.len()]);
        let side = |p: &[f64; 2]| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
        let inp = std::mem::take(&mut out);
        for j in 0..inp.len() {
            let (p, q) = (inp[j], inp[(j + 1) % inp.len()]);
            let (sp, sq) = (side(&p), side(&q));
            if sp >= 0.0 {
                out.push(p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                let t = sp / (sp - sq);
                out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
    }
    out
}

/// The point of triangle q closest to x (Ericson, Real-Time Collision Detection, 5.1.5).
fn closest_on_tri(x: &P3, q: &[P3; 3]) -> P3 {
    let (a, b, c) = (q[0], q[1], q[2]);
    let (ab, ac, ap) = (sub3(&b, &a), sub3(&c, &a), sub3(x, &a));
    let (d1, d2) = (dot(&ab, &ap), dot(&ac, &ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub3(x, &b);
    let (d3, d4) = (dot(&ab, &bp), dot(&ac, &bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return std::array::from_fn(|k| a[k] + v * ab[k]);
    }
    let cp = sub3(x, &c);
    let (d5, d6) = (dot(&ab, &cp), dot(&ac, &cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return std::array::from_fn(|k| a[k] + w * ac[k]);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return std::array::from_fn(|k| b[k] + w * (c[k] - b[k]));
    }
    let den = 1.0 / (va + vb + vc);
    let (v, w) = (vb * den, vc * den);
    std::array::from_fn(|k| a[k] + ab[k] * v + ac[k] * w)
}

/// Distance from x to triangle q.
fn tri_dist(x: &P3, q: &[P3; 3]) -> f64 {
    let e = sub3(x, &closest_on_tri(x, q));
    dot(&e, &e).sqrt()
}

fn ekey(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// State::off_locked: no candidate lies closer to a vertex than this times the shortest edge
/// of the subfacet, whose edges never shrink (so points cannot gather beside it without end)
const OFF_FLOOR: f64 = 0.25;
/// State::floor relative to the input's bounding-box diagonal
const FLOOR_REL: f64 = 1e-9;
/// State::off_locked: a candidate whose cavity grows past this many tetrahedra is dropped (the
/// search stops there); the cavities that remove the slivers along a narrow neck reach a few hundred
const OFF_CAVITY_MAX: usize = 1000;
/// State::off_locked: at most this many such points per boundary point (input, segment and
/// facet points) of the mesh. Over the 211 part-corpus and cone settings the most any uses is
/// 0.139 (cone hourglass 5-2-4 at h 2, 142 points); at 0.5 a prism set (G1-P seed 33) used
/// 0.47 and took 13 s, at 0.2 it takes 5.4 s with 361 such points
const OFF_BUDGET: f64 = 0.2;
/// State::off_locked: a subfacet whose shortest edge is below this times the tetrahedron's size is
/// left (the smallest such ratio met over the part corpus is 0.07)
const OFF_FEATURE: f64 = 0.05;
/// Radius of a sharp apex's protecting ball over the distance to the nearest other input
/// point (State::balls). Measured: 0.5 and 0.25 both end the two cascades of State::protected
/// above the size floor; at 0.5 the balls of a terrain with 216 sharp apexes (the defect
/// tests' on_edge case) took in its two caps and left 537 slivers (before: 433), at 0.25 it
/// keeps both caps and leaves 416.
const BALL_REL: f64 = 0.25;

fn sub3(a: &P3, b: &P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: &P3, b: &P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: &P3, b: &P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// Circumcentre of a tetrahedron (doubles; for choosing points and ordering only).
fn circumcentre(p: [P3; 4]) -> Option<P3> {
    let (a, b, c) = (sub3(&p[1], &p[0]), sub3(&p[2], &p[0]), sub3(&p[3], &p[0]));
    let d = 2.0 * dot(&a, &cross(&b, &c));
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let (aa, bb, cc) = (dot(&a, &a), dot(&b, &b), dot(&c, &c));
    let (bc, ca, ab) = (cross(&b, &c), cross(&c, &a), cross(&a, &b));
    let o: P3 = std::array::from_fn(|k| p[0][k] + (aa * bc[k] + bb * ca[k] + cc * ab[k]) / d);
    o.iter().all(|x| x.is_finite()).then_some(o)
}

/// The vertex pairs (i, j) of the six edges of a tetrahedron with the other two (k, l).
const DIHEDRAL_PAIRS: [(usize, usize, usize, usize); 6] = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)];

/// The smallest of the angles (degrees, at most 180) whose cosines have maximum `c`
/// (NEG_INFINITY: none, 180). One arc cosine for six: acos is decreasing and
/// to_degrees increasing, so this is min over the six of acos(c_i) in degrees, as
/// computed one by one before 2026-11-27, with a monotone libm acos (glibc's is
/// correctly rounded).
fn smallest_angle(c: f64) -> f64 {
    if c == f64::NEG_INFINITY { 180.0 } else { 180.0f64.min(c.acos().to_degrees()) }
}

/// q = 3 r_in / R of a tetrahedron with no degenerate face pair (shape's q, doubles).
fn shape_q(x: &[P3; 4]) -> f64 {
    let (a, b, c) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]), sub3(&x[3], &x[0]));
    let v6 = dot(&a, &cross(&b, &c)).abs();
    let area = |p: P3, q: P3, r: P3| { let n = cross(&sub3(&q, &p), &sub3(&r, &p)); dot(&n, &n).sqrt() / 2.0 };
    let s = area(x[1], x[2], x[3]) + area(x[0], x[2], x[3]) + area(x[0], x[1], x[3]) + area(x[0], x[1], x[2]);
    let num: P3 = std::array::from_fn(|k| dot(&a, &a) * cross(&b, &c)[k] + dot(&b, &b) * cross(&c, &a)[k]
                                           + dot(&c, &c) * cross(&a, &b)[k]);
    let r = dot(&num, &num).sqrt() / (2.0 * v6);
    if r > 0.0 { 3.0 * (v6 / 2.0 / s) / r } else { 0.0 }
}

/// Values computed from a live tetrahedron's vertex coordinates, kept by tetrahedron id.
/// A tetrahedron's vertices never change (a change makes a new id), so an entry stays
/// right until one of its vertices moves, and every move clears the entries of the moved
/// vertex's star first. The value returned is the one the function computes.
#[derive(Default)]
struct TetMemo {
    q: Vec<f64>,
    dihedral_sorted: Vec<f64>,
    dihedral: Vec<f64>,
}

impl TetMemo {
    fn get(v: &[f64], t: u32) -> Option<f64> {
        v.get(t as usize).copied().filter(|x| !x.is_nan())
    }

    fn put(v: &mut Vec<f64>, t: u32, x: f64) -> f64 {
        let i = t as usize;
        if i >= v.len() {
            v.resize(i + 1, f64::NAN);
        }
        v[i] = x;
        x
    }

    fn clear(&mut self, ts: &[u32]) {
        for v in [&mut self.q, &mut self.dihedral_sorted, &mut self.dihedral] {
            for &t in ts {
                if let Some(x) = v.get_mut(t as usize) {
                    *x = f64::NAN;
                }
            }
        }
    }
}

/// The edges of the tetrahedra that `keep` accepts, sorted and without repeats, built
/// vertex by vertex from the stars (each vertex's higher neighbours sorted), so that no
/// list of all edges is sorted: the same list as sorting and deduplicating them all.
fn edges_of(cx: &Complex, mut keep: impl FnMut(u32) -> bool) -> Vec<(u32, u32)> {
    let n = cx.star.len();
    let mut ok = vec![0u8; cx.tets.len()]; // 0 unknown, 1 kept, 2 not
    let mut out = Vec::new();
    let mut nb: Vec<u32> = Vec::new();
    for a in 0..n as u32 {
        nb.clear();
        for &t in &cx.star[a as usize] {
            let s = &mut ok[t as usize];
            if *s == 0 {
                *s = if keep(t) { 1 } else { 2 };
            }
            if *s == 1 {
                nb.extend(cx.tets[t as usize].iter().copied().filter(|&b| b > a));
            }
        }
        nb.sort_unstable();
        nb.dedup();
        out.extend(nb.iter().map(|&b| (a, b)));
    }
    out
}

impl State<'_> {
    fn pt(&self, v: u32) -> Pt {
        self.g.view().from_id(v)
    }

    fn orient(&mut self, v: [u32; 4]) -> i8 {
        self.g.orient3d(v)
    }

    fn proj(&mut self, axis: usize, a: u32, b: u32, c: u32) -> i8 {
        let m = self.g.view();
        m.orient2d_proj(axis, [a, b, c].map(|i| m.from_id(i)), &mut self.n)
    }

    /// True when point p lies in the closed triangle f of facet `fi` (p in its plane).
    fn in_closed_face(&mut self, f: [u32; 3], fi: u32, p: u32) -> bool {
        if self.orient([f[0], f[1], f[2], p]) != 0 {
            return false;
        }
        let axis = self.frame[fi as usize].1;
        let s0 = self.proj(axis, f[0], f[1], f[2]);
        (0..3).all(|k| self.proj(axis, f[k], f[(k + 1) % 3], p) * s0 >= 0)
    }

    /// The size at x of a simplex whose regions' size is `hs`: `hs`, or with a graded size
    /// field the smaller of `hs` and the field at x (`hs` <= 0: no size, or a hole).
    fn size_at(&self, hs: f64, x: &P3) -> f64 {
        match self.size {
            Some(f) if hs > 0.0 => hs.min(f.at(x)),
            _ => hs,
        }
    }

    /// Whether x lies inside a protecting ball (State::balls). Near the apex z of an input
    /// angle below DIHEDRAL_MIN the domain is a wedge whose width shrinks with the distance
    /// to z: tetrahedra there meet the ratio bound only by grading towards z without end, and
    /// a sliver at z (its small dihedral angle the input's) comes back at half the size each
    /// time it is split. A tetrahedron whose circumcentre lies inside is split for its size
    /// only, not for its ratio nor as a sliver (Cheng, Dey, Ramos and Ray 2007 protect sharp
    /// features with balls the same way). Both cascades ran down to the size floor before: a
    /// footprint layer beside a prism (two segments at 6.58 degrees: one sliver halved 21
    /// times) and a terrain wall at 0.574 degrees.
    fn protected(&self, x: &P3) -> bool {
        if self.balls.is_empty() {
            return false;
        }
        let lo = self.balls.partition_point(|b| b.0[0] < x[0] - self.ball_max);
        self.balls[lo..].iter().take_while(|b| b.0[0] <= x[0] + self.ball_max).any(|(z, r)| {
            let d = sub3(x, z);
            dot(&d, &d) < r * r
        })
    }

    fn quality(&self, id: u32) -> Option<f64> {
        let hs = self.hsz[id as usize];
        if hs < 0.0 {
            return None; // a hole
        }
        let t = &self.cx.tets[id as usize];
        let p = t.map(|v| self.xyz[v as usize]);
        let c = circumcentre(p)?;
        let r = dot(&sub3(&c, &p[0]), &sub3(&c, &p[0])).sqrt();
        let hs = self.size_at(hs, &c);
        let mut lmin = f64::INFINITY;
        let mut short = (0, 1);
        for i in 0..4 {
            for j in i + 1..4 {
                let l = dot(&sub3(&p[i], &p[j]), &sub3(&p[i], &p[j])).sqrt();
                if l < lmin {
                    lmin = l;
                    short = (i, j);
                }
            }
        }
        let mut bad: f64 = 0.0;
        if self.opt.ratio > 0.0 && !self.protected(&c) {
            // small-angle rule (Shewchuk 1998 section 9): a tetrahedron that is bad only by its
            // radius-edge ratio is exempt when its circumcentre's insertion radius (its
            // circumradius) would be smaller than its parent's, the newer end of its shortest edge
            let parent = t[short.0].max(t[short.1]) as usize;
            if r >= self.rins[parent] && !self.seditious(t[short.0], t[short.1]) && !self.spans_angle_below(t[short.0], t[short.1], ratio_cos(self.opt.ratio)) {
                bad = bad.max(r / lmin / self.opt.ratio);
            }
        }
        if hs > 0.0 {
            bad = bad.max(r / (self.opt.alpha * hs));
        }
        (bad > 1.0).then_some(bad)
    }

    /// Whether edge u-v is seditious (Shewchuk 2002, 2D): u and v are segment points on two
    /// segments that share an input endpoint z and meet there at less than 60 degrees, at the
    /// same distance from z (the concentric shells of `split_segment`). A tetrahedron whose
    /// shortest edge is seditious is skinny because of the input angle; splitting it would
    /// cascade towards z.
    fn seditious(&self, u: u32, v: u32) -> bool {
        let n = self.g.input.len();
        if (u as usize) < n || (v as usize) < n {
            return false;
        }
        let (su, sv) = (&self.g.s[u as usize - n], &self.g.s[v as usize - n]);
        if su.c != NONE || sv.c != NONE || su.a == NONE || sv.a == NONE {
            return false;
        }
        let (cu, cv) = ([su.a, su.b], [sv.a, sv.b]);
        let Some(&z) = cu.iter().find(|x| cv.contains(x)) else { return false };
        if cu.contains(&cv[0]) && cu.contains(&cv[1]) {
            return false; // the same segment
        }
        let other = |c: [u32; 2]| if c[0] == z { c[1] } else { c[0] };
        let pz = self.xyz[z as usize];
        let (du, dv) = (sub3(&self.xyz[u as usize], &pz), sub3(&self.xyz[v as usize], &pz));
        let (lu, lv) = (dot(&du, &du).sqrt(), dot(&dv, &dv).sqrt());
        if (lu - lv).abs() > 1e-6 * lu.max(lv) {
            return false;
        }
        let (eu, ev) = (sub3(&self.xyz[other(cu) as usize], &pz), sub3(&self.xyz[other(cv) as usize], &pz));
        dot(&eu, &ev) > 0.5 * dot(&eu, &eu).sqrt() * dot(&ev, &ev).sqrt()
    }

    fn queue_tet(&mut self, t: u32) {
        if !self.inside[t as usize] {
            return;
        }
        let v = self.cx.tets[t as usize];
        if let Some(bad) = self.quality(t) {
            let mut s = v;
            s.sort_unstable();
            self.tetq.push((bad.to_bits(), std::cmp::Reverse(s), t));
        } else if self.hsz[t as usize] > 0.0 {
            let d = self.min_dihedral(t);
            if d < DIHEDRAL_MIN {
                let mut s = v;
                s.sort_unstable();
                self.dihq.push((std::cmp::Reverse(d.to_bits()), std::cmp::Reverse(s), t));
            }
        }
    }

    /// M6 step 2: move volume vertices of the slivers left (deterministic directions:
    /// away from the opposite face, then towards the centroid of the vertex's star), keeping
    /// the connectivity; a move is kept only if every tetrahedron around the vertex stays
    /// positive (exact orient3d) and the smallest dihedral angle around it grows. Volume
    /// points are triples of doubles, so the moved point is exact. The mesh is no longer
    /// Delaunay there; it stays constrained (no constraint vertex moves).
    fn perturb_slivers(&mut self) {
        for _round in 0..4 {
            let mut sl: Vec<([u32; 4], u32)> = (0..self.cx.tets.len() as u32)
                .filter(|&t| self.cx.alive[t as usize] && self.inside[t as usize] && self.hsz[t as usize] > 0.0
                    && self.min_dihedral(t) < DIHEDRAL_MIN)
                .map(|t| {
                    let mut k = self.cx.tets[t as usize];
                    k.sort_unstable();
                    (k, t)
                }).collect();
            sl.sort_unstable();
            let mut moved = 0;
            for (_, t) in sl {
                if !self.cx.alive[t as usize] || self.min_dihedral(t) >= DIHEDRAL_MIN {
                    continue;
                }
                let tv = self.cx.tets[t as usize];
                for (i, &v) in tv.iter().enumerate() {
                    if !self.movable(v) {
                        continue;
                    }
                    let star: Vec<u32> = self.cx.star[v as usize].iter().copied()
                        .filter(|&u| self.cx.alive[u as usize]).collect();
                    let base = star.iter().map(|&u| self.min_dihedral(u)).fold(180.0, f64::min);
                    let rcap = self.rho_cap(&star);
                    let p0 = self.xyz[v as usize];
                    // away from the opposite face of t (raises its volume)
                    let o: Vec<P3> = (0..4).filter(|&j| j != i).map(|j| self.xyz[tv[j] as usize]).collect();
                    let nrm = cross(&sub3(&o[1], &o[0]), &sub3(&o[2], &o[0]));
                    let nn = dot(&nrm, &nrm).sqrt();
                    let side = dot(&nrm, &sub3(&p0, &o[0]));
                    let lmin = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b)))
                        .map(|(a, b)| dot(&sub3(&self.xyz[tv[a] as usize], &self.xyz[tv[b] as usize]),
                                          &sub3(&self.xyz[tv[a] as usize], &self.xyz[tv[b] as usize])).sqrt())
                        .fold(f64::INFINITY, f64::min);
                    let mut cands: Vec<P3> = Vec::new();
                    if nn > 0.0 {
                        let u = nrm.map(|x| x / nn * side.signum());
                        for f in [0.5, 0.25, 0.1] {
                            cands.push(std::array::from_fn(|k| p0[k] + f * lmin * u[k]));
                        }
                    }
                    let mut cen = [0.0; 3];
                    let mut cnt = 0.0;
                    for &u in &star {
                        for &w in &self.cx.tets[u as usize] {
                            if w != v {
                                let q = self.xyz[w as usize];
                                for k in 0..3 {
                                    cen[k] += q[k];
                                }
                                cnt += 1.0;
                            }
                        }
                    }
                    if cnt > 0.0 {
                        for f in [1.0, 0.5, 0.25] {
                            cands.push(std::array::from_fn(|k| p0[k] + f * (cen[k] / cnt - p0[k])));
                        }
                    }
                    let mut done = false;
                    for c in cands {
                        if !c.iter().all(|x| x.is_finite()) {
                            continue;
                        }
                        self.set_volume_point(v, c);
                        let ok = star.iter().all(|&u| {
                            let w = self.cx.tets[u as usize];
                            self.orient(w) > 0
                        });
                        if ok && star.iter().all(|&u| self.min_dihedral(u) > base + 1e-9)
                            && star.iter().all(|&u| self.tet_rho(u) <= rcap) {
                            done = true;
                            break;
                        }
                        self.set_volume_point(v, p0);
                    }
                    if done {
                        moved += 1;
                        if self.min_dihedral(t) >= DIHEDRAL_MIN {
                            break;
                        }
                    }
                }
            }
            if moved == 0 {
                break;
            }
            self.stats.sliver_moves += moved;
        }
    }

    /// Quality q = 3 r_in / R of tetrahedron t (1 for the regular tetrahedron; doubles).
    fn tet_q(&self, t: u32) -> f64 {
        Self::q_at(&self.cx.tets[t as usize].map(|v| self.xyz[v as usize]))
    }

    fn q_at(x: &[P3; 4]) -> f64 {
        let (a, b, c) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]), sub3(&x[3], &x[0]));
        let v6 = dot(&a, &cross(&b, &c));
        if !(v6 > 0.0) {
            return 0.0;
        }
        let area = |p: P3, q: P3, r: P3| { let n = cross(&sub3(&q, &p), &sub3(&r, &p)); dot(&n, &n).sqrt() / 2.0 };
        let s = area(x[1], x[2], x[3]) + area(x[0], x[2], x[3]) + area(x[0], x[1], x[3]) + area(x[0], x[1], x[2]);
        let rin = 3.0 * (v6 / 6.0) / s;
        let num: P3 = std::array::from_fn(|k| dot(&a, &a) * cross(&b, &c)[k] + dot(&b, &b) * cross(&c, &a)[k]
                                               + dot(&c, &c) * cross(&a, &b)[k]);
        let r = dot(&num, &num).sqrt() / (2.0 * v6);
        3.0 * rin / r
    }

    /// M6 step 3 (first part): smoothing. Each volume vertex, in index order, moves towards
    /// the centroid of its star's other vertices (by 1, 1/2 or 1/4 of the way) when every
    /// tetrahedron around it stays positive (exact orient3d), the worst quality q around it
    /// grows and the smallest dihedral angle around it does not fall (below 15 degrees);
    /// three passes. Constraint vertices do not move.
    ///
    /// A try reads its star alone, so points that share no tetrahedron do not see each other's
    /// moves. With more than one thread the points are tried in groups: a point's group comes
    /// after those of its neighbours with a lower index, so each try reads the positions it
    /// reads in index order and the moves are the same for any number of threads.
    fn smooth(&mut self) {
        let n = self.g.input.len();
        let total = n + self.g.s.len();
        // no tetrahedron changes here, so what may move and the groups stay
        let points: Vec<u32> = (n as u32..total as u32).filter(|&v| self.movable(v)
            && self.cx.star[v as usize].iter().any(|&u| self.cx.alive[u as usize])).collect();
        let groups: Vec<Vec<u32>> = if self.opt.threads < 2 { Vec::new() } else {
            let mut group = vec![0u32; total];
            let mut out: Vec<Vec<u32>> = Vec::new();
            for &v in &points {
                let after = self.cx.star[v as usize].iter().filter(|&&u| self.cx.alive[u as usize])
                    .flat_map(|&u| self.cx.tets[u as usize]).filter(|&w| w < v).map(|w| group[w as usize]).max().unwrap_or(0);
                group[v as usize] = after + 1;
                if out.len() <= after as usize {
                    out.push(Vec::new());
                }
                out[after as usize].push(v);
            }
            out
        };
        for _pass in 0..5 {
            let mut moved = 0u32;
            if self.opt.threads < 2 {
                for &v in &points {
                    if let Some(p) = self.smoothed(v) {
                        self.set_volume_point(v, p);
                        moved += 1;
                    }
                }
            }
            for group in &groups {
                use rayon::prelude::*;
                let st = &*self;
                let to: Vec<Option<P3>> = group.par_iter().with_min_len(32).map(|&v| st.smoothed(v)).collect();
                for (&v, p) in group.iter().zip(to) {
                    if let Some(p) = p {
                        self.set_volume_point(v, p);
                        moved += 1;
                    }
                }
            }
            self.stats.smooth_moves += moved;
            if moved == 0 {
                break;
            }
        }
    }

    /// Where `smooth` puts volume vertex v, if anywhere.
    fn smoothed(&self, v: u32) -> Option<P3> {
        let mut star: Vec<([u32; 4], usize, [P3; 4])> = Vec::with_capacity(32);
        for &u in self.cx.star[v as usize].iter().filter(|&&u| self.cx.alive[u as usize]) {
            let w = self.cx.tets[u as usize];
            star.push((w, w.iter().position(|&x| x == v)?, w.map(|x| self.xyz[x as usize])));
        }
        // the worst and the sum of the q around v
        let quality = |s: &[([u32; 4], usize, [P3; 4])]| s.iter().map(|t| Self::q_at(&t.2)).fold((1.0f64, 0.0f64), |(w, m), q| (w.min(q), m + q));
        let dihedral = |s: &[([u32; 4], usize, [P3; 4])], least: f64| s.iter().all(|t| Self::dihedral_at(&t.2) >= least);
        let (base, mbase) = quality(&star);
        let p0 = self.xyz[v as usize];
        let mut cen = [0.0; 3];
        let mut cnt = 0.0;
        for t in &star {
            for (i, q) in t.2.iter().enumerate() {
                if i != t.1 {
                    for k in 0..3 {
                        cen[k] += q[k];
                    }
                    cnt += 1.0;
                }
            }
        }
        // what the star has now, asked for only once a place is better by q
        let mut now: Option<(f64, f64)> = None;
        let m = self.g.view();
        let mut n = MixedCounters::default();
        for f in [1.0, 0.5, 0.25] {
            let c: P3 = std::array::from_fn(|k| p0[k] + f * (cen[k] / cnt - p0[k]));
            for t in &mut star {
                t.2[t.1] = c;
            }
            // a better worst tetrahedron, or the same worst and a better star on average
            let (w, mean) = quality(&star);
            if !(w > base + 1e-12 || (w >= base.min(SMOOTH_FLOOR) && mean > mbase + 1e-9)) {
                continue;
            }
            let (dbase, rcap) = *now.get_or_insert_with(|| {
                let ts = || self.cx.star[v as usize].iter().copied().filter(|&u| self.cx.alive[u as usize]);
                let d = ts().map(|u| self.min_dihedral(u)).fold(180.0f64, f64::min).min(DIHEDRAL_MIN);
                let r = if self.opt.ratio > 0.0 { ts().map(|u| self.tet_rho(u)).fold(0.0f64, f64::max).max(self.opt.ratio) } else { f64::INFINITY };
                (d, r)
            });
            if dihedral(&star, dbase) && star.iter().all(|t| Self::rho_at(t.2) <= rcap)
                && star.iter().all(|t| m.orient3d_at(t.0.map(|x| m.from_id(x)), t.1, &c, &mut n) > 0) {
                return Some(c);
            }
        }
        None
    }

    /// Floor repair, after every other pass: each inside tetrahedron whose q is below Q_FLOOR
    /// or whose smallest dihedral angle is below DIHEDRAL_MIN, in index order, has its movable
    /// vertices moved one after the other by a compass (pattern) search that maximizes the
    /// star's score min(worst q / Q_FLOOR, smallest dihedral / DIHEDRAL_MIN): steps along +-x,
    /// +-y, +-z from a fifth of the mean distance to the star's other vertices, halved when no
    /// step improves, down to 1/1000 of it (at most FLOOR_ROUNDS rounds). A position is taken
    /// only when every tetrahedron of the star stays positive (exact orient3d), the score rises,
    /// neither floor that held in the star is broken, and the radius-edge ratio stays within
    /// rho_cap (V7). Only these
    /// tetrahedra are touched: a mesh meeting both floors is returned as it was.
    ///
    /// The search of a vertex depends on its star alone (the positions of the star's vertices;
    /// no tetrahedron changes here), not on the tetrahedron it was started for. One that moved
    /// nothing is therefore not made again until a vertex of the star moves: where a fine
    /// surface faces a coarse interior, thousands of low tetrahedra share one vertex, and each
    /// repeated the same search over the same thousands.
    fn floor_repair(&mut self) {
        let below = |st: &Self, t: u32| st.cx.alive[t as usize] && st.inside[t as usize]
            && (st.tet_q(t) < Q_FLOOR || st.min_dihedral(t) < DIHEDRAL_MIN);
        let bad: Vec<u32> = (0..self.cx.tets.len() as u32).filter(|&t| below(self, t)).collect();
        // vertices whose last search moved nothing, their stars unchanged since
        let mut settled: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for t in bad {
            if !below(self, t) {
                continue;
            }
            let w = self.cx.tets[t as usize];
            for v in w {
                if settled.contains(&v) || !self.movable(v) {
                    continue;
                }
                let mut star: Vec<u32> = self.cx.star[v as usize].iter().copied()
                    .filter(|&u| self.cx.alive[u as usize]).collect();
                if star.is_empty() || star.iter().any(|&u| !self.inside[u as usize]) {
                    continue;
                }
                self.stats.floor_searches += 1;
                let measure = |st: &Self| {
                    let q = star.iter().map(|&u| st.tet_q(u)).fold(1.0f64, f64::min);
                    let d = star.iter().map(|&u| st.min_dihedral(u)).fold(180.0f64, f64::min);
                    (q, d)
                };
                let (q0, d0) = measure(self);
                let (qkeep, dkeep) = (q0.min(Q_FLOOR), d0.min(DIHEDRAL_MIN));
                let score = |q: f64, d: f64| (q / Q_FLOOR).min(d / DIHEDRAL_MIN);
                let rcap = self.rho_cap(&star);
                let p0 = self.xyz[v as usize];
                let mut reach = 0.0;
                let mut cnt = 0.0;
                for &u in &star {
                    for &x in &self.cx.tets[u as usize] {
                        if x != v {
                            reach += dot(&sub3(&self.xyz[x as usize], &p0), &sub3(&self.xyz[x as usize], &p0)).sqrt();
                            cnt += 1.0;
                        }
                    }
                }
                let reach = reach / cnt;
                let (mut best, mut at) = (score(q0, d0), p0);
                let mut step = 0.2 * reach;
                let mut rounds = 0;
                while step >= 1e-3 * reach && rounds < FLOOR_ROUNDS {
                    rounds += 1;
                    let mut improved = false;
                    for k in 0..6 {
                        let mut c = at;
                        c[k % 3] += if k < 3 { step } else { -step };
                        self.set_volume_point(v, c);
                        // the least q and angle over the star only fall as tetrahedra are read, so
                        // the first that is too poor settles it; it is read first the next time
                        let (mut q, mut d) = (1.0f64, 180.0f64);
                        let poor = star.iter().position(|&u| {
                            q = q.min(self.tet_q(u));
                            if q < qkeep || score(q, d) <= best + 1e-12 {
                                return true;
                            }
                            d = d.min(self.min_dihedral(u));
                            d < dkeep || score(q, d) <= best + 1e-12
                        });
                        if let Some(i) = poor {
                            star.swap(0, i);
                        } else if star.iter().all(|&u| self.orient(self.cx.tets[u as usize]) > 0)
                            && star.iter().all(|&u| self.tet_rho(u) <= rcap) {
                            best = score(q, d);
                            at = c;
                            improved = true;
                        }
                        self.set_volume_point(v, at);
                    }
                    if !improved {
                        step *= 0.5;
                    }
                }
                if at != p0 {
                    self.stats.floor_moves += 1;
                    for &u in &star {
                        for x in &self.cx.tets[u as usize] {
                            settled.remove(x);
                        }
                    }
                } else {
                    settled.insert(v);
                }
                if !below(self, t) {
                    break;
                }
            }
        }
    }

    /// Whether vertex v may move: a volume point whose tetrahedra are all inside the domain
    /// and none of whose faces through v is a subfacet (a volume point can lie on a facet's
    /// plane, or be a vertex of a face shared with another shell).
    fn movable(&self, v: u32) -> bool {
        let n = self.g.input.len();
        if (v as usize) < n || self.g.s[v as usize - n].kind() != crate::mixed::Kind::Volume {
            return false;
        }
        self.cx.star[v as usize].iter().filter(|&&u| self.cx.alive[u as usize]).all(|&u| {
            self.inside[u as usize] && {
                let w = self.cx.tets[u as usize];
                (0..4).all(|i| {
                    let k = key(face(&w, i));
                    !k.contains(&v) || !self.sub.contains_key(&k)
                })
            }
        })
    }

    /// Radius-edge ratio of tetrahedron t (doubles).
    fn tet_rho(&self, t: u32) -> f64 {
        Self::rho_at(self.cx.tets[t as usize].map(|v| self.xyz[v as usize]))
    }

    fn rho_at(x: [P3; 4]) -> f64 {
        let Some(c) = circumcentre(x) else { return f64::INFINITY };
        let r = dot(&sub3(&c, &x[0]), &sub3(&c, &x[0])).sqrt();
        let l = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b)))
            .map(|(a, b)| dot(&sub3(&x[a], &x[b]), &sub3(&x[a], &x[b])).sqrt()).fold(f64::INFINITY, f64::min);
        r / l
    }

    /// The largest radius-edge ratio a move may leave around a vertex: the bound of
    /// refinement, or what was there before when that is already above it (exempt
    /// tetrahedra near small angles); improvement never breaks V7.
    fn rho_cap(&self, star: &[u32]) -> f64 {
        let before = star.iter().map(|&u| self.tet_rho(u)).fold(0.0f64, f64::max);
        if self.opt.ratio > 0.0 { before.max(self.opt.ratio) } else { f64::INFINITY }
    }

    /// Whether facet point v may slide in its facet's plane: an F point not on a subsegment
    /// whose subfacets all belong to the same facets (one facet, or the shared facet of
    /// touching shells). Every tetrahedron around it stays, inside the domain or not.
    fn slidable(&self, v: u32) -> bool {
        let n = self.g.input.len();
        if (v as usize) < n || self.g.s[v as usize - n].kind() != crate::mixed::Kind::Facet {
            return false;
        }
        let mut owner: Option<&Vec<u32>> = None;
        for &u in self.cx.star[v as usize].iter().filter(|&&u| self.cx.alive[u as usize]) {
            let w = self.cx.tets[u as usize];
            for i in 0..4 {
                let k = key(face(&w, i));
                if !k.contains(&v) {
                    continue;
                }
                if let Some(l) = self.sub.get(&k) {
                    match owner {
                        None => owner = Some(l),
                        Some(o) if o != l => return false,
                        _ => {}
                    }
                }
            }
            for a in 0..4 {
                if w[a] != v && self.seg.contains_key(&ekey(v, w[a])) {
                    return false;
                }
            }
        }
        owner.is_some()
    }

    /// The place nearest p that keeps facet point v exactly in its plane: a + s (b - a) +
    /// r (c - a) on v's own three input points, least squares in doubles.
    fn facet_point_at(&self, v: u32, p: P3) -> Option<SPoint> {
        let n = self.g.input.len();
        let old = self.g.s[v as usize - n];
        let (pa, pb, pc) = (self.xyz[old.a as usize], self.xyz[old.b as usize], self.xyz[old.c as usize]);
        let (e1, e2, d) = (sub3(&pb, &pa), sub3(&pc, &pa), sub3(&p, &pa));
        let (g11, g12, g22) = (dot(&e1, &e1), dot(&e1, &e2), dot(&e2, &e2));
        let (r1, r2) = (dot(&e1, &d), dot(&e2, &d));
        let det = g11 * g22 - g12 * g12;
        let (s, r) = ((r1 * g22 - r2 * g12) / det, (g11 * r2 - g12 * r1) / det);
        (s.is_finite() && r.is_finite()).then(|| SPoint::fac(old.a, old.b, old.c, s, r))
    }

    /// Smoothing of facet points in their planes, by the rules of `smooth` on the
    /// tetrahedra inside the domain; every tetrahedron around the point keeps its orientation.
    fn slide_facets(&mut self) {
        let n = self.g.input.len();
        // no tetrahedron changes here, so what may slide, its star and its neighbours stay:
        // (point, its tetrahedra, the other vertices of its subfacets), one after the other
        let (mut points, mut held): (Vec<(u32, usize, usize)>, Vec<u32>) = (Vec::new(), Vec::new());
        for v in n as u32..(n + self.g.s.len()) as u32 {
            if !self.slidable(v) {
                continue;
            }
            let all: Vec<u32> = self.cx.star[v as usize].iter().copied().filter(|&u| self.cx.alive[u as usize]).collect();
            if !all.iter().any(|&u| self.inside[u as usize]) {
                continue;
            }
            let mut ring: Vec<u32> = Vec::new();
            for &u in &all {
                let w = self.cx.tets[u as usize];
                for i in 0..4 {
                    let k = key(face(&w, i));
                    if k.contains(&v) && self.sub.contains_key(&k) {
                        ring.extend(k.iter().copied().filter(|&x| x != v));
                    }
                }
            }
            ring.sort_unstable();
            ring.dedup();
            if ring.len() < 3 {
                continue;
            }
            held.extend(&all);
            points.push((v, held.len(), held.len() + ring.len()));
            held.extend(&ring);
        }
        for _pass in 0..5 {
            let (mut moved, mut start) = (0u32, 0);
            for &(v, mid, end) in &points {
                let (all, ring) = (&held[start..mid], &held[mid..end]);
                start = end;
                // the target: the centroid of v's neighbours in the facet, which lies in the
                // facet's plane
                let mut cen = [0.0; 3];
                for &w in ring {
                    for k in 0..3 {
                        cen[k] += self.xyz[w as usize][k] / ring.len() as f64;
                    }
                }
                let p0 = self.xyz[v as usize];
                let mut places = [None; 3];
                for (place, f) in places.iter_mut().zip([1.0, 0.5, 0.25]) {
                    *place = self.facet_point_at(v, std::array::from_fn(|k| p0[k] + f * (cen[k] - p0[k])));
                    if place.is_none() {
                        break;
                    }
                }
                moved += self.slide(v, all, places) as u32;
            }
            self.stats.smooth_moves += moved;
            if moved == 0 {
                break;
            }
        }
    }

    /// Smoothing of segment points along their segments, by the rules of `slide_facets`:
    /// the target is the centroid of the point's neighbours projected on the segment,
    /// strictly between the two vertices next to it on the segment.
    fn slide_segments(&mut self) {
        let n = self.g.input.len();
        // as in slide_facets: (point, the vertices next to it on the segment, its tetrahedra,
        // its neighbours)
        let (mut points, mut held): (Vec<(u32, [u32; 2], usize, usize)>, Vec<u32>) = (Vec::new(), Vec::new());
        for v in n as u32..(n + self.g.s.len()) as u32 {
            if self.g.s[v as usize - n].kind() != crate::mixed::Kind::Segment {
                continue;
            }
            let all: Vec<u32> = self.cx.star[v as usize].iter().copied().filter(|&u| self.cx.alive[u as usize]).collect();
            if !all.iter().any(|&u| self.inside[u as usize]) {
                continue;
            }
            let mut nb: Vec<u32> = all.iter().flat_map(|&u| self.cx.tets[u as usize]).filter(|&x| x != v).collect();
            nb.sort_unstable();
            nb.dedup();
            let ends: Vec<u32> = nb.iter().copied().filter(|&x| self.seg.contains_key(&ekey(v, x))).collect();
            let &[e0, e1] = &ends[..] else { continue };
            held.extend(&all);
            points.push((v, [e0, e1], held.len(), held.len() + nb.len()));
            held.extend(&nb);
        }
        for _pass in 0..5 {
            let (mut moved, mut start) = (0u32, 0);
            for &(v, ends, mid, end) in &points {
                let (all, nb) = (&held[start..mid], &held[mid..end]);
                start = end;
                let old = self.g.s[v as usize - n];
                let (pa, pb) = (self.xyz[old.a as usize], self.xyz[old.b as usize]);
                let d = sub3(&pb, &pa);
                let dd = dot(&d, &d);
                let par = |x: &P3| dot(&sub3(x, &pa), &d) / dd;
                let (t0, t1) = {
                    let (u, w) = (par(&self.xyz[ends[0] as usize]), par(&self.xyz[ends[1] as usize]));
                    (u.min(w), u.max(w))
                };
                let tc = nb.iter().map(|&x| par(&self.xyz[x as usize])).sum::<f64>() / nb.len() as f64;
                let places = [1.0, 0.5, 0.25].map(|f| {
                    let t = old.t + f * (tc - old.t);
                    let lo = t0 + 0.1 * (t1 - t0);
                    let hi = t1 - 0.1 * (t1 - t0);
                    (t > lo && t < hi && t > 0.0 && t < 1.0).then(|| SPoint::seg(old.a, old.b, t))
                });
                moved += self.slide(v, all, places) as u32;
            }
            self.stats.smooth_moves += moved;
            if moved == 0 {
                break;
            }
        }
    }

    /// Moves the facet or segment point v to the first of `places` that the rules of `smooth`
    /// accept; `all` are its tetrahedra. The rules are a conjunction, so the cheap one (the
    /// quality, in doubles) is asked first, and what the others compare with is computed only
    /// once it holds.
    fn slide(&mut self, v: u32, all: &[u32], places: [Option<SPoint>; 3]) -> bool {
        #[cfg(test)]
        let plain = self.plain_slide(v, all, places);
        let moved = self.slide_to(v, all, places);
        #[cfg(test)]
        {
            assert_eq!(moved.then(|| self.xyz[v as usize].map(f64::to_bits)), plain.map(|p| p.map(f64::to_bits)), "point {v}");
            let [n, m] = SLID.get();
            SLID.set([n + 1, m + moved as u32]);
        }
        moved
    }

    fn slide_to(&mut self, v: u32, all: &[u32], places: [Option<SPoint>; 3]) -> bool {
        let n = self.g.input.len();
        let p0 = self.xyz[v as usize];
        // the star inside the domain: where v is in each tetrahedron, and its vertices
        let mut star: Vec<(usize, [P3; 4])> = all.iter().filter(|&&u| self.inside[u as usize]).map(|&u| {
            let w = self.cx.tets[u as usize];
            (w.iter().position(|&x| x == v).unwrap(), w.map(|x| self.xyz[x as usize]))
        }).collect();
        let (base, mbase) = star.iter().map(|t| Self::q_at(&t.1)).fold((1.0f64, 0.0f64), |(w, m), q| (w.min(q), m + q));
        let floor = base.min(SMOOTH_FLOOR);
        let mut now: Option<(f64, f64)> = None;
        for sp in places.into_iter().flatten() {
            let c = self.g.rounded_at(&sp);
            let (mut w, mut mean) = (1.0f64, 0.0f64);
            for t in &mut star {
                t.1[t.0] = c;
                let q = Self::q_at(&t.1);
                w = w.min(q);
                mean += q;
                if w < floor {
                    break; // neither a better worst tetrahedron nor one good enough
                }
            }
            if w >= floor && (w > base + 1e-12 || mean > mbase + 1e-9) {
                let (dbase, rcap) = *now.get_or_insert_with(|| {
                    let at = |t: &(usize, [P3; 4])| { let mut x = t.1; x[t.0] = p0; x };
                    let d = star.iter().map(|t| Self::dihedral_at(&at(t))).fold(180.0f64, f64::min).min(DIHEDRAL_MIN);
                    let r = if self.opt.ratio > 0.0 { star.iter().map(|t| Self::rho_at(at(t))).fold(0.0f64, f64::max).max(self.opt.ratio) } else { f64::INFINITY };
                    (d, r)
                });
                if star.iter().all(|t| Self::dihedral_at(&t.1) >= dbase) && star.iter().all(|t| Self::rho_at(t.1) <= rcap) {
                    let old = self.g.kept_s(v as usize - n);
                    self.g.set_s(v as usize - n, sp);
                    if all.iter().all(|&u| self.orient(self.cx.tets[u as usize]) > 0) {
                        self.memo.clear(&self.cx.star[v as usize]);
                        self.xyz[v as usize] = c;
                        return true;
                    }
                    self.g.put_s(v as usize - n, old);
                }
            }
        }
        false
    }

    fn set_volume_point(&mut self, v: u32, p: P3) {
        self.memo.clear(&self.cx.star[v as usize]);
        let n = self.g.input.len();
        self.g.set_s(v as usize - n, SPoint::vol(p));
        self.xyz[v as usize] = p;
    }

    /// (smallest dihedral angle in degrees, q) of four vertices, positive or not (doubles),
    /// computed on the vertices in sorted order so that it does not depend on their order.
    /// Until 2026-11-27 a memo by sorted vertex set returned the value of the first order
    /// queried; it held about 60% of peak memory on V14's graded 1M cube.
    fn shape(&self, mut v: [u32; 4]) -> (f64, f64) {
        v.sort_unstable();
        self.shape_of(v)
    }

    fn shape_of(&self, v: [u32; 4]) -> (f64, f64) {
        shape_of_xyz(&self.xyz, v)
    }

    /// q_of(tets[t]), shape(tets[t]).0 and min_dihedral(t) of live tetrahedron t, kept in
    /// `memo` (the same values, computed once until a vertex of t moves).
    fn q_of_tet(&mut self, t: u32) -> f64 {
        match TetMemo::get(&self.memo.q, t) {
            Some(x) => x,
            None => { let x = self.q_of(self.cx.tets[t as usize]); TetMemo::put(&mut self.memo.q, t, x) }
        }
    }

    fn dihedral_sorted_tet(&mut self, t: u32) -> f64 {
        match TetMemo::get(&self.memo.dihedral_sorted, t) {
            Some(x) => x,
            None => { let x = self.shape(self.cx.tets[t as usize]).0; TetMemo::put(&mut self.memo.dihedral_sorted, t, x) }
        }
    }

    fn min_dihedral_tet(&mut self, t: u32) -> f64 {
        match TetMemo::get(&self.memo.dihedral, t) {
            Some(x) => x,
            None => { let x = self.min_dihedral(t); TetMemo::put(&mut self.memo.dihedral, t, x) }
        }
    }

    fn q_of(&self, v: [u32; 4]) -> f64 {
        q_sorted(&self.xyz, v)
    }

    /// The (dihedral, q) of each tetrahedron, computed once for worst_of and badness_of.
    fn shapes(&self, ts: &[[u32; 4]]) -> Vec<(f64, f64)> {
        ts.iter().map(|t| self.shape(*t)).collect()
    }

    /// The worst (dihedral, q) of a set of tetrahedra, compared dihedral first (below 15
    /// degrees), then q.
    fn worst_of(s: &[(f64, f64)]) -> (f64, f64) {
        s.iter().fold((180.0, 1.0), |a, b| (a.0.min(b.0), a.1.min(b.1)))
    }

    /// The sum of badness 1/q - 1 over tetrahedra (0 for regular ones): the energy that
    /// flips lower when they keep the worst shape at least min(before, SMOOTH_FLOOR).
    fn badness_of(s: &[(f64, f64)]) -> f64 {
        s.iter().map(|&(_, q)| if q > 0.0 { 1.0 / q - 1.0 } else { f64::INFINITY }).sum()
    }

    /// A replacement is taken when it raises the worst (dihedral, q), or keeps the worst at
    /// least the floors and lowers the total badness. `old` holds the replaced
    /// tetrahedra's shapes; each shape is computed once (shape is a function of the
    /// vertex set, so this decides as computing them again would).
    fn accept(&self, old: &[(f64, f64)], new: &[[u32; 4]]) -> bool {
        accept_shapes(old, &self.shapes(new))
    }

    fn better(new: (f64, f64), old: (f64, f64)) -> bool {
        let (nd, od) = (new.0.min(DIHEDRAL_MIN), old.0.min(DIHEDRAL_MIN));
        nd > od + 1e-9 || (nd >= od && new.1 > old.1 + 1e-9)
    }

    /// Orders four vertices so that orient3d is positive; None if they are coplanar.
    fn positive(&mut self, mut v: [u32; 4]) -> Option<[u32; 4]> {
        match self.orient(v) {
            o if o > 0 => Some(v),
            o if o < 0 => {
                v.swap(0, 1);
                Some(v)
            }
            _ => None,
        }
    }

    fn replace(&mut self, old: &[u32], new: &[[u32; 4]]) {
        let (ins, hs) = (self.inside[old[0] as usize], self.hsz[old[0] as usize]);
        if self.watch.visit != Visit::None {
            self.bring_back(old);
        }
        for &t in old {
            self.cx.remove(t);
        }
        for &v in new {
            let id = self.cx.add(v);
            if id as usize >= self.inside.len() {
                self.inside.resize(id as usize + 1, false);
                self.hsz.resize(id as usize + 1, 0.0);
            }
            self.inside[id as usize] = ins;
            self.hsz[id as usize] = hs;
        }
    }

    /// Before the flip pass under way replaces `old`: brings back what they held (see Watch).
    fn bring_back(&mut self, old: &[u32]) {
        let mut w = std::mem::take(&mut self.watch);
        for &t in old {
            if t >= w.from {
                continue; // made during the pass: nothing it alone holds was listed
            }
            let v = self.cx.tets[t as usize];
            if w.visit == Visit::Faces {
                w.back.extend((0..4).map(|i| key(face(&v, i))).filter(|k| *k > w.at).map(std::cmp::Reverse));
                continue;
            }
            let poor = w.visit == Visit::Edges || self.poor(t);
            for i in 0..4 {
                for j in i + 1..4 {
                    let (a, b) = ekey(v[i], v[j]);
                    if [a, b, 0] > w.at && (poor || self.cx.star[a as usize].iter()
                        .any(|&u| u < w.from && self.cx.tets[u as usize].contains(&b) && self.poor(u))) {
                        w.back.push(std::cmp::Reverse([a, b, 0]));
                    }
                }
            }
        }
        self.watch = w;
    }

    /// Whether tetrahedron t is worth improving by edge removal: q first, the dihedral angle
    /// decides only when q > 0.9.
    fn poor(&self, t: u32) -> bool {
        let (q, d) = self.shape_of_tet(t);
        !(q > 0.9 && d() >= DIHEDRAL_MIN)
    }

    /// M6 step 3 (second part): 2-3 and 3-2 flips inside the domain that raise the worst
    /// (dihedral, q) of the tetrahedra they replace, never across a subfacet or removing a
    /// subsegment; exact orient3d for every new tetrahedron. Faces and edges are visited in
    /// sorted order (deterministic); up to four passes.
    ///
    /// The shape test of every 2-3 flip try of a pass, computed beforehand on all threads
    /// (rayon) for the faces it lists: for face i, the two
    /// tetrahedra's vertex arrays and the test's verdict. try_23 uses a verdict only when
    /// the face's tetrahedra still have those vertices, and computes it otherwise, so the
    /// flips taken are those of the sequential pass, in the same order, for any number of
    /// threads. Below PRESCAN_MIN faces, or with one thread, nothing is computed beforehand.
    fn prescan_23(&self, faces: &[Key3], on: &[u32]) -> Vec<Option<Pre23>> {
        if faces.len() < PRESCAN_MIN || self.opt.threads < 2 {
            return vec![None; faces.len()];
        }
        use rayon::prelude::*;
        let (cx, sub, inside, hsz, xyz) = (&self.cx, &self.sub, &self.inside, &self.hsz, &self.xyz);
        faces.par_iter().zip(on).with_min_len(256).map(|(&k, &t)| {
            let o = cx.face_tets_from(t, &k)?;
            if o[0] == NONE || o[1] == NONE || sub.contains_key(&k) {
                return None;
            }
            let (t1, t2) = (o[0] as usize, o[1] as usize);
            if !inside[t1] || !inside[t2] || hsz[t1] != hsz[t2] {
                return None;
            }
            let (v1, v2) = (cx.tets[t1], cx.tets[t2]);
            let d = *v1.iter().find(|x| !k.contains(x)).unwrap();
            let e = *v2.iter().find(|x| !k.contains(x)).unwrap();
            let cand: [[u32; 4]; 3] = std::array::from_fn(|j| [k[j], k[(j + 1) % 3], d, e]);
            Some(Pre23 { v: [v1, v2], pass: shape_test_23(xyz, v1, v2, &cand) })
        }).collect()
    }

    /// Edge removal's refusals computed beforehand on all threads (rayon): for edge i its ring,
    /// if that is refused. try_er uses a refusal only when the edge still has that ring, and
    /// decides itself otherwise; a try that would replace the ring is always decided there. So
    /// the removals taken and their order are those of the sequential pass. Skipped below
    /// PRESCAN_MIN edges or with one thread.
    fn prescan_er(&self, edges: &[Key3]) -> Vec<Option<Ring>> {
        if edges.len() < PRESCAN_MIN || self.opt.threads < 2 {
            return Vec::new();
        }
        use rayon::prelude::*;
        edges.par_iter().with_min_len(64).map(|&[a, b, _]| {
            let ring = self.er_ring(a, b);
            self.er_eval(a, b, &ring).is_none().then_some(ring)
        }).collect()
    }

    fn flip_improve(&mut self) {
        self.flip_passes();
        self.watch = Watch::default();
    }

    /// The faces between two tetrahedra, sorted, each with one of them: all, or those of the
    /// tetrahedra from id `since` on.
    fn faces_since(&self, since: u32) -> (Vec<Key3>, Vec<u32>) {
        let mut faces: Vec<(Key3, u32)> = if since == 0 {
            self.cx.interior_faces()
        } else {
            (since..self.cx.tets.len() as u32).filter(|&t| self.cx.alive[t as usize]).flat_map(|t| {
                let v = self.cx.tets[t as usize];
                (0..4).map(move |i| (key(face(&v, i)), t))
            }).filter(|(k, t)| self.cx.neighbor(*t, k) != NONE).collect()
        };
        if since == 0 && self.opt.threads > 1 {
            use rayon::prelude::*;
            faces.par_sort_unstable();
        } else {
            faces.sort_unstable();
        }
        faces.dedup_by_key(|f| f.0);
        faces.into_iter().unzip()
    }

    /// The edges of the tetrahedra inside, sorted; those from id `since` on.
    fn edges_since(&self, since: u32) -> Vec<Key3> {
        if since == 0 {
            return edges_of(&self.cx, |t| self.inside[t as usize]).into_iter().map(|(a, b)| [a, b, 0]).collect();
        }
        let mut out: Vec<Key3> = Vec::new();
        for t in (since..self.cx.tets.len() as u32).filter(|&t| self.cx.alive[t as usize] && self.inside[t as usize]) {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                for j in i + 1..4 {
                    let (a, b) = ekey(v[i], v[j]);
                    out.push([a, b, 0]);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    fn start_watch(&mut self, visit: Visit) -> u32 {
        let from = self.cx.tets.len() as u32;
        self.watch.back.clear();
        self.watch.visit = visit;
        self.watch.from = from;
        self.watch.at = [0; 3];
        from
    }

    fn flip_passes(&mut self) {
        // by kind of try, the first tetrahedron made since the last pass over it began
        let mut since = [0u32; 3];
        for _pass in 0..4 {
            #[cfg(test)]
            if TEST_LIST_ALL.with(|x| x.get()) {
                since = [0; 3];
            }
            let mut done = 0u32;
            // 2-3 across interior faces (try_23 refuses a subfacet)
            let (faces, on) = self.faces_since(since[0]);
            let pre = self.prescan_23(&faces, &on);
            since[0] = self.start_watch(Visit::Faces);
            let mut i = 0;
            while let Some((k, place)) = self.watch.next(&faces, &mut i) {
                let t = place.map_or(NONE, |p| on[p]);
                if self.try_23(k, t, place.and_then(|p| pre.get(p)?.as_ref())) {
                    done += 1;
                }
            }
            // 3-2 removing an edge with three tetrahedra
            let edges = self.edges_since(since[1]);
            since[1] = self.start_watch(Visit::Edges);
            let mut i = 0;
            while let Some(([a, b, _], _)) = self.watch.next(&edges, &mut i) {
                if self.try_32(a, b) {
                    done += 1;
                }
            }
            done += self.edge_removal(&mut since[2]);
            self.stats.flips += done;
            if done == 0 {
                break;
            }
        }
    }

    /// One 2-3 flip try across face k (the body of flip_passes' first loop): true when it
    /// flipped. A refusal depends only on the two tetrahedra on k, so flip_passes skips k
    /// until a tetrahedron on it is replaced.
    /// `t`: a tetrahedron that had face k when the pass listed it (read from if still live).
    fn try_23(&mut self, k: [u32; 3], t: u32, pre: Option<&Pre23>) -> bool {
        let Some(o) = (if t == NONE { self.cx.face_tets(&k) } else { self.cx.face_tets_from(t, &k) }) else { return false };
        if o[0] == NONE || o[1] == NONE {
            return false;
        }
        let (t1, t2) = (o[0], o[1]);
        if !self.inside[t1 as usize] || !self.inside[t2 as usize] || self.hsz[t1 as usize] != self.hsz[t2 as usize] {
            return false;
        }
        let (v1, v2) = (self.cx.tets[t1 as usize], self.cx.tets[t2 as usize]);
        let d = *v1.iter().find(|x| !k.contains(x)).unwrap();
        let e = *v2.iter().find(|x| !k.contains(x)).unwrap();
        // the cheap test first: shape (and so accept) does not depend on vertex order;
        // then each exact orientation once (convex_23 asks the same three). The shape
        // test is a function of the two tetrahedra's vertices alone (the points do not
        // move during the flip passes), so a verdict computed beforehand for the same two
        // vertex arrays (flip_passes' prescan) is the one computing it here would give.
        let cand: [[u32; 4]; 3] = std::array::from_fn(|j| [k[j], k[(j + 1) % 3], d, e]);
        let pass = match pre {
            Some(p) if p.v == [v1, v2] => p.pass,
            _ => shape_test_23(&self.xyz, v1, v2, &cand),
        };
        if !pass || self.sub.contains_key(&k) {
            return false;
        }
        let o: [i8; 3] = std::array::from_fn(|j| self.orient(cand[j]));
        if o[0] == 0 || o.iter().any(|&x| x != o[0]) {
            return false; // a flat new tetrahedron, or de not through the face (convex_23)
        }
        let new: Vec<[u32; 4]> = cand.iter().map(|&c| if o[0] > 0 { c } else { [c[1], c[0], c[2], c[3]] }).collect();
        if self.rho_ok(&[v1, v2], &new) {
            self.replace(&[t1, t2], &new);
            return true;
        }
        false
    }

    /// One 3-2 flip try removing edge ab (the body of flip_passes' second loop).
    fn try_32(&mut self, a: u32, b: u32) -> bool {
        let (ring, n) = self.er_ring(a, b);
        if n != 3 || self.seg.contains_key(&(a, b)) {
            return false;
        }
        let ring = [ring[0], ring[1], ring[2]];
        if ring.iter().any(|&t| !self.inside[t as usize] || self.hsz[t as usize] != self.hsz[ring[0] as usize]) {
            return false;
        }
        // the faces through the edge must not be constraints, and the edge must be interior
        let mut others: Vec<u32> = Vec::new();
        let mut bad = false;
        for &t in &ring {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                if k.contains(&a) && k.contains(&b) && (self.sub.contains_key(&k) || self.cx.neighbor(t, &k) == NONE) {
                    bad = true;
                }
            }
            others.extend(v.iter().copied().filter(|&x| x != a && x != b));
        }
        others.sort_unstable();
        others.dedup();
        if bad || others.len() != 3 {
            return false;
        }
        let oldv: Vec<[u32; 4]> = ring.iter().map(|&t| self.cx.tets[t as usize]).collect();
        let os = self.shapes(&oldv);
        let old = Self::worst_of(&os);
        if old.0 >= DIHEDRAL_MIN && old.1 > 0.9 {
            return false;
        }
        let tri = [others[0], others[1], others[2]];
        // the cheap test first (shape does not depend on vertex order), then each exact
        // orientation once
        let (c1, c2) = ([tri[0], tri[1], tri[2], a], [tri[0], tri[1], tri[2], b]);
        if !self.accept(&os, &[c1, c2]) {
            return false;
        }
        // a and b on opposite sides of the triangle: the two new tetrahedra fill the ring
        let (sa, sb) = (self.orient(c1), self.orient(c2));
        if sa * sb >= 0 || !self.convex_23(&tri, a, b) {
            return false; // the edge must pass through the triangle's interior
        }
        let flip = |c: [u32; 4], o: i8| if o > 0 { c } else { [c[1], c[0], c[2], c[3]] };
        let (n1, n2) = (flip(c1, sa), flip(c2, sb));
        if self.rho_ok(&oldv, &[n1, n2]) {
            self.replace(&ring, &[n1, n2]);
            return true;
        }
        false
    }

    /// Edge removal: an interior edge ab (not a subsegment, no subfacet through it) with a
    /// ring of 4 to EDGE_RING_MAX tetrahedra of one region is replaced by the 2(n - 2)
    /// tetrahedra joining a and b to a triangulation of its ring polygon, chosen by dynamic
    /// programming for the best worst q, when that raises the ring's worst (dihedral, q) and
    /// keeps V7. Every new tetrahedron has exact orient3d of the ring's sign.
    fn edge_removal(&mut self, since: &mut u32) -> u32 {
        // the shapes of all tetrahedra inside, kept for the tries
        for t in *since..self.cx.tets.len() as u32 {
            if self.cx.alive[t as usize] && self.inside[t as usize] {
                self.q_of_tet(t);
                self.dihedral_sorted_tet(t);
            }
        }
        let edges: Vec<Key3> = if *since == 0 {
            edges_of(&self.cx, |t| self.inside[t as usize] && self.poor(t)).into_iter().map(|(a, b)| [a, b, 0]).collect()
        } else {
            let mut e = self.edges_since(*since);
            e.retain(|&[a, b, _]| self.cx.star[a as usize].iter().any(|&t| self.cx.tets[t as usize].contains(&b) && self.poor(t)));
            e
        };
        let pre = self.prescan_er(&edges);
        *since = self.start_watch(Visit::PoorEdges);
        let mut done = 0;
        let mut i = 0;
        while let Some(([a, b, _], place)) = self.watch.next(&edges, &mut i) {
            if self.try_er(a, b, place.and_then(|p| pre.get(p)?.as_ref())) {
                done += 1;
            }
        }
        self.stats.edge_removals += done;
        done
    }

    /// q of tetrahedron t, and its smallest dihedral angle on demand: shape(tets[t]), from the
    /// kept values where there are any.
    fn shape_of_tet(&self, t: u32) -> (f64, impl Fn() -> f64 + '_) {
        let v = self.cx.tets[t as usize];
        (TetMemo::get(&self.memo.q, t).unwrap_or_else(|| self.q_of(v)),
         move || TetMemo::get(&self.memo.dihedral_sorted, t).unwrap_or_else(|| self.shape(v).0))
    }

    /// The ring of edge ab: the live tetrahedra of a's star that hold b, in star order.
    fn er_ring(&self, a: u32, b: u32) -> Ring {
        let (mut ring, mut n) = ([NONE; EDGE_RING_MAX + 1], 0);
        for &t in &self.cx.star[a as usize] {
            if self.cx.alive[t as usize] && self.cx.tets[t as usize].contains(&b) {
                ring[n] = t;
                n += 1;
                if n > EDGE_RING_MAX {
                    break;
                }
            }
        }
        (ring, n)
    }

    /// One edge-removal try at ab (the body of edge_removal's loop): true when it replaced the
    /// ring. A refusal depends only on the ring of tetrahedra around ab (their vertices, region
    /// and size, which a tetrahedron keeps for life). `pre`: a ring already refused
    /// (edge_removal's prescan).
    fn try_er(&mut self, a: u32, b: u32, pre: Option<&Ring>) -> bool {
        let ring = self.er_ring(a, b);
        if pre == Some(&ring) {
            return false;
        }
        match self.er_eval(a, b, &ring) {
            Some(new) => {
                self.replace(&ring.0[..ring.1], &new);
                true
            }
            None => false,
        }
    }

    /// The decision of an edge-removal try at ab on ring `ring` (er_ring), reading only:
    /// None to refuse, or the tetrahedra replacing the ring.
    fn er_eval(&self, a: u32, b: u32, ring: &Ring) -> Option<Vec<[u32; 4]>> {
        const N: usize = EDGE_RING_MAX;
        let n = ring.1;
        let ring = &ring.0[..n];
        if !(4..=N).contains(&n)
            || ring.iter().any(|&t| !self.inside[t as usize] || self.hsz[t as usize] != self.hsz[ring[0] as usize]) {
            return None;
        }
        // the ring polygon in cyclic order: each tetrahedron joins two consecutive vertices
        let mut pairs = [(NONE, NONE); N];
        for (p, &t) in pairs.iter_mut().zip(ring) {
            let mut o = self.cx.tets[t as usize].into_iter().filter(|&x| x != a && x != b);
            *p = (o.next()?, o.next()?);
        }
        let mut poly = [NONE; N];
        (poly[0], poly[1]) = pairs[0];
        let mut used = [false; N];
        used[0] = true;
        for k in 2..n {
            let last = poly[k - 1];
            let i = (0..n).find(|&i| !used[i] && (pairs[i].0 == last || pairs[i].1 == last))?;
            used[i] = true;
            poly[k] = if pairs[i].0 == last { pairs[i].1 } else { pairs[i].0 };
        }
        // closed: the one left joins the last vertex to the first
        let left = (0..n).find(|&i| !used[i])?;
        if pairs[left] != (poly[n - 1], poly[0]) && pairs[left] != (poly[0], poly[n - 1]) {
            return None;
        }
        let mut old = [(0.0, 0.0); N];
        for (o, &t) in old.iter_mut().zip(ring) {
            let (q, d) = self.shape_of_tet(t);
            *o = (d(), q);
        }
        let old = &old[..n];
        // a triangle whose tetrahedra are worse than any accepted set may hold counts as none
        let least = least_q(Self::worst_of(old));
        let mut tri_q = [[[f64::NAN; N]; N]; N];
        let mut best = [[(f64::NEG_INFINITY, usize::MAX); N]; N];
        // best[i][j]: (worst q, split k) of the polygon chain i..j, triangles (i, k, j); the
        // first k of equals. `q` gives a triangle's, NEG_INFINITY where it may not be used
        let solve = |best: &mut [[(f64, usize); N]; N], q: &mut dyn FnMut(usize, usize, usize) -> f64| {
            for i in 0..n - 1 {
                best[i][i + 1] = (f64::INFINITY, usize::MAX);
            }
            for len in 2..n {
                for i in 0..n - len {
                    let j = i + len;
                    best[i][j] = (f64::NEG_INFINITY, usize::MAX);
                    for k in i + 1..j {
                        // v below is at most min(best[i][k], best[k][j]); when that cannot raise
                        // best[i][j], neither can v, so triangle (i, k, j) needs no q
                        if !(best[i][k].0.min(best[k][j].0) > best[i][j].0) {
                            continue;
                        }
                        let v = q(i, k, j).min(best[i][k].0).min(best[k][j].0);
                        if v > best[i][j].0 {
                            best[i][j] = (v, k);
                        }
                    }
                }
            }
        };
        // first by shape alone: most rings end here, without an exact test
        solve(&mut best, &mut |i, k, j| {
            let q = self.q_of([poly[i], poly[k], poly[j], a]);
            let q = if q < least { q } else { q.min(self.q_of([poly[i], poly[k], poly[j], b])) };
            tri_q[i][k][j] = if q < least { f64::NEG_INFINITY } else { q };
            tri_q[i][k][j]
        });
        if !(best[0][n - 1].0 > 0.0) || self.seg.contains_key(&(a, b)) {
            return None;
        }
        // a subfacet through ab, or a gap in the ring (its faces through ab each twice, as the
        // polygon closes), refuses the removal
        if poly[..n].iter().any(|&p| self.sub.contains_key(&key([a, b, p]))) {
            return None;
        }
        let m = self.g.view();
        let mut count = MixedCounters::default();
        let mut orient = |v: [u32; 4]| m.orient3d(v.map(|i| m.from_id(i)), &mut count);
        // the sign a must have against every triangle of the polygon, from a fan triangle
        // of the ring (consecutive vertices keep the orientation of the cycle)
        let sa = orient([poly[0], poly[1], poly[2], a]);
        if sa == 0 {
            return None;
        }
        let mut side = [[[0i8; N]; N]; N];
        solve(&mut best, &mut |i, k, j| {
            if tri_q[i][k][j].is_nan() {
                let q = self.q_of([poly[i], poly[k], poly[j], a]).min(self.q_of([poly[i], poly[k], poly[j], b]));
                tri_q[i][k][j] = if q < least { f64::NEG_INFINITY } else { q };
            }
            if tri_q[i][k][j] == f64::NEG_INFINITY {
                return f64::NEG_INFINITY;
            }
            if side[i][k][j] == 0 {
                let tr = [poly[i], poly[k], poly[j]];
                side[i][k][j] = if orient([tr[0], tr[1], tr[2], a]) == sa && orient([tr[0], tr[1], tr[2], b]) == -sa { 1 } else { -1 };
            }
            if side[i][k][j] > 0 { tri_q[i][k][j] } else { f64::NEG_INFINITY }
        });
        if !(best[0][n - 1].0 > 0.0) {
            return None;
        }
        let mut new: Vec<[u32; 4]> = Vec::with_capacity(2 * (n - 2));
        let mut st = vec![(0, n - 1)];
        while let Some((i, j)) = st.pop() {
            if j <= i + 1 {
                continue;
            }
            let k = best[i][j].1;
            let tr = [poly[i], poly[k], poly[j]];
            if sa > 0 {
                new.push([tr[0], tr[1], tr[2], a]);
                new.push([tr[1], tr[0], tr[2], b]);
            } else {
                new.push([tr[1], tr[0], tr[2], a]);
                new.push([tr[0], tr[1], tr[2], b]);
            }
            st.push((i, k));
            st.push((k, j));
        }
        if new.iter().any(|t| orient(*t) <= 0) {
            return None;
        }
        let was: Vec<[u32; 4]> = ring.iter().map(|&t| self.cx.tets[t as usize]).collect();
        (self.accept(old, &new) && self.rho_ok(&was, &new)).then_some(new)
    }

    /// Cap removal, after the improvement passes: a cap is a tetrahedron inside, with a size,
    /// whose smallest dihedral angle is below DIHEDRAL_MIN, exactly two of whose faces are
    /// subfacets, sharing edge ac, and whose dihedral angle at ac is above 180 - DIHEDRAL_MIN
    /// degrees (two subfacets folded by less than DIHEDRAL_MIN, as two input triangles of a
    /// nearly flat surface). Its other edge bd is interior; when no flip removed it, the ring
    /// of bd (closed, 3 to EDGE_RING_MAX tetrahedra of one region, no subfacet through bd) is
    /// replaced by the star of one new volume point x: every ring tetrahedron gives two, with
    /// b or d replaced by x. Candidates for x: the centroid of the ring's vertices, then the
    /// centroid of each ring tetrahedron. A candidate counts when every new tetrahedron has
    /// exact orient3d > 0; the best of them by worst (dihedral, q) is taken when it raises the
    /// ring's worst (`better`) and keeps V7 (`rho_ok`). The boundary is unchanged.
    ///
    /// The two bounds are the improvement passes' own: DIHEDRAL_MIN (15 degrees) is the angle
    /// below which they call a tetrahedron a sliver, and EDGE_RING_MAX (7) the largest ring
    /// edge removal takes. A dihedral angle at ac above 180 - DIHEDRAL_MIN means the two
    /// subfacets meet at less than DIHEDRAL_MIN from flat; a convex feature edge (90 degrees
    /// at a cube's edge) is not a cap. No new constant.
    fn remove_caps(&mut self) {
        let fold = (180.0 - DIHEDRAL_MIN).to_radians().cos();
        let mut caps: Vec<([u32; 4], (u32, u32))> = Vec::new();
        for t in 0..self.cx.tets.len() as u32 {
            if !self.cx.alive[t as usize] || !self.inside[t as usize] || !(self.hsz[t as usize] > 0.0)
                || self.min_dihedral(t) >= DIHEDRAL_MIN {
                continue;
            }
            let v = self.cx.tets[t as usize];
            let on: Vec<usize> = (0..4).filter(|&i| self.sub.contains_key(&key(face(&v, i)))).collect();
            if on.len() != 2 {
                continue;
            }
            // the faces opposite b = v[on[0]] and d = v[on[1]] are the subfacets; they share a, c
            let (b, d) = (v[on[0]], v[on[1]]);
            let ac: Vec<u32> = v.iter().copied().filter(|&x| x != b && x != d).collect();
            let (a, c) = (ac[0], ac[1]);
            let (pa, pb, pc, pd) = (self.xyz[a as usize], self.xyz[b as usize], self.xyz[c as usize], self.xyz[d as usize]);
            let e = sub3(&pc, &pa);
            let (n1, n2) = (cross(&e, &sub3(&pb, &pa)), cross(&e, &sub3(&pd, &pa)));
            let nn = (dot(&n1, &n1) * dot(&n2, &n2)).sqrt();
            if !(nn > 0.0) || !(dot(&n1, &n2) / nn < fold) {
                continue;
            }
            let mut s = v;
            s.sort_unstable();
            caps.push((s, ekey(b, d)));
        }
        caps.sort_unstable();
        self.stats.cap_targets += caps.len() as u32;
        for (s, (b, d)) in caps {
            if self.try_cap(s, b, d) {
                self.stats.cap_removals += 1;
            }
        }
    }

    /// One cap-removal try (remove_caps): replaces the ring of edge bd by the star of a new
    /// point when the cap with sorted vertices `s` is still there.
    fn try_cap(&mut self, s: [u32; 4], b: u32, d: u32) -> bool {
        let ring: Vec<u32> = self.cx.star[b as usize].iter().copied()
            .filter(|&t| self.cx.alive[t as usize] && self.cx.tets[t as usize].contains(&d)).collect();
        let still = ring.iter().any(|&t| {
            let mut v = self.cx.tets[t as usize];
            v.sort_unstable();
            v == s
        });
        let n = ring.len();
        if !still || self.seg.contains_key(&(b, d)) || n < 3 || n > EDGE_RING_MAX
            || ring.iter().any(|&t| !self.inside[t as usize] || self.hsz[t as usize] != self.hsz[ring[0] as usize]) {
            return false;
        }
        // closed: every face through bd is shared by two ring tetrahedra and is not a subfacet
        let mut through: Vec<[u32; 3]> = Vec::with_capacity(2 * n);
        for &t in &ring {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                if k.contains(&b) && k.contains(&d) {
                    through.push(k);
                }
            }
        }
        through.sort_unstable();
        if through.len() != 2 * n {
            return false;
        }
        for i in (0..through.len()).step_by(2) {
            if through[i + 1] != through[i] || (i + 2 < through.len() && through[i + 2] == through[i])
                || self.sub.contains_key(&through[i]) {
                return false;
            }
        }
        let mut order: Vec<([u32; 4], u32)> = ring.iter().map(|&t| {
            let mut v = self.cx.tets[t as usize];
            v.sort_unstable();
            (v, t)
        }).collect();
        order.sort_unstable();
        let ring: Vec<u32> = order.iter().map(|x| x.1).collect();
        let old: Vec<[u32; 4]> = ring.iter().map(|&t| self.cx.tets[t as usize]).collect();
        let os = self.shapes(&old);
        let wo = Self::worst_of(&os);
        let ring_star = |x: u32| -> Vec<[u32; 4]> {
            old.iter().flat_map(|v| {
                [v.map(|q| if q == d { x } else { q }), v.map(|q| if q == b { x } else { q })]
            }).collect()
        };
        let Some((c, w)) = self.best_star(&old, &ring_star) else { return self.try_cap_layer(&ring) };
        if !Self::better(w, wo) {
            return self.try_cap_layer(&ring);
        }
        let x = self.new_point(SPoint::vol(c));
        let new = ring_star(x);
        if !self.rho_ok(&old, &new) || new.iter().any(|&t| self.orient(t) <= 0) {
            self.drop_point(x);
            return self.try_cap_layer(&ring);
        }
        self.replace(&ring, &new);
        true
    }

    /// When the ring's star is refused (try_cap): the same with the ring and the tetrahedra
    /// across its boundary faces that are not subfacets (one layer, inside, of the ring's size).
    /// The cavity must be a ball the star can fill: no subfacet between two of its
    /// tetrahedra, no subsegment inside it, every vertex on its boundary, each boundary edge
    /// in two boundary faces. Candidates, the positivity test (exact orient3d of every new
    /// tetrahedron) and acceptance (`better` than the cavity's worst, `rho_ok`) are try_cap's.
    fn try_cap_layer(&mut self, ring: &[u32]) -> bool {
        let hs = self.hsz[ring[0] as usize];
        let mut cav: Vec<u32> = ring.to_vec();
        for &t in ring {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                if self.sub.contains_key(&k) {
                    continue;
                }
                let u = self.cx.neighbor(t, &k);
                if u == NONE || ring.contains(&u) {
                    continue;
                }
                if !self.inside[u as usize] || self.hsz[u as usize] != hs {
                    return false;
                }
                cav.push(u);
            }
        }
        let mut order: Vec<([u32; 4], u32)> = cav.iter().map(|&t| {
            let mut v = self.cx.tets[t as usize];
            v.sort_unstable();
            (v, t)
        }).collect();
        order.sort_unstable();
        order.dedup();
        let cav: Vec<u32> = order.iter().map(|x| x.1).collect();
        // faces: once on the boundary (with the tetrahedron and the vertex across), twice inside
        let mut fl: Vec<([u32; 3], u32, usize)> = Vec::with_capacity(4 * cav.len());
        for &t in &cav {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                fl.push((key(face(&v, i)), t, i));
            }
        }
        fl.sort_unstable();
        let mut bnd: Vec<(u32, usize)> = Vec::new();
        let mut bverts: Vec<u32> = Vec::new();
        let mut bedges: Vec<(u32, u32)> = Vec::new();
        let mut i = 0;
        while i < fl.len() {
            let mut j = i + 1;
            while j < fl.len() && fl[j].0 == fl[i].0 {
                j += 1;
            }
            let k = fl[i].0;
            match j - i {
                1 => {
                    bnd.push((fl[i].1, fl[i].2));
                    bverts.extend(k);
                    bedges.extend([ekey(k[0], k[1]), ekey(k[0], k[2]), ekey(k[1], k[2])]);
                }
                2 => {
                    if self.sub.contains_key(&k) {
                        return false;
                    }
                }
                _ => return false,
            }
            i = j;
        }
        bverts.sort_unstable();
        bverts.dedup();
        bedges.sort_unstable();
        let mut e = 0;
        while e < bedges.len() {
            let mut f = e + 1;
            while f < bedges.len() && bedges[f] == bedges[e] {
                f += 1;
            }
            if f - e != 2 {
                return false;
            }
            e = f;
        }
        let old: Vec<[u32; 4]> = cav.iter().map(|&t| self.cx.tets[t as usize]).collect();
        let mut verts: Vec<u32> = old.iter().flatten().copied().collect();
        verts.sort_unstable();
        verts.dedup();
        if verts != bverts {
            return false; // a vertex inside the cavity
        }
        for v in &old {
            for a in 0..4 {
                for c in a + 1..4 {
                    let ed = ekey(v[a], v[c]);
                    if self.seg.contains_key(&ed) && bedges.binary_search(&ed).is_err() {
                        return false; // a subsegment inside the cavity
                    }
                }
            }
        }
        let wo = Self::worst_of(&self.shapes(&old));
        let cavity_star = |x: u32| -> Vec<[u32; 4]> {
            bnd.iter().map(|&(t, i)| {
                let j = cav.iter().position(|&u| u == t).unwrap();
                let mut w = old[j];
                w[i] = x;
                w
            }).collect()
        };
        let Some((c, w)) = self.best_star(&old, &cavity_star) else { return false };
        if !Self::better(w, wo) {
            return false;
        }
        let x = self.new_point(SPoint::vol(c));
        let new = cavity_star(x);
        if !self.rho_ok(&old, &new) || new.iter().any(|&t| self.orient(t) <= 0) {
            self.drop_point(x);
            return false;
        }
        self.replace(&cav, &new);
        self.stats.cap_layers += 1;
        true
    }

    /// The best star of a cap-removal cavity `old` (try_cap, try_cap_layer): candidates are
    /// the centroid of the cavity's vertices, then the centroid of each of its tetrahedra in
    /// order; a candidate counts when every tetrahedron `star` makes with it has exact
    /// orient3d > 0, and the best by worst (dihedral, q) (`better`, the first of equals) is
    /// returned with that worst shape. Each candidate point is added and dropped again.
    fn best_star(&mut self, old: &[[u32; 4]], star: &dyn Fn(u32) -> Vec<[u32; 4]>) -> Option<(P3, (f64, f64))> {
        let centroid = |pts: &[u32], xyz: &[P3]| -> P3 {
            let mut c = [0.0; 3];
            for &p in pts {
                for k in 0..3 {
                    c[k] += xyz[p as usize][k];
                }
            }
            c.map(|x| x / pts.len() as f64)
        };
        let mut verts: Vec<u32> = old.iter().flatten().copied().collect();
        verts.sort_unstable();
        verts.dedup();
        let mut cands: Vec<P3> = vec![centroid(&verts, &self.xyz)];
        for v in old {
            cands.push(centroid(v, &self.xyz));
        }
        let mut best: Option<(P3, (f64, f64))> = None;
        for c in cands {
            if !c.iter().all(|x| x.is_finite()) {
                continue;
            }
            let x = self.new_point(SPoint::vol(c));
            let new = star(x);
            if new.iter().all(|&t| self.orient(t) > 0) {
                let w = Self::worst_of(&self.shapes(&new));
                if best.as_ref().is_none_or(|(_, bw)| Self::better(w, *bw)) {
                    best = Some((self.xyz[x as usize], w));
                }
            }
            self.drop_point(x);
        }
        best
    }

    /// Replaces tetrahedra `old` by `new` (labels of old[0]) and returns the new ids.
    fn replace_ids(&mut self, old: &[u32], new: &[[u32; 4]]) -> Vec<u32> {
        let (ins, hs) = (self.inside[old[0] as usize], self.hsz[old[0] as usize]);
        for &t in old {
            self.cx.remove(t);
        }
        new.iter().map(|&v| {
            let id = self.cx.add(v);
            if id as usize >= self.inside.len() {
                self.inside.resize(id as usize + 1, false);
                self.hsz.resize(id as usize + 1, 0.0);
            }
            self.inside[id as usize] = ins;
            self.hsz[id as usize] = hs;
            id
        }).collect()
    }

    /// Restores the constrained Delaunay property around new tetrahedra after an insertion
    /// whose cavity was cut short (it grows only across faces the point sees): Lawson's
    /// 2-3 and 3-2 flips of interior faces whose neighbour's apex lies in the circumsphere
    /// (exact insphere with symbolic perturbation), never across a subfacet, never removing
    /// a subsegment, between tetrahedra of the same region; outside the domain too, where
    /// a non-Delaunay filling makes the cavities of later facet points non-star-shaped. Each such flip lowers the lifted
    /// triangulation, so the flips end; LAWSON_CAP bounds them all the same. Returns the
    /// tetrahedra that replace `start`, for the queues.
    fn lawson(&mut self, start: Vec<u32>) -> Vec<u32> {
        let mut made: Vec<u32> = start.clone();
        let mut stack: Vec<([u32; 3], u32)> = Vec::new();
        let push = |st: &Self, t: u32, stack: &mut Vec<([u32; 3], u32)>| {
            let v = st.cx.tets[t as usize];
            for i in 0..4 {
                stack.push((key(face(&v, i)), t));
            }
        };
        for &t in &start {
            push(self, t, &mut stack);
        }
        let mut flips = 0u32;
        while let Some((k, from)) = stack.pop() {
            if flips >= LAWSON_CAP {
                break;
            }
            if self.sub.contains_key(&k) {
                continue;
            }
            let Some(o) = self.cx.face_tets_from(from, &k) else { continue };
            if o[0] == NONE || o[1] == NONE {
                continue;
            }
            let (t1, t2) = (o[0], o[1]);
            if !self.cx.alive[t1 as usize] || !self.cx.alive[t2 as usize] || self.inside[t1 as usize] != self.inside[t2 as usize]
                || self.hsz[t1 as usize] != self.hsz[t2 as usize] {
                continue;
            }
            let (v1, v2) = (self.cx.tets[t1 as usize], self.cx.tets[t2 as usize]);
            let d = *v1.iter().find(|x| !k.contains(x)).unwrap();
            let e = *v2.iter().find(|x| !k.contains(x)).unwrap();
            if self.g.insphere_sos([v1[0], v1[1], v1[2], v1[3], e]) <= 0 {
                continue;
            }
            // 2-3: the edge de crosses the face's interior
            if self.convex_23(&k, d, e) {
                let mut new = Vec::with_capacity(3);
                for j in 0..3 {
                    if let Some(t) = self.positive([k[j], k[(j + 1) % 3], d, e]) {
                        new.push(t);
                    }
                }
                if new.len() == 3 {
                    let ids = self.replace_ids(&[t1, t2], &new);
                    for &t in &ids {
                        push(self, t, &mut stack);
                    }
                    made.extend(ids);
                    flips += 1;
                    continue;
                }
            }
            // 3-2: an edge of the face with exactly three tetrahedra around it
            for j in 0..3 {
                let (a, b) = (k[j], k[(j + 1) % 3]);
                if self.seg.contains_key(&ekey(a, b)) {
                    continue;
                }
                let ring: Vec<u32> = self.cx.star[a as usize].iter().copied()
                    .filter(|&t| self.cx.alive[t as usize] && self.cx.tets[t as usize].contains(&b)).collect();
                if ring.len() != 3 || ring.iter().any(|&t| self.inside[t as usize] != self.inside[t1 as usize] || self.hsz[t as usize] != self.hsz[t1 as usize]) {
                    continue;
                }
                let mut others: Vec<u32> = Vec::new();
                let mut bad = false;
                for &t in &ring {
                    let v = self.cx.tets[t as usize];
                    for i in 0..4 {
                        let f = key(face(&v, i));
                        if f.contains(&a) && f.contains(&b) && (self.sub.contains_key(&f) || self.cx.neighbor(t, &f) == NONE) {
                            bad = true;
                        }
                    }
                    others.extend(v.iter().copied().filter(|&x| x != a && x != b));
                }
                others.sort_unstable();
                others.dedup();
                if bad || others.len() != 3 {
                    continue;
                }
                let tri = [others[0], others[1], others[2]];
                let (sa, sb) = (self.orient([tri[0], tri[1], tri[2], a]), self.orient([tri[0], tri[1], tri[2], b]));
                if sa * sb >= 0 || !self.convex_23(&tri, a, b) {
                    continue;
                }
                let (Some(n1), Some(n2)) = (self.positive([tri[0], tri[1], tri[2], a]), self.positive([tri[0], tri[1], tri[2], b])) else { continue };
                let ids = self.replace_ids(&ring, &[n1, n2]);
                for &t in &ids {
                    push(self, t, &mut stack);
                }
                made.extend(ids);
                flips += 1;
                break;
            }
        }
        self.stats.lawson_flips += flips;
        made.retain(|&t| self.cx.alive[t as usize]);
        made.sort_unstable();
        made.dedup();
        made
    }

    /// A flip keeps V7: its new tetrahedra stay within the refinement bound, or within the
    /// worst ratio of the tetrahedra it replaces when that is already above it.
    fn rho_ok(&self, old: &[[u32; 4]], new: &[[u32; 4]]) -> bool {
        if !(self.opt.ratio > 0.0) {
            return true;
        }
        let rho = |v: &[u32; 4]| {
            let x = v.map(|i| self.xyz[i as usize]);
            match circumcentre(x) {
                Some(c) => {
                    let r = dot(&sub3(&c, &x[0]), &sub3(&c, &x[0])).sqrt();
                    let l = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b)))
                        .map(|(a, b)| dot(&sub3(&x[a], &x[b]), &sub3(&x[a], &x[b])).sqrt()).fold(f64::INFINITY, f64::min);
                    r / l
                }
                None => f64::INFINITY,
            }
        };
        let cap = old.iter().map(rho).fold(0.0f64, f64::max).max(self.opt.ratio);
        new.iter().all(|v| rho(v) <= cap)
    }

    /// Whether the edge d-e crosses the interior of triangle k (a 2-3 flip is valid).
    fn convex_23(&mut self, k: &[u32; 3], d: u32, e: u32) -> bool {
        let o = self.orient([k[0], k[1], d, e]);
        o != 0 && (1..3).all(|j| self.orient([k[j], k[(j + 1) % 3], d, e]) == o)
    }

    /// The smallest dihedral angle of tetrahedron t, in degrees (doubles).
    fn min_dihedral(&self, t: u32) -> f64 {
        Self::dihedral_at(&self.cx.tets[t as usize].map(|v| self.xyz[v as usize]))
    }

    fn dihedral_at(x: &[P3; 4]) -> f64 {
        let mut c = f64::NEG_INFINITY;
        for (i, j, k, l) in DIHEDRAL_PAIRS {
            let e = sub3(&x[j], &x[i]);
            let (n1, n2) = (cross(&e, &sub3(&x[k], &x[i])), cross(&e, &sub3(&x[l], &x[i])));
            let d = (dot(&n1, &n1) * dot(&n2, &n2)).sqrt();
            if d > 0.0 {
                c = c.max((dot(&n1, &n2) / d).clamp(-1.0, 1.0));
            } else {
                return 0.0;
            }
        }
        smallest_angle(c)
    }

    /// The size at a boundary simplex: the smallest positive size of the tetrahedra (inside
    /// the domain) in `ts`; 0 when none has one.
    fn local_h(&self, ts: impl Iterator<Item = u32>) -> f64 {
        ts.filter(|&t| t != NONE && self.inside[t as usize]).map(|t| self.hsz[t as usize])
            .filter(|h| *h > 0.0).fold(0.0, |a: f64, h| if a == 0.0 { h } else { a.min(h) })
    }

    /// Boundary size: a subsegment longer than SEG_C alpha h of the regions around it.
    fn segment_too_long(&self, e: (u32, u32)) -> bool {
        let ts = self.cx.star[e.0 as usize].iter().copied()
            .filter(|&t| self.cx.alive[t as usize] && self.cx.tets[t as usize].contains(&e.1));
        let (a, b) = (self.xyz[e.0 as usize], self.xyz[e.1 as usize]);
        let h = self.size_at(self.local_h(ts), &[0, 1, 2].map(|k| 0.5 * (a[k] + b[k])));
        let d = sub3(&b, &a);
        // an unsplit input segment whose facets are all single triangles is bounded as their
        // edges are: it is too long when no triangle on it meets the subfacet size bound (half
        // its length, the smallest circumradius of a triangle on it, above FAC_C alpha h);
        // once split, its pieces are sized as segments
        let whole = self.seg.get(&e).is_some_and(|&k| {
            let ch = &self.chains[k as usize];
            self.tri_chain[k as usize] && ch.len() == 2
        });
        let c = if whole { 2.0 * FAC_C } else { SEG_C };
        h > 0.0 && dot(&d, &d).sqrt() > c * self.opt.alpha * h
    }

    /// Boundary size: a subfacet whose circumradius exceeds FAC_C alpha h of its regions.
    fn subfacet_too_large(&self, f: [u32; 3]) -> bool {
        let Some(o) = self.cx.face_tets(&f) else { return false };
        let h = self.local_h(o.iter().copied());
        if !(h > 0.0) {
            return false;
        }
        let x = f.map(|v| self.xyz[v as usize]);
        let (a, b) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]));
        let n = cross(&a, &b);
        let nn = dot(&n, &n);
        let h = if self.size.is_some() {
            // the field at the subfacet's circumcentre (its centroid when degenerate)
            let c = if nn > 0.0 {
                let (la, lb) = (dot(&a, &a), dot(&b, &b));
                let u = cross(&n, &a);
                let v = cross(&b, &n);
                let w = [0, 1, 2].map(|k| (lb * u[k] + la * v[k]) / (2.0 * nn));
                [0, 1, 2].map(|k| x[0][k] + w[k])
            } else {
                [0, 1, 2].map(|k| (x[0][k] + x[1][k] + x[2][k]) / 3.0)
            };
            self.size_at(h, &c)
        } else {
            h
        };
        let cc = sub3(&a, &b);
        let (la, lb, lc) = (dot(&a, &a), dot(&b, &b), dot(&cc, &cc));
        let (u, v) = if la <= lb && la <= lc { (f[0], f[1]) } else if lb <= lc { (f[0], f[2]) } else { (f[1], f[2]) };
        // inside a small input angle the circumradius of a skinny subfacet is not its size:
        // half its longest edge is (the smallest circumradius a triangle with that edge has)
        let size = if self.spans_angle_below(u, v, ratio_cos(SUB_RATIO)) { la.max(lb).max(lc).sqrt() / 2.0 } else if nn > 0.0 {
            (la * lb * lc).sqrt() / (2.0 * nn.sqrt())
        } else {
            0.0
        };
        nn > 0.0 && size > FAC_C * self.opt.alpha * h
    }

    /// Facet quality: a subfacet whose radius-edge ratio (circumradius over its shortest
    /// edge) exceeds SUB_RATIO, when refinement has a ratio bound and none of its vertices
    /// is the apex of a small input angle. A skinny subfacet makes every tetrahedron on it
    /// a sliver or a needle that no interior move can repair.
    fn subfacet_skinny(&self, f: [u32; 3]) -> bool {
        if !(self.opt.ratio > 0.0) || f.iter().any(|&v| (v as usize) < self.small_apex.len() && self.small_apex[v as usize]) {
            return false;
        }
        let Some(o) = self.cx.face_tets(&f) else { return false };
        if !(self.local_h(o.iter().copied()) > 0.0) {
            return false;
        }
        let x = f.map(|v| self.xyz[v as usize]);
        let (a, b) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]));
        let n = cross(&a, &b);
        let nn = dot(&n, &n);
        let c = sub3(&a, &b);
        let (la, lb, lc) = (dot(&a, &a), dot(&b, &b), dot(&c, &c));
        if !(nn > 0.0) {
            return false;
        }
        let rc = (la * lb * lc).sqrt() / (2.0 * nn.sqrt());
        if !(rc > SUB_RATIO * la.min(lb).min(lc).sqrt()) {
            return false;
        }
        // small-angle rule (Miller, Pav and Walkington 2003): a skinny subfacet whose shortest
        // edge spans an input angle too small for any triangle to meet SUB_RATIO (its end points
        // on two segments that meet at an input vertex below that angle) is left
        let (u, v) = if la <= lb && la <= lc { (f[0], f[1]) } else if lb <= lc { (f[0], f[2]) } else { (f[1], f[2]) };
        !self.spans_angle_below(u, v, ratio_cos(SUB_RATIO))
    }

    /// The input segments a vertex lies on, as (end, end): a segment point's own, or every
    /// segment that ends at an input vertex.
    fn segments_at(&self, v: u32) -> Vec<(u32, u32)> {
        let n = self.g.input.len();
        if (v as usize) < n {
            return self.seg_ends[v as usize].iter().map(|&w| (v, w)).collect();
        }
        let sp = &self.g.s[v as usize - n];
        if sp.c == NONE && sp.b != NONE { vec![(sp.a, sp.b)] } else { Vec::new() }
    }

    /// Whether input segment chain c meets facet fi at a small angle: one end of c is a
    /// vertex of fi, c is not an edge of fi, and c leaves that vertex at less than 60 degrees
    /// to fi's plane (the bound of small_apex and of the facet-facet rule).
    fn seg_facet_small(&self, c: u32, fi: u32) -> bool {
        let ch = &self.chains[c as usize];
        let (a, b) = (ch[0], ch[ch.len() - 1]);
        let fv = &self.fverts[fi as usize];
        if self.fedges[fi as usize].binary_search(&ekey(a, b)).is_ok() {
            return false;
        }
        let [p, q, r] = self.frame[fi as usize].0.map(|v| self.xyz[v as usize]);
        let n = cross(&sub3(&q, &p), &sub3(&r, &p));
        let nl = dot(&n, &n).sqrt();
        [(a, b), (b, a)].iter().any(|&(z, o)| {
            if fv.binary_search(&z).is_err() {
                return false;
            }
            let u = sub3(&self.xyz[o as usize], &self.xyz[z as usize]);
            let ul = dot(&u, &u).sqrt();
            // sine of the angle to the plane below sin 60 degrees
            nl > 0.0 && ul > 0.0 && dot(&u, &n).abs() < 0.8660254037844387 * ul * nl
        })
    }

    /// The input segment chains a vertex lies on.
    fn chains_at(&self, w: u32) -> Vec<u32> {
        let mut out = Vec::new();
        for (p, q) in self.segments_at(w) {
            if let Some(l) = self.chain_of.get(&ekey(p, q)) {
                out.extend(l.iter().copied());
            }
        }
        out
    }

    /// The facets a vertex lies on (those of the subfacets around it).
    fn facets_at(&self, w: u32) -> Vec<u32> {
        let mut out = Vec::new();
        for &t in &self.cx.star[w as usize] {
            if !self.cx.alive[t as usize] {
                continue;
            }
            for i in 0..4 {
                let k = key(face(&self.cx.tets[t as usize], i));
                if k.contains(&w) {
                    if let Some(l) = self.sub.get(&k) {
                        out.extend(l.iter().copied());
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Segment-facet small-angle rule for a subfacet f encroached by w: w lies on a segment
    /// that meets f's facet at a small angle.
    fn seg_facet_exempt(&self, w: u32, f: &[u32; 3]) -> bool {
        self.chains_at(w).iter().any(|&c| self.sub[f].iter().any(|&fi| self.seg_facet_small(c, fi)))
    }

    /// Whether boundary vertex q lies on a triangle surface: an input vertex of one, or a
    /// segment or facet point whose input vertices all are.
    fn on_tri_surface(&self, q: u32) -> bool {
        let n = self.g.input.len();
        if (q as usize) < n {
            return self.tri_vertex[q as usize];
        }
        let sp = &self.g.s[q as usize - n];
        if sp.b == NONE {
            return false; // a volume point
        }
        [sp.a, sp.b, sp.c].iter().filter(|&&x| x != NONE).all(|&x| (x as usize) < n && self.tri_vertex[x as usize])
    }

    /// Whether u and v lie on two different input segments that meet at an input vertex
    /// z at an angle below the SPAN_COS angle (z the apex of a small input angle).
    fn spans_small_angle(&self, u: u32, v: u32) -> bool {
        self.spans_angle_below(u, v, SPAN_COS)
    }

    /// Whether u and v lie on two different input segments meeting at an input vertex z at
    /// an angle whose cosine is above cos_bound.
    fn spans_angle_below(&self, u: u32, v: u32, cos_bound: f64) -> bool {
        let (su, sv) = (self.segments_at(u), self.segments_at(v));
        su.iter().any(|&(p, q)| sv.iter().any(|&(r, s)| {
            if ekey(p, q) == ekey(r, s) {
                return false;
            }
            [p, q].iter().any(|&z| {
                if !(z == r || z == s) || !self.small_apex[z as usize] {
                    return false;
                }
                let (a, b) = (if p == z { q } else { p }, if r == z { s } else { r });
                let (da, db) = (sub3(&self.xyz[a as usize], &self.xyz[z as usize]), sub3(&self.xyz[b as usize], &self.xyz[z as usize]));
                dot(&da, &db) > cos_bound * dot(&da, &da).sqrt() * dot(&db, &db).sqrt()
            })
        }))
    }

    /// A vertex in the diametral ball of subsegment e, among the vertices of its tetrahedra.
    fn segment_encroacher(&mut self, e: (u32, u32)) -> Option<u32> {
        let around: Vec<u32> = self.cx.star[e.0 as usize].iter().copied()
            .filter(|&t| self.cx.alive[t as usize] && self.inside[t as usize] && self.cx.tets[t as usize].contains(&e.1))
            .collect();
        let m = self.g.view();
        around.iter().flat_map(|&t| self.cx.tets[t as usize]).filter(|&w| w != e.0 && w != e.1)
            .find(|&w| m.in_diametral_ball(m.from_id(w), m.from_id(e.0), m.from_id(e.1)))
    }

    /// Small-angle rule for subsegments: e is exempt when half its length is below `parent`.
    /// Called with half the insertion radius a rejected point would have had: a point in e's
    /// diametral ball lies within e's length of an endpoint, so with that endpoint visible its
    /// insertion radius is below e's length; the rule fires only where the endpoint is hidden
    /// behind a constraint, near a small input angle, where splitting e would cascade.
    fn segment_exempt_r(&self, e: (u32, u32), parent: f64) -> bool {
        let d = sub3(&self.xyz[e.1 as usize], &self.xyz[e.0 as usize]);
        dot(&d, &d).sqrt() / 2.0 < parent
    }

    /// A vertex in the equatorial ball of subfacet f, among the apexes of its tetrahedra.
    fn encroacher(&mut self, f: [u32; 3]) -> Option<u32> {
        let o = self.cx.face_tets(&f)?;
        let m = self.g.view();
        o.iter().filter(|&&t| t != NONE && self.inside[t as usize]).map(|&t| {
            *self.cx.tets[t as usize].iter().find(|x| !f.contains(x)).unwrap()
        }).find(|&w| m.equatorial_sign(m.from_id(w), m.from_id(f[0]), m.from_id(f[1]), m.from_id(f[2])) < 0)
    }

    /// Whether vertex w lies on a facet G that is none of subfacet f's facets and meets f's
    /// facet F at a dihedral angle below 60 degrees, measured at the line where their planes
    /// meet, between the half-plane of F holding f's centroid and the half-plane of G holding
    /// w. Such a vertex encroaches f only because the facets meet at a small angle; splitting
    /// f for it would grade the mesh towards their shared line without end, so f is left
    /// encroached (the triangulation is constrained and needs no conforming split).
    fn small_angle(&self, w: u32, f: &[u32; 3]) -> bool {
        let mine = &self.sub[f];
        let mut theirs: Vec<u32> = Vec::new();
        for &t in &self.cx.star[w as usize] {
            if !self.cx.alive[t as usize] {
                continue;
            }
            for i in 0..4 {
                let k = key(face(&self.cx.tets[t as usize], i));
                if let Some(l) = k.contains(&w).then(|| self.sub.get(&k)).flatten() {
                    if l.iter().any(|x| mine.contains(x)) {
                        return false;
                    }
                    theirs.extend(l.iter().copied());
                }
            }
        }
        self.angle_below_60(f, self.xyz[w as usize], &theirs)
    }

    fn angle_below_60(&self, f: &[u32; 3], pw: P3, theirs: &[u32]) -> bool {
        let mine = &self.sub[f];
        let plane = |fi: u32| -> (P3, f64) {
            let [a, b, c] = self.frame[fi as usize].0.map(|v| self.xyz[v as usize]);
            let n = cross(&sub3(&b, &a), &sub3(&c, &a));
            let l = dot(&n, &n).sqrt();
            let n = n.map(|x| x / l);
            (n, dot(&n, &a))
        };
        let x = f.map(|v| self.xyz[v as usize]);
        let cf: P3 = std::array::from_fn(|k| (x[0][k] + x[1][k] + x[2][k]) / 3.0);
        let (n1, d1) = plane(mine[0]);
        let mut theirs = theirs.to_vec();
        theirs.sort_unstable();
        theirs.dedup();
        theirs.iter().any(|&g| {
            let (n2, d2) = plane(g);
            let dir = cross(&n1, &n2);
            let dd = dot(&dir, &dir);
            if !(dd > 1e-12) {
                // planes parallel in doubles: two facets that share an input edge meet there at
                // a dihedral angle near 0 or 180 degrees (planes one rounding apart, as from
                // coordinates computed twice), and that edge is the line; with none, they do
                // not meet at a small angle
                return self.fedges[mine[0] as usize].iter()
                    .filter(|e| self.fedges[g as usize].binary_search(e).is_ok())
                    .any(|&(p, q)| {
                        let z = self.xyz[p as usize];
                        let h = sub3(&self.xyz[q as usize], &z);
                        let hh = dot(&h, &h);
                        let perp = |v: P3| -> P3 {
                            let s = dot(&v, &h) / hh;
                            std::array::from_fn(|k| v[k] - s * h[k])
                        };
                        let (uf, ug) = (perp(sub3(&cf, &z)), perp(sub3(&pw, &z)));
                        let (lf, lg) = (dot(&uf, &uf).sqrt(), dot(&ug, &ug).sqrt());
                        hh > 0.0 && lf > 0.0 && lg > 0.0 && dot(&uf, &ug) > 0.5 * lf * lg
                    });
            }
            let (a, b) = (cross(&n2, &dir), cross(&dir, &n1));
            let pl: P3 = std::array::from_fn(|k| (d1 * a[k] + d2 * b[k]) / dd);
            let perp = |v: P3| -> P3 {
                let s = dot(&v, &dir) / dd;
                std::array::from_fn(|k| v[k] - s * dir[k])
            };
            let (uf, ug) = (perp(sub3(&cf, &pl)), perp(sub3(&pw, &pl)));
            let (lf, lg) = (dot(&uf, &uf).sqrt(), dot(&ug, &ug).sqrt());
            lf > 0.0 && lg > 0.0 && dot(&uf, &ug) > 0.5 * lf * lg
        })
    }

    /// Small-angle rule for subfacets: a subfacet encroached by a vertex w is exempt when its
    /// split point's insertion radius (the subfacet's circumradius) would be below w's
    /// insertion radius over sqrt 2. That happens only where features meet at a small angle
    /// (below about 45 degrees), where splitting would cascade.
    fn subfacet_exempt(&self, f: [u32; 3], w: u32) -> bool {
        self.subfacet_exempt_r(f, self.rins[w as usize])
    }

    /// The same rule against a given parent insertion radius: f's circumradius x sqrt 2 below it.
    fn subfacet_exempt_r(&self, f: [u32; 3], parent: f64) -> bool {
        let x = f.map(|v| self.xyz[v as usize]);
        let (a, b) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]));
        let n = cross(&a, &b);
        let nn = dot(&n, &n);
        if !(nn > 0.0) {
            return false;
        }
        // circumradius of a triangle: |a||b||a-b| / (2 |a x b|)
        let c = sub3(&a, &b);
        let rc = (dot(&a, &a) * dot(&b, &b) * dot(&c, &c)).sqrt() / (2.0 * nn.sqrt());
        rc * std::f64::consts::SQRT_2 < parent
    }

    /// The error for a subfacet whose points met in doubles. Where they met next to the apex
    /// z of a small input angle (an input vertex of the subfacet or of its points' segments
    /// and facets, within a millionth of the coordinates' size), refinement split towards z
    /// without end until doubles ran out (a terrain wall meeting thin rows at 0.57 and 0.67
    /// degrees): the error names z and the smallest angle between its segments. It changes
    /// nothing else: this is the point where refinement failed before.
    fn degenerate_subfacet(&self, f: [u32; 3]) -> String {
        let n = self.g.input.len();
        let x = f.map(|v| self.xyz[v as usize]);
        let scale = x.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
        let mut cand: Vec<u32> = Vec::new();
        for &v in &f {
            if (v as usize) < n {
                cand.push(v);
            } else {
                let sp = &self.g.s[v as usize - n];
                cand.extend([sp.a, sp.b, sp.c].into_iter().filter(|&q| q != NONE));
            }
        }
        let near = cand.into_iter().filter(|&z| self.small_apex[z as usize]).map(|z| {
            let d = x.iter().map(|p| { let q = sub3(p, &self.xyz[z as usize]); dot(&q, &q).sqrt() }).fold(0.0f64, f64::max);
            (d, z)
        }).filter(|&(d, _)| d <= 1e-6 * scale).min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((d, z)) = near else {
            return format!("refinement: subfacet {f:?} is degenerate in doubles");
        };
        let pz = self.xyz[z as usize];
        let ends = &self.seg_ends[z as usize];
        let mut angle = f64::INFINITY;
        for i in 0..ends.len() {
            for j in i + 1..ends.len() {
                let (a, b) = (sub3(&self.xyz[ends[i] as usize], &pz), sub3(&self.xyz[ends[j] as usize], &pz));
                let c = dot(&a, &b) / (dot(&a, &a).sqrt() * dot(&b, &b).sqrt());
                angle = angle.min(c.clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        format!("refinement: points split towards input vertex {z}, the apex of a small input angle (its segments meet \
                 at {angle:.3} degrees at the least), met in doubles within {d:.1e} of it (subfacet {f:?} is degenerate \
                 in doubles); widen the angles at that vertex or join its segments in one facet")
    }

    fn new_point(&mut self, sp: SPoint) -> u32 {
        let id = self.g.push(sp);
        let m = self.g.view();
        self.xyz.push(m.rounded(m.from_id(id)));
        self.rins.push(f64::INFINITY);
        self.cx.star.push(Vec::new());
        id
    }

    fn drop_point(&mut self, id: u32) {
        debug_assert_eq!(id as usize, self.xyz.len() - 1);
        self.g.pop_s();
        self.xyz.pop();
        self.rins.pop();
        self.cx.star.pop();
    }

    /// The 2D cavity of a point p on a facet: the subfacets of the facets of `start`
    /// (subfacets containing p) whose circumcircles contain p strictly (p is in their
    /// plane, so this is the exact equatorial-ball test), reached across subfacet edges
    /// that are not subsegments.
    fn plane_cavity(&mut self, p: u32, start: &[[u32; 3]]) -> Vec<[u32; 3]> {
        let mut set: Vec<[u32; 3]> = start.to_vec();
        set.sort_unstable();
        set.dedup();
        let mut i = 0;
        while i < set.len() {
            let f = set[i];
            let fl = self.sub[&f].clone();
            for j in 0..3 {
                let (x, y) = (f[j], f[(j + 1) % 3]);
                if self.seg.contains_key(&ekey(x, y)) {
                    continue;
                }
                let cand: Vec<[u32; 3]> = self.cx.star[x as usize].iter().filter(|&&t| self.cx.alive[t as usize])
                    .flat_map(|&t| (0..4).map(move |k| (t, k)))
                    .map(|(t, k)| key(face(&self.cx.tets[t as usize], k)))
                    .filter(|k| *k != f && k.contains(&x) && k.contains(&y) && self.sub.get(k).is_some_and(|l| *l == fl))
                    .collect();
                for k in cand {
                    if set.contains(&k) || self.orient([k[0], k[1], k[2], p]) != 0 {
                        continue;
                    }
                    let m = self.g.view();
                    if m.equatorial_sign(m.from_id(p), m.from_id(k[0]), m.from_id(k[1]), m.from_id(k[2])) < 0 {
                        set.push(k);
                    }
                }
            }
            i += 1;
        }
        set
    }

    /// The cavity of point p seeded by `seeds` (tetrahedra containing p in their
    /// closure): tetrahedra whose circumspheres contain p, reached across faces that are
    /// not subfacets, or across the subfacets of `plane` (p's 2D cavity).
    fn cavity(&mut self, p: u32, seeds: &[u32], plane: &[[u32; 3]]) -> Vec<u32> {
        let mut marks = std::mem::take(&mut self.marks);
        marks.begin(self.cx.tets.len());
        let list = self.cavity_with(&mut marks, p, seeds, plane);
        self.marks = marks;
        #[cfg(test)]
        self.check_cavity(p, seeds, plane, &list);
        list
    }

    /// The four sides of tetrahedron t.
    fn sides(&self, t: u32, plane: &[[u32; 3]]) -> [Side; 4] {
        let v = self.cx.tets[t as usize];
        std::array::from_fn(|i| {
            let f = face(&v, i);
            let k = key(f);
            Side { f, u: self.cx.neighbor(t, &k), sub: self.sub.contains_key(&k), plane: plane.contains(&k), o: None }
        })
    }

    /// The sign of p against the side, computed once.
    fn side_sign(&mut self, s: &mut Side, p: u32) -> i8 {
        *s.o.get_or_insert_with(|| self.orient([s.f[0], s.f[1], s.f[2], p]))
    }

    fn cavity_with(&mut self, marks: &mut Marks, p: u32, seeds: &[u32], plane: &[[u32; 3]]) -> Vec<u32> {
        // the tetrahedra on both sides of every subfacet the 2D cavity replaces belong to the
        // cavity whether or not the search below reaches them
        let mut all: Vec<u32> = seeds.to_vec();
        for k in plane {
            if let Some(o) = self.cx.face_tets(k) {
                all.extend(o.iter().copied().filter(|&t| t != NONE && self.inside[t as usize]));
            }
        }
        for s in all {
            if marks.slot(s).is_none() {
                marks.take(s, self.sides(s, plane));
            }
        }
        // the seeds are the first of the list
        let n_seeds = marks.list.len();
        let mut stack: Vec<usize> = (0..n_seeds).collect();
        while let Some(at) = stack.pop() {
            if marks.list.len() > self.cav_limit {
                return marks.list.clone();
            }
            for i in 0..4 {
                let u = marks.sides[at][i].u;
                if u == NONE || marks.slot(u).is_some() {
                    continue;
                }
                let take = if marks.sides[at][i].sub {
                    marks.sides[at][i].plane
                } else {
                    // only across a face that p sees from t's side: the cavity grows away from
                    // p and never around a constraint's edge to its far side
                    !marks.is_out(u) && self.side_sign(&mut marks.sides[at][i], p) >= 0 && {
                        let w = self.cx.tets[u as usize];
                        let holds = self.g.insphere_sos([w[0], w[1], w[2], w[3], p]) > 0;
                        if !holds {
                            marks.set_out(u);
                        }
                        holds
                    }
                };
                if take {
                    stack.push(marks.list.len());
                    marks.take(u, self.sides(u, plane));
                }
            }
        }
        // Star-shaped from p: a boundary face that p does not see strictly (p in its plane,
        // e.g. on its circumcircle with the perturbation leaving it outside) would make a
        // flat or inverted tetrahedron. Grow the cavity across such faces while they are not
        // constraints; the insertion still checks every new tetrahedron.
        for _ in 0..64 {
            let before = marks.list.len();
            for at in 0..before {
                for i in 0..4 {
                    let s = &marks.sides[at][i];
                    let u = s.u;
                    if u == NONE || s.plane || s.sub || marks.slot(u).is_some() || s.f.contains(&p) {
                        continue;
                    }
                    if self.side_sign(&mut marks.sides[at][i], p) <= 0 {
                        marks.take(u, self.sides(u, plane));
                    }
                }
            }
            if marks.list.len() == before {
                break;
            }
        }
        // Not around a constraint: where the cavity holds both sides of a subfacet outside
        // the 2D cavity, the side p does not lie on is hidden from p by that subfacet; drop it
        // and keep what the seeds still reach without it
        loop {
            let mut hidden: Vec<usize> = Vec::new();
            for at in n_seeds..marks.list.len() {
                if !marks.within[at] {
                    continue;
                }
                for i in 0..4 {
                    let s = &marks.sides[at][i];
                    if !s.sub || s.plane || !marks.holds(s.u) {
                        continue;
                    }
                    // f is wound inward for t: p strictly on the other side means t is hidden;
                    // p in f's plane (a coplanar subfacet across a subsegment, outside the 2D
                    // cavity) means both sides stay as they are
                    if self.side_sign(&mut marks.sides[at][i], p) <= 0 {
                        hidden.push(at);
                    }
                }
            }
            if hidden.is_empty() {
                break;
            }
            for at in hidden {
                marks.within[at] = false;
            }
            let mut keep = vec![false; marks.list.len()];
            let mut st: Vec<usize> = (0..n_seeds).collect();
            keep[..n_seeds].fill(true);
            while let Some(at) = st.pop() {
                for s in &marks.sides[at] {
                    if (s.sub && !s.plane) || !marks.holds(s.u) {
                        continue;
                    }
                    let j = marks.slot(s.u).unwrap();
                    if !keep[j] {
                        keep[j] = true;
                        st.push(j);
                    }
                }
            }
            marks.within = keep;
        }
        // ... and shrink it where it cannot grow: a tetrahedron (not a seed, which holds p)
        // with a boundary face p does not see strictly leaves the cavity (e.g. p on the
        // hull's plane, beyond a coplanar hull face); repeat, since that exposes its other
        // faces. What remains is star-shaped from p unless a seed is blocked, which the
        // insertion then refuses.
        // tetrahedra on the subfacets the 2D cavity replaces stay (they are among the seeds):
        // dropping one would leave its old face open on that side of the facet
        loop {
            let mut drop: Vec<usize> = Vec::new();
            for at in n_seeds..marks.list.len() {
                if !marks.within[at] {
                    continue;
                }
                for i in 0..4 {
                    let s = &marks.sides[at][i];
                    if s.plane || marks.holds(s.u) || s.f.contains(&p) {
                        continue;
                    }
                    // after the growth above, only hull faces, constraints and faces of
                    // tetrahedra this loop removed can be left unseen
                    if self.side_sign(&mut marks.sides[at][i], p) <= 0 {
                        drop.push(at);
                        break;
                    }
                }
            }
            if drop.is_empty() {
                break;
            }
            for at in drop {
                marks.within[at] = false;
            }
        }
        let mut list: Vec<u32> = marks.list.iter().zip(&marks.within).filter_map(|(&t, &w)| w.then_some(t)).collect();
        list.sort_unstable();
        list
    }

    /// Inserts p into its minimal cavity, when the Delaunay one is not star-shaped: the
    /// tetrahedra whose closed region holds p (found from `seeds`, which do), with the
    /// subfacets among their faces that p lies on as the 2D cavity. Every boundary face of
    /// that cavity is then seen by p (a face through p is shared by two of its tetrahedra,
    /// or is a hull face p splits), so the cone is valid; it is not Delaunay there, which
    /// later splits and flips may improve.
    fn insert_minimal(&mut self, p: u32, seeds: &[u32]) -> Result<bool, String> {
        self.stats.minimal += 1;
        let holds = |st: &mut Self, t: u32| {
            let v = st.cx.tets[t as usize];
            (0..4).all(|i| {
                let f = face(&v, i);
                st.orient([f[0], f[1], f[2], p]) >= 0
            })
        };
        let mut inc: std::collections::HashSet<u32> = std::collections::HashSet::new();
        let mut stack: Vec<u32> = Vec::new();
        for &s in seeds {
            if self.cx.alive[s as usize] && holds(self, s) && inc.insert(s) {
                stack.push(s);
            }
        }
        while let Some(t) = stack.pop() {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let f = face(&v, i);
                if self.orient([f[0], f[1], f[2], p]) != 0 {
                    continue; // p is not on this face: its neighbour does not hold p
                }
                let u = self.cx.neighbor(t, &key(f));
                if u != NONE && !inc.contains(&u) && holds(self, u) {
                    inc.insert(u);
                    stack.push(u);
                }
            }
        }
        let mut cav: Vec<u32> = inc.iter().copied().collect();
        cav.sort_unstable();
        let mut plane: Vec<[u32; 3]> = Vec::new();
        for &t in &cav {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let f = face(&v, i);
                let k = key(f);
                if self.sub.contains_key(&k) && !plane.contains(&k) && self.orient([f[0], f[1], f[2], p]) == 0 {
                    plane.push(k);
                }
            }
        }
        plane.sort_unstable();
        self.insert(p, &cav, &plane)
    }

    /// The first (lowest) subsegment on the boundary of the cavity just found by `cavity` whose
    /// diametral ball holds p.
    fn encroached_segment(&self, p: u32) -> Option<(u32, u32)> {
        let mut es: Vec<(u32, u32)> = self.marks.boundary()
            .flat_map(|s| [ekey(s.f[0], s.f[1]), ekey(s.f[1], s.f[2]), ekey(s.f[2], s.f[0])])
            .filter(|e| self.seg.contains_key(e)).collect();
        es.sort_unstable();
        es.dedup();
        let m = self.g.view();
        es.into_iter().find(|e| m.in_diametral_ball(m.from_id(p), m.from_id(e.0), m.from_id(e.1)))
    }

    /// The subfacets that p encroaches in the cavity just found by `cavity`: those on its
    /// boundary whose equatorial balls hold p, and those with the cavity on both sides, which p
    /// would swallow.
    fn encroached_subfacets(&self, p: u32) -> Vec<[u32; 3]> {
        let m = self.g.view();
        let c = &self.marks;
        let mut fs: Vec<[u32; 3]> = c.sides.iter().zip(&c.within).filter(|(_, w)| **w).flat_map(|(s, _)| s)
            .filter(|s| s.sub).map(|s| (key(s.f), s.u))
            .filter(|(k, u)| c.holds(*u) || m.equatorial_sign(m.from_id(p), m.from_id(k[0]), m.from_id(k[1]), m.from_id(k[2])) < 0)
            .map(|(k, _)| k).collect();
        fs.sort_unstable();
        fs.dedup();
        fs
    }

    /// The place of a point among those where volume points were lost.
    fn place_of(&self, x: &P3) -> [i64; 3] {
        x.map(|c| (c / self.place).round() as i64)
    }

    /// Notes the volume points that the cavity `cav` of p holds and no new tetrahedron has, and
    /// whether p itself is put back where one was lost.
    fn note_lost(&mut self, p: u32, cav: &[u32], new: &[([u32; 4], (bool, f64))]) {
        let n = self.g.input.len();
        let volume = |st: &Self, v: u32| v as usize >= n && st.g.s[v as usize - n].kind() == crate::mixed::Kind::Volume;
        if !self.lost.is_empty() && volume(self, p) {
            let k = self.place_of(&self.xyz[p as usize]);
            if let Some(c) = self.lost.get_mut(&k) {
                c.0 += 1;
                self.stats.most_put_back = self.stats.most_put_back.max(c.0);
            }
        }
        let mut old: Vec<u32> = cav.iter().flat_map(|&t| self.cx.tets[t as usize]).filter(|&v| v != p && volume(self, v)).collect();
        if old.is_empty() {
            return;
        }
        old.sort_unstable();
        old.dedup();
        old.retain(|v| !new.iter().any(|(t, _)| t.contains(v)));
        for v in old {
            self.stats.lost_points += 1;
            let k = self.place_of(&self.xyz[v as usize]);
            self.lost.entry(k).or_insert((0, 0));
        }
    }

    /// Whether a volume point has been put back at p's place PUT_BACK_MAX times; `beside` is a
    /// tetrahedron there. Err past PUT_BACK_ASKS.
    fn put_back_enough(&mut self, p: u32, beside: u32) -> Result<bool, String> {
        if self.lost.is_empty() {
            return Ok(false);
        }
        let x = self.xyz[p as usize];
        let k = self.place_of(&x);
        let Some(c) = self.lost.get_mut(&k) else { return Ok(false) };
        if c.0 < PUT_BACK_MAX {
            return Ok(false);
        }
        c.1 += 1;
        self.stats.put_back_skips += 1;
        if c.1 < PUT_BACK_ASKS {
            return Ok(true);
        }
        let v = self.cx.tets[beside as usize];
        let mut facets: Vec<u32> = v.iter().flat_map(|&w| self.cx.star[w as usize].iter().copied())
            .filter(|&t| self.cx.alive[t as usize]).flat_map(|t| { let w = self.cx.tets[t as usize]; (0..4).map(move |i| key(face(&w, i))) })
            .filter_map(|k| self.sub.get(&k).map(|l| l[0])).collect();
        facets.sort_unstable();
        facets.dedup();
        facets.truncate(8);
        Err(format!("refinement: the same point, near ({}, {}, {}), is asked for without end; the input facets beside it: {facets:?}",
                    x[0], x[1], x[2]))
    }

    /// Replaces the cavity by the tetrahedra joining p to its boundary faces, and the
    /// 2D cavity `plane` by the triangles joining p to its boundary edges. Returns false,
    /// changing nothing, when a new tetrahedron would not be positive.
    fn insert(&mut self, p: u32, cav: &[u32], plane: &[[u32; 3]]) -> Result<bool, String> {
        let set: std::collections::HashSet<u32> = cav.iter().copied().collect();
        let mut new = Vec::new();
        let mut touched: Vec<[u32; 3]> = Vec::new();
        for &t in cav {
            let v = self.cx.tets[t as usize];
            let label = (self.inside[t as usize], self.hsz[t as usize]);
            for i in 0..4 {
                let f = face(&v, i);
                let k = key(f);
                if plane.contains(&k) {
                    continue;
                }
                if self.sub.contains_key(&k) {
                    touched.push(k);
                }
                let u = self.cx.neighbor(t, &k);
                if u != NONE && set.contains(&u) {
                    continue;
                }
                if f.contains(&p) {
                    continue;
                }
                let tet = [f[0], f[1], f[2], p];
                let o = self.orient(tet);
                if o == 0 && u == NONE && (0..3).any(|j| self.g.collinear(f[j], f[(j + 1) % 3], p)) {
                    // a hull face with p on one of its edges (the subsegment p splits): p splits
                    // it into two hull faces, which are faces of the tetrahedra joining p to the
                    // neighbouring boundary faces; it is not joined to p itself
                    continue;
                }
                if o <= 0 {
                    return Ok(false);
                }
                new.push((tet, label));
            }
        }
        // Before changing anything: every boundary edge (x, y) of the 2D cavity that is not
        // collinear with p must become a face [x, y, p] of a new tetrahedron, or the split
        // subfacets would not be faces. Refuse (changing nothing) if one does not, so that the
        // caller can fall back to the minimal cavity.
        {
            let made: std::collections::HashSet<[u32; 3]> = new.iter()
                .flat_map(|(tet, _): &([u32; 4], (bool, f64))| (0..4).map(move |i| key(face(tet, i))))
                .filter(|k| k.contains(&p)).collect();
            let mut ec: HashMap<(u32, u32), u32> = HashMap::new();
            for k in plane {
                for j in 0..3 {
                    *ec.entry(ekey(k[j], k[(j + 1) % 3])).or_default() += 1;
                }
            }
            let mut bad: Vec<(u32, u32)> = ec.into_iter().filter(|(_, c)| *c == 1).map(|(e, _)| e)
                .filter(|e| !made.contains(&key([e.0, e.1, p]))).collect();
            bad.retain(|e| !self.g.collinear(e.0, e.1, p));
            // a constraint the cavity would swallow: a subfacet outside the 2D cavity with
            // tetrahedra of the cavity on both sides (the cavity can reach its other side
            // around the facet's edge), or a subsegment that is no edge of a new tetrahedron
            // and that p does not split
            let swallowed_face = cav.iter().any(|&t| {
                let v = self.cx.tets[t as usize];
                (0..4).any(|i| {
                    let k = key(face(&v, i));
                    if !self.sub.contains_key(&k) || plane.contains(&k) {
                        return false;
                    }
                    let u = self.cx.neighbor(t, &k);
                    u != NONE && set.contains(&u)
                })
            });
            let new_edges: std::collections::HashSet<(u32, u32)> = new.iter()
                .flat_map(|(tet, _): &([u32; 4], (bool, f64))| (0..4).flat_map(move |k| (k + 1..4).map(move |l| ekey(tet[k], tet[l]))))
                .collect();
            let swallowed_edge = cav.iter().any(|&t| {
                let v = self.cx.tets[t as usize];
                (0..4).any(|k| (k + 1..4).any(|l| {
                    let e = ekey(v[k], v[l]);
                    self.seg.contains_key(&e) && !new_edges.contains(&e) && !self.g.collinear(e.0, e.1, p)
                }))
            });
            // every tetrahedron on a subfacet the 2D cavity replaces must be in the cavity,
            // or its old face would be left open (the cavity shrank on one side of the facet)
            let one_sided = plane.iter().any(|k| self.cx.face_tets(k).is_some_and(|o| o.iter().any(|&t| t != NONE && self.inside[t as usize] && !set.contains(&t))));
            if swallowed_face || swallowed_edge || one_sided {
                return Ok(false);
            }
            if !bad.is_empty() {
                return Ok(false);
            }
        }
        let split_faces: Vec<([u32; 3], Vec<u32>)> = plane.iter().map(|k| (*k, self.sub[k].clone())).collect();
        self.note_lost(p, cav, &new);
        for &t in cav {
            self.cx.remove(t);
        }
        // p's insertion radius: its distance to the nearest vertex it is joined to
        let pp = self.xyz[p as usize];
        self.rins[p as usize] = new.iter().flat_map(|(tet, _)| tet.iter().copied()).filter(|&v| v != p)
            .map(|v| dot(&sub3(&self.xyz[v as usize], &pp), &sub3(&self.xyz[v as usize], &pp)).sqrt())
            .fold(f64::INFINITY, f64::min);
        let mut added = Vec::with_capacity(new.len());
        for (tet, label) in new {
            let id = self.cx.add(tet);
            if id as usize >= self.inside.len() {
                self.inside.resize(id as usize + 1, false);
                self.hsz.resize(id as usize + 1, 0.0);
            }
            self.inside[id as usize] = label.0;
            self.hsz[id as usize] = label.1;
            added.push(id);
        }
        // subsegments containing p: the S point's segment piece
        let edges: Vec<(u32, u32)> = split_faces.iter()
            .flat_map(|(k, _)| [(k[0], k[1]), (k[1], k[2]), (k[0], k[2])])
            .map(|(a, b)| ekey(a, b)).filter(|e| self.seg.contains_key(e)).collect();
        for e in edges {
            if self.g.collinear(e.0, e.1, p) {
                if let Some(c) = self.seg.remove(&e) {
                    let chain = &mut self.chains[c as usize];
                    let i = chain.windows(2).position(|w| ekey(w[0], w[1]) == e).unwrap();
                    chain.insert(i + 1, p);
                    for e2 in [ekey(e.0, p), ekey(p, e.1)] {
                        self.seg.insert(e2, c);
                        self.segq.push_back(e2);
                    }
                }
            }
        }
        // a lone subsegment (no subfacet through it) containing p
        if self.g.s[(p as usize) - self.g.input.len()].kind() == crate::mixed::Kind::Segment {
            let sp = self.g.s[(p as usize) - self.g.input.len()];
            // a chain is ordered along its segment, so only the pieces around p's position on
            // it (found by bisection in doubles, with LONE_WINDOW pieces each side for
            // rounding) can hold p; scanning every piece made each insertion linear in the
            // chain's length
            let xp = self.xyz[p as usize];
            let lone: Vec<(u32, u32)> = self.chain_of.get(&ekey(sp.a, sp.b)).into_iter().flatten()
                .flat_map(|&c| {
                    let ch = &self.chains[c as usize];
                    let x0 = self.xyz[ch[0] as usize];
                    let d = sub3(&self.xyz[ch[ch.len() - 1] as usize], &x0);
                    let t = |x: &P3| dot(&sub3(x, &x0), &d);
                    let tp = t(&xp);
                    let i = ch.partition_point(|&v| t(&self.xyz[v as usize]) <= tp);
                    let (lo, hi) = (i.saturating_sub(LONE_WINDOW + 1), (i + LONE_WINDOW).min(ch.len() - 1));
                    ch[lo..=hi].windows(2).map(|w| ekey(w[0], w[1])).collect::<Vec<_>>()
                })
                .filter(|e| self.seg.contains_key(e) && e.0 != p && e.1 != p).collect();
            for e in lone {
                if self.g.collinear(e.0, e.1, p) && self.g.view().dot_sign(self.pt(p), self.pt(e.0), self.pt(e.1)) < 0 {
                    let c = self.seg.remove(&e).unwrap();
                    let chain = &mut self.chains[c as usize];
                    let i = chain.windows(2).position(|w| ekey(w[0], w[1]) == e).unwrap();
                    chain.insert(i + 1, p);
                    for e2 in [ekey(e.0, p), ekey(p, e.1)] {
                        self.seg.insert(e2, c);
                        self.segq.push_back(e2);
                    }
                }
            }
        }
        // the 2D cavity: its boundary edges joined to p, per facet list
        let mut ecount: HashMap<(u32, u32), (u32, Vec<u32>)> = HashMap::new();
        for (k, fl) in &split_faces {
            self.sub.remove(k);
            for j in 0..3 {
                let e = ekey(k[j], k[(j + 1) % 3]);
                ecount.entry(e).or_insert((0, fl.clone())).0 += 1;
            }
        }
        let mut bnd: Vec<((u32, u32), Vec<u32>)> = ecount.into_iter().filter(|(_, (c, _))| *c == 1)
            .map(|(e, (_, fl))| (e, fl)).collect();
        bnd.sort_unstable();
        for ((x, y), fl) in bnd {
            if self.g.collinear(x, y, p) {
                continue;
            }
            let nk = key([x, y, p]);
            if !self.cx.has_face(&nk) {
                return Err(format!("refinement: the split subfacet {nk:?} is not a face"));
            }
            self.sub.insert(nk, fl);
            self.subq.push_back(nk);
        }
        for k in touched {
            self.subq.push_back(k);
        }
        let added = self.lawson(added);
        for id in added {
            let v = self.cx.tets[id as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                for j in 0..3 {
                    let e = ekey(k[j], k[(j + 1) % 3]);
                    if self.seg.contains_key(&e) {
                        self.segq.push_back(e);
                    }
                }
                if self.sub.contains_key(&k) {
                    self.subq.push_back(k);
                }
            }
            self.queue_tet(id);
        }
        if self.g.s.len() > self.opt.max_points {
            let s = &self.stats;
            return Err(format!("refinement inserted more than {} points (segment {}, facet {}, volume {}; rejected {}, \
                                minimal cavities {}, exempt subsegments {}, exempt subfacets {})", self.opt.max_points,
                               s.segment_points, s.facet_points, s.volume_points, s.rejected, s.minimal, s.exempt,
                               s.exempt_faces));
        }
        Ok(true)
    }

    /// True when some edge among `vs` is shorter than State::floor.
    fn below_floor(&self, vs: &[u32]) -> bool {
        (0..vs.len()).any(|a| (a + 1..vs.len()).any(|b| {
            let d = sub3(&self.xyz[vs[a] as usize], &self.xyz[vs[b] as usize]);
            dot(&d, &d).sqrt() < self.floor
        }))
    }

    fn split_segment(&mut self, e: (u32, u32)) -> Result<(), String> {
        if self.below_floor(&[e.0, e.1]) {
            self.stats.floor_skips += 1;
            return Ok(());
        }
        if self.locked_edge.contains(&e) {
            // an edge of a locked (curved) facet: a point on it would lie off the surface
            self.stats.exempt += 1;
            return Ok(());
        }
        let c = self.seg[&e];
        let chain = &self.chains[c as usize];
        let (a, b) = (chain[0], chain[chain.len() - 1]);
        let t_of = |v: u32, st: &Self| -> f64 {
            if v == a { 0.0 } else if v == b { 1.0 } else { st.g.s[v as usize - st.g.input.len()].t }
        };
        let (tu, tv) = (t_of(e.0, self), t_of(e.1, self));
        let mut tm = tu + (tv - tu) / 2.0;
        // concentric shells (Ruppert 1995; Shewchuk 2002, section 4): a subsegment with exactly
        // one input endpoint splits at a power-of-two distance from that endpoint, between a
        // third and two thirds of its length, so that subsegments meeting at a small input angle
        // split at equal radii and stop encroaching each other
        let apex = |v: u32| (v == a || v == b) && self.small_apex[v as usize];
        let (ia, ib) = (apex(e.0), apex(e.1));
        if ia != ib {
            let d = sub3(&self.xyz[b as usize], &self.xyz[a as usize]);
            let len = dot(&d, &d).sqrt();
            let (t0, t1) = if ia { (tu, tv) } else { (tv, tu) };
            let piece = (t1 - t0).abs() * len;
            if len > 0.0 && piece > 0.0 {
                // the power of two in [piece/3, 2 piece/3), which always exists (rounding the
                // midpoint's exponent can land outside that window; the midpoint split then left
                // pieces at unequal radii around a fan of segments, which encroached each other
                // until their points met in doubles)
                let r = 2f64.powf((piece / 3.0).log2().ceil());
                let tr = t0 + (t1 - t0).signum() * r / len;
                if (tr - t0).abs() > (t1 - t0).abs() / 3.0 && (tr - t0).abs() < 2.0 * (t1 - t0).abs() / 3.0 {
                    tm = tr;
                }
            }
        }
        if !(tm > tu.min(tv) && tm < tu.max(tv)) {
            // a subsegment that doubles cannot split (a cascade at a small input angle): left as
            // it is and counted
            self.stats.exempt += 1;
            return Ok(());
        }
        let p = self.new_point(SPoint::seg(a, b, tm));
        let seeds: Vec<u32> = self.cx.star[e.0 as usize].iter().copied()
            .filter(|&t| self.cx.alive[t as usize] && self.cx.tets[t as usize].contains(&e.1)).collect();
        let start: Vec<[u32; 3]> = seeds.iter().flat_map(|&t| (0..4).map(move |i| (t, i)))
            .map(|(t, i)| key(face(&self.cx.tets[t as usize], i)))
            .filter(|k| k.contains(&e.0) && k.contains(&e.1) && self.sub.contains_key(k)).collect();
        let plane = self.plane_cavity(p, &start);
        let cav = self.cavity(p, &seeds, &plane);
        if !self.insert(p, &cav, &plane)? && !self.insert_minimal(p, &seeds)? {
            self.drop_point(p);
            return Err(format!("refinement: the cavity of segment point {p} is not star-shaped"));
        }
        self.stats.segment_points += 1;
        Ok(())
    }

    /// Splits subfacet f at its circumcentre, or what that point encroaches. A subfacet
    /// already being split further up this chain (two facets whose circumcentres encroach
    /// each other) is left as it is and counted, so the chain ends.
    fn split_subfacet(&mut self, f: [u32; 3]) -> Result<(), String> {
        if self.below_floor(&f) {
            self.stats.floor_skips += 1;
            return Ok(());
        }
        if self.splitting.contains(&f) || self.splitting.len() >= 64 {
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        self.splitting.push(f);
        let r = self.split_subfacet_at(f);
        self.splitting.pop();
        r
    }

    fn split_subfacet_at(&mut self, f: [u32; 3]) -> Result<(), String> {
        self.split_facet_toward(f, None)
    }

    /// Splits subfacet f's facet at f's circumcentre or, with a target (q, gap), at q's
    /// projection on the facet's plane when no vertex of the subfacet holding it is nearer
    /// than gap.
    fn split_facet_toward(&mut self, f: [u32; 3], target: Option<(P3, f64)>) -> Result<(), String> {
        if self.sub[&f].iter().any(|&fi| self.locked_facet[fi as usize]) {
            // a subfacet of a locked (curved) facet is never split
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        let fi = self.sub[&f][0];
        let ([a, b, c], _axis) = self.frame[fi as usize];
        let x = f.map(|v| self.xyz[v as usize]);
        // circumcentre of the triangle in its plane
        let (u, w) = (sub3(&x[1], &x[0]), sub3(&x[2], &x[0]));
        let nrm = cross(&u, &w);
        let nn = dot(&nrm, &nrm);
        if nn == 0.0 {
            return Err(self.degenerate_subfacet(f));
        }
        let (wn, nu) = (cross(&w, &nrm), cross(&nrm, &u));
        let o: P3 = std::array::from_fn(|k| x[0][k] + (dot(&u, &u) * wn[k] + dot(&w, &w) * nu[k]) / (2.0 * nn));
        // a target's coordinates: the least-squares frame below projects them on the plane
        let o: P3 = target.map(|q| q.0).unwrap_or(o);
        // the circumcentre as a + s (b - a) + r (c - a), least squares in doubles
        let (pa, pb, pc) = (self.xyz[a as usize], self.xyz[b as usize], self.xyz[c as usize]);
        let (e1, e2, d) = (sub3(&pb, &pa), sub3(&pc, &pa), sub3(&o, &pa));
        let (g11, g12, g22) = (dot(&e1, &e1), dot(&e1, &e2), dot(&e2, &e2));
        let (r1, r2) = (dot(&e1, &d), dot(&e2, &d));
        let det = g11 * g22 - g12 * g12;
        let (s, r) = ((r1 * g22 - r2 * g12) / det, (g11 * r2 - g12 * r1) / det);
        if !(s.is_finite() && r.is_finite()) {
            return Err(format!("refinement: no frame for facet {fi}"));
        }
        let p = self.new_point(SPoint::fac(a, b, c, s, r));
        // walk across the facet's subfacets to the one holding p
        let mut cur = f;
        let mut steps = 0;
        loop {
            steps += 1;
            if steps > 10_000 {
                self.drop_point(p);
                return Err("refinement: the walk on a facet did not end".into());
            }
            if self.in_closed_face(cur, fi, p) {
                break;
            }
            let axis = self.frame[fi as usize].1;
            let s0 = self.proj(axis, cur[0], cur[1], cur[2]);
            let j = (0..3).find(|&j| self.proj(axis, cur[j], cur[(j + 1) % 3], p) * s0 < 0).unwrap();
            let (ex, ey) = (cur[j], cur[(j + 1) % 3]);
            if self.seg.contains_key(&ekey(ex, ey)) {
                // beyond a subsegment of the facet: split the subsegment instead if p
                // encroaches it; otherwise f's circumcentre lies outside the facet past a
                // subsegment it does not encroach (the facet's triangulation is constrained,
                // not Delaunay), and splitting that subsegment would not change f: leave f
                let (ex, ey) = ekey(ex, ey);
                let enc = {
                    let m = self.g.view();
                    m.in_diametral_ball(m.from_id(p), m.from_id(ex), m.from_id(ey))
                };
                // ... or the subsegment is longer than f's circumradius, so splitting it still
                // refines at f's scale (a halving cascade towards a corner never does)
                let d = sub3(&self.xyz[ey as usize], &self.xyz[ex as usize]);
                let rc = dot(&sub3(&o, &x[0]), &sub3(&o, &x[0])).sqrt();
                let enc = enc || dot(&d, &d).sqrt() > rc;
                self.drop_point(p);
                self.stats.rejected += 1;
                if enc {
                    return self.split_segment((ex, ey));
                }
                self.stats.exempt_faces += 1;
                return Ok(());
            }
            let next = self.cx.star[ex as usize].iter().filter(|&&t| self.cx.alive[t as usize])
                .flat_map(|&t| (0..4).map(move |i| (t, i)))
                .map(|(t, i)| key(face(&self.cx.tets[t as usize], i)))
                .find(|k| *k != cur && k.contains(&ex) && k.contains(&ey) && self.sub.get(k).is_some_and(|l| l.contains(&fi)));
            match next {
                Some(k) => cur = k,
                None => {
                    self.drop_point(p);
                    return Err(format!("refinement: facet {fi} has no subfacet across {ex}-{ey}"));
                }
            }
        }
        if let Some((_, gap)) = target {
            let pp = self.xyz[p as usize];
            if cur.iter().any(|&v| { let d = sub3(&self.xyz[v as usize], &pp); dot(&d, &d) < gap * gap }) {
                self.drop_point(p);
                self.stats.exempt_faces += 1;
                return Ok(());
            }
        }
        let pp = self.xyz[p as usize];
        let rc = dot(&sub3(&o, &x[0]), &sub3(&o, &x[0])).sqrt();
        let same = |v: &u32| { let d = sub3(&self.xyz[*v as usize], &pp); dot(&d, &d).sqrt() <= rc * SAME_POINT };
        if cur.iter().any(same) {
            // the circumcentre is a vertex already, up to its rounding (SAME_POINT): an earlier
            // split at the same point could not remove f. Another subfacet on the same circle
            // computes that point a few ulps away; inserting it there left an edge of 1e-19 next
            // to the vertex, and splitting the skinny subfacets on that edge ran until three
            // points met in doubles (fuzz seed 4). f stays as it is, counted; an insertion that
            // later changes its neighbourhood queues the new subfacets again
            self.drop_point(p);
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        let plane = self.plane_cavity(p, &[cur]);
        if plane.iter().flatten().any(|v| { let d = sub3(&self.xyz[*v as usize], &pp); dot(&d, &d).sqrt() <= rc * NEAR_POINT }) {
            // a vertex of the cavity is that close to the circumcentre (NEAR_POINT): f stays
            self.drop_point(p);
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        if target.is_none() && !plane.contains(&f) {
            // the 2D cavity p sees leaves f (an obtuse f whose circumcentre lies in another
            // subfacet, past a facet triangulation that is not Delaunay): inserting p would
            // not remove f, and every later try at f would find p there while tetrahedra
            // next to f split towards the facet without end; leave f
            self.drop_point(p);
            self.stats.rejected += 1;
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        let seeds: Vec<u32> = plane.iter().flat_map(|k| self.cx.face_tets(k).unwrap()).filter(|&t| t != NONE).collect();
        let cav = self.cavity(p, &seeds, &plane);
        if let Some(e) = self.encroached_segment(p) {
            self.drop_point(p);
            self.stats.rejected += 1;
            let rc = dot(&sub3(&o, &x[0]), &sub3(&o, &x[0])).sqrt();
            if self.segment_exempt_r(e, rc / 2.0) {
                // a facet point that encroaches a subsegment of an adjacent feature at a small
                // angle: leave both
                self.stats.exempt_faces += 1;
                return Ok(());
            }
            if self.seg.get(&e).is_some_and(|&c| self.sub[&f].iter().any(|&fi| self.seg_facet_small(c, fi))) {
                // a facet point next to a segment that meets the facet at a small angle:
                // leave both (splitting either would cascade between them)
                self.stats.exempt_faces += 1;
                return Ok(());
            }
            return self.split_segment(e);
        }
        if self.insert(p, &cav, &plane)? {
            self.stats.facet_points += 1;
            return Ok(());
        }
        let on_edge = (0..3).any(|j| {
            let (a, b) = (self.xyz[cur[j] as usize], self.xyz[cur[(j + 1) % 3] as usize]);
            let (d, w) = (sub3(&b, &a), sub3(&pp, &a));
            let n = cross(&d, &w);
            dot(&n, &n).sqrt() <= rc * SAME_POINT * dot(&d, &d).sqrt()
        });
        if on_edge {
            // the circumcentre lies on an edge of cur up to its rounding (the circumcentre of a
            // right triangle on its hypotenuse, rounded to the far side) and the Delaunay cavity
            // could not be inserted: the minimal cavity would split cur alone, leaving a
            // subfacet on that edge whose area is a rounding error (flat in doubles, so its
            // next split failed: E2E mixed 1e4). Splitting both sides needs p on the edge
            // exactly, which a facet point's (s, r) in doubles cannot always give. Leave f,
            // counted; inserting nothing cannot lengthen refinement, and an insertion that
            // later changes f's neighbourhood queues it again
            self.drop_point(p);
            self.stats.rejected += 1;
            self.stats.exempt_faces += 1;
            return Ok(());
        }
        if !self.insert_minimal(p, &seeds)? {
            self.drop_point(p);
            self.stats.rejected += 1;
            return Err(format!("refinement: the cavity of facet point {p} is not star-shaped"));
        }
        self.stats.facet_points += 1;
        Ok(())
    }

    fn locked_sub(&self, k: &[u32; 3]) -> bool {
        self.sub.get(k).is_some_and(|l| l.iter().any(|&fi| self.locked_facet[fi as usize]))
    }

    /// The tetrahedron holding point p, walking from `from`; None when the walk crosses a
    /// subfacet or leaves the domain, or cycles.
    fn locate(&mut self, from: u32, p: u32) -> Option<u32> {
        let mut cur = from;
        for _ in 0..100_000 {
            let w = self.cx.tets[cur as usize];
            let mut moved = false;
            for i in 0..4 {
                let f = face(&w, i);
                if self.orient([f[0], f[1], f[2], p]) < 0 {
                    let k = key(f);
                    let u = self.cx.neighbor(cur, &k);
                    if self.sub.contains_key(&k) || u == NONE || !self.inside[u as usize] {
                        return None;
                    }
                    cur = u;
                    moved = true;
                    break;
                }
            }
            if !moved {
                return Some(cur);
            }
        }
        None
    }

    /// t's circumcentre encroaches, or lies beyond, the subfacet f, which is never split
    /// (exempt near a small angle), so t would stay. Not called beside a locked (curved)
    /// subfacet: there the improvement passes already leave no sliver on the meshes measured,
    /// and points beside it only perturb the mesh. Tries points between the
    /// circumcentre and t's centroid, each pushed along f's inward normal out of f's
    /// equatorial ball when inside it; the first whose cavity holds t and encroaches no
    /// subfacet or subsegment is inserted. Ok(false) when none is.
    fn off_locked(&mut self, t: u32, f: [u32; 3]) -> Result<bool, String> {
        // only where a poorly shaped tetrahedron would stay: one whose dihedral angles are all
        // fine is left as before (the radius-edge test alone also flags such tetrahedra)
        let mut tk = self.cx.tets[t as usize];
        tk.sort_unstable();
        if self.off_failed.contains(&tk) || self.min_dihedral(t) >= DIHEDRAL_MIN {
            return Ok(false);
        }
        // budget: these points may make new poorly shaped tetrahedra, which refinement splits and
        // which may call for more such points; their number is bounded by the boundary's points
        // (input, segment and facet points), which that loop does not add to, so it ends
        let off = self.stats.off_locked as usize;
        let boundary = self.g.input.len() + self.stats.segment_points as usize + self.stats.facet_points as usize;
        if (off as f64) >= OFF_BUDGET * boundary as f64 {
            return Ok(false);
        }
        let v = self.cx.tets[t as usize];
        let xs = v.map(|x| self.xyz[x as usize]);
        let Some(c) = circumcentre(xs) else { return Ok(false) };
        let g = [0, 1, 2].map(|k| (xs[0][k] + xs[1][k] + xs[2][k] + xs[3][k]) / 4.0);
        let fx = f.map(|x| self.xyz[x as usize]);
        let (u, w) = (sub3(&fx[1], &fx[0]), sub3(&fx[2], &fx[0]));
        let nrm = cross(&u, &w);
        let nn = dot(&nrm, &nrm);
        if !(nn > 0.0) {
            return Ok(false);
        }
        let (wn, nu) = (cross(&w, &nrm), cross(&nrm, &u));
        let o = [0, 1, 2].map(|k| fx[0][k] + (dot(&u, &u) * wn[k] + dot(&w, &w) * nu[k]) / (2.0 * nn));
        let rf = dot(&sub3(&fx[0], &o), &sub3(&fx[0], &o)).sqrt();
        let mut n = nrm.map(|x| x / nn.sqrt());
        if dot(&n, &sub3(&g, &o)) < 0.0 {
            n = n.map(|x| -x);
        }
        let emin = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b)))
            .map(|(a, b)| dot(&sub3(&xs[a], &xs[b]), &sub3(&xs[a], &xs[b])).sqrt())
            .fold(f64::INFINITY, f64::min);
        // spacing floor from the locked subfacet's own edges, which never shrink: bounds how
        // many points can gather beside it (emin alone shrinks with every insertion)
        let fmin = [(0, 1), (1, 2), (2, 0)].iter()
            .map(|&(a, b)| dot(&sub3(&fx[a], &fx[b]), &sub3(&fx[a], &fx[b])).sqrt())
            .fold(f64::INFINITY, f64::min);
        // a subfacet far below the size (a defect of the input, as two facets one rounding
        // apart from one plane) is left: points beside it shape nothing and start a cascade
        if fmin < OFF_FEATURE * self.hsz[t as usize] {
            return Ok(false);
        }
        let floor = (0.2 * emin).max(OFF_FLOOR * fmin);
        let mut cands = Vec::new();
        for s in [0.25, 0.5, 0.75, 1.0] {
            let q = [0, 1, 2].map(|k| c[k] + s * (g[k] - c[k]));
            let d = sub3(&q, &o);
            let r2 = (1.05 * rf) * (1.05 * rf);
            if dot(&d, &d) < r2 {
                let b = dot(&d, &n);
                let lam = -b + (b * b - (dot(&d, &d) - r2)).max(0.0).sqrt();
                cands.push([0, 1, 2].map(|k| q[k] + lam * n[k]));
            }
            cands.push(q);
        }
        for q in cands {
            self.stats.off_locked_tries += 1;
            let p = self.new_point(SPoint::vol(q));
            // the cavity must hold t: a point outside t's circumsphere never removes it, so
            // skip the (possibly large) cavity search for it
            if self.g.insphere_sos([v[0], v[1], v[2], v[3], p]) <= 0 {
                self.drop_point(p);
                continue;
            }
            let Some(found) = self.locate(t, p) else { self.drop_point(p); continue };
            let pp = self.xyz[p as usize];
            let wv = self.cx.tets[found as usize];
            if wv.iter().any(|&x| { let d = sub3(&self.xyz[x as usize], &pp); dot(&d, &d).sqrt() < floor }) {
                self.drop_point(p);
                continue;
            }
            self.cav_limit = OFF_CAVITY_MAX;
            let cav = self.cavity(p, &[found], &[]);
            self.cav_limit = usize::MAX;
            if cav.len() > OFF_CAVITY_MAX || !cav.contains(&t) || cav.iter().any(|&c| self.cx.tets[c as usize].iter()
                .any(|&x| { let d = sub3(&self.xyz[x as usize], &pp); dot(&d, &d).sqrt() < floor })) {
                self.drop_point(p);
                continue;
            }
            if self.encroached_segment(p).is_some() || !self.encroached_subfacets(p).is_empty() {
                self.drop_point(p);
                continue;
            }
            if self.put_back_enough(p, t)? {
                self.drop_point(p);
                continue;
            }
            if self.insert(p, &cav, &[])? {
                self.stats.off_locked += 1;
                self.stats.volume_points += 1;
                return Ok(true);
            }
            self.drop_point(p);
        }
        self.off_failed.insert(tk);
        Ok(false)
    }

    /// Splits a bad tetrahedron at its circumcentre, unless the point is rejected.
    fn split_tet(&mut self, t: u32) -> Result<(), String> {
        let v = self.cx.tets[t as usize];
        if self.below_floor(&v) {
            self.stats.floor_skips += 1;
            return Ok(());
        }
        let Some(c) = circumcentre(v.map(|x| self.xyz[x as usize])) else { return Ok(()) };
        let rt = dot(&sub3(&c, &self.xyz[v[0] as usize]), &sub3(&c, &self.xyz[v[0] as usize])).sqrt();
        let p = self.new_point(SPoint::vol(c));
        // walk from t to the tetrahedron holding p
        let mut cur = t;
        let mut steps = 0;
        let found = loop {
            steps += 1;
            if steps > 100_000 {
                // a straight walk can cycle in a constrained, non-Delaunay triangulation:
                // leave this tetrahedron (counted as a rejected point)
                self.drop_point(p);
                self.stats.rejected += 1;
                return Ok(());
            }
            let w = self.cx.tets[cur as usize];
            let mut moved = false;
            for i in 0..4 {
                let f = face(&w, i);
                if self.orient([f[0], f[1], f[2], p]) < 0 {
                    let k = key(f);
                    let u = self.cx.neighbor(cur, &k);
                    if self.sub.contains_key(&k) || u == NONE || !self.inside[u as usize] {
                        // beyond a subfacet: split it instead
                        self.drop_point(p);
                        self.stats.rejected += 1;
                        if !self.locked_sub(&k) && (self.subfacet_exempt_r(k, rt)
                            || v.iter().any(|&x| self.small_angle(x, &k))) && self.off_locked(t, k)? {
                            return Ok(());
                        }
                        if self.sub.contains_key(&k) {
                            // the circumcentre lies beyond a subfacet it need not encroach (a
                            // constrained triangulation): near a small angle a large circumradius
                            // meets a small subfacet, and splitting it would cascade; leave both
                            if self.subfacet_exempt_r(k, rt) || v.iter().any(|&x| self.small_angle(x, &k)) {
                                self.stats.exempt_faces += 1;
                                // a tetrahedron far above the size field is not left: the
                                // circumcentre's projection on the facet lies in its
                                // circumsphere, so a facet point there removes it
                                let hs = self.size_at(self.hsz[t as usize], &c);
                                let xs = v.map(|q| self.xyz[q as usize]);
                                let longest = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b)))
                                    .map(|(a, b)| dot(&sub3(&xs[a], &xs[b]), &sub3(&xs[a], &xs[b])).sqrt())
                                    .fold(0.0f64, f64::max);
                                if hs > 0.0 && longest > LARGE_EDGE * self.opt.alpha * hs
                                    && !v.iter().any(|&x| self.small_angle(x, &k)) {
                                    return self.split_facet_toward(k, Some((c, PROJECT_GAP * self.opt.alpha * hs)));
                                }
                                return Ok(());
                            }
                            return self.split_subfacet(k);
                        }
                        return Ok(());
                    }
                    cur = u;
                    moved = true;
                    break;
                }
            }
            if !moved {
                break cur;
            }
        };
        // a circumcentre on a subfacet: split the subfacet instead
        let w = self.cx.tets[found as usize];
        let pp = self.xyz[p as usize];
        if w.iter().any(|&x| { let d = sub3(&self.xyz[x as usize], &pp); dot(&d, &d).sqrt() <= rt * SAME_POINT }) {
            // the circumcentre is a vertex already, up to rounding (SAME_POINT, as on facets):
            // t survived an earlier insertion of the same point, or of a point a few ulps
            // away (five nearly cospherical points, two tetrahedra whose circumcentres differ
            // in the last bit; the cavity reached the one next to t only by the star-shaped
            // growth, and the flips could not remove t). Inserting it there left an edge of
            // 1e-17 and a ratio cascade from it (the small-angle fan surface); leave t
            self.drop_point(p);
            self.stats.rejected += 1;
            self.stats.near_vertex_skips += 1;
            return Ok(());
        }
        for i in 0..4 {
            let k = key(face(&w, i));
            if let Some(fi) = self.sub.get(&k).map(|l| l[0]) {
                if self.in_closed_face(k, fi, p) {
                    self.drop_point(p);
                    self.stats.rejected += 1;
                    return self.split_subfacet(k);
                }
            }
        }
        let cav = self.cavity(p, &[found], &[]);
        // the circumcentre encroaches: split what it encroaches (subsegments first)
        if let Some(e) = self.encroached_segment(p) {
            self.drop_point(p);
            self.stats.rejected += 1;
            if self.segment_exempt_r(e, rt / 2.0) {
                self.stats.exempt += 1;
                return Ok(());
            }
            return self.split_segment(e);
        }
        let fs = self.encroached_subfacets(p);
        if !fs.is_empty() {
            self.drop_point(p);
            self.stats.rejected += 1;
            if !fs.iter().any(|k| self.locked_sub(k)) && (self.subfacet_exempt_r(fs[0], rt / std::f64::consts::SQRT_2)
                || v.iter().any(|&x| self.small_angle(x, &fs[0]))) && self.off_locked(t, fs[0])? {
                return Ok(());
            }
            if self.subfacet_exempt_r(fs[0], rt / std::f64::consts::SQRT_2) || v.iter().any(|&x| self.small_angle(x, &fs[0])) {
                self.stats.exempt_faces += 1;
                return Ok(());
            }
            return self.split_subfacet(fs[0]);
        }
        if !cav.contains(&t) {
            // the cavity p sees leaves t: inserting p would not remove t, and a neighbour with
            // nearly the same circumsphere would then insert a point next to p (an edge far
            // below h, and a ratio cascade from it); leave t
            self.drop_point(p);
            self.stats.rejected += 1;
            return Ok(());
        }
        if cav.iter().flat_map(|&q| self.cx.tets[q as usize]).any(|x| { let d = sub3(&self.xyz[x as usize], &pp); dot(&d, &d).sqrt() <= rt * NEAR_VERTEX }) {
            // next to a vertex (NEAR_VERTEX): the short edge would start a cascade; leave t.
            // Asked last, so that a point refused for another reason is still refused for that
            // one, which may split what it encroaches
            self.drop_point(p);
            self.stats.rejected += 1;
            self.stats.near_vertex_skips += 1;
            return Ok(());
        }
        if self.put_back_enough(p, t)? {
            self.drop_point(p);
            self.stats.rejected += 1;
            return Ok(());
        }
        if !self.insert(p, &cav, &[])? && !self.insert_minimal(p, &[found])? {
            self.drop_point(p);
            self.stats.rejected += 1;
            return Ok(());
        }
        self.stats.volume_points += 1;
        Ok(())
    }
}

#[cfg(test)]
thread_local! {
    /// Cavities checked, those with a subfacet p encroaches, and those with a subsegment.
    static CHECKED: std::cell::Cell<[u32; 3]> = const { std::cell::Cell::new([0; 3]) };
    /// Facet and segment points `slide` was asked for, and those it moved.
    static SLID: std::cell::Cell<[u32; 2]> = const { std::cell::Cell::new([0; 2]) };
}

/// The cavity search and the encroachment tests as they are defined, with hashed sets and every
/// face looked up when it is read: the tests hold each cavity of each refinement against them.
#[cfg(test)]
impl State<'_> {
    /// Where `slide` puts v by its rules as they are defined: every tetrahedron of the star
    /// measured for each of them, the point moved for each place. Leaves v where it was.
    fn plain_slide(&mut self, v: u32, all: &[u32], places: [Option<SPoint>; 3]) -> Option<P3> {
        let k = v as usize - self.g.input.len();
        let star: Vec<u32> = all.iter().copied().filter(|&u| self.inside[u as usize]).collect();
        let quality = |st: &Self| (star.iter().map(|&u| st.tet_q(u)).fold(1.0f64, f64::min), star.iter().map(|&u| st.tet_q(u)).sum::<f64>());
        let angle = |st: &Self| star.iter().map(|&u| st.min_dihedral(u)).fold(180.0f64, f64::min);
        let ((base, mbase), dbase, rcap) = (quality(self), angle(self).min(DIHEDRAL_MIN), self.rho_cap(&star));
        let (old, p0) = (self.g.s[k], self.xyz[v as usize]);
        let mut to = None;
        for sp in places.into_iter().flatten() {
            self.g.set_s(k, sp);
            let m = self.g.view();
            self.xyz[v as usize] = m.rounded(m.from_id(v));
            let ((w, mean), positive) = (quality(self), all.iter().all(|&u| self.orient(self.cx.tets[u as usize]) > 0));
            if positive && (w > base + 1e-12 || (w >= base.min(SMOOTH_FLOOR) && mean > mbase + 1e-9)) && angle(self) >= dbase
                && star.iter().all(|&u| self.tet_rho(u) <= rcap) {
                to = Some(self.xyz[v as usize]);
                break;
            }
        }
        self.g.set_s(k, old);
        self.xyz[v as usize] = p0;
        to
    }

    fn check_cavity(&mut self, p: u32, seeds: &[u32], plane: &[[u32; 3]], list: &[u32]) {
        let plain = self.plain_cavity(p, seeds, plane);
        assert_eq!(list, plain);
        if list.len() > self.cav_limit {
            return; // given up: the callers read no more of it
        }
        let (fs, es) = self.plain_encroached(p, list);
        assert_eq!(self.encroached_subfacets(p), fs);
        assert_eq!(self.encroached_segment(p), es.first().copied());
        let [n, f, e] = CHECKED.get();
        CHECKED.set([n + 1, f + !fs.is_empty() as u32, e + !es.is_empty() as u32]);
    }

    fn plain_cavity(&mut self, p: u32, seeds: &[u32], plane: &[[u32; 3]]) -> Vec<u32> {
        let mut inc: HashMap<u32, ()> = HashMap::new();
        let mut list: Vec<u32> = Vec::new();
        let mut stack: Vec<u32> = Vec::new();
        let mut all: Vec<u32> = seeds.to_vec();
        for k in plane {
            if let Some(o) = self.cx.face_tets(k) {
                all.extend(o.iter().copied().filter(|&t| t != NONE && self.inside[t as usize]));
            }
        }
        let seeds: &[u32] = &all;
        for &s in seeds {
            if inc.insert(s, ()).is_none() {
                list.push(s);
                stack.push(s);
            }
        }
        while let Some(t) = stack.pop() {
            if list.len() > self.cav_limit {
                return list;
            }
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                let u = self.cx.neighbor(t, &k);
                if u == NONE || inc.contains_key(&u) {
                    continue;
                }
                let take = if self.sub.contains_key(&k) {
                    plane.contains(&k)
                } else {
                    let f = face(&v, i);
                    let w = self.cx.tets[u as usize];
                    self.orient([f[0], f[1], f[2], p]) >= 0 && self.g.insphere_sos([w[0], w[1], w[2], w[3], p]) > 0
                };
                if take {
                    inc.insert(u, ());
                    list.push(u);
                    stack.push(u);
                }
            }
        }
        let mut grown = true;
        let mut rounds = 0;
        while grown && rounds < 64 {
            grown = false;
            rounds += 1;
            let mut add: Vec<u32> = Vec::new();
            for &t in &list {
                let v = self.cx.tets[t as usize];
                for i in 0..4 {
                    let f = face(&v, i);
                    let k = key(f);
                    if f.contains(&p) || plane.contains(&k) || self.sub.contains_key(&k) {
                        continue;
                    }
                    let u = self.cx.neighbor(t, &k);
                    if u == NONE || inc.contains_key(&u) || add.contains(&u) {
                        continue;
                    }
                    if self.orient([f[0], f[1], f[2], p]) <= 0 {
                        add.push(u);
                    }
                }
            }
            for u in add {
                inc.insert(u, ());
                list.push(u);
                grown = true;
            }
        }
        loop {
            let mut hidden: Vec<u32> = Vec::new();
            for &t in &list {
                let v = self.cx.tets[t as usize];
                for i in 0..4 {
                    let f = face(&v, i);
                    let k = key(f);
                    if !self.sub.contains_key(&k) || plane.contains(&k) || seeds.contains(&t) {
                        continue;
                    }
                    let u = self.cx.neighbor(t, &k);
                    if u == NONE || !inc.contains_key(&u) {
                        continue;
                    }
                    if self.orient([f[0], f[1], f[2], p]) <= 0 {
                        hidden.push(t);
                    }
                }
            }
            if hidden.is_empty() {
                break;
            }
            for t in &hidden {
                inc.remove(t);
            }
            let mut keep: HashMap<u32, ()> = HashMap::new();
            let mut st: Vec<u32> = seeds.iter().copied().filter(|t| inc.contains_key(t)).collect();
            for &t in &st {
                keep.insert(t, ());
            }
            while let Some(t) = st.pop() {
                let v = self.cx.tets[t as usize];
                for i in 0..4 {
                    let k = key(face(&v, i));
                    if self.sub.contains_key(&k) && !plane.contains(&k) {
                        continue;
                    }
                    let u = self.cx.neighbor(t, &k);
                    if u != NONE && inc.contains_key(&u) && !keep.contains_key(&u) {
                        keep.insert(u, ());
                        st.push(u);
                    }
                }
            }
            inc = keep;
            list.retain(|t| inc.contains_key(t));
        }
        let mut seedset: std::collections::HashSet<u32> = seeds.iter().copied().collect();
        for k in plane {
            if let Some(o) = self.cx.face_tets(k) {
                seedset.extend(o.iter().copied().filter(|&t| t != NONE && self.inside[t as usize] && inc.contains_key(&t)));
            }
        }
        loop {
            let mut drop: Vec<u32> = Vec::new();
            for &t in &list {
                if seedset.contains(&t) {
                    continue;
                }
                let v = self.cx.tets[t as usize];
                let blocked = (0..4).any(|i| {
                    let f = face(&v, i);
                    let k = key(f);
                    if f.contains(&p) || plane.contains(&k) {
                        return false;
                    }
                    let u = self.cx.neighbor(t, &k);
                    if u != NONE && inc.contains_key(&u) {
                        return false;
                    }
                    self.orient([f[0], f[1], f[2], p]) <= 0
                });
                if blocked {
                    drop.push(t);
                }
            }
            if drop.is_empty() {
                break;
            }
            for t in drop {
                inc.remove(&t);
            }
            list.retain(|t| inc.contains_key(t));
        }
        list.sort_unstable();
        list
    }

    fn plain_encroached(&mut self, p: u32, cav: &[u32]) -> (Vec<[u32; 3]>, Vec<(u32, u32)>) {
        let set: std::collections::HashSet<u32> = cav.iter().copied().collect();
        let (mut fs, mut es) = (Vec::new(), Vec::new());
        let m = self.g.view();
        for &t in cav {
            let v = self.cx.tets[t as usize];
            for i in 0..4 {
                let f = face(&v, i);
                let k = key(f);
                let u = self.cx.neighbor(t, &k);
                if u != NONE && set.contains(&u) {
                    if self.sub.contains_key(&k) {
                        fs.push(k); // a subfacet with the cavity on both sides: p would swallow it
                    }
                    continue;
                }
                if self.sub.contains_key(&k) && m.equatorial_sign(m.from_id(p), m.from_id(k[0]), m.from_id(k[1]), m.from_id(k[2])) < 0 {
                    fs.push(k);
                }
                for j in 0..3 {
                    let e = ekey(k[j], k[(j + 1) % 3]);
                    if self.seg.contains_key(&e) && m.in_diametral_ball(m.from_id(p), m.from_id(e.0), m.from_id(e.1)) {
                        es.push(e);
                    }
                }
            }
        }
        fs.sort_unstable();
        fs.dedup();
        es.sort_unstable();
        es.dedup();
        (fs, es)
    }
}

#[cfg(test)]
type TestHook = for<'a, 'b> fn(&'b mut State<'a>) -> Result<RefineStats, String>;

#[cfg(test)]
thread_local! {
    /// Tests only: run on the refinement state once it is set up, in place of refinement,
    /// to build a state that refinement reaches only on large inputs.
    /// every flip pass lists all faces and edges, not only what changed
    static TEST_LIST_ALL: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static TEST_HOOK: std::cell::Cell<Option<TestHook>> = const { std::cell::Cell::new(None) };
}

/// Refines the result of boundary recovery in place: its tetrahedra, Steiner points,
/// subfacets and segment chains change; every other tetrahedron of the convex hull is
/// kept.
/// `seeds` and `label_h` (regions mode): the region seeds of `mesh::build` and a size per
/// seed label; a component holding a seed with label L is refined to `label_h[L]` (the
/// smallest if several seeds name it; `opt.h` where `label_h[L]` is not positive), a hole
/// (label < 0) is not refined for quality or size, and every other component to `opt.h`.
/// A seed that `mesh::build` would refuse is refused here with the same message.
/// `size` (a graded size field, `h` given as a function) bounds the size further: a
/// simplex is sized by the smaller of its region's size and the field at its circumcentre
/// (a subsegment: its midpoint); without it the output is the same as before the field.
pub fn refine(plc: &crate::plc::Plc, b: &mut Boundary, opt: RefineOptions, seeds: &[crate::mesh::Seed],
              label_h: &[f64], locked: &[u32], size: Option<&crate::size::SizeField>) -> Result<RefineStats, String> {
    let clock = crate::recovery::StageClock::start();
    let mut g = MixedPoints::new(plc.points.clone());
    for s in &b.plc.rec.s {
        g.push(*s);
    }
    let total = g.len();
    let cx = Complex::new(total, &b.tets);
    let m = g.view();
    let xyz: Vec<P3> = (0..total as u32).map(|v| m.rounded(m.from_id(v))).collect();
    let mut sub = HashMap::with_hasher(FastKey);
    for (fi, tris) in b.plc.subfacets.iter().enumerate() {
        for t in tris {
            sub.entry(key(*t)).or_insert_with(Vec::new).push(fi as u32);
        }
    }
    let mut seg = HashMap::with_hasher(FastKey);
    for (c, chain) in b.plc.rec.chains.iter().enumerate() {
        for w in chain.windows(2) {
            seg.insert(ekey(w[0], w[1]), c as u32);
        }
    }
    // per facet: three non-collinear input points of its outer loop and an axis
    let mut frame = Vec::with_capacity(plc.facets.len());
    for (fi, loops) in plc.facets.iter().enumerate() {
        let lp = &loops[0];
        let mut f = None;
        'search: for i in 0..lp.len() {
            for j in i + 1..lp.len() {
                for k in j + 1..lp.len() {
                    if !g.collinear(lp[i], lp[j], lp[k]) {
                        f = Some([lp[i], lp[j], lp[k]]);
                        break 'search;
                    }
                }
            }
        }
        let mut f = f.ok_or_else(|| format!("facet {fi} has no three non-collinear points"))?;
        // the facet points are a + s (b - a) + r (c - a), with s and r solved in doubles: three
        // points that are collinear in doubles to rounding only (points along one long edge of
        // a polygon) leave that system singular. Such a triple is replaced by a well-spread
        // one: the loop point farthest from the first, then the one farthest from their line
        let sin2 = |t: [u32; 3]| -> f64 {
            let (e1, e2) = (sub3(&xyz[t[1] as usize], &xyz[t[0] as usize]), sub3(&xyz[t[2] as usize], &xyz[t[0] as usize]));
            let c = cross(&e1, &e2);
            dot(&c, &c) / (dot(&e1, &e1) * dot(&e2, &e2))
        };
        if !(sin2(f) > FRAME_SIN2) {
            let a = lp[0];
            let d2 = |u: u32, v: u32| { let d = sub3(&xyz[u as usize], &xyz[v as usize]); dot(&d, &d) };
            let b = *lp.iter().max_by(|&&u, &&v| d2(u, a).total_cmp(&d2(v, a))).unwrap();
            let ab = sub3(&xyz[b as usize], &xyz[a as usize]);
            let off = |u: u32| { let c = cross(&ab, &sub3(&xyz[u as usize], &xyz[a as usize])); dot(&c, &c) };
            let c = *lp.iter().max_by(|&&u, &&v| off(u).total_cmp(&off(v))).unwrap();
            if a != b && b != c && a != c && !g.collinear(a, b, c) && sin2([a, b, c]) > sin2(f) {
                f = [a, b, c];
            }
        }
        let mut n = MixedCounters::default();
        let axis = (0..3).find(|&a| m.orient2d_proj(a, f.map(|i| m.from_id(i)), &mut n) != 0).unwrap();
        frame.push((f, axis));
    }
    // the domain: components across faces that are not subfacets; outside where a
    // component reaches a hull face that is not a subfacet
    let mut comp = vec![NONE; cx.tets.len()];
    let mut outside = Vec::new();
    for s in 0..cx.tets.len() {
        if comp[s] != NONE {
            continue;
        }
        let c = outside.len() as u32;
        outside.push(false);
        comp[s] = c;
        let mut stack = vec![s as u32];
        while let Some(t) = stack.pop() {
            let v = cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&v, i));
                if sub.contains_key(&k) {
                    continue;
                }
                let u = cx.neighbor(t, &k);
                if u == NONE {
                    outside[c as usize] = true;
                } else if comp[u as usize] == NONE {
                    comp[u as usize] = c;
                    stack.push(u);
                }
            }
        }
    }
    let inside: Vec<bool> = comp.iter().map(|&c| !outside[c as usize]).collect();
    // the size of each component: opt.h, or its seeds' (regions mode)
    let mut comp_h = vec![opt.h; outside.len()];
    if !seeds.is_empty() {
        let at = crate::mesh::locate_seeds(&plc.points, b, &comp, &outside, seeds)?;
        let mut set = vec![false; outside.len()];
        for (sd, &c) in seeds.iter().zip(&at) {
            let c = c as usize;
            let h = if sd.label < 0 {
                -1.0
            } else {
                label_h.get(sd.label as usize).copied().filter(|h| *h > 0.0).unwrap_or(opt.h)
            };
            // a hole stays a hole (build refuses a hole and a name together); else the smallest
            comp_h[c] = if !set[c] || h < 0.0 { h } else if comp_h[c] < 0.0 { comp_h[c] } else { comp_h[c].min(h) };
            set[c] = true;
        }
    }
    let hsz: Vec<f64> = comp.iter().map(|&c| comp_h[c as usize]).collect();
    let hmin = comp_h.iter().copied().filter(|h| *h > 0.0).fold(f64::INFINITY, f64::min);
    // with a graded size field, the cap's estimate uses its smallest size
    let hmin = size.map_or(hmin, |f| if hmin.is_finite() { hmin.min(f.min) } else { hmin });
    let mut rins = vec![f64::INFINITY; xyz.len()];
    for (t, v) in cx.tets.iter().enumerate() {
        if !cx.alive[t] {
            continue;
        }
        for i in 0..4 {
            for j in i + 1..4 {
                let (a, b) = (v[i] as usize, v[j] as usize);
                let d = dot(&sub3(&xyz[a], &xyz[b]), &sub3(&xyz[a], &xyz[b])).sqrt();
                rins[a] = rins[a].min(d);
                rins[b] = rins[b].min(d);
            }
        }
    }
    // the point cap (the M5 stop rule: a typed error, never a hang): given, or derived from
    // the size field, 20 x (volume inside / h^3) + 200 x (facet area / h^2) + 100 x (vertices at
    // the start), at least 1000 (boundary points scale with area, so thin layers need the area
    // term); with no size field, 100 x the vertices at the start; with a ratio bound, plus
    // 200 x (facet area / shortest input edge^2); at most 5,000,000
    let mut opt = opt;
    if opt.max_points == 0 {
        let vol: f64 = cx.tets.iter().enumerate().filter(|(t, _)| cx.alive[*t] && inside[*t]).map(|(_, v)| {
            let q = v.map(|i| xyz[i as usize]);
            let (a, b, c) = (sub3(&q[1], &q[0]), sub3(&q[2], &q[0]), sub3(&q[3], &q[0]));
            (dot(&a, &cross(&b, &c)) / 6.0).abs()
        }).sum();
        let area: f64 = sub.keys().map(|k| {
            let (a, b) = (sub3(&xyz[k[1] as usize], &xyz[k[0] as usize]), sub3(&xyz[k[2] as usize], &xyz[k[0] as usize]));
            let c = cross(&a, &b);
            dot(&c, &c).sqrt() / 2.0
        }).sum();
        let n0 = xyz.len() as f64;
        let mut est = if hmin.is_finite() {
            20.0 * vol / hmin.powi(3) + 200.0 * area / hmin.powi(2) + 100.0 * n0
        } else {
            100.0 * n0
        };
        if opt.ratio > 0.0 {
            // the ratio bound grades the mesh down to the input's shortest edge, whatever h is:
            // the area term again at that edge length
            let lmin = rins.iter().copied().filter(|r| r.is_finite() && *r > 0.0).fold(f64::INFINITY, f64::min);
            if lmin.is_finite() {
                est += 200.0 * area / (lmin * lmin);
            }
        }
        opt.max_points = (est.min(crate::demand::DERIVED_CAP_MAX as f64) as usize).max(1000);
    }
    // input vertices where two segments meet at less than 60 degrees: the apexes of the
    // concentric shells of split_segment
    let mut small_apex = vec![false; xyz.len()];
    let mut sharp_apex = vec![false; xyz.len()];
    let mut seg_ends: Vec<Vec<u32>> = vec![Vec::new(); xyz.len()];
    let fverts: Vec<Vec<u32>> = plc.facets.iter().map(|loops| {
        let mut v: Vec<u32> = loops.iter().flatten().copied().collect();
        v.sort_unstable();
        v.dedup();
        v
    }).collect();
    let fedges: Vec<Vec<(u32, u32)>> = plc.facets.iter().map(|loops| {
        let mut v: Vec<(u32, u32)> = loops.iter().flat_map(|lp| (0..lp.len()).map(move |i| ekey(lp[i], lp[(i + 1) % lp.len()]))).collect();
        v.sort_unstable();
        v.dedup();
        v
    }).collect();
    let tri_chain: Vec<bool> = {
        // (edge) -> (facets on it, of which triangles)
        // an unlocked facet of one triangle: locked facets (curved surfaces) get no points and
        // keep their own rules
        let is_locked: std::collections::HashSet<u32> = locked.iter().copied().collect();
        let mut on: HashMap<(u32, u32), (u32, u32)> = HashMap::new();
        for (fi, loops) in plc.facets.iter().enumerate() {
            let tri = loops.len() == 1 && loops[0].len() == 3 && !is_locked.contains(&(fi as u32));
            for lp in loops {
                for i in 0..lp.len() {
                    let e = on.entry(ekey(lp[i], lp[(i + 1) % lp.len()])).or_insert((0, 0));
                    e.0 += 1;
                    e.1 += tri as u32;
                }
            }
        }
        b.plc.rec.chains.iter().map(|ch| {
            on.get(&ekey(ch[0], ch[ch.len() - 1])).is_some_and(|&(n, t)| n > 0 && n == t)
        }).collect()
    };
    for ch in &b.plc.rec.chains {
        let (a, z) = (ch[0], ch[ch.len() - 1]);
        if a != z {
            seg_ends[a as usize].push(z);
            seg_ends[z as usize].push(a);
        }
    }
    {
        let mut dirs: HashMap<u32, Vec<P3>> = HashMap::new();
        for ch in &b.plc.rec.chains {
            let (a, z) = (ch[0], ch[ch.len() - 1]);
            if a == z {
                continue;
            }
            let d = sub3(&xyz[z as usize], &xyz[a as usize]);
            dirs.entry(a).or_default().push(d);
            dirs.entry(z).or_default().push(d.map(|x| -x));
        }
        for (v, ds) in dirs {
            let small = ds.iter().enumerate().any(|(i, u)| ds[i + 1..].iter().any(|w| {
                dot(u, w) > 0.5 * dot(u, u).sqrt() * dot(w, w).sqrt()
            }));
            small_apex[v as usize] = small;
            let sharp = DIHEDRAL_MIN.to_radians().cos();
            sharp_apex[v as usize] = ds.iter().enumerate().any(|(i, u)| ds[i + 1..].iter().any(|w| {
                dot(u, w) > sharp * dot(u, u).sqrt() * dot(w, w).sqrt()
            }));
        }
    }
    let mut locked_facet = vec![false; plc.facets.len()];
    let mut locked_edge: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
    for &fi in locked {
        let Some(f) = plc.facets.get(fi as usize) else { return Err(format!("locked facet {fi} does not exist")) };
        locked_facet[fi as usize] = true;
        for lp in f {
            for j in 0..lp.len() {
                locked_edge.insert(ekey(lp[j], lp[(j + 1) % lp.len()]));
            }
        }
    }
    thin_facets(&xyz, &fedges, &locked_facet, opt.max_points)?;
    thin_gaps(&mut g, &xyz, &plc.facets, &b.plc.subfacets, &frame, &fverts, &fedges, &locked_facet, opt.max_points)?;
    let mut chain_of: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (c, ch) in b.plc.rec.chains.iter().enumerate() {
        chain_of.entry(ekey(ch[0], ch[ch.len() - 1])).or_default().push(c as u32);
    }
    let tri_vertex: Vec<bool> = {
        let (mut all, mut tri) = (vec![0u32; xyz.len()], vec![0u32; xyz.len()]);
        for (c, ch) in b.plc.rec.chains.iter().enumerate() {
            for z in [ch[0], ch[ch.len() - 1]] {
                all[z as usize] += 1;
                tri[z as usize] += tri_chain[c] as u32;
            }
        }
        (0..plc.points.len()).map(|v| all[v] > 0 && all[v] == tri[v]).collect()
    };
    let mut st = State {
        g, cx, xyz, memo: TetMemo::default(), rins, inside, hsz, sub, seg, chains: b.plc.rec.chains.clone(), chain_of, small_apex, balls: Vec::new(), ball_max: 0.0, seg_ends, tri_chain, tri_vertex, watch: Watch::default(), fverts, fedges, locked_facet, locked_edge, splitting: Vec::new(), frame, opt, stats: RefineStats::default(),
        segq: VecDeque::new(), subq: VecDeque::new(), tetq: BinaryHeap::new(), dihq: BinaryHeap::new(), n: MixedCounters::default(),
        size,
        pileup: None,
        lost: HashMap::new(),
        place: 0.0,
        off_failed: std::collections::HashSet::new(),
        cav_limit: usize::MAX,
        marks: Marks::default(),
        floor: 0.0,
        _p: std::marker::PhantomData,
    };
    {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &st.xyz {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
        let d = sub3(&hi, &lo);
        st.floor = FLOOR_REL * dot(&d, &d).sqrt();
    }
    for z in (0..plc.points.len()).filter(|&z| st.opt.protect && sharp_apex[z]) {
        let pz = st.xyz[z];
        let near = (0..plc.points.len()).filter(|&q| q != z)
            .map(|q| { let d = sub3(&st.xyz[q], &pz); dot(&d, &d).sqrt() })
            .fold(f64::INFINITY, f64::min);
        if near.is_finite() && near > 0.0 {
            st.balls.push((pz, BALL_REL * near));
        }
    }
    st.balls.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    st.ball_max = st.balls.iter().map(|b| b.1).fold(0.0, f64::max);
    st.stats.protected_apexes = st.balls.len() as u32;
    // the tetrahedra outside the domain (the rest of the convex hull and the holes) take no
    // part: every face between them and the domain is a subfacet, so without them the
    // domain's boundary is a hull boundary, as a convex domain's always is. Kept, their
    // filling had to be retriangulated around every facet point on the boundary, where its
    // flat, non-Delaunay tetrahedra (grid points, coplanar sets) left no star-shaped cavity
    for t in 0..st.cx.tets.len() as u32 {
        if st.cx.alive[t as usize] && !st.inside[t as usize] {
            st.cx.remove(t);
        }
    }
    st.place = SAME_PLACE * plc.points.iter().flatten().fold(f64::MIN_POSITIVE, |m, x| m.max(x.abs()));
    st.pileup = Pileup::new(&st.xyz[..plc.points.len()], &st.small_apex, st.g.input.len());
    let mut keys: Vec<(u32, u32)> = st.seg.keys().copied().collect();
    keys.sort_unstable();
    st.segq.extend(keys);
    let mut fkeys: Vec<[u32; 3]> = st.sub.keys().copied().collect();
    fkeys.sort_unstable();
    st.subq.extend(fkeys);
    for t in 0..st.cx.tets.len() as u32 {
        st.queue_tet(t);
    }
    #[cfg(test)]
    if let Some(hook) = TEST_HOOK.with(|h| h.take()) {
        return hook(&mut st);
    }
    clock.lap("refinement, start");
    let mut sliver_budget: Option<u32> = None;
    let mut retries: HashMap<[u32; 4], u8> = HashMap::new();
    // per vertex set: how often a tetrahedron with those vertices was split. One that comes
    // back after its split and is split again (another insertion's cavity took every
    // tetrahedron around the point that removed it, and the same circumcentre went in again)
    // is left after MAX_RETRIES: a prism set (G1-P seed 33, with fewer points beside unsplit
    // subfacets) put 2,762 points at each of two positions that way until the point cap
    let mut resplits: HashMap<[u32; 4], u8> = HashMap::new();
    loop {
        if st.pileup.is_some() {
            st.check_pileup()?;
        }
        if let Some(e) = st.segq.pop_front() {
            if st.seg.contains_key(&e) {
                let mut enc = st.segment_encroacher(e);
                if let Some(w) = enc {
                    // small-angle rule for subsegments: a vertex on another segment that meets
                    // e's segment at a small input angle encroaches e only because of that angle
                    // (the boundary is already recovered, so e needs no conforming split)
                    if st.spans_small_angle(w, e.0) && st.spans_small_angle(w, e.1) {
                        st.stats.exempt += 1;
                        enc = None;
                    }
                }
                if let Some(w) = enc {
                    if st.seg.get(&e).is_some_and(|&c| st.facets_at(w).iter().any(|&fi| st.seg_facet_small(c, fi))) {
                        st.stats.exempt += 1;
                        enc = None;
                    }
                }
                if enc.is_some() || st.segment_too_long(e) {
                    st.split_segment(e)?;
                }
            }
            continue;
        }
        if let Some(f) = st.subq.pop_front() {
            if st.sub.contains_key(&f) {
                if let Some(w) = st.encroacher(f) {
                    if st.small_angle(w, &f) || st.subfacet_exempt(f, w) || st.seg_facet_exempt(w, &f) {
                        st.stats.exempt_faces += 1;
                    } else {
                        st.split_subfacet(f)?;
                    }
                } else if st.subfacet_too_large(f) || st.subfacet_skinny(f) {
                    st.split_subfacet(f)?;
                }
            }
            continue;
        }
        if let Some((_, std::cmp::Reverse(s), t)) = st.tetq.pop() {
            let mut v = st.cx.tets[t as usize];
            v.sort_unstable();
            if st.cx.alive[t as usize] && v == s && st.quality(t).is_some() {
                if resplits.get(&s).is_some_and(|&n| n > MAX_RETRIES) {
                    st.stats.exempt += 1;
                    continue;
                }
                let before = st.g.s.len();
                st.split_tet(t)?;
                if st.g.s.len() > before {
                    *resplits.entry(s).or_insert(0u8) += 1;
                }
                if st.g.s.len() > before && st.cx.alive[t as usize] {
                    // a rejected circumcentre split a subsegment or subfacet that left t: retry t,
                    // a few times only (a circumcentre on a facet whose splits never reach t
                    // would otherwise split ever smaller subfacets around one point)
                    let n = retries.entry(s).or_insert(0u8);
                    *n += 1;
                    if *n <= MAX_RETRIES {
                        st.queue_tet(t);
                    } else {
                        st.stats.exempt += 1;
                    }
                }
            }
            continue;
        }
        // M6 step 1: slivers, once nothing else is left, within the cap
        if let Some((_, std::cmp::Reverse(s), t)) = st.dihq.pop() {
            if sliver_budget.is_none() {
                // the points refinement inserted, with the input vertices of triangle surfaces (the
                // polygon path inserts those as facet points)
                let base = st.g.s.len() + st.tri_vertex.iter().filter(|&&x| x).count();
                sliver_budget = Some(((base as f64) * SLIVER_CAP).ceil() as u32);
            }
            let mut v = st.cx.tets[t as usize];
            v.sort_unstable();
            if !st.cx.alive[t as usize] || v != s || st.stats.sliver_points >= sliver_budget.unwrap() {
                continue;
            }
            let hs = st.hsz[t as usize];
            if !(hs > 0.0) || st.min_dihedral(t) >= DIHEDRAL_MIN {
                continue;
            }
            let x = st.cx.tets[t as usize].map(|q| st.xyz[q as usize]);
            let Some(c) = circumcentre(x) else { continue };
            if st.protected(&c) {
                continue; // near a sharp apex its shape is the input's (State::protected)
            }
            let r = dot(&sub3(&c, &x[0]), &sub3(&c, &x[0])).sqrt();
            let hs = st.size_at(hs, &c);
            // the filter leaves small slivers to the perturbation, which moves volume vertices
            // only: a sliver with none (its vertices all on the boundary, as across a layer
            // thinner than h) is split whatever its size
            // ... and so is a sliver at an input vertex of a triangle surface, which the
            // perturbation cannot move (the polygon path has a facet point there, which slides)
            let fixed = st.cx.tets[t as usize].iter().all(|&q| !st.movable(q))
                || st.cx.tets[t as usize].iter().any(|&q| !st.movable(q) && st.on_tri_surface(q));
            if r < SLIVER_FILTER * st.opt.alpha * hs && !fixed {
                continue;
            }
            let before = (st.g.s.len(), st.stats.volume_points);
            st.split_tet(t)?;
            if st.g.s.len() > before.0 {
                st.stats.sliver_points += 1;
                if st.stats.volume_points > before.1 {
                    st.stats.volume_points -= 1; // counted as a sliver point instead
                }
            }
            continue;
        }
        break;
    }
    if st.pileup.is_some() {
        st.check_pileup()?;
    }
    if std::env::var("MESHLOOM_DIAG").is_ok() {
        let (mut faces, mut bad) = (0u64, 0u64);
        for t in 0..st.cx.tets.len() as u32 {
            if !st.cx.alive[t as usize] || !st.inside[t as usize] { continue; }
            let w = st.cx.tets[t as usize];
            for i in 0..4 {
                let k = key(face(&w, i));
                if st.sub.contains_key(&k) { continue; }
                let u = st.cx.neighbor(t, &k);
                if u == NONE || u < t || !st.inside[u as usize] { continue; }
                faces += 1;
                let o = *st.cx.tets[u as usize].iter().find(|x| !k.contains(x)).unwrap();
                if st.g.insphere_sos([w[0], w[1], w[2], w[3], o]) > 0 { bad += 1; }
            }
        }
        eprintln!("DIAG interior faces {faces} non-Delaunay {bad}");
    }
    clock.lap("refinement, points");
    for _ in 0..2 {
        st.perturb_slivers();
        clock.lap("refinement, slivers moved");
        st.flip_improve();
        clock.lap("refinement, flips");
        st.smooth();
        st.slide_facets();
        st.slide_segments();
        clock.lap("refinement, smoothing");
        st.flip_improve();
        clock.lap("refinement, flips");
    }
    st.remove_caps();
    st.perturb_slivers();
    st.floor_repair();
    clock.lap("refinement, last repairs");
    st.stats.slivers_left = (0..st.cx.tets.len() as u32)
        .filter(|&t| st.cx.alive[t as usize] && st.inside[t as usize] && st.hsz[t as usize] > 0.0
            && st.min_dihedral(t) < DIHEDRAL_MIN)
        .count() as u32;
    // write back
    b.tets = st.cx.live();
    let mut subs: Vec<Vec<[u32; 3]>> = vec![Vec::new(); plc.facets.len()];
    let mut all: Vec<([u32; 3], Vec<u32>)> = st.sub.iter().map(|(k, f)| (*k, f.clone())).collect();
    all.sort_unstable();
    for (k, fl) in all {
        for f in fl {
            subs[f as usize].push(k); // a subfacet shared by touching shells stays in both
        }
    }
    b.plc.subfacets = subs;
    b.plc.rec.s = st.g.s.clone();
    b.plc.rec.chains = st.chains;
    Ok(st.stats)
}

/// Points per small-angle apex within PILEUP_R x scale (P(N)).
struct Pileup {
    /// PILEUP_R x the largest absolute input coordinate
    r: f64,
    scale: f64,
    /// small-angle apexes by grid cell of side r
    grid: HashMap<(i64, i64, i64), Vec<u32>>,
    count: HashMap<u32, u32>,
    /// points (global index) already counted: input points are never counted
    seen: usize,
}

impl Pileup {
    fn new(input: &[P3], small_apex: &[bool], n_input: usize) -> Option<Pileup> {
        let scale = input.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
        let r = PILEUP_R * scale;
        if !(r > 0.0) {
            return None;
        }
        let mut grid: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
        for (v, p) in input.iter().enumerate() {
            if small_apex[v] {
                grid.entry(Self::cell(p, r)).or_default().push(v as u32);
            }
        }
        Some(Pileup { r, scale, grid, count: HashMap::new(), seen: n_input })
    }

    fn cell(p: &P3, r: f64) -> (i64, i64, i64) {
        ((p[0] / r).floor() as i64, (p[1] / r).floor() as i64, (p[2] / r).floor() as i64)
    }
}

impl State<'_> {
    /// P(N): counts the points accepted since the last call at their nearest small-angle apex within r, and refuses
    /// the input once one apex holds more than PILEUP_N. Reads state only.
    fn check_pileup(&mut self) -> Result<(), String> {
        let total = self.g.input.len() + self.g.s.len();
        let Some(pu) = self.pileup.as_mut() else { return Ok(()) };
        let mut over = None;
        while pu.seen < total {
            let p = self.xyz[pu.seen];
            pu.seen += 1;
            if pu.grid.is_empty() {
                continue;
            }
            let c = Pileup::cell(&p, pu.r);
            let mut best = (f64::INFINITY, NONE);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(l) = pu.grid.get(&(c.0 + dx, c.1 + dy, c.2 + dz)) {
                            for &z in l {
                                let q = sub3(&p, &self.xyz[z as usize]);
                                let d = dot(&q, &q).sqrt();
                                if d < best.0 {
                                    best = (d, z);
                                }
                            }
                        }
                    }
                }
            }
            if best.1 != NONE && best.0 / pu.scale < PILEUP_R {
                let n = pu.count.entry(best.1).or_insert(0);
                *n += 1;
                if *n > PILEUP_N && over.is_none() {
                    over = Some((best.1, pu.r));
                }
            }
        }
        let Some((z, r)) = over else { return Ok(()) };
        let pz = self.xyz[z as usize];
        let ends = &self.seg_ends[z as usize];
        let mut angle = f64::INFINITY;
        for i in 0..ends.len() {
            for j in i + 1..ends.len() {
                let (a, b) = (sub3(&self.xyz[ends[i] as usize], &pz), sub3(&self.xyz[ends[j] as usize], &pz));
                let c = dot(&a, &b) / (dot(&a, &a).sqrt() * dot(&b, &b).sqrt());
                angle = angle.min(c.clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        Err(format!("refinement: the input's small angle at vertex {z} (its segments meet at {angle:.3} degrees at the \
                     least) cannot be refined: more than {PILEUP_N} points were split towards that vertex, all within \
                     {r:.1e} of it, without end; widen the angles at that vertex or join its segments in one facet"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plc::Plc;

    fn cube(a: f64) -> Plc {
        let mut points = Vec::new();
        for z in [0.0, a] {
            for (x, y) in [(0.0, 0.0), (a, 0.0), (a, a), (0.0, a)] {
                points.push([x, y, z]);
            }
        }
        let mut facets = vec![vec![vec![0, 1, 2, 3]], vec![vec![4, 5, 6, 7]]];
        for k in 0..4u32 {
            let (p, q) = (k, (k + 1) % 4);
            facets.push(vec![vec![p, q, q + 4, p + 4]]);
        }
        Plc { points, segments: Vec::new(), facets }
    }

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    fn locate(st: &mut State<'_>, p: u32) -> u32 {
        for t in 0..st.cx.tets.len() as u32 {
            if !st.cx.alive[t as usize] || !st.inside[t as usize] {
                continue;
            }
            let w = st.cx.tets[t as usize];
            if (0..4).all(|i| { let f = face(&w, i); st.orient([f[0], f[1], f[2], p]) > 0 }) {
                return t;
            }
        }
        panic!("no tetrahedron holds point {p} strictly");
    }

    fn insert_delaunay(st: &mut State<'_>, x: P3) -> u32 {
        let p = st.new_point(SPoint::vol(x));
        let t = locate(st, p);
        let cav = st.cavity(p, &[t], &[]);
        assert!(st.insert(p, &cav, &[]).unwrap(), "background point {x:?} not inserted");
        p
    }

    fn find_tet(st: &State<'_>, v: [u32; 4]) -> Option<u32> {
        let mut want = v;
        want.sort_unstable();
        (0..st.cx.tets.len()).find(|&t| {
            let mut w = st.cx.tets[t];
            w.sort_unstable();
            st.cx.alive[t] && w == want
        }).map(|t| t as u32)
    }

    /// The state behind the cascade on the small-angle fan surface (M8 prototype, 2026-11-30):
    /// a tetrahedron t whose circumcentre lies, in doubles, a few ulps from a vertex q that
    /// is not in t's closure, t having survived q's insertion (there the cavity reached the
    /// tetrahedron next to t only by the star-shaped growth, and the Delaunay flips could not
    /// remove t). Here: a Delaunay background, an obtuse t whose circumcentre lies just
    /// beyond one face, and q one ulp from that circumcentre, inserted by a 1-4 split of the
    /// tetrahedron holding it (no flips), so that t keeps q in its circumsphere.
    fn split_next_to_vertex(st: &mut State<'_>) -> Result<RefineStats, String> {
        split_beside_vertex(st, 0.0)
    }

    /// The same with the vertex 0.0112 circumradii from the circumcentre, the farthest that
    /// started a pile-up Studio refused (NEAR_VERTEX).
    fn split_near_vertex(st: &mut State<'_>) -> Result<RefineStats, String> {
        split_beside_vertex(st, 0.0112)
    }

    fn split_beside_vertex(st: &mut State<'_>, off: f64) -> Result<RefineStats, String> {
        let mut seed = 7u64;
        for i in 1..8 {
            for j in 1..8 {
                for k in 1..8 {
                    let x = [i, j, k].map(|n| n as f64 * 0.5 + 0.1 * (lcg(&mut seed) - 0.5));
                    insert_delaunay(st, x);
                }
            }
        }
        // t: an equilateral base of circumradius 0.1 (turned off the axes) and an apex 0.09
        // above its centre, so that the circumcentre lies 0.0106 below the base
        let o = [2.25, 2.27, 2.23];
        let mut v = [0u32; 4];
        for (i, a) in [0.3f64, 2.4, 4.5].iter().enumerate() {
            v[i] = insert_delaunay(st, [o[0] + 0.1 * a.cos(), o[1] + 0.1 * a.sin(), o[2]]);
        }
        v[3] = insert_delaunay(st, [o[0], o[1], o[2] + 0.09]);
        let t = find_tet(st, v).expect("t is a tetrahedron of the Delaunay background");
        let c = circumcentre(v.map(|x| st.xyz[x as usize])).unwrap();
        let rt = dot(&sub3(&c, &st.xyz[v[0] as usize]), &sub3(&c, &st.xyz[v[0] as usize])).sqrt();
        let q = st.new_point(SPoint::vol([c[0], f64::from_bits((c[1] + off * rt).to_bits() + 1), c[2]]));
        let h = locate(st, q);
        assert_ne!(h, t, "the circumcentre lies outside t");
        let w = st.cx.tets[h as usize];
        let label = (st.inside[h as usize], st.hsz[h as usize]);
        st.cx.remove(h);
        for i in 0..4 {
            let f = face(&w, i);
            let id = st.cx.add([f[0], f[1], f[2], q]);
            if id as usize >= st.inside.len() {
                st.inside.resize(id as usize + 1, false);
                st.hsz.resize(id as usize + 1, 0.0);
            }
            st.inside[id as usize] = label.0;
            st.hsz[id as usize] = label.1;
        }
        st.rins[q as usize] = 0.01;
        assert!(st.cx.alive[t as usize] && st.g.insphere_sos([v[0], v[1], v[2], v[3], q]) > 0,
                "t survives q's insertion with q in its circumsphere");
        let n = st.xyz.len();
        let volume_points = st.stats.volume_points;
        let queued = (st.tetq.len(), st.dihq.len(), st.subq.len(), st.segq.len());
        st.split_tet(t)?;
        assert_eq!(st.stats.near_vertex_skips, 1);
        assert_eq!((st.tetq.len(), st.dihq.len(), st.subq.len(), st.segq.len()), queued, "t is not tried again");
        let qx = st.xyz[q as usize];
        let near: Vec<u32> = (0..st.xyz.len() as u32).filter(|&x| x != q && {
            let d = sub3(&st.xyz[x as usize], &qx);
            dot(&d, &d).sqrt() <= rt * NEAR_VERTEX
        }).collect();
        assert!(near.is_empty(), "points {near:?} inserted within NEAR_VERTEX r of vertex {q}");
        assert_eq!((st.xyz.len(), st.stats.volume_points), (n, volume_points), "no point is inserted");
        Ok(st.stats)
    }

    /// Two points that take each other out, put in in turn as two circumcentres did without end: each one's
    /// cavity is the other's star. The place is noted when its point is first lost, each return is counted, and
    /// after PUT_BACK_MAX of them the place is refused; a tetrahedron whose circumcentre is such a place is
    /// left, with no point put in; past PUT_BACK_ASKS the input is refused, naming the place and the facets there.
    fn points_that_take_each_other_out(st: &mut State<'_>) -> Result<RefineStats, String> {
        let mut seed = 7u64;
        for i in 1..8 {
            for j in 1..8 {
                for k in 1..8 {
                    let x = [i, j, k].map(|n| n as f64 * 0.5 + 0.1 * (lcg(&mut seed) - 0.5));
                    insert_delaunay(st, x);
                }
            }
        }
        let places = [[2.25, 2.27, 2.23], [2.26, 2.265, 2.235]];
        let mut last = insert_delaunay(st, places[0]);
        let star = |st: &State<'_>, v: u32| -> Vec<u32> {
            st.cx.star[v as usize].iter().copied().filter(|&t| st.cx.alive[t as usize]).collect()
        };
        let mut puts = [1u32, 0];
        for turn in 1.. {
            let i = turn % 2;
            let p = st.new_point(SPoint::vol(places[i]));
            let cav = star(st, last);
            assert!(!cav.is_empty(), "the last point is in the mesh");
            if st.put_back_enough(p, cav[0])? {
                st.drop_point(p);
                break;
            }
            assert!(st.insert(p, &cav, &[])?, "each place sees the whole of the other's star");
            assert!(star(st, last).is_empty(), "the point put in takes the last one out");
            puts[i] += 1;
            last = p;
            assert!(turn < 1000, "the two points replace each other without end");
        }
        // one was there first and was then put back PUT_BACK_MAX times; the other as often as it had its turn
        assert_eq!(puts, [PUT_BACK_MAX + 1, PUT_BACK_MAX + 1]);
        assert_eq!((st.stats.most_put_back, st.stats.put_back_skips), (PUT_BACK_MAX, 1));
        assert_eq!(st.stats.lost_points, 2 * PUT_BACK_MAX + 1);

        // split_tet asks: the same tetrahedron is split once its circumcentre is no such place
        let splits = |st: &mut State<'_>, t: u32| -> Result<bool, String> {
            let n = st.stats.volume_points;
            st.split_tet(t)?;
            Ok(st.stats.volume_points > n)
        };
        let (t, k) = (0..st.cx.tets.len() as u32).filter(|&t| st.cx.alive[t as usize] && st.inside[t as usize]).find_map(|t| {
            let v = st.cx.tets[t as usize];
            let c = circumcentre(v.map(|x| st.xyz[x as usize]))?;
            let middle = c.iter().all(|x| (1.0..3.0).contains(x));
            (middle && !v.contains(&last) && !st.below_floor(&v)).then(|| (t, st.place_of(&c)))
        }).expect("a tetrahedron in the middle of the cube");
        st.lost.insert(k, (PUT_BACK_MAX, 0));
        assert!(!splits(st, t)?, "its place has been used PUT_BACK_MAX times");
        assert_eq!(st.stats.put_back_skips, 2);
        assert!(st.cx.alive[t as usize]);
        st.lost.insert(k, (PUT_BACK_MAX, PUT_BACK_ASKS - 1));
        let e = st.split_tet(t).expect_err("a place asked for without end ends the refinement");
        assert!(e.starts_with("refinement: the same point, near ("), "{e}");
        assert!(e.contains("the input facets beside it"), "{e}");
        st.lost.remove(&k);
        assert!(splits(st, t)?, "without the count it is split");
        Ok(st.stats)
    }

    #[test]
    fn a_point_is_put_back_where_one_was_lost_a_limited_number_of_times() {
        TEST_HOOK.with(|h| h.set(Some(points_that_take_each_other_out)));
        let plc = cube(4.0);
        let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
        let opt = RefineOptions { h: 0.0, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
        refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
    }

    /// A prism over a triangle with a 10-degree corner at input vertex 0 = (0, 0, 0); the largest absolute
    /// coordinate is 4, so P(N)'s radius is 4 PILEUP_R.
    fn wedge() -> Plc {
        let t = 10f64.to_radians().tan();
        let mut points = Vec::new();
        for z in [0.0, 1.0] {
            points.extend([[0.0, 0.0, z], [4.0, 0.0, z], [4.0, 4.0 * t, z]]);
        }
        let facets = vec![vec![vec![0, 1, 2]], vec![vec![3, 4, 5]], vec![vec![0, 1, 4, 3]], vec![vec![1, 2, 5, 4]],
                          vec![vec![2, 0, 3, 5]]];
        Plc { points, segments: Vec::new(), facets }
    }

    /// PILEUP_N points within the radius of a small-angle apex pass; a point at 1.5 radii is not counted; the
    /// next point within the radius is refused, naming the vertex and its angle.
    fn pile_up_at_apex(st: &mut State<'_>) -> Result<RefineStats, String> {
        assert!(st.small_apex[0], "vertex 0 is the apex of a small input angle");
        assert!(st.pileup.is_some(), "P(N) is set up");
        let r = PILEUP_R * 4.0;
        for i in 0..PILEUP_N {
            let d = 0.9 * r * (i + 1) as f64 / PILEUP_N as f64;
            st.new_point(SPoint::vol([d, 0.5 * d * 10f64.to_radians().tan(), 0.0]));
        }
        st.check_pileup().expect("PILEUP_N points at one apex are allowed");
        st.new_point(SPoint::vol([1.5 * r, 0.0, 0.0]));
        st.check_pileup().expect("a point beyond the radius is not counted");
        st.new_point(SPoint::vol([0.5 * r, 0.0, 0.0]));
        let e = st.check_pileup().expect_err("point PILEUP_N + 1 at one apex is refused");
        assert!(e.starts_with("refinement: the input's small angle at vertex 0 (its segments meet at 10.000 degrees"), "{e}");
        assert!(e.contains(&format!("more than {PILEUP_N} points")), "{e}");
        Ok(st.stats)
    }

    /// P(N) counts the points split towards one apex of a small input angle and refuses the input past PILEUP_N.
    #[test]
    fn pile_up_at_a_small_angle_apex_is_refused_past_pileup_n() {
        TEST_HOOK.with(|h| h.set(Some(pile_up_at_apex)));
        let plc = wedge();
        let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
        let opt = RefineOptions { h: 0.0, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
        refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
    }

    /// A later flip pass visits what changed since the one before; one that lists everything
    /// again makes the same flips, since what did not change is refused again.
    #[test]
    fn flip_passes_over_what_changed_are_those_over_everything() {
        let run = |h: f64, all: bool| {
            TEST_LIST_ALL.with(|x| x.set(all));
            let plc = cube(1.0);
            let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
            let opt = RefineOptions { h, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
            let r = refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
            TEST_LIST_ALL.with(|x| x.set(false));
            (b.tets, b.plc.rec.s.iter().map(|q| [q.t, q.u, q.p[0], q.p[1], q.p[2]].map(f64::to_bits)).collect::<Vec<_>>(),
             [r.flips, r.edge_removals, r.smooth_moves])
        };
        for h in [0.3, 0.2, 0.13, 0.1] {
            let (some, all) = (run(h, false), run(h, true));
            assert!(all.2[0] > 0 && all.2[1] > 0);
            assert!(some == all, "h {h}: {:?} {:?}", some.2, all.2);
        }
    }

    /// Every cavity of a refinement, and what a point encroaches there, are those of the plain
    /// search (`check_cavity`, which runs in every test of this file).
    #[test]
    fn cavities_are_those_of_the_plain_search() {
        for (plc, h) in [(cube(1.0), 0.1), (wedge(), 0.1)] {
            CHECKED.set([0; 3]);
            let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
            let opt = RefineOptions { h, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
            refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
            let [n, faces, edges] = CHECKED.get();
            assert!(n > 1000 && faces > 100 && edges > 100, "{n} cavities, {faces} and {edges} encroached");
        }
    }

    /// Every slide of a facet or segment point ends where the plain rules put it (`plain_slide`,
    /// which runs in every test of this file).
    #[test]
    fn slides_end_where_the_plain_rules_put_them() {
        for (plc, h) in [(cube(1.0), 0.1), (wedge(), 0.2)] {
            SLID.set([0; 2]);
            let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
            let opt = RefineOptions { h, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
            refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
            let [asked, moved] = SLID.get();
            assert!(moved > 100 && asked > moved + 100, "{asked} asked, {moved} moved");
        }
    }

    /// A tetrahedron's circumcentre within SAME_POINT times its circumradius of a vertex of
    /// the tetrahedron holding it is that vertex: no point goes in there (an edge 1e12 times
    /// shorter than the circumradius, and a ratio cascade from it).
    #[test]
    fn circumcentre_at_a_vertex_in_rounding_is_that_vertex() {
        run_on_a_cube(split_next_to_vertex);
    }

    /// Nor one next to a vertex (NEAR_VERTEX): the short edge would fill the space round it.
    #[test]
    fn circumcentre_near_a_vertex_is_not_inserted() {
        run_on_a_cube(split_near_vertex);
    }

    fn run_on_a_cube(hook: TestHook) {
        TEST_HOOK.with(|h| h.set(Some(hook)));
        let plc = cube(4.0);
        let mut b = crate::facetrec::recover_boundary(&plc, 60).unwrap();
        let opt = RefineOptions { h: 0.0, alpha: 1.0, ratio: 2.0, protect: true, max_points: 1_000_000, threads: 1 };
        refine(&plc, &mut b, opt, &[], &[], &[], None).unwrap();
    }
}
