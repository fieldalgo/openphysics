// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Points that thin strips of the input demand, estimated from the input alone before
//! boundary recovery.
//!
//! A thin strip: an input edge e = (a, b) of length L and an input edge f with no common
//! end point that runs along all of e a distance D away (a, the midpoint of e and b all
//! within D of f), the two joined through a shared neighbour (f has an end point next to a
//! or b) and on no common facet, so that facets meeting at those points fill the strip
//! between them. Two edges of one facet are `refine::thin_facets`' case and left to it. The thin
//! parts of one facet (`refine::thin_facets`) and the gaps between parts that do not
//! touch (`refine::thin_gaps`) are checked in refinement; a strip across several facets
//! (thin columns of a triangulated terrain, the side of a cylinder of many thin
//! rectangles) was not, and refinement ran for hours there before it reached the point
//! cap. As in `thin_facets`, e ends in pieces of about 2D: L / (2D) pieces, L / (2D) - 1
//! new points. The estimate is that sum over the edges with a strip. It counts only points
//! on input edges (none on facets or inside), only partners along the whole edge, only
//! two steps away in the edge graph, and skips vertices of more than `HUB_DEGREE` edges
//! (the centre of a fan), so refinement needs more points than it says: it is a lower
//! estimate, not a bound. When it exceeds the point cap (the given `max_points`, or the
//! largest cap refinement derives), meshing ends at once with the error the cap would give.

use crate::predicates::P3;

/// The largest point cap refinement derives when `max_points` is 0.
pub const DERIVED_CAP_MAX: usize = 5_000_000;

/// Vertices with more edges than this are not expanded when looking for a partner edge
/// (a fan centre has one edge per fan triangle): a cost bound; skipping only lowers the
/// estimate.
pub const HUB_DEGREE: usize = 64;

/// The estimate and its largest term.
#[derive(Debug, Default, Clone)]
pub struct Demand {
    /// Estimated points along thin strips (sum over edges of L / (2D) - 1 where positive).
    pub estimate: f64,
    /// The edge with the largest term, its partner, their distance D and the edge's length.
    pub top: Option<((u32, u32), (u32, u32), f64, f64, f64)>,
}

fn sub(a: &P3, b: &P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: &P3, b: &P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Distance from x to segment [c, d].
fn seg_dist(x: &P3, c: &P3, d: &P3) -> f64 {
    let u = sub(d, c);
    let uu = dot(&u, &u);
    let t = if uu > 0.0 { (dot(&sub(x, c), &u) / uu).clamp(0.0, 1.0) } else { 0.0 };
    let q: P3 = std::array::from_fn(|k| c[k] + t * u[k]);
    let e = sub(x, &q);
    dot(&e, &e).sqrt()
}

/// The thin-strip estimate of a PLC: `facets` as loops of point indices, `segments` extra
/// edges, `locked` facets whose edges get no points (left out).
pub fn thin_strips(points: &[P3], segments: &[[u32; 2]], facets: &[Vec<Vec<u32>>], locked: &[u32]) -> Demand {
    let ek = |a: u32, b: u32| if a < b { (a, b) } else { (b, a) };
    let mut is_locked = vec![false; facets.len()];
    for &f in locked {
        if let Some(x) = is_locked.get_mut(f as usize) {
            *x = true;
        }
    }
    let mut locked_edges: Vec<(u32, u32)> = Vec::new();
    let mut edges: Vec<(u32, u32)> = Vec::new();
    // (edge, facet) for every loop edge of an unlocked facet
    let mut on_facet: Vec<((u32, u32), u32)> = Vec::new();
    for (fi, loops) in facets.iter().enumerate() {
        for lp in loops {
            for i in 0..lp.len() {
                let (a, b) = (lp[i], lp[(i + 1) % lp.len()]);
                if a == b {
                    continue;
                }
                if is_locked[fi] {
                    locked_edges.push(ek(a, b));
                } else {
                    edges.push(ek(a, b));
                    on_facet.push((ek(a, b), fi as u32));
                }
            }
        }
    }
    edges.extend(segments.iter().filter(|s| s[0] != s[1]).map(|s| ek(s[0], s[1])));
    edges.sort_unstable();
    edges.dedup();
    locked_edges.sort_unstable();
    locked_edges.dedup();
    edges.retain(|e| locked_edges.binary_search(e).is_err());
    // the facets of each edge (CSR by edge index): two edges of one facet are thin_facets' case
    on_facet.sort_unstable();
    on_facet.dedup();
    let mut fstart = vec![0usize; edges.len() + 1];
    let mut fids: Vec<u32> = Vec::with_capacity(on_facet.len());
    {
        let mut j = 0;
        for (i, e) in edges.iter().enumerate() {
            while j < on_facet.len() && on_facet[j].0 < *e {
                j += 1;
            }
            while j < on_facet.len() && on_facet[j].0 == *e {
                fids.push(on_facet[j].1);
                j += 1;
            }
            fstart[i + 1] = fids.len();
        }
    }
    let facets_of = |i: usize| &fids[fstart[i]..fstart[i + 1]];
    let n = points.len();
    if edges.iter().any(|e| e.1 as usize >= n) {
        return Demand::default(); // the PLC check refuses it
    }
    // edges at each vertex (CSR)
    let mut start = vec![0usize; n + 1];
    for &(a, b) in &edges {
        start[a as usize + 1] += 1;
        start[b as usize + 1] += 1;
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut fill = start.clone();
    let mut at = vec![0u32; 2 * edges.len()];
    for (i, &(a, b)) in edges.iter().enumerate() {
        for v in [a, b] {
            at[fill[v as usize]] = i as u32;
            fill[v as usize] += 1;
        }
    }
    let star = |v: u32| &at[start[v as usize]..start[v as usize + 1]];
    let mut d = Demand::default();
    let mut top = 0.0f64;
    for (ei, &(a, b)) in edges.iter().enumerate() {
        let (pa, pb) = (points[a as usize], points[b as usize]);
        let ab = sub(&pb, &pa);
        let len = dot(&ab, &ab).sqrt();
        if !(len > 0.0 && len.is_finite()) {
            continue;
        }
        let pm: P3 = std::array::from_fn(|k| pa[k] + 0.5 * ab[k]);
        // only partners closer than L / 2 give a positive term
        let mut best = len / 2.0;
        let mut partner = None;
        for x in [a, b] {
            if star(x).len() > HUB_DEGREE {
                continue;
            }
            for &g in star(x) {
                let (g0, g1) = edges[g as usize];
                let v = if g0 == x { g1 } else { g0 };
                if v == a || v == b || star(v).len() > HUB_DEGREE {
                    continue;
                }
                for &fe in star(v) {
                    let (c, dd) = edges[fe as usize];
                    if c == a || c == b || dd == a || dd == b {
                        continue;
                    }
                    // two edges of one facet: left to thin_facets (refinement, the actual cap)
                    if facets_of(fe as usize).iter().any(|x| facets_of(ei).contains(x)) {
                        continue;
                    }
                    let (pc, pd) = (points[c as usize], points[dd as usize]);
                    let mut far = seg_dist(&pa, &pc, &pd);
                    if !(far < best) {
                        continue;
                    }
                    far = far.max(seg_dist(&pb, &pc, &pd));
                    if !(far < best) {
                        continue;
                    }
                    far = far.max(seg_dist(&pm, &pc, &pd));
                    if far < best && far > 0.0 {
                        best = far;
                        partner = Some((c, dd));
                    }
                }
            }
        }
        if let Some(p) = partner {
            let term = len / (2.0 * best) - 1.0;
            if term > 0.0 {
                d.estimate += term;
                if term > top {
                    top = term;
                    d.top = Some(((a, b), p, best, len, term));
                }
            }
        }
    }
    d
}

/// The point cap refinement derives with a size, from the input alone: 20 x (volume / h^3)
/// + 200 x (facet area / h^2) + 100 x (input points), between 1000 and `DERIVED_CAP_MAX`.
/// `h` is the smallest size given (refinement's is no smaller), the volume that of the
/// points' bounding box (the volume refinement counts lies inside it) and the facet area
/// the facets' own (outer loop less holes, the area of the subfacets refinement counts);
/// only the points boundary recovery adds are not counted (100 each in refinement's cap).
pub fn input_cap(points: &[P3], facets: &[Vec<Vec<u32>>], h: f64) -> usize {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let vol = if points.is_empty() { 0.0 } else { (0..3).map(|k| hi[k] - lo[k]).product::<f64>() };
    // a loop's area by Newell's normal (any planar polygon, either winding)
    let loop_area = |lp: &[u32]| -> f64 {
        let mut n = [0.0f64; 3];
        for i in 0..lp.len() {
            let (p, q) = (points[lp[i] as usize], points[lp[(i + 1) % lp.len()] as usize]);
            n[0] += (p[1] - q[1]) * (p[2] + q[2]);
            n[1] += (p[2] - q[2]) * (p[0] + q[0]);
            n[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt() / 2.0
    };
    let area: f64 = facets.iter().filter(|f| !f.is_empty()).map(|f| {
        (loop_area(&f[0]) - f[1..].iter().map(|lp| loop_area(lp)).sum::<f64>()).max(0.0)
    }).sum();
    let est = 20.0 * vol / h.powi(3) + 200.0 * area / h.powi(2) + 100.0 * points.len() as f64;
    (est.min(DERIVED_CAP_MAX as f64) as usize).max(1000)
}

/// Refuses a PLC whose thin-strip estimate exceeds the point cap: `max_points`; when it is
/// 0, with a size (`h` > 0, the smallest size given) the cap derived from the input alone
/// (`input_cap`), else the largest cap refinement derives.
pub fn check(points: &[P3], segments: &[[u32; 2]], facets: &[Vec<Vec<u32>>], locked: &[u32], max_points: usize,
             h: f64) -> Result<Demand, String> {
    let d = thin_strips(points, segments, facets, locked);
    let sized = max_points == 0 && h.is_finite() && h > 0.0;
    let cap = if max_points > 0 { max_points } else if sized { input_cap(points, facets, h) } else { DERIVED_CAP_MAX };
    if d.estimate > cap as f64 {
        let ((a, b), (c, e), dist, len, _) = d.top.unwrap();
        let which = if max_points > 0 {
            "max_points"
        } else if sized {
            "max_points, derived from the size"
        } else {
            "max_points, the largest derived cap"
        };
        return Err(format!("thin strips: input edges {a}-{b} and {c}-{e} run {dist:.3e} apart along {len:.3e}; \
                            refinement would need at least about {:.1e} points along such strips, more than the \
                            cap of {cap} ({which}); merge or widen those parts of the input", d.estimate));
    }
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn input_cap_of_a_cube() {
        // the unit cube, one square facet per side and one with a square hole of side 1/2:
        // 20 x 1 / h^3 + 200 x (6 - 1/4) / h^2 + 100 x 12
        let mut p: Vec<P3> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, (i >> 2) as f64]).collect();
        p.extend([[0.25, 0.25, 0.0], [0.75, 0.25, 0.0], [0.75, 0.75, 0.0], [0.25, 0.75, 0.0]]);
        let f = vec![vec![vec![0, 1, 3, 2], vec![8, 9, 10, 11]], vec![vec![4, 5, 7, 6]], vec![vec![0, 1, 5, 4]],
                     vec![vec![2, 3, 7, 6]], vec![vec![0, 2, 6, 4]], vec![vec![1, 3, 7, 5]]];
        assert_eq!(input_cap(&p, &f, 0.5), 160 + 4600 + 1200);
        assert_eq!(input_cap(&p, &f, 1.0), 2370);
        assert_eq!(input_cap(&p, &f, 1e-3), DERIVED_CAP_MAX);
        assert_eq!(input_cap(&p[..8], &f[1..2], 10.0), 1000);
    }

    /// A strip of n thin rectangles, each of two triangles: width w, height 1.
    fn strip(n: usize, w: f64) -> (Vec<P3>, Vec<Vec<Vec<u32>>>) {
        let mut p = Vec::new();
        for i in 0..=n {
            p.push([i as f64 * w, 0.0, 0.0]);
            p.push([i as f64 * w, 1.0, 0.0]);
        }
        let mut f = Vec::new();
        for i in 0..n as u32 {
            let (a, b, c, d) = (2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1);
            f.push(vec![vec![a, b, c]]);
            f.push(vec![vec![a, c, d]]);
        }
        (p, f)
    }

    #[test]
    fn a_strip_of_thin_rectangles_counts_its_long_edges() {
        let (p, f) = strip(10, 1e-3);
        let d = thin_strips(&p, &[], &f, &[]);
        // 11 long edges of length 1, each 1e-3 from a neighbour: 1 / 2e-3 - 1 each, and the
        // 10 diagonals, each about 1e-3 from the next one (the last 2e-3 from a long edge)
        assert!(d.estimate > 11.0 * 499.0 && d.estimate < 22.0 * 500.0, "{d:?}");
        assert!(check(&p, &[], &f, &[], 1000, 0.0).is_err());
        assert!(check(&p, &[], &f, &[], 0, 0.0).is_ok());
        let msg = check(&p, &[], &f, &[], 1000, 0.0).unwrap_err();
        assert!(msg.starts_with("thin strips: input edges"), "{msg}");
    }

    #[test]
    fn two_edges_of_one_facet_are_left_to_thin_facets() {
        // one thin rectangle as a single facet: its long edges are thin_facets' case
        let p = vec![[0.0, 0.0, 0.0], [1e-3, 0.0, 0.0], [1e-3, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let f = vec![vec![vec![0u32, 1, 2, 3]]];
        assert_eq!(thin_strips(&p, &[], &f, &[]).estimate, 0.0);
        // the same rectangle as two triangles is a strip across facets
        let f = vec![vec![vec![0u32, 1, 2]], vec![vec![0u32, 2, 3]]];
        assert!(thin_strips(&p, &[], &f, &[]).estimate > 400.0);
    }

    #[test]
    fn locked_facets_and_well_shaped_strips_count_nothing() {
        let (p, f) = strip(10, 1e-3);
        let all: Vec<u32> = (0..f.len() as u32).collect();
        assert_eq!(thin_strips(&p, &[], &f, &all).estimate, 0.0);
        let (p, f) = strip(10, 1.0);
        assert_eq!(thin_strips(&p, &[], &f, &[]).estimate, 0.0);
    }
}
