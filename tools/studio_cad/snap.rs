// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Vertex gaps of an imported solid closed before the kernel's repair (CAD document version 7
//! section 4, as amended in stage 5d): a vertex that lies off its edges' curves by at most the
//! repair gap is moved to the point those curves share.
//!
//! A STEP reader sets each edge's interval, and its pcurves, from where the file's vertex projects
//! onto the edge's curve. A vertex written a little off its edges therefore leaves the edges' ends
//! apart by its offset, and the pinned kernel's repair, which re-centres the vertex on those ends,
//! leaves it off by most of the offset: more than the 1e-4 mm SMLib excuses (its test #82). When
//! the curves meet, the vertex belongs where they meet: it is moved there, each incident edge's
//! interval ends at that point's parameter, and the edge's pcurves end there too (the same curves,
//! re-ended exactly; the record requires a pcurve's interval to be its edge's).

use kernel::api::record::brep::{Brep, Curve, Curve2};
use kernel::api::record::Vec3;
use solidcraft_kernel as kernel;

/// The largest distance (mm) from the point the curves share to any of them: they meet.
const MEET_MM: f64 = 1e-7;

/// What [`snap_vertices`] did.
pub struct Snapped {
    pub body: kernel::Body,
    /// Vertices moved.
    pub moved: usize,
    /// The largest move, mm.
    pub largest: f64,
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn len(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The parameter range a curve takes values on: a spline's knots, a polyline's points; others
/// (lines, circles, ellipses) take any parameter.
fn curve_domain(c: &Curve) -> Option<[f64; 2]> {
    let knotted = |knots: &[f64], count: usize| {
        let degree = knots.len().checked_sub(count + 1)?;
        Some([*knots.get(degree)?, *knots.get(count)?])
    };
    match c {
        Curve::Spline { knots, points } => knotted(knots, points.len()),
        Curve::RationalSpline { knots, homogeneous } => knotted(knots, homogeneous.len()),
        Curve::Polyline { points } => Some([0., points.len().saturating_sub(1) as f64]),
        Curve::SurfaceIntersection { .. } => Some([f64::NAN, f64::NAN]),
        _ => Some([f64::NEG_INFINITY, f64::INFINITY]),
    }
}

/// The point of the edge's curve nearest `p`, from parameter `t`, by Gauss–Newton steps on the
/// curve (not clamped to the edge's interval): its parameter and the point.
fn project(curve: &kernel::EdgeCurve, p: Vec3, mut t: f64, h: f64) -> Option<(f64, Vec3)> {
    for _ in 0..50 {
        let c = curve.point(t)?;
        let d = sub(curve.point(t + h)?, curve.point(t - h)?);
        let d = Vec3::new(d.x / (2. * h), d.y / (2. * h), d.z / (2. * h));
        let dd = dot(d, d);
        if !(dd > 0.) {
            return None;
        }
        let step = dot(sub(p, c), d) / dd;
        t += step;
        if step.abs() <= 1e-15 * (1. + t.abs()) {
            break;
        }
    }
    Some((t, curve.point(t)?))
}

/// A clamped B-spline's (or the homogeneous form of a rational one's) control points re-ended at
/// parameter `t` on its last end: the same curve, its domain ending at `t` (before or past the old
/// end). Control points whose polar arguments lie before the span holding `t` stay; the rest are
/// the polar form (blossom) of that span's polynomial at the new knots.
fn reend_last(knots: &[f64], ctrl: &[Vec<f64>], t: f64) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let n = ctrl.len();
    let p = knots.len().checked_sub(n + 1)?;
    if p == 0 || n <= p || !(t > knots[p]) {
        return None;
    }
    // the span [knots[k], knots[k + 1]] whose polynomial holds t (the last one past the end)
    let k = (p..n).rev().find(|&i| knots[i] < t)?;
    if !(knots[k + 1] > knots[k]) {
        return None;
    }
    let blossom = |args: &[f64]| -> Vec<f64> {
        let mut d: Vec<Vec<f64>> = (k - p..=k).map(|j| ctrl[j].clone()).collect();
        for (r, &a) in (1..=p).zip(args) {
            for j in (k - p + r..=k).rev() {
                let i = j - (k - p);
                let alpha = (a - knots[j]) / (knots[j + p + 1 - r] - knots[j]);
                let prev = d[i - 1].clone();
                for (x, y) in d[i].iter_mut().zip(prev) {
                    *x = (1. - alpha) * y + alpha * *x;
                }
            }
        }
        d[p].clone()
    };
    let mut new_knots: Vec<f64> = knots[..=k].to_vec();
    new_knots.extend(std::iter::repeat_n(t, p + 1));
    let m = new_knots.len() - p - 1;
    let mut new_ctrl = Vec::with_capacity(m);
    for i in 0..m {
        if i + p <= k {
            new_ctrl.push(ctrl[i].clone());
        } else {
            new_ctrl.push(blossom(&new_knots[i + 1..=i + p]));
        }
    }
    Some((new_knots, new_ctrl))
}

/// [`reend_last`] at either end: the first end by mirroring the parameter.
fn reend(knots: &[f64], ctrl: &[Vec<f64>], last: bool, t: f64) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    if last {
        return reend_last(knots, ctrl, t);
    }
    let mirrored: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
    let reversed: Vec<Vec<f64>> = ctrl.iter().rev().cloned().collect();
    let (k, c) = reend_last(&mirrored, &reversed, -t)?;
    Some((k.iter().rev().map(|k| -k).collect(), c.into_iter().rev().collect()))
}

fn reend_pcurve(c: &Curve2, last: bool, t: f64) -> Option<Curve2> {
    Some(match c {
        Curve2::Spline { knots, points } => {
            let ctrl: Vec<Vec<f64>> = points.iter().map(|p| p.to_vec()).collect();
            let (knots, ctrl) = reend(knots, &ctrl, last, t)?;
            Curve2::Spline { knots, points: ctrl.iter().map(|p| [p[0], p[1]]).collect() }
        }
        Curve2::RationalSpline { knots, homogeneous } => {
            let ctrl: Vec<Vec<f64>> = homogeneous.iter().map(|p| p.to_vec()).collect();
            let (knots, ctrl) = reend(knots, &ctrl, last, t)?;
            Curve2::RationalSpline { knots, homogeneous: ctrl.iter().map(|p| [p[0], p[1], p[2]]).collect() }
        }
    })
}

/// A vertex of `body` moved to where its edges' curves meet, with its edges and their pcurves
/// re-ended there; `None` when its curves do not meet within [`MEET_MM`], the move is more than
/// `gap`, or an edge or pcurve cannot be re-ended.
fn snap_one(body: &kernel::Body, record: &mut Brep, v: usize, gap: f64) -> Option<f64> {
    let at = v3(record.vertices.get(v)?.point);
    let incident: Vec<(usize, bool)> = record
        .edges
        .iter()
        .enumerate()
        .filter_map(|(e, edge)| match edge.vertices {
            [a, b] if a == b && a as usize == v => Some(None),
            [_, b] if b as usize == v => Some(Some((e, true))),
            [a, _] if a as usize == v => Some(Some((e, false))),
            _ => None,
        })
        .collect::<Option<_>>()?;
    if incident.len() < 2 {
        return None;
    }
    let curves: Vec<(kernel::EdgeCurve, f64, f64)> = incident
        .iter()
        .map(|&(e, last)| {
            let c = body.edge_curve(e)?;
            let [t0, t1] = c.interval();
            Some((c, if last { t1 } else { t0 }, 1e-6 * (t1 - t0).abs().max(1e-12)))
        })
        .collect::<Option<_>>()?;
    // averaged projections onto the curves: the point they share, when they meet
    let mut x = at;
    let mut ts: Vec<f64> = curves.iter().map(|c| c.1).collect();
    for _ in 0..500 {
        let mut sum = Vec3::new(0., 0., 0.);
        for (k, (c, _, h)) in curves.iter().enumerate() {
            let (t, q) = project(c, x, ts[k], *h)?;
            ts[k] = t;
            sum = Vec3::new(sum.x + q.x, sum.y + q.y, sum.z + q.z);
        }
        let n = curves.len() as f64;
        let next = Vec3::new(sum.x / n, sum.y / n, sum.z / n);
        let step = len(sub(next, x));
        x = next;
        if step <= 1e-15 * (1. + len(x)) {
            break;
        }
    }
    let mut residual: f64 = 0.;
    for (k, (c, _, h)) in curves.iter().enumerate() {
        let (t, q) = project(c, x, ts[k], *h)?;
        ts[k] = t;
        residual = residual.max(len(sub(q, x)));
    }
    let moved = len(sub(x, at));
    if residual > MEET_MM || moved > gap {
        return None;
    }
    let mut tolerance: f64 = 1e-7;
    for (k, &(e, last)) in incident.iter().enumerate() {
        let edge = &mut record.edges[e];
        let domain = curve_domain(edge.parameters())?;
        if !(ts[k] >= domain[0] && ts[k] <= domain[1]) {
            return None;
        }
        let end = usize::from(last);
        edge.interval[end] = ts[k];
        if !(edge.interval[0] < edge.interval[1]) {
            return None;
        }
        tolerance = tolerance.max(edge.tolerance);
        let uses = edge.uses.clone();
        for u in uses {
            let face = record.faces.get_mut(u.face as usize)?;
            let kernel::api::record::brep::Loop::Edges { edges } = face.loops.get_mut(u.r#loop as usize)? else {
                return None;
            };
            let oriented = edges.get_mut(u.position as usize)?;
            oriented.pcurve = reend_pcurve(&oriented.pcurve, last, ts[k])?;
        }
    }
    let vertex = &mut record.vertices[v];
    vertex.point = [x.x, x.y, x.z];
    vertex.tolerance = tolerance;
    Some(moved)
}

/// Every vertex of `body` that lies off its edges' curves, moved to where they meet when that is
/// at most `gap` (mm) away ([`snap_one`]); `None` when no vertex moved.
pub fn snap_vertices(body: &kernel::Body, gap: f64) -> Option<Snapped> {
    let mut record = kernel::brep_record(body).ok()?;
    let mut moved = 0;
    let mut largest: f64 = 0.;
    for v in 0..record.vertices.len() {
        let off = (0..record.edges.len()).filter(|&e| record.edges[e].vertices.contains(&(v as u32))).any(|e| {
            let at = v3(record.vertices[v].point);
            body.edge_curve(e).is_some_and(|c| {
                let [t0, t1] = c.interval();
                let t = if record.edges[e].vertices[1] as usize == v { t1 } else { t0 };
                project(&c, at, t, 1e-6 * (t1 - t0).abs().max(1e-12)).is_some_and(|(_, q)| len(sub(q, at)) > MEET_MM)
            })
        });
        if !off {
            continue;
        }
        let mut trial = record.clone();
        if let Some(d) = snap_one(body, &mut trial, v, gap) {
            record = trial;
            moved += 1;
            largest = largest.max(d);
        }
    }
    if moved == 0 {
        return None;
    }
    let body = kernel::Body::from_record(record).ok()?;
    Some(Snapped { body, moved, largest })
}
