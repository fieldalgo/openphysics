// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The sketch steps of a replay (CAD document version 5, section 5): points, lines, arcs, circles
//! and construction curves under the section 5 constraints, the per-sketch diagnostics, the
//! profile of closed loops with holes and regions, and the extrusion tool swept from it.
//!
//! The solver is SolidCraft's. Every document constraint maps to one `ConstraintKind`. The
//! diagnostics are taken in document order: a constraint that cannot hold with the kept ones
//! before it is conflicting, one that they already imply is redundant, and neither is kept.
//! Each sketch is solved when the command loop reaches it, on the plane that planes.rs gives it.
use super::{Error, register};
use crate::document::{Arc, Circle, Line, Point, Rule};
use crate::planes::FeatureFrame;
use kernel::api::record::{Loop2, Plane, Region2, Seg2, Vec2};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use solidcraft_sketch::{ConstraintKind, CurveKind, Sketch, find_profiles_checked, solve};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::TAU;

/// The constraint kinds of contract section 5, with lengths in the document unit and angles in
/// degrees, as the document stores them.
pub enum Kind {
    Fixed {
        point: String,
    },
    Origin {
        point: String,
    },
    Coincident {
        points: [String; 2],
    },
    PointOn {
        point: String,
        curve: String,
    },
    Midpoint {
        point: String,
        line: String,
    },
    Horizontal {
        line: String,
    },
    Vertical {
        line: String,
    },
    Parallel {
        lines: [String; 2],
    },
    Perpendicular {
        lines: [String; 2],
    },
    Equal {
        curves: [String; 2],
    },
    Tangent {
        curves: [String; 2],
    },
    Concentric {
        curves: [String; 2],
    },
    Length {
        line: String,
        value: f64,
    },
    Coordinate {
        point: String,
        y: bool,
        value: f64,
    },
    Distance {
        from: String,
        to: String,
        value: f64,
    },
    Radius {
        curve: String,
        value: f64,
    },
    Diameter {
        curve: String,
        value: f64,
    },
    Angle {
        lines: [String; 2],
        value: f64,
    },
}

pub enum CurveIn {
    Line {
        start: String,
        end: String,
    },
    Arc {
        center: String,
        start: String,
        end: String,
    },
    Circle {
        center: String,
        r: f64,
    },
}

/// One sketch command, already checked against the schema by document.rs.
pub struct Input {
    pub id: String,
    /// Point ID and its stored position in the document unit.
    pub points: Vec<(String, [f64; 2])>,
    /// Curve ID, curve and whether it is construction geometry; lines, then arcs, then circles.
    pub curves: Vec<(String, CurveIn, bool)>,
    pub constraints: Vec<(String, Kind)>,
}

/// The diagnostics of contract section 5.
#[derive(Clone, Debug, PartialEq)]
pub struct Diagnostics {
    pub degrees_of_freedom: usize,
    pub free: Vec<String>,
    pub conflicting: Vec<String>,
    pub redundant: Vec<String>,
}

impl Diagnostics {
    pub fn usable(&self) -> bool {
        self.degrees_of_freedom == 0 && self.conflicting.is_empty() && self.redundant.is_empty()
    }
    pub fn to_json(&self) -> Value {
        json!({"degrees_of_freedom": self.degrees_of_freedom, "free": self.free,
               "conflicting": self.conflicting, "redundant": self.redundant})
    }
}

/// A sketch curve after the solve, in millimetres on the sketch plane.
#[derive(Clone, Copy, Debug)]
pub enum Curve {
    Line {
        a: Vec2,
        b: Vec2,
    },
    /// Counterclockwise from `a` to `b` about `c`.
    Arc {
        c: Vec2,
        a: Vec2,
        b: Vec2,
    },
    Circle {
        c: Vec2,
        r: f64,
    },
}

/// One region of a profile: the kernel region, and for every segment, the sketch curve that
/// it lies on (outer loop first, then each hole, in the region's order).
pub struct Region {
    pub region: Region2,
    #[allow(dead_code)]
    pub sources: Vec<Vec<String>>,
    /// The enclosed area (mm²): the outer loop minus the holes.
    pub area: f64,
}

/// A solved sketch.
pub struct Solved {
    pub id: String,
    pub diagnostics: Diagnostics,
    /// Point ID → solved position (mm), in document order.
    pub points: Vec<(String, Vec2)>,
    /// Curve ID → solved curve and whether it is construction geometry, in document order.
    pub curves: Vec<(String, Curve, bool)>,
    /// Endpoint classes: points that share a profile vertex (the same ID, or held together by
    /// a kept `coincident` or `origin` constraint) map to one representative.
    vertex: HashMap<String, String>,
}

/// Sketch-internal names: the solver's IDs share one namespace, and document IDs may be any
/// valid entity ID (even `origin`, which the solver's own origin point uses).
fn point_name(id: &str) -> String {
    format!("pt:{id}")
}
fn curve_name(id: &str) -> String {
    format!("cv:{id}")
}

fn dist(a: Vec2, b: Vec2) -> f64 {
    (a.x - b.x).hypot(a.y - b.y)
}

/// The geometry of a sketch with its constraints translated, before any is added to the solver.
struct Base {
    sk: Sketch,
    points: HashMap<String, usize>,
    curves: HashMap<String, usize>,
    /// Translated constraints in document order: document ID and the solver constraint.
    rules: Vec<(String, ConstraintKind)>,
    /// Document IDs of `coincident` and `origin` constraints, with the points they join
    /// (`None` is the plane origin).
    joins: HashMap<String, (String, Option<String>)>,
}

fn refusal(path: &str, message: impl Into<String>) -> Error {
    // The solver's messages name entities by their sketch-internal names.
    let message = message.into().replace("`pt:", "`").replace("`cv:", "`");
    Error::new("CAD_SCHEMA", path, message)
}

fn build(input: &Input, scale: f64, path: &str) -> Result<Base, Error> {
    let mut sk = Sketch::new();
    let mut points = HashMap::new();
    for (i, (id, xy)) in input.points.iter().enumerate() {
        let at = Vec2::new(xy[0] * scale, xy[1] * scale);
        let index = sk
            .add_point(at, Some(&point_name(id)))
            .map_err(|e| refusal(&format!("{path}/points/{i}"), e.to_string()))?;
        points.insert(id.clone(), index);
    }
    let point = |id: &str| points.get(id).copied();
    let mut curves = HashMap::new();
    for (id, curve, construction) in &input.curves {
        let name = curve_name(id);
        let unknown = || refusal(path, format!("Curve {id} names a point outside its sketch"));
        let added = match curve {
            CurveIn::Line { start, end } => {
                let (a, b) = (
                    point(start).ok_or_else(unknown)?,
                    point(end).ok_or_else(unknown)?,
                );
                sk.add_line_pts(a, b, Some(&name))
            }
            CurveIn::Arc { center, start, end } => {
                let [c, a, b] = [center, start, end].map(|p| point(p));
                let (c, a, b) = (
                    c.ok_or_else(unknown)?,
                    a.ok_or_else(unknown)?,
                    b.ok_or_else(unknown)?,
                );
                if a == b || a == c || b == c {
                    return Err(refusal(
                        path,
                        format!("Arc {id} needs three distinct points"),
                    ));
                }
                let pos = |i: usize| sk.points[i].pos;
                sk.add_arc(
                    pos(c),
                    pos(a),
                    pos(b),
                    [Some(c), Some(a), Some(b)],
                    Some(&name),
                )
            }
            CurveIn::Circle { center, r } => {
                let c = point(center).ok_or_else(unknown)?;
                sk.add_circle(sk.points[c].pos, r * scale, Some(c), Some(&name))
            }
        }
        .map_err(|e| refusal(path, format!("Curve {id}: {e}")))?;
        sk.curves[added].construction = *construction;
        curves.insert(id.clone(), added);
    }
    let mut rules = Vec::new();
    let mut joins = HashMap::new();
    for (j, (id, kind)) in input.constraints.iter().enumerate() {
        let at = format!("{path}/constraints/{j}");
        let p = |name: &str| {
            point(name)
                .ok_or_else(|| refusal(&at, format!("Constraint {id} names an unknown point")))
        };
        let c = |name: &str| {
            curves
                .get(name)
                .copied()
                .ok_or_else(|| refusal(&at, format!("Constraint {id} names an unknown curve")))
        };
        let mm = |value: f64| value * scale;
        use ConstraintKind as K;
        let translated = match kind {
            Kind::Fixed { point } => K::Fix { p: p(point)? },
            Kind::Origin { point } => {
                joins.insert(id.clone(), (point.clone(), None));
                K::Coincident { p: p(point)?, q: 0 }
            }
            Kind::Coincident { points: [a, b] } => {
                joins.insert(id.clone(), (a.clone(), Some(b.clone())));
                K::Coincident { p: p(a)?, q: p(b)? }
            }
            Kind::PointOn { point, curve } => K::PointOnCurve {
                p: p(point)?,
                c: c(curve)?,
            },
            Kind::Midpoint { point, line } => K::Midpoint {
                p: p(point)?,
                l: c(line)?,
            },
            Kind::Horizontal { line } => K::Horizontal { l: c(line)? },
            Kind::Vertical { line } => K::Vertical { l: c(line)? },
            Kind::Parallel { lines: [a, b] } => K::Parallel { a: c(a)?, b: c(b)? },
            Kind::Perpendicular { lines: [a, b] } => K::Perpendicular { a: c(a)?, b: c(b)? },
            Kind::Equal { curves: [a, b] } => K::Equal { a: c(a)?, b: c(b)? },
            Kind::Tangent { curves: [a, b] } => K::Tangent { a: c(a)?, b: c(b)? },
            Kind::Concentric { curves: [a, b] } => K::Concentric { a: c(a)?, b: c(b)? },
            Kind::Length { line, value } => K::Length {
                l: c(line)?,
                value: mm(*value),
            },
            Kind::Coordinate { point, y, value } => {
                // A signed coordinate: the point shares x (or y) with a fixed helper point at
                // the value on the axis. The solver's DistanceX is unsigned.
                let q = p(point)?;
                let v = mm(*value);
                let helper = sk
                    .add_point(
                        if *y {
                            Vec2::new(0., v)
                        } else {
                            Vec2::new(v, 0.)
                        },
                        Some(&format!("aux:{j}")),
                    )
                    .map_err(|e| refusal(&at, e.to_string()))?;
                sk.points[helper].fixed = true;
                if *y {
                    K::HorizontalPoints { p: helper, q }
                } else {
                    K::VerticalPoints { p: helper, q }
                }
            }
            Kind::Distance { from, to, value } => {
                let a = p(from)?;
                match (point(to), curves.get(to)) {
                    (Some(b), _) => K::Distance {
                        p: a,
                        q: b,
                        value: mm(*value),
                    },
                    (None, Some(&l)) => K::PointLineDistance {
                        p: a,
                        l,
                        value: mm(*value),
                    },
                    _ => {
                        return Err(refusal(
                            &at,
                            format!("Constraint {id} names an unknown point or line"),
                        ));
                    }
                }
            }
            Kind::Radius { curve, value } => K::Radius {
                c: c(curve)?,
                value: mm(*value),
            },
            Kind::Diameter { curve, value } => K::Diameter {
                c: c(curve)?,
                value: mm(*value),
            },
            Kind::Angle {
                lines: [a, b],
                value,
            } => K::Angle {
                a: c(a)?,
                b: c(b)?,
                value: value.to_radians(),
                flip: false,
            },
        };
        sk.validate(&translated)
            .map_err(|e| refusal(&at, format!("Constraint {id}: {e}")))?;
        // Equal compares lines with lines and round curves with round curves.
        if let K::Equal { a, b } = translated {
            let line = |i: usize| matches!(sk.curves[i].kind, CurveKind::Line { .. });
            if line(a) != line(b) {
                return Err(refusal(
                    &at,
                    format!("Constraint {id} needs two lines or two arcs or circles"),
                ));
            }
        }
        rules.push((id.clone(), translated));
    }
    Ok(Base {
        sk,
        points,
        curves,
        rules,
        joins,
    })
}

/// Add `rules` to a copy of the base sketch and solve it. Returns the solved sketch, whether it
/// solved, the solver's DOF, and the document IDs that the solver found redundant (including an
/// exact repeat of an earlier constraint, which the sketch does not add twice).
fn attempt(
    base: &Base,
    rules: &[&(String, ConstraintKind)],
) -> (
    Sketch,
    bool,
    solidcraft_sketch::SolveReport,
    HashSet<String>,
) {
    let mut sk = base.sk.clone();
    let mut names: HashMap<String, String> = HashMap::new();
    let mut repeated = HashSet::new();
    for (id, kind) in rules {
        let before = sk.constraints.len();
        match sk.add_constraint(kind.clone(), None) {
            Ok(name) if sk.constraints.len() > before => {
                names.insert(name, id.clone());
            }
            _ => {
                repeated.insert(id.clone());
            }
        }
    }
    let report = solve(&mut sk);
    let mut redundant = repeated;
    redundant.extend(
        report
            .redundant
            .iter()
            .filter_map(|n| names.get(n).cloned()),
    );
    (sk, report.ok(), report, redundant)
}

/// Solve a sketch and take its diagnostics in document order (contract section 5).
pub fn solve_sketch(input: &Input, scale: f64, path: &str) -> Result<Solved, Error> {
    let base = build(input, scale, path)?;
    let all: Vec<_> = base.rules.iter().collect();
    let (mut sk, ok, mut report, redundant) = attempt(&base, &all);
    let mut conflicting = Vec::new();
    let mut dropped: HashSet<String> = redundant.clone();
    if !ok {
        // Some constraint conflicts with those before it. Add them one at a time from the
        // stored positions, keeping each that solves with the kept ones before it.
        dropped.clear();
        let mut kept: Vec<&(String, ConstraintKind)> = Vec::new();
        for rule in &base.rules {
            kept.push(rule);
            let (_, ok, _, redundant) = attempt(&base, &kept);
            if !ok {
                kept.pop();
                conflicting.push(rule.0.clone());
                dropped.insert(rule.0.clone());
            } else if redundant.contains(&rule.0) {
                kept.pop();
                dropped.insert(rule.0.clone());
            }
        }
        let (solved, ok, solved_report, _) = attempt(&base, &kept);
        if !ok {
            return Err(Error::coded(
                "CAD_SKETCH_CONSTRAINTS",
                "The kept sketch constraints do not solve",
            ));
        }
        sk = solved;
        report = solved_report;
    }
    let redundant: Vec<String> = base
        .rules
        .iter()
        .filter(|(id, _)| dropped.contains(id) && !conflicting.contains(id))
        .map(|(id, _)| id.clone())
        .collect();
    let mut free: Vec<String> = input
        .points
        .iter()
        .filter(|(id, _)| {
            !report
                .point_determined
                .get(base.points[id])
                .copied()
                .unwrap_or(false)
        })
        .map(|(id, _)| id.clone())
        .chain(
            input
                .curves
                .iter()
                .filter(|(id, ..)| {
                    !report
                        .curve_determined
                        .get(base.curves[id])
                        .copied()
                        .unwrap_or(false)
                })
                .map(|(id, ..)| id.clone()),
        )
        .collect();
    free.sort();
    let diagnostics = Diagnostics {
        degrees_of_freedom: report.dof,
        free,
        conflicting,
        redundant,
    };
    let pos = |id: &str| sk.points[base.points[id]].pos;
    let points = input
        .points
        .iter()
        .map(|(id, _)| (id.clone(), pos(id)))
        .collect();
    let curves = input
        .curves
        .iter()
        .map(|(id, curve, construction)| {
            let solved = match curve {
                CurveIn::Line { start, end } => Curve::Line {
                    a: pos(start),
                    b: pos(end),
                },
                CurveIn::Arc { center, start, end } => Curve::Arc {
                    c: pos(center),
                    a: pos(start),
                    b: pos(end),
                },
                CurveIn::Circle { center, .. } => Curve::Circle {
                    c: pos(center),
                    r: sk.radius(base.curves[id]).unwrap_or(f64::NAN),
                },
            };
            (id.clone(), solved, *construction)
        })
        .collect();
    // Profile vertices: the kept `coincident` and `origin` constraints join points.
    let mut parent: HashMap<String, String> = input
        .points
        .iter()
        .map(|(id, _)| (id.clone(), id.clone()))
        .collect();
    const ORIGIN: &str = "\u{0}origin";
    parent.insert(ORIGIN.into(), ORIGIN.into());
    fn find(parent: &mut HashMap<String, String>, id: &str) -> String {
        let mut at = id.to_string();
        while parent[&at] != at {
            at = parent[&at].clone();
        }
        parent.insert(id.to_string(), at.clone());
        at
    }
    for (id, _) in &base.rules {
        if dropped.contains(id) {
            continue;
        }
        if let Some((a, b)) = base.joins.get(id) {
            let (ra, rb) = (
                find(&mut parent, a),
                find(&mut parent, b.as_deref().unwrap_or(ORIGIN)),
            );
            if ra != rb {
                let (hi, lo) = if ra > rb { (ra, rb) } else { (rb, ra) };
                parent.insert(hi, lo);
            }
        }
    }
    let vertex = input
        .points
        .iter()
        .map(|(id, _)| (id.clone(), find(&mut parent, id)))
        .collect();
    Ok(Solved {
        id: input.id.clone(),
        diagnostics,
        points,
        curves,
        vertex,
    })
}

/// The closed loops of the non-construction curves, as curve IDs in traversal order, each with
/// whether the curve is run backwards. A circle is a loop by itself.
fn loops(solved: &Solved, input: &Input, path: &str) -> Result<Vec<Vec<(String, bool)>>, Error> {
    let open = || {
        Error::new(
            "CAD_SKETCH_OPEN",
            path,
            "Every curve end must meet exactly one other curve end",
        )
    };
    let mut ends: BTreeMap<String, Vec<(usize, bool)>> = BTreeMap::new();
    let mut result = Vec::new();
    let mut chained = Vec::new();
    for (i, (id, curve, construction)) in input.curves.iter().enumerate() {
        if *construction {
            continue;
        }
        match curve {
            CurveIn::Circle { .. } => result.push(vec![(id.clone(), false)]),
            CurveIn::Line { start, end } | CurveIn::Arc { start, end, .. } => {
                ends.entry(solved.vertex[start].clone())
                    .or_default()
                    .push((i, false));
                ends.entry(solved.vertex[end].clone())
                    .or_default()
                    .push((i, true));
                chained.push(i);
            }
        }
    }
    if ends.values().any(|v| v.len() != 2) {
        return Err(open());
    }
    let ends_of = |i: usize| match &input.curves[i].1 {
        CurveIn::Line { start, end } | CurveIn::Arc { start, end, .. } => {
            (solved.vertex[start].clone(), solved.vertex[end].clone())
        }
        CurveIn::Circle { .. } => unreachable!(),
    };
    let mut used = HashSet::new();
    for &first in &chained {
        if !used.insert(first) {
            continue;
        }
        let mut lp = vec![(input.curves[first].0.clone(), false)];
        let (start, mut at) = ends_of(first);
        let mut curve = first;
        while at != start {
            let next = ends[&at]
                .iter()
                .find(|(i, _)| *i != curve)
                .copied()
                .ok_or_else(open)?;
            // `next.1` is true when the curve's end is at this vertex: it runs backwards.
            curve = next.0;
            if !used.insert(curve) {
                return Err(open());
            }
            let (a, b) = ends_of(curve);
            lp.push((input.curves[curve].0.clone(), next.1));
            at = if next.1 { a } else { b };
        }
        result.push(lp);
    }
    Ok(result)
}

fn segment(curve: Curve, reversed: bool) -> Seg2 {
    match curve {
        Curve::Line { a, b } => {
            let (a, b) = if reversed { (b, a) } else { (a, b) };
            Seg2::Line { a, b }
        }
        Curve::Arc { c, a, b } => {
            let angle = |p: Vec2| (p.y - c.y).atan2(p.x - c.x);
            let mut sweep = (angle(b) - angle(a)).rem_euclid(TAU);
            if sweep == 0. {
                sweep = TAU;
            }
            let radius = dist(a, c);
            if reversed {
                Seg2::Arc {
                    center: c,
                    radius,
                    start: angle(a) + sweep,
                    sweep: -sweep,
                }
            } else {
                Seg2::Arc {
                    center: c,
                    radius,
                    start: angle(a),
                    sweep,
                }
            }
        }
        Curve::Circle { c, r } => Seg2::Arc {
            center: c,
            radius: r,
            start: 0.,
            sweep: if reversed { -TAU } else { TAU },
        },
    }
}

/// Twice the signed area enclosed by a loop of segments (counterclockwise positive).
fn signed_area2(segs: &[Seg2]) -> f64 {
    segs.iter()
        .map(|s| match *s {
            Seg2::Line { a, b } => a.x * b.y - b.x * a.y,
            Seg2::Arc {
                center: c,
                radius: r,
                start,
                sweep,
            } => {
                // ∮ x dy − y dx over the arc.
                let (s0, s1) = (start, start + sweep);
                r * r * sweep + r * (c.x * (s1.sin() - s0.sin()) - c.y * (s1.cos() - s0.cos()))
            }
            _ => 0.,
        })
        .sum()
}

impl Solved {
    pub fn curve(&self, id: &str) -> Option<Curve> {
        self.curves
            .iter()
            .find(|(c, ..)| c == id)
            .map(|(_, c, _)| *c)
    }

    /// Whether the sketch holds no curves (points only, for a hole).
    #[allow(dead_code)]
    /// The representative of the point class `point` belongs to (points with one ID, or held
    /// together by a `coincident` or `origin` constraint, are one vertex).
    pub fn vertex(&self, point: &str) -> Option<&str> {
        self.vertex.get(point).map(String::as_str)
    }
    pub fn points_only(&self) -> bool {
        self.curves.is_empty()
    }

    /// Refuse a feature on a sketch that is not fully and consistently constrained.
    pub fn require_usable(&self, path: &str) -> Result<(), Error> {
        if self.diagnostics.usable() {
            return Ok(());
        }
        let mut params = self.diagnostics.to_json();
        params["sketch"] = json!(self.id);
        Err(Error::new(
            "CAD_SKETCH_CONSTRAINTS",
            path,
            "Sketch has conflicting, redundant or missing constraints",
        )
        .with_params(params))
    }

    /// The regions of the sketch's profile for a feature at `feature_path` (contract section
    /// 5): closed loops that neither cross nor touch, a loop inside another a hole in it, and a
    /// loop inside a hole a new region. An open sketch is refused first, then a sketch that is
    /// not fully and consistently constrained, then loops that cross or touch.
    pub fn profile(
        &self,
        input: &Input,
        sketch_path: &str,
        feature_path: &str,
    ) -> Result<Vec<Region>, Error> {
        let bad = |message: &str| Error::new("CAD_SKETCH_PROFILE", sketch_path, message);
        let loops = loops(self, input, sketch_path)?;
        self.require_usable(feature_path)?;
        if loops.is_empty() {
            return Err(bad("The sketch has no closed profile"));
        }
        let curve = |id: &str| self.curve(id).expect("loop curve");
        let mut built: Vec<(Loop2, Vec<String>, f64)> = Vec::new();
        for lp in &loops {
            let segs: Vec<Seg2> = lp
                .iter()
                .map(|(id, rev)| segment(curve(id), *rev))
                .collect();
            let area2 = signed_area2(&segs);
            if !(area2.abs() > 1e-12) {
                return Err(bad("A sketch loop encloses no area"));
            }
            built.push((
                Loop2 { segs },
                lp.iter().map(|(id, _)| id.clone()).collect(),
                area2,
            ));
        }
        // SolidCraft's profile search over the same curves certifies the loops: each loop it
        // finds is made of whole curves and every non-construction curve lies on one loop.
        // Crossing or touching loops split curves and fail this check.
        let mut sk = Sketch::new();
        let mut index = HashMap::new();
        for (id, curve, construction) in &self.curves {
            if *construction {
                continue;
            }
            let name = curve_name(id);
            let added = match *curve {
                Curve::Line { a, b } => sk.add_line(a, b, None, None, Some(&name)),
                Curve::Arc { c, a, b } => sk.add_arc(c, a, b, [None; 3], Some(&name)),
                Curve::Circle { c, r } => sk.add_circle(c, r, None, Some(&name)),
            };
            added.map_err(|_| bad("A sketch curve is degenerate"))?;
            index.insert(name, id.clone());
        }
        let search = find_profiles_checked(&sk);
        if search.incomplete {
            return Err(bad("The sketch profile is too large to search"));
        }
        let key = |ids: &[String]| {
            let mut ids = ids.to_vec();
            ids.sort();
            ids
        };
        let wanted: HashMap<Vec<String>, usize> = built
            .iter()
            .enumerate()
            .map(|(i, (_, ids, _))| (key(ids), i))
            .collect();
        // parent[i]: the loop that loop i is a hole of.
        let mut parent: HashMap<usize, usize> = HashMap::new();
        let mut seen = HashSet::new();
        for profile in &search.profiles {
            let (outer, holes) = profile
                .whole_curve_boundaries()
                .ok_or_else(|| bad("Sketch loops cross or touch"))?;
            let ids = |names: &[String]| {
                names
                    .iter()
                    .map(|n| index.get(n).cloned().unwrap_or_default())
                    .collect::<Vec<_>>()
            };
            let o = *wanted
                .get(&key(&ids(&outer)))
                .ok_or_else(|| bad("Sketch loops cross or touch"))?;
            seen.insert(o);
            for hole in &holes {
                let h = *wanted
                    .get(&key(&ids(hole)))
                    .ok_or_else(|| bad("Sketch loops cross or touch"))?;
                seen.insert(h);
                if parent.insert(h, o).is_some_and(|p| p != o) {
                    return Err(bad("Sketch loops cross or touch"));
                }
            }
        }
        if seen.len() != built.len() {
            return Err(bad("Sketch loops cross or touch"));
        }
        let depth = |mut i: usize| {
            let mut d = 0;
            while let Some(&p) = parent.get(&i) {
                i = p;
                d += 1;
                if d > built.len() {
                    break;
                }
            }
            d
        };
        let oriented = |i: usize, ccw: bool| {
            let (lp, ids, area2) = &built[i];
            if (*area2 > 0.) == ccw {
                (lp.clone(), ids.clone())
            } else {
                let segs = lp.segs.iter().rev().map(|s| reverse(*s)).collect();
                (Loop2 { segs }, ids.iter().rev().cloned().collect())
            }
        };
        let mut regions = Vec::new();
        for i in 0..built.len() {
            if depth(i) % 2 == 1 {
                continue;
            }
            let (outer, outer_ids) = oriented(i, true);
            let mut region = Region2 {
                outer,
                holes: Vec::new(),
            };
            let mut sources = vec![outer_ids];
            let mut area = built[i].2.abs() / 2.;
            for h in (0..built.len()).filter(|h| parent.get(h) == Some(&i)) {
                let (hole, ids) = oriented(h, false);
                region.holes.push(hole);
                sources.push(ids);
                area -= built[h].2.abs() / 2.;
            }
            regions.push(Region {
                region,
                sources,
                area,
            });
        }
        Ok(regions)
    }
}

fn reverse(s: Seg2) -> Seg2 {
    match s {
        Seg2::Line { a, b } => Seg2::Line { a: b, b: a },
        Seg2::Arc {
            center,
            radius,
            start,
            sweep,
        } => Seg2::Arc {
            center,
            radius,
            start: start + sweep,
            sweep: -sweep,
        },
        other => other,
    }
}

/// Sweep the regions of a solved sketch's profile along the plane normal by `depth` (mm), or
/// against it when `flip`: the tool of every extrusion operation. One body per region; with
/// `flip` the kernel's start cap lies at the depth and is the document's `end` cap.
pub fn extrude_tool(
    regions: &[Region],
    plane: &Plane,
    depth: f64,
    flip: bool,
) -> Result<Vec<kernel::Body>, Error> {
    let d = if flip { -depth } else { depth };
    let regions: Vec<Region2> = regions.iter().map(|r| r.region.clone()).collect();
    kernel::extrude(plane, &regions, d.min(0.), d.max(0.))
        .map_err(|e| Error::coded("CAD_EXTRUDE", e.to_string()))
}

/// The frame record of an extrusion (contract section 4): its plane, signed depth and, for every
/// sketch line on the profile, the solved start and end and the outward in-plane normal.
#[allow(dead_code)]
pub fn extrude_frame(
    solved: &Solved,
    regions: &[Region],
    plane: Plane,
    depth: f64,
    flip: bool,
) -> FeatureFrame {
    let mut sides = HashMap::new();
    for r in regions {
        for (lp, ids) in r.region.loops().zip(&r.sources) {
            for (seg, id) in lp.segs.iter().zip(ids) {
                // Outer loops run counterclockwise and holes clockwise, so the material lies to
                // the left of every segment and the outward normal points right.
                if let (Seg2::Line { a, b }, Some(Curve::Line { a: start, b: end })) =
                    (seg, solved.curve(id))
                {
                    let len = dist(*a, *b);
                    sides.insert(
                        id.clone(),
                        (start, end, Vec2::new((b.y - a.y) / len, (a.x - b.x) / len)),
                    );
                }
            }
        }
    }
    FeatureFrame::Extrude {
        plane,
        signed_depth: if flip { -depth } else { depth },
        sides,
    }
}

/// A sketch command after the solve, with the plane it lies on.
pub struct Entry {
    /// The command's index in `commands`.
    pub index: usize,
    pub plane: Plane,
    pub input: Input,
    pub solved: Solved,
}

impl Entry {
    pub fn path(&self) -> String {
        format!("/commands/{}", self.index)
    }
    /// The profile regions for the feature at `feature_path` (see [`Solved::profile`]).
    pub fn profile(&self, feature_path: &str) -> Result<Vec<Region>, Error> {
        self.solved.profile(&self.input, &self.path(), feature_path)
    }
}

/// The sketches solved so far, in document order.
#[derive(Default)]
pub struct Sketches {
    entries: Vec<Entry>,
}

fn kind(rule: Rule) -> (String, Kind) {
    match rule {
        Rule::Fixed { id, point } => (id, Kind::Fixed { point }),
        Rule::Origin { id, point } => (id, Kind::Origin { point }),
        Rule::Coincident { id, points } => (id, Kind::Coincident { points }),
        Rule::PointOn { id, point, curve } => (id, Kind::PointOn { point, curve }),
        Rule::Midpoint { id, point, line } => (id, Kind::Midpoint { point, line }),
        Rule::Horizontal { id, line } => (id, Kind::Horizontal { line }),
        Rule::Vertical { id, line } => (id, Kind::Vertical { line }),
        Rule::Parallel { id, lines } => (id, Kind::Parallel { lines }),
        Rule::Perpendicular { id, lines } => (id, Kind::Perpendicular { lines }),
        Rule::Equal { id, curves } => (id, Kind::Equal { curves }),
        Rule::Tangent { id, curves } => (id, Kind::Tangent { curves }),
        Rule::Concentric { id, curves } => (id, Kind::Concentric { curves }),
        Rule::Length { id, line, value } => (id, Kind::Length { line, value }),
        Rule::Coordinate {
            id,
            point,
            axis,
            value,
        } => (
            id,
            Kind::Coordinate {
                point,
                y: axis == "y",
                value,
            },
        ),
        Rule::Distance {
            id,
            from,
            to,
            value,
        } => (id, Kind::Distance { from, to, value }),
        Rule::Radius { id, curve, value } => (id, Kind::Radius { curve, value }),
        Rule::Diameter { id, curve, value } => (id, Kind::Diameter { curve, value }),
        Rule::Angle { id, lines, value } => (id, Kind::Angle { lines, value }),
    }
}

impl Sketches {
    /// Solve the sketch command at `index` on `plane` (contract sections 4 and 5).
    #[allow(clippy::too_many_arguments)]
    pub fn add(
        &mut self,
        ids: &mut HashSet<String>,
        index: usize,
        id: String,
        plane: Plane,
        points: Vec<Point>,
        lines: Vec<Line>,
        arcs: Vec<Arc>,
        circles: Vec<Circle>,
        constraints: Vec<Rule>,
        scale: f64,
    ) -> Result<(), Error> {
        register(ids, &id)?;
        let mut curves = Vec::new();
        for Line {
            id,
            start,
            end,
            construction,
        } in lines
        {
            curves.push((id, CurveIn::Line { start, end }, construction));
        }
        for Arc {
            id,
            center,
            start,
            end,
            construction,
        } in arcs
        {
            curves.push((id, CurveIn::Arc { center, start, end }, construction));
        }
        for Circle {
            id,
            center,
            r,
            construction,
        } in circles
        {
            curves.push((id, CurveIn::Circle { center, r }, construction));
        }
        let input = Input {
            id,
            points: points
                .into_iter()
                .map(|Point { id, xy }| (id, xy))
                .collect(),
            curves,
            constraints: constraints.into_iter().map(kind).collect(),
        };
        for id in input
            .points
            .iter()
            .map(|p| &p.0)
            .chain(input.curves.iter().map(|c| &c.0))
            .chain(input.constraints.iter().map(|c| &c.0))
        {
            register(ids, id)?;
        }
        let solved = solve_sketch(&input, scale, &format!("/commands/{index}"))?;
        self.entries.push(Entry {
            index,
            plane,
            input,
            solved,
        });
        Ok(())
    }

    pub fn get(&self, id: &str) -> Option<&Entry> {
        self.entries.iter().find(|e| e.input.id == id)
    }

    pub fn last(&self) -> Option<&Entry> {
        self.entries.last()
    }

    /// The reply's `sketches`: each sketch's diagnostics by sketch ID.
    pub fn diagnostics(&self) -> Value {
        Value::Object(
            self.entries
                .iter()
                .map(|e| (e.input.id.clone(), e.solved.diagnostics.to_json()))
                .collect(),
        )
    }

    /// The reply's `points_mm`: every solved point by point ID, in its sketch's plane frame.
    pub fn points_mm(&self) -> Value {
        Value::Object(
            self.entries
                .iter()
                .flat_map(|e| {
                    e.solved
                        .points
                        .iter()
                        .map(|(id, p)| (id.clone(), json!([p.x, p.y])))
                })
                .collect(),
        )
    }

    /// The reply of a document whose commands hold sketches and no solid. The version 4 fields
    /// (`lines_mm`, `closed_profiles`, `area_mm2`, `degrees_of_freedom`) describe the last
    /// sketch; a sketch without a closed profile reports none and no area.
    pub fn reply(&self, mut header: Value) -> Value {
        header["stage"] = json!("sketch");
        header["sketches"] = self.diagnostics();
        header["points_mm"] = self.points_mm();
        if let Some(last) = self.last() {
            let lines: Vec<_> = last
                .solved
                .curves
                .iter()
                .filter_map(|(_, c, _)| match c {
                    Curve::Line { a, b } => Some([[a.x, a.y], [b.x, b.y]]),
                    _ => None,
                })
                .collect();
            let regions = loops(&last.solved, &last.input, "")
                .ok()
                .and_then(|_| last.solved.profile(&last.input, "", "").ok())
                .unwrap_or_default();
            header["lines_mm"] = json!(lines);
            header["closed_profiles"] = json!(regions.len());
            header["area_mm2"] = json!(regions.iter().map(|r| r.area).sum::<f64>());
            header["degrees_of_freedom"] = json!(last.solved.diagnostics.degrees_of_freedom);
        }
        header
    }
}
