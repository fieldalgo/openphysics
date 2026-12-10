// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Edges named by the faces that share them (contract version 7 section 6), for the fillet and
//! chamfer steps of features.rs, and the kernel's points on them.
use super::Error;
use crate::faces::refuse;
use serde_json::json;
use solidcraft_kernel as kernel;

/// Why two faces name no edge.
pub enum NoChain {
    /// They share no edge.
    None,
    /// They share this many separate chains of edges.
    Several(usize),
}

/// The edges of `body` with one face in `a` and the other in `b` (a seam, whose two sides are one
/// face, never), when they form one connected chain: edges joined end to end at shared vertices.
pub fn chain(body: &kernel::Body, a: &[usize], b: &[usize]) -> Result<Vec<usize>, NoChain> {
    let topo = body.topology();
    let shared: Vec<usize> = (0..topo.edge_count())
        .filter(|&e| {
            let faces = topo.edge_faces(e);
            faces.len() == 2
                && faces[0] != faces[1]
                && ((a.contains(&faces[0]) && b.contains(&faces[1])) || (a.contains(&faces[1]) && b.contains(&faces[0])))
        })
        .collect();
    if shared.is_empty() {
        return Err(NoChain::None);
    }
    // Connected pieces by shared vertices (union-find over the shared edges).
    let mut group: Vec<usize> = (0..shared.len()).collect();
    fn root(group: &mut [usize], mut x: usize) -> usize {
        while group[x] != x {
            group[x] = group[group[x]];
            x = group[x];
        }
        x
    }
    let ends: Vec<Option<[u32; 2]>> = shared.iter().map(|&e| topo.edge_vertices(e)).collect();
    for i in 0..shared.len() {
        for j in i + 1..shared.len() {
            let (Some(p), Some(q)) = (ends[i], ends[j]) else { continue };
            if p.iter().any(|v| q.contains(v)) {
                let (x, y) = (root(&mut group, i), root(&mut group, j));
                group[x] = y;
            }
        }
    }
    let mut roots: Vec<usize> = (0..shared.len()).map(|i| root(&mut group, i)).collect();
    roots.sort_unstable();
    roots.dedup();
    if roots.len() > 1 {
        return Err(NoChain::Several(roots.len()));
    }
    Ok(shared)
}

/// The middle of each edge, on the edge's own curve: the points the kernel's blends take.
pub fn middles(body: &kernel::Body, edges: &[usize]) -> Result<Vec<kernel::api::record::Vec3>, Error> {
    edges
        .iter()
        .map(|&e| {
            kernel::edge_middle(body, e)
                .ok()
                .flatten()
                .ok_or_else(|| Error::coded("CAD_WORKER", "The CAD kernel gives no point on an edge to blend."))
        })
        .collect()
}

/// `value` rounded down to 3 significant figures (a largest fitting radius, version 7 section 7).
pub fn three_figures_below(value: f64) -> f64 {
    if !(value.is_finite() && value > 0.) {
        return 0.;
    }
    let unit = 10f64.powi(value.log10().floor() as i32 - 2);
    (value / unit).floor() * unit
}

/// The largest size below `size` for which `fits` holds, found by halving the interval a fixed
/// number of times and rounded down to 3 significant figures (version 7 section 7); `None` when no
/// size tried fits.
pub fn largest_below(size: f64, fits: &dyn Fn(f64) -> bool) -> Option<f64> {
    let (mut lo, mut hi) = (0., size);
    for _ in 0..20 {
        let mid = 0.5 * (lo + hi);
        if fits(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let max = three_figures_below(lo);
    (max > 0. && fits(max)).then_some(max)
}

/// The refusal of a result that is not one solid: `empty` or `disconnected`, as for booleans.
pub fn one_solid(code: &'static str, body: &kernel::Body) -> Result<(), Error> {
    match body.material_region_count() {
        1 => Ok(()),
        0 => Err(refuse(code, "empty", "The result is empty.")),
        _ => Err(refuse(code, "disconnected", "The result falls into several pieces; each body must be one solid.")),
    }
}

/// A `kernel` refusal with the kernel's message (version 7 section 7).
pub fn kernel_refusal(code: &'static str, what: &str, message: String) -> Error {
    Error::coded(code, format!("The CAD kernel refused the {what}: {message}"))
        .with_params(json!({"reason": "kernel", "message": message}))
}
