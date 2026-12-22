// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `repair` feature (CAD document version 16 section 5.1; owner: track F): free edges sewn within
//! `gap_mm`, short edges and slivers healed at the body's tolerance scale, and loops of free edges
//! patched on request, on one body in place. Not implemented yet: the command is refused by name.
use super::Error;
use crate::features;
use serde_json::json;
use std::collections::HashSet;

/// Replays `repair` command `index` on `body`; lengths in the document unit (`scale` to mm).
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn repair(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    gap_mm: f64,
    short_edge_mm: Option<f64>,
    sliver_mm: Option<f64>,
    patch_holes: bool,
    scale: f64,
) -> Result<(), Error> {
    Err(Error::new("CAD_WORKER", format!("/commands/{index}"), "repair is not implemented in this worker yet")
        .with_params(json!({"reason": "not_implemented", "op": "repair"})))
}
