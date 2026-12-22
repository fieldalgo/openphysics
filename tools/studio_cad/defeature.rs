// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `defeature` feature (CAD document version 16 section 5.2; owner: track B): small holes,
//! fillets and chamfers found by size and removed from one body in place, except the groups `keep`
//! holds. Not implemented yet: the command is refused by name.
use super::Error;
use crate::features;
use serde_json::json;
use std::collections::HashSet;

/// Replays `defeature` command `index` on `body`; sizes in mm as written (`scale` for the document's
/// other lengths), `keep` face references.
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn defeature(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    holes_mm: Option<f64>,
    fillets_mm: Option<f64>,
    chamfers_mm: Option<f64>,
    keep: Vec<String>,
    scale: f64,
) -> Result<(), Error> {
    Err(Error::new("CAD_WORKER", format!("/commands/{index}"), "defeature is not implemented in this worker yet")
        .with_params(json!({"reason": "not_implemented", "op": "defeature"})))
}
