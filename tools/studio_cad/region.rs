// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The region features (CAD document version 16 section 6; owner: track F): `enclosure` (section
//! 6.1), a new body around other bodies with a margin, and `cavity` (section 6.2), the void inside a
//! body as a new body. Not implemented yet: each command is refused by name.
use super::Error;
use crate::document::{Around, Axis, EnclosureShape, Margin};
use crate::features;
use serde_json::json;
use std::collections::HashSet;

fn not_implemented(op: &str, index: usize) -> Error {
    Error::new("CAD_WORKER", format!("/commands/{index}"), format!("{op} is not implemented in this worker yet"))
        .with_params(json!({"reason": "not_implemented", "op": op}))
}

/// Replays `enclosure` command `index`, making `body`; `margin` in the document unit (`scale` to mm).
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn enclosure(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    shape: EnclosureShape,
    around: Around,
    margin: Margin,
    axis: Axis,
    subtract: bool,
    scale: f64,
) -> Result<(), Error> {
    Err(not_implemented("enclosure", index))
}

/// Replays `cavity` command `index`, making `body` from void `void` (the first when absent) of `from`.
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn cavity(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    from: String,
    void: Option<u64>,
    scale: f64,
) -> Result<(), Error> {
    Err(not_implemented("cavity", index))
}
