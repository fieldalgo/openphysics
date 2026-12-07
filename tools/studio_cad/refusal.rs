// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! A refusal with a stable code (CAD document contract, section 8).
use serde_json::{Value, json};

/// The English sentence is for logs; Studio picks displayed text from `code`.
pub struct Refusal {
    pub code: &'static str,
    pub message: String,
    pub path: Option<String>,
}

impl Refusal {
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Refusal {
            code,
            message: message.into(),
            path: None,
        }
    }

    pub fn reply(&self) -> Value {
        let mut reply = json!({"ok":false,"code":self.code,"refused":self.message});
        if let Some(path) = &self.path {
            reply["path"] = json!(path);
        }
        reply
    }
}

/// Uncoded errors keep the version 1-3 catch-all until each site is given a code.
impl From<String> for Refusal {
    fn from(message: String) -> Self {
        Refusal::new("CAD_REPLAY", message)
    }
}

impl From<&str> for Refusal {
    fn from(message: &str) -> Self {
        Refusal::new("CAD_REPLAY", message)
    }
}

/// `Err` with `code` unless `ok`.
pub fn check(ok: bool, code: &'static str, message: &str) -> Result<(), Refusal> {
    if ok {
        Ok(())
    } else {
        Err(Refusal::new(code, message))
    }
}
