//! `tools.lock.json`: was wirklich im Paket liegt, mit Prüfsumme je Programm.

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::path::Path;

pub const SCHEMA: &str = "genome.tools-lock.v1";

#[derive(Debug, Serialize, Deserialize)]
pub struct Lock {
    pub schema: String,
    pub system: String,
    pub rustc: String,
    pub genome: Entry,
    pub tools: Vec<Entry>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct Entry {
    pub id: String,
    pub repo: String,
    pub bin: String,
    pub version: String,
    pub commit: String,
    pub sha256: String,
}

impl Lock {
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("{} nicht lesbar", path.display()))?;
        Ok(serde_json::from_str(&text)?)
    }

    pub fn write(&self, path: &Path) -> Result<()> {
        std::fs::write(path, serde_json::to_string_pretty(self)? + "\n")?;
        Ok(())
    }
}

pub fn sha256(path: &Path) -> Result<String> {
    let data = std::fs::read(path).with_context(|| format!("{} nicht lesbar", path.display()))?;
    let mut hex = String::with_capacity(64);
    for byte in Sha256::digest(&data) {
        write!(hex, "{byte:02x}")?;
    }
    Ok(hex)
}
