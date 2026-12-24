//! Was im Datenordner fertig und geprüft ist: `genome-data.json`.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::error::{self, Result};

pub const SCHEMA: &str = "genome.data-state.v1";

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct FileEntry {
    /// relativ zum Datenordner, mit `/`
    pub path: String,
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct PartEntry {
    pub version: String,
    pub source: String,
    /// Programm und Format, mit dem gebaut wurde
    #[serde(default)]
    pub built_with: String,
    pub files: Vec<FileEntry>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct State {
    pub schema: String,
    #[serde(default)]
    pub parts: BTreeMap<String, PartEntry>,
}

fn path(dir: &Path) -> PathBuf {
    dir.join("genome-data.json")
}

/// Fehlt die Datei oder ist sie unlesbar, gilt nichts als geprüft; `get` prüft dann neu.
pub fn load(dir: &Path) -> State {
    std::fs::read(path(dir))
        .ok()
        .and_then(|b| serde_json::from_slice::<State>(&b).ok())
        .filter(|s| s.schema == SCHEMA)
        .unwrap_or_else(|| State {
            schema: SCHEMA.to_string(),
            parts: BTreeMap::new(),
        })
}

pub fn save(dir: &Path, state: &State) -> Result<()> {
    let to = path(dir);
    let part = to.with_extension("json.part");
    let text = serde_json::to_string_pretty(state).expect("Zustand ist immer JSON") + "\n";
    std::fs::write(&part, text).map_err(|e| error::io(&part, &e))?;
    std::fs::rename(&part, &to).map_err(|e| error::io(&to, &e))
}

impl PartEntry {
    /// Schnelle Prüfung ohne Prüfsummen: alle Dateien da und so groß wie beim Fertigstellen.
    pub fn complete(&self, dir: &Path) -> bool {
        !self.files.is_empty()
            && self
                .files
                .iter()
                .all(|f| std::fs::metadata(dir.join(&f.path)).is_ok_and(|m| m.len() == f.bytes))
    }
}
