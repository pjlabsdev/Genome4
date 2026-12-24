//! Die eigenständigen Werkzeuge: welche Fassung zu diesem Genome gehört (`tools.json`) und wo ihr
//! Programm liegt.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use serde::Deserialize;

/// Umgebungsvariable für den Ordner der Werkzeuge.
pub const ENV_TOOLS: &str = "GENOME_TOOLS";

#[derive(Clone, Debug, Deserialize)]
pub struct Pin {
    pub id: String,
    pub repo: String,
    pub bin: String,
    pub version: String,
    pub commit: String,
}

#[derive(Deserialize)]
struct PinFile {
    tools: Vec<Pin>,
}

/// Die festgelegten Fassungen aus `tools.json`, fest im Programm.
pub fn pins() -> Vec<Pin> {
    let file: PinFile =
        serde_json::from_str(include_str!("../../../tools.json")).expect("tools.json ist gültig");
    file.tools
}

/// Ordner, in denen Werkzeuge gesucht werden, in dieser Reihenfolge. `PATH` gehört bewusst nicht
/// dazu: sonst liefe unbemerkt eine andere Fassung.
pub fn folders() -> Vec<PathBuf> {
    let mut out = Vec::new();
    if let Some(v) = std::env::var_os(ENV_TOOLS).filter(|v| !v.is_empty()) {
        out.push(PathBuf::from(v));
    }
    if let Some(dir) = std::env::current_exe()
        .ok()
        .and_then(|p| p.parent().map(Path::to_path_buf))
    {
        out.push(dir.join("tools"));
        out.push(dir);
    }
    out
}

/// Programm `bin` in den Ordnern der Werkzeuge.
pub fn find(bin: &str) -> Option<PathBuf> {
    let name = format!("{bin}{}", std::env::consts::EXE_SUFFIX);
    folders()
        .into_iter()
        .map(|d| d.join(&name))
        .find(|p| p.is_file())
}

/// Fassung, die das Programm selbst nennt (`--version`), ohne den Namen davor.
pub fn version(program: &Path) -> Option<String> {
    let out = Command::new(program)
        .arg("--version")
        .stdin(Stdio::null())
        .stderr(Stdio::null())
        .output()
        .ok()?;
    if !out.status.success() {
        return None;
    }
    let text = String::from_utf8_lossy(&out.stdout);
    version_in(text.lines().next()?)
}

/// `hla-wgs 1.4.0` und `apoe-wgs 1.0.0 (8e5c714)`: die Fassung ist das zweite Wort.
fn version_in(line: &str) -> Option<String> {
    let mut words = line.split_whitespace();
    let first = words.next()?;
    Some(words.next().unwrap_or(first).to_string())
}
