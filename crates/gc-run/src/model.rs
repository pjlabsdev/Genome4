//! `run.json`, Schema `genome.run.v1`: der Stand eines Laufs für Oberfläche und Wiederaufnahme.
//! Pfade stehen relativ zum Ordner des Laufs und immer mit `/`.

use std::collections::BTreeMap;
use std::io;
use std::path::Path;

use serde::{Deserialize, Serialize};

pub const SCHEMA: &str = "genome.run.v1";
pub const FILE: &str = "run.json";
pub const LOG: &str = "run.log.jsonl";
pub const LOCK: &str = "run.lock";
pub const CANCEL: &str = "run.cancel";

/// Text für Menschen in beiden Sprachen; Englisch ist die Basis.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Text {
    pub en: String,
    pub de: String,
}

impl Text {
    pub fn new(en: impl Into<String>, de: impl Into<String>) -> Text {
        Text {
            en: en.into(),
            de: de.into(),
        }
    }

    /// Text, den es nur in einer Sprache gibt (Meldungen der Werkzeuge).
    pub fn same(s: impl Into<String>) -> Text {
        let s = s.into();
        Text {
            en: s.clone(),
            de: s,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum State {
    Waiting,
    Running,
    Done,
    Failed,
    Skipped,
    Cancelled,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Progress {
    /// Teilschritt, wie das Werkzeug ihn nennt
    pub stage: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub done: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub eta_s: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunError {
    pub code: String,
    pub message: Text,
    pub cause: Text,
    pub action: Text,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Step {
    pub id: String,
    pub name: Text,
    pub tool: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub version: Option<String>,
    pub state: State,
    pub needs: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub started: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finished: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seconds: Option<f64>,
    /// Warum ausgelassen, fehlgeschlagen oder abgebrochen
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<Text>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<RunError>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub progress: Option<Progress>,
    /// result, report, html, log, vcf, bam … → Pfad relativ zum Ordner des Laufs
    pub files: BTreeMap<String, String>,
    /// Kennung aus Eingabe, Werkzeug und Befehl; gleich = Schritt wird übernommen
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fingerprint: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct InputFile {
    /// fastq1, fastq2, bam oder cram
    pub role: String,
    pub path: String,
    pub bytes: u64,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Input {
    /// fastq, bam oder cram
    pub kind: String,
    pub files: Vec<InputFile>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Run {
    pub schema: String,
    pub version: String,
    /// Kennung des Laufs, gleich wie `run` in `run.log.jsonl`
    pub run: String,
    pub sample: String,
    pub input: Input,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub assembly: Option<String>,
    pub data_dir: String,
    pub threads: usize,
    pub started: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finished: Option<String>,
    pub state: State,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<RunError>,
    /// html und report des Gesamtberichts
    pub overall: BTreeMap<String, String>,
    pub steps: Vec<Step>,
}

impl Run {
    pub fn load(dir: &Path) -> io::Result<Run> {
        let text = std::fs::read_to_string(dir.join(FILE))?;
        serde_json::from_str(&text).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }

    /// Neu schreiben, ohne dass ein Leser je eine halbe Datei sieht.
    pub fn save(&self, dir: &Path) -> io::Result<()> {
        let mut text = serde_json::to_string_pretty(self).map_err(io::Error::other)?;
        text.push('\n');
        write_atomic(&dir.join(FILE), text.as_bytes())
    }

    pub fn step(&self, id: &str) -> Option<&Step> {
        self.steps.iter().find(|s| s.id == id)
    }
}

/// Erst daneben schreiben, dann umbenennen. Unter Windows scheitert das Umbenennen kurz, solange
/// ein anderes Programm die Datei liest; deshalb mehrere Versuche.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let mut part = path.as_os_str().to_owned();
    part.push(".part");
    std::fs::write(&part, bytes)?;
    let mut tries = 0;
    loop {
        match std::fs::rename(&part, path) {
            Ok(()) => return Ok(()),
            Err(_) if tries < 20 && cfg!(windows) => {
                tries += 1;
                std::thread::sleep(std::time::Duration::from_millis(25));
            }
            Err(e) => return Err(e),
        }
    }
}
