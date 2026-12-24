//! Zustand eines Laufs aus `run.json` (Schema `genome.run.v1`), geschrieben von `genome run`.
//!
//! Gelesen wird nachsichtig: unbekannte Felder stören nicht, fehlende sind leer. So zeigt die App
//! auch Läufe einer anderen Version. Nur ein fremdes Schema wird abgelehnt.

use crate::text::Lang;
use serde::Deserialize;
use std::fs::{File, TryLockError};
use std::path::{Component, Path, PathBuf};

pub const SCHEMA: &str = "genome.run.v1";
pub const FILE: &str = "run.json";
pub const LOCK: &str = "run.lock";

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum State {
    #[default]
    Waiting,
    Running,
    Done,
    Failed,
    Skipped,
    Cancelled,
    /// Zustand, den diese Version nicht kennt.
    #[serde(other)]
    Unknown,
}

impl State {
    pub fn finished(self) -> bool {
        !matches!(self, State::Waiting | State::Running)
    }
}

/// Text in beiden Sprachen (`{"en": …, "de": …}`) oder ein einfacher Text für beide.
#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(untagged)]
pub enum Text {
    Plain(String),
    Both {
        #[serde(default)]
        en: String,
        #[serde(default)]
        de: String,
    },
}

impl Default for Text {
    fn default() -> Self {
        Text::Plain(String::new())
    }
}

impl Text {
    pub fn get(&self, lang: Lang) -> &str {
        match (self, lang) {
            (Text::Plain(s), _) => s,
            (Text::Both { en, de }, Lang::De) if !de.is_empty() || en.is_empty() => de,
            (Text::Both { en, de }, _) => {
                if en.is_empty() {
                    de
                } else {
                    en
                }
            }
        }
    }
}

/// Fehler eines Schritts: was, warum, was tun.
#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct StepError {
    pub code: String,
    pub message: Text,
    pub cause: Text,
    pub action: Text,
}

/// Fortschritt; ohne `total` ist nur bekannt, dass gearbeitet wird.
#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Progress {
    pub stage: String,
    pub done: Option<f64>,
    pub total: Option<f64>,
    pub unit: String,
    pub eta_s: Option<f64>,
}

impl Progress {
    /// Anteil zwischen 0 und 1, wenn er bekannt ist.
    pub fn fraction(&self) -> Option<f32> {
        match (self.done, self.total) {
            (Some(d), Some(t)) if t > 0.0 && d >= 0.0 => Some((d / t).min(1.0) as f32),
            _ => None,
        }
    }
}

/// Dateien eines Schritts, Pfade relativ zum Ordner des Laufs.
#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Files {
    pub result: Option<PathBuf>,
    pub report: Option<PathBuf>,
    pub html: Option<PathBuf>,
    pub log: Option<PathBuf>,
    pub vcf: Option<PathBuf>,
    pub bam: Option<PathBuf>,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Step {
    pub id: String,
    /// Anzeigename; für Schritte, die diese Version der App nicht kennt.
    pub name: Option<Text>,
    pub tool: String,
    pub version: Option<String>,
    pub state: State,
    pub needs: Vec<String>,
    pub started: Option<String>,
    pub finished: Option<String>,
    pub reason: Option<Text>,
    pub error: Option<StepError>,
    pub progress: Option<Progress>,
    pub files: Files,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Run {
    pub schema: String,
    pub sample: String,
    pub assembly: Option<String>,
    pub started: Option<String>,
    pub finished: Option<String>,
    pub state: State,
    pub overall: Files,
    pub steps: Vec<Step>,
    pub error: Option<StepError>,
}

#[derive(Debug, thiserror::Error)]
pub enum RunError {
    #[error("{0}")]
    Io(#[from] std::io::Error),
    #[error("{path}: {source}")]
    Json {
        path: PathBuf,
        source: serde_json::Error,
    },
    #[error("{path}: schema {found}, expected {SCHEMA}")]
    Schema { path: PathBuf, found: String },
}

impl Run {
    /// Liest `ORDNER/run.json`. `Ok(None)`: hier gab es noch keinen Lauf.
    pub fn load(dir: &Path) -> Result<Option<Run>, RunError> {
        let path = dir.join(FILE);
        let bytes = match std::fs::read(&path) {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(crate::at(&path, e).into()),
        };
        let run: Run = serde_json::from_slice(&bytes).map_err(|source| RunError::Json {
            path: path.clone(),
            source,
        })?;
        if run.schema != SCHEMA {
            return Err(RunError::Schema {
                path,
                found: run.schema,
            });
        }
        Ok(Some(run))
    }

    /// Fertig, und kein Schritt ist gescheitert.
    pub fn complete(&self) -> bool {
        self.state == State::Done && !self.steps.iter().any(|s| s.state == State::Failed)
    }

    /// Zeit in Sekunden, in der mindestens ein Schritt lief. Nach einem Fortsetzen beginnt der
    /// Lauf neu zu zählen, die Zeiten der früheren Schritte bleiben.
    pub fn worked(&self) -> i64 {
        let time = |t: &Option<String>| t.as_deref().and_then(seconds);
        let mut spans: Vec<(i64, i64)> = self
            .steps
            .iter()
            .filter_map(|s| Some((time(&s.started)?, time(&s.finished)?)))
            .collect();
        spans.sort_unstable();
        let mut until = i64::MIN;
        let mut sum = 0;
        for (a, b) in spans {
            sum += (b - a.max(until)).max(0);
            until = until.max(b);
        }
        sum
    }

    /// Ausgelassene Schritte: ihnen fehlt ein Programm, Daten oder ein Ergebnis davor. Ein neuer
    /// Aufruf holt sie nach, sobald das da ist.
    pub fn skipped(&self) -> usize {
        let skipped = |s: &&Step| s.state == State::Skipped;
        self.steps.iter().filter(skipped).count()
    }

    pub fn step(&self, id: &str) -> Option<&Step> {
        self.steps.iter().find(|s| s.id == id)
    }

    /// Fertige und alle Schritte. Ausgelassene und fehlgeschlagene zählen als abgearbeitet.
    pub fn counts(&self) -> (usize, usize) {
        (
            self.steps.iter().filter(|s| s.state.finished()).count(),
            self.steps.len(),
        )
    }
}

/// Löst einen Pfad aus `run.json` im Ordner des Laufs auf. Absolute Pfade gelten, wie sie sind
/// (eine Eingabe-BAM liegt woanders); ein relativer Pfad darf den Ordner nicht verlassen.
pub fn resolve(dir: &Path, file: &Path) -> Option<PathBuf> {
    if file.is_absolute() {
        return Some(file.to_path_buf());
    }
    file.components()
        .all(|c| matches!(c, Component::Normal(_) | Component::CurDir))
        .then(|| dir.join(file))
}

/// Läuft in diesem Ordner gerade `genome run`? Es hält `run.lock` während des ganzen Laufs
/// gesperrt; das Betriebssystem löst die Sperre auch nach einem Absturz.
pub fn is_alive(dir: &Path) -> bool {
    let Ok(file) = File::options().read(true).write(true).open(dir.join(LOCK)) else {
        return false;
    };
    is_locked(&file)
}

/// Hält ein anderes Programm die Sperre? Eine dabei erhaltene wird ausdrücklich gelöst: Beim
/// Schließen allein bliebe sie unter Unix, solange ein gerade gestarteter Prozess die Datei erbt.
pub(crate) fn is_locked(file: &File) -> bool {
    let taken = matches!(file.try_lock(), Err(TryLockError::WouldBlock));
    if !taken {
        let _ = file.unlock();
    }
    taken
}

/// Zeitangabe `2026-12-24T09:01:03[.5]Z` (UTC) als Sekunden seit 1970.
pub fn seconds(time: &str) -> Option<i64> {
    let b = time.as_bytes();
    let n = |from: usize, to: usize| time.get(from..to)?.parse::<i64>().ok();
    if b.len() < 20 || b[10] != b'T' || b.last() != Some(&b'Z') {
        return None;
    }
    let (y, m, d) = (n(0, 4)?, n(5, 7)?, n(8, 10)?);
    // Tage seit 1970 nach Hinnant, "chrono-Compatible Low-Level Date Algorithms".
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let doy = (153 * ((m + 9) % 12) + 2) / 5 + d - 1;
    let days = era * 146_097 + yoe * 365 + yoe / 4 - yoe / 100 + doy - 719_468;
    Some(days * 86_400 + n(11, 13)? * 3600 + n(14, 16)? * 60 + n(17, 19)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn time_worked_over_a_pause_and_steps_side_by_side() {
        let at = |s: &str| Some(format!("2026-12-24T{s}Z"));
        let step = |a, b| Step {
            started: at(a),
            finished: at(b),
            ..Step::default()
        };
        let run = Run {
            steps: vec![
                step("12:00:00", "12:01:00"),
                step("09:00:00", "09:10:00"),
                step("09:05:00", "09:08:00"),
                step("09:09:00", "09:11:00"),
                Step::default(),
            ],
            ..Run::default()
        };
        assert_eq!(run.worked(), 12 * 60);
    }

    #[test]
    fn reads_a_run_with_unknown_fields_and_states() {
        let run: Run = serde_json::from_str(
            r#"{"schema":"genome.run.v1","sample":"HG002","neu":1,"state":"running","steps":[
            {"id":"fq2bam","state":"done","files":{"bam":"fq2bam/HG002.bam"}},
            {"id":"hla","state":"running","progress":{"stage":"typing","done":5,"total":20,"unit":"reads"}},
            {"id":"kir","state":"paused"},
            {"id":"report","state":"waiting","needs":["hla","kir"]}]}"#,
        )
        .unwrap();
        assert_eq!(run.counts(), (2, 4));
        assert_eq!(run.step("kir").unwrap().state, State::Unknown);
        let p = run.step("hla").unwrap().progress.as_ref().unwrap();
        assert_eq!(p.fraction(), Some(0.25));
    }

    #[test]
    fn texts_fall_back_to_the_other_language() {
        let t: Text = serde_json::from_str(r#"{"en":"no index","de":"kein Index"}"#).unwrap();
        assert_eq!(
            (t.get(Lang::En), t.get(Lang::De)),
            ("no index", "kein Index")
        );
        let t: Text = serde_json::from_str(r#"{"en":"no index"}"#).unwrap();
        assert_eq!(t.get(Lang::De), "no index");
        let t: Text = serde_json::from_str(r#""plain""#).unwrap();
        assert_eq!(t.get(Lang::De), "plain");
    }

    #[test]
    fn fraction_is_unknown_without_total() {
        assert_eq!(Progress::default().fraction(), None);
        let p = Progress {
            done: Some(3.0),
            total: Some(0.0),
            ..Default::default()
        };
        assert_eq!(p.fraction(), None);
    }

    #[test]
    fn relative_paths_stay_in_the_folder() {
        let dir = Path::new("lauf");
        assert_eq!(
            resolve(dir, Path::new("hla/HG002.html")),
            Some(dir.join("hla/HG002.html"))
        );
        assert_eq!(resolve(dir, Path::new("../geheim")), None);
    }

    #[test]
    fn times_in_seconds() {
        assert_eq!(seconds("1970-01-02T00:00:01Z"), Some(86_401));
        assert_eq!(seconds("2026-12-24T09:01:03.250Z"), Some(1_798_102_863));
        assert_eq!(seconds("2024-02-29T00:00:00Z"), Some(1_709_164_800));
        assert_eq!(seconds("gestern"), None);
    }
}
