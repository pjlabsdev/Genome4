//! Referenzdaten: Zustand aus `genome data status --json`, Laden mit `genome data get`.
//!
//! Das Laden ist wie ein Lauf ein eigener Prozess und überlebt das Schließen der App. Dass es noch
//! läuft, zeigt die Sperre `genome-data.lock`, wie weit es ist, das Protokoll im Datenordner.

use crate::journal::{Entry, Journal, Level};
use serde::Deserialize;
use std::fs::{File, TryLockError};
use std::io;
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};

const LOCK: &str = "genome-data.lock";
const LOG: &str = "genome-data.log.jsonl";

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum PartState {
    Missing,
    Partial,
    Ready,
    Outdated,
    #[default]
    #[serde(other)]
    Unknown,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Part {
    pub id: String,
    pub state: PartState,
    pub bytes_needed: Option<u64>,
    pub bytes_present: u64,
    pub version: String,
    pub version_present: Option<String>,
    pub license: String,
    pub note: Option<String>,
}

impl Part {
    /// Rechenzeit des Teils, geschätzt aus der Messung in `docs/handbuch/werkzeuge/data.md`. Sie
    /// bestimmt nur, wie viel vom Balken der Teil bekommt.
    fn seconds(id: &str) -> f32 {
        match id {
            "index" => 1560.0,
            "ref" | "anno" => 300.0,
            "hla" => 100.0,
            _ => 30.0,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Status {
    pub data_dir: PathBuf,
    pub free_bytes: Option<u64>,
    pub ready: bool,
    pub parts: Vec<Part>,
}

pub fn parse(json: &[u8]) -> Result<Status, serde_json::Error> {
    #[derive(Deserialize)]
    struct Envelope {
        result: Status,
    }
    Ok(serde_json::from_slice::<Envelope>(json)?.result)
}

/// Fragt das Programm; rechnet und lädt nichts.
pub fn query(program: &Path, data_dir: Option<&Path>) -> Result<Status, String> {
    let mut c = crate::launch::quiet_command(program);
    c.args(["data", "status", "--json"]);
    if let Some(d) = data_dir {
        c.arg("--data-dir").arg(d);
    }
    let out = c.output().map_err(|e| crate::at(program, e).to_string())?;
    if !out.status.success() {
        let text = String::from_utf8_lossy(&out.stderr);
        let first = text.lines().find(|l| !l.trim().is_empty());
        return Err(first.unwrap_or(&out.status.to_string()).to_string());
    }
    parse(&out.stdout).map_err(|e| format!("genome data status --json: {e}"))
}

/// Lädt und baut die genannten Teile, losgelöst von der App.
pub fn start(program: &Path, dir: &Path, parts: &[String]) -> io::Result<Child> {
    if is_busy(dir) {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!("{}: another download is active", dir.display()),
        ));
    }
    // Das Protokoll des vorigen Ladens soll niemand für das neue halten.
    match std::fs::remove_file(dir.join(LOG)) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(crate::at(&dir.join(LOG), e)),
        _ => {}
    }
    let mut c = crate::launch::quiet_command(program);
    c.args(["data", "get"])
        .args(parts)
        .arg("--data-dir")
        .arg(dir)
        // Was schiefgeht, steht im Protokoll.
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null());
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        c.process_group(0);
    }
    c.spawn().map_err(|e| crate::at(program, e))
}

/// Arbeitet gerade ein `genome data` in diesem Ordner?
pub fn is_busy(dir: &Path) -> bool {
    let Ok(file) = File::options().read(true).write(true).open(dir.join(LOCK)) else {
        return false;
    };
    matches!(file.try_lock(), Err(TryLockError::WouldBlock))
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Failure {
    /// Leer: der ganze Lauf ist gescheitert, nicht ein einzelner Teil.
    pub part: String,
    pub code: String,
    pub message: String,
}

/// Stand des Ladens, gelesen aus dem Protokoll.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Job {
    pub parts: Vec<String>,
    /// Teil, an dem gearbeitet wird.
    pub part: Option<String>,
    /// Über alle Teile, 0 bis 1; geht nie zurück.
    pub fraction: f32,
    pub failures: Vec<Failure>,
    pub finished: bool,
}

impl Job {
    fn add(&mut self, e: &Entry) {
        let text = |k: &str| e.fields.get(k).and_then(|v| v.as_str()).unwrap_or("");
        let number = |k: &str| e.fields.get(k).and_then(|v| v.as_f64());
        match e.code.as_str() {
            "LAUF.START" => {
                let list = &e
                    .fields
                    .get("parameter")
                    .unwrap_or(&serde_json::Value::Null)["teile"];
                let ids = list.as_array().into_iter().flatten();
                *self = Job {
                    parts: ids.filter_map(|v| v.as_str()).map(String::from).collect(),
                    ..Job::default()
                };
            }
            "DATEN.TEIL_BEGINNT" => {
                self.part = Some(text("teil").to_string());
                self.advance(0.0);
            }
            "DATEN.TEIL_FERTIG" | "DATEN.VORHANDEN" => {
                self.part = Some(text("teil").to_string());
                self.advance(1.0);
            }
            "DATEN.FORTSCHRITT" | "STUFE.LEBT" => {
                if let (Some(d), Some(t)) = (number("done"), number("total"))
                    && t > 0.0
                {
                    let (from, to) = stage_span(self.part.as_deref().unwrap_or(""), &e.msg);
                    self.advance(from + (to - from) * (d / t).clamp(0.0, 1.0) as f32);
                }
            }
            "LAUF.FERTIG" | "LAUF.FEHLGESCHLAGEN" => self.finished = true,
            _ if e.level == Level::Error => self.failures.push(Failure {
                part: self.part.clone().unwrap_or_default(),
                code: e.code.clone(),
                message: e.msg.clone(),
            }),
            _ => {}
        }
    }

    fn advance(&mut self, within: f32) {
        let Some(at) = self
            .part
            .as_ref()
            .and_then(|p| self.parts.iter().position(|x| x == p))
        else {
            return;
        };
        let sum = |ids: &[String]| ids.iter().map(|p| Part::seconds(p)).sum::<f32>();
        let done = sum(&self.parts[..at]) + Part::seconds(&self.parts[at]) * within;
        self.fraction = self.fraction.max(done / sum(&self.parts));
    }
}

/// Anteil einer Stufe an ihrem Teil. Nach dem Laden oder Bauen folgt meist noch eine Prüfung.
fn stage_span(part: &str, stage: &str) -> (f32, f32) {
    match (part, stage) {
        ("ref", "Referenz laden") => (0.0, 0.3),
        ("ref", _) => (0.3, 1.0),
        (_, s) if s.ends_with("prüfen") => (0.95, 1.0),
        _ => (0.0, 0.95),
    }
}

/// Liest das Protokoll des Ladens mit.
pub struct Follower {
    journal: Journal,
    pub job: Job,
}

impl Follower {
    pub fn new(dir: &Path) -> Follower {
        Follower {
            journal: Journal::new(dir.join(LOG)),
            job: Job::default(),
        }
    }

    pub fn poll(&mut self) -> io::Result<()> {
        while self.journal.poll()? {
            for e in self.journal.entries.drain(..) {
                self.job.add(&e);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn status_of_genome_data() {
        let s = parse(
            br#"{"schema":"genome.data.v1","result":{"data_dir":"/d","free_bytes":7,"ready":false,"parts":[
            {"id":"ref","state":"ready","bytes_needed":3,"bytes_present":3,"version":"a","version_present":"a"},
            {"id":"anno","state":"etwas neues","bytes_needed":null,"note":"x"}]}}"#,
        )
        .unwrap();
        assert_eq!(s.data_dir, PathBuf::from("/d"));
        assert_eq!(s.parts[0].state, PartState::Ready);
        assert_eq!(s.parts[1].state, PartState::Unknown);
        assert!(parse(b"[]").is_err());
    }

    #[test]
    fn progress_over_all_parts_never_goes_back() {
        let dir = std::env::temp_dir().join(format!("daten-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let lines = [
            r#"{"code":"LAUF.START","fields":{"parameter":{"teile":["ref","index","hla"]}}}"#,
            r#"{"code":"DATEN.VORHANDEN","fields":{"teil":"ref"}}"#,
            r#"{"code":"DATEN.TEIL_BEGINNT","fields":{"teil":"index"}}"#,
            r#"{"code":"STUFE.LEBT","msg":"index.text","fields":{"sekunden":5}}"#,
            r#"{"code":"STUFE.LEBT","msg":"index.bloecke","fields":{"done":1,"total":2}}"#,
            r#"{"code":"DATEN.FORTSCHRITT","msg":"Index prüfen","fields":{"done":1,"total":2}}"#,
            r#"{"code":"DATEN.INDEX","level":"error","msg":"kaputt","fields":{}}"#,
            r#"{"code":"DATEN.TEIL_BEGINNT","fields":{"teil":"hla"}}"#,
            r#"{"code":"DATEN.TEIL_FERTIG","fields":{"teil":"hla"}}"#,
            r#"{"code":"LAUF.FEHLGESCHLAGEN","level":"error","fields":{}}"#,
        ];
        let mut f = Follower::new(&dir);
        let mut last = 0.0;
        let mut seen = Vec::new();
        for n in 1..=lines.len() {
            std::fs::write(dir.join(LOG), lines[..n].join("\n") + "\n").unwrap();
            f.poll().unwrap();
            assert!(f.job.fraction >= last, "{n}");
            last = f.job.fraction;
            seen.push(last);
        }
        assert!((seen[1] - 300.0 / 1960.0).abs() < 1e-4);
        assert!((seen[4] - (300.0 + 1560.0 * 0.475) / 1960.0).abs() < 1e-4);
        assert_eq!(last, 1.0);
        assert!(f.job.finished);
        assert_eq!(f.job.failures.len(), 1);
        assert_eq!(f.job.failures[0].part, "index");
        assert_eq!(f.job.failures[0].code, "DATEN.INDEX");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
