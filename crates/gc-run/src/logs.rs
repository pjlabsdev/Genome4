//! Protokolle der Werkzeuge mitlesen und in eine Form bringen.
//!
//! Unter dem Schema `genome.log.v1` gibt es zwei Schreibweisen: Genome 4 selbst schreibt `code`,
//! `msg` und `fields`, die eigenständigen Werkzeuge `kind` und `step`. Hier kommen beide an.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::PathBuf;

use serde_json::Value;

use crate::model::{Progress, RunError, Text};

/// Was aus einer Protokollzeile für den Ablauf wichtig ist.
#[derive(Clone, Debug, PartialEq)]
pub enum Event {
    Stage(String),
    Progress(Progress),
    Error(RunError),
}

/// Liest eine wachsende Protokolldatei zeilenweise nach.
pub struct Tail {
    path: PathBuf,
    offset: u64,
    rest: Vec<u8>,
}

impl Tail {
    pub fn new(path: PathBuf) -> Tail {
        Tail {
            path,
            offset: 0,
            rest: Vec::new(),
        }
    }

    /// Neue ganze Zeilen seit dem letzten Aufruf. Eine angefangene Zeile wartet bis zum nächsten.
    pub fn poll(&mut self) -> Vec<Event> {
        let Ok(mut f) = File::open(&self.path) else {
            return Vec::new();
        };
        if f.seek(SeekFrom::Start(self.offset)).is_err() {
            return Vec::new();
        }
        let mut new = Vec::new();
        let Ok(n) = f.read_to_end(&mut new) else {
            return Vec::new();
        };
        self.offset += n as u64;
        self.rest.extend_from_slice(&new);
        let Some(end) = self.rest.iter().rposition(|&b| b == b'\n') else {
            return Vec::new();
        };
        let lines: Vec<u8> = self.rest.drain(..=end).collect();
        lines
            .split(|&b| b == b'\n')
            .filter_map(|l| serde_json::from_slice::<Value>(l).ok())
            .filter_map(|v| translate(&v))
            .collect()
    }
}

fn text(v: &Value) -> String {
    match v {
        Value::Null => String::new(),
        Value::String(s) => s.clone(),
        other => other.to_string(),
    }
}

pub fn translate(line: &Value) -> Option<Event> {
    if let Some(kind) = line["kind"].as_str() {
        return match kind {
            "begin" => Some(Event::Stage(text(&line["step"]))),
            "progress" => Some(Event::Progress(Progress {
                stage: text(&line["step"]),
                done: line["done"].as_f64(),
                total: line["total"].as_f64(),
                // Die Werkzeuge zählen in MB der Eingabe, wenn sie nichts anderes sagen.
                unit: Some(line["unit"].as_str().unwrap_or("MB").to_string()),
                eta_s: line["eta_s"].as_f64(),
            })),
            "error" => Some(Event::Error(RunError {
                code: text(&line["code"]),
                message: Text::same(text(&line["message"])),
                cause: Text::same(text(&line["cause"])),
                action: Text::same(text(&line["fix"])),
            })),
            _ => None,
        };
    }
    let code = line["code"].as_str()?;
    let f = &line["fields"];
    match code {
        "STUFE.START" => Some(Event::Stage(text(&line["msg"]))),
        "STUFE.LEBT" => Some(Event::Progress(Progress {
            stage: text(&line["msg"]),
            done: f["done"].as_f64(),
            total: f["total"].as_f64(),
            unit: f["unit"].as_str().map(str::to_string),
            eta_s: f["eta_s"].as_f64(),
        })),
        // Die beiden Abschlusszeilen wiederholen nur, was der eigentliche Fehler schon sagt.
        "STUFE.ABGEBROCHEN" | "LAUF.FEHLGESCHLAGEN" => None,
        _ if line["level"] == "error" => Some(Event::Error(RunError {
            code: code.to_string(),
            message: Text::same(text(&line["msg"])),
            cause: Text::same(text(&f["ursache"])),
            action: Text::same(text(&f["was_tun"])),
        })),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::io::Write;

    #[test]
    fn both_spellings_give_the_same_event() {
        let tool = json!({"schema": "genome.log.v1", "seq": 4, "t": 1.0, "kind": "progress",
            "step": "reads", "done": 10, "total": 40, "eta_s": 3.5});
        let own = json!({"code": "STUFE.LEBT", "level": "info", "msg": "reads",
            "fields": {"done": 10, "total": 40, "unit": "MB", "eta_s": 3.5}});
        assert_eq!(translate(&tool), translate(&own));
        assert!(matches!(translate(&tool), Some(Event::Progress(_))));
    }

    #[test]
    fn errors_keep_code_cause_and_action() {
        let e = translate(
            &json!({"kind": "error", "code": "HW-E013", "message": "index missing",
            "what": "w", "cause": "c", "fix": "f"}),
        );
        let Some(Event::Error(e)) = e else {
            panic!("kein Fehler: {e:?}")
        };
        assert_eq!((e.code.as_str(), e.action.en.as_str()), ("HW-E013", "f"));
        assert_eq!(
            translate(&json!({"code": "LAUF.FEHLGESCHLAGEN", "level": "error", "msg": "x"})),
            None
        );
    }

    #[test]
    fn tail_waits_for_whole_lines() {
        let path = std::env::temp_dir().join(format!("gc-run-tail-{}.jsonl", std::process::id()));
        let mut f = File::create(&path).unwrap();
        let mut tail = Tail::new(path.clone());
        write!(f, "{{\"kind\":\"begin\",\"st").unwrap();
        assert!(tail.poll().is_empty());
        writeln!(f, "ep\":\"reads\"}}").unwrap();
        assert_eq!(tail.poll(), vec![Event::Stage("reads".into())]);
        assert!(tail.poll().is_empty());
        std::fs::remove_file(&path).unwrap();
    }
}
