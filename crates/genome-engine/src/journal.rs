//! Laufprotokoll `run.log.jsonl` (Schema `genome.log.v1`) mitlesen, während es wächst.

use serde::Deserialize;
use serde_json::{Map, Value};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

pub const FILE: &str = "run.log.jsonl";
/// So viele Zeilen hält die App. Ein Lauf schreibt einige tausend; mehr zeigt der Texteditor.
const KEEP: usize = 50_000;
/// Höchstens so viel je Abfrage, damit eine große Datei die Oberfläche nicht anhält.
const CHUNK: u64 = 4 << 20;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Deserialize)]
#[serde(from = "String")]
pub enum Level {
    Trace,
    Debug,
    #[default]
    Info,
    Warn,
    Error,
}

impl From<String> for Level {
    fn from(s: String) -> Level {
        match s.as_str() {
            "trace" => Level::Trace,
            "debug" => Level::Debug,
            "warn" => Level::Warn,
            "error" => Level::Error,
            _ => Level::Info,
        }
    }
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(default)]
pub struct Entry {
    pub time: String,
    pub t_ms: u64,
    pub tool: String,
    pub level: Level,
    pub code: String,
    pub msg: String,
    pub fields: Map<String, Value>,
}

impl Entry {
    /// Felder als `name=wert`, wie in der lesbaren Form des Protokolls.
    pub fn fields_text(&self) -> String {
        let mut out = String::new();
        for (k, v) in &self.fields {
            if !out.is_empty() {
                out.push_str("  ");
            }
            out.push_str(k);
            out.push('=');
            match v {
                Value::String(s) => out.push_str(s),
                other => out.push_str(&other.to_string()),
            }
        }
        out
    }
}

/// Merkt sich, bis wohin gelesen wurde.
pub struct Journal {
    path: PathBuf,
    offset: u64,
    rest: Vec<u8>,
    pub entries: Vec<Entry>,
    /// Zeilen, die kein JSON waren (z. B. nach einem Plattenausfall).
    pub broken: usize,
    /// Zeilen am Anfang, die wegen der Obergrenze entfallen sind.
    pub dropped: usize,
}

impl Journal {
    pub fn new(path: impl Into<PathBuf>) -> Self {
        Self {
            path: path.into(),
            offset: 0,
            rest: Vec::new(),
            entries: Vec::new(),
            broken: 0,
            dropped: 0,
        }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Liest neue Zeilen. `true`, wenn etwas dazukam. Eine angefangene Zeile wartet auf ihr Ende.
    pub fn poll(&mut self) -> std::io::Result<bool> {
        let mut file = match File::open(&self.path) {
            Ok(f) => f,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
            Err(e) => return Err(crate::at(&self.path, e)),
        };
        let len = file.metadata()?.len();
        if len < self.offset {
            // Ein neuer Lauf hat die Datei neu begonnen.
            *self = Self::new(std::mem::take(&mut self.path));
        }
        if len == self.offset {
            return Ok(false);
        }
        file.seek(SeekFrom::Start(self.offset))?;
        let read = file.take(CHUNK).read_to_end(&mut self.rest)?;
        self.offset += read as u64;
        let Some(end) = self.rest.iter().rposition(|&b| b == b'\n') else {
            return Ok(false);
        };
        for line in self.rest[..end].split(|&b| b == b'\n') {
            if line.trim_ascii().is_empty() {
                continue;
            }
            match serde_json::from_slice(line) {
                Ok(e) => self.entries.push(e),
                Err(_) => self.broken += 1,
            }
        }
        self.rest.drain(..=end);
        if self.entries.len() > KEEP {
            let over = self.entries.len() - KEEP;
            self.entries.drain(..over);
            self.dropped += over;
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn follows_a_growing_file_and_waits_for_the_line_end() {
        let path = std::env::temp_dir().join(format!("journal-{}.jsonl", std::process::id()));
        let mut f = File::create(&path).unwrap();
        let mut j = Journal::new(&path);
        assert!(!j.poll().unwrap());
        write!(
            f,
            "{{\"level\":\"warn\",\"code\":\"A\",\"fields\":{{\"n\":1,\"w\":\"x\"}}}}\n{{\"level\":"
        )
        .unwrap();
        assert!(j.poll().unwrap());
        assert_eq!((j.entries.len(), j.entries[0].level), (1, Level::Warn));
        assert_eq!(j.entries[0].fields_text(), "n=1  w=x");
        write!(f, "\"error\",\"code\":\"B\"}}\nkaputt\n").unwrap();
        assert!(j.poll().unwrap());
        assert_eq!(
            (j.entries.len(), j.entries[1].level, j.broken),
            (2, Level::Error, 1)
        );
        assert!(!j.poll().unwrap());
        // neuer Lauf, kürzere Datei
        std::fs::write(&path, "{\"code\":\"C\"}\n").unwrap();
        j.poll().unwrap();
        assert_eq!((j.entries.len(), j.entries[0].code.as_str()), (1, "C"));
        std::fs::remove_file(&path).unwrap();
    }
}
