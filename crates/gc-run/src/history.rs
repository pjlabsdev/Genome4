//! Frühere Ergebnisse: Bevor ein Schritt neu rechnet, zieht sein voriger Berichtsteil nach
//! `history/<Beginn des neuen Laufs>/` um. Der Ordner ist aufgebaut wie der eines Laufs, sein
//! `run.json` nennt genau die Schritte, die seither neu gerechnet wurden.

use std::io;
use std::path::{Path, PathBuf};

use crate::model::{Run, State, Step};

pub const FOLDER: &str = "history";

/// Die annotierte VCF eines ganzen Genoms hat fast 1 GB. Deshalb bleibt nur die jüngste.
const LARGE: &str = "vcf";

pub struct History {
    root: PathBuf,
    /// Ordner für alles, was dieser Lauf ersetzt; entsteht erst mit dem ersten Ergebnis.
    folder: PathBuf,
    /// Stand vor diesem Lauf, noch ohne Schritte.
    head: Option<Run>,
}

impl History {
    /// `old`: Stand vor diesem Lauf. War er nicht zu Ende, gehört der neue Lauf noch zum selben
    /// Wechsel, und seine Ergebnisse kommen zu denen des abgebrochenen.
    pub fn new(dir: &Path, old: Option<&Run>, started: &str) -> History {
        let root = dir.join(FOLDER);
        let unfinished = old.is_some_and(|r| r.state != State::Done);
        // Unter Windows darf ein Name keinen Doppelpunkt haben.
        let folder = unfinished
            .then(|| folders(&root).pop())
            .flatten()
            .unwrap_or_else(|| root.join(started.replace(':', "-")));
        let head = old.map(|r| Run {
            steps: Vec::new(),
            overall: Default::default(),
            ..r.clone()
        });
        History { root, folder, head }
    }

    /// Ordner mit dem vorigen Ergebnis dieses Schritts, wenn dieser Lauf es ersetzt hat.
    pub fn folder_of(&self, step: &str) -> Option<PathBuf> {
        let run = Run::load(&self.folder).ok()?;
        run.step(step).map(|_| self.folder.join(step))
    }

    /// Hebt das Ergebnis eines fertigen Schritts auf. `true`, wenn jetzt etwas im Ordner liegt.
    pub fn keep(&self, dir: &Path, step: &Step) -> io::Result<bool> {
        let report = step.files.get("report").map(|f| (f, dir.join(f)));
        let (Some(head), State::Done, Some((_, from))) = (&self.head, step.state, &report) else {
            return Ok(false);
        };
        if step.id == "report" || !from.is_file() {
            return Ok(false);
        }
        let mut run = match Run::load(&self.folder) {
            Ok(r) => r,
            Err(e) if e.kind() == io::ErrorKind::NotFound => head.clone(),
            Err(e) => return Err(e),
        };
        // Nach einem Abbruch zählt, was vor dem ersten der zusammengehörigen Läufe da war.
        if run.step(&step.id).is_some() {
            return Ok(false);
        }
        let mut kept = step.clone();
        kept.files
            .retain(|k, _| k == "report" || (k == LARGE && step.id == "anno"));
        kept.files.retain(|_, f| dir.join(f).is_file());
        if kept.files.contains_key(LARGE) {
            for old in folders(&self.root) {
                if let Some(f) = Run::load(&old)
                    .ok()
                    .as_ref()
                    .and_then(|r| r.step(&step.id)?.files.get(LARGE))
                {
                    let _ = std::fs::remove_file(old.join(f));
                }
            }
        }
        for f in kept.files.values() {
            let to = self.folder.join(f);
            if let Some(p) = to.parent() {
                std::fs::create_dir_all(p)?;
            }
            std::fs::rename(dir.join(f), to)?;
        }
        run.steps.push(kept);
        run.save(&self.folder)?;
        Ok(true)
    }
}

/// Alle Ordner, der älteste zuerst.
fn folders(root: &Path) -> Vec<PathBuf> {
    let mut all: Vec<PathBuf> = std::fs::read_dir(root)
        .into_iter()
        .flatten()
        .filter_map(|e| Some(e.ok()?.path()))
        .filter(|p| p.is_dir())
        .collect();
    all.sort();
    all
}
