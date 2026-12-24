//! `gc-data`: Referenz, Index und Datenbanken beim Nutzer laden, prüfen und bauen
//! (`genome data status`, `get`, `verify`).
//!
//! Regeln:
//! - Jede Quelle hat eine feste Adresse, Größe und SHA-256 ([`pins`]).
//! - Unter dem endgültigen Namen liegt nur Fertiges und Geprüftes. Geladen und gebaut wird unter
//!   `.part`, danach geprüft und umbenannt.
//! - Lizenzierte Datenbanken (IPD-IMGT/HLA und IPD-KIR, CC BY-ND) werden nie mitgeliefert, sondern
//!   beim Nutzer geladen und gebaut.

pub mod cli;
pub mod error;
mod hash;
mod http;
mod parts;
pub mod pins;
mod progress;
mod reference;
mod state;
mod tools;
mod zip;

use std::path::{Path, PathBuf};

use serde::Serialize;
use serde_json::json;

pub use error::{DataError, Result};
pub use parts::Part;

/// Baut den Index: Referenz, Ziel. Kommt vom Programm `genome`, das den Bau ohnehin enthält.
pub type IndexBuilder<'a> = &'a dyn Fn(&Path, &Path) -> std::result::Result<(), String>;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum PartState {
    /// nichts da
    Missing,
    /// angefangen, unvollständig oder noch nicht geprüft
    Partial,
    /// vollständig und geprüft
    Ready,
    /// vollständig, aber ein anderer Stand als der, den dieses Programm vorsieht
    Outdated,
}

#[derive(Debug, Serialize)]
pub struct PartStatus {
    pub id: &'static str,
    pub state: PartState,
    /// Platz, den der fertige Teil braucht; `None`, wenn nur das zuständige Programm es weiß
    pub bytes_needed: Option<u64>,
    pub bytes_present: u64,
    /// vorgesehener Stand
    pub version: String,
    /// vorhandener Stand, wenn einer fertig ist
    pub version_present: Option<String>,
    pub source: &'static str,
    pub license: &'static str,
    pub command: String,
    pub needed_by: &'static [&'static str],
    /// ein Satz, wenn etwas zu wissen ist (z. B. Programm fehlt)
    pub note: Option<String>,
}

#[derive(Debug, Serialize)]
pub struct Status {
    pub data_dir: String,
    pub free_bytes: Option<u64>,
    pub ready: bool,
    pub parts: Vec<PartStatus>,
}

/// `--data-dir`, sonst `GENOME_DATA`, sonst der Datenordner des Systems.
pub fn data_dir(given: Option<PathBuf>) -> Result<PathBuf> {
    let dir = gc_run::layout::DataDir::resolve(given).root;
    // Vollständiger Pfad, damit Meldungen und Kindprozesse nicht vom Arbeitsordner abhängen.
    std::path::absolute(&dir).map_err(|e| error::io(&dir, &e))
}

/// Zustand aller Teile, ohne Prüfsummen und ohne Netz.
pub fn status(dir: &Path) -> Status {
    let state = state::load(dir);
    let parts: Vec<PartStatus> = Part::ALL.iter().map(|p| p.status(dir, &state)).collect();
    // Der Ordner entsteht erst mit dem ersten `get`; Platz dann am nächsten vorhandenen Ordner.
    let free = dir
        .ancestors()
        .find(|d| d.is_dir())
        .and_then(gc_sys::free_disk_bytes);
    Status {
        data_dir: dir.display().to_string(),
        free_bytes: free,
        ready: parts.iter().all(|p| p.state == PartState::Ready),
        parts,
    }
}

pub struct GetOptions<'a> {
    pub parts: Vec<Part>,
    /// vorhandene FASTA statt eines Downloads (nur `ref`)
    pub from: Option<PathBuf>,
    pub build_index: IndexBuilder<'a>,
}

/// Lädt und baut, was fehlt. Ein gescheiterter Teil hält die übrigen nicht auf, außer sie
/// brauchen ihn (der Index die Referenz). Liefert die Fehler je Teil.
pub fn get(dir: &Path, _lock: &Lock, options: &GetOptions<'_>) -> Result<Vec<(Part, DataError)>> {
    let mut state = state::load(dir);
    let mut open = Vec::new();
    let mut keep = 0;
    for &part in &options.parts {
        let s = part.status(dir, &state);
        if s.state == PartState::Ready {
            gc_log::info(
                "DATEN.VORHANDEN",
                "Teil ist schon fertig",
                json!({ "teil": part.id(), "version": s.version }),
            );
        } else {
            keep += s.bytes_needed.unwrap_or(0);
            open.push(part);
        }
    }
    check_space(dir, &open, keep)?;
    let mut failed: Vec<(Part, DataError)> = Vec::new();
    for part in open {
        gc_log::info(
            "DATEN.TEIL_BEGINNT",
            "Teil wird geladen und gebaut",
            json!({ "teil": part.id(), "ordner": dir.display().to_string() }),
        );
        match part.get(dir, &mut state, options) {
            Ok(()) => gc_log::info(
                "DATEN.TEIL_FERTIG",
                "Teil ist fertig und geprüft",
                json!({ "teil": part.id() }),
            ),
            Err(e) => {
                e.log();
                failed.push((part, e));
            }
        }
    }
    Ok(failed)
}

/// Rechnet alle Prüfsummen nach. Ein beschädigter Teil gilt danach als unvollständig, `get`
/// stellt ihn wieder her.
pub fn verify(dir: &Path, _lock: &Lock) -> Result<Vec<(Part, DataError)>> {
    let mut state = state::load(dir);
    let mut failed = Vec::new();
    for &part in Part::ALL {
        if let Err(e) = part.verify(dir, &mut state) {
            e.log();
            failed.push((part, e));
        }
    }
    Ok(failed)
}

/// `keep`: Platz, den die fertigen Teile zusammen belegen.
fn check_space(dir: &Path, parts: &[Part], keep: u64) -> Result<()> {
    // Zwischendateien eines Teils sind weg, bevor der nächste beginnt: es zählt die größte.
    let temp = parts.iter().map(|p| p.temp_bytes()).max().unwrap_or(0);
    let present: u64 = parts.iter().map(|p| p.part_bytes(dir)).sum();
    let need = (keep + temp).saturating_sub(present);
    let free = gc_sys::free_disk_bytes(dir);
    gc_log::info(
        "DATEN.PLAN",
        "Umfang des Laufs",
        json!({
            "teile": parts.iter().map(|p| p.id()).collect::<Vec<_>>(),
            "platz_bleibend_bytes": keep, "platz_zwischendurch_bytes": temp,
            "platz_noetig_bytes": need, "platz_frei_bytes": free,
        }),
    );
    match free {
        Some(free) if free < need => Err(DataError::new(
            "DATEN.KEIN_PLATZ",
            format!(
                "Zu wenig Platz: nötig sind {}, frei sind {}",
                human(need),
                human(free)
            ),
            json!({ "ordner": dir.display().to_string(), "noetig_bytes": need, "frei_bytes": free }),
            "Der Datenträger mit dem Datenordner ist zu voll",
            "Platz schaffen oder mit --data-dir einen anderen Datenträger wählen",
        )),
        _ => Ok(()),
    }
}

/// Beleg dafür, dass dieser Lauf den Datenordner allein ändert.
#[derive(Debug)]
pub struct Lock(#[allow(dead_code)] std::fs::File);

/// Nur ein Lauf darf den Datenordner ändern. Die Sperre endet mit dem Programm, auch nach einem
/// Absturz. Sie kommt vor dem Protokoll: ein zweiter Aufruf leert sonst das des laufenden.
pub fn lock(dir: &Path) -> Result<Lock> {
    std::fs::create_dir_all(dir).map_err(|e| error::io(dir, &e))?;
    let path = dir.join("genome-data.lock");
    let file = std::fs::OpenOptions::new()
        .create(true)
        // Windows sperrt nur Dateien, die zum Lesen und Schreiben offen sind
        .read(true)
        .write(true)
        .truncate(false)
        .open(&path)
        .map_err(|e| error::io(&path, &e))?;
    // Die App prüft die Sperre jede halbe Sekunde und hält sie dabei für einen Augenblick selbst;
    // erst was länger besteht, ist ein anderer Lauf.
    let mut state = file.try_lock();
    for _ in 0..10 {
        if !matches!(state, Err(std::fs::TryLockError::WouldBlock)) {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
        state = file.try_lock();
    }
    match state {
        Err(std::fs::TryLockError::WouldBlock) => Err(DataError::new(
            "DATEN.GESPERRT",
            "Ein anderer Lauf von genome data arbeitet gerade in diesem Ordner",
            json!({ "ordner": dir.display().to_string() }),
            "Zwei Läufe würden sich gegenseitig die Dateien überschreiben",
            "Warten, bis der andere Lauf fertig ist, oder ihn beenden",
        )),
        // Manche Netzlaufwerke kennen keine Sperren; dann geht es ohne.
        Err(std::fs::TryLockError::Error(_)) | Ok(()) => Ok(Lock(file)),
    }
}

/// Größe für Menschen: `3,2 GB`.
pub fn human(bytes: u64) -> String {
    let b = bytes as f64;
    let (v, unit) = if b >= 1e9 {
        (b / 1e9, "GB")
    } else if b >= 1e6 {
        (b / 1e6, "MB")
    } else {
        (b / 1e3, "kB")
    };
    format!("{v:.1} {unit}").replace('.', ",")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_one_run_may_change_a_folder() {
        let d = std::env::temp_dir().join(format!("gc-data-sperre-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let first = lock(&d).unwrap();
        assert_eq!(lock(&d).unwrap_err().code, "DATEN.GESPERRT");
        drop(first);
        drop(lock(&d).unwrap());
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn a_short_look_at_the_lock_is_not_a_second_run() {
        let d = std::env::temp_dir().join(format!("gc-data-blick-{}", std::process::id()));
        let look = lock(&d).unwrap();
        let app = std::thread::spawn(move || {
            std::thread::sleep(std::time::Duration::from_millis(100));
            drop(look);
        });
        assert!(lock(&d).is_ok());
        app.join().unwrap();
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn sizes_read_like_german_text() {
        assert_eq!(human(3_157_546_955), "3,2 GB");
        assert_eq!(human(29_900_000), "29,9 MB");
    }
}
