//! genome-engine: alles, was die App weiß und tut, ohne Oberfläche.
//!
//! - [`library`]: Proben (Ordner mit `sample.json`), Einstellungen.
//! - [`input`]: Eingabedateien erkennen und zu einer Eingabe zusammenstellen.
//! - [`tools`]: Werkzeugliste von `genome tools --json`.
//! - [`data`]: Referenz und Datenbanken über `genome data`.
//! - [`launch`]: `genome run` starten, abbrechen, wiederfinden.
//! - [`run`]: Zustand eines Laufs (`run.json`, Schema `genome.run.v1`).
//! - [`journal`]: Laufprotokoll (`run.log.jsonl`, Schema `genome.log.v1`) mitlesen.
//! - [`report`]: Berichtsbausteine der Werkzeuge (`genome.report.v1`).
//! - [`genes`]: Chromosomen, Banden und Gene von GRCh38, Suche.
//! - [`reads`]: Abdeckung und Lesungen einer BAM für die Karte.
//! - [`variants`]: Varianten mit Wirkung aus der annotierten VCF.
//! - [`evidence`]: Messwerte hinter einem Befund.
//! - [`history`]: frühere Ergebnisse einer Probe.
//! - [`text`]: Texte der App in Englisch und Deutsch (Fluent).
//!
//! Die Crate rechnet keine Befunde. Jede Zahl, die sie weitergibt, steht in einer Datei des Laufs.

pub mod data;
pub mod evidence;
pub mod genes;
pub mod history;
pub mod input;
pub mod journal;
pub mod launch;
pub mod library;
pub mod reads;
pub mod report;
pub mod run;
pub mod text;
pub mod tools;
pub mod variants;

use std::io::{self, Write};
use std::path::Path;

/// Schreibt eine Datei ganz oder gar nicht: erst unter vorläufigem Namen, dann umbenennen.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(format!(".{}.tmp", std::process::id()));
    let tmp = path.with_file_name(name);
    let write = || {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(bytes)?;
        // Erst auf der Platte, dann umbenannt: sonst bliebe nach einem Stromausfall eine leere Datei.
        f.sync_all()?;
        drop(f);
        std::fs::rename(&tmp, path)
    };
    write().inspect_err(|_| {
        let _ = std::fs::remove_file(&tmp);
    })
}

/// Dateifehler immer mit Pfad.
pub(crate) fn at(path: &Path, e: io::Error) -> io::Error {
    io::Error::new(e.kind(), format!("{}: {e}", path.display()))
}
