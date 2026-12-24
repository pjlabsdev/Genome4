//! Ein Fehler, der sich selbst erklärt: feste Kennung, was, wo, Ursache und was zu tun ist.

use serde_json::{Value, json};

#[derive(Debug, Clone)]
pub struct DataError {
    pub code: &'static str,
    pub what: String,
    pub location: Value,
    pub cause: String,
    pub action: String,
}

pub type Result<T> = std::result::Result<T, DataError>;

impl DataError {
    pub fn new(
        code: &'static str,
        what: impl Into<String>,
        location: Value,
        cause: impl Into<String>,
        action: impl Into<String>,
    ) -> Self {
        Self {
            code,
            what: what.into(),
            location,
            cause: cause.into(),
            action: action.into(),
        }
    }

    pub fn log(&self) {
        gc_log::failure(gc_log::Failure {
            code: self.code,
            what: &self.what,
            location: self.location.clone(),
            cause: &self.cause,
            action: &self.action,
        });
    }
}

impl std::fmt::Display for DataError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} [{}]. Ursache: {}. Was tun: {}",
            self.what, self.code, self.cause, self.action
        )
    }
}

impl std::error::Error for DataError {}

/// Fehler beim Lesen, Schreiben oder Umbenennen im Datenordner.
pub fn io(path: &std::path::Path, e: &std::io::Error) -> DataError {
    let full = e.kind() == std::io::ErrorKind::StorageFull;
    DataError::new(
        "DATEN.DATEI",
        format!("{}: {e}", path.display()),
        json!({ "datei": path.display().to_string() }),
        if full {
            "Der Datenträger ist voll"
        } else {
            "Datei oder Ordner nicht lesbar oder nicht beschreibbar, oder der Datenträger wurde getrennt"
        },
        "Platz, Rechte und Verbindung des Datenträgers prüfen, dann denselben Befehl noch einmal starten. Geladenes bleibt erhalten",
    )
}
