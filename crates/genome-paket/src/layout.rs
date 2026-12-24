//! Aufbau des Pakets. Er steht nur hier, damit Bauen und Prüfen dasselbe meinen.
//!
//! Ohne Oberfläche und überall außer macOS liegt alles flach im Paketordner. Mit Oberfläche
//! wird es unter macOS `Genome.app`; dort dürfen neben Programmen keine Datendateien liegen
//! (codesign lehnt sie ab), deshalb steht die Liste der Werkzeuge unter `Resources`.

use crate::system;
use std::path::{Path, PathBuf};

pub const FOLDER: &str = "Genome-4";
pub const APP: &str = "Genome.app";
pub const GUI: &str = "genome-app";

pub struct Layout {
    /// Ordner mit `genome` und, falls vorhanden, der Oberfläche.
    pub programs: PathBuf,
    pub tools: PathBuf,
    pub lock: PathBuf,
    pub licenses: PathBuf,
    /// `Genome.app` unter macOS mit Oberfläche.
    pub bundle: Option<PathBuf>,
}

impl Layout {
    pub fn new(root: &Path, bundle: bool) -> Self {
        let app = bundle.then(|| root.join(APP));
        let programs = match &app {
            Some(a) => a.join("Contents").join("MacOS"),
            None => root.to_path_buf(),
        };
        let tools = programs.join("tools");
        let lock = match &app {
            Some(a) => a.join("Contents").join("Resources"),
            None => tools.clone(),
        }
        .join("tools.lock.json");
        Self {
            programs,
            tools,
            lock,
            licenses: root.join("LICENSES"),
            bundle: app,
        }
    }

    /// Aufbau eines ausgepackten Pakets erkennen.
    pub fn detect(root: &Path) -> Self {
        Self::new(root, root.join(APP).is_dir())
    }

    pub fn genome(&self) -> PathBuf {
        self.programs.join(system::exe("genome"))
    }

    pub fn gui(&self) -> PathBuf {
        self.programs.join(system::exe(GUI))
    }
}
