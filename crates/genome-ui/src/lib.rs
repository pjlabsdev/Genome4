//! Oberfläche von Genome 4 (Programm `genome-app`).
//!
//! Die Crate zeichnet und nimmt Eingaben an. Proben, Läufe und Berichte liest `genome-engine`;
//! gerechnet wird nur im Programm `genome`, das als eigener Prozess läuft.

mod app;
mod format;
mod new_sample;
mod report;
mod sample;
mod settings;
mod theme;
mod widgets;
mod work;

pub use app::App;
